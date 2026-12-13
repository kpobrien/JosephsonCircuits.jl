# The extension test suite. Deliberately NOT part of Pkg.test: Krylov.jl,
# SciMLBase and Symbolics live in this directory's own environment so the
# main test suite carries no resolve or precompile cost for them. Run it
# directly:
#
#     julia test/interop/runtests.jl
#
# The script activates its own environment, develops the package into it
# on first run, and instantiates; afterwards it is a plain test run.
import Pkg
Pkg.activate(@__DIR__)
let pkgpath = normpath(joinpath(@__DIR__, "..", ".."))
    # Develop the package on first run, and RE-develop if the manifest has
    # drifted to a registered version instead of this checkout (having the
    # name in the project is not enough).
    manifest = joinpath(@__DIR__, "Manifest.toml")
    devved = isfile(manifest) && let
        entry = get(get(Pkg.TOML.parsefile(manifest), "deps", Dict()),
            "JosephsonCircuits", nothing)
        entry !== nothing && haskey(entry[1], "path") &&
            rstrip(normpath(joinpath(@__DIR__, entry[1]["path"])), '/') ==
            rstrip(pkgpath, '/')
    end
    devved || Pkg.develop(Pkg.PackageSpec(path = pkgpath))
    Pkg.instantiate()
end

# An extension is loaded when its trigger package is, whichever order the
# two are loaded in. The suite loads the package first and does not run
# the reverse order: each of these three extensions is method and type
# definitions alone, with no `__init__` and nothing written at load time,
# so the order only decides when the methods reach the dispatch tables and
# not what they do once they are there.
using JosephsonCircuits
using JosephsonCircuits: FullJacobian
isdefined(Main, :testjpacircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))
using Krylov
using LinearAlgebra
using SparseArrays
using Random
using Test

const JCX = JosephsonCircuits
ext_relerr(a, b) = norm(a - b)/max(norm(a), norm(b), eps())

function ext_problem(; assemble = true)
    circuit, defs = testjpacircuitnumeric()
    return (JCX.hbnonlinearproblem((2*pi*4.75001e9,), (8,),
                [(mode=(1,),port=1,current=0.00565e-6)], circuit, defs;
                assemblejacobian = assemble),
            circuit, defs)
end

@testset verbose=true "extensions" begin

# An extension which fails to precompile is a warning, not an error, so it
# can rot silently while every test still passes. Assert it loaded before
# testing anything that depends on it.
@testset "the extensions load" begin
    using SciMLBase
    for name in (:JosephsonCircuitsKrylovExt, :JosephsonCircuitsSciMLBaseExt)
        @test !isnothing(Base.get_extension(JosephsonCircuits, name))
    end
end

@testset "SciMLBase.NonlinearProblem construction" begin
    prob, _, _ = ext_problem()
    np = SciMLBase.NonlinearProblem(prob)
    n = length(prob)
    u = 0.05 .* collect(range(-1, 1; length = n))
    F = zeros(n)
    np.f(F, u, np.p)
    @test F == JCX.hbresidual!(zeros(n), prob, u)
    Jv = zeros(n); v = collect(range(1, 2; length = n))
    np.f.jvp(Jv, v, u, np.p)
    @test Jv == JCX.hbjvp!(zeros(n), prob, u, v)
    @test np.f.jac_prototype isa SparseArrays.SparseMatrixCSC
    npf = SciMLBase.NonlinearProblem(ext_problem(assemble = false)[1])
    @test isnothing(npf.f.jac_prototype)
end

@testset "Krylov.jl drives the operator with no adapter" begin
    prob, circuit, defs = ext_problem()
    n = length(prob)
    u = 0.05 .* randn(n)
    F = JCX.hbresidual!(zeros(n), prob, u)
    Jr = copy(prob.jacobian); JCX.hbjacobian!(Jr, prob, u)
    exact = Jr \ (-F)
    J = JCX.JacobianOperator(prob, u)
    P = JCX.preconditioner(prob, u)

    for (nm, f) in (("gmres", Krylov.gmres), ("fgmres", Krylov.fgmres),
                    ("bicgstab", Krylov.bicgstab))
        @testset "$nm" begin
            x, st = f(J, -F; rtol = 1e-12, atol = 0.0, itmax = 8n)
            @test st.solved
            @test ext_relerr(x, exact) < 1e-6
            # the preconditioner goes straight in: Krylov.jl applies `N`
            # with mul!, which AbstractPreconditioner defines
            xp, stp = f(J, -F; N = P, rtol = 1e-12, atol = 0.0, itmax = 8n)
            @test stp.solved
            @test ext_relerr(xp, exact) < 1e-6
        end
    end

    # preconditioning must actually reduce the work, or the object is
    # plumbed in without doing anything
    _, s0 = Krylov.gmres(J, -F; rtol = 1e-10, atol = 0.0, itmax = 8n)
    _, s1 = Krylov.gmres(J, -F; N = P, rtol = 1e-10, atol = 0.0, itmax = 8n)
    @test s1.niter < s0.niter

    # a solve against the adjoint exercises the matrix-free vjp, to a
    # residual above the rounding its condition number, 5e4, leaves
    b = randn(n)
    x, st = Krylov.gmres(J', b; rtol = 1e-10, atol = 0.0, itmax = 8n)
    @test st.solved
    @test ext_relerr(x, transpose(Matrix(Jr)) \ b) < 1e-6
end

@testset "a Newton-Krylov loop in user code" begin
    # no assembled Jacobian anywhere in this test
    prob, circuit, defs = ext_problem(; assemble = false)
    @test isnothing(prob.jacobian)
    n = length(prob)
    u = zeros(n); F = JCX.hbresidual!(zeros(n), prob, u); r0 = norm(F)
    its = 0
    for k in 1:40
        norm(F) <= 1e-13*max(r0,1) && break
        J = JCX.JacobianOperator(prob, u)
        P = JCX.preconditioner(prob, u)
        d, st = Krylov.gmres(J, -F; N = P, rtol = 1e-10, atol = 0.0, itmax = 4n)
        st.solved || break
        u .+= d; JCX.hbresidual!(F, prob, u); its += 1
    end
    @test norm(F) <= 1e-13*max(r0,1)
    @test its < 15
    ref = JCX.hbnlsolve((2*pi*4.75001e9,), (8,),
        [(mode=(1,),port=1,current=0.00565e-6)], circuit, defs;
        keyedarrays = false, rtol = 1e-14)
    @test ref.solverinfo.converged
    urefc = vec(collect(ref.nodeflux))
    uref = JCX.complex_to_real!(zeros(prob.modelayout.rdim), urefc,
        prob.modelayout.isreal)
    @test ext_relerr(u[1:length(uref)], uref) < 1e-7
end

@testset "KrylovJL as the linear solver of the package's own loop" begin
    _, circuit, defs = ext_problem()
    wp = (2*pi*4.75001e9,); src = [(mode=(1,),port=1,current=0.00565e-6)]
    ref = JCX.hbnlsolve(wp, (8,), src, circuit, defs;
                        keyedarrays = false, rtol = 1e-14)
    @test ref.solverinfo.converged
    for m in (:gmres, :fgmres, :bicgstab)
        s = JCX.hbnlsolve(wp, (8,), src, circuit, defs; keyedarrays = false,
            rtol = 1e-14,
            method = NewtonKrylov(linearsolver = JCX.KrylovJL(m)))
        @test s.solverinfo.converged
        @test isapprox(s.nodeflux, ref.nodeflux; rtol = 1e-8)
    end
    # with the full Jacobian as the preconditioner, so that the extension's
    # preconditioned path runs
    s = JCX.hbnlsolve(wp, (8,), src, circuit, defs; keyedarrays = false,
        rtol = 1e-14, method = NewtonKrylov(preconditioner = FullJacobian(),
            linearsolver = JCX.KrylovJL(:gmres)))
    @test s.solverinfo.converged
    @test isapprox(s.nodeflux, ref.nodeflux; rtol = 1e-8)
    # a single precision iteration: the tolerances reach Krylov.jl in the
    # iteration's precision and the operators report it, so Krylov.jl
    # neither refuses the solve nor warns
    s32 = @test_logs min_level = Base.CoreLogging.Warn JCX.hbnlsolve(wp, (8,),
        src, circuit, defs; keyedarrays = false, method = NewtonKrylov(
            precision = Float32, linearsolver = JCX.KrylovJL(:gmres)))
    @test s32.solverinfo.converged
    # to what a single precision residual determines on this amplifier,
    # about 1e-4 of the solution, as with the package's own GMRES
    @test isapprox(s32.nodeflux, ref.nodeflux; rtol = 1e-3)
    # the residual a Krylov.jl solve reports is its final one, not the
    # right hand side: a solve cut short by its iteration limit has made
    # progress and says so
    prob, _, _ = ext_problem(; assemble = false)
    n = length(prob)
    u = 0.05 .* collect(range(-1, 1; length = n))
    F = JCX.hbresidual!(zeros(n), prob, u)
    J = JCX.JacobianOperator(prob, u)
    ws = JCX.GMRESWorkspace(zeros(n), 2)
    d = zeros(n)
    out = JCX.hblinearsolve!(JCX.KrylovJL(:gmres), d, J, F, ws, nothing;
        rtol = 1e-14, atol = 0.0, maxrestarts = 1)
    @test !out.converged
    @test 0 < out.residual < norm(F)
    # the Krylov.jl workspace is made at the first solve of a system and
    # kept for the next: a solve on a workspace of restart length 400
    # allocates a small part of the basis Krylov.jl holds for it
    nw = 2000
    Aw = sprandn(MersenneTwister(1), nw, nw, 5/nw) + 10I
    Fw = randn(MersenneTwister(2), nw)
    wsw = JCX.GMRESWorkspace(zeros(nw), 400)
    dw = zeros(nw)
    solvew() = JCX.hblinearsolve!(JCX.KrylovJL(:gmres), dw, Aw, Fw, wsw,
        nothing; rtol = 1e-10, atol = 0.0, maxrestarts = 1)
    @test solvew().converged
    @test Aw*dw ≈ Fw rtol = 1e-8
    solvew()
    # measured in a function: `@allocated` compiles the whole expression it
    # stands in, which here would be this testset
    allocations() = @allocated solvew()
    @test allocations() < 400*nw*sizeof(Float64)/10
    @test Aw*dw ≈ Fw rtol = 1e-8
end


@testset "structured preconditioner precision" begin
    _, circuit, defs = ext_problem()
    wp = (2*pi*4.75001e9,)
    sources = [(mode = (1,), port = 1, current = 0.00565e-6)]
    reference = JCX.hbnlsolve(wp, (8,), sources, circuit, defs;
        keyedarrays = false, rtol = 1e-14,
        method = Newton(factorization = JCX.KLUFactorization()))
    @test reference.solverinfo.converged
    for solver in (:gmres, :fgmres, :bicgstab)
        method = NewtonKrylov(
            preconditioner = FullJacobian(StructuredFactorization(precision = Float32)),
            linearsolver = JCX.KrylovJL(solver))
        result = JCX.hbnlsolve(wp, (8,), sources, circuit, defs;
            method, keyedarrays = false, rtol = 1e-14)
        @test result.solverinfo.converged
        @test eltype(result.nodeflux) === ComplexF64
        @test isapprox(result.nodeflux, reference.nodeflux; rtol = 1e-8)
    end
end

include(joinpath(@__DIR__, "symbolics.jl"))

# the methods of the extensions this suite loads capture no variable boxed
include(joinpath(@__DIR__, "..", "captures.jl"))

end
