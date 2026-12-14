isdefined(Main, :testjpacircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))
isdefined(Main, :referencesolve) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))
using JosephsonCircuits
using JosephsonCircuits: FullJacobian
using LinearAlgebra
using SparseArrays
using Random
using Test

const JC = JosephsonCircuits
hbnlp_relerr(a, b) = norm(a - b)/max(norm(a), norm(b), eps())

# Three configurations covering the cases which behave differently. The
# dc+even case puts a self-conjugate mode in the layout; the two tone case
# is the only one with FCONJ conjugate symmetry slots, so the sign in the
# transposed forward map is exercised nowhere else.
# `padded = false` samples the nonlinearity on the retained grid itself
# rather than the default doubled grid; see the allocation testset.
function hbnlp_testproblems(; padded::Bool = true)
    circuit, defs = testjpacircuitnumeric()
    grid(N) = padded ? map(i -> 2i, N) : N
    # the entries are typed alike, so that neither building the list nor
    # reading an entry back infers the join of the problems' types, which
    # is costly
    entry(name, problem) = Pair{String,Any}(name, problem)
    return [
        entry("1 tone", JC.hbnonlinearproblem((2*pi*4.75001e9,), (8,),
            [(mode=(1,),port=1,current=0.02e-6)], circuit, defs;
            Nevaluationharmonics = grid((8,)))),
        entry("1 tone dc+even", JC.hbnonlinearproblem((2*pi*4.75001e9,), (6,),
            [(mode=(1,),port=1,current=0.02e-6)], circuit, defs;
            dc=true, even=true, Nevaluationharmonics = grid((6,)))),
        entry("2 tone", JC.hbnonlinearproblem((2*pi*4.65e9, 2*pi*4.85e9), (3,3),
            [(mode=(1,0),port=1,current=1e-8),(mode=(0,1),port=1,current=1e-8)],
            circuit, defs; Nevaluationharmonics = grid((3,3)))),
        # An asymmetric three tone grid with direct current and both mixing
        # orders: the harmonic counts differ per tone, so the strides of the
        # layout differ in every dimension, and its signal modes include ones
        # at negative physical frequency. The end to end design sensitivities
        # cover such a grid; these are the operators underneath them, whose
        # transposes and second and third derivatives nothing else samples
        # on more than two tones.
        entry("3 tone asymmetric dc", JC.hbnonlinearproblem(
            2*pi .* (4.75001e9, 1.17003e9, 0.63007e9), (2,1,1),
            [(mode=(1,0,0),port=1,current=1e-8),(mode=(0,1,0),port=1,current=5e-9),
             (mode=(0,0,1),port=1,current=3e-9),(mode=(0,0,0),port=1,current=1e-9)],
            circuit, defs; dc=true, even=true,
            Nevaluationharmonics = grid((2,1,1)))),
    ]
end

# built once; every testset sets its own point before reading anything
const HBNLP_PROBLEMS = hbnlp_testproblems()

@testset verbose=true "hbnonlinearproblem" begin

@testset "residual and jacobian-vector product" begin
    for (nm, prob) in HBNLP_PROBLEMS
        @testset "$nm" begin
            n = length(prob)
            u = 0.05 .* randn(n)
            Jr = copy(prob.jacobian); JC.hbjacobian!(Jr, prob, u)
            for _ in 1:3
                v = randn(n)
                @test hbnlp_relerr(JC.hbjvp!(zeros(n), prob, u, v), Jr*v) < 1e-12
            end
            # against central differences of the residual
            v = randn(n); v ./= norm(v); h = 1e-6*max(norm(u), 1)
            fd = (JC.hbresidual!(zeros(n), prob, u .+ h.*v) .-
                  JC.hbresidual!(zeros(n), prob, u .- h.*v))./(2h)
            @test hbnlp_relerr(JC.hbjvp!(zeros(n), prob, u, v), fd) < 1e-5
        end
    end
end

@testset "transposed product" begin
    for (nm, prob) in HBNLP_PROBLEMS
        @testset "$nm" begin
            n = length(prob)
            u = 0.05 .* randn(n)
            Jr = copy(prob.jacobian); JC.hbjacobian!(Jr, prob, u)
            for _ in 1:3
                v = randn(n); w = randn(n)
                Jtw = JC.hbvjp!(zeros(n), prob, u, w)
                @test hbnlp_relerr(Jtw, transpose(Jr)*w) < 1e-10
                # the adjoint identity, which catches a transpose that is
                # self consistent but wrong
                Jv = JC.hbjvp!(zeros(n), prob, u, v)
                @test isapprox(dot(w, Jv), dot(Jtw, v); rtol = 1e-10)
            end
        end
    end
end

@testset "transposed product: the conjugate multiplicity is load bearing" begin
    # The adjoint of the unnormalized inverse real transform is not the
    # forward transform: a stored bin whose conjugate partner is not also
    # stored represents two harmonics and is counted twice. Getting this
    # wrong gives a vjp which is right on self-conjugate modes and wrong by
    # a factor of two elsewhere, so the test must fail when it is removed.
    _, prob = HBNLP_PROBLEMS[3]          # two tone, has FCONJ slots
    n = length(prob)
    u = 0.05 .* randn(n); w = randn(n)
    Jr = copy(prob.jacobian); JC.hbjacobian!(Jr, prob, u)
    ref = transpose(Jr)*w
    @test hbnlp_relerr(JC.hbvjp!(zeros(n), prob, u, w), ref) < 1e-10

    tp = prob.tplan
    saved = copy(tp.gtscale)
    fill!(tp.gtscale, 1.0)
    @test hbnlp_relerr(JC.hbvjp!(zeros(n), prob, u, w), ref) > 1e-3
    copyto!(tp.gtscale, saved)
    @test hbnlp_relerr(JC.hbvjp!(zeros(n), prob, u, w), ref) < 1e-10
end

@testset "vectors of another length are refused" begin
    # the harmonic system indexes without bounds checks, so a vector of the
    # wrong length is refused at the entry point, before it is read
    nm, prob = HBNLP_PROBLEMS[1]
    n = length(prob)
    u = zeros(n)
    for x in (zeros(n - 1), zeros(n + 1))
        @test_throws DimensionMismatch JC.hbresidual!(x, prob, u)
        @test_throws DimensionMismatch JC.hbresidual!(zeros(n), prob, x)
        @test_throws DimensionMismatch JC.hbjvp!(zeros(n), prob, u, x)
        @test_throws DimensionMismatch JC.hbvjp!(x, prob, u, zeros(n))
        @test_throws DimensionMismatch mul!(x, JC.JacobianOperator(prob, u), zeros(n))
        @test_throws DimensionMismatch ldiv!(x, JC.preconditioner(prob, u), zeros(n))
        @test_throws DimensionMismatch JC.hbd2F!(zeros(n), prob, u, x, zeros(n))
        @test_throws DimensionMismatch JC.hbd3F!(zeros(n), prob, u, zeros(n), zeros(n), x)
        @test_throws DimensionMismatch JC.hbdFdp!(x, prob)
    end
end

@testset "the operator's point is frozen" begin
    # an operator built at one point keeps evaluating there after the
    # problem's point has moved: a residual elsewhere, or a second
    # operator, in between
    _, prob = HBNLP_PROBLEMS[1]
    n = length(prob)
    u1 = 0.05 .* randn(n); u2 = 0.05 .* randn(n)
    J1 = JC.JacobianOperator(prob, u1)
    Jr1 = copy(prob.jacobian); JC.hbjacobian!(Jr1, prob, u1)
    Jr2 = copy(prob.jacobian); JC.hbjacobian!(Jr2, prob, u2)
    J2 = JC.JacobianOperator(prob, u2)
    v = randn(n)
    @test hbnlp_relerr(mul!(zeros(n), J1, v), Jr1*v) < 1e-12
    @test hbnlp_relerr(mul!(zeros(n), J2, v), Jr2*v) < 1e-12
    JC.hbresidual!(zeros(n), prob, u2)
    @test hbnlp_relerr(mul!(zeros(n), J1, v), Jr1*v) < 1e-12
    @test hbnlp_relerr(mul!(zeros(n), transpose(J1), v), transpose(Jr1)*v) < 1e-10
    # which leaves the point where the operator set it
    stamp = prob.pointstamp[]
    @test hbnlp_relerr(mul!(zeros(n), transpose(J1), v), transpose(Jr1)*v) < 1e-10
    @test prob.pointstamp[] == stamp
    @test hbnlp_relerr(mul!(zeros(n), J2, v), Jr2*v) < 1e-12
    # a preconditioner built or updated elsewhere moves the point too
    P = JC.preconditioner(prob, u2)
    @test hbnlp_relerr(mul!(zeros(n), J1, v), Jr1*v) < 1e-12
    JC.updatepreconditioner!(P, u2)
    @test hbnlp_relerr(mul!(zeros(n), J1, v), Jr1*v) < 1e-12
end

@testset "a circuit without junctions" begin
    # no slots, an empty Josephson output: the transposed product must
    # not launch the junction kernel (which read past its pointer array
    # under bounds checking) and must still carry the linear term
    circuit = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(1e-13)),
        ("L1", "2", "0", Inductor(1e-9)), ("C2", "2", "0", Capacitor(1e-12))])
    prob = JC.hbnonlinearproblem((2*pi*1e9,), (2,),
        [(mode=(1,),port=1,current=1e-8)], circuit, Dict())
    n = length(prob)
    u = 0.05 .* randn(n)
    Jr = copy(prob.jacobian); JC.hbjacobian!(Jr, prob, u)
    for _ in 1:3
        v = randn(n); w = randn(n)
        Jtw = JC.hbvjp!(zeros(n), prob, u, w)
        @test hbnlp_relerr(Jtw, transpose(Jr)*w) < 1e-10
        @test hbnlp_relerr(JC.hbjvp!(zeros(n), prob, u, v), Jr*v) < 1e-12
    end
end

@testset "second and third derivatives" begin
    for (nm, prob) in HBNLP_PROBLEMS
        @testset "$nm" begin
            n = length(prob)
            u = 0.05 .* randn(n)
            v = randn(n); w = randn(n); z = randn(n)./sqrt(n)
            # symmetric in its directions
            @test hbnlp_relerr(JC.hbd2F!(zeros(n), prob, u, v, w),
                         JC.hbd2F!(zeros(n), prob, u, w, v)) < 1e-12
            a = JC.hbd3F!(zeros(n), prob, u, v, w, z)
            @test hbnlp_relerr(a, JC.hbd3F!(zeros(n), prob, u, z, v, w)) < 1e-12
            @test hbnlp_relerr(a, JC.hbd3F!(zeros(n), prob, u, w, z, v)) < 1e-12
            # d2F against central differences of the product, d3F of d2F
            zh = z./norm(z); h = 1e-6*max(norm(u), 1)
            fd2 = (JC.hbjvp!(zeros(n), prob, u .+ h.*zh, v) .-
                   JC.hbjvp!(zeros(n), prob, u .- h.*zh, v))./(2h)
            @test hbnlp_relerr(JC.hbd2F!(zeros(n), prob, u, v, zh), fd2) < 1e-5
            fd3 = (JC.hbd2F!(zeros(n), prob, u .+ h.*zh, v, w) .-
                   JC.hbd2F!(zeros(n), prob, u .- h.*zh, v, w))./(2h)
            @test hbnlp_relerr(JC.hbd3F!(zeros(n), prob, u, v, w, zh), fd3) < 1e-4
        end
    end
end

@testset "drive scaling and its derivative" begin
    for (nm, prob) in HBNLP_PROBLEMS
        @testset "$nm" begin
            n = length(prob)
            u = 0.05 .* randn(n)
            # dF/ds is exactly -b, so it does not depend on u
            dp = JC.hbdFdp!(zeros(n), prob)
            hs = 1e-6
            fd = (JC.drivenresidual!(zeros(n), prob, u, 1.0+hs) .-
                  JC.drivenresidual!(zeros(n), prob, u, 1.0-hs))./(2hs)
            @test hbnlp_relerr(dp, fd) < 1e-6
            @test hbnlp_relerr(dp, JC.hbdFdp!(zeros(n), prob)) < 1e-14
            # zero drive: the residual is purely the undriven system, so the
            # zero state is a solution
            JC.setdrive!(prob, 0)
            @test norm(JC.hbresidual!(zeros(n), prob, zeros(n))) < 1e-14
            # and the scale is relative, so 1 restores what was built
            JC.setdrive!(prob, 1)
            F1 = JC.hbresidual!(zeros(n), prob, u)
            JC.setdrive!(prob, 0.5); JC.setdrive!(prob, 1)
            @test hbnlp_relerr(JC.hbresidual!(zeros(n), prob, u), F1) < 1e-14
            # the residual is affine in the drive scale
            JC.setdrive!(prob, 1)
            Fa = JC.hbresidual!(zeros(n), prob, u)
            JC.setdrive!(prob, 3)
            Fb = JC.hbresidual!(zeros(n), prob, u)
            @test hbnlp_relerr(Fb .- Fa, 2 .* dp) < 1e-12
            JC.setdrive!(prob, 1)
        end
    end
    # a single precision problem has the double precision one's drive
    # derivative, to its precision
    c = Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)),
        (:j, 1, 0, JosephsonJunction(1e-9))])
    problem(T) = JC.hbnonlinearproblem((2pi*4.8e9,), (2,), [(mode = (1,), port = 1, current = 0.1e-6)], c;
        method = NewtonKrylov(precision = T))
    p64, p32 = problem(Float64), problem(Float32)
    @test hbnlp_relerr(JC.hbdFdp!(zeros(length(p32)), p32), JC.hbdFdp!(zeros(length(p64)), p64)) < 1e-6
end

@testset "JacobianOperator" begin
    _, prob = HBNLP_PROBLEMS[1]
    n = length(prob)
    u = 0.05 .* randn(n); v = randn(n); w = randn(n)
    Jr = copy(prob.jacobian); JC.hbjacobian!(Jr, prob, u)
    J = JC.JacobianOperator(prob, u)
    @test size(J) == (n, n)
    @test size(J, 1) == n
    @test eltype(J) == Float64
    @test hbnlp_relerr(J*v, Jr*v) < 1e-12
    @test hbnlp_relerr(mul!(zeros(n), J, v), Jr*v) < 1e-12
    @test hbnlp_relerr(J'*w, transpose(Jr)*w) < 1e-10
    @test hbnlp_relerr(transpose(J)*w, transpose(Jr)*w) < 1e-10
    # the five argument form
    y = ones(n)
    mul!(y, J, v, 2.0, 3.0)
    @test hbnlp_relerr(y, 2 .* (Jr*v) .+ 3 .* ones(n)) < 1e-12
    # a zero beta does not read the destination, and the transposed
    # products take the same form
    @test hbnlp_relerr(mul!(fill(NaN, n), J, v, 2.0, 0.0), 2 .* (Jr*v)) < 1e-12
    for Jt in (J', transpose(J))
        @test hbnlp_relerr(mul!(fill(NaN, n), Jt, w, 2.0, 0.0), 2 .* (transpose(Jr)*w)) < 1e-10
        y = ones(n)
        @test hbnlp_relerr(mul!(y, Jt, w, 2.0, 3.0), 2 .* (transpose(Jr)*w) .+ 3) < 1e-10
    end
    # the operator keeps its point when the caller moves `u` in place and
    # something else then moves the problem
    u .*= 2
    JC.hbresidual!(zeros(n), prob, u)
    @test hbnlp_relerr(J*v, Jr*v) < 1e-12
end

@testset "matrix-free construction skips the Jacobian" begin
    circuit, defs = testjpacircuitnumeric()
    args = ((2*pi*4.75001e9,), (8,), [(mode=(1,),port=1,current=0.02e-6)],
            circuit, defs)
    # a continuation has no single system to hand out
    @test_throws ArgumentError JC.hbnonlinearproblem(args...; method = Staged())
    pf = JC.hbnonlinearproblem(args...; assemblejacobian = false)
    pa = JC.hbnonlinearproblem(args...; assemblejacobian = true)
    @test isnothing(pf.jacobian)
    # nor the tables of the mode pairs, which only an assembly reads
    maps = (pf.parts.Amatrixindicesaliased, pf.parts.Amatrixconjindices)
    @test all(a -> a isa JC.FourierPairMap && isnothing(a.dense), maps)
    @test isnothing(pf.sys.realjacobianplan)
    direct = JC.hbnonlinearproblem(args...; method = Newton(), assemblejacobian = false)
    @test isnothing(direct.sys.realjacobianplan)
    @test !isnothing(pa.jacobian)
    # the products are the same either way
    n = length(pf); u = 0.05 .* randn(n); v = randn(n)
    @test hbnlp_relerr(JC.hbjvp!(zeros(n), pf, u, v),
                 JC.hbjvp!(zeros(n), pa, u, v)) < 1e-14
    @test all(a -> isnothing(a.dense), maps)
    # the transposed product needs no assembled Jacobian either
    w = randn(n)
    @test hbnlp_relerr(JC.hbvjp!(zeros(n), pf, u, w),
                 JC.hbvjp!(zeros(n), pa, u, w)) < 1e-14
end

@testset "a matrix-free problem takes memory in proportion to its modes" begin
    # A problem which is never assembled holds nothing per pair of modes,
    # and neither does its mode diagonal preconditioner: twice the modes
    # take about twice the bytes, where a table of the pairs takes four
    # times. Measured inside functions, as below.
    circuit, defs = testjpacircuitnumeric()
    problem(n) = JC.hbnonlinearproblem((2*pi*4.75001e9,), (n,),
        [(mode=(1,),port=1,current=0.02e-6)], circuit, defs;
        assemblejacobian = false)
    problembytes(n) = (problem(n); @allocated problem(n))
    @test problembytes(2048) < 2.5*problembytes(1024)
    function diagonalbytes(n)
        p = problem(n); u = zeros(length(p))
        JC.preconditioner(p, u)
        return @allocated JC.preconditioner(p, u)
    end
    @test diagonalbytes(2048) < 2.5*diagonalbytes(1024)
end

@testset "the products do not allocate" begin
    # The matrix-free products run inside the innermost Krylov loop, so an
    # allocation there is paid once per Jacobian application. `@allocated`
    # inside a testset closure measures boxing of captured variables rather
    # than the callee, so the measurement has to happen inside a function.
    function jvpallocs(prob, u, v)
        y = zeros(length(u)); JC.hbjvp!(y, prob, u, v)
        return @allocated JC.hbjvp!(y, prob, u, v)
    end
    function vjpallocs(prob, u, w)
        y = zeros(length(u)); JC.hbvjp!(y, prob, u, w)
        return @allocated JC.hbvjp!(y, prob, u, w)
    end
    # The KernelAbstractions CPU backend spawns one task per thread when a
    # launch spans more than one workgroup of 64 items, a few kilobytes per
    # launch which is not the plan's doing. The unpadded grids keep every
    # launch inside one workgroup, so what is measured is the plan itself.
    for (nm, prob) in hbnlp_testproblems(; padded = false)
        @testset "$nm" begin
            n = length(prob)
            u = 0.05 .* randn(n); v = randn(n); w = randn(n)
            @test jvpallocs(prob, u, v) == 0
            @test vjpallocs(prob, u, w) == 0
        end
    end
end

@testset "sparsity is a function of the structure, not the state" begin
    # Everything downstream -- assembly plans, cached symbolic
    # factorizations, preallocated workspaces -- assumes the pattern of the
    # assembled Jacobian is fixed. If it ever moves, those are silently
    # invalid rather than wrong in a way that throws.
    for (nm, prob) in HBNLP_PROBLEMS
        @testset "$nm" begin
            n = length(prob)
            J = copy(prob.jacobian)
            JC.hbjacobian!(J, prob, zeros(n))
            colptr = copy(J.colptr); rowval = copy(J.rowval); nz = nnz(J)
            for scale in (1e-9, 1e-3, 0.5)
                JC.hbjacobian!(J, prob, scale .* randn(n))
                @test J.colptr == colptr
                @test J.rowval == rowval
                @test nnz(J) == nz
            end
            # and under a change of drive, which only touches the source
            for s in (0.0, 0.5, 3.0)
                JC.setdrive!(prob, s)
                JC.hbjacobian!(J, prob, 0.05 .* randn(n))
                @test J.colptr == colptr
                @test nnz(J) == nz
            end
            JC.setdrive!(prob, 1)
        end
    end
end

@testset "preconditioner calling conventions" begin
    # The ecosystem disagrees: LinearSolve.jl calls the three argument
    # `ldiv!`, IterativeSolvers.jl the two argument in-place form (on a
    # view), Krylov.jl and KrylovKit `mul!`. All must agree.
    _, prob = HBNLP_PROBLEMS[1]
    n = length(prob)
    u = zeros(n)
    P = JC.preconditioner(prob, u)
    @test size(P) == (n, n)
    @test eltype(P) == Float64
    r = randn(n)
    z3 = ldiv!(zeros(n), P, r)
    @test hbnlp_relerr(copy(r) |> x -> (ldiv!(P, x); x), z3) < 1e-14
    @test hbnlp_relerr(mul!(zeros(n), P, r), z3) < 1e-14
    @test hbnlp_relerr(P \ r, z3) < 1e-14
    # in place on a view, which is what IterativeSolvers.jl hands it
    M = zeros(n, 2); M[:,1] .= r
    ldiv!(P, view(M, :, 1))
    @test hbnlp_relerr(M[:,1], z3) < 1e-14
    # a preconditioner which did nothing would pass everything above, so
    # check it actually improves the conditioning
    Jr = copy(prob.jacobian); JC.hbjacobian!(Jr, prob, u)
    PJ = reduce(hcat, [ldiv!(zeros(n), P, Vector(Jr[:,j])) for j in 1:n])
    @test cond(PJ) < cond(Matrix(Jr))
end

@testset "solver protocol" begin
    circuit, defs = testjpacircuitnumeric()
    wp = (2*pi*4.75001e9,); src = [(mode=(1,),port=1,current=0.00565e-6)]
    @test JC.NewtonKrylov() isa JC.AbstractHBNonlinearSolver
    @test JC.Newton() isa JC.AbstractHBNonlinearSolver
    # the definitions are optional for a circuit whose values are numbers
    @test JC.hbnonlinearproblem(wp, (8,), src, circuit).u0 ==
        JC.hbnonlinearproblem(wp, (8,), src, circuit, defs).u0

    ref = JC.hbnlsolve(wp, (8,), src, circuit, defs;
                       keyedarrays=false, rtol=1e-14)
    @test ref.solverinfo.converged
    s = JC.hbnlsolve(wp, (8,), src, circuit, defs;
                     keyedarrays=false, rtol=1e-14, method=JC.Newton())
    @test s.solverinfo.converged
    @test isapprox(s.nodeflux, ref.nodeflux; rtol=1e-8)

    # a caller supplied solver, using only the public substrate
    root = Ref{Vector{Float64}}()
    ext = JC.ExternalSolver() do prob, u0
        u = copy(u0); F = similar(u)
        root[] = u
        JC.hbresidual!(F, prob, u); r0 = norm(F)
        Jm = copy(prob.jacobian)
        for k in 1:60
            norm(F) <= 1e-13*max(r0,1) && return (u, true)
            JC.hbjacobian!(Jm, prob, u)
            u .-= referencesolve(Jm, F)
            JC.hbresidual!(F, prob, u)
        end
        return (u, norm(F) <= 1e-13*max(r0,1))
    end
    s = JC.hbnlsolve(wp, (8,), src, circuit, defs;
                     keyedarrays=false, method=ext)
    @test s.solverinfo.converged
    @test isapprox(s.nodeflux, ref.nodeflux; rtol=1e-8)
    # the array it returned is the caller's, and stays at its point
    moved = root[] .* (1 + 1e-9)
    kept = copy(moved)
    s = JC.hbnlsolve(wp, (8,), src, circuit, defs; keyedarrays=false,
                     method=JC.ExternalSolver((prob, u0) -> (moved, true)))
    @test s.solverinfo.converged
    @test moved == kept

    # the documented loop: the preconditioner built once and updated at
    # each point, to the tolerance the problem carries; with the full
    # Jacobian its solve is the Newton step
    looped = JC.ExternalSolver() do prob, u0
        u = copy(u0); F = similar(u)
        JC.hbresidual!(F, prob, u)
        P = JC.preconditioner(prob, u; spec = FullJacobian())
        for k in 1:40
            norm(F) <= prob.atol && return (u, true)
            u .-= P \ F
            JC.hbresidual!(F, prob, u)
            JC.updatepreconditioner!(P, u)
        end
        return (u, norm(F) <= prob.atol)
    end
    s = JC.hbnlsolve(wp, (8,), src, circuit, defs; keyedarrays = false,
        method = looped, rtol = 1e-12)
    @test s.solverinfo.converged
    @test isapprox(s.nodeflux, ref.nodeflux; rtol = 1e-8)
    # a solver claiming a root it has not reached is held to the tolerance,
    # and the record reports where it started and where it stopped
    twosteps = JC.ExternalSolver() do prob, u0
        u = copy(u0); F = similar(u); J = copy(prob.jacobian)
        for _ in 1:2
            JC.hbresidual!(F, prob, u); JC.hbjacobian!(J, prob, u)
            u .-= referencesolve(J, F)
        end
        return (u, true)
    end
    t = @test_logs (:warn,) JC.hbnlsolve(wp, (8,), src, circuit, defs;
        keyedarrays = false, method = twosteps, rtol = 1e-12)
    @test !t.solverinfo.converged
    @test t.solverinfo.stages[end].reason === :external
    @test t.solverinfo.finalresidual < t.solverinfo.initialresidual
    # and so is one which leaves the drive scaled, as a continuation
    # stepper stopped part of the way does: its root is held to the
    # problem at the drive asked for
    halfway = JC.ExternalSolver() do prob, u0
        u = copy(u0); F = similar(u); J = copy(prob.jacobian)
        JC.setdrive!(prob, 0.5)
        for _ in 1:30
            JC.hbresidual!(F, prob, u)
            norm(F) < 1e-12 && break
            JC.hbjacobian!(J, prob, u)
            u .-= referencesolve(J, F)
        end
        return (u, true)
    end
    h = @test_logs (:warn,) JC.hbnlsolve(wp, (8,), src, circuit, defs;
        keyedarrays = false, method = halfway)
    @test !h.solverinfo.converged
    # a solver which stops where the residual meets the tolerance is held
    # to the verdict of every solve: a junction biased past its critical
    # current has no operating point, and the point a plain Newton
    # iteration brings below the tolerance, the residual a quarter a step
    # and the correction a half, is refused; below it the root is accepted
    Lj = 1000e-12
    biased(Ib) = Circuit([:p1 => Port(1; Z0 = 50.0), :l => Inductor(1e-9),
        :jj => JosephsonJunction(Lj), :c2 => Capacitor(1000e-15),
        :ib => CurrentSource(Ib)],
        [((:p1, 1), (:l, 1)), ((:l, 2), (:jj, 1), (:c2, 1), (:ib, 2)),
         ((:jj, 2), (:c2, 2), (:p1, 2), (:ib, 1), Ground)])
    plain = JC.ExternalSolver() do prob, u0
        u = copy(u0); F = similar(u); J = copy(prob.jacobian)
        JC.hbresidual!(F, prob, u)
        for _ in 1:60
            norm(F) <= prob.atol && return (u, true)
            JC.hbjacobian!(J, prob, u)
            u .-= referencesolve(J, F)
            JC.hbresidual!(F, prob, u)
        end
        return (u, false)
    end
    held(d) = JC.hbnlsolve((2*pi*4e9,), (2,), [(mode = (1,), port = 1,
        current = 1e-12)], biased((1 + d)*LjtoIc(Lj)); dc = true, odd = true,
        even = true, keyedarrays = false, method = plain,
        warnnotconverged = false).solverinfo
    past = held(1e-10)
    @test !past.converged && past.stages[end].reason === :external
    @test held(-1e-3).converged
end

end

@testset "three tones, two of them commensurate" begin
    # the refusal of two retained modes at one frequency holds for any
    # number of tones: of three, the first and the third are commensurate
    # and the second is not, so (3,0,0) and (0,0,1) are one frequency; the
    # incommensurate three tone problem above is accepted, and so is this
    # one once the harmonics retained hold no such pair
    circuit, defs = testjpacircuitnumeric()
    w = 2*pi*4.75e9
    sources = [(mode=(1,0,0),port=1,current=1e-8), (mode=(0,1,0),port=1,current=5e-9),
        (mode=(0,0,1),port=1,current=3e-9)]
    three(Nharmonics) = JC.hbnonlinearproblem((w, sqrt(2)*w, 3*w), Nharmonics,
        sources, circuit, defs; Nevaluationharmonics = map(i -> 2i, Nharmonics))
    message = try three((3,1,1)) catch e; sprint(showerror, e) end
    @test occursin("(3, 0, -1)", message)
    @test three((1,1,1)) isa JC.HBNonlinearProblem
end

# The augmented problem: with an explicit direct current block the system
# posed is not the harmonic one, and the whole derivative surface has to be
# the augmented system's or a caller ends up differentiating a different
# problem from the one that was solved. Every derivative below is checked
# against something independent -- the assembled Jacobian, its transpose, or
# a finite difference of the derivative one order below.
@testset verbose=true "the direct current augmented problem" begin
    circuit = Circuit(
        [:p1 => Port(1; Z0 = 50.0), :cc => Capacitor(100e-15),
         :jj => JosephsonJunction(1000e-12), :cj => Capacitor(1000e-15)],
        [[(:p1,1),(:cc,1)], [(:cc,2),(:jj,1),(:cj,1)],
         [(:p1,2),(:jj,2),(:cj,2), Ground]])
    src = [(mode = (1,), port = 1, current = 1.2e-6),
           (mode = (0,), port = 1, current = 1.0e-7)]
    wp = (2*pi*4.75e9,)
    kw = (; dc = true, odd = true, even = true)

    prob = JC.hbnonlinearproblem(wp, (4,), src, circuit, Dict{Any,Any}();
        kw...)
    @test JC.isaugmented(prob)
    L = prob.augmentation.work.layout
    @test length(prob) == JC.canonicaldim(L)
    @test L.nvdc > 0

    n = length(prob)
    u = randn(n); v = randn(n); w = randn(n); z = randn(n)

    J = JC.hbjacobian!(copy(prob.jacobian), prob, u)
    Jv = zeros(n); JC.hbjvp!(Jv, prob, u, v)
    @test isapprox(J*v, Jv; rtol = 1e-12)

    Jt = zeros(n); JC.hbvjp!(Jt, prob, u, z)
    @test isapprox(transpose(Matrix(J))*z, Jt; rtol = 1e-12)

    # the operator sets its point once and must agree with the assembled one
    Jop = JC.JacobianOperator(prob, u)
    @test size(Jop) == (n, n)
    @test isapprox(Jop*v, J*v; rtol = 1e-12)
    @test isapprox(transpose(Jop)*z, Jt; rtol = 1e-12)
    # and keeps its point when a preconditioner is built or updated at
    # another, which sets the point of the system under the block
    Pw = JC.preconditioner(prob, w)
    @test isapprox(Jop*v, J*v; rtol = 1e-12)
    JC.updatepreconditioner!(Pw, z)
    @test isapprox(Jop*v, J*v; rtol = 1e-12)

    # the preconditioner is the canonical wrapper, and with every mode
    # coupling, the direct current block solved exactly beside it, it
    # inverts the canonical Jacobian
    pc = JC.preconditioner(prob, u; spec = FullJacobian())
    y = similar(v); ldiv!(y, pc, J*v)
    @test hbnlp_relerr(y, v) < 1e-8

    # the residual against the product, and the higher derivatives against
    # finite differences of the one below
    h = 1e-6
    F0 = zeros(n); JC.hbresidual!(F0, prob, u)
    F1 = zeros(n); JC.hbresidual!(F1, prob, u .+ h.*v)
    @test hbnlp_relerr((F1 .- F0)./h, Jv) < 1e-5

    d2 = zeros(n); JC.hbd2F!(d2, prob, u, v, w)
    a0 = zeros(n); JC.hbjvp!(a0, prob, u, v)
    a1 = zeros(n); JC.hbjvp!(a1, prob, u .+ h.*w, v)
    @test hbnlp_relerr((a1 .- a0)./h, d2) < 1e-4

    d3 = zeros(n); JC.hbd3F!(d3, prob, u, v, w, z)
    b0 = zeros(n); JC.hbd2F!(b0, prob, u, v, w)
    b1 = zeros(n); JC.hbd2F!(b1, prob, u .+ h.*z, v, w)
    @test hbnlp_relerr((b1 .- b0)./h, d3) < 1e-4

    # the drive derivative is exact, and the direct current injection moves
    # with the drive rather than staying at the scale it was built with
    dp = zeros(n); JC.setdrive!(prob, 1.0); JC.hbdFdp!(dp, prob)
    g1 = zeros(n); JC.drivenresidual!(g1, prob, u, 1.0 + h)
    g0 = zeros(n); JC.drivenresidual!(g0, prob, u, 1.0)
    @test hbnlp_relerr((g1 .- g0)./h, dp) < 1e-6
    JC.setdrive!(prob, 1.0)

    # and an external solver driving the augmented problem reaches the point
    # the internal one does
    @testset "an external solver sees the augmented system" begin
        ext = JC.ExternalSolver() do p, u0
            u = copy(u0); F = similar(u)
            JC.hbresidual!(F, p, u); r0 = norm(F)
            Jm = copy(p.jacobian)
            for k in 1:60
                norm(F) <= 1e-13*max(r0,1) && return (u, true)
                JC.hbjacobian!(Jm, p, u)
                u .-= referencesolve(Jm, F)
                JC.hbresidual!(F, p, u)
            end
            return (u, norm(F) <= 1e-13*max(r0,1))
        end
        a = JC.hbnlsolve(wp, (4,), src, circuit, Dict{Any,Any}();
            kw..., keyedarrays = false, method = ext)
        b = JC.hbnlsolve(wp, (4,), src, circuit, Dict{Any,Any}();
            kw..., keyedarrays = false, method = Newton(), rtol = 1e-13)
        @test a.solverinfo.converged
        @test isapprox(a.dcnodevoltage, b.dcnodevoltage; rtol = 1e-8)
        @test maximum(abs, a.S .- b.S) < 1e-10
        # the node fluxes differ by whole flux quanta, which is the additive
        # static gauge and not a different state
        turns = (a.nodeflux .- b.nodeflux) ./ (2*pi)
        @test all(x -> isapprox(x, round(real(x)); atol = 1e-8), turns)
    end
end

@testset "an external solver's state is held to the tolerance in the problem's precision" begin
    # a DC inductor and the same candidate phase returned as Float32,
    # Float16 and Float64: its residual, the current balance phi/L - b, is
    # measured in double precision whatever the container, and misses
    # `atol` in each
    L = 3.0
    lin = Circuit([(:p, 1, 0, Port(1; Z0 = 1.0)), (:l, 1, 0, Inductor(L))])
    b = Float64(Float32(1/L))
    drive = [(mode = (0,), port = 1, current = b*JosephsonCircuits.phi0)]
    solve(U) = hbnlsolve((1.0,), (0,), drive, lin; dc = true,
        method = JosephsonCircuits.ExternalSolver((p, u0) -> (U[one(U)], true)),
        keyedarrays = false, rtol = 1e-12, warnnotconverged = false).solverinfo
    reference = solve(Float64)
    @test !reference.converged
    @test isapprox(reference.finalresidual, abs(1/L - b); rtol = 1e-6)
    for U in (Float32, Float16)
        s = solve(U)
        @test s.converged == reference.converged
        @test s.finalresidual == reference.finalresidual
    end
end
