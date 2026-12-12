# A device solve with CUDA.jl and without CUDSS.jl, in its own environment,
# which has no CUDSS: run by the GPU suite in a process of its own (see
# "a device solve without CUDSS.jl" there), or directly as
#
#     julia test/gpu/nocudss/runtests.jl
#
# The default pump preconditioner's structured factors need CUDA.jl alone;
# a device path which would factorize with cuDSS is refused before it is
# built, and a transient condition which would move to cuDSS ends the
# solve with its pivot's error.
import Pkg
Pkg.activate(@__DIR__)
let pkgpath = normpath(joinpath(@__DIR__, "..", "..", ".."))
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

using JosephsonCircuits, CUDA, Test, LinearAlgebra
const JC = JosephsonCircuits
CUDA.functional() || error("CUDA is not functional on this machine.")
isdefined(Main, :testchaincircuit) || include(joinpath(@__DIR__, "..", "..", "testcircuits.jl"))

@testset "a device solve without CUDSS.jl" begin
    @test !JC.cudssloaded()
    circuit, defs = testchaincircuit()
    w = (2*pi*5.0e9, 2*pi*1.19e9)
    src = [(mode = (1, 0), port = 1, current = 1.0e-6),
        (mode = (0, 1), port = 1, current = 0.5e-6)]
    kw = (; dc = true, odd = true, even = true, keyedarrays = false)
    dev(; k...) = hbnlsolve(w, (8, 4), src, circuit, defs; kw..., backend = CUDABackend(), k...)
    host = hbnlsolve(w, (8, 4), src, circuit, defs; kw...)
    # the default's structured factors of the full Jacobian
    rd = dev()
    @test rd.solverinfo.converged
    @test !last(rd.solverinfo.stages).memoryfallback
    @test norm(Array(rd.nodeflux) - host.nodeflux) <= 1e-8*norm(host.nodeflux)
    # cuDSS's factors, asked for or fallen back to where the structured
    # ones do not fit or the device runs out of memory for them, are refused
    d = dev(debugJacobian = true)
    plan = JC.PreconditionerPlan{typeof(d.Amatrixmodes),Nothing}(
        d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
        d.Nbranches, d.Nfreq, d.modelayout, d.Amatrixmodes, nothing, d.leading)
    @test first(JC.resolveautomatic(d.sys, plan, CUDABackend())) isa JC.FullJacobian
    @test first(JC.resolveautomatic(d.sys, plan, CUDABackend(); budget = 0)) isa JC.Clusters
    @test_throws ArgumentError JC.ModeCouplingPreconditioner(d.sys,
        d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
        d.Nbranches, d.Nfreq, d.modelayout; Amatrixmodes = d.Amatrixmodes,
        spec = JC.Automatic(), reserve = typemax(Int))
    @test_throws ArgumentError dev(method = NewtonKrylov(preconditioner = JC.Clusters()))
    JC.injectedallocationfailure[] = (:build, CUDA.OutOfGPUMemoryError(0))
    try
        @test_throws ArgumentError dev()
    finally
        JC.injectedallocationfailure[] = nothing
    end
    src1 = [(mode = (1,), port = 1, current = 2.0e-6)]
    @test_throws ArgumentError hbnlsolve((w[1],), (8,), src1, circuit, defs;
        backend = CUDABackend(), method = Newton())
    # the device sweep's default, the structured factors, needs CUDA.jl
    # alone, and cuDSS's, asked for, is refused before the pump is solved
    sweep(b; k...) = hbsolve(2pi*(4.5:0.5:5.5)*1e9, (w[1],), src1, (4,), (8,), circuit, defs;
        backend = b, keyedarrays = false, k...).linearized.S
    @test Array(sweep(CUDABackend())) ≈ sweep(JC.CPU()) rtol=1e-8
    @test_throws ArgumentError sweep(CUDABackend(); factorization = CUDSSFactorization())
end

@testset "a device sweep without CUDSS.jl solves the k = 1 circuit" begin
    # the node block perfectly coupled inductors leave singular in the
    # nested dissection order is delayed by the sweep's plan, so the
    # structured factors solve every frequency without cuDSS: no warning,
    # no NaN, the host's outputs
    c, wp, src, ws = testk1sweepcircuit()
    nl = hbnlsolve(wp, (6, 3), src, c; keyedarrays = false, dc = true, odd = true, even = true)
    sweep(; kw...) = hblinsolve(ws, c; nonlinear = nl, Nmodulationharmonics = (2, 2), keyedarrays = false, kw...)
    host = sweep(factorization = JC.KLUFactorization())
    dev = @test_logs sweep(backend = CUDABackend())
    @test maximum(abs.(Array(dev.S) .- host.S)) < 1e-12*maximum(abs.(host.S))
    @test maximum(abs.(Array(dev.QE) .- host.QE)) < 1e-12*maximum(abs.(host.QE))
    @test dev.solverinfo == JC.RefinementInfo()
end

@testset "a failed static pivot of the transient batch without CUDSS.jl" begin
    # the circuit of "a condition whose static pivot fails moves to cuDSS"
    # in the GPU suite: the first condition's initial stage matrix has a
    # zero pivot on the static sequence. The default batched LU steps the
    # other condition alone, and, unable to move the first to cuDSS, the
    # batch ends with that condition's pivot error.
    L0 = 1e-9
    circuit = Circuit([("J1", "a", "0", NonlinearInductor(L0, PolynomialCPR([1.0, 0.0, -1.0]))),
        ("La", "a", "b", Inductor(L0/2)), ("Lb", "b", "c", Inductor(1e-9)), ("C1", "c", "0", Capacitor(1e-12)),
        ("P1", "c", "0", Port(1))])
    base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
    make(a) = transientproblem(base; sources = [TransientSource(1, let a = a; t -> a*sinpi(2*5e9*t); end)])
    problems = [make(1e-7), make(2e-7)]
    states = [transientstate(problems[1]; flux = fill(JC.phi0, 3)), transientstate(problems[2])]
    solve(js) = transientsolve(problems[js], (0.0, 50e-12); dt = 1e-12, initialstate = states[js],
        backend = CUDABackend())
    alone = solve(2:2)
    @test alone.stats.recoveries == 0
    @test Array(alone[1].finalflux) ≈ transientsolve(problems[2], (0.0, 50e-12); dt = 1e-12,
        initialstate = states[2]).finalflux rtol=1e-9
    failed = try
        solve(1:2)
    catch e
        e
    end
    @test failed isa JC.TransientStepError && failed.cause == :pivot && failed.step == 0 && failed.conditions == [1]
    @test !isempty(sprint(showerror, failed))
end
