# The GPU test suite. Deliberately NOT part of `Pkg.test`: CUDA and CUDSS
# live in this directory's own environment so the main test suite carries
# no resolve or precompile cost for them. Run it directly on a machine
# with a CUDA device:
#
#     julia test/gpu/runtests.jl
#
# The script activates its own environment, develops the package into it
# on first run, and instantiates; afterwards it is a plain test run. It
# errors immediately if CUDA is not functional rather than silently
# testing nothing.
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

using JosephsonCircuits, CUDA, CUDSS, Test, LinearAlgebra
using JosephsonCircuits: Clusters, CouplingMask, FullJacobian
CUDA.functional() || error("CUDA is not functional on this machine; the GPU test suite needs a working CUDA device.")

isdefined(Main, :testjpacircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))
isdefined(Main, :sparse_complex_to_real) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))
# the I/Q and quantum test functions, taking the backend; the constant keeps
# their files from running their CPU suites here
const TRANSIENTBACKENDTESTS = true
include(joinpath(@__DIR__, "..", "transient", "iq.jl"))
include(joinpath(@__DIR__, "..", "transient", "quantum.jl"))

# the host bytes a call of `f` allocates, compiled first
hostbytes(f) = (f(); @allocated f())

# a linear solver which solves as GMRES the systems of fewer than `n`
# unknowns and throws at the first of `n` or more, recording the largest it
# solved: an error injected after the preconditioner's factors exist
struct FailingSolve <: JosephsonCircuits.AbstractHBLinearSolver
    n::Int
    largest::Base.RefValue{Int}
end
FailingSolve(n) = FailingSolve(n, Ref(0))
function JosephsonCircuits.hblinearsolve!(ls::FailingSolve, deltax, jvp!, F,
        args...; kwargs...)
    length(F) >= ls.n && error("injected failure")
    ls.largest[] = max(ls.largest[], length(F))
    return JosephsonCircuits.hblinearsolve!(JosephsonCircuits.GMRES(), deltax,
        jvp!, F, args...; kwargs...)
end
# a direct factorization which factorizes with cuDSS and throws at its first
# refactorization: an error injected after a Newton solve's factors exist
struct FailingRefactorization <: JosephsonCircuits.AbstractFactorization end
JosephsonCircuits.factorize(::FailingRefactorization, A; kwargs...) =
    JosephsonCircuits.factorize(CUDSSFactorization(), A; kwargs...)
JosephsonCircuits.refactorize!(::FailingRefactorization, F, A) =
    error("injected failure")

# The extensions ran their device workload when they precompiled with this
# session's device (Julia 1.12 and later): a fresh process which repeats it
# compiles at run time only the few methods of the package its images do
# not hold, against about three hundred when the extensions precompiled
# without a device.
@testset "the extensions' device workload" begin
    cudaext = Base.get_extension(JosephsonCircuits, :JosephsonCircuitsCUDAExt)
    cudssext = Base.get_extension(JosephsonCircuits, :JosephsonCircuitsCUDSSExt)
    if VERSION >= v"1.12" && JosephsonCircuits.PrecompileTools.workload_enabled(JosephsonCircuits)
        @test cudaext.WORKLOADTARGET == cudaext.computecapability(CUDA.device())
        @test cudssext.WORKLOADRAN
        trace = tempname()
        code = "using JosephsonCircuits, CUDA, CUDSS; " *
            "foreach(e -> Base.get_extension(JosephsonCircuits, e).deviceworkload(), " *
            "(:JosephsonCircuitsCUDAExt, :JosephsonCircuitsCUDSSExt))"
        run(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) --trace-compile=$trace -e $code`)
        compiled = filter(l -> occursin("JosephsonCircuits.", l), readlines(trace))
        @test length(compiled) < 20
        rm(trace)
    else
        @test cudaext.WORKLOADTARGET === nothing
        @test !cudssext.WORKLOADRAN
    end
end

# Device/host parity of everything the CUDA and CUDSS extensions cover:
# the same solves on CUDABackend() and CPU() must agree to solver
# tolerance. The circuits are small so the suite is dominated by one-time
# GPU compilation, not by the solves.
@testset verbose = true "GPU device/host parity" begin
    circuit, defs = testchaincircuit()
    w1 = 2*pi*5.0e9; w2 = 2*pi*1.19e9
    src1 = [(mode=(1,), port=1, current=2.0e-6)]
    src2 = [(mode=(1,0), port=1, current=1.0e-6),
            (mode=(0,1), port=1, current=0.5e-6)]

    agree(a, b; rtol = 1e-6) = norm(vec(Array(a)) - vec(Array(b))) <=
        rtol*norm(vec(Array(a)))

    @testset "hbnlsolve newtonkrylov, single tone" begin
        ra = hbnlsolve((w1,), (8,), src1, circuit, defs;
            method = NewtonKrylov())
        rb = hbnlsolve((w1,), (8,), src1, circuit, defs;
            method = NewtonKrylov(), backend = CUDABackend())
        @test rb.solverinfo.converged
        @test agree(ra.S, rb.S)
    end

    @testset "a circuit without junctions on the device" begin
        # the junction kernels have nothing to run over: a linear circuit's
        # pump solve and sweep on the device, against the host
        resonator, rdefs = testresonatorcircuit()
        resonatorS(b) = hbsolve([0.9, 1.1], (2.3,), src1, (2,), (4,), resonator,
            rdefs; keyedarrays = false, backend = b).linearized.S
        @test agree(resonatorS(CUDABackend()), resonatorS(JosephsonCircuits.CPU());
            rtol = 1e-10)
    end

    @testset "a polynomial current-phase relation" begin
        # the polynomial relations are evaluated by Horner in whole array
        # broadcasts along the junction axis, and in a circuit which
        # mixes the two kinds each relation over the view of its own
        # junctions: both paths run on the device as they do on the host
        L0 = 1e-9
        w = 2*pi*4.75e9
        src = [(mode = (1,), port = 1, current = 4*0.00565e-6)]
        taylor(n) = [k % 2 == 1 ? (-1.0)^((k-1)÷2)/prod(1.0:k) : 0.0 for k in 1:n]
        poly = NonlinearInductor(L0, PolynomialCPR([1.0, 0.25, -1/6, 0.0, 1/120]))
        jpa = Circuit([("p1","1","0",Port(1)), ("c1","1","2",Capacitor(100e-15)),
            ("lj","2","0",poly), ("c2","2","0",Capacitor(1e-12))])
        # one junction of each kind in one circuit, which takes the mixed
        # path
        mixed = Circuit([("p1","1","0",Port(1)), ("c1","1","2",Capacitor(100e-15)),
            ("jj","2","3",JosephsonJunction(L0)),
            ("lj","3","0",NonlinearInductor(L0, PolynomialCPR(taylor(9)))),
            ("c2","2","0",Capacitor(1e-12))])
        for c in (jpa, mixed)
            ra = hbnlsolve((w,), (8,), src, c, Dict{Symbol,Float64}();
                method = NewtonKrylov(), keyedarrays = false)
            rb = hbnlsolve((w,), (8,), src, c, Dict{Symbol,Float64}();
                method = NewtonKrylov(), backend = CUDABackend(),
                keyedarrays = false)
            @test rb.solverinfo.converged
            @test agree(ra.nodeflux, rb.nodeflux; rtol = 1e-10)
        end
    end

    @testset "the operating point of a device solve" begin
        # an operating point is a host object: a device solve hands it a
        # host twin of its system, relations included, on which its
        # residual vanishes at the point, with the Jacobian the host solve
        # assembles there; the sensitivities through it are the host's
        L0 = 1e-9
        w = 2*pi*4.75e9
        src = [(mode = (1,), port = 1, current = 4*0.00565e-6)]
        poly = NonlinearInductor(L0, PolynomialCPR([1.0, 0.25, -1/6, 0.0, 1/120]))
        jpa = Circuit([("p1","1","0",Port(1)), ("c1","1","2",Capacitor(100e-15)),
            ("lj","2","0",poly), ("c2","2","0",Capacitor(1e-12))])
        opat(; kw...) = hbnlsolve((w,), (8,), src, jpa, Dict{Symbol,Float64}();
            keyedarrays = false, returnoperatingpoint = true, rtol = 1e-12,
            kw...).operatingpoint
        oa = opat()
        ob = opat(backend = CUDABackend())
        @test ob.sys.phimatrix isa Array
        @test agree(oa.jacobian, ob.jacobian; rtol = 1e-8)
        xr = JosephsonCircuits.complex_to_real(ob.x, ob.modelayout.isreal)
        JosephsonCircuits.setpoint!(ob.sys, xr)
        F = JosephsonCircuits.residual!(similar(xr), ob.sys)
        @test norm(F) < 1e-10
        ws = 2*pi*(4.55:0.3:5.5)*1e9
        # both contraction orders, which the device contracts in an order
        # of its own
        kw = (; returnSsensitivity = true, sensitivitynames = ["Lj1", "C2"],
            keyedarrays = false)
        sa = hbsolve(ws, (w1,), src1, (2,), (8,), circuit, defs; kw...)
        for mode in (:forward, :reverse)
            sb = hbsolve(ws, (w1,), src1, (2,), (8,), circuit, defs;
                backend = CUDABackend(), sensitivitymode = mode, kw...)
            @test agree(sa.linearized.Ssensitivity, sb.linearized.Ssensitivity)
        end
        # a single precision device pump is differentiated on a double
        # precision host system, in either order, to what single precision
        # holds of the point
        single(m) = hbsolve(ws, (w1,), src1, (2,), (8,), circuit, defs;
            backend = CUDABackend(), method = NewtonKrylov(precision = Float32),
            sensitivitymode = m, kw...).linearized.Ssensitivity
        forward = single(:forward)
        @test agree(single(:reverse), forward; rtol = 1e-10)
        @test agree(sa.linearized.Ssensitivity, forward; rtol = 1e-2)
    end

    @testset "block parameters swept on the device" begin
        # a scattering block which states its derivative feeding a JPA, the
        # sweep on the device: a callable derivative evaluated on the host
        # per batch, and a constant one, which the device evaluates, each
        # contracted there, in either order, against the host. The sweep is
        # on the device: it takes cuDSS and refuses KLU.
        Z0 = 50.0
        seriesS(theta) = w -> (z = 1/(im*w*theta*Z0); [z/(z+2) 2/(z+2); 2/(z+2) z/(z+2)])
        dS(theta) = w -> (z = 1/(im*w*theta*Z0); d = -2*z/(theta*(z+2)^2); [d -d; -d d])
        # the derivatives of the values stated, as the device suite loads
        # no ForwardDiff
        bvalues(p) = (Lj = p.Lj,)
        bjacobian(p) = [1.0 0.0]
        bp = (Lj = 1000.0e-12, theta = 100e-15)
        bws, bwp = 2pi .* [4.5e9, 4.6e9], (2pi*4.75001e9,)
        bsrc = [(mode = (1,), port = 1, current = 0.00565e-6)]
        for derivative in (dS(100e-15), ComplexF64[1e12 -1e12; -1e12 1e12])
            blk = ScatteringParameters(seriesS(100e-15); nports = 2,
                grounded = false, derivatives = (theta = derivative,))
            bjpa = Circuit([:p1 => Port(1; termination = nothing), :r1 => Resistor(50.0), :cc => blk,
                    :jj => JosephsonJunction(:Lj), :c2 => Capacitor(1000.0e-15)],
                [((:p1, 1), (:r1, 1), (:cc, 1, 1)), ((:cc, 2, 1), (:jj, 1), (:c2, 1)),
                 ((:cc, 1, 2), (:cc, 2, 2), (:jj, 2), (:c2, 2), (:r1, 2), (:p1, 2), Ground)])
            solve(; kw...) = designsensitivities(bjpa, bvalues, bp, bws, bwp,
                bsrc, (2,), (8,); jacobian = bjacobian, keyedarrays = false,
                kw...).dSdp
            host = solve(sensitivitymode = :forward)
            for mode in (:forward, :reverse)
                @test agree(host, solve(sensitivitymode = mode,
                    backend = CUDABackend()); rtol = 1e-8)
            end
            @test agree(host, solve(sensitivitymode = :forward,
                backend = CUDABackend(), factorization = CUDSSFactorization());
                rtol = 1e-8)
            @test_throws ArgumentError solve(backend = CUDABackend(),
                factorization = JosephsonCircuits.KLUFactorization())
        end
    end

    @testset "design sensitivities contracted on the device" begin
        # the derivatives contracted where the device solutions are, against the
        # host's contraction, against the reverse order, whose solves through
        # the pump Jacobian read both solutions whole on the host, and against
        # differences of the whole solve: a loss the parameter rotates, a
        # conductance, a port impedance, a port of the opposite orientation,
        # coupled inductors beside the components moved, and the shift of the
        # operating point
        dcircuit = Circuit(Any[
            ("P1", "1", "0", Port(1; Z0 = :R)), ("C1", "1", "2", Capacitor(:C1)),
            ("Lj1", "2", "0", JosephsonJunction(:Lj)),
            ("C2", "2", "0", Capacitor(1000.0e-15)),
            ("L1", "2", "0", Inductor(2.0e-9)), ("L2", "3", "0", Inductor(2.0e-9)),
            ("K1", "L1", "L2", MutualInductor(0.3)),
            ("R3", "3", "0", Resistor(:Rs)), ("C3", "3", "4", Capacitor(50.0e-15)),
            ("P2", "0", "4", Port(2; Z0 = 50.0))])
        dvalues(dp) = (R = dp.R, C1 = 100.0e-15/(1 + im*dp.t), Lj = dp.Lj, Rs = dp.Rs)
        # the derivatives of the dvalues stated, as the device suite loads no
        # ForwardDiff: a row per value, a column per parameter
        djacobian(dp) = ComplexF64[1 0 0 0; 0 0 -100.0e-15*im/(1 + im*dp.t)^2 0;
            0 1 0 0; 0 0 0 1]
        dp = (R = 50.0, Lj = 1000.0e-12, t = 2.0e-3, Rs = 500.0)
        dws, dwp = 2pi .* [4.5e9, 4.62e9, 4.9e9], (2pi*4.75001e9,)
        dsrc = [(mode = (1,), port = 1, current = 0.00565e-6)]
        dsolve(; kw...) = designsensitivities(dcircuit, dvalues, dp, dws, dwp, dsrc,
            (2,), (8,); jacobian = djacobian, keyedarrays = false, kw...)
        # each parameter's derivatives on their own scale
        agreeing(a, b; rtol) = all(j -> agree(a[:, :, j, :], b[:, :, j, :];
            rtol = rtol), axes(a, 3))
        host = dsolve(sensitivitymode = :forward)
        device = dsolve(sensitivitymode = :forward, backend = CUDABackend())
        @test agreeing(host.dSdp, device.dSdp; rtol = 1e-9)
        @test agreeing(dsolve(sensitivitymode = :reverse,
            backend = CUDABackend()).dSdp, device.dSdp; rtol = 1e-8)
        # the node fluxes brought back whole beside the contraction
        @test agreeing(dsolve(sensitivitymode = :forward, backend = CUDABackend(),
            returnnodeflux = true).dSdp, device.dSdp; rtol = 1e-12)
        for (j, q) in enumerate(keys(dp))
            h = 1e-6*dp[q]
            S(x) = hbsolve(dws, dwp, dsrc, (2,), (8,), dcircuit,
                Dict{Any,Any}(pairs(dvalues(merge(dp, NamedTuple{(q,)}((x,))))));
                keyedarrays = false).linearized.S
            fd = (S(dp[q] + h) .- S(dp[q] - h))./(2h)
            @test agree(fd, device.dSdp[:, :, j, :]; rtol = 1e-5)
        end
    end

    @testset "the operating point shift contracted on the device" begin
        # the device contracts the shift of the operating point in the order
        # `sensitivitymode` chooses, the forward order's stamps or the
        # directional derivatives of the pump's coefficients: against the
        # host's forward and reverse orders, on a JPA whose direct current block
        # carries the shift through the canonical Jacobian, beside a
        # resistor's own stamp, and on the chain with two components
        mk = Circuit([:p1 => Port(1; Z0 = 50.0), :r2 => Resistor(200.0),
             :c1 => Capacitor(100e-15), :jj => JosephsonJunction(1000e-12),
             :cj => Capacitor(1000e-15)],
            [[(:p1,1),(:r2,1),(:c1,1)], [(:c1,2),(:jj,1),(:cj,1)],
             [(:p1,2),(:r2,2),(:jj,2),(:cj,2), Ground]])
        srcs = [(mode=(0,), port=1, current=1.0e-6),
                (mode=(1,), port=1, current=1.2e-6)]
        dcS(mode; kw...) = hbsolve(2pi .* [4.6e9, 5.0e9], (2pi*4.75e9,), srcs,
            (2,), (4,), mk, Dict{Any,Any}(); dc = true, keyedarrays = false,
            sensitivitynames = ["r2", "jj"], returnSsensitivity = true,
            sensitivityoperatingpoint = true, sensitivitymode = mode,
            kw...).linearized.Ssensitivity
        ws = 2pi .* (4.55:0.3:5.5) .* 1e9
        chainS(mode; kw...) = hbsolve(ws, (w1,), src1, (2,), (8,), circuit, defs;
            returnSsensitivity = true, sensitivitynames = ["Lj1", "C2"],
            sensitivityoperatingpoint = true, sensitivitymode = mode,
            keyedarrays = false, kw...).linearized.Ssensitivity
        for S in (dcS, chainS)
            forward, reverse = S(:forward), S(:reverse)
            for mode in (:forward, :reverse, :auto)
                device = S(mode; backend = CUDABackend())
                @test agree(forward, device; rtol = 1e-10)
                @test agree(reverse, device; rtol = 1e-10)
            end
        end
        # a contraction the sensitivity workspace cannot hold is refused
        nl = hbnlsolve((w1,), (8,), src1, circuit, defs; keyedarrays = false,
            returnoperatingpoint = true)
        d = hblinsolve(ws, circuit, defs; nonlinear = nl,
            Nmodulationharmonics = (2,), debuglsys = true)
        op = nl.operatingpoint
        dx = zeros(ComplexF64, length(op.x), 2)
        shift = JosephsonCircuits.operatingpointshift(op, d.lsys, dx)
        entries = JosephsonCircuits.sensitivityentries(
            JosephsonCircuits.SensitivityStamp[], [], d.lsys.Asparse, d.Nmodes;
            shift = JosephsonCircuits.OperatingPointShift(shift.D[:, 1:0],
                shift.node1, shift.sign1, shift.node2, shift.sign2,
                shift.placeptr, shift.placem1, shift.placem2, shift.Nfreq))
        @test_throws ArgumentError JosephsonCircuits.plandevicesensitivity(
            entries, 2*d.Nmodes, 4, d.wpumpmodes, CUDABackend(); workspace = 16)
        # `:auto` contracts the shift where the host takes the reverse
        # order, as it does for two hundred components, and the forward
        # order's stamps where the shift exceeds the workspace; `:reverse`
        # contracts the shift whatever it takes, and is refused above
        sdFr = JosephsonCircuits.SparseArrays.sprandn(JosephsonCircuits.Random.MersenneTwister(1),
            size(JosephsonCircuits.sensitivityjacobian(op), 1), 200, 0.05)
        order(mode; kw...) = JosephsonCircuits.deviceshiftorder(mode, op, d.lsys, sdFr,
            size(d.bnm, 2), length(ws); kw...)
        @test order(:auto) && !order(:auto; workspace = 16)
        @test order(:reverse; workspace = 16)
        # the shift of the operating point solved on the device, checked by
        # its backward error, against the host's KLU solve; a tolerance no
        # solve meets takes cuDSS's factorization with matching, then
        # leaves the shift NaN with a warning
        dFr = randn(JosephsonCircuits.Random.MersenneTwister(5), size(JosephsonCircuits.sensitivityjacobian(op), 1), 3)
        dxh = JosephsonCircuits.calcnodefluxsensitivity(op, dFr)
        @test JosephsonCircuits.devicenodefluxsensitivity(op, dFr, CUDABackend()) ≈ dxh rtol = 1e-10
        bad = @test_logs (:warn,) match_mode = :any JosephsonCircuits.devicenodefluxsensitivity(op, dFr,
            CUDABackend(); backwardtol = 0.0)
        @test all(isnan, bad)
    end

    @testset "hbnlsolve newtonkrylov, two tone" begin
        ra = hbnlsolve((w1,w2), (8,4), src2, circuit, defs;
            dc = true, odd = true, even = true, method = NewtonKrylov())
        rb = hbnlsolve((w1,w2), (8,4), src2, circuit, defs;
            dc = true, odd = true, even = true, method = NewtonKrylov(),
            backend = CUDABackend())
        @test rb.solverinfo.converged
        @test agree(ra.S, rb.S)
        # the default's full Jacobian is an attempt: a device which runs
        # out of memory while it is built or first factorized falls back
        # once to the clusters, without a warning, with the answer of an
        # explicit clusters solve and the fallback in the record
        JC = JosephsonCircuits
        dev(m; kw...) = hbnlsolve((w1,w2), (8,4), src2, circuit, defs; dc = true,
            odd = true, even = true, method = m, backend = CUDABackend(),
            keyedarrays = false, kw...)
        rc = dev(NewtonKrylov(preconditioner = Clusters()))
        @test !last(rc.solverinfo.stages).memoryfallback
        # the default's single precision factors kept across Newton steps
        # by a stale budget, whose cut solves run on the device: the root
        # of the clusters rebuilt at every step within the tolerance, from
        # fewer rebuilds than steps
        rs = dev(NewtonKrylov(refresh = StaleBudget(rebuildsolves = 0)))
        @test rs.solverinfo.converged
        @test agree(rc.nodeflux, rs.nodeflux)
        ks = last(rs.solverinfo.stages).krylov
        @test count(k -> k.refreshed, ks) < last(rs.solverinfo.stages).iterations
        @test !last(rb.solverinfo.stages).memoryfallback
        # the default of two tones on a device is single precision
        # structured factors of the full Jacobian, as on the host
        d = dev(NewtonKrylov(); debugJacobian = true)
        plan = JC.PreconditionerPlan{typeof(d.Amatrixmodes),Nothing}(
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout, d.Amatrixmodes, nothing, d.paired)
        a = first(JC.resolveautomatic(d.sys, plan, CUDABackend()))
        @test a isa FullJacobian && a.factorization isa StructuredFactorization
        @test a.factorization.precision === Float32
        for site in (:build, :factorization)
            JC.injectedallocationfailure[] = (site, CUDA.OutOfGPUMemoryError(0))
            try
                rf = @test_logs min_level = Base.CoreLogging.Warn dev(NewtonKrylov())
                @test isnothing(JC.injectedallocationfailure[])
                @test rf.solverinfo.converged
                @test last(rf.solverinfo.stages).memoryfallback
                @test last(rf.solverinfo.stages).iterations ==
                    last(rc.solverinfo.stages).iterations
                @test agree(rf.nodeflux, rc.nodeflux; rtol = 1e-10)
            finally
                JC.injectedallocationfailure[] = nothing
            end
        end
        # either fallback builds the clusters in the precision asked for,
        # the system's own, not in the full Jacobian's single precision
        for site in (:build, :factorization)
            JC.injectedallocationfailure[] = (site, CUDA.OutOfGPUMemoryError(0))
            try
                pc = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased,
                    d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq,
                    d.modelayout; spec = JC.Automatic(), Amatrixmodes = d.Amatrixmodes,
                    paired = d.paired)
                site === :factorization && JC.updatepreconditioner!(pc, d.xr)
                @test isnothing(JC.injectedallocationfailure[])
                @test pc.memoryfallback
                @test isnothing(pc.plan.precision)
            finally
                JC.injectedallocationfailure[] = nothing
            end
        end
    end

    @testset "restricted mode couplings on the device" begin
        # the mode diagonal is assembled from the index matrices of its
        # retained pairs and a mask of neighbouring harmonics from its own:
        # each preconditioner applies on the device as it does on the host
        JC = JosephsonCircuits
        setup(; kw...) = hbnlsolve((w1,w2), (8,4), src2, circuit, defs; dc = true,
            odd = true, even = true, debugJacobian = true, kw...)
        dh = setup(); dd = setup(backend = CUDABackend())
        mk(d, spec) = JC.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout; Amatrixmodes = d.Amatrixmodes,
            spec = spec)
        x = 0.3*randn(length(dh.xr)); r = randn(length(dh.xr))
        near = map(o -> abs(o[1]) <= 2 && o[2] == 0, dd.Amatrixmodes)
        # the device's block diagonal in double precision, cuDSS's or the
        # structured factors (its default holds them in single precision)
        for (spec, hostspec) in ((JC.BlockDiagonal(CUDSSFactorization()), JC.BlockDiagonal()),
                (JC.BlockDiagonal(StructuredFactorization(precision = Float64)), JC.BlockDiagonal()),
                (JC.CouplingMask(near), JC.CouplingMask(near)))
            ph = mk(dh, hostspec); pd = mk(dd, spec)
            JC.updatepreconditioner!(ph, x)
            JC.updatepreconditioner!(pd, CuArray(x))
            zh = similar(r); zd = CuArray(zh)
            JC.applypreconditioner!(zh, ph, r)
            JC.applypreconditioner!(zd, pd, CuArray(r))
            @test agree(zh, zd; rtol = 1e-8)
        end
        # a coupling replaced by a grown one gives its pattern, assembly
        # plan and values back to the pool at once, which the budget of
        # the next growth reads, rather than when the collector finds them
        pd = mk(dd, JC.CouplingMask(near))
        grown = JC.CouplingMask(trues(dd.Nmodes, dd.Nmodes), pd.factorization)
        prepared = JC.buildcoupling(pd.plan, grown, pd.sys, pd.factorization)
        held = let arrays = IdDict{Any,Nothing}()
            JC.foreacharray(a -> (arrays[a] = nothing),
                (pd.P, pd.deviceplan, pd.nzval))
            sum(sizeof, keys(arrays))
        end
        GC.gc(true)
        GC.enable(false)
        freed = try
            u0 = CUDA.used_memory()
            JC.setcoupling!(pd, grown, pd.factorization; prepared)
            u0 - CUDA.used_memory()
        finally
            GC.enable(true)
        end
        @test freed >= held
        # the sizes a device preconditioner keeps hold no fill ordering,
        # which only a host pattern is handed
        JC.couplingsize!(pd, JC.CouplingMask(near, pd.factorization),
            pd.factorization, pd.plan; budget = typemax(Int))
        @test !isempty(pd.sizes) && all(v -> isnothing(v[2]), values(pd.sizes))
        # a grown coupling for cuDSS is sized by cuDSS's analysis, which
        # it keeps for its factorization, and the bytes it was admitted on
        # cover the device memory its growth takes, which the fill of a
        # host ordering undercounts: the arrays it holds in the memory
        # pool and what cuDSS holds outside it, the device memory taken
        # less the pool's growth, which comes in whole blocks of the pool
        # whatever an earlier test left in it
        pg = mk(dd, JC.CouplingMask(near))
        JC.updatepreconditioner!(pg, CuArray(x))
        GC.gc(true)
        CUDA.reclaim()
        held() = (CUDA.free_memory(), CUDA.cached_memory(), CUDA.used_memory())
        f0, c0, u0 = held()
        @test JC.growcoupling!(pg, grown)
        F = pg.cache.factorization
        JC.updatepreconditioner!(pg, CuArray(x))
        GC.gc(true)
        CUDA.synchronize()
        f1, c1, u1 = held()
        used = (u1 - u0) + ((f0 - f1) - (c1 - c0))
        @test !isnothing(F) && pg.cache.factorization === F
        @test used <= first(pg.sizes[(grown.mask, pg.factorization, Float64)])
        # a grown coupling which runs out of device memory while it is
        # prepared leaves the set as it was, which grows no more and is not
        # escalated, and the record says so
        pb = mk(dd, JC.CouplingMask(near))
        JC.updatepreconditioner!(pb, CuArray(x))
        JC.injectedallocationfailure[] = (:grow, CUDA.OutOfGPUMemoryError(0))
        try
            @test !JC.growcoupling!(pb, grown)
            @test isnothing(JC.injectedallocationfailure[])
        finally
            JC.injectedallocationfailure[] = nothing
        end
        @test pb.coupling.mask == near && JC.memoryfallback(pb)
        @test !JC.escalatepreconditioner!(pb)
        JC.updatepreconditioner!(pb, CuArray(x))
        zb = CUDA.zeros(Float64, length(x))
        JC.applypreconditioner!(zb, pb, CuArray(r))
        pm = mk(dd, JC.CouplingMask(near))
        JC.updatepreconditioner!(pm, CuArray(x))
        zm = similar(zb)
        JC.applypreconditioner!(zm, pm, CuArray(r))
        # two cuDSS factorizations of the same matrix differ by its
        # run-to-run rounding (measured up to 6e-13)
        @test agree(zb, zm; rtol = 1e-10)
        # a candidate whose cuDSS analysis runs out of device memory is
        # refused as one which takes more than its budget, and the set
        # goes on growing: no memory fallback
        ps = mk(dd, JC.CouplingMask(near))
        JC.updatepreconditioner!(ps, CuArray(x))
        JC.injectedallocationfailure[] = (:sizing, CUDA.OutOfGPUMemoryError(0))
        try
            @test !JC.growcoupling!(ps, grown)
            @test isnothing(JC.injectedallocationfailure[])
        finally
            JC.injectedallocationfailure[] = nothing
        end
        @test ps.coupling.mask == near && !JC.memoryfallback(ps) && !ps.growthstopped
        @test first(ps.sizes[(grown.mask, ps.factorization, Float64)]) > 0
        # the memory pool's cache, which the free memory counts, is given
        # back to the device before a cuDSS candidate is sized, since cuDSS
        # allocates outside the pool
        cached() = CUDA.cached_memory() - CUDA.used_memory()
        pr = mk(dd, JC.CouplingMask(near))
        JC.updatepreconditioner!(pr, CuArray(x))
        CUDA.unsafe_free!(CUDA.zeros(UInt8, 2^28))
        @test cached() >= 2^28
        @test JC.growcoupling!(pr, grown)
        @test cached() < 2^28
    end

    @testset "method = Staged() on the device" begin
        ra = hbnlsolve((w1,w2), (8,4), src2, circuit, defs;
            dc = true, odd = true, even = true, method = Newton())
        rb = hbnlsolve((w1,w2), (8,4), src2, circuit, defs;
            dc = true, odd = true, even = true, method = Staged(),
            backend = CUDABackend())
        @test rb.solverinfo.converged
        @test agree(ra.S, rb.S)
    end

    @testset "the direct method's factorization on the device" begin
        # with no factorization given, the direct method factorizes where
        # the solve runs
        ra = hbnlsolve((w1,), (8,), src1, circuit, defs; method = Newton())
        rb = hbnlsolve((w1,), (8,), src1, circuit, defs; method = Newton(),
            backend = CUDABackend())
        @test rb.solverinfo.converged
        @test agree(ra.S, rb.S)
    end

    @testset "the post-solve checks reduce on the device" begin
        # a junction biased to 0.995 of its critical current warns on the
        # device as on the host, one at a tenth of it does not
        biased = Circuit([:p1 => Port(1; Z0 = 50.0),
            :jj => JosephsonJunction(:Lj), :cj => Capacitor(1000e-15)],
            [[(:p1, 1), (:jj, 1), (:cj, 1)],
             [(:p1, 2), (:jj, 2), (:cj, 2), Ground]])
        for (fraction, warns) in ((0.995, true), (0.1, false))
            for backend in (JosephsonCircuits.CPU(), CUDABackend())
                solve() = hbnlsolve((2*pi*5e9,), (2,),
                    [(mode = (0,), port = 1, current = fraction*LjtoIc(1000e-12))],
                    biased, Dict(:Lj => 1000e-12); dc = true, even = true,
                    backend = backend, keyedarrays = false)
                r = warns ? (@test_logs (:warn,) match_mode = :any solve()) :
                    (@test_logs solve())
                @test r.solverinfo.converged
            end
        end
        sintd = CUDA.zeros(Float64, 2^16, 8)
        @test hostbytes(() -> JosephsonCircuits.checkjunctiondc(sintd, 1:8,
            Dict{Int,Vector{String}}())) < sizeof(sintd) ÷ 16
    end

    @testset "the verdict of every equation is the host's on the device" begin
        # the scales of the equations, the verdict of a residual and what
        # is read from them, at the same points and residuals on both, with
        # the direct current equations appended and for two pumps; a
        # verdict on the device leaves the state and the residual there
        JC = JosephsonCircuits
        rng = JC.Random.MersenneTwister(5)
        dcsrc = vcat(src1, [(mode = (0,), port = 1, current = 1.0e-7)])
        for (w, N, src, dc) in (((w1,), (8,), dcsrc, true),
                ((w1, w2), (4, 3), src2, false))
            h, d = (hbnlsolve(w, N, src, circuit, defs; dc, odd = true,
                even = dc, backend, returnsystem = true)
                for backend in (JC.CPU(), CUDABackend()))
            n = dc ? JC.canonicaldim(h.canonicalwork.layout) : length(h.xr)
            for size in (1.0, 1e-9, 0.0)
                x = randn(rng, n)
                F = size .* randn(rng, length(x))
                xd, Fd = CuArray(x), CuArray(F)
                a = JC.rowverdict(h.scale, F, x)
                b = JC.rowverdict(d.scale, Fd, xd)
                @test a[1] ≈ b[1] rtol = 1e-12
                @test a[2:3] == b[2:3]
                @test JC.rowsatrounding(h.scale, F) == JC.rowsatrounding(d.scale, Fd)
                @test JC.rowsresolved(h.scale) == JC.rowsresolved(d.scale)
                @test JC.rowweights!(similar(x), h.scale) ≈
                    Array(JC.rowweights!(similar(xd), d.scale)) rtol = 1e-12
                @test JC.roundedrows!(copy(F), h.scale) ==
                    Array(JC.roundedrows!(copy(Fd), d.scale))
            end
        end
        # with many modes, beside which what the launches allocate is small
        line = hbnlsolve((w1,), (4096,), src1, circuit, defs;
            backend = CUDABackend(), returnsystem = true)
        F = CuArray(ones(length(line.xr)))
        verdict() = JC.rowverdict(line.scale, F, line.xr)
        @test hostbytes(verdict) < sizeof(F) ÷ 2
    end

    @testset "direct current on the device" begin
        # the explicit direct current block: the average voltages appended
        # to the state, the window gathered by index on the device, and the
        # subsystem solved there. The chain is one floating static flux
        # component with a resistor to ground at each end, so a direct
        # current into port 1 develops a voltage across the pair.
        srcdc = [(mode=(1,), port=1, current=2.0e-6),
                 (mode=(0,), port=1, current=1.0e-7)]
        ra = hbnlsolve((w1,), (8,), srcdc, circuit, defs;
            dc = true, odd = true, even = true, method = NewtonKrylov())
        rb = hbnlsolve((w1,), (8,), srcdc, circuit, defs;
            dc = true, odd = true, even = true, method = NewtonKrylov(),
            backend = CUDABackend())
        @test rb.solverinfo.converged
        @test agree(ra.S, rb.S)
        @test agree(ra.dcnodevoltage, rb.dcnodevoltage; rtol = 1e-8)
        @test maximum(abs, ra.dcnodevoltage) > 0

        # and a scattering block whose zero frequency current is one of the
        # subsystem's unknowns
        R = 100.0
        blk = ScatteringParameters(
            w -> JosephsonCircuits.ABCDtoS(
                JosephsonCircuits.ABCD_seriesZ(10.0 + 0im));
            nports = 2, grounded = true)
        cblk = Circuit(
            [:p1 => Port(1; Z0 = R), :x => blk, :jj => JosephsonJunction(500e-12),
             :r2 => Resistor(R), :c1 => Capacitor(1e-12), :c2 => Capacitor(1e-12)],
            [[(:p1,1),(:x,1),(:c1,1)], [(:x,2),(:r2,1),(:jj,1),(:c2,1)],
             [(:p1,2),(:r2,2),(:jj,2),(:c1,2),(:c2,2), Ground]])
        srcb = [(mode=(1,), port=1, current=1.0e-6),
                (mode=(0,), port=1, current=1.0e-7)]
        ba = hbnlsolve((w1,), (4,), srcb, cblk, Dict{Any,Any}();
            dc = true, odd = true, even = true, method = NewtonKrylov())
        bb = hbnlsolve((w1,), (4,), srcb, cblk, Dict{Any,Any}();
            dc = true, odd = true, even = true, method = NewtonKrylov(),
            backend = CUDABackend())
        @test bb.solverinfo.converged
        @test agree(ba.S, bb.S)
        @test agree(ba.dcnodevoltage, bb.dcnodevoltage; rtol = 1e-8)

        # five of the blocks in a chain, whose subsystem is larger than the
        # one work item solve takes and is solved on the host between a
        # gather and a scatter on the device
        comps = Pair{Symbol,Any}[:p1 => Port(1; Z0 = R)]
        for k in 1:5
            push!(comps, Symbol(:x, k) => blk, Symbol(:c, k) => Capacitor(1e-12))
        end
        push!(comps, :jj => JosephsonJunction(500e-12), :r2 => Resistor(R),
            :cend => Capacitor(1e-12))
        nets = Any[[(:p1,1), (:x1,1), (:c1,1)]]
        for k in 1:4
            push!(nets, [(Symbol(:x, k),2), (Symbol(:x, k + 1),1), (Symbol(:c, k + 1),1)])
        end
        push!(nets, [(:x5,2), (:r2,1), (:jj,1), (:cend,1)])
        push!(nets, vcat(Any[(:p1,2), (:r2,2), (:jj,2), (:cend,2)],
            [(Symbol(:c, k),2) for k in 1:5], [Ground]))
        chain = Circuit(comps, nets)
        ca = hbnlsolve((w1,), (4,), srcb, chain, Dict{Any,Any}();
            dc = true, odd = true, even = true, method = NewtonKrylov())
        cb = hbnlsolve((w1,), (4,), srcb, chain, Dict{Any,Any}();
            dc = true, odd = true, even = true, method = NewtonKrylov(),
            backend = CUDABackend())
        @test cb.solverinfo.converged
        @test agree(ca.S, cb.S)
        @test agree(ca.dcnodevoltage, cb.dcnodevoltage; rtol = 1e-8)
    end

    @testset "a device sweep kept for the next" begin
        # the points of a gain map through a reuse: each sweep takes over the
        # batches and the analysis of the one before and equals a fresh device
        # sweep and the host; another frequency count builds its own
        kline = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:Lj1, 1, 2, JosephsonJunction(:Lj)), (:C1, 1, 0, Capacitor(:Cg)),
            (:Lj2, 2, 3, JosephsonJunction(:Lj)), (:C2, 2, 0, Capacitor(:Cg)),
            (:C3, 3, 0, Capacitor(:Cg)), (:P2, 3, 0, Port(2; Z0 = 50.0))])
        kp = (Lj = 100e-12, Cg = 40e-15)
        kcache = hbcache((w1,), (8,), src1, kline, Dict(pairs(kp));
            backend = CUDABackend())
        reuse = LinearizedReuse()
        kws = 2pi .* [4.6e9, 4.8e9, 5.3e9]
        sweepat(Lj, ws; kw...) = hblinsolve(ws, kcache.compiled,
            Dict(:Lj => Lj, :Cg => kp.Cg); nonlinear = hbsolve!(kcache,
            (Lj = Lj, Cg = kp.Cg)), Nmodulationharmonics = (2,),
            keyedarrays = false, returnSnoise = true, kw...)
        held = nothing
        for Lj in (100e-12, 104e-12, 108e-12)
            kept = sweepat(Lj, kws; backend = CUDABackend(), reuse = reuse)
            @test kcache.converged
            fresh = sweepat(Lj, kws; backend = CUDABackend())
            host = sweepat(Lj, kws)
            # equal to rounding: the solves refine, and cuDSS's
            # refinement is not bitwise reproducible
            @test agree(kept.S, fresh.S; rtol = 1e-12)
            @test agree(kept.Snoise, fresh.Snoise; rtol = 1e-12)
            @test agree(kept.S, host.S; rtol = 1e-10)
            @test !isnothing(reuse.sweep)
            isnothing(held) || @test reuse.sweep.factorization === held
            held = reuse.sweep.factorization
        end
        # the kept sweep belongs to the context it was built in
        @test reuse.key.device == CUDA.context()
        # another description of the sweep builds its own in its place
        other = sweepat(104e-12, kws[1:2]; backend = CUDABackend(), reuse = reuse)
        @test reuse.sweep.factorization !== held
        @test agree(other.S, sweepat(104e-12, kws[1:2]).S; rtol = 1e-10)
        JosephsonCircuits.reset!(reuse)
        @test isnothing(reuse.sweep)
    end

    @testset "a kept sweep gives back its device memory" begin
        # sweeps through a reuse whose scattering table and frequency
        # dependent capacitance change from one to the next, with the
        # collector off, so that only what the sweeps give back themselves
        # returns to CUDA.jl's pool: the memory a kept sweep holds changes by
        # the change of its stamps alone, and none is left once it is given
        # back
        JC = JosephsonCircuits
        table(k, nf) = cat([ComplexF64[0.1 0.6-0.01k; 0.6-0.01k 0.1]
            for _ in 1:nf]...; dims = 3)
        circ(k) = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:x, 1, 2, ScatteringParameters((2*pi*collect(range(4e9, 6e9;
                length = 21 + 10k)), table(k, 21 + 10k)); zref = 50.0,
                extrapolation = :constant)),
            (:C1, 2, 3, Capacitor(FrequencyDependent(
                f -> (100 + k)*1e-15*(1 + 1e-12*f)))),
            (:Lj1, 3, 0, JosephsonJunction(1000e-12)),
            (:C2, 3, 0, Capacitor(1000e-15)), (:P2, 3, 0, Port(2; Z0 = 50.0))])
        wpk = (2*pi*4.75001e9,)
        srck = [(mode = (1,), port = 1, current = 0.00565e-6/0.6)]
        wsk = 2*pi*collect(range(4.5e9, 5.0e9; length = 20))
        nls = [hbnlsolve(wpk, (8,), srck, circ(k); keyedarrays = false)
            for k in 0:2]
        reuse = LinearizedReuse()
        sweep(k) = hblinsolve(wsk, circ(k); nonlinear = nls[k+1],
            Nmodulationharmonics = (4,), keyedarrays = false,
            backend = CUDABackend(), reuse = reuse)
        sweep(0); JC.reset!(reuse)
        GC.gc(); CUDA.reclaim()
        used, stamps, left = let u0 = CUDA.used_memory()
            GC.enable(false)
            try
                used = Int[]; stamps = Int[]
                for k in 0:2
                    sweep(k)
                    push!(used, CUDA.used_memory() - u0)
                    sb = reuse.sweep.stampbytes
                    push!(stamps, sb[1] + reuse.sweep.nb*sb[2])
                end
                JC.reset!(reuse)
                used, stamps, CUDA.used_memory() - u0
            finally
                GC.enable(true)
            end
        end
        @test stamps[3] > stamps[2] > stamps[1]
        @test diff(used) == diff(stamps)
        @test left == 0
    end

    @testset "a cached sweep on the device" begin
        # the system, the preconditioner and the Krylov vectors are built on
        # the device once and rebound to each point; every point agrees
        # with a fresh device solve and with the host
        chain3 = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:Lj1, 1, 2, JosephsonJunction(:Lj)), (:C1, 1, 0, Capacitor(:Cg)),
            (:Lj2, 2, 3, JosephsonJunction(:Lj)), (:C2, 2, 0, Capacitor(:Cg)),
            (:Lj3, 3, 4, JosephsonJunction(:Lj)), (:C3, 3, 0, Capacitor(:Cg)),
            (:C4, 4, 0, Capacitor(:Cg)), (:R2, 4, 0, Resistor(50.0))])
        p0 = (Lj = 100e-12, Cg = 40e-15)
        cache = hbcache((w1,), (8,), src1, chain3, Dict(pairs(p0));
            backend = CUDABackend(), rtol = 1e-10)
        hbsolve!(cache, p0)
        @test cache.converged
        pm = cache.reuse.sys.phimatrix
        for (Lj, Cg) in ((105e-12, 40e-15), (95e-12, 44e-15), (110e-12, 38e-15))
            s = hbsolve!(cache, (Lj = Lj, Cg = Cg))
            @test cache.converged
            @test cache.reuse.sys.phimatrix === pm
            fresh = hbnlsolve((w1,), (8,), src1, chain3, Dict(:Lj => Lj, :Cg => Cg);
                backend = CUDABackend(), rtol = 1e-10, keyedarrays = false)
            host = hbnlsolve((w1,), (8,), src1, chain3, Dict(:Lj => Lj, :Cg => Cg);
                rtol = 1e-10, keyedarrays = false)
            @test agree(s.nodeflux, fresh.nodeflux; rtol = 1e-7)
            @test agree(s.nodeflux, host.nodeflux; rtol = 1e-7)
        end
        # the device factors a rebind keeps take the new values: assembled
        # at one point, they equal fresh factors after the capacitance
        # moves and after the junctions move
        let SB = JosephsonCircuits.StructuredLU
            c = hbcache((w1,), (8,), src1, chain3, Dict(pairs(p0));
                backend = CUDABackend(), rtol = 1e-10)
            hbsolve!(c, p0)
            for point in ((Lj = p0.Lj, Cg = 44e-15), (Lj = 110e-12, Cg = 44e-15))
                hbsolve!(c, point)
                S = c.reuse.preconditioner.P
                phase = JosephsonCircuits.cosphimatrix(c.reuse.sys)
                fresh = SB.devicefactors(S, CUDABackend())
                @test Array(SB.assemble!(S.device, phase).buf) == Array(SB.assemble!(fresh, phase).buf)
            end
        end
        # the device factors give back what they hold: the assembly after a
        # rebind holds no more than before it, and a release returns the
        # pool to its level before the factors were built, their build
        # leaving no temporaries behind (the collector off throughout, and
        # the frees it queued before done)
        let SB = JosephsonCircuits.StructuredLU
            c = hbcache((w1,), (8,), src1, chain3, Dict(pairs(p0));
                backend = CUDABackend(), rtol = 1e-10)
            hbsolve!(c, p0)
            S = c.reuse.preconditioner.P
            GC.gc(true)
            CUDA.reclaim()
            GC.enable(false)
            built, rebound, released = try
                u0 = CUDA.used_memory()
                F = SB.devicefactors(S, CUDABackend())
                u1 = CUDA.used_memory()
                hbsolve!(c, (Lj = 110e-12, Cg = 44e-15))
                phase = JosephsonCircuits.cosphimatrix(c.reuse.sys)
                u2 = CUDA.used_memory()
                SB.assemble!(F, phase)
                u3 = CUDA.used_memory()
                JosephsonCircuits._cudss_release!(F)
                u1 - u0, u3 - u2, u3 - CUDA.used_memory()
            finally
                GC.enable(true)
            end
            @test built > 0
            @test rebound == 0
            @test released == built
        end
        # the storage the sizing admits the device factors by holds what
        # they allocate on the device, on a complete capacitive network
        # whose schedule outweighs its host factors
        let SB = JosephsonCircuits.StructuredLU
            # the bytes of the device arrays an object reaches, each once
            function onboard(x, seen = IdSet{Any}())
                (isbits(x) || x isa Union{Module,Function,Type,Symbol,String} || x in seen) && return 0
                push!(seen, x)
                x isa CuArray && return sizeof(x)
                x isa Union{Tuple,NamedTuple} && return sum(y -> onboard(y, seen), x; init = 0)
                x isa AbstractArray && return isbitstype(eltype(x)) ? 0 :
                    sum(i -> isassigned(x, i) ? onboard(x[i], seen) : 0, eachindex(x); init = 0)
                return sum(k -> isdefined(x, k) ? onboard(getfield(x, k), seen) : 0, 1:nfields(x); init = 0)
            end
            mesh = Any[(:p, 1, 0, Port(1; Z0 = 50.0))]
            for i in 1:64
                push!(mesh, (Symbol(:j, i), i, 0, JosephsonJunction(80e-12)))
                for j in i+1:64
                    push!(mesh, (Symbol(:c, i, :_, j), i, j, Capacitor(20e-15)))
                end
            end
            c = hbcache((2pi*6e9,), (1,), [(mode = (1,), port = 1, current = 1e-9)], Circuit(mesh), Dict();
                backend = CUDABackend())
            hbsolve!(c, (;))
            S = c.reuse.preconditioner.P
            @test SB.storagebound(S, c.reuse.sys) >= onboard(S.device)
        end
        # the direct method rebinds the system and refactorizes its
        # Jacobian on the device too
        let m = Newton()
            c = hbcache((w1,), (8,), src1, chain3, Dict(pairs(p0));
                backend = CUDABackend(), rtol = 1e-10, method = m)
            hbsolve!(c, p0)
            held = c.reuse.sys.phimatrix
            s = hbsolve!(c, (Lj = 105e-12, Cg = 40e-15))
            host = hbnlsolve((w1,), (8,), src1, chain3,
                Dict(:Lj => 105e-12, :Cg => 40e-15); rtol = 1e-10,
                keyedarrays = false, method = m)
            @test c.converged
            @test c.reuse.sys.phimatrix === held
            @test agree(s.nodeflux, host.nodeflux; rtol = 1e-7)
        end
        # the pump frequency and current as parameters: at each point the
        # drive is refilled and the device system, its plans and the
        # preconditioner are retuned to the new mode frequencies
        I1 = src1[1].current
        tuned = merge(Dict{Symbol,Any}(pairs(p0)), Dict(:wp => w1, :Ip => I1))
        for m in (NewtonKrylov(), Newton())
            c = hbcache((:wp,), (8,), [(mode = (1,), port = 1, current = :Ip)],
                chain3, tuned; backend = CUDABackend(), rtol = 1e-10, method = m)
            hbsolve!(c, (;))
            for (f, s) in ((1.01, 1.0), (0.99, 0.9))
                sol = hbsolve!(c, (wp = f*w1, Ip = s*I1))
                host = hbnlsolve((f*w1,), (8,), [(mode = (1,), port = 1,
                    current = s*I1)], chain3, Dict(pairs(p0)); rtol = 1e-10,
                    keyedarrays = false, method = m)
                @test c.converged
                @test agree(sol.nodeflux, host.nodeflux; rtol = 1e-7)
            end
        end
        # the problem interface and an external solver, which it is handed
        # to, live on the host, and refuse a device backend
        @test_throws ArgumentError hbnonlinearproblem((w1,), (8,), src1,
            circuit, defs; backend = CUDABackend())
        @test_throws ArgumentError hbnlsolve((w1,), (8,), src1, circuit, defs;
            backend = CUDABackend(),
            method = ExternalSolver((prob, u0) -> (u0, false)))
    end

    @testset "a solve without a reuse gives back its cuDSS factors" begin
        # cuDSS allocates its factors outside CUDA.jl's memory pool. A
        # reuse keeps them for its next solve; a solve which no reuse holds
        # them for destroys them as it ends, the preconditioner's and the
        # direct method's alike, so that the device memory outside the pool
        # is what it was before the solve rather than held until the
        # collector finds them: less than half what the reuse holds. The
        # preconditioners here factorize with cuDSS, the device's default
        # taking node blocks in the pool. A staged solve holds a reuse of
        # its own for each grid of its ladder, and the clusters the block
        # diagonal a cluster probe solves with.
        outside() = (CUDA.synchronize(); Int(CUDA.total_memory()) -
            Int(CUDA.free_memory()) - Int(CUDA.cached_memory()))
        chain, chaindefs = testchaincircuit(100)
        solve(m) = hbnlsolve((w1,), (16,), src1, chain, chaindefs;
            method = m, backend = CUDABackend(), keyedarrays = false)
        cudss = FullJacobian(CUDSSFactorization())
        nk = NewtonKrylov(preconditioner = cudss)
        methods = (nk, Newton(), Staged(inner = nk), NewtonKrylov(
            preconditioner = Clusters()))
        # compiled, and the libraries' state allocated, before any count
        foreach(solve, methods)
        GC.gc()
        before = outside()
        c = hbcache((w1,), (16,), src1, chain, chaindefs;
            backend = CUDABackend(), method = nk)
        hbsolve!(c, (;))
        @test c.converged
        held = outside() - before
        @test held > 0
        for m in methods
            GC.gc()
            before = outside()
            @test solve(m).solverinfo.converged
            @test outside() - before < held ÷ 2
        end
        # and however the solve ends: a staged walk which retreats (twelve
        # junctions driven past their critical current, whose growth to the
        # finest grid at full drive fails), one which gives up, and solves
        # which throw once their factors exist: a plain Newton-Krylov solve,
        # a Newton solve at its second step, and a staged one at its first
        # linear solve on the finest grid, which with the grid before it
        # the walk's reuses hold factors for
        c12, d12 = testchaincircuit(12)
        retreat() = hbnlsolve((2*pi*7e9,), (16,), [(mode = (1,), port = 1,
            current = 3.4e-6)], c12, d12; method = Staged(inner = nk),
            backend = CUDABackend(), keyedarrays = false)
        sized = FailingSolve(typemax(Int))
        @test solve(Staged(inner = NewtonKrylov(preconditioner = cudss,
            linearsolver = sized))).solverinfo.converged
        stagedthrow() = solve(Staged(inner = NewtonKrylov(preconditioner = cudss,
            linearsolver = FailingSolve(sized.largest[]))))
        plainthrow() = solve(NewtonKrylov(preconditioner = cudss,
            linearsolver = FailingSolve(0)))
        newtonthrow() = solve(Newton(factorization = FailingRefactorization()))
        retreat()
        GC.gc()
        before = outside()
        r = retreat()
        @test r.solverinfo.converged
        @test any(st -> st.action === :grow && st.starget < 1,
            r.solverinfo.stages)
        @test outside() - before < held ÷ 2
        GC.gc()
        before = outside()
        r = @test_logs (:warn,) match_mode = :any solve(Staged(inner = nk,
            maxattempts = 3))
        @test !r.solverinfo.converged
        @test outside() - before < held ÷ 2
        for f in (plainthrow, newtonthrow, stagedthrow)
            @test_throws ErrorException f()
            GC.gc()
            before = outside()
            @test_throws ErrorException f()
            @test outside() - before < held ÷ 2
        end
        # and a reuse which drops its preconditioner releases them
        GC.gc()
        before = outside()
        JosephsonCircuits.reset!(c)
        @test before - outside() > held ÷ 2
    end

    @testset "hbsolve pipeline (nonlinear + linearized sweep)" begin
        ws = 2*pi*(4.55:0.3:5.5)*1e9
        ra = hbsolve(ws, (w1,), src1, (2,), (8,), circuit, defs)
        rb = hbsolve(ws, (w1,), src1, (2,), (8,), circuit, defs;
            backend = CUDABackend())
        @test agree(ra.linearized.S, rb.linearized.S)
        # the device sweep factorizes with cuDSS in double precision, and
        # a request for single precision is refused before the pump is
        # solved, by hbsolve and by hblinsolve, rather than ignored
        f32 = CUDSSFactorization(precision = Float32)
        @test_throws ArgumentError hbsolve(ws, (w1,), src1, (2,), (8,),
            circuit, defs; backend = CUDABackend(), factorization = f32)
        @test_throws ArgumentError hblinsolve(ws, circuit, defs;
            nonlinear = rb.nonlinear, Nmodulationharmonics = (2,),
            backend = CUDABackend(), factorization = f32)
        # and a host factorization, which a device sweep has no path for
        for host in (JosephsonCircuits.KLUFactorization(), JosephsonCircuits.LUFactorization())
            @test_throws ArgumentError hbsolve(ws, (w1,), src1, (2,), (8,),
                circuit, defs; backend = CUDABackend(), factorization = host)
        end
        @test agree(hblinsolve(ws, circuit, defs; nonlinear = rb.nonlinear,
            Nmodulationharmonics = (2,), backend = CUDABackend(),
            factorization = CUDSSFactorization(precision = Float64)).S,
            ra.linearized.S)
        # the automatic choice of a two tone device sweep against KLU's
        kw = (; dc = true, threewavemixing = true, fourwavemixing = true,
            returnSnoise = true, keyedarrays = false)
        wl = 2*pi*collect(range(4.41e9, 5.57e9, length = 4))
        rc = hbsolve(wl, (w1,w2), src2, (2,2), (8,4), circuit, defs;
            factorization = JosephsonCircuits.KLUFactorization(), kw...)
        # a phase cuDSS cannot complete raises its status, which reaches the
        # caller as cuDSS's error, the sweep's memory given back: a uniform
        # batch in deterministic mode, which cuDSS does not support
        tank(cc) = Circuit([(:p, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(cc)),
            (:l, 2, 0, Inductor(1e-9)), (:c, 2, 0, Capacitor(1e-12))])
        wt = 2pi .* collect(range(1e9, 10e9, length = 7))
        reuse = JosephsonCircuits.LinearizedReuse()
        @test_throws CUDSS.CUDSSError hblinsolve(wt, tank(1e-9);
            backend = CUDABackend(), keyedarrays = false, reuse = reuse,
            factorization = CUDSSFactorization(deterministic_mode = 1))
        @test isnothing(reuse.sweep)
        # the automatic choice on the device: the structured factors at
        # every tone count, agreeing with KLU on the host
        auto = hbsolve(wl, (w1,w2), src2, (2,2), (8,4), circuit, defs;
            backend = CUDABackend(), kw...)
        @test agree(rc.linearized.S, auto.linearized.S)
        @test agree(rc.linearized.QE, auto.linearized.QE)
        @test JosephsonCircuits.linearizedfactorization() isa
            StructuredFactorization
    end
    @testset "a finished sweep leaves its memory to the next" begin
        JC = JosephsonCircuits
        # what CUDA.jl's pool holds without an array in it counts as free
        # memory, since an allocation takes it first
        GC.gc(); CUDA.reclaim()
        free = JC.freememory(CUDABackend())
        x = CUDA.zeros(UInt8, 2^30)
        CUDA.unsafe_free!(x)
        @test abs(JC.freememory(CUDABackend()) - free) < 2^26
        # a sweep returns the arrays of its batches to the pool when it
        # ends, rather than leaving them to the collector, so that the next
        # sweep or solve sizes itself against them: after it the pool holds
        # in arrays less than a tenth of what its batch held, the values,
        # the right-hand side and the solutions of a cuDSS batch (cuDSS
        # allocates its factors itself), at one and two tones
        chain, chaindefs = testchaincircuit(20)
        ws = 2*pi*collect(range(4.4e9, 5.6e9, length = 400))
        for (wp, src, Nmod) in (((w1, w2), src2, (3, 3)), ((w1,), src1, (6,)))
            Npump = length(wp) == 2 ? (8, 4) : (8,)
            nl = hbnlsolve(wp, Npump, src, chain, chaindefs;
                keyedarrays = false, backend = CUDABackend())
            sweep(w; kw...) = hblinsolve(w, chain, chaindefs; nonlinear = nl,
                Nmodulationharmonics = Nmod, keyedarrays = false, kw...)
            d = sweep(ws[1:1]; debuglsys = true)
            A = d.lsys.Asparse
            nrhs = size(d.bnm, 2)
            held = JC.UNIFORMBATCHLIMIT*16*(JC.SparseArrays.nnz(A) +
                2*size(A, 1)*nrhs)
            sweep(ws; backend = CUDABackend())
            GC.gc(); CUDA.reclaim()
            used = CUDA.used_memory()
            sweep(ws; backend = CUDABackend())
            @test CUDA.used_memory() - used < held ÷ 10
        end
    end
    @testset "a failed pivot block is delayed on the device" begin
        # perfectly coupled inductors on a chain, the only path of the
        # direct current of the nodes past them to the port: without a
        # matching of the rows, the nested dissection eliminates such a node
        # before their currents and meets a zero pivot. The device's factors
        # delay the node and converge without a promotion or a perturbed
        # pivot, at k = 1 and short of it, as they do with the node paired
        # with a current, against exact Newton on KLU on the host
        nl(L) = NonlinearInductor(L, sin)
        for k in (1.0, 1 - 1e-12)
            c = Circuit(Any[(:cg1, 1, 0, Capacitor(5.41e-15)), (:cg2, 2, 0, Capacitor(9.5e-13)),
                (:cg3, 3, 0, Capacitor(1.02e-13)), (:cg4, 4, 0, Capacitor(5.22e-14)),
                (:cg5, 5, 0, Capacitor(3.73e-13)), (:j6, 1, 2, nl(1.91e-10)),
                (:l7, 2, 3, Inductor(2.11e-9)), (:l8, 3, 4, Inductor(4.45e-11)),
                (:j9, 4, 5, nl(5.99e-10)), (:cc10, 1, 0, Capacitor(2.11e-15)),
                (:j11, 2, 0, nl(2.35e-10)), (:m12, :l7, :l8, MutualInductor(k)),
                (:p, 1, 0, Port(1; Z0 = 50.0))])
            solve(method; kw...) = hbnlsolve((4.564e10,), (4,),
                [(mode = (1,), port = 1, current = 1.93e-8)], c; dc = true, odd = true,
                even = true, keyedarrays = false, method, kw...)
            ref = solve(Newton())
            @test ref.solverinfo.converged
            for matching in (false, true)
                f = JosephsonCircuits.StructuredLU.structuredfactorization(; matching,
                    precision = Float32)
                sol = solve(NewtonKrylov(preconditioner = FullJacobian(f)); backend = CUDABackend())
                st = sol.solverinfo.stages[end]
                @test sol.solverinfo.converged && !st.promoted && st.perturbedpivots == 0
                @test Array(sol.nodeflux) ≈ ref.nodeflux rtol = 1e-8
            end
            # factors which perturb their pivots are not exact: the linear
            # solve they fail escalates them to cuDSS's
            k == 1 || continue
            perturbing = FullJacobian(JosephsonCircuits.StructuredLU.structuredfactorization(;
                matching = false, perturb = true))
            sol = solve(NewtonKrylov(preconditioner = perturbing); backend = CUDABackend())
            st = sol.solverinfo.stages[end]
            @test sol.solverinfo.converged
            @test st.perturbedpivots > 0 && any(k -> k.escalated, st.krylov)
            @test Array(sol.nodeflux) ≈ ref.nodeflux rtol = 1e-8
        end
    end
    @testset "the failed pivot blocks are delayed together on the device" begin
        # sixteen nodes isolated from the direct current but for perfectly
        # coupled inductors: without a matching of the rows, all their blocks
        # fail in one factorization and are delayed in one round, without a
        # promotion or a perturbed pivot
        nl = NonlinearInductor(2.2e-10, PolynomialCPR([1.0, 0.0, -0.1886]))
        els = Any[(:p, 1, 0, Port(1; Z0 = 50.0))]
        for i in 1:16
            push!(els, (Symbol(:cg, i), Symbol(:c, i), 0, Capacitor(8.41e-13)),
                (Symbol(:la, i), 1, Symbol(:a, i), Inductor(1.8e-10)),
                (Symbol(:lb, i), Symbol(:a, i), Symbol(:b, i), Inductor(3.0e-9)),
                (Symbol(:k, i), Symbol(:a, i), Symbol(:c, i), nl),
                (Symbol(:m, i), Symbol(:la, i), Symbol(:lb, i), MutualInductor(1.0)))
        end
        c = Circuit(els)
        solve(method; kw...) = hbnlsolve((1.858e10,), (4,),
            [(mode = (1,), port = 1, current = 2.7e-8)], c; dc = true, odd = true,
            even = true, keyedarrays = false, method, kw...)
        ref = solve(Newton())
        unmatched = FullJacobian(JosephsonCircuits.StructuredLU.structuredfactorization(;
            matching = false, precision = Float32))
        sol = solve(NewtonKrylov(preconditioner = unmatched); backend = CUDABackend())
        @test ref.solverinfo.converged && sol.solverinfo.converged
        st = sol.solverinfo.stages[end]
        @test !st.promoted && st.perturbedpivots == 0
        @test Array(sol.nodeflux) ≈ ref.nodeflux rtol = 1e-8
        # the direct method on the device, cuDSS without matching, replaces
        # the pivots of the blocks singular in its order, and its record
        # counts them
        dsol = solve(Newton(); backend = CUDABackend())
        @test dsol.solverinfo.converged && dsol.solverinfo.stages[end].perturbedpivots > 0
        @test Array(dsol.nodeflux) ≈ ref.nodeflux rtol = 1e-8
        # cuDSS with its matching, which structured factors that perturb
        # their pivots escalate to, keeps those pivots
        fallback = FullJacobian(JosephsonCircuits.fallbackfactorization(CUDABackend()))
        esol = solve(NewtonKrylov(preconditioner = fallback); backend = CUDABackend())
        @test esol.solverinfo.converged && 10*esol.solverinfo.stages[end].perturbedpivots <
            dsol.solverinfo.stages[end].perturbedpivots
        @test Array(esol.nodeflux) ≈ ref.nodeflux rtol = 1e-8
    end
    @testset "the device names its failed pivot blocks from its own elimination" begin
        # sixteen nodes whose direct current only perfectly coupled inductors
        # tie to the port, none paired with a current: their blocks fail in
        # single precision device factors, whose statuses name the failed steps of the first level
        # where any fails, as the host's elimination of the same analysis
        # finds them, without the host's factors
        JC = JosephsonCircuits
        SL = JC.StructuredLU
        nl = NonlinearInductor(2.2e-10, PolynomialCPR([1.0, 0.0, -0.1886]))
        els = Any[(:p, 1, 0, Port(1; Z0 = 50.0))]
        for i in 1:16
            push!(els, (Symbol(:cg, i), Symbol(:c, i), 0, Capacitor(8.41e-13)),
                (Symbol(:la, i), 1, Symbol(:a, i), Inductor(1.8e-10)),
                (Symbol(:lb, i), Symbol(:a, i), Symbol(:b, i), Inductor(3.0e-9)),
                (Symbol(:k, i), Symbol(:a, i), Symbol(:c, i), nl),
                (Symbol(:m, i), Symbol(:la, i), Symbol(:lb, i), MutualInductor(1.0)))
        end
        d = hbnlsolve((1.858e10,), (4,), [(mode = (1,), port = 1, current = 2.7e-8)],
            Circuit(els); dc = true, odd = true, even = true, keyedarrays = false,
            method = Newton(), debugJacobian = true, backend = CUDABackend())
        plan = JC.PreconditionerPlan{typeof(d.Amatrixmodes),Nothing}(
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout, d.Amatrixmodes, nothing, d.paired)
        JC.setpoint!(d.sys, d.xr)
        f = JC.factorizationlayout(StructuredFactorization(precision = Float32),
            d.modelayout; backend = CUDABackend(), preconditioner = true)
        S = first(last(JC.sizedcoupling(plan, FullJacobian(f), d.sys, f; budget = typemax(Int))))
        phimatrix = JC.cosphimatrix(d.sys)
        F = SL.devicefactors(S, CUDABackend())
        F.floor = 0.0
        e = try
            SL.refactor!(F, phimatrix)
            nothing
        catch err
            err
        end
        @test e isa SingularException
        device = SL.devicefailedsteps(F, e.info)
        SL.assembleinputs!(S, Array(phimatrix))
        G = SL.inputworkspace(S; check = false)
        G.pivotfloor = 0.0
        host = SL.failedsteps!(SL.equilibrate!(G))
        level = zeros(Int, length(S.symbolic.steps))
        for (l, steps) in enumerate(S.symbolic.levels), k in steps
            level[k] = l
        end
        @test !isempty(device) &&
            sort(device) == sort(filter(k -> level[k] == minimum(level[host]), host))
        @test hostbytes(() -> SL.devicefailedsteps(F, e.info)) <
            sizeof(Float32)*sum(prod, S.symbolic.shapes)
    end
    @testset "the device holds a delayed step's pivot to its threshold" begin
        # a path of three nodes and a saddle pair whose second node was
        # delayed: the levels put step 5 at pivot position 4 and step 3 at
        # 5. A pivot between the ordinary threshold and the delayed one
        # fails the delayed step and passes the other, in the compact and
        # the dense pivot kernels as on the host
        SL = JosephsonCircuits.StructuredLU
        A = Float32[3 1 0 0 0; 1 3 1 0 0; 0 1 3 0 0; 0 0 0 1 1f-5; 0 0 0 1 0]
        pattern = Dict((i, j) => true for i in 1:5, j in 1:5 if A[i, j] != 0)
        d = A[5, 5] - A[5, 4]*A[4, 5]/A[4, 4]
        tiny = SL.delayedpivot(Float32)
        for dense in (false, true)
            f = SL.structuredfactorization(1; order = [1, 2, 3, 5, 4], matching = false, dense)
            P = SL.symbolic(pattern, SL.UniformPartition(1, 5), SL.ScalarModes(), 1, f;
                delayed = [5])
            D = SL.deviceschedule(P)
            @test D.position[[3, 5]] == [5, 4]
            for k in (3, 5)
                q = D.position[k]
                buf = zeros(Float32, D.length)
                buf[D.offset[P.steps[k].pivot] + 1] = d
                status = CUDA.zeros(Int32, 5); counter = CUDA.zeros(Int32, 2)
                steps = CuArray(Int32.(D.step))
                if dense
                    g = only(i for i in 1:length(D.registers)÷4 if D.registers[4i] == q)
                    SL.devcheckpivots!(CUDABackend(), 1)(CuArray(buf), status, counter, 0f0,
                        P.delayedfrom, tiny, steps, CuArray(D.registers), 1, g; ndrange = 1)
                else
                    g = only(i for i in 1:length(D.modes)÷3 if D.modes[3i - 1] == q)
                    SL.devfactormodes!(CUDABackend(), 1)(CuArray(buf), CUDA.zeros(Int32, 5),
                        status, counter, 0f0, P.delayedfrom, tiny, steps, CuArray(D.modes),
                        CuArray(Int32[1]), CuArray(Int32[1]), 1, 1, g; ndrange = 1)
                end
                @test (Array(counter)[2] != 0) == (k == 5) ==
                    (abs(d) <= SL.smallpivot(Float32, k, P.delayedfrom, tiny))
            end
        end
    end

    @testset "a lossy coupled inductor on the device" begin
        # a complex coupled inductance is conjugated at the negative
        # frequency modes, the idlers of the sweep, on the device as on the
        # host; and with an inductor across the coupled one, a term of the
        # inverse inductance beside the coupled inductor's own current
        coupled(extra...) = Circuit(Any[(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:L1, 1, 3, Inductor(1e-9*(1 - 0.05im))),
            (:C1, 3, 2, Capacitor(100e-15)),
            (:Lj1, 2, 0, JosephsonJunction(1000e-12)),
            (:C2, 2, 0, Capacitor(1000e-15)),
            (:L2, 4, 0, Inductor(1e-9)), (:C4, 4, 0, Capacitor(100e-15)),
            (:K1, :L1, :L2, MutualInductor(0.3)), extra...])
        ws = 2*pi*(4.5:0.25:5.0)*1e9
        sweep(c; kw...) = hbsolve(ws, (2*pi*4.75001e9,),
            [(mode = (1,), port = 1, current = 0.00565e-6)], (2,), (8,), c;
            keyedarrays = false, returnQE = false, returnCM = false,
            returnnbar = false,
            kw...).linearized
        for c in (coupled(), coupled((:L3, 1, 3, Inductor(3e-9))))
            ra = sweep(c)
            rb = sweep(c; backend = CUDABackend())
            @test agree(ra.S, rb.S)
        end
    end

    @testset "the probe solves report their device errors" begin
        # a cluster probe's block diagonal solves on device vectors and
        # returns without waiting: its device-side error information is read
        # at the end of the nonlinear solve (`checksolves`), as the
        # factorization's own is, and reported once
        JC = JosephsonCircuits
        d = hbnlsolve((w1,w2), (8,4), src2, circuit, defs; dc = true,
            odd = true, even = true, backend = CUDABackend(),
            debugJacobian = true)
        mk(spec) = JC.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout; Amatrixmodes = d.Amatrixmodes,
            spec = spec)
        x = CuArray(0.3*randn(length(d.xr)))
        r = CuArray(randn(length(d.xr))); z = similar(r)
        pc = mk(Clusters())
        JC.updatepreconditioner!(pc, x)
        JC.applypreconditioner!(z, pc, r)
        F = pc.clusterprobe.bd.cache.factorization
        CUDSS.cudss_set(F.solver, "info", 19)
        @test_throws "information 19 after the last" JC.checksolves(pc)
        @test isnothing(JC.checksolves(pc))
    end

    @testset "two pump node blocks of a chain" begin
        # the default two pump preconditioner, single precision node blocks
        # in the nested dissection, on a chain, against the host
        JC = JosephsonCircuits
        line, ldefs = testchaincircuit(16)
        two(; kw...) = hbnlsolve((w1,w2), (8,4), src2, line, ldefs; dc = true,
            odd = true, even = true, kw...)
        ra = two(); rb = two(backend = CUDABackend())
        @test rb.solverinfo.converged
        @test agree(ra.S, rb.S)
    end

    @testset "two pump node blocks of a lattice" begin
        # the same on a 10 x 10 junction lattice, whose dissection fills its
        # separators
        JC = JosephsonCircuits
        site(i, j) = string(10(i - 1) + j)
        net = Any[("P1", site(1, 1), "0", Port(1; Z0 = 50.0)),
            ("P2", site(10, 10), "0", Port(2; Z0 = 50.0))]
        for i in 1:10, j in 1:10
            push!(net, ("Cg$(i)_$(j)", site(i, j), "0", Capacitor(60e-15)))
            for (a, b, o) in ((i + 1, j, "v"), (i, j + 1, "h"))
                (a <= 10 && b <= 10) || continue
                push!(net, ("J$(o)$(i)_$(j)", site(i, j), site(a, b),
                    JosephsonJunction(IctoLj(3.4e-6))))
                push!(net, ("C$(o)$(i)_$(j)", site(i, j), site(a, b),
                    Capacitor(40e-15)))
            end
        end
        lattice = Circuit(net)
        src = [(mode = (1, 0), port = 1, current = 1.1e-6),
            (mode = (0, 1), port = 1, current = 1.1e-6)]
        two(; kw...) = hbnlsolve((2pi*7.12e9, 2pi*6.4e9), (8, 4), src, lattice;
            dc = true, odd = true, even = true, kw...)
        ra = two(); rb = two(backend = CUDABackend())
        @test rb.solverinfo.converged
        @test agree(ra.S, rb.S)
    end

    @testset "the device's node blocks are the Jacobian" begin
        # the structured node blocks of the default two pump
        # preconditioner on a line of junctions with resonators, which the
        # device eliminates in its nested dissection: pieces a junction
        # couples, a resonator's of its linear terms alone and the fill
        # between separators, assembled at two points in turn
        JC = JosephsonCircuits
        net = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
        for i in 1:12
            a, b, r = string(i), string(i + 1), "r$(i)"
            push!(net, ("J$(i)", a, b, JosephsonJunction(IctoLj(3.4e-6))),
                ("Cj$(i)", a, b, Capacitor(55e-15)), ("Cg$(i)", b, "0",
                Capacitor(30e-15)), ("Cc$(i)", b, r, Capacitor(15e-15)),
                ("Cr$(i)", r, "0", Capacitor(2.8e-12)),
                ("Lr$(i)", r, "0", Inductor(170e-12)))
        end
        push!(net, ("P2", "13", "0", Port(2; Z0 = 50.0)))
        src = [(mode = (1, 0), port = 1, current = 1.1e-6),
            (mode = (0, 1), port = 1, current = 1.1e-6)]
        d = hbnlsolve((2pi*7.12e9, 2pi*6.4e9), (3, 2), src, Circuit(net);
            dc = true, odd = true, even = true, backend = CUDABackend(),
            debugJacobian = true)
        rng = JC.Random.MersenneTwister(3)
        r = CuArray(randn(rng, length(d.xr)))
        z = similar(r); Jz = similar(r)
        # the structured factors on the device: the host's plan, in the
        # nested dissection of the node graph, eliminated level by level;
        # their solves against the host's factors of the same plan, in each
        # precision, at the same points
        dh = hbnlsolve((2pi*7.12e9, 2pi*6.4e9), (3, 2), src, Circuit(net);
            dc = true, odd = true, even = true, debugJacobian = true)
        mkpc(s, f) = JC.ModeCouplingPreconditioner(s.sys, s.Amatrixindicesaliased,
            s.Amatrixconjindices, s.Rbnm, s.Nmodes, s.Nbranches, s.Nfreq,
            s.modelayout; Amatrixmodes = s.Amatrixmodes, spec = FullJacobian(f))
        rh = Array(r); zh = similar(rh)
        for (T, tol) in ((Float64, 1e-10), (Float32, 1e-2))
            ps = mkpc(d, StructuredFactorization(precision = T))
            ph = mkpc(dh, JC.StructuredLU.structuredfactorization(;
                order = :dissection, precision = T))
            for x in (0.3*randn(rng, length(d.xr)), 0.1*randn(rng, length(d.xr)))
                JC.updatepreconditioner!(ps, CuArray(x))
                JC.updatepreconditioner!(ph, x)
                @test ps.cache.factorization isa JC.StructuredLU.DeviceFactors{T}
                JC.applypreconditioner!(z, ps, r)
                JC.applypreconditioner!(zh, ph, rh)
                @test norm(Array(z) - zh)/norm(zh) < tol
                T === Float64 || continue
                JC.jacobianvectorproduct!(Jz, d.sys, z)
                @test norm(Jz - r)/norm(r) < 1e-9
            end
        end
        # double precision node blocks beyond the register LU's rows: the
        # recursive LU, the panels solved by blocks of columns and the pivot
        # solves a block of threads each, against the host's factors
        d6 = hbnlsolve((2pi*7.12e9, 2pi*6.4e9), (6, 4), src, Circuit(net);
            dc = true, odd = true, even = true, backend = CUDABackend(),
            debugJacobian = true)
        dh6 = hbnlsolve((2pi*7.12e9, 2pi*6.4e9), (6, 4), src, Circuit(net);
            dc = true, odd = true, even = true, debugJacobian = true)
        ps = mkpc(d6, StructuredFactorization(precision = Float64))
        ph = mkpc(dh6, JC.StructuredLU.structuredfactorization(;
            order = :dissection, precision = Float64))
        x = 0.3*randn(rng, length(d6.xr))
        r6 = CuArray(randn(rng, length(d6.xr))); z6 = similar(r6)
        JC.updatepreconditioner!(ps, CuArray(x))
        JC.updatepreconditioner!(ph, x)
        F6 = ps.cache.factorization
        @test F6.symbolic.m > JC.StructuredLU.PANELBLOCK && !JC.StructuredLU.registered(F6)
        JC.applypreconditioner!(z6, ps, r6)
        zh6 = similar(x); JC.applypreconditioner!(zh6, ph, Array(r6))
        @test norm(Array(z6) - zh6)/norm(zh6) < 1e-10
        # the growth recovery's shift: the double precision factors shifted
        # to K(jw + sigma) solve the Jacobian plus the explicit shift
        # sigma (G + 2jwC) + sigma^2 C, and differ from the unshifted ones
        ps = mkpc(d, StructuredFactorization(precision = Float64))
        x = CuArray(0.3*randn(rng, length(d.xr)))
        JC.updatepreconditioner!(ps, x)
        z0 = similar(r); JC.applypreconditioner!(z0, ps, r)
        σ = JC.RECOVERYSHIFT*2pi*7.12e9
        @test JC.shiftfactors!(ps.cache.factorization, σ, d.sys)
        JC.updatepreconditioner!(ps, x)
        JC.applypreconditioner!(z, ps, r)
        SA = JC.SparseArrays
        G, C = SA.SparseMatrixCSC(d.sys.Gnm), SA.SparseMatrixCSC(d.sys.Cnm)
        w = Array(d.sys.wmodesm.diag)
        S = sparse_complex_to_real(SA.SparseMatrixCSC{ComplexF64,Int}(σ*(G + 2im*C*Diagonal(w)) +
            σ^2*C), d.modelayout, d.modelayout)
        JC.jacobianvectorproduct!(Jz, d.sys, z)
        @test norm(Array(Jz) + S*Array(z) - rh)/norm(rh) < 1e-9
        @test norm(z - z0)/norm(z0) > 1e-4
    end

    @testset "single precision cuDSS factors as the preconditioner" begin
        # A preconditioner's factors only have to make the Krylov solve
        # converge, not carry the accuracy of the answer, so they may be
        # held in single precision while the iteration stays double;
        # `applypreconditioner!` converts the residual down and the
        # correction back. cuDSS honours a precision, as the structured
        # factorization does: KLU and UMFPACK are compiled for double and
        # promote a single precision matrix.
        ra = hbnlsolve((w1,), (8,), src1, circuit, defs; method = NewtonKrylov())
        its = Int[]
        for prec in (nothing, Float32)
            f = CUDSSFactorization(; precision = prec)
            @test JosephsonCircuits.factorizationprecision(f) === prec
            rb = hbnlsolve((w1,), (8,), src1, circuit, defs;
                backend = CUDABackend(),
                method = NewtonKrylov(preconditioner = FullJacobian(f)))
            @test rb.solverinfo.converged
            # the preconditioner does not enter the answer, only the path
            @test agree(ra.S, rb.S)
            push!(its, sum(st.iterations for st in rb.solverinfo.stages))
        end
        # and it does not cost the solve any Newton steps
        @test its[2] <= its[1] + 2

        # single precision factors of a double precision iteration are a
        # preconditioner, not an exact solve, and their escalation
        # refactorizes the same coupling set in the iteration's precision,
        # after which the preconditioner solve is exact
        d = hbnlsolve((w1,), (8,), src1, circuit, defs;
            backend = CUDABackend(), debugJacobian = true)
        # the default of one tone, on a device and on the host, is single
        # precision structured factors
        plan = JosephsonCircuits.PreconditionerPlan{typeof(d.Amatrixmodes),Nothing}(
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout, d.Amatrixmodes, nothing, d.paired)
        auto(backend) = first(JosephsonCircuits.resolveautomatic(d.sys, plan,
            backend))
        for backend in (CUDABackend(), JosephsonCircuits.CPU())
            a = auto(backend)
            @test a isa FullJacobian && a.factorization isa StructuredFactorization
            @test a.factorization.precision === Float32
        end
        # eight SNAIL resonators on one flux line: the promoted current of
        # each coupled inductor gives zero diagonal rows, which the default's
        # matching of row blocks pairs with their columns, so that no pivot
        # is singular; its solves take one Krylov iteration a Newton step
        snails = Any[(:p1, 1, 0, Port(1; Z0 = 50.0))]
        for i in 1:8
            o = 1 + 5*(i - 1); b = 41 + i
            push!(snails, (Symbol(:cc, i), 1, o + 1, Capacitor(0.048e-12)),
                (Symbol(:lr, i), o + 1, o + 2, Inductor(0.533e-9*(1 + 0.02*(i - 1)))),
                (Symbol(:cr, i), o + 1, 0, Capacitor(0.5e-12)),
                (Symbol(:ja, i), o + 2, 0, JosephsonJunction(60e-12/0.29)),
                (Symbol(:ca, i), o + 2, 0, Capacitor(0.29*10e-15)),
                (Symbol(:ll, i), o + 2, o + 3, Inductor(34e-12)))
            for (j, (a, c)) in enumerate(((o + 3, o + 4), (o + 4, o + 5), (o + 5, 0)))
                push!(snails, (Symbol(:j, i, :_, j), a, c, JosephsonJunction(60e-12)),
                    (Symbol(:c, i, :_, j), a, c, Capacitor(10e-15)))
            end
            push!(snails, (Symbol(:ldc, i), b, i == 8 ? 0 : b + 1, Inductor(0.74e-12)),
                (Symbol(:k, i), Symbol(:ll, i), Symbol(:ldc, i), MutualInductor(0.999)))
        end
        push!(snails, (:p2, 42, 0, Port(2; Z0 = 1000.0)))
        flux = [(mode = (0,), port = 2, current = 159e-6),
            (mode = (1,), port = 2, current = 4.7e-6)]
        sk = (; dc = true, odd = true, even = true, backend = CUDABackend())
        rs = hbnlsolve((2*pi*16.038e9,), (16,), flux, Circuit(snails); sk...)
        st = rs.solverinfo.stages[end]
        @test rs.solverinfo.converged
        @test !st.promoted && st.perturbedpivots == 0
        # the solve the verdict is taken from is held to the forcing of
        # an exact step, beyond one step of single precision factors
        @test all(k -> k.role === :accept || k.iterations == 1, st.krylov)
        ds = hbnlsolve((2*pi*16.038e9,), (16,), flux, Circuit(snails);
            debugJacobian = true, sk...)
        ps = JosephsonCircuits.ModeCouplingPreconditioner(ds.sys,
            ds.Amatrixindicesaliased, ds.Amatrixconjindices, ds.Rbnm,
            ds.Nmodes, ds.Nbranches, ds.Nfreq, ds.modelayout;
            Amatrixmodes = ds.Amatrixmodes, spec = JosephsonCircuits.Automatic())
        JosephsonCircuits.updatepreconditioner!(ps, CuArray(ds.xr))
        @test ps.promotions == 0 && ps.perturbations == 0
        @test ps.factorization isa StructuredFactorization
        dh = hbnlsolve((2*pi*16.038e9,), (16,), flux, Circuit(snails);
            debugJacobian = true, dc = true, odd = true, even = true)
        ph = JosephsonCircuits.ModeCouplingPreconditioner(dh.sys,
            dh.Amatrixindicesaliased, dh.Amatrixconjindices, dh.Rbnm,
            dh.Nmodes, dh.Nbranches, dh.Nfreq, dh.modelayout;
            Amatrixmodes = dh.Amatrixmodes,
            spec = FullJacobian(JosephsonCircuits.KLUFactorization()))
        JosephsonCircuits.updatepreconditioner!(ph, ds.xr)
        rh = randn(JosephsonCircuits.Random.MersenneTwister(6), length(ds.xr))
        zd = CuArray(similar(rh))
        zh = similar(rh)
        JosephsonCircuits.applypreconditioner!(zh, ph, rh)
        # an eight by eight junction mesh under two pumps with a pair of
        # nearly resonant tanks joined by a junction hung off its middle:
        # single precision rounds the tanks' near cancellation to a
        # singular pivot, the default's factors are promoted to double
        # precision, and the node fluxes agree with host KLU's
        Ljm = 2.067833848e-15/(2pi*3.4e-6)
        nm(i, j) = (i - 1)*8 + j
        mesh = Any[(:p1, 1, 0, Port(1; Z0 = 50.0))]
        for i in 1:8, j in 1:8
            k = nm(i, j)
            push!(mesh, (Symbol(:cg, k), k, 0, Capacitor(45e-15)))
            j < 8 && push!(mesh, (Symbol(:jh, k), k, nm(i, j + 1),
                JosephsonJunction(Ljm)),
                (Symbol(:ch, k), k, nm(i, j + 1), Capacitor(55e-15)))
            i < 8 && push!(mesh, (Symbol(:jv, k), k, nm(i + 1, j),
                JosephsonJunction(Ljm)),
                (Symbol(:cv, k), k, nm(i + 1, j), Capacitor(55e-15)))
        end
        push!(mesh, (:p2, 64, 0, Port(2; Z0 = 50.0)))
        wpm, wsm = 2pi*7.12e9, 2pi*6.4e9
        Lt = 1e-9
        Ct = (1 - 1e-9)/((2wpm - wsm)^2*Lt)
        push!(mesh, (:pcc, nm(4, 4), 65, Capacitor(1e-15)),
            (:pl1, 65, 0, Inductor(Lt)), (:pc1, 65, 0, Capacitor(Ct - 1e-15)),
            (:pl2, 66, 0, Inductor(Lt)), (:pc2, 66, 0, Capacitor(Ct)),
            (:plink, 65, 66, JosephsonJunction(Lt)))
        msrc = [(mode = (1, 0), port = 1, current = 1.1e-6),
            (mode = (0, 1), port = 1, current = 1.1e-6)]
        mk = (; dc = true, odd = true, even = true)
        md = hbnlsolve((wpm, wsm), (8, 4), msrc, Circuit(mesh); mk...,
            backend = CUDABackend())
        mh = hbnlsolve((wpm, wsm), (8, 4), msrc, Circuit(mesh); mk...,
            method = NewtonKrylov(preconditioner = FullJacobian(JosephsonCircuits.KLUFactorization())))
        @test md.solverinfo.converged && mh.solverinfo.converged
        @test md.solverinfo.stages[end].promoted
        @test agree(md.nodeflux, mh.nodeflux; rtol = 1e-9)
        # a pair of SQUIDs whose single precision pivot vanishes at a later
        # Newton point, past the matching of the first: its block is delayed
        # there, in single precision
        squids, ssrc, ws = testsquidpaircircuit()
        sk = (; dc = true, odd = true, even = true, rtol = 1e-13)
        sd = hbnlsolve((ws,), (4,), ssrc, squids; sk..., backend = CUDABackend())
        sh = hbnlsolve((ws,), (4,), ssrc, squids; sk...,
            method = NewtonKrylov(preconditioner = FullJacobian(JosephsonCircuits.KLUFactorization())))
        @test sd.solverinfo.converged && !sd.solverinfo.stages[end].promoted
        @test sd.solverinfo.stages[end].perturbedpivots == 0
        @test agree(sd.nodeflux, sh.nodeflux; rtol = 1e-12)
        # the double precision structured factors of the SNAILs take the
        # host's plan, matched at the first point, and their solve agrees
        # with host KLU's
        pt = JosephsonCircuits.ModeCouplingPreconditioner(ds.sys,
            ds.Amatrixindicesaliased, ds.Amatrixconjindices, ds.Rbnm,
            ds.Nmodes, ds.Nbranches, ds.Nfreq, ds.modelayout;
            Amatrixmodes = ds.Amatrixmodes,
            spec = FullJacobian(StructuredFactorization(precision = Float64)))
        JosephsonCircuits.updatepreconditioner!(pt, CuArray(ds.xr))
        @test pt.promotions == 0 && pt.perturbations == 0
        @test pt.cache.factorization.symbolic.rowperm != pt.cache.factorization.symbolic.perm
        JosephsonCircuits.applypreconditioner!(zd, pt, CuArray(rh))
        @test Array(zd) ≈ zh rtol = 1e-8
        pc =JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout; Amatrixmodes = d.Amatrixmodes,
            spec = FullJacobian(CUDSSFactorization(precision = Float32)))
        @test !JosephsonCircuits.isexactpreconditioner(pc)
        x = CuArray(0.3*randn(length(d.xr)))
        r = CuArray(randn(length(d.xr)))
        z = similar(r); Jz = similar(r)
        # the relative residual of the preconditioner solve against the
        # exact matrix-free product at the same point
        function pcresidual()
            JosephsonCircuits.updatepreconditioner!(pc, x)
            JosephsonCircuits.applypreconditioner!(z, pc, r)
            JosephsonCircuits.jacobianvectorproduct!(Jz, d.sys, z)
            return norm(Jz - r)/norm(r)
        end
        single = pcresidual()
        @test single < 1e-3
        # device-side error information the single precision solves leave
        # is reported before the promotion changes the preconditioner, which
        # keeps and refactorizes the factors it holds
        held = (pc.plan, pc.factorization, pc.P, pc.cache.factorization)
        CUDSS.cudss_set(pc.cache.factorization.solver, "info", 19)
        @test_throws "information 19 after the last" JosephsonCircuits.escalatepreconditioner!(pc)
        @test all(map(===, held, (pc.plan, pc.factorization, pc.P,
            pc.cache.factorization)))
        @test pcresidual() < 1e-3
        @test pc.cache.factorization === held[end]
        @test JosephsonCircuits.escalatepreconditioner!(pc)
        @test JosephsonCircuits.isexactpreconditioner(pc)
        @test pc.factorization.precision === Float64
        double = pcresidual()
        @test double < 1e-9
        @test double < single/100
    end

    # the circuit in time on the device: the solve through the device
    # sparse products, the assembly plan and the batched LU, its tangent and
    # its adjoint on cuDSS, against the host
    @testset "a polynomial relation in the transient on the device" begin
        # the transient reads the same table: its residual and Jacobian on
        # the device, its tangent and adjoint, and a batch, on a circuit
        # holding one polynomial junction and one Josephson one
        taylor(n) = [k % 2 == 1 ? (-1.0)^((k-1)÷2)/prod(1.0:k) : 0.0 for k in 1:n]
        circuit = Circuit([
            ("p1", "1", "0", Port(1)), ("c1", "1", "2", Capacitor(100e-15)),
            ("jj", "2", "3", JosephsonJunction(1e-9)),
            ("lj", "3", "0", NonlinearInductor(1e-9, PolynomialCPR([1.0, 0.25, -1/6]))),
            ("c2", "2", "0", Capacitor(1e-12))])
        drive(t) = t <= 0 ? 0.0 : 0.3e-6*sinpi(2*3e9*t)
        prob = transientproblem(circuit; sources = [TransientSource(1, drive)])
        args = ((0.0, 0.5e-9),)
        host = transientsolve(prob, args...; dt = 2e-12, record = :phases,
            rtol = 1e-12)
        device = transientsolve(prob, args...; dt = 2e-12, record = :phases,
            rtol = 1e-12, backend = CUDABackend())
        @test agree(host.outgoing, device.outgoing; rtol = 1e-8)
        currents = [1e-8*sinpi(2*1.1e9*t) for _ in 1:1, t in host.times]
        @test agree(transienttangent(host, currents).outgoing,
            transienttangent(device, currents).outgoing; rtol = 1e-8)
        weights = [cospi(2*1.7e9*t) for _ in 1:1, t in host.times]
        @test agree(transientadjoint(host, weights).currents,
            transientadjoint(device, weights).currents; rtol = 1e-8)
        # a batch, whose stage Jacobian averages the derivative of the
        # relation over the two stages
        half = transientproblem(prob;
            sources = [TransientSource(1, t -> drive(t)/2)])
        bh = transientsolve([prob, half], args...; dt = 2e-12, record = :phases,
            rtol = 1e-12)
        bd = transientsolve([prob, half], args...; dt = 2e-12, record = :phases,
            rtol = 1e-12, backend = CUDABackend())
        @test agree(bh.outgoing, bd.outgoing; rtol = 1e-8)
    end

    @testset "the batched LU of the transient on the device" begin
        # a junction mesh, whose dissection's separators are dense blocks the
        # device substitutes through their inverses, driven at seventeen
        # strengths, more than a uniform cuDSS batch holds: the device's
        # batched LU against its host reference, which factorizes the same
        # way, and against cuDSS, which pivots; each condition is the one
        # solved alone, in its arrays and its counts
        site(i, j) = "n$(i)_$(j)"
        netlist = Any[("P1", site(1, 1), "0", Port(1)), ("P2", site(6, 6), "0", Port(2))]
        for i in 1:6, j in 1:6
            push!(netlist, ("C$(i)_$(j)", site(i, j), "0", Capacitor(50e-15)))
            i < 6 && push!(netlist, ("Jv$(i)_$(j)", site(i, j), site(i + 1, j), JosephsonJunction(100e-12)))
            j < 6 && push!(netlist, ("Jh$(i)_$(j)", site(i, j), site(i, j + 1), JosephsonJunction(100e-12)))
        end
        base = transientproblem(Circuit(netlist); sources = [TransientSource(1, t -> 0.0)])
        make(a) = transientproblem(base; sources = [TransientSource(1, let a = a; t -> t <= 0 ? 0.0 : a*sinpi(2*5e9*t); end)])
        problems = make.(range(0.5e-6, 3e-6; length = 17))
        lu = BatchedLUFactorization()
        solve(ps, backend, f) = transientsolve(ps, (0.0, 60e-12); dt = 1e-12, record = :states, backend, factorization = f)
        host = solve(problems, JosephsonCircuits.CPU(), lu)
        device = solve(problems, CUDABackend(), lu)
        pivoted = solve(problems, CUDABackend(), CUDSSFactorization())
        # the batched LU is the device's default
        @test Array(solve(problems, CUDABackend(), nothing).outgoing) == Array(device.outgoing)
        @test JosephsonCircuits.staticplan!(JosephsonCircuits.transientsystem(base, 1e-12, LobattoIIIA(), CUDABackend(), lu)).nblocks > 0
        for q in (:outgoing, :flux, :rate, :stages)
            @test Array(getproperty(device, q)) ≈ getproperty(host, q) rtol=1e-9 atol=1e-14
            @test Array(getproperty(device, q)) ≈ Array(getproperty(pivoted, q)) rtol=1e-9 atol=1e-14
        end
        @test device.stats.newtoncorrections == host.stats.newtoncorrections
        for j in (1, 9, 17)
            alone = solve([problems[j]], CUDABackend(), lu)
            @test device[j].stats == alone.stats
            @test Array(device.outgoing)[:, :, j] == Array(alone.outgoing)[:, :, 1]
        end
        # a zero static pivot of one condition is reported for it alone: the
        # sequence of a diagonally dominant matrix, the second condition's
        # values emptying its diagonal
        JC = JosephsonCircuits
        small = JC.staticluplan(2, [1, 2, 1, 2], [1, 1, 2, 2], ComplexF64[2, 1, 1, 2])
        bf = JC.staticbatchfactor(small, CUDABackend(), ComplexF64, 4, 2; values = CuArray(ComplexF64[2 0; 1 1; 1 1; 2 0]))
        failed = try
            JC.staticfactorize!(bf, CUDABackend(), [1, 2])
        catch e
            e
        end
        @test failed isa JC.StaticPivotError && failed.conditions == [2]
        # a pivot grown past KLU's refactorization bound is reported alike,
        # and a response whose stage pair meets it moves to cuDSS: the
        # tangent's stage pair of an rf SQUID at forty steps of its plasma
        # period, at the phase where its first stage's stiffness cancels, on
        # the device's static sequence; and a record of the SQUID at rest
        # whose phases at three steps are set there: its tangent moves to
        # cuDSS at the first of them and is the host's KLU tangent
        Lj, Ls = 330e-12, 500e-12
        squid = transientproblem(Circuit([(:p1, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(20e-15)),
            (:j, 2, 0, JosephsonJunction(Lj)), (:l, 2, 0, Inductor(Ls)), (:c, 2, 0, Capacitor(200e-15))]);
            sources = [TransientSource(1, 0.0)])
        h = 2pi*sqrt(220e-15/(1/Lj + 1/Ls))/40
        ssys = JC.transientsystem(squid, h, LobattoIIIA(), JC.CPU(), JC.KLUFactorization())
        sf = JC.stagefactor(ssys, 1, 1; adjoint = false)
        JC.stagefactor!(sf, ssys, zeros(1, 1, 2), nothing)
        A0 = copy(sf.matrices[1])
        splan = JC.staticluplan(size(A0, 1), JC.stagepositions(A0)..., copy(JC.SparseArrays.nonzeros(A0)))
        JC.stagefactor!(sf, ssys, fill(acos(-Lj/Ls) + 1e-6, 1, 1, 2), nothing)
        bf = JC.staticbatchfactor(splan, CUDABackend(), Float64, JC.SparseArrays.nnz(A0), 1;
            values = CuArray(reshape(copy(JC.SparseArrays.nonzeros(sf.matrices[1])), :, 1)))
        @test_throws JC.StaticPivotError JC.staticfactorize!(bf, CUDABackend(), [1])
        rest(backend) = transientsolve(squid, (0.0, 40h); dt = h, record = :phases, backend)
        hs, ds = rest(JC.CPU()), rest(CUDABackend())
        hs.phases[:, :, 11:13] .= acos(-Lj/Ls)
        copyto!(ds.phases, hs.phases)
        currents = [1e-8*sinpi(t/(10h)) for _ in 1:1, t in hs.times]
        kept = TransientReuse()
        tangent = transienttangent(ds, currents; reuse = kept)
        @test first(kept.tangent).stages.factors[1].moved == [1]
        @test agree(transienttangent(hs, currents).outgoing, tangent.outgoing; rtol = 1e-10)
        # the moved condition's cuDSS batch is read with the response's
        # factors: an error its information holds is reported
        rescued = first(kept.tangent).stages
        CUDSS.cudss_set(rescued.factors[1].rescue.factor.factors[1].solver, "info", 1)
        @test_throws ErrorException JC.checkfactors(rescued)
        # the device's factors are the host's bit for bit, on the mesh's
        # stepping matrix and on its real parts, as a response's stage pair,
        # by one block per condition and by the parts' blocks, the dense
        # blocks in shared memory and, without room for them there, in place;
        # the inverses of the blocks, formed in shared memory with them or
        # after them, alike bit for bit
        hsys = JC.transientsystem(base, 1e-12, LobattoIIIA(), JosephsonCircuits.CPU(), lu)
        arow, acol = JC.stagepositions(hsys.collocation.cjacobian)
        nj = length(hsys.lmolj)
        cvals = zeros(ComplexF64, length(arow), 1)
        JC.stagevalues!(cvals, hsys, nothing, reshape(collect(range(-0.5, 1.0; length = nj)), :, 1), zeros(nj, 0), [true])
        ext = Base.get_extension(JosephsonCircuits, :JosephsonCircuitsCUDAExt)
        for v in (vec(cvals), real.(vec(cvals)))
            P = JC.staticluplan(size(hsys.jacobian, 1), arow, acol, v; most = 4)
            hlu, hdinv = zeros(eltype(v), P.nslots), zeros(eltype(v), P.n)
            @test JC.staticfactor!(hlu, hdinv, P, v) == 0
            bf = JC.staticbatchfactor(P, CUDABackend(), eltype(v), length(v), 1; values = CuArray(reshape(v, :, 1)))
            JC.staticfactorize!(bf, CUDABackend(), [1])
            @test Array(bf.lu)[:, 1] == hlu && Array(bf.dinv)[:, 1] == hdinv
            routes = [ext.factorroute(bf, 1; ctas) for ctas in (0, P.parts)]
            @test !isnothing(routes[2][1]) && routes[2][1].nb >= 2 && all(r -> r[2] > 0, routes)
            inverses = nothing
            for (F, room) in routes, r in (room, 0)
                fill!(bf.lu, 0); fill!(bf.linv, 0); fill!(bf.uinv, 0)
                ext.launchfactor(bf, 1, (F, r))
                r == 0 && JC.staticinvertkernel!(CUDABackend(), JC.STATICLUGROUP)(bf.linv, bf.uinv, bf.lu, bf.dinv,
                    bf.conds, bf.device, P.nblocks, 0; ndrange = JC.STATICLUGROUP*P.nblocks)
                @test Array(bf.lu)[:, 1] == hlu && Array(bf.dinv)[:, 1] == hdinv
                inverses = something(inverses, (Array(bf.linv), Array(bf.uinv)))
                @test (Array(bf.linv), Array(bf.uinv)) == inverses
            end
        end
        # the solve's routes, one block per right-hand side and the parts'
        # blocks shared among fewer and fewer blocks, each launched against
        # the device's shared memory limit, at limits which hold the work
        # vector and the scratch, the scratch alone, and neither: every route
        # sums each row alike, so each solution is the first route's bit for
        # bit, and the host's substitution of the same stage matrix
        function factored(backend)
            sys = JC.transientsystem(base, 1e-12, LobattoIIIA(), backend, lu)
            bf = JC.staticbatchfactor(sys, 1)
            nj = length(sys.lmolj)
            z = (T, dims...) -> backend isa CUDABackend ? CUDA.zeros(T, dims...) : zeros(T, dims...)
            JC.stagevalues!(bf.values, sys, z(Float64, nj, 1, 2), z(ComplexF64, nj, 1),
                z(Float64, nj, JC.allsinusoidal(sys.relations) ? 0 : 1), [true])
            JC.staticfactorize!(bf, backend, [1])
            return bf
        end
        hostbf, devbf = factored(JC.CPU()), factored(CUDABackend())
        n = hostbf.plan.n
        R = ComplexF64[cospi(k/7) + im*sinpi(k/5) for k in 1:n, _ in 1:1]
        Zh = JC.batchsolve!(zeros(ComplexF64, n, 1), hostbf, R)
        @test Array(JC.batchsolve!(CUDA.zeros(ComplexF64, n, 1), devbf, CuArray(R))) ≈ Zh rtol=1e-12
        ext = Base.get_extension(JosephsonCircuits, :JosephsonCircuitsCUDAExt)
        parts = devbf.plan.parts
        @test parts >= 2
        reference = nothing
        for limit in (2n*sizeof(ComplexF64), n*sizeof(ComplexF64), 0), ctas in (0, 2, parts)
            devbf.route = nothing
            @test (ext.solveroute!(devbf, 1; ctas).blocks >= 2) == (ctas >= 2)
            Z = Array(JC.staticsolvelaunch!(CUDABackend(), CUDA.zeros(ComplexF64, n, 1), devbf, CuArray(R), 1; limit))
            reference = something(reference, Z)
            @test Z == reference
            @test Z ≈ Zh rtol=1e-12
        end
        # the top's levels shared among the parts' blocks, a grid barrier
        # weighing nothing, and the dense blocks of more lanes than a warp in
        # two steps, the rows' sums and then the blocks' rows: each solution
        # the first route's bit for bit
        for threads in (JC.STATICSOLVETHREADS, JC.STATICWARP)
            steps = map((2, parts)) do ctas
                devbf.route = nothing
                route = ext.solveroute!(devbf, 1; ctas, barrier = 0, threads)
                @test Array(JC.staticsolvelaunch!(CUDABackend(), CUDA.zeros(ComplexF64, n, 1), devbf, CuArray(R), 1)) ==
                    reference
                Array(route.tables[4])
            end
            # a step whose items blocks other than the first take
            @test any(st -> any(s -> any(r -> st[2 + r, s] > st[1 + r, s], 2:size(st, 1) - 2), axes(st, 2)), steps)
            threads == JC.STATICWARP && @test any(st -> any(k -> (k >> 1) & 3 == 1, st[1, :]), steps)
        end
    end

    @testset "a condition whose static pivot fails moves to cuDSS" begin
        # A junction whose slope cancels its node's stiffness at the first
        # condition's initial phase: the zero-phase stage matrix keeps its
        # diagonal pivots, the initial state's has a zero pivot on the
        # static sequence while it and the algebraic constraints' Jacobian
        # stay regular. The default moves that condition to cuDSS at its
        # first factorization: its trajectory is cuDSS's, solved alone,
        # and the other condition's is its batched LU's, solved alone, bit
        # for bit. A named batched LU reports the pivot.
        JC = JosephsonCircuits
        L0 = 1e-9
        circuit = Circuit([("J1", "a", "0", NonlinearInductor(L0, PolynomialCPR([1.0, 0.0, -1.0]))),
            ("La", "a", "b", Inductor(L0/2)), ("Lb", "b", "c", Inductor(1e-9)), ("C1", "c", "0", Capacitor(1e-12)),
            ("P1", "c", "0", Port(1))])
        base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
        make(a) = transientproblem(base; sources = [TransientSource(1, let a = a; t -> a*sinpi(2*5e9*t); end)])
        problems = [make(1e-7), make(2e-7)]
        states = [transientstate(problems[1]; flux = fill(JC.phi0, 3)), transientstate(problems[2])]
        solve(js, f; kwargs...) = transientsolve(problems[js], (0.0, 50e-12); dt = 1e-12, initialstate = states[js],
            backend = CUDABackend(), factorization = f, kwargs...)
        moved = solve(1:2, nothing; record = :phases)
        @test moved[1].stats.recoveries == 1 && moved[1].stats.recoverystep == 1 && moved[2].stats.recoveries == 0
        @test moved.stats.recoveries == 1 && moved.stats.recoverystep == 1
        pivoted = solve(1:1, CUDSSFactorization(); record = :phases)
        alone = solve(2:2, BatchedLUFactorization(); record = :phases)
        for q in (:outgoing, :phases, :finalflux, :finalrate)
            @test Array(getproperty(moved[1], q)) ≈ Array(getproperty(pivoted[1], q)) rtol=1e-9 atol=1e-14
            @test Array(getproperty(moved[2], q)) == Array(getproperty(alone[1], q))
        end
        @test moved[2].stats == alone[1].stats
        failed = try
            solve(1:2, BatchedLUFactorization())
        catch e
            e
        end
        @test failed isa JC.TransientStepError && failed.cause == :pivot && failed.step == 0 && failed.conditions == [1]
        # a record of checkpoints, whose windows after the move replay the
        # condition on cuDSS: the adjoint against the phase record's, to
        # the Newton tolerance the two solves differ by
        weights = zeros(1, length(moved.times))
        weights[1, end] = 1.0
        kept = solve(1:2, nothing; record = :checkpoints, checkpointevery = 7)
        @test kept.stats.recoveries == 1
        @test Array(transientadjoint(kept, weights).currents) ≈ Array(transientadjoint(moved, weights).currents) rtol=1e-8
        # and the tangent, which replays the first window first, on the
        # condition the setup moved
        @test Array(transienttangent(kept, weights).outgoing) ≈ Array(transienttangent(moved, weights).outgoing) rtol=1e-8
        # a second condition moved by a later refresh of its own, the
        # first refactorized with it on cuDSS from the values it had: the
        # transform of every condition against a dense solve of its
        # stage matrix
        sys = JC.transientsystem(base, 1e-12, LobattoIIIA(), CUDABackend(), BatchedLUFactorization())
        bf = JC.staticbatchfactor(sys, 3)
        JC.recovery!(bf, sys, true)
        dwork = CUDA.zeros(Float64, 1, 3)
        JC.batchjacobian!(bf, sys, nothing, CuArray([-2.0 1.0 1.0]), dwork)
        @test bf.moved == [1]
        JC.batchjacobian!(bf, sys, nothing, CuArray([1.0 -2.0 1.0]), dwork, [false, true, false])
        @test bf.moved == [1, 2]
        tab = sys.collocation.coefficients
        n = size(sys.jacobian, 1)
        r = [sinpi(i/3 + j/5 + k/7) for i in 1:n, j in 1:3, k in 1:2]
        d = Array(JC.batchtransform!(CUDA.zeros(Float64, n, 3, 2), CuArray(r), bf, tab,
            CUDA.zeros(ComplexF64, n, 3), CUDA.zeros(ComplexF64, n, 3)))
        arow, acol = JC.stagepositions(sys.collocation.cjacobian)
        values = Array(bf.values)
        for j in 1:3
            z = Matrix(JC.sparse(arow, acol, values[:, j], n, n)) \ (tab.tinv11 .* r[:, j, 1] .+ tab.tinv12 .* r[:, j, 2])
            @test d[:, j, 1] ≈ 2 .* real.(tab.t11 .* z) rtol=1e-12
            @test d[:, j, 2] ≈ 2 .* real.(tab.t21 .* z) rtol=1e-12
        end
    end

    @testset "a record of checkpoints replays on the solve's factorization" begin
        # A transformer feeding a line, solved on cuDSS with checkpoints,
        # and the responses on the default batched LU: the replay steps
        # on cuDSS, as the solve did, and retraces it, so the responses
        # are those of the phases the same solve records.
        circuit = Circuit(Any[(:lp, 1, 0, Inductor(1e-9)), (:ls, 2, 0, Inductor(1e-9)),
            (:k, :lp, :ls, MutualInductor(1.0)), (:cp, 1, 0, Capacitor(1e-12)), (:cs, 2, 0, Capacitor(9e-12)),
            (:p, 3, 0, Port(1; Z0 = 50.0)), (:line, 2, 3, TransmissionLine(60.0, 3.41e-12; vp = 1.0)),
            (:c3, 3, 0, Capacitor(0.02e-12))])
        prob = transientproblem(circuit; sources = [TransientSource(1, t -> 2e-8*sin(2pi*t/9e-12))])
        solve(record) = transientsolve(prob, (0.0, 6e-12); dt = 1e-12, backend = CUDABackend(),
            factorization = CUDSSFactorization(), record, checkpointevery = 2, rtol = 1e-11, atol = 1e-14)
        kept, phases = solve(:checkpoints), solve(:phases)
        weights = zeros(1, length(kept.times))
        weights[1, end] = 1.0
        @test Array(transientadjoint(kept, weights).currents) ≈ Array(transientadjoint(phases, weights).currents) rtol=1e-12
        @test Array(transienttangent(kept, weights).outgoing) ≈ Array(transienttangent(phases, weights).outgoing) rtol=1e-12
    end

    @testset "a state which overflows on the last step fails it on the device" begin
        # a negative resistor across a resonator, from a voltage: the last
        # step's endpoint out of the floating-point range fails that step,
        # on the batched LU, as on the host
        JC = JosephsonCircuits
        p = transientproblem(Circuit([(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(1e-12)),
            (:l1, 1, 0, Inductor(1e-9)), (:r1, 1, 0, Resistor(-5.0))]); sources = [TransientSource(1, t -> 0.0)])
        h = 2e-12
        grown = transientstate(p; flux = [0.0], voltage = [1e-3])
        failure(n) = try
            transientsolve(p, (0.0, n*h); dt = h, initialstate = grown, backend = CUDABackend())
            nothing
        catch e
            e
        end
        k = failure(20000).step
        last = failure(k - 1)
        @test last isa JC.TransientStepError && last.step == k - 1 && last.cause == :newton
    end

    @testset "the responses on the batched LU" begin
        # a junction mesh at three strengths: the tangent and the adjoint
        # factorize their stage pair on the batched LU where asked, on the
        # static sequence of the response's first step, in runs of steps,
        # more than one in a hundred steps on any device, as they do by
        # default, against cuDSS, which pivots
        site(i, j) = "n$(i)_$(j)"
        netlist = Any[("P1", site(1, 1), "0", Port(1)), ("P2", site(4, 4), "0", Port(2))]
        for i in 1:4, j in 1:4
            push!(netlist, ("C$(i)_$(j)", site(i, j), "0", Capacitor(50e-15)))
            i < 4 && push!(netlist, ("Jv$(i)_$(j)", site(i, j), site(i + 1, j), JosephsonJunction(100e-12)))
            j < 4 && push!(netlist, ("Jh$(i)_$(j)", site(i, j), site(i, j + 1), JosephsonJunction(100e-12)))
        end
        base = transientproblem(Circuit(netlist); sources = [TransientSource(1, t -> 0.0)])
        make(a) = transientproblem(base; sources = [TransientSource(1, let a = a; t -> t <= 0 ? 0.0 : a*sinpi(2*5e9*t); end)])
        sol = transientsolve(make.([1e-6, 2e-6, 3e-6]), (0.0, 100e-12); dt = 1e-12, record = :phases, backend = CUDABackend())
        nt = length(sol.times)
        currents = zeros(2, nt, 2)
        currents[1, :, 1] .= 1e-9 .* sinpi.(2*5e9 .* sol.times)
        currents[2, :, 2] .= 1e-9 .* cospi.(2*4e9 .* sol.times)
        weights = zeros(2, nt)
        weights[2, end] = 1.0
        kept = TransientReuse()
        batched = transienttangent(sol, currents; factorization = BatchedLUFactorization(), reuse = kept)
        @test first(kept.tangent).stages.batched && first(kept.tangent).stages.factors[1] isa JosephsonCircuits.StaticBatchFactor
        @test Array(batched.outgoing) ≈ Array(transienttangent(sol, currents; factorization = CUDSSFactorization()).outgoing) rtol=1e-9
        batched = transientadjoint(sol, weights; factorization = BatchedLUFactorization(), reuse = kept)
        @test first(kept.adjoint).stages.batched
        @test Array(batched.currents) ≈ Array(transientadjoint(sol, weights; factorization = CUDSSFactorization()).currents) rtol=1e-9
        transienttangent(sol, currents; reuse = kept)
        @test first(kept.tangent).stages.batched
        transienttangent(sol, currents; factorization = CUDSSFactorization(), reuse = kept)
        @test !first(kept.tangent).stages.batched
    end

    @testset "a response's condition whose stage pivot fails moves to cuDSS" begin
        # the junction whose slope cancels its node's stiffness at the first
        # condition's initial phase, an equilibrium it rests in undriven: the
        # stage matrix of the tangent and of the adjoint has a zero pivot on
        # the system's static sequence at every step, where the second
        # condition's has none. The first
        # condition moves to cuDSS for the rest of the response and matches
        # the host's KLU; the second keeps the batched LU, solved alone bit
        # for bit; and the plans, chosen once for the system, serve the
        # second response unchanged
        JC = JosephsonCircuits
        L0 = 1e-9
        circuit = Circuit([("J1", "a", "0", NonlinearInductor(L0, PolynomialCPR([1.0, 0.0, -1.0]))),
            ("La", "a", "b", Inductor(L0/2)), ("Lb", "b", "c", Inductor(1e-9)), ("C1", "c", "0", Capacitor(1e-12)),
            ("P1", "c", "0", Port(1))])
        base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
        make(a) = transientproblem(base; sources = [TransientSource(1, let a = a; t -> a*sinpi(2*5e9*t); end)])
        problems = [make(0.0), make(2e-7)]
        states = [transientstate(problems[1]; flux = fill(JC.phi0, 3)), transientstate(problems[2])]
        solve(js, backend) = transientsolve(problems[js], (0.0, 30e-12); dt = 1e-12, initialstate = states[js], backend,
            record = :phases)
        sol, host = solve(1:2, CUDABackend()), solve(1:2, JosephsonCircuits.CPU())
        alone = solve(2:2, CUDABackend())
        current = [1e-9*sinpi(2*3e9*t) for _ in 1:1, t in sol.times]
        weights = zeros(1, length(sol.times))
        weights[1, end] = 1.0
        lu = BatchedLUFactorization()
        kept = TransientReuse()
        tangent = transienttangent(sol, current; factorization = lu, reuse = kept)
        sf = first(kept.tangent).stages
        @test sf.factors[1].moved == [1]
        @test Array(tangent.outgoing) ≈ transienttangent(host, current).outgoing rtol=1e-8
        @test Array(tangent.outgoing)[:, :, 2] == Array(transienttangent(alone, current; factorization = lu).outgoing)[:, :, 1]
        adjoint = transientadjoint(sol, weights; factorization = lu, reuse = kept)
        @test first(kept.adjoint).stages.factors[1].moved == [1]
        @test Array(adjoint.currents) ≈ transientadjoint(host, weights).currents rtol=1e-8
        plans = copy(first(kept.tangent).sys.collocation.stages[].staticplans)
        @test all(!isnothing, plans)
        transienttangent(sol, current; factorization = lu, reuse = kept)
        @test all(k -> first(kept.tangent).sys.collocation.stages[].staticplans[k] === plans[k], 1:2)
        @test first(kept.tangent).stages.factors[1].plan === plans[1]
    end

    @testset "port termination sensitivities on the device" begin
        # two ports of different impedances, a junction between them and a
        # drive on each, at two strengths: the direct term of the tangent's
        # port waves and of the adjoint's objective along each termination,
        # formed on the device, against the host's
        base = transientproblem(Circuit([(:p2, 1, 0, Port(2; Z0 = 75.0)), (:c2, 1, 0, Capacitor(1e-12)),
            (:j, 1, 2, JosephsonJunction(1e-9)), (:p1, 2, 0, Port(1; Z0 = 50.0)), (:c1, 2, 0, Capacitor(2e-12))]);
            sources = [TransientSource(1, t -> 0.0), TransientSource(2, t -> 0.0)])
        tp(a) = transientproblem(base; sources = [TransientSource(1, t -> a*1e-6*sinpi(2e9*t)),
            TransientSource(2, t -> 0.5e-6*cospi(3e9*t))])
        names = ["p2/termination", "p1/termination", "j"]
        problems = [tp(1.0), tp(0.5)]
        solve(backend) = transientsolve(problems, (0.0, 0.2e-9); dt = 2e-12, record = :states, rtol = 1e-12, atol = 1e-13,
            backend)
        host, device = solve(JosephsonCircuits.CPU()), solve(CUDABackend())
        hs, ds = transientsensitivity(host, names), transientsensitivity(device, names)
        for q in (:incident, :outgoing)
            @test Array(getproperty(ds, q)) ≈ getproperty(hs, q) rtol=1e-9 atol=1e-12*maximum(abs, getproperty(hs, q))
        end
        weights = [sinpi(k/37 + q) for q in 1:2, k in 1:length(host.times)]
        @test Array(transientadjoint(device, weights; components = names).sensitivity) ≈
            transientadjoint(host, weights; components = names).sensitivity rtol=1e-9
    end

    @testset "a floating flux offset on the device" begin
        # the step's tolerance reads an inductor on the flux across it:
        # a milliradian across one between two nodes only capacitors tie
        # to ground rings into the port as it does a million radians up
        floating = transientproblem(Circuit([(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)),
            (:cc, 3, 1, Capacitor(0.1e-12)), (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)),
            (:l, 1, 2, Inductor(1e-9))]))
        ring(X) = Array(transientsolve(floating, (0.0, 0.2e-9); dt = 1e-12, backend = CUDABackend(), initialstate =
            transientstate(floating; flux = [(X + 1e-3)*JosephsonCircuits.phi0, X*JosephsonCircuits.phi0, 0.0])).outgoing)
        @test maximum(abs, ring(1e6) .- ring(0.0)) < 1e-5*maximum(abs, ring(0.0))
    end

    @testset "transient on the device" begin
        circuit = Circuit([
            ("p1", "1", "0", Port(1)), ("p2", "2", "1", Port(2; Z0 = 75.0)),
            ("c1", "1", "0", Capacitor(1e-12)), ("c2", "2", "0", Capacitor(1e-12)),
            ("jj", "2", "1", JosephsonJunction(1e-9)), ("l", "2", "0", Inductor(2e-9))])
        drive(t) = t <= 0 ? 0.0 : 0.1e-6*sinpi(2*3e9*t)
        prob = transientproblem(circuit; sources = [TransientSource(1, drive), TransientSource(2, 2e-8)])
        host = transientsolve(prob, (0.0, 0.5e-9); dt = 2e-12, record = :states, rtol = 1e-12)
        device = transientsolve(prob, (0.0, 0.5e-9); dt = 2e-12, record = :states, rtol = 1e-12,
            backend = CUDABackend())
        for q in (:voltage, :incident, :outgoing, :flux, :rate)
            @test getproperty(device, q) isa CuArray
            @test Array(getproperty(device, q)) ≈ getproperty(host, q) rtol=1e-8 atol=1e-14
        end
        currents = [1e-8*sinpi(2*1.1e9*t + p) for p in 1:2, t in host.times]
        th = transienttangent(host, currents)
        td = transienttangent(device, currents)
        @test Array(td.outgoing) ≈ th.outgoing rtol=1e-8 atol=1e-14
        # device-side error information cuDSS leaves at one step of a
        # tangent, set there by hand, is raised once the run has finished,
        # through the factorizations of the later steps
        kept = TransientReuse()
        reached = Ref(0)
        counted = (k, _...) -> (reached[] = k; nothing)
        cudss = CUDSSFactorization()
        transienttangent(device, currents; factorization = cudss, reuse = kept, outputsink = counted)
        stages = only(kept.tangent).stages
        planted = (k, _...) -> begin
            k == 3 && CUDSS.cudss_set(only(stages.factors).solver, "info", 7)
            reached[] = k
            nothing
        end
        @test_throws ErrorException transienttangent(device, currents; factorization = cudss, reuse = kept, outputsink = planted)
        @test reached[] == length(device.times) && only(kept.tangent).stages === stages
        # the error is raised once: the next run on the same factorizations
        # reports nothing
        reached[] = 0
        transienttangent(device, currents; factorization = cudss, reuse = kept, outputsink = counted)
        @test reached[] == length(device.times)
        weights = [cospi(2*1.7e9*t + p) for p in 1:2, t in host.times]
        ah = transientadjoint(host, weights)
        ad = transientadjoint(device, weights)
        @test Array(ad.currents) ≈ ah.currents rtol=1e-8 atol=1e-14
        @test Array(ad.initialflux) ≈ ah.initialflux rtol=1e-8 atol=1e-14
        @test transientdemodulate(device, 2, 2pi*3e9) ≈ transientdemodulate(host, 2, 2pi*3e9) rtol=1e-8
        # the sensitivity to the component values, from the states and
        # from checkpoints, and the adjoint's
        names = ["c1", "jj", "l"]
        for record in (:states, :checkpoints)
            sh = transientsolve(prob, (0.0, 0.5e-9); dt = 2e-12, record, rtol = 1e-12)
            sd = transientsolve(prob, (0.0, 0.5e-9); dt = 2e-12, record, rtol = 1e-12,
                backend = CUDABackend())
            @test Array(transientsensitivity(sd, names).outgoing) ≈ transientsensitivity(sh, names).outgoing rtol=1e-7 atol=1e-14
            @test Array(transientadjoint(sd, weights; components = names).sensitivity) ≈
                transientadjoint(sh, weights; components = names).sensitivity rtol=1e-7
        end
        # the noise on a device solution against the host: a record that
        # starts at equilibrium, and bath tones on its Fourier bins
        quiet = transientproblem(circuit; sources = [TransientSource(1, drive)])
        qh = transientsolve(quiet, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12)
        qd = transientsolve(quiet, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12,
            backend = CUDABackend())
        dw = 2pi/(length(qh.times)*2e-12)
        plan = transientquantumplan(qh, qh.times, [2dw, 2dw]; ports = [1, 2])
        dplan = transientquantumplan(qh, qh.times, [2dw, 2dw]; ports = [1, 2], backend = CUDABackend())
        nh = transientnoise(qh, plan; frequencies = [2dw, 3dw], weights = fill(dw, 2))
        nd = transientnoise(qd, dplan; frequencies = [2dw, 3dw], weights = fill(dw, 2))
        @test nd.covariance ≈ nh.covariance rtol=1e-8
        @test nd.commutator ≈ nh.commutator rtol=1e-8
        # the forward method contracts the device responses with the device
        # measurement, and agrees with the adjoint on the loaded trajectory
        fd = transientnoise(qd, dplan; frequencies = [2dw, 3dw], weights = fill(dw, 2), method = :forward)
        @test fd.covariance ≈ nd.covariance rtol=1e-8
        @test fd.commutator ≈ nd.commutator rtol=1e-8
        # a batch of conditions on the uniform cuDSS batch, and one larger
        # than a chunk, against the host
        base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0), TransientSource(2, 2e-8)])
        make(a) = transientproblem(base; sources = [TransientSource(1, let a = a; t -> t <= 0 ? 0.0 : a*sinpi(2*3e9*t); end), TransientSource(2, 2e-8)])
        problems = make.([0.05e-6, 0.1e-6, 0.2e-6])
        bh = transientsolve(problems, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12)
        bd = transientsolve(problems, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend(),
            factorization = CUDSSFactorization())
        @test bd.voltage isa CuArray
        @test Array(bd.voltage) ≈ bh.voltage rtol=1e-8 atol=1e-14
        @test Array(bd.phases) ≈ bh.phases rtol=1e-8 atol=1e-14
        # the device steps the three as one chunk; each condition is,
        # in its arrays and its counts, the condition solved alone, and
        # the batch counts the corrections of the one which needed the
        # most
        alone = [transientsolve([q], (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend(),
            factorization = CUDSSFactorization())
            for q in problems]
        for j in 1:3
            @test bd[j].stats == alone[j].stats
            @test Array(bd.voltage)[:, :, j] ≈ Array(alone[j].voltage)[:, :, 1]
        end
        @test bd.stats.newtoncorrections == maximum(a -> a.stats.newtoncorrections, alone)
        @test Array(transientadjoint(bd[2], weights).currents) ≈ transientadjoint(bh[2], weights).currents rtol=1e-8 atol=1e-14
        # the noise of a batch on the device against the host
        quietbase = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
        qmake(a) = transientproblem(quietbase; sources = [TransientSource(1, let a = a; t -> t <= 0 ? 0.0 : a*sinpi(2*3e9*t); end)])
        qb = qmake.([0.05e-6, 0.1e-6])
        nbh = transientnoise(transientsolve(qb, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12), plan;
            frequencies = [2dw, 3dw], weights = fill(dw, 2))
        noisereuse = TransientReuse()
        nbd = transientnoise(transientsolve(qb, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend()), dplan;
            frequencies = [2dw, 3dw], weights = fill(dw, 2), reuse = noisereuse)
        @test nbd.covariance ≈ nbh.covariance rtol=1e-8
        @test nbd.commutator ≈ nbh.commutator rtol=1e-8
        # the device contracts the tile's conditions through one adjoint
        # over both, on one workspace
        @test length(noisereuse.adjoint) == 1 && only(noisereuse.adjoint).N == length(qb)
        nfd = transientnoise(transientsolve(qb, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend()), dplan;
            frequencies = [2dw, 3dw], weights = fill(dw, 2), method = :forward)
        @test nfd.covariance ≈ nbh.covariance rtol=1e-8
        # a warm attenuator's channels on the device against the host
        ac = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)),
            (:att, 1, 2, ScatteringParameters([0.0 0.6; 0.6 0.0]; zref = 50.0, noise = ThermalEquilibrium(0.3))),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        ap = transientproblem(ac; sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 0.05e-6*sinpi(2*3e9*t))])
        aplan = transientquantumplan(qh, qh.times, [2dw, 3dw]; ports = [1, 2])
        adplan = transientquantumplan(qh, qh.times, [2dw, 3dw]; ports = [1, 2], backend = CUDABackend())
        anh = transientnoise(transientsolve(ap, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12), aplan;
            frequencies = [2dw, 3dw], weights = fill(dw, 2))
        and = transientnoise(transientsolve(ap, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend()), adplan;
            frequencies = [2dw, 3dw], weights = fill(dw, 2))
        @test and.covariance ≈ anh.covariance rtol=1e-8
        @test and.addedcovariance ≈ anh.addedcovariance rtol=1e-8
        @test and.commutator ≈ anh.commutator rtol=1e-8
        # an algebraic direction on the device against the host: the
        # junction to an inductor node without capacitance
        pc = Circuit([("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12)), ("jj", "1", "2", JosephsonJunction(1e-9)),
            ("l2", "2", "0", Inductor(2e-9)), ("p2", "2", "0", Port(2; termination = nothing))])
        pp = transientproblem(pc; sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 0.3e-6*sinpi(2*3e9*t)), TransientSource(2, t -> 0.0)])
        ph = transientsolve(pp, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12)
        pd = transientsolve(pp, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend())
        @test Array(pd.voltage) ≈ ph.voltage rtol=1e-8 atol=1e-14
        pcurrents = [1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k) for k in 1:2, t in ph.times]
        pweights = [cospi(2*1.7e9*t + k) for k in 1:2, t in ph.times]
        @test Array(transienttangent(pd, pcurrents).outgoing) ≈ transienttangent(ph, pcurrents).outgoing rtol=1e-8
        @test Array(transientadjoint(pd, pweights).currents) ≈ transientadjoint(ph, pweights).currents rtol=1e-8
        # a lattice of junctions without capacitance, every node algebraic:
        # a batch whose strongest drive refreshes its factorization as the
        # junctions' stiffness moves, the tangent, the adjoint and both
        # noise methods, against the host
        xsite(i, j) = "n$(i)_$(j)"
        xlattice = Any[("P1", xsite(1, 1), "0", Port(1; Z0 = 50.0)), ("P2", xsite(4, 4), "0", Port(2; Z0 = 50.0))]
        for i in 1:4, j in 1:4
            i < 4 && push!(xlattice, ("Jv$(i)_$(j)", xsite(i, j), xsite(i + 1, j), JosephsonJunction(100e-12)))
            j < 4 && push!(xlattice, ("Jh$(i)_$(j)", xsite(i, j), xsite(i, j + 1), JosephsonJunction(100e-12)))
        end
        xfree = transientproblem(Circuit(xlattice); sources = [TransientSource(1, t -> 0.0)])
        xmake(a) = transientproblem(xfree; sources = [TransientSource(1, let a = a; t -> t <= 0 ? 0.0 : a*sinpi(1e10*t); end)])
        xbatch = xmake.([2e-6, 6e-6, 12e-6])
        xh = transientsolve(xbatch, (0.0, 100e-12); dt = 1e-12, record = :phases)
        xd = transientsolve(xbatch, (0.0, 100e-12); dt = 1e-12, record = :phases, backend = CUDABackend())
        @test Array(xd.voltage) ≈ xh.voltage rtol=1e-8 atol=1e-14
        @test Array(xd.phases) ≈ xh.phases rtol=1e-8 atol=1e-14
        xtimes = xh[1].times
        xcurrents = [1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k) for k in 1:2, t in xtimes]
        xweights = [cospi(2*1.7e9*t + k) for k in 1:2, t in xtimes]
        @test Array(transienttangent(xd[3], xcurrents).outgoing) ≈ transienttangent(xh[3], xcurrents).outgoing rtol=1e-8 atol=1e-14
        @test Array(transientadjoint(xd[3], xweights).currents) ≈ transientadjoint(xh[3], xweights).currents rtol=1e-8 atol=1e-14
        xdw = 2pi/(length(xtimes)*1e-12)
        xplan = transientquantumplan(xh[1], xtimes, [2xdw, 2xdw]; ports = [1, 2])
        xdplan = transientquantumplan(xh[1], xtimes, [2xdw, 2xdw]; ports = [1, 2], backend = CUDABackend())
        xnh = transientnoise(xh, xplan; frequencies = [2xdw, 3xdw], weights = fill(xdw, 2))
        xnd = transientnoise(xd, xdplan; frequencies = [2xdw, 3xdw], weights = fill(xdw, 2))
        xnf = transientnoise(xd, xdplan; frequencies = [2xdw, 3xdw], weights = fill(xdw, 2), method = :forward)
        @test xnd.covariance ≈ xnh.covariance rtol=1e-8
        @test xnf.covariance ≈ xnh.covariance rtol=1e-8
        @test xnf.commutator ≈ xnh.commutator rtol=1e-8
        # a constant scattering block on the device against the host: the
        # attenuator and the circulator, whose transposed solves are a
        # second cuDSS factorization
        Sc = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
        kc = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)),
            (:att, 1, 4, ScatteringParameters([0.0 0.7; 0.7 0.0]; zref = [50.0, 75.0])),
            (:circ, 4, 2, 3, ScatteringParameters(Sc; zref = 75.0)),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(1e-12)), (:p2, 2, 0, Port(2; Z0 = 75.0)),
            (:c3, 3, 0, Capacitor(0.2e-12)), (:p3, 3, 0, Port(3; Z0 = 75.0))])
        kp = transientproblem(kc; sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 1e-6*sinpi(t/1e-9)^2*sinpi(2*4e9*t)),
            TransientSource(2, t -> 0.0), TransientSource(3, t -> 0.0)])
        kh = transientsolve(kp, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12)
        kd = transientsolve(kp, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend())
        @test Array(kd.outgoing) ≈ kh.outgoing rtol=1e-8 atol=1e-14
        bcurrents = [1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k) for k in 1:3, t in kh.times]
        bweights = [cospi(2*1.7e9*t + k) for k in 1:3, t in kh.times]
        @test Array(transienttangent(kd, bcurrents).outgoing) ≈ transienttangent(kh, bcurrents).outgoing rtol=1e-8
        @test Array(transientadjoint(kd, bweights).currents) ≈ transientadjoint(kh, bweights).currents rtol=1e-8
        # a transmission line on the device against the host: the history
        # read on the host, the forcing and the endpoint reading on the
        # device
        lc = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:line, 1, 2, TransmissionLine(60.0, 0.09)),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.4e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        lp = transientproblem(lc; sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 0.2e-6*sinpi(2*3e9*t))])
        lh = transientsolve(lp, (0.0, 2e-9); dt = 2e-12, record = :states, rtol = 1e-12)
        ld = transientsolve(lp, (0.0, 2e-9); dt = 2e-12, record = :states, rtol = 1e-12, backend = CUDABackend())
        @test Array(ld.outgoing) ≈ lh.outgoing rtol=1e-8 atol=1e-14
        @test Array(ld.linewaves) ≈ lh.linewaves rtol=1e-8 atol=1e-14
        # the noise of a line before a pumped junction on the device
        lnh = transientnoise(transientsolve(lp, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12), plan;
            frequencies = [2dw, 3dw], weights = fill(dw, 2))
        lnd = transientnoise(transientsolve(lp, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend()), dplan;
            frequencies = [2dw, 3dw], weights = fill(dw, 2))
        @test lnd.covariance ≈ lnh.covariance rtol=1e-8
        @test lnd.commutator ≈ lnh.commutator rtol=1e-8
        # and of one condition of a device batch, whose initial arrays are
        # views of the batch's
        lbd = transientsolve([lp, lp], (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend = CUDABackend())
        @test transientnoise(lbd[2], dplan; frequencies = [2dw, 3dw], weights = fill(dw, 2)).covariance ≈ lnh.covariance rtol=1e-8
        # a rational block on the device against the host
        ra = 2*50.0/2e-9
        rblock = RationalScattering(fill(-ra, 1, 1), reshape([1.0, -1.0], 1, 2), reshape(-ra .* [1.0, -1.0], 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
        rc = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:blk, 1, 2, rblock),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        rp = transientproblem(rc; sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 0.3e-6*sinpi(t/1e-9)^2*sinpi(2*3e9*t))])
        rh = transientsolve(rp, (0.0, 1e-9); dt = 2e-12, rtol = 1e-12)
        rd = transientsolve(rp, (0.0, 1e-9); dt = 2e-12, rtol = 1e-12, backend = CUDABackend())
        @test Array(rd.outgoing) ≈ rh.outgoing rtol=1e-8 atol=1e-14
        rph = transientsolve(rp, (0.0, 0.5e-9); dt = 2e-12, rtol = 1e-12, record = :phases)
        rpd = transientsolve(rp, (0.0, 0.5e-9); dt = 2e-12, rtol = 1e-12, record = :phases, backend = CUDABackend())
        rcur = [1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k) for k in 1:2, t in rph.times]
        rwts = [cospi(2*1.7e9*t + k) for k in 1:2, t in rph.times]
        @test Array(transienttangent(rpd, rcur).outgoing) ≈ transienttangent(rph, rcur).outgoing rtol=1e-8
        @test Array(transientadjoint(rpd, rwts).currents) ≈ transientadjoint(rph, rwts).currents rtol=1e-8
        # and on the batched LU, the block's terms in its runs of steps
        blu = BatchedLUFactorization()
        @test Array(transienttangent(rpd, rcur; factorization = blu).outgoing) ≈ transienttangent(rph, rcur).outgoing rtol=1e-8
        @test Array(transientadjoint(rpd, rwts; factorization = blu).currents) ≈ transientadjoint(rph, rwts).currents rtol=1e-8
        rnh = transientnoise(rph, plan; frequencies = [2dw, 3dw], weights = fill(dw, 2))
        rnd = transientnoise(rpd, dplan; frequencies = [2dw, 3dw], weights = fill(dw, 2))
        @test rnd.covariance ≈ rnh.covariance rtol=1e-8
        # the default bath on the record's bins, contracted by the device's
        # transforms, and the stationary operators factorized on the
        # device, forward and adjoint, against the host: the host
        # factorizes them, the device does not
        hostfactors = JosephsonCircuits.STATIONARYHOSTFACTORIZATIONS
        before = hostfactors[]
        bnh = transientnoise(qh, plan; cutoff = 12dw)
        @test hostfactors[] > before
        before = hostfactors[]
        bnd = transientnoise(qd, dplan; cutoff = 12dw)
        bfd = transientnoise(qd, dplan; cutoff = 12dw, method = :forward)
        @test hostfactors[] == before
        @test bnd.covariance ≈ bnh.covariance rtol=1e-8
        @test bnd.commutator ≈ bnh.commutator rtol=1e-8
        @test bfd.covariance ≈ bnh.covariance rtol=1e-8
        @test bfd.commutator ≈ bnh.commutator rtol=1e-8
        # two initial states in one batch, apart in the flux of a node with
        # only capacitance, which no equation reads: the device groups the
        # conditions by their initial states, each its own stationary solve
        fc = Circuit([("p1", "1", "0", Port(1)), ("p2", "2", "1", Port(2; Z0 = 75.0)),
            ("c1", "1", "0", Capacitor(1e-12)), ("c2", "2", "0", Capacitor(1e-12)),
            ("jj", "2", "1", JosephsonJunction(1e-9)), ("l", "2", "0", Inductor(2e-9)),
            ("c3", "1", "3", Capacitor(0.2e-12)), ("c4", "3", "0", Capacitor(0.3e-12))])
        fbase = transientproblem(fc; sources = [TransientSource(1, t -> 0.0)])
        fmake(a) = transientproblem(fbase; sources = [TransientSource(1, let a = a; t -> t <= 0 ? 0.0 : a*sinpi(2*3e9*t); end)])
        fq = fmake.([0.05e-6, 0.1e-6, 0.2e-6])
        fstates = [transientstate(q; flux = [0.0, 0.0, x]) for (q, x) in zip(fq, (0.0, 1e-16, 0.0))]
        fsols = [transientsolve(fq, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12, initialstate = fstates, backend)
            for backend in (JosephsonCircuits.CPU(), CUDABackend())]
        fkw = (; frequencies = [2dw, 3dw], weights = fill(dw, 2))
        fnh = transientnoise(fsols[1], plan; fkw...)
        for method in (:adjoint, :forward)
            fnd = transientnoise(fsols[2], dplan; method, fkw...)
            @test fnd.covariance ≈ fnh.covariance rtol=1e-8
            @test fnd.commutator ≈ fnh.commutator rtol=1e-8
        end
        # a negative resistor between two resistively grounded nodes, not
        # passive, whose stability the pencil's modes decide: the device's
        # noise of a stable strength against the host's, and the refusal of
        # an unstable one
        function negative(rn)
            nc = Circuit([("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12)), ("l1", "1", "0", Inductor(2e-9)),
                ("rn", "1", "2", Resistor(-rn)), ("c2", "2", "0", Capacitor(1e-12)), ("jj", "2", "0", JosephsonJunction(1e-9)),
                ("r2", "2", "0", Resistor(200.0)), ("p2", "2", "0", Port(2))])
            np = transientproblem(nc; sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 0.02e-6*sinpi(2*3e9*t))])
            return [transientsolve(np, (0.0, 0.2e-9); dt = 2e-12, record = :phases, rtol = 1e-12, backend) for backend in
                (JosephsonCircuits.CPU(), CUDABackend())]
        end
        sh, sd = negative(150.0)
        ndw = 2pi/(length(sh.times)*2e-12)
        nplan = transientquantumplan(sh, sh.times, [2ndw, 3ndw]; ports = [1, 2])
        ndplan = transientquantumplan(sh, sh.times, [2ndw, 3ndw]; ports = [1, 2], backend = CUDABackend())
        nkw = (; frequencies = [2ndw, 3ndw], weights = fill(ndw, 2))
        nnh = transientnoise(sh, nplan; nkw...)
        before = hostfactors[]
        nnd = transientnoise(sd, ndplan; nkw...)
        @test hostfactors[] == before
        @test nnd.covariance ≈ nnh.covariance rtol=1e-8
        @test nnd.addedcovariance ≈ nnh.addedcovariance rtol=1e-8
        _, ud = negative(40.0)
        @test_throws ArgumentError transientnoise(ud, ndplan; nkw...)
        # the modes of an active circuit with a node without capacitance,
        # whose algebraic mode both leave out: the device's shift-invert
        # against the host's generalized eigenproblem, and a pencil
        # singular at both shifts refused on the device
        mc = Circuit([("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12)), ("l1", "1", "0", Inductor(2e-9)),
            ("rn", "1", "2", Resistor(-150.0)), ("c2", "2", "0", Capacitor(1e-12)), ("jj", "2", "0", JosephsonJunction(1e-9)),
            ("l3", "2", "3", Inductor(1e-9)), ("r3", "3", "0", Resistor(50.0))])
        mp = transientproblem(mc; sources = [TransientSource(1, t -> 0.0)])
        mK = mp.L + transpose(mp.RJ)*Diagonal(mp.lmolj)*mp.RJ
        hmodes, w0 = JosephsonCircuits.stationarymodes(mp, mK)
        dmodes, _ = JosephsonCircuits.stationarymodes(mp, mK; backend = CUDABackend())
        @test length(hmodes) < 2length(mp) && length(dmodes) == length(hmodes)
        @test all(s -> minimum(abs, dmodes .- s) <= 1e-8*w0, hmodes)
        @test_throws ArgumentError JosephsonCircuits.pencilmodes([1.0 0.0; 0.0 2.0], [1.0 0.0; 0.0 1.0], CUDABackend();
            shifts = (complex(1.0), complex(2.0)))
        # an active block beside a perfectly coupled transformer, whose
        # infinite eigenvalues carry long Jordan chains, and nearly coupled,
        # and the perfectly coupled one beside a ladder of fifty cells, whose
        # eigenvectors geev leaves with components along those chains: the
        # device keeps the host's count of finite modes and accepts each
        function activeblock(k, N = 0)
            a = 2pi*5e9
            ab = RationalScattering(-a*Matrix{Float64}(I, 2, 2), a*Matrix{Float64}(I, 2, 2), 1.6*[0.0 1.0; 1.0 0.0],
                zeros(2, 2); zref = 50.0, noise = NoiseCovariance(zeros(2, 2); completed = true))
            els = Any[(:p1, 1, 0, Port(1)), (:p2, 3, 0, Port(2)), (:b, 1, 2, ab), (:l23, 2, 3, Inductor(1e-9)),
                (:c3, 3, 0, Capacitor(100e-15)), (:lp, 3, 0, Inductor(2e-9)), (:ls, 4, 0, Inductor(2e-9)),
                (:kk, :lp, :ls, MutualInductor(k)), (:c4, 4, 0, Capacitor(200e-15))]
            for i in 1:N
                push!(els, (Symbol(:ll, i), i == 1 ? 3 : 3 + i, 4 + i, Inductor(0.5e-9)),
                    (Symbol(:cl, i), 4 + i, 0, Capacitor(80e-15)))
            end
            return transientproblem(Circuit(els); sources = [TransientSource(1, 0.0), TransientSource(2, 0.0)])
        end
        for (k, N) in ((1.0, 0), (0.999, 0), (1.0, 50))
            ap = activeblock(k, N)
            ahm, aw0 = JosephsonCircuits.stationarymodes(ap, ap.L)
            adm, _ = JosephsonCircuits.stationarymodes(ap, ap.L; backend = CUDABackend())
            @test length(adm) == length(ahm)
            @test all(s -> minimum(abs, adm .- s) <= (N == 0 ? 1e-8 : 1e-7)*aw0, ahm)
            @test isnothing(JosephsonCircuits.stationarystable(ap, Float64[]; backend = CUDABackend()))
        end
        # a tank growing at +5e3 s^-1 beside its 3.16e10 s^-1 oscillation,
        # the growth resolved from the device's modes and refused, and with
        # the shunt reversed, decaying, accepted
        tankat(R) = transientproblem(Circuit([(:p, 1, 0, Port(1; Z0 = 1e8)), (:r, 1, 0, Resistor(R)), (:c, 1, 0, Capacitor(1e-12)),
            (:l, 1, 0, Inductor(1e-9))]))
        @test_throws ArgumentError JosephsonCircuits.stationarystable(tankat(-5e7), Float64[]; backend = CUDABackend())
        @test isnothing(JosephsonCircuits.stationarystable(tankat(5e7), Float64[]; backend = CUDABackend()))
        # three RC nodes growing at +3.48e9 s^-1 in an antisymmetric mode
        # which leaves the third at rest, refused from the device's modes
        antisymmetric = transientproblem(Circuit([(:p, 1, 2, Port(1; Z0 = 1e5)), (:n, 1, 2, Resistor(-400.0)),
            (:a, 1, 3, Resistor(2000.0)), (:b, 2, 3, Resistor(2000.0)), (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)),
            (:c3, 3, 0, Capacitor(1e-12)), (:r1, 1, 0, Resistor(1000.0)), (:r2, 2, 0, Resistor(1000.0)), (:r3, 3, 0, Resistor(1036.0))]))
        @test_throws ArgumentError JosephsonCircuits.stationarystable(antisymmetric, Float64[]; backend = CUDABackend())
        # the device's equilibrium checks, equation by equation: a 1 nA
        # junction at phase 0.4 without its holding current refused beside
        # a disconnected 1 mA biased LC at its own equilibrium, and held
        # by sin(0.4) nA accepted
        function junctiondevice(held)
            Ic = 1e-9
            parts = Any[(:p, 1, 0, Port(1; Z0 = 1e4)), (:j, 1, 0, JosephsonJunction(JosephsonCircuits.phi0/Ic)), (:c, 1, 0, Capacitor(1e-12)),
                (:lb, 2, 0, Inductor(1e-9)), (:cb, 2, 0, Capacitor(1e-12)), (:ib, 0, 2, CurrentSource(1e-3))]
            held && push!(parts, (:ih, 0, 1, CurrentSource(sin(0.4)*Ic)))
            jp = transientproblem(Circuit(parts))
            js = transientsolve(jp, (0.0, 127e-12); dt = 1e-12, record = :phases, backend = CUDABackend(),
                initialstate = transientstate(jp; flux = [0.4JosephsonCircuits.phi0, 1e-12]))
            jplan = transientquantumplan(js, js.times, [2pi/128e-12]; ports = [1], backend = CUDABackend())
            return () -> transientnoise(js, jplan; frequencies = [2pi/128e-12], weights = [2pi/128e-12])
        end
        @test_throws ArgumentError junctiondevice(false)()
        @test junctiondevice(true)().diagnostics.passed
        # 1 pF discharging at 100 pA through a 10 kOhm port beside a
        # disconnected 1 pH tank driven only after the start, refused at
        # an atol of 1e-6, and at 0 V accepted
        function dischargingdevice(V)
            dp = transientproblem(Circuit([(:p, 1, 0, Port(1; Z0 = 1e4)), (:c, 1, 0, Capacitor(1e-12)),
                (:l, 2, 0, Inductor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:q, 2, 0, Port(2; Z0 = 50.0))]);
                sources = [TransientSource(2, t -> t <= 0 ? 0.0 : 1e-3*sin(1e10*t))])
            ds = transientsolve(dp, (0.0, 15e-10); dt = 1e-10, record = :phases, backend = CUDABackend(),
                initialstate = transientstate(dp; voltage = [V, 0.0]), atol = 1e-6)
            dplan = transientquantumplan(ds, ds.times, [2pi/16e-10]; ports = [1], backend = CUDABackend())
            return () -> transientnoise(ds, dplan; frequencies = [2pi/16e-10], weights = [2pi/16e-10])
        end
        @test_throws ArgumentError dischargingdevice(1e-6)()
        @test dischargingdevice(0.0)().diagnostics.passed
        # 1 mA held by 1 nH, a junction at half its critical current and
        # a rational block under a bias, each settled on the device and
        # restarted from the state the solve left there: the rates it
        # leaves on the fluxes are within the tolerance of the state, and
        # those of the block's port currents no solve carries, so each is
        # at rest and its cold ports leave the vacuum
        function restarteddevice(parts, nports, Ib)
            rp = transientproblem(Circuit(parts); sources = [TransientSource(1, Ib)])
            left = transientstate(transientsolve(rp, (0.0, 2e-9); dt = 1e-12, backend = CUDABackend()))
            rs = transientsolve(rp, (2e-9, 2e-9 + 63e-12); dt = 1e-12, record = :phases, initialstate = left, backend = CUDABackend())
            rplan = transientquantumplan(rs, rs.times, fill(2pi/64e-12, nports); ports = 1:nports, backend = CUDABackend())
            return transientnoise(rs, rplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12]).covariance
        end
        tank(element) = [(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:e, 1, 0, element)]
        @test restarteddevice(tank(Inductor(1e-9)), 1, 1e-3) ≈ Matrix(0.5I, 2, 2) rtol=1e-6
        @test restarteddevice(tank(JosephsonJunction(1e-9)), 1, 0.5*LjtoIc(1e-9)) ≈ Matrix(0.5I, 2, 2) rtol=1e-6
        ral = 2pi*2e9
        rlossy = RationalScattering(-ral .* Matrix(1.0I, 2, 2), ral .* Matrix(1.0I, 2, 2), 0.6 .* [0.0 1.0; 1.0 0.0], [0.3 0.0; 0.0 -0.3]; zref = 50.0)
        @test restarteddevice([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:b, 1, 2, rlossy),
            (:c2, 2, 0, Capacitor(0.3e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))], 2, 1e-6) ≈ Matrix(0.5I, 4, 4) rtol=1e-6
        # a junction at twice its critical current at pi/2 a million turns
        # on, running at 5e10 rad/s, is refused, and at half of it at rest
        # there accepted
        function turneddevice(ratio, phase, V)
            tp = transientproblem(Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(10e-15)),
                (:j, 1, 0, JosephsonJunction(1e-9))]); sources = [TransientSource(1, ratio*LjtoIc(1e-9))])
            ts = transientsolve(tp, (0.0, 63e-12); dt = 1e-12, record = :phases, backend = CUDABackend(),
                initialstate = transientstate(tp; flux = [(phase + 2pi*1e6)*JosephsonCircuits.phi0], voltage = [V]))
            tplan = transientquantumplan(ts, ts.times, [2pi/64e-12]; backend = CUDABackend())
            return () -> transientnoise(ts, tplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError turneddevice(2.0, pi/2, 50.0*LjtoIc(1e-9))()
        @test turneddevice(0.5, asin(0.5), 0.0)().diagnostics.passed
        # a junction without bias a million turns on, at the double
        # nearest to them, is at rest, and a microradian off it is not
        function wounddevice(off)
            wp = transientproblem(Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:j, 1, 0, JosephsonJunction(1e-9))]))
            ws = transientsolve(wp, (0.0, 63e-12); dt = 1e-12, record = :phases, atol = 1e-14, backend = CUDABackend(),
                initialstate = transientstate(wp; flux = [(2pi*1e6 + off)*JosephsonCircuits.phi0]))
            wplan = transientquantumplan(ws, ws.times, [2pi/64e-12]; backend = CUDABackend())
            return () -> transientnoise(ws, wplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test wounddevice(0.0)().diagnostics.passed
        @test_throws ArgumentError wounddevice(1e-6)()
        # a junction between two nodes which only capacitors tie to ground,
        # on a common flux of 1e6 rad and a common 1 mV: its phase moving
        # at 800 rad/s is refused, and without that motion accepted
        function floatingdevice(rate)
            fp = transientproblem(Circuit([(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
                (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:j, 1, 2, JosephsonJunction(1e-9))]))
            phi0 = JosephsonCircuits.phi0
            fs = transientsolve(fp, (0.0, 63e-12); dt = 1e-12, record = :phases, backend = CUDABackend(),
                initialstate = transientstate(fp; flux = [1e6*phi0, 1e6*phi0, 0.0], voltage = [1e-3 + rate*phi0, 1e-3, 0.0]))
            fplan = transientquantumplan(fs, fs.times, [2pi/64e-12]; backend = CUDABackend())
            return () -> transientnoise(fs, fplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError floatingdevice(800.0)()
        @test floatingdevice(0.0)().diagnostics.passed
        # an inductor between two such nodes, on a common flux of 1e6 rad:
        # 1 rad of difference, 330 nA which nothing balances, is refused,
        # with 1 H from one node to ground as well, and the common flux
        # alone accepted
        function offsetdevice(difference, extra = [])
            op = transientproblem(Circuit(vcat([(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
                (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:l, 1, 2, Inductor(1e-9))], extra)))
            phi0 = JosephsonCircuits.phi0
            os = transientsolve(op, (0.0, 63e-12); dt = 1e-12, record = :phases, backend = CUDABackend(),
                initialstate = transientstate(op; flux = [(1e6 + difference)*phi0, 1e6*phi0, 0.0]))
            oplan = transientquantumplan(os, os.times, [2pi/64e-12]; backend = CUDABackend())
            return () -> transientnoise(os, oplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError offsetdevice(1.0)()
        @test offsetdevice(0.0)().diagnostics.passed
        @test_throws ArgumentError offsetdevice(1.0, [(:lg, 1, 0, Inductor(1.0))])()
        # a resistor between them at a common 1 V: 1 uV across 1 kOhm,
        # 1 nA which nothing balances, is refused, and the common voltage
        # alone accepted, with 1 TOhm from one node to ground as well; and
        # so at a common 10 V with a block across them
        function commondevice(difference, level = 1.0, extra = [])
            cp = transientproblem(Circuit(vcat([(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
                (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:r, 1, 2, Resistor(1e3))], extra)))
            cs = transientsolve(cp, (0.0, 63e-12); dt = 1e-12, record = :phases, backend = CUDABackend(),
                initialstate = transientstate(cp; voltage = [level + difference, level, 0.0]))
            cplan = transientquantumplan(cs, cs.times, [2pi/64e-12]; backend = CUDABackend())
            return () -> transientnoise(cs, cplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError commondevice(1e-6)()
        @test commondevice(0.0)().diagnostics.passed
        @test_throws ArgumentError commondevice(1e-6, 1.0, [(:rg, 1, 0, Resistor(1e12))])()
        acrossdevice = [(:a, 1, 2, ScatteringParameters(fill(0.999, 1, 1); zref = 50.0, grounded = false))]
        @test_throws ArgumentError commondevice(1e-6, 10.0, acrossdevice)()
        @test commondevice(0.0, 10.0, acrossdevice)().diagnostics.passed
        # a checkpointed record replayed on the device against the host
        ch = transientsolve(problems, (0.0, 0.5e-9); dt = 2e-12, record = :checkpoints, checkpointevery = 50, rtol = 1e-12)
        cd_ = transientsolve(problems, (0.0, 0.5e-9); dt = 2e-12, record = :checkpoints, checkpointevery = 50, rtol = 1e-12, backend = CUDABackend())
        @test cd_.checkpoints.flux isa CuArray
        @test Array(transientadjoint(cd_, weights).currents) ≈ transientadjoint(ch, weights).currents rtol=1e-8 atol=1e-14
        @test Array(transientadjoint(cd_, weights).currents) ≈ transientadjoint(bh, weights).currents rtol=1e-8 atol=1e-14
        # the batched LU's runs of steps end with the replayed windows
        @test Array(transientadjoint(cd_, weights; factorization = blu).currents) ≈ transientadjoint(ch, weights).currents rtol=1e-8 atol=1e-14
        big = make.(range(0.05e-6, 0.2e-6; length = 130))
        bigh = transientsolve(big, (0.0, 0.2e-9); dt = 2e-12, rtol = 1e-12)
        bigd = transientsolve(big, (0.0, 0.2e-9); dt = 2e-12, rtol = 1e-12, backend = CUDABackend())
        @test Array(bigd.voltage) ≈ bigh.voltage rtol=1e-8 atol=1e-14
        # a condition refreshes its own factorization on the device, where
        # the uniform batch refactorizes a whole chunk: a junction biased
        # hard enough that its frozen operator drifts beside one that
        # never does, against the host, the tangent and the adjoint included
        pcircuit = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0)), ("Lj1", "1", "0", JosephsonJunction(1e-9)),
            ("C1", "1", "0", Capacitor(0.2e-12))])
        pramp(t) = t <= 0 ? 0.0 : t >= 0.5e-9 ? 1.0 : (1 - cospi(t/0.5e-9))/2
        pbase = transientproblem(pcircuit; sources = [TransientSource(1, t -> 0.0)])
        pair = [transientproblem(pbase; sources = [TransientSource(1, let ib = ib; t -> ib*pramp(t) + 1e-9*sinpi(2*3e9*t); end)])
            for ib in (0.2e-6, 0.6e-6)]
        ph = transientsolve(pair, (0.0, 333*15e-12); dt = 15e-12, record = :phases)
        pdv = transientsolve(pair, (0.0, 333*15e-12); dt = 15e-12, record = :phases, backend = CUDABackend())
        @test pdv.stats.factorizations > 10
        @test Array(pdv.voltage) ≈ ph.voltage rtol=1e-8 atol=1e-14
        # The Newton iteration the device decides against the host's
        # (`newtonsolve!`) on the same device and floats: from the solve's
        # initial state, the host's stepping ends on the same state, each
        # condition with the same corrections, refreshes and retries, the
        # drifting condition's refreshes handed to the host.
        JC = JosephsonCircuits
        psys = JC.transientsystem(pbase, 15e-12, LobattoIIIA(), CUDABackend(),
            JC.steppingfactorization(nothing, CUDABackend()))
        hst = JC.batchstepper(psys, pair, 1e-9, 1e-10, 15, JC.batchfactor(psys, 2))
        JC.setstate!(hst, pdv.initialflux, pdv.initialrate, nothing)
        converged = true
        for k in 1:333
            JC.beginstep!(hst, pdv.times[k], pdv.times[k + 1])
            converged &= JC.newtonsolve!(hst.delta, hst.correction, hst.trial, hst.residual, hst.trialresidual,
                hst.baseresidual!, hst.trialresidual!, hst.refresh!, hst.solve!, hst.tolerance, hst.iterations, hst.stalefailed,
                true, hst.newtonwork; accept! = hst.accept!, roundoff = hst.roundoff, pending = hst.pending)
            hst.stalefailed .= hst.newtonwork.fresh
            JC.deviceendpoint!(hst, hst.x)
        end
        @test converged
        @test Array(hst.x) == Array(pdv.finalflux)
        @test Array(hst.v) == Array(pdv.finalrate)
        for j in 1:2
            s = pdv.conditionstats[j]
            nw = hst.newtonwork
            @test (s.newtoncorrections, s.factorizations, s.retries) ==
                (nw.corrections[j], hst.factorizations + nw.factorizations[j], nw.retries[j])
        end
        pweights = [cospi(2*3.1e9*t) for _ in 1:1, t in ph.times]
        @test Array(transientadjoint(pdv, pweights).currents) ≈ transientadjoint(ph, pweights).currents rtol=1e-8 atol=1e-14
        pcurrents = [1e-9*sinpi(2*2.9e9*t) for _ in 1:1, t in ph.times]
        @test Array(transienttangent(pdv, pcurrents).outgoing) ≈ transienttangent(ph, pcurrents).outgoing rtol=1e-8 atol=1e-14
        # a tangent's currents given on the device into a floating branch
        # a capacitive island with a port: the rate along it read at every
        # endpoint, its tangent's and its adjoint's readings, on the device
        # as on the host
        isl = Circuit([("p1", "1", "0", Port(1)), ("c12", "1", "2", Capacitor(1e-12)),
            ("j1", "1", "0", JosephsonJunction(1e-9)), ("j2", "2", "0", JosephsonJunction(1e-9))])
        ip = transientproblem(isl; sources = [TransientSource(1, t -> 1e-6*sinpi(1e10*t))])
        ih = transientsolve(ip, (0.0, 100e-12); dt = 1e-12, record = :states)
        id = transientsolve(ip, (0.0, 100e-12); dt = 1e-12, record = :states, backend = CUDABackend())
        @test Array(id.voltage) ≈ ih.voltage rtol=1e-8 atol=1e-14
        @test Array(id.finalrate) ≈ ih.finalrate rtol=1e-8
        icur = [1e-8*sinpi(2*1.1e9*t) for _ in 1:1, t in ih.times]
        @test Array(transienttangent(id, icur).voltage) ≈ transienttangent(ih, icur).voltage rtol=1e-8 atol=1e-14
        iw = [cospi(2*1.7e9*t) for _ in 1:1, t in ih.times]
        @test Array(transientadjoint(id, iw).currents) ≈ transientadjoint(ih, iw).currents rtol=1e-8 atol=1e-14
        # a port reads, two sources of one waveform into it and out of it,
        # judged on the host form the steps take, against the host
        flc = Circuit([("C1", "1", "2", Capacitor(1e-12)), ("P1", "1", "2", Port(1; Z0 = 50.0)),
            ("I1", "0", "1", CurrentSource(0.0)), ("I2", "2", "0", CurrentSource(0.0))])
        flwave(t) = 1e-6*sinpi(2e9*t)
        flp = transientproblem(flc; sources = [TransientSource(:I1, flwave), TransientSource(:I2, flwave)])
        flh = transientsolve(flp, (0.0, 0.2e-9); dt = 1e-12, record = :phases)
        fld = transientsolve(flp, (0.0, 0.2e-9); dt = 1e-12, record = :phases, backend = CUDABackend())
        fl = 1e-7 .* cospi.(3e9 .* flh.times)
        @test Array(transienttangent(fld, CuArray(permutedims([fl fl])); targets = ["I1", "I2"]).voltage) ≈
            transienttangent(flh, permutedims([fl fl]); targets = ["I1", "I2"]).voltage rtol=1e-8 atol=1e-14
        @test_throws ArgumentError transienttangent(fld, CuArray(permutedims([fl zero(fl)])); targets = ["I1", "I2"])
        # One step's residuals on the device against the host's at the same
        # state, evaluation by evaluation: a chain of more rows and junctions
        # than a workgroup of the device's kernels holds, with inductors to
        # ground, three conditions at the state the host reached in thirty
        # steps, the step's right hand side and tolerances, and the residual
        # at the predictor and at a smaller trial. These agree to rounding,
        # and the column maxima the device's kernels take, each into its
        # evaluation's slot, are the host's loop over the device's own
        # arrays, bitwise, as they are at the next step from a smaller state.
        JC = JosephsonCircuits
        chain = Any[(:p1, 1, 0, Port(1; Z0 = 50.0))]
        for i in 1:150
            push!(chain, (Symbol(:j, i), i, i + 1, JosephsonJunction(IctoLj(3.4e-6))), (Symbol(:c, i), i + 1, 0, Capacitor(45e-15)))
            i % 5 == 0 && push!(chain, (Symbol(:l, i), i + 1, 0, Inductor(2e-9)))
        end
        push!(chain, (:p2, 151, 0, Port(2; Z0 = 50.0)))
        cbase = transientproblem(Circuit(chain); sources = [TransientSource(1, t -> 0.0)])
        cmake(a) = transientproblem(cbase; sources = [TransientSource(1, let a = a; t -> t <= 0 ? 0.0 : a*sinpi(2*7e9*t); end)])
        cproblems = cmake.([0.3e-6, 1.0e-6, 2.0e-6])
        steppers = map((JC.CPU(), CUDABackend())) do backend
            sys = JC.transientsystem(cbase, 2.5e-12, LobattoIIIA(), backend, JC.steppingfactorization(nothing, backend))
            JC.batchstepper(sys, cproblems, 1e-9, 1e-10, 15, JC.batchfactor(sys, 3))
        end
        hst, dst = steppers
        n = length(cbase)
        JC.setstate!(hst, zeros(n, 3), zeros(n, 3), nothing)
        for k in 1:30
            JC.advance!(hst, (k - 1)*2.5e-12, k*2.5e-12, k)
        end
        JC.setstate!(dst, hst.x, hst.v, hst.lastdelta)
        copyto!(dst.ca, hst.ca)
        hostmaxima(st) = JC.columnmaxima!(zeros(JC.COLUMNMAXIMA, 3), Array(st.residual), Array(st.rowtol.rows), Array(st.delta),
            Array(st.x), Array(st.X), Array(st.jwork), Array(st.rhs), Val(size(st.residual, 3)))
        trialmaxima(st) = JC.columnmaxima!(zeros(JC.COLUMNMAXIMA, 3), Array(st.trialresidual), Array(st.rowtol.rows), Array(st.trial),
            Array(st.x), Array(st.X), Array(st.jwork), Array(st.rhs), Val(size(st.residual, 3)))
        norms = map(steppers) do st
            JC.beginstep!(st, 30*2.5e-12, 31*2.5e-12)
            base = zeros(3)
            st.baseresidual!(base, st.residual, st.delta)
            st === dst && @test view(st.maxima, :, :, 1) == hostmaxima(st)
            # the trial at half the step back along the increments, which
            # the device's evaluation forms in its own launch
            trial = zeros(3)
            JC.evaluatetrial!(st.trialresidual!, trial, st.trialresidual, st.trial, st.delta,
                st === dst ? CuArray(fill(0.5, 3)) : fill(0.5, 3), st.delta)
            @test Array(st.trial) == 0.5 .* Array(st.delta)
            st === dst && @test view(st.maxima, :, :, 2) == trialmaxima(st)
            (base, trial)
        end
        @test all(isapprox.(Array(dst.rhs), hst.rhs; rtol = 1e-14, atol = 1e-14*maximum(abs, hst.rhs)))
        @test all(isapprox.(Array(dst.rowtol.rows), hst.rowtol.rows; rtol = 1e-14))
        @test maximum(abs.(Array(dst.residual) .- hst.residual) ./ hst.rowtol.rows) < 1e-4
        @test maximum(abs.(Array(dst.trialresidual) .- hst.trialresidual) ./ hst.rowtol.rows) < 1e-4
        @test norms[2][1] ≈ norms[1][1] rtol=1e-4
        @test norms[2][2] ≈ norms[1][2] rtol=1e-4
        # a step on the device, then the next step's residual from a smaller
        # state: the maxima are the next step's alone
        JC.advance!(dst, 30*2.5e-12, 31*2.5e-12, 31)
        dst.x .*= 0.5
        JC.beginstep!(dst, 31*2.5e-12, 32*2.5e-12)
        dst.baseresidual!(zeros(3), dst.residual, dst.delta)
        @test view(dst.maxima, :, :, 1) == hostmaxima(dst)
        @test all(>(1), norms[1][2])
    end

    @testset "a device step runs ahead with the corrections the last steps took" begin
        # junctions driven so hard that every step takes three corrections or
        # four: the steps run ahead of their reads converge but where the
        # count rises, instead of each being taken again
        JC = JosephsonCircuits
        els = Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:p2, 9, 0, Port(2; Z0 = 50.0))]
        for i in 1:8
            push!(els, (Symbol(:j, i), i, i + 1, JosephsonJunction(IctoLj(3.4e-6))), (Symbol(:c, i), i + 1, 0, Capacitor(45e-15)))
        end
        dt = 1/(40*7e9)
        problem = transientproblem(Circuit(els); sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 1e-6*sinpi(2*7e9*t))])
        sys = JC.transientsystem(problem, dt, LobattoIIIA(), CUDABackend(), JC.steppingfactorization(nothing, CUDABackend()))
        st = JC.batchstepper(sys, [problem], 1e-9, 1e-10, 15, JC.batchfactor(sys, 1))
        JC.setstate!(st, zeros(9, 1), zeros(9, 1), nothing)
        JC.advance!(st, 0.0, dt, 1)
        refused = 0
        for k in 2:30
            JC.launchahead!(st, (k - 1)*dt, k*dt, k, 1)
            JC.deviceendpoint!(st, st.x, st.decided)
            JC.settleahead!(st, 1) && continue
            refused += 1
            JC.retakestep!(st, (k - 1)*dt, k*dt, k)
        end
        @test st.newtonwork.corrections[1] >= 3*30
        @test refused <= 5
    end
    @testset "a perfect coupling's multiplier read on the device" begin
        # a transformer at k = 1 with a junction on each node and no
        # capacitance: the endpoint reads the current along the null vector
        # of the coupled inductors with the differentiated constraint, and
        # the adjoint carries the transposed constraint back on the device
        circuit = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0)), ("P2", "2", "0", Port(2; Z0 = 50.0)),
            ("L1", "1", "0", Inductor(1e-9)), ("L2", "2", "0", Inductor(4e-9)), ("K1", "L1", "L2", MutualInductor(1.0)),
            ("J1", "1", "0", JosephsonJunction(2e-9)), ("J2", "2", "0", JosephsonJunction(3e-9))])
        prob = transientproblem(circuit; sources = [TransientSource(1, t -> 1e-7*sinpi(2*3e9*t))])
        host = transientsolve(prob, (0.0, 0.5e-9); dt = 2e-12, record = :states, rtol = 1e-12)
        device = transientsolve(prob, (0.0, 0.5e-9); dt = 2e-12, record = :states, rtol = 1e-12, backend = CUDABackend())
        @test Array(device.outgoing) ≈ host.outgoing rtol=1e-10 atol=1e-14*maximum(abs, host.outgoing)
        weights = [sinpi(0.1*i*j) for i in 1:2, j in eachindex(host.times)]
        @test Array(transientadjoint(device, weights).currents) ≈ transientadjoint(host, weights).currents rtol=1e-10
        @test Array(transientsensitivity(device, ["J1"]).outgoing) ≈ transientsensitivity(host, ["J1"]).outgoing rtol=1e-10
    end

    @testset "the batched cuDSS policy reaches both of its callers" begin
        # `_cudss_sweep` sets the package's pivot and refinement policy
        # before applying the caller's own settings, and both the frequency
        # sweep and the transient batch make their solvers through it. The
        # policy can only be checked by reading it back off the solver,
        # since cuDSS applies it inside the factorization: the pivot
        # threshold, and the refinement, which the solves take only after a
        # factorization which replaced a pivot.
        SA = JosephsonCircuits.SparseArrays
        sweepsolve!(S) = (JosephsonCircuits._cudss_sweeprefactorize!(S;
            count = true); JosephsonCircuits._cudss_sweepapply!(S, S.X, S.B);
            CUDA.synchronize(); S.X)
        At = SA.sparse(transpose(SA.sparse([1,2,3,1], [1,2,3,3],
            ComplexF64[2,3,4,1], 3, 3)))
        rowptr = CuVector{Int32}(SA.getcolptr(At))
        colind = CuVector{Int32}(SA.rowvals(At))
        nzval = CuMatrix{ComplexF64}(repeat(SA.nonzeros(At), 1, 2))
        X = CUDA.zeros(ComplexF64, 3, 1, 2)
        B = CUDA.ones(ComplexF64, 3, 1, 2)
        S = JosephsonCircuits._cudss_sweep(rowptr, colind, nzval, X, B)
        @test CUDSS.cudss_get(S.solver, "pivot_epsilon") == 1e-8
        @test S.steps == 2
        S2 = JosephsonCircuits._cudss_sweep(rowptr, colind, nzval, X, B;
            pivot_epsilon = 1e-3, ir_n_steps = 5)
        @test CUDSS.cudss_get(S2.solver, "pivot_epsilon") == 1e-3
        @test S2.steps == 5
        # the batch solves, of two systems and of one, whose descriptors
        # are bound as the single system's matrices, against the host; no
        # pivot replaced, so no refinement
        xref = Matrix(transpose(At)) \ ones(ComplexF64, 3)
        sweepsolve!(S)
        @test Array(X)[:, 1, 1] ≈ xref && Array(X)[:, 1, 2] ≈ xref
        @test JosephsonCircuits._cudss_sweeppivots(S) == 0
        @test CUDSS.cudss_get(S.solver, "ir_n_steps") == 0
        X1 = CUDA.zeros(ComplexF64, 3, 1, 1)
        S1 = JosephsonCircuits._cudss_sweep(rowptr, colind, nzval[:, 1:1], X1,
            CUDA.ones(ComplexF64, 3, 1, 1))
        sweepsolve!(S1)
        @test Array(X1)[:, 1, 1] ≈ xref
        Y1 = CUDA.zeros(ComplexF64, 3, 1, 1)
        JosephsonCircuits._cudss_sweepapply!(S1, Y1, CUDA.ones(ComplexF64, 3, 1, 1))
        CUDA.synchronize()
        @test Array(Y1)[:, 1, 1] ≈ xref
        # device-side error information after a batch's solves (set as
        # cuDSS sets it, its calls returning success) fails the check with
        # the value, and the next refactorization, before which CUDSS.jl
        # clears it, reads it first; the value is reported once, and both
        # batches solve again after it
        for T in (S, S1)
            CUDSS.cudss_set(T.solver, "info", 19)
            @test_throws "information 19 after the batch's" JosephsonCircuits._cudss_sweepcheck(T)
            @test CUDSS.cudss_get(T.solver, "info") == 0
            CUDSS.cudss_set(T.solver, "info", 19)
            @test_throws "information 19 after the batch's" JosephsonCircuits._cudss_sweeprefactorize!(T)
            @test Array(sweepsolve!(T))[:, 1, 1] ≈ xref
            @test isnothing(JosephsonCircuits._cudss_sweepcheck(T))
        end
        # and so for a single system: after solves on device vectors, read
        # by the operation which takes them (`checksolves`) and by the next
        # refactorization, and after a solve whose solution is copied to
        # the host, by the solve; each time reported once, the system
        # solving again after it
        Ah = SA.sparse([1,2,3,1], [1,2,3,3], ComplexF64[2,3,4,1], 3, 3)
        bh = ComplexF64[1, 2, 3]
        F = JosephsonCircuits._cudss_factorize(Ah)
        xd = CUDA.zeros(ComplexF64, 3)
        JosephsonCircuits.myldiv!(xd, F, CuVector(bh))
        CUDSS.cudss_set(F.solver, "info", 19)
        @test_throws "information 19 after the last" JosephsonCircuits.checksolves(F)
        @test isnothing(JosephsonCircuits.checksolves(F))
        CUDSS.cudss_set(F.solver, "info", 19)
        @test_throws "information 19 after the last" JosephsonCircuits._cudss_factorize!(F, Ah)
        JosephsonCircuits._cudss_factorize!(F, Ah)
        CUDSS.cudss_set(F.solver, "info", 19)
        @test_throws "information 19 after the last" JosephsonCircuits.myldiv!(zeros(ComplexF64, 3), F, bh)
        @test JosephsonCircuits.myldiv!(zeros(ComplexF64, 3), F, bh) ≈ Ah \ bh

        # the transient batch reaches the same call, on a circuit whose
        # scattering block carries the auxiliary port current rows the
        # policy is there for
        Sm = ComplexF64[0 1; 1 0]
        circuit = Circuit([
            ("p1", "1", "0", Port(1)),
            ("b", "1", "2", ScatteringParameters(Sm; zref = 50.0,
                noise = Lossless())),
            ("c", "2", "0", Capacitor(1e-12)),
            ("jj", "2", "0", JosephsonJunction(1e-9))])
        drive(t) = t <= 0 ? 0.0 : 0.1e-6*sinpi(2*3e9*t)
        prob = transientproblem(circuit;
            sources = [TransientSource(1, drive)])
        function onthedevice(; kw...)
            reuse = JosephsonCircuits.TransientReuse()
            sol = transientsolve(prob, (0.0, 0.2e-9); dt = 2e-12,
                rtol = 1e-12,
                backend = CUDABackend(), reuse = reuse, kw...)
            return reuse.factor[1].factors[1], sol
        end
        # a step on cuDSS (the batched LU is the device's default) takes the
        # policy's settings, and the caller's in their place
        tfactor, tdev = onthedevice(; factorization = CUDSSFactorization())
        @test CUDSS.cudss_get(tfactor.solver, "pivot_epsilon") == 1e-8
        @test tfactor.steps == 2
        tfactor2, tdev2 = onthedevice(; factorization =
            CUDSSFactorization(pivot_epsilon = 1e-3, ir_n_steps = 5))
        @test CUDSS.cudss_get(tfactor2.solver, "pivot_epsilon") == 1e-3
        @test tfactor2.steps == 5
        # and the block's rows come back on the host's answer either way
        thost = transientsolve(prob, (0.0, 0.2e-9); dt = 2e-12,
            rtol = 1e-12)
        @test Array(tdev.outgoing) ≈ thost.outgoing rtol=1e-8 atol=1e-14
        @test Array(tdev2.outgoing) ≈ thost.outgoing rtol=1e-8 atol=1e-14
    end

    @testset "cuDSS refines the solves on a factorization which replaced a pivot" begin
        # A's first pivot, alone in its supernode, is below a raised
        # threshold and replaced, by 1e-3 in place of 0.9e-3: each step of
        # refinement divides that component's error by ten, so the default's
        # two steps leave 1e-3 where none leave 1e-1. A refactorization at
        # values which replace no pivot turns the refinement off. Batched
        # (two systems) and unbatched.
        SA = JosephsonCircuits.SparseArrays
        sweepsolve!(S) = (JosephsonCircuits._cudss_sweeprefactorize!(S;
            count = true); JosephsonCircuits._cudss_sweepapply!(S, S.X, S.B);
            CUDA.synchronize(); S.X)
        A = SA.sparse(ComplexF64[0.9e-3 0 0; 0 4 1; 0 1 4])
        Awell = SA.sparse(ComplexF64[2 0 0; 0 4 1; 0 1 4])
        b = ComplexF64[1, 2, 3]
        relerr(x, M) = norm(x - M \ b)/norm(M \ b)
        At = SA.sparse(transpose(A))
        rowptr = CuVector{Int32}(SA.getcolptr(At))
        colind = CuVector{Int32}(SA.rowvals(At))
        for (steps, err) in ((2, 1e-3), (0, 1e-1))
            X = CUDA.zeros(ComplexF64, 3, 1, 2)
            S = JosephsonCircuits._cudss_sweep(rowptr, colind,
                CuMatrix(repeat(SA.nonzeros(At), 1, 2)), X,
                CuArray(repeat(b, 1, 1, 2)); pivot_epsilon = 1e-3,
                ir_n_steps = steps)
            sweepsolve!(S)
            @test JosephsonCircuits._cudss_sweeppivots(S) == 2
            @test CUDSS.cudss_get(S.solver, "ir_n_steps") == steps
            @test relerr(Array(X)[:, 1, 2], A) ≈ err rtol = 1e-3
            S.nzval .= CuMatrix(repeat(SA.nonzeros(SA.sparse(transpose(Awell))), 1, 2))
            sweepsolve!(S)
            @test JosephsonCircuits._cudss_sweeppivots(S) == 0
            @test CUDSS.cudss_get(S.solver, "ir_n_steps") == 0
            @test relerr(Array(X)[:, 1, 1], Awell) < 1e-14

            f = CUDSSFactorization(pivot_epsilon = 1e-3, ir_n_steps = steps)
            F = JosephsonCircuits.factorize(f, A)
            x = JosephsonCircuits.myldiv!(CUDA.zeros(ComplexF64, 3), F, CuArray(b))
            @test CUDSS.cudss_get(F.solver, "ir_n_steps") == steps
            @test relerr(Array(x), A) ≈ err rtol = 1e-3
            JosephsonCircuits.refactorize!(f, F, Awell)
            JosephsonCircuits.myldiv!(x, F, CuArray(b))
            @test CUDSS.cudss_get(F.solver, "ir_n_steps") == 0
            @test relerr(Array(x), Awell) < 1e-14
        end
    end

    @testset "a cuDSS batch solves its transpose on its one factorization" begin
        # complex nonsymmetric systems, a batch of two with two right hand
        # sides each, handed as compressed sparse row: a transposed solve is
        # the host's solve of the transpose, not of the adjoint, and a solve
        # after it the system's again. A pivot below a raised threshold,
        # alone in its supernode, is replaced, by 1e-3 in place of 0.9e-3,
        # and the transposed solves refine as the others do, two steps
        # leaving 1e-3 of that component's error.
        SA = JosephsonCircuits.SparseArrays
        M(k) = SA.sparse(ComplexF64[0.9e-3 0 0 0; 0 4+1im 1-2im 0.5im;
            0 0.3+k*1im 3-1im 2im; 0 1im -1+2k 2+2im])
        Ms = [M(1), M(2)]
        Mt = SA.sparse(transpose(Ms[1]))
        rowptr = CuVector{Int32}(SA.getcolptr(Mt))
        colind = CuVector{Int32}(SA.rowvals(Mt))
        nzval = CuMatrix(hcat([SA.nonzeros(SA.sparse(transpose(A)))
            for A in Ms]...))
        Bh = reshape(ComplexF64[sin(i + 3j + 5k) + 1im*cos(2i - j*k)
            for i in 1:4, j in 1:2, k in 1:2], 4, 2, 2)
        B = CuArray(Bh)
        X = CUDA.zeros(ComplexF64, 4, 2, 2)
        S = JosephsonCircuits._cudss_sweep(rowptr, colind, nzval, X, B;
            pivot_epsilon = 1e-3)
        JosephsonCircuits._cudss_sweeprefactorize!(S; count = true)
        @test JosephsonCircuits._cudss_sweeppivots(S) == 2
        for transposed in (true, false, true)
            Y = CUDA.zeros(ComplexF64, 4, 2, 2)
            JosephsonCircuits._cudss_sweepapply!(S, Y, B; transposed)
            CUDA.synchronize()
            for k in 1:2, j in 1:2
                op = transposed ? transpose : identity
                x = Array(Y)[:, j, k]
                ref = Matrix(op(Ms[k])) \ Bh[:, j, k]
                @test abs(x[1] - ref[1]) ≈ 1e-3*abs(ref[1]) rtol = 1e-2
                @test x[2:4] ≈ ref[2:4] rtol = 1e-12
                transposed && @test !isapprox(x[2:4],
                    (Matrix(adjoint(Ms[k])) \ Bh[:, j, k])[2:4]; rtol = 1e-3)
            end
        end
        JosephsonCircuits._cudss_release!(S)
    end

    @testset "a device sweep refines its solves to the host's accuracy" begin
        # a long two-tone chain, at frequencies where cuDSS's factorization
        # replaces no pivot and its solves alone fall short of the host's
        # scattering parameters by orders of magnitude: one step of
        # refinement on every solve brings every frequency to the host's,
        # and the batch's refinement setting is the sweep's
        c = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
        for i in 1:1000
            push!(c, ("Lj$(i)", "$(i)", "$(i+1)", JosephsonJunction(100e-12)))
            push!(c, ("C$(i)", "$(i)", "0", Capacitor(40e-15)))
        end
        push!(c, ("C1001", "1001", "0", Capacitor(40e-15)),
            ("R2", "1001", "0", Resistor(50.0)))
        line = Circuit(c)
        nl = hbnlsolve((2*pi*7e9, 2*pi*7.3e9), (4, 4),
            [(mode = (1, 0), port = 1, current = 0.7e-6),
            (mode = (0, 1), port = 1, current = 0.7e-6)], line;
            keyedarrays = false)
        ws = (2pi .* collect(range(4.0e9, 6.0e9, length = 180)) .+
            2pi*1.234e6)[[10, 11, 18]]
        sweep(; kw...) = Array(hblinsolve(ws, line; nonlinear = nl,
            Nmodulationharmonics = (2, 2), keyedarrays = false, kw...).S)
        host = sweep(factorization = JosephsonCircuits.KLUFactorization())
        err(S) = maximum(abs.(S .- host))/maximum(abs.(host))
        @test err(sweep(backend = CUDABackend())) < 1e-11
        @test err(sweep(backend = CUDABackend(),
            factorization = CUDSSFactorization())) < 1e-11
        reuse = JosephsonCircuits.LinearizedReuse()
        sweep(backend = CUDABackend(), reuse = reuse,
            factorization = CUDSSFactorization())
        @test CUDSS.cudss_get(reuse.sweep.factorization[].solver,
            "ir_n_steps") >= 1
        JosephsonCircuits.reset!(reuse)
    end

    @testset "a device sweep solves again with matching what the batch misses" begin
        # resonators whose inductors are each coupled to one of the bias
        # inductors in series on a flux line: the line's inner nodes are
        # joined only by coupled inductors, which leaves zeros on the
        # diagonal. The uniform batch, which cannot match, replaces those
        # pivots and misses the backward error tolerance at every
        # frequency; each is factorized again with matching and agrees
        # with the host's partial pivoting
        n = 2
        c = Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:p2, n + 2, 0, Port(2; Z0 = 50.0))]
        for i in 1:n
            r, b = i + 1, n + i + 1
            push!(c, (Symbol(:cc, i), 1, r, Capacitor(50e-15)),
                (Symbol(:cr, i), r, 0, Capacitor(0.5e-12)),
                (Symbol(:lr, i), r, 0, Inductor(0.5e-9*(1 + 0.02i))),
                (Symbol(:lb, i), b, i == n ? 0 : b + 1, Inductor(1e-12)),
                (Symbol(:k, i), Symbol(:lr, i), Symbol(:lb, i),
                    MutualInductor(0.999)))
        end
        line = Circuit(c)
        ws = 2pi*collect(range(5e9, 9e9, length = 3))
        sweep(; kw...) = hblinsolve(ws, line; keyedarrays = false, kw...)
        host = Array(sweep(factorization = JosephsonCircuits.KLUFactorization()).S)
        # the structured factors' matching, made at the first frequency,
        # pairs those rows, and their solves need no recovery
        structured = sweep(backend = CUDABackend())
        @test maximum(abs.(Array(structured.S) .- host)) < 1e-10*maximum(abs.(host))
        @test structured.solverinfo == JosephsonCircuits.RefinementInfo()
        dev = sweep(backend = CUDABackend(), factorization = CUDSSFactorization())
        @test maximum(abs.(Array(dev.S) .- host)) < 1e-10*maximum(abs.(host))
        @test dev.solverinfo == JosephsonCircuits.RefinementInfo(
            checked = length(ws), recovered = length(ws), unresolved = 0)
        # the device memory the sweep takes in CUDA.jl's pool, its batch's
        # arrays and those of the system it factorized again with matching,
        # is what its budget counts, without the shares of cuDSS's estimate
        # (cuDSS allocates its factors itself)
        JC = JosephsonCircuits
        d = sweep(debuglsys = true)
        b = Matrix{ComplexF64}(d.bnm)
        spec = (full = true, rows = Int[])
        GC.gc(); CUDA.reclaim()
        held, counted = let u0 = CUDA.used_memory()
            GC.enable(false)
            try
                ds = JC.devicesolutions(d.lsys, b, ws, CUDABackend(), spec,
                    spec; factorization = CUDSSFactorization())
                JC.solvebatch!(ds, 1)
                held = CUDA.used_memory() - u0
                fixed, persystem = JC.sweepbytes(d.lsys, size(b, 2), spec,
                    spec, ds.nb, ds.factorbytes)
                @test ds.nb == length(ws) && !isnothing(ds.matched[])
                JC.releasesweep!(ds)
                held, fixed + ds.nb*persystem - (ds.nb + 1)*ds.factorbytes.system
            finally
                GC.enable(true)
            end
        end
        @test held == counted
    end

    @testset "each system a device sweep solves again is matched and delayed by its own values" begin
        # two tanks whose node diagonals, 2/L - w^2 C with power-of-two
        # values, vanish at the second and at the third frequency, singular
        # pivots in different blocks. The row of such a node reads only the
        # port node, whose exact solution, a short, is zero: the factors
        # with the pivot replaced solve it to rounding, which the backward
        # error judges by row, and every frequency is accepted from the
        # batch and agrees with KLU. Without matching, in batches of one,
        # each system solved again (asked here of every frequency) is
        # factorized from its own values, and the factors of the second and
        # of the third delay their own failed block
        JC = JosephsonCircuits
        tank(i, s) = [("lc$i", "a", "t$i", Inductor(2.0^-29)),
            ("c$i", "t$i", "0", Capacitor(2.0^-30/s^2)), ("l$i", "t$i", "0", Inductor(2.0^-29))]
        c = Circuit(vcat(Any[("p1", "a", "0", Port(1; Z0 = 50.0))], tank(1, 2.0), tank(2, 4.0),
            Any[("co", "a", "o", Capacitor(2.0^-32)), ("p2", "o", "0", Port(2; Z0 = 50.0))]))
        ws = 2.0^30 .* [1.5, 2.0, 4.0]
        host = hblinsolve(ws, c; factorization = JC.KLUFactorization(), keyedarrays = false)
        for f in (nothing, CUDSSFactorization())
            dev = hblinsolve(ws, c; backend = CUDABackend(), factorization = f, keyedarrays = false)
            @test agree(dev.S, host.S; rtol = 1e-10)
            @test dev.solverinfo == JC.RefinementInfo()
        end
        d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
        lsys, b = d.lsys, Matrix{ComplexF64}(d.bnm)
        f0 = JC.factorizationlayout(JC.linearizedfactorization(), Int(lsys.Nmodes);
            backend = CUDABackend())
        f = JC.StructuredLU.structuredfactorization(f0.m; order = f0.order, matching = false,
            modewidths = f0.modewidths, blocksizes = f0.blocksizes)
        spec = (full = true, rows = Int[])
        ds = JC.devicesolutions(lsys, b, ws, CUDABackend(), spec, spec; factorization = f)
        fixed, persystem = JC.sweepbytes(lsys, size(b, 2), spec, spec, length(ws), ds.factorbytes)
        JC.releasesweep!(ds)
        ds = JC.devicesolutions(lsys, b, ws, CUDABackend(), spec, spec; factorization = f,
            budget = fixed + persystem)
        @test ds.nb == 1
        A = copy(lsys.Asparse)
        X = similar(b)
        for i in eachindex(ws)
            JC.solvebatch!(ds, i)
            JC.assemblesystemmatrix!(A, lsys, [ws[i]])
            JC.forwardsolution!(X, ds, i)
            @test X ≈ A \ b rtol = 1e-10
            # the system solved again, as one whose batch solve missed
            # the tolerance in every direction
            JC.resolvematched!(ds, [1], map(_ -> [Inf], JC.sweepdirections(ds)))
        end
        @test isempty(ds.batch.structured.delayed) && length(ds.matched[].delayed) == 2
        @test ds.record[] == JC.RefinementInfo(checked = 3, recovered = 3, unresolved = 0)
        JC.releasesweep!(ds)
    end

    @testset "a device sweep matches a near singular coupled pair away" begin
        # two inductors coupled at k = 1 - 1e-12: the identity matching
        # eliminates their currents one after the other to a pivot of
        # cancellation, which one step of refinement does not correct; the
        # matching of their inductance matrix pivots them on the nodes' rows,
        # and every frequency meets the backward error tolerance at once
        JC = JosephsonCircuits
        c = Circuit(Any[("Cg1", "1", "0", Capacitor(6.162606355297389e-15)),
            ("Cg2", "2", "0", Capacitor(1.6089615422595612e-14)),
            ("Cg3", "3", "0", Capacitor(6.749917958860556e-15)),
            ("Cg4", "4", "0", Capacitor(1.1279176646947363e-13)),
            ("L5", "1", "2", Inductor(6.028081055341102e-11)),
            ("L6", "2", "3", Inductor(6.02242672575288e-10)),
            ("L7", "2", "4", Inductor(8.811280363835277e-10)),
            ("L8", "1", "4", Inductor(1.0581805490144923e-10)),
            ("C9", "1", "4", Capacitor(1.2230784443959762e-13)),
            ("C10", "2", "0", Capacitor(2.6760842544701256e-15)),
            ("L11", "3", "2", Inductor(3.11080034067489e-10)),
            ("K12", "L6", "L11", MutualInductor(1 - 1e-12)),
            ("P13", "1", "0", Port(1; Z0 = 50.0))])
        ws = 2pi .* collect(range(5e9, 12e9, length = 33))
        host = hblinsolve(ws, c; factorization = JC.KLUFactorization(), keyedarrays = false)
        dev = hblinsolve(ws, c; backend = CUDABackend(), keyedarrays = false)
        @test agree(dev.S, host.S; rtol = 1e-12)
        @test dev.solverinfo == JC.RefinementInfo()
    end

    @testset "a device sweep keeps the rows of a perfectly coupled pair" begin
        # inductors coupled at k = -1 and k = 1 under two pumps: the pair's
        # inductance matrix is singular, the matching keeps their rows, and
        # the batch's structured factors meet the tolerance in both
        # directions at every frequency with no system factorized again.
        # At k = 1 - 1e-13 the pair's pivot is 2e-13, which the plan's
        # elimination of the node block they join before them lifts: the
        # matching keeps their rows too. The sensitivities, which are close
        # to zero here, are compared on the scale of S. cuDSS's uniform
        # batch solves the current of the pair at k = +-1, whose exact
        # solution is zero for every source, to entries of rounding size:
        # the backward error judges that row by row, and every frequency
        # is accepted, with no warning and the host's outputs
        JC = JosephsonCircuits
        dc = (dc = true, odd = true, even = true)
        pair(k) = Circuit(Any[("Cg1", "1", "0", Capacitor(2.434823529858911e-13)),
            ("Cg2", "2", "0", Capacitor(1.8697636779084156e-14)),
            ("L3", "1", "2", Inductor(7.934151022949312e-11)),
            ("K4", "1", "2", NonlinearInductor(1.4701622462725477e-10,
                PolynomialCPR([1.0, 0.0, -0.004128788187602384]))),
            ("L5", "1", "2", Inductor(1.6492904778805193e-9)),
            ("M6", "L3", "L5", MutualInductor(k)),
            ("P7", "1", "0", Port(1; Z0 = 50.0))])
        pumps = ((2.611272384815755e10, 4.089837845515174e10),
            [(mode = (1, 0), port = 1, current = 6.293038153682287e-8),
                (mode = (0, 1), port = 1, current = 2.7111228714991182e-8)],
            [2.9915933762909187e10, 8.202444970972882e10])
        cases = [(Circuit(Any[("Cg1", "1", "0", Capacitor(2.844706761371376e-13)),
                ("Cg2", "2", "0", Capacitor(3.476214933868334e-13)),
                ("J3", "1", "2", JosephsonJunction(1.6256273065600769e-9)),
                ("L4", "1", "0", Inductor(1.9953699290539637e-9)),
                ("L5", "1", "0", Inductor(6.889659204993991e-10)),
                ("M6", "L4", "L5", MutualInductor(-1.0)),
                ("P7", "1", "0", Port(1; Z0 = 50.0))]),
            (3.947448682082447e10, 1.1679377245137253e10),
            [(mode = (1, 0), port = 1, current = 2.055820156705419e-8),
                (mode = (0, 1), port = 1, current = 3.3835201491032444e-8)],
            [2.323120730339792e10, 2.7713058851925884e10, 3.219491040045385e10]),
            (pair(1.0), pumps...), (pair(1 - 1e-13), pumps...)]
        for (c, wp, src, ws) in cases
            nl = hbnlsolve(wp, (6, 3), src, c; keyedarrays = false, dc...)
            sweep(; kw...) = hblinsolve(ws, c; nonlinear = nl, Nmodulationharmonics = (2, 2),
                keyedarrays = false, returnSsensitivity = true, sensitivitynames = ["Cg1", "Cg2"], kw...)
            host = sweep(factorization = JC.KLUFactorization())
            dev = sweep(backend = CUDABackend())
            @test dev.solverinfo == JC.RefinementInfo()
            @test agree(dev.S, host.S; rtol = 1e-10)
            @test norm(Array(dev.Ssensitivity) - host.Ssensitivity) <=
                1e-8*max(norm(host.Ssensitivity), norm(host.S))
            cudss = @test_logs sweep(backend = CUDABackend(), factorization = CUDSSFactorization())
            @test cudss.solverinfo == JC.RefinementInfo()
            @test agree(cudss.S, host.S; rtol = 1e-10)
        end
    end

    @testset "a device sweep judges by row only the rows which read the rounding" begin
        # a port behind a large capacitor C4 and a small one C3 into a coupled
        # pair to ground, with a capacitor C5 to a node of nothing else: at
        # the higher frequency the fluxes of nodes 3 and 4 are twenty decades
        # above node 1's, the node block of 2 and 5 is singular in the order
        # of the first frequency's matching, and the solve of the batch is
        # wrong in node 2's flux, which only the pair's current rows show.
        # Those rows read their currents, well above the rounding of the
        # solution, through coefficients of picohenries, so they keep the
        # componentwise error, and the frequency is solved again: S is the
        # closed form of the series impedance, within the condition of the
        # nodal matrix (3e7) times the rounding
        L1, L2, C3, C4, C5, k, Z0 = 8.62e-12, 2.0e-11, 2.11e-16, 6.14e-8, 1.39e-9, -0.895, 57.3
        c = Circuit(Any[("P1", "4", "0", Port(1; Z0 = Z0)),
            ("L1", "1", "0", Inductor(L1)), ("L2", "1", "2", Inductor(L2)),
            ("C3", "2", "3", Capacitor(C3)), ("C4", "3", "4", Capacitor(C4)),
            ("C5", "2", "5", Capacitor(C5)), ("K", "L2", "L1", MutualInductor(k))])
        ws = [2.13e8, 2.03e12]
        Z = @. 1/(im*ws*C4) + 1/(im*ws*C3) + im*ws*(L1 + L2 - 2k*sqrt(L1*L2))
        S = @. (Z - Z0)/(Z + Z0)
        for f in (nothing, CUDSSFactorization())
            dev = @test_logs hblinsolve(ws, c; keyedarrays = false, backend = CUDABackend(), factorization = f)
            @test maximum(abs, vec(Array(dev.S)) .- S) < 1e-7
        end
    end

    @testset "a device sweep's plan delays the blocks its order makes singular" begin
        # perfectly coupled inductors leave a node block singular in the
        # nested dissection order, in the identity matching, until the
        # blocks after it are eliminated: the sweep's plan delays it, and
        # the batch's structured factors solve every frequency, the noise
        # and the quantum efficiency with it, with no system factorized
        # again (the matching of the pair's inductance matrix moves their
        # rows instead)
        c, wp, src, ws = testk1sweepcircuit()
        nl = hbnlsolve(wp, (6, 3), src, c; keyedarrays = false, dc = true, odd = true, even = true)
        sweep(; kw...) = hblinsolve(ws, c; nonlinear = nl, Nmodulationharmonics = (2, 2), keyedarrays = false,
            returnSnoise = true, kw...)
        host = sweep(factorization = JosephsonCircuits.KLUFactorization())
        dev = sweep(backend = CUDABackend(),
            factorization = JosephsonCircuits.StructuredLU.structuredfactorization(matching = false))
        for f in (:S, :Snoise, :QE)
            @test maximum(abs.(Array(getfield(dev, f)) .- getfield(host, f))) < 1e-12*maximum(abs.(getfield(host, f)))
        end
        @test dev.solverinfo == JosephsonCircuits.RefinementInfo()
    end

    @testset "a device sweep delays every block its order makes singular" begin
        # three cells, each with a node joined only by perfectly coupled
        # inductors, singular in the order of the identity matching, at one
        # frequency: the first batch delays the three blocks, where the
        # first failed step of the system alone named one block a round.
        # The delayed factors solve the system: the current of each such
        # node's inductor, zero, comes out at the rounding, which the
        # backward error judges by row on that one-entry row, so the
        # frequency is accepted without being solved again and agrees
        # with KLU
        JC = JosephsonCircuits
        cels = Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:p2, 2, 0, Port(2; Z0 = 50.0)), (:l0, 1, 2, Inductor(1e-9)),
            (:c0, 2, 0, Capacitor(1e-13))]
        for i in 1:3
            push!(cels, (Symbol(:cg, i), Symbol(:c, i), 0, Capacitor(8.41e-13)),
                (Symbol(:la, i), 1, Symbol(:a, i), Inductor(1.8e-10)),
                (Symbol(:lb, i), Symbol(:a, i), Symbol(:b, i), Inductor(3.0e-9)),
                (Symbol(:k, i), Symbol(:a, i), Symbol(:c, i), Inductor(2.2e-10)),
                (Symbol(:m, i), Symbol(:la, i), Symbol(:lb, i), MutualInductor(1.0)))
        end
        cc = Circuit(cels)
        cws = [2pi*5e9]
        nomatch = JC.StructuredLU.structuredfactorization(matching = false)
        d = hblinsolve(cws, cc; debuglsys = true, keyedarrays = false)
        ds = JC.devicesolutions(d.lsys, Matrix{ComplexF64}(d.bnm), cws, CUDABackend(), (full = true, rows = nothing);
            factorization = JC.factorizationlayout(nomatch, Int(d.lsys.Nmodes); backend = CUDABackend()))
        JC.solvebatch!(ds, 1)
        @test length(ds.batch.structured.delayed) == 3
        JC.releasesweep!(ds)
        host = hblinsolve(cws, cc; keyedarrays = false, factorization = JC.KLUFactorization())
        dev = hblinsolve(cws, cc; keyedarrays = false, backend = CUDABackend(), factorization = nomatch)
        @test maximum(abs.(Array(dev.S) .- host.S)) < 1e-12*maximum(abs.(host.S))
        @test dev.solverinfo == JC.RefinementInfo()
    end

    @testset "a device sweep's matching is that of its first frequency's scaled values" begin
        # the plan's row blocks are matched on the device to the first
        # frequency's system as the factors take it, scaled, which keeps the
        # identity for a coupled pair the matching of the unscaled matrix
        # moved two row blocks of, and for a lossy network; the sweeps agree
        # with KLU
        JC = JosephsonCircuits
        SL = JC.StructuredLU
        pair = Circuit(Any[(:c1, 1, 0, Capacitor(3.186070826668263e-14)),
            (:c2, 2, 0, Capacitor(2.0290902894841777e-13)),
            (:l3, 1, 2, Inductor(2.1372631965947095e-9)),
            (:l4, 2, 0, Inductor(4.387073380306363e-10)),
            (:k5, :l3, :l4, MutualInductor(-0.5)), (:p6, 1, 0, Port(1; Z0 = 50.0))])
        lossy = Circuit(Any[(:p1, 2, 0, Port(1; Z0 = 35.09012941243595)),
            (:p2, 3, 0, Port(2; Z0 = 6.051314286455148)),
            (:l1, 0, 1, Inductor(1.0334498396728075e-10)), (:r2, 1, 2, Resistor(219.53528978177386)),
            (:r3, 2, 3, Resistor(2588.662921005946)), (:l4, 3, 4, Inductor(4.114959541684339e-11)),
            (:l5, 3, 5, Inductor(1.3758414060821484e-7)), (:r6, 1, 6, Resistor(296.49037242734954)),
            (:c7, 6, 2, Capacitor(2.6202955220788514e-13)), (:c8, 4, 5, Capacitor(1.0889805762479679e-10)),
            (:c9, 4, 5, Capacitor(2.0088501649005885e-13)), (:l10, 1, 5, Inductor(2.3047672019380532e-7)),
            (:k11, :l5, :l10, MutualInductor(-0.7008777383599958)),
            (:k12, :l4, :l1, MutualInductor(-0.6487925333414079))])
        for (c, ws) in ((pair, [2.3184810021591496e10, 1.2768763116138579e11]),
                (lossy, [6.978572037323344e9, 2.350585984009833e10]))
            d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
            lsys, b = d.lsys, Matrix{ComplexF64}(d.bnm)
            ds = JC.devicesolutions(lsys, b, ws, CUDABackend(), (full = true, rows = nothing))
            JC.solvebatch!(ds, 1)
            st = ds.batch.structured
            p = st.pattern
            A1 = JC.SparseArrays.SparseMatrixCSC(size(p)..., JC.SparseArrays.getcolptr(p),
                JC.SparseArrays.rowvals(p),
                Array(view(ds.batch.nzval, :, 1)))
            @test st.roworder == SL.matchblocks(A1, st.original, st.input, st.layout;
                st.coupled)
            JC.releasesweep!(ds)
            host = hblinsolve(ws, c; keyedarrays = false, factorization = JC.KLUFactorization())
            dev = hblinsolve(ws, c; keyedarrays = false, backend = CUDABackend())
            @test maximum(abs.(Array(dev.S) .- host.S)) < 1e-12*maximum(abs.(host.S))
        end
    end

    @testset "the device sweep's structured factors" begin
        JC = JosephsonCircuits
        # two tones at (3, 3) modulation harmonics, node blocks of 49 modes,
        # wider than a warp: the default structured factors agree with the
        # host's and with cuDSS's batch
        c = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
        for i in 1:6
            push!(c, ("Lj$(i)", "$(i)", "$(i+1)", JosephsonJunction(100e-12)),
                ("C$(i)", "$(i)", "0", Capacitor(40e-15)))
        end
        push!(c, ("C7", "7", "0", Capacitor(40e-15)), ("R2", "7", "0", Resistor(50.0)))
        chain = Circuit(c)
        nl = hbnlsolve((2*pi*7e9, 2*pi*7.3e9), (4, 4),
            [(mode = (1, 0), port = 1, current = 1.5e-6),
            (mode = (0, 1), port = 1, current = 1.5e-6)], chain;
            keyedarrays = false)
        ws = 2pi*[4.1e9, 5.3e9]
        sweep(; kw...) = hblinsolve(ws, chain; nonlinear = nl,
            Nmodulationharmonics = (3, 3), threewavemixing = true,
            fourwavemixing = true, keyedarrays = false, kw...)
        host = sweep(factorization = JosephsonCircuits.KLUFactorization())
        dev = sweep(backend = CUDABackend())
        @test size(host.S, 1) == 49
        @test agree(dev.S, host.S; rtol = 1e-10) && agree(dev.QE, host.QE; rtol = 1e-10)
        @test agree(dev.S, sweep(backend = CUDABackend(),
            factorization = CUDSSFactorization()).S; rtol = 1e-10)
        @test dev.solverinfo == JC.RefinementInfo()
        # a SNAIL on its flux line, one tone with direct current: with the
        # plan frozen in the matching of the first frequency's matrix
        # unscaled, which moves its row blocks, and without the batch's step
        # of refinement, its structured solves in the batch miss the
        # acceptance at every frequency, and each is factorized again with a
        # matching of its own values and refined, which meets it; the
        # scattering parameters and the noise are the host's
        snail = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cc, 1, 2, Capacitor(0.048e-12)), (:lr, 2, 3, Inductor(0.533e-9)),
            (:cr, 2, 0, Capacitor(0.5e-12)),
            (:jj1, 3, 0, JosephsonJunction(60e-12/0.29)), (:cj1, 3, 0, Capacitor(2.9e-15)),
            (:ll, 3, 4, Inductor(34e-12)),
            (:jj2, 4, 5, JosephsonJunction(60e-12)), (:cj2, 4, 5, Capacitor(10e-15)),
            (:jj3, 5, 6, JosephsonJunction(60e-12)), (:cj3, 5, 6, Capacitor(10e-15)),
            (:jj4, 6, 0, JosephsonJunction(60e-12)), (:cj4, 6, 0, Capacitor(10e-15)),
            (:rl, 2, 0, Resistor(1e5)),
            (:ldc, 7, 0, Inductor(0.74e-12)), (:k1, :ll, :ldc, MutualInductor(0.999)),
            (:p2, 7, 0, Port(2; Z0 = 1000.0))])
        wp = 2*pi*16.038e9
        ns = hbnlsolve((wp,), (8,), [(mode = (0,), port = 2, current = 159e-6),
            (mode = (1,), port = 2, current = 4.7e-6)], snail; dc = true,
            odd = true, even = true, keyedarrays = false)
        wss = wp .* [0.45, 0.55]
        ssweep(; kw...) = hblinsolve(wss, snail; nonlinear = ns,
            Nmodulationharmonics = (4,), threewavemixing = true,
            keyedarrays = false, kw...)
        shost = ssweep(factorization = JosephsonCircuits.KLUFactorization())
        sdev = ssweep(backend = CUDABackend())
        @test agree(sdev.S, shost.S; rtol = 1e-10) && agree(sdev.CM, shost.CM; rtol = 1e-10)
        d = ssweep(debuglsys = true)
        b = Matrix{ComplexF64}(d.bnm)
        spec = (full = true, rows = Int[])
        ds = JC.devicesolutions(d.lsys, b, wss, CUDABackend(), spec, spec)
        st = ds.batch.structured
        f = st.factorization
        frozen = JC.StructuredLU.matchblocks(d.lsys.Asparse, st.original, st.input, st.layout)
        @test frozen != eachindex(frozen)
        plan = JC.StructuredLU.symbolic(st.original, st.input, st.layout, f.m, f;
            roworder = frozen, st.delayed)
        S, replanned = JC.replansweep!(ds, ds.factorization[], plan)
        @test replanned
        copyto!(st.roworder, frozen)
        st.matched = true
        ds.factorization[] = JC.StructuredSweep(ntuple(i -> getfield(S, i),
            fieldcount(typeof(S)) - 1)..., 0)
        JC.solvebatch!(ds, 1)
        @test ds.record[] == JC.RefinementInfo(checked = 2, recovered = 2, unresolved = 0)
        @test ds.matched[].factorization isa JC.StructuredSweep
        A = copy(d.lsys.Asparse)
        X = similar(b)
        for i in eachindex(wss)
            JC.assemblesystemmatrix!(A, d.lsys, wss[i] .+ d.wpumpmodes)
            JC.forwardsolution!(X, ds, i)
            @test X ≈ A \ b rtol = 1e-9
        end
        JC.releasesweep!(ds)
    end

    @testset "cuDSS factors of a complex host matrix" begin
        # the complex stage matrix of a host transient: cuDSS factorizes
        # it from the host, and solves the columns of host
        # matrices, which cross to the device through a host vector
        A = JosephsonCircuits.SparseArrays.sparse(ComplexF64[4 1im 0; 1 4 1; 0 -1im 4])
        F = JosephsonCircuits.factorize(CUDSSFactorization(), A)
        B = ComplexF64[1 2im; 3 4; 5im 6]
        X = zeros(ComplexF64, 3, 2)
        JosephsonCircuits.matrixsolve!(view(X, :, 1:2), F, view(B, :, 1:2))
        @test X ≈ Matrix(A) \ B
    end

    @testset "the index type of a device matrix cuDSS factorizes" begin
        # Int32 indices while the row pointer fits, Int64 beyond, which
        # cuDSS factorizes as it does Int32 ones
        ext = Base.get_extension(JosephsonCircuits, :JosephsonCircuitsCUDSSExt)
        @test ext.csrindextype(10, 100) === Int32
        @test ext.csrindextype(10, typemax(Int32) - 1) === Int32
        @test ext.csrindextype(10, typemax(Int32)) === Int64
        A = JosephsonCircuits.SparseArrays.sparse([4.0 1 0; 1 4 1; 0 1 4])
        C = CUDA.CUSPARSE.CuSparseMatrixCSR(A)
        A64 = CUDA.CUSPARSE.CuSparseMatrixCSR{Float64,Int64}(CuVector{Int64}(C.rowPtr),
            CuVector{Int64}(C.colVal), copy(C.nzVal), size(C))
        F = ext._cudss_factorize(A64)
        b = [1.0, 2.0, 3.0]; x = zeros(3)
        JosephsonCircuits.myldiv!(x, F, b)
        @test x ≈ Matrix(A) \ b
    end

    @testset "noise channels of stated, callable and pumped blocks on the device" begin
        # The channels of a block which states its noise, of a callable block
        # and of a pumped block formed and contracted on the device from the
        # data the host evaluates, against the host, and without a warning.
        Z0 = 50.0
        nowarn(f) = @test_logs min_level = Base.CoreLogging.Warn f()
        kw = (; keyedarrays = false, returnSnoise = true, returnCnoise = true,
            returnQE = true, returnCM = true)
        names = (:S, :Snoise, :Cnoise, :QE, :CM)
        # an amplifier stating its added noise behind an attenuator, a callable
        # attenuator, and beside an active lumped channel
        G, nadd, eta = 400.0, 7.0, 0.5
        hemt = ScatteringParameters([0.0 0.0; sqrt(G) 0.0]; zref = Z0,
            noise = NoiseCovariance([0.5 0.0; 0.0 G*nadd]), dcmodel = OpenDC())
        att = ScatteringParameters(w -> [0.0 sqrt(eta); sqrt(eta) 0.0];
            nports = 2, zref = Z0)
        ws = 2pi .* [4.0e9, 5.0e9, 6.0e9]
        for R in (nothing, -200.0)
            c = Circuit(vcat([(:p1, 1, 0, Port(1; Z0 = Z0)), (:att, 1, 2, att)],
                isnothing(R) ? [] : [(:rf, 2, 0, Resistor(
                    JosephsonCircuits.FrequencyDependent(w -> R)))],
                [(:hemt, 2, 3, hemt), (:p2, 3, 0, Port(2; Z0 = Z0))]))
            h = hblinsolve(ws, c; kw...)
            d = nowarn(() -> hblinsolve(ws, c; backend = CUDABackend(), kw...))
            for n in names
                @test agree(getfield(h, n), getfield(d, n); rtol = 1e-10)
            end
        end
        # a covariance admitted a little below the commutation relations,
        # and a port at 1e16 quanta beside one in the vacuum: the device
        # factors the matrix the contract admitted, each port at its scale
        for V in ([0.5 9e-9; 9e-9 0.5], [1e16 0.0; 0.0 0.5])
            c = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
                (:x, 1, 2, ScatteringParameters(zeros(2, 2); zref = Z0,
                    noise = NoiseCovariance(V))),
                (:p2, 2, 0, Port(2; Z0 = Z0))])
            h = hblinsolve(ws, c; kw...)
            d = nowarn(() -> hblinsolve(ws, c; backend = CUDABackend(), kw...))
            @test isapprox(real(h.Cnoise[2, 2, 1]), 0.5; atol = 2e-8)
            @test isapprox(real(d.Cnoise[2, 2, 1]), 0.5; atol = 2e-8)
            @test isapprox(d.CM[2, 1], 1.0; atol = 1e-7)
            @test agree(h.Cnoise, d.Cnoise; rtol = 1e-10)
        end
        # a pumped pad stating the vacuum noise of its loss feeding a JPA
        g = 10^(-3/20); Sp = ComplexF64[0 g; g 0]
        fp, ip = 4.75e9, 0.00565e-6
        pad = LinearizedScattering([Sp], 2pi*fp; harmonics = [0], nports = 2,
            zref = Z0, noise = NoiseCovariance([Matrix{ComplexF64}((1 - g^2)/2*I, 2, 2)]))
        jpa = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)), (:pad, 1, 2, pad),
            (:cc, 2, 3, Capacitor(100.0e-15)), (:jj, 3, 0, JosephsonJunction(1000.0e-12)),
            (:cj, 3, 0, Capacitor(1000.0e-15))])
        pws = 2pi .* [4.6e9, 4.9e9]
        psrc = [(mode = (1,), port = 1, current = ip/g)]
        h = hbsolve(pws, (2pi*fp,), psrc, (8,), (16,), jpa; kw...).linearized
        d = nowarn(() -> hbsolve(pws, (2pi*fp,), psrc, (8,), (16,), jpa;
            backend = CUDABackend(), kw...)).linearized
        for n in names
            @test agree(getfield(h, n), getfield(d, n); rtol = 1e-8)
        end
    end

    @testset "the linearized sweep through cuDSS with a scattering block" begin
        # The batched cuDSS path on a linearized system carrying a
        # scattering block's auxiliary port current rows: both directions,
        # more frequencies than one batch holds so the last batch is short,
        # the outputs against the host, the solutions against the equations
        # assembled at each frequency, and the factorization's options read
        # back off the solver each direction was made with.
        JC = JosephsonCircuits
        Z0 = 50.0
        blockcircuit = Circuit([
            (:p1, 1, 0, Port(1; Z0 = Z0)),
            (:b, 1, 2, ScatteringParameters(ComplexF64[0 1; 1 0]; zref = Z0,
                noise = Lossless())),
            (:cc, 2, 3, Capacitor(100e-15)),
            (:jj, 3, 0, JosephsonJunction(1000e-12)),
            (:cj, 3, 0, Capacitor(1000e-15))])
        wp = (2*pi*5e9,)
        src = [(mode = (1,), port = 1, current = 0.8e-6)]
        ws = 2*pi*collect(range(4.0e9, 6.0e9,
            length = JC.UNIFORMBATCHLIMIT + 2))
        kw = (; returnSnoise = true, keyedarrays = false)
        rh = hbsolve(ws, wp, src, (8,), (8,), blockcircuit; kw...)
        rd = hbsolve(ws, wp, src, (8,), (8,), blockcircuit;
            backend = CUDABackend(), factorization = CUDSSFactorization(),
            kw...)
        @test rd.nonlinear.solverinfo.converged
        for name in (:S, :Snoise, :QE, :CM)
            @test agree(getfield(rh.linearized, name),
                getfield(rd.linearized, name); rtol = 1e-8)
        end
        # the through block is lossless and emits nothing, so its noise
        # outputs are empty; an attenuator at the default passive model
        # emits, and its noise scattering parameters and added noise
        # covariance are compared on something
        @test isempty(rh.linearized.Snoise)
        # the port warm, so that its noise enters the quantum efficiency,
        # the occupations and the output covariance, which the device
        # sweep forms from the covariance its reduction hands back
        lossycircuit = Circuit([
            (:p1, 1, 0, Port(1; Z0 = Z0,
                termination = MatchedTermination(temperature = 0.05))),
            (:b, 1, 2, ScatteringParameters(ComplexF64[0 0.5; 0.5 0];
                zref = Z0)),
            (:cc, 2, 3, Capacitor(100e-15)),
            (:jj, 3, 0, JosephsonJunction(1000e-12)),
            (:cj, 3, 0, Capacitor(1000e-15))])
        kwn = (; returnSnoise = true, returnCnoise = true, returnVout = true,
            keyedarrays = false)
        lh = hbsolve(ws, wp, src, (8,), (8,), lossycircuit; kwn...)
        ld = hbsolve(ws, wp, src, (8,), (8,), lossycircuit;
            backend = CUDABackend(), factorization = CUDSSFactorization(),
            kwn...)
        @test ld.nonlinear.solverinfo.converged
        @test !isempty(lh.linearized.Snoise) && norm(lh.linearized.Snoise) > 0
        @test norm(lh.linearized.Cnoise) > 0
        for name in (:S, :Snoise, :Cnoise, :Vout, :QE, :CM, :nbar)
            @test agree(getfield(lh.linearized, name),
                getfield(ld.linearized, name); rtol = 1e-8)
        end
        # the output covariance without the added one returned
        lv = hbsolve(ws, wp, src, (8,), (8,), lossycircuit;
            backend = CUDABackend(), factorization = CUDSSFactorization(),
            keyedarrays = false, returnVout = true)
        @test agree(lh.linearized.Vout, lv.linearized.Vout; rtol = 1e-8)

        # the sweep itself, batch by batch
        nl = hbnlsolve(wp, (8,), src, blockcircuit; keyedarrays = false)
        psc = JC.compile(blockcircuit)
        sf = JC.removeconjfreqs(JC.truncfreqs(JC.calcfreqsrdft((8,));
            dc = true, odd = true, even = false, maxintermodorder = Inf))
        d = JC.hblinsolve(ws, psc, Dict{Any,Any}(), sf; nonlinear = nl,
            debuglsys = true)
        lsys = d.lsys
        b = Matrix{ComplexF64}(d.bnm)
        spec = (full = true, rows = Int[])
        ds = JC.devicesolutions(lsys, b, ws, CUDABackend(), spec, spec;
            factorization = CUDSSFactorization(pivot_epsilon = 1e-6,
                ir_n_steps = 3))
        @test ds.nb < length(ws)
        A = copy(lsys.Asparse)
        X = similar(b)
        for lo in 1:ds.nb:length(ws)
            JC.solvebatch!(ds, lo)
            for i in lo:min(lo + ds.nb - 1, length(ws))
                JC.assemblesystemmatrix!(A, lsys, ws[i] .+ d.wpumpmodes)
                At = JC.SparseArrays.sparse(transpose(A))
                # the residual of each direction against the assembled
                # equations, and the solution against the host's
                JC.forwardsolution!(X, ds, i)
                @test norm(A*X - b) <=
                    1e-10*(opnorm(A, 1)*norm(X) + norm(b))
                @test X ≈ A \ b rtol = 1e-8
                JC.adjointsolution!(X, ds, i)
                @test norm(At*X - b) <=
                    1e-10*(opnorm(At, 1)*norm(X) + norm(b))
                @test X ≈ At \ b rtol = 1e-8
            end
        end
        # the through block's rows replace pivots, so the solves of both
        # directions, the forward one a transposed solve of the one
        # factorization, refine
        S = ds.factorization[]
        @test CUDSS.cudss_get(S.solver, "pivot_epsilon") == 1e-6
        @test JC._cudss_sweeppivots(S) > 0
        @test CUDSS.cudss_get(S.solver, "ir_n_steps") == 3

        # the batch is held to the memory budget at cuDSS's estimate of the
        # batch, from its analysis, which holds at least the factors cuDSS
        # reports for each system of the pattern
        probe = CudssSolver(CUDA.CUSPARSE.CuSparseMatrixCSR(A), "G", 'F')
        cudss("analysis", probe, CUDA.zeros(ComplexF64, size(A, 1)),
            CUDA.zeros(ComplexF64, size(A, 1)))
        @test JC._cudss_sweepbytes(ds.factorization[]) >=
            ds.nb*CUDSS.cudss_get(probe, "lu_nnz")*sizeof(ComplexF64)
        # a budget which holds the arrays of four systems but not the
        # estimate beside them: the batch is made smaller, analyzed at its
        # first batch, and solves
        fixed, persystem = JC.sweepbytes(lsys, size(b, 2), spec, spec,
            min(JC.UNIFORMBATCHLIMIT, length(ws)))
        small = JC.devicesolutions(lsys, b, ws, CUDABackend(), spec, spec;
            factorization = CUDSSFactorization(),
            budget = fixed + 4*persystem)
        @test small.nb < 4 && isnothing(small.factorization[])
        for lo in 1:small.nb:length(ws)
            JC.solvebatch!(small, lo)
            JC.assemblesystemmatrix!(A, lsys, ws[lo] .+ d.wpumpmodes)
            JC.forwardsolution!(X, small, lo)
            @test X ≈ A \ b rtol = 1e-8
        end
        JC.releasesweep!(small)
        # a budget below one system solves one at a time
        single = JC.devicesolutions(lsys, b, ws, CUDABackend(), spec, spec;
            factorization = CUDSSFactorization(), budget = 1)
        @test single.nb == 1
        JC.solvebatch!(single, 2)
        JC.assemblesystemmatrix!(A, lsys, ws[2] .+ d.wpumpmodes)
        JC.forwardsolution!(X, single, 2)
        @test X ≈ A \ b rtol = 1e-8
    end

    @testset "frequency dependent values on the device" begin
        # a capacitance, a resistance and an inductance which depend on the
        # frequency, in a pumped circuit whose modes reach negative
        # frequencies: the device sweep stamps their entries from the table
        # of their functions' values the host evaluates per batch, and
        # forms the noise of the resistance from its value at each mode, as
        # the host sweep does
        fdc = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cc, 1, 2, Capacitor(FrequencyDependent(f -> 100e-15*(1 + 1e-12*f)))),
            (:jj, 2, 0, JosephsonJunction(1000e-12)),
            (:cj, 2, 0, Capacitor(1000e-15)),
            (:r, 2, 0, Resistor(FrequencyDependent(f -> 2.0e4*(1 + 1e-11*f)))),
            (:l, 2, 3, Inductor(FrequencyDependent(f -> 2.0e-9*(1 + 1e-12*f)))),
            (:c3, 3, 0, Capacitor(200e-15))])
        wpf = (2*pi*4.75001e9,)
        srcf = [(mode = (1,), port = 1, current = 0.00565e-6)]
        wsf = 2*pi*collect(4.5:0.1:5.0)*1e9
        kw = (; returnSnoise = true, returnCnoise = true, keyedarrays = false)
        ha = hbsolve(wsf, wpf, srcf, (4,), (8,), fdc; kw...)
        hb = hbsolve(wsf, wpf, srcf, (4,), (8,), fdc;
            backend = CUDABackend(), kw...)
        for name in (:S, :Snoise, :QE, :CM, :Cnoise)
            @test agree(getfield(ha.linearized, name),
                getfield(hb.linearized, name); rtol = 1e-10)
        end
        # the host outputs of a device batch read the values staged for its
        # assembly: the device sweep evaluates the functions as often as
        # the host sweep, whose threads count with an atomic
        calls = Threads.Atomic{Int}(0)
        counting = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(100e-15)),
            (:jj, 2, 0, JosephsonJunction(1000e-12)), (:cj, 2, 0, Capacitor(1000e-15)),
            (:r, 2, 0, Resistor(FrequencyDependent(f -> (Threads.atomic_add!(calls, 1); 2.0e4))))])
        nlc = hbnlsolve(wpf, (4,), srcf, counting, Dict(); keyedarrays = false)
        counts = map((JosephsonCircuits.CPU(), CUDABackend())) do backend
            calls[] = 0
            hblinsolve(wsf, counting, Dict(); nonlinear = nlc, backend, keyedarrays = false)
            calls[]
        end
        @test counts[2] == counts[1]
        # a resistance open at one frequency of the sweep, whose channel
        # carries nothing there, on the device as on the host
        wso = 2*pi*[5e9, 4e9]
        openat4 = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:r, 1, 0, Resistor(FrequencyDependent(w -> w < 2*pi*4.5e9 ? Inf : 50.0)))])
        oa = hblinsolve(wso, openat4; kw...)
        ob = hblinsolve(wso, openat4; backend = CUDABackend(), kw...)
        @test Array(ob.Snoise)[:, :, 2] == zeros(1, 1)
        for name in (:S, :Snoise, :QE, :CM, :Cnoise)
            @test agree(getfield(oa, name), getfield(ob, name); rtol = 1e-10)
        end
    end

    @testset "a negative resistance in the device noise" begin
        # the channel of a negative resistance emits the conjugate of a
        # mode, so the device's reduction counts it with the opposite sign
        # of its mode frequency, as the host's does: the commutation
        # relation of each port mode is the sign of its frequency, with the
        # resistance a number and a function of the frequency
        neg(rn) = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(100e-15)),
            (:jj, 2, 0, JosephsonJunction(1000e-12)), (:cj, 2, 0, Capacitor(1000e-15)),
            (:r, 2, 0, Resistor(5.0e4)), (:rn, 2, 0, rn)])
        wpn = (2*pi*4.75001e9,)
        srcn = [(mode = (1,), port = 1, current = 0.00565e-6)]
        wsn = 2*pi*collect(4.5:0.1:5.0)*1e9
        kw = (; returnSnoise = true, keyedarrays = false)
        # the pump solves in exact double precision factors on both
        # backends, so that the sweeps compare at one point beyond the
        # pump's tolerance
        exact = NewtonKrylov(preconditioner = JosephsonCircuits.FullJacobian(
            StructuredFactorization(precision = Float64)))
        exactdevice = NewtonKrylov(preconditioner =
            FullJacobian(CUDSSFactorization(precision = Float64)))
        for rn in (Resistor(-1.0e5), Resistor(FrequencyDependent(f -> -1.0e5)))
            ha = hbsolve(wsn, wpn, srcn, (4,), (8,), neg(rn); method = exact, kw...)
            hb = hbsolve(wsn, wpn, srcn, (4,), (8,), neg(rn);
                backend = CUDABackend(), method = exactdevice, kw...)
            for name in (:S, :Snoise, :QE, :CM)
                @test agree(getfield(ha.linearized, name),
                    getfield(hb.linearized, name); rtol = 1e-10)
            end
            wmodes = [w + m[1]*wpn[1] for m in hb.linearized.modes, w in wsn]
            @test isapprox(hb.linearized.CM, sign.(wmodes); atol = 1e-9)
        end
    end

    @testset "tabulated blocks beyond their band" begin
        # a lossy block tabulated over 4-6 GHz in front of a pumped JPA:
        # the sidebands leave the band, where the block is zero, holds its
        # end values or continues linearly, its stamps and its noise
        # channels, on the device as on the host
        fs = 2*pi*collect(range(4e9, 6e9; length = 21))
        Stab = cat([ComplexF64[0.1 0.6-0.001k; 0.6-0.001k 0.1]
            for k in eachindex(fs)]...; dims = 3)
        cz(x) = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)), (:x, 1, 2, x),
            (:C1, 2, 3, Capacitor(100e-15)), (:Lj1, 3, 0, JosephsonJunction(1000e-12)),
            (:C2, 3, 0, Capacitor(1000e-15))])
        wsz = 2*pi*(4.5:0.1:5.0)*1e9
        wpz = (2*pi*4.75001e9,)
        srcz = [(mode = (1,), port = 1, current = 0.00565e-6/0.6)]
        run(x; kw...) = hbsolve(wsz, wpz, srcz, (8,), (8,), cz(x);
            keyedarrays = false, kw...).linearized
        # the device's pump solve with exact double precision factors, as
        # the host's, so that the two agree beyond the pump's tolerance
        exact = NewtonKrylov(preconditioner =
            FullJacobian(CUDSSFactorization(precision = Float64)))
        for extrapolation in (:zero, :constant, :linear)
            tab = ScatteringParameters((fs, Stab); zref = 50.0,
                extrapolation = extrapolation)
            za = run(tab)
            zb = run(tab; backend = CUDABackend(), method = exact)
            for name in (:S, :QE, :CM)
                @test agree(getfield(za, name), getfield(zb, name); rtol = 1e-10)
            end
        end
        # a table whose data must not be extrapolated is refused where a
        # sweep reads it beyond its band: a lossless one, which its
        # construction holds to its declaration everywhere, reaches the
        # device's own check of the range, and is solved within its band
        lossless = ScatteringParameters((fs, repeat(ComplexF64[0 1; 1 0], 1, 1,
            length(fs))); zref = 50.0, noise = Lossless())
        through = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)), (:x, 1, 2, lossless),
            (:P2, 2, 0, Port(2; Z0 = 50.0))])
        @test_throws ArgumentError hblinsolve(2*pi*[3.0e9, 5.0e9], through;
            backend = CUDABackend())
        @test agree(hblinsolve(2*pi*[4.5e9, 5.0e9], through; keyedarrays = false).S,
            hblinsolve(2*pi*[4.5e9, 5.0e9], through; keyedarrays = false,
                backend = CUDABackend()).S; rtol = 1e-12)
        # a frequency beyond an end knot by roundoff is on the knot on the
        # device as on the host: the reflection there is the knot's
        fe = 2*pi*5e9
        edge = ScatteringParameters(([fe, nextfloat(fe, 4)],
            reshape(ComplexF64[0.25, 0.75], 1, 1, :)); zref = 50.0,
            interpolation = :linear, extrapolation = :linear)
        onedge = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)), (:x, 1, edge)])
        wse = [prevfloat(fe), nextfloat(fe, 5)]
        for backend in (JosephsonCircuits.CPU(), CUDABackend())
            @test isapprox(Array(hblinsolve(wse, onedge; backend,
                keyedarrays = false).S)[1, 1, :], [0.25, 0.75]; rtol = 1e-12)
        end
        # a block whose ports have unequal reference impedances, whose
        # coefficients take the impedance of the port each column is of
        unequal = ScatteringParameters(ComplexF64[0.1 0.5im; 0.6 0.3];
            zref = [25.0, 100.0])
        # the host's pump solve with exact steps as well: the default's
        # steps are solved to their forcing, within the pump's tolerance
        ua = run(unequal; method = Newton())
        ub = run(unequal; backend = CUDABackend(), method = exact)
        for name in (:S, :QE, :CM)
            @test agree(getfield(ua, name), getfield(ub, name); rtol = 1e-10)
        end
    end

    # the period map recorded and carried on the device: the poles, their
    # profiles and their rate errors against the host's
    @testset "a device solve without CUDSS.jl" begin
        # in a process whose environment has CUDA.jl and not CUDSS.jl
        # (nocudss/runtests.jl): the default pump preconditioner needs
        # CUDA.jl alone, and what needs cuDSS is refused before it is built
        script = joinpath(@__DIR__, "nocudss", "runtests.jl")
        @test success(pipeline(`$(Base.julia_cmd()) --startup-file=no $script`;
            stdout, stderr))
    end

    @testset "the Lobatto IIIA rule on the device" begin
        # the JPA over a batch of drives, its complex stage factor on the
        # batched LU and on cuDSS: the trajectory, the tangent and the
        # adjoint against the host's
        JC = JosephsonCircuits
        dev = CUDABackend()
        ramp(t) = t <= 0 ? 0.0 : t >= 1e-9 ? 1.0 : sinpi(t/2e-9)^2
        jpa = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(100e-15)),
            (:jj, 2, 0, JosephsonJunction(1000e-12)), (:cj, 2, 0, Capacitor(1000e-15))])
        jbase = transientproblem(jpa)
        probs = [transientproblem(jbase; sources = [TransientSource(1, let a = 1 - 0.05(j - 1)
            t -> a*ramp(t)*(5e-9*cospi(9.5e9*t) + 1e-10*cospi(9.6e9*t)); end)]) for j in 1:3]
        h = 1/(4.75e9*20)
        host = transientsolve(probs, (0.0, 200h); dt = h, record = :phases)
        cur = [1e-9*cospi(2*4.6e9*t) for _ in 1:1, t in host.times]
        w = [cospi(2*4.8e9*t) for _ in 1:1, t in host.times]
        th, ah = transienttangent(host, cur), transientadjoint(host, w)
        for fact in (BatchedLUFactorization(), CUDSSFactorization())
            d = transientsolve(probs, (0.0, 200h); dt = h, backend = dev, factorization = fact,
                record = :phases)
            @test agree(d.outgoing, host.outgoing; rtol = 1e-11)
            @test agree(transienttangent(d, cur; factorization = fact).outgoing, th.outgoing; rtol = 1e-9)
            @test agree(transientadjoint(d, w; factorization = fact).currents, ah.currents; rtol = 1e-9)
            # the batched LU's Newton iteration is decided on the device,
            # with the host's corrections
            @test [s.newtoncorrections for s in d.conditionstats] == [s.newtoncorrections for s in host.conditionstats]
        end
        rsys = JC.transientsystem(jbase, h, LobattoIIIA(), dev, BatchedLUFactorization())
        @test !isnothing(JC.batchstepper(rsys, probs, 1e-9, 1e-10, 15, JC.batchfactor(rsys, 3)).decided)
        # a rational block beside a junction, and a line, against the host
        drive = [TransientSource(1, t -> 1e-6*sinpi(2e9*t)), TransientSource(2, t -> 0.0)]
        a = 2*50.0/2e-9
        u = [1.0, -1.0]
        ind = RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
        blocked = transientproblem(Circuit([(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(0.3e-12)), (:b, 1, 2, ind),
            (:c2, 2, 0, Capacitor(0.5e-12)), (:j, 2, 0, JosephsonJunction(1e-9)), (:p2, 2, 0, Port(2))]); sources = drive)
        cabled = transientproblem(Circuit([(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(10e-12)),
            (:line, 1, 2, TransmissionLine(60.0, 0.09)), (:c2, 2, 0, Capacitor(20e-12)), (:jj, 2, 0, JosephsonJunction(1e-10)),
            (:p2, 2, 0, Port(2))]); sources = drive)
        for p in (blocked, cabled)
            kw = (; dt = 2e-12, rtol = 1e-12, atol = 1e-14)
            @test agree(transientsolve(p, (0.0, 0.5e-9); backend = dev, kw...).outgoing,
                transientsolve(p, (0.0, 0.5e-9); kw...).outgoing; rtol = 1e-11)
        end
        # a condition whose static pivot fails (see the batched LU's move
        # to cuDSS above) moves, its trajectory cuDSS's
        L0 = 1e-9
        pivot = Circuit([("J1", "a", "0", NonlinearInductor(L0, PolynomialCPR([1.0, 0.0, -1.0]))),
            ("La", "a", "b", Inductor(L0/2)), ("Lb", "b", "c", Inductor(1e-9)), ("C1", "c", "0", Capacitor(1e-12)),
            ("P1", "c", "0", Port(1))])
        pbase = transientproblem(pivot; sources = [TransientSource(1, t -> 0.0)])
        make(amp) = transientproblem(pbase; sources = [TransientSource(1, let amp = amp; t -> amp*sinpi(2*5e9*t); end)])
        problems = [make(1e-7), make(2e-7)]
        states = [transientstate(problems[1]; flux = fill(JC.phi0, 3)), transientstate(problems[2])]
        solve(js, f) = transientsolve(problems[js], (0.0, 50e-12); dt = 1e-12, initialstate = states[js],
            backend = dev, factorization = f, record = :phases)
        moved = solve(1:2, nothing)
        @test moved[1].stats.recoveries == 1 && moved[2].stats.recoveries == 0
        @test agree(moved[1].outgoing, solve(1:1, CUDSSFactorization())[1].outgoing; rtol = 1e-9)
        @test Array(moved[2].outgoing) == Array(solve(2:2, BatchedLUFactorization())[1].outgoing)
        # the period map, on the device as on the host
        junction = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0))])
        pump = hbnlsolve((0.8,), (12,), [(mode = (1,), port = 1, current = 0.04*JC.phi0)], junction;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        mapped(backend) = hbstability(junction; nonlinear = pump, Nmodulationharmonics = (2,),
            method = Monodromy(; nev = :all, backend, steps = 32))
        @test agree(mapped(JC.CPU()).poles, mapped(dev).poles; rtol = 1e-12)
    end

    @testset "the period map on the device" begin
        junction = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:j, 1, 0, JosephsonJunction(1.0)),
            (:c, 1, 0, Capacitor(1.0))])
        pump = hbnlsolve((0.8,), (12,), [(mode = (1,), port = 1, current = 0.04*JosephsonCircuits.phi0)], junction;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        mapped(backend) = hbstability(junction; nonlinear = pump, Nmodulationharmonics = (2,),
            method = Monodromy(; nev = :all, backend))
        host, device = mapped(JosephsonCircuits.CPU()), mapped(CUDABackend())
        # a mode's profile is its vector's, whose phase each eigensolver
        # sets its own way: compared up to it, mode by mode
        alike(a, b; rtol) = all(axes(a, 3)) do j
            x, y = vec(a[:, :, j]), vec(b[:, :, j])
            phase = dot(y, x)
            agree(x, y .* (phase/abs(phase)); rtol)
        end
        @test length(device.poles) == length(host.poles) == 2
        @test agree(host.poles, device.poles; rtol = 1e-12)
        # the vectors of the device's own eigensolve, no host's
        @test host.searches[1].eigenvectors == :schur && device.searches[1].eigenvectors in (:inverse, :transpose)
        @test alike(host.nodevoltage, device.nodevoltage; rtol = 1e-10)
        @test agree(host.rateerrors, device.rateerrors; rtol = 1e-3)
        # the JPA's two modes, real multipliers whose content is the same at
        # the pump frequency and at its mirror: each placed alike
        jpa = Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(100e-15)),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:cj, 2, 0, Capacitor(1e-12))])
        jpump = hbnlsolve((2pi*4.75001e9,), (16,), [(mode = (1,), port = 1, current = 0.00565e-6)], jpa)
        jmapped(backend) = hbstability(jpa; nonlinear = jpump, Nmodulationharmonics = (2,),
            method = Monodromy(; nev = :all, backend))
        jhost, jdevice = jmapped(JosephsonCircuits.CPU()), jmapped(CUDABackend())
        @test all(s -> imag(s) >= 0, jhost.poles)
        @test agree(jhost.poles, jdevice.poles; rtol = 1e-12)
        @test alike(jhost.nodevoltage, jdevice.nodevoltage; rtol = 1e-10)
        # a junction behind a transmission line, whose history the map
        # carries as each line port's run of coordinates
        behind = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:line, 1, 2, TransmissionLine(10.0, 1.0; vp = 1.0)),
            (:j, 2, 0, JosephsonJunction(1.0)), (:c, 2, 0, Capacitor(1.0))])
        bpump = hbnlsolve((0.8,), (12,), [(mode = (1,), port = 1, current = 0.04*JosephsonCircuits.phi0)], behind;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        bmapped(backend) = hbstability(behind; nonlinear = bpump, Nmodulationharmonics = (4,),
            method = Monodromy(; nev = 2, steps = 64, backend))
        bhost, bdevice = bmapped(JosephsonCircuits.CPU()), bmapped(CUDABackend())
        @test length(bdevice.poles) == length(bhost.poles) == 2
        @test agree(bhost.poles, bdevice.poles; rtol = 1e-10)
        @test bdevice.searches[1].eigenvectors in (:inverse, :transpose)
        # a line whose port nodes have no capacitance: their rates map to
        # zero, multipliers within the eigensolve's error of zero, which the
        # device's certificate, on the dense balanced map, holds as the
        # host's does on its Hessenberg form
        cells = Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:p2, 5, 0, Port(2; Z0 = 50.0))]
        for k in 1:4
            push!(cells, (Symbol(:jj, k), k, k + 1, JosephsonJunction(IctoLj(3.4e-6))),
                (Symbol(:cg, k), k + 1, 0, Capacitor(45e-15)))
        end
        chain = Circuit(cells)
        cpump = hbnlsolve((2pi*7.12e9,), (8,), [(mode = (1,), port = 1, current = 1.0e-6)], chain; keyedarrays = false)
        cmapped(backend) = hbstability(chain; nonlinear = cpump, Nmodulationharmonics = (2,),
            method = Monodromy(; nev = 4, steps = 32, backend))
        chost, cdevice = cmapped(JosephsonCircuits.CPU()), cmapped(CUDABackend())
        @test agree(chost.poles, cdevice.poles; rtol = 1e-10)
        @test cdevice.infinite == chost.infinite > 0 && cdevice.converged == chost.converged
        @test isfinite(cdevice.searches[1].unresolvedreach) == isfinite(chost.searches[1].unresolvedreach)
        # an isolated multiplier beside a defective block, whose right
        # vectors are singular together, and the same turned into every
        # coordinate by a reflection, whose right vectors' inverse holds no
        # left vector to working accuracy: the device's left vectors, of the
        # transpose, paired with the right ones, give the host's choice and
        # conditions, and with every multiplier asked for, each of the
        # defective block of 23, perturbed apart by far more than the bound
        # allows, is unresolved on both (a block of 7 is perturbed by
        # eps^(1/7), near the bound, and its verdict has no margin)
        jordan(m) = (J = diagm(vcat(1.01, fill(0.2, m - 1))); foreach(k -> J[k, k + 1] = 1.0, 2:m - 1); J)
        w = collect(1.0:8.0)
        reflect = I - 2*w*w'/(w'*w)
        for (M, nev) in ((jordan(24), 1), (jordan(24), typemax(Int)), (reflect*jordan(8)*reflect, 1))
            tol = JosephsonCircuits.MULTIPLIERTOL
            h = JosephsonCircuits.mapeigen!(copy(M), nev, JosephsonCircuits.CPU(), nothing, tol)
            d = JosephsonCircuits.mapeigen!(copy(M), nev, CUDABackend(), nothing, tol)
            @test h.values[h.selected] ≈ d.values[d.selected] ≈ [1.01] && d.conditions ≈ h.conditions
            @test d.unresolved == h.unresolved == (nev == 1 ? 0 : size(M, 1) - 1)
            @test d.rung == :transpose && h.rung == :schur
            hv, dv = vec(h.left), vec(d.left)
            @test abs(dot(hv, dv)) ≈ norm(hv)*norm(dv) rtol = 1e-12
        end
        # the device's backward error check at its ends: every left vector
        # passes a tolerance of infinity, and none of this map's, whose
        # residuals are nonzero, a tolerance of zero, where the map is
        # refused
        B = [1/(i + j) + (i == j)*i for i in 1:8, j in 1:8]
        ilo, ihi, _ = LAPACK.gebal!('S', B)
        for (tolerance, kept) in ((Inf, true), (0.0, false))
            multipliers, vectors = JosephsonCircuits.mapspectrum!(copy(B), ilo, ihi, CUDABackend(); tolerance)
            @test isnothing(vectors([argmax(abs.(multipliers))])) == !kept
        end
    end

    @testset "a continuation on the device follows the host's branch" begin
        # the junction resonator's hysteresis loop: the arclength walk of the
        # `Continuation` method passes both folds to the upper branch at
        # full drive on the device's residual, product and preconditioner,
        # as on the host's
        circuit, w, _ = testcontinuationresonator()
        src = [(mode = (1,), port = 1, current = 3.1e-8)]
        walk(backend) = hbnlsolve((w,), (1,), src, circuit; method = Continuation(path = Arclength()),
            Nevaluationharmonics = (16,), keyedarrays = false, backend)
        h, d = walk(JosephsonCircuits.CPU()), walk(CUDABackend())
        @test h.solverinfo.converged && d.solverinfo.converged
        @test vec(Array(d.nodeflux)) ≈ vec(Array(h.nodeflux)) rtol = 1e-8
    end

    # the I/Q and quantum measurements on the device
    testtransientiq(CUDABackend())
    testtransientquantum(CUDABackend())

    # the methods of the device extensions capture no variable boxed
    include(joinpath(@__DIR__, "..", "captures.jl"))
end
