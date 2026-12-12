using JosephsonCircuits
using JosephsonCircuits: BlockDiagonal, FullJacobian
using LinearAlgebra
using SparseArrays
using SpecialFunctions
using Test
isdefined(Main, :recovery_solver) || include("recoveryfixture.jl")

# The solve cache: what it reuses between solves, and the exactness of
# the refill of the linear term it keeps.
@testset verbose=true "hbcache" begin

    wp = (2*pi*4.75001*1e9,)
    src = [(mode=(1,), port=1, current=0.00565e-6)]
    ws = 2*pi*(4.5:0.1:5.0)*1e9
    # a JPA whose junction and coupling capacitance are parameters
    Lj, Cc = :Lj, :Cc
    circuit = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)), (:C1, 1, 2, Capacitor(Cc)),
        (:Lj1, 2, 0, JosephsonJunction(Lj)), (:C2, 2, 0, Capacitor(1000e-15))])

    @testset "hbcache on a typed circuit" begin
        # a point names the parameters it moves and the rest keep their
        # definition, each solve equals the fresh solve at those values,
        # and the compiled circuit is taken as the circuit is
        defs = Dict(Lj => 1000e-12, Cc => 100e-15)
        cache = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12)
        nl = hbsolve!(cache, (Lj = 1000e-12,); warmstart = false)
        @test cache.converged
        ref = hbnlsolve(wp, (8,), src, circuit, defs; rtol = 1e-12, keyedarrays = false)
        @test isapprox(vec(collect(nl.nodeflux)), vec(collect(ref.nodeflux)); rtol = 1e-8)
        moved = hbsolve!(cache, (Lj = 900e-12, Cc = 120e-15))
        @test cache.converged && cache.nsolves == 2
        refmoved = hbnlsolve(wp, (8,), src, circuit, Dict(Lj => 900e-12, Cc => 120e-15); rtol = 1e-12, keyedarrays = false)
        @test isapprox(vec(collect(moved.nodeflux)), vec(collect(refmoved.nodeflux)); rtol = 1e-8)
        # the definitions may be keyed by the parameters' symbols, and the
        # compiled circuit given instead of the circuit
        symbolic = hbcache(wp, (8,), src, compile(circuit), Dict(:Lj => 1000e-12, :Cc => 100e-15); rtol = 1e-12)
        @test isapprox(vec(collect(hbsolve!(symbolic, (Lj = 1000e-12,)).nodeflux)), vec(collect(ref.nodeflux)); rtol = 1e-8)
        # a parameter the definitions lack is refused when the cache is
        # built, and a value the solve refuses, an infinite junction
        # inductance, when it is solved
        @test_throws ArgumentError hbcache(wp, (8,), src, circuit, Dict(Lj => 1000e-12); rtol = 1e-12)
        @test_throws ArgumentError hbsolve!(cache, (Lj = Inf,))
        # the cache evaluates the values at each point, so a frequency
        # dependent one, which has no value until the mode frequency is
        # known, is refused when the cache is built
        fd = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:C1, 1, 2, Capacitor(FrequencyDependent(w -> 100e-15))),
            (:Lj1, 2, 0, JosephsonJunction(Lj)),
            (:C2, 2, 0, Capacitor(1000e-15))])
        @test_throws ArgumentError hbcache(wp, (8,), src, fd,
            Dict(Lj => 1000e-12); rtol = 1e-12)
    end

    @testset "a source current written in terms of a parameter" begin
        # the pump current as a parameter: the solvers resolve it at the
        # definitions, and the cache sweeps it as it sweeps a component
        # value, each point the solve with the current as a number
        Ip = :Ip
        defs = Dict(Lj => 1000e-12, Cc => 100e-15, Ip => 0.00565e-6)
        drive = [(mode = (1,), port = 1, current = Ip)]
        atnumber(I) = hbnlsolve(wp, (8,), [(mode = (1,), port = 1, current = I)],
            circuit, defs; rtol = 1e-12, keyedarrays = false).nodeflux
        @test hbnlsolve(wp, (8,), drive, circuit, defs; rtol = 1e-12,
            keyedarrays = false).nodeflux ≈ atnumber(0.00565e-6) rtol = 1e-10
        cache = hbcache(wp, (8,), drive, circuit, defs; rtol = 1e-12)
        for I in (0.002e-6, 0.004e-6, 0.00565e-6)
            @test hbsolve!(cache, (Ip = I,)).nodeflux ≈ atnumber(I) rtol = 1e-8
            @test cache.converged
        end
        # a current which no definition makes a number is refused
        @test_throws ArgumentError hbcache(wp, (8,), drive, circuit,
            Dict(Lj => 1000e-12, Cc => 100e-15); rtol = 1e-12)
    end

    @testset "sources iterable once move with their parameter" begin
        # a single pass iterable of sources is read once, and its current
        # moves with the parameter as a vector's does
        lin = Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)), (:l, 1, 0, Inductor(1e-9))])
        function sweep(sources)
            cache = hbcache((2pi*5e9,), (1,), sources, lin, Dict(:Ip => 5e-9);
                method = Newton())
            return [vec(hbsolve!(cache, (Ip = I,); warmstart = false).nodeflux)
                for I in (5e-9, 1e-8)]
        end
        given = [(mode = (1,), port = 1, current = :Ip)]
        @test sweep(Iterators.Stateful(given)) == sweep(given)
        @test norm(sweep(given)[2]) ≈ 2norm(sweep(given)[1]) rtol = 1e-12
    end

    @testset "a tone frequency written in terms of a parameter" begin
        # the pump frequency as a parameter: the solvers resolve it at the
        # definitions, and the cache sweeps it, retuning what it reuses,
        # each point the solve with the frequency as a number
        wpp = :wpp
        defs = Dict(Lj => 1000e-12, Cc => 100e-15, wpp => wp[1])
        atnumber(w) = hbnlsolve((w,), (8,), src, circuit, defs; rtol = 1e-12,
            keyedarrays = false).nodeflux
        @test hbnlsolve((wpp,), (8,), src, circuit, defs; rtol = 1e-12,
            keyedarrays = false).nodeflux ≈ atnumber(wp[1]) rtol = 1e-10
        cache = hbcache((wpp,), (8,), src, circuit, defs; rtol = 1e-12)
        for f in (1.0, 1.002, 0.998)
            @test hbsolve!(cache, (wpp = f*wp[1],)).nodeflux ≈ atnumber(f*wp[1]) rtol = 1e-8
            @test cache.converged
        end
        # a window would retain other modes as the frequency moves
        @test_throws ArgumentError hbcache((wpp,), (8,), src, circuit, defs;
            frequencywindow = (0, 2*pi*20e9), rtol = 1e-12)
        # a point refused in its setup, at another tone frequency and a
        # current which is not finite, leaves the reuse tuned as it was: the
        # next point at that frequency retunes it, and solves as the fresh
        # solve does
        defs = Dict(Lj => 1000e-12, Cc => 100e-15, wpp => wp[1],
            :Ip => 0.00565e-6)
        cache = hbcache((wpp,), (8,), [(mode = (1,), port = 1, current = :Ip)],
            circuit, defs; rtol = 1e-12)
        hbsolve!(cache, (;))
        @test_throws ArgumentError hbsolve!(cache, (wpp = 1.002*wp[1], Ip = NaN))
        @test hbsolve!(cache, (wpp = 1.002*wp[1],)).nodeflux ≈
            atnumber(1.002*wp[1]) rtol = 1e-8
    end

    @testset "a solve again from the same inputs rebinds nothing" begin
        # a reuse bound from the same circuit matrices, mode set, sources and
        # tone frequencies keeps its system's numbers: the maps a rebind
        # writes through are never found, and the solve from the last
        # solution takes no step; other sources rebind it, to the solution a
        # fresh solve finds
        psc = compile(circuit)
        defs = Dict(Lj => 1000e-12, Cc => 100e-15)
        freq, idx = JosephsonCircuits.pumpmodeset(wp, (8,), (16,))
        nm = numericmatrices(psc, defs; Nmodes = length(freq.modes))
        r = JosephsonCircuits.HBReuse()
        again(x0, drive) = hbnlsolve(wp, drive, freq, idx, psc, nm; reuse = r,
            x0 = x0, keyedarrays = false, rtol = 1e-12)
        a = again(ComplexF64[], src)
        b = again(vec(a.nodeflux), src)
        @test isnothing(r.maps)
        @test b.solverinfo.stages[end].iterations == 1
        weaker = [(mode = t.mode, port = t.port, current = 0.9*t.current) for t in src]
        c = again(vec(b.nodeflux), weaker)
        @test !isnothing(r.maps)
        @test c.nodeflux ≈ hbnlsolve(wp, (8,), weaker, circuit, defs;
            keyedarrays = false, rtol = 1e-12).nodeflux rtol = 1e-9
        # the record of the inputs is written in place, so the points of a
        # gain map allocate none of it after the first
        canonical(s) = JosephsonCircuits.SourceTuple{1}[(mode = t.mode,
            port = t.port, current = t.current) for t in s]
        record(s) = @allocated JosephsonCircuits.recordinputs!(r, nm, freq, s, wp)
        record(canonical(src))
        @test record(canonical(weaker)) == 0
    end

    @testset "a reuse retunes to other tone frequencies" begin
        # a reuse kept across tone frequencies on the same modes solves each
        # point's own problem, as a fresh solve does, wherever the mode
        # frequencies enter: the linear term under a Krylov and a direct
        # method, coupled inductors and a direct current bias; a mode whose
        # frequency changes its sign is refused
        function retuned(c, defs, w0, Nh, drive; method = NewtonKrylov(), modes...)
            psc = compile(c)
            r = JosephsonCircuits.HBReuse()
            x = ComplexF64[]
            worst = 0.0
            for f in (1.0, 1.01, 0.99)
                w = (f*w0,)
                freq, idx = JosephsonCircuits.pumpmodeset(w, Nh, map(i -> 2i, Nh); modes...)
                nm = numericmatrices(psc, defs; Nmodes = length(freq.modes))
                kept = hbnlsolve(w, drive, freq, idx, psc, nm; reuse = r, x0 = x,
                    method, keyedarrays = false, rtol = 1e-13)
                fresh = hbnlsolve(w, Nh, drive, c, defs; method,
                    keyedarrays = false, rtol = 1e-13, modes...)
                (kept.solverinfo.converged && fresh.solverinfo.converged) || return Inf
                worst = max(worst, maximum(abs, kept.nodeflux .- fresh.nodeflux)/
                    maximum(abs, fresh.nodeflux))
                x = vec(kept.nodeflux)
            end
            return worst
        end
        defs = Dict(Lj => 1000e-12, Cc => 100e-15)
        @test retuned(circuit, defs, wp[1], (8,), src) < 1e-9
        @test retuned(circuit, defs, wp[1], (8,), src; method = Newton()) < 1e-9
        # the coupled inductors and the bias of hbnlsolve's example
        rf = Circuit([:p1 => Port(1; Z0 = 50.0), :l1 => Inductor(10e-12),
            :l2 => Inductor(10e-12), :k1 => MutualInductor(0.9, :l1, :l2),
            :cc => Capacitor(200e-15), :jj3 => JosephsonJunction(2000e-12),
            :jj4 => JosephsonJunction(2000e-12), :cj => Capacitor(900e-15),
            :gnd => Ground()],
            [[(:p1, 1), (:l1, 1), (:cc, 1)],
             [(:cc, 2), (:l2, 1), (:jj4, 1), (:cj, 1)],
             [(:l2, 2), (:jj3, 1)],
             [(:p1, 2), (:l1, 2), (:jj3, 2), (:jj4, 2), (:cj, 2), (:gnd, 1)]])
        bias = [(mode = (0,), port = 1, current = 50e-5),
            (mode = (1,), port = 1, current = 0.0001e-6)]
        @test retuned(rf, Dict(), 2*pi*5e9, (2,), bias; dc = true, odd = true,
            even = false) < 1e-9
        # the difference of two tones changes its sign where they cross
        modes = [(1, 0), (0, 1), (1, -1)]
        @test_throws ArgumentError JosephsonCircuits.checkretune(
            (2*pi*4.75e9, 2*pi*4.74e9), (2*pi*4.73e9, 2*pi*4.74e9), modes)
        @test isnothing(JosephsonCircuits.checkretune(
            (2*pi*4.75e9, 2*pi*4.74e9), (2*pi*4.76e9, 2*pi*4.74e9), modes))
    end

    @testset "hbcache reuses the compiled circuit and warm starts" begin
        defs = Dict(:Lj => 1000.0e-12, :Cc => 100.0e-15)
        # the definitions at a point
        at(; p...) = merge(defs, Dict(pairs(p)))
        p = (Lj = 1000.0e-12, Cc = 100.0e-15)
        cache = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12)
        nl = hbsolve!(cache, p; warmstart = false)
        @test cache.converged
        @test cache.nsolves == 1
        ref = hbnlsolve(wp, (8,), src, circuit, at(; p...); rtol = 1e-12,
            keyedarrays = false)
        @test isapprox(vec(collect(nl.nodeflux)),
            vec(collect(ref.nodeflux)); rtol = 1e-8)

        # a warm start from the stored point lands in the same place, in
        # fewer iterations
        coldits = sum(st.iterations for st in nl.solverinfo.stages)
        matrixwork = cache.matrixworkspace
        nw = hbsolve!(cache, p)
        @test cache.matrixworkspace === matrixwork
        @test cache.converged
        @test sum(st.iterations for st in nw.solverinfo.stages) <= coldits
        @test isapprox(vec(collect(nw.nodeflux)),
            vec(collect(nl.nodeflux)); rtol = 1e-8)

        # a nearby parameter re-solves against the reference
        p2 = (Lj = 1050.0e-12, Cc = 100.0e-15)
        n2 = hbsolve!(cache, p2)
        @test cache.converged
        ref2 = hbnlsolve(wp, (8,), src, circuit, at(; p2...); rtol = 1e-12,
            keyedarrays = false)
        @test isapprox(vec(collect(n2.nodeflux)),
            vec(collect(ref2.nodeflux)); rtol = 1e-6)
        # the waves are normalized to the port's reference impedance
        @test cache.nm.portimpedances == [50.0]
        @test isapprox(Array(n2.S), Array(ref2.S); rtol = 1e-6)

        # the system, the preconditioner and the Krylov vectors were built
        # once and rebound: the same objects carry every point
        pm = cache.reuse.sys.phimatrix
        pc = cache.reuse.preconditioner
        kv = cache.reuse.krylov[]
        n3 = hbsolve!(cache, (Lj = 975.0e-12, Cc = 110.0e-15))
        @test cache.converged
        @test cache.reuse.sys.phimatrix === pm
        @test cache.reuse.preconditioner === pc
        @test cache.reuse.krylov[] === kv
        ref3 = hbnlsolve(wp, (8,), src, circuit, at(; Lj = 975.0e-12,
            Cc = 110.0e-15); rtol = 1e-12, keyedarrays = false)
        @test isapprox(vec(collect(n3.nodeflux)),
            vec(collect(ref3.nodeflux)); rtol = 1e-8)
        @test isapprox(Array(n3.S), Array(ref3.S); rtol = 1e-8)

        # a coupling which is zero at the first point keeps its place in the
        # rebound system, so the next point solves the circuit with it
        zc = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12)
        hbsolve!(zc, (Lj = 1000.0e-12, Cc = 0.0); warmstart = false)
        nz = hbsolve!(zc, p)
        @test zc.converged
        @test isapprox(vec(collect(nz.nodeflux)), vec(collect(nl.nodeflux));
            rtol = 1e-8)

        # the assembled Jacobian of a rebound system is that of the new
        # values, not of the first point: the operating point of a cached
        # solve matches a cold one, and a direct Newton cache converges
        # like a cold solve
        opc = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12,
            returnoperatingpoint = true)
        o1 = hbsolve!(opc, p; warmstart = false).operatingpoint
        o2 = hbsolve!(opc, p2).operatingpoint
        r2 = hbnlsolve(wp, (8,), src, circuit, at(; p2...); rtol = 1e-12,
            keyedarrays = false, returnoperatingpoint = true).operatingpoint
        @test isapprox(o2.jacobian, r2.jacobian; rtol = 1e-8)
        @test norm(o2.jacobian - r2.jacobian) < 1e-8*norm(r2.jacobian)
        # and it owns its system, which the next solve does not rebind: the
        # first point's operating point is still a cold solve's there, down
        # to the residual derivative the sensitivities read from it
        r1 = hbnlsolve(wp, (8,), src, circuit, at(; p...); rtol = 1e-12,
            keyedarrays = false, returnoperatingpoint = true).operatingpoint
        @test isapprox(o1.jacobian, r1.jacobian; rtol = 1e-8)
        nm1 = numericmatrices(opc.compiled, at(; p...); Nmodes = opc.Nmodes)
        idx = [JosephsonCircuits.componentindex(opc.compiled, n) for n in ("Lj1", "C2")]
        @test isapprox(
            Matrix(JosephsonCircuits.calcresidualsensitivity(o1, opc.compiled, nm1, idx)),
            Matrix(JosephsonCircuits.calcresidualsensitivity(r1, opc.compiled, nm1, idx));
            rtol = 1e-8)
        # the direct method rebinds the system and refactorizes its
        # Jacobian of the first point at the next, and converges as a cold
        # solve does
        let method = Newton()
            nc = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12, method)
            hbsolve!(nc, p; warmstart = false)
            held = (nc.reuse.sys.phimatrix, nc.reuse.factorization.factorization)
            nn = hbsolve!(nc, p2; warmstart = false)
            @test (nc.reuse.sys.phimatrix, nc.reuse.factorization.factorization) === held
            rn = hbnlsolve(wp, (8,), src, circuit, at(; p2...); rtol = 1e-12,
                keyedarrays = false, method)
            @test isapprox(vec(collect(nn.nodeflux)),
                vec(collect(rn.nodeflux)); rtol = 1e-10)
            # its fill reducing ordering is chosen on the graph of the
            # nodes, the rows of each node a block: every mode, its real and
            # imaginary parts in the real representation
            @test nc.reuse.factorization.blocksize == 2*length(rn.modes)
            @test sum(st.iterations for st in nn.solverinfo.stages) ==
                sum(st.iterations for st in rn.solverinfo.stages)
        end

        # a reset discards the stored state
        JosephsonCircuits.reset!(cache)
        @test isnothing(cache.x)
        @test !cache.converged

        # the keywords the cache manages, an unsupported method and a
        # keyword the compiled solve does not take, a deprecated one
        # included, are refused at construction, and a solver keyword
        # still reaches the solve
        for bad in ((x0 = zeros(2),), (keyedarrays = true,),
                (reuse = nothing,), (method = Staged(),),
                (method = Fallback(NewtonKrylov(), Staged()),),
                (method = Continuation(),),
                (method = Fallback(NewtonKrylov(), Continuation()),),
                (nosuchkeyword = 1,),
                (maxharmonics = (8,),), (ftol = 1e-10,), (alphamin = 0.1,),
                (switchofflinesearchtol = 1,),
                (factorization = JosephsonCircuits.KLUFactorization(),), (returnsystem = true,),
                (debugJacobian = true,))
            @test_throws ArgumentError hbcache(wp, (8,), src, circuit, defs; bad...)
        end
        # what the cache does anyway is accepted
        @test hbcache(wp, (8,), src, circuit, defs; keyedarrays = false) isa JosephsonCircuits.HBCache
        # and a stored keyword reaches the solve: one iteration is short of
        # this tolerance from a cold start
        spent = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12,
            iterations = 1)
        s1 = @test_logs (:warn,) hbsolve!(spent, p; warmstart = false)
        @test !spent.converged && spent.nsolves == 1
        @test sum(st.iterations for st in s1.solverinfo.stages) == 1
    end

    @testset "failure, retry, rejection, reset, and retained results" begin
        defs = Dict(:Lj => 1e-9, :Cc => 100e-15)
        # the second point fails from its warm start and from the cold
        # retry, and the third from its warm start
        controlled = recovery_solver(failat = [2, 3, 4])
        cache = hbcache(wp, (4,), src, circuit, defs;
            method = controlled.method)
        first = hbsolve!(cache, (;))
        # the junction vectors too: the cache refills its matrices at every
        # point, failed or refused, and the result keeps its own
        kept(s) = (copy(s.nodeflux), copy(s.S), copy(s.Ljb), copy(s.Ljbm))
        saved = kept(first)
        matrixwork, capacitance = cache.matrixworkspace, cache.nm.Cnm
        @test cache.converged
        # a warm start which fails is retried once from a cold start; a
        # point which fails both ways warns once, of its outcome, records
        # both attempts and leaves the stored point as it was
        failed = @test_logs (:warn,) hbsolve!(cache, (Lj = 1.02e-9,))
        @test !cache.converged && !failed.solverinfo.converged
        @test controlled.starts[2] ≈ controlled.solutions[1]
        @test iszero(controlled.starts[3])
        @test length(failed.solverinfo.stages) == 2
        # the point after a failure starts from the last converged point,
        # not from the failed state, and a retry which converges does so
        # silently, to the fresh solve's point
        recovered = @test_logs hbsolve!(cache, (Lj = 0.98e-9,))
        freshsolver = recovery_solver()
        freshcache = hbcache(wp, (4,), src, circuit, defs;
            method = freshsolver.method)
        fresh = hbsolve!(freshcache, (Lj = 0.98e-9,))
        @test cache.converged && cache.nsolves == 3
        @test controlled.starts[4] ≈ controlled.solutions[1]
        @test controlled.starts[5] == freshsolver.starts[1]
        @test recovered.nodeflux ≈ fresh.nodeflux rtol = 1e-10
        @test cache.matrixworkspace === matrixwork &&
            cache.nm.Cnm === capacitance
        @test kept(first) == saved
        # a point the solve refuses leaves the cache as it was, so the next
        # point still solves, from the retried point it stored
        retained = copy(cache.x)
        @test_throws ArgumentError hbsolve!(cache, (Lj = Inf,))
        @test cache.x == retained && cache.nsolves == 3
        @test hbsolve!(cache, (Lj = 0.98e-9,)).nodeflux ≈ fresh.nodeflux
        @test controlled.starts[6] ≈ controlled.solutions[5]
        JosephsonCircuits.reset!(cache)
        @test isnothing(cache.x) && !cache.converged
        hbsolve!(cache, (Lj = 0.98e-9,))
        @test controlled.starts[end] == freshsolver.starts[1]
        @test kept(first) == saved
    end

    @testset "a retried point of complex values is the fresh solve's" begin
        # the matrices of a lossy coupling capacitance are complex, which
        # the pump solve conjugates and scales in its own copies: the cold
        # retry of a failed warm start solves the circuit the fresh solve
        # does
        defs = Dict(:Lj => 1e-9, :Cc => 100e-15*(1 - 0.01im))
        controlled = recovery_solver(failat = [2])
        cache = hbcache(wp, (4,), src, circuit, defs;
            method = controlled.method)
        hbsolve!(cache, (;))
        retried = hbsolve!(cache, (;))
        @test cache.converged && iszero(controlled.starts[3])
        fresh = hbsolve!(hbcache(wp, (4,), src, circuit, defs;
            method = recovery_solver().method), (;))
        @test retried.nodeflux ≈ fresh.nodeflux rtol = 1e-10
    end

    @testset "a warm start outside Newton's basin is retried cold" begin
        # the solution at 1010 pH is outside Newton's basin at 990 pH, even
        # at one harmonic, though a cold start converges there: the jumped
        # point converges, silently, to the fresh solve's point
        defs = Dict(:Lj => 1010e-12, :Cc => 100e-15)
        cache = hbcache(wp, (1,), src, circuit, defs; rtol = 1e-12)
        hbsolve!(cache, (;))
        jumped = @test_logs hbsolve!(cache, (Lj = 990e-12,))
        fresh = hbnlsolve(wp, (1,), src, circuit,
            Dict(:Lj => 990e-12, :Cc => 100e-15); rtol = 1e-12,
            keyedarrays = false)
        @test cache.converged
        @test isapprox(jumped.nodeflux, fresh.nodeflux; rtol = 1e-8)
    end

    @testset "a retry which cannot share the cache's system builds its own" begin
        # past the resonator's fold both attempts stall, and a retry in
        # another precision, with another restart length or another
        # factorization solves as it does without the cache, at this point
        # and at the next, which the primary solves with the cache's system
        rc, rw, rdrive = testcontinuationresonator()
        # the drive at the first fold, the first local maximum of the drive
        v = rdrive.(range(1e-3, 1.5; length = 2000))
        fold = v[findfirst(i -> v[i+1] < v[i], 1:length(v)-1)]
        rsrc = [(mode = (1,), port = 1, current = 0.75*fold)]
        opts = (; Nevaluationharmonics = (16,), rtol = 1e-12,
            warnnotconverged = false)
        merit = Backtracking(model = :merit)
        JC = JosephsonCircuits
        # exact Newton with the default search's rescale reaches a root
        # here, so its primary searches without it, for the retry to run
        for m in (Fallback(NewtonKrylov(),
                    NewtonKrylov(precision = Float32, linesearch = merit)),
                Fallback(NewtonKrylov(), NewtonKrylov(linesearch = merit,
                    linearsolver = JC.GMRES(restart = 1))),
                Fallback(Newton(factorization = JC.KLUFactorization(),
                        linesearch = Backtracking(rescale = false)),
                    Newton(factorization = JC.LUFactorization(),
                        linesearch = merit)))
            plain = hbnlsolve((rw,), (1,), rsrc, rc; method = m, opts...,
                keyedarrays = false)
            @test length(plain.solverinfo.stages) == 2
            cache = hbcache((rw,), (1,), rsrc, rc, Dict{Symbol,Any}();
                method = m, opts...)
            for _ in 1:2
                out = hbsolve!(cache, (;))
                @test [s.reason for s in out.solverinfo.stages] ==
                    [s.reason for s in plain.solverinfo.stages]
                @test isapprox(vec(out.nodeflux), vec(plain.nodeflux);
                    rtol = 1e-10)
            end
        end
    end

    @testset "a converged warm point is checked as a cold one is" begin
        # the messages of a warm attempt are held until it is known to be
        # the outcome: a junction carrying nearly its critical current at
        # direct current is reported at a converged warm point as at a
        # cold one
        biased = Circuit([:p1 => Port(1; Z0 = 50.0),
            :jj => JosephsonJunction(:Lj), :cj => Capacitor(1000e-15)],
            [[(:p1, 1), (:jj, 1), (:cj, 1)],
             [(:p1, 2), (:jj, 2), (:cj, 2), Ground]])
        cache = hbcache(wp, (2,),
            [(mode = (0,), port = 1, current = 0.995*LjtoIc(1000e-12))],
            biased, Dict(:Lj => 1000e-12); dc = true, even = true)
        @test_logs (:warn,) hbsolve!(cache, (;))
        warm = @test_logs (:warn,) hbsolve!(cache, (Lj = 1001e-12,))
        @test cache.converged && length(warm.solverinfo.stages) == 1
    end

    @testset "values which change a group's element type or behavior" begin
        # a capacitance turned lossy, a resistance at infinity and a mutual
        # coupling at one are points like any other, which the direct solve
        # takes: the matrices are assembled anew where a group's element
        # type changes, and refilled otherwise
        lossy = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)), (:C1, 1, 2, Capacitor(:Cc)),
            (:Lj1, 2, 0, JosephsonJunction(:Lj)), (:C2, 2, 0, Capacitor(1000e-15)),
            (:R1, 2, 0, Resistor(:R))])
        defs = Dict(:Lj => 1e-9, :Cc => 100e-15, :R => 1e4)
        cache = hbcache(wp, (8,), src, lossy, defs; rtol = 1e-12)
        for p in ((Cc = 100e-15,), (Cc = 100e-15*(1 - im/100),), (R = Inf,),
                (Cc = 110e-15,))
            sol = hbsolve!(cache, p)
            fresh = hbnlsolve(wp, (8,), src, lossy, merge(defs, Dict(pairs(p)));
                rtol = 1e-12, keyedarrays = false)
            @test cache.converged
            @test isapprox(vec(collect(sol.nodeflux)),
                vec(collect(fresh.nodeflux)); rtol = 1e-8)
        end
        transformer = Circuit([:p1 => Port(1), :c1 => Capacitor(1e-13),
            :l1 => Inductor(1e-9), :l2 => Inductor(1e-9),
            :jj => JosephsonJunction(1e-9), :cj => Capacitor(1e-12),
            :k => MutualInductor(:K, :l1, :l2)],
            [[(:p1, 1), (:c1, 1)], [(:c1, 2), (:l1, 1)], [(:l2, 1), (:jj, 1), (:cj, 1)],
             [(:p1, 2), (:l1, 2), (:l2, 2), (:jj, 2), (:cj, 2), Ground]])
        tsrc = [(mode = (1,), port = 1, current = 1e-8)]
        cache = hbcache((2*pi*5e9,), (4,), tsrc, transformer, Dict(:K => 0.9);
            rtol = 1e-12)
        for K in (0.9, 1.0)
            sol = hbsolve!(cache, (K = K,))
            fresh = hbnlsolve((2*pi*5e9,), (4,), tsrc, transformer, Dict(:K => K);
                rtol = 1e-12, keyedarrays = false)
            @test cache.converged
            @test isapprox(vec(collect(sol.nodeflux)),
                vec(collect(fresh.nodeflux)); rtol = 1e-8)
        end
        # two equal inductors across one node pair moved to k = 1, a loop
        # whose circulating current meets no node: the refill refuses it as
        # a fresh assembly does
        pair = Circuit([:p1 => Port(1), :c1 => Capacitor(1e-12),
            :l1 => Inductor(2e-9), :l2 => Inductor(2e-9),
            :jj => JosephsonJunction(1e-9), :k => MutualInductor(:K, :l1, :l2)],
            [[(:p1, 1), (:c1, 1), (:l1, 1), (:l2, 1), (:jj, 1)],
             [(:p1, 2), (:c1, 2), (:l1, 2), (:l2, 2), (:jj, 2), Ground]])
        cache = hbcache((2*pi*5e9,), (4,), tsrc, pair, Dict(:K => 0.9);
            rtol = 1e-12)
        hbsolve!(cache, (K = 0.9,))
        @test cache.converged
        @test_throws ArgumentError hbnlsolve((2*pi*5e9,), (4,), tsrc, pair,
            Dict(:K => 1.0); rtol = 1e-12)
        @test_throws ArgumentError hbsolve!(cache, (K = 1.0,))
    end

    @testset "a scattering block under a swept port impedance" begin
        # the port impedance moves the solver scale, which the block's rows
        # of the reused linear term carry: every point of a cached sweep is
        # the fresh solve's, and so is a solve at another pump frequency,
        # which restamps the block at the new mode frequencies
        capS(C, Z0) = w -> fill((1 - im*w*C*Z0)/(1 + im*w*C*Z0), 1, 1)
        shunt = ScatteringParameters(capS(1000e-15, 50.0); nports = 1,
            grounded = true)
        jpa = Circuit([:p1 => Port(1; Z0 = :Rp), :cc => Capacitor(100e-15),
            :jj => JosephsonJunction(:Lj), :c2 => shunt],
            [((:p1, 1), (:cc, 1)), ((:cc, 2), (:jj, 1), (:c2, 1)),
             ((:jj, 2), (:p1, 2), Ground)])
        defs = Dict(:Rp => 50.0, :Lj => 1000e-12)
        cache = hbcache(wp, (8,), src, jpa, defs; rtol = 1e-12)
        for p in ((Rp = 50.0,), (Rp = 49.0,), (Rp = 48.0, Lj = 1010e-12),
                (Rp = 50.0,))
            sol = hbsolve!(cache, p)
            fresh = hbnlsolve(wp, (8,), src, jpa, merge(defs, Dict(pairs(p)));
                rtol = 1e-12, keyedarrays = false)
            @test cache.converged
            @test isapprox(vec(collect(sol.nodeflux)),
                vec(collect(fresh.nodeflux)); rtol = 1e-8)
        end
        retuned = hbnlsolve((2*pi*4.6e9,), cache.sources, cache.frequencies,
            cache.indices, cache.compiled, cache.nm; reuse = cache.reuse,
            keyedarrays = false, rtol = 1e-12)
        @test retuned.solverinfo.converged
        @test isapprox(vec(collect(retuned.nodeflux)), vec(collect(hbnlsolve(
            (2*pi*4.6e9,), (8,), src, jpa, defs; rtol = 1e-12,
            keyedarrays = false).nodeflux)); rtol = 1e-8)
        # a start from node fluxes sets the block's port currents from
        # them, as the cache's warm starts do: a restart from a converged
        # point meets the tolerance and is a root after the one step which
        # shows it, rather than starting at the block's response
        cold = hbnlsolve(wp, (8,), src, jpa, defs; rtol = 1e-12,
            keyedarrays = false)
        restart = hbnlsolve(wp, (8,), src, jpa, defs; rtol = 1e-12,
            keyedarrays = false, x0 = cold.nodeflux)
        @test restart.solverinfo.initialresidual < 1e-12
        @test restart.solverinfo.stages[end].iterations == 1
    end

    @testset "a reset drops what the preconditioner grew" begin
        # a preconditioner escalated at one point stays escalated for the
        # next, which is the point of keeping it; a reset starts the next
        # solve from the preconditioner its method asks for, so it solves
        # step for step as a new cache does
        defs = Dict(:Lj => 1000e-12, :Cc => 100e-15)
        method = NewtonKrylov(preconditioner = BlockDiagonal())
        cache = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12, method)
        hbsolve!(cache, (Lj = 1000e-12,))
        # as a hard point would have
        @test JosephsonCircuits.escalatepreconditioner!(cache.reuse.preconditioner)
        JosephsonCircuits.reset!(cache)
        a = hbsolve!(cache, (Lj = 1000e-12,))
        b = hbsolve!(hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12, method),
            (Lj = 1000e-12,))
        steps(s) = [k.iterations for k in s.solverinfo.stages[end].krylov]
        @test steps(a) == steps(b)
        @test a.nodeflux == b.nodeflux
    end

    @testset "Newton-Krylov workspace survives an exhausted solve" begin
        defs = Dict(:Lj => 1e-9, :Cc => 100e-15)
        prepared = hbcache(wp, (4,), src, circuit, defs)
        reuse = prepared.reuse
        opts = (; reuse, keyedarrays = false, rtol = 1e-12,
            warnnotconverged = false)
        attempt(d; kw...) = hbnlsolve(prepared.w, prepared.sources,
            prepared.frequencies, prepared.indices, prepared.compiled,
            numericmatrices(prepared.compiled, d; Nmodes = prepared.Nmodes);
            opts..., kw...)
        first = attempt(defs)
        @test first.solverinfo.converged
        # a system handed back would be rebound under its holder
        @test_throws ArgumentError attempt(defs; returnsystem = true)
        @test_throws ArgumentError attempt(defs; debugJacobian = true)
        # the reused system is rebound to each new point's junctions, and
        # the first result keeps its own
        saved = (copy(first.nodeflux), copy(first.S), copy(first.Ljb),
            copy(first.Ljbm))
        workspace = (reuse.sys.phimatrix, reuse.preconditioner, reuse.krylov[])
        moved = Dict(:Lj => 1.02e-9, :Cc => 110e-15)
        # a solve given no Newton iterations at a nonzero drive cannot
        # converge, and rebinds the reuse machinery at the moved values on
        # the way
        failed = attempt(moved; iterations = 0)
        @test !failed.solverinfo.converged
        recovered = attempt(moved)
        fresh = hbnlsolve(wp, (4,), src, circuit, moved;
            keyedarrays = false, rtol = 1e-12)
        @test recovered.solverinfo.converged
        @test recovered.nodeflux ≈ fresh.nodeflux rtol = 1e-10
        @test reuse.sys.phimatrix === workspace[1]
        @test reuse.preconditioner === workspace[2]
        @test reuse.krylov[] === workspace[3]
        @test (first.nodeflux, first.S, first.Ljb, first.Ljbm) == saved
    end

    @testset "a reuse serves the solves it was built for" begin
        # what a reuse holds was built for its first solve's modes, junction
        # relations and preconditioner: a solve which differs in one of
        # them is refused, or refreshed and then the fresh solve's
        w = JosephsonCircuits.tonefrequencies(wp)
        onjj(jj) = compile(Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:C1, 1, 2, Capacitor(100e-15)), (:Lj1, 2, 0, jj),
            (:C2, 2, 0, Capacitor(1000e-15))]))
        function solve(psc, drive; reuse = nothing, method = NewtonKrylov(),
                modes...)
            freq, idx = JosephsonCircuits.pumpmodeset(w, (4,), (8,); modes...)
            nm = numericmatrices(psc, Dict(); Nmodes = length(freq.modes))
            return hbnlsolve(w, drive, freq, idx, psc, nm; reuse, method,
                keyedarrays = false, rtol = 1e-12)
        end
        jj = onjj(JosephsonJunction(1e-9))
        pump = [(mode = (1,), port = 1, current = 1e-8)]
        # another set of modes on the same transform grid
        r = JosephsonCircuits.HBReuse()
        solve(jj, pump; reuse = r, odd = true, even = false)
        @test_throws ArgumentError solve(jj,
            [(mode = (2,), port = 1, current = 1e-8)]; reuse = r,
            odd = false, even = true)
        # another polynomial of the same degree is refreshed, and another
        # kind of relation refused; the even modes carry the quadratic term
        poly(a2) = onjj(NonlinearInductor(1e-9, PolynomialCPR([1.0, a2, -1/6])))
        strong = [(mode = (1,), port = 1, current = 2e-7)]
        r = JosephsonCircuits.HBReuse()
        solve(poly(0.25), strong; reuse = r, even = true)
        @test solve(poly(0.0), strong; reuse = r, even = true).nodeflux ≈
            solve(poly(0.0), strong; even = true).nodeflux rtol = 1e-10
        @test_throws ArgumentError solve(jj, strong; reuse = r, even = true)
        # another preconditioner is built in place of the one held, and
        # solves as a fresh one does
        r = JosephsonCircuits.HBReuse()
        steps(s) = [k.iterations for k in s.solverinfo.stages[end].krylov]
        solve(jj, pump; reuse = r,
            method = NewtonKrylov(preconditioner = BlockDiagonal()))
        full = NewtonKrylov(preconditioner = FullJacobian())
        @test steps(solve(jj, pump; reuse = r, method = full)) ==
            steps(solve(jj, pump; method = full))
    end

    @testset "a solution owns its values under either method" begin
        # a cached solve refills the matrices and, under Newton-Krylov,
        # rebinds the system, so a solution sharing either would move with
        # the next point: its branch vectors, and the junction vectors and
        # the Jacobian of its operating point, are its own
        shunted = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:C1, 1, 2, Capacitor(100e-15)),
            (:Lj1, 2, 0, JosephsonJunction(:Lj)),
            (:C2, 2, 0, Capacitor(1000e-15)), (:L1, 1, 0, Inductor(:L))])
        owned(s) = map(copy, (s.Ljb, s.Lb, s.Ljbm, s.operatingpoint.sys.Ljb,
            s.operatingpoint.sys.Ljbm, s.operatingpoint.jacobian))
        for method in (NewtonKrylov(), Newton())
            c = hbcache(wp, (4,), src, shunted, Dict(:Lj => 1e-9, :L => 10e-9);
                method = method, rtol = 1e-12, returnoperatingpoint = true)
            first = hbsolve!(c, (;); warmstart = false)
            saved = owned(first)
            second = hbsolve!(c, (Lj = 1.2e-9, L = 12e-9))
            @test c.converged
            @test second.Ljb != first.Ljb && second.Lb != first.Lb
            @test owned(first) == saved
        end
    end

    @testset "the definitions at a point" begin
        # a name defined under its symbol and its string moves under both,
        # a name the definitions lack is refused, and the base definitions
        # stay
        d = Dict{Any,Any}(:La => 1.0, "La" => 1.0, :Cb => 2.0)
        index = JosephsonCircuits.definitionkeys(d)
        at = JosephsonCircuits.definitionsat(d, index, (La = 3.0, Cb = 4.0))
        @test at[:La] == at["La"] == 3.0
        @test at[:Cb] == 4.0
        @test d[:La] == 1.0 && d[:Cb] == 2.0
        @test_throws ArgumentError JosephsonCircuits.definitionsat(d, index,
            (La = 3.0, Ln = 5.0))
        # the cache refuses a misspelt parameter, and holds its own copy of
        # the definitions, which the caller's dictionary does not move
        defs = Dict{Any,Any}(:Lj => 1000e-12, :Cc => 100e-15)
        cache = hbcache(wp, (8,), src, circuit, defs; rtol = 1e-12)
        a = hbsolve!(cache, (Lj = 1000e-12,))
        @test_throws ArgumentError hbsolve!(cache, (Ljj = 900e-12,))
        @test cache.nsolves == 1
        defs[:Cc] = 150e-15
        b = hbsolve!(cache, (Lj = 1000e-12,); warmstart = false)
        @test isapprox(vec(collect(b.nodeflux)), vec(collect(a.nodeflux));
            rtol = 1e-10)
        # a point moving every parameter of a set
        n = 16
        names = ntuple(i -> Symbol(:p, i), n)
        big = Dict{Any,Any}(k => 1.0 for k in names)
        moved = JosephsonCircuits.definitionsat(big, JosephsonCircuits.definitionkeys(big),
            NamedTuple{names}(ntuple(i -> 2.0, n)))
        @test all(moved[k] == 2.0 for k in names)
        # and a cache whose every value is its own parameter, moved at once
        Nj = 8
        ladder = Any[(:P1, 1, 0, Port(1; Z0 = 50.0))]
        for i in 1:Nj
            push!(ladder, (Symbol(:Lj, i), i, i + 1, JosephsonJunction(Symbol(:Lj, i))))
            push!(ladder, (Symbol(:Cg, i), i + 1, 0, Capacitor(Symbol(:Cg, i))))
        end
        push!(ladder, (:P2, Nj + 1, 0, Port(2; Z0 = 50.0)))
        base = Dict{Symbol,Float64}()
        for i in 1:Nj
            base[Symbol(:Lj, i)] = 1e-9; base[Symbol(:Cg, i)] = 100e-15
        end
        pt = NamedTuple(k => 1.1v for (k, v) in base)
        cl = hbcache((2pi*6e9,), (4,), [(mode=(1,), port=1, current=1e-7)],
            Circuit(ladder), base)
        sol = hbsolve!(cl, pt)
        ref = hbnlsolve((2pi*6e9,), (4,), [(mode=(1,), port=1, current=1e-7)],
            Circuit(ladder), Dict(pairs(pt)); keyedarrays = false)
        @test cl.converged
        @test isapprox(vec(collect(sol.nodeflux)), vec(collect(ref.nodeflux)); rtol = 1e-8)
    end

    @testset "the padded linear term is refilled exactly" begin
        # The padding, the augmentation and their union are built once per
        # cache and refilled with values; what the refill produces must be
        # entry for entry what a fresh assembly at the same values produces,
        # including the coupled inductor rows of the augmentation, which are
        # the only value dependent entries it has, and the drive.
        same(a::SparseMatrixCSC, b::SparseMatrixCSC) = size(a) == size(b) &&
            SparseArrays.getcolptr(a) == SparseArrays.getcolptr(b) &&
            rowvals(a) == rowvals(b) && nonzeros(a) == nonzeros(b)
        function refilled(c, w, Nh, sources, defs, p2; kw...)
            cache = hbcache(w, Nh, sources, c, defs; kw...)
            hbsolve!(cache, (;))
            lin = cache.reuse.linear
            hbsolve!(cache, p2)
            fresh = JosephsonCircuits.hbnlsolve(w, Nh, sources, c,
                merge(defs, Dict(pairs(p2))); returnsystem = true,
                keyedarrays = false, kw...)
            return cache.reuse.linear === lin && !isnothing(lin) &&
                same(lin.invLnm, fresh.invLnm) && same(lin.Gnm, fresh.Gnm) &&
                same(lin.Cnm, fresh.Cnm) && same(lin.Rbnm, fresh.Rbnm) &&
                lin.bnm == fresh.sys.bnm &&
                nonzeros(cache.reuse.sys.Knm) == nonzeros(fresh.sys.Knm)
        end
        function chain(Nj)
            c = Any[(:P1, 1, 0, Port(1; Z0 = 50.0))]
            for i in 1:Nj
                push!(c, (Symbol(:Lj, i), i, i + 1, JosephsonJunction(:Lj)))
                push!(c, (Symbol(:Cj, i), i, i + 1, Capacitor(55e-15)))
                push!(c, (Symbol(:Cg, i), i + 1, 0, Capacitor(:Cg)))
            end
            push!(c, (:P2, Nj + 1, 0, Port(2; Z0 = 50.0)))
            return Circuit(c)
        end
        mutual = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:L1, 1, 2, Inductor(:L1)), (:L2, 2, 3, Inductor(2e-9)),
            (:L3, 3, 0, Inductor(4e-9)), (:K1, :L1, :L2, MutualInductor(:k)),
            (:Lj1, 1, 0, JosephsonJunction(1e-9)), (:C1, 1, 0, Capacitor(1e-12))])
        Lj0 = IctoLj(3.4e-6)
        @test refilled(chain(8), (2*pi*7e9,), (6,),
            [(mode=(1,), port=1, current=0.5e-6)],
            Dict(:Lj => Lj0, :Cg => 45e-15), (Lj = 1.1*Lj0, Cg = 50e-15))
        @test refilled(mutual, (2*pi*5e9,), (4,),
            [(mode=(1,), port=1, current=1e-7),
             (mode=(0,), port=1, current=2e-8)],
            Dict(:L1 => 1e-9, :k => 0.5), (L1 = 1.5e-9, k = 0.7);
            dc = true, odd = true, even = true)
        # a scattering block restamped at the scale of a new port impedance
        blocked = Circuit([:p1 => Port(1; Z0 = :Rp), :cc => Capacitor(100e-15),
            :jj => JosephsonJunction(1e-9),
            :c2 => ScatteringParameters(w -> fill((1 - im*w*5e-11)/(1 + im*w*5e-11), 1, 1);
                nports = 1, grounded = true)],
            [((:p1, 1), (:cc, 1)), ((:cc, 2), (:jj, 1), (:c2, 1)),
             ((:jj, 2), (:p1, 2), Ground)])
        @test refilled(blocked, (2*pi*4.75e9,), (6,),
            [(mode=(1,), port=1, current=1e-8)], Dict(:Rp => 50.0), (Rp = 30.0,))
    end
end

@testset "canonical cache lifetime and numeric refresh" begin
    JC = JosephsonCircuits
    circuit = JC.Circuit([
        (:p1, 1, 0, JC.Port(1; Z0 = :R1)),
        (:p2, 2, 0, JC.Port(2; Z0 = 75.0)),
        (:c1, 1, 0, JC.Capacitor(1e-12)),
        (:c2, 2, 0, JC.Capacitor(1.3e-12)),
        (:link, 1, 2, JC.Resistor(:Rlink)),
    ])
    wp, ph = (2*pi*5e9,), (4,)
    sources = [(mode = (0,), port = 1, current = :Ib),
               (mode = (1,), port = 1, current = 1e-8)]
    defs = Dict(:R1 => 50.0, :Rlink => 30.0, :Ib => 1e-6)
    for spec in (JC.KLUFactorization(), JC.StructuredFactorization(),
                 JC.StructuredLU.structuredfactorization(order = :linearfirst))
        cache = JC.hbcache(wp, ph, sources, circuit, defs;
            dc = true, method = JC.Newton(factorization = spec),
            rtol = 1e-11, returnoperatingpoint = true)
        saved = []
        oldworkspace, oldfactor, oldopen = nothing, nothing, false
        points = [(50.0, 30.0, 1e-6), (60.0, 25.0, 2e-6),
                  (80.0, Inf, 1e-6), (60.0, Inf, 2e-6),
                  (50.0, 30.0, 1e-6), (50.0, 30.0, 0.0),
                  (70.0, 25.0, 1e-6)]
        for (R1, Rlink, Ib) in points
            result = JC.hbsolve!(cache, (; R1, Rlink, Ib); warmstart = false)
            reference = JC.hbnlsolve(wp, ph, sources, circuit,
                Dict(:R1 => R1, :Rlink => Rlink, :Ib => Ib);
                dc = true, method = JC.Newton(), rtol = 1e-11,
                keyedarrays = false)
            @test result.solverinfo.converged && reference.solverinfo.converged
            G = [1/R1 + 1/Rlink -1/Rlink; -1/Rlink 1/75 + 1/Rlink]
            @test result.dcnodevoltage ≈ G\[Ib, 0.0] rtol = 1e-10 atol = 1e-15
            @test result.nodeflux ≈ reference.nodeflux rtol = 1e-10 atol = 1e-13
            @test result.dcnodevoltage ≈ reference.dcnodevoltage rtol = 1e-10 atol = 1e-15
            if iszero(Ib)
                @test isnothing(cache.reuse.canonical)
                oldworkspace, oldfactor = nothing, nothing
            else
                work = cache.reuse.canonical
                factor = cache.reuse.factorization.factorization
                @test !isnothing(work) && !isnothing(factor)
                @test size(work.plan.J, 1) == length(work.x)
                if !isnothing(oldworkspace)
                    if isinf(Rlink) == oldopen
                        @test work === oldworkspace
                        @test factor === oldfactor
                    else
                        @test work !== oldworkspace
                        @test factor !== oldfactor
                    end
                end
                oldworkspace, oldfactor, oldopen = work, factor, isinf(Rlink)
                op = result.operatingpoint.dc
                push!(saved, (op, copy(op.u), copy(op.jacobian)))
            end
        end
        for (op, state, jacobian) in saved
            @test op.u == state
            @test op.jacobian == jacobian
        end
        work = cache.reuse.canonical
        factor = cache.reuse.factorization.factorization
        JC.reset!(cache)
        result = JC.hbsolve!(cache, NamedTuple(); warmstart = false)
        @test result.solverinfo.converged
        @test cache.reuse.canonical === work
        @test cache.reuse.factorization.factorization === factor
    end
end

@testset "biased junction cache parameter updates" begin
    JC = JosephsonCircuits
    circuit = JC.Circuit([
        (:p1, 1, 0, JC.Port(1; Z0 = :R1)),
        (:p2, 2, 0, JC.Port(2; Z0 = 75.0)),
        (:c1, 1, 0, JC.Capacitor(1e-12)),
        (:c2, 2, 0, JC.Capacitor(1.3e-12)),
        (:jj, 1, 2, JC.JosephsonJunction(:Lj)),
    ])
    wp, ph = (2*pi*4.75e9,), (4,)
    sources = [(mode = (0,), port = 1, current = :Ib),
               (mode = (1,), port = 1, current = 1e-8)]
    defs = Dict(:R1 => 50.0, :Lj => 1e-9, :Ib => 5e-8)
    options = (; dc = true, even = true, rtol = 1e-11, keyedarrays = false)
    for spec in (JC.KLUFactorization(), JC.StructuredFactorization())
        cache = JC.hbcache(wp, ph, sources, circuit, defs;
            options..., method = JC.Newton(factorization = spec))
        oldfactor = nothing
        for (R1, Lj, Ib) in [(50.0, 1e-9, 5e-8),
                             (60.0, 0.8e-9, 1e-7), (70.0, 1.2e-9, 8e-8)]
            result = JC.hbsolve!(cache, (; R1, Lj, Ib); warmstart = false)
            reference = JC.hbnlsolve(wp, ph, sources, circuit,
                Dict(:R1 => R1, :Lj => Lj, :Ib => Ib);
                options..., method = JC.Newton())
            @test result.solverinfo.converged && reference.solverinfo.converged
            @test result.dcnodevoltage ≈ fill(Ib/(1/R1 + 1/75), 2) rtol = 1e-10 atol = 1e-15
            @test result.nodeflux ≈ reference.nodeflux rtol = 1e-10 atol = 1e-13
            @test result.dcnodevoltage ≈ reference.dcnodevoltage rtol = 1e-10 atol = 1e-15
            factor = cache.reuse.factorization.factorization
            @test !isnothing(factor)
            isnothing(oldfactor) || @test factor === oldfactor
            oldfactor = factor
        end
    end
end
