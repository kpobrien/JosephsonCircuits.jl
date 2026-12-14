using JosephsonCircuits
using LinearAlgebra
using SparseArrays
using Test
isdefined(Main, :flatapprox) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

# The quadratures of a complex scattering matrix, each entry the real 2 by
# 2 block of its cosine and sine responses
quadratureblock(x) = [real(x) imag(x); -imag(x) real(x)]
quadratures(M) = reduce(vcat, [reduce(hcat, [quadratureblock(M[j, k]) for k in axes(M, 2)]) for j in axes(M, 1)])

# The noise of a two port solved over 512 samples of
# a 1 ns record, in the full record modes at 3 GHz of both ports with the
# 3 GHz bin as the bath, and the plan
function twoportnoise(c; method = :adjoint)
    n, T = 512, 1e-9
    sol = transientsolve(transientproblem(c), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
    plan = transientquantumplan(sol, sol.times, [2pi*3e9, 2pi*3e9]; ports = [1, 2])
    return transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan, method), plan
end

# The pumped amplifier `c`, its pump ramped on at port 1 over 2 ns,
# settled for 60 ns and measured over 20 ns at the signal frequency
# at steps of `dt`, the bath the stationary Floquet
# frequencies of the signal: the noise, its scalar metrics, and the gain,
# the quantum efficiency, that of the ideal amplifier and the added noise
# of the signal's output that harmonic balance gives the same circuit
function pumpednoise(c; fp = 4.75e9, fs = 4.7e9, ip = 0.00565e-6, dt = 2.5e-12)
    hb = hbsolve([2pi*fs], (2pi*fp,), [(mode = (1,), port = 1, current = ip)], (8,), (16,), c; rtol = 1e-14,
        returnCnoise = true)
    ramp(t) = t <= 0 ? 0.0 : t >= 2e-9 ? 1.0 : (1 - cospi(t/2e-9))/2
    settle, record = 60e-9, 20e-9
    sol = transientsolve(transientproblem(c; sources = [TransientSource(1, t -> 2ip*ramp(t)*cospi(2fp*t))]),
        (0.0, settle + record - dt); dt, record = :checkpoints)
    first = round(Int, settle/dt) + 1
    plan = transientquantumplan(sol, sol.times[first:end], [2pi*fs])
    frequencies = sort!(abs.([2pi*(fs + 2k*fp) for k in -2:2]))
    noise = transientnoise(sol, plan; frequencies, weights = fill(2pi/record, 5), inputs = plan, commutationrtol = 3e-3)
    metrics = transientquantumefficiency(noise.gain, noise.covariance; rtol = 3e-3)
    return (; noise, metrics, gain = abs2(hb.linearized.S((0,), 1, (0,), 1, 1)), QE = hb.linearized.QE((0,), 1, (0,), 1, 1),
        QEideal = hb.linearized.QEideal((0,), 1, (0,), 1, 1), Cnoise = hb.linearized.Cnoise((0,), 1, (0,), 1, 1))
end

# the two roots of `a s^2 + b s + c`
quadraticroots(a, b, c) = (-b .+ [1, -1] .* sqrt(complex(b^2 - 4a*c))) ./ 2a

# the bytes of a refactorization of a stationary operator at `w`
refactorbytes(op, w) = @allocated JosephsonCircuits.stationaryfactor!(op, w)

# The quantum noise of a transient against harmonic balance: a passive two
# port, whose linearized scattering and vacuum covariance the temporal mode
# noise must reproduce, warm loss against the linearized noise covariance,
# and a pumped Josephson amplifier against the harmonic balance gain and
# quantum efficiency. The forward and the adjoint method must agree with
# each other to roundoff, since they contract the same responses.
@testset "the quantum noise of a transient" begin
    JC = JosephsonCircuits

    @testset "the default bath's bins by transform against explicit sums" begin
        # the transform of the record gives each bin the phase of the
        # record's origin, of the stage offsets and of the reference time,
        # which a record starting at zero would not exercise: an odd and an
        # even record away from zero, with the rule's stage times
        h, reference = 1.3e-11, 1.23e-9
        tab = JC.lobattocoefficients()
        offsets = (0.0, h*tab.c[1], h*tab.c[2])
        for nt in (31, 64)
            times = 2.7e-9 .+ h .* (0:nt - 1)
            ws = 2pi .* (1:fld(nt - 1, 2)) ./ (nt*h)
            kept = [sin(r + 0.7k + 1.9s) for r in 1:3, k in 1:nt, s in 1:3]
            sums = zeros(3, 2length(ws))
            for (j, w) in enumerate(ws), s in 1:3, k in 1:nt
                arg = w*(times[k] + offsets[s] - reference)
                sums[:, j] .+= kept[:, k, s] .* cos(arg)
                sums[:, length(ws) + j] .+= kept[:, k, s] .* sin(arg)
            end
            @test JC.bincontraction(kept, ws, times, h, offsets, reference) ≈
                sums rtol=1e-12
        end
    end

    @testset "a passive two port against the linearized solver" begin
        c = Circuit([:p1 => Port(1), :p2 => Port(2), :c1 => Capacitor(0.3e-12),
                :c2 => Capacitor(0.5e-12), :loss => Resistor(30.0)],
            [((:p1, 1), (:c1, 1), (:loss, 1)), ((:p2, 1), (:c2, 1), (:loss, 2)),
                ((:p1, 2), (:p2, 2), (:c1, 2), (:c2, 2), Ground)])
        prob = transientproblem(c)
        n, T = 512, 1e-9
        sol = transientsolve(prob, (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        plan = transientquantumplan(sol, sol.times, [2pi*3e9, 2pi*3e9]; ports = [1, 2])
        hb = hblinsolve(2pi*[3e9], c; keyedarrays = false, returnSnoise = true, returnCnoise = true)
        S = hb.S[:, :, 1]
        expected = zeros(4, 4)
        for j in 1:2, k in 1:2
            s = S[j, k]
            expected[(2j - 1):2j, (2k - 1):2k] .= [real(s) imag(s); -imag(s) real(s)]
        end
        # the default bath is every positive bin of the record at the
        # weight 2pi/T, bounded by a cutoff; the frequencies given replace it
        bins = collect(2pi .* (1:fld(n - 1, 2)) ./ T)
        complete = transientnoise(sol, plan; inputs = plan)
        @test complete.covariance ≈ transientnoise(sol, plan; frequencies = bins, weights = fill(2pi/T, length(bins)), inputs = plan).covariance rtol=1e-12
        below = bins[bins .<= 2pi*10e9]
        @test transientnoise(sol, plan; cutoff = 2pi*10e9).covariance ≈
            transientnoise(sol, plan; frequencies = below, weights = fill(2pi/T, length(below))).covariance rtol=1e-12
        @test_throws ArgumentError transientnoise(sol, plan; weights = [2pi/T])
        @test_throws ArgumentError transientnoise(sol, plan; frequencies = [2pi*3e9])
        @test_throws ArgumentError transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], cutoff = 2pi*1e9)
        @test_throws ArgumentError transientnoise(sol, plan; cutoff = 2pi*1e8)
        # a cutoff at a bin keeps it, whichever way the two round in
        # rad/s: 30 GHz is the 720th bin of a 24 ns record
        @test length(first(JC.recordbath(9600, 2.5e-12, 2pi*30e9))) == 720
        # an input plan on the second half of a record takes the periodic
        # bath of its window by default, and its gain is the reflection of
        # the linearized solver at the window's first bin
        rc = Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(1e-12)), (:r1, 1, 0, Resistor(100.0))])
        rcsol = transientsolve(transientproblem(rc), (0.0, 127e-12); dt = 1e-12, record = :phases)
        half = transientquantumplan(rcsol, rcsol.times[65:end], [2pi/64e-12])
        windowed = transientnoise(rcsol, half; inputs = half)
        @test windowed.diagnostics.passed
        @test windowed.gain ≈ quadratures(hblinsolve([2pi/64e-12], rc; keyedarrays = false).S[:, :, 1]) rtol=1e-6
        forward = transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan, method = :forward)
        adjoint = transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan)
        for r in (forward, adjoint)
            @test r.diagnostics.passed
            @test r.covariance ≈ plan.vacuum rtol=1e-5 atol=1e-6
            @test r.commutator ≈ plan.commutator rtol=1e-5 atol=1e-6
            @test r.gain ≈ expected rtol=1e-4 atol=1e-4
            for j in 1:2, k in 1:2
                qe = transientquantumefficiency(r.gain[(2j - 1):2j, (2k - 1):2k], r.covariance[(2j - 1):2j, (2j - 1):2j])
                @test qe.QE ≈ hb.QE[j, k, 1] rtol=3e-4
                @test qe.QEideal == hb.QEideal[j, k, 1] == 1
            end
        end
        @test adjoint.covariance ≈ forward.covariance rtol=1e-10
        @test adjoint.gain ≈ forward.gain rtol=1e-10
        # each direction of the forward method is a waveform at one bath,
        # so on a junction chain of a given size its bytes grow with the
        # baths rather than their square: 34 baths against 10 allocate
        # less than six times as much, linear growth 3.4, quadratic 11.6
        function forwardbytes(k)
            m, h = 128, 1e-12
            fc = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
            for i in 1:64
                push!(fc, ("J$(i)", "$(i)", "$(i + 1)", JosephsonJunction(100e-12)), ("C$(i)", "$(i)", "0", Capacitor(30e-15)))
                i % (64 ÷ k) == 0 && push!(fc, ("R$(i)", "$(i)", "0", Resistor(1e4)))
            end
            push!(fc, ("C65", "65", "0", Capacitor(30e-15)), ("P2", "65", "0", Port(2; Z0 = 50.0)))
            fsol = transientsolve(transientproblem(Circuit(fc)), (0.0, (m - 1)*h); dt = h, record = :phases)
            fplan = transientquantumplan(fsol, fsol.times, [2pi*4/(m*h)]; ports = [2])
            run() = transientnoise(fsol, fplan; frequencies = [2pi*j/(m*h) for j in 1:4], weights = fill(2pi/(m*h), 4),
                method = :forward)
            run()
            return @allocated run()
        end
        @test forwardbytes(32) < 6*forwardbytes(8)
        # the noise and the gain step on the factorization they are given,
        # as the solve and the responses do, so a reuse keeps the system
        # a solve on it built
        klu = JosephsonCircuits.KLUFactorization(; check = true)
        kept = TransientReuse()
        ksol = transientsolve(prob, (0.0, T*(n - 1)/n); dt = T/n, record = :phases, factorization = klu, reuse = kept)
        ksys = kept.system
        @test transientnoise(ksol, plan; frequencies = [2pi*3e9], weights = [2pi/T], factorization = klu, reuse = kept).covariance ≈
            adjoint.covariance rtol=1e-12
        @test transientgain(ksol, plan, plan; factorization = klu, reuse = kept) isa Matrix{Float64}
        @test kept.system === ksys
        # the pulsed gain of a probe applied inside the window against the
        # periodic gain: a rectangular probe of three cycles in the 1 ns
        # window differs by its edges, and the difference falls as the
        # inverse of the window
        pulsed = transientgain(sol, plan, plan)
        @test pulsed ≈ adjoint.gain rtol=6e-2
        long = transientsolve(prob, (0.0, 4T*(4n - 1)/(4n)); dt = T/n, record = :phases)
        longplan = transientquantumplan(long, long.times, [2pi*3e9, 2pi*3e9]; ports = [1, 2])
        @test transientgain(long, longplan, longplan) ≈ expected rtol=2e-2
        @test norm(transientgain(long, longplan, longplan) .- expected) < norm(pulsed .- expected)
        # the probe has the support of its window: a window measured
        # before the input window starts sees nothing of it
        before = transientquantumplan(sol, sol.times[1:64], [2pi/(64*sol.dt)])
        after = transientquantumplan(sol, sol.times[65:128], [2pi/(64*sol.dt)])
        @test all(iszero, transientgain(sol, before, after))
        @test !all(iszero, transientgain(sol, after, before))
        # a plan names its ports by number, read on the circuit it is
        # applied to: one built on another numbering measures the same
        # port, and one of a port the circuit lacks is refused
        renumbered(a, b) = transientproblem(Circuit(Any[(:p1, 1, 0, Port(a; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)),
            (:p2, 2, 0, Port(b; Z0 = 50.0)), (:c2, 2, 0, Capacitor(1e-12))]))
        rs = transientsolve(renumbered(2, 3), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        own = transientquantumplan(rs, rs.times, [2pi*3e9]; ports = [2])
        alien = transientquantumplan(renumbered(1, 2), rs.times, [2pi*3e9]; ports = [2])
        @test transientgain(rs, alien, own) == transientgain(rs, own, own)
        @test_throws ArgumentError transientgain(rs, transientquantumplan(renumbered(1, 2), rs.times, [2pi*3e9]; ports = [1]), own)
        # warm loss: the occupation weights the covariance and not the
        # commutator, and the excess is the linearized noise covariance
        hot = Circuit([:p1 => Port(1), :p2 => Port(2), :c1 => Capacitor(0.3e-12),
                :c2 => Capacitor(0.5e-12), :loss => Resistor(30.0; temperature = 0.3)],
            [((:p1, 1), (:c1, 1), (:loss, 1)), ((:p2, 1), (:c2, 1), (:loss, 2)),
                ((:p1, 2), (:p2, 2), (:c1, 2), (:c2, 2), Ground)])
        baths = transientnoisebaths(transientproblem(hot))
        @test [b.temperature for b in baths.channels] == [0.0, 0.0, 0.3]
        warm = transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T],
            baths = JC.TransientNoiseBaths(prob, baths.channels, baths.groups))
        hbhot = hblinsolve(2pi*[3e9], hot; keyedarrays = false, returnSnoise = true, returnCnoise = true)
        @test warm.commutator ≈ adjoint.commutator rtol=1e-10
        @test warm.diagnostics.passed
        excess = hbhot.Cnoise[:, :, 1] - hb.Cnoise[:, :, 1]
        expectedexcess = zeros(4, 4)
        for j in 1:2, k in 1:2
            z = excess[j, k]
            expectedexcess[(2j - 1):2j, (2k - 1):2k] .= [real(z) imag(z); -imag(z) real(z)]
        end
        @test warm.covariance - adjoint.covariance ≈ expectedexcess rtol=1e-4 atol=1e-5
        # the analysis temperature warms the internal resistor and leaves
        # the port terminations at their own temperature, the vacuum here,
        # as the linearized solver does, so the two solvers agree at that
        # temperature
        atemp = transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], baths = transientnoisebaths(prob; temperature = 0.3))
        hbtemp = hblinsolve(2pi*[3e9], c; keyedarrays = false, returnCnoise = true, temperature = 0.3)
        total = S*S'/2 + hbtemp.Cnoise[:, :, 1]
        expectedtotal = zeros(4, 4)
        for j in 1:2, k in 1:2
            z = total[j, k]
            expectedtotal[(2j - 1):2j, (2k - 1):2k] .= [real(z) imag(z); -imag(z) real(z)]
        end
        @test atemp.covariance ≈ expectedtotal rtol=1e-6
        # warm terminations: each port's bath is at its termination's
        # temperature, and the covariance of the waves leaving the ports
        # is the linearized solver's output covariance, in quanta in both;
        # the part the circuit adds, from the loss alone, is its Cnoise
        warmports = Circuit([:p1 => Port(1; termination = MatchedTermination(temperature = 0.05)),
                :p2 => Port(2; termination = MatchedTermination(temperature = 0.3)),
                :c1 => Capacitor(0.3e-12), :c2 => Capacitor(0.5e-12), :loss => Resistor(30.0)],
            [((:p1, 1), (:c1, 1), (:loss, 1)), ((:p2, 1), (:c2, 1), (:loss, 2)),
                ((:p1, 2), (:p2, 2), (:c1, 2), (:c2, 2), Ground)])
        wprob = transientproblem(warmports)
        @test [b.temperature for b in transientnoisebaths(wprob).channels] == [0.05, 0.3, 0.0]
        wsol = transientsolve(wprob, (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        wplan = transientquantumplan(wsol, wsol.times, [2pi*3e9, 2pi*3e9]; ports = [1, 2])
        wnoise = transientnoise(wsol, wplan; frequencies = [2pi*3e9], weights = [2pi/T])
        hbwarmports = hblinsolve(2pi*[3e9], warmports; keyedarrays = false, returnVout = true, returnCnoise = true)
        @test wnoise.diagnostics.passed
        @test wnoise.covariance ≈ quadratures(hbwarmports.Vout[:, :, 1]) rtol=1e-6
        @test wnoise.addedcovariance ≈ quadratures(hbwarmports.Cnoise[:, :, 1]) rtol=1e-6
        # the contracts: a state whose drift balances a constant drive with
        # a resistor while the junction phase moves is not an equilibrium
        moving = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)),
            ("Lj1", "1", "0", JosephsonJunction(1e-9))]); sources = [TransientSource(1, 1e-6)])
        ms = transientsolve(moving, (0.0, T*(n - 1)/n); dt = T/n, record = :phases,
            initialstate = transientstate(moving; voltage = [50e-6]))
        mplan = transientquantumplan(ms, ms.times, [2pi*3e9])
        @test_throws ArgumentError transientnoise(ms, mplan; frequencies = [2pi*3e9], weights = [2pi/T])
        # stability is the assembled circuit's: a junction at phase pi
        # beside a stiffer inductor is a stable equilibrium, whose cold
        # output is the vacuum, and a block of reflection 2 on a 1 kOhm
        # port is a negative resistance which outweighs the port's
        flipped = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)),
            (:l, 1, 0, Inductor(0.5e-9)), (:j, 1, 0, JosephsonJunction(1e-9))])
        fp = transientproblem(flipped; sources = [TransientSource(1, JC.phi0*pi/0.5e-9)])
        fs = transientsolve(fp, (0.0, T*(n - 1)/n); dt = T/n, record = :phases,
            initialstate = transientstate(fp; flux = [pi*JC.phi0]))
        fplan = transientquantumplan(fs, fs.times, [2pi*3e9])
        @test transientnoise(fs, fplan; frequencies = [2pi*3e9], weights = [2pi/T]).covariance ≈ fplan.vacuum atol = 1e-6
        active = Circuit(Any[(:a, 1, ScatteringParameters(fill(2.0, 1, 1); zref = 50.0, noise = NoiseCovariance(fill(1.5, 1, 1)))),
            (:p, 1, 0, Port(1; Z0 = 1000.0)), (:c, 1, 0, Capacitor(1e-12))])
        asol = transientsolve(transientproblem(active), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        @test_throws ArgumentError transientnoise(asol, transientquantumplan(asol, asol.times, [2pi*3e9]);
            frequencies = [2pi*3e9], weights = [2pi/T])
        # and with a rational block, a series inductor's realization, on
        # each: the flipped junction stays a stable equilibrium with the
        # vacuum out, and the active port stays refused, as its growing
        # pole says
        a = 2*50.0/2e-9
        ind = RationalScattering(fill(-a, 1, 1), [1.0 -1.0], reshape(-a .* [1.0, -1.0], 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
        rflipped = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:l, 1, 0, Inductor(0.5e-9)),
            (:j, 1, 0, JosephsonJunction(1e-9)), (:b, 1, 2, ind), (:c2, 2, 0, Capacitor(0.5e-12))])
        rp = transientproblem(rflipped; sources = [TransientSource(1, JC.phi0*pi/0.5e-9)])
        rs = transientsolve(rp, (0.0, T*(n - 1)/n); dt = T/n, record = :phases,
            initialstate = transientstate(rp; flux = [pi*JC.phi0, pi*JC.phi0]))
        rplan = transientquantumplan(rs, rs.times, [2pi*3e9])
        @test transientnoise(rs, rplan; frequencies = [2pi*3e9], weights = [2pi/T]).covariance ≈ rplan.vacuum atol = 1e-6
        ractive = Circuit(Any[(:a, 1, ScatteringParameters(fill(2.0, 1, 1); zref = 50.0, noise = NoiseCovariance(fill(1.5, 1, 1)))),
            (:p, 1, 0, Port(1; Z0 = 1000.0)), (:c, 1, 0, Capacitor(1e-12)), (:b, 1, 2, ind), (:c2, 2, 0, Capacitor(0.5e-12))])
        @test maximum(real, hbstability(ractive).poles) > 0
        # the modes the check takes are the poles hbstability finds, with a
        # lossless and a lossy rational block
        al = 2pi*2e9
        lossy = RationalScattering(-al .* Matrix(1.0I, 2, 2), al .* Matrix(1.0I, 2, 2), 0.8 .* [0.0 1.0; 1.0 0.0], zeros(2, 2); zref = 50.0)
        for blk in (ind, lossy)
            c2 = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:b, 1, 2, blk),
                (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
            cp = transientproblem(c2)
            modes, w0 = JC.stationarymodes(cp, cp.L)
            # the flux of each node, which no inductance holds, is a mode
            # at zero the poles leave out
            modes = filter(s -> abs(s) > 1e-10*w0, modes)
            poles = hbstability(c2).poles
            @test length(modes) == length(poles) && all(s -> minimum(abs.(poles .- s)) < 1e-10*w0, modes)
        end
        # a perfect coupling's current is algebraic to second order, so the
        # companion pencil has a chain of four infinite eigenvalues
        perfect = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(2.6e-9)), (:c2, 2, 0, Capacitor(5.8e-15)),
            (:l1, 1, 0, Inductor(5.5e-6)), (:l2, 2, 1, Inductor(2.2e-5)), (:k, :l1, :l2, MutualInductor(1.0))])
        cp = transientproblem(perfect)
        modes, w0 = JC.stationarymodes(cp, cp.L)
        poles = hbstability(perfect).poles
        @test length(modes) == length(poles) && all(s -> minimum(abs.(poles .- s)) < 1e-10*w0, modes)
        rasol = transientsolve(transientproblem(ractive), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        @test_throws ArgumentError transientnoise(rasol, transientquantumplan(rasol, rasol.times, [2pi*3e9]);
            frequencies = [2pi*3e9], weights = [2pi/T])
        # a junction at phase pi a hair beyond its shunt's stiffness grows
        # at 2.5e6 s^-1 (1.9997e6 behind a 200 Ohm link), whatever stiff
        # resonator sits beside it, and a hair inside it decays at the same
        # rate: the first refused, the second the vacuum
        function flippedwith(offset, link)
            shunt = 1e-9*(1 + offset)
            parts = Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:l, 1, 0, Inductor(shunt)),
                (:j, 1, 0, JosephsonJunction(1e-9)), (:l2, 2, 0, Inductor(10e-12)), (:c2, 2, 0, Capacitor(30e-12)),
                (:r2, 2, 0, Resistor(50.0))]
            isnothing(link) || push!(parts, (:r12, 1, 2, Resistor(link)))
            sp = transientproblem(Circuit(parts); sources = [TransientSource(1, JC.phi0*pi/shunt)])
            ss = transientsolve(sp, (0.0, T*(n - 1)/n); dt = T/n, record = :phases,
                initialstate = transientstate(sp; flux = [pi*JC.phi0, 0.0]))
            return ss, transientquantumplan(ss, ss.times, [2pi*3e9])
        end
        for link in (nothing, 200.0)
            ss, splan = flippedwith(5e-5, link)
            @test_throws ArgumentError transientnoise(ss, splan; frequencies = [2pi*3e9], weights = [2pi/T])
            ss, splan = flippedwith(-5e-5, link)
            @test transientnoise(ss, splan; frequencies = [2pi*3e9], weights = [2pi/T]).covariance ≈ splan.vacuum atol = 1e-6
        end
        # a line beside the active port: refused by the port's own growth
        # where nothing couples the two, and as an active block in a
        # circuit with lines where the line reaches it; on a 50 Ohm port,
        # where the port decays, the line's circuit is accepted
        function withline(Z, coupled)
            blk = ScatteringParameters(fill(2.0, 1, 1); zref = 50.0, noise = NoiseCovariance(fill(1.5, 1, 1)))
            parts = Any[(:a, 1, blk), (:p, 1, 0, Port(1; Z0 = Z)), (:c, 1, 0, Capacitor(1e-12)),
                (:p2, 2, 0, Port(2; Z0 = 50.0)), (:line, coupled ? 1 : 2, 3, TransmissionLine(50.0, 10e-12; vp = 1.0)),
                (:r3, 3, 0, Resistor(50.0))]
            ls = transientsolve(transientproblem(Circuit(parts)), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
            return ls, transientquantumplan(ls, ls.times, [2pi*3e9]; ports = [1])
        end
        for coupled in (false, true)
            ls, lplan = withline(1000.0, coupled)
            @test_throws ArgumentError transientnoise(ls, lplan; frequencies = [2pi*3e9], weights = [2pi/T])
        end
        ls, lplan = withline(50.0, false)
        @test transientnoise(ls, lplan; frequencies = [2pi*3e9], weights = [2pi/T]).diagnostics.passed
        # with a matched line the stiffness is checked too: a -1 nH
        # inductor beside 1 pF and a 50 Ohm port sees 25 Ohm, and grows at
        # the root of 1e-12 s^2 + 0.04 s - 1e9, so it is refused; a
        # junction at phase pi beside a stiffer shunt has a positive
        # stiffness in total, a stable equilibrium whose cold output is
        # the vacuum
        function linecircuit(parts; flux = nothing)
            push!(parts, (:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)),
                (:line, 1, 2, TransmissionLine(50.0, 10e-12; vp = 1.0)), (:p2, 2, 0, Port(2; Z0 = 50.0)))
            lp = isnothing(flux) ? transientproblem(Circuit(parts)) :
                transientproblem(Circuit(parts); sources = [TransientSource(1, JC.phi0*pi/0.5e-9)])
            ls = transientsolve(lp, (0.0, T*(n - 1)/n); dt = T/n, record = :phases,
                initialstate = transientstate(lp; flux = isnothing(flux) ? [0.0, 0.0] : [flux, 0.0]))
            lplan = transientquantumplan(ls, ls.times, [2pi*3e9]; ports = [1])
            return () -> transientnoise(ls, lplan; frequencies = [2pi*3e9], weights = [2pi/T])
        end
        @test maximum(real, quadraticroots(1e-12, 0.04, -1e9)) > 1.7e10
        @test_throws ArgumentError linecircuit(Any[(:l, 1, 0, Inductor(-1e-9))])()
        @test linecircuit(Any[(:l, 1, 0, Inductor(0.5e-9)), (:j, 1, 0, JosephsonJunction(1e-9))];
            flux = pi*JC.phi0)().covariance ≈ Matrix(0.5I, 2, 2) atol = 1e-6
        # a line's 1/Z0 stamp is no loss where its far end reflects: a
        # tank, -100 Ohm and a 1 MOhm port beside an open 50 Ohm stub lose
        # energy only to the port, and a kicked record grows more than 600
        # times in 2 ns; the screen judges the conductance without the
        # stamp and refuses the part
        stub(sources = TransientSource[]) = transientproblem(Circuit(Any[(:c, 1, 0, Capacitor(1e-12)),
            (:l, 1, 0, Inductor(1e-9)), (:p, 1, 0, Port(1; Z0 = 1e6)), (:r, 1, 0, Resistor(-100.0)),
            (:line, 1, 2, TransmissionLine(50.0, 3e-3; vp = 3e8)), (:c2, 2, 0, Capacitor(1e-13))]); sources)
        kicked = transientsolve(stub([TransientSource(1, t -> t < 1e-11 ? 1e-6 : 0.0)]), (0.0, 2e-9); dt = 1e-12,
            record = :ports)
        kv = abs.(vec(Array(kicked.voltage)[1, :]))
        @test maximum(kv[end-199:end]) > 300*maximum(kv[101:300])
        @test try
            JC.stationarystable(stub(), Float64[])
            false
        catch err
            err isa ArgumentError && occursin("stable equilibrium", sprint(showerror, err))
        end
        # the conductance is judged at the scale of its own nodes: a -25
        # Ohm resistor beside a 50 Ohm port, a 1 nH inductor and 1 pF
        # grows at 1e10 s^-1, whatever large conductance sits elsewhere
        damped = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:l, 1, 0, Inductor(1e-9)),
            (:r, 1, 0, Resistor(-25.0)), (:r2, 2, 0, Resistor(1e-5)), (:l2, 2, 0, Inductor(1e-9)), (:c2, 2, 0, Capacitor(1e-12))])
        @test maximum(real, quadraticroots(1e-12, -0.02, 1e9)) ≈ 1e10 rtol = 1e-12
        ds = transientsolve(transientproblem(damped), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        @test_throws ArgumentError transientnoise(ds, transientquantumplan(ds, ds.times, [2pi*3e9]);
            frequencies = [2pi*3e9], weights = [2pi/T])
        # a 50 Ohm port beside -0.5 Ohm and 1 fF, without stiffness, has
        # one finite mode beside its free flux, (2 - 1/50)/1 fF = +1.98e15
        # s^-1, as hbstability finds, and is refused; two tanks whose -1
        # MOhm shunts outweigh their 4 MOhm ports grow in their common mode
        # (+3.75e5 s^-1), which a 1 Ohm bridge leaves alone, and are
        # refused; and an unstable RC, (1/25 - 1/50)/1 pF = +2e10 s^-1, is
        # refused beside a disconnected pumped block, which exempts only
        # its own part, where a stable one is accepted
        fast = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:r, 1, 0, Resistor(-0.5)), (:c, 1, 0, Capacitor(1e-15))])
        @test only(hbstability(fast).poles) ≈ 1.98e15 rtol = 1e-9
        @test_throws ArgumentError JC.stationarystable(transientproblem(fast), Float64[])
        tanks = Any[(:p1, 1, 0, Port(1; Z0 = 4e6)), (:p2, 2, 0, Port(2; Z0 = 4e6)), (:bridge, 1, 2, Resistor(1.0))]
        for k in 1:2
            append!(tanks, [(Symbol(:c, k), k, 0, Capacitor(1e-12)), (Symbol(:l, k), k, 0, Inductor(1e-9)),
                (Symbol(:r, k), k, 0, Resistor(-1e6))])
        end
        @test maximum(real, hbstability(Circuit(tanks)).poles) ≈ 3.75e5 rtol = 1e-6
        @test_throws ArgumentError JC.stationarystable(transientproblem(Circuit(tanks)), Float64[])
        # 1 nH on each of two 1 pF nodes, coupled at k = 1 - 1e-8, and -1
        # nH (1 - 1e-8) on the second: the stiffness's determinant,
        # (1/Lb - 1/Ln)/(La (1 - k^2)), is negative, so a real mode grows,
        # which a Schur complement of the coupled inductors' energy in
        # floating point would swamp; the inertia with their currents
        # refuses the part
        nearperfect = Circuit(Any[("La", "1", "0", Inductor(1e-9)), ("Lb", "2", "0", Inductor(1e-9)),
            ("K", "La", "Lb", MutualInductor(1 - 1e-8)), ("Ln", "2", "0", Inductor(-1e-9*(1 - 1e-8))),
            ("C1", "1", "0", Capacitor(1e-12)), ("C2", "2", "0", Capacitor(1e-12)), ("P", "1", "0", Port(1; Z0 = 50.0))])
        @test (1/big(1e-9) - 1/big(1e-9*(1 - 1e-8)))/(big(1e-9)*(1 - big(1 - 1e-8)^2)) < 0
        @test try
            JC.stationarystable(transientproblem(nearperfect), Float64[])
            false
        catch err
            err isa ArgumentError
        end
        # L and -L (1 - 1e-12) in parallel between two grounded
        # capacitors, a net stiffness of -1e-12/L, a growing real mode,
        # where the reordering of the companion pencil's Schur form fails:
        # refused with a verdict, not the LAPACK error
        cancelled = Circuit(Any[("C1", "1", "0", Capacitor(1.0115385458911973e-12)),
            ("C2", "2", "0", Capacitor(2.841566215327205e-11)), ("L", "2", "1", Inductor(6.887642626049429e-8)),
            ("P", "1", "0", Port(1; Z0 = 2.3936841992670304)), ("Ln", "2", "1", Inductor(-6.887642626049429e-8*(1 - 1e-12)))])
        @test 1/big(6.887642626049429e-8) - 1/big(6.887642626049429e-8*(1 - 1e-12)) < 0
        @test try
            JC.stationarystable(transientproblem(cancelled), Float64[])
            false
        catch err
            err isa ArgumentError
        end
        wq = 2pi*1e9
        direct = JC.RationalScatteringProvider(zeros(0, 0), zeros(0, 1), zeros(1, 0), zeros(1, 1))
        cosine = JC.RationalScatteringProvider(fill(-wq, 1, 1), fill(wq, 1, 1), fill(0.1, 1, 1), zeros(1, 1))
        pumpedblock = LinearizedScattering([direct, JC.ModulatedRationalProvider(cosine, direct)], wq; harmonics = [0, 1],
            nports = 1, zref = 50.0, noise = NoiseCovariance([fill(10.0, 1, 1), zeros(ComplexF64, 1, 1)]))
        spectated(R) = transientproblem(Circuit(Any[(:m, 1, 0, Port(1; Z0 = 50.0)), (:r, 1, 0, Resistor(R)), (:c, 1, 0, Capacitor(1e-12)),
            (:s, 2, 0, Port(2; Z0 = 50.0)), (:b, 2, pumpedblock)]))
        @test_throws ArgumentError JC.stationarystable(spectated(-25.0), Float64[])
        @test isnothing(JC.stationarystable(spectated(25.0), Float64[]))
        # active rational blocks on nodes without capacitance, whose
        # states set the fastest rates: beside -46.9 Ohm and a 50 Ohm port
        # a mode grows at +7.36e9 s^-1, as hbstability finds, and is
        # refused; beside inductors and 201 Ohm every pole decays, and the
        # check accepts
        quiet = NoiseCovariance(zeros(1, 1); completed = true)
        growing = Circuit(Any[(:r, 1, 0, Resistor(-46.923194546457474)), (:p, 1, 0, Port(1; Z0 = 50.0)),
            (:b, 1, RationalScattering([-8.151413197902668e9 0.0; 0.0 -2.616189744089279e10], [100841.56446184799; -82222.82866047983;;],
                [-110237.30739175885 -35437.64843702462], [1.5066261979738855;;]; zref = 50.0, noise = quiet))])
        @test maximum(real, hbstability(growing).poles) ≈ 7.36105e9 rtol = 1e-5
        @test_throws ArgumentError JC.stationarystable(transientproblem(growing), Float64[])
        decaying = Circuit(Any[(:r, 1, 0, Resistor(201.22621326366064)), (:l1, 1, 0, Inductor(3.721059013646452e-10)),
            (:l2, 2, 0, Inductor(2.9377176013895636e-10)), (:l3, 2, 0, Inductor(1.0329866038238034e-9)), (:p, 2, 0, Port(1; Z0 = 50.0)),
            (:b, 1, RationalScattering([-5.203277292574741e12 0.0; 0.0 -1.2293778639992885e11], [2.292927341841283e6; 119264.0017362622;;],
                [1.9853704213481494e6 -631781.2250327929], [0.3202404825387718;;]; zref = 50.0, noise = quiet))])
        @test maximum(real, hbstability(decaying).poles) < -7e10
        @test isnothing(JC.stationarystable(transientproblem(decaying), Float64[]))
        # a tank whose -50 MOhm shunt outweighs its 100 MOhm port grows at
        # -G/2C = +5e3 s^-1 beside its 3.16e10 s^-1 oscillation, and two RC
        # nodes so shunted and bridged by 0.1 Ohm grow in their common mode
        # at -G/C = +1e4 s^-1, beside their free fluxes: growth the pencil
        # resolves, refused; with the shunts reversed they decay at -1.5e4
        # and -3e4 s^-1 and are accepted
        function shunted(R, tank)
            parts = Any[(:p, 1, 0, Port(1; Z0 = 1e8)), (:r, 1, 0, Resistor(R)), (:c, 1, 0, Capacitor(1e-12))]
            tank ? push!(parts, (:l, 1, 0, Inductor(1e-9))) : append!(parts, Any[(:p2, 2, 0, Port(2; Z0 = 1e8)),
                (:r2, 2, 0, Resistor(R)), (:c2, 2, 0, Capacitor(1e-12)), (:link, 1, 2, Resistor(0.1))])
            return transientproblem(Circuit(parts))
        end
        for (tank, rate) in ((true, 5e3), (false, 1e4))
            grows = shunted(-5e7, tank)
            @test maximum(real, first(JC.stationarymodes(grows, grows.L))) ≈ rate rtol = 1e-6
            @test_throws ArgumentError JC.stationarystable(grows, Float64[])
            @test isnothing(JC.stationarystable(shunted(5e7, tank), Float64[]))
        end
        # three RC nodes, -400 Ohm between the first two, grow in their
        # antisymmetric mode, which leaves the third at rest, at
        # -(1/1k + 1/2k + 2/(-400) + 2/100k)/1 pF = +3.48e9 s^-1, and three
        # tanks with -20 kOhm shunts on a common node through 0.2 pF grow in
        # two coinciding modes which leave it at rest, at 1/(2 20k 1.2 pF):
        # refused. Two tanks joined by a stiff inductor share their -1 kOhm
        # and +500 Ohm shunts and decay, a conductance the energy does not
        # decide; with a floating loop of inductors coupled by capacitors,
        # the loop's common flux is a double mode at zero which the rounding
        # of its stiffness splits by its root, within the rounding, and
        # accepted
        antisymmetric = Circuit(Any[(:p, 1, 2, Port(1; Z0 = 1e5)), (:n, 1, 2, Resistor(-400.0)), (:a, 1, 3, Resistor(2000.0)),
            (:b, 2, 3, Resistor(2000.0)), (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:c3, 3, 0, Capacitor(1e-12)),
            (:r1, 1, 0, Resistor(1000.0)), (:r2, 2, 0, Resistor(1000.0)), (:r3, 3, 0, Resistor(1036.0))])
        star = Any[(:p, 4, 0, Port(1; Z0 = 50.0)), (:c0, 4, 0, Capacitor(1e-12))]
        for k in 1:3
            append!(star, [(Symbol(:c, k), k, 0, Capacitor(1e-12)), (Symbol(:l, k), k, 0, Inductor(1e-9)),
                (Symbol(:r, k), k, 0, Resistor(-2e4)), (Symbol(:k, k), k, 4, Capacitor(0.2e-12))])
        end
        for (c, rate) in ((antisymmetric, 3.48e9), (Circuit(star), 1/(2*2e4*1.2e-12)))
            cp = transientproblem(c)
            @test maximum(real, first(JC.stationarymodes(cp, cp.L))) ≈ rate rtol = 1e-9
            @test_throws ArgumentError JC.stationarystable(cp, Float64[])
        end
        # two tanks, one with a gain shunt, joined by an inductor, whose
        # pencil has a double pair a shift h moves right: each pole's reach
        # is wide near the coalescence, but the four's mean, h w0 = 19073
        # s^-1 at h = 2^-19, is resolved, and the public noise is refused;
        # shifted left, the pair decays and its noise is computed, as it is
        # at h = -2^-26, where the rounding splits the pair across the axis
        function tanks(h)
            k, w, C = 4.0, 1e10, 1e-12
            parts = Any[(:link, 1, 2, Inductor(1/(k*C*w^2)))]
            for (j, g) in ((1, 2.0), (2, -2.0))
                append!(parts, [(Symbol(:c, j), j, 0, Capacitor(C)), (Symbol(:l, j), j, 0, Inductor(1/((5 - h*g + h^2 - k)*C*w^2))),
                    (Symbol(:p, j), j, 0, Port(j; Z0 = 200.0)), (Symbol(:r, j), j, 0, Resistor(1/((g - 2h)*C*w - 1/200)))])
            end
            return transientproblem(Circuit(parts))
        end
        for (h, grows) in ((2.0^-19, true), (-2.0^-19, false))
            tp = tanks(h)
            ts = transientsolve(tp, (0.0, 63e-12); dt = 1e-12, record = :phases)
            tplan = transientquantumplan(ts, ts.times, [2pi/64e-12]; ports = [1])
            tnoise() = transientnoise(ts, tplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
            grows ? (@test_throws ArgumentError tnoise()) : (@test tnoise().diagnostics.passed)
        end
        @test isnothing(JC.stationarystable(tanks(-2.0^-26), Float64[]))
        loop = transientproblem(Circuit(Any[(:p, 1, 0, Port(1; Z0 = 1e6)), (:c1, 1, 0, Capacitor(1e-12)), (:l1, 1, 0, Inductor(1e-9)),
            (:r1, 1, 0, Resistor(-1000.0)), (:c2, 2, 0, Capacitor(1e-12)), (:l2, 2, 0, Inductor(1e-9)), (:r2, 2, 0, Resistor(500.0)),
            (:l12, 1, 2, Inductor(0.1e-9)), (:a, 3, 4, Inductor(1e-9/3)), (:b, 4, 5, Inductor(1e-9/7)), (:d, 3, 5, Inductor(1e-9/23)),
            (:c23, 2, 3, Capacitor(0.1e-12)), (:c4, 4, 0, Capacitor(0.3e-12)), (:c5, 5, 0, Capacitor(0.2e-12))]))
        @test !isnothing(JC.passivereason(loop, loop.L, collect(1:5)))
        @test isnothing(JC.stationarystable(loop, Float64[]))
        # the kind of the screen's refusal of a circuit nothing splits into
        # parts, from its modes
        function screenrefusal(p)
            found = JC.stationarymodes(p, p.L)
            return isnothing(found) ? :unresolved : !isempty(found[3]) ? :growing : !isempty(found[4]) ? :unresolved : :accepted
        end
        # a tank whose -100 MOhm (1 - 1e-7) shunt outweighs its 100 MOhm port
        # by 1e-15 S grows at G/2C = 5e-4 s^-1 beside its 3.16e10 s^-1
        # oscillation, which the rounding of no entry reaches: the capacitance
        # and the stiffness move a lossless mode along the axis alone
        highq = Circuit(Any[(:c, 1, 0, Capacitor(1e-12)), (:l, 1, 0, Inductor(1e-9)), (:p, 1, 0, Port(1; Z0 = 1e8)),
            (:r, 1, 0, Resistor(-1e8*(1 - 1e-7)))])
        hp = transientproblem(highq)
        @test -(hp.G[1, 1]/hp.C[1, 1])/2 ≈ 5e-4 rtol = 1e-6
        @test screenrefusal(hp) === :growing
        @test_throws ArgumentError JC.stationarystable(hp, Float64[])
        # a growth of 1 s^-1 beside a node an ohm away whose own rate is 1e18
        # s^-1, which double precision sets on the axis
        gs = -(1e-6 + 1/101) - 2e-12
        slowfast = Circuit(Any[(:c, 1, 0, Capacitor(1e-12)), (:l, 1, 0, Inductor(1e-9)), (:p, 1, 0, Port(1; Z0 = 1e6)),
            (:r, 1, 0, Resistor(1/gs)), (:rl, 1, 2, Resistor(1.0)), (:cf, 2, 0, Capacitor(1e-2/1e18)), (:rf, 2, 0, Resistor(100.0))])
        @test maximum(real, hbstability(slowfast).poles) ≈ 1.0 rtol = 0.1
        @test screenrefusal(transientproblem(slowfast)) === :growing
        # the growth stated is that of the refined mode
        @test real(first(JC.stationarymodes(transientproblem(slowfast), transientproblem(slowfast).L)[3])) ≈ 1.0 rtol = 0.1
        @test_throws ArgumentError JC.stationarystable(transientproblem(slowfast), Float64[])
        # a stable circuit, every pole left of -2.7e9 s^-1, with a node an
        # ohm away whose own rate is 1e20 s^-1: the double precision modes
        # put one right of the axis beyond its first order error, which
        # the refinement does not, so the circuit is accepted
        spectator = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:e1, 1, 0, Capacitor(7.943641634700479e-13)),
            (:e2, 2, 0, Capacitor(4.020477449347416e-12)), (:e3, 2, 0, Resistor(-4340.222168139862)),
            (:e4, 3, 0, Capacitor(5.708398194306212e-13)), (:e5, 3, 0, Inductor(8.872020932002063e-9)),
            (:e6, 3, 0, Resistor(80686.41873571738)), (:e7, 1, 2, Inductor(1.9720978259561455e-9)),
            (:e8, 1, 3, Inductor(1.924887966106717e-9)), (:sr, 1, 4, Resistor(1.0)), (:sc, 4, 0, Capacitor(1e-20)),
            (:sg, 4, 0, Resistor(100.0))])
        @test maximum(real, hbstability(spectator).poles) < -2.7e9
        @test isnothing(JC.stationarystable(transientproblem(spectator), Float64[]))
        # two nodes without capacitance bridged by 2^40 S, each with -2
        # Ohm and 1 nH to ground: their common mode, which the bridge does
        # not load, grows at 2/1 nH = 2e9 s^-1 beside the bridge's mode
        # 2^40 times faster, beyond the rounding of the conductance
        bridged = transientproblem(Circuit(Any[(:rb, 1, 2, Resistor(2.0^-40)), (:r1, 1, 0, Resistor(-2.0)), (:r2, 2, 0, Resistor(-2.0)),
            (:l1, 1, 0, Inductor(1e-9)), (:l2, 2, 0, Inductor(1e-9)), (:p, 1, 2, Port(1; Z0 = 50.0))]))
        @test screenrefusal(bridged) === :growing
        @test real(only(JC.stationarymodes(bridged, bridged.L)[3])) ≈ 2e9 rtol = 1e-3
        # the same with a bridge of 2^49 S, whose entries of the
        # conductance hold the -1/2 S to ground of each node within four
        # roundings of themselves: the energy test judges the elements,
        # those to ground apart from the bridge, and does not pass it
        twin = transientproblem(Circuit(Any[(:rb, 1, 2, Resistor(2.0^-49)), (:r1, 1, 0, Resistor(-2.0)), (:r2, 2, 0, Resistor(-2.0)),
            (:l1, 1, 0, Inductor(1e-9)), (:l2, 2, 0, Inductor(1e-9)), (:p, 1, 2, Port(1; Z0 = 50.0))]))
        @test !JC.elementssemidefinite(twin.G; rtol = JC.SEMIDEFINITERTOL)
        @test_throws ArgumentError JC.stationarystable(twin, Float64[])
        # and a positive one, the bridge between two loaded nodes, passes
        loaded = transientproblem(Circuit(Any[(:rb, 1, 2, Resistor(2.0^-49)), (:r1, 1, 0, Resistor(2.0)), (:r2, 2, 0, Resistor(2.0)),
            (:l1, 1, 0, Inductor(1e-9)), (:l2, 2, 0, Inductor(1e-9)), (:p, 1, 2, Port(1; Z0 = 50.0))]))
        @test isnothing(JC.stationarystable(loaded, Float64[]))
        # a pair of tanks growing at h w0 = 1192 s^-1 in a double pair, joined by 1e18
        # Ohm to its mirror image decaying at the same rate: the four modes
        # form one cluster whose mean is at the axis, and no circuit within
        # the rounding has the growing pair decaying
        function tankpair(h, base)
            local kt, wt, ct = 4.0, 1e10, 1e-12
            parts = Any[(Symbol(:link, base), base + 1, base + 2, Inductor(1/(kt*ct*wt^2)))]
            for (j, gj) in ((1, 2.0), (2, -2.0))
                local node = base + j
                append!(parts, [(Symbol(:c, node), node, 0, Capacitor(ct)),
                    (Symbol(:l, node), node, 0, Inductor(1/((5 - h*gj + h^2 - kt)*ct*wt^2))),
                    (Symbol(:p, node), node, 0, Port(node; Z0 = 200.0)), (Symbol(:r, node), node, 0, Resistor(1/((gj - 2h)*ct*wt - 1/200)))])
            end
            return parts
        end
        mirror = Circuit([tankpair(2.0^-23, 0); tankpair(-2.0^-23, 2); Any[(:join, 2, 3, Resistor(1e18))]])
        @test screenrefusal(transientproblem(mirror)) === :growing
        @test_throws ArgumentError JC.stationarystable(transientproblem(mirror), Float64[])
        # a rational block c/(s + a) at a = 1e16 s^-1, c/a = 1 + 1e-9, passive
        # within the tolerance of its assessment, across 1 nH and 1 pF grows
        # at +4.5 s^-1, as hbstability resolves: the pencil judges it
        slight = RationalScattering(fill(-1e16, 1, 1), fill(1.0, 1, 1), fill(1e16*(1 + 1e-9), 1, 1), zeros(1, 1); zref = 50.0)
        slightlyactive = Circuit(Any[(:b, 1, slight), (:l, 1, 0, Inductor(1e-9)), (:c, 1, 0, Capacitor(1e-12)), (:p, 1, 0, Port(1; Z0 = 1e12))])
        @test maximum(real, hbstability(slightlyactive; method = DenseSpectrum()).poles) > 0
        @test screenrefusal(transientproblem(slightlyactive)) === :growing
        @test_throws ArgumentError JC.stationarystable(transientproblem(slightlyactive), Float64[])
        # an LC island grounded through 1 TOhm alone and coupled by K = 0.5
        # to the port's inductor decays (closed form: every pole at or left
        # of -1.8e9 s^-1), its common flux an algebraic direction, so its
        # cold output is the vacuum
        island = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:r1, 1, 0, Resistor(100.0)), (:l1, 1, 0, Inductor(2e-9)),
            (:l2, 2, 3, Inductor(2e-9)), (:c2, 2, 3, Capacitor(1e-12)), (:k, :l1, :l2, MutualInductor(0.5)),
            (:rt, 3, 0, Resistor(1e12))])
        Lm = [2e-9 1e-9; 1e-9 2e-9]
        islandpoles = eigvals([zeros(2, 2) I; -inv(Lm) -Diagonal([0.03, 0.0])], [I zeros(2, 2); zeros(2, 2) Diagonal([0.0, 1e-12])])
        @test maximum(real, filter(isfinite, islandpoles)) < -1.8e9
        is = transientsolve(transientproblem(island), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        iplan = transientquantumplan(is, is.times, [2pi*3e9])
        @test transientnoise(is, iplan; frequencies = [2pi*3e9], weights = [2pi/T]).covariance ≈ iplan.vacuum atol = 1e-6
        # a -200 Ohm resistor beside a 50 Ohm port is a stable reflection
        # amplifier (poles -7.5e9 +- 3.07e10i), its resistor an inverted
        # bath, whose output and added noise are the linearized solver's,
        # cold and warm
        amp = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:l, 1, 0, Inductor(1e-9)),
            (:r, 1, 0, Resistor(-200.0))])
        aprob = transientproblem(amp)
        as = transientsolve(aprob, (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        aplan = transientquantumplan(as, as.times, [2pi*3e9])
        for temperature in (0.0, 0.3)
            anoise = transientnoise(as, aplan; frequencies = [2pi*3e9], weights = [2pi/T],
                baths = transientnoisebaths(aprob; temperature))
            hbamp = hblinsolve(2pi*[3e9], amp; keyedarrays = false, returnVout = true, returnCnoise = true, temperature)
            @test anoise.diagnostics.passed
            @test anoise.covariance ≈ quadratures(hbamp.Vout[:, :, 1]) rtol = 1e-6
            @test anoise.addedcovariance ≈ quadratures(hbamp.Cnoise[:, :, 1]) rtol = 1e-6
        end
        @test_throws ArgumentError transientnoise(sol, plan; frequencies = [2pi*2e9], weights = [2pi/T], inputs = plan)
        @test_throws ArgumentError transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [4pi/T], inputs = plan)
        @test_throws ArgumentError transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], method = :other)
        @test_throws ArgumentError transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], baths = transientnoisebaths(transientproblem(hot)))
    end

    @testset "the stationary screen against routes of its own" begin
        # a -60 Ohm resistor at the near end of a 50 Ohm line of 0.1 ns
        # whose far end holds a 1 MOhm port. The reflections at the two
        # ends, (Y0 + g)/(Y0 - g) and (Y0 - Y2)/(Y0 + Y2), multiply a pulse
        # by 11 on every round trip, as a kick in time does, so the
        # circuit grows; the line's characteristic admittance, which the
        # conductance holds on its terminal, does not hide the resistor
        # from the passivity a circuit with lines is judged by, and with
        # +60 Ohm the circuit is accepted
        Z0, tau, g, Y2 = 50.0, 1e-10, 1/60, 1e-6
        roundtrip = (1/Z0 + g)/(1/Z0 - g)*(1/Z0 - Y2)/(1/Z0 + Y2)
        lined = Any[(:t, 1, 2, TransmissionLine(Z0, tau; vp = 1.0)), (:c, 1, 0, Capacitor(1e-15)), (:r, 1, 0, Resistor(-1/g)),
            (:p, 2, 0, Port(1; Z0 = 1/Y2))]
        kick = transientsolve(transientproblem(Circuit(lined); sources = [TransientSource(1, t -> t < 40e-12 ? 1e-12*sinpi(t/40e-12)^2 : 0.0)]),
            (0.0, 1.2e-9); dt = 2e-12)
        v, w = abs.(kick.voltage[1, :]), 100
        @test maximum(v[end - w + 1:end])/maximum(v[end - 2w + 1:end - w]) ≈ roundtrip rtol = 2e-2
        lp = transientproblem(Circuit(lined))
        @test_throws ArgumentError JC.stationarystable(lp, Float64[])
        lq = transientproblem(Circuit([lined[1:2]; (:r, 1, 0, Resistor(1/g)); lined[4:4]]))
        @test isnothing(JC.stationarystable(lq, Float64[]))
        # a -2e16 Ohm resistor behind a 0.8 H inductor grows at R/L =
        # 2.5e16 s^-1, as hbstability finds, beside a cluster whose Schur
        # form LAPACK cannot reorder: that part is not judged, and the
        # growing mode is refused
        fastgrowth = Circuit(Any[(:c, 3, 0, Capacitor(2e-8)), (:rn, 1, 0, Resistor(-2e16)), (:l1, 3, 2, Inductor(0.05)),
            (:l2, 1, 2, Inductor(0.8)), (:r, 2, 0, Resistor(5e-7))])
        @test maximum(real, hbstability(fastgrowth).poles) ≈ 2e16/0.8 rtol = 1e-6
        fp = transientproblem(fastgrowth)
        @test JC.stationarymodes(fp, fp.L)[3] ≈ [2e16/0.8] rtol = 1e-6
        # the test of decay of a restricted pencil: fifteen modes over
        # thirteen orders of magnitude, as an RC network's slow modes far
        # below its fastest node, one of them growing, behind a
        # similarity, whose characteristic polynomial's coefficients do
        # not resolve them at this spread: the growing set is refused,
        # and the decaying one, all of them negated, accepted
        rates = [2e-20, -2.5e-19, -1.1e-16, -3.9e-16, -7.4e-16, -4.3e-13, -5.8e-13, -4.3e-12, -1.3e-11, -1.7e-10, -6e-10,
            -9.4e-10, -2.6e-9, -8.7e-8, -1.3e-7]
        growing, decaying = setprecision(BigFloat, 256) do
            # `V*Diagonal(r)/V` with `V = I + u*transpose(w)`, written out
            # on the inverse `I - u*transpose(w)/d`
            u, w = [BigFloat(cospi(i/7)) for i in 1:15], [BigFloat(cospi(2j/7)) for j in 1:15]
            d = 1 + sum(u[k]*w[k] for k in 1:15)
            function conjugated(r::Vector{BigFloat})
                m = sum(w[k]*r[k]*u[k] for k in 1:15)
                return BigFloat[(i == j)*r[i] + u[i]*w[j]*(r[j] - (r[i] + m)/d) for i in 1:15, j in 1:15]
            end
            conjugated(BigFloat.(rates)), conjugated(BigFloat.(-abs.(rates)))
        end
        @test JC.hurwitzstable(growing; bits = 256, accuracy = exp2(-256)) === false
        @test JC.hurwitzstable(decaying; bits = 256, accuracy = exp2(-256)) === true
        # 8 nH beside -7.8 nH on a node is a negative stiffness `k`,
        # growing at the root of `C s^2 + s/R + k = 0`, 1.6e8 s^-1, as
        # hbstability finds; an inductor of 4e-18 H to an open node,
        # coupled to the first at 1 - 4.4e-9, carries no current, and the
        # energy test of the coupled inductors refuses the part, as it
        # accepts it with -8.2 nH, a positive stiffness
        C, R, k = 1e-14, 50.0, 1/8e-9 - 1/7.8e-9
        growth = (-1/R + sqrt(1/R^2 - 4*C*k))/(2*C)
        hidden(ln) = Circuit(Any[(:c, 1, 0, Capacitor(C)), (:l, 1, 0, Inductor(8e-9)), (:ln, 1, 0, Inductor(ln)), (:p, 1, 0, Port(1; Z0 = R)),
            (:ld, 1, 2, Inductor(4e-18)), (:k, :ld, :l, MutualInductor(-0.9999999955664699))])
        @test maximum(real, hbstability(hidden(-7.8e-9)).poles) ≈ growth rtol = 1e-6
        hp, hq = transientproblem(hidden(-7.8e-9)), transientproblem(hidden(-8.2e-9))
        @test !isnothing(JC.passivereason(hp, hp.L, collect(1:size(hp.L, 1))))
        @test isnothing(JC.passivereason(hq, hq.L, collect(1:size(hq.L, 1))))
        # two coupled inductors in series with no inductive path to
        # ground, so a common shift of the node fluxes is a mode at zero
        # whatever the element values, and a -15 Ohm resistor the 7 Ohm
        # port outweighs: every other mode decays, as hbstability finds,
        # and the mode at zero is exact, not one to judge
        floating = Circuit(Any[(:c1, 1, 0, Capacitor(3.6e-15)), (:c2, 2, 0, Capacitor(3e-11)), (:l4, 2, 1, Inductor(5.3e-11)),
            (:c5, 3, 0, Capacitor(2.5e-11)), (:l7, 3, 2, Inductor(4e-11)), (:p, 1, 0, Port(1; Z0 = 7.0)),
            (:k, :l7, :l4, MutualInductor(-0.99)), (:rt, 2, 3, Resistor(-15.0))])
        @test maximum(real, hbstability(floating).poles) < -1e6
        gp = transientproblem(floating)
        @test norm(gp.L*[1, 1, 1, 0, 0]) <= 1e-12*norm(gp.L)
        gm = JC.stationarymodes(gp, gp.L)
        @test all(isempty, gm[3:4])
        @test count(iszero, gm[1]) == 1
    end

    @testset "scattering blocks as baths" begin
        # a lossy block emits the noise its loss requires, Bosma's
        # I - S S' as the linearized solver has it: a cold attenuator
        # leaves the vacuum the vacuum, a warm one equals its resistive
        # network at the same temperature and has the excess the
        # linearized solver gives it, a cascade at two temperatures
        # likewise, and a lossless block emits nothing
        function pinetwork(S, R)
            Rh = Diagonal(sqrt.(R))
            Y = inv(Rh)*(I - S)*inv(I + S)*inv(Rh)
            return (1/(Y[1, 1] + Y[1, 2]), -1/Y[1, 2], 1/(Y[2, 2] + Y[2, 1]))
        end
        g = 0.6
        S = [0.0 g; g 0.0]
        r1, rs, r2 = pinetwork(S, [50.0, 50.0])
        mk(att) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:att, 1, 2, att),
            (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        res(temp) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)),
            (:r1, 1, 0, Resistor(r1; temperature = temp)), (:rs, 1, 2, Resistor(rs; temperature = temp)),
            (:r2, 2, 0, Resistor(r2; temperature = temp)), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        cold, plan = twoportnoise(mk(ScatteringParameters(S; zref = 50.0)))
        baths = transientnoisebaths(transientproblem(mk(ScatteringParameters(S; zref = 50.0))))
        @test length(baths) == 4 && all(b -> iszero(b.resistance) && length(b.rows) == 2, baths.channels[3:4])
        @test cold.diagnostics.passed
        @test cold.covariance ≈ plan.vacuum rtol=1e-6
        @test cold.commutator ≈ plan.commutator rtol=1e-6
        hb = hblinsolve(2pi*[3e9], mk(ScatteringParameters(S; zref = 50.0)); keyedarrays = false, returnCnoise = true)
        @test cold.gain ≈ quadratures(hb.S[:, :, 1]) rtol=1e-6
        forward, _ = twoportnoise(mk(ScatteringParameters(S; zref = 50.0)); method = :forward)
        @test forward.covariance ≈ cold.covariance rtol=1e-10
        warm, _ = twoportnoise(mk(ScatteringParameters(S; zref = 50.0, noise = ThermalEquilibrium(0.3))))
        network, _ = twoportnoise(res(0.3))
        @test warm.covariance ≈ network.covariance rtol=1e-10
        @test warm.commutator ≈ cold.commutator rtol=1e-10
        hbw = hblinsolve(2pi*[3e9], mk(ScatteringParameters(S; zref = 50.0, noise = ThermalEquilibrium(0.3))); keyedarrays = false, returnCnoise = true)
        @test warm.covariance - cold.covariance ≈ quadratures(hbw.Cnoise[:, :, 1] - hb.Cnoise[:, :, 1]) rtol=1e-6
        cascade(t1, t2) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)),
            (:a1, 1, 2, ScatteringParameters(S; zref = 50.0, noise = ThermalEquilibrium(t1))), (:c2, 2, 0, Capacitor(0.2e-12)),
            (:a2, 2, 3, ScatteringParameters(S; zref = 50.0, noise = ThermalEquilibrium(t2))), (:c3, 3, 0, Capacitor(0.5e-12)),
            (:p2, 3, 0, Port(2; Z0 = 50.0))])
        cw, _ = twoportnoise(cascade(0.3, 4.0))
        cc, _ = twoportnoise(cascade(0.0, 0.0))
        hbc = hblinsolve(2pi*[3e9], cascade(0.3, 4.0); keyedarrays = false, returnCnoise = true)
        hbc0 = hblinsolve(2pi*[3e9], cascade(0.0, 0.0); keyedarrays = false, returnCnoise = true)
        @test cc.covariance ≈ plan.vacuum rtol=1e-6
        @test cw.covariance - cc.covariance ≈ quadratures(hbc.Cnoise[:, :, 1] - hbc0.Cnoise[:, :, 1]) rtol=1e-6
        Sc = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
        circ = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)),
            (:circ, 1, 2, 3, ScatteringParameters(Sc; zref = 50.0)), (:c2, 2, 0, Capacitor(1e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0)),
            (:c3, 3, 0, Capacitor(0.2e-12)), (:p3, 3, 0, Port(3; Z0 = 50.0))])
        @test length(transientnoisebaths(transientproblem(circ))) == 3
        @test_throws ArgumentError transientnoisebaths(transientproblem(mk(ScatteringParameters(S; zref = 50.0, noise = Lossless()))))
        # the pumped amplifier behind a cold 3 dB pad, its port at 0.1 K:
        # its gain, its quantum efficiency and the noise the pad adds
        # against the linearized solver, the signal's and the idler's
        # occupations at the port differing
        ga = 10^(-3/20)
        jpa = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0, termination = MatchedTermination(temperature = 0.1))),
            (:pad, 1, 2, ScatteringParameters([0.0 ga; ga 0.0]; zref = 50.0)),
            (:cc, 2, 3, Capacitor(100e-15)), (:jj, 3, 0, JosephsonJunction(1000e-12)), (:cj, 3, 0, Capacitor(1000e-15))])
        j = pumpednoise(jpa)
        @test j.noise.diagnostics.passed
        @test j.metrics.gain ≈ j.gain rtol=1e-3
        @test j.metrics.QE ≈ j.QE rtol=1e-3
        @test j.noise.addedcovariance ≈ quadratures(fill(j.Cnoise, 1, 1)) rtol=1e-3
    end

    @testset "transmission lines carry the baths' prehistory" begin
        # a line stores the fluctuations that entered it before the start:
        # the stationary response with the lines' wave phasors gives the
        # tangent its prehistory and the adjoint its initial term, so a
        # cold mismatched line between capacitive loads leaves the vacuum
        # the vacuum and has the linearized solver's gain, and a pumped
        # amplifier behind a 60 ohm cable has its gain and quantum
        # efficiency
        n, T, tau = 512, 1e-9, 0.3e-9
        c = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)),
            (:line, 1, 2, TransmissionLine(60.0, tau*3e8; vp = 3e8)), (:c2, 2, 0, Capacitor(0.4e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        sol = transientsolve(transientproblem(c), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        plan = transientquantumplan(sol, sol.times, [2pi*3e9, 2pi*3e9]; ports = [1, 2])
        adjoint = transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan)
        forward = transientnoise(sol, plan; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan, method = :forward)
        hb = hblinsolve(2pi*[3e9], c; keyedarrays = false)
        @test adjoint.diagnostics.passed
        @test adjoint.covariance ≈ plan.vacuum rtol=1e-6
        @test adjoint.commutator ≈ plan.commutator rtol=1e-6
        @test adjoint.gain ≈ quadratures(hb.S[:, :, 1]) rtol=1e-6
        @test forward.covariance ≈ adjoint.covariance rtol=1e-10
        @test forward.gain ≈ adjoint.gain rtol=1e-10
        # behind the cable a transformer perfectly coupled, k = 1, to a
        # warm resistor on a node without capacitance: the passivity the
        # lines need is that of the stiffness on the fluxes the coupling's
        # constraint allows, and the output and the added noise are the
        # linearized solver's
        xf = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cable, 1, 2, TransmissionLine(60.0, tau*3e8; vp = 3e8)),
            (:c1, 2, 0, Capacitor(0.2e-12)), (:l1, 2, 0, Inductor(1e-9)), (:l2, 3, 0, Inductor(4e-9)),
            (:k, :l1, :l2, MutualInductor(1.0)), (:r, 3, 0, Resistor(150.0))])
        xprob = transientproblem(xf)
        xsol = transientsolve(xprob, (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        xplan = transientquantumplan(xsol, xsol.times, [2pi*3e9])
        xnoise = transientnoise(xsol, xplan; frequencies = [2pi*3e9], weights = [2pi/T],
            baths = transientnoisebaths(xprob; temperature = 0.3))
        xhb = hblinsolve(2pi*[3e9], xf; keyedarrays = false, returnVout = true, returnCnoise = true, temperature = 0.3)
        @test xnoise.diagnostics.passed
        @test xnoise.covariance ≈ quadratures(xhb.Vout[:, :, 1]) rtol=1e-6
        @test xnoise.addedcovariance ≈ quadratures(xhb.Cnoise[:, :, 1]) rtol=1e-6
        jpa = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cable, 1, 2, TransmissionLine(60.0, tau*3e8; vp = 3e8)),
            (:cc, 2, 3, Capacitor(100e-15)), (:jj, 3, 0, JosephsonJunction(1000e-12)), (:cj, 3, 0, Capacitor(1000e-15))])
        j = pumpednoise(jpa)
        @test j.noise.diagnostics.passed
        @test j.metrics.gain ≈ j.gain rtol=1e-5
        @test j.metrics.QE ≈ j.QE rtol=1e-5
        # the prehistory's term is accumulated in place, so the noise of
        # the line over every bin of a record allocates about as much at
        # eight times the delay: its histories grow by a few columns of
        # the ports, where a copy per frequency and sample grows with the
        # bins times the delay
        function prehistorybytes(delay)
            m, h = 256, 1e-12
            lc = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)),
                (:line, 1, 2, TransmissionLine(60.0, delay*h*3e8; vp = 3e8)), (:c2, 2, 0, Capacitor(0.4e-12)),
                (:p2, 2, 0, Port(2; Z0 = 50.0))])
            lsol = transientsolve(transientproblem(lc), (0.0, (m - 1)*h); dt = h, record = :phases)
            lplan = transientquantumplan(lsol, lsol.times, [2pi*8/(m*h), 2pi*8/(m*h)]; ports = [1, 2])
            run() = transientnoise(lsol, lplan)
            run()
            return @allocated run()
        end
        @test prehistorybytes(128) < 2*prehistorybytes(16)
        # a matched line restarted with a pulse in flight, which arrives
        # during the record, is no equilibrium and is refused; restarted
        # once the pulse has left it, the record is the vacuum
        h = 2e-12
        matched = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:p2, 2, 0, Port(2; Z0 = 50.0)),
            (:line, 1, 2, TransmissionLine(50.0, 30h; vp = 1.0))])
        pulse = transientproblem(matched; sources = [TransientSource(1, t -> 4h < t < 16h ? 1e-6*sinpi((t - 4h)/12h)^4 : 0.0)])
        quiet = transientproblem(pulse; sources = [TransientSource(1, 0.0)])
        function restarted(t0)
            state = transientstate(transientsolve(pulse, (0.0, t0); dt = h))
            rsol = transientsolve(quiet, (t0, t0 + 63h); dt = h, initialstate = state, record = :phases)
            w = 2pi/(64h)
            return () -> transientnoise(rsol, transientquantumplan(rsol, rsol.times, [w]; ports = [2]); frequencies = [w], weights = [w])
        end
        @test_throws ArgumentError restarted(24h)()
        @test restarted(90h)().covariance ≈ Matrix(0.5I, 2, 2) rtol=1e-9
        # two lines of 32 and 48 steps into one port, opposite pulses in
        # flight at the restart: they cancel in every departure column,
        # but arrive apart and move the record, and are refused
        pair = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:p2, 2, 0, Port(2; Z0 = 50.0)), (:p3, 3, 0, Port(3; Z0 = 50.0)),
            (:l1, 1, 3, TransmissionLine(50.0, 32h; vp = 1.0)), (:l2, 2, 3, TransmissionLine(50.0, 48h; vp = 1.0))])
        bump(t) = 4h < t < 16h ? 1e-6*sinpi((t - 4h)/12h)^4 : 0.0
        driven = transientproblem(pair; sources = [TransientSource(1, bump), TransientSource(2, t -> -bump(t))])
        still = transientproblem(driven; sources = [TransientSource(1, 0.0), TransientSource(2, 0.0)])
        psol = transientsolve(still, (24h, 87h); dt = h, initialstate = transientstate(transientsolve(driven, (0.0, 24h); dt = h)),
            record = :phases)
        @test maximum(abs, psol.voltage[:, 1]) < 1e-12 < maximum(abs, psol.voltage[3, :])
        @test_throws ArgumentError transientnoise(psol, transientquantumplan(psol, psol.times, [2pi/(64h)]; ports = [3]);
            frequencies = [2pi/(64h)], weights = [2pi/(64h)])
    end

    @testset "the stationary operator carries the lines on their own rows" begin
        # the operator's plan lays every term on a fixed pattern; against
        # the terms written out as sparse expressions, at a state and a few
        # frequencies, for lines whose incidence on the states is not the
        # identity: two lines sharing a node, a line behind an RC section,
        # a line whose far reference is a node, and a junction behind a
        # cable, whose stiffness the state sets
        oracle = (sys, x0, w) -> begin
            p = sys.problem
            n = length(p)
            C, G, L, RJ = JC.hostsparse(sys.C), JC.hostsparse(sys.G), JC.hostsparse(sys.L), JC.hostsparse(sys.RJ)
            dphi = JC.derivativeat(JC.hostrelations(sys.relations), RJ*x0)
            F = -w^2 .* C .+ (im*w) .* G .+ L .+ transpose(RJ)*Diagonal(Array(sys.lmolj) .* dphi)*RJ
            JC.blockstates(p) == 0 || (F = F .+ JC.rationalmatrix(p, im*w, sys.Lscale, n))
            isempty(p.lines) && return F
            nl2 = 2length(p.lines)
            E, Linj = JC.hostsparse(sys.linescatter), JC.hostsparse(sys.lineinjection)
            z = [line.Z for line in p.lines for _ in 1:2]
            P = sparse([2l - 1 for l in eachindex(p.lines)], [2l for l in eachindex(p.lines)], [cis(-w*line.delay) for line in p.lines], nl2, nl2)
            P = P + transpose(P)
            return [F  (-Linj*Diagonal(2 ./ sqrt.(z))*P); (-(im*w*JC.phi0) .* Diagonal(1 ./ sqrt.(z))*sparse(transpose(E)))  (I + P)]
        end
        cascade = Circuit(Any[(:p1, 1, 0, Port(1)), (:line1, 1, 2, TransmissionLine(60.0, 10e-12; vp = 1.0)),
            (:line2, 2, 3, TransmissionLine(40.0, 15e-12; vp = 1.0)), (:p2, 3, 0, Port(2))])
        behind = Circuit(Any[(:p1, 1, 0, Port(1)), (:r, 1, 2, Resistor(20.0)), (:c, 2, 0, Capacitor(0.1e-12)),
            (:line, 2, 3, TransmissionLine(50.0, 10e-12; vp = 1.0)), (:p2, 3, 0, Port(2))])
        lifted = Circuit([:p1 => Port(1), :line => TransmissionLine(50.0, 10e-12; vp = 1.0, grounded = false),
                :c => Capacitor(0.2e-12), :p2 => Port(2)],
            [((:p1, 1), (:line, 1, 1)), ((:line, 2, 1), (:p2, 1)), ((:line, 2, 2), (:c, 1)),
             ((:line, 1, 2), (:c, 2), (:p1, 2), (:p2, 2), Ground)])
        jpa = Circuit(Any[(:p1, 1, 0, Port(1)), (:cable, 1, 2, TransmissionLine(60.0, 90e-12; vp = 1.0)),
            (:cc, 2, 3, Capacitor(100e-15)), (:jj, 3, 0, JosephsonJunction(1000e-12)), (:cj, 3, 0, Capacitor(1000e-15))])
        for c in (cascade, behind, lifted, jpa)
            sys = JC.transientsystem(transientproblem(c), 2e-12, LobattoIIIA(), JC.CPU(), JC.transientfactorization(JC.CPU()))
            x0 = 0.3 .* sin.(1:length(sys.problem))
            op = JC.stationarystate!(JC.stationaryoperator(sys), x0)
            for f in (1e9, 3e9, 7e9)
                JC.stationaryfactor!(op, 2pi*f)
                @test op.F ≈ oracle(sys, x0, 2pi*f) rtol=1e-12
            end
            # the values a device assembles for a batch of the frequencies,
            # the same kernel run on the host's backend, in the row major
            # order of the device matrix
            ds = JC.devicestationary(sys, 3, typemax(Int))
            ws = 2pi .* [1e9, 3e9, 7e9]
            vals = zeros(ComplexF64, length(ds.cap), 3)
            JC.stationaryvalueskernel!(JC.CPU(), 64)(vals, ds.base, ds.cap, ds.cond, ds.dcoef, ds.ddelay, ds.jptr, ds.jjunction,
                ds.jcoef, JC.stationaryslopes(ds, sys, x0), ws; ndrange = size(vals))
            perm = JC.cscvaluepermutation(op.F)
            for (k, w) in enumerate(ws)
                JC.stationaryfactor!(op, w)
                @test vals[:, k] ≈ nonzeros(op.F)[perm] rtol=1e-12
            end
        end
        # cold and passive, each leaves the vacuum the vacuum and has the
        # linearized solver's gain; the forward method, whose prehistory
        # of each port covers its own line's reads alone, two lines of
        # different delays in the cascade, agrees with the adjoint
        n, T = 256, 0.5e-9
        for c in (cascade, behind, lifted)
            sol = transientsolve(transientproblem(c), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
            plan = transientquantumplan(sol, sol.times, [2pi*4e9, 2pi*4e9]; ports = [1, 2])
            noise = transientnoise(sol, plan; frequencies = [2pi*4e9], weights = [2pi/T], inputs = plan)
            hb = hblinsolve(2pi*[4e9], c; keyedarrays = false)
            @test noise.diagnostics.passed
            @test noise.covariance ≈ plan.vacuum rtol=1e-6
            @test noise.gain ≈ quadratures(hb.S[:, :, 1]) rtol=1e-6
            forward = transientnoise(sol, plan; frequencies = [2pi*4e9], weights = [2pi/T], inputs = plan, method = :forward)
            @test forward.covariance ≈ noise.covariance rtol=1e-10
            @test forward.gain ≈ noise.gain rtol=1e-10
        end
    end

    @testset "the stationary operator is refactorized in place" begin
        # at every frequency of a bath: less than a copy of its values
        c, defs = testchaincircuit(32)
        sys = JC.transientsystem(transientproblem(c, defs), 2e-12, LobattoIIIA(), JC.CPU(), JC.transientfactorization(JC.CPU()))
        op = JC.stationarystate!(JC.stationaryoperator(sys), zeros(length(sys.problem)))
        refactorbytes(op, 2pi*1e9); refactorbytes(op, 2pi*2e9)
        @test refactorbytes(op, 2pi*3e9) < sizeof(nonzeros(op.F))
    end

    @testset "the tiles of a batch's conditions" begin
        # the noise of a batch tiled by the memory, or across the threads
        # of the session, equals the noise of the whole batch condition
        # by condition, on both methods: a budget of a few bytes makes
        # every condition a tile of its own, each on its own task
        c = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)),
            (:line, 1, 2, TransmissionLine(60.0, 0.09)), (:jj, 2, 0, JosephsonJunction(1000e-12)), (:cj, 2, 0, Capacitor(1000e-15)),
            (:p2, 2, 0, Port(2; Z0 = 50.0))])
        # the tiles within a budget, two baths, two objectives and two
        # frequencies on four workers: each worker's sums, initial terms,
        # scratch and amplitudes take 1368 bytes a frequency on the host,
        # and its buffer of 64 columns with their quadratures 2048 more;
        # the largest tile of conditions which holds every frequency on
        # its workers, else one condition with the frequencies that fit,
        # and none below one condition at one frequency
        tiles(budget) = JC.noisetiling(budget, 2, 2, 64, 2, 4, true, c -> min(c, 4), false)
        @test (tiles(4784).ctile, tiles(4784).nft, tiles(4784).workers, tiles(4784).bytes) == (1, 2, 1, 4784)
        @test (tiles(9568).ctile, tiles(9568).nft, tiles(9568).workers) == (2, 2, 2)
        @test (tiles(4783).ctile, tiles(4783).nft, tiles(3416).nft, tiles(3415).nft, tiles(1).least) == (1, 1, 1, 0, 3416)
        n, T, fp = 256, 1e-9, 4.75e9
        base = transientproblem(c; sources = [TransientSource(1, t -> 0.0)])
        ramp(t) = t <= 0 ? 0.0 : t >= 0.4e-9 ? 1.0 : (1 - cospi(t/0.4e-9))/2
        problems = [transientproblem(base; sources = [TransientSource(1, let ip = ip; t -> 2ip*ramp(t)*cospi(2fp*t); end)]) for ip in (0.0, 1e-9, 2e-9)]
        batch = transientsolve(problems, (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
        plan = transientquantumplan(batch, batch.times, [2pi*3/T]; ports = [2])
        args = (; frequencies = 2pi .* [2/T, 3/T, 4/T], weights = fill(2pi/T, 3), inputs = plan)
        whole = transientnoise(batch, plan; args...)
        wholeforward = transientnoise(batch, plan; args..., method = :forward)
        # the smallest tile, one condition at one frequency, and a byte
        # less refused
        least = JC.noisetiling(1, 2, 2, 256, 3, 3, true, c -> 1, false).least
        tiled = transientnoise(batch, plan; args..., memorybudget = least)
        @test_throws ArgumentError transientnoise(batch, plan; args..., memorybudget = least - 1)
        @test flatapprox(tiled.covariance, whole.covariance; rtol = 1e-10)
        @test flatapprox(tiled.gain, whole.gain; rtol = 1e-10)
        # the forward method holds every direction at once, and refuses
        # them beyond the budget, at its count of their bytes: twelve
        # directions, of two port baths at three frequencies in two
        # quadratures, over three conditions of two nodes, a junction and
        # a line's two waves with their prehistory, the line's delay in
        # steps and six more, and one port's two quadratures on the 256
        # recorded times, by the workers of the conditions' chunks
        chunks = JC.conditionchunks(JC.CPU(), 3)
        need = JC.forwardnoisebytes(12, 256, 3, JC.queueworkers(JC.CPU(), length(chunks)), maximum(length, chunks),
            2, 1, 2, ceil(Int, 0.09/JC.speed_of_light/(T/n)) + 6, 0, 2, false)
        @test_throws ArgumentError transientnoise(batch, plan; args..., method = :forward, memorybudget = need - 1)
        @test transientnoise(batch, plan; args..., method = :forward, memorybudget = need).covariance ==
            wholeforward.covariance
        @test flatapprox(wholeforward.covariance, whole.covariance; rtol = 1e-8)
        for j in 1:3
            @test transientnoise(batch[j], plan; args...).covariance ≈ whole.covariance[:, :, j] rtol=1e-10
        end
        # the pulsed gain of the batch, tiled across the threads, equals
        # the members' own
        pulsed = transientgain(batch, plan, plan)
        for j in 1:3
            @test pulsed[:, :, j] ≈ transientgain(batch[j], plan, plan) rtol=1e-10
        end
        # a reuse keeps the workers' reuses, and every worker its
        # workspaces and replay steppers, across the noise and the gain of
        # a checkpointed batch, the last tile a different size
        cps = transientsolve(problems, (0.0, T*(n - 1)/n); dt = T/n, record = :checkpoints, checkpointevery = 32)
        reuse = TransientReuse()
        n1 = transientnoise(cps, plan; args..., reuse)
        g1 = transientgain(cps, plan, plan; reuse)
        workers = [reuse; reuse.children]
        kept = [(w.adjoint, w.tangent, isnothing(w.adjoint) ? nothing : only(w.adjoint).replay,
            isnothing(w.tangent) ? nothing : only(w.tangent).replay) for w in workers]
        @test length(workers) == length(JC.conditionschedule(JC.CPU(), 3, 3)[1][2])
        n2 = transientnoise(cps, plan; args..., reuse)
        g2 = transientgain(cps, plan, plan; reuse)
        @test [reuse; reuse.children] == workers
        @test all(((w, k),) -> w.adjoint === k[1] && w.tangent === k[2] && only(w.adjoint).replay === k[3] && only(w.tangent).replay === k[4],
            zip(workers, kept))
        @test n2.covariance == n1.covariance && g2 == g1
        @test flatapprox(n1.covariance, whole.covariance; rtol = 1e-6)
    end

    @testset "rational blocks emit the noise of their loss at every frequency" begin
        # a lossless rational block, the series inductor, has the noise
        # of the explicit inductor and adds no channel of its own; a lossy
        # one carries its ports as correlated channels with Bosma's
        # covariance at each frequency, leaves the vacuum the vacuum when
        # cold, has the linearized solver's gain and, warm, its excess;
        # forward and adjoint agree, and the amplifier behind it has the
        # gain and quantum efficiency of harmonic balance
        n, T = 512, 1e-9
        R0, L = 50.0, 2e-9
        a = 2R0/L
        u = [1.0, -1.0]
        ind = RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
        al = 2pi*2e9
        lossy(noise) = RationalScattering(-al .* Matrix(1.0I, 2, 2), al .* Matrix(1.0I, 2, 2), 0.8 .* [0.0 1.0; 1.0 0.0], zeros(2, 2); zref = 50.0, noise)
        mk(b) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:b, 1, 2, b), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        explicit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:l, 1, 2, Inductor(L)), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        ni, plan = twoportnoise(mk(ind))
        ne, _ = twoportnoise(explicit)
        @test ni.covariance ≈ ne.covariance rtol=1e-10
        @test ni.gain ≈ ne.gain rtol=1e-10
        @test length(transientnoisebaths(transientproblem(mk(ind)))) == 4
        @test_throws ArgumentError transientnoisebaths(transientproblem(mk(lossy(Lossless()))))
        @test length(transientnoisebaths(transientproblem(mk(RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0, noise = Lossless()))))) == 2
        nl, _ = twoportnoise(mk(lossy(Passive())))
        hb = hblinsolve(2pi*[3e9], mk(lossy(Passive())); keyedarrays = false, returnCnoise = true)
        @test nl.diagnostics.passed
        @test nl.covariance ≈ plan.vacuum rtol=1e-6
        @test nl.commutator ≈ plan.commutator rtol=1e-6
        @test nl.gain ≈ quadratures(hb.S[:, :, 1]) rtol=1e-6
        nf, _ = twoportnoise(mk(lossy(Passive())); method = :forward)
        @test nf.covariance ≈ nl.covariance rtol=1e-10
        @test nf.gain ≈ nl.gain rtol=1e-10
        nw, _ = twoportnoise(mk(lossy(ThermalEquilibrium(0.3))))
        hbw = hblinsolve(2pi*[3e9], mk(lossy(ThermalEquilibrium(0.3))); keyedarrays = false, returnCnoise = true)
        @test nw.covariance - nl.covariance ≈ quadratures(hbw.Cnoise[:, :, 1] - hb.Cnoise[:, :, 1]) rtol=1e-6
        # the loss matrix `I - S S'` of that block is a scalar, which hides
        # the sign of the sine quadrature in the group's correction; a
        # feedthrough of opposite signs at the two ports gives a loss
        # matrix with imaginary off-diagonal entries, which does not
        mixed(noise) = RationalScattering(-al .* Matrix(1.0I, 2, 2), al .* Matrix(1.0I, 2, 2), 0.6 .* [0.0 1.0; 1.0 0.0], [0.3 0.0; 0.0 -0.3]; zref = 50.0, noise)
        _, K = JosephsonCircuits.groupcovariance(transientnoisebaths(transientproblem(mk(mixed(Passive())))), (channels = 3:4, block = 1), 2pi*3e9)
        @test abs(imag(K[1, 2])) > 0.1
        nm, _ = twoportnoise(mk(mixed(Passive())))
        @test nm.diagnostics.passed
        @test nm.covariance ≈ plan.vacuum rtol=1e-6
        nmw, _ = twoportnoise(mk(mixed(ThermalEquilibrium(0.3))))
        hbm = hblinsolve(2pi*[3e9], mk(mixed(Passive())); keyedarrays = false, returnCnoise = true)
        hbmw = hblinsolve(2pi*[3e9], mk(mixed(ThermalEquilibrium(0.3))); keyedarrays = false, returnCnoise = true)
        @test nmw.covariance - nm.covariance ≈ quadratures(hbmw.Cnoise[:, :, 1] - hbm.Cnoise[:, :, 1]) rtol=1e-6
        # Nothing is inferred about a rational block's loss: a notch of
        # relative width 1e-6 at 3 GHz, an all pass elsewhere to a part in
        # 1e12, keeps its channels and, warm, emits the noise of its loss
        # at the notch as the linearized solver has it; its groups are
        # contracted directly with their covariance, so the small loss is
        # not the difference of two large terms; and a declaration of
        # Lossless() on it is refused, while the inductor block's holds
        wn, eps = 2pi*3e9, 1e-6
        Ann = wn .* [0.0 1.0; -1.0 -2eps]
        Cnn = [0.0 -2eps]
        notch(noise) = RationalScattering([Ann zeros(2, 1); wn .* Cnn fill(-10wn, 1, 1)], wn .* [0.0; 1.0; 1.0;;], [Cnn fill(-20.0, 1, 1)], ones(1, 1);
            zref = 50.0, noise)
        one(b) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:b, 1, b)])
        function noiseone(c)
            sol = transientsolve(transientproblem(c), (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
            plan1 = transientquantumplan(sol, sol.times, [2pi*3e9]; ports = [1])
            return transientnoise(sol, plan1; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan1), plan1
        end
        @test length(transientnoisebaths(transientproblem(one(notch(Passive()))))) == 2
        ncold, plan1 = noiseone(one(notch(Passive())))
        nwarm, _ = noiseone(one(notch(ThermalEquilibrium(0.3))))
        @test ncold.covariance ≈ plan1.vacuum rtol=1e-6
        hcold = hblinsolve(2pi*[3e9], one(notch(Passive())); keyedarrays = false, returnCnoise = true)
        hwarm = hblinsolve(2pi*[3e9], one(notch(ThermalEquilibrium(0.3))); keyedarrays = false, returnCnoise = true)
        Sn = zeros(ComplexF64, 1, 1, 1)
        JosephsonCircuits.evaluateprovider!(Sn, notch(Passive()).provider, [wn])
        @test abs(Sn[1, 1, 1]) < 1e-3
        excess = real(hwarm.Cnoise[1, 1, 1] - hcold.Cnoise[1, 1, 1])
        @test excess > 0.1
        @test nwarm.covariance - ncold.covariance ≈ excess .* Matrix(1.0I, 2, 2) rtol=1e-5
        @test_throws ArgumentError notch(Lossless())
        @test RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0, noise = Lossless()) isa ScatteringParameters
        jpa = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:b, 1, 2, lossy(Passive())), (:cc, 2, 3, Capacitor(100e-15)),
            (:jj, 3, 0, JosephsonJunction(1000e-12)), (:cj, 3, 0, Capacitor(1000e-15))])
        j = pumpednoise(jpa)
        @test j.noise.diagnostics.passed
        @test j.metrics.gain ≈ j.gain rtol=1e-5
        @test j.metrics.QE ≈ j.QE rtol=1e-5
    end

    @testset "an equilibrium with a direct current on a line or in a block" begin
        # the noise needs a classical equilibrium at the start, and the
        # check reads the whole of it: a matched line carrying a direct
        # current, and a rational block at rest under a bias, are
        # equilibria (the check once left out the lines' forcing and the
        # blocks' resting waves and refused them); a line whose waves are
        # not the bias's, or a block whose states are not at rest, is not
        n, T = 512, 1e-9
        dt = T/n
        line = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(50.0, 10.5e-12; vp = 1.0)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        dc = transientproblem(line; sources = [TransientSource(1, 1e-6)])
        biased = transientstate(dc; voltage = [25e-6, 25e-6], linecurrents = [0.5e-6])
        ds = transientsolve(dc, (0.0, T*(n - 1)/n); dt, record = :phases, initialstate = biased, rtol = 1e-12, atol = 1e-13)
        @test maximum(abs.(ds.voltage .- 25e-6)) < 1e-15
        plan = transientquantumplan(ds, ds.times, [2pi*3e9, 2pi*3e9]; ports = [1, 2])
        nd = transientnoise(ds, plan; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan)
        @test nd.covariance ≈ plan.vacuum rtol=1e-6
        @test_throws ArgumentError transientnoise(transientsolve(dc, (0.0, T*(n - 1)/n); dt, record = :phases,
            initialstate = transientstate(dc; voltage = [25e-6, 25e-6], linecurrents = [0.0])), plan; frequencies = [2pi*3e9], weights = [2pi/T])
        al = 2pi*2e9
        lossy = RationalScattering(-al .* Matrix(1.0I, 2, 2), al .* Matrix(1.0I, 2, 2), 0.6 .* [0.0 1.0; 1.0 0.0], [0.3 0.0; 0.0 -0.3]; zref = 50.0)
        blockc = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:b, 1, 2, lossy), (:c2, 2, 0, Capacitor(0.3e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        bdc = transientproblem(blockc; sources = [TransientSource(1, 1e-6)])
        # the bias's node voltages from a long settle, then the rest state
        settled = transientsolve(bdc, (0.0, 20e-9); dt = 2e-12)
        vb = settled.voltage[:, end]
        rest = transientstate(bdc; voltage = vb)
        bs = transientsolve(bdc, (0.0, T*(n - 1)/n); dt, record = :phases, initialstate = rest, rtol = 1e-12, atol = 1e-13)
        @test maximum(abs.(bs.voltage .- vb)) < 1e-6*maximum(abs, vb)
        nb = transientnoise(bs, plan; frequencies = [2pi*3e9], weights = [2pi/T], inputs = plan)
        @test nb.covariance ≈ plan.vacuum rtol=1e-6
        moved = TransientState(rest.flux, rest.rate, rest.waves, rest.wavesdt, rest.blockstates .* 0.5)
        @test_throws ArgumentError transientnoise(transientsolve(bdc, (0.0, T*(n - 1)/n); dt, record = :phases,
            initialstate = moved), plan; frequencies = [2pi*3e9], weights = [2pi/T])
        # a 1 nA junction at phase 0.4 without the current that holds it
        # there is not at rest, whatever stands beside it that nothing
        # couples to it, here a 1 mA bias on an LC at its own equilibrium;
        # held by a source of sin(0.4) nA it is, alone and beside it
        function junctionat(held, spectator)
            Ic = 1e-9
            parts = Any[(:p, 1, 0, Port(1; Z0 = 1e4)), (:j, 1, 0, JosephsonJunction(JC.phi0/Ic)), (:c, 1, 0, Capacitor(1e-12))]
            held && push!(parts, (:ih, 0, 1, CurrentSource(sin(0.4)*Ic)))
            spectator && append!(parts, Any[(:lb, 2, 0, Inductor(1e-9)), (:cb, 2, 0, Capacitor(1e-12)), (:ib, 0, 2, CurrentSource(1e-3))])
            jp = transientproblem(Circuit(parts))
            js = transientsolve(jp, (0.0, 127e-12); dt = 1e-12, record = :phases,
                initialstate = transientstate(jp; flux = spectator ? [0.4JC.phi0, 1e-12] : [0.4JC.phi0]))
            jplan = transientquantumplan(js, js.times, [2pi/128e-12]; ports = [1])
            return () -> transientnoise(js, jplan; frequencies = [2pi/128e-12], weights = [2pi/128e-12])
        end
        for spectator in (false, true)
            @test_throws ArgumentError junctionat(false, spectator)()
            @test junctionat(true, spectator)().diagnostics.passed
        end
        # 1 pF at 1 uV behind a 10 kOhm port discharges at 100 pA, which
        # the trajectory resolves, whatever stands beside it: a
        # disconnected 1 pH tank, which sets the inductance scale to 1 pH,
        # driven only after the start, leaves it refused even at an atol
        # of 1e-6, as alone; at 0 V it is at rest
        function discharging(V)
            dp = transientproblem(Circuit(Any[(:p, 1, 0, Port(1; Z0 = 1e4)), (:c, 1, 0, Capacitor(1e-12)),
                (:l, 2, 0, Inductor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:q, 2, 0, Port(2; Z0 = 50.0))]);
                sources = [TransientSource(2, t -> t <= 0 ? 0.0 : 1e-3*sin(1e10*t))])
            ds = transientsolve(dp, (0.0, 15e-10); dt = 1e-10, record = :phases, initialstate = transientstate(dp; voltage = [V, 0.0]),
                atol = 1e-6)
            dplan = transientquantumplan(ds, ds.times, [2pi/16e-10]; ports = [1])
            return () -> transientnoise(ds, dplan; frequencies = [2pi/16e-10], weights = [2pi/16e-10])
        end
        @test_throws ArgumentError discharging(1e-6)()
        @test discharging(0.0)().diagnostics.passed
        # a direct current which an inductor or a junction holds, settled
        # by a solve and restarted from the state the solve left: the rate
        # the solve leaves on the flux, which grows with the bias, is
        # within the tolerance of the state over a step, so the restart is
        # at rest and its cold port leaves the vacuum; so is the block's
        # under its bias, the rates of whose port currents a solve does
        # not carry
        function restarted(element, Ib)
            rp = transientproblem(Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:e, 1, 0, element)]);
                sources = [TransientSource(1, Ib)])
            left = transientstate(transientsolve(rp, (0.0, 2e-9); dt = 1e-12))
            rs = transientsolve(rp, (2e-9, 2e-9 + 63e-12); dt = 1e-12, record = :phases, initialstate = left)
            rplan = transientquantumplan(rs, rs.times, [2pi/64e-12]; ports = [1])
            return transientnoise(rs, rplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test restarted(Inductor(1e-9), 1e-3).covariance ≈ Matrix(0.5I, 2, 2) rtol=1e-6
        @test restarted(JosephsonJunction(1e-9), 0.5*LjtoIc(1e-9)).covariance ≈ Matrix(0.5I, 2, 2) rtol=1e-6
        br = transientsolve(bdc, (20e-9, 20e-9 + 63*2e-12); dt = 2e-12, record = :phases, initialstate = transientstate(settled))
        bplan = transientquantumplan(br, br.times, [2pi/128e-12, 2pi/128e-12]; ports = [1, 2])
        @test transientnoise(br, bplan; frequencies = [2pi/128e-12], weights = [2pi/128e-12]).covariance ≈ bplan.vacuum rtol=1e-6
        # the rest flux of 1 mA in 1 nH between two nodes which only
        # capacitors tie to ground, held by a source across it, its
        # difference moving at four times that tolerance, is not at rest
        # at a common 10 V, which the inductor does not read, and at rest
        # it is
        function restflux(k)
            mp = transientproblem(Circuit(Any[(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
                (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:l, 1, 2, Inductor(1e-9)), (:i, 1, 2, CurrentSource(-1e-3))]))
            ms = transientsolve(mp, (0.0, 63e-12); dt = 1e-12, record = :phases, initialstate = transientstate(mp; flux = [1e-12, 0.0, 0.0],
                voltage = [10.0 + k*(1e-10*JC.phi0 + 1e-6*1e-12)/1e-12, 10.0, 0.0]))
            mplan = transientquantumplan(ms, ms.times, [2pi/64e-12])
            return () -> transientnoise(ms, mplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError restflux(4.0)()
        @test restflux(0.0)().diagnostics.passed
        # a junction holds its phase within one period: biased at twice its
        # critical current and taken at pi/2 a million turns on, where the
        # port carries the excess and the drift balances, it runs at 5e10
        # rad/s and is not at rest, and at half its critical current, at
        # rest there, it is
        function turned(ratio, phase, V)
            tp = transientproblem(Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(10e-15)),
                (:j, 1, 0, JosephsonJunction(1e-9))]); sources = [TransientSource(1, ratio*LjtoIc(1e-9))])
            ts = transientsolve(tp, (0.0, 63e-12); dt = 1e-12, record = :phases,
                initialstate = transientstate(tp; flux = [(phase + 2pi*1e6)*JC.phi0], voltage = [V]))
            tplan = transientquantumplan(ts, ts.times, [2pi/64e-12])
            return () -> transientnoise(ts, tplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError turned(2.0, pi/2, 50.0*LjtoIc(1e-9))()
        @test turned(0.5, asin(0.5), 0.0)().diagnostics.passed
        # a junction without bias a million turns on rests at the double
        # nearest to them, whose sine is the rounding of that flux: the
        # current it leaves is that rounding through the junction's
        # stiffness, no drift, and a microradian off its rest is one
        function wound(off)
            wp = transientproblem(Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), (:c, 1, 0, Capacitor(1e-12)), (:j, 1, 0, JosephsonJunction(1e-9))]))
            ws = transientsolve(wp, (0.0, 63e-12); dt = 1e-12, record = :phases, atol = 1e-14,
                initialstate = transientstate(wp; flux = [(2pi*1e6 + off)*JC.phi0]))
            wplan = transientquantumplan(ws, ws.times, [2pi/64e-12])
            return () -> transientnoise(ws, wplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test wound(0.0)().diagnostics.passed
        @test_throws ArgumentError wound(1e-6)()
        # a state a solve settles to is at rest: a junction ten thousand
        # turns on moves by the rounding of its flux a step, and a
        # scattering block rung down to 1e-25 by that of its states
        function atrest(elements, drive, T, flux = nothing)
            sp = transientproblem(Circuit(Any[(:p, 1, 0, Port(1; Z0 = 50.0)), elements...]); sources = [TransientSource(1, drive)])
            start = isnothing(flux) ? transientstate(sp) : transientstate(sp; flux)
            st = transientstate(transientsolve(sp, (0.0, T); dt = 1e-12, atol = 1e-12, record = :phases, initialstate = start))
            sys = JC.transientsystem(sp, 1e-12, LobattoIIIA(), JC.CPU(), JC.KLUFactorization())
            return (; kw...) -> isnothing(JC.transientstationary(sys, [sp], st.flux, st.rate, nothing, st.blockstates, T; atol = 1e-12, kw...))
        end
        turns = atrest(Any[(:c, 1, 0, Capacitor(10e-15)), (:j, 1, 0, JosephsonJunction(1e-9))], t -> 0.0, 4e-9, [(2pi*1e4 + 0.1)*JC.phi0])
        @test turns()
        @test_throws ArgumentError turns(fluxrounding = 0.0)
        pole = RationalScattering(fill(-1e10, 1, 1), fill(1e5, 1, 1), fill(4e4, 1, 1), fill(0.1, 1, 1); zref = 50.0)
        @test atrest(Any[(:c, 1, 0, Capacitor(0.3e-12)), (:b, 1, pole)], t -> t < 1e-9 ? 1e-9 : 0.0, 3e-9)()
        # a junction between two nodes which only capacitors tie to ground
        # reads their difference: on a common flux of 1e6 rad and a
        # common 1 mV, which enter no equation, its phase moving at 800
        # rad/s, eight times the tolerance of its two nodes, is not at
        # rest, and without that motion it is
        function floating(rate)
            fp = transientproblem(Circuit(Any[(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
                (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:j, 1, 2, JosephsonJunction(1e-9))]))
            fs = transientsolve(fp, (0.0, 63e-12); dt = 1e-12, record = :phases,
                initialstate = transientstate(fp; flux = [1e6*JC.phi0, 1e6*JC.phi0, 0.0], voltage = [1e-3 + rate*JC.phi0, 1e-3, 0.0]))
            fplan = transientquantumplan(fs, fs.times, [2pi/64e-12])
            return () -> transientnoise(fs, fplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError floating(800.0)()
        @test floating(0.0)().diagnostics.passed
        # an inductor between two such nodes carries the current of the
        # difference of their fluxes: 1 rad of it in 1 nH, 330 nA which
        # nothing balances, is no equilibrium on a common flux of 1e6 rad
        # either, nor with 1 H from one node to ground, and the common
        # flux alone is
        function offset(difference, extra = [])
            op = transientproblem(Circuit(vcat(Any[(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
                (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:l, 1, 2, Inductor(1e-9))], extra)))
            os = transientsolve(op, (0.0, 63e-12); dt = 1e-12, record = :phases,
                initialstate = transientstate(op; flux = [(1e6 + difference)*JC.phi0, 1e6*JC.phi0, 0.0]))
            oplan = transientquantumplan(os, os.times, [2pi/64e-12])
            return () -> transientnoise(os, oplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError offset(1.0)()
        @test offset(0.0)().diagnostics.passed
        @test_throws ArgumentError offset(1.0, Any[(:lg, 1, 0, Inductor(1.0))])()
        # nor does a conductance read the voltage both of its nodes sit
        # at: 1 uV across 1 kOhm between the two nodes, 1 nA which nothing
        # balances, is no equilibrium at a common 1 V either, and the
        # common voltage alone is, nor with 1 TOhm from one node to
        # ground; nor at a common 10 V with a block of about 100 kOhm
        # across the two nodes beside it, whose port current is no part of
        # the nodes' common rate
        function common(difference, level = 1.0, extra = [])
            cp = transientproblem(Circuit(vcat(Any[(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
                (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:r, 1, 2, Resistor(1e3))], extra)))
            cs = transientsolve(cp, (0.0, 63e-12); dt = 1e-12, record = :phases,
                initialstate = transientstate(cp; voltage = [level + difference, level, 0.0]))
            cplan = transientquantumplan(cs, cs.times, [2pi/64e-12])
            return () -> transientnoise(cs, cplan; frequencies = [2pi/64e-12], weights = [2pi/64e-12])
        end
        @test_throws ArgumentError common(1e-6)()
        @test common(0.0)().diagnostics.passed
        @test_throws ArgumentError common(1e-6, 1.0, Any[(:rg, 1, 0, Resistor(1e12))])()
        across = Any[(:a, 1, 2, ScatteringParameters(fill(0.999, 1, 1); zref = 50.0, grounded = false))]
        @test_throws ArgumentError common(1e-6, 10.0, across)()
        @test common(0.0, 10.0, across)().diagnostics.passed
    end

    @testset "a block's port with both terminals on ground" begin
        # a series resistor as a two port, its second port shorted to
        # ground: the resistor to ground, its waves and its noise
        y = 1/2
        series = ScatteringParameters([1 2y; 2y 1] ./ (1 + 2y); zref = 50.0, grounded = false, noise = Passive())
        function grounded(element)
            p = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-13)), element]);
                sources = [TransientSource(1, 0.0)])
            driven = transientproblem(p; sources = [TransientSource(1, t -> 1e-7*sinpi(1e10*t))])
            s = transientsolve(p, (0.0, 63e-12); dt = 1e-12, record = :phases)
            noise = transientnoise(s, transientquantumplan(s, s.times, [2pi/64e-12]); frequencies = [2pi/64e-12], weights = [2pi/64e-12])
            return transientsolve(driven, (0.0, 63e-12); dt = 1e-12).outgoing, noise.covariance
        end
        waves, covariance = grounded((:b, 1, 0, 0, 0, series))
        wavesr, covariancer = grounded((:r, 1, 0, Resistor(100.0)))
        @test maximum(abs, wavesr) > 0
        @test waves ≈ wavesr rtol = 1e-10
        @test covariance ≈ covariancer rtol = 1e-8
    end

    @testset "a fitted block has the noise of the circuit it was fitted to" begin
        # the RLC two-port's data carries the temperature of its resistor
        # as the block's noise model: fitted, the block leaves the vacuum
        # the vacuum when cold and has the explicit warm resistor's excess
        # in time as in the linearized solver
        rlc(R) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:l1, 1, 2, Inductor(1.5e-9)), (:c, 2, 0, Capacitor(0.6e-12)),
            (:r, 2, 0, R), (:l2, 2, 3, Inductor(1.0e-9)), (:p2, 3, 0, Port(2; Z0 = 50.0))])
        fs = collect(range(0.2e9, 12e9; length = 240))
        hb = hblinsolve(2pi .* fs, rlc(Resistor(120.0)); keyedarrays = false)
        fitted(noise) = RationalScattering(ScatteringParameters((2pi .* fs, hb.S); nports = 2, zref = 50.0, noise), 4)
        mk(b) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:b, 1, 2, b), (:c2, 2, 0, Capacitor(0.3e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        explicit(T) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:l1, 1, 4, Inductor(1.5e-9)),
            (:c, 4, 0, Capacitor(0.6e-12)), (:r, 4, 0, Resistor(120.0; temperature = T)), (:l2, 4, 2, Inductor(1.0e-9)),
            (:c2, 2, 0, Capacitor(0.3e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        nc, plan = twoportnoise(mk(fitted(Passive())))
        @test nc.diagnostics.passed
        @test nc.covariance ≈ plan.vacuum rtol=1e-6
        @test nc.gain ≈ quadratures(hblinsolve(2pi*[3e9], explicit(0.0); keyedarrays = false).S[:, :, 1]) rtol=1e-6
        nw, _ = twoportnoise(mk(fitted(ThermalEquilibrium(0.3))))
        ec, _ = twoportnoise(explicit(0.0))
        ew, _ = twoportnoise(explicit(0.3))
        @test nw.covariance - nc.covariance ≈ ew.covariance - ec.covariance rtol=1e-6
        hbc = hblinsolve(2pi*[3e9], explicit(0.0); keyedarrays = false, returnCnoise = true)
        hbw = hblinsolve(2pi*[3e9], explicit(0.3); keyedarrays = false, returnCnoise = true)
        @test nw.covariance - nc.covariance ≈ quadratures(hbw.Cnoise[:, :, 1] - hbc.Cnoise[:, :, 1]) rtol=1e-6
    end

    @testset "a composed front end: lines, a warm fitted block and a pumped junction" begin
        # the composition the blocks and lines are for: a mismatched line,
        # a lossy block fitted from data at its own temperature, a second
        # mismatched line, and a pumped junction, driven by the pump's
        # rise; the stationary gain and quantum efficiency, with the warm
        # block's excess, are harmonic balance's
        fs = collect(range(0.2e9, 12e9; length = 240))
        rlc = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:l1, 1, 2, Inductor(1.5e-9)), (:c, 2, 0, Capacitor(0.6e-12)),
            (:r, 2, 0, Resistor(120.0)), (:l2, 2, 3, Inductor(1.0e-9)), (:p2, 3, 0, Port(2; Z0 = 50.0))])
        data = ScatteringParameters((2pi .* fs, hblinsolve(2pi .* fs, rlc; keyedarrays = false).S); nports = 2, zref = 50.0,
            noise = ThermalEquilibrium(0.3))
        warm = RationalScattering(data, 4)
        front = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line1, 1, 2, TransmissionLine(60.0, 0.09)), (:b, 2, 3, warm),
            (:line2, 3, 4, TransmissionLine(40.0, 0.05)), (:cc, 4, 5, Capacitor(100e-15)),
            (:jj, 5, 0, JosephsonJunction(1000e-12)), (:cj, 5, 0, Capacitor(1000e-15))])
        warmfront = pumpednoise(front)
        @test warmfront.noise.diagnostics.passed
        @test warmfront.metrics.gain ≈ warmfront.gain rtol=1e-4
        @test warmfront.metrics.QE ≈ warmfront.QE rtol=1e-4
        # the ideal amplifier of the same gain, which the loss keeps the
        # efficiency below
        @test warmfront.metrics.QEideal ≈ warmfront.QEideal rtol=1e-4
        @test warmfront.metrics.QE < 0.9*warmfront.metrics.QEideal
        # the warm block's excess: the same circuit with the block cold
        cold = RationalScattering(ScatteringParameters((2pi .* fs, hblinsolve(2pi .* fs, rlc; keyedarrays = false).S); nports = 2, zref = 50.0), 4)
        frontcold = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line1, 1, 2, TransmissionLine(60.0, 0.09)), (:b, 2, 3, cold),
            (:line2, 3, 4, TransmissionLine(40.0, 0.05)), (:cc, 4, 5, Capacitor(100e-15)),
            (:jj, 5, 0, JosephsonJunction(1000e-12)), (:cj, 5, 0, Capacitor(1000e-15))])
        coldfront = pumpednoise(frontcold)
        @test warmfront.QE < coldfront.QE
        @test coldfront.metrics.QE ≈ coldfront.QE rtol=1e-4
        @test coldfront.metrics.QE > warmfront.metrics.QE
    end

    @testset "a block which states its noise" begin
        # an amplifier given by its scattering parameters states the noise
        # it adds with a NoiseCovariance: its ports are channels correlated
        # by a group whose covariance is the stated V and whose commutator
        # is I - S S', so in time it adds the noise the linearized solver
        # gives it and its output obeys the commutation relations; a
        # passive block whose stated covariance is that of its temperature
        # equals the block in equilibrium, and less than the commutator
        # requires is refused
        mk(b) = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:b, 1, 2, b),
            (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        G = 100.0
        amp(V) = ScatteringParameters([0.0 0.0; sqrt(G) 0.0]; zref = 50.0, noise = NoiseCovariance(V), dcmodel = OpenDC())
        for V in ([0.5 0.0; 0.0 (G - 1)/2], [1.5 0.0; 0.0 2.5G])
            na, plan = twoportnoise(mk(amp(V)))
            hb = hblinsolve(2pi*[3e9], mk(amp(V)); keyedarrays = false, returnCnoise = true, returnCM = true)
            @test hb.CM ≈ ones(2, 1) atol=1e-10
            @test na.diagnostics.passed
            @test na.covariance ≈ quadratures(hb.S[:, :, 1]*hb.S[:, :, 1]'/2 + hb.Cnoise[:, :, 1]) rtol=1e-6
            @test na.addedcovariance ≈ quadratures(hb.Cnoise[:, :, 1]) rtol=1e-6
            @test na.commutator ≈ plan.commutator rtol=1e-5
            @test na.gain ≈ quadratures(hb.S[:, :, 1]) rtol=1e-6
            nf, _ = twoportnoise(mk(amp(V)); method = :forward)
            @test nf.covariance ≈ na.covariance rtol=1e-10
            @test nf.addedcovariance ≈ na.addedcovariance rtol=1e-10
        end
        # the noise the circuit adds, its resistor's and its group's apart
        # from its warm terminations', is the same contracted a frequency
        # per tile, within a budget of a few bytes, and by the forward
        # method
        warm = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0, termination = MatchedTermination(temperature = 0.05))),
            (:c1, 1, 0, Capacitor(0.3e-12)), (:r, 1, 0, Resistor(500.0; temperature = 0.1)), (:b, 1, 2, amp([1.5 0.0; 0.0 2.5G])),
            (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0, termination = MatchedTermination(temperature = 0.3)))])
        wsol = transientsolve(transientproblem(warm), (0.0, 1e-9*511/512); dt = 1e-9/512, record = :phases)
        wplan = transientquantumplan(wsol, wsol.times, [2pi*3e9, 2pi*3e9]; ports = [1, 2])
        args = (; frequencies = 2pi .* [2.9e9, 3e9, 3.1e9], weights = fill(2pi*1e9, 3))
        whole = transientnoise(wsol, wplan; args...)
        wbaths = transientnoisebaths(wsol.problem)
        least = JC.noisetiling(1, length(wbaths), 4, length(wsol.times), 3, 1, true, c -> 1, false;
            groups = f -> JC.groupbytes(wbaths, 4, args.frequencies[1:f])).least
        tiled = transientnoise(wsol, wplan; args..., memorybudget = least)
        @test_throws ArgumentError transientnoise(wsol, wplan; args..., memorybudget = least - 1)
        @test_throws ArgumentError transientnoise(wsol, wplan; args..., memorybudget = 0)
        @test tiled.addedcovariance ≈ whole.addedcovariance rtol=1e-10
        @test tiled.covariance ≈ whole.covariance rtol=1e-10
        @test transientnoise(wsol, wplan; args..., method = :forward).addedcovariance ≈ whole.addedcovariance rtol=1e-8
        baths = transientnoisebaths(transientproblem(mk(amp([0.5 0.0; 0.0 (G - 1)/2]))))
        @test length(baths) == 4 && length(baths.groups) == 1 && all(iszero, b.temperature for b in baths.channels)
        # the analysis temperature warms neither the ports, which are
        # vacuum, nor the block, whose stated covariance is the whole of
        # its noise
        warmed = transientnoisebaths(transientproblem(mk(amp([0.5 0.0; 0.0 (G - 1)/2]))); temperature = 0.3)
        @test all(iszero, b.temperature for b in warmed.channels)
        S = [0.0 0.6; 0.6 0.0]
        K = I - S*S'
        stated = ScatteringParameters(S; zref = 50.0, noise = NoiseCovariance(w -> (thermaloccupation(w, 0.3) + 1/2) .* K))
        ns, _ = twoportnoise(mk(stated))
        nt, _ = twoportnoise(mk(ScatteringParameters(S; zref = 50.0, noise = ThermalEquilibrium(0.3))))
        @test ns.covariance ≈ nt.covariance rtol=1e-8
        @test ns.commutator ≈ nt.commutator rtol=1e-8
        starved = ScatteringParameters([0.0 0.0; 10.0 0.0]; zref = 50.0, noise = NoiseCovariance(w -> [0.5 0.0; 0.0 49.0]))
        @test_throws ArgumentError twoportnoise(mk(starved))
        # a covariance which is not Hermitian is refused as supplied,
        # before one triangle of it stands for the whole; a callable, since
        # a constant is checked when the block is built
        skewed = ScatteringParameters([0.0 0.0; sqrt(G) 0.0]; zref = 50.0, noise = NoiseCovariance(w -> [0.5 0.0; 5.0 (G - 1)/2]), dcmodel = OpenDC())
        @test_throws ArgumentError twoportnoise(mk(skewed))
        # a covariance completed to the commutation relations: stated
        # below the quantum limit, the amplifier emits the limit, in both
        # solvers alike
        under = ScatteringParameters([0.0 0.0; sqrt(G) 0.0]; zref = 50.0, noise = NoiseCovariance([0.5 0.0; 0.0 (G - 1)/4]; completed = true), dcmodel = OpenDC())
        nc, planc = twoportnoise(mk(under))
        hbc = hblinsolve(2pi*[3e9], mk(under); keyedarrays = false, returnCnoise = true, returnCM = true)
        hbq = hblinsolve(2pi*[3e9], mk(amp([0.5 0.0; 0.0 (G - 1)/2])); keyedarrays = false, returnCnoise = true)
        @test flatapprox(hbc.Cnoise, hbq.Cnoise; atol = 1e-10)
        @test hbc.CM ≈ ones(2, 1) atol=1e-10
        @test nc.diagnostics.passed
        @test nc.covariance ≈ quadratures(hbc.S[:, :, 1]*hbc.S[:, :, 1]'/2 + hbc.Cnoise[:, :, 1]) rtol=1e-6
        @test nc.commutator ≈ planc.commutator rtol=1e-5
        # an amplifier whose gain rolls off, fitted to a rational block
        # without the passivity its gain forbids and realized in time
        # with its state: the noise and the gain of the linearized solve
        # of the same fitted block, with a covariance above the minimum
        # by a margin the fit's error does not reach
        w0, g0 = 2pi*8e9, 10.0
        rolloff(w) = [0.0 0.0; g0*w0/(w0 + im*w) 0.0]
        rolloffnoise(w) = (K = I - rolloff(w)*rolloff(w)'; [0.525*abs(K[1, 1]) 0.0; 0.0 0.525*abs(K[2, 2]) + 0.05])
        ampfit = RationalScattering(ScatteringParameters(rolloff; nports = 2, zref = 50.0, noise = NoiseCovariance(rolloffnoise)), 4;
            frequencies = 2pi .* collect(range(0.1e9, 40e9; length = 300)))
        nr, plan = twoportnoise(mk(ampfit))
        hbr = hblinsolve(2pi*[3e9], mk(ampfit); keyedarrays = false, returnCnoise = true, returnCM = true)
        @test abs(hbr.S[2, 1, 1]) > 3
        @test hbr.CM ≈ ones(2, 1) atol=1e-10
        @test nr.diagnostics.passed
        @test nr.covariance ≈ quadratures(hbr.S[:, :, 1]*hbr.S[:, :, 1]'/2 + hbr.Cnoise[:, :, 1]) rtol=1e-5
        @test nr.commutator ≈ plan.commutator rtol=1e-5
        @test nr.gain ≈ quadratures(hbr.S[:, :, 1]) rtol=1e-5
    end
end
