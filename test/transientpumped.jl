using JosephsonCircuits
using JosephsonCircuits: TransientBatchSolution
using LinearAlgebra
using Test
isdefined(Main, :flatapprox) || include("testcircuits.jl")

# The quantum noise of a pumped transient against harmonic balance: a
# Josephson amplifier's gain and quantum efficiency, alone and on a
# batch, a traveling wave amplifier's, and the convergence of a pulsed lossy line
# where no stationary reference exists. The passive and the warm
# circuits are in transient/noise.jl; this file is
# separate so that the two run on different workers.
@testset "the quantum noise of a pumped transient" begin
    JC = JosephsonCircuits

    @testset "a pumped amplifier against harmonic balance" begin
        circuit = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(100e-15)),
            ("Lj1", "2", "0", JosephsonJunction(1e-9)), ("C2", "2", "0", Capacitor(1e-12))])
        fp, fs, ip = 4.75e9, 4.74e9, 0.00565e-6
        ramp(t) = t <= 0 ? 0.0 : t >= 2e-9 ? 1.0 : (1 - cospi(t/2e-9))/2
        # a physical cosine of peak 2ip has the positive frequency coefficient ip
        pump(t) = 2ip*ramp(t)*cospi(2fp*t)
        prob = transientproblem(circuit; sources = [TransientSource(1, pump)])
        hb = hbsolve([2pi*fs], (2pi*fp,), [(mode = (1,), port = 1, current = ip)], (8,), (10,),
            circuit, Dict(); rtol = 5e-17)
        s = hb.linearized.S((0,), 1, (0,), 1, 1)
        qe = hb.linearized.QE((0,), 1, (0,), 1, 1)
        @test abs2(s) > 1.1
        # the rule at 84 samples per period, the pumped
        # resonator ringing for the whole settle: the measurement on the
        # settled window of the record, the baths driven from the
        # equilibrium start through the settling, the bath the stationary
        # Floquet frequencies of the pumped response; the gain and the
        # quantum efficiency to a part in ten thousand
        settle, record, dt = 200e-9, 100e-9, 2.5e-12
        frequencies = sort!(abs.([2pi*(fs + 2k*fp) for k in -2:2]))
        gsol = transientsolve(prob, (0.0, settle + record - dt); dt, record = :phases)
        first = round(Int, settle/dt) + 1
        @test length(gsol.times[first:end]) == round(Int, record/dt)
        gmeasurement = transientquantumplan(gsol, gsol.times[first:end], [2pi*fs])
        gnoise = transientnoise(gsol, gmeasurement; frequencies, weights = fill(2pi/record, 5),
            inputs = gmeasurement, commutationrtol = 3e-3)
        gmetrics = transientquantumefficiency(gnoise.gain, gnoise.covariance; rtol = 3e-3)
        @test gnoise.diagnostics.passed
        @test gmetrics.gain ≈ abs2(s) rtol=1e-4
        @test gmetrics.QE ≈ qe rtol=1e-4
        @test gmetrics.QEideal ≈ hb.linearized.QEideal((0,), 1, (0,), 1, 1) rtol=1e-4
        # a lossless amplifier at the quantum limit
        @test gmetrics.QE ≈ gmetrics.QEideal rtol=3e-3
        # the noise of three pump amplitudes on one pass, equal to each
        # member's, with the gain rising with the pump. The checks from
        # here are of equivalences, the batch to its members, the tiled
        # contraction to the whole, the forward method to the adjoint and
        # the checkpointed record to the kept one, so a short window with
        # the amplifier still ringing serves them: 20 ns settled and one
        # 20 ns beat recorded, the signal 50 MHz below the pump so that
        # the beat is on a bin, and the commutation tolerance loosened for
        # the ringing
        make(a) = transientproblem(prob; sources = [TransientSource(1, let a = a; t -> 2a*ramp(t)*cospi(2fp*t); end)])
        settle, record, fs = 20e-9, 20e-9, 4.70e9
        frequencies = sort!(abs.([2pi*(fs + 2k*fp) for k in -2:2]))
        batch = transientsolve(make.([0.004e-6, 0.005e-6, ip]), (0.0, settle + record - dt); dt, record = :phases)
        first = round(Int, settle/dt) + 1
        gmeasurement = transientquantumplan(batch, batch.times[first:end], [2pi*fs])
        bnoise = transientnoise(batch, gmeasurement; frequencies, weights = fill(2pi/record, 5),
            inputs = gmeasurement, commutationrtol = 5e-2)
        @test size(bnoise.covariance) == (2, 2, 3) && size(bnoise.gain) == (2, 2, 3) && length(bnoise.diagnostics) == 3
        gains = Float64[]
        for j in 1:3
            single = transientnoise(batch[j], gmeasurement; frequencies, weights = fill(2pi/record, 5),
                inputs = gmeasurement, commutationrtol = 5e-2)
            @test bnoise.covariance[:, :, j] ≈ single.covariance rtol=1e-9
            @test bnoise.gain[:, :, j] ≈ single.gain rtol=1e-9
            @test bnoise.diagnostics[j].passed
            push!(gains, sum(abs2, bnoise.gain[:, :, j])/2)
        end
        @test issorted(gains)
        # the contraction tiled over the conditions and then over the
        # frequencies, within a budget too small for more than one of
        # either, is the same contraction in more passes
        least = JC.noisetiling(1, length(transientnoisebaths(batch.problems[1])), 2, length(batch.times), 5, 1, true,
            c -> 1, false).least
        tnoise = transientnoise(batch, gmeasurement; frequencies, weights = fill(2pi/record, 5),
            inputs = gmeasurement, commutationrtol = 5e-2, memorybudget = least)
        @test flatapprox(tnoise.covariance, bnoise.covariance; rtol = 1e-9)
        @test flatapprox(tnoise.commutator, bnoise.commutator; rtol = 1e-9)
        @test flatapprox(tnoise.gain, bnoise.gain; rtol = 1e-9)
        # a range of conditions is a batch of views
        pair = batch[2:3]
        @test pair isa TransientBatchSolution && length(pair) == 2
        @test flatapprox(transientnoise(pair, gmeasurement; frequencies, weights = fill(2pi/record, 5),
            inputs = gmeasurement, commutationrtol = 5e-2).covariance,
            bnoise.covariance[:, :, 2:3]; rtol = 1e-9)
        # the forward method on the batch is one tangent over every
        # condition, from each condition's stationary response
        fnoise = transientnoise(batch, gmeasurement; frequencies, weights = fill(2pi/record, 5),
            inputs = gmeasurement, commutationrtol = 5e-2, method = :forward)
        @test flatapprox(fnoise.covariance, bnoise.covariance; rtol = 1e-9)
        @test flatapprox(fnoise.gain, bnoise.gain; rtol = 1e-9)
        # the noise of a checkpointed record equals the phase record's
        ckpt = transientsolve(make.([0.004e-6, 0.005e-6, ip]), (0.0, settle + record - dt); dt, record = :checkpoints)
        cnoise = transientnoise(ckpt, gmeasurement; frequencies, weights = fill(2pi/record, 5),
            inputs = gmeasurement, commutationrtol = 5e-2)
        @test flatapprox(cnoise.covariance, bnoise.covariance; rtol = 1e-6)
        @test flatapprox(cnoise.gain, bnoise.gain; rtol = 1e-6)
        # the pulsed gain of the batch equals the members', and is the
        # periodic gain up to the amplifier's ring down inside the window
        bgain = transientgain(batch, gmeasurement, gmeasurement)
        @test size(bgain) == (2, 2, 3)
        for j in 1:3
            @test bgain[:, :, j] ≈ transientgain(batch[j], gmeasurement, gmeasurement) rtol=1e-9
        end
        @test bgain[:, :, 3] ≈ bnoise.gain[:, :, 3] rtol=0.2
    end

    @testset "a traveling wave amplifier against harmonic balance" begin
        # two hundred series junctions pumped to 2.6 radians of node flux,
        # a line rather than a resonator: the accumulated propagation phase
        # and the phase matching are the constraint, and the periodic gain
        # and the quantum efficiency agree with hbsolve at fourth order
        cells = 200
        circuit = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
        for k in 1:cells
            push!(circuit, ("Lj$k", "$k", "$(k+1)", JosephsonJunction(100e-12)))
            push!(circuit, ("Cj$k", "$k", "$(k+1)", Capacitor(300e-15)))
            push!(circuit, ("C$k", "$(k+1)", "0", Capacitor(50e-15)))
        end
        push!(circuit, ("P2", "$(cells+1)", "0", Port(2; Z0 = 50.0)))
        circuit = Circuit(circuit)
        fp, fs, ip = 7e9, 7.3e9, 1.5e-6
        hb = hbsolve([2pi*fs], (2pi*fp,), [(mode = (1,), port = 1, current = ip)], (8,), (10,), circuit, Dict(); rtol = 1e-14)
        s21 = hb.linearized.S((0,), 2, (0,), 1, 1)
        qe = hb.linearized.QE((0,), 2, (0,), 1, 1)
        @test maximum(abs.(hb.nonlinear.nodeflux)) > 2
        ramp(t) = t <= 0 ? 0.0 : t >= 2e-9 ? 1.0 : (1 - cospi(t/2e-9))/2
        prob = transientproblem(circuit; sources = [TransientSource(1, t -> 2ip*ramp(t)*cospi(2fp*t))])
        settle, record, dt = 10e-9, 10e-9, 2.5e-12
        sol = transientsolve(prob, (0.0, settle + record - dt); dt, record = :checkpoints)
        first = round(Int, settle/dt) + 1
        measurement = transientquantumplan(sol, sol.times[first:end], [2pi*fs]; ports = [2])
        inputs = transientquantumplan(sol, sol.times[first:end], [2pi*fs]; ports = [1])
        frequencies = sort!(abs.([2pi*(fs + 2k*fp) for k in -3:3]))
        noise = transientnoise(sol, measurement; frequencies, weights = fill(2pi/record, 7), inputs, commutationrtol = 1e-2)
        @test noise.diagnostics.passed
        metrics = transientquantumefficiency(noise.gain, noise.covariance; rtol = 1e-2)
        @test metrics.gain ≈ abs2(s21) rtol=1e-4
        @test metrics.QE ≈ qe rtol=1e-4
        # the signed quadrature block of the transmission, phase included
        @test noise.gain ≈ [real(s21) imag(s21); -imag(s21) real(s21)] rtol=1e-3
    end

    @testset "a pulsed lossy line converges in the step, the bath spacing and the cutoff" begin
        # fifty series junctions with a loss resistor in every cell,
        # pumped by a pulse that rises over 2 ns, holds 4 ns and falls
        # over 2 ns, measured in Hann windows of 2 ns on the rise, the
        # plateau and the fall, the output window delayed by the line's
        # transit; the bath is the whole band. There is no stationary
        # reference for this: the evidence is convergence, of the step at
        # fourth order, of the bath spacing, and of the cutoff, which must
        # pass the junction plasma frequency near 29 GHz where the line
        # responds most, beyond which nothing changes
        cells = 50
        circuit = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
        for k in 1:cells
            push!(circuit, ("Lj$k", "$k", "$(k+1)", JosephsonJunction(100e-12)))
            push!(circuit, ("Cj$k", "$k", "$(k+1)", Capacitor(300e-15)))
            push!(circuit, ("C$k", "$(k+1)", "0", Capacitor(50e-15)))
            k < cells && push!(circuit, ("R$(k+2)", "$(k+1)", "0", Resistor(10e3)))
        end
        push!(circuit, ("P2", "$(cells+1)", "0", Port(2; Z0 = 50.0)))
        circuit = Circuit(circuit)
        fp, fs, ip = 7e9, 8e9, 1.5e-6
        pulse(t) = t <= 0 ? 0.0 : t < 2e-9 ? (1 - cospi(t/2e-9))/2 : t <= 6e-9 ? 1.0 : t < 8e-9 ? (1 + cospi((t - 6e-9)/2e-9))/2 : 0.0
        prob = transientproblem(circuit; sources = [TransientSource(1, t -> 2ip*pulse(t)*cospi(2fp*t))])
        T, delay = 2e-9, 0.12e-9
        solutions = Dict{Float64,Any}()
        # the covariance in each window, and with `gain` the pulsed gain,
        # which neither the bath's spacing nor its cutoff enters
        function study(dt, spacing, fmax; gain = false)
            sol = get!(() -> transientsolve(prob, (0.0, 10e-9 - dt); dt, record = :checkpoints), solutions, dt)
            map((0.5e-9, 3.5e-9, 6e-9)) do start
                first = round(Int, start/dt) + 1
                nm, shift = round(Int, T/dt), round(Int, delay/dt)
                tin, tout = sol.times[first:first + nm - 1], sol.times[first + shift:first + shift + nm - 1]
                env = reshape(sinpi.((tin .- tin[1]) ./ T) .^ 2, :, 1)
                measurement = transientquantumplan(sol, tout, [2pi*fs]; ports = [2], envelopes = env)
                freqs = 2pi .* collect(spacing:spacing:fmax)
                noise = transientnoise(sol, measurement; frequencies = freqs, weights = fill(2pi*spacing, length(freqs)), commutationrtol = 5e-2)
                @test noise.diagnostics.passed
                gain || return (covariance = noise.covariance,)
                inputs = transientquantumplan(sol, tin, [2pi*fs]; ports = [1], envelopes = env)
                pulsed = transientgain(sol, measurement, inputs)
                (gain = sum(abs2, pulsed)/2, covariance = noise.covariance, pulsed)
            end
        end
        coarse, fine, finest = study(10e-12, 0.5e9, 30e9; gain = true), study(5e-12, 0.5e9, 30e9; gain = true),
            study(2.5e-12, 0.5e9, 30e9; gain = true)
        for w in 1:3
            # the step: fourth order in the gain and the covariance
            ratio = norm(coarse[w].covariance - fine[w].covariance)/norm(fine[w].covariance - finest[w].covariance)
            @test 8 < ratio < 32
            @test 8 < abs(coarse[w].gain - fine[w].gain)/abs(fine[w].gain - finest[w].gain) < 32
            @test norm(fine[w].covariance - finest[w].covariance)/norm(finest[w].covariance) < 1e-4
        end
        # the plateau is stationary enough for a scalar quantum efficiency
        plateau = transientquantumefficiency(finest[2].pulsed, finest[2].covariance; rtol = 5e-2)
        @test 0.7 < plateau.QE < 0.85 && 0.75 < plateau.gain < 0.85
        # the spacing: the change halves or better as the spacing halves
        half, quarter = study(5e-12, 0.25e9, 30e9), study(5e-12, 0.125e9, 30e9)
        for w in 1:3
            @test norm(half[w].covariance - quarter[w].covariance) < norm(fine[w].covariance - half[w].covariance)
            @test norm(half[w].covariance - quarter[w].covariance)/norm(quarter[w].covariance) < 1e-4
        end
        # the cutoff: the band below the plasma frequency misses a part in
        # a thousand, and past it the covariance no longer moves
        low, wide, wider = study(5e-12, 0.5e9, 20e9), study(5e-12, 0.5e9, 40e9), study(5e-12, 0.5e9, 60e9)
        for w in 1:3
            @test norm(low[w].covariance - fine[w].covariance)/norm(fine[w].covariance) > 1e-4
            @test norm(wide[w].covariance - wider[w].covariance)/norm(wider[w].covariance) < 1e-7
        end
    end
end
