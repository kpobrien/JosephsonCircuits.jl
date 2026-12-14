using JosephsonCircuits, Test, LinearAlgebra, Random
using JosephsonCircuits: transientinjection, transientquantumdiagnostics

# The covariance and the commutator of quadrature pairs of responses, the
# columns `2j - 1` and `2j` of `response` a pair, the covariance weighted
# by the pairs' `variances`: the contraction the noise makes of its
# responses, written out on the host as the reference the quantum
# measurement's covariance and commutator are checked against
function pairscontraction!(covariance, commutator, response, variances)
    r = Array(response) .* transpose(sqrt.(Array(variances)))
    x, p = Array(response)[:, 1:2:end], Array(response)[:, 2:2:end]
    copyto!(commutator, Array(commutator) .+ x*transpose(p) .- p*transpose(x))
    copyto!(covariance, Array(covariance) .+ r*transpose(r))
    return nothing
end

# two ports declared out of numerical order, so that a port number is not
# the row of its trace: port 2 is row 1 and port 1 is row 2
quantumtestproblem() = transientproblem(Circuit(Any[(:p2, 1, 0, Port(2)), (:c2, 1, 0, Capacitor(1e-12)),
    (:p1, 2, 0, Port(1)), (:c1, 2, 0, Capacitor(1e-12))]))

function testtransientquantum(backend = JosephsonCircuits.CPU())
    JC = JosephsonCircuits
    device(x) = JC.tobackend(backend, x)
    prob = quantumtestproblem()
    n, dt = 64, 1e-11
    times = collect(0:(n-1)) .* dt .+ 0.17e-9
    period = n*dt
    w = 2pi*3/period
    c = zeros(ComplexF64, fld(n-1, 2), 3)
    c[3, :] = [1, im, 1]
    plan = transientquantumplan(prob, times, c; ports = [1, 1, 2], backend)
    rng = Random.default_rng()
    @testset "Quantum temporal modes: $backend" begin
        @test plan.rows == [1, 1, 2]
        X, P = 1.7, -0.4
        rf = sqrt(JC.reduced_planck_constant*w/period) .* (X .* cos.(w .* (times .- times[1])) .+
              P .* sin.(w .* (times .- times[1])))
        # port 1 carries the wave and port 2 twice it, on their rows
        traces = device(permutedims(hcat(rf, 2rf)))
        @test Array(transientquantum(plan, traces)) ≈ [X, P, P, -X, 2X, 2P] rtol=1e-13
        @test plan.gram ≈ ComplexF64[1 im 0; -im 1 0; 0 0 1]
        # Independent canonical Fourier quadratures reconstruct both the
        # covariance and commutators, including complex overlapping modes.
        response = zeros(6, 4length(plan.frequencies))
        for port in 1:2, (k, wk) in enumerate(plan.frequencies), q in 1:2
            wave = zeros(2, n)
            phase = wk .* (times .- times[1])
            wave[port, :] .= sqrt(JC.reduced_planck_constant*wk/period) .*
                             (q==1 ? cos.(phase) : sin.(phase))
            col = 2length(plan.frequencies)*(port-1)+2k-2+q
            response[:, col] .= Array(transientquantum(plan, device(wave)))
        end
        v, k = device(zeros(6, 6)), device(zeros(6, 6))
        pairscontraction!(v, k, response, fill(0.5, size(response, 2)))
        @test Array(v) ≈ plan.vacuum atol=5e-14
        @test Array(k) ≈ plan.commutator atol=5e-14
        @test transientquantumdiagnostics(v, k, plan.commutator).passed
        weights = randn(rng, 6)
        gradient = device(zeros(3, n))
        transientquantumvjp!(gradient, plan, device(weights))
        direction = randn(rng, 3, n) .* 1e-6
        # exact as an identity, and checkable to the roundoff of the two
        # sums which meet in it, which cancel by an amount the draw
        # decides; the tolerance is measured from their terms
        measured = Array(transientquantum(plan, device(direction)))
        cancellation = dot(abs.(Array(gradient)), abs.(direction)) + sum(abs, weights .* measured)
        @test dot(Array(gradient), direction) ≈ dot(weights, measured) rtol=1e-13 atol=1e-12*cancellation
        @test iszero(Array(gradient)[3, :])
        envelope = reshape(sinpi.((0:(n-1)) ./ n) .^ 2, :, 1)
        windowed = transientquantumplan(prob, times, [2pi*3.4/period]; envelopes = envelope, backend)
        @test norm(windowed.coefficients) ≈ 1
        @test windowed.vacuum ≈ Matrix(0.5I, 2, 2)
        # an envelope which undoes its carrier is DC, with no positive
        # frequency mode but its rounding, and is refused; a small resolved
        # tone on top of the DC is the mode of its bin alone
        carrier = reshape(cis.(w .* (times .- times[1])), :, 1)
        @test_throws ArgumentError transientquantumplan(prob, times, [w]; envelopes = carrier, backend)
        tone = carrier .* (1 .+ 1e-6 .* cis.(-2pi*5/period .* (times .- times[1])))
        small = transientquantumplan(prob, times, [w]; envelopes = tone, backend)
        @test abs(small.coefficients[5]) ≈ 1 rtol=1e-8
        @test JosephsonCircuits.KernelAbstractions.get_backend(transientquantum(plan, traces)) == backend

        # Analytic Gaussian channels fix the amplifier and attenuator factors.
        single = transientquantumplan(prob, times, [w]; backend)
        J = [0.0 1; -1 0]
        for g in (1.0, 2.0, 100.0)
            h = hcat(sqrt(g)*Matrix(1.0I, 2, 2), sqrt(g-1)*[1.0 0; 0 -1])
            v, k = device(zeros(2, 2)), device(zeros(2, 2))
            pairscontraction!(v, k, h, fill(0.5, 4))
            @test transientquantumdiagnostics(v, k, J).passed
            metrics = transientquantumefficiency(h[:, 1:2], v)
            # the outputs of harmonic balance by their names, and no other
            @test keys(metrics) == (:gain, :QE, :QEideal)
            @test metrics.gain ≈ g
            @test metrics.QE ≈ g/(2g-1)
            @test metrics.QEideal ≈ g/(2g-1)
            # the phase conjugating gain from the idler input, a scaled
            # reflection, with the same output noise
            if g > 1
                conjugate = transientquantumefficiency(h[:, 3:4], v)
                @test conjugate.gain ≈ g - 1
                @test conjugate.QE ≈ (g - 1)/(2g - 1)
            end
        end
        @test !transientquantumdiagnostics(2Matrix(1.0I, 2, 2), 4J, J).passed
        @test !transientquantumdiagnostics(0.4Matrix(1.0I, 2, 2), J, J).passed
        # a mode below the vacuum fails beside an independent hot mode as it
        # fails alone, and the vacuum beside the hot mode passes
        K2 = kron(Matrix(1.0I, 2, 2), J)
        @test !transientquantumdiagnostics(Matrix(Diagonal([0.0, 0, 1000, 1000])), K2, K2).passed
        @test transientquantumdiagnostics(Matrix(Diagonal([0.5, 0.5, 1000, 1000])), K2, K2).passed
        # a commutator one percent short in one mode fails beside twenty
        # copies of a closed mode as it fails alone, and passes once closed
        copies = kron(ones(20, 20), J)
        closed = cat(J, copies; dims = (1, 2))
        vacua = cat(Matrix(0.5I, 2, 2), kron(ones(20, 20), Matrix(0.5I, 2, 2)); dims = (1, 2))
        @test !transientquantumdiagnostics(vacua, cat(0.99J, copies; dims = (1, 2)), closed).passed
        @test transientquantumdiagnostics(vacua, closed, closed).passed
        # each mode is held to its own commutator at any scale: a total
        # loss of closure fails at 1e200, an exact closure passes at
        # 1e-200 and at zero
        @test !transientquantumdiagnostics(Matrix(1e200I, 2, 2), zeros(2, 2), 1e200J).passed
        @test transientquantumdiagnostics(Matrix(0.5I, 2, 2), 1e-200J, 1e-200J).passed
        @test transientquantumdiagnostics(zeros(2, 2), zeros(2, 2), zeros(2, 2)).passed
        eta = 0.3
        lossy = transientquantumefficiency(sqrt(eta)*Matrix(1.0I, 2, 2), single.vacuum)
        @test lossy.QE ≈ eta
        @test lossy.QEideal == 1
        @test_throws ArgumentError transientquantumefficiency([2.0 0; 0 0.5], single.vacuum)
    end
end

# the main suite runs the CPU backend by including this file; the GPU
# suite defines TRANSIENTBACKENDTESTS and calls the function with its device
if !@isdefined(TRANSIENTBACKENDTESTS)
    testtransientquantum(JosephsonCircuits.CPU())
    # the contracts, on the host alone; at the top level rather than in a
    # function, whose compilation would cost more than its tests
    @testset "Quantum measurement and bath contracts" begin
        JC = JosephsonCircuits
        ts = collect(0:63) .* 1e-11
        two = quantumtestproblem()
        @test_throws ArgumentError transientquantumplan(two, ts, [0.0])
        @test_throws ArgumentError transientquantumplan(two, ts, [2pi*0.5e11])
        @test_throws ArgumentError transientquantumplan(two, ts, [2pi*3.4/(64e-11)])
        @test_throws ArgumentError transientquantumplan(two, ts .^ 2, [2pi*1e9])
        @test_throws ArgumentError transientquantumplan(two, ts, zeros(31, 1))
        # a mode names a port by its number, which must exist
        @test_throws ArgumentError transientquantumplan(two, ts, [2pi/(64e-11)]; ports = [3])
        @test transientquantumplan(two, ts, [2pi/(64e-11)]; ports = [2]).rows == [2]
        @test transientquantumplan(two, ts, [2pi/(64e-11)]; ports = (2,)).ports == [2]
        circuit = Circuit(
            [:p => Port(1), :Rloss => Resistor(100.0; temperature = 0.1),
                :Ropen => Resistor(Inf), :c => Capacitor(1e-12)],
            [((:p, 1), (:Rloss, 1), (:Ropen, 1), (:c, 1)),
                ((:p, 2), (:Rloss, 2), (:Ropen, 2), (:c, 2), Ground)])
        prob = transientproblem(circuit)
        # the port is vacuum whatever the default temperature, and the
        # resistor takes its own
        baths = transientnoisebaths(prob; temperature = 0.05)
        @test length(baths.channels) == 2
        @test [b.port for b in baths.channels] == [1, 0]
        @test [b.temperature for b in baths.channels] == [0.0, 0.1]
        @test baths.channels[2].name == "Rloss"
        @test_throws ArgumentError transientnoisebaths(prob; temperature = -1.0)
        unmatched = Circuit(
            [:p=>Port(1; termination = nothing), :r=>Resistor(50.0),
                :c=>Capacitor(1e-12)],
            [((:p, 1), (:r, 1), (:c, 1)), ((:p, 2), (:r, 2), (:c, 2), Ground)])
        @test_throws ArgumentError transientnoisebaths(transientproblem(unmatched))
        for T in (0.0, 300.0)
            bath = JC.TransientNoiseBath("test", [1], [1.0], 1, 50.0, T)
            w, dw = 2pi*5e9, 2pi*1e8
            variance = thermaloccupation(w, T) + 1/2
            # the current's variance over the band, Johnson's classically
            meansquare = JC.bathamplitude(bath, w, dw)^2*variance
            expected = T == 0 ? 2JC.reduced_planck_constant*w/50*dw/(2pi) : 4JC.boltzmann_constant*T/50*dw/(2pi)
            @test meansquare ≈ expected rtol=1e-7
        end
        # the baths as targets: a resistor bath injects the resistor's own
        # current direction, and its port is zero
        inj = transientinjection(prob, baths)
        @test size(inj) == (length(prob), 2)
        # a port's bath is injected as a port source is, into the port; an
        # internal resistor's into its first terminal, the reverse of a named
        # source's direction
        @test inj[:, 1] == transientinjection(prob, [1])[:, 1]
        @test inj[:, 2] == -transientinjection(prob, ["Rloss"])[:, 1]
    end
end
