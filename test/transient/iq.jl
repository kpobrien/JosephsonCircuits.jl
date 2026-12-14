using JosephsonCircuits, Test, LinearAlgebra, Random

# two ports declared out of numerical order, so that a port number is not
# the row of its trace: port 2 is row 1 and port 1 is row 2
iqtestproblem() = transientproblem(Circuit(Any[(:p2, 1, 0, Port(2)), (:c2, 1, 0, Capacitor(1e-12)),
    (:p1, 2, 0, Port(1)), (:c1, 2, 0, Capacitor(1e-12))]))

function testtransientiq(backend = JosephsonCircuits.CPU())
    device(x) = JosephsonCircuits.tobackend(backend, x)
    prob = iqtestproblem()
    rng = Random.default_rng()
    times = collect(range(0.31e-9; step = 2e-12, length = 401))
    frequencies = 2pi .* [5e9, 8e9, 6.7e9]
    ports = [1, 2, 1]
    traces = randn(rng, 2, length(times))
    @testset "Finite-window I/Q: $backend" begin
        for window in (:hann, :rectangular)
            plan = transientiqplan(prob, times, frequencies; duration = 0.2e-9,
                ports, window, stride = 7, phasereference = 0.17e-9, backend)
            @test plan.rows == [1, 2, 1]
            measured = transientiq(plan, device(traces))
            expected = zeros(ComplexF64, size(measured))
            for c in eachindex(frequencies),
                (j, n) in enumerate(plan.ntaps:plan.stride:length(times))

                expected[c, j] = 2sum(plan.taps[k+1] * traces[plan.rows[c], n-k] *
                                      exp(-im*frequencies[c]*(times[n-k]-plan.phasereference))
                for k in 0:(plan.ntaps-1))
            end
            @test Array(measured) ≈ expected rtol=3e-12 atol=1e-14
            @test plan.times == times[plan.ntaps:7:end]
            # the Hann window's 101 taps span the duration, the rectangular
            # window's 100 one interval less
            delay = window === :hann ? 0.1e-9 : 0.099e-9
            @test plan.centertimes ≈ plan.times .- delay
            @test plan.groupdelay ≈ delay
            @test plan.noisebandwidth ≈ pi*sum(abs2, plan.taps)/plan.dt
            at3db = sum(plan.taps[k+1]*exp(-im*plan.bandwidth3db*k*plan.dt)
            for k in 0:(plan.ntaps-1))
            @test abs2(at3db) ≈ 0.5 rtol=1e-12
            weights = randn(rng, ComplexF64, size(expected))
            gradient = device(zeros(size(traces)))
            transientiqvjp!(gradient, plan, device(weights))
            # exact as an identity, and checkable to the roundoff of the
            # two sums which meet in it, which cancel by an amount the
            # draw decides; the tolerance is measured from their terms
            cancellation = dot(abs.(Array(gradient)), abs.(traces)) +
                sum(abs, weights .* expected)
            @test dot(Array(gradient), traces) ≈ real(dot(weights, expected)) rtol=2e-12 atol=1e-12*cancellation
            direction = randn(rng, size(traces))
            epsilon = 1e-5
            plus = transientiq(plan, device(traces+epsilon*direction))
            minus = transientiq(plan, device(traces-epsilon*direction))
            @test dot(Array(gradient), direction) ≈ real(dot(weights, Array(plus-minus)))/(2epsilon) rtol=1e-8 atol=1e-9
            # Future samples cannot affect a measurement already available.
            changed = copy(traces)
            changed[:, (plan.ntaps+1):end] .+= 1e3
            @test Array(transientiq(plan, device(changed)))[:, 1] ≈ expected[:, 1] rtol=1e-9 atol=1e-12
            @test JosephsonCircuits.KernelAbstractions.get_backend(measured) == backend
        end

        # A rectangular window of 100 samples rejects the image exactly for
        # this tone (two full periods at twice the carrier frequency).
        t = collect((0:499) .* 2e-12)
        A, phi = 1.7, 0.37
        plan = transientiqplan(
            prob, t, [2pi*5e9]; duration = 100*2e-12, window = :rectangular, backend)
        rf = reshape(A .* cospi.(2*5e9 .* t .+ phi/pi), 1, :)
        @test Array(transientiq(plan, device(rf))) ≈
              fill(A*exp(im*phi), 1, length(plan.times)) rtol=2e-13
        # Extra, unmeasured trace rows get an exactly zero pullback.
        grad = device(ones(3, length(t)))
        transientiqvjp!(grad, plan, device(ones(ComplexF64, 1, length(plan.times))))
        @test iszero(Array(grad)[2:3, :])
    end
end

# the main suite runs the CPU backend by including this file; the GPU
# suite defines TRANSIENTBACKENDTESTS and calls the function with its device
if !@isdefined(TRANSIENTBACKENDTESTS)
    testtransientiq(JosephsonCircuits.CPU())
    # the contract, on the host alone; at the top level rather than in a
    # function, whose compilation would cost more than its tests
    @testset "I/Q input contract" begin
        t = collect((0:100) .* 1e-12)
        two = iqtestproblem()
        @test_throws ArgumentError transientiqplan(two, t, [2pi*5e9]; duration = 1e-9)
        @test_throws ArgumentError transientiqplan(two, t, [2pi*5e9]; duration = 20e-12, stride = 0)
        @test_throws ArgumentError transientiqplan(two, t, [2pi*5e9]; duration = 20e-12, window = :unknown)
        @test_throws ArgumentError transientiqplan(two, t, [0.0]; duration = 20e-12)
        @test_throws ArgumentError transientiqplan(two, t, [2pi*6e11]; duration = 20e-12)
        @test_throws ArgumentError transientiqplan(two, t .^ 2, [2pi*5e9]; duration = 20e-12)
        # a grid off uniform by two thirds of its step, which late after
        # its origin the rounding of the times would hide
        q = eps(2.0^14)
        late = q .* [0; cumsum(repeat([8, 40], 48))]
        @test_throws ArgumentError transientiqplan(two, late, [2pi/(8*24q)]; duration = 7*24q, window = :rectangular)
        @test_throws ArgumentError transientiqplan(two, 2.0^14 .+ late, [2pi/(8*24q)]; duration = 7*24q,
            window = :rectangular, phasereference = 2.0^14)
        # a grid whose steps are each within the resolution of uniform but
        # drift across the record by many times it is refused by both
        dts = 1e-12 .* (1 .+ 8e-7 .* [k <= 2048 ? 1 : -1 for k in 1:4096])
        drift = [0; cumsum(dts)]
        @test_throws ArgumentError transientiqplan(two, drift, [2pi/16e-12]; duration = 16e-12)
        @test_throws ArgumentError transientquantumplan(two, drift, [2pi*256/(4097e-12)])
        # a record the solver lays out far from its origin is measured by
        # both planners, as saved and shifted to its start; times past the
        # solver's resolution are refused by the solver and both planners
        rc = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12))]))
        rsol = transientsolve(rc, (1e-3, 1e-3 + 63e-12); dt = 1e-12)
        for ts in (rsol.times, rsol.times .- 1e-3)
            @test transientiqplan(rc, ts, [2pi/16e-12]; duration = 16e-12).dt ≈ 1e-12
            @test transientquantumplan(rc, ts, [2pi/16e-12]).dt ≈ 1e-12
        end
        # a span of a whole number of steps has that many whatever the
        # rounding of its endpoints, within a cap of that many, so every
        # third is a uniform record
        @test length(transientsolve(rc, (1e-6, 1e-6 + 1e-9); dt = 1e-12, saveevery = 1000,
            maxsteps = 1000).times) == 2
        sparse = transientsolve(rc, (1e-4, 1e-4 + 189e-12); dt = 1e-12, saveevery = 3)
        @test length(sparse.times) == 64
        @test transientquantumplan(rc, sparse.times, [2pi/48e-12]).dt ≈ 3e-12
        @test_throws ArgumentError transientsolve(rc, (1e-2, 1e-2 + 63e-12); dt = 1e-12)
        far = 1e-2 .+ (0:63) .* 1e-12
        @test_throws ArgumentError transientiqplan(rc, far, [2pi/16e-12]; duration = 16e-12)
        @test_throws ArgumentError transientquantumplan(rc, far, [2pi/16e-12])
        # both windows are periodic over the duration: a cosine on the
        # carrier is read exactly over one period of 64 samples
        tp = collect((0:256) .* (1e-9/64))
        cosine = reshape(cos.(2pi*1e9 .* tp .+ 0.3), 1, :)
        for window in (:rectangular, :hann)
            wplan = transientiqplan(rc, tp, [2pi*1e9]; duration = 1e-9, window, phasereference = 0.0)
            @test transientiq(wplan, cosine)[1, end] ≈ cis(0.3) atol = 1e-12
        end
        # a carrier names a port by its number, which must exist
        @test_throws ArgumentError transientiqplan(two, t, [2pi*5e9]; duration = 20e-12, ports = [3])
        p = transientiqplan(two, t, [2pi*5e9]; duration = 20e-12)
        @test_throws DimensionMismatch transientiq(p, zeros(1, 100))
        @test_throws ArgumentError transientiq(p, zeros(ComplexF64, 1, 101))
    end
end
