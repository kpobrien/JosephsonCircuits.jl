using JosephsonCircuits, LinearAlgebra, Random
using Test

@testset verbose=true "the linearized outputs" begin

    # the commutation relations, the quantum efficiency and the noise
    # reduction into fresh arrays, the inputs and the noise channels in the
    # vacuum unless given
    nonoise(n) = JosephsonCircuits.NoiseReduction(zeros(n), zeros(n))
    cmof(S, w, noise = nonoise(size(S, 1))) =
        JosephsonCircuits.calccm!(zeros(size(S, 1)), S, w, noise)
    qeof(S, noise = nonoise(size(S, 1)); inputnoise = fill(0.5, size(S, 2))) =
        JosephsonCircuits.calcqe!(zeros(size(S)), S, noise; inputnoise)
    reductionof(Snoise, w, channelnoise = fill(0.5, size(Snoise, 1))) =
        JosephsonCircuits.noisereduction!(nonoise(size(Snoise, 2)), Snoise,
            w, channelnoise)

    @testset "calcscatteringmatrix! errors" begin

        begin
            inputwave=[1.0, 0.0]
            outputwave=[im/sqrt(2), 1/sqrt(2), 0]
            S = zeros(Complex{Float64},2,2)
            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.calcscatteringmatrix!(S,inputwave,outputwave))
        end

        begin
            inputwave=[1.0, 0.0, 0.0]
            outputwave=[im/sqrt(2), 1/sqrt(2)]
            S = zeros(Complex{Float64},2,2)
            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.calcscatteringmatrix!(S,inputwave,outputwave))
        end

        begin
            @test_throws(
                ErrorException,
                JosephsonCircuits.calcimpedance(30.0,:D,-1.0))
        end

        begin
            @test_throws(
                ErrorException,
                JosephsonCircuits.calcimpedance(
                    JosephsonCircuits.FrequencyDependent(w->30*w),:D,-2.0))
        end
    end

    @testset "calccm! errors" begin
        cm=Float64[0,0]
        @test_throws(
            DimensionMismatch,
            JosephsonCircuits.calccm!(cm,[3/5 4/5;4/5 3/5],[-1,1,2],
                nonoise(2)))
        @test_throws(
            DimensionMismatch,
            JosephsonCircuits.calccm!(cm,[3/5 4/5;4/5 3/5;0 0;0 0],[-1,1],
                nonoise(2)))
        @test_throws(
            DimensionMismatch,
            reductionof(ComplexF64[1 2;3 4;5 6],[-1,1]))
        @test_throws DimensionMismatch JosephsonCircuits.noisereduction!(
            nonoise(3), ComplexF64[1 2;3 4], [-1,1], fill(0.5, 2))
        @test_throws DimensionMismatch reductionof(
            ComplexF64[1 2;3 4], [-1,1], [1.0, 1.0, 1.0])
        @test_throws(
            DimensionMismatch,
            JosephsonCircuits.calccm!(cm,ComplexF64[1 2;3 4],[-1,1],nonoise(3)))
        @test_throws DimensionMismatch JosephsonCircuits.weightedrowpower!(
            zeros(3), zeros(3), ComplexF64[1 2;3 4], [-1,1])
    end

    @testset "calccm! and calcqe!" begin
        # a high gain amplifier's row is a cancellation between the signal
        # and idler terms, which the compensated sum resolves to the unit
        # commutator
        G = 1e8
        S = [sqrt(G) sqrt(G-1); sqrt(G-1) sqrt(G)]
        w = [1, -1]
        @test cmof(S, w) ≈ [1.0, -1.0] atol = 1e-6
        @test cmof(S, w) == cmof(S .+ 0im, w)

        # the noise reduction against the explicit sums, in the vacuum and
        # with warm channels, and against the diagonal of the noise
        # covariance
        rng = Random.default_rng()
        m = 3
        Snoise = randn(rng, ComplexF64, 5*m, 2*m)
        w = randn(rng, m)
        occ = 0.5 .+ rand(rng, 5*m)
        n0 = reductionof(Snoise, w)
        n1 = reductionof(Snoise, w, occ)
        @test n0.symmetrized ≈ vec(sum(abs2, Snoise; dims = 1))/2
        @test n1.symmetrized ≈ vec(sum(occ .* abs2.(Snoise); dims = 1))
        signs = [sign(w[(c-1) % m + 1]) for c in 1:5*m]
        @test n0.signed ≈ vec(sum(signs .* abs2.(Snoise); dims = 1))
        @test n1.signed == n0.signed
        C = zeros(ComplexF64, 2*m, 2*m)
        JosephsonCircuits.calcnoisecovariance!(C, Snoise, occ)
        @test n1.symmetrized ≈ real(diag(C))
        @test C ≈ [sum(occ[c]*Snoise[c, i]*conj(Snoise[c, j]) for c in axes(Snoise, 1))
            for i in axes(Snoise, 2), j in axes(Snoise, 2)]

        # the three quantum efficiencies: from the reduction, from the
        # diagonal of the covariance, and from the explicit formula
        S = randn(rng, ComplexF64, 2*m, 2*m)
        qe = qeof(S, n1)
        fromC = nonoise(2*m)
        fromC.symmetrized .= real(diag(C))
        @test qe ≈ qeof(S, fromC)
        # and with every input in a state of its own
        inputnoise = 0.5 .+ rand(rng, 2*m)
        @test qeof(S, n1; inputnoise) ≈ qeof(S, fromC; inputnoise)
        # an ideal phase preserving amplifier of gain G with its signal and
        # idler inputs in states of their own: the signal's output noise is
        # G(ns + 1/2) + (G - 1)(ni + 1/2), its quantum efficiency G over
        # twice that
        G, ns, ni = 20.0, 0.3, 0.05
        amplifier = [sqrt(G) sqrt(G - 1); sqrt(G - 1) sqrt(G)]
        states = [ns + 1/2, ni + 1/2]
        Vs = G*(ns + 1/2) + (G - 1)*(ni + 1/2)
        @test JosephsonCircuits.outputnoise!(zeros(2), zeros(2), amplifier,
            states, nonoise(2))[1] ≈ Vs
        @test qeof(amplifier; inputnoise = states)[1, 1] ≈ G/(2Vs)
        @test qe ≈ abs2.(S) ./ (vec(sum(abs2, S; dims = 2)) .+ 2 .* n1.symmetrized)
        @test qeof(S) ≈ abs2.(S) ./ vec(sum(abs2, S; dims = 2))
        cm = cmof(S, w, n0)
        colsigns = [sign(w[(j-1) % m + 1]) for j in 1:2*m]
        @test cm ≈ vec(sum(abs2.(S) .* transpose(colsigns); dims = 2)) .+ n0.signed
        # the scratch is the caller's
        qe2 = similar(qe); cm2 = similar(cm)
        JosephsonCircuits.calcqe!(qe2, S, n1; inputnoise = fill(0.5, 2*m),
            vout = zeros(2*m), comp = zeros(2*m))
        JosephsonCircuits.calccm!(cm2, S, w, n0; comp = zeros(2*m))
        @test qe2 == qe && cm2 == cm
    end

    @testset "calcqe! errors" begin
        @test_throws(
            DimensionMismatch,
            JosephsonCircuits.calcqe!(Float64[1 2;3 4],ComplexF64[1 2 3;4 5 6],nonoise(2);
                inputnoise = fill(0.5, 3)))
        @test_throws(
            DimensionMismatch,
            JosephsonCircuits.calcqe!(Float64[1 2;3 4],ComplexF64[1 2;3 4],nonoise(3);
                inputnoise = fill(0.5, 2)))
    end

    @testset "calcqeideal!" begin
        @test_throws(
            DimensionMismatch,
            JosephsonCircuits.calcqeideal!([1 2;3 4],[1 2 3;4 5 6]))
    end

    @testset "thermal occupations and their temperatures" begin
        # the Bose occupation diverges at zero frequency above zero
        # temperature, a temperature is nonnegative, and at zero frequency
        # no temperature has a finite positive occupation
        @test thermaloccupation(0.0, 0.3) == Inf
        @test thermaloccupation(0.0, 0.0) == 0.0
        @test_throws ArgumentError thermaloccupation(2pi*5e9, -0.05)
        @test_throws ArgumentError thermaloccupation(2pi*5e9, NaN)
        @test effectivetemperature(0.0, 0.0) == 0.0
        @test_throws ArgumentError effectivetemperature(0.0, 1.0)
    end

    @testset "calcCnoise! errors" begin
        @test_throws(
            DimensionMismatch,
            JosephsonCircuits.calcCnoise!([1 2;3 4],[1 2 3;4 5 6]))
    end

    @testset "calcCnoise! into a covariance of another type" begin
        # a real covariance takes complex scattering parameters whose
        # covariance is real: (1 - 1/4)/2 for a reflection of 0.5im; and a
        # floating point one takes small integers without overflow
        @test JosephsonCircuits.calcCnoise!(zeros(1, 1), fill(0.5im, 1, 1)) == [0.375;;]
        S = [0 0.5im; 0.5 0]
        @test JosephsonCircuits.calcCnoise!(zeros(2, 2), S) ==
            real(JosephsonCircuits.calcCnoise(S))
        @test JosephsonCircuits.calcCnoise!(zeros(2, 2), Int8[0 15; 15 0]) ==
            JosephsonCircuits.calcCnoise([0.0 15; 15 0])
    end

    @testset "noise wave covariance matrice and QE" begin

        # numeric
        N = 3
        for i in 1:N
            indices = collect(1:N)
            popat!(indices,i)

            # generate the `S` matrices: a random unitary, the scattering
            # parameter matrix of a lossless network
            S = Matrix(qr(randn(Random.default_rng(), Complex{Float64}, N, N)).Q)

            # pick one port and imagine that it is a resistor with
            # resistance equal to the port impedance. Snoise represents noise emerging
            # from the resistor and propagating to the other ports.
            Snoise = transpose(S[indices,i])

            # the noise covariance the resistor's channel, in its vacuum,
            # puts at the other ports
            C = zeros(ComplexF64, N - 1, N - 1)
            JosephsonCircuits.calcnoisecovariance!(C, Matrix(Snoise),
                fill(0.5, 1))

            # test that the QE's are equal for the original network and the
            # reduced network, with the scattering parameter based QE calculation
            QE1 = qeof(S)[indices,indices]
            QE2 = qeof(S[indices,indices], reductionof(Snoise, [1]))
            @test isapprox(QE1,QE2; rtol = 1e-12)

            # test the QE computed from the diagonal of the covariance is the
            # same
            fromC = nonoise(N - 1)
            fromC.symmetrized .= real(diag(C))
            QE3 = qeof(S[indices,indices], fromC)
            @test isapprox(QE1,QE3; rtol = 1e-12)
        end

    end

    @testset "ports which share a node" begin
        # P1 from n1 to ground and P2 from n1 to n2, with R1 from n1 to
        # ground and R2 in parallel with C from n2 to ground. A current I2
        # into P2 enters n1 and leaves n2, so V1 = R1*(I1 + I2) and
        # V2 = R1*(I1 + I2) + Z2*I2; with P2 written from n2 to n1 both its
        # voltage and its current change sign.
        R1, R2, C, Z0 = 30.0, 70.0, 0.1e-12, 50.0
        ws = 2*pi*[3e9, 5e9]
        for (p2, sgn) in (((1, 2), 1), ((2, 1), -1))
            c = Circuit([(:P1, 1, 0, Port(1; Z0)), (:P2, p2..., Port(2; Z0)),
                (:R1, 1, 0, Resistor(R1)), (:R2, 2, 0, Resistor(R2)),
                (:C, 2, 0, Capacitor(C))])
            sol = hblinsolve(ws, c; keyedarrays = false)
            for (m, w) in enumerate(ws)
                Z2 = 1/(1/R2 + im*w*C)
                Z = ComplexF64[R1 sgn*R1; sgn*R1 R1+Z2]
                @test isapprox(sol.S[:,:,m], (Z - Z0*I)/(Z + Z0*I);
                    atol = 1e-12)
            end
            # the commutation relations of a passive network, which read
            # the noise of the two resistors through the same input waves
            @test isapprox(sol.CM, ones(2, length(ws)); atol = 1e-12)
            # the pump solve driven at either port gives that port's
            # column, and credits nothing to the port which shares its node
            w = ws[2]
            Z2 = 1/(1/R2 + im*w*C)
            Sref = (ComplexF64[R1 sgn*R1; sgn*R1 R1+Z2] - Z0*I)/
                (ComplexF64[R1 sgn*R1; sgn*R1 R1+Z2] + Z0*I)
            for port in (1, 2)
                Sp = hbnlsolve((w,), (1,),
                    [(mode = (1,), port = port, current = 1e-6)], c;
                    keyedarrays = false).S
                @test isapprox(Sp[:, port], Sref[:, port]; atol = 1e-12)
                @test iszero(Sp[:, 3 - port])
            end
        end
    end

    @testset "an active element in the commutation relations" begin
        # a port of 50 ohms across a resistance of -100 ohms reflects
        # S = (1/50 + 1/100)/(1/50 - 1/100) = 3, and the channel of the
        # resistance, which emits the conjugate of a mode, carries the rest
        # of the commutator: 9 - 8 = 1, the sign of the mode frequency;
        # written as a number or as a function of the frequency
        ws = 2*pi*[4e9, 5e9]
        oneport(x) = hblinsolve(ws, Circuit([(:p1, 1, 0, Port(1)),
            (:x, 1, 0, x)]); returnSnoise = true, keyedarrays = false)
        for rn in (Resistor(-100.0), Resistor(FrequencyDependent(w -> -100.0)))
            one = oneport(rn)
            @test isapprox(one.S[1, 1, :], [3, 3]; atol = 1e-12)
            @test isapprox(vec(sum(abs2, one.Snoise; dims = 1)), [8, 8];
                atol = 1e-12)
            @test isapprox(one.CM, ones(1, 2); atol = 1e-12)
        end
        # a capacitance with gain, whose admittance i w C has a negative
        # real part: S = (1 - 50 i w C)/(1 + 50 i w C), more than one in
        # magnitude, and the commutator one
        C = 1e-12*(1 + 0.1im)
        gain = oneport(Capacitor(C))
        @test isapprox(gain.S[1, 1, :], [(1 - 50im*w*C)/(1 + 50im*w*C)
            for w in ws]; atol = 1e-12)
        @test all(>(1), abs.(gain.S[1, 1, :]))
        @test isapprox(gain.CM, ones(1, 2); atol = 1e-12)
        # in an amplifier whose idlers are at negative frequencies, beside
        # a passive resistance: the sign of each mode's frequency, with the
        # negative resistance as a number and as a function
        wp = (2*pi*4.75001e9,)
        jpa(rn) = Circuit([(:p1, 1, 0, Port(1)),
            (:cc, 1, 2, Capacitor(100e-15)),
            (:jj, 2, 0, JosephsonJunction(1000e-12)),
            (:cj, 2, 0, Capacitor(1000e-15)), (:r, 2, 0, Resistor(5.0e4)),
            (:rn, 2, 0, rn)])
        ws = 2*pi*[4.6e9, 4.75e9]
        for rn in (Resistor(-1.0e5), Resistor(FrequencyDependent(w -> -1.0e5)))
            sol = hbsolve(ws, wp,
                [(mode = (1,), port = 1, current = 0.00565e-6)], (2,), (8,),
                jpa(rn); keyedarrays = false).linearized
            wmodes = [w + m[1]*wp[1] for m in sol.modes, w in ws]
            @test any(<(0), wmodes)
            @test isapprox(sol.CM, sign.(wmodes); atol = 1e-10)
        end
    end

    @testset "an infinite resistance is no noise channel" begin
        # an open stamps no conductance and carries no current, so the
        # circuit with one has the outputs of the circuit without it
        ws = 2*pi*[4e9, 5e9]
        base = [(:p1, 1, 0, Port(1)), (:r, 1, 0, Resistor(100.0)),
            (:c, 1, 0, Capacitor(1e-12))]
        sol(c) = hblinsolve(ws, Circuit(c); returnSnoise = true,
            keyedarrays = false)
        with = sol(vcat(base, [(:ropen, 1, 0, Resistor(Inf))]))
        without = sol(base)
        for name in (:S, :Snoise, :QE, :CM)
            @test getfield(with, name) == getfield(without, name)
        end
    end

    @testset "a branch open at one frequency of a sweep" begin
        # a resistance infinite, or a lossy capacitance zero, below 4.5 GHz
        # is a noise channel of the sweep that carries nothing at 4 GHz:
        # there the outputs are those of the port alone, and at 5 GHz those
        # of a sweep of that frequency alone; either order of the sweep
        sol(ws, c) = hblinsolve(ws, Circuit(c); returnSnoise = true,
            returnVout = true, keyedarrays = false)
        wo, wl = 2*pi*4e9, 2*pi*5e9
        port = [(:p1, 1, 0, Port(1))]
        alone = sol([wo], port)
        for x in (Resistor(FrequencyDependent(w -> w < 2*pi*4.5e9 ? Inf : 50.0)),
                Capacitor(FrequencyDependent(w ->
                    w < 2*pi*4.5e9 ? 0.0im : 1e-12*(1 - 0.1im))))
            c = vcat(port, [(:x, 1, 0, x)])
            lossy = sol([wl], c)
            for (ws, o, l) in (([wo, wl], 1, 2), ([wl, wo], 2, 1))
                s = sol(ws, c)
                @test s.Snoise[:, :, o] == zeros(1, 1)
                for name in (:S, :QE, :CM, :Vout)
                    v = getfield(s, name)
                    @test selectdim(v, ndims(v), o) ==
                        selectdim(getfield(alone, name), ndims(v), 1)
                    @test isapprox(selectdim(v, ndims(v), l),
                        selectdim(getfield(lossy, name), ndims(v), 1);
                        rtol = 1e-12)
                end
                @test isapprox(s.Snoise[:, :, l], lossy.Snoise[:, :, 1];
                    rtol = 1e-12)
            end
        end
    end

    @testset "a reference impedance written as a BigFloat" begin
        # the waves are computed in the solve's precision whatever number
        # the impedance is written as: the reflection of a resistor beside
        # an inductor, and the commutation relation of their noise
        R, L, w = 30.0, 1e-9, 2*pi*5e9
        Z = 1/(1/R + 1/(im*w*L))
        c = Circuit([(:P1, 1, 0, Port(1; Z0 = big"50.0")),
            (:R1, 1, 0, Resistor(R)), (:L1, 1, 0, Inductor(L))])
        sol = hblinsolve([w], c; keyedarrays = false)
        @test isapprox(sol.S[1, 1, 1], (Z - 50)/(Z + 50); atol = 1e-12)
        @test isapprox(sol.CM[1, 1], 1; atol = 1e-12)
    end

end
