using JosephsonCircuits
using LinearAlgebra
using SparseArrays
using Random
using Test
isdefined(Main, :flatapprox) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

# The scattering blocks and the transmission lines in time: constant
# blocks, rational blocks and ideal lines with their delays, on the
# stepping, the tangent and the adjoint. The fit which builds a rational
# block is in circuit/vectorfit.jl and the core of the solver in
# transient/solve.jl; the files are separate so that they run on
# different workers.
@testset "scattering blocks and transmission lines in time" begin
    JC = JosephsonCircuits
    rc = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12))])

    @testset "constant scattering blocks" begin
        # a real constant block is its hybrid rows on auxiliary port
        # currents, nothing inverted: a through is a wire, an attenuator
        # equals its resistive network at equal and unequal reference
        # impedances, a short and an open are exact, and a circulator, a
        # lossless nonreciprocal block, makes the operator unsymmetric,
        # which the transposed solves of the adjoint must follow
        function pinetwork(S, R)
            Rh = Diagonal(sqrt.(R))
            Y = inv(Rh)*(I - S)*inv(I + S)*inv(Rh)
            return (1/(Y[1, 1] + Y[1, 2]), -1/Y[1, 2], 1/(Y[2, 2] + Y[2, 1]))
        end
        drive(t) = t <= 0 ? 0.0 : 1e-6*sinpi(t/1e-9)^2*sinpi(2*4e9*t)
        T, dt = 1e-9, 2e-12
        run(c; kw...) = transientsolve(transientproblem(c; sources = [TransientSource(1, drive)]), (0.0, T); dt,
            rtol = 1e-12, kw...)
        through = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12)),
            (:thru, 1, 2, ScatteringParameters([0.0 1.0; 1.0 0.0]; zref = 50.0)),
            (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        wire = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12)), (:rw, 1, 2, Resistor(1e-3)),
            (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        pt = transientproblem(through; sources = [TransientSource(1, drive)])
        @test length(pt.blocks) == 1 && pt.Naux == 2 && pt.inertialess == [[3], [4]] && isempty(pt.algebraic)
        st, sw = run(through), run(wire)
        @test st.outgoing ≈ sw.outgoing rtol=1e-4
        @test st.voltage[1, :] ≈ st.voltage[2, :] rtol=1e-12
        @test st.stats.factorizations == 1
        for (g, R) in ((0.5, [50.0, 50.0]), (0.7, [50.0, 75.0]))
            Sa = [0.0 g; g 0.0]
            r1, rs, r2 = pinetwork(Sa, R)
            att = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12)), (:jj, 1, 0, JosephsonJunction(2e-9)),
                (:att, 1, 2, ScatteringParameters(Sa; zref = R)), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = R[2]))])
            res = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12)), (:jj, 1, 0, JosephsonJunction(2e-9)),
                (:r1, 1, 0, Resistor(r1)), (:rs, 1, 2, Resistor(rs)), (:r2, 2, 0, Resistor(r2)),
                (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = R[2]))])
            @test run(att).outgoing ≈ run(res).outgoing rtol=1e-12
        end
        short = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12)), (:l, 1, 2, Inductor(1e-9)),
            (:sh, 2, ScatteringParameters(fill(-1.0, 1, 1); zref = 50.0))])
        grounded = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12)), (:l, 1, 0, Inductor(1e-9))])
        @test run(short).outgoing ≈ run(grounded).outgoing rtol=1e-12
        open = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12)),
            (:op, 1, ScatteringParameters(fill(1.0, 1, 1); zref = 50.0))])
        alone = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12))])
        @test run(open).outgoing ≈ run(alone).outgoing rtol=1e-12
        # a block that depends on frequency has no realization
        @test_throws ArgumentError transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:f, 1, 2, ScatteringParameters(w -> [0.0 exp(-im*w*1e-12); exp(-im*w*1e-12) 0.0]; nports = 2, zref = 50.0)),
            (:p2, 2, 0, Port(2; Z0 = 50.0))]))
        # the circulator
        Sc = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
        circ = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)),
            (:circ, 1, 2, 3, ScatteringParameters(Sc; zref = 50.0)),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(1e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0)),
            (:c3, 3, 0, Capacitor(0.2e-12)), (:p3, 3, 0, Port(3; Z0 = 50.0))])
        probe(t, k) = 1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k)
        pc = transientproblem(circ; sources = [TransientSource(1, drive), TransientSource(2, t -> 0.0), TransientSource(3, t -> 0.0)])
        rec = transientsolve(pc, (0.0, T); dt, rtol = 1e-12, record = :phases)
        energy = vec(sum(abs2, rec.outgoing; dims = 2))
        @test energy[2] > 5energy[3] > 5energy[1]
        currents = [probe(t, k) for k in 1:3, t in rec.times]
        tg = transienttangent(rec, currents)
        eps = 1e-4
        shifted(s) = transientproblem(circ; sources = [TransientSource(k, let k = k; t -> (k == 1 ? drive(t) : 0.0) + s*eps*probe(t, k); end) for k in 1:3])
        sp = transientsolve(shifted(1), (0.0, T); dt, rtol = 1e-12)
        sm = transientsolve(shifted(-1), (0.0, T); dt, rtol = 1e-12)
        @test tg.outgoing ≈ (sp.outgoing .- sm.outgoing) ./ (2eps) rtol=1e-6
        weights = [cospi(2*1.7e9*t + k) for k in 1:3, t in rec.times]
        ad = transientadjoint(rec, weights)
        @test sum(weights .* tg.outgoing) ≈ sum(ad.currents .* currents) rtol=1e-9
        cps = transientsolve(pc, (0.0, T); dt, rtol = 1e-12, record = :checkpoints, checkpointevery = 25)
        @test transienttangent(cps, currents).outgoing ≈ tg.outgoing rtol=1e-9
        @test transientadjoint(cps, weights).currents ≈ ad.currents rtol=1e-9
        half = transientproblem(pc; sources = [TransientSource(1, t -> drive(t)/2), TransientSource(2, t -> 0.0), TransientSource(3, t -> 0.0)])
        b = transientsolve([pc, half], (0.0, T); dt, rtol = 1e-12, record = :phases)
        @test b.voltage[:, :, 1] == rec.voltage
        @test transientadjoint(b, weights).currents[:, :, 1] ≈ ad.currents rtol=1e-9
        # the JPA behind a 3 dB pad against the linearized solver
        g = 10^(-3/20)
        jpa = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:att, 1, 2, ScatteringParameters([0.0 g; g 0.0]; zref = 50.0)),
            (:cc, 2, 3, Capacitor(100e-15)), (:jj, 3, 0, JosephsonJunction(1000e-12)), (:cj, 3, 0, Capacitor(1000e-15))])
        fp, Ip, fs = 4.75001e9, 0.00565e-6, 4.76e9
        hb = hbsolve(2pi*[fs], (2pi*fp,), [(mode = (1,), port = 1, current = Ip)], (8,), (16,), jpa)
        s11 = hb.linearized.S((0,), 1, (0,), 1, 1)
        rise(t) = t <= 0 ? 0.0 : t >= 2e-9 ? 1.0 : (1 - cospi(t/2e-9))/2
        pj = transientproblem(jpa; sources = [TransientSource(1, t -> 2Ip*rise(t)*cospi(2fp*t))])
        steps = 80
        h = 1/(steps*fp)
        pump = transientsolve(pj, (0.0, 300steps*h); dt = h, record = :checkpoints)
        cur = zeros(1, length(pump.times), 2)
        cur[1, :, 1] .= rise.(pump.times) .* cospi.(2fs .* pump.times)
        cur[1, :, 2] .= rise.(pump.times) .* sinpi.(2fs .* pump.times)
        sig = transienttangent(pump, cur)
        last = length(pump.times) - steps + 1:length(pump.times)
        v = sig.voltage[1, last, 1] .+ im .* sig.voltage[1, last, 2]
        S11 = 2*sum(v .* cispi.(-2fs .* pump.times[last]))/steps/50 - 1
        @test S11 ≈ s11 rtol=2e-4
    end


    @testset "rational scattering blocks" begin
        # a passive rational multiport, the form a vector fit delivers: the
        # series inductor between 50 ohm ports as a one state realization
        # is exact at every frequency in the linearized solver and, with
        # the exact elimination of its stage states, in time, where it
        # equals the explicit inductor to roundoff at every step size;
        # unstable and active realizations are refused
        R0, L = 50.0, 2e-9
        a = 2R0/L
        u = [1.0, -1.0]
        block = RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
        @test block.provider isa JC.RationalScatteringProvider && block.nports == 2
        w = 2pi*3e9
        S = zeros(ComplexF64, 2, 2, 1)
        JC.evaluateprovider!(S, block.provider, [w])
        @test S[:, :, 1] ≈ [im*w*L 2R0; 2R0 im*w*L] ./ (im*w*L + 2R0) rtol=1e-12
        @test_throws ArgumentError RationalScattering(fill(a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
        @test_throws ArgumentError RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-2a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
        # The passivity test finds the crossings of one by the crossing
        # test and tests the largest singular value between them, not at
        # them: a block active below its crossing, S = 2/(s + 1) with
        # S(0) = 2, is refused, and so is a resonance peaking at 1.05
        # over three percent of its frequency, which samples miss; one
        # peaking at 0.9 is accepted; a lossless block is certified at
        # more frequencies than its degree
        @test_throws ArgumentError RationalScattering(fill(-1.0, 1, 1), ones(1, 1), fill(2.0, 1, 1), zeros(1, 1))
        Ar, Br = [-0.05 1.0; -1.0 -0.05], [0.0; 1.0;;]
        @test_throws ArgumentError RationalScattering(Ar, Br, [1.05*0.1 0.0], zeros(1, 1))
        @test RationalScattering(Ar, Br, [0.9*0.1 0.0], zeros(1, 1)) isa ScatteringParameters
        # to the dissipation of its tolerance, as its samples would be: a
        # peak of 1.007 at zero frequency, a dissipation of -0.014, is
        # refused at an atol of 1e-2, under one plus that atol
        @test_throws ArgumentError RationalScattering(fill(-1.0, 1, 1), ones(1, 1), fill(1.007, 1, 1), zeros(1, 1); atol = 1e-2)
        # the crossings of one in rad/s, as passivityassessment finds them
        crossingsof(A, B, C, D) = (b = JC.balancedrealization(A, B, C);
            JC.unitcrossings(b[1], b[2], b[3], D) .* b[4])
        crossings = crossingsof(Ar, Br, [1.05*0.1 0.0], zeros(1, 1))
        @test length(crossings) == 2 && 0.98 < crossings[1] < 1.0 < crossings[2] < 1.02
        @test isempty(crossingsof(Ar, Br, [0.9*0.1 0.0], zeros(1, 1)))
        # the balancing scales exactly, so a state matrix in real Schur
        # form, as a fit's is, stays in it: a rotation's two diagonal
        # entries, scaled by different states' scales, the output of one
        # far above its input, are still equal
        let Aq = [-0.3 -2.0 0.0; 2.0 -0.3 0.0; 0.0 0.0 -1.1]
            @test JC.isquasitriangular(first(JC.balancedrealization(Aq, [0.01 0.0; 0.2 0.9; 0.4 0.3],
                [40.0 0.3 0.2; 30.0 0.8 0.6])))
        end
        # and a state which nothing drives or nothing sees, with no part in
        # the response, is cleared: one whose only output or input stands
        # at either end of the exponent range leaves a block of zero
        # response, which is passive
        for (Bz, Cz) in ((zeros(1, 1), fill(7e-309, 1, 1)), (fill(1.4e308, 1, 1), zeros(1, 1)))
            @test RationalScattering(fill(-1.0, 1, 1), Bz, Cz, zeros(1, 1)) isa ScatteringParameters
        end
        # but no state with a part in it is scaled out of the response: an
        # input at floatmax with an output of 7e-309 is 1.26/(s + 1), which
        # is active and refused, and two inputs at floatmax, whose row's
        # norm overflows, with an output of 1e-309 peak at 0.254 and are
        # accepted
        let Aw = fill(-1.0, 1, 1)
            @test JC.passivityassessment(Aw, fill(floatmax(), 1, 1), fill(7e-309, 1, 1), zeros(1, 1)).verdict === :active
            @test_throws ArgumentError RationalScattering(Aw, fill(floatmax(), 1, 1), fill(7e-309, 1, 1), zeros(1, 1))
            wide = JC.passivityassessment(Aw, fill(floatmax(), 1, 2), [1e-309; 0.0;;], zeros(2, 2))
            @test wide.verdict === :passive
            @test wide.lower ≈ sqrt(2)*(floatmax()*1e-309) rtol = 1e-12
            @test RationalScattering(Aw, fill(floatmax(), 1, 2), [1e-309; 0.0;;], zeros(2, 2)) isa ScatteringParameters
        end
        # A state matrix not in Schur form is factored after the balancing,
        # which scales its couplings with its inputs and outputs: two all
        # pass sections in cascade, of Q 1e5 at 1 rad/s and of Q 30 at
        # 1.37 rad/s, a state of each with no input, are lossless at every
        # frequency, and are accepted as passive and as lossless
        let section = (w0, Q) -> (k = w0/Q; α = -k/2; β = sqrt(w0^2 - α^2);
                ([α -β; β α], [sqrt(2k); 0.0;;], [-sqrt(2k) -sqrt(2k)*α/β], ones(1, 1)))
            (A1, B1, C1, D1), (A2, B2, C2, D2) = section(1.0, 1e5), section(1.37, 30.0)
            @test RationalScattering([A1 zeros(2, 2); B2*C1 A2], [B1; B2*D1], [D2*C1 C2], D2*D1;
                noise = Lossless()) isa ScatteringParameters
        end
        # Where the feedthrough stands clear of one the crossings come from
        # the Hamiltonian matrix, which inverts `I - D'D`, and nearer one
        # from the pencil, which inverts nothing. With a feedthrough of one
        # half the two agree; with one 1e-6 under one, where the
        # Hamiltonian's eigenvalues at the crossings can leave the axis,
        # the crossings found are those of a dense sweep of `|S|`, bisected.
        let Cr = [1.05*0.1 0.0]
            An, Bn, Cn, _ = JC.balancedrealization(Ar, Br, Cr)
            ch = JC.hamiltoniancrossings(An, Bn, Cn, fill(0.5, 1, 1))
            cp = JC.pencilcrossings(An, Bn, Cn, fill(0.5, 1, 1))
            @test length(ch) == length(cp) >= 2
            @test ch ≈ cp rtol = 1e-10
            Dn = fill(1 - 1e-6, 1, 1)
            above(w) = abs(only(Dn + Cr*((im*w*I - Ar) \ Br))) > 1
            grid = range(0.0, 3.0; length = 30001)
            truth = Float64[]
            for k in 1:length(grid) - 1
                a, b = grid[k], grid[k + 1]
                above(a) == above(b) && continue
                for _ in 1:60
                    c = (a + b)/2
                    above(c) == above(a) ? (a = c) : (b = c)
                end
                push!(truth, (a + b)/2)
            end
            found = crossingsof(Ar, Br, Cr, Dn)
            @test !isempty(truth) && length(found) == length(truth)
            @test found ≈ truth rtol = 1e-8
        end
        # The same on 128 resonances between eight ports, whose pencil has
        # order 528, at which the blocked QZ of LAPACK's ggev3 writes past
        # the end of its eigenvalue arrays.
        let npairs = 128, m = 8
            A = zeros(2npairs, 2npairs)
            for k in 1:npairs
                w = 1 + 9*(k - 1)/(npairs - 1)
                A[2k - 1:2k, 2k - 1:2k] = [-0.02w w; -w -0.02w]
            end
            B = [sin(i*j + 1.0) for i in 1:2npairs, j in 1:m]
            C = [0.05*cos(2i + 3j + 0.5) for i in 1:m, j in 1:2npairs]
            An, Bn, Cn, _ = JC.balancedrealization(A, B, C)
            ch = JC.hamiltoniancrossings(An, Bn, Cn, Matrix(0.5I, m, m))
            cp = JC.pencilcrossings(An, Bn, Cn, Matrix(0.5I, m, m))
            @test length(ch) == length(cp) >= 2
            @test ch ≈ cp rtol = 1e-10
        end
        # nothing is inferred about a rational block's loss, and a declared
        # Lossless() is validated by the norms of the block and its inverse
        @test !JC.provablylossless(block) && JC.losslessnorms(block.provider)
        @test !JC.losslessnorms(RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-0.5a .* u, 2, 1), zeros(2, 2); zref = 50.0).provider)
        @test_throws ArgumentError RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-0.5a .* u, 2, 1), zeros(2, 2); zref = 50.0, noise = Lossless())
        # with every squared singular value within atol of one, as a scalar
        # sample's: (s + d)/(s + 1) dips to d at zero frequency, which a
        # dissipation of atol - atol^2/2 keeps and one of atol + atol^2/2
        # breaks
        for atol in (1e-2, 1e-4)
            dipping(d) = RationalScattering(fill(-1.0, 1, 1), ones(1, 1), fill(d - 1, 1, 1), ones(1, 1); atol, noise = Lossless())
            @test dipping(sqrt(1 - atol + atol^2/2)) isa ScatteringParameters
            @test_throws ArgumentError dipping(sqrt(1 - atol - atol^2/2))
        end
        # and bounded from above alone at an atol of one or more, which
        # bounds no singular value from below: a feedthrough of zero, which
        # has no inverse, is built
        for atol in (1.0, 2.0)
            @test RationalScattering(fill(-1.0, 1, 1), ones(1, 1), fill(0.5, 1, 1), zeros(1, 1); atol, noise = Lossless()) isa ScatteringParameters
        end
        # The passivity correction solves inequalities, and nonnegative
        # multipliers are only half of what that takes: the correction
        # has to meet the constraints too, since a constraint retired
        # from the working set can still be violated by the correction.
        # Four constraints in four unknowns whose answer keeps the
        # first, third and fourth active: feasibility and
        # complementarity are both checked.
        Aqp = [-1.1906621828062782 0.42012187633737086 -0.6172507381537534 -1.4612716694208;
               -0.23945086068732713 1.0930588528521001 -0.7800231394880406 1.5077262436554324;
               -0.13120004932279417 0.08933336796773754 -0.8860335576592437 0.3404464422612151;
               -1.2936863507016898 1.2907917529108746 -0.010470479326517982 -0.45829556655455883]
        bqp = [-0.7128670438978472, -0.7794876860372566, -1.411668334100207, -0.4487100476703757]
        μqp, okqp = JC.dualactiveset(Symmetric(Aqp*transpose(Aqp)), bqp)
        xqp = -(transpose(Aqp)*μqp)
        @test okqp
        @test all(>=(0), μqp)                              # dual feasibility
        @test maximum(Aqp*xqp .- bqp) <= 1e-9              # primal feasibility
        @test all(k -> μqp[k]*(bqp[k] - (Aqp*xqp)[k]) <= 1e-9, 1:4)   # complementarity
        @test findall(>(1e-10), μqp) == [1, 3, 4]
        @test xqp ≈ [0.3000041255892028, -0.1742802574578624,
                     1.381323342946531, -0.39019323846030324] rtol=1e-7
        # Constraints with parallel gradients and different bounds
        # cannot both hold with equality, and only one of them is active
        # at the answer, so a dependent working set cannot be solved as
        # equalities. `min x'x/2` subject to `2x <= -2` and `x <= -1.5`
        # is the smallest case: the answer is `x = -1.5`, with the first
        # constraint slack.
        depsolve = (Ad, bd) -> begin
            μd, okd = JC.dualactiveset(Symmetric(Ad*transpose(Ad)), bd)
            xd = -(transpose(Ad)*μd)
            (xd, okd, maximum(Ad*xd .- bd))
        end
        for (Ad, bd, want) in (
                (reshape([2.0, 1.0], 2, 1), [-2.0, -1.5], [-1.5]),      # first redundant
                (reshape([2.0, 1.0], 2, 1), [-3.0, -1.0], [-1.5]),      # second redundant
                (reshape([1.0, 1.0], 2, 1), [-1.0, -1.0], [-1.0]),      # exact duplicates
                (reshape([1.0, 2.0, 0.5], 3, 1), [-1.0, -3.0, -0.4], [-1.5]),
                ([1.0 0.0; 2.0 0.0; 0.0 1.0], [-1.0, -3.0, -0.5], [-1.5, -0.5]))
            xd, okd, vd = depsolve(Ad, bd)
            @test okd
            @test vd <= 1e-12                       # feasible
            @test xd ≈ want atol=1e-10              # and the least such
        end
        # and the thresholds are relative to the constraints, not to
        # one: a correction to a block with little loss has them at
        # 1e-10, where a threshold with a unit floor would admit nothing
        for ε in (1.0, 1e-6, 1e-10, 1e-12)
            xs2, ok2, v2 = depsolve(reshape([2.0, 1.0], 2, 1), [-2.0ε, -1.5ε])
            @test ok2
            @test v2 <= 1e-12*ε
            @test only(xs2) ≈ -1.5ε rtol=1e-9
        end
        # opposed parallel rows are infeasible together, and are reported
        # as unsolved rather than as a correction
        _, okx, vx = depsolve(reshape([1.0, -1.0], 2, 1), [-1.0, -1.0])
        @test !okx && vx > 0
        # and it is the least correction, not merely a feasible one: on
        # problems small enough to enumerate, it matches the best over
        # every active set which is feasible at all
        # deterministic rather than seeded, so the case set does not move
        # with the version of the random number stream
        let
            for trial in 1:40
                mq = 2 + trial % 3
                nq = mq + trial % 4
                Aq = [sinpi(0.37*(i + 3j + 5trial)) + 0.4*cospi(0.11*(2i + j + trial))
                      for i in 1:mq, j in 1:nq]
                bq = [-(0.2 + abs(sinpi(0.29*(k + trial)))) for k in 1:mq]
                μq, okq = JC.dualactiveset(Symmetric(Aq*transpose(Aq)), bq)
                xq = -(transpose(Aq)*μq)
                @test okq && maximum(Aq*xq .- bq) <= 1e-8
                best = Inf
                for mask in 1:(2^mq - 1)
                    act = [k for k in 1:mq if (mask >> (k - 1)) & 1 == 1]
                    Aa = Aq[act, :]
                    rank(Aa) < length(act) && continue
                    xc = transpose(Aa)*(Symmetric(Aa*transpose(Aa)) \ bq[act])
                    maximum(Aq*xc .- bq) <= 1e-9 && (best = min(best, norm(xc)))
                end
                @test norm(xq) <= best*(1 + 1e-8)
            end
        end
        # The passivity test finds a peak however narrow, by a search at the
        # poles and the crossing test of its level: an all pass times a
        # notch or a peak of relative width 1e-4 to 1e-7, deviating from
        # unitarity by the square of the width between samples and by one at
        # its center. The peaks are refused at their true norm of two,
        # declared lossless or not, the notches accepted, and the notches
        # are not certified lossless, so their loss keeps its noise in the
        # linearized solver: a notch absorbing at 1 rad/s emits the noise of
        # that loss there.
        for epsilon in (1e-4, 1e-6, 1e-7), sgn in (-1.0, 1.0)
            An = [0.0 1.0; -1.0 -2epsilon]
            Cn = [0.0 sgn*2epsilon]
            Am = [An zeros(2, 1); Cn fill(-10.0, 1, 1)]
            Bm = [0.0; 1.0; 1.0;;]
            Cm = [Cn fill(-20.0, 1, 1)]
            Dm = ones(1, 1)
            (; verdict, lower, frequency) = JC.passivityassessment(Am, Bm, Cm, Dm)
            if sgn > 0
                @test verdict === :active
                @test lower ≈ 2 rtol=1e-6
                @test frequency ≈ 1 rtol=1e-6
                @test_throws ArgumentError RationalScattering(Am, Bm, Cm, Dm)
                @test_throws ArgumentError RationalScattering(Am, Bm, Cm, Dm; noise = Lossless())
            else
                @test !JC.losslessnorms(JC.RationalScatteringProvider(Am, Bm, Cm, Dm))
                @test verdict !== :active
                @test lower ≈ 1 rtol=1e-6
                notch = RationalScattering(Am, Bm, Cm, Dm)
                hbn = hblinsolve([1.0], Circuit(Any[(:p, 1, 0, Port(1)), (:block, 1, notch)]); keyedarrays = false, returnCnoise = true)
                @test abs(hbn.S[1, 1, 1]) < 1e-6
                @test real(hbn.Cnoise[1, 1, 1]) ≈ 1/2 rtol=1e-8
            end
        end
        let twice = JC.passivityassessment(fill(-1.0, 1, 1), ones(1, 1), fill(2.0, 1, 1), zeros(1, 1))
            @test twice.verdict === :active && twice.frequency == 0 && isinf(twice.upper)
            @test twice.lower ≈ 2 rtol=1e-8
        end
        # A resonance peaks near its pole's frequency but not at it, and for
        # a narrow one the difference is larger than the tolerance being
        # tested: `k/(s^2 + 2 z s + 1)` with `z = 3e-4` and `k` set to put
        # the exact peak at `1 + 2e-8` evaluates to 1.0000000087 at the pole
        # frequency itself, under the level of an atol of 2e-8,
        # `sqrt(1 + 2e-8)`, one plus 1e-8, and the search around each pole
        # finds the peak.
        let z = 3e-4, kk = (1 + 2e-8)*2z*sqrt(1 - z^2)
            Ah = [0.0 1.0; -1.0 -2z]
            Bh = reshape([0.0, kk], 2, 1)
            Ch = reshape([1.0, 0.0], 1, 2)
            Dh = zeros(1, 1)
            wpk = sqrt(1 - 2z^2)
            peak = abs(only(Dh + Ch*((im*wpk*I - Ah) \ Bh)))
            @test peak ≈ 1 + 2e-8 rtol=1e-9
            local assessed = JC.passivityassessment(Ah, Bh, Ch, Dh; atol = 2e-8)
            @test assessed.verdict === :active
            @test assessed.lower ≈ peak rtol=1e-12       # the peak itself, not a probe near it
            @test_throws ArgumentError RationalScattering(Ah, Bh, Ch, Dh; zref = 50.0, atol = 2e-8)
            # The crossing test resolves the crossings of a level only so
            # far as the roundoff lets their eigenvalues stand apart on the
            # axis: at one, 2e-8 under the peak, the pair of eigenvalues sits
            # off the axis by about 6e-8 in theory and by the roundoff of a
            # nearly double eigenvalue in practice, against an on-axis test
            # of 2e-8, so that it is resolved or lost with the platform; a
            # pair that is resolved straddles the peak.
            atone = crossingsof(Ah, Bh, Ch, Dh)
            @test isempty(atone) || (length(atone) == 2 && atone[1] < wpk < atone[2])
        end
        # A peak need not be near any pole, so the probe grid has to
        # span the magnitudes of the poles the system has rather than
        # fixed decades: `k s/((s + a)(s + b))` with `a = 2.76e-5`,
        # `b = 1` and `k = (1 + 2e-8)(a + b)` peaks at
        # `sqrt(a b) = 5.3e-3`, decades from both poles, which are
        # real; at an atol of 2e-8 it stands 1e-8 over the level.
        let aa = 2.7592661119815163e-5, bb = 1.0
            kk = (1 + 2e-8)*(aa + bb)
            Ar2 = [0.0 1.0; -aa*bb -(aa + bb)]
            Br2 = reshape([0.0, 1.0], 2, 1)
            Cr2 = reshape([0.0, kk], 1, 2)
            Dr2 = zeros(1, 1)
            wpk2 = sqrt(aa*bb)
            peak2 = abs(only(Dr2 + Cr2*((im*wpk2*I - Ar2) \ Br2)))
            @test peak2 ≈ 1 + 2e-8 rtol=1e-9
            @test all(isreal, eigvals(Ar2))          # both poles real
            local assessed2 = JC.passivityassessment(Ar2, Br2, Cr2, Dr2; atol = 2e-8)
            @test assessed2.verdict === :active
            @test assessed2.lower ≈ peak2 rtol=1e-9
            @test_throws ArgumentError RationalScattering(Ar2, Br2, Cr2, Dr2;
                zref = 50.0, atol = 2e-8)
        end
        # A peak no probe sees is found by the crossing test: sixteen ports
        # of 1.001 (sqrt(7) s + sqrt(3))/((s + 1)(s + 2)), which peaks at
        # exactly 1.001 at 1 rad/s between the probes, beside a port of a
        # flat 0.9999, the largest value the probes find, have two distinct
        # poles and so nine points of grid. The block is refused, and with
        # its peak at 0.98 built.
        let m = 16, T = Matrix(1.0I, 16, 16)
            Am = Matrix(Diagonal(vcat(fill(-1.0, m), fill(-2.0, m))))
            Bm = hcat(zeros(2m), vcat(T, T))
            Cm = vcat(zeros(1, 2m), 1.001 .* hcat((sqrt(3) - sqrt(7)) .* T, (2sqrt(7) - sqrt(3)) .* T))
            Dm = Matrix(Diagonal(vcat(0.9999, zeros(m))))
            @test_throws ArgumentError RationalScattering(Am, Bm, Cm, Dm)
            @test RationalScattering(Am, Bm, Cm .* (0.98/1.001), Dm) isa ScatteringParameters
        end
        # A block whose largest singular value is exactly one, which every
        # lossless block has, is passive to any tolerance: `S(-s)^T S(s) = I`
        # never equals the square of a level above one, so the pencil's
        # eigenvalues there are the poles and their mirror images, off the
        # axis, and no crossing is found.
        let Al = fill(-1.0, 1, 1), Bl = ones(1, 1), Cl = fill(-2.0, 1, 1), Dl = ones(1, 1)
            # the all pass (s - 1)/(s + 1), of modulus one everywhere
            @test abs(only(Dl + Cl*((im*0.7*I - Al) \ Bl))) ≈ 1 rtol=1e-14
            local allpass = JC.passivityassessment(Al, Bl, Cl, Dl; atol = 1e-8)
            @test allpass.verdict === :passive && allpass.upper == sqrt(1 + 1e-8)
            @test JC.passivityassessment(Al, Bl, 2 .* Cl, Dl; atol = 1e-8).verdict === :active
        end
        @test RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-0.5a .* u, 2, 1), zeros(2, 2); zref = 50.0) isa ScatteringParameters
        drive(t) = t <= 0 ? 0.0 : 0.3e-6*sinpi(t/1e-9)^2*sinpi(2*3e9*t)
        withblock = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:blk, 1, 2, block),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        explicit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.3e-12)), (:l, 1, 2, Inductor(L)),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        pb = transientproblem(withblock; sources = [TransientSource(1, drive)])
        pe = transientproblem(explicit; sources = [TransientSource(1, drive)])
        @test JC.blockstates(pb) == 1 && transientstate(pb).blockstates == [0.0]
        for dt in (4e-12, 1e-12)
            sb = transientsolve(pb, (0.0, 1.5e-9); dt, rtol = 1e-12, record = :states)
            se = transientsolve(pe, (0.0, 1.5e-9); dt, rtol = 1e-12)
            @test sb.outgoing ≈ se.outgoing rtol=1e-9
            @test sb.stats.factorizations == 1 && size(sb.blockstates) == (1, length(sb.times))
        end
        cps = transientsolve(pb, (0.0, 1.5e-9); dt = 2e-12, rtol = 1e-12, record = :checkpoints, checkpointevery = 50)
        @test size(cps.checkpoints.states) == (1, 15)
        # the record of checkpoints factorizes once a checkpoint, the first
        # at the initial state, where the step without them factorizes once
        @test cps.stats.factorizations == 15
        @test flatapprox(hblinsolve(2pi*[3e9], withblock; keyedarrays = false).S,
            hblinsolve(2pi*[3e9], explicit; keyedarrays = false).S; rtol = 1e-12)
        # the tangent and the adjoint through the states equal the explicit
        # inductor's, the adjoint the tangent, the states' cotangent a
        # tangent of the states, and the checkpoints the record
        rprobe(t, k) = 1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k)
        pb2 = transientproblem(withblock; sources = [TransientSource(1, drive), TransientSource(2, t -> 0.0)])
        pe2 = transientproblem(explicit; sources = [TransientSource(1, drive), TransientSource(2, t -> 0.0)])
        rb = transientsolve(pb2, (0.0, 1.5e-9); dt = 2e-12, rtol = 1e-12, record = :phases)
        re = transientsolve(pe2, (0.0, 1.5e-9); dt = 2e-12, rtol = 1e-12, record = :phases)
        rcurrents = [rprobe(t, k) for k in 1:2, t in rb.times]
        rtb, rte = transienttangent(rb, rcurrents), transienttangent(re, rcurrents)
        @test rtb.outgoing ≈ rte.outgoing rtol=1e-10
        rweights = [cospi(2*1.7e9*t + k) for k in 1:2, t in rb.times]
        rab, rae = transientadjoint(rb, rweights), transientadjoint(re, rweights)
        @test rab.currents ≈ rae.currents rtol=1e-10
        @test sum(rweights .* rtb.outgoing) ≈ sum(rab.currents .* rcurrents) rtol=1e-10
        dz = fill(1e-6, 1, 1)
        rtz = transienttangent(rb, zeros(2, length(rb.times)); initialstate = (zeros(4), zeros(4), zeros(0, 1, 1), dz))
        @test sum(rweights .* rtz.outgoing) ≈ sum(rab.initialstates .* dz[:, 1]) rtol=1e-10
        rcps = transientsolve(pb2, (0.0, 1.5e-9); dt = 2e-12, rtol = 1e-12, record = :checkpoints, checkpointevery = 50)
        @test transienttangent(rcps, rcurrents).outgoing ≈ rtb.outgoing rtol=1e-9
        @test transientadjoint(rcps, rweights).currents ≈ rab.currents rtol=1e-9
    end

    @testset "fitted rational blocks" begin
        # the RLC two-port fitted at its three poles equals the explicit
        # RLC around a junction to roundoff
        rlc = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:l1, 1, 2, Inductor(1.5e-9)), (:c, 2, 0, Capacitor(0.6e-12)),
            (:r, 2, 0, Resistor(120.0)), (:l2, 2, 3, Inductor(1.0e-9)), (:p2, 3, 0, Port(2; Z0 = 50.0))])
        fs = collect(range(0.2e9, 12e9; length = 240))
        hb = hblinsolve(2pi .* fs, rlc; keyedarrays = false)
        fitted = RationalScattering(ScatteringParameters((2pi .* fs, hb.S); nports = 2, zref = 50.0), 3)
        drive(t) = t <= 0 ? 0.0 : 0.3e-6*sinpi(t/1e-9)^2*sinpi(2*3e9*t)
        withblock = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:blk, 1, 2, fitted),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.3e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        explicit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:l1, 1, 4, Inductor(1.5e-9)),
            (:c, 4, 0, Capacitor(0.6e-12)), (:r, 4, 0, Resistor(120.0)), (:l2, 4, 2, Inductor(1.0e-9)),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.3e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        sb = transientsolve(transientproblem(withblock; sources = [TransientSource(1, drive)]), (0.0, 1.5e-9);
            dt = 2e-12, rtol = 1e-12)
        se = transientsolve(transientproblem(explicit; sources = [TransientSource(1, drive)]), (0.0, 1.5e-9);
            dt = 2e-12, rtol = 1e-12)
        @test sb.outgoing ≈ se.outgoing rtol=1e-8
        # A network which is a perfect open at one port and a perfect
        # short at the other at infinite frequency fits with its
        # feedthrough exactly on the unit circle. The stamps snap the
        # roundoff residues of I - S and I + S to the exact zeros the
        # algebra has, so the endpoint's rate system sees zero rows
        # rather than equations of machine epsilon; without the snap the
        # reading amplifies the residual by their inverse at every step
        # and the state overflows within tens of steps. The fitted block
        # in front of a junction is checked against the same circuit as
        # lumped elements.
        embed = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:le, 1, 2, Inductor(1e-9)), (:re, 2, 3, Resistor(0.5)),
            (:ce, 3, 0, Capacitor(1e-12)), (:p2, 3, 0, Port(2; Z0 = 50.0))])
        ghz = collect(range(0.5e9, 10e9; length = 80))
        hbe = hblinsolve(2pi .* ghz, embed; keyedarrays = false)
        fite = @test_logs match_mode = :any RationalScattering(
            ScatteringParameters((2pi .* ghz, hbe.S); nports = 2, zref = 50.0), 2)
        edrive(t) = 0.1e-6*sin(2pi*4e9*t)*(1 - exp(-t/0.5e-9))
        eblock = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cp, 1, 0, Capacitor(50e-15)), (:blk, 1, 2, fite),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:cj, 2, 0, Capacitor(1e-12))])
        elump = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cp, 1, 0, Capacitor(50e-15)),
            (:le, 1, 2, Inductor(1e-9)), (:re, 2, 3, Resistor(0.5)),
            (:ce, 3, 0, Capacitor(1e-12)),
            (:jj, 3, 0, JosephsonJunction(1e-9)), (:cj, 3, 0, Capacitor(1e-12))])
        ses = [transientsolve(transientproblem(c; sources = [TransientSource(1, edrive)]),
            (0.0, 2e-9); dt = 1e-12) for c in (eblock, elump)]
        @test maximum(abs, ses[1].voltage .- ses[2].voltage) <
            1e-3*maximum(abs, ses[2].voltage)
    end


    @testset "ideal transmission lines" begin
        # the line is the method of characteristics: a conductance at its
        # impedance and the far port's wave a delay earlier as a current,
        # nothing inverted, so the half wave resonance that makes its
        # admittance singular in frequency is only the recursion through
        # the history; the scattering parameters of a mismatched line
        # between capacitive loads are the linearized solver's, at that
        # resonance too, an open end echoes with the sign of an open and a
        # short with the sign of a short after two delays, a matched line
        # passes a pulse's energy, and the transmitted pulse converges at
        # the rule's order through the six point history read
        tau = 0.3e-9
        line = TransmissionLine(60.0, tau*3e8; vp = 3e8)
        loaded = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(0.2e-12)), (:line, 1, 2, line),
            (:c2, 2, 0, Capacitor(0.4e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        pl = transientproblem(loaded; sources = [TransientSource(1, t -> 0.0)])
        @test length(pl.lines) == 1 && isempty(pl.blocks) && pl.lines[1].delay ≈ tau
        for f in (1.5e9, 1/(2tau), 4.1e9)
            a = 1e-7
            pf = transientproblem(loaded; sources = [TransientSource(1, t -> t <= 0 ? 0.0 : 2a*(1 - exp(-(t/2e-9)^2))*cospi(2f*t))])
            dt = 1/(80f)
            T = 20e-9
            nsteps = round(Int, T/dt)
            sol = transientsolve(pf, (0.0, nsteps*dt); dt)
            window(t) = t >= T - 8/f ? sinpi((t - (T - 8/f))*f/8)^2 : 0.0
            inc = transientdemodulate(sol, 1, 2pi*f; quantity = :incident, window)
            hb = hblinsolve(2pi*[f], loaded; keyedarrays = false)
            @test transientdemodulate(sol, 1, 2pi*f; quantity = :outgoing, window)/inc ≈ hb.S[1, 1, 1] atol=1e-5
            @test transientdemodulate(sol, 2, 2pi*f; quantity = :outgoing, window)/inc ≈ hb.S[2, 1, 1] atol=1e-5
        end
        pulse(t) = 2e-6*exp(-((t - 0.1e-9)/0.02e-9)^2)
        open = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(50.0, tau*3e8; vp = 3e8)),
            (:p2, 2, 0, Port(2; Z0 = 50.0, termination = nothing))])
        po = transientproblem(open; sources = [TransientSource(1, pulse)])
        @test isempty(po.gaugeindices) && po.inertialess == [[1], [2]] && isempty(po.algebraic)
        so = transientsolve(po, (0.0, 1.2e-9); dt = 2e-12)
        peak = argmax(abs.(so.outgoing[1, :]))
        @test so.times[peak] ≈ 0.1e-9 + 2tau atol=1e-12
        @test so.outgoing[1, peak] ≈ maximum(so.incident[1, :]) rtol=1e-3
        # before the reflection returns the wave leaving port 1 is the
        # residual the solve converges to: a current of atol on the port's
        # row, in its impedance
        wavefloor(sol, prob) = sol.stats.atol*JC.phi0/prob.Lscale*sqrt(50.0)
        @test maximum(abs.(so.outgoing[1, so.times .< 0.1e-9 + 2tau - 0.1e-9])) < wavefloor(so, po)
        short = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 0, TransmissionLine(50.0, tau*3e8; vp = 3e8))])
        ss = transientsolve(transientproblem(short; sources = [TransientSource(1, pulse)]), (0.0, 1.2e-9); dt = 2e-12)
        speak = argmax(abs.(ss.outgoing[1, :]))
        @test ss.times[speak] ≈ 0.1e-9 + 2tau atol=1e-12
        @test ss.outgoing[1, speak] ≈ -maximum(ss.incident[1, :]) rtol=1e-3
        matched = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(50.0, tau*3e8; vp = 3e8)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        pm = transientproblem(matched; sources = [TransientSource(1, pulse)])
        sm = transientsolve(pm, (0.0, 1e-9); dt = 2e-12, record = :phases)
        @test sum(abs2, sm.outgoing[2, :]) ≈ sum(abs2, sm.incident[1, :]) rtol=1e-6
        @test maximum(abs.(sm.outgoing[1, :])) < wavefloor(sm, pm)
        @test sm.times[argmax(abs.(sm.outgoing[2, :]))] ≈ 0.1e-9 + tau atol=1e-12
        @test size(sm.linewaves) == (2, 501)
        # the waves of every step are kept for the responses, which a
        # record of the ports does not serve
        @test isnothing(ss.linewaves)
        @test_throws ArgumentError transientsolve(pm, (0.0, 1e-9); dt = 0.5e-9)
        # a delay taken out of a fit is carried in time by the lines it
        # is put back as and not by the fit's poles. The same cable
        # fitted whole answers through its delay, a stable proper
        # rational function starting at zero time and so having no dead
        # time to hold; the core the delay came off has none to hold,
        # and behind the lines of that delay it answers when the wave
        # arrives and not a pole's ring earlier
        cable(w) = (g = exp(-im*w*2tau)/(1 + im*w*2tau); ComplexF64[0 g; g 0])
        cableblock = ScatteringParameters(cable; nports = 2, zref = 50.0)
        cablews = 2pi .* collect(range(0.0, 20e9; length = 200))
        core = RationalScattering(cableblock, 4; frequencies = cablews, delays = (tau, tau))
        whole = RationalScattering(cableblock, 4; frequencies = cablews, tol = 1.0)
        line() = TransmissionLine(50.0, tau*3e8; vp = 3e8)
        pulsed(c) = transientsolve(transientproblem(c; sources = [TransientSource(1, pulse)]),
            (0.0, 1.5e-9); dt = 2e-12)
        sw = pulsed(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:b, 1, 2, whole),
            (:p2, 2, 0, Port(2; Z0 = 50.0))]))
        @test maximum(abs.(sw.outgoing[2, sw.times .< 2tau])) > 0.1*maximum(abs.(sw.outgoing[2, :]))
        sc = pulsed(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:la, 1, 2, line()), (:b, 2, 3, core),
            (:lb, 3, 4, line()), (:p2, 4, 0, Port(2; Z0 = 50.0))]))
        @test maximum(abs.(sc.outgoing[2, sc.times .< 2tau])) < 1e-9*maximum(abs.(sc.outgoing[2, :]))
        # and the response it carries is the cable's, arriving with the
        # wave: a fit which kept the delay would put the peak a further
        # 2 tau out
        @test 0.1e-9 + 2tau <= sc.times[argmax(abs.(sc.outgoing[2, :]))] <= 0.1e-9 + 2tau + 0.2e-9
        @test_throws ArgumentError transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(50.0, 0.0)),
            (:p2, 2, 0, Port(2; Z0 = 50.0))]))
        # the order of the transmitted pulse through a fractional delay (an
        # integer one reads samples exactly), and the batch and the checkpoints
        fractional = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(50.0, tau*3e8)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        smooth = transientproblem(fractional; sources = [TransientSource(1, t -> 2e-6*exp(-((t - 0.45e-9)/0.06e-9)^2))])
        ref = transientsolve(smooth, (0.0, 5tau); dt = tau/2000)
        errs = [maximum(abs.(transientsolve(smooth, (0.0, 5tau); dt = tau/m).outgoing[2, :] .-
            ref.outgoing[2, 1:(2000 ÷ m):end])) for m in (50, 100)]
        @test errs[1]/errs[2] > 14
        half = transientproblem(pm; sources = [TransientSource(1, t -> pulse(t)/2)])
        b = transientsolve([pm, half], (0.0, 1e-9); dt = 2e-12, record = :phases)
        @test b.outgoing[:, :, 1] == sm.outgoing
        # the second member's waves are half the first's to the residual
        # each solve converges to
        @test maximum(abs.(b.linewaves[:, :, 2] .- sm.linewaves ./ 2)) < wavefloor(sm, pm)
        # with checkpoints the record of the waves gives way to the history
        # before each checkpoint when that is smaller, its columns before
        # the start the initial waves and after it the record's; here the
        # delay exceeds the checkpoint interval, so the record is kept and
        # the replay reads it, and with a short delay the tails are kept
        cps = transientsolve(pm, (0.0, 1e-9); dt = 2e-12, record = :checkpoints, checkpointevery = 50)
        npre = JC.lineprehistory(pm, 2e-12)
        @test npre*10 > 501 && size(cps.checkpoints.waves, 2) == 0
        @test cps.linewaves ≈ sm.linewaves rtol=1e-12
        shortline = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(50.0, 10e-12; vp = 1.0)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        psh = transientproblem(shortline; sources = [TransientSource(1, pulse)])
        ssh = transientsolve(psh, (0.0, 1e-9); dt = 2e-12, record = :phases)
        csh = transientsolve(psh, (0.0, 1e-9); dt = 2e-12, record = :checkpoints, checkpointevery = 50)
        npres = JC.lineprehistory(psh, 2e-12)
        @test isnothing(csh.linewaves) && size(csh.checkpoints.waves) == (2, npres, 10)
        for c in 1:10, j in 1:npres
            column = (c - 1)*50 + j
            @test csh.checkpoints.waves[:, j, c] ≈ (column >= npres ? ssh.linewaves[:, column - npres + 1] : ssh.linewaves[:, 1]) rtol=1e-12
        end
        # both replays give the phases record's responses
        for (prob, cp) in ((pm, cps), (psh, csh))
            ph = transientsolve(prob, (0.0, 1e-9); dt = 2e-12, record = :phases)
            cur = [1e-8*sinpi(2*1.3e9*t)^2 for k in 1:1, t in ph.times]
            wts = [cospi(2*1.7e9*t) for k in 1:2, t in ph.times]
            @test transienttangent(cp, cur; targets = [1]).outgoing ≈ transienttangent(ph, cur; targets = [1]).outgoing rtol=1e-9
            @test transientadjoint(cp, wts).currents ≈ transientadjoint(ph, wts).currents rtol=1e-9
        end
        # A short line between mismatched loads: a delay of 1.2 steps
        # leaves one accepted sample past every read, so the read is the
        # linear stencil, a contraction like the cubic and the quintic; the
        # pulse rings down instead of growing, as it did through a one sided
        # stencil of gain 2.4. The gain of every stencil, over delays,
        # stages, endpoints and history lengths, is at most one, and the
        # recurrence of a read through the reflection 9/11 is stable.
        short = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(5.0, 1.2e-12; vp = 1.0)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        sp = transientproblem(short; sources = [TransientSource(1, t -> 0 < t < 4e-12 ? 1e-6*sinpi(t/4e-12)^2 : 0.0)])
        ss = transientsolve(sp, (0.0, 200e-12); dt = 1e-12, rtol = 1e-12, atol = 1e-13)
        early, late = maximum(abs, ss.voltage[:, ss.times .<= 10e-12]), maximum(abs, ss.voltage[:, ss.times .>= 150e-12])
        @test late < 1e-9*early
        # a read's stencil as the column before its first sample and its
        # weights
        linestencil = (s, tpre, h, accepted) -> begin
            local stencil = zeros(6)
            local start, nst = JC.linestencil!(stencil, s, tpre, h, accepted)
            (start, stencil[1:nst])
        end
        worst = 0.0
        for delay in (1.0, 1.05, 1.2, 1.8, 2.5, 3.5, 4.0, 10.5), c in (JC.lobattocoefficients().c..., 1.0), accepted in (2, 3, 4, 5, 6, 21)
            first, weights = linestencil(accepted - 1 + c - delay, 0.0, 1.0, accepted)
            @test length(weights) in (1, 2, 4, 6) && first >= 0 && first + length(weights) <= accepted
            worst = max(worst, maximum(abs(sum(weights[k]*cis(-w*(first + k - 1)) for k in eachindex(weights))) for w in range(0, pi; length = 2001)))
        end
        @test worst <= 1 + 1e-12
        @test linestencil(21 - 10.5, 0.0, 1.0, 21)[2] ≈ [3, -25, 150, 150, -25, 3] ./ 256 rtol=1e-12
        radius = 0.0
        for delay in (1.0, 1.2, 1.8, 2.5, 3.5), sign in (-1, 1)
            first, weights = linestencil(21.0 - delay, 0.0, 1.0, 21)
            lag = 21 .- (first .+ (0:length(weights) - 1))
            M = zeros(maximum(lag), maximum(lag))
            for k in eachindex(weights); M[1, lag[k]] += sign*(9/11)*weights[k]; end
            for k in 2:maximum(lag); M[k, k - 1] = 1.0; end
            radius = max(radius, maximum(abs, eigvals(M)))
        end
        @test radius < 1
        # the tangent of a quiet matched line along a drive given at the
        # stages is the linear circuit's forward solve under that drive:
        # the same history and stencils from the start, the prehistory
        # constant before it
        tenhalf = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(50.0, 10.5e-12; vp = 1.0)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        quiet = transientproblem(tenhalf; sources = [TransientSource(1, t -> 0.0)])
        sine(t) = t <= 0 ? 0.0 : 1e-6*sinpi(2*6e9*t)
        driven = transientproblem(quiet; sources = [TransientSource(1, sine)])
        qb = transientsolve(quiet, (0.0, 100e-12); dt = 1e-12, record = :phases, rtol = 1e-12, atol = 1e-13)
        qf = transientsolve(driven, (0.0, 100e-12); dt = 1e-12, rtol = 1e-12, atol = 1e-13)
        staged = zeros(1, 3, length(qb.times), 1)
        for (k, t) in enumerate(qb.times), (i, c) in enumerate((0.0, JC.lobattocoefficients().c...))
            staged[1, i, k, 1] = sine(t + c*1e-12)
        end
        qt = transienttangent(qb, staged; targets = [1])
        @test maximum(abs, qf.outgoing[2, :]) > 1e-8
        @test qt.outgoing[:, :, 1] ≈ qf.outgoing rtol=1e-10
        # a batch's conditions each start from their own prehistory: two
        # direct currents on the line, each an equilibrium, stay so in the
        # batch as alone (a repeat of the initial waves once interleaved
        # them)
        dc1 = transientproblem(tenhalf; sources = [TransientSource(1, 1e-6)])
        dc2 = transientproblem(dc1; sources = [TransientSource(1, 2e-6)])
        eq = [transientstate(dc1; voltage = [25e-6, 25e-6], linecurrents = [0.5e-6]), transientstate(dc2; voltage = [50e-6, 50e-6], linecurrents = [1e-6])]
        for rec in (:phases, :checkpoints)
            bdc = transientsolve([dc1, dc2], (0.0, 100e-12); dt = 1e-12, record = rec, checkpointevery = 10,
                initialstate = eq, rtol = 1e-12, atol = 1e-13)
            for (j, prob) in enumerate((dc1, dc2))
                alone = transientsolve(prob, (0.0, 100e-12); dt = 1e-12, record = rec, checkpointevery = 10,
                    initialstate = eq[j], rtol = 1e-12, atol = 1e-13)
                @test bdc.voltage[:, :, j] ≈ alone.voltage rtol=1e-12
                @test maximum(abs.(alone.voltage .- 25e-6*j)) < 1e-15
            end
        end
        # a state with a direct current on the line, and the waves it carries
        state = transientstate(pm; linecurrents = [1e-6])
        @test state.waves ≈ [sqrt(50)*1e-6/2, -sqrt(50)*1e-6/2]
        # the tangent and the adjoint through the histories: a mismatched
        # line before a pumped junction, the tangent's port waves and the
        # history it ends with against finite differences, the adjoint
        # against the tangent, the cotangent of the prehistory against a
        # tangent of it, checkpoints and a batch
        cable = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:line, 1, 2, TransmissionLine(60.0, 0.09)),
            (:jj, 2, 0, JosephsonJunction(1e-9)), (:c2, 2, 0, Capacitor(0.4e-12)), (:p2, 2, 0, Port(2; Z0 = 50.0))])
        cdrive(t) = t <= 0 ? 0.0 : 0.2e-6*sinpi(t/1e-9)^2*sinpi(2*3e9*t)
        cprobe(t, k) = 1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k)
        cT, cdt = 1.5e-9, 2e-12
        cp = transientproblem(cable; sources = [TransientSource(1, cdrive), TransientSource(2, t -> 0.0)])
        crec = transientsolve(cp, (0.0, cT); dt = cdt, rtol = 1e-12, record = :phases)
        ccurrents = [cprobe(t, k) for k in 1:2, t in crec.times]
        ctg = transienttangent(crec, ccurrents)
        ceps = 1e-4
        cshift(s) = transientproblem(cable; sources = [TransientSource(1, t -> cdrive(t) + s*ceps*cprobe(t, 1)), TransientSource(2, t -> s*ceps*cprobe(t, 2))])
        csp = transientsolve(cshift(1), (0.0, cT); dt = cdt, rtol = 1e-12)
        csm = transientsolve(cshift(-1), (0.0, cT); dt = cdt, rtol = 1e-12)
        @test ctg.outgoing ≈ (csp.outgoing .- csm.outgoing) ./ (2ceps) rtol=1e-5
        @test ctg.finalwaves ≈ (csp.finalwaves .- csm.finalwaves) ./ (2ceps) rtol=1e-5
        cweights = [cospi(2*1.7e9*t + k) for k in 1:2, t in crec.times]
        cad = transientadjoint(crec, cweights)
        @test sum(cweights .* ctg.outgoing) ≈ sum(cad.currents .* ccurrents) rtol=1e-9
        # the record starts from rest, whose state carries one column of waves
        @test size(cad.initialwaves) == (2, 1)
        dw = zeros(2, size(cad.initialwaves, 2), 1)
        dw[1, :, 1] .= 1e-9
        ctw = transienttangent(crec, zeros(2, length(crec.times)); initialstate = (zeros(2), zeros(2), dw))
        @test sum(cweights .* ctw.outgoing) ≈ sum(cad.initialwaves .* dw[:, :, 1]) rtol=1e-9
        ccps = transientsolve(cp, (0.0, cT); dt = cdt, rtol = 1e-12, record = :checkpoints, checkpointevery = 50)
        @test transienttangent(ccps, ccurrents).outgoing ≈ ctg.outgoing rtol=1e-9
        @test transientadjoint(ccps, cweights).currents ≈ cad.currents rtol=1e-9
        chalf = transientproblem(cp; sources = [TransientSource(1, t -> cdrive(t)/2), TransientSource(2, t -> 0.0)])
        cb = transientsolve([cp, chalf], (0.0, cT); dt = cdt, rtol = 1e-12, record = :phases)
        @test transienttangent(cb, ccurrents).outgoing[:, :, 1] == ctg.outgoing
        @test transientadjoint(cb, cweights).currents[:, :, 1] == cad.currents
        # A negative resistor cancels the line's conductance on the far
        # node, so the wave arriving there drives the rate along the
        # constraint its inductor holds, which an unterminated port reads:
        # the tangent along the drive
        # against central differences and against the solve, which it is
        # in this linear circuit, and the adjoint against the tangent.
        # With a junction there as well, the sensitivities to it and to the
        # inductor, which read the solve's rate there, against central
        # differences, from the states and from checkpoints, and the
        # adjoint's against the tangent's.
        far(ll, lj) = Circuit(vcat(Any[(:p1, 1, 0, Port(1; Z0 = 1.0)), (:p2, 2, 0, Port(2; Z0 = 1.0, termination = nothing)),
            (:line, 1, 2, TransmissionLine(1.0, 0.2; vp = 1.0)), (:l, 2, 0, Inductor(ll)), (:r, 2, 0, Resistor(-1.0))],
            isnothing(lj) ? [] : Any[(:jj, 2, 0, JosephsonJunction(lj))]))
        fwave(t) = t <= 0 ? 0.0 : JC.phi0*sin(t)^4
        fprob = transientproblem(far(1.0, nothing); sources = [TransientSource(1, fwave)])
        fsol = transientsolve(fprob, (0.0, 1.0); dt = 0.01, record = :states, rtol = 1e-10, atol = 1e-12)
        fcurrents = reshape(fwave.(fsol.times), 1, :)
        ftg = transienttangent(fsol, fcurrents; targets = [1])
        fshift(s) = transientsolve(transientproblem(fprob; sources = [TransientSource(1, t -> (1 + s*1e-5)*fwave(t))]), (0.0, 1.0);
            dt = 0.01, rtol = 1e-10, atol = 1e-12)
        @test ftg.voltage ≈ (fshift(1).voltage .- fshift(-1).voltage) ./ 2e-5 rtol=1e-6
        @test ftg.voltage ≈ fsol.voltage rtol=1e-8
        fweights = [cospi(1.4*t + q) for q in 1:2, t in fsol.times]
        @test sum(fweights .* ftg.voltage) ≈ sum(transientadjoint(fsol, fweights; quantity = :voltage, targets = [1]).currents .* fcurrents) rtol=1e-9
        jwave(t) = 2fwave(t)
        jsolve(ll, lj; kwargs...) = transientsolve(transientproblem(far(ll, lj); sources = [TransientSource(1, jwave)]), (0.0, 1.5);
            dt = 0.01, rtol = 1e-11, atol = 1e-13, kwargs...)
        jsol, jcps = jsolve(1.0, 2.0; record = :states), jsolve(1.0, 2.0; record = :checkpoints, checkpointevery = 16)
        jsens = transientsensitivity(jsol, ["l", "jj"])
        # the differences solved tighter than the record: the voltage on the
        # direction the port reads moves with the tolerance by more than
        # their step resolves
        tight = (rtol = 1e-14, atol = 1e-16)
        for (k, scaled) in enumerate((r -> (r, 2.0), r -> (1.0, 2r)))
            @test jsens.voltage[:, :, k] ≈ (jsolve(scaled(1 + 1e-4)...; tight...).voltage .-
                jsolve(scaled(1 - 1e-4)...; tight...).voltage) ./ 2e-4 rtol=1e-6
        end
        @test flatapprox(transientsensitivity(jcps, ["l", "jj"]).voltage, jsens.voltage; rtol = 1e-8)
        jweights = [cospi(1.4*t + q) for q in 1:2, t in jsol.times]
        @test transientadjoint(jsol, jweights; quantity = :voltage, components = ["l", "jj"]).sensitivity ≈
            [sum(jweights .* jsens.voltage[:, :, k]) for k in 1:2] rtol=1e-8
        # and a record continues from its end: the check of the start reads
        # the rate of the lines' forcing from the state's history as the
        # reading at the end did, and the voltage the port on the direction
        # reads is the uninterrupted record's
        jprob = transientproblem(far(1.0, 2.0); sources = [TransientSource(1, jwave)])
        jhead = transientsolve(jprob, (0.0, 0.7); dt = 0.01, rtol = 1e-11, atol = 1e-13)
        jtail = transientsolve(jprob, (0.7, 1.5); dt = 0.01, rtol = 1e-11, atol = 1e-13, initialstate = transientstate(jhead))
        @test jtail.voltage[2, :] ≈ jsol.voltage[2, 71:end] rtol=1e-8
    end
end

# A pumped device as a block in time: the fit of its harmonic transfer
# functions to filters whose outputs the step modulates at the harmonics
# of the pump. The references are the tabulated block itself in harmonic
# balance, the device as junctions in time, and the linearized solve of
# the fitted block for the noise, which runs the tangent and the adjoint
# through the modulated coupling.
@testset "a pumped block realized in time" begin
    JC = JosephsonCircuits
    Z0 = 50.0
    jpa = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = Z0)), (:cc, 1, 2, Capacitor(100.0e-15)),
        (:jj, 2, 0, JosephsonJunction(1000.0e-12)), (:cj, 2, 0, Capacitor(1000.0e-15))])
    fp, ip = 4.75e9, 0.00565e-6
    ws = 2pi*collect(range(4.0e9, 5.5e9; length = 76))
    sol = hbsolve(ws, (2pi*fp,), [(mode = (1,), port = 1, current = ip)], (4,), (10,), jpa; rtol = 1e-14)
    blk = LinearizedScattering(sol.linearized, 2pi*fp)
    # an unfitted block has no realization in time
    @test_throws ArgumentError transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = Z0)), (:b, 1, blk)]))
    fit = RationalScattering(blk, 10)
    @test fit.harmonics == blk.harmonics && fit.phase == 0.0
    # the fit is not lossless, and states the noise its commutator requires
    @test fit.noise isa NoiseCovariance && fit.noise.completed && fit.atol == blk.atol
    @test fit.providers[1] isa JC.RationalScatteringProvider
    @test all(p -> p isa JC.ModulatedRationalProvider, fit.providers[2:end])
    @test all(p -> maximum(abs, p.cosine.D) == 0 && maximum(abs, p.sine.D) == 0, fit.providers[2:end])
    @test_throws ArgumentError RationalScattering(blk, 0)
    # the fit against the tables it came from, at their knots
    for (j, k) in enumerate(blk.harmonics)
        nus = JC.tableknots(blk.providers[j])
        Ht = zeros(ComplexF64, 1, 1, length(blk.harmonics), length(nus))
        Hf = similar(Ht)
        JC.evaluatecoveredharmonics!(Ht, blk, nus)
        JC.evaluatecoveredharmonics!(Hf, fit, nus)
        @test maximum(abs, Hf[1, 1, j, :] .- Ht[1, 1, j, :]) < 1e-4*max(1.0, maximum(abs, Ht[1, 1, j, :]))
    end
    # the fitted block in harmonic balance against the junctions
    c = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = Z0)), (:b, 1, fit)])
    hb = hbsolve(ws, (2pi*fp,), [], (4,), (10,), c)
    @test maximum(abs, Array(hb.linearized.S) .- Array(sol.linearized.S)) < 1e-4
    # the stability the noise and the scattering assume: on its matched
    # port the fitted block decays, and behind a 10 ohm termination it
    # oscillates, at the rate a kick grows in time
    @test maximum(real, hbstability(c; pumpfrequency = 2pi*fp).poles) < 0
    low = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 10.0)), (:b, 1, fit)])
    growth = maximum(real, hbstability(low; pumpfrequency = 2pi*fp).poles)
    kick = transientsolve(transientproblem(low; sources = [TransientSource(1, t -> t < 50e-12 ? 1e-9*sinpi(t/50e-12)^2 : 0.0)]),
        (0.0, 30e-9); dt = 2.5e-12)
    v, w = abs.(kick.voltage[1, :]), 1200
    @test log(maximum(v[end - w + 1:end])/maximum(v[end - 5w + 1:end - 4w]))/(4w*2.5e-12) ≈ growth rtol=0.05
    # a weak signal through the block in time, demodulated at the signal
    # and the idler after the block has settled, against the scattering
    # matrix of the fitted block in power waves, and against the
    # junctions in time with their pump ramped on
    fs, Is, dt = 4.6e9, 1e-9, 2.5e-12
    fi = 2fp - fs
    a0 = Is*sqrt(Z0)/2
    tsol = transientsolve(transientproblem(c; sources = [TransientSource(1, t -> Is*sinpi(2fs*t))]), (0.0, 80e-9);
        dt)
    plan = transientiqplan(tsol, tsol.times, [2pi*fs, 2pi*fi]; duration = 4/(fp - fs), ports = [1, 1], stride = 400)
    iq = transientiq(plan, tsol.outgoing)
    k = argmin(abs.(ws .- 2pi*fs))
    Ss = hb.linearized.S((0,), 1, (0,), 1, k)
    Si = hb.linearized.S((-2,), 1, (0,), 1, k)
    @test isapprox(abs(iq[1, end])/a0, abs(Ss); rtol = 1e-3)
    @test isapprox(abs(iq[2, end])/a0, abs(Si)*sqrt(fi/fs); rtol = 1e-2)
    ramp(t) = t <= 0 ? 0.0 : t >= 10e-9 ? 1.0 : (1 - cospi(t/10e-9))/2
    jsol = transientsolve(transientproblem(jpa; sources = [TransientSource(1, t -> 2ip*ramp(t)*cospi(2fp*t) + Is*sinpi(2fs*t))]),
        (0.0, 80e-9); dt)
    jiq = transientiq(plan, jsol.outgoing)
    @test isapprox(abs(jiq[1, end]), abs(iq[1, end]); rtol = 1e-2)
    @test isapprox(abs(jiq[2, end]), abs(iq[2, end]); rtol = 1e-2)
    @test abs(angle(jiq[2, end]/iq[2, end])) < 0.02
    # the noise of the block with its conversion ramped on, the tangent
    # and the adjoint through the modulated coupling: the gain and the
    # quantum efficiency of the linearized solve, and the two methods
    # agree with each other
    ramped = RationalScattering(LinearizedScattering(sol.linearized, 2pi*fp; envelope = ramp), 10)
    cr = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = Z0)), (:b, 1, ramped)])
    fn = 4.7e9
    hbn = hbsolve([2pi*fn], (2pi*fp,), [], (4,), (10,), cr)
    # a settling time which is not a whole number of pump periods, so
    # that the reference of the bath quadratures, the start of the
    # record, is not a zero of the pump's phase
    settle, record = 20.0625e-9, 10e-9
    nsol = transientsolve(transientproblem(cr), (0.0, settle + record - dt); dt, record = :checkpoints)
    first = round(Int, settle/dt) + 1
    nplan = transientquantumplan(nsol, nsol.times[first:end], [2pi*fn])
    nfreqs = sort!(abs.([2pi*(fn + 2m*fp) for m in -2:2]))
    noise = transientnoise(nsol, nplan; frequencies = nfreqs, weights = fill(2pi/record, 5), inputs = nplan, commutationrtol = 3e-3)
    @test noise.diagnostics.passed
    metrics = transientquantumefficiency(noise.gain, noise.covariance; rtol = 3e-3)
    @test isapprox(metrics.gain, abs2(hbn.linearized.S((0,), 1, (0,), 1, 1)); rtol = 1e-4)
    @test isapprox(metrics.QE, hbn.linearized.QE((0,), 1, (0,), 1, 1); rtol = 1e-4)
    # the forward method against the adjoint on a record settled for a
    # nanosecond, which their agreement does not need
    ssettle = 1.0625e-9
    ssol = transientsolve(transientproblem(cr), (0.0, ssettle + record - dt); dt, record = :checkpoints)
    sfirst = round(Int, ssettle/dt) + 1
    splan = transientquantumplan(ssol, ssol.times[sfirst:end], [2pi*fn])
    sadjoint = transientnoise(ssol, splan; frequencies = nfreqs, weights = fill(2pi/record, 5), inputs = splan, commutationrtol = 3e-3)
    forward = transientnoise(ssol, splan; frequencies = nfreqs, weights = fill(2pi/record, 5), inputs = splan, method = :forward,
        commutationrtol = 3e-3)
    @test forward.covariance ≈ sadjoint.covariance rtol=1e-10
    @test forward.gain ≈ sadjoint.gain rtol=1e-10
    # a device with loss states its noise, which in time is the pair
    # terms of its group: the bath frequencies a harmonic apart, and
    # those summing to one, the signal and the idler, are correlated as
    # the block's harmonic covariances say, and the quantum efficiency is
    # that of the linearized solve of the fitted block, and of the
    # junctions
    lossy = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = Z0)), (:cc, 1, 2, Capacitor(100.0e-15)),
        (:jj, 2, 0, JosephsonJunction(1000.0e-12)), (:cj, 2, 0, Capacitor(1000.0e-15)), (:r, 2, 0, Resistor(2.0e4))])
    soll = hbsolve(ws, (2pi*fp,), [(mode = (1,), port = 1, current = ip)], (4,), (10,), lossy; rtol = 1e-14, returnCnoise = true)
    stated = RationalScattering(LinearizedScattering(soll.linearized, 2pi*fp; noise = NoiseCovariance(soll.linearized.Cnoise), envelope = ramp), 10)
    @test stated.noise isa NoiseCovariance && stated.noise.completed && stated.atol == 1e-6 && stated.noise.atol == 1e-8
    cl = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = Z0)), (:b, 1, stated)])
    hbl = hbsolve([2pi*fn], (2pi*fp,), [], (4,), (10,), cl; returnCnoise = true)
    bathsl = transientnoisebaths(transientproblem(cl))
    @test length(bathsl) == 2 && length(bathsl.groups) == 1 && bathsl.channels[2].temperature == 0.0
    lsol = transientsolve(transientproblem(cl), (0.0, settle + record - dt); dt, record = :checkpoints)
    lplan = transientquantumplan(lsol, lsol.times[first:end], [2pi*fn])
    lnoise = transientnoise(lsol, lplan; frequencies = nfreqs, weights = fill(2pi/record, 5), inputs = lplan, commutationrtol = 3e-3)
    @test lnoise.diagnostics.passed
    lmetrics = transientquantumefficiency(lnoise.gain, lnoise.covariance; rtol = 3e-3)
    @test isapprox(lmetrics.gain, abs2(hbl.linearized.S((0,), 1, (0,), 1, 1)); rtol = 1e-4)
    @test isapprox(lmetrics.QE, hbl.linearized.QE((0,), 1, (0,), 1, 1); rtol = 1e-4)
    @test isapprox(lmetrics.QE, hbsolve([2pi*fn], (2pi*fp,), [(mode = (1,), port = 1, current = ip)], (4,), (10,), lossy;
        rtol = 1e-14).linearized.QE((0,), 1, (0,), 1, 1); rtol = 1e-4)
end

@testset "the checks and the stage solve of a pumped block in time" begin
    JC = JosephsonCircuits
    Z0 = 50.0
    wp = 2pi*1e9
    zero1 = zeros(ComplexF64, 1, 1)
    # a stable one state block converting by one harmonic, without a fit
    function model(; amp = 0.1, direct = 0.0, noise = Lossless(), envelope = nothing, phase = 0.0)
        p0 = JC.RationalScatteringProvider(zeros(0, 0), zeros(0, 1), zeros(1, 0), fill(direct, 1, 1))
        pc = JC.RationalScatteringProvider(fill(-wp, 1, 1), fill(wp, 1, 1), fill(amp, 1, 1), zeros(1, 1))
        pz = JC.RationalScatteringProvider(zeros(0, 0), zeros(0, 1), zeros(1, 0), zeros(1, 1))
        return LinearizedScattering([p0, JC.ModulatedRationalProvider(pc, pz)], wp; harmonics = [0, 1], nports = 1, zref = Z0, noise, envelope, phase)
    end
    one(b, rest...) = Circuit(Any[(:p, 1, 0, Port(1; Z0 = Z0)), (:b, 1, b), rest...])
    dt = 2e-11
    # the pump phase turns the converted output: the idler in time turns
    # between the phases 0 and 0.63 as harmonic balance turns the
    # conversion, conjugated, the idler at +0.6 GHz being the conjugate of
    # the solve's mode at -0.6 GHz
    phased(phase) = model(amp = 0.5, noise = NoiseCovariance([fill(10.0, 1, 1), zero1]), phase = phase)
    function idler(b)
        s = transientsolve(transientproblem(one(b); sources = [TransientSource(1, t -> 1e-9*sinpi(2*0.4e9*t))]),
            (0.0, 30e-9); dt)
        return transientiq(transientiqplan(s, s.times, [2pi*0.6e9]; duration = 10e-9, ports = [1], stride = 100), s.outgoing)[1, end]
    end
    conversion(b) = hbsolve([2pi*0.4e9], (wp,), [], (2,), (4,), one(b); threewavemixing = true).linearized.S((-1,), 1, (0,), 1, 1)
    @test idler(phased(0.63))/idler(phased(0.0)) ≈ conj(conversion(phased(0.63))/conversion(phased(0.0))) rtol = 1e-8
    # the noise model of a pumped block is checked over the modes its
    # pair terms are read from: a covariance below the commutation
    # relations, and a declared losslessness the block does not have
    for b in (model(noise = NoiseCovariance([zero1, zero1])), model())
        sol = transientsolve(transientproblem(one(b)), (0.0, 40e-9 - dt); dt, record = :checkpoints)
        plan = transientquantumplan(sol, sol.times, [2pi*0.4e9])
        @test_throws ArgumentError transientnoise(sol, plan; frequencies = 2pi .* [0.4e9, 0.6e9], weights = fill(2pi/40e-9, 2))
    end
    # the pair terms correlate the bath frequencies, which are not split
    # over tiles: a budget too small for them is refused
    stated = model(noise = NoiseCovariance([fill(10.0, 1, 1), zero1]))
    sol = transientsolve(transientproblem(one(stated)), (0.0, 40e-9 - dt); dt, record = :checkpoints)
    plan = transientquantumplan(sol, sol.times, [2pi*0.4e9])
    @test_throws ArgumentError transientnoise(sol, plan; frequencies = 2pi .* [0.4e9, 0.6e9], weights = fill(2pi/40e-9, 2),
        memorybudget = 1)
    # two outputs which share an input are correlated whatever harmonic
    # apart they are: the outputs at 0.4 and 2.4 GHz of a block
    # converting by one harmonic are both fed by the input at 1.4 GHz,
    # so the pair terms are read from the family of the bath frequencies
    # at once, and the whole commutator matrix of the two outputs is
    # canonical and their covariance the family's
    shared = model(amp = 0.5, noise = NoiseCovariance([fill(10.0, 1, 1), zero1]))
    ssol = transientsolve(transientproblem(one(shared)), (0.0, 20e-9 - dt); dt, record = :checkpoints)
    splan = transientquantumplan(ssol, ssol.times[501:end], 2pi .* [0.4e9, 2.4e9]; ports = [1, 1])
    sfreqs = 2pi .* [0.4e9, 0.6e9, 1.4e9, 2.4e9, 3.4e9]
    sn = transientnoise(ssol, splan; frequencies = sfreqs, weights = fill(2pi/10e-9, 5))
    @test sn.diagnostics.passed
    # 0.4 and 2.4 GHz are two pump frequencies apart, so one ladder of
    # the bath holds both
    onladder(b, ws, w) = only(filter(L -> any(r -> abs(r - w) < 1e-3, L.rows), JC.bathfamily(b, ws)))
    # the bath falls into the ladders of the pump: the modes at 0.4 and
    # 0.6 GHz sum to the pump frequency, so the ladder which holds the
    # positive mode of one holds the negative mode of the other, and the
    # anomalous term of that pair is an entry of its matrix
    fam = sort(JC.bathfamily(shared, sfreqs); by = L -> length(L.positive))
    @test length(fam) == 2
    @test fam[1].positive == [2] && fam[1].negative == [1, 3, 4, 5]
    @test fam[2].positive == [1, 3, 4, 5] && fam[2].negative == [2]
    # the pair terms of a two port block, against the one family over
    # every signed bath frequency they were read from before: a block
    # which converts, with a pump phase and a reference time, over
    # frequencies on independent ladders, a chain a pump apart, a signal
    # and its idler, and the degenerate pair at half the pump, whose
    # difference and whose sum are both a multiple of it
    function densepairs(blk, ws, reference)
        np = blk.nports
        rows, cols, Kd = JC.pumpedfamily(blk, vcat(ws, -ws); reach = false)
        Sd, Kcd, Vd = JC.pumpednoisematrices(blk, rows, cols, Kd)
        isnothing(Vd) && (Vd = zeros(ComplexF64, size(Kcd)))
        nrd = length(rows)
        at(nu) = findfirst(r -> abs(r - nu) <= 1e-9*(abs(nu) + blk.wp), rows)
        block2(A, ia, ib) = (isnothing(ia) || isnothing(ib)) ? zeros(ComplexF64, np, np) :
            ComplexF64[A[(p - 1)*nrd + ia, (q - 1)*nrd + ib] for p in 1:np, q in 1:np]
        multiple(d) = abs(d - round(d/blk.wp)*blk.wp) <= 1e-6*blk.wp
        quads = (X, Y) -> (real.(X .+ Y), imag.(X) .- imag.(Y), .-(imag.(X) .+ imag.(Y)), real.(X .- Y))
        out = Tuple{Int,Int,NTuple{4,Matrix{Float64}},NTuple{4,Matrix{Float64}}}[]
        for (a, nua) in enumerate(ws), (b, nub) in enumerate(ws)
            normal, anomalous = multiple(nua - nub), multiple(nua + nub)
            (normal || anomalous) || continue
            ia, ib, ibm = at(nua), at(nub), at(-nub)
            zed = zeros(ComplexF64, np, np)
            N, Kn = normal ? (block2(Vd, ia, ib), block2(Kcd, ia, ib)) : (zed, zed)
            M, Km = anomalous ? (block2(Vd, ia, ibm), block2(Kcd, ia, ibm)) : (zed, zed)
            rn, ra = cis((nua - nub)*reference), cis((nua + nub)*reference)
            push!(out, (a, b, quads(rn .* N, ra .* M), quads(im .* rn .* Kn, im .* ra .* Km)))
        end
        return out
    end
    q0 = JC.RationalScatteringProvider(zeros(0, 0), zeros(0, 2), zeros(2, 0), [0.3 0.1; 0.2 0.4])
    qc = JC.RationalScatteringProvider(fill(-wp, 1, 1), [0.4wp 0.1wp], reshape([0.2, 0.15], 2, 1), zeros(2, 2))
    qz = JC.RationalScatteringProvider(zeros(0, 0), zeros(0, 2), zeros(2, 0), zeros(2, 2))
    pfreqs = 2pi .* [0.3e9, 0.42e9, 0.5e9, 0.7e9, 1.3e9]
    for (noise, stated) in ((NoiseCovariance([[8.0 1.0; 1.0 9.0], [0.5 0.2; 0.2 0.4]]), true),
            (NoiseCovariance([zeros(2, 2), zeros(2, 2)]; completed = true), false))
        blk = LinearizedScattering([q0, JC.ModulatedRationalProvider(qc, qz)], wp; harmonics = [0, 1],
            nports = 2, zref = Z0, phase = 0.73, noise)
        for reference in (0.0, 1.7e-9)
            # the ladders, each over its own frequencies, placed on the
            # quadratures of all of them, against the pairs read from the
            # one family, placed the same way, `(frequency, port,
            # quadrature)`
            got = JC.pumpedladders(blk, pfreqs, JC.CPU(), reference)
            want = densepairs(blk, pfreqs, reference)
            np, nf = 2, length(pfreqs)
            Ew, Cw, Eg, Cg = [zeros(2np*nf, 2np*nf) for _ in 1:4]
            for (a, b, E, C) in want, (i, (qa, qb)) in enumerate(((1, 1), (1, 2), (2, 1), (2, 2))), p in 1:np, q in 1:np
                Ew[2np*(a - 1) + 2(p - 1) + qa, 2np*(b - 1) + 2(q - 1) + qb] += E[i][p, q]
                Cw[2np*(a - 1) + 2(p - 1) + qa, 2np*(b - 1) + 2(q - 1) + qb] += C[i][p, q]
            end
            for L in got
                rows = reduce(vcat, [2np*(f - 1) + 1:2np*f for f in L.frequencies])
                Eg[rows, rows] .+= L.E
                Cg[rows, rows] .+= L.C
            end
            @test Eg ≈ Ew rtol=1e-10 atol=1e-10
            @test Cg ≈ Cw rtol=1e-10 atol=1e-10
            # the pair at half the pump is one term and not two, and it
            # carries both correlations: the covariance a harmonic apart
            # is its anomalous one, which is why its two quadratures
            # differ where the block states it
            if stated
                x3, p3 = 2np*2 .+ (1:2:2np), 2np*2 .+ (2:2:2np)
                @test !isapprox(Eg[x3, x3], Eg[p3, p3]; rtol = 1e-3)
            end
        end
    end
    L4 = onladder(shared, sfreqs, 2pi*0.4e9)
    rows = L4.rows
    Sf, Kc, Vf = JC.pumpednoisematrices(shared, rows, L4.cols, L4.K)
    i4, i24 = argmin(abs.(rows .- 2pi*0.4e9)), argmin(abs.(rows .- 2pi*2.4e9))
    @test abs(Kc[i4, i24]) > 0.1
    @test isapprox(sn.covariance[1, 1] + sn.covariance[2, 2], sum(abs2, Sf[i4, :]) + 2real(Vf[i4, i4]); rtol = 1e-4)
    @test isapprox(norm(sn.covariance[1:2, 3:4]), abs(2Vf[i4, i24] + dot(Sf[i24, :], Sf[i4, :]))/sqrt(2); rtol = 1e-4)
    # a covariance completed over the padded ladder of the modes of a
    # solve, of a block far from lossless: the transient emits the
    # completed covariance of the family of its bath frequencies, which
    # is the harmonic balance solve's over its modes whatever modes
    # either keeps, since both restrict one padded completion
    bare = model(amp = 0.5, direct = 1.0, noise = NoiseCovariance([zero1, zero1]; completed = true, padding = 8))
    bsol = transientsolve(transientproblem(one(bare)), (0.0, 20e-9 - dt); dt, record = :checkpoints)
    bplan = transientquantumplan(bsol, bsol.times[501:end], [2pi*0.4e9])
    v2 = Float64[]
    for nm in (2, 4)
        bath = sort!(abs.([2pi*(0.4e9 + m*1e9) for m in -nm:nm]))
        bn = transientnoise(bsol, bplan; frequencies = bath, weights = fill(2pi/10e-9, length(bath)))
        @test bn.diagnostics.passed
        Lb = onladder(bare, bath, 2pi*0.4e9)
        rows = Lb.rows
        Sf, _, Vf = JC.pumpednoisematrices(bare, rows, Lb.cols, Lb.K)
        i = argmin(abs.(rows .- 2pi*0.4e9))
        @test isapprox(bn.covariance[1, 1] + bn.covariance[2, 2], sum(abs2, Sf[i, :]) + 2real(Vf[i, i]); rtol = 1e-4)
        hbb = hbsolve([2pi*0.4e9], (wp,), [], (nm,), (4,), one(bare); threewavemixing = true, returnCnoise = true)
        @test isapprox(real(Vf[i, i]), real(hbb.linearized.Cnoise((0,), 1, (0,), 1, 1)); rtol = 1e-10)
        push!(v2, real(Vf[i, i]))
    end
    @test isapprox(v2[1], v2[2]; rtol = 1e-4)
    # the noise of an idler survives export, fitting and the transient:
    # a solve holds its idler at a negative frequency, and the noise
    # there is the noise at the positive frequency a transient measures,
    # transposed, so the fitted block emits what the source does rather
    # than the vacuum its commutator alone would require
    src = RationalScattering(fill(-wp, 1, 1), fill(wp, 1, 1), fill(0.5, 1, 1), zeros(1, 1);
        noise = NoiseCovariance(fill(10.0, 1, 1)))
    sideband = hbsolve(wp .* collect(range(0.35, 0.45; length = 5)), (wp,), [], (1,), (2,), one(src);
        threewavemixing = true, returnCnoise = true).linearized
    fit = RationalScattering(LinearizedScattering(sideband, wp; noise = NoiseCovariance(sideband.Cnoise)), 1; noisetol = 1e-6)
    var = Float64[]
    for blk in (src, fit)
        isol = transientsolve(transientproblem(one(blk)), (0.0, 20e-9 - dt); dt, record = :checkpoints)
        iplan = transientquantumplan(isol, isol.times[501:end], [2pi*0.6e9])
        inoise = transientnoise(isol, iplan; frequencies = [2pi*0.6e9], weights = [2pi/10e-9])
        @test inoise.diagnostics.passed
        push!(var, tr(inoise.covariance))
    end
    @test isapprox(var[1], var[2]; rtol = 1e-10)
    @test var[1] > 10
    # the frozen stage operator carries the block's unconverted response
    # and the stage correction its modulation, exactly: a linear circuit
    # with a strongly converting block steps on one factorization, one
    # correction a step
    p = transientproblem(one(model(amp = 0.5)); sources = [TransientSource(1, t -> 1e-9*sinpi(2*0.4e9*t))])
    lin = transientsolve(p, (0.0, 4e-9); dt)
    @test lin.stats.factorizations == 1 && lin.stats.newtoncorrections == lin.stats.steps
    # the stage correction is rebuilt with the factorization when the
    # junctions of the circuit ask for a fresh one
    cj = one(model(amp = 0.5, noise = NoiseCovariance([fill(10.0, 1, 1), zero1])), (:jj, 1, 0, JosephsonJunction(1e-9)), (:cap, 1, 0, Capacitor(1e-12)))
    pj = transientproblem(cj)
    sysj = JC.transientsystem(pj, dt, LobattoIIIA(), JC.CPU(), JC.KLUFactorization())
    bfj = JC.batchfactor(sysj, 1)
    st = JC.batchstepper(sysj, [pj], 1e-12, 1e-13, 100, bfj)
    JC.setstate!(st, zeros(length(pj), 1), zeros(length(pj), 1), nothing)
    JC.stageweights!(st.rw, sysj, 0.18e-9, 0.04e-9, sysj.collocation.coefficients)
    st.refresh!(nothing)
    Kold = copy(st.rw.correction.K)
    fill!(st.phi, 1.2)
    st.refresh!(nothing)
    @test norm(st.rw.correction.K .- Kold) > 0
    r = randn(size(st.delta))
    a, b = zero(r), zero(r)
    st.solve!(a, r)
    JC.stagefactors!(st.rw, sysj, st.bf, sysj.collocation.coefficients, st.rc, st.zc)
    st.solve!(b, r)
    @test a == b
    # and that circuit in time, a weak signal through the block beside
    # the junction, against the linearized solve of the same circuit
    fs, Is = 0.4e9, 1e-9
    fi = 1e9 - fs
    a0 = Is*sqrt(Z0)/2
    hb = hbsolve([2pi*fs], (wp,), [], (2,), (4,), cj; threewavemixing = true)
    tsol = transientsolve(transientproblem(cj; sources = [TransientSource(1, t -> Is*sinpi(2fs*t))]), (0.0, 80e-9);
        dt)
    iqplan = transientiqplan(tsol, tsol.times, [2pi*fs, 2pi*fi]; duration = 40e-9, ports = [1, 1], stride = 400)
    iq = transientiq(iqplan, tsol.outgoing)
    @test isapprox(abs(iq[1, end])/a0, abs(hb.linearized.S((0,), 1, (0,), 1, 1)); rtol = 1e-3)
    @test isapprox(abs(iq[2, end])/a0, abs(hb.linearized.S((-1,), 1, (0,), 1, 1))*sqrt(fi/fs); rtol = 1e-2)
end

@testset "the tangent's state along its record and its blocks' states at the end" begin
    # the JPA fed through a rational series inductor, driven from rest:
    # the tangent along a kick of the junction's flux, its fluxes at every
    # recorded time and the block's state at the end, against central
    # differences of two solves started kicked
    R0, L = 50.0, 2e-9
    a = 2R0/L
    u = [1.0, -1.0]
    series = RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = R0)
    jpa = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = R0)), (:l, 1, 2, series), (:cc, 2, 3, Capacitor(100e-15)),
        (:jj, 3, 0, JosephsonJunction(1000e-12)), (:cj, 3, 0, Capacitor(1000e-15))])
    wp = 2pi*4.75001e9
    T = 2pi/wp
    # the drive rises from zero, so that rest is consistent with it at the
    # port node, which no capacitor touches
    p = transientproblem(jpa; sources = [TransientSource(1, t -> 2*0.00565e-6*sin(wp*t/6)^2*cos(wp*t))])
    rest = transientstate(p)
    n = length(rest.flux)
    kick = zeros(n); kick[3] = 1.0
    eps = 1e-4
    kicked(s) = TransientState(rest.flux .+ s*eps .* kick, rest.rate, rest.waves, rest.wavesdt, rest.blockstates)
    solve(state) = transientsolve(p, (0.0, 3T); dt = T/64, initialstate = state, record = :states, rtol = 1e-12)
    sol, plus, minus = solve(rest), solve(kicked(1)), solve(kicked(-1))
    fluxes = Matrix{Float64}[]
    tg = transienttangent(sol, zeros(1, length(sol.times), 1);
        initialstate = (reshape(kick, n, 1), zeros(n, 1), nothing, zeros(1, 1)),
        statesink = (k, flux, rate, states, waves) -> push!(fluxes, copy(flux)))
    @test reduce(hcat, fluxes) ≈ (Array(plus.flux) .- Array(minus.flux)) ./ (2eps) rtol=1e-6
    @test vec(tg.finalstates) ≈ (plus.finalstates .- minus.finalstates) ./ (2eps) rtol=1e-6
end

@testset "the state sink's rate along a direction without capacitance" begin
    JC = JosephsonCircuits
    # an inductor of 1 H driven by the tangent current phi0 t^3: its flux
    # is t^3 and its rate 3 t^2, which the cubic through the fluxes gives
    # at every recorded time after the first step, whose quadratic gives
    # 5/2, at an unterminated port, whose voltage reads the rate, and
    # behind a current source, which no port reads; the last rate the sink
    # receives is the final rate
    ported = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 1.0, termination = nothing)), (:l, 1, 0, Inductor(1.0))])
    sourced = Circuit(Any[(:is, 0, 1, CurrentSource(0.0)), (:l, 1, 0, Inductor(1.0)),
        (:p, 2, 0, Port(1; Z0 = 1.0)), (:c, 2, 0, Capacitor(1.0))])
    for (c, target) in ((ported, 1), (sourced, "is"))
        sol = transientsolve(transientproblem(c), (0.0, 3.0); dt = 1.0, record = :phases)
        rates = Float64[]
        tg = transienttangent(sol, reshape(JC.phi0 .* sol.times .^ 3, 1, :); targets = [target],
            statesink = (k, flux, rate, states, waves) -> push!(rates, rate[1, 1]))
        expected = [i == 2 ? 2.5 : 3t^2 for (i, t) in enumerate(sol.times)]
        @test rates ≈ expected atol = 1e-9
        @test last(rates) ≈ tg.finalrate[1] atol = 1e-9
        target == 1 && @test vec(tg.voltage) ./ JC.phi0 ≈ expected atol = 1e-9
    end
end

@testset "a transient started on a harmonic balance orbit stays on it" begin
    JC = JosephsonCircuits
    # the JPA fed through a rational series inductor, whose state the pump
    # drives, through a two-port shunt capacitor, whose own equations
    # leave the current through it to the circuit, and through the series
    # inductor with its port written ground first, which both solvers drive
    # into its first terminal, the transient given the drive as written:
    # from the state of the orbit at time zero the block's equations hold,
    # and under the drive the transient follows the orbit, departing from
    # it by the step's own error alone, which falls as the fourth power of
    # the step, the Newton solve converged well below it
    R0, L, Csh = 50.0, 2e-9, 1e-12
    a, ash = 2R0/L, 2/(R0*Csh)
    u = [1.0, -1.0]
    series = RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = R0)
    shunt = RationalScattering(fill(-ash, 1, 1), ones(1, 2), fill(ash, 2, 1), -Matrix(1.0I, 2, 2); zref = R0)
    wp = 2pi*4.75001e9
    T = 2pi/wp
    for (block, terminals) in ((series, (1, 0)), (shunt, (1, 0)), (series, (0, 1)))
        jpa = Circuit(Any[(:p1, terminals..., Port(1; Z0 = R0)), (:b, 1, 2, block), (:cc, 2, 3, Capacitor(100e-15)),
            (:jj, 3, 0, JosephsonJunction(1000e-12)), (:cj, 3, 0, Capacitor(1000e-15))])
        Ip = 0.00565e-6
        hb = hbnlsolve((wp,), (16,), [(mode = (1,), port = 1, current = Ip)], jpa; keyedarrays = false, rtol = 1e-12)
        p = transientproblem(jpa; sources = [TransientSource(1, t -> 2real(Ip*cis(wp*t)))])
        state = JC.orbitstate(p, hb)
        b = only(p.blocks)
        voltage(node) = node > 0 ? JC.phi0*state.rate[node] : 0.0
        v = [voltage(b.signal[q]) - voltage(b.ref[q]) for q in 1:2]
        i = JC.phi0 .* state.flux[b.auxbase .+ (1:2)] ./ p.Lscale
        incident, reflected = (v ./ sqrt.(b.R) .+ sqrt.(b.R) .* i) ./ 2, (v ./ sqrt.(b.R) .- sqrt.(b.R) .* i) ./ 2
        @test norm(reflected .- b.S*incident .- b.C*state.blockstates) < 1e-10*norm(incident)
        F = reshape(hb.nodeflux, length(hb.modes), :)
        phase(t) = sum(2real(F[k, 3]*cis(only(mode)*wp*t)) for (k, mode) in enumerate(hb.modes))
        function departure(steps)
            sol = transientsolve(p, (0.0, 20T); dt = T/steps, initialstate = state, record = :states, rtol = 1e-12)
            return maximum(abs(Array(sol.flux)[3, k] - phase(t)) for (k, t) in enumerate(sol.times))
        end
        coarse, fine = departure(64), departure(128)
        @test coarse < 1e-5
        @test fine < coarse/12
    end
    # the junction beside a block pumped at twice its pump, whose
    # conversion, H_1(s) = g (s + i w)/((s + a1)(s + a2)), takes the
    # pump's odd harmonics into each other and none into a conjugate's, so
    # that harmonic balance's orbit through the block is the block's in
    # time, and the junction behind a mismatched line from its port, the
    # line's history over its delay formed from the orbit's waves at the
    # step: at the start the block's relation, its modulated outputs
    # included, holds to the conversion harmonic balance drops out of its
    # last harmonic, the line's, v = sqrt(Z) (a + q) with the arriving
    # wave read from the history as the solve reads it, to that read's
    # interpolation, and the transient follows the orbit as above
    omega = 0.8
    period = 2pi/omega
    p0 = JC.RationalScatteringProvider(fill(-3.0, 1, 1), ones(1, 1), fill(0.3, 1, 1), fill(0.1, 1, 1))
    a1, a2, g = 2.0, 4.0, 0.2
    pc = JC.RationalScatteringProvider([-a1 0.0; 0.0 -a2], ones(2, 1), g .* [a1/(a1 - a2) a2/(a2 - a1)], zeros(1, 1))
    ps = JC.RationalScatteringProvider([-a1 0.0; 0.0 -a2], ones(2, 1), (g*omega/(a2 - a1)) .* [1.0 -1.0], zeros(1, 1))
    pumped = LinearizedScattering([p0, JC.ModulatedRationalProvider(pc, ps)], 2omega; harmonics = [0, 1], nports = 1, zref = 1.0)
    beside = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 20.0)), (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0)),
        (:b, 1, pumped)])
    behind = Circuit(Any[(:p, 1, 0, Port(1; Z0 = 20.0)), (:line, 1, 2, TransmissionLine(10.0, 1.0; vp = 1.0)),
        (:j, 2, 0, JosephsonJunction(1.0)), (:c, 2, 0, Capacitor(1.0))])
    for (c, node) in ((beside, 1), (behind, 2))
        hb = hbnlsolve((omega,), (12,), [(mode = (1,), port = 1, current = 0.04*JC.phi0)], c;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        p = transientproblem(c; sources = JC.orbitsources(hb))
        F = reshape(hb.nodeflux, length(hb.modes), :)
        phase(t) = sum(2real(F[k, node]*cis(only(mode)*omega*t)) for (k, mode) in enumerate(hb.modes))
        function departure(steps)
            state = JC.orbitstate(p, hb; dt = period/steps)
            voltage(k) = k > 0 ? JC.phi0*state.rate[k] : 0.0
            for bl in p.blocks
                v = voltage(bl.signal[1]) - voltage(bl.ref[1])
                i = JC.phi0*state.flux[bl.auxbase + 1]/p.Lscale
                incident, reflected = (v/sqrt(bl.R[1]) + sqrt(bl.R[1])*i)/2, (v/sqrt(bl.R[1]) - sqrt(bl.R[1])*i)/2
                out = bl.S[1, 1]*incident + only(bl.C*state.blockstates) +
                    sum(JC.modulationweight(bl, m, 0.0)*only(m.C*state.blockstates) for m in bl.modulations)
                @test abs(reflected - out) < 1e-8*abs(incident)
            end
            q = JC.initialarrivals(state, p)
            for (l, line) in enumerate(p.lines)
                v = [voltage(line.signal[e]) - voltage(line.ref[e]) for e in 1:2]
                @test norm(v ./ sqrt(line.Z) .- state.waves[2l - 1:2l, end] .- q[2l - 1:2l]) < 1e-7*norm(v)/sqrt(line.Z)
            end
            sol = transientsolve(p, (0.0, 20period); dt = period/steps, initialstate = state, record = :states, rtol = 1e-12)
            return maximum(abs(Array(sol.flux)[node, k] - phase(t)) for (k, t) in enumerate(sol.times))
        end
        coarse, fine = departure(64), departure(128)
        @test coarse < 1e-5
        @test fine < coarse/12
        # at 16 steps a period the read of the line's history at the start
        # misses the orbit by more than the tolerance and by less than the
        # read's own error, so the start is accepted, and the transient
        # stays within the step's error of the orbit
        if !isempty(p.lines)
            coarsest = transientsolve(p, (0.0, period); dt = period/16, initialstate = JC.orbitstate(p, hb; dt = period/16),
                record = :states)
            @test maximum(abs(coarsest.flux[node, k] - phase(t)) for (k, t) in enumerate(coarsest.times)) < 1e-3
        end
    end
    # a flux pumped SQUID whose bias line is perfectly coupled, k = 1, to
    # the loop on a node without capacitance: the current along the null
    # vector of the coupled inductors, which the orbit's fluxes leave
    # free, is read at the start from that node's equation, and the
    # transient follows the orbit
    Ljq = JC.phi0/(2pi*3.17e-6)
    squid = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(16e-15)), (:lr, 2, 0, Inductor(0.4e-9)),
        (:cr, 2, 0, Capacitor(0.3e-12)), (:la, 2, 3, Inductor(20e-12)), (:j1, 3, 0, JosephsonJunction(Ljq)),
        (:cj1, 3, 0, Capacitor(10e-15)), (:ll, 3, 4, Inductor(34e-12)), (:j2, 4, 0, JosephsonJunction(Ljq)),
        (:cj2, 4, 0, Capacitor(10e-15)), (:ldc, 5, 0, Inductor(0.74e-12)), (:k, :ll, :ldc, MutualInductor(1.0)),
        (:p2, 5, 0, Port(2; Z0 = 50.0))])
    wq = 2pi*12e9
    hbq = hbnlsolve((wq,), (8,), [(mode = (0,), port = 2, current = 60e-6), (mode = (1,), port = 2, current = 20e-6)], squid;
        keyedarrays = false, dc = true, even = true)
    pq = transientproblem(squid; sources = JC.orbitsources(hbq))
    Fq = reshape(hbq.nodeflux, length(hbq.modes), :)
    orbitphase(t) = sum((all(iszero, mode) ? 1 : 2)*real(Fq[k, 3]*cis(only(mode)*wq*t)) for (k, mode) in enumerate(hbq.modes))
    orbitdeparture(steps) = (sol = transientsolve(pq, (0.0, 20*2pi/wq); dt = 2pi/wq/steps, initialstate = JC.orbitstate(pq, hbq),
        record = :states); maximum(abs(Array(sol.flux)[3, k] - orbitphase(t)) for (k, t) in enumerate(sol.times)))
    coarseq, fineq = orbitdeparture(32), orbitdeparture(64)
    @test coarseq < 1e-4*maximum(abs, Fq[:, 3])
    @test fineq < coarseq/12
end
