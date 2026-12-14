using Test, JosephsonCircuits, LinearAlgebra, SparseArrays, Random

# a dense factorization which counts its solves, extending `factorize`,
# whose many methods no compiled caller holds an edge to: a method of
# `freshfactorization!` would invalidate the image's solvers
struct CountingFactorization <: JosephsonCircuits.AbstractFactorization
    solves::Base.RefValue{Int}
end
struct CountedLU{F}
    factor::F
    solves::Base.RefValue{Int}
end
JosephsonCircuits.factorize(f::CountingFactorization, A) = CountedLU(lu(Matrix(A)), f.solves)
function LinearAlgebra.ldiv!(f::CountedLU, b::AbstractVector)
    f.solves[] += 1
    return ldiv!(f.factor, b)
end

# a backend whose eigensolve gives the host's multipliers and no vectors,
# as a device's gives none where its left vectors fail their backward error
struct RefusingBackend <: JosephsonCircuits.KernelAbstractions.Backend end
function JosephsonCircuits.mapspectrum!(M::Matrix{Float64}, ilo::Int, ihi::Int, ::RefusingBackend)
    values, _, form, rung = JosephsonCircuits.mapspectrum!(copy(M), ilo, ihi, JosephsonCircuits.KernelAbstractions.CPU())
    return values, ks -> nothing, form, rung
end

# the dense companion pencil `(A, B)` of the quadratic pole problem
# `(Q0 + s Q1 + s^2 Q2) x = 0`, written out
function polecompanion(sys)
    n = size(sys.Q0, 1)
    A, B = zeros(ComplexF64, 2n, 2n), zeros(ComplexF64, 2n, 2n)
    for i in 1:n
        A[i, n+i] = 1
        B[i, i] = 1
    end
    A[n+1:end, 1:n] = -sys.Q0
    A[n+1:end, n+1:end] = -sys.Q1
    B[n+1:end, n+1:end] = sys.Q2
    return A, B
end

@testset "HB poles" begin
    JC = JosephsonCircuits
    # Compare sets without depending on the eigensolver's ordering.
    distance(a, b) = maximum(x -> minimum(abs.(x .- b)), a; init = 0.0)
    closepoles(a, b; tol = 1e-9) = length(a) == length(b) &&
        max(distance(a, b), distance(b, a)) < tol

    @testset "RLC poles, units, ports, and the sparse inverse" begin
        for w0 in (1.0, 2pi*8e9)
            C, L, R = 0.5/w0, 2/w0, 2.0
            c = Circuit([(:r, 1, 0, Resistor(R)),
                (:c, 1, 0, Capacitor(C)), (:l, 1, 0, Inductor(L))])
            expected = w0 .* [-0.5 + sqrt(3)/2*im, -0.5 - sqrt(3)/2*im]
            p = hbstability(c)
            @test closepoles(p.poles/w0, expected/w0)
            @test p.converged
            @test p.infinite == 0
            @test all(iszero, p.edgeweights)
            @test size(p.nodevoltage) == (1, 1, 2)
            @test size(p.junctionflux) == (1, 0, 2)
            for scale in (0.3w0, 4w0)
                q = hbstability(compile(c); frequencyscale = scale)
                @test closepoles(q.poles/w0, expected/w0)
            end
            q = hbstability(c; method = ShiftInvert(w0*(0.1 + im); nev = 2))
            @test q.converged
            @test closepoles(q.poles/w0, expected/w0)
            @test all(==(1), q.shiftindices)
            @test only(q.searches).converged == 2
            # the search starts from a fixed vector: it leaves the random
            # stream alone, and gives the same poles whatever its state
            Random.seed!(1)
            again = hbstability(c; method = ShiftInvert(w0*(0.1 + im); nev = 2))
            drawn = rand()
            Random.seed!(1)
            @test rand() == drawn
            @test again.poles == q.poles
            # Port termination is physical damping; reference impedance
            # alone does not add damping to an unterminated port.
            port = Circuit([(:p, 1, 0, Port(1; Z0 = R)),
                (:c, 1, 0, Capacitor(C)), (:l, 1, 0, Inductor(L))])
            @test closepoles(hbstability(port).poles/w0, expected/w0)

            sys = JC.hbpolesystem(compile(c), Dict(), nothing, (0,), w0)
            A, B = polecompanion(sys)
            z = 0.15 + 0.3im
            n = size(sys.Q0, 1)
            op = JC.PoleShiftInvert(JC.kluordered(sys.Q0 + z*sys.Q1 + z^2*sys.Q2), sys.Q1, sys.Q2, z,
                zeros(ComplexF64, n), zeros(ComplexF64, n))
            x = randn(ComplexF64, size(A, 1))
            y = similar(x)
            mul!(y, op, x)
            @test y ≈ (A-z*B)\(B*x) rtol = 1e-12
            mul!(y, op, 2x)
            @test y ≈ (A-z*B)\(B*(2x)) rtol = 1e-12
        end
    end

    @testset "DC coordinates and algebraic modes" begin
        rc = Circuit([(:r, 1, 0, Resistor(2.0)), (:c, 1, 0, Capacitor(0.5))])
        p = hbstability(rc)
        @test p.poles ≈ [-1.0]
        @test p.infinite == 1
        @test p.converged
        q = hbstability(rc; method = ShiftInvert(0.1im; nev = 1))
        @test q.converged
        @test q.poles ≈ [-1.0]
        # A capacitor with no discharge path has a physical zero mode.
        # It must survive the removal of the arbitrary constant flux.
        cap = Circuit([(:c, 1, 0, Capacitor(0.5))])
        p = hbstability(cap)
        @test p.poles == [0.0]
        @test norm(p.nodevoltage) > 0
        @test p.converged
        q = hbstability(cap; method = ShiftInvert(0.1im; nev = 1))
        @test q.converged
        @test abs(only(q.poles)) < 1e-12
        # A repeated pole closes the Krylov space early, and the search
        # continues from drawn vectors, which a generator seeded alike at
        # every search gives: four equal
        # RC branches, a pole four times over, and two capacitors, a zero
        # pole twice, give the same poles whatever the caller's random
        # state, and leave it where it was
        for (c, pole) in ((Circuit(vcat([(Symbol(:r, i), i, 0, Resistor(2.0)) for i in 1:4],
                    [(Symbol(:c, i), i, 0, Capacitor(0.5)) for i in 1:4])), -1.0),
                (Circuit([(Symbol(:c, i), i, 0, Capacitor(1.0)) for i in 1:2]), 0.0))
            method = ShiftInvert(0.1im; nev = 4)
            Random.seed!(123)
            drawn = rand()
            Random.seed!(123)
            p = hbstability(c; method)
            @test rand() == drawn
            @test all(x -> abs(x - pole) < 1e-9, p.poles)
            Random.seed!(456)
            @test hbstability(c; method).poles == p.poles
        end
        # An algebraic voltage divider with one capacitor has one pole,
        # not two slow poles invented by regularizing the capacitance.
        divider = Circuit([(:r1, 1, 0, Resistor(2.0)),
            (:r2, 1, 2, Resistor(3.0)), (:c, 2, 0, Capacitor(0.5))])
        p = hbstability(divider)
        @test p.poles ≈ [-0.4]
        @test p.infinite == 3
        @test p.converged
        resistor = Circuit([(:r, 1, 0, Resistor(2.0))])
        p = hbstability(resistor)
        @test isempty(p.poles)
        @test p.infinite == 2
        q = hbstability(resistor; method = ShiftInvert(0.1im))
        @test isempty(q.poles)
        # Negative conductance is an allowed active, time-local element.
        active = Circuit([(:r, 1, 0, Resistor(-2.0)), (:c, 1, 0, Capacitor(0.5))])
        @test hbstability(active).poles ≈ [1.0]
    end

    @testset "floating inductive island and mutual inductance" begin
        # Common voltage decays with rate G/C; the differential mode is
        # an RLC oscillator with stiffness 2/L. No artificial flux zero.
        for reversed in (false, true)
            a, b = reversed ? (2, 1) : (1, 2)
            c = Circuit([(:r1, 1, 0, Resistor(4.0)),
                (:r2, 2, 0, Resistor(4.0)),
                (:c1, 1, 0, Capacitor(1.0)), (:c2, 2, 0, Capacitor(1.0)),
                (:l, a, b, Inductor(2.0))])
            expected = ComplexF64[-0.25, -0.125+sqrt(1-0.125^2)*im,
                -0.125-sqrt(1-0.125^2)*im]
            p = hbstability(c)
            @test closepoles(p.poles, expected)
            @test p.converged
        end
        c = Circuit([(:c1, 1, 0, Capacitor(1.0)),
            (:c2, 2, 0, Capacitor(1.0)), (:l1, 1, 0, Inductor(2.0)),
            (:l2, 2, 0, Inductor(2.0)), (:k, :l1, :l2, MutualInductor(0.3))])
        p = hbstability(c)
        expected = im .* [1/sqrt(2*1.3), -1/sqrt(2*1.3),
            1/sqrt(2*0.7), -1/sqrt(2*0.7)]
        @test closepoles(p.poles, expected)
        @test p.converged
        @test p.infinite == 4
        perfect = Circuit([(:c1, 1, 0, Capacitor(1.0)),
            (:c2, 2, 0, Capacitor(1.0)), (:l1, 1, 0, Inductor(2.0)),
            (:l2, 2, 0, Inductor(2.0)), (:k, :l1, :l2, MutualInductor(1.0))])
        p = hbstability(perfect)
        @test closepoles(p.poles, [0.5im, -0.5im])
        @test p.infinite == 6
        @test p.converged
        # the frequency scale of a static circuit counts the coupled
        # inductors: two resonators of nanohenries and picofarads coupled
        # by 0.3, whose poles are the square roots of the eigenvalues of
        # the inverse inductance matrix over the capacitance, by each
        # method, and through a shunt resistance at each node, which damps
        # every mode at 1/(2RC)
        L1, L2, Cr, kc, R = 1e-9, 1.2e-9, 1e-12, 0.3, 1e4
        Lm = kc*sqrt(L1*L2)
        wr = sqrt.(eigvals(Symmetric(inv([L1 Lm; Lm L2]) ./ Cr)))
        resonators(shunts; k = kc) = Circuit(vcat(Any[(:l1, 1, 0, Inductor(L1)),
            (:l2, 2, 0, Inductor(L2)), (:k, :l1, :l2, MutualInductor(k)),
            (:c1, 1, 0, Capacitor(Cr)), (:c2, 2, 0, Capacitor(Cr))],
            shunts ? Any[(:r1, 1, 0, Resistor(R)), (:r2, 2, 0, Resistor(R))] : Any[]))
        for p in (hbstability(resonators(false)),
                hbstability(resonators(false); method = DenseSpectrum()))
            @test closepoles(p.poles ./ 1e10, vcat(im .* wr, -im .* wr) ./ 1e10)
            @test p.converged && p.infinite == 4
        end
        a = 1/(2R*Cr)
        damped = vcat(-a .+ im .* sqrt.(wr.^2 .- a^2), -a .- im .* sqrt.(wr.^2 .- a^2))
        p = hbstability(resonators(true); method = ShiftInvert([3e10im]))
        @test closepoles(p.poles ./ 1e10, damped ./ 1e10) && p.converged
        p = hbstability(resonators(false); method = ContourIntegral(3e10im, 2e10))
        @test closepoles(p.poles ./ 1e10, im .* wr ./ 1e10) && p.converged
        # the contour's cut holds a pole far from the scale of the coupled
        # inductors' floating nodes: the one pole -1/(R C) of a fast node
        Rf, Cf = 0.013329339285524528, 1.5078042439488416e-16
        fast = Circuit([(:r, 1, 0, Resistor(Rf)), (:c, 1, 0, Capacitor(Cf)), (:l1, 2, 1, Inductor(1e-7)),
            (:l2, 3, 1, Inductor(1.6e-6)), (:k, :l1, :l2, MutualInductor(0.5))])
        p = hbstability(fast; method = ContourIntegral(-1/(Rf*Cf) + 0im, 0.1/(Rf*Cf)))
        @test p.converged && length(p.poles) == 1 && isapprox(only(p.poles), -1/(Rf*Cf); rtol = 1e-10)
        # a perfect coupling of either sign, whose inductance matrix is
        # singular to rounding, adds no stiffness of its own, and the
        # shunted pair has its one finite mode, through the inductance
        # L1 + L2 the matrix keeps, and no other
        w0 = 1/sqrt((L1 + L2)*Cr)
        for k in (1.0, -1.0)
            p = hbstability(resonators(true; k))
            @test closepoles(p.poles ./ 1e10,
                [-a + im*sqrt(w0^2 - a^2), -a - im*sqrt(w0^2 - a^2)] ./ 1e10)
            @test p.converged
        end
        # with nothing else to set the frequency scale by, the pair counts
        # its inductors' own stiffness: a pair from node 1 to ground and
        # from node 2 to node 1, L2 = 4 L1, coupled by -1, holds node 2 at
        # minus node 1, one mode at 1/sqrt(L1 (C1 + C2))
        La, Ca, Cb = 2.735958961636467e-12, 1.5862426821924599e-12, 2.914305149179227e-8
        alone = Circuit([(:c1, 1, 0, Capacitor(Ca)), (:c2, 2, 0, Capacitor(Cb)), (:l1, 1, 0, Inductor(La)),
            (:l2, 2, 1, Inductor(4La)), (:k, :l1, :l2, MutualInductor(-1.0))])
        p = hbstability(alone)
        wa = 1/sqrt(La*(Ca + Cb))
        @test closepoles(p.poles ./ wa, [im, -im]) && p.converged
        # the same pair under the period map, of unit inductances,
        # capacitances and resistances of ten: the constraint leaves one
        # flux, 2 s^2 + 0.2 s + 1 = 0, and the map, started on the
        # constraint, has those two poles and none off it
        unit(k) = Circuit([(:ra, 1, 0, Resistor(10.0)), (:rb, 2, 0, Resistor(10.0)), (:ca, 1, 0, Capacitor(1.0)),
            (:cb, 2, 0, Capacitor(1.0)), (:la, 1, 0, Inductor(1.0)), (:lb, 2, 0, Inductor(1.0)), (:k, :la, :lb, MutualInductor(k))])
        for k in (1.0, -1.0)
            m = hbstability(unit(k); pumpfrequency = 1.0, Nmodulationharmonics = (0,), method = Monodromy(steps = 64, nev = :all))
            @test closepoles(m.poles, [-0.05 + im*sqrt(7.96)/4, -0.05 - im*sqrt(7.96)/4]; tol = 1e-6)
            @test m.converged
        end
        # the coupled stiffness, estimated from one sparse factorization of
        # the coupled inductance matrix: on a ladder of 60 series inductors
        # each coupled to its neighbours, the 1-norm of the dense product
        # of the incidence and the inverse, at least its largest entry and
        # within four times it
        ladder = Circuit(vcat(
            Any[(Symbol(:l, i), i - 1, i, Inductor(1e-9)) for i in 1:60],
            Any[(Symbol(:c, i), i, 0, Capacitor(1e-13)) for i in 1:60],
            Any[(Symbol(:k, i), Symbol(:l, i), Symbol(:l, i + 1), MutualInductor(0.1)) for i in 1:59]))
        psc = compile(ladder)
        nm = numericmatrices(psc, Dict())
        coupled = nm.coupledbranches
        Ld = Matrix(nm.Lc)
        Rd = Matrix(psc.topology.Rbn[coupled, :])
        Kd = transpose(Rd)*(Ld\Rd)
        estimate = JC.coupledstiffness(nm.Lc, coupled, psc.topology.Rbn)
        @test estimate ≈ opnorm(Kd, 1) rtol = 1e-12
        @test maximum(abs, Kd) <= estimate <= 4*maximum(abs, Kd)
    end

    @testset "the coupled stiffness of the pole scale against a dense oracle" begin
        # the oracle: the coupled groups from the transitive closure of the
        # pattern of the dense inductance matrix, each group's 1-norm of
        # transpose(Rc)*inv(L)*Rc in extended precision, a group singular
        # to working precision counting nothing, and the largest
        function parts(c)
            psc = compile(c)
            nm = numericmatrices(psc, Dict())
            return nm.Lc, nm.coupledbranches, psc.topology.Rbn
        end
        function oracle(Lc, coupled, Rbn)
            L = Matrix(Lc)
            Rc = Matrix{Float64}(Rbn[coupled, :])
            reach = abs.(L) .> 0
            for _ in 1:size(L, 1)
                reach = (reach*reach) .> 0
            end
            best = 0.0
            for g in unique(findall(reach[:, j]) for j in axes(L, 2))
                1/cond(L[g, g], 1) < length(g)*eps() && continue
                nodes = findall(!iszero, vec(sum(abs, Rc[g, :]; dims = 1)))
                best = max(best, opnorm(transpose(Rc[g, nodes])*(lu(big.(L[g, g]))\big.(Rc[g, nodes])), 1))
            end
            return Float64(best)
        end
        # eight inductors to ground shunted by 1 pF, pairs (1,2), (4,6) and
        # (7,8) coupled by 0.25 and (3,5) nearly perfectly, its stiff
        # direction antisymmetric, numbered by
        # `perm`, the inductors in `flipped` written from ground with their
        # couplings negated, the same circuit
        function eight(delta, perm; flipped = ())
            L = Matrix{Float64}(I, 8, 8)
            for (i, j) in ((1, 2), (4, 6), (7, 8))
                L[i, j] = L[j, i] = 0.25
            end
            L[3, 3] = L[5, 5] = (1 + delta)/2
            L[3, 5] = L[5, 3] = (1 - delta)/2
            L = L[perm, perm]
            sign(i) = i in flipped ? -1 : 1
            c = Any[]
            for i in 1:8
                push!(c, (Symbol(:c, i), i, 0, Capacitor(1e-12)),
                    (Symbol(:l, i), (i in flipped ? (0, i) : (i, 0))..., Inductor(L[i, i]*1e-9)))
            end
            for i in 1:8, j in i+1:8
                iszero(L[i, j]) || push!(c, (Symbol(:k, i, :_, j), Symbol(:l, i), Symbol(:l, j),
                    MutualInductor(sign(i)*sign(j)*L[i, j]/sqrt(L[i, i]*L[j, j]))))
            end
            return Circuit(c)
        end
        for delta in (2.0^-20, 2.0^-40, 2.0^-52)
            # double precision resolves the stiff pair's inverse to the
            # rounding of its entries over `delta`; at the last `delta` the
            # pair is singular and counts nothing
            rtol = delta > 8eps() ? max(1e-12, 4eps()/delta) : 1e-12
            scales = map(([1, 2, 3, 4, 5, 6, 7, 8], [3, 5, 1, 2, 4, 6, 7, 8],
                    [8, 5, 7, 1, 6, 3, 2, 4])) do perm
                c = eight(delta, perm)
                expected = sqrt(oracle(parts(c)...)/1e-12)
                @test hbstability(c).frequencyscale ≈ expected rtol = rtol
                @test hbstability(eight(delta, perm; flipped = (2, 3, 8))).frequencyscale ≈
                    expected rtol = rtol
                expected
            end
            @test all(isapprox.(scales, scales[1]; rtol))
        end
        # the nearly perfect pair's stiff modes at 3.3e16 rad/s, poles
        # however ill conditioned: every one of the sixteen
        @test length(hbstability(eight(2.0^-40, 1:8)).poles) == 16
        # a perfectly coupled pair beside the resonators coupled by 0.3,
        # each node at 1 pF: the pair's singular matrix drops only itself,
        # and the dense spectrum finds the resonators' modes and the pair's
        # one finite mode through L3 + L4
        L1, L2, L3, Cr = 1e-9, 1.2e-9, 2e-9, 1e-12
        twopairs = Circuit([(:c1, 1, 0, Capacitor(Cr)), (:c2, 2, 0, Capacitor(Cr)),
            (:l1, 1, 0, Inductor(L1)), (:l2, 2, 0, Inductor(L2)), (:k, :l1, :l2, MutualInductor(0.3)),
            (:c3, 3, 0, Capacitor(Cr)), (:c4, 4, 0, Capacitor(Cr)), (:l3, 3, 0, Inductor(L3)),
            (:l4, 4, 0, Inductor(L3)), (:k34, :l3, :l4, MutualInductor(1.0))])
        p = hbstability(twopairs)
        @test p.frequencyscale ≈ sqrt(oracle(parts(twopairs)...)/Cr) rtol = 1e-12
        Lm = 0.3*sqrt(L1*L2)
        wr = vcat(sqrt.(eigvals(Symmetric(inv([L1 Lm; Lm L2]) ./ Cr))), 1/sqrt(2L3*Cr))
        @test closepoles(p.poles ./ 1e10, vcat(im .* wr, -im .* wr) ./ 1e10)
        @test p.converged
        # two coupled inductors of a group on one branch, the second
        # declared from ground, and an uncoupled inductor across them,
        # each node at 1 pF: the group's stiffness through its branch's
        # incidence twice, against the nodal A' inv(L) A, and the poles
        # with the uncoupled inductor's own 1/L beside it
        La, La2, Lb, Lr = 1e-9, 1.5e-9, 2e-9, 0.7e-9
        shared = Circuit([(:c1, 1, 0, Capacitor(Cr)), (:c2, 2, 0, Capacitor(Cr)),
            (:la, 1, 0, Inductor(La)), (:la2, 0, 1, Inductor(La2)), (:lr, 0, 1, Inductor(Lr)),
            (:lb, 2, 0, Inductor(Lb)), (:k1, :la, :lb, MutualInductor(0.5)),
            (:k2, :la2, :lb, MutualInductor(0.3)), (:k3, :la, :la2, MutualInductor(0.2))])
        Lg = [La 0.2*sqrt(La*La2) 0.5*sqrt(La*Lb); 0.2*sqrt(La*La2) La2 0.3*sqrt(La2*Lb);
            0.5*sqrt(La*Lb) 0.3*sqrt(La2*Lb) Lb]
        Ag = [1 0; -1 0; 0 1]
        Kg = transpose(Ag)*inv(Lg)*Ag
        @test JC.coupledstiffness(parts(shared)...) ≈ opnorm(Kg, 1) rtol = 1e-12
        ws = sqrt.(eigvals(Symmetric(Kg + [1/Lr 0; 0 0]) ./ Cr))
        @test closepoles(hbstability(shared).poles ./ 1e10, vcat(im .* ws, -im .* ws) ./ 1e10)
        # random networks (inductors between random nodes, random sparse
        # couplings up to 0.99, some groups indefinite): the default term
        # is the oracle's, and the estimate a lower bound near it
        rng = MersenneTwister(17)
        for trial in 1:40
            nn = rand(rng, 3:12)
            pairs = shuffle!(rng, [(a, b) for a in 0:nn for b in a+1:nn])
            n = min(length(pairs), rand(rng, 2:30))
            comps = Any[(Symbol(:l, i), pairs[i]..., Inductor(1e-9*10.0^(2rand(rng) - 1))) for i in 1:n]
            append!(comps, [(Symbol(:c, j), j, 0, Capacitor(1e-12)) for j in 1:nn])
            kmax = rand(rng, [0.2, 0.5, 0.9, 0.99])
            used = Set{Tuple{Int,Int}}()
            for m in 1:rand(rng, 1:2n)
                i, j = rand(rng, 1:n), rand(rng, 1:n)
                (i == j || (min(i, j), max(i, j)) in used) && continue
                push!(used, (min(i, j), max(i, j)))
                push!(comps, (Symbol(:k, m), Symbol(:l, i), Symbol(:l, j), MutualInductor(kmax*(2rand(rng) - 1))))
            end
            args = parts(Circuit(comps))
            isempty(args[2]) && continue
            expected = oracle(args...)
            @test JC.coupledstiffness(args...) ≈ expected rtol = 1e-12
            @test 0.5*expected <= JC.coupledstiffness(args...; exactorder = 0) <= (1 + 1e-12)*expected
        end
        # a group larger than the exact order, its stiff pair alike to the
        # rest (both coupled by 0.1 to one inductor of a chain), so that
        # e_a - e_b is an eigenvector orthogonal to the all-ones start, in
        # several numberings: the estimate is the norm
        g = 200
        L = Matrix{Float64}(I, g, g)
        for i in 1:g-3
            L[i, i+1] = L[i+1, i] = 0.2
        end
        L[g-1, g-1] = L[g, g] = (1 + 2.0^-10)/2
        L[g-1, g] = L[g, g-1] = (1 - 2.0^-10)/2
        L[g-1, 99] = L[99, g-1] = L[g, 99] = L[99, g] = 0.1
        for trial in 1:10
            q = trial == 1 ? collect(1:g) : randperm(rng, g)
            Lq = L[q, q]
            stiffness = JC.coupledstiffness(sparse(Lq), 1:g,
                sparse(Matrix{Int}(I, g, g)))
            @test stiffness ≈ opnorm(inv(L), 1) rtol = 1e-12
        end
        # disjoint pairs coupled by 0.1 along a line: each pair's stiffness,
        # and memory which grows with the pairs, not with the pairs times
        # the nodes
        function pairs(g)
            Rbn = spdiagm(0 => ones(Int, 2g), 1 => -ones(Int, 2g - 1))
            Lc = sparse(vcat(1:2g, 1:2:2g, 2:2:2g), vcat(1:2g, 2:2:2g, 1:2:2g),
                vcat(ones(2g), fill(0.1, 2g)), 2g, 2g)
            return Lc, collect(1:2g), Rbn
        end
        allocated(args) = @allocated JC.coupledstiffness(args...)
        small, large = pairs(128), pairs(2048)
        @test JC.coupledstiffness(large...) ≈ oracle(pairs(3)...) rtol = 1e-12
        allocated(small)
        @test allocated(large) < 20*allocated(small)
    end

    @testset "eigenvalues the rounding splits from infinity" begin
        # a perfectly coupled pair, one inductor of it in parallel with a
        # rational series inductor block, 0.5 pF and 1 pF and a port: the
        # rounding of the singular coupling splits two eigenvalues of the
        # companion pencil from an infinite one of higher index, near
        # +-2e18 rad/s with residuals at roundoff, which the dense spectrum
        # counts infinite; nearly perfectly coupled, the leakage mode at
        # 7.4e11 rad/s is a pole
        a = 2*50.0/1e-9
        block = RationalScattering(fill(-a, 1, 1), [1.0 -1.0], -a .* [1.0; -1.0;;],
            [1.0 0.0; 0.0 1.0]; zref = 50.0)
        pair(k) = Circuit(Any[(:c1, 1, 0, Capacitor(5e-13)), (:c2, 2, 0, Capacitor(1e-12)),
            (:l1, 0, 2, Inductor(1e-9)), (:l2, 1, 2, Inductor(2e-9)), (:k12, :l1, :l2, MutualInductor(k)),
            (:blk, 2, 1, block), (:p, 1, 0, Port(1))])
        for k in (1.0, -1.0)
            p = hbstability(pair(k))
            @test length(p.poles) == 3 && p.infinite == 11 && p.converged
            @test maximum(abs, p.poles) < p.frequencyscale
        end
        p = hbstability(pair(0.999))
        @test length(p.poles) == 5 && p.infinite == 9
        @test count(z -> abs(abs(z) - 7.37e11) < 1e10, p.poles) == 2
        # an ideal transformer of 1 nH and 4 nH between two 50 Ohm ports,
        # without capacitance: its one pole, the magnetizing inductance L1
        # against the ports in parallel referred to the primary, at
        # -(50 || 50/4)/L1 = -1e10 s^-1, for either sign of the coupling
        xf(k) = Circuit([(:p1, 1, 0, Port(1)), (:l1, 1, 0, Inductor(1e-9)),
            (:l2, 2, 0, Inductor(4e-9)), (:k, :l1, :l2, MutualInductor(k)), (:p2, 2, 0, Port(2))])
        for k in (1.0, -1.0)
            p = hbstability(xf(k))
            @test length(p.poles) == 1 && p.converged
            @test only(p.poles) ≈ -1e10 rtol = 1e-12
        end
        # two nodes of g = 2^-45 F to ground joined by 1 F and 1 Ohm, each
        # with -2 Ohm to ground: the common mode grows at 1/(2g), on a
        # capacitance which is that of the pair to 1e-14, and the
        # differential one decays at 3/4, the growth to the rounding of 1 + g,
        # a percent; 96 RC nodes beside them, whose own poles are at -1, do
        # not decide it
        g = 2.0^-45
        bridge(n) = Circuit(vcat(Any[(:cb, 1, 2, Capacitor(1.0)), (:c1, 1, 0, Capacitor(g)), (:c2, 2, 0, Capacitor(g)),
            (:rb, 1, 2, Resistor(1.0)), (:r1, 1, 0, Resistor(-2.0)), (:r2, 2, 0, Resistor(-2.0))],
            Any[(Symbol(:cs, i), i + 2, 0, Capacitor(1.0)) for i in 1:n], Any[(Symbol(:rs, i), i + 2, 0, Resistor(1.0)) for i in 1:n]))
        for n in (0, 96)
            p = hbstability(bridge(n); method = DenseSpectrum())
            @test length(p.poles) == n + 2 && p.converged
            @test maximum(real, p.poles) ≈ 1/(2g) rtol = 5e-2
            @test only(p.searches).undecided == 0
        end
        # the bridge at g = 2^-49 with four RC nodes chained to it by
        # capacitors of 2^-52: one block of six columns, whose common mode
        # is about 4 eps() of its largest, above the rounding of its entries
        # and below the decomposition's worst case: the growing pole near
        # 1/(2g) is kept and the result not converged
        chain(g, n) = Circuit(vcat(Any[(:cb, 1, 2, Capacitor(1.0)), (:c1, 1, 0, Capacitor(g)), (:c2, 2, 0, Capacitor(g)),
            (:rb, 1, 2, Resistor(1.0)), (:r1, 1, 0, Resistor(-2.0)), (:r2, 2, 0, Resistor(-2.0))],
            Any[(Symbol(:cs, i), i + 2, 0, Capacitor(1.0)) for i in 1:n], Any[(Symbol(:rs, i), i + 2, 0, Resistor(1.0)) for i in 1:n],
            Any[(Symbol(:cl, i), i + 1, i + 2, Capacitor(2.0^-52)) for i in 1:n]))
        p = hbstability(chain(2.0^-49, 4); method = DenseSpectrum())
        @test length(p.poles) == 6 && !p.converged && only(p.searches).undecided == 1
        k = argmax(real.(p.poles))
        @test abs(real(p.poles[k]) - 1/(2*2.0^-49)) < p.rateerrors[k]
        # the bridge alone at g = 2^-51 and 2^-50, whose common mode is one
        # or two eps() of the largest singular value, a few roundings of
        # 1 + g: undecided whatever the frequency scale rounds, and the
        # bridge without g, singular, converged
        for g in (2.0^-51, 2.0^-50), scale in (nothing, 1.0)
            p = hbstability(chain(g, 0); method = DenseSpectrum(), frequencyscale = scale)
            @test !p.converged && only(p.searches).undecided == 1
        end
        p = hbstability(Circuit(Any[(:cb, 1, 2, Capacitor(1.0)), (:rb, 1, 2, Resistor(1.0)),
            (:r1, 1, 0, Resistor(-2.0)), (:r2, 2, 0, Resistor(-2.0))]); method = DenseSpectrum())
        @test length(p.poles) == 1 && p.converged && only(p.searches).undecided == 0
        # two such bridges in one block through a resistive node, one at
        # g = 2^-50 and one singular: the undecided mode is not resolved from
        # the null one, and is taken null beside it
        twin = Circuit(Any[(:ca, 1, 2, Capacitor(1.0)), (:ga1, 1, 0, Capacitor(2.0^-50)), (:ga2, 2, 0, Capacitor(2.0^-50)),
            (:ra, 1, 2, Resistor(1.0)), (:ra1, 1, 0, Resistor(-2.0)), (:ra2, 2, 0, Resistor(-2.0)),
            (:cb, 4, 5, Capacitor(1.0)), (:rb, 4, 5, Resistor(1.0)), (:rb4, 4, 0, Resistor(-2.0)), (:rb5, 5, 0, Resistor(-2.0)),
            (:r13, 1, 3, Resistor(3.0)), (:r34, 3, 4, Resistor(3.0)), (:r3, 3, 0, Resistor(5.0))])
        p = hbstability(twin; method = DenseSpectrum(), frequencyscale = 1.0)
        @test length(p.poles) == 2 && !p.converged && only(p.searches) == (degree = 2, undecided = 1)
        # a node of 4 pF to a node nothing else holds, a capacitance to
        # ground a billion times smaller and 50 pH, with a second inductor
        # to an open node: the small capacitance alone resonates with the
        # inductor, at 1/sqrt(L*g), whatever the frequency scale
        g, L = 4e-12*2.0^-30, 5e-11
        tank = Circuit([(:c12, 1, 2, Capacitor(4e-12)), (:c1, 1, 0, Capacitor(g)),
            (:l1, 1, 0, Inductor(L)), (:l13, 1, 3, Inductor(1e-10))])
        p = hbstability(tank; method = DenseSpectrum())
        @test p.converged
        @test maximum(imag, p.poles) ≈ 1/sqrt(L*g) rtol = 1e-6
        # T2-1: at a frequency scale of 1 rad/s the leading coefficients'
        # equilibration loses the small capacitance beside the inductive
        # column, and the pole pair is dropped from a converged result
        p = hbstability(tank; method = DenseSpectrum(), frequencyscale = 1.0)
        @test !p.converged || isapprox(maximum(imag, p.poles), 1/sqrt(L*g); rtol = 1e-6)
        # T2-2: at the default scale as well. An inductor from 1 pF to a
        # node of 2^-60 pF resonates at 1/sqrt(L*g*C/(g + C)); with a
        # resistor from that node to an open one the pair is dropped from a
        # converged result
        g, C, L = 1e-12*2.0^-60, 1e-12, 1e-9
        series = Circuit([(:cg, 1, 0, Capacitor(g)), (:l, 2, 1, Inductor(L)),
            (:c, 2, 0, Capacitor(C)), (:r, 1, 3, Resistor(12.0))])
        p = hbstability(series; method = DenseSpectrum())
        @test !p.converged || isapprox(maximum(imag, p.poles), 1/sqrt(L*g*C/(g + C)); rtol = 1e-6)
        # T2-3: a block of leading coefficients with a null direction and
        # a singular value of ten roundings beside it, above the undecided
        # band and too small to pivot the null vector within its error:
        # the direction is kept, undecided, and nothing is thrown
        W, pivots, kept, nulled = JC.leadingnull([1.0 1.0 0.0; 0.0 8eps() 8eps(); 0.0 0.0 0.0], [1, 1, 1], eps(), 4)
        @test isempty(pivots) && kept == 1 && nulled == 0
        # T2-R1: two nodes joined by a capacitor, a resistor and an
        # inductor, with capacitances to ground many orders smaller: each
        # pole is within its `rateerrors` of a root of the determinant of
        # the nodal matrices, refined in extended precision
        for (c12, r12, c1, c2, r1, r1b, r2, l) in (
                (1.1259142770431065e-11, 46.15913663131608, 5.31218028937259e-26, 2.866322482648841e-22,
                    -0.6699478897995453, 5.858745943155533, 1.1855982518593593, 1.9183792998335303e-11),
                (3.7688202859757046e-13, 65.61714530461778, 1.3000497453760316e-27, 6.079227793093235e-23,
                    194.31008528253207, 521.2470093881308, 38.59025922236217, 1.4793675241749768e-8))
            p = hbstability(Circuit([(:c12, 1, 2, Capacitor(c12)), (:r12, 1, 2, Resistor(r12)), (:c1, 1, 0, Capacitor(c1)),
                (:r1, 1, 0, Resistor(r1)), (:c2, 2, 0, Capacitor(c2)), (:r2, 2, 0, Resistor(r2)),
                (:r1b, 1, 0, Resistor(r1b)), (:l, 2, 1, Inductor(l))]); method = DenseSpectrum())
            @test p.converged && length(p.poles) == 3
            exact = setprecision(BigFloat, 256) do
                g1, g2 = 1/big(r1) + 1/big(r1b), 1/big(r2)
                y(s) = s^2*big(c12) + s/big(r12) + 1/big(l)
                dy(s) = 2s*big(c12) + 1/big(r12)
                a(s, c, g) = s^2*big(c) + s*g + y(s)
                da(s, c, g) = 2s*big(c) + g + dy(s)
                map(p.poles) do z
                    s = Complex{BigFloat}(z)
                    for _ in 1:80
                        f = a(s, c1, g1)*a(s, c2, g2) - y(s)^2
                        s -= f/(da(s, c1, g1)*a(s, c2, g2) + a(s, c1, g1)*da(s, c2, g2) - 2y(s)*dy(s))
                    end
                    s
                end
            end
            @test all(k -> abs(p.poles[k] - exact[k]) <= p.rateerrors[k], eachindex(p.poles))
        end
        # the same pair of nodes with a third behind a resistor: the
        # capacitances to ground of the pair, fifteen digits below the one
        # between them, set a pole which is within its `rateerrors` of the
        # root of the nodal determinant as the others are
        c12, c1, c2, c3 = 2.0412405258660627e-11, 1.0224351009963518e-26, 1.5013724826470848e-26, 5.345296718969125e-23
        r1, r2, r13, r3, l = -197.08288378357167, 263.92553585451896, 43.0, 3732.97, 3.3279258938465815e-9
        p = hbstability(Circuit([(:c12, 2, 1, Capacitor(c12)), (:c2, 2, 0, Capacitor(c2)), (:r2, 2, 0, Resistor(r2)),
            (:c1, 1, 0, Capacitor(c1)), (:r1, 1, 0, Resistor(r1)), (:l, 2, 1, Inductor(l)), (:c3, 3, 0, Capacitor(c3)),
            (:r13, 3, 1, Resistor(r13)), (:r3, 3, 0, Resistor(r3))]); method = DenseSpectrum())
        @test p.converged && length(p.poles) == 4 && all(isfinite, p.rateerrors)
        exact = setprecision(BigFloat, 256) do
            y(s) = s^2*big(c12) + 1/big(l)
            f(s) = (s*big(c3) + 1/big(r13) + 1/big(r3))*((s^2*big(c1) + s*(1/big(r1) + 1/big(r13)) + y(s))*
                (s^2*big(c2) + s/big(r2) + y(s)) - y(s)^2) - s/big(r13)^2*(s^2*big(c2) + s/big(r2) + y(s))
            map(p.poles) do z
                s = Complex{BigFloat}(z)
                for _ in 1:80
                    h = s*big(2.0)^-100
                    s -= f(s)*h/(f(s + h) - f(s))
                end
                s
            end
        end
        @test all(k -> abs(p.poles[k] - exact[k]) <= p.rateerrors[k], eachindex(p.poles))
        # three nodes whose capacitances to ground reach the stored
        # polynomial only through sums which round them away: a pole they
        # set has no finite bound, and the result is not converged
        p = hbstability(Circuit([(:c12, 1, 2, Capacitor(2.8e-13)), (:l12, 2, 1, Inductor(8.4e-11)),
            (:c1, 1, 0, Capacitor(1.7e-27)), (:r1, 1, 0, Resistor(110.0)), (:c2, 2, 0, Capacitor(1.6e-28)),
            (:r2, 2, 0, Resistor(1.2)), (:c3, 3, 0, Capacitor(1.9e-29)), (:r3, 3, 0, Resistor(99.0)),
            (:l23, 3, 2, Inductor(4.1e-10))]); method = DenseSpectrum())
        @test !p.converged && !all(isfinite, p.rateerrors)
    end

    @testset "a fast pole beside a slow resonator" begin
        # a 1 Ohm (or -1 Ohm) resistor across 10 nF, a pole at -G/C = -+1e8
        # s^-1, beside a unit RLC resonator, apart or linked by 10 MOhm:
        # the default call finds the fast pole as the rescaled one does,
        # the growing one with the negative resistor among them
        for r in (-1.0, 1.0), coupling in (:alone, :separate, :linked)
            at = coupling == :alone ? 1 : 2
            parts = Any[(:r2, at, 0, Resistor(r)), (:c2, at, 0, Capacitor(1e-8))]
            coupling == :alone || append!(parts, [(:r1, 1, 0, Resistor(10.0)), (:l1, 1, 0, Inductor(1.0)), (:c1, 1, 0, Capacitor(1.0))])
            coupling == :linked && push!(parts, (:link, 1, 2, Resistor(1e7)))
            fastslow = Circuit(parts)
            found = hbstability(fastslow)
            rescaled = hbstability(fastslow; method = DenseSpectrum(), frequencyscale = 1e4)
            @test found.converged && length(found.poles) == length(rescaled.poles) == (coupling == :alone ? 1 : 3)
            @test all(z -> minimum(abs.(rescaled.poles .- z)) <= 1e-8*abs(z), found.poles)
            coupling == :linked || @test any(s -> isapprox(s, -1e8/r; rtol = 1e-10), found.poles)
            @test (maximum(real, found.poles) > 0) == (r < 0)
        end
        # two equal fast branches, -1 Ohm across 10 nF, beside two unit
        # resonators, apart or chained through 10 MOhm: every pole of the
        # state-space model in node voltages and inductor currents, the two
        # growing ones among them, and two infinite eigenvalues
        for link in (Inf, 1e7)
            parts = Any[]
            for i in 1:4
                append!(parts, i <= 2 ? [(Symbol(:r, i), i, 0, Resistor(10.0)), (Symbol(:l, i), i, 0, Inductor(1.0)),
                    (Symbol(:c, i), i, 0, Capacitor(1.0))] : [(Symbol(:r, i), i, 0, Resistor(-1.0)), (Symbol(:c, i), i, 0, Capacitor(1e-8))])
            end
            isfinite(link) && append!(parts, [(Symbol(:link, i), i, i + 1, Resistor(link)) for i in 1:3])
            Cm = Diagonal([1, 1, 1e-8, 1e-8])
            G = Diagonal([0.1, 0.1, -1.0, -1.0]) + (isfinite(link) ? SymTridiagonal([1.0, 2, 2, 1], -ones(3))/link : 0I)
            incidence = [I(2); zeros(2, 2)]
            expected = eigvals([-(Cm\G) -(Cm\incidence); transpose(incidence) zeros(2, 2)])
            p = hbstability(Circuit(parts))
            @test p.converged && p.infinite == 2 && count(z -> real(z) > 0, p.poles) == 2
            # (the slow poles of the model's eigensolve carry the rounding
            # of the fast rate, about 1e-7 of them)
            @test length(p.poles) == 6 && all(z -> minimum(abs.(expected .- z)) <= 1e-6*abs(z), p.poles) &&
                all(z -> minimum(abs.(p.poles .- z)) <= 1e-6*abs(z), expected)
        end
        # a reflection block, -150 Ohm (S = 2) or 150 Ohm (S = 0.5), across
        # 15 nH, nothing else to set a scale: one pole at -R/L, the growing
        # one too, to roundoff also at the frequency scale one, ten decades
        # below it; and the review's fast branch of 0.1 nF beside a unit
        # resonator at the frequency scale one: every pole whatever the
        # scale
        for S in (2.0, 0.5)
            R = 50*(1 + S)/(1 - S)
            noise = S > 1 ? (; noise = NoiseCovariance(zeros(1, 1); completed = true)) : (;)
            reflector = Circuit([(:b, 1, ScatteringParameters(fill(S, 1, 1); zref = 50.0, noise...)),
                (:l, 1, 0, Inductor(15e-9))])
            p = hbstability(reflector)
            @test p.converged && length(p.poles) == 1 && isapprox(only(p.poles), -R/15e-9; rtol = 1e-8)
            p = hbstability(reflector; method = DenseSpectrum(), frequencyscale = 1.0)
            @test p.converged && length(p.poles) == 1 && isapprox(only(p.poles), -R/15e-9; rtol = 1e-14)
        end
        for r in (-1.0, 1.0)
            fast = Circuit([(:r1, 1, 0, Resistor(10.0)), (:l1, 1, 0, Inductor(1.0)), (:c1, 1, 0, Capacitor(1.0)),
                (:r2, 2, 0, Resistor(r)), (:c2, 2, 0, Capacitor(1e-10))])
            p = hbstability(fast; method = DenseSpectrum(), frequencyscale = 1.0)
            @test p.converged && length(p.poles) == 3 && any(z -> isapprox(z, -1e10/r; rtol = 1e-8), p.poles)
        end
        # a unit resonator linked by 1 kOhm to an LC at 1e6 rad/s, at
        # frequency scales up to 1e10: the slow pair as at the default
        # scale, or not converged, never another pair
        linked = Circuit([(:r1, 1, 0, Resistor(10.0)), (:l1, 1, 0, Inductor(1.0)), (:c1, 1, 0, Capacitor(1.0)),
            (:l2, 2, 0, Inductor(1e-6)), (:c2, 2, 0, Capacitor(1e-6)), (:r2, 2, 0, Resistor(1.0)), (:rl, 1, 2, Resistor(1e3))])
        reference = hbstability(linked).poles
        for scale in (1e8, 1e9, 1e10)
            p = hbstability(linked; method = DenseSpectrum(), frequencyscale = scale)
            @test all(z -> minimum(abs.(reference .- z)) <= 1e-8*abs(z), p.poles)
            @test !p.converged || length(p.poles) == 4
        end
        # a lossy 1 nH, 1 pF resonator linked by 1 kOhm to a node of -+50 Ohm
        # across 1e-21 F or 1e-24 F, a lone first-order pole near -+2e19 or
        # -+2e22 s^-1: every pole of the state-space model by each method
        for C2 in (1e-21, 1e-24), R2 in (-50.0, 50.0)
            L1, C1, R1, R3 = 1e-9, 1e-12, 1e4, 1e3
            lonely = Circuit([(:l1, 1, 0, Inductor(L1)), (:c1, 1, 0, Capacitor(C1)), (:r1, 1, 0, Resistor(R1)),
                (:r3, 1, 2, Resistor(R3)), (:r2, 2, 0, Resistor(R2)), (:c2, 2, 0, Capacitor(C2))])
            Cm, Kn = Diagonal([C1, C2]), Diagonal([1/L1, 0.0])
            G = [1/R1+1/R3 -1/R3; -1/R3 1/R2+1/R3]
            expected = filter(z -> abs(z) > 1, eigvals([zeros(2, 2) I; -(Cm\Kn) -(Cm\G)]))
            for p in (hbstability(lonely), hbstability(lonely; method = DenseSpectrum()))
                @test p.converged && length(p.poles) == 3 && (maximum(real, p.poles) > 0) == (R2 < 0) &&
                    all(z -> minimum(abs.(p.poles .- z)) <= 1e-8*abs(z), expected)
            end
        end
    end

    @testset "multiple poles, defective or not, near and far from infinity" begin
        # the poles of the polynomial Q0 + z*Q1 + z^2*Q2 at unit scale, a
        # node per unknown, against their closed forms: the copies of a
        # defective pole of multiplicity m lie within about eps^(1/m) of it
        function explicit(Q0, Q1, Q2)
            n = size(Q0, 1)
            sys = JC.HBPoleSystem(sparse(ComplexF64.(Q0)), sparse(ComplexF64.(Q1)),
                sparse(ComplexF64.(Q2)), sparse(1.0I, n, n), spzeros(n, n), spzeros(0, n),
                [0.0], [(0,)], string.(1:n), Int[], 1.0, 0.0, JC.PoleResponseTerm[], Int[])
            return JC.densepoles(sys, DenseSpectrum(), DenseSpectrum())
        end
        near(poles, p, m) = all(z -> abs(z - p) <= 10*eps()^(1/m)*abs(p), poles)
        # Jordan blocks of Q0 + z*I at p, as many infinite eigenvalues
        for p in (-1.0, 1.0), m in (2, 3)
            r = explicit(-p*I(m) + 10*diagm(1 => ones(m - 1)), I(m), zeros(m, m))
            @test length(r.poles) == m && r.infinite == m && near(r.poles, p, m)
        end
        # (z - p)^2*I + N with N nilpotent: one chain of six at p
        for p in (-2.0, 3.0)
            r = explicit(p^2*I(3) + diagm(1 => ones(2)), -2p*I(3), I(3))
            @test length(r.poles) == 6 && r.infinite == 0 && near(r.poles, p, 6)
        end
        # a nondefective pair 2*sqrt(10*d) apart, and a semisimple double
        r = explicit([-1 10; 1e-14 -1], I(2), zeros(2, 2))
        @test r.infinite == 2 && closepoles(r.poles, 1 .+ [-1, 1]*sqrt(1e-13); tol = 1e-12)
        r = explicit(-I(2), I(2), zeros(2, 2))
        @test r.infinite == 2 && length(r.poles) == 2 && near(r.poles, 1.0, 1)
        # critically damped parallel RLC, damped and growing: a double pole
        # at -+1/sqrt(LC); and two, at 1 rad/s and at 1e8 rad/s
        for s in (1, -1)
            L, C = 1e-9, 1e-12
            p = hbstability(Circuit([(:r, 1, 0, Resistor(s*sqrt(L/C)/2)),
                (:c, 1, 0, Capacitor(C)), (:l, 1, 0, Inductor(L))]))
            @test length(p.poles) == 2 && p.infinite == 0 && near(p.poles, -s/sqrt(L*C), 2)
        end
        p = hbstability(Circuit([(:r1, 1, 0, Resistor(0.5)), (:c1, 1, 0, Capacitor(1.0)),
            (:l1, 1, 0, Inductor(1.0)), (:r2, 2, 0, Resistor(0.5)), (:c2, 2, 0, Capacitor(1e-8)),
            (:l2, 2, 0, Inductor(1e-8))]))
        @test length(p.poles) == 4 && p.infinite == 0
        @test near(p.poles[1:2], -1.0, 2) && near(p.poles[3:4], -1e8, 2)
        # two nodes of time constants 1 and 1e-8, the fast one growing or
        # decaying: simple poles at -1 and -+1e8 beside two infinite
        for r2 in (-1.0, 1.0)
            twin = Circuit([(:r1, 1, 0, Resistor(1.0)), (:c1, 1, 0, Capacitor(1.0)),
                (:r2, 2, 0, Resistor(r2)), (:c2, 2, 0, Capacitor(1e-8))])
            p = hbstability(twin)
            @test p.infinite == 2 && closepoles(p.poles, [-1.0, -1e8/r2]; tol = 1e-6)
        end
    end

    @testset "a shift's search holds the poles nearest it or is not converged" begin
        # a floating and an isolated capacitor put a triple pole at zero
        # beside poles at -4.2e9 and -8.3e10; the search near -4.2e9 is
        # converged where it holds the dense spectrum's nev nearest its
        # shift, as many copies of the zero as they hold, and not converged
        # where it passed over one
        c = Circuit([(:r, 4, 3, Resistor(5.0)), (:c1, 5, 4, Capacitor(6e-12)), (:c2, 5, 1, Capacitor(6.3e-12)),
            (:c3, 2, 0, Capacitor(9.3e-14)), (:c4, 4, 0, Capacitor(2.5e-13)), (:l, 4, 3, Inductor(1.2e-9)),
            (:p, 5, 0, Port(1; Z0 = 50.0))])
        dense = hbstability(c; method = DenseSpectrum()).poles
        shift = -4.2e9 + 2.6e6im
        for nev in 1:5
            r = hbstability(c; method = ShiftInvert(shift; nev))
            nearest = sort(dense; by = p -> abs(p - shift))[1:nev]
            copies(p, poles) = count(q -> abs(q - p) <= 1e-6*maximum(abs, dense), poles)
            held = all(p -> copies(p, r.poles) >= copies(p, nearest), nearest)
            @test r.converged == held == only(r.searches).complete
        end
        # the products a search records are those its factorization
        # solved, its check's for a nearer pole with them
        counted = CountingFactorization(Ref(0))
        sys = JC.hbpolesystem(JC.compile(c), Dict(), nothing, (0,), nothing)
        r = JC.polesolve(ShiftInvert(shift; nev = 2), sys, counted)
        @test only(r.searches).products == counted.solves[] > 0
    end

    @testset "pumped junction against an independent monodromy integration" begin
        c = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)),
            (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0))])
        omega = 0.8
        pump = hbnlsolve((omega,), (12,),
            [(mode = (1,), port = 1, current = 0.04*JC.phi0)], c;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        @test pump.solverinfo.converged
        # Integrate d/dt [dphi; dv] = [0 1; -cos(phi*) -G] [dphi; dv]
        # directly, using a hand-written RK4 and Fourier reconstruction.
        phase(t) = sum(2real(pump.nodeflux[k]*cis(only(mode)*omega*t))
            for (k, mode) in enumerate(pump.modes))
        function monodromy(nsteps)
            dt = 2pi/omega/nsteps
            U = Matrix{Float64}(I, 2, 2)
            rhs(t, X) = [0.0 1.0; -cos(phase(t)) -0.05]*X
            for k in 0:nsteps-1
                t = k*dt
                a = rhs(t, U)
                b = rhs(t+dt/2, U+dt/2*a)
                d = rhs(t+dt/2, U+dt/2*b)
                e = rhs(t+dt, U+dt*d)
                U += dt/6*(a+2b+2d+e)
            end
            return eigvals(U)
        end
        expected = monodromy(2048)
        @test closepoles(monodromy(4096), expected; tol = 1e-10)
        reference = nothing
        for H in (4, 6)
            p = hbstability(c; nonlinear = pump, Nmodulationharmonics = (H,), method = DenseSpectrum())
            @test p.converged
            # Select the physical representatives in the pump's central
            # strip, rather than folding all inaccurate boundary aliases.
            indices = findall(s -> -omega/2 < imag(s) <= omega/2, p.poles)
            @test length(indices) == 2
            multipliers = exp.(p.poles[indices]*2pi/omega)
            @test closepoles(multipliers, expected; tol = 2e-8)
            @test maximum(p.edgeweights[indices]) < 1e-4
            # each pole moved to the harmonic which carries most of it, the
            # harmonics the truncation shapes aside, is one of the two
            # physical modes: its aliases fall together
            moved = [s + im*n*omega for (s, n) in zip(p.poles, p.harmonics) if abs(n) <= H - 2]
            @test length(moved) == 2*(2H - 3)
            @test all(z -> min(abs(z - moved[1]), abs(z - conj(moved[1]))) < 1e-8, moved)
            if !isnothing(reference)
                @test closepoles(p.poles[indices], reference; tol = 1e-8)
            end
            reference = p.poles[indices]
            # the node's two exponents sum to -G/C, Liouville's formula for
            # its one capacitance and conductance, so a pair decays at -1/40
            @test all(s -> isapprox(real(s), -1/40; atol = 1e-8), p.poles[indices])
        end
        # a junction shunted by an inductor coupled at k = 1 - 1e-9 to a
        # second, pumped near its mode: the leakage mode near 1e5 pump
        # frequencies has a real part below double precision, which its
        # rate error covers, and the modes below 100 pump frequencies are
        # resolved, at any frequency scale
        Lj = 7.136244873300906e-10
        leaky = Circuit([(:c1, 1, 0, Capacitor(7.78841861686637e-13)), (:c2, 3, 1, Capacitor(1.7485502225898766e-14)),
            (:c3, 2, 0, Capacitor(6.265364233174648e-13)), (:l1, 1, 0, Inductor(5.384921988665129e-10)),
            (:l2, 2, 0, Inductor(3.3655762429157057e-11)), (:j1, 1, 0, JosephsonJunction(Lj)),
            (:k, :l1, :l2, MutualInductor(1 - 1e-9)), (:p1, 3, 0, Port(1; Z0 = 50.0))])
        wp = 5.221283084787954e10
        orbit = hbnlsolve((wp,), (12,), [(mode = (1,), port = 1, current = 0.01*JC.phi0/Lj)], leaky;
            keyedarrays = false, rtol = 1e-12)
        slow = nothing
        for scale in (1.0, 1e2)
            p0 = hbstability(leaky; nonlinear = orbit, Nmodulationharmonics = (6,), method = DenseSpectrum())
            p = scale == 1 ? p0 : hbstability(leaky; nonlinear = orbit, Nmodulationharmonics = (6,),
                method = DenseSpectrum(), frequencyscale = scale*p0.frequencyscale)
            fast = findall(s -> abs(s) > 1e4*wp, p.poles)
            @test p.converged && !isempty(fast) && all(k -> abs(real(p.poles[k])) < p.rateerrors[k], fast)
            below = findall(s -> abs(s) < 100*wp, p.poles)
            @test all(p.rateerrors[below] .< 1e-8*wp)
            isnothing(slow) || @test closepoles(p.poles[below]/wp, slow/wp; tol = 1e-8)
            slow = p.poles[below]
        end
        # The period map: each mode once, its multipliers against the
        # hand-written monodromy's, falling as the fourth power of the
        # step, and the least damped mode's profile against the dense
        # spectrum's.
        mapped(steps) = hbstability(c; nonlinear = pump, Nmodulationharmonics = (4,),
            method = Monodromy(; nev = :all, steps))
        coarse, fine = mapped(64), mapped(128)
        @test fine.converged && length(fine.poles) == 2
        multipliers(r) = exp.(r.poles*2pi/omega)
        @test closepoles(multipliers(fine), expected; tol = 5e-7)
        @test distance(multipliers(fine), expected) < distance(multipliers(coarse), expected)/12
        # each rate's error, sixteen fifteenths of its change at twice the
        # steps, every mode carried there, against the change of the finer
        # map's own rates, with the multiplier's own error bound over the
        # period, and falling with the step as they do
        # the refined map projected on the coarse modes and the finer map
        # solved alone are the same map formed from different columns,
        # each within the finer map's error bound
        @test all(abs.(coarse.rateerrors .- ((16/15) .* abs.(real.(fine.poles) .- real.(coarse.poles)) .+
            JC.ROUNDOFFUNITS .* coarse.residuals .* omega ./ 2pi)) .<= 2*(16/15) .* fine.residuals .* omega ./ 2pi)
        @test all(fine.rateerrors .< coarse.rateerrors ./ 12)
        dense = hbstability(c; nonlinear = pump, Nmodulationharmonics = (4,), method = DenseSpectrum())
        k = argmin(abs.(dense.poles .- fine.poles[1]))
        a, b = vec(fine.junctionflux[:, :, 1]), vec(dense.junctionflux[:, :, k])
        @test abs(dot(a, b))/(norm(a)*norm(b)) ≈ 1 atol = 1e-10
        @test length(hbstability(c; nonlinear = pump, Nmodulationharmonics = (4,), method = Monodromy(nev = 1)).poles) == 1
        # an inductive divider beside the junction, whose middle node no
        # capacitor, resistor or junction touches: the map on the divider's
        # constraint has the junction's two modes alone, whose rates sum to
        # -G/C as Liouville's formula has it for the one node, within the
        # step's error
        divider = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:j, 1, 0, JosephsonJunction(1.0)),
            (:c, 1, 0, Capacitor(1.0)), (:l1, 1, 2, Inductor(2.0)), (:l2, 2, 0, Inductor(3.0))])
        dividerpump = hbnlsolve((omega,), (12,), [(mode = (1,), port = 1, current = 0.04*JC.phi0)], divider;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        split = hbstability(divider; nonlinear = dividerpump, method = Monodromy(nev = :all))
        @test length(split.poles) == 2 && isapprox(sum(real, split.poles), -1/20; rtol = 1e-5)
        # a junction on a node no capacitor touches, behind an inductor: the
        # orbit meets the node's constraint only to the truncation of its
        # harmonics, and the map starts the transient on it projected; its
        # two modes, split at the pump frequency, have rates summing to
        # -G/C, and the dense spectrum holds them modulo the pump frequency
        behind = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:c, 1, 0, Capacitor(1.0)),
            (:l, 1, 2, Inductor(0.5)), (:j, 2, 0, JosephsonJunction(1.0))])
        behindpump = hbnlsolve((omega,), (8,), [(mode = (1,), port = 1, current = 0.02*JC.phi0)], behind;
            keyedarrays = false)
        projected = hbstability(behind; nonlinear = behindpump, method = Monodromy(nev = :all))
        behinddense = hbstability(behind; nonlinear = behindpump, method = DenseSpectrum())
        alias(z) = complex(real(z), mod(imag(z) + omega/2, omega) - omega/2)
        @test length(projected.poles) == 2 && isapprox(sum(real, projected.poles), -1/20; rtol = 1e-5)
        @test all(s -> minimum(abs.(alias.(behinddense.poles) .- alias(s))) < 1e-5, projected.poles)
        # Behind a weak port the junction is nearly lossless, its rate a
        # millionth of its frequency: over 512 steps the tangent's stages,
        # solved exactly at each step, give the dense spectrum's.
        weak = Circuit([(:p, 1, 0, Port(1; Z0 = 1e6)),
            (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0))])
        weakpump = hbnlsolve((omega,), (12,), [(mode = (1,), port = 1, current = 0.04*JC.phi0)], weak;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        rate = maximum(real, hbstability(weak; nonlinear = weakpump, method = DenseSpectrum()).poles)
        exact = hbstability(weak; nonlinear = weakpump, Nmodulationharmonics = (4,), method = Monodromy(steps = 512, nev = 1))
        @test abs(real(only(exact.poles)) - rate) < 1e-6*abs(rate)
        iterative = hbstability(c; nonlinear = pump, Nmodulationharmonics = (6,),
            method = ShiftInvert([0.01+0.2im, 0.01-0.2im]; nev = 2))
        @test iterative.converged
        @test length(iterative.searches) == 2
        @test distance(reference, iterative.poles) < 1e-8
        @test all(iterative.residuals .< 1e-9)

        # Small-signal scattering and the pole pencil have the same
        # homogeneous nullspace, up to a constant row scaling.
        sys = JC.hbpolesystem(compile(c), Dict(), pump, (4,), omega)
        dbg = hblinsolve([0.31], c; nonlinear = pump,
            Nmodulationharmonics = (4,), threewavemixing = true,
            fourwavemixing = true, debuglsys = true)
        A = copy(dbg.lsys.Asparse)
        JC.assemblesystemmatrix!(A, dbg.lsys, 0.31 .+ dbg.lsys.wpumpmodes)
        z = 0.31im/omega
        Q = sys.Q0+z*sys.Q1+z^2*sys.Q2
        scale = Matrix(Q)/Matrix(A)
        @test norm(scale-Diagonal(diag(scale))) < 1e-10

        # A converged HB solution can be unstable: the inverted junction
        # at zero drive has negative stiffness and an analytic growing pole.
        inverted = hbnlsolve((omega,), (0,),
            [(mode = (0,), port = 1, current = 0.0)], c;
            dc = true, x0 = ComplexF64[pi], method = Newton(), rtol = 1e-12)
        @test inverted.solverinfo.converged
        p = hbstability(c; nonlinear = inverted, Nmodulationharmonics = (0,), method = DenseSpectrum())
        @test closepoles(p.poles, ComplexF64[-0.025+sqrt(1+0.025^2), -0.025-sqrt(1+0.025^2)])
        @test maximum(real, p.poles) > 0

        # A driven junction near phase pi behind a strong port is a
        # periodic saddle, which a free transient leaves within the
        # period: the period map about the orbit itself grows as the
        # dense spectrum's leading pole does.
        saddle = Circuit([(:p, 1, 0, Port(1; Z0 = 1.0)), (:c, 1, 0, Capacitor(1.0)),
            (:j, 1, 0, JosephsonJunction(1.0))])
        start = zeros(ComplexF64, 9); start[1] = pi
        saddlepump = hbnlsolve((0.07,), (8,), [(mode = (1,), port = 1, current = 0.005*JC.phi0)], saddle;
            dc = true, even = true, x0 = start, method = Newton(), rtol = 1e-11, keyedarrays = false)
        @test saddlepump.solverinfo.converged
        growth = maximum(real, hbstability(saddle; nonlinear = saddlepump, Nmodulationharmonics = (3,),
            method = DenseSpectrum()).poles)
        @test growth > 0.6
        mapped = hbstability(saddle; nonlinear = saddlepump, Nmodulationharmonics = (3,),
            method = Monodromy(steps = 128, nev = :all))
        @test maximum(real, mapped.poles) ≈ growth rtol = 1e-4

        # a capacitance to ground of 2^-48 F which an element of 1 F beside
        # it joins to a floating node keeps its growing mode, which the sum
        # of the two would take for the rounding of the larger
        rlc(far) = Circuit([(:r, 1, 0, Resistor(-2.0^24)), (:cg, 1, 0, Capacitor(2.0^-48)),
            (:l, 2, far, Inductor(1.0)), (:c, 2, far, Capacitor(1.0)), (:rd, 2, far, Resistor(2.0))])
        for far in (0, 1)
            modes = hbstability(rlc(far); method = DenseSpectrum())
            @test modes.converged && length(modes.poles) == 3
            @test maximum(real, modes.poles) ≈ 2.0^24
        end

        # an operating point is the orbit of the circuit it was solved for:
        # the same circuit with another capacitance is refused
        heavier = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)),
            (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.2))])
        @test_throws ArgumentError hbstability(heavier; nonlinear = pump, method = DenseSpectrum())
        # and to the bias it was solved at: a junction biased through a
        # resistor, which makes its direct current block explicit, solved
        # at a fifth of its critical current is refused at four fifths and
        # beyond it, where no static solution exists, while the solves at
        # each subcritical bias are accepted, by both methods
        fed = Circuit([(:p, 2, 0, Port(1; Z0 = 20.0)), (:j, 2, 0, JosephsonJunction(1.0)),
            (:c, 2, 0, Capacitor(1.0)), (:feed, 1, 2, Resistor(5.0)), (:dc, 0, 1, CurrentSource(:I))])
        bias(b) = Dict(:I => b*JC.LjtoIc(1.0))
        biased(b) = hbnlsolve((4.0,), (1,), NamedTuple[], fed, bias(b); dc = true, method = Newton(),
            keyedarrays = false, rtol = 1e-12)
        low, high = biased(0.2), biased(0.8)
        for method in (DenseSpectrum(), Monodromy(steps = 64, nev = :all))
            @test hbstability(fed, bias(0.2); nonlinear = low, Nmodulationharmonics = (0,), method).converged
            @test hbstability(fed, bias(0.8); nonlinear = high, Nmodulationharmonics = (0,), method).converged
            for b in (0.8, 1.1)
                @test_throws ArgumentError hbstability(fed, bias(b); nonlinear = low, Nmodulationharmonics = (0,), method)
            end
        end
        # beside a part of the circuit which carries fifty million times
        # its current, the junction at another bias is refused as it is
        # alone
        weak, strong = JC.phi0/1e-9, JC.phi0/0.05
        beside = Circuit([(:p, 1, 0, Port(1; Z0 = 1e4)), (:c, 1, 0, Capacitor(1e-12)),
            (:j, 1, 0, JosephsonJunction(weak)), (:i, 0, 1, CurrentSource(:I)),
            (:j2, 2, 0, JosephsonJunction(strong)), (:r2, 2, 0, Resistor(30.0)),
            (:c2, 2, 0, Capacitor(1e-10)), (:i2, 0, 2, CurrentSource(0.02))])
        atbias(b) = hbnlsolve((2pi*5e9,), (1,), NamedTuple[], beside, Dict(:I => b*1e-9);
            dc = true, method = Newton(), keyedarrays = false)
        unbiased = atbias(0.0)
        polesat(b, root) = hbstability(beside, Dict(:I => b*1e-9); nonlinear = root,
            Nmodulationharmonics = (0,), method = DenseSpectrum())
        @test polesat(0.0, unbiased).converged
        @test_throws ArgumentError polesat(0.8, unbiased)
        # a capacitive island with a direct voltage across it keeps its
        # solution's balance
        island = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0)),
            (:c2, 1, 2, Capacitor(0.5)), (:p2, 2, 0, Port(2; Z0 = 5.0)), (:c3, 2, 0, Capacitor(0.3))])
        islandpump = hbnlsolve((0.9,), (8,), [(mode = (0,), port = 2, current = 0.3*JC.phi0),
            (mode = (1,), port = 1, current = 0.04*JC.phi0)], island; dc = true, even = true, keyedarrays = false)
        @test hbstability(island; nonlinear = islandpump, Nmodulationharmonics = (2,), method = DenseSpectrum()).converged
        # a single precision solve is held to the tolerance it met, which
        # its replay in double precision meets too
        for ac in (0.005, 0.017, 0.09)
            single = hbnlsolve((1.32,), (3,), [(mode = (1,), port = 1, current = ac*JC.phi0)], c;
                method = NewtonKrylov(precision = Float32), Nevaluationharmonics = (12,), rtol = 1e-12,
                keyedarrays = false)
            @test hbstability(c; method = DenseSpectrum(), nonlinear = single, Nmodulationharmonics = (1,)).converged
        end
        # without an operating point the poles are about zero phase, which
        # a direct current bias moves the junction from: refused by both
        # methods, and the poles about the biased root have the decay
        # -G/2C of the unbiased ones
        biasedjj = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:c, 1, 0, Capacitor(1.0)), (:j, 1, 0, JosephsonJunction(1.0)),
            (:dc, 0, 1, CurrentSource(0.7*JC.LjtoIc(1.0)))])
        for method in (DenseSpectrum(), Monodromy(steps = 64, nev = :all))
            @test_throws ArgumentError hbstability(biasedjj; method, Nmodulationharmonics = (0,), pumpfrequency = 1.0)
        end
        # a source whose direct current returns through a resistor and
        # reaches the junction only through a capacitor leaves it at zero
        # phase: the poles of the circuit with the source off
        coupledjj(I) = Circuit([(:i, 0, 2, CurrentSource(I)), (:r, 2, 0, Resistor(50.0)), (:cc, 2, 1, Capacitor(0.1)),
            (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0))])
        @test hbstability(coupledjj(0.5*JC.LjtoIc(1.0))).poles == hbstability(coupledjj(0.0)).poles
        # a source whose direct current flows in an inductor coupled to one
        # beside the junction biases it as well, through the coupling
        transformerjj = Circuit([(:l1, 1, 0, Inductor(1.0)), (:l2, 2, 0, Inductor(1.0)),
            (:k, :l1, :l2, MutualInductor(0.5)), (:i, 0, 1, CurrentSource(JC.LjtoIc(1.0))),
            (:j, 2, 0, JosephsonJunction(1.0)), (:c, 2, 0, Capacitor(1.0))])
        @test_throws ArgumentError hbstability(transformerjj; method = DenseSpectrum())
        # but a coupled inductor whose loops to the junction pass through
        # a resistor drives no static current through it
        resistivejj(I) = Circuit([(:lb, 3, 0, Inductor(1.0)), (:rb, 3, 0, Resistor(1.0)),
            (:i, 0, 3, CurrentSource(I)), (:l2, 2, 0, Inductor(1.0)), (:k, :lb, :l2, MutualInductor(0.5)),
            (:r, 1, 2, Resistor(1.0)), (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0))])
        @test hbstability(resistivejj(JC.LjtoIc(1.0)); method = DenseSpectrum()).poles ==
            hbstability(resistivejj(0.0); method = DenseSpectrum()).poles
        # with a perfect coupling of either sign, whose currents the fluxes
        # leave undetermined, the operating point is accepted: the poles
        # of the junction replaced by its inductance at its phase
        perfectjj(k, I, j) = Circuit([(:l1, 1, 0, Inductor(1.0)), (:l2, 2, 0, Inductor(1.0)),
            (:k, :l1, :l2, MutualInductor(k)), (:i, 0, 1, CurrentSource(I)), (:r, 1, 0, Resistor(1.0)),
            j, (:c, 2, 0, Capacitor(1.0))])
        for k in (1.0, -1.0)
            perfect = perfectjj(k, 0.3*JC.LjtoIc(1.0), (:j, 2, 0, JosephsonJunction(1.0)))
            root = hbnlsolve((1.0,), (1,), NamedTuple[], perfect; dc = true, method = Newton(), rtol = 1e-13, keyedarrays = false)
            # the junction's phase, the direct flux of node 2, modes fastest
            linear = perfectjj(k, 0.0, (:j, 2, 0, Inductor(1/cos(real(root.nodeflux[3])))))
            @test closepoles(hbstability(perfect; nonlinear = root, Nmodulationharmonics = (0,), method = DenseSpectrum()).poles,
                hbstability(linear; method = DenseSpectrum()).poles)
        end
        root = hbnlsolve((1.0,), (1,), NamedTuple[], biasedjj; dc = true, method = Newton(), rtol = 1e-13, keyedarrays = false)
        @test all(s -> isapprox(real(s), -0.025; atol = 1e-6), hbstability(biasedjj; nonlinear = root,
            Nmodulationharmonics = (0,), method = Monodromy(steps = 64, nev = :all)).poles)
        # a junction on a node without capacitance, at zero phase where a
        # dangling inductor joins it: the period map's poles of the static
        # point are the dense spectrum's
        dangling = Circuit([(:j1, 1, 0, JosephsonJunction(1.0)), (:c, 3, 1, Capacitor(1.0)), (:j2, 3, 1, JosephsonJunction(0.25)),
            (:i, 1, 3, CurrentSource(0.5*JC.LjtoIc(1.0))), (:l, 2, 1, Inductor(0.05))])
        root = hbnlsolve((1.0,), (1,), NamedTuple[], dangling; dc = true, method = Newton(), rtol = 1e-13, keyedarrays = false)
        dense = hbstability(dangling; nonlinear = root, Nmodulationharmonics = (0,), method = DenseSpectrum())
        mapped = hbstability(dangling; nonlinear = root, Nmodulationharmonics = (0,), method = Monodromy(steps = 64, nev = :all))
        @test mapped.converged && closepoles(mapped.poles, dense.poles; tol = 1e-4)
        # a coil whose current returns through a resistor, coupled to the
        # loop of a junction: the poles are those of the circuit without
        # the source, the junction replaced by its inductance at its phase
        fluxline(I, j) = Circuit([(:i, 0, 1, CurrentSource(I)), (:l1, 1, 2, Inductor(1.0)), (:r, 2, 0, Resistor(1.0)),
            (:l2, 3, 0, Inductor(1.0)), (:k, :l1, :l2, MutualInductor(0.5)), j,
            ((Symbol(:c, n), n, 0, Capacitor(1.0)) for n in 1:3)...])
        line = fluxline(0.3*JC.LjtoIc(1.0), (:j, 3, 0, JosephsonJunction(1.0)))
        root = hbnlsolve((1.0,), (1,), NamedTuple[], line; dc = true, method = Newton(), rtol = 1e-13, keyedarrays = false)
        linear = fluxline(0.0, (:j, 3, 0, Inductor(1/cos(real(root.nodeflux[5])))))
        @test closepoles(hbstability(line; nonlinear = root, Nmodulationharmonics = (0,), method = DenseSpectrum()).poles,
            hbstability(linear; method = DenseSpectrum()).poles)
        # a driven ideal short carries a current its node fluxes leave
        # undetermined, which the solution holds: its orbit is accepted
        for S in (0.0, -1.0)
            shorted = Circuit([(:p, 1, 0, Port(1; Z0 = 1.0)), (:s, 1, ScatteringParameters(fill(S, 1, 1); zref = 2.0)),
                (:r, 1, 2, Resistor(2.0)), (:c, 2, 0, Capacitor(1.0))])
            shortpump = hbnlsolve((4.0,), (1,), [(mode = (1,), port = 1, current = 0.1*JC.phi0)], shorted;
                method = Newton(), rtol = 1e-12, keyedarrays = false)
            for method in (DenseSpectrum(), Monodromy(steps = 64, nev = :all))
                @test hbstability(shorted; nonlinear = shortpump, method, Nmodulationharmonics = (0,)).converged
            end
        end
    end

    @testset "pumped orbits against an n-node monodromy integration" begin
        # The Floquet multipliers of C x'' + G x' + K(t) x = 0 over one period, K(t) the stiffness along the
        # orbit written out from the element values, by a hand-written RK4 on [x; x'/omega]: independent of
        # the harmonic balance modulation and of the transient's tangent.
        function floquetmultipliers(C, G, stiffness, omega, steps)
            n = size(C, 1)
            generator(t) = [zeros(n, n) omega*Matrix(I, n, n); -(C\stiffness(t))/omega -(C\G)]
            dt = 2pi/omega/steps
            U = Matrix{Float64}(I, 2n, 2n)
            for k in 0:steps-1
                t = k*dt
                A1, A2, A3 = generator(t), generator(t + dt/2), generator(t + dt)
                a = A1*U
                b = A2*(U + dt/2*a)
                d = A2*(U + dt/2*b)
                e = A3*(U + dt*d)
                U += dt/6*(a + 2b + 2d + e)
            end
            return eigvals(U)
        end
        # the node phases of an orbit at time t, its coefficients modes by nodes
        function nodephases(pump, omega, t)
            X = reshape(pump.nodeflux, length(pump.modes), :)
            return [sum(iszero(only(m)) ? real(X[k, j]) : 2real(X[k, j]*cis(only(m)*omega*t))
                for (k, m) in enumerate(pump.modes)) for j in axes(X, 2)]
        end
        # the poles of the pump's central strip as multipliers
        strip(p, omega) = exp.(filter(s -> -omega/2 < imag(s) <= omega/2, p.poles) .* (2pi/omega))
        multipliers(p, omega) = exp.(p.poles .* (2pi/omega))

        # a kinetic inductance, the current phi0/L0*(phi - c*phi^3), of stiffness (1 - 3c*phi^2)/L0
        omega, cubic = 0.8, 0.2
        kinetic = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)),
            (:n, 1, 0, NonlinearInductor(1.0, PolynomialCPR([1.0, 0.0, -cubic]))), (:c, 1, 0, Capacitor(1.0))])
        pump = hbnlsolve((omega,), (12,), [(mode = (1,), port = 1, current = 0.1*JC.phi0)], kinetic;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        @test pump.solverinfo.converged
        stiffness(t) = fill(1 - 3cubic*only(nodephases(pump, omega, t))^2, 1, 1)
        reference(steps) = floquetmultipliers(fill(1.0, 1, 1), fill(1/20, 1, 1), stiffness, omega, steps)
        expected = reference(2048)
        @test closepoles(reference(1024), expected; tol = 1e-9)
        @test minimum(t -> only(stiffness(t)), range(0, 2pi/omega; length = 65)) < 0.75 # the cubic term acts
        dense = hbstability(kinetic; nonlinear = pump, Nmodulationharmonics = (6,), method = DenseSpectrum())
        @test dense.converged && closepoles(strip(dense, omega), expected; tol = 1e-9)
        mapped = hbstability(kinetic; nonlinear = pump, Nmodulationharmonics = (4,), method = Monodromy(nev = :all, steps = 128))
        @test mapped.converged && closepoles(multipliers(mapped, omega), expected; tol = 5e-7)
        # the map's estimate of its rates' error is the error
        errors = [minimum(abs.(real(s) .- log.(abs.(expected)) .* omega ./ 2pi)) for s in mapped.poles]
        @test all(0.5 .< errors ./ mapped.rateerrors .< 2)

        # two junctions joined by a capacitor, their shunt inductors coupled: the stiffness of the pair from
        # the inverse of its inductance matrix, the sign of the coupling with the branches' orientation
        k, La, Lb, Lj2 = -0.5, 3.0, 2.0, 1.3
        omega = 0.9
        coupled = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:j1, 1, 0, JosephsonJunction(1.0)), (:c1, 1, 0, Capacitor(1.0)),
            (:la, 1, 0, Inductor(La)), (:j2, 2, 0, JosephsonJunction(Lj2)), (:c2, 2, 0, Capacitor(0.8)),
            (:lb, 2, 0, Inductor(Lb)), (:r2, 2, 0, Resistor(15.0)), (:k, :la, :lb, MutualInductor(k)),
            (:cc, 1, 2, Capacitor(0.3))])
        pump2 = hbnlsolve((omega,), (12,), [(mode = (1,), port = 1, current = 0.1*JC.phi0)], coupled;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        @test pump2.solverinfo.converged
        C2, G2 = [1.3 -0.3; -0.3 1.1], [1/20 0.0; 0.0 1/15]
        Klinear = inv([La k*sqrt(La*Lb); k*sqrt(La*Lb) Lb])
        stiffness2(t) = (phi = nodephases(pump2, omega, t); Klinear + Diagonal([cos(phi[1]), cos(phi[2])/Lj2]))
        expected2 = floquetmultipliers(C2, G2, stiffness2, omega, 2048)
        dense2 = hbstability(coupled; nonlinear = pump2, Nmodulationharmonics = (6,), method = DenseSpectrum())
        @test dense2.converged && closepoles(strip(dense2, omega), expected2; tol = 1e-9)
        mapped2 = hbstability(coupled; nonlinear = pump2, Nmodulationharmonics = (4,), method = Monodromy(nev = :all, steps = 128))
        @test mapped2.converged && closepoles(multipliers(mapped2, omega), expected2; tol = 2e-6)

        # a junction in a loop biased with flux by a direct current in a coupled coil, pumped at its node:
        # the orbit's direct part sets the stiffness cos(phi) the pump modulates in every harmonic
        omega, L1, L2, kb = 1.3, 0.5, 0.5, 0.6
        loop = Circuit([(:p1, 1, 0, Port(1; Z0 = 20.0)), (:j, 1, 0, JosephsonJunction(1.0)), (:c1, 1, 0, Capacitor(1.0)),
            (:l1, 1, 0, Inductor(L1)), (:l2, 2, 0, Inductor(L2)), (:k, :l1, :l2, MutualInductor(kb)),
            (:c2, 2, 0, Capacitor(0.2)), (:p2, 2, 0, Port(2; Z0 = 5.0))])
        pump3 = hbnlsolve((omega,), (12,), [(mode = (0,), port = 2, current = 2.0*JC.phi0),
            (mode = (1,), port = 1, current = 0.15*JC.phi0)], loop; dc = true, odd = true, even = true,
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        @test pump3.solverinfo.converged && abs(real(pump3.nodeflux[1])) > 0.3
        Kloop = inv([L1 kb*sqrt(L1*L2); kb*sqrt(L1*L2) L2])
        stiffness3(t) = Kloop + Diagonal([cos(nodephases(pump3, omega, t)[1]), 0.0])
        expected3 = floquetmultipliers([1.0 0.0; 0.0 0.2], [1/20 0.0; 0.0 1/5], stiffness3, omega, 2048)
        dense3 = hbstability(loop; nonlinear = pump3, Nmodulationharmonics = (6,), method = DenseSpectrum())
        @test dense3.converged && closepoles(strip(dense3, omega), expected3; tol = 1e-9)
        mapped3 = hbstability(loop; nonlinear = pump3, Nmodulationharmonics = (4,), method = Monodromy(nev = :all, steps = 128))
        @test mapped3.converged && closepoles(multipliers(mapped3, omega), expected3; tol = 1e-5)

        # a junction at half its critical current behind a coupling capacitor, pumped at twice its resonance
        # past its threshold: harmonic balance converges on the orbit, which the integration finds growing
        # at the subharmonic, and the default period map and the dense spectrum give its rate. The flux of
        # the port's node, which no inductive branch holds, is a gauge of the integration, a unit multiplier.
        Lj, Cc, Cj = 1e-9, 100e-15, 1e-12
        paramp = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(Cc)), (:jj, 2, 0, JosephsonJunction(Lj)),
            (:cj, 2, 0, Capacitor(Cj)), (:p2, 2, 0, Port(2; Z0 = 1e6))])
        bias = (mode = (0,), port = 2, current = LjtoIc(Lj)/2)
        static = hbnlsolve((2pi*5e9,), (8,), [bias], paramp; dc = true, odd = true, even = true)
        w0 = maximum(imag, hbstability(paramp; nonlinear = static, Nmodulationharmonics = (0,)).poles)
        pump4 = hbnlsolve((2w0,), (16,), [bias, (mode = (1,), port = 1, current = 80e-9)], paramp;
            dc = true, odd = true, even = true, keyedarrays = false, rtol = 1e-12)
        @test pump4.solverinfo.converged
        stiffness4(t) = Diagonal([0.0, cos(nodephases(pump4, 2w0, t)[2])/Lj])
        expected4 = floquetmultipliers([Cc -Cc; -Cc Cc+Cj], [1/50 0.0; 0.0 1e-6], stiffness4, 2w0, 4096)
        deleteat!(expected4, argmin(abs.(expected4 .- 1)))
        growth = maximum(log.(abs.(expected4)))*2w0/2pi
        @test growth > 1e-3*w0
        @test real(expected4[argmax(abs.(expected4))]) < 0 # the growing mode is the subharmonic
        mapped4 = hbstability(paramp; nonlinear = pump4)
        @test mapped4.converged
        @test maximum(real, mapped4.poles) ≈ growth rtol = 1e-4
        k4 = argmax(real.(mapped4.poles))
        @test real(mapped4.poles[k4]) > mapped4.rateerrors[k4]
        dense4 = hbstability(paramp; nonlinear = pump4, Nmodulationharmonics = (6,), method = DenseSpectrum())
        @test dense4.converged
        # the poles the truncation shapes, at the outermost harmonics, aside
        @test maximum(real, dense4.poles[dense4.edgeweights .< 1e-4]) ≈ growth rtol = 1e-6

        # T2-P1: `edgeweights` reads the harmonics +-H alone. Under a four-wave pump the perturbation's
        # harmonics split by parity, and the poles of the parity without +-H, truncated at +-(H - 1), carry
        # an edge weight of rounding while they miss the integration's multipliers as far as the others do.
        weakc = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:j, 1, 0, JosephsonJunction(1.0)), (:c, 1, 0, Capacitor(1.0))])
        weakpump = hbnlsolve((0.8,), (12,), [(mode = (1,), port = 1, current = 0.04*JC.phi0)], weakc;
            method = Newton(), rtol = 1e-12, keyedarrays = false)
        weakexpected = floquetmultipliers(fill(1.0, 1, 1), fill(1/20, 1, 1),
            t -> fill(cos(only(nodephases(weakpump, 0.8, t))), 1, 1), 0.8, 2048)
        weakdense = hbstability(weakc; nonlinear = weakpump, Nmodulationharmonics = (6,), method = DenseSpectrum())
        shaped = [minimum(abs.(weakexpected .- exp(s*2pi/0.8))) > 1e-6 for s in weakdense.poles]
        @test count(shaped) == 8 && count(weakdense.edgeweights[shaped] .> 0.1) == 8
        @test all(weakdense.edgeweights[shaped] .> 1e-6)
    end

    @testset "the period map's eigensolve against LAPACK's" begin
        # mapeigen!, the Schur form and the chosen multipliers' vectors
        # alone, against geevx, which forms every vector and condition, on
        # maps turned into every coordinate by a reflection: a complex pair
        # at the top whose partner nev = 1 leaves out, an isolated
        # multiplier beside a defective block, and a defective block alone,
        # whose multipliers none resolves. That one is exact in its Schur
        # form: roundoff spreads the multipliers of a turned defective block
        # to the order of their own bounds, and the platform's rounding
        # decides whether they resolve. The multipliers are geevx's, and so
        # are the chosen ones' vectors, and their conditions, cosines
        # between computed vectors, to the rounding both computations
        # carry, 4n eps whatever the condition; with nev = :all each
        # multiplier is tested against its own bound and the count left
        # unresolved is geevx's, with nev = 1 the largest alone are.
        function geevx(M)
            _, wr, wi, VL, VR, _, _, _, abnrm, rconde, _ = LAPACK.geevx!('S', 'V', 'V', 'E', copy(M))
            return complex.(wr, wi), VL, VR, abnrm, rconde
        end
        reflection(m) = (w = collect(1.0:m); I - 2*w*w'/(w'*w))
        turned(D) = reflection(size(D, 1))*D*reflection(size(D, 1))
        jordan(m) = (J = diagm(vcat(1.01, fill(0.2, m - 1))); foreach(k -> J[k, k + 1] = 1.0, 2:m - 1); J)
        pair = zeros(4, 4)
        pair[1:2, 1:2] .= 0.9 .* [cos(0.7) -sin(0.7); sin(0.7) cos(0.7)]
        pair[3, 3], pair[4, 4] = 0.5, 0.1
        # the map, the multipliers nev = 1 chooses, and tests, and those
        # nev = :all leaves unresolved
        for (M, chosen, tested, unresolved) in ((turned(pair), 1, 1, 0), (jordan(24), 1, 1, 23),
                (turned(jordan(8)), 1, 1, nothing), (diagm(0 => fill(0.5, 6), 1 => ones(5)), 0, 6, 6))
            λ, VL, VR, abnrm, rconde = geevx(M)
            one = JC.mapeigen!(copy(M), 1, JC.CPU(), nothing, JC.MULTIPLIERTOL)
            every = JC.mapeigen!(copy(M), typemax(Int), JC.CPU(), nothing, JC.MULTIPLIERTOL)
            @test isapprox(one.values, λ; rtol = 1e-13) && isapprox(every.values, λ; rtol = 1e-13)
            @test length(one.selected) == chosen && one.tested == tested
            # GEEVX gives the reciprocal condition of each multiplier. Apply
            # the same relative tolerance as the map; the turned Jordan
            # block has no platform-independent count near this threshold.
            expected = count(k -> abs(λ[k]) <= eps()*abnrm ||
                !(eps()*abnrm/rconde[k]/abs(λ[k]) < JC.MULTIPLIERTOL), eachindex(λ))
            @test every.unresolved == expected
            if !isnothing(unresolved)
                @test expected == unresolved
            end
            @test one.unresolved == count(k -> abs(λ[k]) <= eps()*abnrm, eachindex(λ)) + tested - chosen
            wi, columns = imag.(λ), collect(eachindex(λ))
            for (j, k) in enumerate(one.selected)
                parallel(a, b) = abs(dot(a, b)) ≈ norm(a)*norm(b)
                @test parallel(JC.eigenvector(one.right, k, one.column, wi), JC.eigenvector(VR, k, columns, wi))
                @test parallel(JC.eigenvector(one.left, k, one.column, wi), JC.eigenvector(VL, k, columns, wi))
                @test one.conditions[j] ≈ rconde[k] atol = 4*length(λ)*eps()
            end
        end
        # A small, well-conditioned multiplier lies between the unit
        # relative-error threshold and the stricter default tolerance.
        small = diagm([1.0, 4e-15])
        @test JC.mapeigen!(copy(small), 2, JC.CPU(), nothing, JC.MULTIPLIERTOL).unresolved == 1
        @test JC.mapeigen!(copy(small), 2, JC.CPU(), nothing, 0.1).unresolved == 0
        # A rotation by a quarter turn doubling per period, turned by an
        # integer similarity of determinant one far from orthogonal: its
        # multipliers, +-2i exactly, are at zero as the eigensolve finds
        # them, and no circle below the unit one holds them in every map
        # within its error, which a normal map's two zeros beside 0.5 are.
        q = 100000
        turnedrotation = Float64[2*(q*(q - 1) + (q + 1)*q) -2*(q^2 + (q + 1)^2); 2*((q - 1)^2 + q^2) -2*(q*(q - 1) + (q + 1)*q)]
        rotated = JC.mapeigen!(copy(turnedrotation), typemax(Int), JC.CPU(), zeros(2, 2), JC.MULTIPLIERTOL)
        @test isempty(rotated.selected) && rotated.unresolved == 2 && !(rotated.reach < 1)
        normal = JC.mapeigen!(diagm([0.5, 1e-18, 0.0]), typemax(Int), JC.CPU(), zeros(3, 3), JC.MULTIPLIERTOL)
        @test normal.unresolved == 2 && normal.reach < 0.5
        # where a backend gives no vectors the map is refused, naming the
        # host's eigensolve
        for M in (turned(pair), jordan(24))
            @test_throws ArgumentError JC.mapeigen!(copy(M), 1, RefusingBackend(), nothing, JC.MULTIPLIERTOL)
        end
    end

    @testset "the period map of a line whose port node has no capacitance" begin
        # The rate of the port node maps to zero; the map holds a subnormal
        # on its diagonal, which balanced as it stands would scale the
        # coordinate toward the end of the floating point range and swamp
        # every vector with its roundoff. The map is real, so its modes come
        # in conjugate pairs, and the least damped modes of a pumped line
        # are carried by the unshifted harmonic, sidebands of 0.004.
        cs = Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:p2, 33, 0, Port(2; Z0 = 50.0))]
        for k in 1:32
            push!(cs, (Symbol(:jj, k), k, k + 1, JosephsonJunction(IctoLj(3.4e-6))),
                (Symbol(:cg, k), k + 1, 0, Capacitor(45e-15)))
        end
        line = Circuit(cs)
        pump = hbnlsolve((2pi*7.12e9,), (8,), [(mode = (1,), port = 1, current = 1.0e-6)], line; keyedarrays = false)
        r = hbstability(line; nonlinear = pump, Nmodulationharmonics = (4,), method = Monodromy(nev = 4, steps = 64))
        @test closepoles(r.poles, conj.(r.poles); tol = 1e-9*maximum(abs, r.poles))
        @test all(axes(r.nodevoltage, 3)) do j
            argmax(vec(sum(abs2, r.nodevoltage[:, :, j]; dims = 2))) == findfirst(==((0,)), r.modes)
        end
    end

    @testset "the period map of a perfect coupling to a node without capacitance" begin
        # k = ±1 to a node without capacitance (L2 > L1), bare, resistive,
        # or tied to a capacitive island: the map's multipliers of a linear
        # circuit against the dense spectrum's, falling as the fourth power
        # of the step
        L1, Lj, wp = 4.694203355303137e-10, 2.0222263184110785e-10, 3.591146367490387e10
        T = 2pi/wp
        base(k) = Any[(:c1, 1, 2, Capacitor(1.1349260534148863e-14)), (:c2, 2, 0, Capacitor(1.5815976600686366e-12)),
            (:l1, 2, 0, Inductor(L1)), (:l2, 3, 0, Inductor(2.0016L1)), (:lj, 2, 0, Inductor(Lj)),
            (:k, :l1, :l2, MutualInductor(k)), (:p1, 1, 0, Port(1; Z0 = 50.0))]
        for els in (base(1.0), vcat(base(-1.0), [(:r3, 3, 0, Resistor(30.0))]),
                vcat(base(1.0), [(:c34, 3, 4, Capacitor(0.4e-12)), (:l4, 4, 0, Inductor(1.7Lj))]))
            c = Circuit(els)
            mu = exp.(hbstability(c; method = DenseSpectrum()).poles .* T)
            e = map((64, 128)) do steps
                r = hbstability(c; pumpfrequency = wp, Nmodulationharmonics = (0,), method = Monodromy(nev = 2, steps = steps))
                @test r.converged
                maximum(m -> minimum(abs.(mu .- m)), exp.(r.poles .* T))
            end
            @test e[1] < 1e-4 && e[1]/e[2] > 12
        end
    end

    @testset "the period map's certificate past a cluster of zero multipliers" begin
        # an inductor coupled at k = 0.9 to a node without capacitance: the
        # map's zero multipliers sit within its error of the origin, and
        # the certificate is taken on a circle clear of them
        Lj, L1, L2 = 1.0051956184790073e-10, 1.4391373185640262e-10, 1.2618e-10
        c = Circuit([(:c1, 1, 2, Capacitor(3.692901944102816e-14)), (:c2, 2, 0, Capacitor(7.673115905364626e-13)),
            (:l1, 2, 0, Inductor(L1)), (:l2, 3, 0, Inductor(L2)), (:j1, 2, 0, JosephsonJunction(Lj)),
            (:k, :l1, :l2, MutualInductor(0.9)), (:p1, 1, 0, Port(1; Z0 = 50.0))])
        wp = 8.015701214481749e10
        pump = hbnlsolve((wp,), (16,), [(mode = (1,), port = 1, current = 2e-7)], c; keyedarrays = false, rtol = 1e-12)
        r = hbstability(c; nonlinear = pump, Nmodulationharmonics = (4,), method = Monodromy(nev = :all, steps = 64))
        @test r.converged && only(r.searches).unresolvedreach < 1e-9
    end

    @testset "the period map beside a mode above the step's resolution" begin
        # the leakage mode of a coupling at k = 1 - 1e-9, near 1e5 pump
        # frequencies, comes back at an alias that moves with the step: the
        # finer map does not continue it, and the result is not converged
        Lj = 7.136244873300906e-10
        leaky = Circuit([(:c1, 1, 0, Capacitor(7.78841861686637e-13)), (:c2, 3, 1, Capacitor(1.7485502225898766e-14)),
            (:c3, 2, 0, Capacitor(6.265364233174648e-13)), (:l1, 1, 0, Inductor(5.384921988665129e-10)),
            (:l2, 2, 0, Inductor(3.3655762429157057e-11)), (:j1, 1, 0, JosephsonJunction(Lj)),
            (:k, :l1, :l2, MutualInductor(1 - 1e-9)), (:p1, 3, 0, Port(1; Z0 = 50.0))])
        wp = 5.221283084787954e10
        orbit = hbnlsolve((wp,), (12,), [(mode = (1,), port = 1, current = 0.01*JC.phi0/Lj)], leaky;
            keyedarrays = false, rtol = 1e-12)
        r = hbstability(leaky; nonlinear = orbit, Nmodulationharmonics = (6,), method = Monodromy(nev = :all, steps = 64))
        aliased = isinf.(r.frequencyerrors)
        @test !r.converged && only(r.searches).uncontinued == count(aliased) > 0
        @test all(isinf, r.rateerrors[aliased]) && all(isfinite, r.frequencyerrors[.!aliased])
    end

    @testset "the period map's multipliers whatever the units of its coordinates" begin
        # A coordinate which nothing else reaches or reads isolates its
        # multiplier, which a diagonal similarity leaves as it is: the map
        # resolves it beside a pair however large the pair's coordinates
        # make the map's norm. In a circuit, a parallel LC on a port of 500
        # ohms and an RC on another of 50, in units of w: the map's poles
        # are the analytic ones over w at w = 1 and at 8 GHz.
        B = [0.6 -0.2 0.0; 0.2 0.6 0.0; 0.0 0.0 1e-6]
        for s in (1.0, 1e11)
            M = Diagonal([1.0, s, 1.0])*B/Diagonal([1.0, s, 1.0])
            eig = JC.mapeigen!(copy(M), typemax(Int), JC.CPU(), nothing, JC.MULTIPLIERTOL)
            @test closepoles(eig.values[eig.selected], eigvals(B); tol = 1e-12)
        end
        expected = [-0.05 + sqrt(1 - 0.05^2)*im, -0.05 - sqrt(1 - 0.05^2)*im, -2.0]
        for w in (1.0, 2pi*8e9)
            c = Circuit([(:p1, 1, 0, Port(1; Z0 = 500.0)), (:c1, 1, 0, Capacitor(1/(50w))),
                (:l1, 1, 0, Inductor(50/w)), (:p2, 2, 0, Port(2; Z0 = 50.0)), (:c2, 2, 0, Capacitor(1/(100w)))])
            m = hbstability(c; pumpfrequency = 0.8w, Nmodulationharmonics = (2,),
                method = Monodromy(steps = 128, nev = :all))
            @test closepoles(m.poles/w, expected; tol = 2e-6)
        end
    end

    @testset "the period map's multipliers beside the error it was formed with" begin
        # a junction between two matched ports decays far beyond a
        # period's precision: the map is its own roundoff, and holds no
        # multiplier to return
        between = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:j1, 1, 2, JosephsonJunction(3.663e-10)),
            (:p2, 2, 0, Port(2; Z0 = 50.0))])
        wb = 30316369107.141502
        pumpb = hbnlsolve((wb,), (8,), [(mode = (1,), port = 1, current = 3.568e-8)], between)
        r = hbstability(between; nonlinear = pumpb, Nmodulationharmonics = (1,), method = Monodromy(steps = 24))
        @test isempty(r.poles) && r.converged
        # a port and a capacitor to an open node: the node's charge is
        # kept, a multiplier of one, and the decay through the port, of
        # exp(-61) a period, is roundoff beside it
        floating = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c3, 1, 4, Capacitor(1.226e-12)),
            (:c4, 1, 0, Capacitor(5.211e-14))])
        wo = 39345306393.55857
        pumpo = hbnlsolve((wo,), (2,), [(mode = (1,), port = 1, current = 4.748e-9)], floating)
        r = hbstability(floating; nonlinear = pumpo, Nmodulationharmonics = (1,), method = Monodromy(steps = 48))
        @test length(r.poles) == 1 && abs(only(r.poles))*2pi/wo < 1e-10
        # a junction behind a line to a matched pad: the line's waves die
        # within four periods, so its history holds zeros of the map
        # alone, which roundoff moves to 3e-5; the junction's pair is the
        # same at twice the steps, and the others are not returned
        pad = ScatteringParameters([0.0 0.5805; 0.5805 0.0])
        behind = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:pad1, 1, 2, pad),
            (:line2, 2, 3, TransmissionLine(50.0, 0.03923; vp = 2e8)), (:cc, 3, 4, Capacitor(2.389e-13)),
            (:nl, 4, 0, JosephsonJunction(4.086e-10)), (:cj, 4, 0, Capacitor(1.895e-13)), (:rj, 4, 0, Resistor(648.1))])
        wl = 55599906783.232155
        pumpl = hbnlsolve((wl,), (10,), [(mode = (1,), port = 1, current = 9.657e-8)], behind)
        coarse, fine = (hbstability(behind; nonlinear = pumpl, Nmodulationharmonics = (3,),
            method = Monodromy(; steps, nev = :all)) for steps in (48, 96))
        @test length(coarse.poles) == 2 && length(fine.poles) == 2
        @test real.(coarse.poles) ≈ real.(fine.poles) rtol=1e-4
        @test coarse.infinite > 100 && maximum(coarse.residuals) < 1e-9
        @test_throws ArgumentError Monodromy(multipliertol = 0)
    end

    @testset "the period map beside a mode growing past its precision" begin
        # A biased junction, its pair at -0.03 +- 0.84i, joined by 100 ohm
        # to a negative resistor and a capacitor C, a mode growing at about
        # 1/C, on an orbit at rest, whose spectrum without harmonics is the
        # period map's exactly: at C = 1 the map resolves all three
        # modes, and at C = 0.1, rate times period 62, the growing mode's
        # roundoff hides the pair. The map is converged where it holds
        # every multiplier, or as many as nev asks, each above the hidden.
        function growing(C)
            c = Circuit([(:p, 1, 0, Port(1; Z0 = 20.0)), (:c, 1, 0, Capacitor(1.0)),
                (:j, 1, 0, JosephsonJunction(1.0)), (:dc, 0, 1, CurrentSource(0.7*JC.LjtoIc(1.0))),
                (:rn, 2, 0, Resistor(-1.0)), (:cn, 2, 0, Capacitor(C)), (:rl, 1, 2, Resistor(100.0))])
            root = hbnlsolve((1.0,), (1,), NamedTuple[], c; dc = true, method = Newton(), rtol = 1e-13)
            return c, root
        end
        for C in (1.0, 0.1)
            c, root = growing(C)
            dense = hbstability(c; nonlinear = root, Nmodulationharmonics = (0,), method = DenseSpectrum())
            all = hbstability(c; nonlinear = root, Nmodulationharmonics = (0,), method = Monodromy(nev = :all))
            @test all.converged == closepoles(all.poles, dense.poles; tol = 1e-3) == (C == 1.0)
            one = hbstability(c; nonlinear = root, Nmodulationharmonics = (0,), method = Monodromy(nev = 1))
            @test one.converged
            @test only(one.poles) ≈ dense.poles[argmax(real.(dense.poles))] rtol = 1e-2
        end
        # at C = 1e-3 the map of 512 steps holds the step's multiplier,
        # 1e219, and that of 1024 steps overflows, so the rate's error is
        # unknown; at C = 5e-3, rate times period 1244, the map itself
        # overflows and is refused
        c, root = growing(1e-3)
        r = hbstability(c; nonlinear = root, Nmodulationharmonics = (0,), method = Monodromy(steps = 512))
        @test !r.converged && all(isinf, r.rateerrors)
        c, root = growing(5e-3)
        @test_throws ArgumentError hbstability(c; nonlinear = root, Nmodulationharmonics = (0,),
            method = Monodromy(steps = 512))
        # the mode growing at 990 s^-1, far past what 64 steps resolve, is
        # still a growing pole: the rule keeps the sign of every rate
        c, root = growing(1e-3)
        r = hbstability(c; nonlinear = root, Nmodulationharmonics = (0,), method = Monodromy(nev = :all))
        @test any(p -> real(p) > 0, r.poles)
    end

    @testset "period maps with a planted growing multiplier" begin
        # A block triangular map holds the eigenvalues of its diagonal blocks exactly as stored, whatever couples
        # them: an upper triangle with its diagonal inside the unit circle, half of it at zero, and one planted
        # block, a real multiplier `rho` or the pair of `[0 -rho; rho 0]`, the coupling above the diagonal of size
        # `strength` taking the map as far from normal as wanted, and a symmetric permutation hiding the form.
        # Whatever the eigensolve makes of it, the result holds a multiplier outside the unit circle, or one
        # whose bound reaches the planted one, or is not converged.
        function planted(rng, n, rho, pair, strength)
            M = triu(randn(rng, n, n), 1) .* strength
            for i in 1:n
                M[i, i] = rand(rng) < 0.5 ? 0.0 : 0.95*(2rand(rng) - 1)
            end
            k = rand(rng, 1:n-1)
            if pair
                M[k, k] = M[k+1, k+1] = 0.0
                M[k, k+1], M[k+1, k] = -rho, rho
            else
                M[k, k] = rho
            end
            p = randperm(rng, n)
            return M[p, p]
        end
        # the verdict as `monodromypoles` forms it from the eigensolve's account
        function reported(M, rho, nev)
            e = JC.mapeigen!(copy(M), nev, JC.CPU(), zeros(size(M)), JC.MULTIPLIERTOL)
            least = minimum(k -> abs(e.values[k]), e.selected; init = Inf)
            converged = e.reach < 1 || (length(e.selected) == nev && e.reach < least)
            return !converged || any(j -> abs(e.values[e.selected[j]]) > 1 ||
            abs(e.values[e.selected[j]])*(1 + e.bounds[j]) >= rho, eachindex(e.selected))
        end
        rng = MersenneTwister(72841)
        for trial in 1:50
            n = rand(rng, (4, 6, 8, 12, 16, 24, 32, 48, 64))
            rho = rand(rng, (10.0, 2.0, 1.1, 1.01, 1 + 1e-3, 1 + 1e-5, 1 + 1e-8))
            M = planted(rng, n, rho, rand(rng, Bool), 10.0^rand(rng, 0:6))
            @test reported(M, rho, typemax(Int))
            @test reported(M, rho, 10)
        end
    end

    @testset "certifiedradius against a dense singular value decomposition" begin
        # the circle it returns is one on which the smallest singular value of `z*I - H` exceeds the error, here
        # from a dense decomposition at every half degree; the maps have exact zero multipliers in a block far
        # from normal, turned by a random orthogonal matrix
        rng = MersenneTwister(72841)
        circles = 0
        for trial in 1:12
            n = rand(rng, 4:24)
            T = triu(randn(rng, n, n), 1) .* 10.0^rand(rng, -1:2)
            for i in rand(rng, 1:n÷2)+1:n
                T[i, i] = rand(rng, (-1, 1))*(0.2 + 3rand(rng))
            end
            Q = Matrix(qr(randn(rng, n, n)).Q)
            H = Matrix(hessenberg(Q*T*Q').H)
            magnitudes = abs.(eigvals(H))
            norm1 = opnorm(H, 1)
            null = filter(<=(eps()*norm1), magnitudes)
            small = isempty(null) ? minimum(magnitudes) : maximum(null)
            for error in (eps()*norm1, 1e-9*norm1, 1e-3*norm1)
                r = JC.certifiedradius(H, magnitudes, small, error, 10.0)
                isfinite(r) || continue
                circles += 1
                @test minimum(svdvals(r*cis(theta)*I - H)[end] for theta in range(0, pi; length = 361)) > error
            end
        end
        @test circles >= 6
    end

    @testset "ShiftInvert against DenseSpectrum at a repeated pole" begin
        # decoupled tanks, `m` of one frequency and `extra` of others: every pole of the dense spectrum nearer the
        # shift than the farthest a converged search returns is returned, as many times as it is a pole
        function tanks(m, extra)
            parts = Any[]
            for i in 1:m+extra
                w = i <= m ? 1.0 : 1 + 0.07*(i - m)
                push!(parts, (Symbol(:r, i), i, 0, Resistor(8.0)), (Symbol(:c, i), i, 0, Capacitor(1.0)),
                    (Symbol(:l, i), i, 0, Inductor(1/w^2)))
            end
            return Circuit(parts)
        end
        function held(c, shift, nev)
            dense = hbstability(c; method = DenseSpectrum()).poles
            search = hbstability(c; method = ShiftInvert(shift; nev))
            nearest = sort(dense; by = p -> abs(p - shift))[1:nev]
            copies(p, poles) = count(q -> abs(q - p) <= 1e-6*abs(p), poles)
            return !search.converged || all(p -> copies(p, search.poles) >= copies(p, nearest), nearest)
        end
        @test held(tanks(1, 16), -0.05 + 0.95im, 5)
        # T2-SI1: four of the five copies and a farther pole, converged and complete
        @test held(tanks(5, 12), -0.05 + 0.95im, 5)
    end

    @testset "the completeness check against invariant subspaces made by hand" begin
        # four nodes whose poles a shift far from them all crowds: asked
        # about the vector of the largest eigenvalue of the shifted and
        # inverted operator, the nearest pole, the check finds the search
        # complete, and about that of the second not
        c = Circuit([(:c1, 1, 0, Capacitor(2.312098062932819e-11)), (:r2, 1, 0, Resistor(45.72111338472256)),
            (:c3, 2, 0, Capacitor(7.549438036431699e-14)), (:l4, 2, 0, Inductor(3.072049078724832e-10)),
            (:c5, 3, 0, Capacitor(7.569951481488513e-14)), (:r6, 3, 0, Resistor(2.3570134088674335)),
            (:l7, 3, 0, Inductor(1.1897050486689917e-10)), (:c8, 4, 0, Capacitor(1.72662510994772e-11)),
            (:r9, 4, 0, Resistor(34.33125766484418)), (:r10, 2, 1, Resistor(215.60548603314956)),
            (:r11, 3, 1, Resistor(279.5238642189665)), (:l12, 4, 3, Inductor(4.473315094373268e-10)),
            (:k13, :l7, :l4, MutualInductor(0.47921583438665827))])
        shift = 9.278386042521178e12 + 6.347685413692544e12im
        sys = JC.hbpolesystem(JC.compile(c), Dict(), nothing, (0,), nothing)
        n = size(sys.Q0, 1)
        z = shift/sys.scale
        op = JC.PoleShiftInvert(JC.kluordered(sys.Q0 + z*sys.Q1 + z^2*sys.Q2), sys.Q1, sys.Q2, z,
            zeros(ComplexF64, n), zeros(ComplexF64, n))
        A = zeros(ComplexF64, 2n, 2n)
        for i in 1:2n
            unit = zeros(ComplexF64, 2n)
            unit[i] = 1
            mul!(view(A, :, i), op, unit)
        end
        F = eigen(A)
        order = sortperm(abs.(F.values); rev = true)
        function complete(k)
            Q = Matrix(qr(F.vectors[:, [k]]).Q)[:, 1:1]
            return first(JC.searchcomplete(op, (Q = Q, R = Q'*A*Q), F.values[[k]], sys, z,
                ShiftInvert(shift; nev = 1), 1, 2n, 101*2n))
        end
        @test abs(F.values[order[1]]) > 1.001*abs(F.values[order[2]])
        @test complete(order[1])
        @test !complete(order[2])
    end

    @testset "poleassignment against every assignment" begin
        # the least total cost over every assignment of rows to distinct columns, costs with ties among them
        function least(cost, row = 1, used = falses(size(cost, 2)))
            row > size(cost, 1) && return 0.0
            best = Inf
            for j in axes(cost, 2)
                used[j] && continue
                used[j] = true
                best = min(best, cost[row, j] + least(cost, row + 1, used))
                used[j] = false
            end
            return best
        end
        rng = MersenneTwister(72841)
        for trial in 1:200
            n = rand(rng, 1:5)
            m = n + rand(rng, 0:2)
            cost = isodd(trial) ? randn(rng, n, m) : Float64.(rand(rng, -2:2, n, m))
            assignment = JC.poleassignment(cost)
            @test allunique(assignment)
            @test sum(cost[i, assignment[i]] for i in 1:n) ≈ least(cost) atol = 1e-12
        end
    end

    @testset "the poles near many shifts" begin
        # A junction chain searched near many shifts over a band: each
        # search keeps the vectors of the poles it finds, and the whole
        # allocates in proportion to the shifts. Growth beyond linear is
        # small beside the linear part at these counts, so a fourfold step
        # tells them apart: linear growth allocates four times as much,
        # quadratic sixteen.
        chain = Circuit(vcat(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:p2, 64, 0, Port(2; Z0 = 50.0))],
            Any[(Symbol(:j, i), i, i + 1, JosephsonJunction(1e-10)) for i in 1:63],
            Any[(Symbol(:c, i), i, 0, Capacitor(45e-15)) for i in 1:64]))
        shifts(S) = [1e6 + im*2pi*(5.0e9 + 2.0e9*(k - 0.5)/S) for k in 1:S]
        bytes(S) = @allocated hbstability(chain; method = ShiftInvert(shifts(S); nev = 12))
        bytes(8)
        @test bytes(128) < 6*bytes(32)
    end

    @testset "unsupported models and search input" begin
        c = Circuit([(:r, 1, 0, Resistor(2.0)), (:c, 1, 0, Capacitor(0.5))])
        @test_throws ArgumentError ShiftInvert(ComplexF64[])
        @test_throws ArgumentError ShiftInvert([NaN])
        @test_throws ArgumentError ShiftInvert(1.0; nev = 0)
        @test_throws ArgumentError ShiftInvert(1.0; nev = 3, krylovdim = 2)
        @test_throws ArgumentError ShiftInvert(1.0; nev = 3, krylovdim = 3)
        @test_throws ArgumentError DenseSpectrum(tol = 0)
        @test_throws ArgumentError Monodromy(steps = 0)
        @test_throws ArgumentError Monodromy(nev = 0)
        @test_throws ArgumentError Monodromy(nev = :some)
        # a profile of 17 harmonics in a period of 8 samples
        @test_throws ArgumentError hbstability(c; pumpfrequency = 1.0, Nmodulationharmonics = (8,), method = Monodromy(steps = 8))
        @test_throws ArgumentError hbstability(c; method = :other)
        @test_throws ArgumentError hbstability(c; factorization = JosephsonCircuits.QRFactorization())
        @test_throws ArgumentError DenseSpectrum(maxunknowns = 0)
        # a search for more poles than the circuit has: its one pole, and the
        # companion's infinite eigenvalues it comes upon set aside
        rc = hbstability(c; method = ShiftInvert(0.1im))
        @test rc.converged && rc.poles ≈ [-1.0] && rc.infinite > 0
        # two nodes of time constants 1 and 1e-8, the fast one growing or
        # decaying: the search comes upon all four of the companion's
        # eigenvalues, and the remote pole it does not resolve is rejected,
        # not counted among the dense spectrum's two infinite ones
        for r2 in (-1.0, 1.0)
            twin = Circuit([(:r1, 1, 0, Resistor(1.0)), (:c1, 1, 0, Capacitor(1.0)),
                (:r2, 2, 0, Resistor(r2)), (:c2, 2, 0, Capacitor(1e-8))])
            dense = hbstability(twin; method = DenseSpectrum())
            searched = hbstability(twin; method = ShiftInvert(0.1im))
            @test searched.infinite <= dense.infinite
            @test all(s -> minimum(abs.(dense.poles .- s)) <= 1e-8*abs(s), searched.poles)
            @test searched.converged == (length(searched.poles) == length(dense.poles))
        end
        # an unpumped ladder of 1001 nodes exceeds the dense spectrum the
        # default takes without a pump
        ladder = Circuit(vcat([(Symbol(:c, k), k, 0, Capacitor(1.0)) for k in 1:1001],
            [(Symbol(:l, k), k, k + 1, Inductor(1.0)) for k in 1:1000], [(:r, 1, 0, Resistor(1.0))]))
        @test_throws ArgumentError hbstability(ladder)
        # 1201 harmonics of one node exceed the default's thousand unknowns
        @test_throws ArgumentError hbstability(c; pumpfrequency = 1.0, Nmodulationharmonics = (600,), method = DenseSpectrum())
        @test_throws ArgumentError hbstability(c; frequencyscale = Inf)
        @test_throws ArgumentError hbstability(c; Nmodulationharmonics = (2, 2))
        for cap in (Capacitor(1-0.01im), Capacitor(FrequencyDependent(w -> 1.0)))
            bad = Circuit([(:c, 1, 0, cap), (:r, 1, 0, Resistor(2.0))])
            @test_throws ArgumentError hbstability(bad)
        end
        bad = Circuit([(:p, 1, 0, Port(1)),
            (:s, 1, ScatteringParameters(zeros(1, 1); zref = 50.0))])
        @test isempty(hbstability(bad).poles)
    end
end
