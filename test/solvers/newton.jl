using JosephsonCircuits
using LinearAlgebra
using SparseArrays
using SpecialFunctions
using Test
isdefined(Main, :testchaincircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

# The Newton solver: what it refuses and how it reports a factorization
# that fails under it.

# a scale which holds the first equation to 1e-8 and the second to 1e-30,
# the second within a rounding of 1e-6
struct ExcusedScale
    ratio::Base.RefValue{Float64}
end
function JosephsonCircuits.rowverdict(s::ExcusedScale, F, x)
    r1, r2 = abs(F[1])/1e-8, abs(F[2])/1e-30
    s.ratio[] = max(r1, r2)
    return s.ratio[], r1 <= 1 && (r2 <= 1 || abs(F[2]) <= 1e-6), false
end
JosephsonCircuits.lastratio(s::ExcusedScale) = s.ratio[]
JosephsonCircuits.roundedrows!(F, ::ExcusedScale) =
    (abs(F[2]) <= 1e-6 && (F[2] = 0); F)

@testset verbose=true "nlsolve" begin

    @testset verbose=true "nlsolve errors" begin

        function fj!(F, J, x)
            if !(F == nothing)
                F[1] = (x[1]+3)*(x[2]^3-7)+18
                F[2] = sin(x[2]*exp(x[1])-1)
            end
            if !(J == nothing)
                J[1, 1] = x[2]^3-7
                J[1, 2] = 3*x[2]^2*(x[1]+3)
                u = exp(x[1])*cos(x[2]*exp(x[1])-1)
                J[2, 1] = x[2]*u
                J[2, 2] = u
            end
            return nothing
        end

        begin
            x = [ 0.1, 1.2]
            F = [0.0, 0.0, 0.0]
            J = JosephsonCircuits.sparse([1, 1, 2, 2],[1, 2, 1, 2],[1.3, 0.5, 0.1, 1.2])
            @test_throws(
                DimensionMismatch("First axis of the Jacobian `J` must have the same length as the residual `F`."),
                JosephsonCircuits.nlsolve!(fj!, F, J, x)
            )
        end

        begin
            x = [ 0.1, 1.2, 1.0]
            F = [0.0, 0.0]
            J = JosephsonCircuits.sparse([1, 1, 2, 2],[1, 2, 1, 2],[1.3, 0.5, 0.1, 1.2])
            @test_throws(
                DimensionMismatch("Second axis of Jacobian `J` must have the same length as the input `x`."),
                JosephsonCircuits.nlsolve!(fj!, F, J, x)
            )
        end

        begin
            x = [ 0.1, 1.2]
            F = [0.0, 0.0]
            J = JosephsonCircuits.sparse([1, 1, 2, 2],[1, 2, 1, 2],[1.3, 0.5, 0.1, 1.2],2,3)
            @test_throws(
                DimensionMismatch("The Jacobian `J` matrix must be square."),
                JosephsonCircuits.nlsolve!(fj!, F, J, x)
            )
        end

        # a relative tolerance which is not finite and nonnegative
        for rtol in (NaN, -1.0)
            @test_throws ArgumentError JosephsonCircuits.nlsolve!(fj!,
                [0.0, 0.0], JosephsonCircuits.sparse([1, 1, 2, 2],
                [1, 2, 1, 2], [1.3, 0.5, 0.1, 1.2]), [0.1, 1.2]; rtol)
        end

        # a residual whose norm is not finite, from an entry or from finite
        # entries whose norm overflows, scales no relative tolerance: the
        # solve ends at the start, not converged, without a step. Erased
        # as the solver itself calls it, so nothing is compiled for it
        for bad in (Inf, NaN, 1.5e308)
            info = JosephsonCircuits.nlsolve!(
                JosephsonCircuits.ErasedFunction((F, J, x) -> (isnothing(F) ||
                    fill!(F, bad); nothing)),
                zeros(2), sparse([1.0 0.0; 0.0 1.0]), zeros(2); rtol = 1e-6)
            @test !info.converged
            @test info.reason === :nonfinite
            @test info.iterations == 0
        end
    end

    @testset verbose=true "nlsolve klu error" begin

        function fj!(F, J, x)
            if !(F == nothing)
                F[1] = (x[1]+3)*(x[2]^3-7)+18
                F[2] = sin(x[2]*exp(x[1])-1)
            end
            if !(J == nothing)
                J[1, 1] = 0
                J[1, 2] = 0
                J[2, 1] = 0
                J[2, 2] = 0
            end
            return nothing
        end

        x = [ 0.1, 1.2]
        F = [0.0, 0.0]
        J = JosephsonCircuits.sparse([1, 1, 2, 2],[1, 2, 1, 2],[1.3, 0.5, 0.1, 1.2],2,2)
        # A singular matrix reports a numerical factorization failure.
        @test_throws(
            SingularException,
            JosephsonCircuits.nlsolve!(fj!, F, J, x)
        )

    end
end

# A factorization whose solves leave an error code beside correct results,
# as a cuDSS factorization's leave its device-side error information: the
# `CODEAT[]`th solve counted in `CODESOLVES` leaves the code 7, which a read
# (`checksolves`, and a refactorization before it refactorizes) reports
# once. Its factors solve in double precision, as UMFPACK's do.
struct LeavesCode <: JosephsonCircuits.AbstractFactorization end
mutable struct LeftCode{TF}
    F::TF
    code::Int
end
const CODESOLVES = Ref(0)
const CODEAT = Ref(0)
JosephsonCircuits.factorize(::LeavesCode, A) = LeftCode(lu(A), 0)
JosephsonCircuits.refactorize!(::LeavesCode, F::LeftCode, A) =
    (JosephsonCircuits.checksolves(F); lu!(F.F, A); F)
function JosephsonCircuits.myldiv!(x, F::LeftCode, b)
    ldiv!(x, F.F, b)
    (CODESOLVES[] += 1) == CODEAT[] && (F.code = 7)
    return x
end
JosephsonCircuits.checksolves(F::LeftCode) =
    iszero(F.code) || (F.code = 0; error("the solves left the code 7"))
JosephsonCircuits.solveprecision(F::LeftCode,
    ::JosephsonCircuits.ModeCouplingPreconditioner) = real(eltype(F.F))

@testset "the error the last solve leaves is the nonlinear solve's" begin
    # the code the last solve of a direct Newton and of a Newton-Krylov
    # solve leaves, with no factorization after it, is the solve's error;
    # the reuse then solves again, as a fresh solve does
    circuit, defs = testchaincircuit()
    w = (2*pi*4.75e9,)
    freq, idx = JosephsonCircuits.pumpmodeset(w, (8,), (16,))
    psc = JosephsonCircuits.compile(circuit)
    nm = JosephsonCircuits.numericmatrices(psc, defs; Nmodes = length(freq.modes))
    solve(method, reuse; x0 = ComplexF64[]) = hbnlsolve(w,
        [(mode = (1,), port = 1, current = 1e-6)], freq, idx, psc, nm; method,
        reuse, x0, keyedarrays = false)
    for method in (Newton(factorization = LeavesCode()),
            NewtonKrylov(preconditioner = JosephsonCircuits.FullJacobian(
                factorization = LeavesCode())))
        CODESOLVES[], CODEAT[] = 0, 0
        fresh = solve(method, JosephsonCircuits.HBReuse())
        @test fresh.solverinfo.converged
        nsolves = CODESOLVES[]
        reuse = JosephsonCircuits.HBReuse()
        CODESOLVES[], CODEAT[] = 0, nsolves
        @test_throws "the solves left the code 7" solve(method, reuse)
        CODEAT[] = 0
        again = solve(method, reuse)
        @test again.solverinfo.converged
        @test again.nodeflux ≈ fresh.nodeflux rtol = 1e-10
    end
end

@testset "the factors an escalation gives up are read before it changes the preconditioner" begin
    # a code the solves with the factors leave is reported before a growth
    # of the coupling set or a promotion of its precision changes anything,
    # so the preconditioner keeps the structure its factors are of and
    # refactorizes it; the escalation then succeeds, to the exact Jacobian
    JC = JosephsonCircuits
    circuit = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0)),
        ("C1", "1", "2", Capacitor(100e-15)),
        ("Lj1", "2", "0", JosephsonJunction(1000e-12)),
        ("C2", "2", "0", Capacitor(1000e-15))])
    d = hbnlsolve((2*pi*5e9,), (8,), [(mode = (1,), port = 1,
        current = 1e-6)], circuit, Dict{Symbol,Float64}(); debugJacobian = true)
    x = 0.3*randn(length(d.xr))
    r = randn(length(d.xr))
    z = similar(r)
    d.fjreal(nothing, d.Jr, x)
    for (spec, precision) in ((JC.BlockDiagonal(LeavesCode()), nothing),
            (JC.FullJacobian(LeavesCode()), Float32))
        pc = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased,
            d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq,
            d.modelayout; spec, precision, Amatrixmodes = d.Amatrixmodes)
        JC.updatepreconditioner!(pc, x)
        CODESOLVES[], CODEAT[] = 0, 1
        JC.applypreconditioner!(z, pc, r)
        held = (pc.plan, pc.coupling, pc.factorization, pc.P, pc.nzval,
            pc.cache.factorization)
        @test_throws "the solves left the code 7" JC.escalatepreconditioner!(pc)
        @test all(map(===, held, (pc.plan, pc.coupling, pc.factorization,
            pc.P, pc.nzval, pc.cache.factorization)))
        @test pc.escalations == 0
        JC.updatepreconditioner!(pc, x)
        @test pc.cache.factorization === held[end]
        @test JC.escalatepreconditioner!(pc)
        JC.updatepreconditioner!(pc, x)
        JC.applypreconditioner!(z, pc, r)
        @test d.Jr*z ≈ r rtol = 1e-8
    end

    @testset "a residual at a valley's floor below the tolerance is no root" begin
        # F = [x1^2 + 1e-9, x2^3 - 3] has no root, and Newton comes down to
        # 1.35e-9, below a tolerance of 4e-9, halving x1 each step: the
        # simplified correction from the factorization in hand is half the
        # step, and the solve goes on and ends not converged; with a root,
        # -2 in place of 1e-9, it converges at the fifth step, as the
        # residual test alone would
        for (e, root) in ((1e-9, false), (-2.0, true))
            function valley!(F, J, x)
                isnothing(F) || (F .= [x[1]^2 + e, x[2]^3 - 3])
                isnothing(J) || (J[1, 1] = 2x[1]; J[2, 2] = 3x[2]^2)
                return nothing
            end
            x = [1.0, 1.0]
            J = sparse([1, 2], [1, 2], [1.0, 1.0])
            info = JosephsonCircuits.nlsolve!(valley!, zeros(2), J, x;
                atol = 4e-9)
            @test info.converged == root
            root && @test info.iterations == 5
            root || @test minimum(info.normresidual) < 4e-9
        end
    end

    @testset "a residual which falls below the tolerance without contracting ends" begin
        # F = [exp(-x1), x2 - 1] has no root: Newton steps x1 by one, the
        # residual falls by 1/e a step, below the tolerance from the 19th,
        # and the contraction is one; refused there, the solve ends on its
        # progress rule within as many further steps as halving takes the
        # step below the rounding of the iterate (`tracecontracted!`), once
        # more after the recovery, rather than on its budget
        function decay!(F, J, x)
            isnothing(F) || (F .= [exp(-x[1]), x[2] - 1])
            isnothing(J) || (J[1, 1] = -exp(-x[1]); J[2, 2] = 1.0)
            return nothing
        end
        info = JosephsonCircuits.nlsolve!(decay!, zeros(2),
            sparse([1, 2], [1, 2], [1.0, 1.0]), [0.0, 0.0]; atol = 1e-8,
            iterations = 200)
        @test !info.converged
        @test info.reason === :progress
        @test info.iterations < 200
    end

    @testset "a junction biased past its critical current has no root" begin
        # past its critical current a junction biased by a current source
        # has no operating point: Newton approaches the fold at pi/2
        # linearly, the residual a quarter a step, and comes below the
        # tolerance, where the correction is half the step, so the point
        # is refused, by the Krylov and the direct loop; just below the
        # critical current a root exists, and the steps toward it halve
        # until they come within the reach of its curvature: the
        # seventeenth is the first whose correction is a quarter of it
        Lj = 1000e-12
        Ic = LjtoIc(Lj)
        biased(Ib) = Circuit([:p1 => Port(1; Z0 = 50.0), :l => Inductor(1e-9),
            :jj => JosephsonJunction(Lj), :c2 => Capacitor(1000e-15),
            :ib => CurrentSource(Ib)],
            [((:p1, 1), (:l, 1)), ((:l, 2), (:jj, 1), (:c2, 1), (:ib, 2)),
             ((:jj, 2), (:c2, 2), (:p1, 2), (:ib, 1), Ground)])
        for d in (1e-10, -1e-10), m in (NewtonKrylov(), Newton())
            r = hbnlsolve((2*pi*4e9,), (2,), [(mode = (1,), port = 1,
                current = 1e-12)], biased((1 + d)*Ic); dc = true, odd = true,
                even = true, keyedarrays = false, method = m,
                warnnotconverged = false)
            @test r.solverinfo.converged == (d < 0)
            d < 0 && @test r.solverinfo.stages[end].iterations == 17
        end
    end

    @testset "an equation at its rounding excuses no other" begin
        # two equations without a root, valleys whose floors are below
        # the tolerance of the first and within the rounding of the
        # second: where the first meets its tolerance and the second is
        # at its rounding, the correction of the first is half the step
        # (Newton halves the iterate of a square), so the point is no
        # root, whichever equation the rounding met
        info = JosephsonCircuits.nlsolve!(
            JosephsonCircuits.ErasedFunction(function (F, J, x)
                isnothing(F) || (F[1] = x[1]^2 + 1e-10; F[2] = x[2]^2 + 1e-12)
                isnothing(J) || (J[1, 1] = 2x[1]; J[2, 2] = 2x[2])
                return nothing
            end), zeros(2), sparse([1.0 0.0; 0.0 1.0]), [1.0, 1.0];
            scale = ExcusedScale(Ref(Inf)))
        @test !info.converged
    end

    @testset "no root, whatever the start" begin
        # the same junction a part in ten billion past its critical current
        # has no operating point from any start. The iterate the refused
        # solve returns meets the tolerance; handed back as the start it
        # is no root by that, and neither is the point a staged schedule
        # which gave up evaluates
        Lj = 1000e-12
        Ib = (1 + 1e-10)*LjtoIc(Lj)
        kw = (; dc = true, odd = true, even = true, keyedarrays = false,
            warnnotconverged = false)
        tone = (mode = (1,), port = 1, current = 1e-12)
        alone = Circuit([:p1 => Port(1; Z0 = 50.0), :l => Inductor(1e-9),
            :jj => JosephsonJunction(Lj), :c2 => Capacitor(1000e-15),
            :ib => CurrentSource(Ib)],
            [((:p1, 1), (:l, 1)), ((:l, 2), (:jj, 1), (:c2, 1), (:ib, 2)),
             ((:jj, 2), (:c2, 2), (:p1, 2), (:ib, 1), Ground)])
        cold = hbnlsolve((2*pi*4e9,), (2,), [tone], alone; kw...)
        @test !cold.solverinfo.converged
        for method in (NewtonKrylov(), Newton())
            replay = hbnlsolve((2*pi*4e9,), (2,), [tone], alone; kw...,
                method, x0 = vec(copy(cold.nodeflux)))
            @test !replay.solverinfo.converged
        end
        staged = hbnlsolve((2*pi*4e9,), (2,), [tone], alone; kw...,
            method = Staged())
        @test !staged.solverinfo.converged
    end

    @testset "no root, whatever the preconditioner" begin
        # A port, a capacitor, a junction and a bias on one node, a tone
        # at the port. With the fundamental and the zero frequency mode
        # retained and a fine transform grid the phase is
        # p + a cos(w t + th), and harmonic balance is two equations,
        #   Ib = Ic J0(a) sin(p),
        #   |Is| = |Ic cos(p) J1(a) - w^2 C phi0 a/2 + i w phi0 a/(2 Z0)|,
        # the second of which gives the amplitude at each p, so the largest
        # bias with a root is the maximum of the first over p. The fold
        # there mixes the two modes, the coupling the mode block diagonal
        # drops, so what that preconditioner makes of the residual is not
        # Newton's correction; the verdict takes the correction from a
        # solve with the exact product, and refuses the point past the fold
        phi0 = JosephsonCircuits.phi0
        Lj, C, Z0, w, Is = 1e-9, 1e-12, 50.0, 2*pi*4e9, 3e-8
        Ic = phi0/Lj
        tone(a, p) = abs(Ic*cos(p)*besselj1(a) - w^2*C*phi0*a/2 +
            im*w*phi0*a/(2*Z0))
        function amplitude(p)
            amin, amax = 0.0, 1.0
            for _ in 1:60
                a = (amin + amax)/2
                tone(a, p) < Is ? (amin = a) : (amax = a)
            end
            return (amin + amax)/2
        end
        bias(p) = Ic*besselj0(amplitude(p))*sin(p)
        function largest(f, pmin, pmax)
            for _ in 1:80
                p, q = pmin + (pmax - pmin)/3, pmax - (pmax - pmin)/3
                f(p) < f(q) ? (pmin = p) : (pmax = q)
            end
            return f((pmin + pmax)/2)
        end
        Imax = largest(bias, 1.2, 2.0)
        @test 0.98*Ic < Imax < 0.99*Ic
        solve(d) = hbnlsolve((w,), (1,), [(mode = (1,), port = 1,
                current = Is)],
            Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)), (:c, 1, 0, Capacitor(C)),
                (:jj, 1, 0, JosephsonJunction(Lj)),
                (:ib, 0, 1, CurrentSource((1 + d)*Imax))]);
            dc = true, odd = true, even = true,
            Nevaluationharmonics = (24,), keyedarrays = false,
            method = NewtonKrylov(preconditioner =
                JosephsonCircuits.BlockDiagonal()),
            warnnotconverged = false).solverinfo.converged
        @test solve(-1e-6)
        @test !solve(1e-10)
    end
end

@testset "a bare Newton() takes the merit's search as its second attempt" begin
    # the lossy Floquet line of v0.5.4's README (loss tangent 3e-3 on the
    # line's capacitances, its pump) with three pump harmonics. From the
    # second step on, the cubic residual model's first trials overshoot
    # the line's minimizer, the remainder of an exact Newton step being
    # quadratic away from zero flux, and the search stalls in a valley of
    # the merit; the merit's search reaches the root, the default method's
    width, Nj, tandelta = 745.0, 2000, 3e-3
    weight(n) = exp(-(n - Nj/2)^2/width^2)
    Lj, Cj, Lr = IctoLj(1.75e-6), 40e-15, 2.47e-10
    Cg, Cc, Cr = (76.6e-15, 40e-15, 1.533e-12) ./ (1 + im*tandelta)
    net = Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
        (:cg1, 1, 0, Capacitor(Cg/2*weight(0.5))),
        (:lj1, 1, 2, JosephsonJunction(Lj*weight(1))),
        (:cj1, 1, 2, Capacitor(Cj/weight(1)))]
    j = 2
    for i in 2:Nj-1
        # every eighth cell couples a resonator
        k = mod(i, 8) == 4 ? 2 : 1
        push!(net, (Symbol(:cg, i), j, 0, Capacitor((k == 2 ? Cg - Cc : Cg)*weight(i - 0.5))),
            (Symbol(:lj, i), j, j + k, JosephsonJunction(Lj*weight(i))),
            (Symbol(:cj, i), j, j + k, Capacitor(Cj/weight(i))))
        k == 2 && push!(net, (Symbol(:cc, i), j, j + 1, Capacitor(Cc*weight(i - 0.5))),
            (Symbol(:cr, i), j + 1, 0, Capacitor(Cr)), (Symbol(:lr, i), j + 1, 0, Inductor(Lr)))
        j += k
    end
    push!(net, (:cgend, j, 0, Capacitor(Cg/2*weight(Nj - 0.5))),
        (:p2, j, 0, Port(2; Z0 = 50.0)))
    line = Circuit(net)
    solve(m) = hbnlsolve((2*pi*7.9e9,), (6,), [(mode = (1,), port = 1,
        current = 1.1e-6*(1 + 125*tandelta))], line; method = m,
        keyedarrays = false)
    # the first attempt's stall is internal and silent
    newton = @test_logs solve(Newton())
    stalled, second = newton.solverinfo.stages
    @test !stalled.converged && stalled.reason in (:linesearch, :progress)
    @test newton.solverinfo.converged
    # the second attempt is the merit's search from the start point
    merit = solve(Newton(linesearch = Backtracking(model = :merit)))
    @test newton.nodeflux == merit.nodeflux
    @test second.normresidual == only(merit.solverinfo.stages).normresidual
    reference = solve(JosephsonCircuits.DEFAULTMETHOD)
    @test isapprox(newton.nodeflux, reference.nodeflux; rtol = 1e-7)
end

@testset "every method of hbnlsolve gives a bare Newton() its second attempt" begin
    # the resonator's solve stalls under the residual model's search and
    # converges under the merit's: the compiled circuit's method, which a
    # complex current enters directly, and the method of `CircuitMatrices`
    # run the merit's attempt as the circuit's does
    circuit, wp, _ = testcontinuationresonator()
    psc, defs = compile(circuit), Dict{Any,Any}()
    w, Nharmonics, opts = (wp,), (1,), (; rtol = 1e-12, keyedarrays = false)
    frequencies, indices = JosephsonCircuits.pumpmodeset(w, Nharmonics, (2,))
    nm = JosephsonCircuits.numericmatrices(psc, defs; Nmodes = length(frequencies.modes))
    sources(I) = [(mode = (1,), port = 1, current = I)]
    Ip = 50.2e-9
    reference = hbnlsolve(w, Nharmonics, sources(Ip), circuit; opts..., method = Newton())
    stalled, second = reference.solverinfo.stages
    @test !stalled.converged && second.converged
    for sol in (hbnlsolve(w, Nharmonics, sources(complex(Ip)), psc, defs; opts...,
            method = Newton()),
            hbnlsolve(w, sources(Ip), frequencies, indices, psc, nm; opts...,
            method = Newton()))
        @test [s.reason for s in sol.solverinfo.stages] == [stalled.reason, second.reason]
        @test sol.nodeflux ≈ reference.nodeflux
    end
    # the attempts of a `Fallback` run as given: its bare Newton() primary
    # is followed by the caller's retry, not by the merit's search
    retry = JosephsonCircuits.ExternalSolver((_, x) -> (x, false))
    explicit = hbnlsolve(w, sources(Ip), frequencies, indices, psc, nm; opts...,
        method = Fallback(Newton(), retry), warnnotconverged = false)
    @test [s.reason for s in explicit.solverinfo.stages] == [stalled.reason, :external]
end
