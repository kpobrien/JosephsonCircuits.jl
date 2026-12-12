isdefined(Main, :testjpacircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))
using JosephsonCircuits, Test, LinearAlgebra, SpecialFunctions
const JC = JosephsonCircuits

# a preconditioner whose rebuild at the state one meets a singular pivot
# which the memory refuses to promote
struct RefusesAtOne <: JC.AbstractPreconditioner end
JC.applypreconditioner!(z::AbstractVector, ::RefusesAtOne, r::AbstractVector) =
    copyto!(z, r)
JC.updatepreconditioner!(pc::RefusesAtOne, x::AbstractVector) =
    abs(x[1] - 1) < 1e-10 ? throw(JC.PromotionRefused(Float32, Float64, 1)) : pc

# the identity preconditioner
struct PassThrough <: JC.AbstractPreconditioner end
JC.applypreconditioner!(z::AbstractVector, ::PassThrough, r::AbstractVector) =
    copyto!(z, r)
JC.updatepreconditioner!(pc::PassThrough, x::AbstractVector) = pc

# a scale which holds the norm of the residual to `atol`, whatever the source
struct NormScale
    atol::Float64
    ratio::Base.RefValue{Float64}
end
normscale(atol) = JC.ErasedScale(NormScale(atol, Ref(Inf)))
JC.rowverdict(s::NormScale, F, x) =
    (s.ratio[] = norm(F)/s.atol; (s.ratio[], s.ratio[] <= 1, false))
JC.rowratio(s::NormScale, r) = norm(r)/s.atol
JC.scalesource!(s::NormScale, args...) = s
JC.lastratio(s::NormScale) = s.ratio[]

# the extrema of `f` on (lo, hi), by bisection on the sign of its slope
function extremaof(f, lo, hi; n = 2000)
    g(a) = f(a*(1 + 1e-7)) - f(a*(1 - 1e-7))
    as = range(lo, hi, length = n)
    out = Float64[]
    for i in 1:n-1
        a, b = as[i], as[i+1]
        sign(g(a)) == sign(g(b)) && continue
        for _ in 1:60
            m = (a + b)/2
            sign(g(m)) == sign(g(a)) ? (a = m) : (b = m)
        end
        push!(out, (a + b)/2)
    end
    return out
end

@testset "continuation in the drive scale" begin
    circuit, w, drive = testcontinuationresonator()
    a1, a2 = extremaof(drive, 1e-3, 1.5)
    # a source current `I` is the phasor `2I`, and the junction's phase
    # amplitude twice the magnitude of its mode
    Ifull = 0.75*drive(a1)
    tau1, tau2 = drive(a1)/(2Ifull), drive(a2)/(2Ifull)
    # the amplitude on the upper branch at full drive
    lo, hi = a2, 1.5
    for _ in 1:60
        m = (lo + hi)/2
        drive(m) < 2Ifull ? (lo = m) : (hi = m)
    end
    aupper = (lo + hi)/2
    src = [(mode = (1,), port = 1, current = Ifull)]

    @testset "the Continuation method passes the folds within its budget" begin
        kw = (; Nevaluationharmonics = (16,), keyedarrays = false,
            rtol = 1e-11)
        reason(s) = s.solverinfo.stages[end].reason
        # from zero at full drive the Newton-Krylov solve stalls below the
        # first fold; the arclength walk goes round the loop to the upper
        # branch, and the natural walk stops at the fold
        nk = @test_logs (:warn,) match_mode = :any hbnlsolve((w,), (1,), src,
            circuit; kw...)
        @test !nk.solverinfo.converged
        arc = hbnlsolve((w,), (1,), src, circuit;
            method = Continuation(path = Arclength()), kw...)
        @test arc.solverinfo.converged
        @test isapprox(2abs(vec(arc.nodeflux)[2]), aupper; rtol = 1e-6)
        # the walk after the default's two attempts, from the start point,
        # and as the pump solve of hbsolve reaches the same root; the record
        # holds the default's attempts, then the walk's
        merit = NewtonKrylov(linesearch = Backtracking(model = :merit))
        fb = hbnlsolve((w,), (1,), src, circuit; method = Fallback(
            NewtonKrylov(), Fallback(merit, Continuation(path = Arclength()))),
            kw...)
        @test fb.solverinfo.converged
        n = length(nk.solverinfo.stages)
        @test n == 2 && length(fb.solverinfo.stages) > n
        @test [s.normresidual for s in fb.solverinfo.stages[1:n]] ==
            [s.normresidual for s in nk.solverinfo.stages]
        # its initial residual is the primary's, at the start point, not
        # the walk's at no drive
        @test fb.solverinfo.initialresidual == nk.solverinfo.initialresidual ==
            nk.solverinfo.stages[1].normresidual[1]
        @test isapprox(vec(fb.nodeflux), vec(arc.nodeflux); rtol = 1e-10)
        hb = hbsolve([0.9w], (w,), src, (1,), (1,), circuit;
            method = Continuation(path = Arclength()), keyedarrays = false,
            Nevaluationharmonics = (16,), rtol = 1e-11)
        @test isapprox(vec(hb.nonlinear.nodeflux), vec(arc.nodeflux);
            rtol = 1e-10)
        nat = @test_logs (:warn,) match_mode = :any hbnlsolve((w,), (1,), src,
            circuit; method = Continuation(), kw...)
        @test !nat.solverinfo.converged && reason(nat) === :progress
        # it returns its last point, on the lower branch within the residual
        # tolerance of the fold, on its near side: the drive scale of its
        # amplitude, from the closed form, lies just below the fold's
        anat = 2abs(vec(nat.nodeflux)[2])
        @test anat < a1
        @test tau1 - 1e-3 < drive(anat)/(2Ifull) < tau1 + 1e-6
        # a walk ends within the Newton steps it is given
        short = @test_logs (:warn,) match_mode = :any hbnlsolve((w,), (1,),
            src, circuit; method = Continuation(path = Arclength()),
            iterations = 30, kw...)
        @test reason(short) === :iterations
        @test short.solverinfo.stages[end].iterations <= 30
        # below the first fold every path reaches the root the solve at full
        # drive finds
        low = [(mode = (1,), port = 1, current = 0.4*Ifull)]
        ref = hbnlsolve((w,), (1,), low, circuit; kw...)
        @test ref.solverinfo.converged
        for path in (Natural(), Arclength(), Ramp())
            s = hbnlsolve((w,), (1,), low, circuit;
                method = Continuation(; path), kw...)
            @test s.solverinfo.converged
            @test maximum(abs, s.nodeflux .- ref.nodeflux) <
                1e-6*maximum(abs, ref.nodeflux)
        end
    end

    @testset "an arclength walk ends on the first crossing inside a fold's step" begin
        # just below the first fold the drive has three roots; a step of
        # 0.05 turns at the fold with both its ends below the drive, and the
        # walk ends on the root of the branch from zero, the lowest
        Inear = (1 - 8e-4)*drive(a1)/2
        lo, hi = 1e-3, a1
        for _ in 1:60
            m = (lo + hi)/2
            drive(m) < 2Inear ? (lo = m) : (hi = m)
        end
        near = [(mode = (1,), port = 1, current = Inear)]
        path = JC.Arclength(step = 0.05, maxstep = 0.05)
        s = hbnlsolve((w,), (1,), near, circuit; method = Continuation(; path),
            Nevaluationharmonics = (16,), keyedarrays = false,
            rtol = 1e-11)
        @test s.solverinfo.converged
        @test isapprox(2abs(vec(s.nodeflux)[2]), (lo + hi)/2; rtol = 1e-6)
    end

    @testset "an arclength walk resolves a crossing a hair below the fold" begin
        # 1e-10 below the fold the crossing lies within the fold's
        # location, whose sampled extremum may fall short of the drive: the
        # walk goes on locating until a trial reaches it, and ends on the
        # lowest root, not on the middle one beside it nor on the upper. The
        # drive of the amplitude `a` is taken here with the package's flux
        # quantum, as the circuit's junction has it, which this close to the
        # fold the fixture's rounded one is not
        Lj, C, Cc, R, k = 2.067833848e-15/(2pi*1e-6), 3e-12, 50e-15, 50.0,
            JC.phi0
        function exact(a)
            p1 = (a*w^2*k*(Cc + C) - 2k/Lj*besselj1(a))/(w^2*k*Cc)
            return abs(im*w*k/R*p1 - w^2*k*Cc*(p1 - a))
        end
        lo, hi = 0.18, 0.3
        for _ in 1:90
            m1, m2 = lo + (hi - lo)/3, hi - (hi - lo)/3
            exact(m1) < exact(m2) ? (lo = m1) : (hi = m2)
        end
        peak = (lo + hi)/2
        Ihair = (1 - 1e-10)*exact(peak)/2
        root(lo, hi, rising) = (for _ in 1:60
                m = (lo + hi)/2
                (exact(m) < 2Ihair) == rising ? (lo = m) : (hi = m)
            end; (lo + hi)/2)
        lower, middle = root(0.15, peak, true), root(peak, 0.3, false)
        s = hbnlsolve((w,), (1,), [(mode = (1,), port = 1, current = Ihair)],
            circuit; method = Continuation(path = JC.Arclength()),
            Nevaluationharmonics = (16,), keyedarrays = false, rtol = 1e-13,
            iterations = 3000)
        @test s.solverinfo.converged
        @test abs(2abs(vec(s.nodeflux)[2]) - lower) < (middle - lower)/2
    end

    @testset "a fold's location keeps the crossing its trials reach" begin
        # the scalar branch tau = e u + u^2, u = s(1 - s), its state x(s)
        # built so that s is the location's arclength along the first
        # tangent: one fold, tau = e/4 + 1/16 at s = 1/2, convex near the
        # ends of the bracket [0, 1], whose tangent lines meet at tau = e/2,
        # below the fold. With e = 0.1 the branch reaches a target of 0.07
        # and stays short of one of 0.09, which the bound on the drive's
        # slope excludes on the narrowed bracket; with e = 1e-6 both ends lie within `foldtol` of
        # the fold at the start, and a target of 0.04, which their tangent
        # lines would exclude, is reached
        function locateb(e, to)
            ub(s) = s*(1 - s)
            taub(s) = e*ub(s) + ub(s)^2
            slopeb(s) = (e + 2ub(s))*(1 - 2s)
            tlb = slopeb(0.0)
            xlb = sqrt(1 - tlb^2)
            posb(s) = (s - tlb*taub(s))/xlb
            dposb(s) = (1 - tlb*slopeb(s))/xlb
            function coordb(x)
                s = x*xlb
                for _ in 1:8
                    s -= (posb(s) - x)/dposb(s)
                end
                return s
            end
            d = JC.DriveScaling((bnm = ComplexF64[1.0], bnmr = [1.0, 0.0]),
                falses(1), normscale(1e-12))
            x, z, m = [0.0], [0.0], Ref(0.0)
            f = JC.ErasedFunction((r, J, v) -> begin
                s = coordb(v[1])
                m[] = slopeb(s)/dposb(s)
                isnothing(r) || (r[1] = taub(s) - d.bnmr[1])
                nothing
            end)
            jvp = JC.ErasedFunction((y, v) -> (y[1] = m[]*v[1]; nothing))
            c = JC.Corrector(f, JC.asoperator(jvp, 1),
                JC.ErasedPreconditioner(PassThrough()), JC.GMRES(1, 1), 1,
                JC.KrylovVectors(x, z, 1), 1e-4, d.scale, copy(z),
                copy(z), 1000)
            n = hypot(dposb(1.0), slopeb(1.0))
            return JC.bracketfold!(JC.Arclength(), c, d, x, [posb(0.0)],
                0.0, [xlb], tlb, [posb(1.0)], 0.0, 1.0, slopeb(1.0)/n,
                [dposb(1.0)/n], [-1.0], [0.0], 1.0, to), taub
        end
        hit, taub = locateb(0.1, 0.07)
        @test hit isa JC.CrossingWitnessed
        @test hit.tau >= 0.07 && taub(hit.sig) >= 0.07
        miss, _ = locateb(0.1, 0.09)
        @test miss isa JC.CrossingExcluded
        @test 0.0875 <= miss.bound < 0.09
        hit, taub = locateb(1e-6, 0.04)
        @test hit isa JC.CrossingWitnessed
        @test hit.tau >= 0.04 && taub(hit.sig) >= 0.04
    end

    @testset "a strongly driven spectator leaves the fold resolvable" begin
        # an inductor on a port of its own, driven far harder than the
        # resonator, sets the walk's metric and its residual floor, at which
        # the first fold's location cannot refine: the walk still crosses
        # that fold, by the bound on the drive's slope, to the upper root,
        # the amplitude of the resonator alone
        Lj = 2.067833848e-15/(2pi*1e-6)
        spectator = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cc, 1, 2, Capacitor(50e-15)), (:c, 2, 0, Capacitor(3e-12)),
            (:j, 2, 0, JosephsonJunction(Lj)),
            (:p2, 3, 0, Port(2; Z0 = 50.0)), (:l, 3, 0, Inductor(1e-9))])
        Iover = 1.5*drive(0.23597222)/2
        drives = [(mode = (1,), port = 1, current = Iover)]
        method = Continuation(path = JC.Arclength(minstep = 1e-10))
        solve(c, src) = hbnlsolve((w,), (1,), src, c; method,
            Nevaluationharmonics = (16,), keyedarrays = false, rtol = 1e-10,
            iterations = 20000)
        alone = solve(circuit, drives)
        s = solve(spectator,
            [drives; (mode = (1,), port = 2, current = 1e-4)])
        @test alone.solverinfo.converged && s.solverinfo.converged
        a = 2abs(vec(s.nodeflux)[2])
        @test a > a2
        @test isapprox(a, 2abs(vec(alone.nodeflux)[2]); rtol = 1e-8)
    end

    @testset "a walk which ends early returns its last accepted point" begin
        # one attempt, rejected: the walk ends at its start, zero, whose
        # residual at full drive is the solve's from zero
        path = JC.Arclength(maxpoints = 1, step = 1.0, maxstep = 1.0,
            correctoriterations = 1)
        kw = (; Nevaluationharmonics = (16,), keyedarrays = false,
            warnnotconverged = false)
        s = hbnlsolve((w,), (1,), src, circuit;
            method = Continuation(; path), kw...)
        @test !s.solverinfo.converged && norm(s.nodeflux) == 0
        z = hbnlsolve((w,), (1,), src, circuit; method = NewtonKrylov(),
            iterations = 0, kw...)
        @test isapprox(s.solverinfo.finalresidual,
            z.solverinfo.initialresidual; rtol = 1e-12)
    end

    @testset "a walk holds its work to the budget" begin
        # the work a walk takes with budget to spare is enough, and one unit
        # less, or none, ends it for its budget within it
        weak = [(mode = (1,), port = 1, current = 1e-10)]
        kw = (; Nevaluationharmonics = (16,), keyedarrays = false,
            warnnotconverged = false)
        for path in (JC.Natural(step = 1.0, maxstep = 1.0),
                JC.Arclength(step = 1.0, maxstep = 1.0),
                JC.Arclength(step = 0.24, maxstep = 0.24))
            walk(n) = only(hbnlsolve((w,), (1,), weak, circuit;
                method = Continuation(; path), iterations = n,
                kw...).solverinfo.stages)
            full = walk(100)
            @test full.reason === :converged
            budget = full.iterations
            exact = walk(budget)
            @test exact.reason === :converged && exact.iterations == budget
            for n in (0, budget - 1)
                short = walk(n)
                @test short.reason === :iterations && short.iterations <= n
            end
        end
        # a one vector Krylov space retries its solves from a rebuilt
        # preconditioner inside the corrector: every budget holds still
        twenty = [(mode = (1,), port = 1, current = 2e-8)]
        for path in (JC.Natural(step = 1.0, maxstep = 1.0, arnoldi = 1),
                JC.Arclength(step = 1.0, maxstep = 1.0, arnoldi = 1))
            for n in 3:12
                st = only(hbnlsolve((w,), (1,), twenty, circuit;
                    method = Continuation(; path), iterations = n,
                    rtol = 1e-12, kw...).solverinfo.stages)
                @test st.iterations <= n
            end
        end
    end

    @testset "a natural walk's steps stay within its maximum step" begin
        # the end a step snaps to may lie up to half a step beyond it; then
        # the walk takes half the way there first
        for (from, to, h) in ((0.0, 1.0, 0.42), (1.0, 0.0, 0.28))
            taus = [from]
            while taus[end] != to && length(taus) < 10
                push!(taus, JC.nexttarget(taus[end], h, to, sign(to - from), h))
            end
            @test taus[end] == to
            @test maximum(abs, diff(taus)) <= h
        end
    end

    @testset "a start which spends the budget ends for its budget" begin
        # the biased start takes Newton steps, and a budget too small for
        # them ends the walk as it ends the solve of the start alone
        Lj = 300e-12
        one = JC.Circuit([(:p, 1, 0, JC.Port(1; Z0 = 50.0)),
            (:j, 1, 0, JC.JosephsonJunction(Lj))])
        dcsrc = [(mode = (0,), port = 1, current = 0.4*JC.LjtoIc(Lj))]
        both = [dcsrc; (mode = (1,), port = 1, current = 0.01*JC.LjtoIc(Lj))]
        kw = (; dc = true, keyedarrays = false, warnnotconverged = false)
        alone = hbnlsolve((w,), (1,), dcsrc, one; method = NewtonKrylov(),
            iterations = 1, kw...)
        @test only(alone.solverinfo.stages).reason === :iterations
        for path in (JC.Ramp(), JC.Natural())
            s = hbnlsolve((w,), (1,), both, one;
                method = Continuation(; path), iterations = 1, kw...)
            @test only(s.solverinfo.stages).reason === :iterations
        end
    end

    @testset "a drive of direct current alone is its start at every drive" begin
        # a root of the bias handed in is the solve, in the one step which
        # shows it a root: no walk spends the budget on a path which the
        # drive scale does not move
        Lj = 300e-12
        one = JC.Circuit([(:p, 1, 0, JC.Port(1; Z0 = 50.0)),
            (:j, 1, 0, JC.JosephsonJunction(Lj))])
        dcsrc = [(mode = (0,), port = 1, current = 0.4*JC.LjtoIc(Lj))]
        kw = (; dc = true, Nevaluationharmonics = (12,), keyedarrays = false,
            warnnotconverged = false)
        ref = hbnlsolve((w,), (1,), dcsrc, one; kw...)
        for path in (JC.Natural(), JC.Arclength(), JC.Ramp())
            s = hbnlsolve((w,), (1,), dcsrc, one; kw..., iterations = 1,
                x0 = vec(ref.nodeflux), method = Continuation(; path))
            @test s.solverinfo.converged
            @test only(s.solverinfo.stages).iterations == 1
            @test vec(s.nodeflux) ≈ vec(ref.nodeflux) rtol = 1e-8
        end
    end

    @testset "a landing the memory stops ends for the memory" begin
        # the branch x = tau of F = x - tau: the landing on full drive
        # rebuilds at one, where the promotion is refused
        sys = (bnm = ComplexF64[1.0], bnmr = [1.0, 0.0])
        d = JC.DriveScaling(sys, falses(1), normscale(1e-9))
        f = JC.ErasedFunction((r, J, x) -> isnothing(r) ||
            (r[1] = x[1] - d.bnmr[1]))
        jvp = JC.ErasedFunction((y, v) -> copyto!(y, v))
        x, F = [0.0], [0.0]
        run = JC.ContinuationRun(JC.Arclength(step = 1.0, maxstep = 1.0), 0.0,
            1.0)
        info = JC.runcontinuation!(run, f, jvp, F, x,
            JC.ErasedPreconditioner(RefusesAtOne()), NewtonKrylov(), d;
            iterations = 100, workspace = nothing)
        @test info.reason === :memory && !info.converged
    end

    @testset "the direct current held at no drive is every node's" begin
        # two grounded junctions, the biased and pumped port on either: at
        # no drive the biased junction's phase is asin(0.4), the other's
        # zero. A budget of the Newton steps of the start alone, the solve of
        # the bias alone, ends the walk at its start, which it returns
        Lj = 300e-12
        Ic = JC.LjtoIc(Lj)
        two = JC.Circuit([(:p1, 1, 0, JC.Port(1; Z0 = 50.0)),
            (:j1, 1, 0, JC.JosephsonJunction(Lj)),
            (:p2, 2, 0, JC.Port(2; Z0 = 50.0)),
            (:j2, 2, 0, JC.JosephsonJunction(Lj))])
        kw = (; dc = true, Nevaluationharmonics = (12,), keyedarrays = false,
            warnnotconverged = false)
        for port in (1, 2)
            bias = [(mode = (0,), port = port, current = 0.4Ic)]
            biased = [bias; (mode = (1,), port = port, current = 0.01Ic)]
            start = hbnlsolve((w,), (1,), bias, two; method = NewtonKrylov(), kw...)
            n = only(start.solverinfo.stages).iterations
            s = hbnlsolve((w,), (1,), biased, two;
                method = Continuation(path = JC.Ramp()), iterations = n, kw...)
            @test only(s.solverinfo.stages).reason === :iterations
            @test isapprox(norm(s.nodeflux), asin(0.4); rtol = 1e-8)
            @test vec(s.nodeflux) == vec(start.nodeflux)
        end
    end

    @testset "a point is held to the rounding floor of its own drive" begin
        # a biased junction beside a strongly driven inductor on another
        # node: the phase on the branch from zero is asin(0.4) at every
        # drive, and the single precision walk keeps it, from the point at
        # no drive, whose floor is the bias's alone, to full drive
        Lj = 1e-6
        biased = JC.Circuit([(:p1, 1, 0, JC.Port(1; Z0 = 50.0)),
            (:j1, 1, 0, JC.JosephsonJunction(Lj)),
            (:p2, 2, 0, JC.Port(2; Z0 = 50.0)),
            (:l2, 2, 0, JC.Inductor(200e-12))])
        src = [(mode = (0,), port = 1, current = 0.4*JC.LjtoIc(Lj)),
            (mode = (1,), port = 2, current = 1e-4)]
        s = hbnlsolve((w,), (1,), src, biased; dc = true,
            Nevaluationharmonics = (8,), keyedarrays = false, rtol = 1e-12,
            method = Continuation(inner = NewtonKrylov(precision = Float32),
                path = JC.Natural(step = 0.1, maxstep = 0.1)))
        @test s.solverinfo.converged
        @test isapprox(real(vec(s.nodeflux)[1]), asin(0.4); rtol = 1e-6)
    end

    # every path to full drive, against the root of the Newton-Krylov solve
    function testpaths(circuit, wp, N, sources; dc = false)
        solve(method) = hbnlsolve((wp,), N, sources, circuit; method, dc,
            even = dc, keyedarrays = false, warnnotconverged = false)
        ref = solve(NewtonKrylov())
        for path in (Natural(), Arclength(), Ramp())
            s = solve(Continuation(; path))
            @test s.solverinfo.converged
            @test isapprox(vec(s.nodeflux), vec(ref.nodeflux); rtol = 1e-6)
        end
    end

    @testset "a walk passes equations at the rounding of their part" begin
        # an LC loop coupled by its inductor alone, with a junction to a
        # pad: its currents cancel far below those of the pumped node, and
        # no step takes its equations to their own tolerance
        nH, pF = 1e-9, 1e-12
        loop = Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)),
            (:c1, 1, 2, Capacitor(1.2pF)), (:l1, 2, 3, Inductor(0.12nH)),
            (:j1, 3, 0, JosephsonJunction(0.8nH)),
            (:c3, 3, 0, Capacitor(0.45pF)), (:l2, 4, 5, Inductor(0.26nH)),
            (:c2, 4, 5, Capacitor(0.05pF)),
            (:k, :l1, :l2, MutualInductor(-0.2)),
            (:c4, 4, 0, Capacitor(0.06pF)),
            (:j2, 4, 6, JosephsonJunction(0.5nH)),
            (:c6, 6, 0, Capacitor(0.03pF))])
        testpaths(loop, 4.64e10, (3,),
            [(mode = (1,), port = 1, current = 1e-7)])
    end

    @testset "a walk passes average voltages at their rounding" begin
        # a biased array behind a resistive block, with an open RC stub:
        # the direct current equations are solved to the rounding of a
        # large average voltage, which moves by as much at every step
        nH, pF = 1e-9, 1e-12
        block = ScatteringParameters([-0.332 -0.304; 0.0512 0.234];
            zref = [50.0, 50.0], grounded = true, noise = Passive())
        stub = Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)), (:s, 1, 2, block),
            (:c2, 2, 0, Capacitor(1.51pF)),
            (:j, 3, 2, JosephsonJunction(0.586nH)),
            (:l, 3, 0, Inductor(0.621nH)), (:r, 3, 4, Resistor(267.0)),
            (:c3, 3, 4, Capacitor(1.34pF))])
        for bias in (1.05e-6, 5.25e-6)
            testpaths(stub, 2.336e10, (1,),
                [(mode = (1,), port = 1, current = 1.87e-6),
                (mode = (0,), port = 1, current = bias)]; dc = true)
        end
    end

    @testset "a walk's floor is finite at an extreme port impedance" begin
        # a 1e23 ohm reference squares single precision sources past their
        # range: the floor is a scaled norm, and the walk reports what the
        # Newton-Krylov solve does, convergence only within the tolerance
        Lj = 1e-9
        far = JC.Circuit([(:p, 1, 0, JC.Port(1; Z0 = 1e23)),
            (:j, 1, 0, JC.JosephsonJunction(Lj))])
        bias = [(mode = (0,), port = 1, current = 0.4*JC.LjtoIc(Lj))]
        solve(method) = hbnlsolve((w,), (0,), bias, far; dc = true,
            Nevaluationharmonics = (1,), method, rtol = 1e-12,
            keyedarrays = false, warnnotconverged = false).solverinfo
        inner = NewtonKrylov(precision = Float32)
        walk, direct = solve(Continuation(; inner)), solve(inner)
        @test walk.converged == direct.converged
        @test !walk.converged || walk.finalresidual <= walk.atol
    end

    @testset "the paths' options are checked" begin
        @test_throws ArgumentError JC.Natural(; minstep = 0.1, step = 0.01)
        @test_throws ArgumentError JC.Arclength(; minturn = 1.0)
        @test_throws ArgumentError JC.Natural(; arnoldi = 0)
        @test_throws ArgumentError JC.Ramp(; maxstep = 2.0)
    end

    @testset "a strongly pumped line folds where the exact continuation finds it" begin
        # 64 cells of the resonantly phase matched line under one strong
        # pump, 16 harmonics: the branch from zero drive turns at a fold pair,
        # at the drive scales an exact-Jacobian continuation located,
        # 0.9155965 and 0.9150275, so at 0.917 of the pump the arclength walk
        # passes both and the natural walk stops at the first
        Lj = 2.067833848e-15/(2pi*3.4e-6)
        Lr, Cr = 1.70e-10, 2.8153e-12
        Cg, Cc, Cj, N = 45.0e-15, 15.0e-15, 55e-15, 64
        net = Any[(:p1, 1, 0, JC.Port(1; Z0 = 50.0))]
        for i in 1:N
            r = N + 1 + i
            push!(net, (Symbol(:jj, i), i, i + 1, JC.JosephsonJunction(Lj)),
                (Symbol(:cj, i), i, i + 1, JC.Capacitor(Cj)),
                (Symbol(:cg, i), i, 0, JC.Capacitor(i == 1 ? (Cg - Cc)/2 : Cg - Cc)),
                (Symbol(:cc, i), i, r, JC.Capacitor(Cc)),
                (Symbol(:cr, i), r, 0, JC.Capacitor(Cr)),
                (Symbol(:lr, i), r, 0, JC.Inductor(Lr)))
        end
        push!(net, (:cend, N + 1, 0, JC.Capacitor((Cg - Cc)/2)),
            (:p2, N + 1, 0, JC.Port(2; Z0 = 50.0)))
        line = JC.Circuit(net)
        wp = 1.1*2pi*7.12e9
        pump = [(mode = (1,), port = 1, current = 0.917*1.25*2.5e-6)]
        solve(path) = hbnlsolve((wp,), (16,), pump, line;
            method = Continuation(; path), keyedarrays = false,
            warnnotconverged = false).solverinfo
        @test solve(JC.Arclength()).converged
        up = solve(JC.Natural())
        @test !up.converged && up.stages[end].reason === :progress
    end
end
