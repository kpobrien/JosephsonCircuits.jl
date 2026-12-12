using JosephsonCircuits
using LinearAlgebra
using SparseArrays
using Test
using Logging

# A linear solver which returns the right hand side as its step, an inexact
# Newton step of the scalar Jacobian, and reports its residual vector or
# not, and the identity preconditioner it takes
struct RightHandSideLS <: JosephsonCircuits.AbstractHBLinearSolver
    report::Bool
end
function JosephsonCircuits.hblinearsolve!(ls::RightHandSideLS, deltax, jvp!,
        F, ws, Mop!; rtol, atol, maxrestarts, maxiterations = typemax(Int))
    deltax .= F
    w = mul!(similar(F), jvp!, deltax)
    w .= F .- w
    out = (converged = true, residual = norm(w), iterations = 1, cycles = 1,
        reason = :converged)
    return ls.report ? merge(out, (residualvector = w,)) : out
end
struct IdentityP <: JosephsonCircuits.AbstractPreconditioner end
JosephsonCircuits.updatepreconditioner!(p::IdentityP, x::AbstractVector) = p
JosephsonCircuits.applypreconditioner!(z::AbstractVector, ::IdentityP,
    r::AbstractVector) = copyto!(z, r)

# The line search's trial step: the quadratic model of the merit function
# and the arguments it refuses.
@testset verbose=true "linesearch" begin

    @testset verbose=true "linesearch" begin
        @test(all(isapprox.(
            JosephsonCircuits.quadratic_trial_step(0.0,-0.22,-0.02, Backtracking()),
            (1.0, -0.22,true),
        )))
        @test(all(isapprox.(
            JosephsonCircuits.quadratic_trial_step(0.0,0.0,-0.2, Backtracking()),
            (0.5, -0.05000000000000001, false),
        )))
        @test(all(isapprox.(
            JosephsonCircuits.quadratic_trial_step(0.1,NaN,-0.02, Backtracking()),
            (0.5, 0.09000000000000001, false),
        )))
        # both safeguards bound the fitted step: the minimizer of this fit
        # is 0.4525
        @test JosephsonCircuits.quadratic_trial_step(0.5, 0.605, -1.0,
            Backtracking(safeguardhigh = 0.2))[1] == 0.2
        @test JosephsonCircuits.quadratic_trial_step(0.5, 0.605, -1.0,
            Backtracking(safeguardlow = 0.46, safeguardhigh = 0.6))[1] == 0.46
        @test JosephsonCircuits.quadratic_trial_step(0.5, 0.605, -1.0,
            Backtracking())[1] ≈ 1/2.21
        # a full step whose residual overflows is halved within the
        # safeguards too, with the linear estimate at that step
        for bad in (Inf, NaN)
            @test JosephsonCircuits.quadratic_trial_step(0.5, bad, -1.0,
                Backtracking(safeguardhigh = 0.2)) == (0.2, 0.5 - 0.2, false)
        end
    end

    @testset verbose=true "a search with no backtrack fits no model" begin
        # with no trial after a rejected full step the outcome is that of
        # the merit's quadratic, the fit made only for the Armijo test, and
        # the residual model's eigensolve is not made: none of its
        # allocation
        f! = (F, x) -> (@. F = 1 - x + 2*x^3; nothing)
        search(model) = JosephsonCircuits.backtracking_linesearch!(f!,
            ones(128), zeros(128), zeros(128), ones(128), 64.0, -128.0;
            ls = Backtracking(model = model, maxbacktracks = 0),
            Fbest = ones(128))
        @test search(:residual) == search(:merit)
        bytes(model) = (search(model); @allocated search(model))
        @test bytes(:residual) == bytes(:merit)
    end

    @testset verbose=true "the residual model's trial is that of the residual at any finite scale" begin
        # F = s(1 - x + 10x^3) along an exact step: a power of two scales the
        # residuals exactly and leaves the trials unchanged, and a scale
        # whose square nears the largest double, where the model's
        # coefficients overflowed, takes the same trial to rounding
        function trials(scale)
            tried = Float64[]
            f! = (F, x) -> (push!(tried, x[1]);
                F[1] = scale*(1 - x[1] + 10*x[1]^3); nothing)
            α, _, accepted, _ = JosephsonCircuits.backtracking_linesearch!(f!,
                [scale], [0.0], [0.0], [1.0], scale^2/2, -scale^2;
                ls = Backtracking(maxbacktracks = 1))
            return tried, α, accepted
        end
        base = trials(1.0)
        @test base[3] && isapprox(base[2], 1/sqrt(30); rtol = 1e-12)
        @test trials(2.0^400) == base
        big = trials(1e153)
        @test big[3] && isapprox(big[1], base[1]; rtol = 1e-12)
    end

    @testset verbose=true "the residual model finds the residual's minimizer" begin
        # along an exact step from F = 1 the residual 1 - a + 2a^3 is the
        # cubic model itself: its first trial is the minimizer of the
        # residual's merit, 1/sqrt(6), where the merit's quadratic proposes
        # 1/5 for 1 - a + 2a^2
        for (k, model, expected) in ((2, :merit, 0.2), (3, :residual, 1/sqrt(6)))
            trials = Float64[]
            f! = (F, x) -> (push!(trials, x[1]); F[1] = 1 - x[1] + 2*x[1]^k; nothing)
            JosephsonCircuits.backtracking_linesearch!(f!, [1.0], [0.0], [0.0],
                [1.0], 0.5, -1.0; ls = Backtracking(model = model))
            @test trials[2] ≈ expected rtol = 1e-12
        end
        @test_throws ArgumentError Backtracking(model = :cubic)
    end

    @testset verbose=true "a search past the decrease changes scale once" begin
        # along the exact step the residual -1 + a + A a^2 with A = 6.25e20
        # has its root at a = 4e-11, below every trial ten cuts of at most
        # a tenth reach: every one raises the merit. The cubic residual
        # model's search ends with no step; with `rescale` it takes one
        # more trial at the scale of the quadratic model fitted at its
        # shortest trial, which is the root, returned as a step short of
        # the Armijo condition, which the solvers count toward their stall
        A = 6.25e20
        f! = (F, x) -> (F[1] = -1 + x[1] + A*x[1]^2; nothing)
        search(ls) = JosephsonCircuits.backtracking_linesearch!(f!, [-1.0],
            [0.0], [0.0], [1.0], 0.5, -1.0; ls)
        α, _, accepted, backtracks = search(Backtracking(rescale = false))
        @test α == 0 && !accepted && backtracks == 10
        α, _, accepted, backtracks = search(Backtracking(rescale = true))
        @test !accepted && backtracks == 11
        @test abs(-1 + α + A*α^2) < 1e-6
        # in single precision the root is as representable, and its
        # residual as small, though the linear part of the decrease there
        # is below the merit's rounding: the trial is measured, not ruled
        # out by its linear prediction
        f32! = (F, x) -> (F[1] = -1 + x[1] + Float32(A)*x[1]^2; nothing)
        α, _, accepted, backtracks = JosephsonCircuits.backtracking_linesearch!(
            f32!, [-1f0], [0f0], [0f0], [1f0], 0.5f0, -1f0;
            ls = Backtracking(rescale = true))
        @test !accepted && backtracks == 11
        @test abs(-1 + α + Float32(A)*α^2) < 1f-3
        # from 2, the trial leaves the iterate unchanged in single
        # precision: it is not made, rather than taken as a step of no
        # length
        g32! = (F, x) -> (d = x[1] - 2f0; F[1] = -1 + d + Float32(A)*d^2; nothing)
        x = [0f0]
        α, _, accepted, backtracks = JosephsonCircuits.backtracking_linesearch!(
            g32!, [-1f0], x, [2f0], [1f0], 0.5f0, -1f0;
            ls = Backtracking(rescale = true))
        @test α == 0 && !accepted && backtracks == 10 && x == [2f0]
        # a weak descent, slope -eps/4 from a merit of 1/2, along which the
        # merit rises from the first rounding unit of the step: halving
        # fails from 1 to 1/1024, and the recovery's trial lies below the
        # shortest of them, where it finds no decrease, and the search
        # ends with no step, never past the full step
        d = -eps()/4
        tried = Float64[]
        h! = (F, x) -> (push!(tried, x[1]);
            F[1] = 1 + d*x[1] + x[1]^2*(1 - 0.625x[1]); nothing)
        α, _, accepted, backtracks = JosephsonCircuits.backtracking_linesearch!(
            h!, [1.0], [0.0], [0.0], [1.0], 0.5, d;
            ls = Backtracking(interpolate = false), r = [1 + d])
        @test length(tried) == 12 && 0 < tried[end] < tried[end-1]
        @test α == 0 && !accepted && backtracks == 11
    end

    @testset verbose=true "the recovery at another scale in the solvers" begin
        # a direct current device x + x^2 = 3/4 seeded beside its turning
        # point, -1/2 + 1e-6: the residual along the first Newton step
        # rises at every trial the search reaches, so without `rescale`
        # Newton-Krylov takes no step, and with it, as in both attempts of
        # the default method, reaches the root 1/2 in one correction
        L = 1e-9
        c = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:L1, 1, 0, NonlinearInductor(L, PolynomialCPR([1.0, 1.0])))])
        src = [(mode = (0,), port = 1,
            current = 0.75*JosephsonCircuits.LjtoIc(L))]
        x0 = zeros(ComplexF64, 2)
        x0[1] = -0.5 + 1e-6
        solve(method) = hbnlsolve((2pi*5e9,), (1,), src, c; dc = true,
            rtol = 1e-12, keyedarrays = false, warnnotconverged = false,
            x0, method)
        @test !solve(NewtonKrylov(linesearch = Backtracking(
            rescale = false))).solverinfo.converged
        for method in (NewtonKrylov(linesearch = Backtracking(rescale = true)),
                JosephsonCircuits.DEFAULTMETHOD)
            s = solve(method)
            @test s.solverinfo.converged
            @test real(vec(s.nodeflux)[1]) ≈ 0.5 atol = 1e-12
            @test only(s.solverinfo.stages).iterations == 1
        end
    end

    @testset verbose=true "the recovery takes the inexact step's residual" begin
        # F = -1 + 0.8x + 400x^2 from 0 along the inexact step 1 (J = 0.8,
        # the linear residual 0.2): the merit's quadratic and one backtrack
        # find no decrease, and the recovery's quadratic residual model,
        # fitted with the step's linear residual, is the residual itself,
        # whose root it takes in one step whether the linear solver
        # reports that residual or the Jacobian product gives it. The
        # linear solver's steps leave too much of the residual to show the
        # point a root, and the solve ends at it with its budget spent
        roots = map((true, false)) do report
            at, x = [0.0], [0.0]
            fj! = (F, J, z) -> (at .= z;
                isnothing(F) || (F[1] = -1 + 0.8z[1] + 400z[1]^2); nothing)
            jvp! = (out, b) -> (out[1] = (0.8 + 800at[1])*b[1])
            info = JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, zeros(1), x,
                IdentityP(), NewtonKrylov(linearsolver = RightHandSideLS(report),
                    linesearch = Backtracking(model = :merit, maxbacktracks = 1));
                atol = 1e-10, iterations = 1)
            @test !info.converged && info.reason === :iterations
            # the step meets the Armijo condition, which the record reports,
            # though it was the rescale trial, which counts toward the stall
            k = first(info.krylov)
            @test k.armijo && k.backtracks == 2
            only(x)
        end
        @test roots[1] == roots[2]
        @test abs(-1 + 0.8roots[1] + 400roots[1]^2) < 1e-10
    end

    @testset verbose=true "the safeguards reach the first proposal" begin
        # a scalar residual whose quadratic fit through the full step
        # proposes 0.4525: with the upper safeguard below that the search
        # tries the full step and then the safeguard, which meets the
        # Armijo condition and is the step
        trials = Float64[]
        f! = (F, x) -> (push!(trials, x[1]); F[1] = 1 - x[1] + 1.1*x[1]^2; nothing)
        x0, deltax, F = [0.0], [1.0], [1.0]
        α, ϕα, accepted, backtracks = JosephsonCircuits.backtracking_linesearch!(
            f!, F, similar(x0), x0, deltax, 0.5, -1.0;
            ls = Backtracking(safeguardhigh = 0.2, model = :merit))
        @test trials == [1.0, 0.2]
        @test α == 0.2 && accepted && backtracks == 1
        @test ϕα ≈ (1 - 0.2 + 1.1*0.04)^2/2
        # the same with the full step's residual overflowing
        empty!(trials)
        g! = (F, x) -> (push!(trials, x[1]); F[1] = x[1] == 1 ? Inf : 1 - x[1] + 1.1*x[1]^2; nothing)
        α, ϕα, accepted, backtracks = JosephsonCircuits.backtracking_linesearch!(
            g!, [1.0], similar(x0), x0, deltax, 0.5, -1.0;
            ls = Backtracking(safeguardhigh = 0.2, model = :merit))
        @test trials == [1.0, 0.2]
        @test α == 0.2 && accepted
    end

    @testset verbose=true "the Backtracking option" begin
        # every method interpolates by default, which suits the exact
        # step the direct loops take and the exact preconditioner the
        # Krylov loop picks for one tone, from the cubic residual model
        @test Backtracking().interpolate
        @test Backtracking().model === :residual
        @test Backtracking().safeguardlow == 0.1
        @test Backtracking().rescale
        @test NewtonKrylov().linesearch.interpolate
        @test NewtonKrylov().linesearch.safeguardlow == 0.1
        @test Newton().linesearch.interpolate
        @test Newton().linesearch.safeguardlow == 0.1
        b = Backtracking(interpolate = false, safeguardlow = 0.3,
            safeguardhigh = 0.7, c1 = 1e-3, maxbacktracks = 4, maxfailures = 1)
        @test !b.interpolate && b.safeguardlow == 0.3 && b.safeguardhigh == 0.7
        @test b.c1 == 1e-3 && b.maxbacktracks == 4 && b.maxfailures == 1
        @test NewtonKrylov(linesearch = b).linesearch === b
        @test Newton(linesearch = b).linesearch === b
        # the option survives the escalation rewrite of a method
        @test JosephsonCircuits.withescalation(
            NewtonKrylov(linesearch = b), false).linesearch === b

        # each keyword validates itself, as the other option objects do,
        # with the bounds the line searches rely on and do not check again,
        # whichever constructor builds it
        @test_throws ArgumentError Backtracking(safeguardlow = 0.0)
        @test_throws ArgumentError Backtracking(true, 0.0, 0.5, 1e-4, 10, 2)
        @test_throws ArgumentError Backtracking(safeguardlow = 0.5)
        @test_throws ArgumentError Backtracking(safeguardlow = 0.3,
            safeguardhigh = 0.3)
        @test_throws ArgumentError Backtracking(c1 = 0.6)
        @test_throws ArgumentError Backtracking(safeguardlow = 0.6,
            safeguardhigh = 0.5)
        @test_throws ArgumentError Backtracking(safeguardhigh = 1.0)
        @test_throws ArgumentError Backtracking(c1 = 0.0)
        @test_throws ArgumentError Backtracking(c1 = 1.0)
        @test_throws ArgumentError Backtracking(maxbacktracks = -1)
        @test_throws ArgumentError Backtracking(maxfailures = 0)
    end

    @testset verbose=true "the option reaches both loops" begin
        # a pumped junction hard enough that the step is shortened, so the
        # two ways of shortening it leave different traces while reaching
        # the same point
        circuit = Any[]
        push!(circuit, ("P1", "1", "0", Port(1; Z0 = :Rleft)))
        push!(circuit, ("C1", "1", "2", Capacitor(:Cc))); push!(circuit, ("Lj1", "2", "0", JosephsonJunction(:Lj)))
        push!(circuit, ("C2", "2", "0", Capacitor(:Cj)))
        circuit = Circuit(circuit)
        defs = Dict{Symbol,Complex{Float64}}(:Lj => 1000e-12, :Cc => 100.0e-15,
            :Cj => 1000e-15, :Rleft => 50.0)
        wp = (2*pi*5e9,)
        src = [(mode = (1,), port = 1, current = 2.0e-6)]
        run(m; sources = src, kw...) = hbnlsolve(wp, (8,), sources, circuit,
            defs; keyedarrays = false, method = m, kw...)
        # halving can only ever accept a power of one half; interpolating
        # is not so constrained, which is the whole of the difference
        halfpower(a) = a == 0 || isapprox(log2(a), round(log2(a)); atol = 1e-12)
        steps(sol) = sol.solverinfo.stages[end].alpha

        # every loop takes the option, and it has to reach the line search
        # rather than merely be accepted by the method: the first step is
        # shortened, to a fitted length or to a power of one half. With a
        # direct current injected the loops solve the explicit direct
        # current block.
        withdc = (; dc = true, sources = [src; (mode = (0,), port = 1,
            current = 1.0e-7)])
        for kw in ((;), withdc), M in (NewtonKrylov, Newton)
            interp = run(M(linesearch = Backtracking(interpolate = true)); kw...)
            halve = run(M(linesearch = Backtracking(interpolate = false)); kw...)
            @test interp.solverinfo.converged && halve.solverinfo.converged
            @test isapprox(interp.nodeflux, halve.nodeflux; rtol = 1e-6)
            @test all(halfpower, steps(halve))
            @test any(a -> !halfpower(a), steps(interp))
            @test any(<(1), steps(interp))
        end

        # the fields have to reach the line search, not merely be accepted
        # by the method: with no trial budget the step cannot be shortened,
        # so a circuit which needs it shortened stalls on the line search
        # instead of converging
        none = Backtracking(maxbacktracks = 0)
        for m in (Newton(linesearch = none), NewtonKrylov(linesearch = none))
            starved = @test_logs (:warn,) match_mode=:any run(m)
            @test !starved.solverinfo.converged
            @test starved.solverinfo.stages[end].reason === :linesearch
        end
    end
end
