using JosephsonCircuits, LinearAlgebra, SparseArrays, Random, Test, Logging
using JosephsonCircuits: BlockDiagonal

isdefined(Main, :testchaincircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

# The Newton-Krylov engine over that solver: the forcing terms it picks,
# the parameters it validates, and the reason every solve ends with.
@testset "nlsolvekrylov! forcing terms and parameter validation" begin
    # a small nonlinear system preconditioned by its own exact Jacobian,
    # wrapped in the minimal AbstractPreconditioner interface
    mutable struct ExactP <: JosephsonCircuits.AbstractPreconditioner
        J::Matrix{Float64}
        F::Any
    end
    JosephsonCircuits.updatepreconditioner!(pc::ExactP, x::AbstractVector) =
        (pc.J .= [2x[1] 0.0; 0.0 3x[2]^2]; pc.F = lu(pc.J); pc)
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::ExactP,
        r::AbstractVector) = ldiv!(z, pc.F, r)

    xpt = [1.0, 1.0]
    fj!(F, J, x) = begin
        copyto!(xpt, x)
        isnothing(F) || (F .= [x[1]^2 - 2, x[2]^3 - 3])
        nothing
    end
    jvp!(y, v) = (y .= [2*xpt[1]*v[1], 3*xpt[2]^2*v[2]])

    # every refresh policy and linear solver setting reaches the root
    for (refresh, ls) in ((Always(), GMRES()), (StaleBudget(), GMRES()),
            (StaleBudget(steps = 1), GMRES(restart = 5, maxrestarts = 2)))
        x = [1.0, 1.0]
        F = zeros(2)
        info = JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, F, x,
            ExactP(zeros(2, 2), nothing),
            NewtonKrylov(refresh = refresh, linearsolver = ls); atol = 1e-10)
        @test info.converged
        @test isapprox(x, [sqrt(2), cbrt(3)]; rtol = 1e-6)
        @test length(info.krylov) >= info.iterations
    end

    # after a damped step a kept preconditioner's solves are held to the
    # reduction the solve after its rebuild reached: with an exact
    # preconditioner StaleBudget takes Always's damped steps (atan from 5
    # is damped until it nears its root), from fewer rebuilds
    dpt = [5.0, 1.2]
    dfj!(F, J, x) = (copyto!(dpt, x); isnothing(F) || (F .= [atan(x[1]), x[2]^3 - 3]); nothing)
    djvp!(y, v) = (y .= [v[1]/(1 + dpt[1]^2), 3*dpt[2]^2*v[2]])
    mutable struct DampedExactP <: JosephsonCircuits.AbstractPreconditioner
        jacobian::Any
        F::Any
    end
    JosephsonCircuits.updatepreconditioner!(pc::DampedExactP, x::AbstractVector) =
        (pc.F = lu(pc.jacobian(x)); pc)
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::DampedExactP,
        r::AbstractVector) = ldiv!(z, pc.F, r)
    dampedsolve(refresh) = JosephsonCircuits.nlsolvekrylov!(dfj!, djvp!,
        zeros(2), [5.0, 1.2],
        DampedExactP(x -> [1/(1 + x[1]^2) 0.0; 0.0 3x[2]^2], nothing),
        NewtonKrylov(refresh = refresh); atol = 1e-10)
    ia, ib = dampedsolve(Always()), dampedsolve(StaleBudget())
    damped = findlast(<(1), ia.alpha)
    @test ia.converged && ib.converged && damped > 2
    @test count(r -> r.refreshed && r.iteration <= damped, ib.krylov) <
        count(r -> r.refreshed && r.iteration <= damped, ia.krylov)
    # the residuals through the last damped step: the same path
    @test isapprox(ib.normresidual[1:damped+1], ia.normresidual[1:damped+1];
        rtol = 1e-10)

    # a kept preconditioner whose first solve after a rebuild cannot reach
    # that reduction within the budget is cut once, and the later damped
    # steps rebuild before their solve: beside atan from 5, eight equations
    # whose scales exp(c x1) move with x1 give a kept exact preconditioner
    # eight distinct eigenvalues to resolve
    cs = collect(range(0.1, 1.0; length = 8))
    spt = [5.0; fill(1.01, 8)]
    sjac(x) = [1/(1 + x[1]^2) zeros(1, 8);
        cs .* exp.(cs .* x[1]) .* (x[2:end] .- 1) Diagonal(exp.(cs .* x[1]))]
    sfj!(F, J, x) = (copyto!(spt, x); isnothing(F) ||
        (F .= [atan(x[1]); exp.(cs .* x[1]) .* (x[2:end] .- 1)]); nothing)
    sjvp!(y, v) = mul!(y, sjac(spt), v)
    sa, sb = (JosephsonCircuits.nlsolvekrylov!(sfj!, sjvp!, zeros(9),
        [5.0; fill(1.01, 8)], DampedExactP(sjac, nothing),
        NewtonKrylov(refresh = refresh); atol = 1e-10)
        for refresh in (Always(), StaleBudget()))
    @test sa.converged && sb.converged && count(<(1), sb.alpha) > 3
    # the cuts of a damped step's first kept solve after a rebuild
    firstcut(r) = r.role === :retry && sb.alpha[r.iteration-1] < 1 &&
        sb.krylov[findlast(k -> k.iteration == r.iteration - 1,
            sb.krylov)].refreshed
    @test count(firstcut, sb.krylov) == 1
    @test count(r -> r.refreshed, sb.krylov) < count(r -> r.refreshed, sa.krylov)

    # a residual whose norm is not finite, from an entry or from finite
    # entries whose norm overflows, scales no relative tolerance: the solve
    # ends at the start, not converged, before any linear solve
    for bad in (Inf, NaN, 1.5e308)
        info = JosephsonCircuits.nlsolvekrylov!((F, J, x) -> (isnothing(F) ||
                fill!(F, bad); nothing), jvp!, zeros(2), [1.0, 1.0],
            ExactP(zeros(2, 2), nothing); rtol = 1e-6)
        @test !info.converged
        @test info.reason === :nonfinite
        @test isempty(info.krylov)
    end

    # A rebuild forced by an escalation is never left to the budget: the
    # escalation drops the factorization, and a kept preconditioner would
    # apply nothing there. The preconditioner is the Jacobian scaled by
    # two, and the linear solver never converges and returns the half
    # Newton step, so every solve is a failure and the escalation fires;
    # once escalated the preconditioner is exact and the solver converges.
    mutable struct EscalatingP <: JosephsonCircuits.AbstractPreconditioner
        valid::Bool
        escalated::Bool
        refusals::Int
    end
    jac(x) = [2x[1] 0.0; 0.0 3x[2]^2]
    JosephsonCircuits.updatepreconditioner!(pc::EscalatingP, x::AbstractVector) =
        (pc.valid = true; pc)
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::EscalatingP,
        r::AbstractVector) = (pc.valid ||
            error("the preconditioner was applied after its escalation dropped the factorization");
        z .= (pc.escalated ? 1.0 : 0.5) .* (jac(xpt) \ r); z)
    JosephsonCircuits.escalatepreconditioner!(pc::EscalatingP) =
        pc.escalated ? false : pc.refusals < 1 ? (pc.refusals += 1; false) :
            (pc.escalated = true; pc.valid = false; true)
    struct HalfStepLS <: JosephsonCircuits.AbstractHBLinearSolver
        pc::EscalatingP
    end
    function JosephsonCircuits.hblinearsolve!(ls::HalfStepLS, deltax, jvp!, F,
            ws, Mop!; rtol, atol, maxrestarts, maxiterations = typemax(Int))
        ex = ls.pc.escalated
        deltax .= (ex ? 1.0 : 0.5) .* (jac(xpt) \ F)
        return (converged = ex, residual = ex ? 0.0 : norm(F), iterations = 1,
            cycles = 1, reason = ex ? :converged : :notconverged,
            precondtime = NaN)
    end
    for refresh in (StaleBudget(), Always())
        x = [1.0, 1.0]
        F = zeros(2)
        pc = EscalatingP(false, false, 0)
        info = JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, F, x, pc,
            NewtonKrylov(refresh = refresh, escalate = true,
                linearsolver = HalfStepLS(pc)); atol = 1e-10)
        @test info.converged
        @test pc.escalated
        @test isapprox(x, [sqrt(2), cbrt(3)]; rtol = 1e-6)
    end
    # an escalation on the step which meets the tolerance: the linear
    # solver returns the Newton step but reports failure once the residual
    # is small, so the factorization is dropped on the last step, and the
    # solve the verdict is taken from follows the rebuild at the point
    struct LateFailLS <: JosephsonCircuits.AbstractHBLinearSolver end
    function JosephsonCircuits.hblinearsolve!(::LateFailLS, deltax, jvp!, F,
            ws, Mop!; rtol, atol, maxrestarts, maxiterations = typemax(Int))
        deltax .= jac(xpt) \ F
        ok = norm(F) > 1e-4
        return (converged = ok, residual = 0.0, iterations = 1, cycles = 1,
            reason = ok ? :converged : :notconverged, precondtime = NaN)
    end
    for refresh in (StaleBudget(), Always())
        x = [1.0, 1.0]
        pc = EscalatingP(false, false, 1)
        info = JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, zeros(2), x, pc,
            NewtonKrylov(refresh = refresh, escalate = true,
                linearsolver = LateFailLS()); atol = 1e-10)
        @test info.converged
        @test info.krylov[end-1].escalated
        @test info.krylov[end].role === :accept && info.krylov[end].refreshed
        @test isapprox(x, [sqrt(2), cbrt(3)]; rtol = 1e-12)
    end

    # a wrapper forwards every hook it does not define to what it wraps,
    # escalation included, so wrapping never turns a hook off
    mutable struct CountingP <: JosephsonCircuits.AbstractPreconditioner
        stalls::Int
        escalated::Bool
    end
    JosephsonCircuits.updatepreconditioner!(pc::CountingP, ::AbstractVector) = pc
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::CountingP,
        r::AbstractVector) = copyto!(z, r)
    JosephsonCircuits.stalled!(pc::CountingP) = (pc.stalls += 1; true)
    JosephsonCircuits.escalatepreconditioner!(pc::CountingP) = (pc.escalated = true; true)
    JosephsonCircuits.preconditionerproducts(::CountingP) = 7
    struct PlainWrap{P} <: JosephsonCircuits.AbstractWrappedPreconditioner
        inner::P
    end
    JosephsonCircuits.innerpreconditioner(w::PlainWrap) = w.inner
    JosephsonCircuits.updatepreconditioner!(w::PlainWrap, x::AbstractVector) =
        (JosephsonCircuits.updatepreconditioner!(w.inner, x); w)
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, w::PlainWrap,
        r::AbstractVector) = JosephsonCircuits.applypreconditioner!(z, w.inner, r)
    inner = CountingP(0, false)
    w = PlainWrap(PlainWrap(inner))
    @test JosephsonCircuits.stalled!(w)
    @test inner.stalls == 1
    @test JosephsonCircuits.escalatepreconditioner!(w)
    @test inner.escalated
    @test JosephsonCircuits.preconditionerproducts(w) == 7
    @test !JosephsonCircuits.isexactpreconditioner(w)

    # A residual which creeps toward the tolerance is a stall, though the
    # budget would let it get there. Below 1e-5 the linear solver adds to
    # the Newton step a part five times its size which the Jacobian
    # rotates out of the residual's direction, at a loose forcing or at
    # every forcing: the line search then takes steps of about a
    # twenty-fifth and the residual creeps by two percent a step, as an
    # inaccurate preconditioner at the largest forcing makes it creep near
    # a false root. The rule stops the creep within the history it needs,
    # and its recovery's exact steps converge at once when they are
    # accurate, or the solve ends with the reason when they are not.
    struct SkewedLS <: JosephsonCircuits.AbstractHBLinearSolver
        always::Bool
    end
    function JosephsonCircuits.hblinearsolve!(ls::SkewedLS, deltax, jvp!, F,
            ws, Mop!; rtol, atol, maxrestarts)
        J = [2xpt[1] 0.0; 0.0 3xpt[2]^2]
        deltax .= J \ F
        norm(F) < 1e-5 && (ls.always || rtol > 1e-6) &&
            (deltax .+= 5 .* (J \ [-F[2], F[1]]))
        return (converged = true, residual = norm(F - J*deltax),
            iterations = 1, cycles = 1, reason = :converged)
    end
    W = JosephsonCircuits.STALLHISTORY
    for always in (false, true)
        x = [1.0, 1.0]
        info = JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, zeros(2), x,
            ExactP(zeros(2, 2), nothing), NewtonKrylov(escalate = false,
                linearsolver = SkewedLS(always),
                linesearch = Backtracking()); atol = 1e-8)
        @test info.iterations <= 2W
        @test any(k -> k.forcing == 1e-10, info.krylov)
        @test info.converged == !always
        @test info.reason === (always ? :progress : :converged)
        always || @test isapprox(x, [sqrt(2), cbrt(3)]; rtol = 1e-12)
    end

    # A residual which meets the tolerance at the floor of a valley, where
    # the Jacobian is singular, is not a root: F = [x1^2 + 1e-9, x2^3 - 3]
    # has none, and Newton comes down to 1.35e-9, below a tolerance of
    # 4e-9, halving x1 each step, a contraction of one half; the solve goes
    # on and ends not converged. The same system with a root, -2 in place
    # of 1e-9, converges at the same step as the residual test alone would
    # accept it, the fifth.
    for (e, root) in ((1e-9, false), (-2.0, true))
        valley!(F, J, x) = (copyto!(xpt, x);
            isnothing(F) || (F .= [x[1]^2 + e, x[2]^3 - 3]); nothing)
        x = [1.0, 1.0]
        info = JosephsonCircuits.nlsolvekrylov!(valley!, jvp!, zeros(2), x,
            ExactP(zeros(2, 2), nothing), NewtonKrylov(escalate = false);
            atol = 4e-9)
        @test info.converged == root
        root && @test info.iterations == 5
        root || @test minimum(info.normresidual) < 4e-9
    end

    # F = [exp(-x1), x2 - 1] has no root, and its residual falls below the
    # tolerance by 1/e a step with a contraction of one: refused there,
    # the solve ends on its progress rule rather than on its budget (with
    # no linear floor, so that the linear solves give steps however far
    # below the tolerance the residual falls), in one attempt
    mutable struct DecayP <: JosephsonCircuits.AbstractPreconditioner
        d::Vector{Float64}
    end
    JosephsonCircuits.updatepreconditioner!(pc::DecayP, x::AbstractVector) =
        (pc.d .= [-exp(-x[1]), 1.0]; pc)
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::DecayP,
        r::AbstractVector) = (z .= r ./ pc.d)
    decay!(F, J, x) = (copyto!(xpt, x);
        isnothing(F) || (F .= [exp(-x[1]), x[2] - 1]); nothing)
    decayjvp!(y, v) = (y .= [-exp(-xpt[1])*v[1], v[2]])
    info = JosephsonCircuits.nlsolvekrylov!(decay!, decayjvp!, zeros(2),
        [0.0, 0.0], DecayP(ones(2)), NewtonKrylov(escalate = false,
            linesearch = Backtracking());
        atol = 1e-8, iterations = 200, linearfloor = 0.0)
    @test !info.converged
    @test info.reason === :progress
    @test info.iterations < 200

    # linear solves which stagnate, each spending its whole budget, against
    # a preconditioner which cannot change and whose own solve takes a
    # twentieth of the residual off: the second such step ends the solve,
    # where the progress rule, which sees a steady rate, would leave it to
    # the work budget
    struct WeakP <: JosephsonCircuits.AbstractPreconditioner end
    JosephsonCircuits.updatepreconditioner!(pc::WeakP, x::AbstractVector) = pc
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, ::WeakP,
        r::AbstractVector) = (z .= r ./ 20)
    struct StagnantLS <: JosephsonCircuits.AbstractHBLinearSolver end
    function JosephsonCircuits.hblinearsolve!(::StagnantLS, deltax, jvp!, F,
            ws, Mop!; rtol, atol, maxrestarts)
        fill!(deltax, 0)
        n = JosephsonCircuits.restartlength(GMRES())
        return (converged = false, residual = norm(F),
            iterations = n*(maxrestarts + 1), cycles = maxrestarts + 1,
            reason = :iterationlimit, precondtime = NaN)
    end
    shift!(F, J, x) = (copyto!(xpt, x); isnothing(F) || (F .= x .- 1); nothing)
    shiftjvp!(y, v) = copyto!(y, v)
    info = JosephsonCircuits.nlsolvekrylov!(shift!, shiftjvp!, zeros(2),
        zeros(2), WeakP(), NewtonKrylov(linearsolver = StagnantLS());
        atol = 1e-8, iterations = 100)
    @test info.reason === :stagnation
    @test info.iterations == 2
    @test info.normresidual[end] < info.normresidual[1]
    # the warning says which of the three cases held: the escalation
    # refused (WeakP's hook refuses every request), turned off, or nothing
    # left to grow, the preconditioner exact
    @test occursin("refused", JosephsonCircuits.stallmessage(info))
    info = JosephsonCircuits.nlsolvekrylov!(shift!, shiftjvp!, zeros(2),
        zeros(2), WeakP(), NewtonKrylov(linearsolver = StagnantLS(),
            escalate = false); atol = 1e-8, iterations = 100)
    @test info.reason === :stagnation
    @test occursin("turned off", JosephsonCircuits.stallmessage(info))
    # a large first step, a crawl at loose forcing, and exact steps at three
    # Arnoldi steps each whose reduction grows by half a step: the crawl the
    # exact steps speed up converges, however slow per unit of work against
    # the first step
    struct CrawlLS <: JosephsonCircuits.AbstractHBLinearSolver
        calls::Base.RefValue{Int}
        fraction::Base.RefValue{Float64}
    end
    function JosephsonCircuits.hblinearsolve!(ls::CrawlLS, deltax, jvp!, F,
            ws, Mop!; rtol, atol, maxrestarts)
        ls.calls[] += 1
        exact = rtol < 1e-6
        exact && (ls.fraction[] = min(1.5*ls.fraction[], 1.0))
        deltax .= (ls.calls[] == 1 ? 0.9 : exact ? ls.fraction[] : 0.01) .* F
        return (converged = true, residual = rtol*norm(F),
            iterations = exact ? 3 : 1, cycles = 1, reason = :converged,
            precondtime = NaN)
    end
    info = JosephsonCircuits.nlsolvekrylov!(shift!, shiftjvp!, zeros(2),
        zeros(2), WeakP(), NewtonKrylov(linearsolver = CrawlLS(Ref(0),
            Ref(0.005/1.5)), escalate = false); atol = 1e-8, iterations = 100)
    @test info.reason === :converged
    # linear solves which give a poor step (a hundredth of the Newton step)
    # at one Arnoldi step while the forcing is loose and the same step at a
    # whole budget once the steps are exact: the progress rule's recovery
    # finds no faster progress per unit of work, and the work after it ends
    # the solve once it reaches the work before it, not twenty steps later
    struct CostlyLS <: JosephsonCircuits.AbstractHBLinearSolver end
    function JosephsonCircuits.hblinearsolve!(::CostlyLS, deltax, jvp!, F,
            ws, Mop!; rtol, atol, maxrestarts)
        deltax .= 0.01 .* F
        return (converged = true, residual = rtol*norm(F),
            iterations = rtol < 1e-6 ? 200 : 1, cycles = 1,
            reason = :converged, precondtime = NaN)
    end
    info = JosephsonCircuits.nlsolvekrylov!(shift!, shiftjvp!, zeros(2),
        zeros(2), WeakP(), NewtonKrylov(linearsolver = CostlyLS(),
            escalate = false, linesearch = Backtracking());
        atol = 1e-8, iterations = 100)
    @test info.reason === :progress
    recovery = findfirst(k -> k.iterations > 1, info.krylov)
    @test !isnothing(recovery) && info.iterations <= info.krylov[recovery].iteration + 1
    # the growth recovery against a stub whose factors grew or did not: it
    # fires at the first rebuild after a damped step (linear solves which
    # overshoot the Newton step threefold), before its solve, and not in a
    # solve of full steps. A growth bound leaves the factors which did not
    # grow alone; by default there is none
    struct GrownP <: JosephsonCircuits.AbstractPreconditioner
        peak::Float64
        fired::Base.RefValue{Bool}
    end
    JosephsonCircuits.updatepreconditioner!(pc::GrownP, x::AbstractVector) = pc
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, ::GrownP,
        r::AbstractVector) = (z .= r)
    function JosephsonCircuits.growthrecovery!(pc::GrownP; growth, shift)
        (pc.peak*eps(Float32) > growth && !pc.fired[]) || return false
        pc.fired[] = true
        return true
    end
    cubic!(F, J, x) = (copyto!(xpt, x);
        isnothing(F) || (F .= x .+ x.^3 .- 2); nothing)
    cubicjvp!(y, v) = (y .= (1 .+ 3 .* xpt.^2) .* v)
    struct OvershootLS <: JosephsonCircuits.AbstractHBLinearSolver end
    JosephsonCircuits.hblinearsolve!(::OvershootLS, deltax, jvp!, F, ws, Mop!;
        rtol, atol, maxrestarts) = (deltax .= 3 .* F ./ (1 .+ 3 .* xpt.^2);
        (converged = true, residual = 0.0, iterations = 1, cycles = 1,
        reason = :converged, precondtime = NaN))
    # under the merit's fit, which damps step after step: the residual
    # model, whose defect is the product's, is exact on the cubic and lands
    # its first overshoot on the root, leaving no rebuild after it
    function triggered(ls, peak; f! = shift!, jvp! = shiftjvp!, kwargs...)
        pc = GrownP(peak, Ref(false))
        JosephsonCircuits.nlsolvekrylov!(f!, jvp!, zeros(2), zeros(2), pc,
            NewtonKrylov(linearsolver = ls, escalate = false,
                linesearch = Backtracking(model = :merit)); atol = 1e-8,
            iterations = 50, kwargs...)
        return pc.fired[]
    end
    grown, small, bound = 1e6, 1.0, sqrt(eps(Float32))
    @test !triggered(GMRES(), grown)
    @test triggered(OvershootLS(), grown; f! = cubic!, jvp! = cubicjvp!)
    @test triggered(OvershootLS(), small; f! = cubic!, jvp! = cubicjvp!)
    @test !triggered(OvershootLS(), small; f! = cubic!, jvp! = cubicjvp!,
        recoverygrowth = bound)
    struct ExactWeakP <: JosephsonCircuits.AbstractPreconditioner end
    JosephsonCircuits.updatepreconditioner!(pc::ExactWeakP, x::AbstractVector) = pc
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, ::ExactWeakP,
        r::AbstractVector) = (z .= r ./ 20)
    JosephsonCircuits.isexactpreconditioner(::ExactWeakP) = true
    info = JosephsonCircuits.nlsolvekrylov!(shift!, shiftjvp!, zeros(2),
        zeros(2), ExactWeakP(), NewtonKrylov(linearsolver = StagnantLS());
        atol = 1e-8, iterations = 100)
    @test info.reason === :stagnation
    @test occursin("exact", JosephsonCircuits.stallmessage(info))

    # A run of stuck steps which reaches the tolerance within the budget
    # goes on (the reproduction of review A, finding 2): restarted GMRES of
    # restart length one takes four percent off the residual of a scaled
    # rotation, condition number one, a step. With a preconditioner which
    # stays the identity the solve comes down linearly to the tolerance,
    # as the closed form root confirms, and goes on below it, its linear
    # solves leaving too much of the residual to show a point a root; one
    # which rebuilds to the exact inverse once the iterate passes a
    # threshold converges at the step after that rebuild
    c = 0.96
    Arot = [1 - c^2 -c*sqrt(1 - c^2); c*sqrt(1 - c^2) 1 - c^2]
    rot!(F, J, x) = (isnothing(F) || (mul!(F, Arot, x); F[1] -= 1); nothing)
    rotjvp!(y, v) = mul!(y, Arot, v)
    mutable struct ThresholdP <: JosephsonCircuits.AbstractPreconditioner
        exact::Bool
        identity::Bool
    end
    JosephsonCircuits.updatepreconditioner!(pc::ThresholdP, x::AbstractVector) =
        (pc.exact = !pc.identity && norm(x) > 1.5; pc)
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::ThresholdP,
        r::AbstractVector) = pc.exact ? ldiv!(z, lu(Arot), r) : copyto!(z, r)
    for (identity, contraction, steps) in ((true, 2.0, 170), (false, 0.25, 3))
        x = zeros(2)
        info = JosephsonCircuits.nlsolvekrylov!(rot!, rotjvp!, zeros(2), x,
            ThresholdP(false, identity), NewtonKrylov(refresh = Always(),
                linearsolver = GMRES(restart = 1, maxrestarts = 1));
            iterations = 200, atol = 1e-3, maxcontraction = contraction)
        @test info.converged == !identity
        @test identity ? info.iterations > steps && info.reason !== :stagnation :
            info.iterations == steps
        @test norm(Arot*x - [1, 0]) <= 1e-3
    end

    # A step the descent rescue replaced is the rescue's own and is not
    # stuck: the first solve of every step stagnates and leaves an ascent
    # direction, and the rescue's takes a twentieth off. The steady creep
    # ends on the progress rule, as any slow solve's does, and not as
    # stagnated
    struct AscentP <: JosephsonCircuits.AbstractPreconditioner end
    JosephsonCircuits.updatepreconditioner!(pc::AscentP, x::AbstractVector) = pc
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, ::AscentP,
        r::AbstractVector) = (z .= .-r ./ 20)
    mutable struct AlternatingLS <: JosephsonCircuits.AbstractHBLinearSolver
        calls::Int
    end
    function JosephsonCircuits.hblinearsolve!(ls::AlternatingLS, deltax, jvp!,
            F, ws, Mop!; rtol, atol, maxrestarts)
        ls.calls += 1
        isodd(ls.calls) && (fill!(deltax, 0); return (converged = false,
            residual = norm(F), iterations = 1, cycles = 1,
            reason = :iterationlimit, precondtime = NaN))
        deltax .= F ./ 20
        return (converged = true, residual = 0.95*norm(F), iterations = 1,
            cycles = 1, reason = :converged, precondtime = NaN)
    end
    info = JosephsonCircuits.nlsolvekrylov!(shift!, shiftjvp!, zeros(2),
        zeros(2), AscentP(), NewtonKrylov(linearsolver = AlternatingLS(0));
        atol = 1e-8, iterations = 100)
    @test any(k -> k.role === :rescue, info.krylov)
    @test info.reason === :progress

    # A step which meets the tolerance only as well as its forcing allows
    # can be refused at a true root: F = A*x with A = diag(1, 1e-4), and a
    # linear solver which leaves its residual, `max(rtol*norm(F), atol)`,
    # along the stiff direction, as GMRES does. From a residual of 1.2e-8
    # the first step, at the starting forcing 0.3, meets the tolerance with
    # a contraction of one; the next, held to the floor of 1e-9, still
    # contracts by 0.38, and below the floor the solver gives no step. The
    # steps after a refusal are exact, and the second converges.
    stiff = [1.0, 1e-4]
    mutable struct DiagP <: JosephsonCircuits.AbstractPreconditioner
        d::Vector{Float64}
    end
    JosephsonCircuits.updatepreconditioner!(pc::DiagP, x::AbstractVector) = pc
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::DiagP,
        r::AbstractVector) = (z .= r ./ pc.d)
    struct ForcedLS <: JosephsonCircuits.AbstractHBLinearSolver end
    function JosephsonCircuits.hblinearsolve!(::ForcedLS, deltax, jvp!, F,
            ws, Mop!; rtol, atol, maxrestarts)
        t = min(max(rtol*norm(F), atol), norm(F))
        deltax .= (F .- [0.0, t]) ./ stiff
        return (converged = true, residual = t, iterations = 1, cycles = 1,
            reason = :converged, precondtime = NaN)
    end
    linear!(F, J, x) = (isnothing(F) || (F .= stiff .* x); nothing)
    linearjvp!(y, v) = (y .= stiff .* v)
    info = JosephsonCircuits.nlsolvekrylov!(linear!, linearjvp!, zeros(2),
        [1.2e-8, 0.0], DiagP(stiff),
        NewtonKrylov(escalate = false, linearsolver = ForcedLS());
        atol = 1e-8)
    @test info.converged
    @test info.iterations == 2

    # the objects validate their own options
    @test_throws ArgumentError Staged(maxattempts = 0)
    @test_throws ArgumentError Staged(smin = 0.0)
    @test_throws ArgumentError Staged(s0 = 0.1, smin = 0.5)
    @test_throws ArgumentError Staged(interioriterations = 0)
    @test_throws ArgumentError GMRES(restart = 0)
    @test_throws ArgumentError GMRES(maxrestarts = 0)
    @test_throws ArgumentError GMRES(400, 0)
    @test_throws ArgumentError NewtonKrylov(linearsolver = 1)
    # the residual's transforms take single and double precision only
    for precision in (Float16, BigFloat)
        @test_throws ArgumentError NewtonKrylov(; precision)
    end
    @test_throws TypeError NewtonKrylov(refresh = :always)
    @test_throws ArgumentError Staged(grids = [(0,), (8,)])
    # and the loop its tolerances and the forcing sequence it is handed
    @test_throws ArgumentError JosephsonCircuits.nlsolvekrylov!(fj!, jvp!,
        zeros(2), [1.0, 1.0], ExactP(zeros(2, 2), nothing); rtol = NaN)
    @test_throws ArgumentError JosephsonCircuits.nlsolvekrylov!(fj!, jvp!,
        zeros(2), [1.0, 1.0], ExactP(zeros(2, 2), nothing); forcingmax = 1.0)
end

@testset "a single precision iteration is asked for what it can measure" begin
    # The first point below the tolerance of this single precision problem
    # is refused as a root, its contraction being the inexactness of the
    # step (Theta about 1.06, four times the quarter it is held to), and
    # the linear solve after it is exact: at the smallest forcing single
    # precision measures, which it reaches, rather than at the double
    # precision one, where it stagnates and asks for an escalation. The
    # root is known: the right hand side is made from it.
    mutable struct UnitP <: JosephsonCircuits.AbstractPreconditioner
        asked::Int
    end
    JosephsonCircuits.updatepreconditioner!(pc::UnitP, ::AbstractVector) = pc
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, ::UnitP,
        r::AbstractVector) = copyto!(z, r)
    JosephsonCircuits.escalatepreconditioner!(pc::UnitP) = (pc.asked += 1; false)
    n = 10
    rng = MersenneTwister(1)
    Q1 = Matrix(qr(randn(rng, n, n)).Q); Q2 = Matrix(qr(randn(rng, n, n)).Q)
    A = Float32.(10 .* Q1*Diagonal(exp10.(range(0, -1, n)))*Q2')
    root = Float32.(0.5 .* randn(rng, n))
    b = A*root .+ 0.1f0 .* root.^3
    d = randn(MersenneTwister(2), Float32, n)
    x = root .+ Float32(1.5e-4/norm((A + Diagonal(0.3f0 .* root.^2))*d)) .* d
    xpt = copy(x)
    cubic!(F, J, y) = (copyto!(xpt, y);
        isnothing(F) || (F .= A*y .+ 0.1f0 .* y.^3 .- b); nothing)
    cubicjvp!(y, v) = (y .= A*v .+ 0.3f0 .* xpt.^2 .* v)
    pc = UnitP(0)
    info = JosephsonCircuits.nlsolvekrylov!(cubic!, cubicjvp!,
        zeros(Float32, n), x, pc, NewtonKrylov(); atol = 1e-4)
    @test info.converged
    @test info.iterations == 2
    @test all(k -> k.reason === :converged, info.krylov)
    @test pc.asked == 0
    @test norm(x - root) <= 1e-4*norm(root)
end

@testset "a single precision solve at the default tolerance" begin
    # the rounding floor the tolerance is raised to is that of the
    # precision the residual is evaluated in, so a single precision solve
    # stops where single precision does, above the default tolerance which
    # a double precision solve reaches, at the double precision solve's
    # point to what single precision holds
    circuit, defs = testjpacircuit()
    wp = (2*pi*4.75001e9,)
    src = [(mode = (1,), port = 1, current = 0.00565e-6)]
    ref = hbnlsolve(wp, (8,), src, circuit, defs; keyedarrays = false,
        rtol = 1e-12)
    single = hbnlsolve(wp, (8,), src, circuit, defs; keyedarrays = false,
        method = NewtonKrylov(precision = Float32))
    @test single.solverinfo.converged
    @test single.solverinfo.stages[end].iterations < 10
    @test single.solverinfo.finalresidual > 1e-8
    @test isapprox(single.nodeflux, ref.nodeflux; rtol = 1e-3)
end

# The direct current block is held in Float64 whatever precision the
# periodic solve runs in, because it is small, exactly solved, and the
# worst conditioned part of the problem. A single precision solve is then
# as accurate as single precision allows, and needs a tolerance it can
# meet: the default is absolute and sized for double precision.
@testset "a single precision solve carries the direct current block" begin
    c = Circuit(
        [:p1 => Port(1; Z0 = 50.0), :c1 => Capacitor(1.0e-12)],
        [[(:p1,1),(:c1,1)], [(:p1,2),(:c1,2), Ground]])
    src = [(mode=(0,), port=1, current=1e-6),
           (mode=(1,), port=1, current=1e-6)]
    go(P; kw...) = hbnlsolve((2*pi*5e9,), (4,), src, c, Dict{Any,Any}();
        keyedarrays = false, dc = true, odd = true, even = true,
        method = NewtonKrylov(precision = P), kw...)

    a = go(Float64)
    b = go(Float32; rtol = 1e-6)
    @test a.solverinfo.converged
    @test b.solverinfo.converged
    # the same answer, to what single precision can hold
    @test isapprox(only(a.dcnodevoltage), only(b.dcnodevoltage);
        rtol = 1e-6)
    # and it stops where single precision runs out rather than at the
    # tolerance it was handed: `rtol` would accept a relative residual
    # of 1e-6 and the arithmetic reaches a few times `eps(Float32)`, so
    # the bound sits between them rather than at one ulp, which a
    # residual summed over the modes does not land on exactly
    r = b.solverinfo.finalresidual/b.solverinfo.initialresidual
    @test r <= 4*eps(Float32)
end

@testset "the accepted point takes the correction which accepted it" begin
    # a pumped resonator of quality factor 3e5, whose state is that much
    # more sensitive than its residual, at the default tolerance against a
    # tight solve
    L, C, Cc, Z0 = 0.8e-9, 0.9e-12, 1.2e-15, 50.0
    w0 = 1/sqrt(L*(C + Cc))
    Q = (C + Cc)/(w0*Cc^2*Z0)
    w = w0*(1 - 0.8/Q)
    c = Circuit([(:p1, 1, 0, Port(1; Z0)), (:cc, 1, 2, Capacitor(Cc)),
        (:j1, 2, 0, JosephsonJunction(L)), (:c1, 2, 0, Capacitor(C))])
    src = [(mode = (1,), port = 1,
        current = 2/sqrt(Q)*JosephsonCircuits.phi0*w^2*Cc)]
    for method in (NewtonKrylov(), Newton())
        out, tight = (hbnlsolve((w,), (2,), src, c; keyedarrays = false, method,
            rtol) for rtol in (1e-8, 1e-14))
        @test out.solverinfo.converged
        @test isapprox(out.nodeflux, tight.nodeflux; rtol = 3e-4)
    end
end

@testset "every solve ends with a reason" begin
    circuit, defs = testchaincircuit()
    wp = 2*pi*4.75e9
    src = [(mode=(1,), port=1, current=0.3e-6)]
    ok = hbnlsolve((wp,), (8,), src, circuit, defs)
    @test ok.solverinfo.converged
    @test ok.solverinfo.stages[end].reason == :converged
    for m in (NewtonKrylov(), Newton())
        spent = @test_logs (:warn,) match_mode=:any hbnlsolve(
            (wp,), (8,), src, circuit, defs; iterations = 1, method = m)
        @test !spent.solverinfo.converged
        @test spent.solverinfo.stages[end].reason == :iterations
    end
    # a work budget of two Arnoldi steps, one restart length per Newton
    # step, which a block diagonal preconditioner on a longer chain spends
    # within its first two linear solves
    long, _ = testchaincircuit(12)
    work = @test_logs (:warn,) hbnlsolve((2*pi*8e9,), (8,),
        [(mode=(1,), port=1, current=3.2e-6)], long, defs; iterations = 2,
        method = NewtonKrylov(preconditioner = BlockDiagonal(),
            escalate = false,
            linearsolver = GMRES(restart = 1, maxrestarts = 20)))
    @test !work.solverinfo.converged
    @test work.solverinfo.stages[end].reason === :work
    # a drive far beyond the self oscillation threshold has no operating
    # point the direct solvers can reach: they stop and say so, well within
    # their budgets, rather than spending them
    hard = [(mode=(1,), port=1, current=60e-6)]
    for m in (NewtonKrylov(preconditioner = BlockDiagonal(), escalate = false),
            NewtonKrylov(), Newton())
        r = @test_logs (:warn,) match_mode=:any hbnlsolve(
            (wp,), (8,), hard, circuit, defs; iterations = 400, method = m)
        @test !r.solverinfo.converged
        @test r.solverinfo.stages[end].reason in (:linesearch, :progress, :work)
        @test r.solverinfo.stages[end].iterations < 400
        # the direct loop judges its creep against the steps left too, so
        # it ends within a few stall windows rather than near its budget
        m isa Newton &&
            @test r.solverinfo.stages[end].iterations < 100
    end
end

@testset "a step with no decrease is retried only when a rebuild can change it" begin
    # with no backtrack the first full step of a strong drive raises the
    # merit; the full Jacobian, rebuilt at that point, is exact, so a retry
    # from it would repeat the step, and the solve ends after one search
    circuit, defs = testjpacircuit()
    r = @test_logs (:warn,) match_mode = :any hbnlsolve((2*pi*5e9,), (8,),
        [(mode = (1,), port = 1, current = 2e-6)], circuit, defs;
        method = NewtonKrylov(linesearch = Backtracking(maxbacktracks = 0)))
    st = r.solverinfo.stages[end]
    @test st.reason === :linesearch
    @test count(iszero, st.alpha) == 1
    # under the block diagonal a strong drive of the chain makes the second
    # step's linear solve slow, which the block diagonal does not take in:
    # rebuilt at that point it is the same operator, and the step with no
    # decrease is not retried either
    chain, chaindefs = testchaincircuit()
    r = @test_logs (:warn,) match_mode = :any hbnlsolve((2*pi*4.75e9,), (8,),
        [(mode = (1,), port = 1, current = 6e-6)], chain, chaindefs;
        method = NewtonKrylov(preconditioner = BlockDiagonal(),
            escalate = false, linesearch = Backtracking(maxbacktracks = 0)))
    st = r.solverinfo.stages[end]
    @test st.reason === :linesearch
    @test count(iszero, st.alpha) == 1
end

@testset "a Fallback runs its second method after a stall with a damped step" begin
    # the default: the cubic residual model's search, then the merit's; a
    # Fallback's primary is a plain method, its fallback may chain further
    # attempts, and a continuation's stages are plain methods
    d = JosephsonCircuits.DEFAULTMETHOD
    @test d isa Fallback && d.primary.linesearch.model === :residual
    @test d.fallback == NewtonKrylov(linesearch = Backtracking(model = :merit))
    @test_throws ArgumentError Fallback(d, NewtonKrylov())
    @test_throws ArgumentError Staged(inner = d)
    # the rule: a stall of the line search or of the progress after a
    # damped step, with steps left; a stall with full steps only would be
    # retraced, and another ending is the outcome
    record(alpha, reason) = JosephsonCircuits.SolverInfo(
        JosephsonCircuits.AbstractStageInfo[JosephsonCircuits.IterationInfo(
            false, length(alpha), ones(length(alpha) + 1), alpha,
            zeros(Int, length(alpha)), JosephsonCircuits.KrylovSolveInfo[],
            reason)], 1.0, 1.0, false, NaN, 1e-8, 0.0, Float64)
    falls(alpha, reason; n = 100) =
        JosephsonCircuits.fallsback(record(alpha, reason), n)
    @test falls([1.0, 0.5, 1.0], :progress) && falls([1.0, 0.0], :linesearch)
    @test !falls([1.0, 1.0, 1.0], :progress)
    @test !falls([1.0, 0.5], :iterations) && !falls([1.0, 0.5], :stagnation)
    @test !falls([1.0, 0.5], :progress; n = 2)
    # with no backtrack the first full step of a strong drive of the JPA
    # raises the merit and the solve stalls; the fallback, the merit's
    # search, and a continuation solve from the start point, as they solve
    # from there alone
    circuit, defs = testjpacircuit()
    solve(m, n = 1000; c = circuit, d = defs, current = 2e-6,
        w = (2*pi*5e9,)) = hbnlsolve(w, (8,),
        [(mode = (1,), port = 1, current)], c, d; method = m,
        keyedarrays = false, iterations = n)
    nobacktracks = NewtonKrylov(linesearch = Backtracking(maxbacktracks = 0))
    merit = NewtonKrylov(linesearch = Backtracking(model = :merit))
    stalled = only((@test_logs (:warn,) solve(nobacktracks)).solverinfo.stages)
    @test stalled.reason === :linesearch && stalled.alpha == [0]
    both = solve(Fallback(nobacktracks, merit))
    fresh = solve(merit, 1000 - stalled.iterations)
    @test both.solverinfo.converged && both.nodeflux == fresh.nodeflux
    @test both.solverinfo.stages[1].normresidual == stalled.normresidual
    @test both.solverinfo.stages[2].normresidual ==
        only(fresh.solverinfo.stages).normresidual
    # a chain: the second attempt stalls as the first did, and the third
    # solves from the start point within the steps the two left
    chained = solve(Fallback(nobacktracks, Fallback(nobacktracks, merit)))
    third = solve(merit, 1000 - 2stalled.iterations)
    @test chained.solverinfo.converged && chained.nodeflux == third.nodeflux
    @test [s.normresidual for s in chained.solverinfo.stages] ==
        [stalled.normresidual, stalled.normresidual,
            only(third.solverinfo.stages).normresidual]
    staged = solve(Fallback(nobacktracks, Staged()))
    @test staged.solverinfo.converged
    @test staged.solverinfo.stages[1].alpha == stalled.alpha
    @test all(s -> s isa JosephsonCircuits.StagedStageInfo,
        staged.solverinfo.stages[2:end])
    @test isapprox(staged.nodeflux, fresh.nodeflux; rtol = 1e-8)
    # past the chain's pump limit both fail: the solve warns once, with the
    # primary's message, which says why it stalled
    chain, chaindefs = testchaincircuit()
    chainsolve(m) = solve(m; c = chain, d = chaindefs, current = 5e-6,
        w = (2*pi*4.75e9,))
    messages(m) = [l.message for l in
        Test.collect_test_logs(() -> chainsolve(m))[1]]
    alone = messages(nobacktracks)
    @test length(alone) == 1
    @test messages(Fallback(nobacktracks, merit)) == alone != messages(merit)
    @test messages(Fallback(nobacktracks, Fallback(merit, merit))) == alone
    # an attempt which throws is the outcome, and its messages reach the
    # caller before the error, the primary's as the fallback's
    broken = JosephsonCircuits.ExternalSolver() do prob, u0
        @warn "a diagnostic of the failing solver"
        error("the external solver failed")
    end
    for m in (Fallback(broken, merit), Fallback(nobacktracks, broken))
        @test_logs (:warn,) match_mode = :any @test_throws ErrorException solve(m)
    end
end

@testset "the host iteration runs with one BLAS thread, its rebuilds with the session's" begin
    # a linear system and its exact preconditioner, which record the BLAS
    # threads they see, the rebuild failing when asked to
    mutable struct ThreadsP <: JosephsonCircuits.AbstractPreconditioner
        update::Vector{Int}
        apply::Vector{Int}
        fail::Bool
    end
    function JosephsonCircuits.updatepreconditioner!(pc::ThreadsP, ::AbstractVector)
        push!(pc.update, BLAS.get_num_threads())
        pc.fail && throw(SingularException(1))
        return pc
    end
    JosephsonCircuits.applypreconditioner!(z::AbstractVector, pc::ThreadsP,
        r::AbstractVector) = (push!(pc.apply, BLAS.get_num_threads()); z .= r ./ 2)
    fj!(F, J, x) = (isnothing(F) || (F .= 2 .* x .- 1); nothing)
    jvp!(y, v) = (y .= 2 .* v)
    solve(pc, n = JosephsonCircuits.HOSTBLASROWS, x = zeros(n)) =
        JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, zeros(n), x, pc,
            NewtonKrylov(refresh = Always()); atol = 1e-12)
    session = BLAS.get_num_threads()
    try
        BLAS.set_num_threads(2)
        n = BLAS.get_num_threads()
        pc = ThreadsP(Int[], Int[], false)
        @test solve(pc).converged
        @test !isempty(pc.update) && all(==(n), pc.update)
        @test !isempty(pc.apply) && all(==(1), pc.apply)
        @test BLAS.get_num_threads() == n
        # a view of a host vector is on the host too
        rows = JosephsonCircuits.HOSTBLASROWS
        pc = ThreadsP(Int[], Int[], false)
        @test solve(pc, rows, view(zeros(2rows), 1:2:2rows)).converged
        @test !isempty(pc.apply) && all(==(1), pc.apply)
        @test !isempty(pc.update) && all(==(n), pc.update)
        @test BLAS.get_num_threads() == n
        # under a sweep's hold of one thread the rebuilds keep it
        pc = ThreadsP(Int[], Int[], false)
        @test JosephsonCircuits.withoneblasthread(() -> solve(pc)).converged
        @test all(==(1), pc.update)
        @test BLAS.get_num_threads() == n
        # a system below HOSTBLASROWS unknowns is solved at the setting it
        # finds, the session's or a sweep's hold
        pc = ThreadsP(Int[], Int[], false)
        @test solve(pc, JosephsonCircuits.HOSTBLASROWS - 1).converged
        @test !isempty(pc.update) && all(==(n), pc.update)
        @test !isempty(pc.apply) && all(==(n), pc.apply)
        pc = ThreadsP(Int[], Int[], false)
        @test JosephsonCircuits.withoneblasthread(() ->
            solve(pc, JosephsonCircuits.HOSTBLASROWS - 1)).converged
        @test all(==(1), pc.update) && all(==(1), pc.apply)
        @test BLAS.get_num_threads() == n
        # a rebuild that throws leaves the session's setting
        @test_throws SingularException solve(ThreadsP(Int[], Int[], true))
        @test BLAS.get_num_threads() == n
    finally
        BLAS.set_num_threads(session)
    end
end

@testset "an unlimited budget stays unlimited" begin
    # `typemax(Int)` steps and an unlimited stale allowance solve as a
    # finite budget does, without a bound that wraps
    circuit, defs = testjpacircuit()
    solve(m, n) = only(hbnlsolve((2*pi*5e9,), (8,),
        [(mode = (1,), port = 1, current = 1e-6)], circuit, defs; method = m,
        iterations = n, keyedarrays = false).solverinfo.stages)
    ref = solve(NewtonKrylov(), 100)
    @test ref.reason === :converged && ref.iterations >= 2
    @test solve(NewtonKrylov(), typemax(Int)).normresidual == ref.normresidual
    stale = solve(NewtonKrylov(refresh = StaleBudget(steps = typemax(Int),
        rebuildsolves = 0)), 100)
    @test stale.reason === :converged
end

@testset "the linear solves stay within the Arnoldi budget" begin
    # a block diagonal preconditioner, one Arnoldi step per restart and two
    # Newton steps: two Arnoldi steps in all, from every start
    long, defs = testchaincircuit(12)
    wp = (2*pi*8e9,)
    m = NewtonKrylov(preconditioner = BlockDiagonal(), escalate = false,
        linearsolver = GMRES(restart = 1, maxrestarts = 20))
    seed = hbnlsolve(wp, (8,), [(mode = (1,), port = 1, current = 1e-6)],
        long, defs; keyedarrays = false)
    for a in (0.0, 2.0, 8.0)
        s = hbnlsolve(wp, (8,), [(mode = (1,), port = 1, current = 3.2e-6)],
            long, defs; keyedarrays = false, warnnotconverged = false,
            x0 = a .* vec(seed.nodeflux), iterations = 2, method = m)
        st = only(s.solverinfo.stages)
        @test st.reason === :work
        @test sum(k -> k.iterations, st.krylov) <= 2
    end
end

# a GMRES which records the relative tolerance each solve is asked for
struct TracedGMRES <: JosephsonCircuits.AbstractHBLinearSolver
    tolerances::Vector{Float64}
end
function JosephsonCircuits.hblinearsolve!(s::TracedGMRES, dx, J, F, ws, pc;
        rtol, kwargs...)
    push!(s.tolerances, rtol)
    return JosephsonCircuits.hblinearsolve!(GMRES(), dx, J, F, ws, pc; rtol,
        kwargs...)
end
# the diagonal preconditioner of that system
mutable struct DiagonalPC <: JosephsonCircuits.AbstractPreconditioner
    d::Vector{Float64}
end
JosephsonCircuits.updatepreconditioner!(p::DiagonalPC, x::AbstractVector) =
    (p.d .= [1/(1 + x[1]^2), 3x[2]^2]; p)
JosephsonCircuits.applypreconditioner!(z::AbstractVector, p::DiagonalPC,
    b::AbstractVector) = (z .= b ./ p.d)

@testset "a solve records the tolerance its linear solves are asked for" begin
    # atan(x1) = 0, x2^3 = 3 under `StaleBudget`: the kept preconditioner's
    # solves after a damped step are asked for the reduction its rebuild
    # reached, and record it
    x = [5.0, 1.2]
    at = copy(x)
    fj!(F, J, x) = (copyto!(at, x); F === nothing ||
        (F .= [atan(x[1]), x[2]^3 - 3]))
    jvp!(out, v) = (out .= [v[1]/(1 + at[1]^2), 3at[2]^2*v[2]])
    ls = TracedGMRES(Float64[])
    info = JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, zeros(2), x,
        DiagonalPC(ones(2)), NewtonKrylov(refresh = StaleBudget(),
        linearsolver = ls); atol = 1e-10)
    @test info.converged
    @test [k.forcing for k in info.krylov] == ls.tolerances
end

# a linear solver which returns a fifth of the right hand side, the
# inexact step of F(x) = 1 + x - 275x^3 at zero: reporting its explicit
# residual, omitting it, or stagnating, so that the preconditioner, a
# division by five, gives the same step
struct FifthLS <: JosephsonCircuits.AbstractHBLinearSolver
    mode::Symbol
end
function JosephsonCircuits.hblinearsolve!(ls::FifthLS, deltax, jvp!, F, ws,
        Mop!; rtol, atol, maxrestarts, kwargs...)
    deltax .= F ./ 5
    Jd = similar(F); mul!(Jd, jvp!, deltax)
    w = F .- Jd
    ls.mode === :stagnated && return (converged = false, residual = norm(F),
        iterations = 1, cycles = 1, reason = :notconverged)
    out = (converged = true, residual = norm(w), iterations = 1, cycles = 1,
        reason = :converged)
    return ls.mode === :reported ? merge(out, (residualvector = w,)) : out
end
struct FifthPC <: JosephsonCircuits.AbstractPreconditioner end
JosephsonCircuits.updatepreconditioner!(p::FifthPC, x::AbstractVector) = p
JosephsonCircuits.applypreconditioner!(z::AbstractVector, ::FifthPC,
    r::AbstractVector) = (z .= r ./ 5)

@testset "the residual model fits the defect of an inexact step however it is reported" begin
    # the defect F + J p of the step, which a solver reports, or which the
    # product the slope takes gives, decides the cubic model's trial
    function step(mode)
        x = [0.0]
        at = copy(x)
        fj!(F, J, x) = (copyto!(at, x);
            F === nothing || (F[1] = 1 + x[1] - 275x[1]^3))
        jvp!(z, b) = (z[1] = (1 - 825at[1]^2)*b[1])
        info = JosephsonCircuits.nlsolvekrylov!(fj!, jvp!, zeros(1), x,
            FifthPC(), NewtonKrylov(linearsolver = FifthLS(mode));
            iterations = 1, atol = 1e-14)
        return info.alpha, info.backtracks, x[1]
    end
    reported = step(:reported)
    @test reported[2] == [1] && isapprox(reported[1][1], 0.17407765595569788; rtol = 1e-12)
    @test step(:omitted) == reported
    @test step(:stagnated) == reported
end

@testset "a solve reports what it held its point to" begin
    # a junction biased at 0.4 Ic beside a strongly driven inductor, in
    # double precision and in single, where the equations are met at the
    # rounding of their own terms, above the 1e-12 of their currents asked
    # for
    Lj = 1e-6
    c = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
        (:j1, 1, 0, JosephsonJunction(Lj)), (:p2, 2, 0, Port(2; Z0 = 50.0)),
        (:l2, 2, 0, Inductor(200e-12))])
    src = [(mode = (0,), port = 1, current = 0.4*JosephsonCircuits.LjtoIc(Lj)),
        (mode = (1,), port = 2, current = 1e-4)]
    applied(T; method = NewtonKrylov(precision = T)) = (T, hbnlsolve(
        (2pi*5e9,), (1,), src, c; dc = true, Nevaluationharmonics = (8,),
        keyedarrays = false, rtol = 1e-12, warnnotconverged = false,
        method).solverinfo)
    held((T, si)) = si.converged && (si.rtol, si.atol, si.precision) == (1e-12, 0, T)
    @test held(applied(Float64))
    @test held(applied(Float32))
    # a continuation, a staged schedule and a fallback report their final
    # point's, at full drive
    inner = NewtonKrylov(precision = Float32)
    for method in (Continuation(; inner), Staged(; inner),
            Fallback(inner, NewtonKrylov(precision = Float32,
                linesearch = Backtracking(model = :merit))))
        @test held(applied(Float32; method))
    end
end
