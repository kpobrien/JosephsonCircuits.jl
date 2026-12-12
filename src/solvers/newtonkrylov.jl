# The Newton-Krylov driver: matrix-free Newton steps from GMRES over the
# Jacobian-vector product, with a preconditioner refreshed by policy, a work
# budget, and a reason for every way a solve ends.

"""
    nlsolvekrylov!(fj!, jvp!, F, x, pc::AbstractPreconditioner,
        method::NewtonKrylov = NewtonKrylov(); iterations = 1000,
        atol = 1e-8, rtol = 0.0, workspace = nothing,
        forcingmin = forcingminimum(eltype(x)), forcingmax = 0.9,
        forcingstart = 0.3, forcinggamma = 0.9,
        forcingalpha = (1 + sqrt(5))/2, stagnation = 0.9,
        stagnationsteps = 2, slowrate = 0.5, linearfloor = 0.1,
        maxcontraction = MAXCONTRACTION,
        certificateforcing = CERTIFICATEFORCING, scale = nothing,
        recoverygrowth = 0.0, recoveryshift = 0.0)

Inexact (Newton-Krylov) solver for a real system: the Newton step is taken
from [`gmres!`](@ref) on the exact matrix-free product `jvp!(y, v)` rather
than from a factorization of an assembled Jacobian. `fj!(F, J, x)` evaluates
the residual and Jacobian as in [`nlsolve!`](@ref), accepting `nothing` for
either. `x` is updated in place and `F` holds the residual at the returned
`x`.

The Jacobian enters only through `jvp!` and through the right preconditioner
`pc` (see [`AbstractPreconditioner`](@ref)), so a preconditioner much cheaper
than the Jacobian makes each Newton step much cheaper than a direct one.
[`ModeCouplingPreconditioner`](@ref) is the harmonic balance Jacobian with its
mode coupling restricted, and is exact when every mode is retained.

The linear solver of the Newton step, the refresh policy and the
escalation are the `linearsolver`, `refresh` and `escalate` of `method`, a
[`NewtonKrylov`](@ref) whose `preconditioner` and `precision` are not read
here: the preconditioner is `pc`, built by the caller.

`pc` is rebuilt according to `refresh`: before every step for
[`Always`](@ref), and for [`StaleBudget`](@ref) once the solves of the
kept preconditioner have spent their budget of Arnoldi steps. A rebuild is
forced regardless of the policy when a solve makes progress but misses its tolerance, when a step is
not a descent direction, when the line search finds no decrease and the
rebuild can change the step (below), and after a successful escalation.
The linear tolerance follows the Eisenstat-Walker choice 2 forcing sequence
`forcinggamma*(|F_k|/|F_{k-1}|)^forcingalpha`, clamped to
`[forcingmin, forcingmax]` and started at `forcingstart`, with an absolute
floor of `linearfloor` times the tolerance in force,
`max(atol, rtol*norm(F0))`, so late solves are not pushed below the
nonlinear tolerance. Because the preconditioner can be stale, the
linesearch slope is always taken from an exact matrix-free product, and a
direction which is not a descent direction is solved for again, at the
same forcing, from a rebuilt preconditioner before the iteration is
declared stalled; for an exact preconditioner that is the exact Newton
step.

The globalization is the plain damped-Newton path of [`nlsolve!`](@ref):
the [`backtracking_linesearch!`](@ref) of [`nlsolve!`](@ref) with the
method's [`Backtracking`](@ref), which on Armijo failure still takes the
best decreasing trial, with consecutive failures counted against its
`maxfailures`, and a step with no decrease retried once from a rebuilt
preconditioner before stopping when the rebuild can change it: when the
preconditioner the step came from was not rebuilt at its point, or has
changed since in a way a rebuild may take in (an escalation granted, or a
slow solve reported to a preconditioner which may build differently for
it, as a [`Clusters`](@ref) request remeasures, see [`stalled!`](@ref)).
Against a preconditioner rebuilt there and unchanged the retry would
repeat the step, and the solve stops at once; a remeasure at a point
already probed finds what it found, and the retry then repeats the step
once.

On the host the iteration of a system of [`HOSTBLASROWS`](@ref) unknowns
or more runs with one BLAS thread, and its preconditioner's rebuilds with
the session's BLAS threads, unless another solve or a sweep holds one BLAS
thread meanwhile: the dot products and updates of the long vectors of the
iteration would wake OpenBLAS's threads, which then spin on the cores of a
threaded factorization. The session's setting is restored however the
solve ends. A smaller system has neither long vectors nor a block whose
elimination takes the session's BLAS threads, and is solved at the setting
it finds, which it neither reads nor switches.

# Keywords
- `iterations = 1000`: the maximum number of Newton iterations.
- `atol = 1e-8`: converged when `norm(F) <= atol` after a step, and the
    Newton correction at the point it reached is at most `maxcontraction`
    times the step ([`tracecontracted!`](@ref)): a point whose residual
    meets the tolerance where Newton contracts by half a step or less,
    near a singular Jacobian, is not a root, and the iteration goes on.
    The correction is the step the iteration solves for next, with the
    exact product at the point, at the smaller of its forcing term and
    `certificateforcing` and with no floor; it certifies where its solve
    reached `certificateforcing`, whatever the preconditioner, and is
    taken as the step where the point is refused. The verdict on the
    point the last step of `iterations` reached is not a step. A start
    which meets the tolerance is not accepted as it is: the iteration
    takes an exact step from it ([`tracestart!`](@ref)).
- `rtol = 0.0`: an additional relative test, `norm(F) <= rtol*norm(F0)`
    with `F0` the initial residual, satisfied when either holds. A
    residual whose terms are of size `s` cannot be driven below about
    `eps*s` however exact the step, so an absolute tolerance is a statement
    about the problem's units; a relative one is not. When `rtol*norm(F0)`
    is the larger the tolerance asks for a reduction, and the residual
    alone decides.
- `workspace = nothing`: a `Ref` holding the [`KrylovVectors`](@ref) of a
    previous solve of the same system, or holding `nothing`, in which case
    the vectors are allocated and stored into it for the next solve. With
    no `Ref` at all they are allocated and dropped.
- `forcingmin = forcingminimum(eltype(x))`, `forcingmax = 0.9`,
    `forcingstart = 0.3`, `forcinggamma = 0.9`,
    `forcingalpha = (1 + sqrt(5))/2`: the clamp, the first term and the
    parameters of the forcing sequence, on the ranges Eisenstat-Walker
    choice 2 is defined on: `0 < forcingmin <= forcingstart <= forcingmax
    < 1`, `0 < forcinggamma <= 1` and `1 < forcingalpha <= 2`. The lower
    clamp is the smallest reduction the iteration's precision can measure
    ([`forcingminimum`](@ref)), `1e-10` in double precision.
- `stagnation = 0.9`: a linear solve which does not bring the linear
    residual below this fraction of the residual norm is stagnated, and
    the preconditioner solve is taken as the step; a step from it which
    leaves the residual above this fraction of its norm is stuck when the
    preconditioner cannot change (below).
- `stagnationsteps = 2`: the stuck steps (below) the rate and the work
    per step of a run of them are measured over, at least two. Two is the
    fewest which hold the recovery, the rebuild at the point the first
    reached, so that the rate is never that of a stale preconditioner
    alone; each further one costs a failing solve another whole linear
    budget before it ends, and the first stuck step of a run is often a
    line search which found almost nothing, which a longer window would
    still average in.
- `slowrate = 0.5`: a linear solve whose residual was multiplied, on
    average, by more than this factor per Arnoldi step is reported to the
    preconditioner as slow ([`stalled!`](@ref)).
- `linearfloor = 0.1`: the absolute floor of the linear solves, as a
    fraction of the nonlinear tolerance in force. After a point below the
    tolerance is refused as a root the steps are exact, at the forcing
    `forcingmin` and with no floor, so that the contraction measured at
    the next point is Newton's rather than the inexactness of the step.
- `maxcontraction = MAXCONTRACTION`, one quarter: the contraction a step
    which meets the tolerance must show.
- `certificateforcing = CERTIFICATEFORCING`, one eighth: the reduction of
    the linear residual the solve of a correction must reach for the
    correction to certify a root.
- `scale = nothing`: the scale of the residual, equation by equation
    ([`rowverdict`](@ref)), whose verdict at each point then decides in
    place of `atol` and `rtol`, as in [`nlsolve!`](@ref). A step
    which follows a full step, or starts where the tolerance is met, is
    then taken on the equations divided by their weights at the point it
    starts from ([`rowweights!`](@ref)), which a point within reach of a
    full step gives for the point the step reaches: the residual of its
    linear
    solve, the forcing term and the merit of its line search measure
    every equation in its own units, so that an inexact step brings down
    the equations of a part which carries little current as it does
    those of a part which carries much; the floor of the linear solves
    follows the tolerance in force at each point, and the `normF` of the
    Krylov records is the weighted norm of the solve's right hand side.
    The solve a verdict is taken from has the residual of the equations
    above their rounding for its right hand side ([`roundedrows!`](@ref)).
    The history `normresidual` is the unweighted residual's.
- `recoverygrowth = 0.0`, `recoveryshift = 0.0`: the growth recovery of
    structured factors ([`growthrecovery!`](@ref)), once a solve: the
    factors' linear part is shifted by `recoveryshift` rad/s, zero turning
    it off, at the first rebuild after a damped step (a line search step
    below one), before its solve (see [`growthrecovery!`](@ref) for why
    there). The shift regularizes the damped iteration of a nearly
    singular Jacobian, and no growth of the factors separates the solves
    it saves from those it leaves alone, so by default it acts on any
    factors; a positive `recoverygrowth` limits it to factors whose
    largest entry times `eps(Float32)` exceeds it (`sqrt(eps(Float32))`, a
    growth of `1/sqrt(eps(Float32))` in the equilibrated factors, for one
    which measures how nearly singular the Jacobian is on the path).
    [`hbnlsolve`](@ref) sets `recoveryshift` to [`RECOVERYSHIFT`](@ref)
    times the first tone's frequency.

And, read off `method`: `linearsolver`, the linear solver of the Newton
step, a [`GMRES`](@ref) or a [`KrylovJL`](@ref); `refresh`, when the
preconditioner is rebuilt, [`Always`](@ref) before every step or
[`StaleBudget`](@ref) by its budget of Arnoldi steps (either way a solve which made progress but missed its tolerance, a
non-descent direction, a line search with no decrease which a rebuild can
change, and a successful escalation force a rebuild); and `escalate`,
whether a preconditioner whose linear solve fails to reach its tolerance
is escalated (see [`escalatepreconditioner!`](@ref)), within the memory
the grown factors are predicted to take; a refused escalation is recorded
(`escalationrequested` in the Krylov record) and the solve carries on.

The forcing sequence, the thresholds of a stagnated and of a slow linear
solve and the floor of the linear solves are keywords of this function
rather than options of the method. The line search is the method's
[`Backtracking`](@ref), by default the cubic residual model's.
Two budgets bound the work: `iterations` Newton steps, and `iterations`
restart lengths of Arnoldi steps in total, so that a preconditioner which
runs every linear solve to its limit cannot turn the step budget into
hours; the Jacobian products a preconditioner takes itself
([`preconditionerproducts`](@ref)), a cluster probe's, count as Arnoldi
steps. Every linear solve of the package's linear solvers, the retry
from a rebuilt preconditioner and the rescue included, is capped at the
Arnoldi steps left, and a step with none left for its solve ends the solve
for `:work`. A residual which has stopped coming down, or comes down too slowly
to reach the tolerance within the remaining budget or, nearer the
tolerance than the start, within as many steps again as the solve has
taken, and whose rate is not improving ([`residualstalled`](@ref)) gets one
recovery, a rebuilt preconditioner and exact Newton steps from then on,
and ends the solve if it persists. Its exact steps are charged by their
work: once the work since the recovery reaches the work before it, a
residual coming down no faster per unit of work than over the stalled
history the rule judged, and not accelerating, ends the solve
(`recoverystalled`), so that exact steps each costing a whole linear
budget cannot run out the step history the rule otherwise judges. A linear solve which stagnates against a
preconditioner that cannot change (its escalation refused by the memory
budget or turned off, or exact already, and no slow solve it takes in)
followed by a step which takes no more than `1 - stagnation` of the
residual off is stuck: the Krylov space adds next to nothing to the
preconditioner solve, and the iteration converges linearly at best. The
next step, from a preconditioner rebuilt at its point, is its one
recovery. From
`stagnationsteps` stuck steps in a row on, the geometric rate per step of
the last `stagnationsteps` of them is projected as the progress rule
projects its own ([`residualstalled`](@ref)): the run ends the solve when
its residual is flat, or when that rate cannot reach the tolerance within
the remaining Newton steps or within the steps the remaining work budget
buys at those steps' work per step (or, nearer the tolerance than the
start, within as many steps again as the solve has taken); a run which
projects to the tolerance in time goes on. A failing solve whose linear
solves stagnate so ends after a few linear budgets rather than after the
history the progress rule needs, and a slow one which gets there in its
budget is not cut short.

These are the settings `hbnlsolve` runs with; a caller changes them through
the [`NewtonKrylov`](@ref) method object (`preconditioner`, `linearsolver`,
`refresh`, `escalate`, `linesearch`, `precision`) and through
`hbnlsolve`'s own `iterations`, `atol` and `rtol`.

Returns an [`IterationInfo`](@ref) with the same per-iteration diagnostics
as [`nlsolve!`](@ref) and a
`reason` of `:converged`, `:floor`, `:precision`, `:iterations`, `:work` (the Krylov work budget
was spent), `:linesearch` (no decrease, after the retry when one is made, or
a direction which is not a descent direction after the exact rescue),
`:progress`, `:stagnation` (a run of stuck steps which cannot reach the
tolerance within the budget, above), `:memory` (reduced precision factors
of the preconditioner met a singular pivot, and the memory budget refused
them in the iteration's precision, [`refactorize!`](@ref)), or
`:nonfinite` (the residual norm at the initial point is not finite, and no
step is taken).
"""
function nlsolvekrylov!(fj!::Function, jvp!::Function, F::AbstractVector{T},
    x::AbstractVector{T}, pc::AbstractPreconditioner,
    method::NewtonKrylov = NewtonKrylov(); iterations = 1000, atol = 1e-8,
    rtol = 0.0, workspace::Union{Nothing,Base.RefValue} = nothing,
    kwargs...) where {T<:AbstractFloat}

    length(F) == length(x) || throw(DimensionMismatch(
        lazy"The residual `F` has length $(length(F)) but the point `x` has length $(length(x))."))

    # a bare in-place product is normalized to a `mul!`-able operator once,
    # so the loop below and the pluggable linear solver see one interface.
    # It, the residual and the preconditioner are erased (see `erased`), so
    # that the iteration, the line search and the linear solve are compiled
    # once per vector type rather than once per system
    jvp = asoperator(erased(jvp!), length(x))

    # validate every option before the first residual evaluation; the line
    # search validated its own when it was built
    iterations >= 0 || throw(ArgumentError(
        lazy"`iterations` = $(iterations) must be nonnegative."))
    atol >= 0 || throw(ArgumentError(lazy"`atol` = $(atol) must be nonnegative."))
    0 <= rtol < Inf || throw(ArgumentError(
        lazy"`rtol` = $(rtol) must be finite and nonnegative."))
    # the restart length, which `GMRES` validated when it was built
    m = min(restartlength(method.linearsolver), length(x))
    kv = if isnothing(workspace) || isnothing(workspace[])
        KrylovVectors(x, F, m)
    else
        workspace[]
    end
    (length(kv.deltax) == length(x) && size(kv.ws.H, 2) == m &&
        length(kv.Fbest) == length(F)) || throw(ArgumentError(
        "the Krylov workspace handed in is for a different system or restart length; hand in a `Ref` to `nothing` to allocate one."))
    isnothing(workspace) || (workspace[] = kv)
    # a growth recovery of an earlier solve is undone
    resetrecovery!(pc)
    # the iteration behind a function barrier, so that it is compiled for
    # the concrete type of a workspace which a reuse holds untyped; on the
    # host with one BLAS thread but for its preconditioner's refreshes
    solve() = _nlsolvekrylov!(erased(fj!), jvp, F, x, erased(pc), method, kv;
        iterations = iterations, atol = atol, rtol = rtol, kwargs...)
    return holdsoneblasthread(x) ? withoneblasthread(solve) : solve()
end

"""
    DEFAULTMETHOD

The default `method` of [`hbnlsolve`](@ref) and [`hbsolve`](@ref):
`Fallback(NewtonKrylov(), NewtonKrylov(linesearch = Backtracking(model = :merit)))`,
both searches with the default `rescale` of [`Backtracking`](@ref).
"""
const DEFAULTMETHOD = Fallback(NewtonKrylov(),
    NewtonKrylov(linesearch = Backtracking(model = :merit)))

"""
    withfallback(method)

The attempts a `method` handed to [`hbnlsolve`](@ref), [`hbsolve`](@ref)
or [`hbcache`](@ref) runs. A [`Newton`](@ref) with the default search runs
as [`DEFAULTMETHOD`](@ref) does, the cubic residual model's search with the
merit's as its second attempt,
`Fallback(Newton(), Newton(linesearch = Backtracking(model = :merit)))`,
with its factorization in both; every other method runs as given. Applied
where a caller's method enters, never to the attempts of a
[`Fallback`](@ref) or the stages of a [`Staged`](@ref).
"""
withfallback(m::AbstractHBNonlinearSolver) = m
withfallback(m::Newton) = m.linesearch == Backtracking() ?
    Fallback(m, Newton(m.factorization, Backtracking(model = :merit))) : m

# whether the iteration on `x` holds one BLAS thread: on the host, where
# the dot products and updates of long vectors would wake OpenBLAS's
# threads, which then spin on the cores of the threaded factorizations. A
# system below HOSTBLASROWS unknowns has no such vector and no block whose
# elimination takes the session's BLAS threads, and the switches of the
# process's setting would be a fixed cost of each of its solves
holdsoneblasthread(x::AbstractVector) = _onhost(x) && length(x) >= HOSTBLASROWS

function _nlsolvekrylov!(fj!::Function, jvp, F::AbstractVector{T},
    x::AbstractVector{T}, pc::AbstractPreconditioner, method::NewtonKrylov,
    kv::KrylovVectors; iterations, atol, rtol,
    forcingmin = forcingminimum(T), forcingmax = 0.9, forcingstart = 0.3,
    forcinggamma = 0.9, forcingalpha = (1 + sqrt(5))/2, stagnation = 0.9,
    stagnationsteps = 2, slowrate = 0.5, linearfloor = 0.1,
    maxcontraction = MAXCONTRACTION,
    certificateforcing = CERTIFICATEFORCING, scale = nothing,
    recoverygrowth = 0.0, recoveryshift = 0.0) where {T<:AbstractFloat}

    # the ranges the forcing sequence and the thresholds are defined on
    0 < forcingmin <= forcingstart <= forcingmax < 1 || throw(ArgumentError(
        lazy"the forcing terms must satisfy 0 < `forcingmin` = $(forcingmin) <= `forcingstart` = $(forcingstart) <= `forcingmax` = $(forcingmax) < 1."))
    (0 < forcinggamma <= 1 && 1 < forcingalpha <= 2) || throw(ArgumentError(
        lazy"Eisenstat-Walker choice 2 takes 0 < `forcinggamma` <= 1 and 1 < `forcingalpha` <= 2, not $(forcinggamma) and $(forcingalpha)."))
    (0 < stagnation <= 1 && 0 < slowrate < 1 && 0 <= linearfloor <= 1) ||
        throw(ArgumentError(
            lazy"`stagnation` = $(stagnation) must be in (0, 1], `slowrate` = $(slowrate) in (0, 1) and `linearfloor` = $(linearfloor) in [0, 1]."))
    stagnationsteps >= 2 || throw(ArgumentError(
        lazy"`stagnationsteps` = $(stagnationsteps) must be at least 2, a rate on each side of the recovery."))
    maxcontraction > 0 || throw(ArgumentError(
        lazy"`maxcontraction` = $(maxcontraction) must be positive."))
    0 < certificateforcing < 1 || throw(ArgumentError(
        lazy"`certificateforcing` = $(certificateforcing) must be in (0, 1)."))

    linearsolver = method.linearsolver
    krylovmaxrestarts = maxrestarts(linearsolver)
    # the refresh policy, read off the method: under `StaleBudget` the
    # Arnoldi steps the solves of a kept preconditioner may take beyond a
    # fresh one's, in all since its rebuild
    reusing = method.refresh isa StaleBudget
    budget = reusing ? method.refresh.steps : 0
    # and the arithmetic of a rebuild, in solves, below which the
    # preconditioner is rebuilt at every step all the same
    rebuildfloor = reusing ? method.refresh.rebuildsolves : 0.0
    allowance = budget
    escalate = method.escalate
    linesearch = method.linesearch

    ws, deltax, xcandidate = kv.ws, kv.deltax, kv.xcandidate
    Jv, Fbest = kv.Jv, kv.Fbest
    # Under a scale a step is taken on the equations divided by their
    # weights at the point it starts from (`rowweights!`), where the
    # step before it was a full one or the start met the tolerance
    # (`weighing`), and the weights are one otherwise: where the line
    # search shortens the steps, the currents at a point say little of
    # those at the next. The linear
    # solve, its forcing and the merit of the line search measure each
    # equation in its own units, so that an inexact step brings down the
    # equations of a part which carries little current as it does those
    # of a part which carries much. `F` holds the weighted residual from
    # the top of a step to its line search (`weighted`), and `fnorm` its
    # norm at the point the step starts from; the history and the verdict
    # are the unweighted residual's. `b` is the right hand side of the
    # step's solve, of norm `bnorm`: `F`, or, for the verdict on the point
    # held, the weighted residual of the equations above their rounding in
    # `Fbest` (`roundedrows!`)
    scaled = !isnothing(scale)
    weights = kv.weights
    fw! = RowScaledResidual(fj!, weights, scaled)
    jvpw = RowScaledOperator(jvp, weights, scaled)
    weighted = false
    weighing = false
    fnorm = bnorm = zero(real(T))
    b = F
    # the reduction of the residual the last step reached, in the norm of
    # its step, which the forcing sequence reads; `NaN` before any step
    reduction = real(T)(NaN)

    ### diagnostic info
    krylovrecord = KrylovSolveInfo[]
    tstart = time()
    # the record and the acceptance rules shared with `nlsolve!`
    tr = NewtonTrace{real(T)}(linesearch.maxfailures)
    normF = tr.normresidual
    refresh = true
    refreshedforstall = false
    # the step length of the last accepted step, which the growth
    # recovery and the kept solves after a damped step read
    lastalpha = 1.0
    # the work budget in Arnoldi steps: `iterations` restart lengths, so
    # that the average Newton step may spend one GMRES cycle and a
    # preconditioner which runs every solve to its limit cannot turn the
    # step budget into hours. The products a preconditioner takes itself,
    # a cluster probe's, are counted from its running count
    work = 0
    workbudget = saturatingmul(iterations, restartlength(linearsolver))
    products0 = preconditionerproducts(pc)::Int
    # the progress rule (`residualstalled`) judges the residual history
    # from `progressstart` against the budget left and the steps taken
    # since the start of the solve; its one recovery rebuilds the
    # preconditioner and takes exact Newton steps from then on, ruling out
    # inexact directions before a stall is declared
    progressstart = 1
    exactforcing = false
    # the history entry of the recovery and the residual's reduction per
    # unit of work over the later half of the history it was judged on,
    # from which `recoverystalled` judges the work after it
    recoveryentry = 0
    recoverybefore = 0.0
    # the run of stuck steps: steps whose linear solve stagnated against a
    # preconditioner which could not change and which took little off the
    # residual. `stuckstart` is the entry of the history the run starts
    # from, zero when there is none; the step after the first, from a
    # preconditioner rebuilt at its point, is the recovery, and from then
    # on the rate of the run decides. `worked` holds the work spent at each
    # entry of the history, which the run's work per step is read from
    stuckstart = 0
    worked = [0]
    # whether a point which met the tolerance, the start or one a step
    # reached, was not accepted as a root: the steps after it are exact, so
    # that the contraction measured at the next is Newton's and not the
    # inexactness of the step (`tracecontracted!`)
    refused = false
    # whether the point held met the tolerance and awaits its verdict, the
    # contraction of the step solved for next against the step of length
    # `judgedstep` which reached it
    judging = false
    judgedstep = zero(real(T))
    # the reason a rule which ends a solve that is not converging gave
    # for ending this one, at a point which awaits its verdict and is
    # judged first
    pending = :none
    # whether the last linear solve ended short of its tolerance
    unsolved = false
    # the Arnoldi steps of the solve right after the last rebuild, against
    # which `StaleBudget` counts those of a kept preconditioner, and the
    # reduction of the linear residual that solve reached, which a kept
    # preconditioner's solves after a damped step are held to where it is
    # below the forcing
    kfresh = 0
    freshratio = 1.0
    # whether a kept preconditioner's solve has converged since the last
    # rebuild, and the reduction the first kept solve after a rebuild
    # reached where, held to that reduction, it was cut: the rebuild bought
    # no kept step, and a damped step which would hold a kept solve to a
    # reduction below the one so measured rebuilds before its solve rather
    # than pay the cut again; zero, asking nothing, from the start and once
    # a kept solve converges
    keptpaid = false
    cutreach = 0.0
    # whether the preconditioner cannot be applied before it is rebuilt: an
    # escalation dropped its factorization
    owed = false
    # The forcing sequence is Eisenstat-Walker choice 2 clamped to
    # [forcingmin, forcingmax] and nothing else. A cap which
    # tightened the clamp after a damped step would read a short step as a
    # weak direction; on a long pumped line every step is short because
    # the residual is nonlinear along a full Newton direction, and the near
    # exact solve such a cap demands returns a longer step in exactly the
    # direction the line search has to damp. The inexact Newton theory
    # needs only eta < 1 and a sufficient decrease line search.

    # the preconditioner object itself is handed to the linear solve, which
    # applies it through `applypreconditioner!`
    Mop! = RowScaledPreconditioner(pc, weights, kv.scratch, scaled)
    # rebuild the preconditioner at the current point. a preconditioner is
    # free to move the evaluation point of the matrix-free products while
    # rebuilding, so it is resynchronized afterwards.
    # Reduced precision factors which met a singular pivot, and which the
    # memory budget refused in the iteration's precision, end the solve
    # with the reason `:memory`: the caller breaks on it
    function refreshpreconditioner!()
        try
            holdsoneblasthread(x) ?
                withsessionblasthreads(() -> updatepreconditioner!(pc, x)) :
                updatepreconditioner!(pc, x)
        catch e
            e isa PromotionRefused || rethrow()
            tr.converged = false
            tr.reason = :memory
            return nothing
        end
        fj!(nothing, nothing, x)
        return nothing
    end

    # the residual norm at the initial point; every later entry of normF is
    # pushed immediately after a step is accepted, so the tolerance is
    # decided on each fresh residual. `atol` is absolute; `rtol` adds a
    # relative test beside it, and with the default `rtol = 0` the
    # tolerance is exactly `atol`. A start whose residual is zero, or
    # whose norm is not finite, ends the solve before any preconditioner
    # work; one which meets the tolerance is no root by that
    # (`tracestart!`), and the step from it is exact
    fj!(F, nothing, x)
    tracestart!(tr, F, atol, rtol; scale, x) && return IterationInfo(tr, krylovrecord;
        memoryfallback = memoryfallback(pc)::Bool)
    refused = weighing = tracemet(tr)
    # the recoveries from a singular pivot the preconditioner took before
    # this solve, from which its record counts
    pivots = singularpivots(pc)::NTuple{2,Int}
    # absolute floor for the linear solves, from the tolerance in force, the
    # relative one included: once the linear residual is below the
    # nonlinear tolerance, further accuracy cannot help the Newton
    # iteration, and demanding it makes late GMRES solves "fail"; after a
    # refusal there is none, since the point is below the tolerance already
    gmresfloor = linearfloor*tr.atol

    # the verdict on a point the last step of the budget reached is its
    # own linear solve, not a step
    n = 0
    while n < iterations || judging
        n += 1
        # the matrix-free product reads the evaluation point held by the
        # caller, and the linesearch leaves it at the last trial point
        # rather than the accepted one, so resynchronize it
        fj!(nothing, nothing, x)
        # the weights at this point, from the verdict the trace took here
        masked = false
        if !weighted
            if scaled
                weighing ? rowweights!(weights, scale) :
                    fill!(weights, one(eltype(weights)))
                if judging
                    roundedrows!(copyto!(Fbest, F), scale)
                    Fbest ./= weights
                    masked = true
                end
                F ./= weights
                weighted = true
                fnorm = norm2(F)
            else
                fnorm = normF[end]
            end
        end
        b, bnorm = masked ? (Fbest, norm2(Fbest)) : (F, fnorm)
        # the solve a verdict is taken from keeps the preconditioner the
        # step came from where a rebuild is the policy's and not owed: its
        # residual is the exact product's whatever the preconditioner, and
        # a point accepted is then left without a rebuild. One whose last
        # solve did not reach its tolerance is rebuilt first
        justrefreshed = refresh && (owed || unsolved || !judging)
        if justrefreshed
            refreshpreconditioner!()
            tr.reason === :memory && break
            refresh = owed = false
        end
        # whether the preconditioner this step's direction comes from was
        # rebuilt at this point, and whether it has changed since in a way
        # a rebuild here takes in; they decide the retry of a step whose
        # line search finds no decrease
        rebuilthere = justrefreshed
        changed = false
        # whether the preconditioner may build differently from this step
        # on: an escalation granted or a slow solve it takes in
        adapted = false

        # Eisenstat-Walker choice 2 forcing term from the last accepted
        # step, and its first term before any step has been taken
        forcing = if isfinite(reduction)
            clamp(forcinggamma*reduction^forcingalpha, forcingmin, forcingmax)
        else
            # the *initial* forcing term, which is a separate quantity from
            # the upper clamp: seeding the safeguard at forcingmax would let
            # it walk down from there over several outer steps (0.9, 0.76,
            # 0.58, 0.37, 0.18 for the default gamma and alpha), so that
            # several successive linear solves terminate after very little
            # residual reduction
            forcingstart
        end

        (exactforcing || refused) && (forcing = forcingmin)
        # the solve a verdict is taken from reaches the certificate's
        # reduction at least
        judging && (forcing = min(forcing, certificateforcing))
        # the growth recovery of the factors this step solves with, at the
        # first rebuild after a damped step: the shifted factors are built
        # before the solve
        grownnow = false
        if lastalpha < 1 && growthrecovery!(pc; growth = recoverygrowth,
                shift = recoveryshift)::Bool
            refreshpreconditioner!()
            tr.reason === :memory && break
            justrefreshed = rebuilthere = true
            grownnow = true
        end
        # a damped step whose kept solve would be held to a reduction
        # beyond the one a cut kept solve reached rebuilds before its solve
        if !justrefreshed && lastalpha < 1 && min(forcing, freshratio) < cutreach
            refreshpreconditioner!()
            tr.reason === :memory && break
            justrefreshed = rebuilthere = true
        end
        # in the weighted norm, the norm the residual would have with its
        # largest equation at its tolerance
        if scaled
            ratio = lastratio(scale)::Float64
            gmresfloor = isfinite(ratio) && ratio > 0 ?
                oftype(gmresfloor, linearfloor*fnorm/ratio) : zero(gmresfloor)
        end
        gmresatol = (refused || judging) ? zero(gmresfloor) : gmresfloor
        # a solve with a kept preconditioner under `StaleBudget` is cut where
        # it has spent the budget; after a damped step it is asked for the
        # reduction the solve after the rebuild reached, where that is below
        # the forcing: there a step less accurate than the rebuilt one's
        # would take the damped iteration on another path
        keeping = reusing && rebuildsolves(pc)::Float64 >= rebuildfloor
        capped = keeping && !justrefreshed
        matched = capped && lastalpha < 1 && freshratio < forcing
        # the relative tolerance the step's solve is asked for, and recorded
        steprtol = matched ? freshratio : forcing
        # a rebuild's probe may have spent what the budget left
        if workleft(workbudget, work, pc, products0) <= 0
            tr.reason = :work
            break
        end
        out = capped ?
            steplinearsolve!(linearsolver, deltax, jvpw, b, ws, Mop!;
                rtol = steprtol,
                atol = gmresatol,
                maxrestarts = krylovmaxrestarts,
                maxiterations = saturatingadd(kfresh, allowance),
                workcap = workleft(workbudget, work, pc, products0),
                bnorm = bnorm) :
            steplinearsolve!(linearsolver, deltax, jvpw, b, ws, Mop!;
                rtol = forcing, atol = gmresatol,
                maxrestarts = krylovmaxrestarts,
                workcap = workleft(workbudget, work, pc, products0),
                bnorm = bnorm)
        work += out.iterations
        justrefreshed && ((kfresh, freshratio) = freshsolve(out, bnorm);
            keptpaid = false)
        # a residual which is not finite counts as stagnated
        stagnated = !out.converged &&
            !(out.residual <= stagnation*bnorm)
        # a cut solve is stale rather than stagnated, and is retried below
        capped && !out.converged && (stagnated = false)
        if matched && !out.converged
            keptpaid || (cutreach = last(freshsolve(out, bnorm)))
        elseif capped && out.converged
            keptpaid = true
            cutreach = 0.0
        end
        push!(krylovrecord, krylovsolverecord(out, n, :step, bnorm,
            steprtol, justrefreshed, stagnated, tstart, pc))
        grownnow && (krylovrecord[end] = with(krylovrecord[end]; escalated = true))
        # `!justrefreshed` matters: a retry only makes sense against a
        # preconditioner which had drifted. If it was rebuilt at this very
        # point immediately before the solve, rebuilding it again reproduces
        # the same operator and the retry reproduces the same failure at the
        # cost of a second full Krylov cycle.
        if !out.converged && !stagnated && !justrefreshed &&
                workleft(workbudget, work, pc, products0) > 0
            # GMRES made real progress but did not reach the tolerance,
            # which a preconditioner that has drifted can cause. Rebuild it
            # and retry once, within the work left. A *stagnated* solve is
            # not retried: stagnation means the Krylov space contributed
            # nothing, which is a preconditioner too crude for the problem
            # rather than one that is merely stale.
            refreshpreconditioner!()
            tr.reason === :memory && break
            rebuilthere = true
            if workleft(workbudget, work, pc, products0) <= 0
                tr.reason = :work
                break
            end
            out = steplinearsolve!(linearsolver, deltax, jvpw, b, ws, Mop!;
                rtol = forcing, atol = gmresatol,
                maxrestarts = krylovmaxrestarts,
                workcap = workleft(workbudget, work, pc, products0),
                bnorm = bnorm)
            # the fresh preconditioner's Arnoldi count and reduction are
            # this solve's
            kfresh, freshratio = freshsolve(out, bnorm)
            keptpaid = false
            work += out.iterations
            stagnated = !out.converged &&
                !(out.residual <= stagnation*bnorm)
            push!(krylovrecord, krylovsolverecord(out, n, :retry, bnorm,
                forcing, true, stagnated, tstart, pc))
        end
        # A GMRES which ran out of iterations is not automatically a failure
        # to be undone: it still returns the step which minimizes the linear
        # residual over the Krylov space it did build. A stagnated solve
        # produced nothing usable: its Krylov space is no better than the
        # preconditioner solve, which is the better step and, for an exact
        # preconditioner, the Newton step.
        if stagnated
            applypreconditioner!(deltax, Mop!, b)
        end
        unsolved = !out.converged
        # The verdict on the point held, which met the tolerance: the
        # Newton correction there is this step, where its solve, with the
        # exact product at the point, brought the linear residual to the
        # certificate's reduction, against the step which reached the
        # point (`tracecontracted!`); a solve which did not certifies
        # nothing. A point refused takes the step
        if judging
            judging = false
            certified = !stagnated &&
                out.residual <= certificateforcing*bnorm
            if tracecontracted!(tr, certified ? norm2(deltax) :
                    oftype(judgedstep, Inf), judgedstep; maxcontraction,
                    iteratenorm = norm2(x))
                krylovrecord[end] = with(krylovrecord[end]; role = :accept)
                scaled && (F .*= weights)
                weighted = false
                takecorrection!(tr, fj!, F, x, deltax, Fbest, xcandidate)
                break
            end
            refused = true
            if pending !== :none
                tr.reason = pending
                break
            end
            n > iterations && break
        end
        # Escalation is triggered by every solve which does not converge,
        # not by stagnation alone. These are different symptoms: stagnation
        # is a Krylov space which contributed nothing, while the common
        # failure of a merely inadequate preconditioner is a solve which
        # makes real progress and still cannot reach the forcing tolerance
        # within its budget, so keying escalation to stagnation alone would
        # leave it never firing on the problems it exists to rescue.
        if escalate && !out.converged
            if escalatepreconditioner!(pc)
                # the escalation dropped the factorization: the rebuild
                # is mandatory
                refresh = owed = true
                changed = true
                adapted = true
                krylovrecord[end] = with(krylovrecord[end]; escalated = true)
            else
                krylovrecord[end] = with(krylovrecord[end]; escalationrequested = true)
            end
        end
        # Staleness is judged by how fast the linear residual came down per
        # Arnoldi step, not by the raw step count alone. The count on its own
        # is confounded by the requested accuracy: with a loose forcing term a
        # badly stale preconditioner can satisfy the tolerance in a single
        # iteration after removing only a small fraction of the linear
        # residual, and a rule keyed to the count reads that as health.
        if out.iterations > 0 && bnorm > 0
            rate = (out.residual/bnorm)^(1/out.iterations)
            # a slow solve is what a preconditioner which measures its own
            # structure needs to hear, whether or not it is refreshed, and
            # one may remeasure at its next rebuild, which then differs
            if isfinite(rate) && rate > slowrate
                remeasures = stalled!(pc)::Bool
                changed |= remeasures
                adapted |= remeasures
            end
        end
        # the count rule: under `Always`, and under `StaleBudget` for a
        # rebuild cheaper than its `rebuildsolves`, one Arnoldi step is
        # enough to ask for a rebuild; otherwise under `StaleBudget` the
        # budget spent is: the steps a solve of a kept preconditioner took
        # beyond the fresh solve's after its rebuild
        if keeping
            if rebuilthere
                allowance = budget
            else
                allowance -= max(out.iterations - kfresh, 0)
                allowance > 0 || (refresh = true)
            end
        elseif out.iterations >= 1
            refresh = true
        end
        rmul!(deltax, -1)

        # the merit function and its slope along deltax. The assembled
        # Jacobian is stale, so the slope comes from the exact product,
        # which the linear solve already took: its explicit final residual
        # is `F - J Δ`, so the slope is an inner product away. A stagnated
        # solve replaced `deltax` by the preconditioner solve, whose product
        # nothing took, and a linear solver which reports no residual
        # vector leaves it to the product as well.
        # `F` is the residual at `x`, weighted under a scale, whose norm is
        # held: the merit there is that norm's, without another reduction
        ϕ0 = fnorm^2/2
        # the explicit residual the slope was taken from, `nothing` when
        # the slope took the product `J deltax` into `Jv`; that of a solve
        # from the equations above their rounding is not `F`'s
        w = (stagnated || masked) ? nothing : get(out, :residualvector, nothing)
        dϕ0dα = meritslope!(Jv, jvpw, deltax, F, ϕ0, w)
        if !descenttrial(ϕ0, dϕ0dα)
            # not a descent direction: rebuild the preconditioner and solve
            # again. For an exact preconditioner GMRES then returns the
            # Newton step, which is a descent direction up to roundoff, so
            # this reproduces the exact-Newton rescue; for an inexact one it
            # is the best step in the Krylov space of a fresh operator,
            # which is the strongest direction available without assembling
            # the Jacobian. If that is not a descent direction either, the
            # iteration has stalled.
            # no work left for the rescue ends the solve
            if workleft(workbudget, work, pc, products0) <= 0
                tr.reason = :work
                break
            end
            refreshpreconditioner!()
            tr.reason === :memory && break
            rebuilthere = true
            changed = false
            if workleft(workbudget, work, pc, products0) <= 0
                tr.reason = :work
                break
            end
            out = steplinearsolve!(linearsolver, deltax, jvpw, b, ws, Mop!;
                rtol = forcing, atol = gmresatol,
                maxrestarts = krylovmaxrestarts,
                workcap = workleft(workbudget, work, pc, products0),
                bnorm = bnorm)
            kfresh, freshratio = freshsolve(out, bnorm)
            keptpaid = false
            # the rescue is often the most informative solve of the step,
            # and its Arnoldi steps count against the work budget like any
            # other solve's
            push!(krylovrecord, krylovsolverecord(out, n, :rescue,
                bnorm, forcing, true, false, tstart, pc))
            work += out.iterations
            # the step is the rescue's own, which nothing replaced, and
            # whether it is stuck is its solve's to say
            stagnated = !out.converged &&
                !(out.residual <= stagnation*bnorm)
            rmul!(deltax, -1)
            w = get(out, :residualvector, nothing)
            dϕ0dα = meritslope!(Jv, jvpw, deltax, F, ϕ0, w)
            if !descenttrial(ϕ0, dϕ0dα)
                scaled && (F .*= weights)
                weighted = false
                tracenodecrease!(tr, F)
                break
            end
        end

        # the backtracking linesearch shared with nlsolve!, fitted or halved
        # as the method's `Backtracking` says: on Armijo failure it returns
        # the best decreasing trial (alpha > 0) with F and xcandidate
        # restored there, or alpha == 0 when no trial decreased the merit
        # at all
        # the linear solve's residual F + J deltax, which the residual
        # models of the search and its `rescale` trial take: the solver's
        # explicit residual, or, where it reports none or the step is a
        # stagnated solve's preconditioner step, formed from the product
        # the slope took, so that the models fit the slope the Armijo test
        # uses rather than take an inexact step for an exact one
        if isnothing(w) && (linesearch.model !== :merit || linesearch.rescale)
            Jv .+= F
            w = Jv
        end
        alpha1, ϕα, accepted, backtracks = newtontrial!(
            tr, fw!, F, xcandidate, x, deltax, ϕ0, dϕ0dα, linesearch, Fbest;
            r = w)
        # the record's `armijo` is the Armijo condition at the step taken;
        # `accepted`, which the stall counts, is false for a rescued step
        # whether or not it meets it
        if !isempty(krylovrecord) && krylovrecord[end].iteration == n
            krylovrecord[end] = with(krylovrecord[end];
                slope = bnorm > 0 ? dϕ0dα/bnorm^2 : NaN,
                alpha = alpha1, backtracks = backtracks,
                armijo = alpha1 > 0 &&
                    ϕα <= muladd(linesearch.c1*alpha1, dϕ0dα, ϕ0))
        end

        if iszero(alpha1)
            # no decrease anywhere along the direction; F again holds the
            # residual at the unchanged x (the linesearch restore contract).
            # A rebuild here gives another direction only when the
            # preconditioner this one came from was not rebuilt at this
            # point, or has changed since in a way a rebuild takes in: an
            # escalation granted, or a slow solve reported which it may take
            # in, as a cluster request remeasures. Then the step is retried
            # once from a rebuilt preconditioner; otherwise a retry would
            # repeat it exactly, and the solve ends, as it does when the
            # retry finds no decrease either
            if refreshedforstall || (rebuilthere && !changed)
                scaled && (F .*= weights)
                weighted = false
                tracenodecrease!(tr, F)
                break
            end
            refreshedforstall = true
            refresh = true
            continue
        end
        refreshedforstall = false
        lastalpha = abs(alpha1)
        weighing = lastalpha == 1

        # accept the trial point: F already holds the residual there (the
        # linesearch postcondition), and the tolerance is decided on it now,
        # before any preconditioner work; repeated line searches which took
        # the best decreasing trial instead of an Armijo accepted step are a
        # stall
        copyto!(x, xcandidate)
        # the merit the line search measured there gives the reduction of
        # the step and, without a scale, the norm; under one the residual
        # is taken back to the unweighted one the history and the verdict
        # read. A point which meets the tolerance is accepted where its
        # residual alone decides; otherwise its verdict is taken from the
        # step the iteration solves for next, before that step is applied
        reduction = fnorm > 0 ? sqrt(2ϕα)/fnorm : oftype(reduction, NaN)
        scaled && (F .*= weights)
        weighted = false
        outcome = tracestep!(tr, scaled ? norm2(F) : sqrt(2ϕα), accepted; F, x)
        if outcome === :met
            judging = true
            judgedstep = abs(alpha1)*norm2(deltax)
        elseif outcome !== :continue
            break
        end
        # A linear solve which stagnated leaves the step to the
        # preconditioner solve, and against a preconditioner which cannot
        # change, its escalation refused or turned off and nothing
        # remeasured, every later solve spends its whole budget on a Krylov
        # space which contributes nothing: the iteration is the
        # preconditioner's own fixed point iteration, which converges
        # linearly at best. A step which then takes no more than
        # `1 - stagnation` of the residual off is stuck. The first stuck
        # step forces a rebuild at its point, the one recovery; from
        # `stagnationsteps` stuck steps in a row on, the rate of the last
        # of them is projected as the progress rule projects its own
        # (`ratestalled`), against the Newton steps left and the steps the
        # work left buys at their work per step, and the solve ends when
        # it cannot reach the tolerance there, or the residual is flat
        push!(worked, work + (preconditionerproducts(pc)::Int - products0))
        if stagnated && !adapted && reduction > stagnation
            if stuckstart == 0
                stuckstart = length(normF) - 1
                refresh = true
            elseif stuckrunstalled(normF, worked, stuckstart,
                    stagnationsteps, workbudget, iterations - n;
                    atol = tr.atol)
                judging || (tr.reason = :stagnation; break)
                pending = :stagnation
            end
        else
            stuckstart = 0
        end
        if work + (preconditionerproducts(pc)::Int - products0) >= workbudget
            tr.reason = :work
            break
        end
        # Armijo accepts a step which reduces the merit by a hair, so a
        # hopeless iteration can satisfy it for its whole budget; the
        # progress rule stops it once the residual has stopped coming
        # down, or comes down too slowly for the budget left or for the
        # work the solve has done, or once points below the tolerance have
        # been refused for longer than a root takes (`tracecontracted!`),
        # after one recovery
        if exactforcing && recoverystalled(normF, worked, recoveryentry,
                recoverybefore)
            judging || (tr.reason = :progress; break)
            pending = :progress
        end
        if pending === :none && tracestalled(tr, progressstart;
                remaining = max(iterations - n, 0))
            if exactforcing
                judging || (tr.reason = :progress; break)
                pending = :progress
                continue
            end
            exactforcing = true
            recoveryentry = length(normF)
            judged = progressstart + (recoveryentry - progressstart) ÷ 2
            recoverybefore = log(normF[end]/normF[judged])/
                max(worked[end] - worked[judged], 1)
            progressstart = length(normF)
            tr.deadline = 0
            refresh = true
        end
    end
    # the residual returned is the unweighted one
    weighted && (F .*= weights)
    traceend!(tr, F)
    # the preconditioner's solves the returned point was taken from
    checksolves(pc)

    promoted, perturbed = singularpivots(pc)::NTuple{2,Int} .- pivots
    return IterationInfo(tr, krylovrecord;
        memoryfallback = memoryfallback(pc)::Bool, promoted = promoted > 0,
        perturbedpivots = perturbed)
end

# the work a solve has left of its budget `workbudget` after spending
# `work` Arnoldi steps and the preconditioner products `pc` took since it
# held `products0`; it caps every linear solve, so that none takes the
# solve past its budget
workleft(workbudget, work, pc, products0) =
    workbudget - (work + (preconditionerproducts(pc)::Int - products0))

# the product and the sum of two nonnegative counts, held at
# `typemax(Int)` where they would overflow, so that an unlimited budget,
# `typemax(Int)` steps, stays unlimited
saturatingmul(a::Integer, b::Integer) =
    (p = Base.Checked.mul_with_overflow(Int(a), Int(b)); p[2] ? typemax(Int) : p[1])
saturatingadd(a::Integer, b::Integer) =
    (p = Base.Checked.add_with_overflow(Int(a), Int(b)); p[2] ? typemax(Int) : p[1])

"""
    forcingminimum(::Type{T}; forcing = 1e-10, roundings = 1000)

The default lower clamp `forcingmin` of the forcing terms of
[`nlsolvekrylov!`](@ref) for an iteration in the floating point type `T`:
`forcing`, or `roundings*eps(T)` where that is larger. It is also the
forcing of the exact steps after a recovery or a refused root. A linear
solve in `T` measures its residual only to some rounding units times the
condition of the preconditioned operator, so a reduction of `1e-10`, which
a double precision solve reaches, leaves a single precision one
stagnating, counted as failed and asking for an escalation; a thousand
rounding units, about `1.2e-4` in single precision, leave a margin for the
condition, and double precision keeps `forcing`.
"""
forcingminimum(::Type{T}; forcing = 1e-10,
    roundings = 1000) where {T<:AbstractFloat} = max(forcing, roundings*eps(T))

# The Arnoldi steps and the reduction of the linear residual of a solve
# `o` with a preconditioner rebuilt at the point whose residual norm is
# `normF`: what `StaleBudget` measures a kept preconditioner's solves
# against. A solve which reports no finite reduction asks nothing of them
function freshsolve(o, normF)
    ratio = normF > 0 ? Float64(o.residual/normF) : 1.0
    return max(o.iterations, 1), isfinite(ratio) ? ratio : 1.0
end

# Whether a run of stuck steps from the history entry `start` has
# stalled: its rate per step over its last `steps` steps, the rate the
# preconditioner's own solve brings the residual down at, is flat, or
# cannot reach the tolerance `atol` within a budget of further steps, the
# smaller of the `remaining` Newton steps and those the work left in
# `workbudget` buys at the work per step of the same steps (`ratestalled`).
# `worked` holds the work spent at each entry of the history `normF`
function stuckrunstalled(normF::AbstractVector, worked::AbstractVector,
        start::Integer, steps::Integer, workbudget::Integer,
        remaining::Integer; atol)
    length(normF) - start >= steps || return false
    rate = (normF[end]/normF[end-steps])^(1/steps)
    perstep = (worked[end] - worked[end-steps])/steps
    affordable = perstep > 0 ?
        floor(Int, max(workbudget - worked[end], 0)/perstep) : remaining
    return ratestalled(normF, rate; atol,
        remaining = min(remaining, affordable))
end

# Whether the solve has stalled since the progress rule's recovery at the
# history entry `entry` (`worked` holding the work, Arnoldi steps and
# preconditioner products, spent at each entry of the history `normF`):
# once the work since the recovery reaches the work before it, a residual
# whose reduction per unit of work since the recovery is no better than
# `before`, the reduction per unit of work over the later half of the
# history the progress rule found stalled, and is not accelerating (its
# later half of the work since the recovery no faster than its earlier
# half). The recovery's exact steps can each cost a whole linear budget
# while the residual stays where the progress rule found it, and the
# history it judges from the recovery counts steps, not their work; this
# bounds a failing solve's work after the recovery by its work before it,
# while a crawl which the exact steps speed up, however costly, goes on.
function recoverystalled(normF::AbstractVector, worked::AbstractVector,
        entry::Integer, before::Real)
    entry > 0 || return false
    spent = worked[end] - worked[entry]
    spent >= worked[entry] && spent > 0 || return false
    # accelerating since the recovery: never a stall
    target = worked[entry] + spent/2
    mid = entry
    while mid < length(worked) && worked[mid] < target
        mid += 1
    end
    if entry < mid < length(normF)
        r1 = log(normF[mid]/normF[entry])/max(worked[mid] - worked[entry], 1)
        r2 = log(normF[end]/normF[mid])/max(worked[end] - worked[mid], 1)
        r2 < r1 && return false
    end
    return log(normF[end]/normF[entry])/spent >= before
end

# the record of a linear solve `o` of Newton step `n` at the residual norm
# `normF`; the step's outcome is filled in once the line search is done
function krylovsolverecord(o, n, role, normF, forcing, refreshed, stagnated,
        tstart, pc)
    return KrylovSolveInfo(; iteration = n, role = role, normF = normF,
        forcing = forcing,
        residualratio = normF > 0 ? o.residual/normF : NaN,
        iterations = o.iterations, cycles = o.cycles, reason = o.reason,
        refreshed = refreshed, escalated = false, stagnated = stagnated,
        slope = NaN, alpha = NaN, backtracks = 0, armijo = false,
        time = time() - tstart, escalationrequested = false,
        exact = isexactpreconditioner(pc),
        precondtime = get(o, :precondtime, NaN),
        products = get(o, :products, 0),
        preconditionerproducts = preconditionerproducts(pc))
end
