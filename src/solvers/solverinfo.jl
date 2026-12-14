# The per-stage diagnostic records every solver returns, and the stall
# diagnostics (`stallmessage`, `residualstalled`) they are read with.

"""
    AbstractStageInfo

The supertype of every per-stage diagnostic record stored in the `stages`
vector of a `SolverInfo`. Each solver contributes its own concrete record
type instead of adding fields to a shared struct: [`IterationInfo`](@ref)
for the Newton family (with the Krylov linear-solve records where the
solver is `nlsolvekrylov!`), `StagedStageInfo` for the source continuation
driver, and future methods add their own. Every record follows two field
conventions so generic reporting works across methods -- `converged::Bool`
and `iterations::Int` -- and everything else belongs to the record type
itself.
"""
abstract type AbstractStageInfo end

"""
    SolverInfo(stages, initialresidual, finalresidual, converged,
        sourcefold, rtol, atol, precision)

Diagnostics describing the nonlinear solution process of
[`hbnlsolve`](@ref).

# Fields
- `stages`: the per-stage records (subtypes of `AbstractStageInfo`), one
    for each invocation of the nonlinear solver, in the order they ran.
    The direct and Krylov solvers record one [`IterationInfo`](@ref);
    `method = Staged()` records one [`StagedStageInfo`](@ref) per
    attempted continuation stage, each carrying its inner solver records.
    Every record has `converged` and `iterations` fields; the rest is
    method specific.
- `initialresidual`: the norm of the residual at the initial value.
- `finalresidual`: the norm of the residual at the returned solution.
- `converged`: whether the solve converged. A [`Staged`](@ref) solve has
    converged when the point it returns, its final solve's or its
    evaluation's at full drive on the finest grid, meets the tolerance.
- `sourcefold`: `NaN`, except for a [`Staged`](@ref) solve which found the
    solution branch ending below the requested drive, where it is the last
    drive fraction the continuation converged at.
- `rtol`, `atol`: the tolerances each equation of the returned point was
    held to, relative to the currents of its own elements and in amperes
    (see [`hbnlsolve`](@ref)), and
- `precision`: the arithmetic whose rounding an equation was met at where
    it is above them; for a [`Staged`](@ref) or [`Fallback`](@ref) solve,
    those of its final attempt.
"""
struct SolverInfo
    stages::Vector{AbstractStageInfo}
    initialresidual::Float64
    finalresidual::Float64
    converged::Bool
    sourcefold::Float64
    rtol::Float64
    atol::Float64
    precision::DataType
end

"""
    KrylovSolveInfo

Diagnostics for a single linear solve of [`nlsolvekrylov!`](@ref).

There is one record per GMRES call, not per Newton step. A Newton step can
contain up to three: the first solve, a refresh-and-retry when the
preconditioner has drifted, and a rescue solve when the resulting direction is
not a descent direction. Recording per solve rather than per step is what makes
the retry structure visible; a one-entry-per-step vector cannot express it, and
the extra solves are exactly where the expensive failures hide.

# Fields
- `iteration`: the outer Newton step this solve belongs to. Repeated values
    mark a retry or a rescue.
- `role`: `:step` for the solve which produces the step, `:retry` for the
    refresh-and-retry after a solve that did not reach tolerance, `:rescue`
    for the solve after a non-descent direction, `:accept` for the solve
    whose correction certified the point as a root, which took no step.
- `normF`: the nonlinear residual norm at the point of the solve, the right
    hand side norm.
- `forcing`: the requested relative tolerance, the Eisenstat-Walker forcing
    term for this step, or for a kept preconditioner's solve after a damped
    step under [`StaleBudget`](@ref) the smaller reduction the solve after
    its rebuild reached, which it is asked for.
- `residualratio`: the *achieved* explicit linear residual ratio. The pair
    (`forcing`, `residualratio`) is the diagnosis of an oversolving or
    undersolving forcing sequence: a loose `forcing` satisfied in one
    iteration at a `residualratio` near one is a solve that did almost
    nothing while reporting success.
- `iterations`, `cycles`, `reason`: as returned by [`gmres!`](@ref).
- `refreshed`: whether the preconditioner was rebuilt immediately before this
    solve.
- `escalated`: whether [`escalatepreconditioner!`](@ref) grew the
    preconditioner after this solve.
- `stagnated`: whether the step was discarded and replaced by the
    preconditioner solve.
- `slope`: `dot(F, J*deltax)/normF^2`, a scale free measure of direction
    quality from an exact matrix-free product. `-1` is the Newton direction;
    a small magnitude is a weak descent direction, which is what a loose
    solve against a stale preconditioner produces. `NaN` when not computed.
- `alpha`, `backtracks`, `armijo`: the linesearch outcome for the step this
    solve produced. `armijo` is whether the step meets the Armijo
    condition of the search ([`Backtracking`](@ref)), false for the best
    decreasing trial of a search none of whose trials met it. A step of
    the `rescale` trial, one more than the search's `maxbacktracks`, counts
    toward the stall (`maxfailures`) whether or not it meets the
    condition.
- `time`: seconds since the start of the nonlinear solve, so that the
    residual history can be plotted against wall time with the refreshes and
    escalations marked.
- `escalationrequested`: whether an escalation was requested after this
    solve; with `escalated` false, that is an escalation the preconditioner
    refused: it was exact already, had no larger coupling set to grow into,
    or the grown factors would not fit its memory budget.
- `exact`: whether the preconditioner of this solve was exact
    ([`isexactpreconditioner`](@ref)), with nothing left to grow into.
- `precondtime`: the wall time spent applying the preconditioner in this
    solve.
- `products`, `preconditionerproducts`: the exact operator products this
    linear solve took, and the running count of those the preconditioner
    took itself, a [`Clusters`](@ref) request for its probes. The cost of a
    solve is in these, not in `iterations` alone: every restart cycle
    recomputes the residual.
"""
Base.@kwdef struct KrylovSolveInfo
    iteration::Int
    role::Symbol
    normF::Float64
    forcing::Float64
    residualratio::Float64
    iterations::Int
    cycles::Int
    reason::Symbol
    refreshed::Bool
    escalated::Bool
    stagnated::Bool
    slope::Float64
    alpha::Float64
    backtracks::Int
    armijo::Bool
    time::Float64
    # whether an escalation was requested for this solve; with `escalated`
    # this distinguishes an escalation never requested from one requested
    # and refused
    escalationrequested::Bool
    # whether the preconditioner of this solve was exact, with nothing left
    # to grow into
    exact::Bool
    # wall time applying the preconditioner, which tells a weaker and cheaper
    # preconditioner from a worse one when the iteration counts look alike
    precondtime::Float64
    # exact operator products: those the linear solve took (Arnoldi steps
    # and the residual recomputed at every restart) and, in the running
    # count `preconditionerproducts`, those the preconditioner took itself,
    # for a cluster probe; Arnoldi steps alone understate the cost of a
    # restart
    products::Int
    preconditionerproducts::Int
end

function Base.show(io::IO, ::MIME"text/plain", k::KrylovSolveInfo)
    print(io, "KrylovSolveInfo(", k.iteration, " ", k.role,
        ": |F|=", round(k.normF, sigdigits = 3),
        " eta=", round(k.forcing, sigdigits = 2),
        " achieved=", round(k.residualratio, sigdigits = 2),
        " its=", k.iterations, "/", k.cycles, " ", k.reason,
        k.refreshed ? " refreshed" : "",
        k.escalated ? " escalated" :
            (k.escalationrequested ? " escalation-refused" : ""),
        " products=", k.products,
        k.stagnated ? " stagnated" : "",
        " slope=", round(k.slope, sigdigits = 2),
        " alpha=", round(k.alpha, sigdigits = 2),
        k.armijo ? "" : " (non-Armijo)", ")")
end

"""
    IterationInfo(converged, iterations, normresidual, alpha, backtracks,
        krylov, reason; memoryfallback = false, promoted = false,
        perturbedpivots = 0)

Diagnostics recorded for a call of [`nlsolve!`](@ref) or
[`nlsolvekrylov!`](@ref).

# Fields
- `converged`: whether the iterations converged.
- `iterations`: the number of Newton iterations performed.
- `normresidual`: the norm of the residual at the start of each iteration.
- `alpha`: the accepted step size for each iteration.
- `backtracks`: the number of linesearch backtracks for each iteration.
- `krylov`: a `KrylovSolveInfo` record for every linear solve performed by
    [`nlsolvekrylov!`](@ref), with one entry per GMRES call rather than per
    Newton step, so that retries and rescues are visible. Empty for the direct
    solvers, which take each step from a factorization.
- `reason`: why the iteration ended. `:converged`; `:floor` for an
    iteration which converged at the rounding of its residual's
    evaluation, where the point is a root of a circuit within that
    rounding of the one posed and no contraction is measured (as a
    solve iterated in single precision ends at the default tolerances);
    `:precision` where that rounding is more than a thousandth of the
    currents of a connected part of the circuit, whose elements differ by
    more than the arithmetic resolves ([`rowsresolved`](@ref));
    `:iterations` when the
    Newton step budget was spent; `:work` when the Krylov work budget was
    spent (`nlsolvekrylov!` only); `:linesearch` when the Newton direction
    admits no step: a line search with no decrease at all (in
    `nlsolvekrylov!` again after a retry from a rebuilt preconditioner when
    the rebuild can change the step), two in a row with a decrease short of
    the Armijo condition, which is a stall, or a direction which is not a
    descent direction, or whose merit or slope is not finite (in
    `nlsolvekrylov!` after its exact rescue); `:progress` when the residual
    stopped coming down, or comes down too slowly to reach the tolerance
    within the remaining budget or, nearer the tolerance than the start,
    within as many steps again as the solve has taken, and its rate is not
    improving ([`residualstalled`](@ref)), or when points below the
    tolerance were refused as roots for as many steps as a root takes
    ([`tracecontracted!`](@ref)); a first stall is given a fresh history,
    with a recovery in `nlsolvekrylov!`, a rebuilt preconditioner and exact
    Newton steps, and the stall is reported only if it persists;
    `:stagnation` (`nlsolvekrylov!` only) when steps in a row came from
    linear solves which stagnated against a preconditioner that could not
    change (exact already, its escalation refused or turned off), each took
    little off the residual, and their rate cannot reach the tolerance
    within the remaining budget; `:memory` (`nlsolvekrylov!` only) when
    reduced precision factors of the preconditioner met a singular pivot
    and the memory budget refused them in the iteration's precision
    ([`refactorize!`](@ref)); `:nonfinite` when the residual norm at
    the starting point is not finite, which ends the iteration before any
    step; `:external` for an [`ExternalSolver`](@ref) which reported
    failure or whose point was not certified as a root. [`stallmessage`](@ref)
    spells each out.
- `stall`: for `:stagnation`, which case held at the step which ended the
    solve, read off its `krylov` records: `:exact`, the preconditioner
    exact with nothing left to grow into; `:refused`, its escalation
    refused (`escalationrequested`), by the memory budget for the
    package's preconditioners; `:off`, its escalation turned off (neither,
    since with escalation on every linear solve which misses its tolerance
    asks for one). `:none` otherwise.
- `memoryfallback`: whether the preconditioner ran out of device memory
    and fell back: the full Jacobian an [`Automatic`](@ref) preconditioner
    attempted, while it was built or first factorized, to
    [`Clusters`](@ref) ([`updatepreconditioner!`](@ref)), or a grown
    coupling set, while it was built, analyzed or first factorized, to the
    set it had, which then grows no more ([`growcoupling!`](@ref));
    `false` for every other solve.
- `promoted`, `perturbedpivots`: the recoveries of the preconditioner
    from a singular pivot during the solve ([`refactorize!`](@ref)):
    whether reduced precision factors were promoted to the iteration's
    precision and the pivots the factors perturbed, summed over its
    factorizations, cuDSS's replaced pivots among them; for the direct
    method, the pivots its factorizations replaced. cuDSS's count is read
    where the factorization is waited for to set the refinement of its
    solves, which a [`CUDSSFactorization`](@ref) with `ir_n_steps = 0`
    does not, and reads zero then. None is warned about; a
    promotion the memory budget refused ends the solve with the reason
    `:memory`.
"""
struct IterationInfo <: AbstractStageInfo
    converged::Bool
    iterations::Int
    normresidual::Vector{Float64}
    alpha::Vector{Float64}
    backtracks::Vector{Int}
    krylov::Vector{KrylovSolveInfo}
    reason::Symbol
    stall::Symbol
    memoryfallback::Bool
    promoted::Bool
    perturbedpivots::Int
end
IterationInfo(converged, iterations, normresidual, alpha, backtracks, krylov,
    reason; memoryfallback::Bool = false, promoted::Bool = false,
    perturbedpivots::Integer = 0) =
    IterationInfo(converged, iterations, normresidual, alpha, backtracks,
        krylov, reason, stallcase(reason, krylov), memoryfallback, promoted,
        perturbedpivots)

# the case of a stagnation, from the records of the step which ended the
# solve, its rescue included; read where the records are made, so that the
# warning is a choice among sentences
function stallcase(reason::Symbol, krylov::Vector{KrylovSolveInfo})
    reason === :stagnation && !isempty(krylov) || return :none
    n = last(krylov).iteration
    any(k -> k.iteration == n && k.exact, krylov) && return :exact
    any(k -> k.iteration == n && k.escalationrequested, krylov) && return :refused
    return :off
end
"""
    RefinementInfo(recovered, checked, unresolved)
    RefinementInfo(; recovered = 0, checked = 0, unresolved = 0)

The record of the checked solves of a linearized sweep, each accepted at
a componentwise backward error of ten epsilons. On the host, `checked`
counts the solves measured against the assembled matrix and refined,
every solve by default and with `StructuredFactorization(check = false)`
only those of factors whose matching moved a row block or does not suit
the frequency's values and those whose solution is not finite, and
`recovered` the frequencies factorized again because a node block was
singular or a solve missed the acceptance: by structured factors with a
matching and a plan of their own as on a device, searched at a worker's
first recovery and kept for its later ones where the matching suits
their values, then by KLU, and for a [`KLUFactorization`](@ref) with
pivots of the frequency's own values. A sweep on a device, through its
structured factors or cuDSS's, counts as `checked` the frequencies whose
solves in the batch missed the acceptance and as `recovered` those it
factorized again, each on its own with a matching of its own values,
which is every frequency it checked (see [`resolvematched!`](@ref)). On
both, `unresolved` counts the frequencies whose solves still miss the
acceptance, whose outputs are `NaN` and which one warning names:
`recovered > 0` says a recovery ran, and `unresolved > 0` that some
outputs are `NaN`.
"""
struct RefinementInfo
    recovered::Int
    checked::Int
    unresolved::Int
end
RefinementInfo(; recovered::Integer = 0, checked::Integer = 0,
    unresolved::Integer = 0) =
    RefinementInfo(Int(recovered), Int(checked), Int(unresolved))

# the record of the solves of two records
mergerefinement(a::RefinementInfo, b::RefinementInfo) =
    RefinementInfo(a.recovered + b.recovered, a.checked + b.checked,
        a.unresolved + b.unresolved)

"""
    NewtonTrace{T}

The record and the acceptance rules shared by the two Newton loops,
[`nlsolve!`](@ref) and [`nlsolvekrylov!`](@ref): the residual norm history,
the step lengths and backtrack counts of every trial, the count of
consecutive line searches which returned the best decreasing trial rather
than an Armijo step, the tolerance, and why the iteration ended. The loops
differ in how they compute a direction and in what they do about a stall;
what a step is, when the iteration has converged and when repeated short
steps are a stall, they share here, through [`tracestart!`](@ref),
[`tracetrial!`](@ref), [`tracestep!`](@ref) and [`tracestalled`](@ref).
The history vectors are the ones the [`IterationInfo`](@ref) of the solve
reports, so a loop may read `normresidual` directly for its forcing terms
and records.

# Fields
- `normresidual`: the residual norm at the starting point and after every
    step taken.
- `alpha`, `backtracks`: per trial, the step length and the trial
    evaluations after the first.
- `atol`: the tolerance in force, the absolute one or the relative one
    times the initial norm, whichever is larger; under a `scale`, the norm
    the residual would have with its largest equation at its tolerance,
    at the last point.
- `relative`: whether the relative one is larger, so that the tolerance
    asks for a reduction of the residual rather than for a root.
- `scale`, `met`, `floored`, `excused`, `rounded`: the scale of the
    residual, equation by equation ([`rowverdict`](@ref)), held untyped
    and read once a step, or `nothing`, for which the norm decides;
    whether the last point met it; whether it did so by the rounding of
    its equations' terms, recorded with the reason `:floor`; whether only
    some equations were beyond their tolerances within that rounding, so
    that the point is a root only by the contraction of the correction of
    the others ([`tracecontracted!`](@ref)), where otherwise the residual
    alone decides; and whether every equation there is within that
    rounding, a start's included.
- `deadline`: the length of the history at which a solve which refused a
    point as a root ends ([`tracecontracted!`](@ref)), zero while none
    is refused.
- `maxbacktrackfailures`, `backtrackfailures`: the stall threshold and the
    consecutive count against it.
- `converged`, `reason`: the outcome.
"""
mutable struct NewtonTrace{T<:Real}
    const normresidual::Vector{T}
    const alpha::Vector{T}
    const backtracks::Vector{Int}
    atol::T
    relative::Bool
    scale::Any
    met::Bool
    floored::Bool
    excused::Bool
    rounded::Bool
    deadline::Int
    const maxbacktrackfailures::Int
    backtrackfailures::Int
    converged::Bool
    reason::Symbol
end

function NewtonTrace{T}(maxbacktrackfailures::Integer) where {T<:Real}
    return NewtonTrace{T}(T[], T[], Int[], zero(T), false, nothing, false,
        false, false, false, 0, Int(maxbacktrackfailures), 0, false,
        :iterations)
end

# The verdict of the scale at the point `x` whose residual `F` holds, the
# last of the history. The rounding of every equation's terms, or of the
# evaluation of every connected part (`rowsatrounding`), ends an
# iteration; a point some equations of which are beyond their tolerances
# within the rounding of their terms, `excused`, is a root only by the
# contraction of the others (`tracecontracted!`). At the point it starts
# from, `start`, only the tolerances are read, for the step it takes from
# there. The tolerance in force is
# the norm the residual would have with its largest equation at its
# tolerance, which the rules that project the history of the norm take,
# and the norm itself where the rounding met it.
function traceverdict!(tr::NewtonTrace{T}, F, x, start::Bool) where {T}
    ratio, met, atfloor = rowverdict(tr.scale, F, x)::Tuple{Float64,Bool,Bool}
    tr.met = start ? ratio <= 1 : met
    tr.rounded = atfloor
    ended = atfloor || rowsatrounding(tr.scale, F)::Bool
    tr.floored = !start && tr.met && (ended || ratio > 1)
    tr.excused = tr.floored && !ended
    tr.atol = T(normtolerance(tr.scale, tr.normresidual[end], tr.met))
    return nothing
end

"""
    tracestart!(tr::NewtonTrace, F, atol, rtol; scale = nothing, x = nothing)

Begin the record at a point whose residual `F` holds: the history is
emptied and the tolerance fixed at `atol` or `rtol*norm(F)`, whichever is
larger. With a `scale` the verdict at the point `x` is its own, equation
by equation ([`rowverdict`](@ref)), here and at every step, and neither
`atol` nor `rtol` is read.
A start is not a root by its residual: one which meets the tolerance has
no step behind it to show that it is near one, and the iteration takes
its step from it as from any other point ([`tracemet`](@ref) says
whether it met). Only a residual which is exactly zero ends the
iteration there, converged, or refused with the reason `:precision` where
its equations are not resolved ([`rowsresolved`](@ref)).
A norm which is not finite, from an entry which is not or from finite
entries whose norm overflows, scales no relative tolerance and admits no
step: the iteration ends there, not converged, with the reason
`:nonfinite`, and the tolerance is `atol`. Returns whether the iteration
has ended.
"""
function tracestart!(tr::NewtonTrace{T}, F, atol, rtol; scale = nothing,
        x = nothing) where {T}
    empty!(tr.normresidual); empty!(tr.alpha)
    empty!(tr.backtracks)
    tr.backtrackfailures = 0
    tr.deadline = 0
    tr.converged = false
    tr.reason = :iterations
    normF = norm(F)
    push!(tr.normresidual, normF)
    tr.scale = scale
    tr.met = tr.floored = tr.excused = tr.rounded = false
    if isnothing(scale)
        tr.relative = isfinite(normF) && T(rtol)*normF > T(atol)
        tr.atol = tr.relative ? T(rtol)*normF : T(atol)
    else
        tr.relative = false
        tr.atol = zero(T)
        isfinite(normF) && traceverdict!(tr, F, x, true)
    end
    isfinite(normF) || (tr.reason = :nonfinite; return true)
    iszero(normF) || return false
    traceaccept!(tr)
    return true
end

"""
    tracemet(tr::NewtonTrace)

Whether the last residual of the history meets the tolerance in force,
by the norm or, under a scale, equation by equation; a norm which is not
finite meets none. It is no verdict: a point which meets the tolerance
is a root only with a certificate ([`tracestep!`](@ref),
[`tracecontracted!`](@ref)).
"""
function tracemet(tr::NewtonTrace)
    r = tr.normresidual[end]
    return isfinite(r) && (isnothing(tr.scale) ? r <= tr.atol : tr.met)
end

# the last point accepted as a root: by the rounding of its residual,
# the reason `:floor`, or by a reduction asked for or a contraction shown;
# refused, with the reason `:precision`, where the rounding of a part of
# the circuit swamps its currents (`rowsresolved`). Returns whether it was.
function traceaccept!(tr::NewtonTrace)
    tr.converged = traceresolved(tr)
    tr.reason = !tr.converged ? :precision : tr.floored ? :floor : :converged
    return tr.converged
end
traceresolved(tr::NewtonTrace) =
    isnothing(tr.scale) || rowsresolved(tr.scale)::Bool

"""
    tracetrial!(tr::NewtonTrace, alpha, backtracks)

Record the outcome of one line search: the step length it returned (zero
when no trial decreased the merit) and the trial evaluations after its
first. Recorded before it is known whether the step is taken, since a
zero step is not.
"""
function tracetrial!(tr::NewtonTrace, alpha, backtracks)
    push!(tr.alpha, alpha)
    push!(tr.backtracks, backtracks)
    return nothing
end

"""
    tracestep!(tr::NewtonTrace, F, accepted::Bool; x = nothing)
    tracestep!(tr::NewtonTrace, normF::Real, accepted::Bool; F = nothing,
        x = nothing)

Record the step taken to the point `x` whose residual `F` holds, or whose
residual norm is `normF`: the norm is appended, the tolerance is decided
on it, or by the trace's scale on `F` at `x`, and the consecutive line
searches which returned the best decreasing trial rather than an Armijo
accepted step are counted, an accepted step resetting the count so that
an isolated failure in an otherwise recovering solve is ignored. Returns
- `:ended` where the residual alone decides: the point is accepted, or
  refused with the reason `:precision` where its equations are not
  resolved ([`rowsresolved`](@ref)). A relative tolerance in force asks for a reduction, not for
  a root, and a residual within the rounding of its evaluation
  ([`rowverdict`](@ref), [`rowsatrounding`](@ref)) is as small as the
  arithmetic makes it, a root of a circuit within that rounding of the
  one posed, recorded with the reason `:floor`;
- `:met` where the point meets the tolerance and is a root only if the
  Newton correction there contracts ([`tracecontracted!`](@ref));
- `:linesearch` when the count reached `maxbacktrackfailures`, which is a
  stall recorded as the reason; or `:continue`.
"""
tracestep!(tr::NewtonTrace, F, accepted::Bool; x = nothing) =
    tracestep!(tr, norm(F), accepted; F, x)
function tracestep!(tr::NewtonTrace, normF::Real, accepted::Bool;
        F = nothing, x = nothing)
    push!(tr.normresidual, normF)
    isnothing(tr.scale) || (isfinite(normF) ? traceverdict!(tr, F, x, false) :
        (tr.met = tr.floored = tr.excused = tr.rounded = false))
    if tracemet(tr)
        (tr.relative || (tr.floored && !tr.excused)) ||
            !traceresolved(tr) || return :met
        traceaccept!(tr)
        return :ended
    end
    # a step the line search shortened, to a point whose residual is
    # within the rounding of its evaluation part by part, is the last
    if (!accepted || (!isempty(tr.backtracks) && tr.backtracks[end] > 0)) &&
            tracerounded!(tr, F)
        return :ended
    end
    if accepted
        tr.backtrackfailures = 0
    else
        tr.backtrackfailures += 1
        if tr.backtrackfailures >= tr.maxbacktrackfailures
            tr.reason = :linesearch
            return :linesearch
        end
    end
    return :continue
end

# A step which finds no decrease from the point held, whose residual is
# `F`, ends the solve: a stall, or, where every equation there is within
# the rounding of its own terms, or the residual within that of its
# evaluation part by part, which no step can improve, convergence.
# So a start is not taken for a root on its rounding alone, without a
# step having been tried.
function tracenodecrease!(tr::NewtonTrace, F = nothing)
    tr.rounded || tracerounded!(tr, F) || (tr.reason = :linesearch)
    if tr.rounded
        tr.floored = true
        traceaccept!(tr)
    end
    return nothing
end

# whether the residual `F` at the last verdict's point, some equation of
# which is beyond its tolerance, is within the rounding of its evaluation
# part by part (`rowsatrounding`), where the iteration ends; a point whose
# equations are all within tolerance is left to the test of its
# contraction
function tracerounded!(tr::NewtonTrace, F)
    (isnothing(tr.scale) || isnothing(F) || tr.met) && return false
    rowsatrounding(tr.scale, F)::Bool || return false
    tr.rounded = tr.floored = true
    traceaccept!(tr)
    return true
end

# The end of an iteration at the point its last step reached, whose
# residual is `F`. Full steps may go on decreasing a residual of rounding
# alone until the solve gives up, by whichever of its limits: such a point
# is converged (`tracerounded!`).
function traceend!(tr::NewtonTrace, F)
    (tr.converged || tr.reason === :precision || length(tr.normresidual) < 2 ||
        !isfinite(tr.normresidual[end])) || tracerounded!(tr, F)
    return nothing
end

# the contraction a step which meets the tolerance must show for the point
# it reaches to be accepted as a root (`tracecontracted!`)
const MAXCONTRACTION = 1/4

# the reduction of the residual the linear solve of a Newton correction
# must reach for the correction to certify a root (`tracecontracted!`)
const CERTIFICATEFORCING = 1/8

"""
    tracecontracted!(tr::NewtonTrace, correction, steplength;
        maxcontraction = MAXCONTRACTION, iteratenorm = 0)

The verdict on a point which a step of length `steplength` reached and
whose residual meets the tolerance (`:met` of [`tracestep!`](@ref)):
it is a root, recorded as converged, when the Newton correction there,
of norm `correction`, is at most `maxcontraction` times the step. The
correction is the step the iteration would take next: the residual at
the point solved with the Jacobian at the point, by a factorization of
it or by a linear solve with its exact product which brought the true
linear residual to `CERTIFICATEFORCING` of the residual or
below; a caller whose solve missed that hands `Inf`, which certifies
nothing. A correction from a preconditioner alone, or from the Jacobian
of the point the step left, does not certify: at a fold the latter's
ratio to the step tends to the bound itself.

The ratio of the correction to the step, the contraction `Θ`, goes to
zero at a regular root, as fast as the residual, to one half at a
singular one, where every Newton step halves the error, and above one
where the iterate creeps along a valley of the residual whose floor lies
below the tolerance; a point whose residual meets the tolerance there is
not near a root. The bound of one quarter is a factor of two below the
singular rate, and a correction whose solve left an eighth of the
residual holds seven eighths of Newton's along the direction a nearly
singular Jacobian leaves, so that it stays above the bound there. A
point refused leaves the iteration not converged, with the reason
`:iterations` until it ends otherwise; the correction is the step the
iteration takes from it. Returns whether the point was accepted.

A residual already below the tolerance projects no steps to it, so the
progress rule cannot end a solve which keeps refusing points there. The
first refusal sets `tr.deadline` instead, which [`tracestalled`](@ref)
reports as a stall. Toward a regular root or a fold Newton contracts by
one half or better, so each further step is at most half the last, and
the step falls below the rounding of the iterate, `eps` times
`iteratenorm`, within `log2(steplength/(eps*iteratenorm))` further steps:
a solve which has accepted none by then is not converging to a root. The
count is at most `log2(1/eps)`, 52 steps in double precision, which a zero
`iteratenorm`, the default, gives.
"""
function tracecontracted!(tr::NewtonTrace{T}, correction, steplength;
        maxcontraction = MAXCONTRACTION, iteratenorm = 0) where {T}
    correction <= maxcontraction*steplength && return traceaccept!(tr)
    tr.converged = false
    tr.reason = :iterations
    if tr.deadline == 0
        # a zero `iteratenorm` gives the most halvings there are
        h = steplength/(eps(T)*iteratenorm)
        halvings = isnan(h) ? 0.0 : clamp(log2(h), 0, -log2(eps(T)))
        tr.deadline = length(tr.normresidual) + ceil(Int, halvings)
    end
    return false
end

"""
    takecorrection!(tr::NewtonTrace, fj!, F, x, correction, Fnext, xnext)

Take the Newton correction which accepted the point `x`
([`tracecontracted!`](@ref)), solved for already: `x`, its residual `F`
and the last entry of the record move to the point `x - correction` where
its residual is no larger, meets the tolerance and is resolved
([`rowsresolved`](@ref)), and stay where they are otherwise. A tolerance on the residual leaves an error in the state as
much larger as the equations are ill conditioned, on a resonance by its
quality factor, and the correction is that error to first order. It costs
the evaluation of one residual and is no step of the budget. `Fnext` and
`xnext` are scratch.
"""
function takecorrection!(tr::NewtonTrace, fj!, F, x, correction, Fnext, xnext)
    xnext .= x .- correction
    fj!(Fnext, nothing, xnext)
    normF = norm2(Fnext)
    held = normF <= tr.normresidual[end]
    if held && !isnothing(tr.scale)
        held = rowverdict(tr.scale, Fnext, xnext)[2]::Bool && traceresolved(tr)
        held || rowverdict(tr.scale, F, x)
    end
    if held
        copyto!(x, xnext)
        copyto!(F, Fnext)
        tr.normresidual[end] = normF
        isnothing(tr.scale) || (tr.atol = normtolerance(tr.scale, normF, true))
    else
        # the system the outputs read is left at the point returned
        fj!(nothing, nothing, x)
    end
    return nothing
end

"""
    tracestalled(tr::NewtonTrace, start::Integer; remaining = nothing)

[`residualstalled`](@ref) on the recorded history from `start`, against
the tolerance in force, `remaining` further steps when a budget is given,
and the steps taken since the solve started; or a
history which reached the deadline a refused point set
([`tracecontracted!`](@ref)).
A loop which recovers from the stall clears the deadline, and the next
refusal sets another.
"""
tracestalled(tr::NewtonTrace, start::Integer; remaining = nothing) =
    (tr.deadline > 0 && length(tr.normresidual) >= tr.deadline) ||
    residualstalled(tr.normresidual, start; atol = tr.atol, remaining)

# whether a solve whose record is `info` took a damped step: a line search
# step below one, or one which backtracked
dampedstep(info::IterationInfo) =
    any(i -> info.alpha[i] < 1 || info.backtracks[i] > 0, eachindex(info.alpha))

# whether the primary of a `Fallback` whose solve ended with `info` within a
# budget of `iterations` Newton steps falls back: its Newton iteration, the
# last record, stalled in its line search or its progress after a damped
# step, with steps left; a stall with full steps only would be retraced
fallsback(info::SolverInfo, iterations) = !info.converged &&
    !isempty(info.stages) && last(info.stages) isa IterationInfo &&
    last(info.stages).reason in (:linesearch, :progress) &&
    dampedstep(last(info.stages)) && stepsof(info) < iterations
# the Newton steps of a solve's records; every record counts them in an
# `Int`, asserted since the records are held abstractly, so that the steps
# left to a fallback, and the solve handed them, have a concrete type
stepsof(info::SolverInfo) = sum(s -> s.iterations::Int, info.stages; init = 0)

"""
    IterationInfo(tr::NewtonTrace, krylov = KrylovSolveInfo[];
        memoryfallback = false, promoted = false, perturbedpivots = 0)

The record of a solve from its trace, with the Krylov records of
[`nlsolvekrylov!`](@ref) when there are any.
"""
function IterationInfo(tr::NewtonTrace, krylov = KrylovSolveInfo[];
        memoryfallback::Bool = false, promoted::Bool = false,
        perturbedpivots::Integer = 0)
    return IterationInfo(tr.converged, length(tr.alpha),
        tr.normresidual, tr.alpha, tr.backtracks, krylov, tr.reason;
        memoryfallback, promoted, perturbedpivots)
end

"""
    stallmessage(reason::Symbol)
    stallmessage(info)

The sentence behind a `reason` of an [`IterationInfo`](@ref), for the
warning a solve which did not converge issues; a reason it does not know
(`:converged`, `:unspecified`) is reported as `reason <name>`. Given the
record of a stage, the sentence for `:stagnation` says which of three
cases held at the step which ended the solve, the record's `stall`: the
preconditioner exact, with nothing left to grow into; its escalation
refused, by the memory budget for the package's preconditioners; or its
escalation turned off.
"""
stallmessage(info) = stallmessage(info.reason)
stallmessage(info::IterationInfo) = info.stall === :exact ?
    "the linear solves stagnated against an exact preconditioner, with nothing left to grow into, and the steps they left came down too slowly to reach the tolerance within the remaining budget (a stall; a continuation may get further)" :
    info.stall === :refused ?
    "the linear solves stagnated against a preconditioner whose escalation was refused, by the memory budget or for want of a larger setting, and the steps they left came down too slowly to reach the tolerance within the remaining budget (a stall; more memory, which lets a preconditioner with more coupling fit, or a continuation may get further)" :
    info.stall === :off ?
    "the linear solves stagnated against a preconditioner whose escalation is turned off, and the steps they left came down too slowly to reach the tolerance within the remaining budget (a stall; escalation, a preconditioner with more coupling or a continuation may get further)" :
    stallmessage(info.reason)
function stallmessage(reason::Symbol)
    reason === :iterations && return "the Newton iteration budget was spent"
    reason === :work && return "the Krylov work budget (`iterations` restart lengths of Arnoldi steps and preconditioner products) was spent"
    reason === :precision && return "the rounding of some equations is a large part of the currents they solve for: an element of the circuit, such as a very small resistance or inductance between two nodes, or a very large resistance which alone carries a current, cannot be resolved beside the others in this precision (join nodes rather than link them by a negligible impedance, and solve in double precision)"
    reason === :linesearch && return "the line search found no sufficient decrease along the Newton direction (a stall)"
    reason === :stagnation && return "the linear solves stagnated against a preconditioner which could not grow, exact already, its escalation refused or turned off, and the steps they left came down too slowly to reach the tolerance within the remaining budget (a stall; a preconditioner with more coupling or a continuation may get further)"
    reason === :progress && return "the residual stopped coming down, or comes down too slowly for the remaining budget or, nearer the tolerance than the start, for as many steps again as the solve has taken, and its rate is not improving, or below the tolerance no step contracted toward a root (a stall; the recovery did not help)"
    reason === :memory && return "the single precision factors of the preconditioner met a singular pivot, and the memory budget refused them in double precision (more memory, or a preconditioner with less coupling, may get further)"
    reason === :nonfinite && return "the residual norm at the starting point is not finite, so no step was taken"
    reason === :external && return "the external solver reported failure, or returned a point which a Newton step from it did not show to be a root"
    return "reason $(reason)"
end

# the residual history the stall rule needs before it judges: long enough
# for the plateaus a solve crosses on its way into a Newton basin to end
# within it
const STALLHISTORY = 20

"""
    residualstalled(normF::AbstractVector, start::Integer,
        history::Integer = STALLHISTORY; atol = nothing, remaining = nothing)

Whether the residual history `normF[start:end]` has stalled. The whole
history from `start` is judged, once it is at least `history` points
long: it is split in half and a geometric rate taken over each. A later
rate better than the earlier one is an iteration accelerating into a
Newton basin, never a stall. Otherwise the residual has stalled when it
is flat or rising, and, given the tolerance `atol`, when the steps its
later rate projects to the tolerance, `log(atol/normF)/log(rate)`, exceed
the budget of `remaining` further steps, or exceed the steps the solve
has taken since it started at `normF[1]`, `length(normF) - 1`, once its
residual is nearer the tolerance than that initial residual in ratio
(past their geometric mean). A plateau after a long descent is
judged against the whole descent, so it is a stall only once it is long
enough to bring the later rate to one, or to project the remainder past
the steps taken; a caller which wants a fresh judgement moves `start`
forward, as the Krylov loop does after its recovery, and the steps taken
still count from the start of the history.

The projections are what end a solve whose line search keeps finding a
decrease: along a descent direction a short enough step always meets the
Armijo condition, and the residual can creep for the whole iteration
budget without its rate reaching one. The second compares what is left
of the solve with what it has done, in distance and in work: one which
has covered more of the ratio from its initial residual to the tolerance
than remains, and needs more steps for the remainder than it took for
everything before, has slowed down where a Newton iteration converging
to a root speeds up. It needs no budget and no rate: a history coming
down at any steady rate projects fewer steps than it has taken once it
is past the geometric mean, and a damped approach from far away, which
the budget alone judges, has not got there. Near a plateau the
projections diverge, so a loop takes them only after giving a first
stall a fresh history: the Krylov loop with a recovery (a rebuilt
preconditioner and exact steps), the direct loop, whose steps are exact
already, with the fresh history alone.
"""
function residualstalled(normF::AbstractVector, start::Integer,
    history::Integer = STALLHISTORY; atol = nothing, remaining = nothing)
    m = length(normF)
    npts = m - start + 1
    npts >= history || return false
    mid = start + (npts - 1) ÷ 2
    k1 = mid - start
    k2 = m - mid
    r1 = (normF[mid]/normF[start])^(1/k1)
    r2 = (normF[end]/normF[mid])^(1/k2)
    # still accelerating: the second half is coming down faster than the
    # first, so whatever it is doing it is not stalled
    r2 < r1 && return false
    return ratestalled(normF, r2; atol, remaining)
end

# Whether a residual history `normF` coming down at `rate` a step has
# stalled: the residual flat or rising, or, given the tolerance `atol`,
# the steps the rate projects to it exceed the `remaining` budget, or the
# steps taken since `normF[1]` once nearer the tolerance than that
# (`residualstalled`, which takes the rate of the later half of its history)
function ratestalled(normF::AbstractVector, rate; atol = nothing,
        remaining = nothing)
    # a residual which is not coming down at all is a stall
    rate >= 1 && return true
    # and without a tolerance nothing else is
    isnothing(atol) && return false
    projected = log(atol/normF[end])/log(rate)
    # a rate which cannot reach the tolerance within the budget
    !isnothing(remaining) && projected > remaining && return true
    # nearer the tolerance than the start, a remainder which takes longer
    # than the whole solve so far
    return normF[end]^2 < normF[1]*atol &&
        projected > length(normF) - 1
end
