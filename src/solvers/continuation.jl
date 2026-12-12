# Continuation of the pump solve in the drive scale: natural continuation,
# Keller's pseudo-arclength continuation and a ramp of damped solves, on the
# residual, the product and the preconditioner of the Newton-Krylov solve,
# so that it runs on any backend and at any tone count. The method
# `Continuation` solves the pump this way.

"""
    AbstractContinuation

Supertype of the paths a [`Continuation`](@ref) follows: [`Natural`](@ref),
[`Arclength`](@ref) and [`Ramp`](@ref).
"""
abstract type AbstractContinuation end

"""
    Natural(; step = 0.02, minstep = 1e-6,
        maxstep = 0.02, maxgrowth = 2.0, maxcontraction = 0.5,
        maxcorrection = 0.5, correctoriterations = 10, maxpoints = 1000,
        forcing = 1e-4, arnoldi = 50)

Natural continuation in the drive scale `tau`: a tangent predictor, an undamped
Newton-GMRES corrector at fixed `tau`, and an affine covariant step control
(Deuflhard, *Newton Methods for Nonlinear Problems*, section 5.1) from the
corrector's first contraction `Theta0 = |dx1|/|dx0|`, the ratio of its
second correction to its first. The predictor is the tangent
`dx/dtau = -J \\ dF/dtau` at the last point, one more linear solve per
point.

A step is accepted when the corrector meets the solve's tolerances, or
ends at the rounding of the residual, within `correctoriterations`, every
contraction is at most `maxcontraction`, and the corrector moved the
predictor by at most `maxcorrection` times the step it took,
`|x - xpred| <= maxcorrection |x - xlast|`: on a smooth
branch the predictor's error falls faster than the step, and a
corrector which lands on another branch keeps that ratio near one. The next
step is the last times `(g(maxcontraction/2)/g(Theta0))^(1/2)`, with
`g(Theta) = sqrt(1 + 4 Theta) - 1` and the exponent that of a predictor
of order two, at most `maxgrowth` times
the last and at most `maxstep`; a rejected step is cut by the same factor,
at most a half. A step below `minstep` ends the walk: a fold, or a branch
too steep to follow in `tau`, lies ahead. A fold pair closer together than
a step, a narrow S of the branch, is stepped over unseen, so `maxstep` is
the resolution of the walk. `maxpoints` bounds the attempts,
rejected ones included. `forcing` is the relative tolerance of each linear
solve of the corrector, and `arnoldi` its Arnoldi steps: one GMRES cycle,
against the preconditioner rebuilt at the predictor, which on the branch
solves in a few steps; a solve which misses the tolerance in a cycle is
taken from a corrector off the branch, and rejects the step rather than
paying for further cycles.
"""
struct Natural <: AbstractContinuation
    step::Float64
    minstep::Float64
    maxstep::Float64
    maxgrowth::Float64
    maxcontraction::Float64
    maxcorrection::Float64
    correctoriterations::Int
    maxpoints::Int
    forcing::Float64
    arnoldi::Int
    function Natural(step, minstep, maxstep, maxgrowth,
            maxcontraction, maxcorrection, correctoriterations, maxpoints,
            forcing, arnoldi)
        checksteps(step, minstep, maxstep, maxgrowth, maxcontraction,
            maxcorrection, correctoriterations, maxpoints, forcing, arnoldi)
        return new(step, minstep, maxstep, maxgrowth,
            maxcontraction, maxcorrection, correctoriterations, maxpoints,
            forcing, arnoldi)
    end
end
Natural(; step = 0.02, minstep = 1e-6,
    maxstep = 0.02, maxgrowth = 2.0, maxcontraction = 0.5,
    maxcorrection = 0.5, correctoriterations = 10, maxpoints = 1000,
    forcing = 1e-4, arnoldi = 50) =
    Natural(step, minstep, maxstep, maxgrowth, maxcontraction, maxcorrection,
        correctoriterations, maxpoints, forcing, arnoldi)

"""
    Arclength(; step = 0.02, minstep = 1e-6, maxstep = 0.02,
        maxgrowth = 2.0, maxcontraction = 0.5, maxcorrection = 0.5,
        minturn = 0.5, correctoriterations = 10, maxpoints = 1000,
        forcing = 1e-4, arnoldi = 50, foldtol = 1e-4, foldrefinements = 8)

Keller's pseudo-arclength continuation of `F(x, tau) = 0`: a tangent
predictor and a Newton corrector on the system bordered by the arclength
condition, `t_x'(x - x_k)/kappa^2 + t_tau (tau - tau_k) = h`, in the norm
`|(dx, dtau)|^2 = |dx|^2/kappa^2 + dtau^2`, with `kappa = |dx/dtau|` at the
start, so that the first tangent lies at 45 degrees. Each corrector step
solves the bordered system by block elimination, `J a = -F` and
`J b = -dF/dtau`, two preconditioned GMRES solves of the Jacobian itself,
so it is matrix free; `b` at the converged point is the next tangent,
`(b, 1)` normalized and oriented along the last.

The steps, their control and their acceptance are those of
[`Natural`](@ref), in the arclength `h`, with a tangent predictor of order
two and the jump test on the distance `|y - ypred|` the corrector moved;
a step whose tangent turns by more than `acos(minturn)` from the last is
rejected too, since a tangent oriented across a sharp turn reverses the
walk and reads as a fold. As there, a fold pair closer together than a step
is stepped over unseen.

A fold is a sign change of the tangent's `tau` component `dtau/ds` between
two accepted points. The walk ends on the first point of the branch at
`to` in the order of travel: the corrector at `to` from the points either
side of it, when a step crosses it. A step with a fold inside it may cross
`to` twice: when its ends both lie short of `to`, the fold is located by
regula falsi in the arclength from the first of them, each trial an
arclength corrector solve, until a trial reaches `to`, or, once both ends
of the bracket lie within `foldtol` of the fold (`|dtau/ds| <= foldtol`),
the drive's slope along the first tangent, at most `1/minturn` where the
tangent turns no further than a step may, bounds the drive over the whole
bracket short of `to` from its ends, by more than the precision of the
drives there (the drive component of one more corrector step at each
end); the bound is tried at every trial once the trial nearest the fold
lies within `foldtol` of it (`|dtau/ds| <= foldtol`), and on the final
bracket. The slopes at the ends bound nothing between them, so the
bracket narrows until that bound decides. A trial past `to` takes
precedence over any bound. A
location which decides neither in `foldrefinements` trials, or before a
trial's corrector fails, ends the walk, not converged,
rather than pass a crossing it cannot rule out. In single precision
(`precision = Float32`) the tangent solves near a fold may not reach the
accuracy `foldtol` asks, so a walk may end at a fold the
same walk in double precision passes. When the trial or the
step's end reaches `to`, the first crossing, between the last point and
that one, is bracketed by regula falsi on the drive, in at most
`foldrefinements` corrector solves, and the walk lands on `to` from the
bracket's ends: a root counts only between them, since near a fold the
corrector at the fixed drive `to` may converge to the other crossing
beside it, and a landing which finds none ends the walk.
"""
struct Arclength <: AbstractContinuation
    step::Float64
    minstep::Float64
    maxstep::Float64
    maxgrowth::Float64
    maxcontraction::Float64
    maxcorrection::Float64
    minturn::Float64
    correctoriterations::Int
    maxpoints::Int
    forcing::Float64
    arnoldi::Int
    foldtol::Float64
    foldrefinements::Int
    function Arclength(step, minstep, maxstep, maxgrowth, maxcontraction,
            maxcorrection, minturn, correctoriterations, maxpoints, forcing,
            arnoldi, foldtol, foldrefinements)
        checksteps(step, minstep, maxstep, maxgrowth, maxcontraction,
            maxcorrection, correctoriterations, maxpoints, forcing, arnoldi)
        (-1 <= minturn < 1 && foldtol > 0 && foldrefinements >= 0) ||
            throw(ArgumentError(lazy"an `Arclength` takes -1 <= `minturn` = $(minturn) < 1, `foldtol` = $(foldtol) > 0 and `foldrefinements` = $(foldrefinements) >= 0."))
        return new(step, minstep, maxstep, maxgrowth, maxcontraction,
            maxcorrection, minturn, correctoriterations, maxpoints, forcing,
            arnoldi, foldtol, foldrefinements)
    end
end
Arclength(; step = 0.02, minstep = 1e-6, maxstep = 0.02, maxgrowth = 2.0,
    maxcontraction = 0.5, maxcorrection = 0.5, minturn = 0.5,
    correctoriterations = 10, maxpoints = 1000, forcing = 1e-4,
    arnoldi = 50, foldtol = 1e-4, foldrefinements = 8) =
    Arclength(step, minstep, maxstep, maxgrowth, maxcontraction,
        maxcorrection, minturn, correctoriterations, maxpoints, forcing,
        arnoldi, foldtol, foldrefinements)

function checksteps(step, minstep, maxstep, maxgrowth, maxcontraction,
        maxcorrection, correctoriterations, maxpoints, forcing, arnoldi)
    (0 < minstep <= step <= maxstep && maxgrowth > 1 &&
        0 < maxcontraction < 1 && maxcorrection > 0 &&
        correctoriterations >= 1 && maxpoints >= 1 && 0 < forcing < 1 &&
        arnoldi >= 1) ||
        throw(ArgumentError(lazy"a continuation takes 0 < `minstep` = $(minstep) <= `step` = $(step) <= `maxstep` = $(maxstep), `maxgrowth` = $(maxgrowth) > 1, 0 < `maxcontraction` = $(maxcontraction) < 1, `maxcorrection` = $(maxcorrection) > 0, `correctoriterations` = $(correctoriterations) >= 1, `maxpoints` = $(maxpoints) >= 1, 0 < `forcing` = $(forcing) < 1 and `arnoldi` = $(arnoldi) >= 1."))
    return nothing
end

"""
    Ramp(; step = 0.25, maxstep = 0.5, minstep = 1e-3, stagesteps = 50,
        maxpoints = 40)

A ramp of the drive: natural continuation in `tau` without a predictor,
each point solved by the damped Newton-Krylov iteration of the inner method
from the root of the point before, in at most `stagesteps` Newton steps. A
point which converges doubles the step, at most `maxstep`, one which does
not halves it; a step below `minstep` ends the walk, and `maxpoints` bounds
the points, rejected ones included. Its damped solves follow the branch
past nearly singular Jacobians where an undamped corrector stops, and stay
on it less surely.
"""
struct Ramp <: AbstractContinuation
    step::Float64
    maxstep::Float64
    minstep::Float64
    stagesteps::Int
    maxpoints::Int
    function Ramp(step, maxstep, minstep, stagesteps, maxpoints)
        (0 < minstep <= step <= maxstep <= 1 && stagesteps >= 1 &&
            maxpoints >= 1) || throw(ArgumentError(
            lazy"a `Ramp` takes 0 < `minstep` = $(minstep) <= `step` = $(step) <= `maxstep` = $(maxstep) <= 1, `stagesteps` = $(stagesteps) >= 1 and `maxpoints` = $(maxpoints) >= 1."))
        return new(step, maxstep, minstep, stagesteps, maxpoints)
    end
end
Ramp(; step = 0.25, maxstep = 0.5, minstep = 1e-3, stagesteps = 50,
    maxpoints = 40) = Ramp(step, maxstep, minstep, stagesteps, maxpoints)

"""
    Continuation(; path = Natural(), inner = NewtonKrylov())

Solve the pump by continuation in the drive scale `tau`: the sources at
nonzero frequency scaled by `tau` from zero to one, the direct current
ones held, along `path`, a [`Natural`](@ref) walk (which stops at a fold
of the branch in `tau`), an [`Arclength`](@ref) walk (which passes folds)
or a [`Ramp`](@ref) of damped solves. The walk runs on the system, the
residual, the matrix free product and the preconditioner of the
Newton-Krylov method `inner`, on its `backend` and at any tone count: the
point at no drive is solved by `inner` from `x0`, and every later one by
the walk's own corrector (by `inner` on a ramp). A drive with no source at
nonzero frequency is not walked: the point at no drive is the point at
every drive.

The walk fails fast. The `iterations` of [`hbnlsolve`](@ref) bound its
work in Newton steps: a corrector step or a preconditioner rebuild counts
one, charged where it is made, the predictor's tangent, the location of a
fold and the landing on full drive included, and the solve at no drive and
the points of a [`Ramp`](@ref) count the Newton steps of `inner`. The
walk ends, not converged
with the reason `:progress`, when its progress stalls (`drivestalled`, the
rule [`residualstalled`](@ref) applies to the residual of a Newton
iteration): its progress is the distance it has travelled per Newton step,
in the drive scale, or in the arclength on an [`Arclength`](@ref) walk,
which around a fold travels far for little change of the drive, and once
it has `STALLHISTORY` points the rate over the later half of them, unless
better than over the earlier half, may not project what remains of the
drive past the steps left. A walk which stops short of full
drive (a [`Natural`](@ref) walk at a fold, or an [`Arclength`](@ref) walk
whose fold location cannot decide whether the branch crosses full drive
inside a step) ends for `:progress` too, and
one which spends its budget for `:iterations`; a start which does not
converge ends the walk for the reason its solve gives. A walk which reaches full
drive is converged, its last point a root at full drive to the solve's
tolerances. Every point is held to them, each equation relative to its
own currents at that point's drive, so that the point at no drive is held
to the direct current sources alone. A walk which does not
reach full drive returns its last accepted point, at the drive scale it
reached, with its residual at full drive as `solverinfo.finalresidual`,
or the start's last iterate, at no drive, when the start did not
converge; its `solverinfo.initialresidual` is the start's, at no drive
(see [`hbnlsolve`](@ref)).

Use it after a solve at full drive which stalls (a fold or a nearly
singular Jacobian between zero drive and the root), or to follow the
branch the drive grows from zero. Composed in a [`Fallback`](@ref)
after the default's two attempts, `Fallback(NewtonKrylov(),
Fallback(NewtonKrylov(linesearch = Backtracking(model = :merit)),
Continuation(path = Ramp())))`, it is the most robust recovery of a
stalled pump solve measured, at the cost the performance notes give; it
is not the default. It is not available through [`hbcache`](@ref), whose
points warm start at full drive, alone or in a `Fallback`.
"""
struct Continuation <: AbstractHBNonlinearSolver
    path::AbstractContinuation
    inner::NewtonKrylov
end
Continuation(; path::AbstractContinuation = Natural(),
    inner::NewtonKrylov = NewtonKrylov()) = Continuation(path, inner)

# whether a method is or holds a `Continuation`, which the cache refuses
hascontinuation(m::AbstractHBNonlinearSolver) = m isa Continuation
hascontinuation(m::Fallback) =
    hascontinuation(m.primary) || hascontinuation(m.fallback)

solverprecision(m::Continuation) = solverprecision(m.inner)

# Whether a walk in the drive scale has stalled, the rule `residualstalled`
# applies to the residual of a Newton iteration, on the distance
# `moved[k]` the walk has travelled in the drive scale after the `k`th of
# its points and its work then, `work[k]` Newton steps, with `remaining`
# of the drive left: judged once the history has `history` points, the
# rate per Newton step over the later half of the points, unless it is
# better than over the earlier half, projects the remainder past the
# `left` steps of the budget. (The second rule of `ratestalled`, a
# remainder projected past the steps taken, has no use here: a walk at a
# steady pace, its step at the path's largest, projects as many steps as
# it has taken at its midpoint.)
function drivestalled(work::AbstractVector{<:Integer},
        moved::AbstractVector{<:Real}, remaining::Real, left::Integer,
        history::Integer = STALLHISTORY)
    m = length(work)
    m >= history || return false
    mid = m ÷ 2
    r1 = moved[mid]/max(work[mid], 1)
    r2 = (moved[m] - moved[mid])/max(work[m] - work[mid], 1)
    r2 > r1 && return false
    r2 <= 0 && return true
    return remaining/r2 > left
end

"""
    DriveScaling(sys, isreal, scale)

The drive of `sys` scaled by `tau` in its sources at nonzero frequency,
the direct current ones held: the system's source vectors and the parts of
them that `scaledrive!` combines, `b(tau) = bdc + tau (b - bdc)`. `isreal`
marks the self conjugate modes, the direct current ones, of one node, the
mask of every node's modes. `scale`, the scale of the residual
([`rowverdict`](@ref)), follows the source at the drive last set.
"""
struct DriveScaling{V<:AbstractVector,C<:AbstractVector,H<:AbstractVector}
    bnmr::V
    bnm::C
    dcr::V
    pumpr::V
    dc::C
    pump::C
    # host copies of `dc` and `pump`, which the scale reads
    hostdc::H
    hostpump::H
    scale::ErasedScale
end

function DriveScaling(sys, isreal::BitVector, scale::ErasedScale)
    b = Array(sys.bnm)
    bdc = copy(b)
    nm = length(isreal)
    for i in eachindex(bdc)
        isreal[(i - 1) % nm + 1] || (bdc[i] = 0)
    end
    bdcr = complex_to_real(bdc, isreal)
    dcr = copyto!(similar(sys.bnmr), convert(Vector{eltype(sys.bnmr)}, bdcr))
    dc = copyto!(similar(sys.bnm), convert(Vector{eltype(sys.bnm)}, bdc))
    return DriveScaling(sys.bnmr, sys.bnm, dcr, sys.bnmr .- dcr, dc,
        sys.bnm .- dc, bdc, b .- bdc, scale)
end

function scaledrive!(d::DriveScaling, tau::Real)
    t = eltype(d.bnmr)(tau)
    @. d.bnmr = d.dcr + t*d.pumpr
    @. d.bnm = d.dc + t*d.pump
    scalesource!(d.scale, d.hostdc, d.hostpump, tau)
    return d
end

"""
    ContinuationRun(path, from, to)

The continuation a Newton-Krylov solve hands its residual, product and
preconditioner to in place of [`nlsolvekrylov!`](@ref), the walk of a
[`Continuation`](@ref) solve: the [`AbstractContinuation`](@ref) `path`
from the drive scale `from` to `to`, its work held to the solve's
`iterations` and ended when its progress stalls. The path is held
abstract, so that the solve which hands the walk its system is compiled
once for every path.
"""
struct ContinuationRun
    path::AbstractContinuation
    from::Float64
    to::Float64
end

# The state the corrector, the predictor and the fold location share: the
# erased residual, product and preconditioner, the linear solver with its
# workspace, and the running counts of the walk.
mutable struct Corrector{V<:AbstractVector,K}
    f::ErasedFunction
    jvp::FunctionOperator{ErasedFunction}
    pc::ErasedPreconditioner
    linearsolver::AbstractHBLinearSolver
    maxrestarts::Int
    kv::K
    forcing::Float64
    # the scale of the residual at the drive the system holds
    # (`DriveScaling`), whether the last residual evaluated met it, and
    # the tolerance in force there as a norm (`normtolerance`)
    scale::ErasedScale
    met::Bool
    tolerance::Float64
    F::V
    z::V
    # the residual of the tangent's linear solve
    r::V
    steps::Int
    rebuilds::Int
    # whether the preconditioner was rebuilt at the point the system holds
    fresh::Bool
    memory::Bool
    # whether a rebuild was refused for want of budget
    exhausted::Bool
    # the work budget of the walk, in Newton steps (corrector steps and
    # preconditioner rebuilds), and the history that judges whether its
    # progress has stalled (`drivestalled`): the work and the distance
    # travelled in the drive scale after each attempt, as a fraction of the
    # walk's, and the drive scale of the last
    budget::Int
    work::Vector{Int}
    taus::Vector{Float64}
    lasttau::Float64
end

Corrector(f, jvp, pc, linearsolver, maxrestarts, kv, forcing, scale, F, z,
    budget::Integer) =
    Corrector(f, jvp, pc, linearsolver, maxrestarts, kv, forcing, scale,
        false, 0.0, F, z, similar(F), 0, 0, false, false, false,
        Int(budget), Int[], Float64[], NaN)

# the tolerance in force at the last residual evaluated, as a norm; the
# absolute floor of the corrector's linear solves is a tenth of it
pointtolerance(c::Corrector) = c.tolerance

# the work of a walk so far, in Newton steps
walkwork(c::Corrector) = c.steps + c.rebuilds

# whether the walk can go on no further: a rebuild met a singular pivot
# the memory refused to promote (`:memory`), or was refused for want of
# budget (`:work`); and the reason it ends for
stopped(c::Corrector) = c.memory || c.exhausted
stopreason(c::Corrector) = c.memory ? :memory : :work

# whether the budget leaves a corrector step its unit, marking the walk
# exhausted when it does not: checked before each step's linear solve and
# after it, since a solve may rebuild the preconditioner and charge it
function roomforstep(c::Corrector)
    walkwork(c) < c.budget && return true
    c.exhausted = true
    return false
end

# the corrector steps of an attempt: the path's, within the budget left
correctorsteps(c::Corrector, path) =
    clamp(c.budget - walkwork(c), 0, path.correctoriterations)

# the reason a walk at the drive scale `tau` ends before its next attempt,
# `nothing` while it goes on: its budget spent (`:work`), or its progress
# stalled (`:progress`, `drivestalled`). The progress is the distance the
# walk has travelled: in the drive scale, or the arclength `s` of an
# arclength walk, which around a fold travels far for little change of
# the drive scale; what remains is the distance from `tau` to `to`, which
# bounds the arclength left from below
function spentwalk!(c::Corrector, tau, from, to; s = nothing)
    w = walkwork(c)
    w >= c.budget && return :work
    span = abs(to - from)
    moved = !isnothing(s) ? s - (isnan(c.lasttau) ? 0.0 : c.lasttau) :
        isnan(c.lasttau) ? abs(tau - from) : abs(tau - c.lasttau)
    c.lasttau = isnothing(s) ? tau : s
    push!(c.work, w)
    push!(c.taus, (isempty(c.taus) ? 0.0 : c.taus[end]) + moved/span)
    drivestalled(c.work, c.taus, abs(to - tau)/span, c.budget - w) &&
        return :progress
    return nothing
end

# a rebuild of the preconditioner at `x`, one unit of the walk's work,
# charged here: with none left it is refused (`exhausted`)
function rebuild!(c::Corrector, x::AbstractVector)
    if walkwork(c) >= c.budget
        c.exhausted = true
        return c
    end
    try
        holdsoneblasthread(x) ?
            withsessionblasthreads(() -> updatepreconditioner!(c.pc, x)) :
            updatepreconditioner!(c.pc, x)
    catch e
        e isa PromotionRefused || rethrow()
        c.memory = true
    end
    # a rebuild may move the evaluation point of the products
    c.f(nothing, nothing, x)
    c.rebuilds += 1
    c.fresh = true
    return c
end

# `z` solving `J z = rhs` at the point the system holds, `x`; a solve which
# misses its tolerance against a preconditioner not rebuilt there is
# retried once from one that is. Returns whether it converged; with
# `residual`, the residual `rhs - J z` is left in it.
function linsolve!(c::Corrector, z::AbstractVector, rhs::AbstractVector,
        x::AbstractVector; residual = nothing)
    nb = norm2(rhs)
    solve() = steplinearsolve!(c.linearsolver, z, c.jvp, rhs, c.kv.ws, c.pc;
        rtol = c.forcing, atol = 0.1*pointtolerance(c), maxrestarts = c.maxrestarts,
        bnorm = nb)
    out = solve()
    if !out.converged && !c.fresh
        rebuild!(c, x)
        stopped(c) && return false
        out = solve()
    end
    ok = out.converged && all(isfinite, (out.residual,))
    if ok && !isnothing(residual)
        w = get(out, :residualvector, nothing)
        if isnothing(w)
            # a solver which hands no residual back: one product, into a
            # vector of its own where the residual overwrites `rhs`
            w = residual === rhs ? similar(rhs) : residual
            mul!(w, c.jvp, z)
            residual .= rhs .- w
        else
            copyto!(residual, w)
        end
    end
    return ok
end

# the residual at `x` into `c.F`, setting the system's point, and its
# norm, with the verdict of the scale there. The rounding of an equation's
# terms, and that of the evaluation of every connected part
# (`rowsatrounding`), at which every iteration ends, meet it only at a
# point a step `corrected`, not at a predictor or a start: an equation
# whose currents cancel, or which no drive reaches, is within its
# tolerance of them nowhere else
function residualat!(c::Corrector, x::AbstractVector; corrected::Bool = false)
    c.f(c.F, nothing, x)
    nF = norm2(c.F)
    c.met = false
    if isfinite(nF)
        ratio, met, _ = rowverdict(c.scale, c.F, x)
        c.met = corrected ? (met || rowsatrounding(c.scale, c.F)) &&
            rowsresolved(c.scale) : ratio <= 1
        c.tolerance = normtolerance(c.scale, nF, c.met)
    end
    return nF
end

# the Newton correction at `x`, the point last evaluated, into `z`, solved
# from the residual of the equations above the rounding of their own terms
# (`roundedrows!`), as the verdict of every iteration takes it: an
# equation within its rounding moves its unknown, an average voltage of a
# large value among them, by the same rounding at every step, which no
# contraction takes off
function correction!(c::Corrector, z::AbstractVector, x::AbstractVector)
    b = roundedrows!(copyto!(c.kv.Fbest, c.F), c.scale)
    return linsolve!(c, z, b, x)
end

# the step factor of the affine covariant control for a contraction `theta`
# and a predictor of order two, aimed at `target`
stepfactor(theta, target) =
    sqrt((sqrt(1 + 4target) - 1)/(sqrt(1 + 4theta) - 1))

"""
    naturalcorrector!(c, x, maxcontraction, iterations)

Undamped Newton steps at the drive the system holds, from `x`, in place,
until the residual meets its scale or ends at its rounding
(`residualat!`). Returns `(converged, steps, theta0)`: whether it converged
within `iterations` with every contraction at most `maxcontraction`, the
steps taken and the first contraction, `NaN` with fewer than two steps.
"""
function naturalcorrector!(c::Corrector, x::AbstractVector,
        maxcontraction::Real, iterations::Integer)
    delta = c.kv.deltax
    theta0 = NaN
    last = NaN
    for k in 0:iterations
        nF = residualat!(c, x; corrected = k > 0)
        isfinite(nF) || return false, k, theta0
        c.met && return true, k, theta0
        k == iterations && break
        roomforstep(c) || return false, k, theta0
        correction!(c, delta, x) || return false, k, theta0
        # a rebuild the solve took may have spent the step's unit
        roomforstep(c) || return false, k, theta0
        nd = norm2(delta)
        if k >= 1
            theta = nd/last
            k == 1 && (theta0 = theta)
            theta <= maxcontraction || return false, k + 1, theta0
        end
        last = nd
        x .-= delta
        c.fresh = false
        c.steps += 1
    end
    return false, iterations, theta0
end

# the contraction a predictor's step is judged by, and the factor of the
# next step: a measured contraction sets it by the affine covariant rule,
# an accepted step without one grows by `maxgrowth`, and a rejected one
# without one halves
function nextstep(h, theta, accepted, path)
    target = path.maxcontraction/2
    if accepted
        f = isnan(theta) ? path.maxgrowth :
            min(path.maxgrowth, stepfactor(theta, target))
        return min(path.maxstep, f*h)
    end
    f = isnan(theta) ? 0.5 : min(0.5, stepfactor(theta, target))
    return f*h
end

# a damped solve of `inner` the walk made, its record `out`, counted in the
# walk's work: its Newton steps
function countsolve!(c::Corrector, out::IterationInfo)
    c.steps += out.iterations
    return c
end

"""
    runcontinuation!(run::ContinuationRun, f, jvp!, F, x, pc, method,
        scaling; iterations, workspace, recoveryshift = 0.0)

The walk of `run`, on the erased residual `f`, product `jvp!` and
preconditioner `pc` of a Newton-Krylov solve, with the drive set through
`scaling` ([`DriveScaling`](@ref)). `x` holds the start and is left at the
walk's last point, `F` its residual at full drive. The solves of `method`
the walk makes (its start, the points of a [`Ramp`](@ref)) take
`iterations` (the start's budget, and the whole walk's), the Krylov
`workspace` and the growth recovery's `recoveryshift` (see
[`nlsolvekrylov!`](@ref)). Every point is held to the scale of the
residual at its drive (`DriveScaling`), so that a point at a weak drive
is held to its own currents and not to the full drive's.
Returns the [`IterationInfo`](@ref) the solve's outputs are built from.
"""
function runcontinuation!(run::ContinuationRun, f::ErasedFunction,
        jvp!::ErasedFunction, F::AbstractVector{T}, x::AbstractVector{T},
        pc::ErasedPreconditioner, method::NewtonKrylov, scaling::DriveScaling;
        iterations, workspace, recoveryshift = 0.0) where {T}
    held = isnothing(workspace) ? Ref{Any}(nothing) : workspace
    # the walk of the path the run holds, handed over through
    # `invokelatest`, a barrier inference does not cross: a plain call is
    # also inferred for the abstract path, every path's walk included
    walk() = Base.invokelatest(walkcontinuation!, run, run.path, f, jvp!, F,
        x, pc, method, scaling, held; iterations,
        recoveryshift)::IterationInfo
    return holdsoneblasthread(x) ? withoneblasthread(walk) : walk()
end

function walkcontinuation!(run::ContinuationRun, path::AbstractContinuation,
        f::ErasedFunction, jvp!::ErasedFunction, F::AbstractVector{T},
        x::AbstractVector{T}, pc::ErasedPreconditioner, method::NewtonKrylov,
        scaling::DriveScaling, held::Base.RefValue;
        iterations, recoveryshift = 0.0) where {T}
    # the start, solved by the damped Newton-Krylov iteration, which builds
    # the Krylov workspace the walk takes over; it and every stage of a ramp
    # at the drive the system holds, to the tolerance in force there
    scaledrive!(scaling, run.from)
    stage(n) = nlsolvekrylov!(f, jvp!, F, x, pc, method; iterations = n,
        scale = scaling.scale, workspace = held, recoveryshift)
    start = stage(iterations)
    # the corrector's solves, against the preconditioner rebuilt at its
    # predictor, one GMRES cycle (see `Natural`)
    m = path isa Ramp ? 1 : path.arnoldi
    c = Corrector(f, asoperator(jvp!, length(x)), pc, GMRES(m, 1), 1,
        KrylovVectors(x, F, min(m, length(x))),
        path isa Ramp ? 0.1 : path.forcing, scaling.scale,
        similar(F), similar(x), iterations)
    countsolve!(c, start)
    normF = Float64[start.normresidual[1]]
    if !start.converged
        reason = start.reason === :memory ? :memory : :start
        # the solve ends for the start's own reason: a budget it spent is
        # `:iterations`, not a stall of the walk
        return finishcontinuation!(c, scaling, x, F, normF, false, reason;
            why = start.reason)
    end
    residualat!(c, x)
    # with no source at nonzero frequency the drive scale changes nothing,
    # and the start is the point at every drive
    reached, reason = all(iszero, scaling.hostpump) ?
        constantpath!(run, scaling) :
        path isa Ramp ?
        followramp!(path, run, c, x, scaling, stage) :
        followpath!(path, run, c, x, scaling)
    # the point a corrector left at full drive is the solve's outcome, and
    # is held to the verdict of every outcome: the damped iteration from
    # it, within the budget left, which takes its exact step and judges
    # the point that reaches (`tracecontracted!`). A ramp's last point is
    # that iteration's already, and so is the start of a walk with nothing
    # to scale
    if reached && run.to == 1 && !(path isa Ramp) &&
            !all(iszero, scaling.hostpump)
        scaledrive!(scaling, 1.0)
        left = c.budget - walkwork(c)
        if left > 0
            last = stage(left)
            countsolve!(c, last)
            last.converged || ((reached, reason) = (false,
                last.reason === :memory ? :memory :
                last.reason === :iterations ? :work : :progress))
        else
            reached, reason = false, :work
        end
    end
    return finishcontinuation!(c, scaling, x, F, normF, reached && run.to == 1,
        reason)
end

# the drive restored, the residual at full drive at the last point, and the
# record of the solve's outputs: a walk which spent its budget ends for
# `:iterations`, one which stalled or stopped short of a fold for
# `:progress`, and one whose start did not converge for the reason `why`
# the start's solve gave
function finishcontinuation!(c, scaling, x, F, normF, converged, reason;
        why = nothing)
    scaledrive!(scaling, 1.0)
    c.f(F, nothing, x)
    nF = norm2(F)
    push!(normF, nF)
    # the scale at this point, by which the solve reports its tolerance: a
    # point which converged is one the damped iteration has judged
    isfinite(nF) && rowverdict(c.scale, F, x)
    why = something(why, converged ? :converged : reason === :memory ?
        :memory : reason === :work ? :iterations : :progress)
    return IterationInfo(converged, walkwork(c), normF, Float64[], Int[],
        KrylovSolveInfo[], why)
end

# the walk of a drive with nothing to scale: the start at `to`
function constantpath!(run, scaling)
    scaledrive!(scaling, run.to)
    return true, :reached
end

# a walk which ends early leaves the system and `x` at its last accepted
# point, the state `xacc` at the drive `tau`, whatever trial it ended on;
# returns the walk's outcome for the reason `reason`
function rollback!(x, xacc, scaling, tau, reason::Symbol)
    copyto!(x, xacc)
    scaledrive!(scaling, tau)
    return false, reason
end

# The walk of a `Ramp`: each point solved by `stage(n)`, the damped
# iteration of the inner method in at most `n` Newton steps, from the root
# of the point before, the first from the start; the work is the stages'
# Newton steps, counted in the corrector's
function followramp!(path::Ramp, run, c::Corrector, x::AbstractVector,
        scaling, stage)
    from, to = run.from, run.to
    dir = sign(to - from)
    xroot = copy(x)
    tau = from
    h = path.step
    attempts = 0
    while tau != to
        attempts >= path.maxpoints && break
        h < path.minstep && break
        attempts += 1
        spent = spentwalk!(c, tau, from, to)
        isnothing(spent) || (copyto!(x, xroot); scaledrive!(scaling, tau);
            return false, spent)
        taun = dir*(to - (tau + dir*h)) <= 0 ? to : tau + dir*h
        copyto!(x, xroot)
        scaledrive!(scaling, taun)
        out = stage(min(path.stagesteps, c.budget - walkwork(c)))
        countsolve!(c, out)
        if out.reason === :memory
            c.memory = true
            copyto!(x, xroot)
            scaledrive!(scaling, tau)
            return false, :memory
        end
        if out.converged
            tau = taun
            copyto!(xroot, x)
            h = min(path.maxstep, 2h)
        else
            h /= 2
        end
    end
    copyto!(x, xroot)
    scaledrive!(scaling, tau)
    tau == to && return true, :reached
    return false, attempts >= path.maxpoints ? :points : :minstep
end

# the drive the next step targets: `h` on from `tau` toward `to`, extended
# to `to` when it lies within half a step beyond, so that no step is left a
# sliver of one; an extension past `maxstep` takes half the way there
# instead, so that no step exceeds it
function nexttarget(tau, h, to, dir, maxstep)
    target = tau + dir*h
    stop = dir*(to - target) <= h/2 ? to : target
    # the step itself is within `maxstep`, whatever its rounding
    (stop == target || abs(stop - tau) <= maxstep) && return stop
    return (tau + stop)/2
end

# dF/dtau into a new vector: the residual is affine in the drive scale, so
# it is the difference of the residuals at full and at no drive at any point
function drivederivative(c::Corrector, scaling, x::AbstractVector, tau)
    Ftau = similar(x)
    scaledrive!(scaling, 1.0)
    c.f(Ftau, nothing, x)
    scaledrive!(scaling, 0.0)
    c.f(c.F, nothing, x)
    Ftau .-= c.F
    scaledrive!(scaling, tau)
    residualat!(c, x)
    return Ftau
end

# `b` solving `J b = -Ftau` at `x`, the point the system holds and the
# scale last judged: the tangent `dx/dtau` of the branch. Each equation of
# the solve is held to the forcing of its own terms, as the residual is
# (`rowratio`): beside a source far stronger than the one which moves the
# branch, the norm of `Ftau` is the strong one's, and a solve held to the
# forcing of that norm leaves the tangent of the rest undetermined where
# the Jacobian is near singular, at a fold. The solve is refined on its
# residual until every equation is there or a pass gains nothing, for at
# most the passes which take a norm to its rounding at the forcing each;
# the jump test judges the predictor of a tangent the arithmetic left
# short of it.
function branchtangent!(c::Corrector, b, Ftau, x)
    r, d = c.r, c.z
    linsolve!(c, b, Ftau, x; residual = r) || return false
    target = c.forcing*rowratio(c.scale, Ftau)
    ratio = rowratio(c.scale, r)
    for _ in 1:ceil(Int, log(eps())/log(c.forcing))
        ratio <= target && break
        linsolve!(c, d, r, x; residual = r) || break
        gained = rowratio(c.scale, r)
        gained < ratio || break
        b .+= d
        ratio = gained
    end
    b .*= -1
    return true
end

function followpath!(path::Natural, run, c::Corrector, x::AbstractVector,
        scaling)
    from, to = run.from, run.to
    dir = sign(to - from)
    xacc = copy(x)
    xpred = similar(x)
    # the tangent at the accepted point
    b = similar(x)
    Ftau = drivederivative(c, scaling, x, from)
    rebuild!(c, x)
    stopped(c) && return false, stopreason(c)
    branchtangent!(c, b, Ftau, x) || return false, :start
    tau = from
    h = path.step
    attempts = 0
    while tau != to
        attempts >= path.maxpoints && return rollback!(x, xacc, scaling, tau,
            :points)
        spent = spentwalk!(c, tau, from, to)
        isnothing(spent) || return rollback!(x, xacc, scaling, tau, spent)
        attempts += 1
        taun = nexttarget(tau, h, to, dir, path.maxstep)
        step = abs(taun - tau)
        @. xpred = xacc + (taun - tau)*b
        copyto!(x, xpred)
        scaledrive!(scaling, taun)
        rebuild!(c, x)
        stopped(c) && return rollback!(x, xacc, scaling, tau, stopreason(c))
        ok, k, theta0 = naturalcorrector!(c, x, path.maxcontraction,
            correctorsteps(c, path))
        if ok
            # the jump test: the distance the corrector moved, against the
            # step it took
            xpred .-= x
            dmove = norm2(xpred)
            xpred .= x .- xacc
            ok = dmove <= path.maxcorrection*norm2(xpred)
        end
        # the tangent at the new point, from the residual it converged at
        ok && (ok = branchtangent!(c, b, Ftau, x))
        if ok
            copyto!(xacc, x)
            tau = taun
            h = nextstep(step, theta0, true, path)
        else
            h = nextstep(step, theta0, false, path)
            h < path.minstep && return rollback!(x, xacc, scaling, tau,
                :minstep)
            # the tangent at the accepted point again, which a failed one
            # at the rejected point overwrote
            copyto!(x, xacc)
            scaledrive!(scaling, tau)
            residualat!(c, x)
            branchtangent!(c, b, Ftau, x)
        end
    end
    copyto!(x, xacc)
    return true, :reached
end

# weighted inner product and norm of the arclength metric
wdot(ax, at, bx, bt, k2) = dot(ax, bx)/k2 + at*bt
wnorm(ax, at, k2) = sqrt(max(norm2(ax)^2/k2 + at^2, 0.0))

"""
    arclengthcorrector!(c, scaling, x, tau, xbase, taubase, tx, tt, h,
        Ftau, b, k2, maxcontraction, iterations)

Newton steps on `F(x, tau) = 0` bordered by the arclength condition
`tx'(x - xbase)/k2 + tt (tau - taubase) = h`, from `x` at the drive `tau`,
in place, by block elimination (see [`Arclength`](@ref)). `b` is left at
the solution of `J b = -Ftau` at the last point, whose `(b, 1)` is the
tangent there. Returns `(converged, tau, steps, theta0)`, as
[`naturalcorrector!`](@ref) does, with the corrected drive.
"""
function arclengthcorrector!(c::Corrector, scaling, x::AbstractVector, tau,
        xbase::AbstractVector, taubase, tx::AbstractVector, tt, h,
        Ftau::AbstractVector, b::AbstractVector, k2, maxcontraction,
        iterations)
    a = c.kv.deltax
    z = c.z
    theta0 = NaN
    last = NaN
    for k in 0:iterations
        scaledrive!(scaling, tau)
        nF = residualat!(c, x; corrected = k > 0)
        isfinite(nF) || return false, tau, k, theta0
        # the tangent's solve, at every point, the converged one included
        branchtangent!(c, b, Ftau, x) || return false, tau, k, theta0
        c.met && return true, tau, k, theta0
        k == iterations && break
        roomforstep(c) || return false, tau, k, theta0
        correction!(c, a, x) || return false, tau, k, theta0
        # a rebuild a solve took may have spent the step's unit
        roomforstep(c) || return false, tau, k, theta0
        a .*= -1
        z .= x .- xbase
        g = dot(tx, z)/k2 + tt*(tau - taubase) - h
        dtau = -(g + dot(tx, a)/k2)/(dot(tx, b)/k2 + tt)
        isfinite(dtau) || return false, tau, k, theta0
        a .+= dtau .* b
        nd = wnorm(a, dtau, k2)
        if k >= 1
            theta = nd/last
            k == 1 && (theta0 = theta)
            theta <= maxcontraction || return false, tau, k + 1, theta0
        end
        last = nd
        x .+= a
        tau += dtau
        c.fresh = false
        c.steps += 1
    end
    return false, tau, iterations, theta0
end

# the unit tangent `(b, 1)/N` in the arclength metric into `tx`, oriented
# along `(ox, ot)` (or along `dir` in `tau` when there is none); returns its
# `tau` component and its cosine with the orientation
function tangent!(tx, b, k2, ox, ot, dir)
    nb = sqrt(norm2(b)^2/k2 + 1)
    tt = 1/nb
    tx .= b ./ nb
    if isnothing(ox)
        s = dir
    else
        s = wdot(tx, tt, ox, ot, k2) < 0 ? -1 : 1
    end
    tx .*= s
    tt *= s
    cosine = isnothing(ox) ? 1.0 : wdot(tx, tt, ox, ot, k2)
    return tt, cosine
end

function followpath!(path::Arclength, run, c::Corrector, x::AbstractVector,
        scaling)
    from, to = run.from, run.to
    dir = sign(to - from)
    Ftau = drivederivative(c, scaling, x, from)
    # the first tangent, and the weight of the drive scale
    b = similar(x)
    rebuild!(c, x)
    stopped(c) && return false, stopreason(c)
    branchtangent!(c, b, Ftau, x) || return false, :start
    kappa = norm2(b)
    k2 = isfinite(kappa) && kappa > 0 ? kappa^2 : 1.0
    tx = similar(x)
    tt, _ = tangent!(tx, b, k2, nothing, 0.0, dir)
    xacc = copy(x)
    tau = from
    s = 0.0
    txnew = similar(x)
    xpred = similar(x)
    # the point a step accepted, which a landing from it may leave
    xnew = similar(x)
    h = path.step
    attempts = 0
    while true
        attempts >= path.maxpoints && return rollback!(x, xacc, scaling, tau,
            :points)
        spent = spentwalk!(c, tau, from, to; s)
        isnothing(spent) || return rollback!(x, xacc, scaling, tau, spent)
        attempts += 1
        @. xpred = xacc + h*tx
        copyto!(x, xpred)
        rebuild!(c, x)
        stopped(c) && return rollback!(x, xacc, scaling, tau, stopreason(c))
        ok, taun, k, theta0 = arclengthcorrector!(c, scaling, x,
            tau + h*tt, xacc, tau, tx, tt, h, Ftau, b, k2,
            path.maxcontraction, correctorsteps(c, path))
        ttn = NaN
        if ok
            ttn, cosine = tangent!(txnew, b, k2, tx, tt, dir)
            # the jump test, on the distance the corrector moved
            xpred .-= x
            ok = cosine >= path.minturn &&
                wnorm(xpred, taun - (tau + h*tt), k2) <= path.maxcorrection*h
        end
        if !ok
            h = nextstep(h, theta0, false, path)
            h < path.minstep && return rollback!(x, xacc, scaling, tau,
                :minstep)
            continue
        end
        # accepted
        snew = s + h
        copyto!(xnew, x)
        crossed = (taun - to)*(tau - to) <= 0
        # the arclength, the drive and the state of the first point past
        # `to` of a step with a fold inside it, which the first crossing of
        # `to`, in the order of travel, lies before: this point, when the
        # step crosses `to`, or the extremum of a fold which turned back
        # toward `from` short of it, where the branch may cross `to` twice
        # inside the step
        peak = nothing
        folded = sign(ttn) != sign(tt) && ttn != 0 && tt != 0
        if folded
            # a fold between the last point and this one; the walk resumes
            # from this one, which the location leaves untouched. Whether
            # the branch reaches `to` inside the step is decided only where
            # it may cross there, by locating the fold: a point the
            # location found past it, its extremum bounded short of it, or
            # neither
            turned = !crossed && dir*tt > 0
            reach = turned ? bracketfold!(path, c, scaling, x, xacc, tau, tx,
                tt, xnew, taun, h, ttn, txnew, Ftau, b, k2, to) : nothing
            copyto!(x, xnew)
            # a location the budget or the memory stopped decides nothing,
            # and nor does one which resolved neither way
            stopped(c) && return rollback!(x, xnew, scaling, taun,
                stopreason(c))
            reach isa CrossingUnresolved && return rollback!(x, xnew,
                scaling, taun, :unresolved)
            reach isa CrossingWitnessed && (peak = (reach.sig, reach.tau,
                reach.x))
            crossed && (peak = (h, taun, xnew))
        end
        if crossed || (!isnothing(peak) && dir*(peak[2] - to) >= 0)
            # land on `to` from the points either side of it: this one and
            # the last, or, with a fold in the step, the ends of the bracket
            # of the first crossing
            landed = if isnothing(peak)
                landon!(path, c, scaling, x, xacc, tau, taun, to,
                    (xacc, tau, tx, tt, k2))
            else
                xlo, taulo, taup = crossingbracket!(path, c, scaling, x, xacc,
                    tau, tx, tt, peak..., Ftau, b, k2, to)
                landon!(path, c, scaling, x, xlo, taulo, taup, to,
                    (xacc, tau, tx, tt, k2))
            end
            landed || return rollback!(x, xnew, scaling, taun,
                stopped(c) ? stopreason(c) : :landing)
            return true, :reached
        end
        if dir*(taun - from) < 0
            return false, :returned
        end
        copyto!(xacc, x)
        tau = taun
        s = snew
        copyto!(tx, txnew)
        tt = ttn
        h = nextstep(h, theta0, true, path)
    end
end

# the natural corrector at `to` from the linear interpolant of the two
# points around it, `xa` short of `to` and `x` past it, then from the nearer
# of them, then from the farther; a root counts only where it lies between
# them in the arclength along the tangent `(tx, tt)` at the step's first
# point `(x0, tau0)` (`frame`), since near a fold the corrector at a fixed
# drive may converge to the other crossing of `to` beside it
function landon!(path, c, scaling, x, xa, taua, taub, to, frame)
    x0, tau0, tx, tt, k2 = frame
    along(y, t) = (dot(tx, y) - dot(tx, x0))/k2 + tt*(t - tau0)
    xb = copy(x)
    sa, sb = along(xa, taua), along(xb, taub)
    scaledrive!(scaling, to)
    r = taub == taua ? 0.0 : (to - taua)/(taub - taua)
    for start in (:interpolant, :nearer, :farther)
        if start === :interpolant
            @. x = xa + r*(xb - xa)
        else
            copyto!(x, (r < 0.5) == (start === :nearer) ? xa : xb)
        end
        rebuild!(c, x)
        stopped(c) && return false
        ok, _, _ = naturalcorrector!(c, x, path.maxcontraction,
            correctorsteps(c, path))
        ok && min(sa, sb) <= along(x, to) <= max(sa, sb) && return true
    end
    return false
end

"""
    CrossingWitnessed(sig, tau, x)
    CrossingExcluded(bound, hypothesis, lo, hi)
    CrossingUnresolved(cause)

The decision of a fold's location ([`bracketfold!`](@ref)) on whether the
branch reaches a target drive `to` between the ends of a step which both
lie short of it.

`CrossingWitnessed`: a trial `sig` along the arclength from the step's
first point reached `to`, with the drive `tau` and the state `x`; the
first crossing lies between the step's first point and it, the trial of
smallest `sig` past `to`.

`CrossingExcluded`: the drive is bounded short of `to` on the final
bracket `[lo, hi]` of the fold, by `bound` (raised by the precision of the
drives at the ends), under `hypothesis`, `:turn`: the tangent turns from
the one at the step's first point by no more than `acos(minturn)` across
the bracket, as at every computed point and as the walk requires of every
step, so that the drive's slope in the arclength along that tangent is at
most `1/minturn` (`bound` is the highest drive that slope allows between
the ends).

`CrossingUnresolved`: neither, and `cause` says why the location stopped:
`:refinements` (the trials ran out), `:corrector` (a trial's corrector
failed) or `:stopped` (the walk's budget or memory ended it).
"""
struct CrossingWitnessed{V}
    sig::Float64
    tau::Float64
    x::V
end

struct CrossingExcluded
    bound::Float64
    hypothesis::Symbol
    lo::Float64
    hi::Float64
end

struct CrossingUnresolved
    cause::Symbol
end

"""
    bracketfold!(path, c, scaling, x, xa, taua, tx, tt, xb, taub, hb, ttb,
        txb, Ftau, b, k2, to)

Whether the branch reaches the target drive `to` between the accepted
points `a` (state `xa`, drive `taua`, tangent `(tx, tt)`) and `b`, `hb`
further along with the tangent `tau` component `ttb` and the tangent
`txb`, which both lie short of `to` with a fold between them: the extremum
of the drive between them located by regula falsi (Illinois) in the
arclength `sig` from `a` on `dtau/ds`, each trial an arclength corrector
solve from `a` along its tangent, until it decides, within
`foldrefinements` trials, a trial whose corrector fails or the walk's
budget ending it: a trial at or past `to` witnesses
a crossing, and takes precedence over any bound; the crossing is excluded
only by the slope `1/minturn` the drive cannot exceed where the tangent
turns no further than a step of the walk may, from the ends of a bracket
whose computed tangents all turn less, when the bound lies short of `to`
by more than the drives' precision, measured at the two ends by one more
corrector step; it is tried at every trial once the trial nearest the
fold lies within `foldtol` of it, and on the final bracket.
Returns the decision, [`CrossingWitnessed`](@ref),
`CrossingExcluded` or `CrossingUnresolved`. `x` is scratch.
"""
function bracketfold!(path::Arclength, c::Corrector, scaling, x, xa, taua,
        tx, tt, xb, taub, hb, ttb, txb, Ftau, b, k2, to)
    lo, flo = 0.0, tt
    hi, fhi = hb, ttb
    # the `dtau/ds` of the trial nearest the extremum
    best = abs(ttb) < abs(tt) ? ttb : tt
    tw = similar(x)
    # the states at the ends of the bracket
    xlo, xhi = copy(xa), copy(xb)
    side = 0
    # the drive at the ends of the bracket, which the bound on its slope
    # is drawn from
    dir = sign(to - taua)
    taulo = Float64(taua)
    # the least cosine of a tangent at the computed points with the one at
    # `a`, which bounds the slope of the drive in `sig` where the tangent
    # turns no further than the walk lets a step turn
    mincos = Float64(wdot(txb, ttb, tx, tt, k2))
    tauhi = Float64(taub)
    witness = nothing
    cause = :refinements
    # the precision of a trial's drive: the residual the corrector accepts
    # over the residual's change per unit drive
    delta = pointtolerance(c)/Float64(norm2(Ftau))
    excluded = nothing
    for _ in 1:path.foldrefinements
        if abs(best) <= path.foldtol
            isnothing(witness) || break
            excluded, delta = exclusion!(path, c, scaling, x, xa, taua, tx,
                tt, Ftau, b, k2, to, dir, lo, taulo, xlo, hi, tauhi, xhi,
                delta, mincos)
            isnothing(excluded) || break
        end
        sig = (lo*fhi - hi*flo)/(fhi - flo)
        (lo < sig < hi) || (sig = (lo + hi)/2)
        @. x = xa + sig*tx
        rebuild!(c, x)
        stopped(c) && (cause = :stopped; break)
        ok, tau, _, _ = arclengthcorrector!(c, scaling, x, taua + sig*tt, xa,
            taua, tx, tt, sig, Ftau, b, k2, path.maxcontraction,
            correctorsteps(c, path))
        # a trial whose corrector fails ends the location at the best point
        # so far
        ok || (cause = :corrector; break)
        ts, cosine = tangent!(tw, b, k2, tx, tt, 1)
        mincos = min(mincos, Float64(cosine))
        # the trial of smallest `sig` past `to`, between which and `a` the
        # first crossing lies
        if dir*(tau - to) >= 0 && (isnothing(witness) || sig < witness.sig)
            witness = CrossingWitnessed(Float64(sig), Float64(tau), copy(x))
        end
        abs(ts) < abs(best) && (best = ts)
        if sign(ts) == sign(flo)
            lo, flo = sig, ts
            taulo = Float64(tau)
            copyto!(xlo, x)
            side == -1 && (fhi /= 2)
            side = -1
        else
            hi, fhi = sig, ts
            tauhi = Float64(tau)
            copyto!(xhi, x)
            side == 1 && (flo /= 2)
            side = 1
        end
    end
    isnothing(witness) || return witness
    # the ends of a bracket a failed trial left are still points of the
    # branch; a stopped walk decides nothing
    if isnothing(excluded) && cause !== :stopped
        excluded, delta = exclusion!(path, c, scaling, x, xa, taua, tx,
            tt, Ftau, b, k2, to, dir, lo, taulo, xlo, hi, tauhi, xhi,
            delta, mincos)
    end
    return something(excluded, CrossingUnresolved(cause))
end

# the exclusion of `to` from the final bracket of a fold's location
# (`excludes`), with the precision of the drives at its two ends measured
# where the bound holds at the precision `delta` assumed: the drive
# component of one more corrector step at each end; returns the exclusion,
# or `nothing` where the measured precision undoes it, and the precision
# the later checks assume
function exclusion!(path, c, scaling, x, xa, taua, tx, tt, Ftau, b, k2, to,
        dir, lo, taulo, xlo, hi, tauhi, xhi, delta, mincos)
    isnothing(excludes(path, to, dir, lo, taulo, hi, tauhi, delta,
        mincos)) && return nothing, delta
    for (sig, tau, xp) in ((lo, taulo, xlo), (hi, tauhi, xhi))
        delta = max(delta, driveerror!(c, scaling, x, xp, tau, xa, taua, tx,
            tt, sig, Ftau, b, k2))
    end
    return excludes(path, to, dir, lo, taulo, hi, tauhi, delta, mincos),
        delta
end

# the error of the drive `tau` of the corrector point `xp` on the
# hyperplane `sig` along the tangent `(tx, tt)` from `(xa, taua)`: the drive
# component of the next corrector step there, `Inf` where it cannot be
# taken; `x` is scratch
function driveerror!(c::Corrector, scaling, x, xp, tau, xa, taua, tx, tt,
        sig, Ftau, b, k2)
    copyto!(x, xp)
    rebuild!(c, x)
    stopped(c) && return Inf
    scaledrive!(scaling, tau)
    isfinite(residualat!(c, x)) || return Inf
    branchtangent!(c, b, Ftau, x) || return Inf
    a = c.kv.deltax
    linsolve!(c, a, c.F, x) || return Inf
    g = (dot(tx, x) - dot(tx, xa))/k2 + tt*(tau - taua) - sig
    # `a` solves `J a = F`, the step's negative
    dtau = (g - dot(tx, a)/k2)/(dot(tx, b)/k2 + tt)
    return isfinite(dtau) ? abs(Float64(dtau)) : Inf
end

# the exclusion of `to` from the bracket `[lo, hi]` of a fold, with the
# drives `taulo` and `tauhi` at its ends to within `delta`, the precision
# of the drives: where the tangent turns from the one at `a` by no more
# than a step of the walk may turn, as at every computed point (`mincos`,
# the least cosine there, at least `minturn`), the slope of the drive in
# `sig` is at most `1/minturn` over the whole bracket, which bounds it from
# the two ends. The slopes at the ends bound nothing between them, since a
# drive which bends both ways there crosses their tangent lines. `nothing`
# where the bound is not short of `to`
function excludes(path, to, dir, lo, taulo, hi, tauhi, delta, mincos)
    if path.minturn > 0 && mincos >= path.minturn
        bound = (dir*taulo + dir*tauhi + (hi - lo)/path.minturn)/2 + delta
        isfinite(bound) && dir*to > bound &&
            return CrossingExcluded(dir*bound, :turn, lo, hi)
    end
    return nothing
end

"""
    crossingbracket!(path, c, scaling, x, xa, taua, tx, tt, hp, taup, xp,
        Ftau, b, k2, to)

The first crossing of `to` along the branch from the accepted point `a`
(state `xa`, drive `taua`, tangent `(tx, tt)`), short of `to`, to the
point `p` `hp` further along, past it (state `xp`, drive `taup`): regula
falsi (Illinois) in the arclength from `a` on the drive's distance from
`to`, each trial an arclength corrector solve from `a` along its tangent,
`foldrefinements` trials at most, a trial whose corrector fails or the
walk's budget ends it. Returns `(xlo, taulo, taup)` with `x` at the
state of the end of the final bracket past `to`, and `xlo` and `taulo`
the state and the drive of the end short of it, between which the walk
lands on `to` (`landon!`).
"""
function crossingbracket!(path::Arclength, c::Corrector, scaling, x, xa,
        taua, tx, tt, hp, taup, xp, Ftau, b, k2, to)
    dir = sign(to - taua)
    lo, glo, taulo = 0.0, dir*(taua - to), taua
    hi, ghi = hp, dir*(taup - to)
    xlo, xhi = copy(xa), copy(xp)
    side = 0
    for _ in 1:path.foldrefinements
        (glo == 0 || ghi == 0) && break
        sig = (lo*ghi - hi*glo)/(ghi - glo)
        (lo < sig < hi) || (sig = (lo + hi)/2)
        @. x = xa + sig*tx
        rebuild!(c, x)
        stopped(c) && break
        ok, tau, _, _ = arclengthcorrector!(c, scaling, x, taua + sig*tt, xa,
            taua, tx, tt, sig, Ftau, b, k2, path.maxcontraction,
            correctorsteps(c, path))
        ok || break
        g = dir*(tau - to)
        if g < 0
            lo, glo, taulo = sig, g, tau
            copyto!(xlo, x)
            side == -1 && (ghi /= 2)
            side = -1
        else
            hi, ghi, taup = sig, g, tau
            copyto!(xhi, x)
            side == 1 && (glo /= 2)
            side = 1
        end
    end
    copyto!(x, xhi)
    return xlo, taulo, taup
end
