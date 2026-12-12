# `method = Staged()`: source continuation on an adaptively grown harmonic
# grid, for operating points the direct methods cannot reach from a cold
# start.

"""
    StagedStageInfo

One attempted stage of [`stagedhbnlsolve`](@ref). Every attempt is
stored in `solverinfo.stages` of the returned solution in the order it
ran, including stalled steps and growth retreats, so the whole
continuation walk can be examined afterwards.

# Fields
- `converged`: whether this attempt's inner solve converged.
- `iterations`: total inner Newton iterations of the attempt.
- `grid`: the harmonic truncation the attempt solved on.
- `sfrom`: the last accepted drive fraction before the attempt.
- `starget`: the drive fraction the attempt targeted.
- `ds`: `starget - sfrom` (negative for a growth retreat).
- `action`: `:advance` (drive step on the current grid), `:grow` (a solve
    on a newly grown grid after carrying a converged point up, and the
    drive retreats of a carried point which has not converged on its grid
    yet), `:final` (the solve with the caller's tolerance from a point
    converged at full drive on the finest grid), or `:evaluate`
    (the point a schedule which gave up returns, carried to the finest
    grid and evaluated there at full drive without a Newton step).
- `accepted`: whether the attempt's result was kept as the new operating
    point (a stalled attempt is recorded but not accepted, and an
    evaluation, which takes no step, never is).
- `seconds`: wall time of the attempt, including the stage's system
    assembly.
- `finalresidual`: the residual norm the attempt ended at.
- `inner`: the inner solver's own stage records ([`IterationInfo`](@ref)),
    with their Krylov linear-solve diagnostics when the inner method is a
    [`NewtonKrylov`](@ref).
"""
struct StagedStageInfo <: AbstractStageInfo
    converged::Bool
    iterations::Int
    grid::Tuple
    sfrom::Float64
    starget::Float64
    ds::Float64
    action::Symbol
    accepted::Bool
    seconds::Float64
    finalresidual::Float64
    inner::Vector
end

function Base.show(io::IO, ::MIME"text/plain", r::StagedStageInfo)
    print(io, "StagedStageInfo: grid=", r.grid, " s ", round(r.sfrom, digits = 4),
        " -> ", round(r.starget, digits = 4), " ", r.action,
        r.accepted ? " accepted" : " stalled",
        " newton=", r.iterations,
        " |F|=", round(r.finalresidual, sigdigits = 2),
        " (", round(r.seconds, digits = 2), " s)")
end

"""
    defaultgridladder(Nharmonics::NTuple{N,Int}; floor = ntuple(i -> 0, N))

The default coarse to fine ladder of retained harmonic caps for
[`stagedhbnlsolve`](@ref): `Nharmonics` halved repeatedly in every
dimension down to two harmonics, and to no fewer than `floor`, the
harmonics of the sources in each tone, so that every grid retains the
modes the drive is applied at; a tone with no more than that keeps its
own, coarsest first and `Nharmonics` last.
"""
function defaultgridladder(Nharmonics::NTuple{N,Int};
        floor::NTuple{N,Int} = ntuple(i -> 0, N)) where {N}
    least = map((x, f) -> min(x, max(2, f)), Nharmonics, floor)
    grids = [Nharmonics]
    g = Nharmonics
    while any(map(>, g, least))
        g = map((x, l) -> x > l ? max(l, cld(x, 2)) : x, g, least)
        push!(grids, g)
    end
    return reverse(grids)
end

# the largest harmonic of each tone the sources are applied at
sourceharmonics(sources::Vector{SourceTuple{N}}) where {N} =
    ntuple(i -> maximum(s -> abs(s.mode[i]), sources; init = 0), N)

# The circuit matrices at the drive fraction `s`: the netlist's constant
# current sources scaled with the ports' sources, as `setdrive!` scales the
# whole drive, and `nm` itself when there are none.
function drivenmatrices(nm::CircuitMatrices, componenttypes::Vector{Symbol},
        s::Real)
    any(==(:I), componenttypes) || return nm
    vvn = Any[t === :I && v isa Number ? s*v : v
        for (t, v) in zip(componenttypes, nm.vvn)]
    return CircuitMatrices(nm.Cnm, nm.Gnm, nm.Lb, nm.Ljb, nm.Ljbm,
        nm.Lc, nm.coupledbranches, nm.invLnm, nm.Rbnm, nm.portindices,
        nm.portnumbers,
        nm.portimpedances, nm.portenvironmentindices, nm.Lmean, vvn,
        nm.frequencydependent)
end

# Embed a converged solution as the initial guess on a larger grid by
# matching mode tuples; modes the small grid did not carry start at zero.
function stagedembed(out, bigmodes)
    small = reshape(Array(out.nodeflux), out.Nmodes, :)
    pos = Dict(m => i for (i, m) in enumerate(bigmodes))
    X = zeros(ComplexF64, length(bigmodes), size(small, 2))
    for (i, m) in enumerate(out.modes)
        haskey(pos, m) && (X[pos[m], :] = small[i, :])
    end
    return vec(X)
end

"""
    stagedhbnlsolve(m::Staged, w::NTuple{N,Float64}, Nharmonics,
        sources::Vector{SourceTuple{N}}, psc::CompiledCircuit,
        circuitdefs::Dict{Any,Any}; kwargs...)

Source continuation on an adaptively grown harmonic grid, reached through
`hbnlsolve(...; method = Staged(...))`; the schedule is the [`Staged`](@ref)
value `m`, validated at its construction, whose fields are listed below.
`kwargs` are the keywords of [`hbnlsolve`](@ref) (`iterations`, `atol`,
`Nevaluationharmonics`, `frequencywindow`, `maxintermodorder`, `dc`,
`odd`, `even`, `keyedarrays`, `sensitivitynames`, `returnoperatingpoint`,
`backend`), which are forwarded to every stage, and those listed below.

Near a critical drive the Newton basin is small and the iteration count
large, so those iterations are spent where they are cheap. The drive is
climbed in warm started steps with only a small set of harmonics retained
as unknowns, and each larger retained set is warm started from the last by
matching mode tuples. A step scales every source of the drive by its
fraction, the ports' and the netlist's constant current sources alike, as
[`setdrive!`](@ref) scales a problem's. The nonlinearity is always evaluated on the full
`Nevaluationharmonics` transform grid, so that every stage sees the same
aliasing of the nonlinear products; the ladder only controls the modes
retained as unknowns, so it is the linear solves which shrink. The mode
set, the circuit matrices, the system with its transforms, the
preconditioner's symbolic factorization and the Krylov workspace of a
grid are built once and rebound to each drive step on it
([`HBReuse`](@ref)), so a step costs its Newton iterations and little
else. A grid the walk has grown past keeps only its mode set and its
circuit matrices, and gives the rest back, so that the memory is the
larger grid's; a retreat which solves on it again builds that anew.

The schedule adapts in both directions, because each truncation has its
own solvability boundary and the boundaries are not monotone in the grid:
a stalled drive step is cut (halved by default); a stall at the minimum
step grows the grid at the current converged drive; and a point carried
to a larger grid which fails to reconverge there retreats along the walk
before the schedule grows past it. The change a growth makes, the modes
the coarser truncation leaves out, grows with the drive, so a growth
which fails is cut as a stalled drive step is: the next start is the
walk's latest point converged on a coarser grid at no more than `stepcut`
times the drive of the last try, solved on the larger grid at its own
drive, where it solves the coarser truncation (when the walk has no point
that low, the grid before the larger one steps its drive down to that
fraction first, from its point at the lowest drive it converged at); the
walk then climbs on the larger grid from the drive it reconverged at,
and a retreat below the minimum step `smin` gives up.
Interior points converge only to `interiorrtol` under a small iteration
budget, since they exist to keep the iterate inside the basin; so does
every attempt at full drive which does not start from a point converged
there on the finest grid, a growth to the finest grid as a climb on it,
so that a failing one ends within that budget. The one expensive solve,
the final one, starts from the first point converged at full drive on
the finest grid, inside the basin, with the caller's tolerances and
escalation, and gives the outputs asked for. The caller's `iterations`
bound the Newton iterations of the whole walk, every attempt counted,
the stalled ones and the retreats included: an interior solve takes at
most `interioriterations` of those left, and the final solve the rest. An
[`ExternalSolver`](@ref) reports no Newton iterations, so its stages are
bounded by `maxattempts` alone and the caller's solver bounds its own
work.

Only a stall from a point converged on the finest grid itself is reported
as bracketing a fold, the end of the solution branch (the self
oscillation threshold) between the last converged drive fraction and the
stalled one; the report is what the search saw, not a proof that no
operating point exists at the requested drive. Before reporting it, and
only when the stalled target was below full drive, one further attempt at
full drive is made from the last converged point, a probe like the
others, since a coexisting branch may reach it, and the final solve
follows when it converges; failing that, the solve returns not converged
with a warning stating the bracket,
and `solverinfo.sourcefold` holds the last converged drive fraction (it
stays `NaN` for the other ways a schedule ends). No path throws: a
schedule which cannot reach the point (its attempts or its iterations
spent, a carried point which reconverges from none of the walk's points
below its drive, a first stage which converges at no drive down to the
minimum step) warns, returns not converged, and records the whole walk in
`solverinfo.stages`. What it returns is at the modes of the finest grid,
at full drive and with the keyed arrays and the operating point asked
for, like the outcome of a direct method which does not converge: its
last attempt when that was the final solve, and otherwise, evaluated on
the finest grid at full drive by the inner method given no iterations
(an attempt recorded as `:evaluate`), its last attempt when that was at
full drive on the finest grid, else its last converged point, or its
last attempt when nothing converged; with no attempt before it, the cold
start is evaluated. An evaluated point is not converged, whatever its
residual: no step was taken from it to show that it is a root. Its
`solverinfo.initialresidual` is that of the first stage, at its drive
fraction.

# The schedule, the fields of `m`
- `grids = defaultgridladder(Nharmonics; floor = sourceharmonics(sources))`:
    the coarse to fine ladder of retained harmonic caps, whose last entry
    must equal `Nharmonics`; the default's coarsest grid retains the
    harmonics the sources are applied at.
- `s0 = 0.5`: the first drive fraction attempted.
- `smin = 0.02`: the minimum drive step; a stall below it grows the grid,
    and a retreat whose drive would fall below it gives up.
- `interiorrtol = 1e-7`, `interioriterations = 60`: the tolerance and the
    Newton budget of the interior points, each drawn from the walk's
    `iterations`. The budget is small on purpose: a
    stalled probe is evident within tens of iterations, and interior stalls
    are the overhead of the walk.
- `interiorbacktracks = 4`: the backtracks a line search of an interior
    point takes at most, where the method of the stages allows more,
    without the `rescale` trial of [`Backtracking`](@ref)
    ([`withbacktracks`](@ref)). Limiting trials on a struggling probe
    lets the walk retry with a smaller drive increment. The final solve
    keeps the line search of `inner`.
- `inner = NewtonKrylov()`: the method of every stage. The interior
    solves do not escalate its preconditioner ([`withescalation`](@ref)):
    an interior probe exists only to produce a cheap warm start, and at a
    high tone count the full factorization may not fit in memory; a probe
    which fails without escalation is a stall, which the schedule answers
    with a smaller step. The final solve keeps the escalation of `inner`;
    the attempts at full drive before it are interior solves.
- `maxattempts = 60`: a bound on the number of solves the schedule makes,
    every one counted: the drive steps, the retreats and growths, the
    branch-end jump, and the evaluation of the point a schedule which gives
    up returns. Every solve but the final one is made only when the
    budget leaves one more beside it, for the final solve or that
    evaluation.

# Keywords
- `warnnotconverged = true`: warn when the schedule ends without the
    requested point, and run the checks of the point it reaches which
    warn, once. The stage solves never warn: a stage which does not
    converge is how the schedule finds its step.
- `stepgrowth = 2.0`, `stepcut = 0.5`, `resumestep = s0/2`: the steps of
    the walk, the factor a converged drive step grows the next by, up to
    full drive; the factor a stalled one is cut by, and the drive of a
    failed growth for the start of the next try; and the drive step the
    walk climbs on with once a carried point has reconverged. They are
    neither fields of `m` nor keywords [`hbnlsolve`](@ref) forwards: they
    are set by calling this function with a compiled circuit.
"""
function stagedhbnlsolve(m::Staged, w::NTuple{N,Float64},
    Nharmonics::NTuple{N,Int}, sources::Vector{SourceTuple{N}},
    psc::CompiledCircuit, circuitdefs::Dict{Any,Any};
    kwargs...) where {N}
    # a barrier on the inner method: the schedule holds it as an abstract
    # field, and the stage solves below must see its concrete type, or
    # every stage is called with keywords of unknown type. Through
    # `invokelatest` rather than a plain call, because a plain call with an
    # abstract argument is also inferred for that abstract signature (one
    # method matches), and that inference of the whole continuation and the
    # compiled circuit solve behind it, for an instance which never runs,
    # took longer than compiling the one which does.
    return Base.invokelatest(stagedhbnlsolve, m.inner, m, w, Nharmonics,
        sources, psc, circuitdefs; kwargs...)
end

function stagedhbnlsolve(inner::AbstractHBNonlinearSolver, m::Staged,
    w::NTuple{N,Float64}, Nharmonics::NTuple{N,Int},
    sources::Vector{SourceTuple{N}}, psc::CompiledCircuit,
    circuitdefs::Dict{Any,Any};
    iterations = 1000,
    Nevaluationharmonics::NTuple{N,Int} = map(i -> 2i, Nharmonics),
    frequencywindow = (0, Inf),
    maxintermodorder = Inf, dc::Bool = false, odd::Bool = true,
    even::Bool = false, rtol = 1e-8, atol = 0.0,
    keyedarrays::Bool = true,
    sensitivitynames::AbstractVector = String[],
    returnoperatingpoint::Bool = false, backend = CPU(),
    warnnotconverged::Bool = true, stepgrowth = 2.0, stepcut = 0.5,
    resumestep = m.s0/2) where {N}

    (; s0, smin, interiorrtol, interioriterations, interiorbacktracks,
        maxattempts) = m
    (stepgrowth >= 1 && 0 < stepcut < 1 && resumestep > 0) ||
        throw(ArgumentError(lazy"the steps of the walk take `stepgrowth` = $(stepgrowth) >= 1, 0 < `stepcut` = $(stepcut) < 1 and `resumestep` = $(resumestep) > 0."))
    # refused before the walk, whose solves short of the final one are
    # held to `interiorrtol`
    atol >= 0 || throw(ArgumentError(lazy"`atol` = $(atol) must be nonnegative."))
    0 <= rtol < Inf || throw(ArgumentError(
        lazy"`rtol` = $(rtol) must be finite and nonnegative."))
    # the ladder of retained harmonic caps: the default for this problem's
    # `Nharmonics`, or the one the schedule states, which must end at it
    grids = isnothing(m.grids) ?
        defaultgridladder(Nharmonics; floor = sourceharmonics(sources)) :
        Vector{NTuple{N,Int}}(m.grids)
    isempty(grids) && throw(ArgumentError("`grids` must not be empty."))
    grids[end] == Nharmonics || throw(ArgumentError(
        lazy"the finest grid $(grids[end]) must equal `Nharmonics` = $(Nharmonics)."))

    interior = withbacktracks(withescalation(inner, false), interiorbacktracks)

    # Every stage uses the full transform grid `Nevaluationharmonics`, so
    # the aliasing of the nonlinear products is the same on every stage;
    # the ladder only sets the modes retained as unknowns.
    #
    # What the stages of one grid share is built once per grid: its mode
    # set with the Fourier indices, the circuit matrices at its mode count,
    # and a reuse object holding the system, the preconditioner's symbolic
    # factorization and the Krylov workspace, which each drive step rebinds
    # to its sources rather than rebuilds (see `HBReuse`). The component
    # values are resolved once for every grid. The first grid's mode set
    # is built before any solve, which checks `Nevaluationharmonics`. The
    # grids' reuses are the walk's own. The current grid's holds what its
    # solves built; a grid the walk has grown past gives all of it up
    # (`discard!`), since only a retreat solves there again, which builds it
    # anew, and the memory is the next grid's. Every one gives back its
    # factors however the walk ends (see `releasefactors!`).
    vvn = componentvaluestonumber(psc.componentvalues, circuitdefs)
    owned = HBReuse[]
    finished = false
    function gridstate(grid)
        freq, indices = pumpmodeset(w, Nharmonics, Nevaluationharmonics;
            dc = dc, odd = odd, even = even,
            maxintermodorder = maxintermodorder,
            frequencywindow = frequencywindow,
            retained = map(min, Nharmonics, grid))
        nm = numericmatrices(psc, vvn; Nmodes = length(freq.modes))
        # the last drive the matrices were made at, none yet
        reuse = HBReuse()
        push!(owned, reuse)
        return (freq = freq, indices = indices, nm = nm, reuse = reuse,
            driven = Ref((NaN, nm)))
    end
    # the grid a growth leaves, which becomes the one a retreat solves on:
    # it keeps its modes and circuit matrices and gives up what its solves
    # built; the grid before it, unreachable then, gave up its own when the
    # walk left it
    function leave(state)
        discard!(state.reuse, backend)
        return state
    end
    # a grid's circuit matrices at the drive `s`, the last ones made kept,
    # so that a solve again at the same drive (the polish at the point of
    # its probe) is handed the same matrices, from which its reuse sees
    # that nothing moved (see `sameinputs`)
    function drivenon(state, s)
        held = state.driven[]
        held[1] == s && return held[2]
        nm = drivenmatrices(state.nm, psc.componenttypes, s)
        state.driven[] = (Float64(s), nm)
        return nm
    end
    scaled(s) = SourceTuple{N}[(mode = t.mode, port = t.port,
        current = s*t.current) for t in sources]
    # the Newton iterations the walk has left: `iterations` bounds every
    # solve of it together, each interior one taking at most
    # `interioriterations` of them and the final one what remains
    stagerecords = AbstractStageInfo[]
    left() = iterations - sum(r -> r.iterations, stagerecords; init = 0)
    solve(state, s, x0, final; steps = final ? left() :
            min(interioriterations, left())) = solvemethod(w, scaled(s),
        state.freq, state.indices, psc, drivenon(state, s);
        reuse = state.reuse,
        method = final ? inner : interior,
        # a stage solve which does not converge is how the continuation
        # finds its step rather than a failure of the solve the caller
        # asked for, and the outcome of the schedule is warned about and
        # checked here
        warnnotconverged = false,
        # typed here, whatever the loop below inferred for its carried point,
        # so the stage solve is called with keywords of known type
        x0 = initialguess(x0),
        keyedarrays = final ? keyedarrays : false,
        sensitivitynames = final ? sensitivitynames : String[],
        returnoperatingpoint = final ? returnoperatingpoint : false,
        backend = backend,
        rtol = final ? rtol : interiorrtol, atol = atol,
        iterations = steps)

    try
        gi = 1
        state = gridstate(grids[gi])   # what the stages of the current grid share
        coarse = state      # and of the grid before it, which a retreat solves on
        s = 0.0             # last converged drive fraction on the current grid
        ds = s0
        x = nothing         # its solution, in the raw nodeflux layout
        out = nothing
        # Every solve counts against `maxattempts`. One which does not reach
        # full drive on the finest grid keeps one in reserve, for the
        # evaluation a schedule which gives up after it ends with, and for the
        # branch-end jump, which follows such a solve and reaches full drive
        attempts = 0
        affordable(n, final) = n + (final ? 1 : 2) <= maxattempts
        # the budget the walk spent: its Newton iterations, or its solves
        # why a schedule which gave up did, warned once the evaluation at
        # full drive it ends with has not converged
        failure = Ref{Any}(nothing)
        spent(s, grid) = (failure[] = left() <= 0 ?
            lazy"the staged schedule did not converge in `iterations` = $(iterations) Newton iterations: $(stallmessage(:iterations)); last converged drive fraction $(s) on grid $(grid)." :
            lazy"the staged schedule did not converge in `maxattempts` = $(maxattempts) solves; last converged drive fraction $(s) on grid $(grid).")
        # every point the walk converged at, in order: its drive fraction, its
        # grid and its solution on that grid, the starts a retreat chooses from
        path = NamedTuple{(:s, :gi, :point),Tuple{Float64,Int,Any}}[]
        keep!(out, gi, s) = push!(path, (s = Float64(s), gi = gi,
            point = (nodeflux = Array(out.nodeflux), Nmodes = out.Nmodes,
                modes = out.modes)))
        pendinggrow = false
        last = nothing      # the most recent attempt, converged or not
        lastfinal = false   # whether it was the final solve
        lastfull = false    # whether it was a solve at full drive on the finest grid
        gaveup = false      # the schedule ended without the requested point
        fold = NaN          # the last converged drive fraction below a fold
        record = function (cand, grid, sfrom, starget, action, accepted, secs)
            info = cand.solverinfo
            push!(stagerecords, StagedStageInfo(info.converged,
                sum(st -> st.iterations, info.stages; init = 0), grid,
                Float64(sfrom), Float64(starget), Float64(starget - sfrom),
                action, accepted, secs, Float64(info.finalresidual), info.stages))
            return nothing
        end
        while true
            starget = min(1.0, s + ds)
            finest = gi == length(grids)
            # the final solve polishes a point converged at full drive on the
            # finest grid; every attempt at full drive from anywhere else, a
            # growth to the finest grid as a climb on it, is a probe like any
            # interior point, so that a failing one ends within the interior
            # budget
            final = finest && starget >= 1.0 && s >= 1.0 && !pendinggrow
            if !affordable(attempts, final) || left() <= 0
                spent(s, grids[gi])
                gaveup = true
                break
            end
            attempts += 1
            t0 = time_ns()
            cand = solve(state, starget, x, final)
            last, lastfinal = cand, final
            lastfull = finest && starget >= 1.0
            ok = cand.solverinfo.converged
            # the first solve after carrying a full drive point to a larger
            # grid is a growth, not a drive advance
            record(cand, grids[gi], s, starget,
                final ? :final : (pendinggrow ? :grow : :advance), ok,
                (time_ns() - t0)/1e9)
            ok && (pendinggrow = false)
            if final && !ok
                # the polish of a point converged to `interiorrtol` at full drive
                # missed the caller's tolerance
                failure[] = lazy"the staged schedule converged at full drive on the finest grid $(grids[gi]) to `interiorrtol` = $(interiorrtol), and the final solve from there did not reach `rtol` = $(rtol): $(stallmessage(cand.solverinfo.stages[end]))."
                gaveup = true
                break
            end
            if !ok && left() <= 0
                # a stall which spent the budget says nothing of the step
                spent(s, grids[gi])
                gaveup = true
                break
            end
            if ok
                out = cand
                s = starget
                final && break
                keep!(out, gi, s)
                if s >= 1.0 && finest
                    # a probe converged at full drive on the finest grid: the
                    # next solve is the final one, from it
                    x = vec(reshape(Array(out.nodeflux), out.Nmodes, :))
                elseif s >= 1.0
                    # full drive reached on a coarse grid: grow the grid
                    coarse = leave(state)
                    state = gridstate(grids[gi+1])
                    x = stagedembed(out, state.freq.modes)
                    gi += 1
                    pendinggrow = true
                else
                    x = vec(reshape(Array(out.nodeflux), out.Nmodes, :))
                    ds = min(stepgrowth*ds, 1.0 - s)
                end
            elseif starget - s > smin
                # cut the effective step rather than `ds`, so that a target
                # capped at full drive is not re-attempted identically
                ds = stepcut*(starget - s)
            elseif isnothing(x)
                # nothing has converged: the first grid stalls at every drive
                # down to the minimum step, and there is no point to grow from
                # or to bracket a fold with
                failure[] = lazy"the first stage converged at no drive fraction down to $(round(starget, sigdigits = 3)) on grid $(grids[gi]); lower `s0` or `smin`."
                gaveup = true
                break
            elseif pendinggrow || gi < length(grids)
                # A point carried from a coarser grid which has not converged on
                # this one (`x` is the carried point); or a stall of a point
                # converged on this grid, below the finest, which is its own
                # solvability boundary, so that the grid grows at the converged
                # drive. A growth which does not converge retreats along the
                # walk, since neither a growth past this grid nor a fold
                # diagnosis may rest on a drive established with a different
                # truncation: the change a growth makes, the modes the coarser
                # truncation leaves out, grows with the drive, so a failed try
                # is cut as a stalled drive step is, and the next start is the
                # walk's latest point converged on a coarser grid at no more than
                # `stepcut` times the drive of the last try, solved on this grid
                # at its own drive, where it solves the coarser truncation. With
                # no point that low, the grid before this one steps its drive
                # down to that fraction first, from its point nearest above it,
                # so that every try starts near its target. The retreat
                # ends when one reconverges, and the walk climbs from there, or
                # below the minimum step `smin`. Each solve keeps one in reserve,
                # and the budget may stop the retreat short.
                if attempts + 2 > maxattempts
                    spent(s, grids[gi])
                    gaveup = true
                    break
                end
                # the first try of a stall's growth is at the converged drive,
                # from the converged point; every later one, and every try of a
                # carried point, retreats from `tried`, the drive of the last
                growing = !pendinggrow
                if growing
                    coarse = leave(state)
                    state = gridstate(grids[gi+1])
                    x = stagedembed(out, state.freq.modes)
                    gi += 1
                end
                tried = s
                reconverged = false
                exhausted = false
                # whether the retreat solved on the grid before this one,
                # which then gives up again what that solve built
                down = false
                # whether the last try which failed was that grid's step down
                stepfailed = false
                while !reconverged
                    # a retreat ends when the walk's iterations are spent
                    left() <= 0 && break
                    if growing
                        sk, start = s, x
                        growing = false
                    else
                        t = stepcut*tried
                        if t < smin
                            exhausted = true
                            break
                        end
                        # `let` binds what the predicate captures, which is then
                        # not boxed
                        k = let g = gi, t = t
                            findlast(p -> p.gi < g && p.s <= t, path)
                        end
                        if isnothing(k)
                            # the grid before this one at the drive `t`, from
                            # its point nearest above it, the one at its lowest
                            # drive: none lies at or below `t`
                            attempts + 2 > maxattempts && break
                            attempts += 1
                            j = 0
                            for (i, p) in pairs(path)
                                p.gi == gi - 1 && (j == 0 || p.s <= path[j].s) &&
                                    (j = i)
                            end
                            t0 = time_ns()
                            stepped = solve(coarse, t, vec(reshape(path[j].point.nodeflux,
                                path[j].point.Nmodes, :)), false)
                            down = true
                            last, lastfinal, lastfull = stepped, false, false
                            record(stepped, grids[gi-1], s, t, :grow,
                                stepped.solverinfo.converged, (time_ns() - t0)/1e9)
                            if stepped.solverinfo.converged
                                keep!(stepped, gi - 1, t)
                            else
                                tried = t
                                stepfailed = true
                            end
                            continue
                        end
                        sk = path[k].s
                        start = stagedembed(path[k].point, state.freq.modes)
                    end
                    attempts + 2 > maxattempts && break
                    attempts += 1
                    t0 = time_ns()
                    re = solve(state, sk, start, false)
                    last, lastfinal, lastfull = re, false, false
                    tried = sk
                    stepfailed = false
                    record(re, grids[gi], s, sk, :grow,
                        re.solverinfo.converged, (time_ns() - t0)/1e9)
                    if re.solverinfo.converged
                        out = re
                        s = sk
                        keep!(out, gi, s)
                        x = vec(reshape(Array(out.nodeflux), out.Nmodes, :))
                        reconverged = true
                    end
                end
                down && leave(coarse)
                if !reconverged
                    if exhausted && stepfailed
                        failure[] = lazy"the carried point did not reconverge on grid $(grids[gi]), and the grid before it, $(grids[gi-1]), did not converge at the drive fraction $(round(tried, sigdigits = 3)) from its point at the lowest drive it converged at; a retreat below it would fall below the minimum step $(smin)."
                    elseif exhausted
                        failure[] = lazy"the carried point did not reconverge on grid $(grids[gi]) from a point converged on a coarser grid at any drive fraction down to $(round(tried, sigdigits = 3)), the last before the minimum step $(smin); the truncation boundaries of the ladder are too far apart. Add an intermediate grid."
                    else
                        spent(s, grids[gi])
                    end
                    gaveup = true
                    break
                end
                pendinggrow = false
                ds = resumestep
            else
                # The continuation branch ends between s and starget. Before
                # declaring the operating point nonexistent, attempt the full
                # drive directly from the last converged point: coexisting
                # branches are common in this regime, and a plain damped solve
                # may reach one. One bounded attempt, a probe like the others,
                # recorded either way, made when it leaves one solve for the
                # final one or the evaluation; a converged one is polished by the
                # final solve.
                if starget < 1.0 && !isnothing(x) && attempts + 2 <= maxattempts
                    attempts += 1
                    t0 = time_ns()
                    jump = solve(state, 1.0, x, false)
                    last, lastfinal, lastfull = jump, false, true
                    record(jump, grids[gi], s, 1.0, :advance,
                        jump.solverinfo.converged, (time_ns() - t0)/1e9)
                    if jump.solverinfo.converged
                        out = jump
                        s = 1.0
                        keep!(out, gi, s)
                        x = vec(reshape(Array(out.nodeflux), out.Nmodes, :))
                        continue
                    end
                end
                failure[] = lazy"no harmonic balance solution was found at the requested drive: the source continuation converged at $(round(s, digits = 4)) of the requested amplitudes on the finest grid $(grids[end]) and stalled at $(round(starget, digits = 4)), and a direct solve at full drive from the last converged point also failed. This is what a fold of the solution branch between those two drives (the self oscillation threshold) looks like, but a failed search is not a proof that no operating point exists: a tighter continuation, another initial point or a different method may still reach one."
                fold = s
                gaveup = true
                break
            end
        end
        # a schedule which gave up returns with the whole walk
        # recorded, and at the modes, the drive and with the outputs asked for:
        # its last attempt when that was the final solve; otherwise, evaluated
        # at full drive on the finest grid without a step (the solve its last
        # one kept in reserve, recorded as an attempt), its last attempt when
        # that was a probe at full drive on the finest grid, else its last
        # converged point, or its last attempt when nothing converged, carried
        # to the finest grid; with no attempt before it, the cold start is
        # evaluated. The outcome is checked, or its failure warned, once
        if gaveup && !lastfinal
            attempts += 1
            endstate = gi == length(grids) ? state :
                (leave(state); gridstate(grids[end]))
            start = lastfull ? last : something(out, last, Some(nothing))
            t0 = time_ns()
            out = solve(endstate, 1.0, isnothing(start) ? nothing :
                stagedembed(start, endstate.freq.modes), true; steps = 0)
            record(out, grids[end], s, 1.0, :evaluate,
                out.solverinfo.converged, (time_ns() - t0)/1e9)
        elseif gaveup
            out = last
        end
        # the outcome is the point returned: the final solve's, or the
        # evaluation of a walk which gave up, which has not converged
        converged = out.solverinfo.converged
        if warnnotconverged
            converged ? checkjunctioncurrents(out, psc) :
                isnothing(failure[]) || @warn failure[]
        end
        # the diagnostics are the whole walk, one StagedStageInfo per attempt
        # with its inner solver records; every schedule records a first
        # attempt, whose solve holds the initial residual
        si = out.solverinfo
        F0 = stagerecords[1].inner[1].normresidual[1]
        out = withsolverinfo(out, SolverInfo(stagerecords, F0,
            si.finalresidual, converged, fold, si.rtol, si.atol,
            si.precision))
        finished = true
        return out
    finally
        # the factors of the grids not left behind, whether the walk
        # returned or threw, every grid's whatever another's release throws
        releaseeach!(owned, finished)
    end
end
