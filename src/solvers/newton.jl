# Newton's method with an assembled Jacobian and a sparse factorization.

# `factorize` of the host sparse factorizations; the types are defined in
# solvers/options.jl. KLU's fill reducing ordering is chosen by measurement
# (`kluordered`), and its refactorization reuses the symbolic analysis and
# checks the pivots it reuses (`klurefactor!`).
factorize(f::KLUFactorization, A) = kluordered(A; f.kwargs...)
refactorize!(f::KLUFactorization, F, A) = klurefactor!(F, A, f.pivottol; f.kwargs...)
factorize(f::LUFactorization, A) = lu(A; f.kwargs...)
refactorize!(f::LUFactorization, F, A) = lu!(F, A; f.kwargs...)
factorize(f::QRFactorization, A) = qr(A; f.kwargs...)

"""
    solveonbackend!(fj!, F, J, x, backend; kwargs...)

Solve the nonlinear system on the backend its Jacobian and factorization live
on, returning the iteration information and writing the converged state back
into the host vectors `F` and `x`.

The state has to go where the Jacobian is, so that the assembly, the linear
solve and the line search all stay on one side. On `CPU()` `tobackend` adopts
the caller's vectors and the copies back are between an array and itself, so
this is exactly [`nlsolve!`](@ref).
"""
function solveonbackend!(fj!::Function, F::AbstractVector, J,
    x::AbstractVector, backend; kwargs...)

    xb = tobackend(backend, x)
    Fb = tobackend(backend, F)
    # the residual erased, so that the iteration is compiled once per
    # vector and Jacobian type rather than once per system
    info = nlsolve!(ErasedFunction(fj!), Fb, J, xb; kwargs...)
    copyto!(x, tohost(xb))
    copyto!(F, tohost(Fb))
    return info
end

"""
    nlsolve!(fj!, F, J, x; iterations = 1000, atol = 1e-8, rtol = 0.0,
        factorization = KLUFactorization(), cache = FactorizationCache(),
        linesearch = Backtracking(), maxcontraction = MAXCONTRACTION,
        certificateforcing = CERTIFICATEFORCING, scale = nothing)

Newton's method with a line search on an assembled Jacobian. `fj!(F, J, x)`
must write the residual into `F` when `F !== nothing` and the Jacobian into
`J` when `J !== nothing`. `x` is updated in place and holds the solution on
return; `F` holds the residual there.

Each iteration solves `J*pₖ = -F` for the Newton step through the
factorization of `J` and takes the length of the step from the
[`backtracking_linesearch!`](@ref) along it.

# Keywords
- `iterations = 1000`: the maximum number of Newton iterations.
- `atol = 1e-8`: converged when `norm(F) <= atol` after a step whose
    Newton correction at the point it reached, with the Jacobian there,
    is at most `maxcontraction` times the step
    ([`tracecontracted!`](@ref)). The correction is the one of the
    factors the step came from where it leaves at most
    `certificateforcing` of the residual under the Jacobian at the
    point, and otherwise that of the Jacobian factorized there, from
    which a point refused takes its step; the verdict is not a step of
    `iterations`. A start
    which meets the tolerance is not accepted as it is: the iteration
    takes a step from it ([`tracestart!`](@ref)).
- `rtol = 0.0`: a relative tolerance; the effective tolerance is
    `max(atol, rtol*norm(F0))` with `F0` the initial residual. When the
    relative one is the larger it asks for a reduction, and the residual
    alone decides.
- `maxcontraction = MAXCONTRACTION`, one quarter: the contraction a step
    which meets the tolerance must show.
- `certificateforcing = CERTIFICATEFORCING`, one eighth: the share of the
    residual a correction may leave and still certify a root.
- `scale = nothing`: the scale of the residual, equation by equation
    ([`rowverdict`](@ref)), whose verdict at each point then decides in
    place of `atol` and `rtol`: a step meets it where every equation is
    within its tolerance or the rounding of its own terms, and converges
    without the contraction only where every one is within that rounding,
    with the reason `:floor`; the correction of the contraction is solved
    from the equations above their rounding ([`roundedrows!`](@ref)).
- `factorization = KLUFactorization()`: the sparse factorization of `J`.
- `cache = FactorizationCache()`: the [`FactorizationCache`](@ref) `J` is
  factorized into. A caller which solves again with a matrix of the same
  pattern hands in the one of the last solve, whose fill reducing
  ordering and symbolic analysis the refactorizations then reuse.
- `linesearch = Backtracking()`: the [`Backtracking`](@ref) of every
  search of the iteration: the Armijo constant, the safeguards, the trial
  budget, whether a backtrack is fitted or halved and what the first fit
  models, and the count of consecutive failed searches which is a stall.

Returns an [`IterationInfo`](@ref) with per-iteration diagnostics:
`normresidual` (residual norms, starting at the initial point), `alpha`
(step lengths), `backtracks` (trial evaluations after each iteration's
first), and `reason`, why the iteration ended: `:converged`, `:floor`
(converged at the rounding of the residual's evaluation), `:precision`
(that rounding swamps the currents solved for), `:iterations`, `:linesearch` (no decrease at all, two consecutive steps
short of the Armijo condition, or a direction which is not a descent
direction, or whose merit or slope is not finite), `:progress` (the
residual stopped coming down, or comes down too slowly to reach the
tolerance within the steps left or, nearer the tolerance than the start,
within as many steps again as the iteration has taken, and its rate is
not improving, [`residualstalled`](@ref), or points below the tolerance
were refused as roots for as many steps as a root takes,
[`tracecontracted!`](@ref); a first such judgement is given a fresh
history, and the iteration ends if the stall persists over it), or
`:nonfinite` (the residual norm at the initial point is not finite, and
no step is taken); see [`stallmessage`](@ref).
"""
function nlsolve!(fj!::Function, F::AbstractVector{T}, J::AbstractArray{T},
    x::AbstractVector{T}; iterations = 1000, atol = 1e-8, rtol = 0.0,
    factorization = KLUFactorization(),
    cache::FactorizationCache = FactorizationCache(),
    linesearch::Backtracking = Backtracking(),
    maxcontraction = MAXCONTRACTION,
    certificateforcing = CERTIFICATEFORCING, scale = nothing) where T

    if size(J, 1) != size(J, 2)
        throw(DimensionMismatch(lazy"The Jacobian `J` matrix must be square."))
    end

    if size(J, 2) != length(x)
        throw(DimensionMismatch(lazy"Second axis of Jacobian `J` must have the same length as the input `x`."))
    end

    if size(J, 1) != length(F)
        throw(DimensionMismatch(lazy"First axis of the Jacobian `J` must have the same length as the residual `F`."))
    end

    deltax = copy(x)
    xcandidate = copy(x)
    Fbest = similar(F)
    Fspare = similar(F)

    # validate every option before the first residual evaluation; the line
    # search validated its own when it was built
    if iterations < 0
        throw(ArgumentError(lazy"`iterations` = $(iterations) must be nonnegative."))
    end
    if !(atol >= 0)
        throw(ArgumentError(lazy"`atol` = $(atol) must be nonnegative."))
    end
    if !(0 <= rtol < Inf)
        throw(ArgumentError(lazy"`rtol` = $(rtol) must be finite and nonnegative."))
    end
    maxcontraction > 0 || throw(ArgumentError(
        lazy"`maxcontraction` = $(maxcontraction) must be positive."))

    # the record and the acceptance rules shared with `nlsolvekrylov!`
    tr = NewtonTrace{real(T)}(linesearch.maxfailures)
    normF = tr.normresidual
    steps = 0

    # evaluate the residual at the initial point. A start is no root by
    # its residual (`tracestart!`): the iteration ends there only on a
    # residual which is zero or not finite. `rtol` adds the relative test
    # beside the absolute one, satisfied when either holds; at `rtol = 0`
    # the tolerance is exactly `atol`. See `nlsolvekrylov!`.
    fj!(F, nothing, x)
    ended = tracestart!(tr, F, atol, rtol; scale, x)
    # the pivots its factorizations replaced
    perturbed = 0
    # only a point from which a step will be taken needs a Jacobian
    !ended && steps < iterations &&
        (perturbed += factorizeat!(fj!, J, x, cache, factorization))
    # whether `deltax` holds the correction at `x` already, the one the
    # verdict on `x` was taken from
    solved = false
    # the stall rule judges the history from here, against the steps left;
    # a first stall is given a fresh history, over which a residual still
    # coming down may show it is only crossing a plateau, and a stall which
    # persists over it ends the iteration
    progressstart = length(normF)
    judged = false

    # perform Newton's method with linesearch based on Nocedal and Wright
    # chapter 3 section 5.
    while steps < iterations
        ended && break
        steps += 1

        # F and x are consistent here, and cache.factorization matches
        # the J from which deltax will be computed

        # solve the linear system
        solved || trysolve!(deltax, cache.factorization, F)
        solved = false

        # multiply deltax by -1
        rmul!(deltax, -1)

        # calculate the objective function and the derivative of the
        # objective with respect to the scalar variable alpha which
        # parameterizes the path between the old x and the new x.
        # Note: the dot product takes the complex conjugate of the first
        # vector
        ϕ0 = real(0.5*dot(F, F))
        # the model slope Re(F'*J*deltax), -||F||² up to the rounding of
        # the solve for the J that produced deltax
        dϕ0dα = real(dot(F, J, deltax))

        # check before the line search, which takes the merit and the slope
        # as valid. a non-finite merit, or a search direction which is not a
        # descent direction, which an inaccurate solve of an ill conditioned
        # `J` can give, is a numerical outcome of this solve rather than a
        # caller error, and ends it, not converged, with its best point,
        # instead of throwing out of the middle of the solve
        if !descenttrial(ϕ0, dϕ0dα)
            tracenodecrease!(tr, F)
            break
        end

        alpha1, ϕα, accepted, backtracks = newtontrial!(
            tr, fj!, F, xcandidate, x, deltax, ϕ0, dϕ0dα, linesearch, Fbest)

        if iszero(alpha1)
            # the linesearch exhausted its budget without finding any
            # decrease along the Newton direction; F again holds the
            # residual at the unchanged x, so no progress is possible and
            # we stop, reporting non-convergence
            tracenodecrease!(tr, F)
            break
        end

        # accept the trial point: F already holds the residual there (the
        # linesearch postcondition), and the tolerance is decided on it
        # now, before any Jacobian evaluation. Repeated line searches which
        # return the best decreasing trial instead of an Armijo accepted
        # step are a stall. The (decreasing) step was already taken, so the
        # reported state is the best point found, and the Jacobian is not
        # refreshed since it would not be used.
        # the step taken, before the state moves to it
        Fspare .= xcandidate .- x
        steplength = norm(Fspare)
        copyto!(x, xcandidate)
        outcome = tracestep!(tr, F, accepted; x)
        (outcome === :ended || outcome === :linesearch) && break
        # a point which meets the tolerance is a root when the Newton
        # correction there is small beside the step which reached it
        # (`tracecontracted!`), solved from the residual of the equations
        # above their rounding, which `Fbest` holds (`roundedrows!`). The
        # correction is taken with the Jacobian at the point: from the
        # factors the step came from where the residual they leave under
        # that Jacobian is within the certificate's reduction, and
        # otherwise from the Jacobian factorized there, which a point
        # refused takes its step from. The verdict is not a step of the
        # budget
        if outcome === :met
            fj!(nothing, J, x)
            roundedrows!(copyto!(Fbest, F), tr.scale)
            trysolve!(deltax, cache.factorization, Fbest)
            mul!(Fspare, J, deltax)
            Fspare .= Fbest .- Fspare
            certified = norm(Fspare) <= certificateforcing*norm(Fbest)
            if certified
                if tracecontracted!(tr, norm(deltax), steplength;
                        maxcontraction, iteratenorm = norm(x))
                    takecorrection!(tr, fj!, F, x, deltax, Fspare, xcandidate)
                    break
                end
                steps < iterations || break
            end
            tryfactorize!(cache, factorization, J)
            perturbed += pivotsperturbed(cache.factorization)::Int
            trysolve!(deltax, cache.factorization, Fbest)
            solved = true
            if !certified && tracecontracted!(tr, norm(deltax), steplength;
                    maxcontraction, iteratenorm = norm(x))
                takecorrection!(tr, fj!, F, x, deltax, Fspare, xcandidate)
                break
            end
        end

        if tracestalled(tr, progressstart; remaining = iterations - steps)
            if judged
                tr.reason = :progress
                break
            end
            judged = true
            progressstart = length(normF)
            tr.deadline = 0
        end

        # refresh and refactor the Jacobian at the new x for the next
        # step, when the budget leaves one and the verdict did not already
        steps < iterations || break
        solved || (perturbed += factorizeat!(fj!, J, x, cache, factorization))
    end
    traceend!(tr, F)
    # the solves the returned point was taken from
    checksolves(cache.factorization)

    return IterationInfo(tr; perturbedpivots = perturbed)
end

# the Jacobian at `x` into `J`, factorized into `cache` for the step from
# there; returns the pivots the factorization replaced
function factorizeat!(fj!, J, x, cache::FactorizationCache, factorization)
    fj!(nothing, J, x)
    tryfactorize!(cache, factorization, J)
    return pivotsperturbed(cache.factorization)::Int
end
