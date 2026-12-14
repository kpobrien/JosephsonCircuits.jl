# The vocabulary of the solvers: the objects a caller composes to say how
# an operating point is solved. Every option is a keyword of the object it
# configures and of nothing else; the objects validate their own keywords.
# A method holds a preconditioner, a linear solver and a refresh policy; a
# preconditioner holds the factorization it is built with. The runtime
# preconditioner these specify, `ModeCouplingPreconditioner`, keeps its
# suffixed name and is built by the solver from these values.

# ---------------------------------------------------------------- factorizations

"""
    AbstractFactorization

A sparse factorization method. A concrete method `f` implements
`factorize(f, A)`, which computes a factorization of `A` (the symbolic
analysis and the first numeric factorization), and `refactorize!(f, F, A)`,
which refactorizes `A` into the existing `F` reusing its symbolic analysis
and returns `F`, or `nothing` when the method has no in place
refactorization.

The methods are [`KLUFactorization`](@ref), [`LUFactorization`](@ref),
[`QRFactorization`](@ref), [`CUDSSFactorization`](@ref),
[`StructuredFactorization`](@ref) and, for the transient's batches,
[`BatchedLUFactorization`](@ref).
"""
abstract type AbstractFactorization end

refactorize!(::AbstractFactorization, F, A) = nothing

"""
    factorizationprecision(f::AbstractFactorization)

The floating point type the matrix handed to `f` is built and factorized
in, `nothing` when it follows the iteration's.
[`CUDSSFactorization`](@ref) and [`StructuredFactorization`](@ref) can
request one; KLU and UMFPACK factorize in double
precision whatever they are handed.
"""
factorizationprecision(::AbstractFactorization) = nothing

"""
    withprecision(f::AbstractFactorization, T)

The factorization `f` holding its factors in `T`: a
[`CUDSSFactorization`](@ref) or [`StructuredFactorization`](@ref) with
its `precision` replaced, any other unchanged, since it factorizes in the
precision of the matrix it is handed. This is how a preconditioner whose
factors are held in less precision than its iteration is escalated.
"""
withprecision(f::AbstractFactorization, ::Type{<:AbstractFloat}) = f

"""
    solverkwargs(factorization)

The options a factorization hands to the solver it wraps, so a caller which
does not know which factorization it has can forward them unconditionally.
Every factorization carries its own `kwargs` to its own `factorize`; this is
for the batched paths, which reach their solver without one.
"""
solverkwargs(::Union{Nothing,AbstractFactorization}) = NamedTuple()

# The inverse of the pivot growth above which a factorization on reused
# pivots is refused: the largest pivot of the matrix with each row scaled
# to a largest entry of one. The default `pivottol` of `KLUFactorization`'s
# refactorizations, and the bound of the batched LU's static sequence.
const REUSEDPIVOTTOL = 1e-6

"""
    KLUFactorization(; pivottol = 1e-6, kwargs...)

The [`AbstractFactorization`](@ref) using KLU.jl, a sparse LU factorization
suited to circuit matrices: the default of the host's `Newton`. The
host's linearized sweep and its `NewtonKrylov` preconditioner
default to [`StructuredFactorization`](@ref). The fill
reducing ordering is chosen by [`kluordered`](@ref) rather than left at
KLU's default.

A refactorization reuses the pivot sequence of the factorization before
it, which the values of a later matrix can make unstable: a pivot which
has become small inflates the entries its elimination updates, and the
solution loses about as many digits as they grow. `pivottol` bounds that
growth. When the largest pivot of the refactorized matrix, whose rows KLU
scales to a largest entry of one, exceeds `1/pivottol`, the same values
are factorized again with fresh partial pivoting, reusing the symbolic
analysis ([`klurefactor!`](@ref)). Partial pivoting keeps the growth of
a fresh factorization far below the default bound, so a stable
refactorization is not repeated; `pivottol = 0` keeps every
refactorization. `kwargs` are passed to `KLU.klu`.
"""
struct KLUFactorization <: AbstractFactorization
    pivottol::Float64
    kwargs::NamedTuple
end
function KLUFactorization(; pivottol::Real = REUSEDPIVOTTOL, kwargs...)
    0 <= pivottol <= 1 || throw(ArgumentError(
        lazy"`pivottol` = $(pivottol) must be in [0, 1]."))
    return KLUFactorization(Float64(pivottol), NamedTuple(kwargs))
end

"""
    LUFactorization(; kwargs...)

The [`AbstractFactorization`](@ref) using the UMFPACK sparse LU
factorization `LinearAlgebra.lu`, with `kwargs` passed to it.
"""
struct LUFactorization <: AbstractFactorization
    kwargs::NamedTuple
end
LUFactorization(; kwargs...) = LUFactorization(NamedTuple(kwargs))

"""
    QRFactorization(; kwargs...)

The [`AbstractFactorization`](@ref) using the SPQR sparse QR factorization
`LinearAlgebra.qr`, with `kwargs` passed to it. QR does not support
refactorization in place, so each call factorizes from scratch.
"""
struct QRFactorization <: AbstractFactorization
    kwargs::NamedTuple
end
QRFactorization(; kwargs...) = QRFactorization(NamedTuple(kwargs))

# `CUDSSFactorization` lives in solvers/cudss.jl, beside its methods.
#
# None of the option objects below has a type parameter. They are
# configuration, read a few times per solve, and a parameter on the
# factorization or the preconditioner they carry would make every solver
# body that takes them a new specialization per way of configuring them.

# ---------------------------------------------------------------- preconditioners

"""
    AbstractPreconditionerSpec

How the Newton-Krylov solver preconditions its linear solves: one of the
mode coupling family, [`BlockDiagonal`](@ref), [`FullJacobian`](@ref),
[`Clusters`](@ref) and [`CouplingMask`](@ref), each built with a factorization, or
[`Automatic`](@ref), which picks among them by the problem and the memory.
The solver builds the runtime preconditioner from the value.
"""
abstract type AbstractPreconditionerSpec end

"""
    AbstractModeCoupling

The mode coupling family of [`AbstractPreconditionerSpec`](@ref): the
Jacobian with its mode coupling restricted to a selected set and reduced to
the mode diagonal elsewhere, factorized; see
[`ModeCouplingPreconditioner`](@ref). Each member carries the
[`AbstractFactorization`](@ref) it is built with in its `factorization`
field, `nothing` for the backend's sparse factorization (KLU on the host,
cuDSS on a device, which needs CUDSS.jl), except that [`BlockDiagonal`](@ref)
takes single precision [`StructuredFactorization`](@ref) factors on a
device. The structured factorization runs on a device with CUDA.jl alone.
"""
abstract type AbstractModeCoupling <: AbstractPreconditionerSpec end

const MaybeFactorization = Union{Nothing,AbstractFactorization}

"""
    BlockDiagonal(; factorization = nothing)

The mode block diagonal: the Jacobian with its mode coupling dropped, so
that the block of each mode is independent of the others. Cheap, and
sufficient for weak drives. Under a strong pump its linear solves take
more iterations; one which fails to reach its tolerance asks for an
escalation, which grows the coupling set toward the full Jacobian within
the memory budget (see [`escalatepreconditioner!`](@ref)), while one which
converges, however many iterations it took, keeps the block diagonal.
Its factors grow linearly with the mode count where the full Jacobian's
grow with its square, so this is the setting for a one tone problem too
large for the full Jacobian [`Automatic`](@ref) picks. Without a
`factorization` it takes KLU on the host, which factors the block diagonal
matrix as one sparse matrix whose mode blocks are independent, and, on a
device, single precision [`StructuredFactorization`](@ref) factors, whose
pivots are diagonal in their modes; `factorization = CUDSSFactorization()`
takes cuDSS's instead, with CUDSS.jl loaded.
"""
struct BlockDiagonal <: AbstractModeCoupling
    factorization::MaybeFactorization
end
BlockDiagonal(; factorization::MaybeFactorization = nothing) =
    BlockDiagonal(factorization)

"""
    FullJacobian(; factorization = nothing)

Every mode coupling: the full Jacobian. Its factorization's precision sets
how accurately it applies the inverse: in double precision it is a direct
solve, in single precision a preconditioner whose iteration stops nearer
the tolerance. With a [`StructuredFactorization`](@ref) this is a factorization
in node blocks over the circuit graph, which [`Automatic`](@ref) chooses
in single precision when its factors fit in memory.
"""
struct FullJacobian <: AbstractModeCoupling
    factorization::MaybeFactorization
end
FullJacobian(; factorization::MaybeFactorization = nothing) =
    FullJacobian(factorization)

"""
    Clusters(; factorization = nothing)

Clusters of modes measured from the operator: the block Jacobi coupling
strengths are probed and modes merged in decreasing strength until the
bound on the spectral radius of the strengths left between clusters is
below one, a measured heuristic rather than a certificate that what is left
contracts; see [`spectralclusters`](@ref). Probed at the first point and
again whenever the solver reports a slow linear solve while a probe can
add to the clusters: not once every mode is coupled to every other, nor
while the memory budget is below the size at which it refused the
clusters a probe asked for, which the larger clusters of later probes are
taken to need too. That is a bound rather than a proof (their predicted
size can be smaller, see [`stalled!`](@ref)), so a tight budget can keep
the clusters smaller than it would admit. The clusters only grow within a
solve, and a probe takes one Jacobian product
per mode, which count against the Krylov work budget of
[`nlsolvekrylov!`](@ref).
"""
struct Clusters <: AbstractModeCoupling
    factorization::MaybeFactorization
end
Clusters(; factorization::MaybeFactorization = nothing) = Clusters(factorization)

"""
    Automatic()

The preconditioner chosen when it is built, by the backend, the number of
tones and the memory the factors would take. On the host:

- [`FullJacobian`](@ref) with [`StructuredFactorization`](@ref) factors in
  single precision, for one tone whatever the memory, and for two or more
  tones when the factors, sized from the analysis of the assembled blocks,
  fit the pump solve's budget ([`pumpbudget`](@ref)): the free memory
  ([`freememory`](@ref)) less the Krylov basis at the width it is born
  with and a margin for the memory no count holds;
- otherwise [`Clusters`](@ref) with the sparse factorization, KLU, which
  start as the mode block diagonal and grow where the measured coupling
  asks, within the same budget measured at the time.

The iteration, its residual and its products stay in double precision;
only the preconditioner's factors are single. On a device:

- at every tone count: [`FullJacobian`](@ref) with single precision
  [`StructuredFactorization`](@ref) factors, eliminated in the nested
  dissection of the node graph, when they, sized from the analysis of the
  assembled blocks, and the Krylov basis as it is born fit the free
  device memory ([`automaticbudget`](@ref)); otherwise [`Clusters`](@ref)
  with cuDSS ([`CUDSSFactorization`](@ref)). The full Jacobian is an
  attempt: when the device runs out of memory while it is built or first
  factorized, the preconditioner falls back once to [`Clusters`](@ref),
  without a warning, and the solve's record says so (`memoryfallback` in
  its [`IterationInfo`](@ref)). The clusters need CUDSS.jl; without it a
  solve whose structured factors do not fit stops with an `ArgumentError`
  naming the choices left: loading CUDSS.jl, a smaller problem or a
  device with more free memory, or the host.

On either backend the singular pivot blocks of the structured factors are
delayed to the end of their order, in at most two rounds of analysis
([`StructuredFactorization`](@ref)); one which that does not make regular
has single precision factors factorized again in double precision, within
the memory budget, and one of the double precision factors is perturbed
([`refactorize!`](@ref)), after which a linear solve they fail escalates
them to the backend's sparse factorization; a budget which refuses the
double precision factors ends the solve with the reason `:memory`. On a
device without CUDSS.jl there is no sparse factorization to escalate to:
the escalation is refused and recorded (`escalationrequested`), and the
solve goes on with the perturbed factors, converging where the Krylov
iteration makes up the perturbation and otherwise ending not converged,
as stagnated where its linear solves keep stagnating.

On either backend the Krylov basis then grows as the linear solves need
it, each widening within the memory at the time ([`ensurecolumns!`](@ref));
nothing is set aside for a growth which has not happened.

The choice looks at nothing else, neither the mixing order of the tones
nor the circuit's topology, so that it generalizes. On one tone the full
Jacobian's factors give one Krylov iteration per Newton step where the
block diagonal needs many; on the host they are taken without
sizing them first, since they grow with the square of the mode count and
one tone keeps it low, and a problem too large for them wants an explicit
[`BlockDiagonal`](@ref). Single precision factors leave the Newton
iteration at a residual of about `1e-9`, within the default tolerance but
above the `1e-13` double precision factors reach, so the scattering
parameters near the pump limit, where the Jacobian is nearly singular,
can differ from a double precision preconditioner's by up to about
`1e-5`; `FullJacobian(StructuredFactorization(precision = Float64))`, on
either backend, gives them more digits there. See
[`resolveautomatic`](@ref).
"""
struct Automatic <: AbstractModeCoupling end

"""
    CouplingMask(mask; factorization = nothing)

The mode coupling set given in full: `mask` is a square `Bool` matrix over
the retained modes of the solve, in the order of the `modes` of its
[`NonlinearHB`](@ref), and the block of the Jacobian coupling column mode
`m2` into row mode `m1` is kept where `mask[m1, m2]`. Every other member
of the family is a mask of this kind ([`couplingmask`](@ref)); this one
takes it as written, for a structure the others do not express.
"""
struct CouplingMask <: AbstractModeCoupling
    mask::Matrix{Bool}
    factorization::MaybeFactorization
end
function CouplingMask(mask::AbstractMatrix{Bool}; factorization::MaybeFactorization = nothing)
    size(mask, 1) == size(mask, 2) || throw(ArgumentError(
        lazy"a coupling mask must be square, not $(size(mask))."))
    return CouplingMask(Matrix{Bool}(mask), factorization)
end

"""
    setfactorization(s::AbstractModeCoupling, f)

The mode coupling set `s` with its factorization replaced by `f`, whatever
it carried. A preconditioner holds its coupling set so: built from the set
it is asked for with the factorization that set carries or the backend's
default, and rebuilt with each factorization it changes to, so that the
set always carries the factorization of its factors. Defined for the sets
a preconditioner holds; `Clusters` is rewritten into one of them when it
is built, and an [`Automatic`](@ref) is resolved to
one before (`resolveautomatic`).
"""
setfactorization(s::BlockDiagonal, f) = BlockDiagonal(f)
setfactorization(s::FullJacobian, f) = FullJacobian(f)
setfactorization(s::CouplingMask, f) = CouplingMask(s.mask, f)

# ---------------------------------------------------------------- the refresh policy

"""
    Always()

Rebuild the preconditioner before every Newton step: the default.
[`StaleBudget`](@ref) keeps it while its solves stay cheap.
"""
struct Always end

"""
    StaleBudget(; steps = 4, rebuildsolves = 250)

Keep the preconditioner across Newton steps while its solves stay cheap,
counted in Arnoldi steps, where its rebuild is expensive. The solves with
a preconditioner built at an earlier point may take, beyond the Arnoldi
steps of the solve right after its rebuild, `steps` more in all. After a
step the line search damped they are asked for the reduction of the
linear residual that solve reached, where it is below the forcing term:
on a damped path a kept preconditioner then gives a step as accurate as
the rebuilt one gave, so the iteration takes the steps it takes under
[`Always`](@ref) in kind, and an exact preconditioner, whose solve is the
Newton step, is kept there only while its solves still reach the Newton
step within the budget. Where the first solve so held after a rebuild is
cut, the reduction it reached is what the kept preconditioner is known to
reach: a later damped step which would ask a kept solve for more rebuilds
before its solve, as under [`Always`](@ref), rather than pay the cut
again, until a kept solve converges. After a full step the forcing term
is all the inexact Newton iteration asks of a solve. A solve which spends
what is left of that budget without reaching its tolerance is cut there,
and the preconditioner is rebuilt and the step solved again, as a solve which misses its tolerance is under [`Always`](@ref);
one which spends the budget and converges keeps its step, and the next
step rebuilds. A kept preconditioner which does not pay so costs at most
`steps` Arnoldi steps a rebuild.

A preconditioner whose rebuild takes less arithmetic than
`rebuildsolves` solves with it ([`rebuildsolves`](@ref)) is rebuilt at
every step, as under [`Always`](@ref). A kept preconditioner costs Newton
steps as well as Arnoldi steps: its step leaves the iteration on another
path, which on a line whose steps the line search damps runs damped
longer. That costs more than the rebuilds it saves where a rebuild is
cheap next to the rest of a Newton step, as the structured factors of one tone are (some 10 to 80 solves),
and less where it is expensive, as those of two or more tones are (some
800 to 1700); the budget is small next to the price of a rebuild for the
same reason. The rebuilds every policy forces (a direction which is not a
descent direction, a line search without a decrease, an escalation, a
recovery) are taken as under [`Always`](@ref). The decisions are counts,
so two runs of a solve take the same path. The cut needs a linear solver
which takes `maxiterations`, as [`GMRES`](@ref) and [`KrylovJL`](@ref) do.
"""
struct StaleBudget
    steps::Int
    rebuildsolves::Float64
    function StaleBudget(steps::Integer, rebuildsolves::Real)
        steps >= 1 || throw(ArgumentError(
            lazy"`steps` = $(steps) must be at least 1."))
        rebuildsolves >= 0 || throw(ArgumentError(
            lazy"`rebuildsolves` = $(rebuildsolves) must be nonnegative."))
        return new(steps, rebuildsolves)
    end
end
StaleBudget(; steps::Integer = 4, rebuildsolves::Real = 250) =
    StaleBudget(steps, rebuildsolves)

const AbstractRefresh = Union{Always,StaleBudget}

"""
    meritslope!(Jv, jvp, p, F, ϕ0, w)

The slope `real(F' J p)` of the merit function `ϕ = F'F/2` along the step
`p`, where `p = -Δ` for a linear solve `J Δ ≈ F` which left the explicit
residual `w = F - J Δ`.

Then `J p = w - F` and the slope is `real(F'w) - 2ϕ0`: one inner product,
with the Jacobian vector product the solve already paid for. Without a
valid residual (`w === nothing`), the product is taken.
"""
function meritslope!(Jv, jvp, p, F, ϕ0, w)
    if isnothing(w)
        mul!(Jv, jvp, p)
        return oftype(ϕ0, real(dot(F, Jv)))::typeof(ϕ0)
    end
    return oftype(ϕ0, real(dot(F, w)) - 2ϕ0)::typeof(ϕ0)
end

abstract type AbstractHBLinearSolver end

# ---------------------------------------------------------------- the line search

"""
    Backtracking(; interpolate = true, safeguardlow = 0.1,
        safeguardhigh = 0.5, c1 = 1e-4, maxbacktracks = 10, maxfailures = 2,
        model = :residual, rescale = true)

Armijo backtracking along the step, the line search of every method. A
trial which meets the Armijo condition with constant `c1` is accepted;
otherwise the step is shortened and retried, at most `maxbacktracks`
times, and `maxfailures` consecutive steps which return the best
decreasing trial rather than an Armijo step are a stall. By default the
first backtrack follows a cubic model of the residual along the step, and
a search none of whose trials decreases the merit makes one more trial
below them (`rescale`). A
second attempt of a stalled solve with another search is a method of its
own, [`Fallback`](@ref).

`interpolate` chooses how the step is shortened. Interpolating fits a
model along the step for the first proposal (`model`) and a cubic in the
merit through the two latest trials for each one after, and clamps every
proposal to `[safeguardlow, safeguardhigh]` of the trial before it.
Halving makes no fit: the first backtrack is to half the step and each
later one multiplies it by `safeguardhigh`, so only that safeguard acts;
it suits an inexact step, which is perturbed enough that a power of one
half lands acceptably. Either takes the best decreasing trial when its
`maxbacktracks` trials meet no Armijo condition (above). On the solves
measured, halving tends to end a hopeless solve by itself, since its
coarse trials soon fail the Armijo condition, where interpolation more
often finds a step short enough to meet it and leaves the ending to the
stall rule ([`residualstalled`](@ref)); that is an observation, not a
property of either search.

`model` (interpolating only) is what the first backtrack fits.
`:residual`, the default, models the residual itself along the step,
`F(α) ≈ (1 - α) F₀ + α r + α³ w`, with `r` the linear solve's residual
(`J d = r - F₀`; zero for an exact step) and `w = F(1) - r`, the form of
a cubic nonlinearity, as a Kerr-like junction's along a step; the
minimizer of its merit over `(0, 1)` is the first trial.
`:merit` fits a quadratic in the step length to the merit `|F|²/2` from
its value and slope at zero and its value at the full step. Where the
full step raises the residual many times over the merit's quadratic falls
short of the residual's minimizer by orders of magnitude, and the solve
takes many short steps, while the residual model follows it; both are
clamped to the safeguards. The residual model takes four inner products
of the residuals and the solve's residual.

`safeguardlow` bounds how far one interpolated trial may cut. A Newton
step in [`NewtonKrylov`](@ref) refreshes the preconditioner and a
backtrack does not, so too deep a cut buys fewer trials at the price of
more steps.

`rescale` changes the scale of a search whose trials all fail to
decrease the merit: the whole range it reached lies past the decrease a
descent direction has near zero, and a retry along the same direction
with the same safeguards searches the same range. Its one recovery is a
trial below the shortest, at the minimizer of the quadratic residual
model fitted there ([`rescaletrial`](@ref)) with the linear solve's
residual, as the residual model takes it, not held to the safeguards but
strictly between zero and the shortest trial, which the budget does not
count; a search which finds any decrease is unchanged.
A measured decrease found there is taken as a step which counts toward
`maxfailures`, whether or not it meets the Armijo condition: a rescue
is one recovery, and two steps in a row which need one are a stall. A
trial which would leave the iterate unchanged at its precision is not
made. It is on by default, in every method's search but those of
[`Staged`](@ref)'s interior stages, where a search with no decrease ends
the stage and the walk retries with a smaller drive increment;
`rescale = false` ends such a search with no step.
"""
struct Backtracking
    interpolate::Bool
    safeguardlow::Float64
    safeguardhigh::Float64
    c1::Float64
    maxbacktracks::Int
    maxfailures::Int
    model::Symbol
    rescale::Bool
    # the bounds the Armijo test and the safeguarded fits need, refused
    # here rather than inside a solve, and so for every value the line
    # search is handed, which does not check them again; for the exact
    # Newton step dϕ0 = -2ϕ0, so a c1 of one half or more could never
    # accept the full step
    function Backtracking(interpolate::Bool, safeguardlow::Real,
        safeguardhigh::Real, c1::Real, maxbacktracks::Integer,
        maxfailures::Integer, model::Symbol = :residual,
        rescale::Bool = true)
        0 < safeguardlow < 1//2 || throw(ArgumentError(
            lazy"`safeguardlow` = $(safeguardlow) must be in (0, 1/2)."))
        safeguardlow < safeguardhigh < 1 || throw(ArgumentError(
            lazy"`safeguardhigh` = $(safeguardhigh) must satisfy `safeguardlow` < `safeguardhigh` < 1."))
        0 < c1 < 1//2 || throw(ArgumentError(
            lazy"`c1` = $(c1) must be in (0, 1/2) for the Newton merit function."))
        maxbacktracks >= 0 || throw(ArgumentError(
            lazy"`maxbacktracks` = $(maxbacktracks) must be nonnegative."))
        maxfailures >= 1 || throw(ArgumentError(
            lazy"`maxfailures` = $(maxfailures) must be at least 1."))
        model in (:merit, :residual) || throw(ArgumentError(
            lazy"`model` = :$(model) must be :merit or :residual."))
        return new(interpolate, safeguardlow, safeguardhigh, c1,
            maxbacktracks, maxfailures, model, rescale)
    end
end
Backtracking(; interpolate::Bool = true, safeguardlow::Real = 0.1,
    safeguardhigh::Real = 0.5, c1::Real = 1e-4, maxbacktracks::Integer = 10,
    maxfailures::Integer = 2, model::Symbol = :residual,
    rescale::Bool = true) =
    Backtracking(interpolate, safeguardlow, safeguardhigh, c1,
        maxbacktracks, maxfailures, model, rescale)

# ---------------------------------------------------------------- the methods

"""
    AbstractHBNonlinearSolver

A method of solving the operating point, the `method` of
[`hbnlsolve`](@ref) and [`hbsolve`](@ref): [`NewtonKrylov`](@ref),
[`Newton`](@ref), [`Staged`](@ref), [`Continuation`](@ref),
[`ExternalSolver`](@ref), or a [`Fallback`](@ref) of two of them.
"""
abstract type AbstractHBNonlinearSolver end

"""
    NewtonKrylov(; preconditioner = Automatic(), linearsolver = GMRES(),
        refresh = Always(), escalate = true, linesearch = Backtracking(),
        precision = Float64)

Jacobian-free Newton-Krylov with the mode coupling preconditioner, the
method of both attempts of the default [`Fallback`](@ref).
`preconditioner` is an [`AbstractPreconditionerSpec`](@ref); the default
[`Automatic`](@ref) picks the full Jacobian for one tone and, for
more, the set whose factors fit in memory, on the host in single
precision [`StructuredFactorization`](@ref) factors. `linearsolver` is a
[`GMRES`](@ref) or a [`KrylovJL`](@ref) solver, `refresh`
[`Always`](@ref) (the default) or [`StaleBudget`](@ref) (which keeps the
preconditioner while the Arnoldi steps its solves take beyond a fresh
one's stay within the price of a rebuild). `escalate` allows a preconditioner
which fails to reach its tolerance to be grown, within the memory the
grown factors are predicted to take: the full set with its factors in less
precision than the iteration, as the default single precision factors
are, to the iteration's precision; the full set whose structured factors
perturb their pivots, the last recovery from a singular pivot, to the
backend's sparse factorization of it, KLU or cuDSS with its matching
([`FALLBACKMATCHING`](@ref)), which pivots across the nodes; any other set to the full Jacobian (see
[`escalatepreconditioner!`](@ref)). A refused escalation is recorded and
the solve carries on, and ends as stagnated if its linear solves keep
stagnating and the steps they leave cannot reach the tolerance within the
budget.

A step which meets the tolerance converges only when the Newton correction
at the point it reached, the step the iteration solves for next with the
exact product there, is at most a quarter of the step
([`tracecontracted!`](@ref)): a residual below the tolerance near a singular
Jacobian, where Newton contracts by half a step or less, is not a root, and
the iteration goes on. The correction certifies whatever the preconditioner,
where its linear solve reached an eighth of the residual; a preconditioner
whose solves never do leaves the iteration to run to the rounding of its
residual. A relative tolerance in force, or a residual at its rounding
floor, decides on the residual alone, the latter with the reason `:floor`,
as a solve iterated in single precision ends at the default tolerances: its
root is one to the rounding of that arithmetic. A start which meets the
tolerance is not accepted as it is.

The solve ends promptly when it cannot succeed and says why, in the
`reason` of its [`IterationInfo`](@ref): `:iterations` when the Newton
steps are spent; `:work` when the Arnoldi steps, with the Jacobian
products a cluster probe takes, exceed `iterations` restart lengths, so
that a preconditioner which runs every linear solve to its limit cannot
turn the step budget into hours; `:linesearch` when no
sufficient decrease can be found (a step with no decrease at all is
retried once from a rebuilt preconditioner when the rebuild can change it,
see [`nlsolvekrylov!`](@ref), and ends the solve otherwise or if it fails
again, as does a direction which is still not a descent direction after
the exact rescue, or two consecutive steps short of the Armijo
condition); `:progress` when the residual history stopped coming down or
comes down too slowly to reach the tolerance within the remaining budget
or, nearer the tolerance than the start, within as many steps again as
the solve has taken, its rate is not improving and it is not
accelerating ([`residualstalled`](@ref)), or when points below the
tolerance were refused as roots for as many steps as a root takes
([`tracecontracted!`](@ref)), after one recovery which rebuilds the
preconditioner and takes exact Newton steps from then on; `:stagnation`
when steps in a row come from linear solves which stagnated against a
preconditioner that cannot change (exact already, its escalation refused
by the memory budget or turned off) and take little off the residual,
and, after the one recovery a rebuild at the second step's point is,
their rate cannot reach the tolerance within the remaining Newton steps
and work;
`:nonfinite` when the residual norm at the initial point is not finite. A
stall outside the Newton basin is the continuation problem
[`Staged`](@ref) exists for.
`linesearch` is the [`Backtracking`](@ref) which chooses the length of
every step, by default from a cubic model of the residual along the step,
with one trial below a range of trials none of which decreased the merit;
halving (`Backtracking(interpolate = false)`) suits an inexact preconditioner
such as [`BlockDiagonal`](@ref). `precision` is the floating point type of
the iteration, `Float32` or `Float64`: the system on the backend, the
Krylov vectors, and the matrix the preconditioner assembles and
factorizes, except that KLU and UMFPACK factorize in double precision
whatever they are handed, and a
[`CUDSSFactorization`](@ref) or [`StructuredFactorization`](@ref) with a
`precision` of its own holds its factors in that
([`factorizationprecision`](@ref)). An equation is met at the rounding of
its own terms in that precision, as `rtol` describes, which in single
precision can lie above its tolerance. Near the largest drive a circuit
has a solution at, that rounding can exceed what separates a solution from
none: a solve in single precision may report convergence slightly past the
limit, and one in double precision decides it. A solve which does not
converge returns the last iterate its line search accepted, the start when
there was none (see [`hbnlsolve`](@ref)).

The forcing sequence (Eisenstat-Walker choice 2 clamped to
`[forcingminimum(precision), 0.9]`, whose lower end is `1e-10` in double
precision and a thousand rounding units in single (see
[`forcingminimum`](@ref)), starting at 0.3), the thresholds of a
stagnated and of a slow linear solve and the floor of the linear solves
are keywords of [`nlsolvekrylov!`](@ref), with these defaults, rather than
options of the method.
"""
struct NewtonKrylov{T<:AbstractFloat} <: AbstractHBNonlinearSolver
    # the precision is the one parameter kept: it sets the element types of
    # the system's arrays, so a solve at each precision is a different
    # specialization whatever the option carries
    preconditioner::AbstractPreconditionerSpec
    linearsolver::AbstractHBLinearSolver
    refresh::AbstractRefresh
    escalate::Bool
    linesearch::Backtracking
    precision::Type{T}
end
function NewtonKrylov(; preconditioner::AbstractPreconditionerSpec = Automatic(),
    linearsolver = GMRES(), refresh::AbstractRefresh = Always(),
    escalate::Bool = true, linesearch::Backtracking = Backtracking(),
    precision::Type{<:AbstractFloat} = Float64)
    linearsolver isa AbstractHBLinearSolver || throw(ArgumentError(
        lazy"`linearsolver` = $(linearsolver) must be a `GMRES()` or a `KrylovJL` solver."))
    # the transforms of the residual, FFTW's on the host and cuFFT's on a
    # device, take single and double precision only
    precision in (Float32, Float64) || throw(ArgumentError(
        lazy"`precision` = $(precision) must be `Float32` or `Float64`, the precisions of the residual's Fourier transforms."))
    return NewtonKrylov(preconditioner, linearsolver, refresh, escalate,
        linesearch, precision)
end

"""
    Newton(; factorization = nothing, linesearch = Backtracking())

Newton's method on the equivalent real system with the exact assembled
real Jacobian, factorized by `factorization` (when `nothing`, KLU on the
host and cuDSS on a device), the length of every step chosen by `linesearch`, a
[`Backtracking`](@ref), by default from a cubic model of the residual
along the step, with one trial below a range of trials none of which
decreased the merit. Given alone with that search, whatever its
factorization, as `method` of [`hbsolve`](@ref), [`hbcache`](@ref) or
any method of [`hbnlsolve`](@ref), it runs as the default method
does, with the merit's search as its second attempt from the start point
when the first stalls after a damped step,
`Fallback(Newton(), Newton(linesearch = Backtracking(model = :merit)))`
(see [`Fallback`](@ref)). The search is compared by value, so
`Newton(linesearch = Backtracking())` is given the second attempt too.
With any other search, or as an attempt of a `Fallback` or the inner
method of a [`Staged`](@ref), it runs once.
`iterations` bounds its Newton steps, every attempt's together; a solve
which does not converge returns the last iterate its line search
accepted, the start when there was none (see [`hbnlsolve`](@ref)).
The optional CPU backend `StructuredFactorization()` preserves harmonic
mode structure in the exact real Jacobian, including explicit scalar DC
unknowns. Its layout is supplied by the nonlinear setup.
"""
struct Newton <: AbstractHBNonlinearSolver
    factorization::MaybeFactorization
    linesearch::Backtracking
end
function Newton(; factorization::MaybeFactorization = nothing,
    linesearch::Backtracking = Backtracking())
    checkdirectfactorization(factorization, "Newton")
    return Newton(factorization, linesearch)
end

# a direct solve factorizes the assembled sparse Jacobian in the precision
# of its iteration: a factorization precision is a preconditioner's
# (through `NewtonKrylov`, see `factorizationprecision`)
function checkdirectfactorization(f, method)
    f isa AbstractFactorization && !isnothing(factorizationprecision(f)) &&
        throw(ArgumentError(
            lazy"$(method) factorizes the assembled sparse Jacobian in the precision of its iteration; a factorization `precision` is a setting of a NewtonKrylov preconditioner."))
    return f
end

"""
    Fallback(primary, fallback)

Solve with `primary` and, once, with `fallback` from the start point when
the primary's Newton iteration stalls after a damped step: the default
`method`,
`Fallback(NewtonKrylov(), NewtonKrylov(linesearch = Backtracking(model = :merit)))`,
the iteration of the cubic residual model with the merit's fit as its
second attempt, whose shorter first trials take a different path, which
reaches the root on some of the solves the primary's longer trials lose.
Both searches take the default `rescale` of [`Backtracking`](@ref): one
more trial, below the range, when none of a search's trials decreased the
merit.
Both are methods, [`AbstractHBNonlinearSolver`](@ref)s; the primary is a
plain method, and the fallback may be a `Fallback` itself, a chain of
attempts, `Fallback(a, Fallback(b, c))`, each after the one before it
stalled. A [`Staged`](@ref) fallback starts cold, from no drive, and a
`Staged` primary refuses an `x0`, as `Staged` alone does.

The fallback runs when the primary ends for `:linesearch` or `:progress`
(see [`IterationInfo`](@ref)) after at least one damped step, a line
search step below one or one which backtracked, within the Newton steps
the primary left; a stall with full steps only would be retraced. Any
other ending (a spent budget, stagnated linear solves, a primary which is
[`Staged`](@ref) or an [`ExternalSolver`](@ref)) is the outcome. The
record holds every attempt, the primary's first, and a solve which fails
under all of them warns with the primary's message, which says why it
stalled, and returns the state of the last attempt (see
[`hbnlsolve`](@ref)).
Through [`hbcache`](@ref) a fallback solves with what the cache reuses
when it can (the precision of the primary, and its GMRES restart length
or its direct factorization type), and otherwise with a system of its own,
built for the point, the cache's left the primary's.
A `Fallback` with a [`Staged`](@ref) method is not available through
[`hbcache`](@ref), as `Staged` is not.
"""
struct Fallback{P<:AbstractHBNonlinearSolver,Q<:AbstractHBNonlinearSolver} <:
        AbstractHBNonlinearSolver
    primary::P
    fallback::Q
    function Fallback(primary::P, fallback::Q) where
            {P<:AbstractHBNonlinearSolver,Q<:AbstractHBNonlinearSolver}
        primary isa Fallback && throw(ArgumentError(
            "the primary of a `Fallback` is a plain method; chain further attempts in its fallback, `Fallback(a, Fallback(b, c))`."))
        return new{P,Q}(primary, fallback)
    end
end

# whether a method is or holds a `Staged` one, which builds its own systems
hasstaged(m::AbstractHBNonlinearSolver) = m isa Staged
hasstaged(m::Fallback) = hasstaged(m.primary) || hasstaged(m.fallback)

"""
    Staged(; grids = nothing, s0 = 0.5, smin = 0.02, interiorrtol = 1e-7,
        interioriterations = 60, interiorbacktracks = 4,
        inner = NewtonKrylov(), maxattempts = 60)

Source continuation on an adaptively grown harmonic grid, with `inner`
solving every stage; [`stagedhbnlsolve`](@ref) describes the fields.
`grids` is the ladder of retained harmonic caps, `nothing` for the default
ladder of the problem's `Nharmonics`, whose grids retain the harmonics the
sources are applied at.

Use it for a large multi-tone pump solve from a cold start, which it
reaches by solving most of the drive on coarse grids; a small problem
usually gains little from it. Its limits: it warm starts each
stage from the last and refuses `x0`; it holds the solves at full drive
on the finest grid to `rtol` and `atol` and the interior ones to
`interiorrtol` in place of `rtol`; and it is not available through [`hbcache`](@ref),
whose points warm start on their full grid. The `iterations` of
[`hbnlsolve`](@ref) bound the Newton iterations of the whole walk, every
solve of it together: each solve but the final one, the attempts at full
drive from below included, takes at most `interioriterations` of those
left, its line searches `interiorbacktracks` backtracks at most and no
`rescale` trial (see [`Backtracking`](@ref)), the
final solve, from a point converged at full drive on the finest grid,
takes the rest, and `maxattempts` bounds the number of solves.
"""
struct Staged <: AbstractHBNonlinearSolver
    grids::Union{Nothing,AbstractVector}
    s0::Float64
    smin::Float64
    interiorrtol::Float64
    interioriterations::Int
    interiorbacktracks::Int
    inner::AbstractHBNonlinearSolver
    maxattempts::Int
end
function Staged(; grids = nothing, s0::Real = 0.5, smin::Real = 0.02,
    interiorrtol::Real = 1e-7, interioriterations::Integer = 60,
    interiorbacktracks::Integer = 4,
    inner::AbstractHBNonlinearSolver = NewtonKrylov(),
    maxattempts::Integer = 60)
    inner isa Staged && throw(ArgumentError("`inner` must be a non-staged method."))
    # the continuation's own recovery is its step control; a `Fallback`
    # composes around a `Staged` solve instead
    inner isa Fallback && throw(ArgumentError(
        "`inner` must be a plain method; compose a `Fallback` around the `Staged` method instead."))
    0 < s0 <= 1 || throw(ArgumentError(lazy"`s0` = $(s0) must be in (0, 1]."))
    0 < smin <= s0 || throw(ArgumentError(
        lazy"`smin` = $(smin) must be in (0, `s0` = $(s0)]."))
    interiorrtol > 0 || throw(ArgumentError(
        lazy"`interiorrtol` = $(interiorrtol) must be positive."))
    interioriterations >= 1 || throw(ArgumentError(
        lazy"`interioriterations` = $(interioriterations) must be at least 1."))
    interiorbacktracks >= 0 || throw(ArgumentError(
        lazy"`interiorbacktracks` = $(interiorbacktracks) must be nonnegative."))
    isnothing(grids) || all(g -> all(>=(1), g), grids) || throw(ArgumentError(
        lazy"every grid of `grids` = $(grids) retains at least one harmonic of each tone."))
    maxattempts >= 1 || throw(ArgumentError(
        lazy"`maxattempts` = $(maxattempts) must be at least 1."))
    return Staged(grids, Float64(s0), Float64(smin), Float64(interiorrtol),
        Int(interioriterations), Int(interiorbacktracks), inner,
        Int(maxattempts))
end

"""
    solverprecision(m::AbstractHBNonlinearSolver)

The floating point type the method iterates in: `Float64` for every method
but [`NewtonKrylov`](@ref), whose `precision` it is. A [`Staged`](@ref)
method solves its stages with its inner method, which is the one asked.
"""
solverprecision(m::NewtonKrylov) = m.precision
solverprecision(::AbstractHBNonlinearSolver) = Float64

"""
    withescalation(m::AbstractHBNonlinearSolver, flag::Bool)

The method with its `escalate` set to `flag`, for the interior stages of
[`Staged`](@ref); methods without escalation are returned unchanged.
"""
withescalation(m::NewtonKrylov, flag::Bool) = NewtonKrylov(m.preconditioner,
    m.linearsolver, m.refresh, flag, m.linesearch, m.precision)
withescalation(m::AbstractHBNonlinearSolver, ::Bool) = m

"""
    withbacktracks(m::AbstractHBNonlinearSolver, n::Integer)

The method with the line search of its steps held to `n` backtracks at
most and without the `rescale` trial, its other settings kept, for the
interior stages of [`Staged`](@ref): a probe whose trials find no
decrease ends its stage, and the walk retries with a smaller drive
increment. A method without a line search is returned unchanged.
"""
withbacktracks(m::NewtonKrylov, n::Integer) = NewtonKrylov(m.preconditioner,
    m.linearsolver, m.refresh, m.escalate, withbacktracks(m.linesearch, n),
    m.precision)
withbacktracks(m::Newton, n::Integer) =
    Newton(m.factorization, withbacktracks(m.linesearch, n))
withbacktracks(m::AbstractHBNonlinearSolver, ::Integer) = m
withbacktracks(ls::Backtracking, n::Integer) =
    Backtracking(ls.interpolate, ls.safeguardlow, ls.safeguardhigh, ls.c1,
        min(ls.maxbacktracks, Int(n)), ls.maxfailures, ls.model, false)

"""
    ExternalSolver(f)

Solve the operating point with a caller supplied root finder.

`f(prob, u0)` receives an [`HBNonlinearProblem`](@ref) and the initial
value in the real representation, and returns `(u, converged)`. Everything
it needs is on `prob`: [`hbresidual!`](@ref), [`hbjvp!`](@ref),
[`JacobianOperator`](@ref), [`preconditioner`](@ref), and the tolerance
of the solve, `prob.atol`. A `u` returned as converged is held to the
verdict of the package's own methods: one exact step of the default
[`NewtonKrylov`](@ref) from it, in the problem's precision whatever
element type `f` returned, whose point is a root where every equation
is within its tolerance and the Newton correction there is at most a
quarter of that step, or the residual is at the rounding of its
evaluation ([`tracecontracted!`](@ref)); the solve returns that point,
with its residual at full drive, and has not converged otherwise,
whatever `converged` says. A `u` returned as not converged is returned
as it is. A solve with `iterations = 0` does not call `f`, and has not
converged: a start is no root by its residual. Any other `iterations`
is not handed to `f`, whose own work is the caller's to bound.

This is the plug point for a solver the package does not know about. A
NonlinearSolve.jl algorithm, a hand written continuation stepper or a
homotopy all go here without an extension.

The assembled real Jacobian is available on the problem unless
`assemblejacobian = false` was passed, which is what a matrix-free solver
wants: on a multi-tone problem that plan is the largest object in the
solve. The problem lives on the host, so a solve with an external solver
runs on the default `backend = CPU()`.

```julia
ExternalSolver() do prob, u0
    u = copy(u0); F = similar(u)
    hbresidual!(F, prob, u)
    # built once, and refactorized at each new point on its structure
    P = preconditioner(prob, u)
    for k in 1:40
        norm(F) <= prob.atol && return (u, true)
        J = JacobianOperator(prob, u)
        d, st = Krylov.gmres(J, -F; N = P, rtol = 1e-10, atol = 0.0)
        st.solved || return (u, false)
        u .+= d; hbresidual!(F, prob, u)
        JosephsonCircuits.updatepreconditioner!(P, u)
    end
    return (u, norm(F) <= prob.atol)
end
```

!!! warning "Absolute tolerances stall Newton"
    Note `atol = 0.0`. Krylov.jl defaults to `atol = sqrt(eps())`, about
    1.5e-8, and stops as soon as the linear residual falls below it. Once
    the Newton residual is smaller than that -- which is the whole point of
    the last few Newton steps -- every linear solve returns immediately
    having done zero iterations, reports success, and hands back a zero
    step. Newton then stagnates while nothing reports a failure. Any
    external Krylov solver used inside a Newton loop wants its absolute
    tolerance set to zero and its stopping left to the relative one.
"""
struct ExternalSolver <: AbstractHBNonlinearSolver
    # untyped: it is called once a solve, which is compiled once for every
    # solver handed in
    f::Any
end

# === the canonical forms of the solver inputs ===
#
# The entry points accept their inputs in every way a user may write them
# (a frequency as an integer, a source as a named tuple of whatever number
# types, the definitions as a dictionary of any key and value types) and
# convert them once here, so that the solves below are compiled for one form
# of each rather than once per way of writing them: a solver body compiled
# for `Tuple{Int64}` and again for `Tuple{Float64}` computes the same
# numbers at twice the compile time.

"""
    SourceTuple{N}

The canonical form of a source: a named tuple `(mode, port, current)` with
the mode as `N` integers, one harmonic index per tone, the port as an
integer and the current as a complex number. See [`sourcetable`](@ref).
"""
const SourceTuple{N} = @NamedTuple{mode::NTuple{N,Int}, port::Int, current::ComplexF64}

"""
    tonefrequencies(w, definitions = nothing)

The tone frequencies `w` as a tuple of `Float64`, in radians per second.
Each is a real number, or a name, as a component value may be, resolved
at `definitions` to a real number; the solve checks that they are finite.
"""
tonefrequencies(w::Tuple, definitions = nothing) =
    map(x -> tonefrequency(x, w, definitions), w)

# One tone frequency of `w` as a `Float64`: as it is given, or resolved at
# the definitions when it is a name.
function tonefrequency(x, w, definitions)
    notreal = lazy"the tone frequencies $(w) must be real numbers, in radians per second."
    x isa Number && !checkissymbolic(x) &&
        return x isa Real ? Float64(x) : throw(ArgumentError(notreal))
    isnothing(definitions) && throw(ArgumentError(lazy"the tone frequency $(x) of $(w) is not a number; a frequency written as a name is resolved at the definitions of the circuit's values, which this solve does not have."))
    v = valuetonumber(x, definitions)
    # a definition may be complex, with no imaginary part
    (v isa Number && !checkissymbolic(v) && isreal(v)) ||
        throw(ArgumentError(notreal))
    return Float64(real(v))
end

"""
    sweepfrequencies(ws)

The signal frequencies `ws` as a `Vector{Float64}`: a real number, or any
iterable of real numbers (a vector, a range), in radians per second.
"""
function sweepfrequencies(ws)
    ws isa Real && return Float64[ws]
    ws isa Number && throw(ArgumentError(lazy"the signal frequency $(ws) must be a real number, in radians per second."))
    out = Float64[]
    for w in ws
        w isa Real || throw(ArgumentError(lazy"the signal frequency $(w) must be a real number, in radians per second."))
        push!(out, w)
    end
    return out
end

"""
    sourcetable(sources, w, definitions = nothing)

The sources as a `Vector{SourceTuple{N}}` for the `N` tones of `w`.
`sources` is any iterable of named tuples with the fields `mode`, `port`
and `current`. A current is a number, or a name, as a component value
may be, resolved at `definitions`.
A source whose mode does not have one integer per tone, whose port is
not an integer or whose current is not a number at the definitions is an
`ArgumentError`.
"""
function sourcetable(sources, ::NTuple{N,Number}, definitions = nothing) where {N}
    table = SourceTuple{N}[]
    for s in sources
        (s isa NamedTuple && hasfield(typeof(s), :mode) &&
            hasfield(typeof(s), :port) && hasfield(typeof(s), :current)) ||
            throw(ArgumentError(lazy"the source $(s) must be a named tuple with the fields mode, port and current, such as (mode = (1,), port = 1, current = 1e-6)."))
        (s.mode isa Tuple && length(s.mode) == N &&
            all(x -> x isa Integer, s.mode)) ||
            throw(ArgumentError(lazy"the source $(s) has the mode $(s.mode); a mode is a tuple of $(N) integers, one harmonic index per tone."))
        s.port isa Integer || throw(ArgumentError(lazy"the source $(s) has the port $(s.port), which must be an integer."))
        push!(table, (mode = NTuple{N,Int}(s.mode), port = Int(s.port),
            current = ComplexF64(sourcecurrent(s, definitions))))
    end
    return table
end

# The current of the source `s` as a number: as it is given, or resolved
# at the definitions when it is a name.
function sourcecurrent(s, definitions)
    c = s.current
    c isa Number && !checkissymbolic(c) && return c
    isnothing(definitions) && throw(ArgumentError(lazy"the source $(s) has the current $(c), which is not a number; a current written as a name is resolved at the definitions of the circuit's values, which this solve does not have."))
    v = valuetonumber(c, definitions)
    v isa Number && !checkissymbolic(v) || throw(ArgumentError(lazy"the source $(s) has the current $(c), which is not a number at these definitions."))
    return v
end

"""
    parametricsources(sources)

Whether a current of `sources` is a name, or a symbolic value, rather
than a number, so that it moves with the definitions.
"""
parametricsources(sources) =
    any(s -> !(s.current isa Number) || checkissymbolic(s.current), sources)

"""
    parametrictones(w)

Whether a tone frequency of `w` is a name, or a symbolic value, rather
than a number, so that it moves with the definitions.
"""
parametrictones(w) = any(x -> !(x isa Number) || checkissymbolic(x), w)

"""
    initialguess(x0)

The initial guess `x0` of a nonlinear solve as a `Vector{ComplexF64}`,
empty when there is none (`nothing`); a node flux matrix of a previous
solve, keyed or plain, is flattened in the solver's own layout.
"""
initialguess(::Nothing) = ComplexF64[]
# a keyed node flux matrix of a previous solve is accepted as it is, in
# the layout the solver keeps it (modes fastest)
initialguess(x0::AbstractArray) =
    Vector{ComplexF64}(vec(AxisKeys.keyless_unname(x0)))

"""
    sensitivitypairtable(pairs)
    sensitivityblockpairtable(pairs)

The `(name, parameter, direction)` sensitivity pairs of a component or of a
scattering block as vectors of one tuple type, the direction of a
component pair as a complex number.
"""
sensitivitypairtable(pairs) =
    Tuple{String,Int,ComplexF64}[(String(t[1]), Int(t[2]), ComplexF64(t[3]))
        for t in pairs]
sensitivityblockpairtable(pairs) =
    Tuple{String,Int,Any}[(String(t[1]), Int(t[2]), t[3]) for t in pairs]
