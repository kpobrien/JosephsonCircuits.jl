
"""
    cscvaluepermutation(A::SparseMatrixCSC)

The permutation `p` for which `nonzeros(A)[p]` is the stored-value order of the
*compressed sparse row* form of `A`.

A device sparse matrix is CSR, and building one from a host `SparseMatrixCSC`
converts the layout, which permutes the stored values. A numeric
refactorization which reuses the symbolic analysis must therefore push new
values through the same permutation rather than copying `nonzeros` straight
into the device array: the pattern is unchanged, but the order is not.

The permutation depends only on the sparsity pattern, so it is computed once
alongside the analysis and reused for every subsequent refactorization.
"""
function cscvaluepermutation(A::SparseMatrixCSC)
    # a matrix with the same pattern whose values are the positions of
    # `nonzeros(A)`; transposing it to CSC of transpose(A), which is CSR of A,
    # carries each position to its CSR slot
    positions = SparseMatrixCSC(size(A, 1), size(A, 2),
        copy(SparseArrays.getcolptr(A)), copy(rowvals(A)),
        collect(1:nnz(A)))
    return nonzeros(sparse(transpose(positions)))
end

"""
    CUDSSFactorization(; precision = nothing, kwargs...)

An [`AbstractFactorization`](@ref) backed by NVIDIA's cuDSS direct sparse
solver, for use on a GPU.

`precision` is the floating point type the factors are held and the
triangular solves run in, `nothing` for the iteration's own. It is a
setting of a [`NewtonKrylov`](@ref) preconditioner: the factors of a
preconditioner need only make the Krylov solve converge, so `Float32`
halves their memory and the traffic of their solves, the preconditioner
assembling its matrix in that precision and converting the residual and
the correction around each solve. How much faster that makes them depends
on the device and the matrix: a sparse factorization and its solves are
often bound by memory traffic and latency rather than by the arithmetic
rate. Such a preconditioner is not exact, and a Krylov solve it fails is
escalated to the same factors in the iteration's precision
([`escalatepreconditioner!`](@ref)). A direct solve factorizes in the
precision of its iteration and refuses a factorization asking for
another, and a linearized sweep ([`hblinsolve`](@ref)) factorizes in
double precision and refuses one asking for another before it builds
anything. cuDSS and [`StructuredFactorization`](@ref) honour a precision; KLU
and UMFPACK factorize in double whatever they are handed.

Requires `CUDSS.jl` and `CUDA.jl` to be loaded; without them the returned
factorization raises an informative error when used, so the constructor itself
is always available and a script can select it unconditionally
([`cudssloaded`](@ref)). On a device it is the sparse factorization of
[`Clusters`](@ref) and [`FullJacobian`](@ref) given without one, of the
clusters the default pump preconditioner falls back to where its
structured factors do not fit, of the direct method, and of a transient
condition whose static pivots fail on the default batched LU; a
linearized sweep and a transient take it only when it is given
(`factorization = CUDSSFactorization()`). The
default pump preconditioner, [`BlockDiagonal`](@ref) and the sweep's
default, [`StructuredFactorization`](@ref) factors, need `CUDA.jl` alone,
and `BlockDiagonal(factorization = CUDSSFactorization())` takes cuDSS's. A
device preconditioner or sweep which would factorize with cuDSS without it
is refused before it is built, with the choices left. Nothing else in
the solver changes: `AbstractFactorization` already separates `factorize` (the
symbolic analysis and the first numeric factorization) from `refactorize!` (a
numeric refactorization reusing the analysis), which is exactly the split cuDSS
wants.

That split is what makes this worth doing. The symbolic analysis depends only
on the circuit topology and the retained mode coupling, neither of which
changes across Newton steps, while the values change at every step; the
analysis, often a large part of the cost of a factorization, is paid once.

cuDSS is handed the whole matrix, block diagonal or not: it discovers the
independent blocks of a mode block diagonal itself and works on them
together, which is usually faster than handing it the blocks as a
uniform batch.

The other keywords are cuDSS configuration settings, applied after the
package's own, `matching_alg = "default"`, `pivot_epsilon =
1e-8` and `ir_n_steps = 2`, and the package's `refinesteps`; the factors
a device preconditioner falls back to from a singular node block, in
double precision, set `matching_alg = "algo5"` ([`FALLBACKMATCHING`](@ref)). A pivot below
`pivot_epsilon` is replaced by a perturbed one, and `ir_n_steps` steps of
iterative refinement follow each solve on a factorization which replaced
a pivot. The solves on any other factorization take `refinesteps`: none
for a direct solve, a preconditioner and the transient's batches, which
their Newton residual judges, and one ([`DEVICEREFINESTEPS`](@ref)) for a
linearized sweep on a device, whose solutions cuDSS's pivoting within its
supernodes can otherwise leave orders of magnitude short of the host's on
long lines; the sweep measures the backward error of every solve
([`backwarderrors!`](@ref)) and factorizes a system whose error exceeds
its acceptance, ten epsilons, again on its own with matching
([`resolvematched!`](@ref)). Whether a factorization
replaced a pivot is read from cuDSS after it, which waits for it to finish. A factorization
which replaces pivots, with `ir_n_steps = 0` and `refinesteps = 0`, can
give inaccurate solutions without an error: a correct sweep of a circuit
with a transmission line or an ideal short replaces one pivot a system at
the default. A phase
cuDSS cannot complete raises its status as an error: CUDA.jl's
`OutOfGPUMemoryError` when cuDSS cannot allocate its memory, after CUDA.jl
has given back what its pool holds and retried, and a `CUDSSError` naming
the status otherwise, such as a failed execution at low free device
memory, where the remedies are more free device memory, fewer frequencies
a sweep (a smaller batch) or the host sweep. A failure cuDSS reports on
the device, apart from the status, as device-side error information, is
raised as an error too: it is read after a solve whose solution is copied
to the host, which has waited for it, before each refactorization, and,
for the solves on device arrays, which return without waiting, at the end
of the operation that takes their results: a nonlinear solve, a sweep's
batch. A transient run, its tangent and its adjoint read it at their end
alone, for every factorization and solve of the run, so the error names
the run rather than its step. A singular or non-finite matrix is not
reported there: cuDSS replaces its small pivots.
"""
struct CUDSSFactorization <: AbstractFactorization
    precision::Union{Nothing,Type{<:AbstractFloat}}
    kwargs::NamedTuple
end
CUDSSFactorization(; precision::Union{Nothing,Type{<:AbstractFloat}} = nothing,
    kwargs...) = CUDSSFactorization(precision, NamedTuple(kwargs))
factorizationprecision(f::CUDSSFactorization) = f.precision
withprecision(f::CUDSSFactorization, ::Type{T}) where {T<:AbstractFloat} =
    CUDSSFactorization(T, f.kwargs)
# a factorization asking for a precision is handed a matrix built in it,
# which only a preconditioner does; any other matrix is refused rather
# than factorized in its own precision as if nothing had been asked
function factorize(f::CUDSSFactorization, A)
    isnothing(f.precision) || real(eltype(A)) === f.precision ||
        throw(ArgumentError(
            lazy"a CUDSSFactorization with `precision` = $(f.precision) was handed a matrix of $(eltype(A)); the precision is a setting of a NewtonKrylov preconditioner, and a direct solve factorizes in the precision of its iteration."))
    return _cudss_factorize(A; f.kwargs...)
end
refactorize!(f::CUDSSFactorization, F, A) = _cudss_factorize!(F, A; f.kwargs...)
solverkwargs(f::CUDSSFactorization) = f.kwargs

# Overridden by the CUDSS extension. The error names the missing packages
# rather than failing with a MethodError somewhere inside the solver.
function _cudss_factorize(A; kwargs...)
    throw(ArgumentError(
        "CUDSSFactorization requires CUDSS.jl and CUDA.jl to be loaded. Run `using CUDA, CUDSS` before calling the solver, or choose another factorization: JosephsonCircuits.KLUFactorization() on the host, StructuredFactorization() for a device's pump preconditioner."))
end

"""
    cudssloaded()

Whether the CUDSS extension is loaded (`using CUDA, CUDSS`), which a
[`CUDSSFactorization`](@ref) needs to factorize.
"""
cudssloaded() =
    !isnothing(Base.get_extension(@__MODULE__, :JosephsonCircuitsCUDSSExt))

# Defined by the CUDSS extension: the analysis of a matrix on the device
# without its numeric factorization, the first numeric factorization of
# such an analysis, and the device bytes it takes at the peak of that
# factorization by cuDSS's estimate, with the matrix and vectors it holds;
# with which a device preconditioner sizes a coupling set
# (`preparecoupling`).
function _cudss_analyze end
function _cudss_firstfactorization! end
function _cudss_bytes end

# Defined by the CUDSS extension: the refactorization of a factorization
# `_cudss_factorize` made, which only the extension makes.
function _cudss_factorize! end

"""
    FALLBACKMATCHING

The cuDSS matching algorithm a flux-biased circuit's factors take, and
those a device preconditioner escalates to from structured factors which
perturbed their pivots ([`escalatepreconditioner!`](@ref)):
`"algo5"`, which permutes and scales the matrix at the analysis so that its diagonal is
large. A flux bias line gives nodes whose rows have a zero diagonal, whose
pivots cuDSS otherwise replaces, and factors with replaced pivots leave
the Krylov solve many iterations to make up.
"""
const FALLBACKMATCHING = "algo5"

"""
    DEVICEREFINESTEPS

The steps of iterative refinement every solve of a linearized sweep on a
device takes, on its structured factors and on every factorization of
its uniform cuDSS batches, before the backward error of the batch's
solves is measured once: one, unconditionally, with no measurement
between steps. Both pivot within blocks their ordering fixes (the
structured factors within their node blocks, with a matching made once a
sweep), so a factorization which replaces no pivot can still leave
solutions short of the host's by orders of magnitude on long lines and
on circuits whose matching moves row blocks, which one step brings to
the host's accuracy. A system whose solve still misses the sweep's
acceptance is factorized again on its own with matching and refined
there while each step at least halves its error, as the host refines
([`resolvematched!`](@ref)). A cuDSS factorization which replaced a
pivot takes `ir_n_steps` instead, when that is more. The `refinesteps`
setting of a [`CUDSSFactorization`](@ref) overrides it, `0` for none.
"""
const DEVICEREFINESTEPS = 1

"""
    SWEEPMATCHING

The cuDSS matching algorithm of the single system factorization which
solves a system of a linearized sweep on a device again when its solve in
the uniform batch exceeds the sweep's acceptance: `"algo5"`, the
permutation which maximizes the product of the diagonal entries, with the
scaling that makes them one. A uniform batch does not support matching.
"""
const SWEEPMATCHING = "algo5"

"""
    UNIFORMBATCHLIMIT

The largest uniform batch of systems to hand cuDSS, whatever the number of
right hand sides: thirty two. The structured factors of a device sweep
take their batches by the same limit.

A uniform batch shares its analysis and its kernel launches among its
systems, so a batch of `nb` systems costs a fixed part and a part per
system, and the cost per system falls as the fixed part is spread, by less
each time the batch doubles. The fixed part is a few systems' worth, so a
batch of thirty two has spread it thin, and doubling the batch again gains
little while holding twice the memory a batch takes, which
[`cudssbatchlimit`](@ref) also bounds. The cost per system falls steadily
up to sixty four systems, with every solution correct, at one and at
several right hand sides, which leaves the cap a margin below the largest
batch measured. A frequency sweep evens its batches out over its frequencies, since its
short final batch costs as much as a full one.
"""
const UNIFORMBATCHLIMIT = 32

"""
    cudssbatchlimit(persystem::Integer, budget::Integer)

The systems of a uniform cuDSS batch: as many as `budget` bytes hold at
`persystem` bytes a system, at least one, and no more than
[`UNIFORMBATCHLIMIT`](@ref).
"""
cudssbatchlimit(persystem::Integer, budget::Integer) =
    clamp(budget ÷ max(persystem, 1), 1, UNIFORMBATCHLIMIT)

# Overridden by the CUDSS extension: a uniform batch of systems sharing one
# sparsity pattern, analyzed once, then factorized and solved as a batch.
function _cudss_sweep(rowptr, colind, nzval, X, B; kwargs...)
    throw(ArgumentError(
        "a CUDSSFactorization sweep on a device requires CUDSS.jl and CUDA.jl to be loaded: run `using CUDA, CUDSS` before calling the solver, or leave `factorization` to its default, the structured factors, which need CUDA.jl alone."))
end

# Defined by the CUDSS extension, for a batch `_cudss_sweep` made, which
# only the extension makes: cuDSS's estimates of the batch's device memory
# at the peak of a factorization and kept after it, the factorization of
# the batch, the count of pivots its last
# factorization replaced, a solve of the batch or of its transpose on
# that factorization, the next factorization made from the analysis, and
# the check of the device-side error information its phases left, which a
# caller makes before it takes their results.
function _cudss_sweepbytes end
function _cudss_sweepheldbytes end
function _cudss_sweeppivots end
function _cudss_sweeprefactorize! end
function _cudss_sweepapply! end
function _cudss_sweeprestart! end
function _cudss_sweepcheck end

# Overridden by the CUDSS extension: the factorization data of a finished
# sweep or of a factorization nothing uses again, destroyed at once rather
# than when the collector finds it; a no-op for any other factorization.
_cudss_release!(S) = nothing
