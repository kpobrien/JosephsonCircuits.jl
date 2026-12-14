# A factorization may share its symbolic analysis across independent workers.
factorizationplan(::AbstractFactorization, A) = nothing
factorizationmatrix(::Nothing, A) = copy(A)
factorizationworkspace(::Nothing, A) = nothing

module StructuredLU

using LinearAlgebra, SparseArrays
import KernelAbstractions
import KernelAbstractions: @kernel, @index, @Const, @localmem, @synchronize
import ..JosephsonCircuits as JC

export StructuredFactorization

abstract type ModeBlocks end
struct ScalarModes <: ModeBlocks end
struct PairedModes <: ModeBlocks
    starts::Vector{Int}
    widths::Vector{Int}
    group::Vector{Int}
    first::Vector{Int}
end
function modeblocks(m, widths)
    widths === nothing && return ScalarModes()
    sum(widths) == m && all(w -> w == 1 || w == 2, widths) ||
        throw(ArgumentError("mode widths must be one or two and sum to the node block size"))
    all(==(1), widths) && return ScalarModes()
    starts = cumsum(vcat(1, widths[1:end - 1]))
    groups = zeros(Int, m)
    first = zeros(Int, m)
    for (k, (s, w)) in enumerate(zip(starts, widths)), i in s:s + w - 1
        groups[i] = k
        first[i] = s
    end
    PairedModes(starts, copy(widths), groups, first)
end
@inline modegroup(::ScalarModes, i) = i
@inline modegroup(l::PairedModes, i) = l.group[i]
@inline modecolumns(::ScalarModes) = 1
@inline modecolumns(::PairedModes) = 2
@inline modeoffset(::ScalarModes, r, c, m) = r
@inline modeoffset(l::PairedModes, r, c, m) = r + (c - l.first[c])*m

include("blockpartition.jl")

"""
    StructuredFactorization(; precision = nothing, check = nothing)

A factorization in node blocks which keeps the structure of the modes: the circuit graph is eliminated a node at a time, and a block
which only linear components fill stays diagonal in the modes, and becomes dense only where
the elimination couples modes. The exact real Jacobian keeps a complex
mode as a 2×2 real tile and a real mode, and every unknown of an explicit
direct current block, as a scalar. The solve supplies the layout:
`Newton(factorization = StructuredFactorization())` factorizes the pump
Jacobian, `factorization = StructuredFactorization()` the linearized
sweep's matrices, whose workers share one symbolic analysis, and
`NewtonKrylov(preconditioner =
JosephsonCircuits.FullJacobian(StructuredFactorization()))` the complete
Jacobian as a preconditioner assembled directly into its blocks, which
the default preconditioner holds in single precision
([`Automatic`](@ref JosephsonCircuits.Automatic)). On a device, where it
needs CUDA.jl alone, it is the pump preconditioner's factorization, chosen
as on the host (the default's in single precision,
`FullJacobian(StructuredFactorization(precision = Float64))` in double),
and the linearized sweep's default. On a device `check` does not apply
to the sweep, which refines and measures every solve whatever it says (see
below), and `check = true` is refused for the pump preconditioner, whose
solves the device does not check. For the pump
the plan, the matching included, is made at the first point from
qualities the device computes, and the device eliminates the nested dissection of the
node graph level by level, each level's dense pivot blocks by one batched
LU and its Schur updates by batched products, and recovers from a singular
pivot as the host does. For the sweep the plan of the sweep's pattern is
made once on the host, its row blocks matched to the equilibrated values
of the first frequency by qualities the device computes
([`matchsweep!`](@ref JosephsonCircuits.matchsweep!)) and the blocks whose
pivots the first batch's elimination replaces delayed
([`delaysweep!`](@ref JosephsonCircuits.delaysweep!)), each in a plan made
again,
and a batch of frequencies is factorized together in its nested
dissection, a warp a node block, each solve refined and its backward
error measured as on the host; a frequency which misses the acceptance is
factorized again with a matching of its own values, and by cuDSS's with
matching where those factors still miss it and CUDSS.jl is loaded
([`resolvematched!`](@ref JosephsonCircuits.resolvematched!)). A pump solve on the host
eliminates level by level of the
elimination on the host's threads, in KLU's order of the node graph on one
thread and otherwise in that or the graph's nested dissection, whichever
the count of the threaded elimination favours; the linearized sweep, whose batches share the
threads, eliminates in KLU's order on one thread per batch on the host. The
factors factorize and solve their dense blocks of at most
[`SMALLKERNELORDER`](@ref JosephsonCircuits.SMALLKERNELORDER) rows
(complex) or [`REALKERNELORDER`](@ref JosephsonCircuits.REALKERNELORDER)
rows (real) by the small dense kernels rather than BLAS and LAPACK.

`precision` is the floating point type of the blocks, that of the matrix
or preconditioner when `nothing`. `Float32` holds a preconditioner's
blocks and factors in single precision while the iteration, its residual
and its solution stay in double precision, as
`CUDSSFactorization(precision = Float32)` does; this differs from
`NewtonKrylov(precision = Float32)`, which changes the iteration. An
escalation rebuilds the preconditioner in the iteration's precision
([`withprecision`](@ref JosephsonCircuits.withprecision)). The factors,
of either precision, are shifted at the first rebuild after a damped
Newton step to `K(jw + sigma)` until a point meets the tolerance, sigma
[`RECOVERYSHIFT`](@ref JosephsonCircuits.RECOVERYSHIFT) times the first
tone's frequency ([`growthrecovery!`](@ref JosephsonCircuits.growthrecovery!)),
which regularizes the damped iteration of a nearly singular Jacobian, as
the nested dissection's of a long line can be near a resonance of a
closed-off piece; KLU's order (`order = :klu` of the internal
constructor) avoids the growth there at a cost in parallelism. The direct Newton solve factorizes in the
precision of its iteration and refuses a `precision`, the linearized
sweep factorizes in double precision and refuses `Float32`, and a matrix
factorized directly must already be in the requested precision.

The rows are divided by their largest entry before the factorization.
Before the first, the row blocks are matched by their values at that
point to compatible column blocks, the original diagonal kept where its
pivots are adequate; the matching then stays fixed, so it does not pivot
across nodes as the elimination proceeds. A pivot block which fails, a
pivot at or below the rounding of its row
([`PIVOTDELAY`](@ref JosephsonCircuits.StructuredLU.PIVOTDELAY)) or one
which is not finite, is delayed instead, as multifrontal solvers delay a
pivot: the preconditioner's factors find every block which fails in one
elimination which skips the failed blocks' updates, move those blocks to
the end of the order and factorize again in that order, which the later
factorizations of the solve keep, in at most two rounds
([`delay!`](@ref JosephsonCircuits.StructuredLU.delay!)); a host sweep's
plan does the same at its first frequency ([`searchedplan`](@ref)), and a
device sweep's at its first batch, from the statuses of its own
elimination ([`delaysweep!`](@ref JosephsonCircuits.delaysweep!)).
A block is singular after the updates of those before it, although the
matrix is regular, where its node's direct current is tied to the rest
of the circuit only through the promoted currents of perfectly coupled
inductors: the elimination of the blocks after it makes it regular. The
delay is decided by the pivots the factorization meets, so factors whose
pivots all pass are those of the order of the analysis. A group of nodes
of a pump solve which coupled inductors alone tie to the circuit at zero
frequency has singular node blocks there in any order of its nodes: the
row block of one of them is exchanged with that of the promoted current of
the inductor which ties the group ([`pairedcurrents`](@ref
JosephsonCircuits.pairedcurrents)), whatever the blocks' values, and the
matching takes the other blocks. A preconditioner's factors are
solved as they are, without a check:
the Krylov iteration takes their inaccuracy, and a singular block which
a delay does not make regular has single precision factors factorized
again in double precision, and double precision ones perturb their pivots
([`refactorize!`](@ref JosephsonCircuits.refactorize!)).

A checked solve of a matrix's factors, the host sweep's or a direct
solve's, is measured on its residual against the matrix and accepted
where its componentwise backward error is within ten epsilons
(`LINEARACCEPTEPS`); above that it is refined while each step at least
halves the error, a single precision solve against a double precision
residual, and where the refinement stalls, the rows which read only the
rounding of zero are judged by row, and no row more closely than the
rounding of its coefficients
([`floorerror`](@ref JosephsonCircuits.floorerror)). The solves are then
backward stable whatever the growth of the factors, at the cost of a
residual a solve, one pass over the matrix's stored entries for every
right-hand side, and of the steps the refinement takes. A singular block
or a solve above the acceptance is solved by factors of a plan of the
matrix's own values, its blocks matched and its failed blocks delayed
([`rematch!`](@ref JosephsonCircuits.StructuredLU.rematch!)), each solve
checked in turn, and where those meet a singular block or miss the
acceptance, by KLU, whose solve is checked likewise. The factors keep
the plan their first such search made for their later recoveries, which
factorize it again where its matching suits their values and search
again where it does not, and where the search found their own plan,
their later recoveries are KLU's: a search costs more than KLU's
factorization. A solve KLU's factors leave above the acceptance is
refused: a sweep sets the frequency's outputs to `NaN`, counts it in
`solverinfo.unresolved` and names it in a warning, and a direct solve
throws a [`BlockSolveError`](@ref JosephsonCircuits.BlockSolveError).

`check = nothing`, the default, checks every solve of a matrix's factors
and none of a preconditioner's, which its Krylov iteration judges;
`check = true` checks a preconditioner's too, at the cost of keeping
the original blocks of one assembled directly. `check = false` takes no
residual: only a solve whose solution is not finite, or of factors whose
matching by the blocks' own pivots moved a row block, or whose matching,
made at the values of another matrix of the pattern, has a pivot block
below its threshold at these values
([`unsuited`](@ref JosephsonCircuits.StructuredLU.unsuited)), is
checked, so a solve can be wrong far beyond the system's condition
without a record in `solverinfo`. A device sweep takes any `check`: it
measures and refines every solve by the same rule, and factorizes a
system which misses the acceptance again, as described above. The
factors of a matrix factorized directly keep its values, which their
checks and their recovery read, so a change of the matrix takes effect
at its next factorization; real factors solve a complex right-hand side
by its real and imaginary parts.
"""
struct StructuredFactorization <: JC.AbstractFactorization
    m::Int
    order::Union{Symbol,Vector{Int}}
    dense::Bool
    matching::Bool
    check::Union{Nothing,Bool}
    precision::Union{Nothing,Type{<:AbstractFloat}}
    modewidths::Union{Nothing,Vector{Int}}
    blocksizes::Union{Nothing,Vector{Int}}
    perturb::Bool
    paired::Vector{Tuple{Int,Int}}
    currents::Vector{Int}
end
StructuredFactorization(; precision = nothing,
    check::Union{Nothing,Bool} = nothing) = structuredfactorization(; precision, check)
# whether every solve of a preconditioner's factors made by `f` is checked:
# only where `check` asks, as the Krylov iteration takes their inaccuracy
checkseverysolve(f::StructuredFactorization) = something(f.check, false)
# whether every solve of the factors of a matrix made by `f`, a sweep's or
# a direct solve's, is checked: unless `check = false`
checksdirectsolves(f::StructuredFactorization) = something(f.check, true)

"""
    structuredfactorization(m = 0; order = :host, dense = false,
        matching = true, check = nothing, precision = nothing,
        modewidths = nothing, blocksizes = nothing, perturb = false,
        paired = Tuple{Int,Int}[], currents = Int[])
    structuredfactorization(layout::ModeLayout; nscalar = 0, kwargs...)

The [`StructuredFactorization`](@ref) with its internal options, which a
solve sets from its layout ([`factorizationlayout`](@ref JosephsonCircuits.factorizationlayout)) and the tests
set directly. `m` is the number of rows of a node block, required to
factorize a matrix directly. `order` is the elimination order of the
nodes: `:host`, KLU's fill reducing order of the node graph or its nested
dissection by the count of the elimination on the workers the
factorization is analysed for ([`symbolic`](@ref)), `:klu`, KLU's order,
`:linearfirst`, the same order with the nodes no nonlinear term couples
first, or a permutation. `dense` stores every block dense. `matching`
matches row blocks to column blocks before the first factorization.
`check` is the public option's. `modewidths` are the rows
of each mode in a node block, 1 or 2, and `blocksizes` the rows of each
node block where they differ, the scalar blocks of explicit direct current
unknowns; the second form takes both from a real mode layout with
`nscalar` scalar blocks. `perturb` perturbs the small pivots
([`PIVOTPERTURBATION`](@ref JosephsonCircuits.PIVOTPERTURBATION)), which
only a preconditioner's recovery from a singular pivot in the iteration's
precision asks for ([`refactorize!`](@ref JosephsonCircuits.refactorize!)).
`paired` are pairs of blocks whose row blocks the matching exchanges
whatever their values: a node and the promoted current of a coupled
inductor, which the solve gives ([`pairedcurrents`](@ref
JosephsonCircuits.pairedcurrents)). `currents` are the blocks of the
promoted currents of a sweep's coupled inductors: the matching judges the
diagonal block of each by its pivot in the inductance matrix of its group
too ([`coupledblocks`](@ref)), and keeps a row move that judgment makes only
where the plan of the matching by the blocks' own pivots needs it
([`coupledmoves`](@ref)).
"""
function structuredfactorization(m::Integer = 0; order = :host, dense = false,
        matching = true, check = nothing, precision = nothing,
        modewidths = nothing, blocksizes = nothing, perturb = false,
        paired = Tuple{Int,Int}[], currents = Int[])
    precision === nothing || precision === Float32 || precision === Float64 ||
        throw(ArgumentError(
            "structured factor precision must be nothing, Float32 or Float64"))
    return StructuredFactorization(m, order, dense, matching, check, precision,
        isnothing(modewidths) ? nothing : Int.(modewidths),
        isnothing(blocksizes) ? nothing : Int.(blocksizes), perturb,
        Tuple{Int,Int}[paired...], sort!(unique!(Int.(currents))))
end
JC.factorizationprecision(f::StructuredFactorization) = f.precision
JC.exactpivots(f::StructuredFactorization) = !f.perturb
JC.growthrecoverable(f::StructuredFactorization) = true
JC.withprecision(f::StructuredFactorization, ::Type{T}) where {T<:AbstractFloat} =
    structuredfactorization(f.m; order = f.order, dense = f.dense,
        matching = f.matching, check = f.check, precision = T,
        modewidths = f.modewidths, blocksizes = f.blocksizes,
        perturb = f.perturb, paired = f.paired, currents = f.currents)
# the same factorization with perturbed pivots (`PIVOTPERTURBATION`), the
# last step of a preconditioner's recovery from a singular pivot in the
# iteration's precision; `nothing` for one which perturbs already
JC.perturbedpivots(f::StructuredFactorization) = f.perturb ? nothing :
    structuredfactorization(f.m; order = f.order, dense = f.dense,
        matching = f.matching, check = f.check, precision = f.precision,
        modewidths = f.modewidths, blocksizes = f.blocksizes, perturb = true,
        paired = f.paired, currents = f.currents)

function checkfactorprecision(f::StructuredFactorization, A)
    isnothing(f.precision) || real(eltype(A)) === f.precision ||
        throw(ArgumentError("the matrix precision does not match StructuredFactorization.precision"))
    return nothing
end
function structuredfactorization(layout::JC.ModeLayout; nscalar = 0, kwargs...)
    nscalar >= 0 || throw(ArgumentError("the number of additional scalar blocks must be nonnegative"))
    m = JC.noderows(layout)
    sizes = iszero(nscalar) ? nothing : vcat(fill(m, layout.dim÷layout.nmodes),
        ones(Int, nscalar))
    structuredfactorization(m; modewidths = [r ? 1 : 2 for r in layout.isreal],
        blocksizes = sizes, kwargs...)
end

struct Update
    target::Int32
    lower::Int32
    upper::Int32
    ldiag::Bool
    udiag::Bool
end
struct Panel
    node::Int32
    slot::Int32
    diagonal::Bool
end
struct Step
    pivot::Int32
    diagonal::Bool
    lower::UnitRange{Int32}
    upper::UnitRange{Int32}
    updates::UnitRange{Int32}
end
# Row-indexed factor slots support generated Schur updates without storing
# one record for every multiplication in a high-fill elimination graph.
struct UpdateRows
    starts::Vector{Int32}
    columns::Vector{Int32}
    slots::Vector{Int32}
end
struct InputBlock
    row::Int32
    col::Int32
    slot::Int32
    diagonal::Bool
end

"""The read-only elimination schedule shared by numeric workspaces."""
struct Symbolic{L<:ModeBlocks,P<:BlockPartition}
    m::Int
    n::Int
    modeblocks::L
    partition::P
    nodeorder::Vector{Int}
    perm::Vector{Int}
    rowperm::Vector{Int}
    shapes::Vector{Tuple{Int,Int}}
    diagonal::BitVector
    input::Vector{InputBlock}
    clear::Vector{Int}
    steps::Vector{Step}
    lower::Vector{Panel}
    upper::Vector{Panel}
    updates::Vector{Update}
    updaterows::UpdateRows
    forwardlower::Vector{Panel}
    lowerstart::Vector{Int32}
    forwardupper::Vector{Panel}
    upperstart::Vector{Int32}
    inputdiagonal::Int
    inputdense::Int
    promoted::Int
    flops::Float64
    levels::Vector{Vector{Int}}
    pivotwork::Vector{Float64}
    updatework::Vector{Float64}
    largestupdate::Vector{Float64}
    nupdates::Vector{Int}
    targetupdates::Vector{Tuple{Int32,Int32}}
    targetstarts::Vector{Int}
    levelblocks::Vector{UnitRange{Int}}
    largesttarget::Vector{Float64}
    workers::Int
    # the first step of the blocks delayed to the end of the order
    # (`delay!`), past the last step where none is
    delayedfrom::Int
    # whether the direct solves of the factors are always checked for the
    # row blocks the matching moved (`ownmoves`)
    checkmoved::Bool
end

struct SparseRefill{J<:Integer,I<:Integer}
    colptr::Vector{J}
    rowval::Vector{J}
    slots::Vector{I}
    destinations::Vector{I}
    clear::Vector{Int}
end
# The steps whose pivot blocks a plan's matching judged at the values it
# was made from (`blockinputs`), and whether it read those values
# equilibrated (`equilibratedmatrix`): the factorizations of the plan at
# other values judge the same blocks at theirs (`unsuited`).
struct MatchedPivots
    judged::BitVector
    equilibrated::Bool
end
# The factors a sweep's plan search left (`searchedplan`), which the
# first workspace made of the plan takes over (`factorizationworkspace`),
# `nothing` once taken; the sweep's batches make their workspaces at once.
mutable struct SearchedFactors
    @atomic factors::Any
end
struct MatrixPlan{S,M}
    symbolic::S
    mapping::M
    check::Bool
    pivots::MatchedPivots
    factorization::StructuredFactorization
    searched::SearchedFactors
end
# The values of a matrix's factors and the work of judging the matched
# pivots at them (`unsuited`): each position's row and column scale, and a
# candidate pivot block.
mutable struct MatrixSource{T,J,M}
    A::SparseMatrixCSC{T,J}
    const mapping::M
    const ownvalues::Bool
    const pivots::MatchedPivots
    # the factorization a recovery plans the matrix again with (`rematch!`),
    # `nothing` for the factors of such a plan
    const factorization::Union{Nothing,StructuredFactorization}
    # each row's largest entry, then that of the matrix with its columns
    # scaled, side by side, as `rowmaxima!` updates them together
    const rowscale::Matrix{Float64}
    const columnscale::Matrix{Float64}
    const candidate::Matrix{T}
end

"""Numeric factors and scratch owned by one concurrent solve."""
# The buffers of a checked solve in the check precision `T`: the planes of
# `componentwisebackward!`, the entries by rows of a sparse matrix or the
# original blocks of a directly assembled source, which its check reads
# (`Am`), and those of a refinement, the residual, the correction, the
# trial iterate and each right-hand side's scale, empty until a solve
# first needs a correction (`refinementbuffers!`).
mutable struct CheckWorkspace{T,R,D,P}
    R::Matrix{T}
    correction::Matrix{T}
    trial::Matrix{T}
    scales::Vector{R}
    Am::D
    const planes::P
end
CheckWorkspace(::Type{T}, dims, Am) where T =
    CheckWorkspace(Matrix{T}(undef, 0, 0), Matrix{T}(undef, 0, 0),
        Matrix{T}(undef, 0, 0), real(T)[], Am, JC.checkplanes(T, dims[2], dims[1]))
# the rows and right-hand sides of the solves `w` checks
checkdims(w::CheckWorkspace) = reverse(size(w.planes.scale))
# the trial iterate and the correction of a refinement, `w`'s residual
# buffers allocated at the first
function refinementbuffers!(w::CheckWorkspace{T}) where T
    dims = checkdims(w)
    if size(w.R) != dims
        w.R = Matrix{T}(undef, dims)
        w.correction = similar(w.R)
        w.trial = similar(w.R)
        w.scales = zeros(real(T), dims[2])
    end
    return w.trial, w.correction
end

# One worker's work of the small dense kernels: the planes of
# `smallmul!`, `smalllu!` and `smallpanelsolve!`, and for complex factors
# those of `splitlusolve!`. Empty
# unless the factors' dense blocks, of order `m` at most, are within
# `SMALLKERNELORDER`, or `REALKERNELORDER` for real factors, when the
# kernels take them rather than BLAS and LAPACK (`smallkernels`).
struct SmallKernelWork{T,R}
    kernels::Vector{T}
    planes::Array{R,3}
end
function SmallKernelWork(::Type{T}, m::Integer) where T
    T <: LinearAlgebra.BlasFloat && 1 < m <= JC.smallkernelorder(T) ||
        return SmallKernelWork(T[], zeros(real(T), 0, 0, 0))
    T <: Real && return SmallKernelWork(zeros(T, JC.smallkernelwork(T, m, m)),
        zeros(T, 0, 0, 0))
    return SmallKernelWork(zeros(T, JC.smallkernelwork(T, m, m)),
        zeros(real(T), JC.SPLITSOLVECHUNK, m, 2))
end
@inline smallkernels(w::SmallKernelWork) = !isempty(w.kernels)
# the bytes of the arrays of `SmallKernelWork(T, m)`
function smallkernelbytes(::Type{T}, m::Integer) where T
    T <: LinearAlgebra.BlasFloat && 1 < m <= JC.smallkernelorder(T) || return 0
    bytes = sizeof(T)*JC.smallkernelwork(T, m, m)
    T <: Complex && (bytes += 2sizeof(real(T))*JC.SPLITSOLVECHUNK*m)
    return bytes
end

# `S` is the order of the blocks' dense kernels: one for scalar factors,
# the width of every block where the fixed order kernels take them (two to
# `fixedwidth`), and zero where worker `w`'s work of the small dense
# kernels, `W`, or BLAS and LAPACK take them. The source of the
# values (a sparse matrix or a direct assembly), the recovery's KLU
# factorization and the check workspace are held untyped: the elimination
# and the solves never read them, and each is read once a factorization or
# a checked solve, through a function barrier, so the kernels compile once
# for every source and index type.
mutable struct Factors{T,S,P,W}
    const symbolic::P
    const source::Any
    blocks::Vector{Matrix{T}}
    scalars::Vector{T}
    pivots::Vector{Vector{LinearAlgebra.BlasInt}}
    inversediagonal::Matrix{T}
    rowmax::Vector{Float64}
    inverserowmax::Vector{Float64}
    work::Array{T,3}
    peak::Float64
    fallback::Any
    recoverycache::Union{Nothing,JC.FactorizationCache}
    check::Union{Nothing,CheckWorkspace}
    checkvalid::Bool
    checkall::Bool
    refinement::JC.RefinementInfo
    const small::W
    # the threshold of a perturbed pivot, zero for factors which do not
    # perturb, and the count of the pivots the last factorization perturbed
    pivotfloor::Float64
    const perturbed::Threads.Atomic{Int}
    # whether the matching the factors' plan froze no longer suits the
    # values of their last factorization (`unsuited`)
    unsuited::Bool
    # whether the factors hold the complete elimination of the values of
    # their source's matrix which their plan's search made (`searchedplan`),
    # which a factorization of the same values takes over (`adoptsearch!`)
    searched::Bool
    # what the last plan search of their recoveries found (`rematch!`):
    # `nothing` before the first, `false` the factors' own plan, else the
    # factors of the plan it made, which later recoveries factorize again
    rematched::Any
end

# the largest entry of the factors (`JC.growthrecovery!`)
JC.growthpeak(@nospecialize(F::Factors)) = F.peak
# `f(args..., kernels)` with the dense kernels of `X`'s blocks: the fixed
# order kernels of their width, `Val(S)`, else worker `w`'s work of the
# small dense kernels, empty when BLAS and LAPACK take them. The width is
# in the factors' type, so a factorization compiles the kernels of its own
# width alone; `f` is a function rather than a closure, which a solve
# would allocate.
@inline withkernels(f::F, X::Factors{T,S}, w::Int, args...) where {F,T,S} =
    S > 1 ? f(args..., Val(S)) : f(args..., X.small[w])
scalarfactors(::Factors{T,S}) where {T,S} = S == 1
@inline fixedorder(::Val{S}) where S = S
@inline fixedorder(::SmallKernelWork) = 0

include("structuredmatching.jl")
include("structuredsymbolic.jl")

@inline dstride(A) = size(A, 2) == 1 ? 1 : size(A, 1) + 1
Base.@propagate_inbounds dvalue(A, i) = A[1 + (i - 1)*dstride(A)]
@inline component(z) = max(abs(real(z)), abs(imag(z)))

# Absolute IEEE Float64 bit patterns have the same order as nonnegative
# finite magnitudes. Nonfinite values map to an infinite peak.
@inline function growth(peak::UInt64, z)
    a = reinterpret(UInt64, Float64(real(z))) & 0x7fffffffffffffff
    b = reinterpret(UInt64, Float64(imag(z))) & 0x7fffffffffffffff
    max(peak, a, b)
end
@inline peakvalue(bits::UInt64) = bits < 0x7ff0000000000000 ? reinterpret(Float64,
    bits) : Inf


# Cache scalar reciprocals only in the normal exponent range. Exceptional
# divisions retain Julia's scaled complex division, including cancellation
# that would overflow the intermediate products of reciprocal multiplication.
@inline function reciprocal(d::T) where T
    a = component(d)
    sqrt(floatmin(real(T))) <= a <= sqrt(floatmax(real(T))) ? inv(d) : T(NaN)
end
@inline function divide(z, d, r)
    v = z*r
    isfinite(v) ? v : z/d
end

# the threshold of `f`'s factors in `T`, zero for factors which do not
# perturb their pivots
pivotfloor(f::StructuredFactorization, ::Type{T}) where T =
    f.perturb ? Float64(eps(real(T)))^JC.PIVOTPERTURBATION : 0.0

"""
    PIVOTDELAY

The largest pivot magnitude the structured elimination takes for zero, in
units of the factors' machine epsilon, `1`: `eps(T)`, about `2.2e-16` in
double precision and `1.2e-7` in single. The rows are equilibrated, their
largest entry one, so a pivot at or below it is below the rounding of its
own row, where the residue of a cancellation cannot be told from a pivot.
A pivot block with such a pivot fails, and its step throws a
`SingularException`, which a preconditioner's factors answer by delaying
the failed blocks to the end of the elimination ([`delay!`](@ref
JosephsonCircuits.StructuredLU.delay!)). A delayed block is held to the
threshold of a perturbed pivot instead, `sqrt(eps(T))`
([`PIVOTPERTURBATION`](@ref JosephsonCircuits.PIVOTPERTURBATION)): the
elimination after the others makes a block which the order made singular
regular, with a pivot of the scale of its row, while a block which the
precision made singular, a matrix singular in it, keeps a pivot within a
few roundings of zero in any order, which fails it again. Factors which
perturb their pivots perturb those instead. The factors of a matrix, a
host sweep's ([`searchedplan`](@ref
JosephsonCircuits.StructuredLU.searchedplan)), hold their delayed blocks
to `eps(T)` as the others: their solves are checked against the matrix,
and a small pivot of a regular block is accurate.
"""
const PIVOTDELAY = 1

# the largest pivot magnitude the factors in `T` take for zero (`PIVOTDELAY`)
@inline zeropivot(::Type{T}) where T = real(T)(PIVOTDELAY)*eps(real(T))
# the largest pivot magnitude a delayed block fails at in `T`, the
# threshold of a perturbed pivot (`PIVOTPERTURBATION`)
delayedpivot(::Type{T}) where T = real(T)(Float64(eps(real(T)))^JC.PIVOTPERTURBATION)
# the largest pivot magnitude step `k` fails at: `delayed`, the delayed
# blocks' threshold, at the steps from `from`, and `zeropivot` before them
@inline smallpivot(::Type{T}, k, from, delayed) where T =
    k >= from ? real(T)(delayed) : zeropivot(T)
# the delayed blocks' threshold of the factors `F`: a preconditioner's
# `delayedpivot`, and `zeropivot` for the factors of a matrix, whose solves
# are checked against it
delayedpivot(F::Factors, ::Type{T}) where T = preconditioner(F) ? delayedpivot(T) : zeropivot(T)

# The pivot `d` of step `k` of the factors `F`: one which is not finite is
# singular, and so is one at or below `smallpivot` unless `F` perturbs its
# pivots, which replaces a finite one at or below its threshold
# (`PIVOTPERTURBATION`)
@inline function checkpivot(F, d::T, k) where T
    isfinite(d) || throw(SingularException(k))
    floor = F.pivotfloor
    if floor > 0 && component(d) <= floor
        Threads.atomic_add!(F.perturbed, 1)
        tau = real(T)(floor)
        return iszero(d) ? T(tau) : tau*sign(d)
    end
    component(d) <= smallpivot(T, k, F.symbolic.delayedfrom, delayedpivot(F, T)) &&
        throw(SingularException(k))
    return d
end
JC.pivotsperturbed(F::Factors) = F.perturbed[]
JC.rebuildsolves(F::Factors) =
    F.symbolic.flops/(2*(sum(length, F.blocks; init = 0) + length(F.scalars)))
# A dense pivot block `D` of `m` rows factorized by a library LU, which
# reported a zero pivot where `info` is nonzero: its zero pivots replaced
# by the threshold where `F` perturbs its pivots, which is the
# perturbation the elimination would have made, since partial pivoting
# left the column below each zero; a `SingularException` otherwise, and
# for a pivot at or below `smallpivot`
function perturbzeros!(F, D, m, info, k)
    if F.pivotfloor == 0
        info == 0 || throw(SingularException(k))
        tiny = smallpivot(eltype(D), k, F.symbolic.delayedfrom, delayedpivot(F, eltype(D)))
        @inbounds for i in 1:m
            component(D[i, i]) <= tiny && throw(SingularException(k))
        end
        return D
    end
    info == 0 && return D
    @inbounds for i in 1:m
        d = D[i, i]
        isfinite(d) || throw(SingularException(k))
        iszero(d) && (D[i, i] = checkpivot(F, d, k))
    end
    return D
end

# Small harmonic blocks avoid library call overhead; larger blocks retain
# BLAS/LAPACK kernels. Both use the same symbolic schedule and safeguards.
function smalllu!(F, D, piv, step, ::Val{M}) where M
    @inbounds for j in 1:M
        p = j
        best = abs(real(D[j, j])) + abs(imag(D[j, j]))
        for i in j + 1:M
            a = abs(real(D[i, j])) + abs(imag(D[i, j]))
            if a > best
                p = i
                best = a
            end
        end
        piv[j] = p
        if p != j
            for k in 1:M
                D[j, k], D[p, k] = D[p, k], D[j, k]
            end
        end
        d = checkpivot(F, D[j, j], step)
        D[j, j] = d
        r = reciprocal(d)
        for i in j + 1:M
            D[i, j] = divide(D[i, j], d, r)
        end
        for k in j + 1:M, i in j + 1:M
            D[i, k] -= D[i, j]*D[j, k]
        end
    end
end

@inline function smallsubtract!(Y, L, X, transposed, ::Val{M}) where M
    @inbounds for j in 1:size(X, 2), i in 1:M
        v = zero(eltype(Y))
        for k in 1:M
            v += (transposed ? L[k, i] : L[i, k])*X[k, j]
        end
        Y[i, j] -= v
    end
end

@inline function smallsolve!(X, D, piv, R, k, transposed, ::Val{M}) where M
    @inbounds for j in 1:size(X, 2)
        if !transposed
            for i in 1:M
                p = piv[i]
                X[i, j], X[p, j] = X[p, j], X[i, j]
            end
            for i in 1:M
                v = X[i, j]
                for l in 1:i - 1
                    v -= D[i, l]*X[l, j]
                end
                X[i, j] = v
            end
            for i in M:-1:1
                v = X[i, j]
                for l in i + 1:M
                    v -= D[i, l]*X[l, j]
                end
                X[i, j] = divide(v, D[i, i], R[i, k])
            end
        else
            for i in 1:M
                v = X[i, j]
                for l in 1:i - 1
                    v -= D[l, i]*X[l, j]
                end
                X[i, j] = divide(v, D[i, i], R[i, k])
            end
            for i in M:-1:1
                v = X[i, j]
                for l in i + 1:M
                    v -= D[l, i]*X[l, j]
                end
                X[i, j] = v
            end
            for i in M:-1:1
                p = piv[i]
                X[i, j], X[p, j] = X[p, j], X[i, j]
            end
        end
    end
end
function observe(peak, A, diagonal)
    if diagonal
        @inbounds for i in 1:size(A, 1)
            peak = growth(peak, dvalue(A, i))
        end
    else
        @inbounds for x in A
            peak = growth(peak, x)
        end
    end
    return peak
end

function update!(C, L, U, ld, ud, small, peak)
    S = fixedorder(small)
    m = size(L, 1)
    if ld && ud
        s = dstride(C)
        @inbounds for i in 1:m
            q = 1 + (i - 1)*s
            v = C[q] - dvalue(L, i)*dvalue(U, i)
            C[q] = v
            peak = growth(peak, v)
        end
    elseif ld
        @inbounds for j in 1:size(C, 2), i in 1:size(C, 1)
            v = C[i, j] - dvalue(L, i)*U[i, j]
            C[i, j] = v
            peak = growth(peak, v)
        end
    elseif ud
        @inbounds for j in 1:size(C, 2), i in 1:size(C, 1)
            v = C[i, j] - L[i, j]*dvalue(U, j)
            C[i, j] = v
            peak = growth(peak, v)
        end
    elseif S != 0
        @inbounds for j in 1:S, i in 1:S
            v = zero(eltype(C))
            for k in 1:S
                v += L[i, k]*U[k, j]
            end
            v = C[i, j] - v
            C[i, j] = v
            peak = growth(peak, v)
        end
    else
        densesubtract!(C, L, U, false, small)
        peak = observe(peak, C, false)
    end
    return peak
end
# `C -= op(A) B` of dense blocks, by the small dense kernels where complex
# factors take them, else BLAS
@inline function densesubtract!(C, A, B, transposed, small::SmallKernelWork)
    if eltype(C) <: Complex && smallkernels(small)
        JC.smallmul!(C, A, B, transposed, small.kernels)
    else
        BLAS.gemm!(transposed ? 'T' : 'N', 'N', -one(eltype(C)), A, B, one(eltype(C)), C)
    end
    return C
end

include("modeblocks.jl")

function refactor!(F::Factors, A::SparseMatrixCSC)
    loadmatrix!(F, A)
    F.unsuited = unsuited(F, F.source)
    return finishfactor!(F)
end
# the factors' blocks set to the values of `A`, its rows scaled by their
# largest entry, before an elimination
function loadmatrix!(F::Factors{T}, A::SparseMatrixCSC) where T
    source = F.source
    mapping = source.mapping
    size(A, 1) == F.symbolic.n && A.colptr == mapping.colptr &&
        A.rowval == mapping.rowval ||
        throw(ArgumentError("pattern changed"))
    if source.ownvalues
        source.A === A || copyto!(nonzeros(source.A), nonzeros(A))
    else
        source.A = A
    end
    F.fallback = nothing
    F.checkvalid = false
    F.peak = 1.0
    F.unsuited = false
    rowmaxima!(F, A, source)
    inverserows!(F)
    clearblocks!(F, mapping.clear)
    refill!(F, source)
    return F
end
# the largest entry of each row of `A`, the rows' scales (`rowmax`)
function rowmaxima!(F, A, source)
    fill!(F.rowmax, 0)
    vals = nonzeros(A)
    @inbounds for p in eachindex(vals)
        i = rowvals(A)[p]
        F.rowmax[i] = max(F.rowmax[i], component(vals[p]))
    end
    return F
end
# and, for factors which judge their matched pivots at the equilibrated
# values (`unsuited`), in the same pass, one over the largest modulus of
# each column and the largest entry of each row of the matrix with its
# columns divided by theirs, beside the row's largest entry; a column's
# entries are read twice in a row
function rowmaxima!(F::Factors{T}, A, source::MatrixSource) where T
    judging(F, source) && source.pivots.equilibrated || return invoke(rowmaxima!,
        Tuple{Any,Any,Any}, F, A, source)
    rows, cols = source.rowscale, source.columnscale
    fill!(rows, 0)
    vals, rv = nonzeros(A), rowvals(A)
    @inbounds for j in axes(A, 2)
        # the largest modulus from the largest square, unless that
        # overflows
        c = zero(real(T))
        for q in nzrange(A, j)
            c = max(c, abs2(vals[q]))
        end
        if isfinite(c)
            c = sqrt(c)
        else
            c = zero(real(T))
            for q in nzrange(A, j)
                c = max(c, abs(vals[q]))
            end
        end
        scale = inv(Float64(c))
        cols[1, j] = scale
        for q in nzrange(A, j)
            i = rv[q]
            e = component(vals[q])
            rows[1, i] = max(rows[1, i], e)
            rows[2, i] = max(rows[2, i], e*scale)
        end
    end
    @inbounds for i in eachindex(F.rowmax)
        F.rowmax[i] = rows[1, i]
    end
    return F
end
# whether the factors judge the pivot blocks their plan's matching chose
# at the values they load (`unsuited`): where a solve is not checked anyway
judging(F, source::MatrixSource) = !F.symbolic.checkmoved && any(source.pivots.judged)
function clearblocks!(F::Factors{T,S}, slots) where {T,S}
    @inbounds for s in slots
        S == 1 ? (F.scalars[s] = 0) : fill!(F.blocks[s], 0)
    end
    return F
end
function inverserows!(F)
    @inbounds for i in eachindex(F.rowmax)
        s = F.rowmax[i]
        F.inverserowmax[i] = iszero(s) ? NaN : reciprocal(s)
    end
    return F
end
function refill!(F::Factors{T,S}, source::MatrixSource) where {T,S}
    A = source.A
    mapping = source.mapping
    vals = nonzeros(A)
    @inbounds for k in eachindex(vals)
        i = rowvals(A)[k]
        s = F.rowmax[i]
        v = iszero(s) ? vals[k] : divide(vals[k], s, F.inverserowmax[i])
        if S == 1
            F.scalars[mapping.slots[k]] = v
        else
            F.blocks[mapping.slots[k]][mapping.destinations[k]] = v
        end
    end
    return F
end
"""
    unsuited(F::Factors, source::MatrixSource; threshold = sqrt(eps(real(T))))

Whether the row matching of the plan of `F`, made once from the values of
another matrix, no longer suits the values `F` has loaded from `source`:
whether a pivot block the matching chose (`MatchedPivots`) is
below the smallest pivot `threshold` a conservative match takes
(`matchblocks`), judged at these values as the matching judges its
candidates (`blockquality`), the matrix equilibrated as it was for the
matching (`equilibratedmatrix`). A plan made at the values of one
frequency of a sweep pivots on those blocks at all the others; where one
of them is too small on the scale of its rows at another frequency, the
matching made there would move it, and the elimination on it can leave a
solve whose backward error by row is small and whose unknowns of small
scale are inaccurate, which its factors' growth does not show, so its
solves are checked and refined against the matrix (`alwayschecked`). The
scales of the equilibration are found in the pass which finds the rows'
scales (`rowmaxima!`), and each dense pivot block is factorized as loaded,
before the elimination overwrites it. The pivots of the elimination do not
serve: the updates of the blocks before a pivot block can restore its
pivot's magnitude after the cancellation has lost its accuracy.
"""
function unsuited(F::Factors{T,S}, source::MatrixSource;
        threshold::Real = sqrt(eps(real(T)))) where {T,S}
    judging(F, source) || return false
    judged = source.pivots.judged
    # each row's multiplier, the factors' scale of the row (`rowmax`) over
    # its largest entry as the matching scaled it, and each column's, one
    # over the column's largest entry (`rowmaxima!`)
    rows, cols = source.rowscale, source.columnscale
    if source.pivots.equilibrated
        @inbounds for i in axes(rows, 2)
            rows[2, i] = F.rowmax[i]/rows[2, i]
        end
    else
        fill!(rows, 1)
        fill!(cols, 1)
    end
    p = F.symbolic
    # the scales of the rows and the columns at the positions of the factors
    rowat = AtPositions(rows, 2, p.rowperm)
    colat = AtPositions(cols, 1, p.perm)
    @inbounds for k in eachindex(p.steps)
        judged[k] || continue
        quality = pivotquality(F, source.candidate, k, rowat, colat, threshold)
        isfinite(quality) && quality >= threshold || return true
    end
    return false
end
# the quality of the pivot block of step `k` of `F` as loaded, its rows
# and its columns multiplied by `rowat` and `colat` at their positions, as
# `blockquality` takes a candidate's, with `work` the candidate of a dense
# one
function pivotquality(F::Factors{T,S}, work, k, rowat, colat, threshold) where {T,S}
    p = F.symbolic
    slot = p.steps[k].pivot
    start = blockstart(p.partition, k)
    S == 1 && return Float64(abs(F.scalars[slot])*colat[start]*rowat[start])
    B = F.blocks[slot]
    if p.diagonal[slot]
        entry = DiagonalEntries(B, p.modeblocks, rowat, colat, start)
        return blockquality((_, _) -> entry, k, k, p.partition, p.modeblocks, Unscaled(),
            true, T, nothing)
    end
    m = blockwidth(p.partition, k)
    D = view(work, 1:m, 1:m)
    @inbounds for j in 1:m
        c = colat[start + j - 1]
        for i in 1:m
            D[i, j] = B[i, j]*(c*rowat[start + i - 1])
        end
    end
    bound = dominance(D)
    return bound >= threshold ? bound : smallestpivot!(D)
end
# a scale at the factors' positions, of the row or column each holds
struct AtPositions
    scale::Matrix{Float64}
    line::Int
    perm::Vector{Int}
end
Base.@propagate_inbounds Base.getindex(a::AtPositions, i) = a.scale[a.line, a.perm[i]]
# the entries of a pivot block stored diagonal in its modes, its rows and
# columns multiplied by `rowat` and `colat` from the position `start`
struct DiagonalEntries{M,L}
    B::M
    layout::L
    rowat::AtPositions
    colat::AtPositions
    start::Int
end
(e::DiagonalEntries)(i, j) = slotentry(e.B, e.layout, i, j)*
    (e.rowat[e.start + i - 1]*e.colat[e.start + j - 1])
# the rows' scales of a candidate already scaled (`blockquality`)
struct Unscaled end
Base.getindex(::Unscaled, i) = 1.0
# the factors of a directly assembled source, a preconditioner's, keep no
# matching of other values to judge
unsuited(F::Factors, source) = false
# entry `(i, j)` of a pivot block stored diagonal in its modes
@inline slotentry(B, ::ScalarModes, i, j) = i == j ? dvalue(B, i) : zero(eltype(B))
@inline slotentry(B, l::PairedModes, i, j) = modegroup(l, i) == modegroup(l, j) ?
    tileget(B, i, j, l.first[i]) : zero(eltype(B))
# The smallest pivot magnitude of the elimination with partial pivoting of
# the square `D`, which it overwrites; zero at the first column with none.
# The pivot is the entry of the largest `|re| + |im|`, as LAPACK's, which
# `blockquality` factorizes its candidates with, takes it.
function smallestpivot!(D)
    m = size(D, 1)
    smallest = Inf
    @inbounds for j in 1:m
        p = j
        best = magnitude1(D[j, j])
        for i in j + 1:m
            a = magnitude1(D[i, j])
            a > best && (p = i; best = a)
        end
        (iszero(best) || !isfinite(best)) && return 0.0
        if p != j
            for k in j:m
                D[j, k], D[p, k] = D[p, k], D[j, k]
            end
        end
        d = D[j, j]
        smallest = min(smallest, Float64(abs(d)))
        r = inv(d)
        for i in j + 1:m
            D[i, j] *= r
        end
        for k in j + 1:m
            u = D[j, k]
            for i in j + 1:m
                D[i, k] -= D[i, j]*u
            end
        end
    end
    return smallest
end
@inline magnitude1(z) = abs(real(z)) + abs(imag(z))
# A lower bound on the pivots of the elimination of the square `D` where
# its columns are diagonally dominant: the smallest of each column's
# diagonal modulus less the moduli of its other entries, which the
# elimination of a column diagonally dominant matrix makes without an
# interchange and never reduces, each modulus bounded by `|re| + |im|`
# within a factor of `sqrt(2)`; negative where a column is not dominant.
function dominance(D)
    bound = Inf
    @inbounds for j in axes(D, 2)
        off = 0.0
        for i in axes(D, 1)
            i == j || (off += magnitude1(D[i, j]))
        end
        bound = min(bound, magnitude1(D[j, j])/sqrt(2.0) - off)
        bound < 0 && return bound
    end
    return bound
end

# Scope subnormal flushing to numeric kernels. The setting is per thread;
# BLAS workers keep their own mode. Normalization and residual checks remain
# in the caller's mode.
function flushsubnormals(f)
    previous = get_zero_subnormals()
    set_zero_subnormals(true)
    try
        return f()
    finally
        set_zero_subnormals(previous)
    end
end

# A preconditioner's factors, those of a directly assembled source, are
# solved as they are unless `check` asks for every solve to be checked: the
# Krylov iteration takes their inaccuracy, as it takes the block
# factorization's, and a singular pivot leaves the preconditioner to
# recover (`refactorize!` of the preconditioner)
preconditioner(F::Factors) = F.source isa DirectSource

# A subnormal factor can contribute a normal-sized solution component.
# Flushed factors may only use a solve that cannot take the unchecked return.
alwayschecked(F) = F.checkall ||
    (!preconditioner(F) && (F.symbolic.checkmoved || F.unsuited))

function finishfactor!(F::Factors{T}; failed::Vector{Bool} = NOSEARCH) where T
    # a row with no nonzero is singular in every precision, and its pivot
    # is not perturbed
    if F.pivotfloor > 0
        i = findfirst(iszero, F.rowmax)
        isnothing(i) || throw(SingularException(i))
    end
    try
        eliminate!(F; failed)
    catch e
        e isa SingularException || rethrow()
        preconditioner(F) && !F.checkall && rethrow()
        recover!(F)
    end
    return F
end
# the elimination of the factors as loaded, which throws a
# `SingularException` at a pivot it cannot take
function eliminate!(F::Factors{T}; failed::Vector{Bool} = NOSEARCH) where T
    F.perturbed[] = 0
    # Factors that always check may flush subnormals. Unchecked solves and
    # double precision factorizations retain the caller's arithmetic.
    if real(T) === Float32 && alwayschecked(F)
        factor!(F; flush = true, failed)
    else
        factor!(F; failed)
    end
    return F
end

@inline function schurupdate!(F::Factors{T,1}, u, peak, localmode, w) where T
    V = F.scalars
    @inbounds v = V[u.target] - V[u.lower]*V[u.upper]
    @inbounds V[u.target] = v
    return growth(peak, v)
end
@inline function schurupdate!(F::Factors, u, peak, localmode, w)
    @inbounds return withkernels(updatekernel!, F, w, F.blocks[u.target],
        F.blocks[u.lower], F.blocks[u.upper], u.ldiag, u.udiag, peak, localmode)
end
updatekernel!(C, L, U, ld, ud, peak, localmode, kern) =
    update!(C, L, U, ld, ud, kern, peak, localmode)
# The Schur updates of step `st` by worker `w`; with `parts` above one,
# only those whose target block is `part` modulo `parts`, which one worker
# of a level makes while the others make theirs
@inline function schurupdates!(F, st, peak, localmode; part::Int = 1, parts::Int = 1,
    w::Int = 1)
    p = F.symbolic
    if !isempty(st.updates)
        @inbounds for ui in st.updates
            u = p.updates[ui]
            ownedby(u.target, part, parts) || continue
            peak = schurupdate!(F, u, peak, localmode, w)
        end
    elseif !isempty(st.lower) && !isempty(st.upper)
        peak = generatedupdates!(F, st, peak, localmode, part, parts, w)
    end
    return peak
end
@inline ownedby(target, part, parts) = parts == 1 || Int(target) % parts == part - 1
@inline function targetslot(p, i, j)
    i == j && return p.steps[i].pivot
    # Search the later part of an elimination row or column, whose length
    # is bounded by the elimination width. Searching a complete factor row
    # could instead traverse an unbounded number of earlier columns.
    panels, indices, node = i < j ? (p.upper, p.steps[i].upper, j) : (p.lower,
        p.steps[j].lower, i)
    k = searchsortedfirst(view(panels, indices), Panel(node, 0, false); by = x -> x.node)
    @inbounds return panels[first(indices) + k - 1].slot
end
function generatedupdates!(F, st, peak, localmode, part, parts, w)
    p = F.symbolic
    rows = p.updaterows
    @inbounds for li in st.lower
        l = p.lower[li]
        start = Int(rows.starts[l.node])
        stop = Int(rows.starts[l.node + 1]) - 1
        firstcol = rows.columns[start]
        if rows.columns[stop] - firstcol == stop - start
            # Contiguous rows need only an offset, including dense fronts.
            offset = start - firstcol
            for ui in st.upper
                u = p.upper[ui]
                target = rows.slots[offset + u.node]
                ownedby(target, part, parts) || continue
                peak = schurupdate!(F, Update(target, l.slot, u.slot,
                    l.diagonal, u.diagonal), peak, localmode, w)
            end
        else
            for ui in st.upper
                u = p.upper[ui]
                target = targetslot(p, l.node, u.node)
                ownedby(target, part, parts) || continue
                peak = schurupdate!(F, Update(target, l.slot, u.slot,
                    l.diagonal, u.diagonal), peak, localmode, w)
            end
        end
    end
    return peak
end

# The pivot of step `k` and its panels, the reciprocal pivot kept: the
# scalar factors
@inline function pivotstep!(F::Factors{T,1}, k, peak, w::Int = 1) where T
    V = F.scalars
    st = F.symbolic.steps[k]
    @inbounds begin
        d = checkpivot(F, V[st.pivot], k)
        V[st.pivot] = d
        r = reciprocal(d)
        F.inversediagonal[1, k] = r
        peak = growth(peak, d)
        for pi in st.lower
            p = F.symbolic.lower[pi]
            v = divide(V[p.slot], d, r)
            V[p.slot] = v
            peak = growth(peak, v)
        end
    end
    return peak
end
steplayout(F::Factors{T,1}, k) where T = ScalarModes()
steplayout(F::Factors, k) = blockmode(F.symbolic.modeblocks, F.symbolic.partition, k)

# the pivot block of step `k` factorized, by its modes when it is diagonal
# in them, and its panels solved against it, by worker `w`
pivotstep!(F::Factors, k, peak, w::Int = 1) =
    withkernels(pivotstep!, F, w, F, k, peak, w)
function pivotstep!(F::Factors, k, peak, w::Int, kern)
    st = F.symbolic.steps[k]
    small = F.small[w]
    S = fixedorder(kern)
    @inbounds begin
        D = F.blocks[st.pivot]
        m = blockwidth(F.symbolic.partition, k)
        localmode = steplayout(F, k)
        R, rk = inverseblock(F.inversediagonal, F.symbolic.partition, k)
        if st.diagonal
            factormodes!(F, D, F.pivots[k], R, rk, localmode)
        elseif S != 0
            smalllu!(F, D, F.pivots[k], k, Val(S))
        elseif smallkernels(small)
            perturbzeros!(F, D, m,
                JC.smalllu!(D, F.pivots[k], small.kernels), k)
        else
            _, _, info = LAPACK.getrf!(D, F.pivots[k]; check = false)
            perturbzeros!(F, D, m, info, k)
        end
        peak = observe(peak, D, st.diagonal, localmode)
        if !st.diagonal && S != 0
            for i in 1:m
                R[i, rk] = reciprocal(dvalue(D, i))
            end
        end
        for pi in st.lower
            panel = F.symbolic.lower[pi]
            L = F.blocks[panel.slot]
            if st.diagonal
                rightmodes!(L, D, panel.diagonal, F.pivots[k], R, rk, localmode)
            else
                if S != 0
                    @inbounds for j in 1:S, i in 1:S
                        v = L[i, j]
                        for l in 1:j - 1
                            v -= L[i, l]*D[l, j]
                        end
                        L[i, j] = divide(v, D[j, j], R[j, rk])
                    end
                elseif smallkernels(small)
                    JC.smallpanelsolve!(L, D, small.kernels; upper = true)
                else
                    BLAS.trsm!('R', 'U', 'N', 'N', one(eltype(L)), D, L)
                end
                peak = observe(peak, L, false)
                if S != 0
                    @inbounds for j in S:-1:1, i in 1:S
                        v = L[i, j]
                        for l in j + 1:S
                            v -= L[i, l]*D[l, j]
                        end
                        L[i, j] = v
                    end
                elseif smallkernels(small)
                    JC.smallpanelsolve!(L, D, small.kernels; upper = false)
                else
                    BLAS.trsm!('R', 'L', 'N', 'U', one(eltype(L)), D, L)
                end
                @inbounds for j in m:-1:1
                    p = F.pivots[k][j]
                    if p != j
                        for i in 1:size(L, 1)
                            L[i, j], L[i, p] = L[i, p], L[i, j]
                        end
                    end
                end
            end
            peak = observe(peak, L, panel.diagonal, localmode)
        end
    end
    return peak
end

"""
    BLASROWS

The order of the smallest dense pivot block the structured elimination
factorizes on the session's BLAS threads rather than on a worker with one
([`factor!`](@ref)): below it a dense LU on several BLAS threads is
slower than on one.
"""
const BLASROWS = 512

"""
    factor!(F::Factors; flush = false, blasrows = BLASROWS, spawn = SPAWNWORK,
        failed = NOSEARCH)

The right-looking elimination of `F`'s node blocks, level by level of the
elimination (the plan's `levels`): each step's pivot block factorized and
its panels solved against it, then its Schur updates subtracted from the
blocks of the later nodes they reach, in the order of the steps within a
level. On several workers (the plan's `workers`, at most the session's
threads), as the device eliminates its levels
([`eliminationtime`](@ref)): a level's dense pivot blocks of `blasrows`
rows or more factorize one after another on the session's BLAS threads,
its other pivots and their panels on the workers with one BLAS thread
each, in runs of steps which shrink as the level's steps run out, and its
Schur updates in runs of the blocks they land in, each block's updates on
one worker, where its steps read their updates from the plan, and
otherwise, a level with a step which generates them, by the block they
land in modulo the workers where they number at least the workers. A
phase, pivots or updates, goes to the workers only where they take less
time for it with the fixed cost `spawn` a worker of handing it to them
([`phasetime`](@ref)); the others run on the calling task, so a run of
levels of one step or of little work runs there as one loop, with no task
and no allocation. Every
block takes its updates in the order of the steps within a level whatever
the number of workers, so the factors are the same. The session's BLAS
threads are set to one for each run of levels without a large pivot
block, once. With `flush`, subnormals are flushed on the thread which
runs each phase, a worker's or the calling task's (`flushing`), and the
calling thread waits for the workers in its own mode (`callermode`): the
mode is the thread's, and the tasks it runs while it waits keep their
arithmetic.

With `failed`, a record of every step, the elimination searches for the
steps whose pivot blocks fail: a failed step is marked in it, its Schur
updates are skipped and the elimination goes on, and it throws for the
first failed step at its end ([`failedsteps!`](@ref
JosephsonCircuits.StructuredLU.failedsteps!)). The default, an empty
record, throws at the first.
"""
function factor!(F::Factors; flush::Bool = false, blasrows::Integer = BLASROWS,
        spawn::Real = SPAWNWORK, failed::Vector{Bool} = NOSEARCH)
    p = F.symbolic
    peak = reinterpret(UInt64, 1.0)
    nw = clamp(min(p.workers, Threads.nthreads()), 1, max(length(p.steps), 1))
    caller = get_zero_subnormals()
    if nw == 1
        peak = flushing(serialfactor!, flush, F, peak, failed)
        F.peak = peakvalue(peak)
        return failedthrow(F, failed)
    end
    i = 1
    while i <= length(p.levels)
        # the large pivots of a level on the session's BLAS threads, then the
        # rest of it and of every level after it without a large pivot with
        # one BLAS thread
        for k in p.levels[i]
            largepivot(p, k, blasrows) &&
                (peak = flushing(searchpivot!, flush, F, k, peak, 1, failed))
        end
        j = i + 1
        while j <= length(p.levels) && !any(k -> largepivot(p, k, blasrows), p.levels[j])
            j += 1
        end
        ls = i:j - 1
        peak = max(peak, withoneblasthread(() -> flushing(levelsteps!, flush, F, ls,
            nw, flush, caller, blasrows, spawn, failed)))
        i = j
    end
    F.peak = peakvalue(peak)
    return failedthrow(F, failed)
end
# the record of the steps which no elimination searches (`factor!`)
const NOSEARCH = Bool[]
# whether step `k` failed in a searching elimination
@inline skipped(failed, k) = !isempty(failed) && @inbounds failed[k]
# The pivot of step `k` by worker `w`, as `pivotstep!`: in a searching
# elimination (`failed` not empty) a pivot block which fails marks its
# step and leaves the peak as it was
@inline function searchpivot!(F, k, peak, w, failed)
    isempty(failed) && return pivotstep!(F, k, peak, w)
    try
        return pivotstep!(F, k, peak, w)
    catch e
        e isa SingularException || rethrow()
        @inbounds failed[k] = true
        return peak
    end
end
# the factors, or the exception of the first step a searching elimination
# marked failed
function failedthrow(F, failed)
    k = findfirst(failed)
    isnothing(k) || throw(SingularException(k))
    return F
end
# whether step `k`'s pivot block is dense with `blasrows` rows or more, which
# `factor!` factorizes on the session's BLAS threads
@inline largepivot(p, k, blasrows) =
    !p.steps[k].diagonal && blockwidth(p.partition, k) >= blasrows
# a step factorized and its updates made, on the calling task, the updates
# of a step a searching elimination marked failed skipped (`factor!`)
@inline function serialstep!(F, k, peak, failed)
    peak = searchpivot!(F, k, peak, 1, failed)
    skipped(failed, k) && return peak
    return schurupdates!(F, F.symbolic.steps[k], peak, steplayout(F, k))
end
"""
    failedsteps!(F::Factors)

The steps whose pivot blocks fail in an elimination of `F`, in their
order, which skips the Schur updates of each failed step and goes on
([`factor!`](@ref JosephsonCircuits.StructuredLU.factor!) with a record
of the failed steps, flushing subnormals where the factors' elimination
does, as the factorization of a direct source runs before a delay). The updates of a step reach only the blocks after it, and a
failed step's blocks are read by its own updates alone, so every other
block takes the updates it takes in the order with the failed blocks
moved to its end ([`delay!`](@ref JosephsonCircuits.StructuredLU.delay!)),
which keeps the order of the others: its pivots are theirs, up to the
storage of a block which only the failed blocks' fill made dense, and one
elimination finds every block which fails in that order before the
delayed ones. The factors are left incomplete where a step fails, and
are those of the elimination of `F` where none does.
"""
function failedsteps!(F::Factors)
    failed = zeros(Bool, length(F.symbolic.steps))
    try
        eliminate!(F; failed)
    catch e
        e isa SingularException || rethrow()
    end
    return findall(failed)
end
# every step of a plan of one worker on the calling task
function serialfactor!(F, peak, failed = NOSEARCH)
    for level in F.symbolic.levels, k in level
        peak = serialstep!(F, k, peak, failed)
    end
    return peak
end
# The levels `ls` on `nw` workers, their large pivots factorized already:
# each level's pivots, then its updates, each phase on the workers where
# they take less time for it with the cost `spawn` of handing it to them,
# and otherwise on the calling task. On the workers, each takes runs of
# the level's steps, or of the blocks its updates land in where its steps
# read them (the plan's `levelblocks`), from a shared counter (`nextrun!`);
# the updates of a level which generates them are shared by their block's
# index modulo the workers, each worker going through all of them.
function levelsteps!(F, ls, nw, flush, caller, blasrows, spawn, failed = NOSEARCH)
    p = F.symbolic
    one64 = reinterpret(UInt64, 1.0)
    peak = one64
    for l in ls
        level = p.levels[l]
        work, largest, n = pivotphase(p, level, blasrows)
        if n > 1 && last(phasetime(work, largest, nw; spawn))
            nextstep = Threads.Atomic{Int}(1)
            pivots = callermode(JC.runqueue, flush, caller, (w, _, _) -> flushing(flush) do
                q = one64
                while true
                    r = nextrun!(nextstep, length(level), nw)
                    isempty(r) && return q
                    for i in r
                        k = level[i]
                        largepivot(F.symbolic, k, blasrows) ||
                            (q = searchpivot!(F, k, q, w, failed))
                    end
                end
            end, 1:nw, nw)
            peak = max(peak, maximum(pivots)::UInt64)
        else
            for k in level
                largepivot(p, k, blasrows) || (peak = searchpivot!(F, k, peak, 1, failed))
            end
        end
        blocks = p.levelblocks[l]
        work, largest, n = updatephase(p, l)
        if length(blocks) > 1 && last(phasetime(work, largest, nw; spawn))
            nextblock = Threads.Atomic{Int}(1)
            updates = callermode(JC.runqueue, flush, caller, (w, _, _) -> flushing(flush) do
                q = one64
                while true
                    r = nextrun!(nextblock, length(blocks), nw)
                    isempty(r) && return q
                    s = F.symbolic
                    for t in blocks[r], i in s.targetstarts[t]:s.targetstarts[t + 1] - 1
                        ui, k = s.targetupdates[i]
                        skipped(failed, k) && continue
                        q = schurupdate!(F, s.updates[ui], q, steplayout(F, k), w)
                    end
                end
            end, 1:nw, nw)
            peak = max(peak, maximum(updates)::UInt64)
        elseif isempty(blocks) && n >= nw && last(phasetime(work, largest, nw; spawn))
            updates = callermode(JC.runqueue, flush, caller, (w, _, part) -> flushing(flush) do
                q = one64
                for k in level
                    skipped(failed, k) && continue
                    q = schurupdates!(F, F.symbolic.steps[k], q, steplayout(F, k); part,
                        parts = nw, w)
                end
                q
            end, 1:nw, nw)
            peak = max(peak, maximum(updates)::UInt64)
        else
            for k in level
                skipped(failed, k) && continue
                peak = schurupdates!(F, p.steps[k], peak, steplayout(F, k))
            end
        end
    end
    return peak
end
# The next run of `n` items for one of `nw` workers, those from the shared
# counter `next` on: half the items left over the workers, at least one,
# or none once they are taken. The runs shrink as the items run out, so a
# worker which falls behind holds back the others no more than one short
# run, and they number about `2nw` log(`n`/`nw`) rather than `n`
# (factoring, Hummel, Schonberg and Flynn, Commun. ACM 35, 90 (1992)).
@inline function nextrun!(next::Threads.Atomic{Int}, n::Int, nw::Int)
    while true
        i = next[]
        i > n && return 1:0
        stop = i + cld(n - i + 1, 2nw) - 1
        Threads.atomic_cas!(next, i, stop + 1) == i && return i:stop
    end
end
# the work of the pivots of `level` the workers factorize, those below
# `blasrows` rows, its largest step's, and their number
function pivotphase(p, level, blasrows)
    work = 0.0; largest = 0.0; n = 0
    for k in level
        largepivot(p, k, blasrows) && continue
        work += p.pivotwork[k]; largest = max(largest, p.pivotwork[k]); n += 1
    end
    return work, largest, n
end
# the work of the Schur updates of level `l`, the least the workers take
# for it, its largest target's where its steps read their updates and its
# largest update's where one generates them, and the number of updates
function updatephase(p, l)
    work = 0.0; largest = 0.0; n = 0; reads = true
    for k in p.levels[l]
        work += p.updatework[k]; largest = max(largest, p.largestupdate[k])
        n += p.nupdates[k]; reads &= !generated(p.steps[k])
    end
    return work, reads ? p.largesttarget[l] : largest, n
end
withoneblasthread(f) = JC.withoneblasthread(f)
# `f(args...)` with subnormals flushed when `flush` is set, on the thread
# which runs it and for the call alone: the mode is the thread's, and a task
# which waits for others with it set leaves it to whichever task the thread
# runs meanwhile
@inline flushing(f, flush::Bool, args...) = flush ?
    flushsubnormals(() -> f(args...)) : f(args...)
# `f(args...)`, a wait for the workers, with the calling thread in its own
# mode `caller` while the factorization flushes subnormals (`flush`)
@inline function callermode(f, flush::Bool, caller::Bool, args...)
    flush || return f(args...)
    set_zero_subnormals(caller)
    try
        return f(args...)
    finally
        set_zero_subnormals(true)
    end
end

@inline function blocksubtract!(Y, M, X, diagonal, transposed, small)
    S = fixedorder(small)
    if diagonal
        @inbounds for j in 1:size(X, 2), i in 1:(S == 0 ? size(X, 1) : S)
            Y[i, j] -= dvalue(M, i)*X[i, j]
        end
    elseif S != 0
        smallsubtract!(Y, M, X, transposed, small)
    else
        densesubtract!(Y, M, X, transposed, small)
    end
end
@inline function panelupdate!(W, destination, source, F::Factors{T,S}, slot, diagonal,
    transposed) where {T,S}
    @inbounds if S == 1
        v = F.scalars[slot]
        for j in 1:size(W, 2)
            W[1, j, destination] -= v*W[1, j, source]
        end
    else
        withkernels(subtractkernel!, F, 1,
            workpanel(W, F.symbolic.partition, destination), F.blocks[slot],
            workpanel(W, F.symbolic.partition, source), diagonal, transposed,
            blockmode(F.symbolic.modeblocks, F.symbolic.partition, destination))
    end
    return nothing
end
@inline function pivotsolve!(X, F::Factors{T,S}, k, transposed) where {T,S}
    if S == 1
        @inbounds for j in 1:size(X, 2)
            X[1, j] = divide(X[1, j], F.scalars[F.symbolic.steps[k].pivot],
                F.inversediagonal[1, k])
        end
        return X
    end
    st = F.symbolic.steps[k]
    D = F.blocks[st.pivot]
    R, rk = inverseblock(F.inversediagonal, F.symbolic.partition, k)
    if st.diagonal
        solvemodes!(X, D, F.pivots[k], R, rk, transposed,
            blockmode(F.symbolic.modeblocks, F.symbolic.partition, k))
    else
        withkernels(pivotsolve!, F, 1, X, D, F.pivots[k], R, rk, transposed)
    end
    return X
end
# the updates of the panel of step `k` by the couplings `panels[range]`
@inline function panelupdates!(F::Factors, panels::Vector{Panel}, range, k, transposed)
    @inbounds for pi in range
        p = panels[pi]
        panelupdate!(F.work, k, p.node, F, p.slot, p.diagonal, transposed)
    end
    return nothing
end
# The substitutions of `rawsolve!` on the work of the factors, which holds
# the right-hand side by steps and is left holding the solution: they read
# the factors alone, so they compile once for them, whatever the arrays of
# the solve.
function substitute!(F::Factors)
    N = length(F.symbolic.steps)
    @inbounds for k in 1:N
        panelupdates!(F, F.symbolic.forwardlower,
            F.symbolic.lowerstart[k]:F.symbolic.lowerstart[k + 1] - 1, k, false)
    end
    @inbounds for k in N:-1:1
        panelupdates!(F, F.symbolic.upper, F.symbolic.steps[k].upper, k, false)
        pivotsolve!(workpanel(F.work, F.symbolic.partition, k), F, k, false)
    end
    return nothing
end
# and those of the transposed solve
function transposedsubstitute!(F::Factors)
    N = length(F.symbolic.steps)
    @inbounds for k in 1:N
        panelupdates!(F, F.symbolic.forwardupper,
            F.symbolic.upperstart[k]:F.symbolic.upperstart[k + 1] - 1, k, true)
        pivotsolve!(workpanel(F.work, F.symbolic.partition, k), F, k, true)
    end
    @inbounds for k in N:-1:1
        panelupdates!(F, F.symbolic.lower, F.symbolic.steps[k].lower, k, true)
    end
    return nothing
end
@inline subtractkernel!(Y, M, X, diagonal, transposed, localmode, kern) =
    blocksubtract!(Y, M, X, diagonal, transposed, kern, localmode)
@inline pivotsolve!(X, D, piv, R, rk, transposed, kern::Val) =
    smallsolve!(X, D, piv, R, rk, transposed, kern)
@inline function pivotsolve!(X, D, piv, R, rk, transposed, small::SmallKernelWork)
    if smallkernels(small)
        pivotedsolve!(X, D, piv, transposed, small)
    else
        LAPACK.getrs!(transposed ? 'T' : 'N', D, piv, X)
    end
end
# `getrs!` without LAPACK: the row interchanges of `piv` applied to `X`
# around the substitutions, `splitlusolve!`'s for complex blocks of at
# least `SPLITSOLVECOLUMNS` columns and `smalltrisolve!`'s for real ones
# and narrower complex ones, before them, or after them in reverse when
# `transposed`
function pivotedsolve!(X, D, piv, transposed, small::SmallKernelWork)
    transposed || rowinterchanges!(X, piv, 1:length(piv))
    if eltype(D) <: Real || size(X, 2) < JC.SPLITSOLVECOLUMNS
        JC.smalltrisolve!(X, D, transposed)
    else
        JC.splitlusolve!(X, X, D, transposed, small.planes)
    end
    transposed && rowinterchanges!(X, piv, length(piv):-1:1)
    return X
end
function rowinterchanges!(X, piv, order)
    @inbounds for i in order
        p = piv[i]
        p == i && continue
        for j in axes(X, 2)
            X[i, j], X[p, j] = X[p, j], X[i, j]
        end
    end
    return X
end

# For scalar blocks and up to four RHS, hold the current row in registers.
# The generated code only unrolls this bounded RHS dimension; elimination
# order, factor storage, scaling and numerical recovery remain shared.
@generated function scalarsolve!(X, F::Factors{T,1}, B, ::Val{R}, ::Val{TR}) where {T,R,TR}
    xs = [Symbol(:x, j) for j in 1:R]
    gather = [:($(xs[j]) = $(TR ? :(B[p, $j]) : :(divide(B[p, $j], F.rowmax[p],
        F.inverserowmax[p])))) for j in 1:R]
    update = [:($(xs[j]) -= v*W[1, $j, q.node]) for j in 1:R]
    pivot = [:($(xs[j]) = divide($(xs[j]), d, r)) for j in 1:R]
    store = [:(W[1, $j, k] = $(xs[j])) for j in 1:R]
    load = [:($(xs[j]) = W[1, $j, k]) for j in 1:R]
    scatter = [:(X[p, $j] = $(TR ? :(divide($(xs[j]), F.rowmax[p],
        F.inverserowmax[p])) : xs[j])) for j in 1:R]
    starts = TR ? :(F.symbolic.upperstart) : :(F.symbolic.lowerstart)
    panels = TR ? :(F.symbolic.forwardupper) : :(F.symbolic.forwardlower)
    backwards = TR ? :(st.lower) : :(st.upper)
    backpanels = TR ? :(F.symbolic.lower) : :(F.symbolic.upper)
    forwardpivot = TR ? quote
        d = F.scalars[F.symbolic.steps[k].pivot]
        r = F.inversediagonal[1, k]
        $(pivot...)
    end : nothing
    backwardpivot = TR ? nothing : quote
        d = F.scalars[st.pivot]
        r = F.inversediagonal[1, k]
        $(pivot...)
    end
    return quote
        W = F.work
        N = length(F.symbolic.steps)
        starts = $starts
        panels = $panels
        backpanels = $backpanels
        @inbounds for k in 1:N
            p = $(TR ? :(F.symbolic.perm[k]) : :(F.symbolic.rowperm[k]))
            $(gather...)
            for pi in starts[k]:starts[k + 1] - 1
                q = panels[pi]
                v = F.scalars[q.slot]
                $(update...)
            end
            $forwardpivot
            $(store...)
        end
        @inbounds for k in N:-1:1
            st = F.symbolic.steps[k]
            p = $(TR ? :(F.symbolic.rowperm[k]) : :(F.symbolic.perm[k]))
            $(load...)
            for pi in $backwards
                q = backpanels[pi]
                v = F.scalars[q.slot]
                $(update...)
            end
            $backwardpivot
            $(store...)
            $(scatter...)
        end
        X
    end
end

"""
    rawsolve!(X, F, B; transposed=false)

Full normal or nonconjugating-transpose solve with the scaled factors.
"""
function rawsolve!(X, F::Factors{T,S}, B; transposed = false) where {T,S}
    size(B, 1) == F.symbolic.n && size(X) == size(B) ||
        throw(DimensionMismatch("incompatible right-hand side or output"))
    nrhs = size(B, 2)
    size(F.work, 2) == nrhs || (F.work = zeros(T, workshape(F.symbolic.partition, nrhs)))
    S == 1 && 1 <= nrhs <= 4 && return scalarsolve!(X, F, B, Val(nrhs), Val(transposed))
    (; perm, rowperm) = F.symbolic
    (; rowmax, inverserowmax) = F
    # the transposed substitutions, which adjoint solves make, behind a
    # barrier: the solves of a preconditioner do not compile them
    if transposed
        gatherwork!(F.work, perm, B, nothing, nothing)
        Base.inferencebarrier(transposedsubstitute!)(F)
        scatterwork!(X, F.work, rowperm, rowmax, inverserowmax)
    else
        gatherwork!(F.work, rowperm, B, rowmax, inverserowmax)
        substitute!(F)
        scatterwork!(X, F.work, perm, nothing, nothing)
    end
    return X
end
# The rows `rows` of `B` in the work `W`, whose dimensions are the rows of a
# block, the columns of the right-hand side and the blocks, and the work back
# in the rows of `X`, each divided by its scale `d`, of reciprocal `r`, or as
# it is where they are `nothing`. A single column is one block.
workblocks(W) = size(W, 2) == 1 ? (length(W), 1, 1) : size(W)
function gatherwork!(W, rows, B, d, r)
    m, columns, blocks = workblocks(W)
    @inbounds for k in 1:blocks, j in 1:columns
        row, at = (k - 1)*m, ((k - 1)*columns + j - 1)*m
        for i in 1:m
            q = rows[row + i]
            W[at + i] = scaled(B[q, j], d, r, q)
        end
    end
    return W
end
function scatterwork!(X, W, rows, d, r)
    m, columns, blocks = workblocks(W)
    @inbounds for k in 1:blocks, j in 1:columns
        row, at = (k - 1)*m, ((k - 1)*columns + j - 1)*m
        for i in 1:m
            q = rows[row + i]
            X[q, j] = scaled(W[at + i], d, r, q)
        end
    end
    return X
end
@inline scaled(v, ::Nothing, ::Nothing, q) = v
Base.@propagate_inbounds scaled(v, d, r, q) = divide(v, d[q], r[q])

asmatrix(X::AbstractVector) = reshape(X, :, 1)
asmatrix(X::AbstractMatrix) = X
# Real magnitudes are exact in the input precision. Complex component sums
# must be formed in the check precision to avoid premature overflow.
checkmagnitude(::Type{T}, z) where T = JC.magnitude(T(z))
checkmagnitude(::Type{T}, z::Real) where T = JC.magnitude(z)

# The check's storage is allocated at the first checked solve, that of a
# refinement at its first correction. A refactor invalidates the operator
# data, but keeps check and refinement buffers.
# Single precision solutions are checked and refined against a double
# precision residual: a working-precision residual cannot resolve errors below
# its own rounding, which limits fixed-precision refinement.
checkprecision(::Type{T}) where T = T
checkprecision(::Type{Float32}) = Float64
checkprecision(::Type{ComplexF32}) = ComplexF64

# A sparse matrix's check reads its values, their magnitudes taken as they
# are read; directly assembled sources can retain compact input blocks and
# postpone sparse storage until recovery.
checkoperator(F::Factors) = checkoperator(F.source)
checkoperator(source::MatrixSource) = originalmatrix(source)
# The entries by rows depend on the pattern alone, which the factors keep.
checkdata(A::SparseMatrixCSC, T) = JC.RowEntries(A)
refreshcheckdata!(rows::JC.RowEntries, A::SparseMatrixCSC, T) = rows
function checkworkspace(F::Factors{T}, X, B) where T
    A = checkoperator(F)
    Tc = checkprecision(promote_type(eltype(A), eltype(X), eltype(B)))
    dims = (size(X, 1), size(X, 2))
    # a solve in another precision than the factors' own, a complex
    # right-hand side of real factors, takes buffers of its own
    Tc === checkprecision(T) || return CheckWorkspace(Tc, dims, checkdata(A, Tc))
    w = F.check
    if isnothing(w) || checkdims(w) != dims
        w = CheckWorkspace(Tc, dims, checkdata(A, Tc))
        F.check = w
    elseif !F.checkvalid
        w.Am = refreshcheckdata!(w.Am, A, Tc)
    end
    F.checkvalid = true
    return w
end
solutionerror!(w, A, X, B, transposed)=
    JC.componentwisebackward!(w.planes, A, w.Am, asmatrix(X), asmatrix(B), transposed)
function solutionerror!(F, X, B, transposed)
    w = checkworkspace(F, X, B)
    return solutionerror!(w, checkoperator(F), X, B, transposed)
end
# The recovery of factors with a singular block or a solve which fails its
# check: counted once, as the factorization of the frequency again,
# with a matching and a plan of its own values (`rematch!`) where that
# makes other factors, else by KLU (`klurecover!`).
function recover!(F)
    F.refinement = JC.mergerefinement(F.refinement, JC.RefinementInfo(recovered = 1))
    Base.invokelatest(rematch!, F, F.source)::Bool || klurecover!(F)
    return F
end
function klurecover!(F)
    A = originalmatrix(F)
    cache = isnothing(F.recoverycache) ?
        (F.recoverycache = JC.FactorizationCache()) : F.recoverycache
    # A fresh factorization, its pivots chosen for these values, so that the
    # recovery depends on the matrix alone: an earlier matrix's pivots can
    # grow the factors short of KLU's refactorization bound and fail the
    # check of the solve. The cache keeps the fill reducing ordering of the
    # pattern, chosen again where direct assembly materialized another, and
    # the last recovery's factors, released here: the garbage collector
    # does not see the memory KLU allocates.
    previous = cache.factorization
    cache.factorization = nothing
    isnothing(previous) || finalize(previous)
    cache.factorization = JC.freshfactorization!(cache, JC.KLUFactorization(), A)
    F.fallback = cache.factorization
    return F
end
"""
    rematch!(F::Factors, source::MatrixSource)

The recovery of the factors `F` of a matrix, a host sweep's at one
frequency or a direct solve's, by structured factors of the same values
with a matching and a plan of their own, as a device sweep factorizes a
system again ([`resolvematched!`](@ref JosephsonCircuits.resolvematched!)):
the plan a sweep makes of its first frequency
([`searchedplan`](@ref)), its row blocks matched by these values,
equilibrated, and the blocks whose pivots fail in its order at them
delayed to the end, the factors those of the search's last elimination
where it completed and `F` does not perturb its pivots. Whether it made
such factors, which then solve the system, every solve checked and
refined (`checkedsolve!`): not where the plan is that of `F`, where
the new factors meet a singular block, or for the factors of such a
plan, whose recovery is KLU's.

A search costs several eliminations of the matrix, more than the KLU
factorization that recovers a frequency where it fails, so `F` keeps what
its last search found for its later recoveries, those of the sweep's other
frequencies or of the solve's later factorizations: where it found the
plan of `F`, they are KLU's without a search; where it made another plan,
they factorize that plan at their own values where its matching suits
them ([`unsuited`](@ref JosephsonCircuits.StructuredLU.unsuited)), as
the sweep's own plan is judged at each frequency, KLU's where those
factors meet a singular block, and a new search where the matching does
not suit them. Nothing is kept beyond the factors, which a sweep makes
for each worker and a direct solve for its factorization, so a call does
not depend on the calls before it; within a sweep, the route of a
frequency depends on the recoveries of the frequencies its worker solved
before it, and its solve is held to the same check on either. A
preconditioner's factors, of a directly assembled source, are not
planned again.
"""
rematch!(F, source) = false
function rematch!(F::Factors, source::MatrixSource)
    isnothing(source.factorization) && return false
    G = F.rematched
    G === false && return false
    if !isnothing(G)
        G.searched = false
        G.pivotfloor = F.pivotfloor
        loadmatrix!(G, source.A)
        G.unsuited = unsuited(G, G.source)
        G.unsuited || return refactorrematch!(F, G)
    end
    return searchrematch!(F, source)
end
# the recovery of `F` by the factors `G` of a plan of its own, loaded and
# judged: whether their elimination meets no singular block
function refactorrematch!(F, G)
    try
        eliminate!(G)
    catch e
        e isa SingularException || rethrow()
        return false
    end
    F.fallback = G
    return true
end
# the plan search of a recovery (`rematch!`), its outcome kept in `F`
function searchrematch!(F::Factors, source::MatrixSource)
    f = source.factorization
    A = source.A
    input, layout = matrixpartition(A, f)
    # every solve of a recovery is checked, as a device checks the systems
    # it factorizes again
    q, G = Base.inferencebarrier(searchedplan)(A, input, layout, f;
        workers = F.symbolic.workers, rematch = false, checkall = true)
    plan, p = q.symbolic, F.symbolic
    if plan.rowperm == p.rowperm && plan.perm == p.perm && plan.delayedfrom == p.delayedfrom
        F.rematched = false
        return false
    end
    # the search's factors where they are those of the recovery, without a
    # perturbation of their pivots, else its workspace factorized again
    searched = !isnothing(G) && G.searched && iszero(F.pivotfloor)
    isnothing(G) && (G = workspace(q, A; ownvalues = false, rematch = false); G.checkall = true)
    F.rematched = G
    G.searched = false
    G.pivotfloor = F.pivotfloor
    searched && (F.fallback = G; return true)
    loadmatrix!(G, A)
    G.unsuited = unsuited(G, G.source)
    return refactorrematch!(F, G)
end
# a complex right-hand side through real factors: its real and imaginary
# parts side by side as the columns of one real solve
function checkedsolve!(X::AbstractMatrix{<:Complex}, F::Factors{<:Real},
    B::AbstractMatrix{<:Complex}; transposed = false)
    size(B, 1) == F.symbolic.n && size(X) == size(B) ||
        throw(DimensionMismatch("incompatible right-hand side or output"))
    n, w = size(B)
    rhs = Matrix{real(eltype(B))}(undef, n, 2w)
    y = Matrix{real(eltype(X))}(undef, n, 2w)
    @inbounds for j in 1:w, i in 1:n
        z = B[i, j]
        rhs[i, j] = real(z)
        rhs[i, j + w] = imag(z)
    end
    checkedsolve!(y, F, rhs; transposed)
    @inbounds for j in 1:w, i in 1:n
        X[i, j] = complex(y[i, j], y[i, j + w])
    end
    return X
end
function checkedsolve!(X, F, B; transposed = false)
    size(B, 1) == F.symbolic.n && size(X) == size(B) ||
        throw(DimensionMismatch("incompatible right-hand side or output"))
    saved = Base.mightalias(X, B) ? copy(B) : B
    # the checked solve by `S` of the matrix of `F`, which the factors of
    # the recovery's own plan (`rematch!`) and KLU's factorize too, on the
    # workspace of `F`
    refined(S) = refinedsolve!(X, S, checkoperator(F), saved,
        checkworkspace(F, X, saved), transposed)
    tolerance = acceptance(X)
    # a solve is counted as checked once, through whichever factors
    checked = false
    if F.fallback === nothing
        rawsolve!(X, F, saved; transposed)
        unchecked(F, X) && return X
        F.refinement = JC.mergerefinement(F.refinement, JC.RefinementInfo(checked = 1))
        checked = true
        refined(F) <= tolerance && return X
        recover!(F)
    end
    # the structured factors of the recovery's own plan, and KLU's where
    # their solve fails its check, whose types are not inferred: the calls
    # on them are behind barriers
    G = F.fallback
    if G isa Factors
        Base.invokelatest(rawsolve!, X, G, saved; transposed)
        unchecked(G, X) && return X
        checked || (F.refinement = JC.mergerefinement(F.refinement,
            JC.RefinementInfo(checked = 1)))
        checked = true
        Float64(Base.invokelatest(refined, G))::Float64 <= tolerance && return X
        klurecover!(F)
    end
    checked || (F.refinement = JC.mergerefinement(F.refinement, JC.RefinementInfo(checked = 1)))
    err = Float64(Base.invokelatest(refined, F.fallback))::Float64
    err <= tolerance || throw(JC.BlockSolveError(err, tolerance, transposed, NaN))
    return X
end
# Whether the solution `X` of the factors `F` is returned without a check:
# a preconditioner's, or that of a direct solve which checks only where
# its plan asks (`alwayschecked`), when it is finite.
unchecked(F, X) = !alwayschecked(F) && (preconditioner(F) || all(isfinite, X))
# Choose each RHS scale in the coordinates the triangular solve uses.
# Row scales are Float64; the ordinary solve applies them before narrowing
# a normal RHS and after widening a transposed result.
function residualscales!(w, F, transposed)
    R = w.R
    scales = w.scales
    @inbounds for j in axes(R, 2)
        m = zero(eltype(scales))
        for i in axes(R, 1)
            r = JC.magnitude(R[i, j])
            s = F.rowmax[i]
            m = max(m, transposed || iszero(s) ? r : r/s)
        end
        scales[j] = iszero(m) ? one(m) : m
    end
    return all(isfinite, scales)
end
# the backward error a checked solve in the precision of `X` is accepted by
acceptance(X) = JC.LINEARACCEPTEPS*eps(real(eltype(X)))
# The checked solve of the matrix `A` (`checkoperator`) by the solver `S`,
# structured factors, those of a recovery's own plan, KLU's or any other
# factorization's, on the check workspace `w`: the solution is accepted
# where its componentwise backward error is within `LINEARACCEPTEPS`
# epsilons, and refined against it while each step at least halves it, at
# most `BLOCKREFINESTEPS` steps. A step which reduces the error by less
# is taken and ends the refinement; one which does not is dropped. An
# iterate that refinement leaves above the acceptance is judged, and
# refined on in the steps which remain, by the error whose rows which
# read only the rounding of zero are judged by row (`floorerror`): no
# step reduces their componentwise error, and only a solve the refinement
# could not bring to the componentwise acceptance is judged so, since a
# solve wrong in a large entry meets the bound by row on the rows which
# do not read it. The iterate is held in the check precision until
# accepted, KLU's double precision solve too: subnormal output components
# cannot in general retain a small relative residual. The correction
# buffer also holds the candidate, leaving the previous iterate intact.
# Returns the error the iterate kept was judged by, the acceptance itself
# for one within it and infinite for an output which is not finite; `X`
# is written only when it is accepted.
function refinedsolve!(X, S, A, B, w, transposed)
    tol = acceptance(X)
    X0 = firstiterate!(w, S, X, B, transposed)
    err = checkederror!(w, A, X0, B, transposed, tol)
    (err <= tol || !isfinite(err)) && return acceptediterate!(X, X0, err, tol)
    # the iterate is copied into the check precision only to be refined
    Y, Z = refinementbuffers!(w)
    X0 === Y || copyto!(Y, X0)
    # whether the planes of `w` hold the residual of the iterate kept, and
    # whether the rows which read only the rounding of zero are judged by
    # row
    current = true
    byrow = false
    for _ in 1:JC.BLOCKREFINESTEPS
        JC.planeresidual!(w.R, w.planes)
        correction!(Z, S, Y, w, transposed) || break
        newerr = checkederror!(w, A, Z, B, transposed, tol)
        byrow && !(newerr <= tol || isnan(newerr)) &&
            (newerr = JC.floorerror(w.planes, originalmatrix(A), asmatrix(B), transposed))
        current = newerr < err
        halved = newerr <= err/2
        if current
            Y, Z = Z, Y
            err = newerr
        end
        err <= tol && break
        halved && continue
        byrow && break
        # the componentwise error stalled: the iterate kept by row
        byrow = true
        current || checkederror!(w, A, Y, B, transposed, tol)
        current = true
        err = JC.floorerror(w.planes, originalmatrix(A), asmatrix(B), transposed)
        (err <= tol || !isfinite(err)) && break
    end
    return acceptediterate!(X, Y, err, tol)
end
# the iterate `Y` of error `err` written to `X` where it is accepted
function acceptediterate!(X, Y, err, tol)
    err <= tol || return err
    Y === X || copyto!(X, Y)
    return all(isfinite, X) ? err : oftype(err, Inf)
end
# The componentwise backward error of the solution `X`: `tol` itself for a
# solution within it, which takes no division, else the error, its residual
# left in the planes of `w`.
function checkederror!(w, A, X, B, transposed, tol)
    JC.checkwithin!(w.planes, A, w.Am, asmatrix(X), asmatrix(B), transposed, tol) &&
        return eltype(w.planes.scale)(tol)
    return JC.planeerror(w.planes)
end
# the first iterate: the structured factors' solution, or KLU's solve into
# the trial buffer of `w`
firstiterate!(w, ::Factors, X, B, transposed) = X
function firstiterate!(w, K, X, B, transposed)
    Y, Z = refinementbuffers!(w)
    rhs = B isa Matrix{eltype(Y)} ? B : copyto!(Z, B)
    return JC.trysolve!(Y, transposed ? transpose(K) : K, rhs)
end
# the next iterate `Z`, `Y` corrected by the solve of the residual `w.R`;
# single precision factors solve it scaled (`residualscales!`)
function correction!(Z, F::Factors{T}, Y, w, transposed) where T
    if real(T) === Float32
        residualscales!(w, F, transposed) || return false
        w.R ./= transpose(w.scales)
        rawsolve!(Z, F, w.R; transposed)
        Z .= Y .+ transpose(w.scales) .* Z
    else
        rawsolve!(Z, F, w.R; transposed)
        Z .+= Y
    end
    return true
end
function correction!(Z, K, Y, w, transposed)
    JC.trysolve!(Z, transposed ? transpose(K) : K, w.R)
    Z .+= Y
    return true
end

function JC.factorize(s::StructuredFactorization, A::SparseMatrixCSC)
    checkfactorprecision(s, A)
    # a direct Newton solve's factors, eliminated on the host's workers;
    # a sweep shares a plan of one worker (`factorizationplan`), its
    # batches being its parallelism
    F = analyze(A, s; workers = JC.blockworkers(JC.CPU()))
    F.pivotfloor = pivotfloor(s, eltype(F.inversediagonal))
    return refactor!(F, originalmatrix(F))
end
function JC.refactorize!(s::StructuredFactorization, F::Factors{T},
    A::SparseMatrixCSC) where T
    checkfactorprecision(s, A)
    isnothing(s.precision) || s.precision === real(T) ||
        throw(ArgumentError("changing structured factor precision requires a new factorization"))
    adopt = F.searched && F.checkall == checksdirectsolves(s) && iszero(pivotfloor(s, T))
    F.searched = false
    F.checkall = checksdirectsolves(s)
    F.pivotfloor = pivotfloor(s, T)
    adopt && adoptsearch!(F, A) && return F
    return refactor!(F, A)
end
"""
    adoptsearch!(F::Factors, A::SparseMatrixCSC)

Whether the factors `F`, which hold the complete elimination of their
source's matrix which their plan's search made ([`searchedplan`](@ref
JosephsonCircuits.StructuredLU.searchedplan)), are taken over as the
factorization of `A`: where `A`'s stored values are bitwise those the
search eliminated, `F` then reads `A` in place, as a factorization of it
leaves them (`loadmatrix!`). The search loads, judges and eliminates its
workspace as a factorization of the sweep's without a perturbation of
its pivots does, so the factors are those the factorization would make.
A matrix which stores the searched values themselves may have been
assembled again in place, and is factorized again.
"""
function adoptsearch!(F::Factors, A::SparseMatrixCSC)
    S = F.source.A
    size(S) == size(A) && S.colptr == A.colptr && S.rowval == A.rowval &&
        nonzeros(S) !== nonzeros(A) && isequal(nonzeros(S), nonzeros(A)) || return false
    F.source.A = A
    return true
end
JC.myldiv!(X::AbstractMatrix, F::Factors, B::AbstractMatrix) = checkedsolve!(X, F, B)
struct TransposedFactors{F}
    parent::F
end
LinearAlgebra.transpose(F::Factors) = TransposedFactors(F)
LinearAlgebra.transpose(F::TransposedFactors) = F.parent
struct AdjointFactors{F}
    parent::F
end
LinearAlgebra.adjoint(F::Factors) = AdjointFactors(F)
LinearAlgebra.adjoint(F::AdjointFactors) = F.parent
function JC.myldiv!(X::AbstractMatrix, F::AdjointFactors, B::AbstractMatrix)
    # Aᴴ x = b is the conjugate of Aᵀ conj(x) = conj(b). The lazy
    # conjugation avoids another RHS allocation; checkedsolve! preserves overlapping inputs when needed.
    checkedsolve!(X, F.parent, transpose(adjoint(B)); transposed = true)
    conj!(X)
    return X
end
function JC.myldiv!(x::AbstractVector, F::AdjointFactors, b::AbstractVector)
    JC.myldiv!(reshape(x, :, 1), F, reshape(b, :, 1))
    return x
end
JC.myldiv!(X::AbstractMatrix, F::TransposedFactors, B::AbstractMatrix) = checkedsolve!(X,
    F.parent, B; transposed = true)
# a vector solved as the one column of a matrix, so that the solves and
# their checks compile once for both
function JC.myldiv!(x::AbstractVector, F::Union{Factors,TransposedFactors},
        b::AbstractVector)
    JC.myldiv!(reshape(x, :, 1), F, reshape(b, :, 1))
    return x
end
JC.refinementrecord(F::Factors) = F.refinement
# a sweep's solve through the factors, which check their own: a solve
# which fails throws
function JC.checkedsweepsolve!(x, check, cache, F::Factors, factorization, A, b,
    transposed)
    transposed ? JC.trysolvetranspose!(x, F, b) : JC.trysolve!(x, F, b)
    return 0.0
end
JC.pumpjacobianfactorization(::StructuredFactorization) = JC.KLUFactorization()

include("structuredassembly.jl")
include("structureddevice.jl")
include("structuredsweep.jl")

function JC.factorizationplan(f::StructuredFactorization, A::SparseMatrixCSC)
    checkfactorprecision(f, A)
    matrixplan(A, f; delay = true)
end
function JC.factorizationmatrix(p::MatrixPlan, A::SparseMatrixCSC)
    size(A) == (p.symbolic.n,
        p.symbolic.n) && A.colptr == p.mapping.colptr && A.rowval == p.mapping.rowval ||
        throw(ArgumentError("pattern changed"))
    SparseMatrixCSC(size(A, 1), size(A, 2), p.mapping.colptr, p.mapping.rowval,
        copy(nonzeros(A)))
end
# the sweep's factors read the worker's matrix in place: it is assembled
# and factorized at every frequency before it is solved. The first
# workspace made takes over the factors of the plan's search
# (`searchedplan`), made as this one is.
function JC.factorizationworkspace(p::MatrixPlan, A::SparseMatrixCSC)
    F = @atomicswap p.searched.factors = nothing
    return isnothing(F) ? workspace(p, A; ownvalues = false) : F
end

# The bytes of the arrays one worker's factors of the analysis `p` hold
# (`workspace`) in the precision `T` of its matrix, with the work of a
# solve of `nrhs` right-hand sides and the workspace a check of it takes
# (`CheckWorkspace`), which a factorization allocates at the first solve it
# checks: the blocks, the pivots, the inverses of the scalar pivots, the
# row scales, the small dense kernels' work, the planes of the
# componentwise backward error, the matrix's entries by rows, the residual,
# correction and trial solution of a refinement, and the scales and the
# candidate block of the judgement of its matched pivots (`unsuited`). The
# analysis and the matrix's pattern are shared by the workers and not
# counted.
function factorbytes(p::MatrixPlan, ::Type{T}, nrhs::Integer) where T
    s = p.symbolic
    n = s.n
    values = s.m == 1 ? length(s.shapes) : sum(prod, s.shapes; init = 0)
    factors = (values + prod(inverseshape(s.partition)) +
        prod(workshape(s.partition, nrhs)))*sizeof(T) +
        n*(2sizeof(Float64) + sizeof(LinearAlgebra.BlasInt)) +
        max(s.workers, 1)*smallkernelbytes(T, smallwidth(s, T))
    Tc = checkprecision(T)
    check = n*nrhs*(5sizeof(Tc) + sizeof(real(Tc))) + nrhs*sizeof(real(Tc))
    w = maximum(k -> blockwidth(s.partition, k), eachindex(s.steps); init = 0)
    judge = 3n*sizeof(Float64) + (any(p.pivots.judged) && w > 1 ? w*w*sizeof(T) : 0)
    rows = (n + 1)*sizeof(Int) + n + 2length(p.mapping.rowval)*sizeof(Int32)
    return factors + check + rows + judge
end
# a worker's copy of the matrix shares the analysis's pattern
JC.sweepfactorbytes(::StructuredFactorization, p::MatrixPlan, A::SparseMatrixCSC,
    Nmodes::Integer, nrhs::Integer) =
    factorbytes(p, eltype(A), nrhs) + nnz(A)*sizeof(eltype(A))
# A worker's recoveries (`recover!`) hold structured factors of a plan of
# their own (`rematch!`), as large as the analysis's with its plan beside
# them, and the last recovery's KLU factors: the entries its blocks store, and
# the diagonal again
function JC.sweeprecoverybytes(::StructuredFactorization, p::MatrixPlan,
    A::SparseMatrixCSC, nrhs::Integer)
    s = p.symbolic
    entries = (s.m == 1 ? length(s.shapes) : sum(prod, s.shapes; init = 0)) + s.n
    rematched = factorbytes(p, eltype(A), nrhs) + retainedbytes(s, 256)
    return rematched + JC.kluarraybytes(A, entries*(sizeof(eltype(A)) + sizeof(Int)))
end

end


using .StructuredLU: StructuredFactorization

"""
    factorizationlayout(f::AbstractFactorization, layout; nscalar = 0,
        backend = CPU(), preconditioner = false, paired = Tuple{Int,Int}[],
        currents = Int[])

The factorization `f` configured for the solve whose layout is `layout`:
a [`StructuredFactorization`](@ref) takes its node block width and its
modes' widths from a real [`ModeLayout`](@ref), with `nscalar` scalar
blocks of explicit direct current unknowns, or its node block width from
the number of modes of a complex solve; on a device it is taken by the
pump preconditioner (`preconditioner`) of a real layout, without `check =
true`, and by the linearized sweep of a complex one, whatever `check`, and
eliminates in the nested dissection of the node graph where `f` asks for
the host's order. On the host the sweep's `check = nothing` becomes
`true`, every solve checked.
`paired` are the node blocks and the blocks of the promoted currents whose
rows a structured factorization exchanges ([`pairedcurrents`](@ref)),
`currents` those of every coupled inductor of a
linearized sweep, which its matching judges by their inductance matrix
([`StructuredLU.coupledblocks`](@ref)) where its plan needs it
([`StructuredLU.coupledmoves`](@ref)).
Any other factorization is returned as it is.
"""
factorizationlayout(f::AbstractFactorization, layout; nscalar = 0, backend = CPU(),
    preconditioner::Bool = false, paired = Tuple{Int,Int}[], currents = Int[]) = f
function factorizationlayout(f::StructuredFactorization, layout::ModeLayout;
        nscalar = 0, backend = CPU(), preconditioner::Bool = false,
        paired = f.paired, currents = f.currents)
    order = f.order
    if !(backend isa CPU)
        preconditioner && iszero(nscalar) || throw(ArgumentError(
            "StructuredFactorization runs on a device as the pump preconditioner's factorization only"))
        f.check === true && throw(ArgumentError(
            "StructuredFactorization on a device does not check the pump preconditioner's solves"))
        order === :host && (order = :dissection)
    end
    m = noderows(layout)
    f.m in (0, m) || throw(DimensionMismatch(
        "the factorization block width does not match the pump layout"))
    configured = StructuredLU.structuredfactorization(layout; nscalar, order,
        dense = f.dense, matching = f.matching, check = f.check, precision = f.precision,
        perturb = f.perturb, paired, currents)
    isnothing(f.modewidths) || f.modewidths == configured.modewidths ||
        throw(DimensionMismatch("the real mode widths do not match the pump layout"))
    isnothing(f.blocksizes) || f.blocksizes == configured.blocksizes ||
        throw(DimensionMismatch("the scalar blocks do not match the pump layout"))
    return configured
end
function factorizationlayout(f::StructuredFactorization, m::Integer;
        nscalar = 0, backend = CPU(), preconditioner::Bool = false,
        paired = f.paired, currents = f.currents)
    order = f.order
    # a device sweep refines and measures every solve whatever `check` says
    order === :host && !(backend isa CPU) && (order = :dissection)
    iszero(nscalar) || throw(ArgumentError("scalar augmentation requires a real mode layout"))
    f.m in (0, m) || throw(DimensionMismatch(
        "the factorization block width does not match the harmonic layout"))
    isnothing(f.modewidths) && isnothing(f.blocksizes) ||
        throw(ArgumentError("a complex harmonic solve does not take a real mode or DC block layout"))
    # the host sweep checks every solve unless `check = false`; a device
    # sweep refines and measures its solves itself
    check = backend isa CPU ? something(f.check, true) : nothing
    return StructuredLU.structuredfactorization(m; order, dense = f.dense,
        matching = f.matching, check, precision = f.precision,
        perturb = f.perturb, paired, currents)
end
