# The node blocks of the circuit graph: KLU's order and the nested
# dissection of the node graph, the node block entries of the real
# layout, the batched LU and the small dense kernels of the structured
# factors, and the memory budgets the preconditioners are sized by.

"""
    klunodeorder(adj::AbstractVector{<:AbstractVector{<:Integer}})

The elimination order of the circuit nodes from KLU's symbolic analysis of
the node graph: its block triangular form permutation followed by the fill
reducing ordering within the blocks. On a chain this walks the chain; on a
meshed circuit it fills less than a bandwidth reducing order and gives a
far shallower elimination tree.
"""
function klunodeorder(adj::AbstractVector{<:AbstractVector{<:Integer}})
    N = length(adj)
    N == 0 && return Int[]
    I_ = Int[]; J_ = Int[]
    for a in 1:N
        push!(I_, a); push!(J_, a)
        for b in adj[a]
            push!(I_, a); push!(J_, b)
        end
    end
    A = sparse(I_, J_, ones(length(I_)), N, N)
    K = KLU.KLUFactorization(A)
    KLU.klu_analyze!(K)
    # the column permutation, 0-based in KLU, read from the symbolic
    # analysis `K` owns, which its finalizer frees
    return GC.@preserve K unsafe_wrap(Array, K.symbolic.Q, N) .+ 1
end

"""
    nodedissection(adj::AbstractVector{<:AbstractVector{<:Integer}})

METIS's nested dissection of the node graph `adj`, or `nothing` where
CHOLMOD cannot form it.
"""
function nodedissection(adj::AbstractVector{<:AbstractVector{<:Integer}})
    N = length(adj)
    I_ = Int[]; J_ = Int[]
    for a in 1:N
        push!(I_, a); push!(J_, a)
        for b in adj[a]
            push!(I_, a); push!(J_, b)
        end
    end
    return staticdissection(sparse(I_, J_, ones(length(I_)), N, N))
end

"""
    levelprocessors(backend)

The multiprocessors of `backend`, over which a level by level elimination
spreads the work of a level: the device's on a CUDA backend (the CUDA
extension), one elsewhere.
"""
levelprocessors(backend) = 1

"""
    blockentry(T, rri, rci, ...)

The dense block entry of the natural slots `rri` and `rci` of the real
layout: the junctions' part from the Fourier coefficients and the linear
terms', the sparse assembly's value of that entry.
"""
@inline function blockentry(::Type{T}, rri, rci, Nmodes, Nfreq, ami, amc,
        pairptr, pairrow, pairjunc, paircoef, lmolj, rlinv, rlptr, phimatrix,
        lcolptr, lrowval, lnzval, gcolptr, growval, gnzval, wm, ccolptr,
        crowval, cnzval, wm2) where {T}
    @inbounds begin
        acc = realstructureentry(T, rri, rci, Nmodes, Nfreq, ami, amc,
            pairptr, pairrow, pairjunc, paircoef, lmolj, rlinv, rlptr, phimatrix)
        ci = Int(rlinv[rri]); dr = rri - Int(rlptr[ci])
        cj = Int(rlinv[rci]); dc = rci - Int(rlptr[cj])
        lin = realblockterm(sparselookup(lcolptr, lrowval, lnzval, ci, cj),
            dr, dc)
        lin += realblockterm((im * wm[cj]) *
            sparselookup(gcolptr, growval, gnzval, ci, cj), dr, dc)
        lin += realblockterm((-1 * wm2[cj]) *
            sparselookup(ccolptr, crowval, cnzval, ci, cj), dr, dc)
        return acc + T(lin)
    end
end

"""
    registerrows(backend, ::Type{T})

The order of the largest diagonal block the level elimination of
`backend` factorizes held in the registers of one block of threads, zero
for none; larger blocks are factorized by a dense LU. Defined by the CUDA
extension for real `T`.
"""
registerrows(backend, ::Type) = 0

# the rows of a panel the level elimination solves against its diagonal
# block's LU in one block of threads, which holds them in shared memory, a
# row's entries `n + 1` apart, beside a tile of the LU of `LEVELPANELTILE`
# rows and one column more, which keeps a tile's rows apart in the banks;
# and the shared memory it may take. A panel whose rows do not fit is
# solved by dense triangular solves.
const LEVELPANELROWS = 16
const LEVELPANELTILE = 32
const LEVELSHAREDBYTES = 48*1024
# the rows and columns of a tile of the level elimination's Schur updates
# and the rows of one of its forward substitution
const LEVELTILE = 64

# whether the level elimination solves the panel of a diagonal block of
# order `n` in shared memory, with `elsize` bytes an entry
levelpanels(n::Integer, elsize::Integer; panelrows::Integer = LEVELPANELROWS,
    sharedbytes::Integer = LEVELSHAREDBYTES) =
    (panelrows*(n + 1) + LEVELPANELTILE*(LEVELPANELTILE + 1))*elsize <=
    sharedbytes


"""
    HOSTBLASROWS

The order below which the BLAS threads of the session cost more than
they gain on the host: a Newton-Krylov iteration of fewer unknowns keeps
the session's BLAS threads ([`nlsolvekrylov!`](@ref)), and the real dense
blocks below it take the small dense kernels ([`REALKERNELORDER`](@ref)).
"""
const HOSTBLASROWS = 192

"""
    REALKERNELORDER

The largest order of a dense block which real structured factors
factorize and solve through the small dense kernels ([`smalllu!`](@ref),
[`smallpanelsolve!`](@ref), [`smalltrisolve!`](@ref)) rather than LAPACK
and BLAS, the complex blocks' [`SMALLKERNELORDER`](@ref) for real ones:
the blocks below [`HOSTBLASROWS`](@ref). At these orders the kernels' panel solves are two
to three times as fast as OpenBLAS's alone and beside other tasks, so a
pivot block's LU and its panels take less time than through OpenBLAS
although the kernels' LU alone is somewhat slower above a hundred rows;
below about fifty rows OpenBLAS serializes the LU and triangular solves of
several tasks. Real products keep BLAS, whose small real products do not
serialize and are faster than the kernels'.
"""
const REALKERNELORDER = HOSTBLASROWS - 1

# the largest block order the small dense kernels take in precision `T`
smallkernelorder(::Type{T}) where {T} = T <: Real ? REALKERNELORDER : SMALLKERNELORDER

# The host's solves through the LU of a dense block by `splitlusolve!`,
# which the structured factors take for their complex blocks of at most
# `SMALLKERNELORDER` rows: the multiple its passes are padded to, the width
# its updates vectorize at; the fewest columns of a complex right-hand side
# it takes, the padding width, since below it the padding multiplies the
# work (and a single column goes through BLAS's vector solve); and the
# columns of a pass, so that the planes of a pass, 2 x 32 x 96 double
# precision entries, fit a first level data cache of 48 KiB.
const SPLITSOLVEPAD = 8
const SPLITSOLVECOLUMNS = SPLITSOLVEPAD
const SPLITSOLVECHUNK = 32

"""
    splitlusolve!(y, z, D, transposed, planes)

`y = D^-1 z`, or `D^-T z` when `transposed`, for one system, by the LU
with partial pivoting `D` holds in LAPACK's layout, its row interchanges
applied by the caller: the substitutions
of BLAS's triangular solves, with the sums in another order, the unit
lower factor forward and the upper
backward (the transposed upper forward and the transposed unit lower
backward when `transposed`), dividing by each pivot (`planedivide!`). The
columns are taken `SPLITSOLVECHUNK` at a time into real and imaginary
planes, `planes[:, :, 1]` and `[:, :, 2]` (at least `SPLITSOLVECHUNK x
size(D, 1)`), a row's columns contiguous and padded with zeros to a
multiple of `SPLITSOLVEPAD`, so that each update of a row by another
is two real multiply-adds per entry over the columns, a vector operation,
where a complex triangular solve of a small block runs mostly in its
setup. Neither the block nor its factors are inverted, so
the solve is as backward stable as BLAS's.
"""
function splitlusolve!(y::AbstractMatrix, z::AbstractMatrix,
    D::AbstractMatrix, transposed::Bool, planes::AbstractArray{<:Real,3})
    n, W = size(z)
    R = view(planes, :, :, 1); I = view(planes, :, :, 2)
    for j0 in 1:SPLITSOLVECHUNK:W
        c = min(SPLITSOLVECHUNK, W - j0 + 1)
        # the pass's width, padded with zero columns
        cp = SPLITSOLVEPAD*cld(c, SPLITSOLVEPAD)
        @inbounds for i in 1:n
            for j in 1:c
                v = z[i, j0 + j - 1]
                R[j, i] = real(v); I[j, i] = imag(v)
            end
            for j in c+1:cp
                R[j, i] = 0; I[j, i] = 0
            end
        end
        if transposed
            # Uᵀ is lower triangular, then Lᵀ upper with a unit diagonal
            @inbounds for k in 1:n
                planedivide!(R, I, D[k, k], k, cp)
                for i in k+1:n
                    planeupdate!(R, I, D[k, i], i, k, cp)
                end
            end
            @inbounds for k in n:-1:1, i in 1:k-1
                planeupdate!(R, I, D[k, i], i, k, cp)
            end
        else
            @inbounds for k in 1:n, i in k+1:n
                planeupdate!(R, I, D[i, k], i, k, cp)
            end
            @inbounds for k in n:-1:1
                planedivide!(R, I, D[k, k], k, cp)
                for i in 1:k-1
                    planeupdate!(R, I, D[i, k], i, k, cp)
                end
            end
        end
        @inbounds for i in 1:n
            for j in 1:c
                y[i, j0 + j - 1] = complex(R[j, i], I[j, i])
            end
        end
    end
    return y
end

# row `i` of the planes less `a` times row `k`, over the first `c` columns
@inline function planeupdate!(R, I, a, i, k, c)
    ar = real(a); ai = imag(a)
    @inbounds @simd for j in 1:c
        xr = R[j, k]; xi = I[j, k]
        R[j, i] = muladd(-ar, xr, muladd(ai, xi, R[j, i]))
        I[j, i] = muladd(-ar, xi, muladd(-ai, xr, I[j, i]))
    end
    return nothing
end
# row `k` of the planes divided by `pivot`, as the small dense kernels
# divide a column (`planedivide!`): times its reciprocal where that is safe
# (`reciprocalrange`), the division otherwise
@inline function planedivide!(R::AbstractMatrix, I::AbstractMatrix, pivot, k, c)
    if reciprocalrange(pivot)
        planescale!(R, I, inv(pivot), k, c)
    else
        @inbounds for j in 1:c
            y = complex(R[j, k], I[j, k])/pivot
            R[j, k] = real(y)
            I[j, k] = imag(y)
        end
    end
    return nothing
end
# row `k` of the planes times `d`
@inline function planescale!(R, I, d, k, c)
    dr = real(d); di = imag(d)
    @inbounds @simd for j in 1:c
        xr = R[j, k]; xi = I[j, k]
        R[j, k] = dr*xr - di*xi
        I[j, k] = muladd(dr, xi, di*xr)
    end
    return nothing
end

"""
    blockworkers(backend)

The workers which assemble and eliminate node block factors: on the host
the Julia threads of the session, which the pump solve does not otherwise
use while it factorizes the structured factors
([`StructuredFactorization`](@ref)), and one on a device, whose kernels
are the parallelism.
"""
blockworkers(backend) = backend isa CPU ? Threads.nthreads() : 1

"""
    modeclusters(keep::AbstractMatrix{Bool})

The connected components of two or more modes of the coupling graph whose
edges are the off-diagonal `true` entries of `keep`, read symmetrically;
each as its sorted mode list.
"""
function modeclusters(keep::AbstractMatrix{Bool})
    N = size(keep, 1)
    parent = collect(1:N)
    find(i) = (while parent[i] != i; parent[i] = parent[parent[i]]; i = parent[i]; end; i)
    for j in 1:N, i in keptrows(keep, j)
        if i != j
            a = find(i); b = find(j)
            a != b && (parent[a] = b)
        end
    end
    groups = Dict{Int,Vector{Int}}()
    for i in 1:N
        push!(get!(groups, find(i), Int[]), i)
    end
    return sort!([sort!(g) for g in values(groups) if length(g) >= 2];
        by = first)
end

modeclusters(keep::AllModePairs) = keep.n < 2 ? Vector{Int}[] : [collect(1:keep.n)]

# The terms of the Josephson part of the entries of a node piece of the
# tables `t` (`rows`, the slots' decode `dr`, `wr` and `mode`, and their
# `offset` by mode): for entry `e` of the `r x r`
# piece, column major, the coefficients `sel1[e]` and `sel2[e]` it reads
# of a junction's column of real parts, imaginary parts and a zero, and the
# signs `f1[e]` and `f2[e]` it adds them with, for the difference frequency
# coupling `ami` and its conjugate partner `amc`; an absent term reads the
# zero with the sign zero. The rule of `realjosephsonentry`. The tables of
# another layout of the piece hold the `n` entries `entries(f, r)` hands to
# `f(i, j, e)`: row, column and position.
josephsontemplate(::Type{A}, t::NamedTuple, ami, amc, nfreq::Integer) where {A} =
    josephsontemplate(A, t, ami, amc, nfreq, t.rows^2) do f, r
        @inbounds for j in 1:r, i in 1:r
            f(i, j, i + (j - 1)*r)
        end
    end
function josephsontemplate(entries, ::Type{A}, t::NamedTuple, ami, amc,
    nfreq::Integer, n::Integer) where {A}
    z = Int32(2nfreq + 1)
    sel1 = fill(z, n); sel2 = fill(z, n)
    f1 = zeros(A, n); f2 = zeros(A, n)
    entries(t.rows) do i, j, e
        @inbounds begin
            dr = t.dr[i]; dc = t.dr[j]; wc = t.wr[j]
            m1 = t.mode[i]; m2 = t.mode[j]
            ind = Int(pairindex(ami, m1, m2)); indconj = Int(pairindex(amc, m1, m2))
            isre = dr == dc
            if ind != 0
                s = ind < 0 ? -one(A) : one(A)
                sel1[e] = isre ? abs(ind) : nfreq + abs(ind)
                f1[e] = isre ? one(A) : (dr == 1 ? s : -s)
            end
            if indconj != 0 && wc != 1
                s = indconj < 0 ? -one(A) : one(A)
                sel2[e] = isre ? abs(indconj) : nfreq + abs(indconj)
                f2[e] = isre ? (dr == 1 ? -one(A) : one(A)) : s
            end
        end
    end
    return sel1, f1, sel2, f2
end

"""
    BlockJacobian

The operator a node block factorization factorizes, the structured
factors' ([`StructuredFactorization`](@ref)): their source and the
Fourier coefficients of `cos(phi(t))` at the current point. Handed to
[`tryfactorize!`](@ref) in place of a sparse matrix.
"""
struct BlockJacobian{S,P}
    structure::S
    phimatrix::P
end

"""
    freememory(backend)

The free memory of `backend` in bytes: the host's for `CPU()`; on a CUDA
backend (defined by the CUDA extension) the device's, with what CUDA.jl's
memory pool holds without an array in it, which an allocation takes
first. What [`Automatic`](@ref), the host sweep's concurrent batches
([`concurrentbatches`](@ref)) and the device sweep's batch size their
choices against. On the host it is what
`hostfreememory` holds when that is positive, as a test sets it to
exercise a host with little free memory.
"""
freememory(::CPU) = hostfreememory[] > 0 ? hostfreememory[] :
    Int(Sys.free_memory())
const hostfreememory = Ref(0)
function freememory(backend)
    throw(ArgumentError(
        "the free memory of this backend is unknown; load CUDA.jl for a CUDA device."))
end

"""
    deviceidentity(backend)

What tells apart the devices of `backend`'s kind which device memory and
solver state belong to: `nothing` on the host and for a backend without
one; on a CUDA backend (defined by the CUDA extension) the current
context, which names the device. A sweep kept for the next
([`LinearizedReuse`](@ref)) is taken over only where it was built.
"""
deviceidentity(backend) = nothing

"""
    releasearray!(x)

Return the memory of the device array `x` to its backend's memory pool at
once, rather than when the collector finds the array; `x` must not be used
again. A no-op on the host; the CUDA extension frees a CUDA array.
"""
releasearray!(x) = nothing

# what a solve leaves free beyond the arrays it counts: the memory pool's
# slack, the workspaces of the factorizations and the context
const MEMORYMARGIN = 2^30
# the largest share of the free memory the margin takes
const MEMORYMARGINSHARE = 1//2

"""
    memorybudget(backend)

The bytes the factors and batches a solve sizes for itself may take on
`backend`: its free memory ([`freememory`](@ref)) less a margin for what no
count holds, the memory pool's slack, the factorizations' workspaces and
the context. The margin is `MEMORYMARGIN`, 1 GiB, or `MEMORYMARGINSHARE`,
half, of the free memory when that is less: the margin is measured for
the slack beside large factors, which a host reporting under 2 GiB free
cannot hold, and a platform which counts as free only the pages nothing
holds reports little free memory with much more to spare, so the half
keeps such a host's budget for the small solves it can run. What the
concurrent batches of a host sweep ([`concurrentbatches`](@ref)) and the
batch of the device sweep ([`devicesolutions`](@ref)) are held to, after
the arrays they size with the batch; the pump solve's preconditioner is
held to it less the Krylov basis it has still to allocate
([`pumpbudget`](@ref)), and a widening of that basis to it at the time
([`ensurecolumns!`](@ref)). These choices
degrade with the budget, to fewer batches, a smaller coupling set or a
shorter Krylov cycle; a
refusal is measured against [`memorycapacity`](@ref) instead.
"""
function memorybudget(backend)
    free = freememory(backend)
    return free - min(MEMORYMARGIN, floor(Int, MEMORYMARGINSHARE*free))
end

"""
    memorycapacity(backend)

The memory work which cannot be made smaller is refused against, in
bytes: on the host its memory as `Sys.total_memory` reports it, which a
container's limit constrains, and on a device its free memory
([`freememory`](@ref)). What a host reports as free differs between
platforms, some counting only the pages nothing holds, a small part of
what an allocation can take, so a refusal measured against it would
depend on the platform and on what else the machine was doing; what
degrades, the batches of a sweep, the coupling set of a preconditioner and
the tiles of the transient noise, follows the free memory. What a host
sweep's batch ([`concurrentbatches`](@ref)) and the untiled work of the
transient noise are refused against.
"""
memorycapacity(::CPU) = Int(Sys.total_memory())
memorycapacity(backend) = freememory(backend)

"""
    krylovbasisbytes(n, columns, ::Type{T})

The bytes of the Krylov basis and its preconditioned images
([`GMRESWorkspace`](@ref)) of `columns` columns each on vectors of `n`
entries of type `T`. A basis is born with `GMRESINITIALCOLUMNS` columns,
or the restart length plus one when that is fewer, which the pump solve
reserves when it builds its preconditioner ([`pumpbudget`](@ref)), and
each widening allocates a basis and images of the new width beside the
old ones ([`ensurecolumns!`](@ref)).
"""
krylovbasisbytes(n::Integer, columns::Integer, ::Type{T}) where {T} =
    2*columns*n*sizeof(T)

"""
    pumpbudget(backend, reserve)

The bytes the factors of the pump solve's preconditioner may take on
`backend`: its memory budget ([`memorybudget`](@ref)), the free memory
less a margin, less `reserve`, what the solve has still to allocate for
the linear solves the preconditioner serves. The system is built before
the budget is read and the Krylov basis after the preconditioner, so the
reserve is the basis at the width it is born with
([`krylovbasisbytes`](@ref)) when the preconditioner is built, and nothing
once the basis is held, its columns being out of the free memory then.
The basis grows as the iteration needs it, each widening judged against
the memory at the time ([`ensurecolumns!`](@ref)). What [`Automatic`](@ref)
on the host ([`automaticbudget`](@ref)), the escalation of a coupling set
([`escalatepreconditioner!`](@ref)) and the growth of a [`Clusters`](@ref)
request are held to; none reserves memory for a growth which has not
happened.
"""
pumpbudget(backend, reserve::Integer) =
    max(memorybudget(backend) - Int(reserve), 0)

"""
    automaticbudget(backend, reserve)

The bytes the factors [`Automatic`](@ref) sizes may take
([`resolveautomatic`](@ref)), `reserve` being what the solve has still to
allocate, its Krylov basis at the width it is born with
([`krylovbasisbytes`](@ref)). On the host it is the pump solve's budget
([`pumpbudget`](@ref)), with its margin: a host allocation beyond the
memory is not refused but kills the process when its pages are touched,
so the host's choice is an estimate of what will be allocated. On a
device it is the free memory ([`freememory`](@ref)) less `reserve`,
without the margin: the full Jacobian taken within it is an attempt,
which falls back once to [`Clusters`](@ref) when the device runs out of
memory ([`updatepreconditioner!`](@ref)).
"""
automaticbudget(backend::CPU, reserve::Integer) = pumpbudget(backend, reserve)
automaticbudget(backend, reserve::Integer) =
    max(freememory(backend) - Int(reserve), 0)

"""
    noderows(layout::ModeLayout)

The rows of the real layout `layout` a node holds, every node holding every
mode: two for each mode, its real and imaginary parts, and one for a self
conjugate mode, the direct current mode, whose imaginary part is zero. The
node block of the real Jacobian which [`fillordering`](@ref) orders the
graph of.
"""
noderows(layout::ModeLayout) = 2layout.nmodes - count(layout.isreal)

"""
    sparsefactorbytes(P::SparseMatrixCSC, ::Type{T}, ordering)

The bytes a sparse LU of the pattern `P` in precision `T` would hold,
each entry with its index, from the symbolic analysis alone: the entries
of `L` and `U` under `ordering`, the fill reducing ordering a KLU
factorization of `P` takes ([`fillordering`](@ref)), which are twice the
fill that ordering predicts, `fill` entries each with the diagonal counted
in both, or under the natural order, which bounds them, when `ordering` is
`nothing`. What escalation to a larger coupling set is budgeted against on
any backend; a device factorization orders differently, but the fill of
the same pattern is of the same size.
"""
function sparsefactorbytes(P::SparseMatrixCSC, ::Type{T},
    ordering::Union{Nothing,FillOrdering}) where {T}
    # without an ordering, which only a pattern of one column or a failure
    # of both orderings leaves, the natural order's fill bounds it
    fillcount = isnothing(ordering) ?
        first(symbolicfill(_symmetricpattern(P), 1:size(P, 1))) : ordering.fill
    return 2*fillcount*(sizeof(T) + sizeof(Int))
end
