# The sparsity structures of the Jacobians on a backend: the real pattern
# expanded from the complex one, the complex pattern of the Josephson
# couplings, their transposes, and the sparse matrix whose values live on
# the device, with its products.
#
# `deviceexpandrealpattern` expands the complex pattern into the real one in
# parallel: the number of real entries each complex index contributes is
# fixed by the layouts, so a prefix sum over those counts gives every output
# column a known place to write.

"""
    DeviceSparsePattern{Ti,V}

The sparsity structure of a sparse matrix, compressed by columns, resident on
a backend. Carries no values: it describes where the stored entries are, which
is all the device path needs of the Jacobian's structure.

The Jacobian is held transposed on a device, so this is usually the pattern of
the transpose and its columns are the Jacobian's rows.

# Fields
- `colptr`, `rowval`: the compressed columns.
- `m`, `n`: the shape of the matrix this describes, so `size(p) == (m, n)`.
"""
struct DeviceSparsePattern{Ti<:Integer,V<:AbstractVector{Ti}}
    colptr::V
    rowval::V
    m::Int
    n::Int
end

Base.size(p::DeviceSparsePattern) = (p.m, p.n)
Base.size(p::DeviceSparsePattern, d::Integer) = size(p)[d]
SparseArrays.nnz(p::DeviceSparsePattern) = length(p.rowval)

# the number of real entries one complex index contributes to each of its real
# columns: the sum of the widths of the complex indices in its list
@inline function outerwidthsumitem!(widthsum, outerptr, outerrowval, innerptr, o)
    @inbounds begin
        s = 0
        for k in outerptr[o]:outerptr[o+1]-1
            i = Int(outerrowval[k])
            s += Int(innerptr[i+1]) - Int(innerptr[i])
        end
        widthsum[o] = s
    end
    return nothing
end
@kernel function outerwidthsumkernel!(widthsum, @Const(outerptr),
        @Const(outerrowval), @Const(innerptr))
    outerwidthsumitem!(widthsum, outerptr, outerrowval, innerptr, @index(Global))
end

# one work item per real column, writing that column's run of row indices in
# ascending order
@inline function expandpatternitem!(rowval, colptr, outerinv, outerptr,
        outerrowval, innerptr, c)
    @inbounds begin
        o = Int(outerinv[c])
        p = Int(colptr[c])
        for k in outerptr[o]:outerptr[o+1]-1
            i = Int(outerrowval[k])
            i0 = Int(innerptr[i])
            for e in 0:(Int(innerptr[i+1]) - i0 - 1)
                rowval[p] = i0 + e
                p += 1
            end
        end
    end
    return nothing
end
@kernel function expandpatternkernel!(rowval, @Const(colptr), @Const(outerinv),
        @Const(outerptr), @Const(outerrowval), @Const(innerptr))
    expandpatternitem!(rowval, colptr, outerinv, outerptr, outerrowval,
        innerptr, @index(Global))
end

"""
    deviceexpandrealpattern(outerptr, outerrowval, layout::ModeLayout,
        n::Integer, backend)

Expand the structure of a square complex matrix, whose rows and columns are
both in `layout`, into the structure of its real representation, where each
complex entry becomes a block of up to two by two real entries, and return it
on `backend` as a [`DeviceSparsePattern`](@ref).

The number of real entries a complex index contributes is the same for every
one of its real columns, so the column pointer is a gather of per index counts
followed by a prefix sum, and the row indices are then one work item per
column with nothing to coordinate.
"""
function deviceexpandrealpattern(outerptr, outerrowval, layout::ModeLayout,
    n::Integer, backend)

    d = x -> tobackend(backend, convert(Vector{Int}, x))
    # a pattern built on the backend already is adopted rather than copied
    adopt = x -> x isa Vector ? d(x) : x
    douterptr, douterrowval = adopt(outerptr), adopt(outerrowval)
    dptr = d(collect(layout.ptr))
    dinv = d(collect(layout.inv))

    widthsum = KernelAbstractions.allocate(backend, Int, n)
    foreachitem!(outerwidthsumitem!, outerwidthsumkernel!, backend, n,
        widthsum, douterptr, douterrowval, dptr)

    # every real column of complex index `o` holds `widthsum[o]` entries
    rdim = layout.rdim
    wide = KernelAbstractions.allocate(backend, Int, rdim + 1)
    copyto!(view(wide, 2:rdim+1), widthsum[dinv])
    copyto!(view(wide, 1:1), [1])
    cumsum!(wide, wide)
    nz = Int(Array(view(wide, rdim+1:rdim+1))[1]) - 1

    # the index type is chosen from the count, as the host plan chooses it:
    # narrow indices halve what the assembly and the factorization read
    Ti = nz < typemax(Int32) ? Int32 : Int
    colptr = Ti === Int ? wide : convert(typeof(similar(wide, Ti)), wide)
    rowval = KernelAbstractions.allocate(backend, Ti, nz)
    foreachitem!(expandpatternitem!, expandpatternkernel!, backend, rdim,
        rowval, colptr, dinv, douterptr, douterrowval, dptr)
    return DeviceSparsePattern{Ti,typeof(rowval)}(colptr, rowval, rdim, rdim)
end

# ---------------------------------------------------------------------------
# the complex pattern, on the backend
# ---------------------------------------------------------------------------
#
# No workspace is needed to deduplicate a column's candidate rows: they
# arrive already sorted, in four
# sequences (the Josephson product `adjacency[n2] x activem1[m2]`, whose
# entries `(n1-1)*Nmodes + m1` ascend with `n1` and then `m1` when both
# factors do, and the row lists of the three linear term matrices in that
# column), so a column is a four way merge with deduplication, which needs
# four cursors and nothing else.

# the entry `p` of a sorted column `lo:hi`, or `typemax` past its end
@inline sortedentry(rowval, p, hi) = p > hi ? typemax(Int) : @inbounds Int(rowval[p])

# the merge itself, shared by the counting and the filling pass so the two
# cannot describe different patterns. `out === nothing` counts only, and the
# branch on it is resolved when the kernel is compiled. The Josephson
# product is walked by its node `ia` and its mode `im`, the modes of a node
# in turn, which is the order its entries ascend in.
@inline function mergecolumn!(out, p0, cj, Nmodes, adjptr, adjval, amptr,
        amval, lptr, lrow, gptr, grow, cptr, crow)
    @inbounds begin
        n2 = (cj - 1) ÷ Nmodes + 1
        m2 = (cj - 1) % Nmodes + 1
        a0 = Int(adjptr[n2]); na = Int(adjptr[n2+1]) - a0
        m0 = Int(amptr[m2]); nm = Int(amptr[m2+1]) - m0
        ia = nm > 0 ? 0 : na
        im = 0
        p1 = Int(lptr[cj]); h1 = Int(lptr[cj+1]) - 1
        p2 = Int(gptr[cj]); h2 = Int(gptr[cj+1]) - 1
        p3 = Int(cptr[cj]); h3 = Int(cptr[cj+1]) - 1
        count = 0
        prev = 0
        while true
            v0 = ia < na ? (Int(adjval[a0 + ia]) - 1)*Nmodes + Int(amval[m0 + im]) :
                typemax(Int)
            v1 = sortedentry(lrow, p1, h1)
            v2 = sortedentry(grow, p2, h2)
            v3 = sortedentry(crow, p3, h3)
            v = min(min(v0, v1), min(v2, v3))
            v == typemax(Int) && break
            if v0 == v
                im += 1
                im == nm && (im = 0; ia += 1)
            end
            v1 == v && (p1 += 1)
            v2 == v && (p2 += 1)
            v3 == v && (p3 += 1)
            if v != prev
                if !isnothing(out)
                    out[p0+count] = v
                end
                count += 1
                prev = v
            end
        end
        return count
    end
end

# one work item per column of the complex Jacobian: the count of its stored
# entries, from the node adjacency and the mode coupling
@inline function complexpatterncountitem!(counts, Nmodes, adjptr, adjval,
        amptr, amval, lptr, lrow, gptr, grow, cptr, crow, cj)
    @inbounds counts[cj] = mergecolumn!(nothing, 1, cj, Nmodes, adjptr, adjval,
        amptr, amval, lptr, lrow, gptr, grow, cptr, crow)
    return nothing
end
@kernel function complexpatterncountkernel!(counts, Nmodes, @Const(adjptr),
        @Const(adjval), @Const(amptr), @Const(amval), @Const(lptr),
        @Const(lrow), @Const(gptr), @Const(grow), @Const(cptr), @Const(crow))
    complexpatterncountitem!(counts, Nmodes, adjptr, adjval, amptr, amval,
        lptr, lrow, gptr, grow, cptr, crow, @index(Global))
end

# one work item per column: its row indices, in order, at the positions the
# counts reserved
@inline function complexpatternfillitem!(rowval, colptr, Nmodes, adjptr,
        adjval, amptr, amval, lptr, lrow, gptr, grow, cptr, crow, cj)
    @inbounds mergecolumn!(rowval, Int(colptr[cj]), cj, Nmodes, adjptr, adjval,
        amptr, amval, lptr, lrow, gptr, grow, cptr, crow)
    return nothing
end
@kernel function complexpatternfillkernel!(rowval, @Const(colptr), Nmodes,
        @Const(adjptr), @Const(adjval), @Const(amptr), @Const(amval),
        @Const(lptr), @Const(lrow), @Const(gptr), @Const(grow), @Const(cptr),
        @Const(crow))
    complexpatternfillitem!(rowval, colptr, Nmodes, adjptr, adjval, amptr,
        amval, lptr, lrow, gptr, grow, cptr, crow, @index(Global))
end

# a vector of vectors as a pointer and a value array
function flattenlists(::Type{Ti}, lists) where {Ti<:Integer}
    ptr = Vector{Ti}(undef, length(lists) + 1); ptr[1] = one(Ti)
    val = Ti[]
    for (i, l) in enumerate(lists)
        append!(val, l)
        ptr[i+1] = ptr[i] + length(l)
    end
    return ptr, val
end

"""
    devicecomplexjacobianpattern(n, Nmodes, adjacency, activem1,
        linearmatrices, backend)

The sparsity structure of the complex Jacobian, from the node `adjacency`, the
mode couplings `activem1` which survive the frequency grid, and the structures
of the constant linear term `linearmatrices`, built on `backend` and returned
there as a [`DeviceSparsePattern`](@ref).
"""
function devicecomplexjacobianpattern(n::Integer, Nmodes::Integer, adjacency,
    activem1, linearmatrices, backend)

    Ti = Int
    d = x -> tobackend(backend, convert(Vector{Ti}, x))
    adjptr, adjval = flattenlists(Ti, adjacency)
    amptr, amval = flattenlists(Ti, activem1)
    L, G, C = linearmatrices
    args = (d(adjptr), d(adjval), d(amptr), d(amval),
        d(SparseArrays.getcolptr(L)), d(rowvals(L)),
        d(SparseArrays.getcolptr(G)), d(rowvals(G)),
        d(SparseArrays.getcolptr(C)), d(rowvals(C)))

    # the host's items run on the calling task alone (`hostitems!`) merge
    # each column once
    backend isa CPU && (Threads.nthreads() == 1 || n <= hostlooplimit) &&
        return serialcomplexjacobianpattern(Ti, n, Nmodes, args...)
    colptr = KernelAbstractions.allocate(backend, Ti, n + 1)
    foreachitem!(complexpatterncountitem!, complexpatterncountkernel!, backend,
        n, view(colptr, 2:n+1), Int(Nmodes), args...)
    copyto!(view(colptr, 1:1), [one(Ti)])
    cumsum!(colptr, colptr)
    nz = Int(Array(view(colptr, n+1:n+1))[1]) - 1

    rowval = KernelAbstractions.allocate(backend, Ti, nz)
    foreachitem!(complexpatternfillitem!, complexpatternfillkernel!, backend, n,
        rowval, colptr, Int(Nmodes), args...)
    return DeviceSparsePattern{Ti,typeof(rowval)}(colptr, rowval, Int(n), Int(n))
end

# The columns merged once, in order, each at the end of the last, into a
# row array of their bound, the Josephson product and the three linear
# columns of each, which is cut to the entries written and its storage
# with it.
function serialcomplexjacobianpattern(::Type{Ti}, n, Nmodes, adjptr, adjval,
        amptr, amval, lptr, lrow, gptr, grow, cptr, crow) where {Ti}
    bound = 0
    @inbounds for cj in 1:n
        n2 = (cj - 1) ÷ Nmodes + 1
        m2 = (cj - 1) % Nmodes + 1
        bound += (Int(adjptr[n2+1]) - Int(adjptr[n2]))*(Int(amptr[m2+1]) - Int(amptr[m2])) +
            Int(lptr[cj+1]) - Int(lptr[cj]) + Int(gptr[cj+1]) - Int(gptr[cj]) +
            Int(cptr[cj+1]) - Int(cptr[cj])
    end
    colptr = Vector{Ti}(undef, n + 1)
    rowval = Vector{Ti}(undef, bound)
    colptr[1] = one(Ti)
    @inbounds for cj in 1:n
        colptr[cj+1] = colptr[cj] + mergecolumn!(rowval, Int(colptr[cj]), cj, Nmodes,
            adjptr, adjval, amptr, amval, lptr, lrow, gptr, grow, cptr, crow)
    end
    # the entries written, the rest of the bound given back where it is a
    # sizable part of it (`sizehint!` keeps a slack of an eighth)
    resize!(rowval, Int(colptr[n+1]) - 1)
    sizehint!(rowval, length(rowval))
    return DeviceSparsePattern{Ti,typeof(rowval)}(colptr, rowval, Int(n), Int(n))
end

"""
    transposepattern(p::DeviceSparsePattern, backend)

The transpose of a sparsity structure, on the same backend.

Compressed sparse columns of the transpose are compressed sparse rows of the
original, so this is a stable counting sort of the stored entries by their row:
[`segmentbydest!`](@ref) does exactly that, and its stability is what leaves
the column indices ascending within each row, because a column major traversal
meets them in that order.
"""
function transposepattern(p::DeviceSparsePattern{Ti}, backend) where {Ti}
    nz = nnz(p)
    colptr = KernelAbstractions.allocate(backend, Ti, p.m + 1)
    perm = KernelAbstractions.allocate(backend, Ti, nz)
    segmentbydest!(colptr, perm, p.rowval, backend)
    # the row of the transpose is the column of the original, which is the
    # column each stored entry sits in
    colof = KernelAbstractions.allocate(backend, Ti, nz)
    foreachitem!(columnofitem!, columnofkernel!, backend, p.n, colof, p.colptr)
    return DeviceSparsePattern{Ti,typeof(colof)}(colptr, colof[perm], p.n, p.m)
end

# the column each stored entry belongs to, one work item per column
@inline function columnofitem!(colof, colptr, c)
    @inbounds for k in Int(colptr[c]):Int(colptr[c+1])-1
        colof[k] = c
    end
    return nothing
end
@kernel function columnofkernel!(colof, @Const(colptr))
    columnofitem!(colof, colptr, @index(Global))
end

"""
    realjacobianstructure(Amatrixindices::AbstractMatrix, Amatrixconjindices::AbstractMatrix,
        Ljb::SparseVector, Rbnm::SparseMatrixCSC, Nmodes::Integer,
        Nbranches::Integer, invLnm, Gnm, Cnm, layout::ModeLayout,
        ::Type{T} = Float64; transposed = false, backend = CPU())

The sparsity structure `P` of the real Jacobian. The Jacobian is square, its
rows and columns both in the real representation `layout`.

`P` is a `SparseMatrixCSC` with zero values on a host and a
[`DeviceSparsePattern`](@ref) on a backend, which is what a device
factorization can be built from without a conversion. `transposed` returns the
structure of the transpose, whose stored order is the row major order of the
Jacobian.

Nothing sized by the circuit is built on the host on a backend: the complex
pattern is built and transposed there and expanded there, and the only host
inputs are the node adjacency and the active mode rows.
"""
function realjacobianstructure(Amatrixindices::AbstractMatrix,
    Amatrixconjindices::AbstractMatrix, Ljb::SparseVector, Rbnm::SparseMatrixCSC,
    Nmodes::Integer, Nbranches::Integer, invLnm, Gnm, Cnm, layout::ModeLayout,
    ::Type{T} = Float64; transposed::Bool = false,
    backend = CPU()) where {T<:Real}

    nodesandsigns = branchnodesandsigns(Rbnm, Nmodes, Nbranches)
    n = size(Rbnm, 2)
    C = devicecomplexjacobianpattern(n, Nmodes,
        jjnodeadjacency(Ljb, nodesandsigns, n ÷ Nmodes),
        activemoderows(Nmodes, Amatrixindices, Amatrixconjindices),
        (invLnm, Gnm, Cnm), backend)
    Cx = transposed ? transposepattern(C, backend) : C
    Pd = deviceexpandrealpattern(Cx.colptr, Cx.rowval, layout, n, backend)
    return backend isa CPU ?
        SparseMatrixCSC(Pd.m, Pd.n, Pd.colptr, Pd.rowval, zeros(T, nnz(Pd))) :
        Pd
end

"""
    segmentbydest!(seg, perm, dest, backend)

Group `dest` into contiguous segments by value, writing the segment pointer
into `seg` and, into `perm`, the positions of `dest` ordered by segment.

The result is a permutation rather than a copy: the caller gathers whatever
payload it has through `perm`, which keeps this independent of how many arrays
travel with the destinations.

The grouping is stable, which is what leaves the column indices of a
transposed structure ascending within each row ([`transposepattern`](@ref)).
The host does a serial counting sort, stable as it is. On a device a
histogram with an atomic cursor is not stable, so the order the positions
were emitted in is restored afterwards by sorting each segment. A segment is
a row of the structure being transposed, and the sort costs its length
times the displacement the cursor introduced, which depends on the
scheduling.
"""
function segmentbydest!(seg::AbstractVector, perm::AbstractVector,
    dest::AbstractVector, backend)

    nbins = length(seg) - 1
    length(perm) == length(dest) || throw(DimensionMismatch(
        lazy"`perm` has length $(length(perm)) but `dest` has $(length(dest))."))

    # count, then turn the counts into the segment pointer
    fill!(seg, zero(eltype(seg)))
    if backend isa CPU
        # on the host a serial counting sort, stable by construction
        @inbounds for k in eachindex(dest)
            seg[dest[k]+1] += one(eltype(seg))
        end
        exclusiveprefix!(seg)
        cursor = copy(seg)
        @inbounds for k in eachindex(dest)
            d = dest[k]
            perm[cursor[d]] = k
            cursor[d] += one(eltype(cursor))
        end
        return seg, perm
    end
    # (a dynamic call, so that a caller whose backend is not inferred keeps no
    # edge to the CPU backend's kernels)
    return Base.invokelatest(devicesegmentbydest!, seg, perm, dest, backend)
end
function devicesegmentbydest!(seg, perm, dest, backend)
    nbins = length(seg) - 1
    counthistogram!(backend)(seg, dest; ndrange = length(dest))
    KernelAbstractions.synchronize(backend)
    exclusiveprefix!(seg)

    # scatter the positions into their segments, then put each segment back
    # into the order the positions were emitted in
    cursor = copy(seg)
    scatterpositions!(backend)(perm, cursor, dest; ndrange = length(dest))
    KernelAbstractions.synchronize(backend)
    sortsegments!(backend)(perm, seg; ndrange = nbins)
    KernelAbstractions.synchronize(backend)
    return seg, perm
end

# one work item per contribution, counting into the bin one past its
# destination so that the prefix sum below lands the pointer in place
@kernel function counthistogram!(seg, @Const(dest))
    k = @index(Global)
    @inbounds Atomix.@atomic seg[dest[k]+1] += one(eltype(seg))
end

# `seg` arrives holding the count of each destination at one past it; leave
# it holding the first position of each. Runs on the host: it is serial by
# nature, but it is one pass over the stored entries and the only serial
# part of this.
function exclusiveprefix!(seg::AbstractVector)
    s = Array(seg)
    s[1] = one(eltype(s))
    @inbounds for k in 2:length(s)
        s[k] += s[k-1]
    end
    copyto!(seg, s)
    return seg
end

@kernel function scatterpositions!(perm, cursor, @Const(dest))
    k = @index(Global)
    @inbounds begin
        d = dest[k]
        # the atomic add returns the value after the increment, so the slot
        # this work item claimed is one below it
        one_ = one(eltype(cursor))
        slot = (Atomix.@atomic cursor[d] += one_) - one_
        perm[slot] = k
    end
end

# an insertion sort per segment, restoring the emission order the atomic
# cursor above scrambled; see `segmentbydest!` for its cost
@kernel function sortsegments!(perm, @Const(seg))
    q = @index(Global)
    @inbounds begin
        lo = seg[q]
        hi = seg[q+1] - 1
        for a in lo+1:hi
            v = perm[a]
            b = a - 1
            while b >= lo && perm[b] > v
                perm[b+1] = perm[b]
                b -= 1
            end
            perm[b+1] = v
        end
    end
end


"""
    DeviceValuedSparseMatrix{Tv,P,V} <: AbstractMatrix{Tv}

A sparse matrix whose *values* live on a device, in the stored order of a
compressed sparse row matrix, and whose *structure* is a
[`DeviceSparsePattern`](@ref) on the same backend.

The structure is held as the **transpose**, because the compressed columns of
the transpose are the compressed rows of this matrix: `patterntranspose` is
therefore a row pointer and a column index array already, and a device sparse
matrix can be built from it with no conversion at all. That is also the form
[`realjacobianstructure`](@ref) produces directly when asked for it with
`transposed = true`, which is why nothing here permutes anything.

Use `nonzeros` to reach the device values, and [`rowpointer`](@ref) and
[`columnindices`](@ref) to reach the structure. An entry is not read one at a
time, so a factorization which does not have a method for this type fails on
it rather than reading it element by element.

# Fields
- `patterntranspose`: the stored transpose, a [`DeviceSparsePattern`](@ref).
- `nzval`: the values on the device, in the stored order of the transpose.
"""
struct DeviceValuedSparseMatrix{Tv,P<:DeviceSparsePattern,V<:AbstractVector{Tv}} <: AbstractMatrix{Tv}
    patterntranspose::P
    nzval::V
end

"""
    rowpointer(A::DeviceValuedSparseMatrix)

The compressed sparse row pointer of `A`, which is the column pointer of the
transpose it stores.
"""
rowpointer(A::DeviceValuedSparseMatrix) = A.patterntranspose.colptr

"""
    columnindices(A::DeviceValuedSparseMatrix)

The compressed sparse row column indices of `A`, which are the row indices of
the transpose it stores.
"""
columnindices(A::DeviceValuedSparseMatrix) = A.patterntranspose.rowval

Base.size(A::DeviceValuedSparseMatrix) = reverse(size(A.patterntranspose))
Base.size(A::DeviceValuedSparseMatrix, d::Integer) = size(A)[d]
SparseArrays.nnz(A::DeviceValuedSparseMatrix) = nnz(A.patterntranspose)
SparseArrays.nonzeros(A::DeviceValuedSparseMatrix) = A.nzval

"""
    hostsparse(A::DeviceValuedSparseMatrix)
    hostsparse(A::SparseMatrixCSC)

Bring a matrix whose values live on a backend home as an ordinary
`SparseMatrixCSC`, copying both the structure and the values. A host matrix
is returned unchanged.

The structure is held as the transpose (see
[`DeviceValuedSparseMatrix`](@ref)), so this is a copy back followed by a
sparse transpose rather than a reinterpretation. Both are proportional to the
number of stored entries of the one matrix, which is why this is worth doing
for something retained once, such as the real Jacobian of a pump operating
point, and not for something produced per signal frequency, such as a
solution of the linearized system.
"""
hostsparse(A::SparseMatrixCSC) = A
function hostsparse(A::DeviceValuedSparseMatrix)
    p = A.patterntranspose
    # the stored transpose, as a host matrix, and then the matrix itself
    At = SparseMatrixCSC(p.m, p.n, convert(Vector{Int}, Array(p.colptr)),
        convert(Vector{Int}, Array(p.rowval)), Array(A.nzval))
    return SparseMatrixCSC(transpose(At))
end

# the values are on a device, so an entry is not read one at a time
function Base.getindex(A::DeviceValuedSparseMatrix, ::Integer, ::Integer)
    throw(ArgumentError("A DeviceValuedSparseMatrix holds its values on a device and is not read an entry at a time. Index the device vector returned by `nonzeros` instead."))
end

# one work item per row of the matrix, which the stored transpose makes a
# compressed column of the structure
@kernel function devicecsrmulkernel!(w, @Const(colptr), @Const(rowval),
        @Const(nzval), @Const(x))
    i = @index(Global)
    T = eltype(w)
    @inbounds begin
        acc = zero(T)
        for k in Int(colptr[i]):Int(colptr[i+1])-1
            acc += nzval[k] * x[Int(rowval[k])]
        end
        w[i] = acc
    end
end

# one work item per row and per right hand side column
@kernel function devicecsrmulmatrixkernel!(W, @Const(colptr), @Const(rowval),
        @Const(nzval), @Const(X))
    i, j = @index(Global, NTuple)
    T = eltype(W)
    @inbounds begin
        acc = zero(T)
        for k in Int(colptr[i]):Int(colptr[i+1])-1
            acc += nzval[k] * X[Int(rowval[k]), j]
        end
        W[i, j] = acc
    end
end

"""
    mul!(w::AbstractVector{<:BlasFloat}, A::DeviceValuedSparseMatrix,
        x::AbstractVector)

`w = A*x` on the backend `A`'s values live on.

`A` stores its structure as the transpose, so a compressed column of that
structure is a row of `A` and the product is a row wise contraction with no
atomics.

The destination is restricted to the element types a device backend actually
stores, which is also what keeps this from being ambiguous with the `mul!`
methods packages define for their own scalar types.
"""
function LinearAlgebra.mul!(w::AbstractVector{<:LinearAlgebra.BlasFloat},
    A::DeviceValuedSparseMatrix, x::AbstractVector)
    length(w) == size(A, 1) || throw(DimensionMismatch(
        lazy"`w` has length $(length(w)) but `A` has $(size(A,1)) rows."))
    length(x) == size(A, 2) || throw(DimensionMismatch(
        lazy"`x` has length $(length(x)) but `A` has $(size(A,2)) columns."))
    backend = KernelAbstractions.get_backend(A.nzval)
    devicecsrmulkernel!(backend, 64)(w, rowpointer(A), columnindices(A),
        A.nzval, x; ndrange = size(A, 1))
    KernelAbstractions.synchronize(backend)
    return w
end

"""
    dot(y::AbstractVector{<:BlasFloat}, A::DeviceValuedSparseMatrix,
        x::AbstractVector)

`y' * A * x`, the model slope the line search of [`nlsolve!`](@ref) needs.
"""
function LinearAlgebra.dot(y::AbstractVector{<:LinearAlgebra.BlasFloat},
    A::DeviceValuedSparseMatrix, x::AbstractVector)
    w = similar(y, size(A, 1))
    mul!(w, A, x)
    return dot(y, w)
end
