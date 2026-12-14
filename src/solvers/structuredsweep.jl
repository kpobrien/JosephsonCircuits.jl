# The structured factorization of a device frequency sweep: one host plan
# of the sweep's matrix (its nested dissection order and its matching,
# frozen for the sweep), a batch of systems of that pattern factorized and
# solved together, a system a slice of one buffer. A level of the
# elimination is a few launches over all of its blocks and all of the
# batch's systems: its dense pivots each factorized with their lower panels
# by a warp, its pivots diagonal in their modes by a warp, and its Schur
# updates by a warp per target block, each target taking every product
# which reaches it. The substitutions run a level a launch, a warp per step,
# system and group of right-hand sides. The kernels are the CUDA
# extension's (`sweepeliminate!`, `sweepsubstitute!`).

function sweepeliminate! end
function sweepsubstitute! end

# the right-hand sides a lane of the substitutions holds
const SWEEPCOLUMNS = 4

"""
    SWEEPPIVOTEPS

The magnitude, `|re| + |im|`, of the pivot which replaces a pivot of a
device sweep's structured factors no larger than the rounding error,
`eps` of the factors' precision, or one which is not finite: `1e-8`,
cuDSS's `pivot_epsilon` in the package's settings. The systems are
equilibrated, every row's largest entry one, so both are relative to the
row. Such a pivot is an exact cancellation of the frozen pivoting, as an
ideal two-port leaves, and the replacement keeps the factors finite for
the solves' refinement and backward error check to judge; a system which
misses the check is factorized again with its own matching and its solves
refined by [`SWEEPRECOVERYSTEPS`](@ref JosephsonCircuits.SWEEPRECOVERYSTEPS)
steps. A small pivot above the rounding error is kept: replacing it would
perturb a correct factorization.
"""
const SWEEPPIVOTEPS = 1e-8
# the widest node block the sweep's narrow kernels take, a lane a row; a
# wider one takes a lane `cld(m, SWEEPROWS)` rows
const SWEEPROWS = 32

"""
    SweepSchedule

The device schedule of the structured plan of a sweep's matrix, as flat
tables of zero-based offsets into one system's slice of the buffer, row by
row (`width` words a row), level by level:
- `dense`: per dense pivot, its offset, its first position in the pivot
    origins and reciprocals, and the range of its lower panels in `densepanels`,
    the row of `dense` of each of which is in `denseowner`;
- `diagonal`: per pivot diagonal in its modes, its offset, the stride of
    its diagonal, its first position in the pivots' reciprocals, and the range of its lower panels in `diagonalpanels`,
    each an offset and a stride (zero for a dense panel);
- `targets`: per block a level updates, its offset, its stride (zero dense,
    else that of its diagonal), and the range of its products in
    `products`, each the offsets and strides of its two factors;
- for each substitution (`forward`, `backward`, and `tforward`,
    `tbackward` of the transposed system), per step its index, its pivot's
    offset and stride and the range of its terms, each the offset and
    stride of a panel and the step its vector comes from.
`dest` is the position of each stored entry of the matrix in a system's
slice, `rowperm` and `perm` the plan's permutations, zero-based.
"""
struct SweepSchedule
    m::Int
    n::Int
    N::Int
    length::Int
    dest::Vector{Int}
    rowperm::Vector{Int32}
    perm::Vector{Int32}
    dense::Vector{Int}
    densepanels::Vector{Int}
    denseowner::Vector{Int}
    diagonal::Vector{Int}
    diagonalpanels::Vector{Int}
    targets::Vector{Int}
    products::Vector{Int}
    substitutions::NTuple{4,Vector{Int}}
    terms::NTuple{4,Vector{Int}}
    # per level the ranges of rows of `dense`, `diagonal`, `targets` and of
    # the substitutions' steps, and the longest term list of a step of each
    # substitution
    levels::Vector{NTuple{4,UnitRange{Int}}}
    longest::Vector{NTuple{4,Int}}
end

# the stride of the diagonal of a slot: one held compact, `m + 1` dense
diagonalstride(p::Symbolic, slot) = p.shapes[slot][2] == 1 ? 1 : p.m + 1

"""
    sweepschedule(A::SparseMatrixCSC, input, layout, p::Symbolic)

The [`SweepSchedule`](@ref) of the structured plan `p` of a sweep's
matrix `A`, of the node blocks `input` and the mode layout `layout`, which
has node blocks of one width, diagonal in their modes one mode a row: the
elimination schedule of its blocks and the position of each of its stored
entries in a system's slice of the buffer, from the pattern of `A`.
"""
function sweepschedule(A::SparseMatrixCSC, input, layout, p::Symbolic)
    p.partition isa UniformPartition && p.modeblocks isa ScalarModes ||
        throw(ArgumentError("the sweep's structured factors take node blocks of one width, a mode a row"))
    m = p.m
    N = length(p.steps)
    offset = zeros(Int, length(p.shapes))
    at = 0
    for (s, shape) in enumerate(p.shapes)
        offset[s] = at
        at += prod(shape)
    end
    stride(slot, diagonal) = diagonal ? diagonalstride(p, slot) : 0
    # each stored entry's position: its slot's offset and its place in it
    dest = Vector{Int}(undef, nnz(A))
    foreachentryslot(A, input, layout, p) do q, slot, d
        dest[q] = offset[slot] + d - 1
    end
    dense = Int[]; densepanels = Int[]; denseowner = Int[]
    diagonal = Int[]; diagonalpanels = Int[]
    targets = Int[]; products = Int[]
    subs = ntuple(_ -> Int[], 4)
    terms = ntuple(_ -> Int[], 4)
    levels = NTuple{4,UnitRange{Int}}[]
    longest = NTuple{4,Int}[]
    rows(v, w) = length(v) ÷ w
    for level in p.levels
        d0 = rows(dense, 4) + 1
        g0 = rows(diagonal, 5) + 1
        t0 = rows(targets, 4) + 1
        s0 = rows(subs[1], 5) + 1
        for k in level
            st = p.steps[k]
            if st.diagonal
                a = rows(diagonalpanels, 2)
                for li in st.lower
                    l = p.lower[li]
                    append!(diagonalpanels, (offset[l.slot], stride(l.slot, l.diagonal)))
                end
                append!(diagonal, (offset[st.pivot], diagonalstride(p, st.pivot), (k - 1)*m, a,
                    rows(diagonalpanels, 2)))
            else
                a = length(densepanels)
                for li in st.lower
                    l = p.lower[li]
                    l.diagonal && throw(ArgumentError("a dense pivot's panel is dense"))
                    push!(densepanels, offset[l.slot])
                    push!(denseowner, rows(dense, 4))
                end
                append!(dense, (offset[st.pivot], (k - 1)*m, a, length(densepanels)))
            end
        end
        # the products of the level, by the block they reach, in the order
        # of the steps
        reach = Dict{Int,Vector{NTuple{4,Int}}}()
        order = Int[]
        for k in level
            st = p.steps[k]
            for li in st.lower, ui in st.upper
                l = p.lower[li]
                u = p.upper[ui]
                t = Int(targetslot(p, l.node, u.node))
                haskey(reach, t) || push!(order, t)
                push!(get!(reach, t, NTuple{4,Int}[]), (offset[l.slot], stride(l.slot, l.diagonal),
                    offset[u.slot], stride(u.slot, u.diagonal)))
            end
        end
        for t in order
            a = rows(products, 4)
            for x in reach[t]
                append!(products, x)
            end
            append!(targets, (offset[t], p.shapes[t][2] == 1 ? 1 : 0, a, rows(products, 4)))
        end
        # the substitutions: the forward one's terms are the lower panels of
        # each step's row, the backward one's its upper panels, and the
        # transposed system's the upper panels of its column and the lower
        # panels of its step
        most = zeros(Int, 4)
        for k in level
            st = p.steps[k]
            lists = (p.forwardlower[p.lowerstart[k]:p.lowerstart[k + 1] - 1],
                [p.upper[ui] for ui in st.upper],
                p.forwardupper[p.upperstart[k]:p.upperstart[k + 1] - 1],
                [p.lower[li] for li in st.lower])
            for (d, list) in enumerate(lists)
                most[d] = max(most[d], length(list))
                a = rows(terms[d], 3)
                for q in list
                    append!(terms[d], (offset[q.slot], stride(q.slot, q.diagonal), Int(q.node) - 1))
                end
                append!(subs[d], (k - 1, offset[st.pivot], st.diagonal ? diagonalstride(p, st.pivot) : 0,
                    a, rows(terms[d], 3)))
            end
        end
        push!(levels, (d0:rows(dense, 4), g0:rows(diagonal, 5), t0:rows(targets, 4),
            s0:rows(subs[1], 5)))
        push!(longest, Tuple(most))
    end
    return SweepSchedule(m, p.n, N, at, dest, Int32.(p.rowperm .- 1), Int32.(p.perm .- 1),
        dense, densepanels, denseowner, diagonal, diagonalpanels, targets, products, subs, terms, levels,
        longest)
end

"""
    SweepFactors

The structured factors of a batch of `nb` systems of a sweep on a device:
the schedule ([`SweepSchedule`](@ref)) and its tables there, the buffer of
every system's slots, each dense pivot's row origins and their inverse,
the reciprocal of each pivot of the factors' diagonal, the status of each
system, the first `nb` entries of `status`, the step of its first
replaced pivot or zero for none, followed by a flag per step and system
(`N` a system, nonzero where a pivot of the step was replaced), and the
work of the substitutions, a vector of `nrhs` right-hand sides a system,
in the plan's order. The kernels write a status only where they replace
a pivot.
"""
struct SweepFactors{T,V<:AbstractVector{T},I,L,W}
    schedule::SweepSchedule
    nb::Int
    nrhs::Int
    buf::V
    origin::I
    inverse::I
    reciprocal::V
    status::I
    work::W
    tables::NamedTuple
    dest::L
    rowperm::I
    perm::I
end
Base.eltype(::SweepFactors{T}) where T = T

"""
    sweepfactors(s::SweepSchedule, ::Type{T}, nb, nrhs, backend)

The [`SweepFactors`](@ref) of `nb` systems of `nrhs` right-hand sides in
the element type `T`, allocated on `backend`.
"""
function sweepfactors(s::SweepSchedule, ::Type{T}, nb::Integer, nrhs::Integer, backend) where T
    alloc(S, dims...) = KernelAbstractions.allocate(backend, S, dims...)
    d(x) = JC.tobackend(backend, x)
    tables = (dense = d(s.dense), densepanels = d(s.densepanels), denseowner = d(s.denseowner),
        diagonal = d(s.diagonal),
        diagonalpanels = d(s.diagonalpanels), targets = d(s.targets), products = d(s.products),
        substitutions = map(d, s.substitutions), terms = map(d, s.terms))
    return SweepFactors(s, Int(nb), Int(nrhs), alloc(T, s.length*nb), alloc(Int32, s.N*s.m*nb),
        alloc(Int32, s.N*s.m*nb), alloc(T, s.N*s.m*nb), alloc(Int32, (s.N + 1)*nb), alloc(T, s.n, nrhs, nb), tables, d(s.dest),
        d(s.rowperm), d(s.perm))
end

# the bytes one system of a sweep's structured factors holds
sweepsystembytes(s::SweepSchedule, ::Type{T}, nrhs::Integer) where T =
    s.length*sizeof(T) + s.N*s.m*(2sizeof(Int32) + sizeof(T)) + (s.N + 1)*sizeof(Int32) + s.n*nrhs*sizeof(T)

# the bytes a sweep's structured factors hold whatever their batch: the
# schedule's tables, the entries' slots and the permutations, as
# `sweepfactors` places them on the backend
sweeptablebytes(s::SweepSchedule) = sizeof(s.dest) + sizeof(s.rowperm) + sizeof(s.perm) +
    sizeof(s.dense) + sizeof(s.densepanels) + sizeof(s.denseowner) + sizeof(s.diagonal) +
    sizeof(s.diagonalpanels) + sizeof(s.targets) + sizeof(s.products) +
    sum(sizeof, s.substitutions) + sum(sizeof, s.terms)

# one work item per stored entry and system: its value in its slot
@kernel function sweepscatterkernel!(buf, @Const(nzval), @Const(dest), nnz, len)
    gid = @index(Global)
    @inbounds begin
        q = (gid - 1) % nnz + 1
        k = (gid - 1) ÷ nnz
        buf[Int(dest[q]) + k*len + 1] = nzval[q, k + 1]
    end
end

"""
    sweeprefactor!(F::SweepFactors, nzval)

Factorize the batch's systems, whose stored values are the columns of
`nzval` in the matrix's stored order: the slots cleared, every value
placed, and the levels eliminated in turn (`sweepeliminate!`).
The status of each system is left on the device.
"""
function sweeprefactor!(F::SweepFactors, nzval::AbstractMatrix)
    s = F.schedule
    size(nzval) == (length(s.dest), F.nb) || throw(DimensionMismatch(
        "the values are not those of the batch's systems"))
    backend = KernelAbstractions.get_backend(F.buf)
    fill!(F.buf, zero(eltype(F)))
    fill!(F.status, 0)
    JC.launch(sweepscatterkernel!(backend, 256), F.buf, nzval, F.dest, length(s.dest), s.length;
        ndrange = length(s.dest)*F.nb)
    for l in eachindex(s.levels)
        sweepeliminate!(F, l)
    end
    return F
end

"""
    sweepapply!(X, F::SweepFactors, B; transposed = false)

Solve each system of the batch, or `transposed` its transpose, for the
right-hand sides `B`, `n` by `nrhs` by `nb`, into `X`.
"""
function sweepapply!(X::AbstractArray{<:Any,3}, F::SweepFactors, B::AbstractArray{<:Any,3};
        transposed::Bool = false)
    s = F.schedule
    size(B) == size(X) == (s.n, F.nrhs, F.nb) || throw(DimensionMismatch(
        "the right-hand sides are not those of the batch's systems"))
    L = length(s.levels)
    for l in 1:L
        sweepsubstitute!(X, F, B, l, transposed ? 3 : 1)
    end
    for l in L:-1:1
        sweepsubstitute!(X, F, B, l, transposed ? 4 : 2)
    end
    return X
end
