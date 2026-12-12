# The matrix `A` scaled as a device sweep's factors take its values
# (`equilibratedmatrix`), read through its scales: the stored entry `p` of
# column `j` divided by the column's scale, then by its row's, as the
# scaling divides it (`storedentry`).
struct EquilibratedMatrix{T,R,M<:SparseMatrixCSC{T}}
    A::M
    columns::Vector{R}
    rows::Vector{R}
end
Base.eltype(::Type{<:EquilibratedMatrix{T}}) where T = T
Base.size(E::EquilibratedMatrix, d...) = size(E.A, d...)
function Base.getindex(E::EquilibratedMatrix, i::Integer, j::Integer)
    A = E.A
    r = nzrange(A, j)
    k = searchsortedfirst(view(rowvals(A), r), i)
    @inbounds k <= length(r) && rowvals(A)[r[k]] == i || return zero(eltype(A))
    return @inbounds storedentry(E, r[k], j)
end
# the matrix whose pattern stores the entries of `A`, and the value of its
# stored entry `p`, of column `j`
storedpattern(A::SparseMatrixCSC) = A
storedpattern(E::EquilibratedMatrix) = E.A
@inline storedentry(A::SparseMatrixCSC, p, j) = @inbounds nonzeros(A)[p]
@inline storedentry(E::EquilibratedMatrix, p, j) =
    @inbounds (nonzeros(E.A)[p]/E.columns[j])/E.rows[rowvals(E.A)[p]]
# A candidate keeps scalar access for compact tiles and fills dense storage
# directly from the sorted CSC columns, without a search for every entry.
struct SparseBlockEntries{A}
    matrix::A
    rowoffset::Int
    coloffset::Int
end
(e::SparseBlockEntries)(r, c) = e.matrix[e.rowoffset + r, e.coloffset + c]

function fillcandidate!(D, entry, rowmax, start)
    for c in axes(D, 2), r in axes(D, 1)
        scale = rowmax[start + r - 1]
        D[r, c] = iszero(scale) ? zero(eltype(D)) : entry(r, c)/scale
    end
    return D
end
function fillcandidate!(D, e::SparseBlockEntries, rowmax, start)
    A = storedpattern(e.matrix)
    rows = rowvals(A)
    m = size(D, 1)
    fill!(D, zero(eltype(D)))
    # Implicit zeros must have the same scaling semantics as stored entries,
    # including a nonfinite row maximum.
    for r in 1:m
        scale = rowmax[start + r - 1]
        if !isfinite(scale)
            for c in axes(D, 2)
                D[r, c] = zero(eltype(D))/scale
            end
        end
    end
    for c in axes(D, 2)
        range = nzrange(A, e.coloffset + c)
        firstrow = e.rowoffset + 1
        lastrow = e.rowoffset + m
        p = first(range) + searchsortedfirst(view(rows, range), firstrow) - 1
        while p <= last(range) && rows[p] <= lastrow
            r = rows[p] - e.rowoffset
            scale = rowmax[start + r - 1]
            D[r, c] = iszero(scale) ? zero(eltype(D)) :
                storedentry(e.matrix, p, e.coloffset + c)/scale
            p += 1
        end
    end
    return D
end

# Matching is confined to analysis. Whole blocks retain their mode layout;
# numeric factorization continues to use the same compact and dense kernels.
function blockquality(entries, a, b, input, layout, rowmax, diagonal, ::Type{T},
    work) where T
    entry = entries(a, b)
    m = blockwidth(input, a)
    start = blockstart(input, a)
    scaled(r, c) = iszero(rowmax[start + r - 1]) ? zero(T) :
        entry(r, c)/rowmax[start + r - 1]
    mode = blockmode(layout, input, a)
    quality = Inf
    if diagonal
        if mode isa ScalarModes
            for r in 1:m
                quality = min(quality, abs(scaled(r, r)))
            end
        else
            for (s, w) in zip(mode.starts, mode.widths)
                if w == 1
                    quality = min(quality, abs(scaled(s, s)))
                else
                    x = scaled(s, s)
                    y = scaled(s, s + 1)
                    z = scaled(s + 1, s)
                    v = scaled(s + 1, s + 1)
                    # A two-row tile uses partial pivoting, as in factormodes!.
                    if abs(z) > abs(x)
                        x, z = z, x
                        y, v = v, y
                    end
                    iszero(x) && return 0.0
                    quality = min(quality, abs(x), abs(v - (z/x)*y))
                end
            end
        end
    else
        D = get!(work, m) do
            Matrix{T}(undef, m, m)
        end
        fillcandidate!(D, entry, rowmax, start)
        all(isfinite, D) || return 0.0
        L = real(T) === Float32 ? flushsubnormals(() -> lu!(D; check = false)) :
            lu!(D; check = false)
        issuccess(L) || return 0.0
        for r in 1:m
            quality = min(quality, abs(D[r, r]))
        end
    end
    isfinite(quality) ? Float64(quality) : 0.0
end

"""
    leadingpivots(entry, leading, original)

The pivot of each block of `leading` on the scale of its diagonal entry,
`|pivot|/|entry(a, a)|`, in the elimination, in the order of `leading`,
of the matrix of first entries, `entry(a, b)`, of its group: the blocks
of `leading` which the blocks of `original` join. The blocks of the
promoted currents of a group of coupled inductors are its inductance
matrix at every mode, so their pivots are those of the inductance matrix,
which perfect coupling makes singular. The ratio does not depend on how
the rows and columns are scaled. A pivot which is zero, not finite, or
within the rounding error of its elimination, and every pivot of the
group after it, is zero: the rounding error is bounded by the group's
size times the precision's `eps` times the sum of the magnitudes of the
terms the pivot was formed from, which an exactly singular inductance
matrix, perfect coupling stated as `k = ±1`, leaves on its last pivot.
The elimination updates only the entries `original` stores and the fill
they make (`sparsepivots!`), so it costs what its order fills: in the
order of a plan (`coupledmoves`), no more than the plan's factors. An
entry which is not finite, given or a fill which overflows, is eliminated
as any other: a pivot it makes not finite is zero, and so is every pivot
of the group after it.
"""
function leadingpivots(entry, leading, original)
    pivots = Dict{Int,Float64}()
    isempty(leading) && return pivots
    groups, stored = joinedgroups(leading, original)
    for group in groups
        members = leading[group]
        sparsepivots!(pivots, entry, members, stored[group])
    end
    return pivots
end
# The pivots of `leadingpivots` of the group `members`, whose `k`th block
# stores the blocks `stored[k]`, eliminated on its stored entries and their
# fill, each updated at each step as the dense matrix of the group would
# be. The updates of the dense matrix this leaves out subtract products
# with a zero factor: where every entry the elimination forms is finite,
# they change nothing, and the pivots are those of the dense elimination to
# the bit. Where a fill overflows, the dense elimination multiplies it by a
# zero (NaN) and loses the pivots after it, which this one keeps exact.
function sparsepivots!(pivots, entry, members, stored)
    index = Dict(c => k for (k, c) in enumerate(members))
    at = [(k, index[b]) for k in eachindex(members) for b in stored[k]]
    firsts = [complex(float(entry(members[k], members[l]))) for (k, l) in at]
    return sparsepivots!(pivots, entry, members, at, isempty(firsts) ? ComplexF64[] : firsts)
end
# the elimination of `sparsepivots!` of the first entries `firsts` at the
# positions `at` in the group `members`
function sparsepivots!(pivots, entry, members, at, firsts::Vector{C}) where C
    m = length(members)
    rounding = m*eps(real(C))
    # the diagonal, and the slots in M and R of the entries of the row of
    # each block right of the diagonal, and of its column below it
    Md, Rd = zeros(C, m), zeros(real(C), m)
    M, R = C[], real(C)[]
    upper = [Tuple{Int,Int}[] for _ in 1:m]
    lower = [Tuple{Int,Int}[] for _ in 1:m]
    slot = Dict{Tuple{Int,Int},Int}()
    entryslot(i, j) = get!(slot, (i, j)) do
        push!(M, zero(C))
        push!(R, zero(real(C)))
        i < j ? push!(upper[i], (j, length(M))) : push!(lower[j], (i, length(M)))
        length(M)
    end
    for ((k, l), v) in zip(at, firsts)
        if k == l
            Md[k], Rd[k] = v, abs(v)
        else
            s = entryslot(k, l)
            M[s], R[s] = v, abs(v)
        end
    end
    failed = false
    for k in 1:m
        d, scale = Md[k], abs(entry(members[k], members[k]))
        singular = !(isfinite(d) && scale > 0) || abs(d) <= rounding*Rd[k]
        ratio = failed || singular ? 0.0 : Float64(abs(d)/scale)
        pivots[members[k]] = isfinite(ratio) ? ratio : 0.0
        failed |= iszero(pivots[members[k]])
        failed && continue
        for (j, t) in upper[k], (i, s) in lower[k]
            if i == j
                Md[i] -= M[s]*M[t]/d
                Rd[i] += R[s]*R[t]/abs(d)
            else
                u = entryslot(i, j)
                M[u] -= M[s]*M[t]/d
                R[u] += R[s]*R[t]/abs(d)
            end
        end
    end
    return pivots
end
# the groups of `leading` the blocks of `original` join, as `leadingpivots`,
# in the order of their first blocks in `leading`
leadinggroups(leading, original) =
    [leading[group] for group in first(joinedgroups(leading, original))]
# the groups of `leadinggroups` as positions in `leading`, and the blocks of
# `leading` which each block of `leading` stores
function joinedgroups(leading, original)
    position = Dict(c => i for (i, c) in enumerate(leading))
    stored = [eltype(leading)[] for _ in leading]
    # each group's root is its first block
    root = collect(eachindex(leading))
    function find(i)
        while root[i] != i
            root[i] = root[root[i]]
            i = root[i]
        end
        return i
    end
    for (a, b) in keys(original)
        i, j = get(position, a, 0), get(position, b, 0)
        (iszero(i) || iszero(j)) && continue
        push!(stored[i], b)
        ri, rj = find(i), find(j)
        ri != rj && (root[max(ri, rj)] = min(ri, rj))
    end
    group = Dict{Int,Int}()
    groups = Vector{Int}[]
    for i in eachindex(leading)
        g = get!(group, find(i), length(groups) + 1)
        g > length(groups) && push!(groups, Int[])
        push!(groups[g], i)
    end
    return groups, stored
end

"""
    admitleading(entry, leading, original, ::Type{T};
        threshold = sqrt(eps(real(T))))

The blocks of `leading` which are eliminated first ([`symbolic`](@ref)):
each group of them whose every pivot is at least `threshold` of its
diagonal entry (`leadingpivots`), the smallest pivot on the rows' scale
a conservative match takes (`matchblocks`). A group of coupled
inductors which perfect coupling makes singular is eliminated with the
other blocks, in their order.
"""
function admitleading(entry, leading, original, ::Type{T};
        threshold = sqrt(eps(real(T)))) where T
    isempty(leading) && return Int[]
    pivots = leadingpivots(entry, leading, original)
    admitted = Int[]
    for members in leadinggroups(leading, original)
        all(c -> pivots[c] >= threshold, members) && append!(admitted, members)
    end
    return filter(in(admitted), leading)
end
"""
    coupledblocks(entry, leading, original, ::Type{T}; currents = Int[],
        threshold = sqrt(eps(real(T))))

The promoted current blocks which are not eliminated first, those of
`leading` which `admitleading` does not admit and the blocks `currents`,
with their pivots on the scale of their diagonal entries in the
inductance matrices of their groups (`leadingpivots`), by which the
matching judges their diagonal blocks too (`matchblocks`): a pair of
coupled current blocks whose inductance matrix perfect coupling makes
singular eliminates, one after the other, to a pivot of cancellation
however well each diagonal block pivots on its own. The pivots do not
depend on how the rows and columns are scaled, and the groups are those
the matrix's blocks join, whatever the circuit's topology. A block whose
pivot is zero (`leadingpivots`), an inductance matrix singular to the
rounding of its elimination, is left out and keeps its own rows: its
cancellation is exact, a pivot the factors replace and delay as they do
any pivot which vanishes.
"""
function coupledblocks(entry, leading, original, ::Type{T}; currents = Int[],
        threshold = sqrt(eps(real(T)))) where T
    admitted = admitleading(entry, leading, original, T; threshold)
    blocks = sort!(unique!(vcat(filter(!in(admitted), leading), currents)))
    return filter(((_, pivot),) -> pivot > 0, leadingpivots(entry, blocks, original))
end

# Whether the matching `roworder` sends every direct solve of its factors
# to the check: where it moved a row block and judged no coupled current
# block by its group (`coupled` empty), and otherwise where the matching
# by the blocks' own pivots, `rematch()`, moves one too. A pivot the
# coupled rule moved is left to the check `check` asks for, as the
# identity's pivot of cancellation is.
ownmoves(rematch, roworder, coupled) = any(k -> roworder[k] != k, eachindex(roworder)) &&
    (isempty(coupled) || any(((k, r),) -> r != k, enumerate(rematch())))

"""
    coupledmoves(entry, roworder, rematch, order, original, coupled, ::Type{T};
        threshold = sqrt(eps(real(T))))

The row matching `roworder` which `matchblocks` made judging the coupled
current blocks `coupled` by their pivots in their groups, where the
matching by the blocks' own pivots, `rematch()`, needs it, and
`rematch()` otherwise. It is needed where the smallest pivot
(`leadingpivots`) of the group of the coupled blocks and the blocks either
matching moves, with the rows of `rematch()`, in the elimination order of
its plan, `order(rematch())`, of the first entries `entry(a, b)`, is below
`threshold`, the smallest pivot a conservative match takes. A coupled
block's pivot in its group is that of the inductance matrix alone, which
near perfect coupling makes as small as the coupling's distance from one;
a node block the plan eliminates before the pair adds to the pair's
pivots, and its elimination lifts that cancellation, where the move would
put a row of the pair on a pivot that grows the factors.
"""
function coupledmoves(entry, roworder, rematch, order, original, coupled, ::Type{T};
        threshold = sqrt(eps(real(T)))) where T
    (isempty(coupled) || all(k -> roworder[k] == k, eachindex(roworder))) && return roworder
    own = rematch()
    own == roworder && return roworder
    position = invperm(order(own))
    group = sort!(unique!(vcat(collect(keys(coupled)),
        [c for c in eachindex(roworder) if roworder[c] != c || own[c] != c])); by = c -> position[c])
    # the group's blocks with the row block own[c] at the column block c,
    # from its pairs or the blocks `original` stores, whichever are fewer
    blocks = Dict{Tuple{Int,Int},Bool}()
    if length(group)^2 <= length(original)
        for a in group, b in group
            haskey(original, (own[a], b)) && (blocks[(a, b)] = true)
        end
    else
        ingroup = falses(length(own))
        ingroup[group] .= true
        column = invperm(own)
        for (r, b) in keys(original)
            ingroup[column[r]] && ingroup[b] && (blocks[(column[r], b)] = true)
        end
    end
    pivots = leadingpivots((a, b) -> entry(own[a], b), group, blocks)
    return minimum(c -> pivots[c], group) < threshold ? roworder : own
end

# `threshold` is the smallest pivot on the rows' scale a conservative match
# takes, `smallest` the smallest an incomplete one retries with. The
# blocks `leading`, eliminated first ([`symbolic`](@ref)), keep their own
# rows, and so do the blocks they touch, whose diagonals their elimination
# fills: with promoted currents, with the inverse inductances of the nodal
# formulation. The diagonal block of each block of `coupled`, the promoted
# currents not eliminated first, is judged by its pivot in its group too,
# the smaller of the two (`coupledblocks`).
function matchblocks(original, input, layout, rowmax, entry, ::Type{T}; kwargs...) where T
    # Candidate LU overwrites its matrix. Refill one scratch block per width
    # instead of allocating a dense matrix for each node.
    work = Dict{Int,Matrix{T}}()
    good(a, b) = blockquality(entry, a, b, input, layout, rowmax, original[(a, b)], T, work)
    return matchblocks(good, original, input, T; kwargs...)
end
# the matching of the row blocks to the column blocks by the qualities
# `good(a, b)` of the candidate blocks
function matchblocks(good::Function, original, input, ::Type{T};
        threshold = sqrt(eps(real(T))), smallest = eps(real(T)),
        leading = Int[], coupled = Dict{Int,Float64}()) where T
    N = blockcount(input)
    identity = collect(1:N)
    assignment = zeros(Int, N)
    owner = zeros(Int, N)
    diagonal = zeros(Float64, N)
    isleading = falses(N)
    isleading[leading] .= true
    fixed = copy(isleading)
    for (a, b) in keys(original)
        isleading[a] && (fixed[b] = true)
        isleading[b] && (fixed[a] = true)
    end
    for k in 1:N
        diagonal[k] = fixed[k] ? Inf : haskey(original, (k, k)) ?
            min(good(k, k), get(coupled, k, Inf)) : 0.0
        if diagonal[k] >= threshold
            assignment[k] = k
            owner[k] = k
        end
    end
    all(!iszero, assignment) && return identity
    rows = [Int[] for _ in 1:N]
    for (a, b) in keys(original)
        blockwidth(input, a) == blockwidth(input, b) && push!(rows[b], a)
    end
    candidates = Vector{Vector{Tuple{Float64,Int}}}(undef, N)
    parent = zeros(Int, N)
    seen = falses(N)
    queue = Int[]
    # Preserve every complete conservative matching. Only an incomplete
    # search admits pivots down to roundoff, keeping its partial assignment.
    # Reuse scores and augmenting-path work; candidate blocks are factored once.
    for cutoff in (threshold, smallest)
        complete = true
        for root in 1:N
            !iszero(assignment[root]) && continue
            fill!(parent, 0)
            fill!(seen, false)
            empty!(queue)
            push!(queue, root)
            seen[root] = true
            head = 1
            free = 0
            while head <= length(queue) && iszero(free)
                b = queue[head]
                head += 1
                if !isassigned(candidates, b)
                    scores = [(a == b ? diagonal[b] : good(a, b), a) for a in rows[b]]
                    filter!(v -> first(v) >= smallest, scores)
                    sort!(scores; by = v -> (-first(v), last(v)))
                    candidates[b] = scores
                end
                for (quality, a) in candidates[b]
                    quality < cutoff && break
                    !iszero(parent[a]) && continue
                    !iszero(owner[a]) && fixed[owner[a]] && continue
                    parent[a] = b
                    if iszero(owner[a])
                        free = a
                        break
                    end
                    next = owner[a]
                    if !seen[next]
                        push!(queue, next)
                        seen[next] = true
                    end
                end
            end
            if iszero(free)
                complete = false
                break
            end
            while !iszero(free)
                b = parent[free]
                old = assignment[b]
                assignment[b] = free
                owner[free] = b
                free = old
            end
        end
        complete && return assignment
    end
    return identity
end

function matchblocks(A::Union{SparseMatrixCSC,EquilibratedMatrix}, original, input, layout;
        leading = Int[], coupled = Dict{Int,Float64}())
    T = eltype(A)
    P = storedpattern(A)
    rowmax = zeros(Float64, size(A, 1))
    for j in 1:size(A, 2), p in nzrange(P, j)
        i = rowvals(P)[p]
        rowmax[i] = max(rowmax[i], component(storedentry(A, p, j)))
    end
    entries = (a, b) -> begin
        ro = blockstart(input, a) - 1
        co = blockstart(input, b) - 1
        SparseBlockEntries(A, ro, co)
    end
    matchblocks(original, input, layout, rowmax, entries, T; leading, coupled)
end
