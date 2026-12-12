"""
    symbolic(original, input, layout, m, f::StructuredFactorization;
        roworder = 1:N, workers = 1, leading = f.leading, delayed = Int[],
        hint = nothing, checkmoved = roworder != 1:N)

The elimination schedule of the node blocks `original` (row node, column
node) => whether the block is diagonal in its modes, of the partition
`input` with the mode layout `layout`, the row blocks matched to the
columns by `roworder`, for an elimination on `workers` workers. The node
order is that of `f.order`: `:host`, the default, takes KLU's order of
the node graph ([`klunodeorder`](@ref JosephsonCircuits.klunodeorder)) on
one worker and otherwise that or the
graph's nested dissection ([`nodedissection`](@ref
JosephsonCircuits.nodedissection)), whichever the level by level
elimination on the workers takes less time for ([`eliminationtime`](@ref));
`:klu` takes KLU's order and
`:linearfirst` the same with the nodes no nonlinear term couples first;
a permutation is taken as it is.

Except under a permutation, the blocks `leading` are eliminated first,
in their own order, and the others in the order taken of the graph their
elimination leaves ([`leadinggraph`](@ref)). These are the promoted
currents of coupled inductors, matched to their own rows
(`matchblocks`): their pivots are the inductance matrix, and
their elimination leaves the node blocks of the nodal formulation, with
the inverse inductances on their diagonals. The node blocks of a group of
nodes which only coupled inductors tie to the rest of the circuit would
otherwise be singular at zero frequency until the currents are
eliminated, a pivot which no order of the nodes avoids.

The blocks `delayed`, whose pivot blocks a factorization in the order
without them met singular ([`delay!`](@ref)), are eliminated after all
others, in their own order, whatever the order.

The schedule `hint` of a neighbouring analysis, that of the order before
the delay, sizes the tables the schedule builds, which then grow once at
most rather than at every power of their growth.

`checkmoved` says whether every direct solve of the factors is checked
against the matrix for the row blocks the matching moved: by default
when it moved any, and where the matching judged coupled current blocks
by their pivots in their groups, when the matching by the blocks' own
pivots moves one too (`ownmoves`).
"""
function symbolic(original, input::BlockPartition, layout::ModeBlocks, m,
        f::StructuredFactorization; roworder = collect(1:blockcount(input)),
        workers::Integer = 1, leading = f.leading, delayed = Int[],
        hint::Union{Nothing,Symbolic} = nothing,
        checkmoved::Bool = any(k -> roworder[k] != k, eachindex(roworder)))
    # the arguments in their concrete types, so that the analysis compiles
    # once a partition and a layout whatever its callers pass
    return symbolic(convert(Dict{Tuple{Int,Int},Bool}, original), input, layout, Int(m), f,
        convert(Vector{Int}, roworder), Int(workers), convert(Vector{Int}, leading),
        convert(Vector{Int}, delayed), hint, checkmoved)
end
function symbolic(original::Dict{Tuple{Int,Int},Bool}, input::BlockPartition, layout::ModeBlocks,
        m::Int, f::StructuredFactorization, roworder::Vector{Int}, workers::Int,
        leading::Vector{Int}, delayed::Vector{Int}, hint::Union{Nothing,Symbolic}, checkmoved::Bool)
    order = f.order
    N = blockcount(input)
    n = sum(blockwidth(input, k) for k in 1:N)
    isperm(roworder) && length(roworder) == N &&
        all(blockwidth(input, roworder[k]) == blockwidth(input, k) for k in 1:N) ||
        throw(ArgumentError("row matching must preserve block widths"))
    ir = invperm(roworder)
    adj = [Set{Int}() for _ in 1:N]
    linear = trues(N)
    for ((row, b), diag) in original
        a = ir[row]
        a != b && (push!(adj[a], b); push!(adj[b], a))
        !diag && (linear[a] = false; linear[b] = false)
    end
    graph = [sort!(collect(a)) for a in adj]
    order isa Vector || order in (:host, :klu, :linearfirst, :dissection) ||
        throw(ArgumentError("unknown ordering"))
    all(k -> 1 <= k <= N && roworder[k] == k, leading) ||
        throw(ArgumentError("leading blocks must be blocks matched to their own rows"))
    # the blocks after the leading ones, and the graph of those their
    # elimination leaves
    all(k -> 1 <= k <= N, delayed) && allunique(delayed) ||
        throw(ArgumentError("delayed blocks must be distinct blocks"))
    lead = order isa Vector ? Int[] : leading
    rest, reduced = leadinggraph(graph, lead)
    # the whole order first, the linear nodes ahead of the others under
    # `:linearfirst`, and the delayed blocks then moved out of it, wherever
    # they were, to its end
    function ordered(sub)
        tail = rest[sub]
        order === :linearfirst &&
            (tail = vcat(filter(i -> linear[i], tail), filter(i -> !linear[i], tail)))
        return delay(vcat(lead, tail), delayed)
    end
    base = order isa Vector ? delay(copy(order), delayed) : order === :dissection && length(rest) > 1 ?
        ordered(something(JC.nodedissection(reduced), JC.klunodeorder(reduced))) :
        ordered(JC.klunodeorder(reduced))
    isperm(base) && length(base) == N || throw(ArgumentError("invalid node permutation"))
    ndelayed = length(delayed)
    plan = eliminationplan(original, input, layout, m, f, roworder, base, workers;
        ndelayed, hint, checkmoved)
    if order === :host && workers > 1 && length(rest) > 1
        dissection = JC.nodedissection(reduced)
        if !isnothing(dissection)
            other = eliminationplan(original, input, layout, m, f, roworder,
                ordered(dissection), workers; ndelayed, hint, checkmoved)
            blasthreads = BLAS.get_num_threads()
            eliminationtime(other, workers; blasthreads) <
                eliminationtime(plan, workers; blasthreads) && (plan = other)
        end
    end
    return plan
end

# the node order `base` with the blocks `delayed` moved to its end, in
# their own order
delay(base, delayed) = isempty(delayed) ? base :
    vcat(filter(k -> !(k in delayed), base), delayed)

"""
    leadinggraph(graph, lead)

The blocks of the node graph `graph` other than `lead`, and their graph
once the blocks `lead` are eliminated: each connected group of them joins
the blocks it touches, the fill of its elimination.
"""
function leadinggraph(graph, lead)
    N = length(graph)
    isempty(lead) && return collect(1:N), graph
    isleading = falses(N)
    isleading[lead] .= true
    adj = [Set{Int}(b for b in graph[a] if !isleading[b]) for a in 1:N]
    seen = falses(N)
    for s in lead
        seen[s] && continue
        seen[s] = true
        stack = [s]
        touched = Int[]
        while !isempty(stack)
            a = pop!(stack)
            for b in graph[a]
                if !isleading[b]
                    push!(touched, b)
                elseif !seen[b]
                    seen[b] = true
                    push!(stack, b)
                end
            end
        end
        unique!(touched)
        for a in touched, b in touched
            a != b && push!(adj[a], b)
        end
    end
    rest = findall(!, isleading)
    index = zeros(Int, N)
    index[rest] = 1:length(rest)
    return rest, [sort!([index[b] for b in adj[a]]) for a in rest]
end

# the schedule of the elimination in the node order `base`
function eliminationplan(original::Dict{Tuple{Int,Int},Bool}, input::BlockPartition,
        layout::ModeBlocks, m::Int, f::StructuredFactorization, roworder::Vector{Int},
        base::Vector{Int}, workers::Int; tilework::Real = TILEWORK, ndelayed::Integer = 0,
        hint::Union{Nothing,Symbolic} = nothing, checkmoved::Bool)
    dense = f.dense
    N = blockcount(input)
    n = sum(blockwidth(input, k) for k in 1:N)
    ip = invperm(base)
    rp = invperm(roworder[base])
    ordered = permute(input, base)
    kinds = Dict((rp[a], ip[b]) => (d && !dense) for ((a, b), d) in original)
    for k in 1:N
        get!(kinds, (k, k), !dense)
    end
    # Dictionaries and sets are confined to symbolic analysis. Numeric
    # factorization follows integer-indexed steps and preallocated blocks.
    slots = Dict{Tuple{Int,Int},Int}()
    pairs = sort!(collect(keys(kinds)))
    for (s, pair) in enumerate(pairs)
        slots[pair] = s
    end
    # the kind of each slot's block, from here on read and written by slot
    kind = Bool[kinds[pair] for pair in pairs]
    below = [Set{Int}() for _ in 1:N]
    right = [Set{Int}() for _ in 1:N]
    for (i, j) in pairs
        i > j && push!(below[j], i)
        i < j && push!(right[i], j)
    end
    steps = Step[]
    alllower = Panel[]
    allupper = Panel[]
    allupdates = Update[]
    cachedwork = Float64[]
    # sized by the schedule of a neighbouring analysis
    if !isnothing(hint)
        sizehint!(slots, length(hint.shapes))
        sizehint!(pairs, length(hint.shapes)); sizehint!(kind, length(hint.shapes))
        sizehint!(steps, length(hint.steps))
        sizehint!(alllower, length(hint.lower)); sizehint!(allupper, length(hint.upper))
        sizehint!(allupdates, length(hint.updates)); sizehint!(cachedwork, length(hint.updates))
    end
    flops = 0.0
    # each step's work: its pivot and panels (`pivotwork`) and the Schur
    # updates it makes (`updatework`), in the units of `eliminationtime`
    pivotwork = zeros(N)
    updatework = zeros(N)
    largestupdate = zeros(N)
    promoted = 0
    for k in 1:N
        ds = slots[(k, k)]
        dd = kind[ds]
        nk = blockwidth(ordered, k)
        kmode = blockmode(layout, ordered, k)
        mode2 = kmode isa ScalarModes ? nk : sum(w -> w^2, kmode.widths)
        mode3 = kmode isa ScalarModes ? nk : sum(w -> w^3, kmode.widths)
        # the step's work on blocks diagonal in paired modes, whose tiles'
        # few flops take longer than counted, at least `tilework` a tile
        tiles = kmode isa ScalarModes ? 0.0 : length(kmode.widths)*tilework
        lower = Panel[]
        upper = Panel[]
        flops += dd ? mode3 : 2nk^3/3
        pivotwork[k] = dd ? max(mode3, tiles) : 2nk^3/3
        for i in sort!(collect(below[k]))
            s = slots[(i, k)]
            was = kind[s]
            now = was && dd
            was && !now && (promoted += 1)
            kind[s] = now
            push!(lower, Panel(i, s, now))
            work = dd ? (now ? mode3 : blockwidth(ordered,
                i)*mode2) : 2blockwidth(ordered, i)*nk^2
            flops += work
            pivotwork[k] += now ? max(work, tiles) : work
        end
        for j in sort!(collect(right[k]))
            s = slots[(k, j)]
            push!(upper, Panel(j, s, kind[s]))
        end
        # Bound retained update records by the factor-pattern size. Sparse
        # graphs keep their indexed schedule; high-fill steps generate it.
        # Eight records per factor block also retain modest mesh fill.
        cached = length(allupdates) + length(lower)*length(upper) <= 8length(pairs)
        v = length(allupdates)
        for l in lower, u in upper
            pair = (l.node, u.node)
            diag = l.diagonal && u.diagonal
            s = get(slots, pair, 0)
            if s == 0
                push!(pairs, pair)
                s = slots[pair] = length(pairs)
                push!(kind, diag)
                i, j = pair
                i > j && push!(below[j], i)
                i < j && push!(right[i], j)
            else
                was = kind[s]
                kind[s] = was && diag
                was && !diag && (promoted += 1)
            end
            work = diag ? 2mode3 : (l.diagonal ? 2mode2*blockwidth(ordered,
                u.node) : (u.diagonal ? 2blockwidth(ordered,
                l.node)*mode2 : 2blockwidth(ordered, l.node)*nk*blockwidth(ordered,
                u.node)))
            flops += work
            diag && (work = max(work, tiles))
            if cached
                push!(allupdates, Update(s, l.slot, u.slot, l.diagonal,
                    u.diagonal))
                push!(cachedwork, work)
            end
            updatework[k] += work
            largestupdate[k] = max(largestupdate[k], work)
        end
        l = length(alllower)
        u = length(allupper)
        append!(alllower, lower)
        append!(allupper, upper)
        push!(steps, Step(ds, dd, l + 1:length(alllower), u + 1:length(allupper),
            v + 1:length(allupdates)))
    end
    final = BitVector(kind)
    shapes = [(blockwidth(ordered, a),
        final[k] ? modecolumns(blockmode(layout, ordered, a)) : blockwidth(ordered, b))
        for (k, (a, b)) in enumerate(pairs)]
    inputblocks = [InputBlock(a, b, slots[(rp[a], ip[b])], diagonal)
        for ((a, b), diagonal) in sort!(collect(original); by = first)]
    complete = falses(length(pairs))
    for b in inputblocks
        complete[b.slot] = !b.diagonal || final[b.slot]
    end
    clear = findall(!, complete)
    perm = [blockstart(input, a) + r - 1 for a in base for r in 1:blockwidth(input, a)]
    rowperm = all(k -> roworder[k] == k, 1:N) ? perm :
        [blockstart(input, roworder[a]) + r - 1 for a in base for r in 1:blockwidth(input,
            a)]
    lowerrows = [Panel[] for _ in 1:N]
    uppercols = [Panel[] for _ in 1:N]
    for (k, st) in enumerate(steps)
        for pi in st.lower
            p = alllower[pi]
            push!(lowerrows[p.node], Panel(k, p.slot, p.diagonal))
        end
        for pi in st.upper
            p = allupper[pi]
            push!(uppercols[p.node], Panel(k, p.slot, p.diagonal))
        end
    end
    forwardlower = Panel[]
    forwardupper = Panel[]
    lowerstart = Int32[1]
    upperstart = Int32[1]
    for k in 1:N
        append!(forwardlower, lowerrows[k])
        push!(lowerstart, length(forwardlower) + 1)
        append!(forwardupper, uppercols[k])
        push!(upperstart, length(forwardupper) + 1)
    end
    starts = Int32[]
    columns = Int32[]
    rowslots = Int32[]
    if any(st -> isempty(st.updates) && !isempty(st.lower) && !isempty(st.upper), steps)
        rowindices = sortperm(pairs)
        push!(starts, 1)
        for s in rowindices
            i, j = pairs[s]
            while length(starts) < i
                push!(starts, length(columns) + 1)
            end
            push!(columns, j)
            push!(rowslots, s)
        end
        push!(starts, length(columns) + 1)
    end
    updaterows = UpdateRows(starts, columns, rowslots)
    # the levels of the elimination: a step's updates reach the blocks of
    # the later nodes of its panels, so each of those is a level above it
    level = zeros(Int, N)
    for (k, st) in enumerate(steps)
        for q in st.lower
            v = Int(alllower[q].node)
            level[v] = max(level[v], level[k] + 1)
        end
        for q in st.upper
            v = Int(allupper[q].node)
            level[v] = max(level[v], level[k] + 1)
        end
    end
    nupdates = [length(st.lower)*length(st.upper) for st in steps]
    levels = [Int[] for _ in 1:maximum(level; init = -1) + 1]
    for k in 1:N
        push!(levels[level[k] + 1], k)
    end
    targetupdates, targetstarts, levelblocks, largesttarget = leveltargets(steps,
        allupdates, cachedwork, levels, workers, largestupdate)
    Symbolic(m, n, layout, ordered, base, perm, rowperm, shapes, final, inputblocks,
        clear,
        steps, alllower, allupper, allupdates, updaterows, forwardlower, lowerstart,
        forwardupper, upperstart, count(values(original)), count(!,
            values(original)), promoted, flops, levels, pivotwork, updatework,
        largestupdate, nupdates, targetupdates, targetstarts, levelblocks, largesttarget,
        Int(workers), N - ndelayed + 1, checkmoved)
end

# whether step `st` generates its Schur updates rather than reading them
@inline generated(st) = isempty(st.updates) && !isempty(st.lower) && !isempty(st.upper)

# The Schur updates of each level by the block they land in, for a level
# whose steps all read theirs (`generated`) and a plan of several workers:
# the updates, with the step of each, ordered by their target and, within
# a target, as the steps make them, the start of each target's run of
# them, and the targets of each level; and for every plan the work of each
# level's largest target, `work` each update's, the least the level's
# updates take on any number of workers. A level of one step lands each
# of its updates in a block of its own, so its largest target is the
# step's largest update (`largestupdate`), and it is grouped only where
# the workers share its updates, a step of several on a plan of several.
function leveltargets(steps, updates, work, levels, workers, largestupdate)
    order = Tuple{Int32,Int32}[]
    starts = Int[]
    targets = [1:0 for _ in levels]
    largest = zeros(length(levels))
    run = Tuple{Int32,Int32}[]
    for (l, level) in enumerate(levels)
        if length(level) == 1 && (workers == 1 || length(steps[only(level)].updates) <= 1)
            largest[l] = largestupdate[only(level)]
            continue
        end
        any(k -> generated(steps[k]), level) && continue
        empty!(run)
        for k in level, ui in steps[k].updates
            push!(run, (Int32(ui), Int32(k)))
        end
        sort!(run; by = x -> updates[x[1]].target, alg = Base.Sort.MergeSort)
        first = length(starts) + 1
        target = 0.0
        for i in eachindex(run)
            fresh = i == 1 || updates[run[i][1]].target != updates[run[i - 1][1]].target
            fresh && (target = 0.0; workers > 1 && push!(starts, length(order) + i))
            target += work[run[i][1]]
            largest[l] = max(largest[l], target)
        end
        workers > 1 || continue
        append!(order, run)
        targets[l] = first:length(starts)
    end
    push!(starts, length(order) + 1)
    return order, starts, targets, largest
end

"""
    eliminationtime(plan::Symbolic, workers; blasrows = BLASROWS,
        blasthreads = workers, levels = eachindex(plan.levels), spawn = SPAWNWORK)

The time of the level by level elimination of `plan` ([`factor!`](@ref))
on `workers` workers of one BLAS thread each, in multiply-adds of one
worker: each phase of a level, its pivots
and then its updates, takes the larger of its work spread over the
workers and its largest item's, plus the fixed cost `spawn` a worker of
handing it to them ([`phasetime`](@ref)), or its work on the calling task
where that is less, as `factor!` chooses. The dense pivot blocks of
`blasrows` rows or more factorize one after another on `blasthreads` BLAS
threads, one of `n` rows sped up by `min(blasthreads, (n/blasrows)^2)`,
the tiles of its order; the other pivots and their panels go to the
workers, the largest step the least a level takes; the Schur updates of a
level whose steps read them go to the workers by the block they land in,
the largest block's the least, and those of a level with a step which
generates them by the block modulo the workers where they number at least
the workers, the largest update the least. A block diagonal in its modes
costs its modes' tiles, as the steps count it, a tile of paired modes at
least [`TILEWORK`](@ref). `levels` are the indices of the levels counted.
"""
function eliminationtime(plan::Symbolic, workers::Integer;
        blasrows::Integer = BLASROWS, blasthreads::Integer = workers,
        levels = eachindex(plan.levels), spawn::Real = SPAWNWORK)
    w = max(Int(workers), 1)
    time = 0.0
    for l in levels
        level = plan.levels[l]
        for k in level
            n = blockwidth(plan.partition, k)
            largepivot(plan, k, blasrows) &&
                (time += plan.pivotwork[k]/min(blasthreads, (n/blasrows)^2))
        end
        work, largest, n = pivotphase(plan, level, blasrows)
        time += first(phasetime(work, largest, n > 1 ? w : 1; spawn))
        work, largest, n = updatephase(plan, l)
        reads = !any(k -> generated(plan.steps[k]), level)
        time += first(phasetime(work, largest, reads || n >= w ? w : 1; spawn))
    end
    return time
end

"""
    SPAWNWORK

The fixed cost, for each worker, of handing one phase of a level of the
threaded structured elimination, its pivots or its Schur updates, to the
workers and waiting for the last of them ([`factor!`](@ref)), in the
units of [`eliminationtime`](@ref): the work one worker does in that time.
`JosephsonCircuits.runqueue` over one trivial item a worker takes about
one microsecond a worker on 4 to 16 workers when they have just run, as
they have through the large levels which it pays to share; one worker
eliminates the 16-row real blocks of a pump solve's node blocks, the
smallest dense blocks, where the cost decides, at about ``2 × 10^{10}`` a
second. Workers which have slept, after the calling task has run alone
for a while, take about five times as long to wake.
"""
const SPAWNWORK = 2.0e4

"""
    TILEWORK

The least work [`eliminationtime`](@ref) counts for a tile of paired
modes, a 2×2 tile, of a pivot, a panel or an update of blocks diagonal in
their modes, in its units: the tile loops of these kernels take far
longer than their few flops, about 3 ns a tile for a pivot or a panel and
10 ns for an update in the caches, at 16 and at 153 rows, and more where
an update's dense target comes from memory; one worker does ``2 × 10^{10}``
a second of the work of 16-row dense blocks. Scalar modes run at about the
rate of their flops.
"""
const TILEWORK = 2.0e2

"""
    phasetime(work, largest, workers; spawn = SPAWNWORK)

The time of a phase of a level of the structured elimination of `work`
in all, `largest` its largest item's, and whether `factor!` hands it to
`workers` workers: on them, the larger of its work over the workers and
its largest item's, plus the cost `spawn` a worker of handing it to them
([`SPAWNWORK`](@ref)), where that is less than its work, which it takes
on the calling task.
"""
@inline function phasetime(work, largest, workers; spawn::Real = SPAWNWORK)
    shared = max(work/workers, largest) + workers*spawn
    return workers > 1 && shared < work ? (Float64(shared), true) : (Float64(work), false)
end

# The plan of the matrix `A`, which keeps copies of its pattern, which a
# refill checks a matrix against; with `delay`, the blocks whose pivots
# fail in its order at the values of `A` delayed, and the factors of its
# search held for the first workspace made of it (`searchedplan`)
function matrixplan(A::SparseMatrixCSC, f::StructuredFactorization; workers::Integer = 1,
        delay::Bool = false)
    input, layout = matrixpartition(A, f)
    delay || return matrixplan(A, input, layout, blockplan(A, input, layout, f; workers), f)
    p, F = searchedplan(A, input, layout, f; workers)
    @atomic p.searched.factors = F
    return p
end

# the node blocks and the mode layout of a structured factorization `f` of
# the square matrix `A`
function matrixpartition(A::SparseMatrixCSC, f::StructuredFactorization)
    n = size(A, 1)
    n == size(A, 2) || throw(DimensionMismatch("a square matrix is required"))
    f.m > 0 || throw(ArgumentError("a direct matrix factorization needs an explicit block width"))
    return partition(n, f.m, f.blocksizes), modeblocks(f.m, f.modewidths)
end

# The plan of the matrix `A` on the schedule `plan`, whose matching, where
# `f` matches, read the values of `A`, equilibrated with `equilibrated`
# (`MatchedPivots`): it judged every pivot block but those of the leading
# blocks and of the blocks they touch, which keep their own rows.
function matrixplan(A::SparseMatrixCSC, input::BlockPartition, layout::ModeBlocks,
        plan::Symbolic, f::StructuredFactorization; equilibrated::Bool = false)
    Index = max(length(plan.shapes), f.m*f.m) <= typemax(Int32) ? Int32 : Int
    bs = Vector{Index}(undef, nnz(A))
    dst = Vector{Index}(undef, nnz(A))
    assigned = zeros(Int, length(plan.shapes))
    foreachentryslot(A, input, layout, plan) do p, slot, d
        bs[p] = slot
        dst[p] = d
        assigned[slot] += 1
    end
    clear = findall(k -> assigned[k] < prod(plan.shapes[k]), eachindex(plan.shapes))
    fixed = falses(blockcount(input))
    if f.matching && !isempty(f.leading)
        fixed[f.leading] .= true
        for (a, b) in keys(blockpattern(A, input, layout))
            a in f.leading && (fixed[b] = true)
            b in f.leading && (fixed[a] = true)
        end
    end
    judged = BitVector(f.matching && !fixed[k] for k in plan.nodeorder)
    MatrixPlan(plan, SparseRefill(copy(A.colptr), copy(A.rowval), bs, dst, clear),
        checksdirectsolves(f), MatchedPivots(judged, equilibrated), f, SearchedFactors(nothing))
end

"""
    searchedplan(A::SparseMatrixCSC, input, layout, f::StructuredFactorization;
        workers = 1, rematch = true, checkall = checksdirectsolves(f))

The plan of a host sweep's matrix `A` (`blockplan`), its row blocks
matched by the values `A` holds, its first frequency's, equilibrated as a
device sweep's are (`equilibratedmatrix`), with the blocks whose
pivots fail in its order at the values of `A` delayed to the end of the
elimination, and the factors of its last elimination: an elimination of
`A` which skips the failed steps' updates and goes on finds every block
which fails ([`failedsteps!`](@ref
JosephsonCircuits.StructuredLU.failedsteps!)), and the plan is made again
with them delayed, as [`delay!`](@ref
JosephsonCircuits.StructuredLU.delay!) delays the blocks of a direct
source, at most [`DELAYROUNDS`](@ref
JosephsonCircuits.StructuredLU.DELAYROUNDS) times. The sweep's
frequencies share the plan: a block singular in the order, as the node
block of a perfectly coupled inductor is, is so at every frequency.

Each round eliminates a workspace of its plan made as the sweep's
(`workspace`), reading `A`'s values in place, with a recovery by a plan of
its own where `rematch` and every solve checked where `checkall`: its
matched pivots judged as loaded ([`unsuited`](@ref
JosephsonCircuits.StructuredLU.unsuited)), and its pivots, with no
perturbation, held to the thresholds and flushed as a factorization's are
(`eliminate!`). The workspace of the last
round, where its plan is the one returned, is returned with it, marked
`searched` where no block failed: it then holds the factors of `A` a
factorization without a perturbation makes, which a factorization of the
same values takes over ([`adoptsearch!`](@ref
JosephsonCircuits.StructuredLU.adoptsearch!)), so the search costs a
round of delays one elimination beyond the sweep's. `nothing` where the
rounds ran out. A device sweep finds its failed blocks in its own
elimination instead ([`delaysweep!`](@ref JosephsonCircuits.delaysweep!)).
"""
function searchedplan(A::SparseMatrixCSC, input::BlockPartition, layout::ModeBlocks,
        f::StructuredFactorization; workers::Integer = 1, rematch::Bool = true,
        checkall::Bool = checksdirectsolves(f))
    # matched on the values a device sweep's matching reads
    values = equilibratedmatrix(A)
    plan = blockplan(A, input, layout, f; workers, values)
    delayed = Int[]
    for _ in 1:DELAYROUNDS
        p = matrixplan(A, input, layout, plan, f; equilibrated = true)
        # the factors' type holds the order of their dense kernels, known
        # only here at run time: they are eliminated behind a barrier, so
        # that their elimination is compiled for that order alone
        F = Base.inferencebarrier(workspace(p, A; ownvalues = false, rematch))
        F.checkall = checkall
        F.pivotfloor = 0.0
        loadmatrix!(F, A)
        F.unsuited = unsuited(F, F.source)
        blocks = unique!(plan.nodeorder[failedsteps!(F)])
        F.searched = isempty(blocks)
        next = vcat(filter(b -> !(b in blocks), delayed), blocks)
        (isempty(blocks) || next == delayed) && return p, F
        delayed = next
        plan = blockplan(A, input, layout, f; workers, delayed, values)
    end
    return matrixplan(A, input, layout, plan, f; equilibrated = true), nothing
end

# The matrix `A` scaled as a device sweep's factors take its values
# (`equilibrate!`): each column divided by its largest entry, then each row
# of the result by its largest, a line with none left as it is. A sweep's
# matching, on the host as on a device (`matchsweep!`), is made from these
# values, so that the scales of the circuit's elements do not decide it.
# The values are read through the scales (`EquilibratedMatrix`), which are
# found here as the scaling finds them.
function equilibratedmatrix(A::SparseMatrixCSC)
    v = nonzeros(A)
    rows = rowvals(A)
    R = real(eltype(v))
    columns = Vector{R}(undef, size(A, 2))
    for j in axes(A, 2)
        m = zero(R)
        for p in nzrange(A, j)
            m = max(m, abs(v[p]))
        end
        columns[j] = m > 0 ? m : one(m)
    end
    rowmax = zeros(R, size(A, 1))
    for j in axes(A, 2), p in nzrange(A, j)
        rowmax[rows[p]] = max(rowmax[rows[p]], abs(v[p]/columns[j]))
    end
    for i in eachindex(rowmax)
        m = rowmax[i]
        rowmax[i] = m > 0 ? m : one(m)
    end
    return EquilibratedMatrix(A, columns, rowmax)
end

# The elimination schedule of the node blocks `A` stores, each diagonal in
# its modes or not, its rows matched by the values `values` (those of `A`)
# where `f` asks, the blocks `delayed` eliminated last ([`symbolic`](@ref)).
function blockplan(A::SparseMatrixCSC, input::BlockPartition, layout::ModeBlocks,
        f::StructuredFactorization; workers::Integer = 1, delayed = Int[], values = A)
    original, roworder, leading, checkmoved = blockinputs(A, input, layout, f; values)
    return symbolic(original, input, layout, f.m, f; roworder, workers, leading, delayed,
        checkmoved)
end
# The inputs of the schedule `blockplan` makes: the node blocks `A` stores,
# each diagonal in its modes or not, their row matching by the values
# `values`, of `A`'s pattern, and the leading blocks, which a plan with
# blocks delayed takes again with no matrix values read.
function blockinputs(A::SparseMatrixCSC, input::BlockPartition, layout::ModeBlocks,
        f::StructuredFactorization; values::Union{SparseMatrixCSC,EquilibratedMatrix} = A)
    original = blockpattern(A, input, layout)
    leading, coupled = leadingblocks(A, input, original, f)
    # the matching by the blocks' own pivots, made once if asked for
    own = Ref{Vector{Int}}()
    rematch() = isassigned(own) ? own[] :
        (own[] = matchblocks(values, original, input, layout; leading); own[])
    roworder = f.matching ? matchblocks(values, original, input, layout; leading, coupled) :
        collect(1:blockcount(input))
    entry(a, b) = SparseBlockEntries(values, blockstart(input, a) - 1,
        blockstart(input, b) - 1)(1, 1)
    order(ro) = symbolic(original, input, layout, f.m, f; roworder = ro, leading).nodeorder
    roworder = coupledmoves(entry, roworder, rematch, order, original, coupled, eltype(values))
    checkmoved = ownmoves(rematch, roworder, coupled)
    return original, roworder, leading, checkmoved
end
# The node blocks the pattern of `A` stores, `true` for one diagonal in its
# modes. A column's entries of one block are consecutive, so each is looked
# up once a run; the blocks of a column node are gathered over its columns,
# `seen` and `diagonalrun` per row node, and stored in the order they
# first appear, as stored at each run.
function blockpattern(A::SparseMatrixCSC, input::BlockPartition, layout::ModeBlocks)
    n = size(A, 1)
    N = blockcount(input)
    original = Dict{Tuple{Int,Int},Bool}()
    seen = falses(N)
    diagonalrun = trues(N)
    appeared = Int[]
    b = 0
    for j in 1:n
        if blockindex(input, j) != b
            storeblocks!(original, appeared, seen, diagonalrun, b)
            b = blockindex(input, j)
        end
        lo = first(nzrange(A, j))
        while lo <= last(nzrange(A, j))
            a, hi = blockrun(A, input, j, lo)
            localmode = blockmode(layout, input, a)
            diagonal = true
            for p in lo:hi
                i = rowvals(A)[p]
                diagonal &= blockwidth(input, a) == blockwidth(input, b) &&
                    modegroup(localmode, i - blockstart(input, a) + 1) == modegroup(localmode,
                        j - blockstart(input, b) + 1)
            end
            seen[a] || (seen[a] = true; push!(appeared, a))
            diagonalrun[a] &= diagonal
            lo = hi + 1
        end
    end
    storeblocks!(original, appeared, seen, diagonalrun, b)
    return original
end
# the leading blocks of `f` the first entries of `A` admit, in its
# precision, and the pivots of those they do not (`coupledblocks`)
function leadingblocks(A::SparseMatrixCSC, input::BlockPartition, original,
        f::StructuredFactorization)
    entry(a, b) = SparseBlockEntries(A, blockstart(input, a) - 1,
        blockstart(input, b) - 1)(1, 1)
    f.order isa Vector && return Int[], Dict{Int,Float64}()
    return admitleading(entry, f.leading, original, eltype(A)),
        coupledblocks(entry, f.leading, original, eltype(A); f.currents)
end

# `f(p, slot, d)` for each stored entry `p` of `A`: the slot of its block in
# the schedule `plan` and its place `d` in the slot. The slots of a column
# node's blocks are read from the slots of their row nodes (`slotof`).
function foreachentryslot(f::F, A::SparseMatrixCSC, input::BlockPartition,
        layout::ModeBlocks, plan::Symbolic) where F
    n = size(A, 1)
    N = blockcount(input)
    blockptr = zeros(Int, N + 1)
    for blk in plan.input
        blockptr[Int(blk.col) + 1] += 1
    end
    blockptr[1] = 1
    cumsum!(blockptr, blockptr)
    blockrow = Vector{Int}(undef, length(plan.input))
    blockslot = Vector{Int}(undef, length(plan.input))
    next = blockptr[1:N]
    for blk in plan.input
        c = Int(blk.col)
        blockrow[next[c]] = Int(blk.row)
        blockslot[next[c]] = Int(blk.slot)
        next[c] += 1
    end
    slotof = zeros(Int, N)
    b = 0
    for j in 1:n
        if blockindex(input, j) != b
            b = blockindex(input, j)
            for k in blockptr[b]:blockptr[b + 1] - 1
                slotof[blockrow[k]] = blockslot[k]
            end
        end
        c = j - blockstart(input, b) + 1
        lo = first(nzrange(A, j))
        while lo <= last(nzrange(A, j))
            a, hi = blockrun(A, input, j, lo)
            slot = slotof[a]
            slot > 0 || throw(KeyError((a, b)))
            nr = blockwidth(input, a)
            localmode = blockmode(layout, input, a)
            diagonalslot = plan.diagonal[slot]
            for p in lo:hi
                r = rowvals(A)[p] - blockstart(input, a) + 1
                f(p, slot, diagonalslot ? modeoffset(localmode, r, c, nr) : r + (c - 1)*nr)
            end
            lo = hi + 1
        end
        # the next column node reads its own row nodes' slots
        if j == n || blockindex(input, j + 1) != b
            for k in blockptr[b]:blockptr[b + 1] - 1
                slotof[blockrow[k]] = 0
            end
        end
    end
    return nothing
end

# the row node `a` of the stored entry `lo` of the column `j` of `A`, and
# the last entry `hi` of its run: the rows ascend, so the run ends where a
# row passes the end of its node
@inline function blockrun(A::SparseMatrixCSC, input::BlockPartition, j, lo)
    rows = rowvals(A)
    last = Int(SparseArrays.getcolptr(A)[j + 1]) - 1
    @inbounds a = blockindex(input, rows[lo])
    stop = blockstart(input, a) + blockwidth(input, a)
    hi = lo
    @inbounds while hi < last && rows[hi + 1] < stop
        hi += 1
    end
    return a, hi
end

# the blocks of the column node `b` gathered over its columns stored into
# `original`, in the order they appeared, and the gathering reset
function storeblocks!(original, appeared, seen, diagonalrun, b)
    for a in appeared
        original[(a, b)] = diagonalrun[a]
        seen[a] = false
        diagonalrun[a] = true
    end
    empty!(appeared)
    return original
end

# The widest blocks the fixed order kernels take, of the width in the
# factors' type where a block is factorized, updated or solved
# (`withkernels`); wider blocks, and the blocks of a partition of several
# widths, take the small dense kernels' work or BLAS and LAPACK.
const FIXEDWIDTH = 8
# the order the small dense kernels' work is sized for: the widest block,
# zero where the fixed order kernels take every block
smallwidth(plan::Symbolic) = plan.partition isa UniformPartition &&
    plan.m <= FIXEDWIDTH ? 0 :
    maximum(k -> blockwidth(plan.partition, k), 1:length(plan.steps); init = 0)

function workspace(plan::Symbolic, source, ::Type{T};
        check = false, blocks = plan.m == 1 ? Matrix{T}[] : [zeros(T,
            shape) for shape in plan.shapes]) where T
    m = plan.m
    N = length(plan.steps)
    # scalar factors are held apart from blocks; the order of the dense
    # kernels is in the factors' type (see `Factors`)
    S = plan.partition isa UniformPartition && m <= FIXEDWIDTH ? m : 0
    scalars = m == 1 ? zeros(T, length(plan.shapes)) : T[]
    # each worker's work of the small dense kernels
    small = [SmallKernelWork(T, smallwidth(plan)) for _ in 1:max(plan.workers, 1)]
    Factors{T,S,typeof(plan),typeof(small)}(plan, source, blocks, scalars,
        [zeros(LinearAlgebra.BlasInt, blockwidth(plan.partition, k)) for k in 1:N],
        zeros(T, inverseshape(plan.partition)), zeros(plan.n), zeros(plan.n),
        zeros(T, workshape(plan.partition,
            0)), 1.0, nothing, nothing, nothing, false, check, JC.RefinementInfo(),
        small, 0.0, Threads.Atomic{Int}(0), false, false, nothing)
end
function workspace(plan::MatrixPlan, A::SparseMatrixCSC{T}; ownvalues = true,
        rematch = true) where T
    # factors made from a matrix keep its values for their checks and their
    # recovery; a sweep's read the matrix its worker assembles (`ownvalues`);
    # the factors of a recovery's plan recover by KLU alone (`rematch!`)
    saved = ownvalues ? SparseMatrixCSC(size(A)..., plan.mapping.colptr, plan.mapping.rowval,
        copy(nonzeros(A))) : A
    m = maximum(k -> blockwidth(plan.symbolic.partition, k), eachindex(plan.symbolic.steps); init = 0)
    source = MatrixSource(saved, plan.mapping, ownvalues, plan.pivots,
        rematch ? plan.factorization : nothing, zeros(2, size(A, 1)),
        zeros(1, size(A, 2)), any(plan.pivots.judged) && m > 1 ? zeros(T, m, m) : zeros(T, 0, 0))
    workspace(plan.symbolic, source, T; check = plan.check)
end

# the symbolic analysis of a sparse matrix and one numeric workspace for it,
# for an elimination on `workers` workers
analyze(A::SparseMatrixCSC, f::StructuredFactorization; workers::Integer = 1) =
    workspace(matrixplan(A, f; workers), A)
originalmatrix(source::MatrixSource) = source.A
originalmatrix(F::Factors) = originalmatrix(F.source)
originalmatrix(A::SparseMatrixCSC) = A
