# The batched sparse LU of the Lobatto IIIA stage matrices on a static
# pivot sequence. Every condition of a batch has its own complex stage
# matrix on one pattern. A pivot sequence chosen once for the pattern, its
# fill and the dependency levels of its columns and rows are found on the
# host; each condition is then factorized without pivoting by one
# workgroup, every condition of the batch in one launch, and solved by one
# workgroup or by several, the substitutions split into the subtrees of
# the elimination tree and their ancestors, whose levels the workgroups
# share. The host reference runs the same factorization in the same order
# per condition.

"""
    BatchedLUFactorization()

The factorization of the frozen stage matrices of a [`transientsolve`](@ref)
batch as a batched sparse LU on a static
pivot sequence, the default on a device. The sequence is chosen once for
the pattern from the stage matrix with every junction at zero phase: a
nested dissection of its graph where that shortens the dependency chain of
the substitutions and keeps every diagonal pivot within a partial pivoting
threshold of `1e-3` of its column, else KLU's own ordering and pivots. Its fill, its
dense diagonal blocks and the dependency levels of the factorization and
the substitutions are found on the host, and on a CUDA device the
substitutions are split into parts, subtrees of the factorization's
elimination tree, and a top, their ancestors, for at most as many parts as
the device has multiprocessors. On a CUDA device every condition of the
batch is factorized in one launch, so the cost of a step grows slowly with
the conditions where the uniform cuDSS batches of
[`CUDSSFactorization`](@ref) grow by chunks of [`UNIFORMBATCHLIMIT`](@ref):
each condition by a block of threads, or, where the conditions leave
multiprocessors to spare, by as many blocks as fill them, sharing the
parts and then the top's levels in one cooperative launch. Each condition
is solved by a block of threads, or, where the conditions leave
multiprocessors to spare and one block's products of a solve, at the
device's double precision rate, take longer than a few times a
cooperative launch, by blocks sharing the parts and then the top's levels
in the same way, the levels whose work outweighs a grid barrier spread
over the blocks. Every route factorizes as the host does and sums each
row alike, so the route changes no result. On the host it runs the same
factorization per condition, the reference of the device's: the factors
are the device's bit for bit. The host's solve substitutes the dense
blocks row by row rather than through their inverses and sums each row
in one sequence, so its solutions differ from the device's in rounding,
which the growth of the factors amplifies. Each
condition is factorized at its own refreshes alone and solved alike by
every route, so a condition's results do not depend on the others of its
batch.

A pivot of the static sequence fails at a later stage matrix where it is
zero, where its inverse is not representable, or where it exceeds
`1/pivottol` times the largest magnitude of its row of the zero-phase
matrix the sequence was chosen from, at `pivottol = 1e-6`, the default
of [`KLUFactorization`](@ref): KLU's test of a refactorization on reused
pivots, the largest pivot of the matrix with its rows scaled to a largest
entry of one, on the zero-phase matrix's row scales. A pivot which has
cancelled to a small fraction of its row inflates the pivots its
elimination updates by its inverse, and the solves lose about as many
digits as the pivots grow. A failed pivot is not repaired. Under the
default, `factorization` left out of [`transientsolve`](@ref) on a
device, the condition whose pivot failed moves to cuDSS, with the
options of `CUDSSFactorization()`, which pivots: cuDSS factorizes the
same stage matrix, and the condition's Newton iteration goes on from
where it was, on cuDSS to the end of the solve, while the other
conditions keep the batched LU and the results they have without it. A
condition moves once; its `stats.recoveries` is then one and
`stats.recoverystep` the step it moved in, the first for the
factorization at the start, and a response replaying a record of
checkpoints moves it where the solve did. The move needs CUDSS.jl
(`using CUDSS`): without it the default's batched LU runs as well, and a
condition whose pivot fails ends the solve with a
[`TransientStepError`](@ref) with cause `:pivot`, never a host
factorization. With `factorization =
BatchedLUFactorization()` passed, the step throws a
[`TransientStepError`](@ref) with cause `:pivot` instead, and
`factorization = CUDSSFactorization()` solves such a circuit from the
start. A single condition of a large
circuit whose separators are dense, a two dimensional mesh, may step
faster under `CUDSSFactorization()`. The tangent and adjoint responses and the noise
([`transienttangent`](@ref), [`transientadjoint`](@ref),
[`transientsensitivity`](@ref), [`transientnoise`](@ref),
[`transientgain`](@ref)) factorize their own systems, the exact real matrix
of a step's stages, at every step: with KLU on the host, with cuDSS on a
device where `factorization = CUDSSFactorization()` is passed to them,
and on a device by default with it, on a static sequence planned once
for the system, as the stepping one is, from the stages' matrix with
every junction at zero phase, the adjoint's on the transpose, and kept
for every response after, and, as the record fixes
every step's matrix before the solves, the matrices of a run of steps
together: every condition of as many steps as fill the device's
multiprocessors, within a gigabyte of factors, in one launch, then solved
step by step, each result that of its step factorized alone, bit for bit.
A single condition then steps faster than under cuDSS, and so do batches
of lines; a large mesh, whose dense separators exceed a block's shared
memory, may be faster under cuDSS at a few conditions. A condition of
a response whose pivot fails moves to cuDSS, with the options of
`CUDSSFactorization()`, for the rest of that response, the others
keeping the batched LU; without CUDSS.jl the response throws a
[`TransientStepError`](@ref) with cause `:pivot`. Each sequence is
chosen on the host, once per system, from one matrix's values: KLU's
pivots of that matrix, or the nested dissection where its diagonal
pivots pass KLU's threshold; a sequence from the pattern alone leaves
the stage coupling's pivots small.
"""
struct BatchedLUFactorization <: AbstractFactorization end

# the partial pivoting threshold a static sequence's diagonal pivots
# keep on the zero-phase stage matrix, KLU's default
const STATICPIVOTTOL = 1e-3

# the factorizations of a batch's stage matrices: cuDSS's uniform batches
# or the host's KLU (`SparseBatchFactor`), or the static LU
# (`StaticBatchFactor`)
abstract type AbstractBatchFactor end
# the work items of the workgroup which factorizes or solves one system
const STATICLUGROUP = 256

# the fewest columns of a dense diagonal block the substitutions take
# through its inverses, and the most, which bounds the inverses' memory
const STATICBLOCKLEAST = 3
const STATICBLOCKMOST = 256
# the most lanes which sum one row of a substitution together
const STATICLANES = 32
# the threads of a warp, which a device's narrow level runs in alone
const STATICWARP = 32
# the most threads of a block of a device's solve, for which the lanes of
# a substitution's rows are chosen
const STATICSOLVETHREADS = 512

# The symbolic factorization of a pattern on a static pivot sequence:
# `rowperm` and `colperm` give the permuted matrix `B = A[rowperm,
# colperm]`, factorized without pivoting on the fill of the symmetric
# pattern of `B + B'`. A condition's factors are one vector of `nslots`
# values, column after column (`colptr`): a column's entries of U above
# its diagonal, its diagonal (`diag`), then its entries of L below, on the
# rows `slotrow`. `amap` places each stored value of `A`, in the order the
# batch holds them, in that vector.
#
# Column `j` of the left-looking factorization applies its updates pair
# by pair, in the order of `k`: pair `p` takes `u = U[k, j]` at
# `pairslot[p]`, `k = pairk[p]`, and subtracts `L[i, k] u` from the
# entries `targets[pairtarget[p] .+ (0:m - 1)]` of column `j`, for the `m`
# entries of L in column `k` in order.
#
# Runs of columns forming a fundamental supernode, each column of L the
# next column and that column's rows, are dense diagonal blocks of L and
# U (`bstart`, the rows of block `b` from `bstart[b]` to `bstop[b] - 1`,
# `blockof` the block of each row, zero outside any). A block's
# columns are factorized together: their updates from outside the block
# first, then the block in lockstep, its columns' pivots one after
# another, each updating the block's later columns. The substitutions take
# a block in two steps: the sums of its rows' entries outside it, then its
# inverses, formed after each factorization, `I - L⁻¹` below the diagonal
# and `U⁻¹` (`invoff`, the `s × s` inverses of block `b` from `invoff[b]`).
#
# The rows and blocks are grouped by dependency level for the
# factorization: its columns by `levels` pointing into `cols`, the blocks
# of each level in `lblocks` from `lblockptr`.
#
# The substitutions run on their own levels. Their rows may be split into
# `parts` parts and a top (`rowpart`, `parts + 1` for a row of the top;
# one part and no top without a split): each part a subtree of the
# elimination tree of the blocks, the top their ancestors (see
# `staticcut`). The forward substitution takes the parts' rows level by
# level (its first `nfpart` levels), then the top's; the backward one the
# top's (its first `nbtop`), then the parts'. Each part's rows of a level
# follow one another, the parts in order, the top's rows by the first
# part below them (`plo`, and `phi` the last). A level's rows are listed
# by position, the forward substitution's from `fptr` in `frow` (a row
# without entries outside a dense block, and in none, keeps its right-hand
# side and takes no position), the backward one's from `bptr` in `brow`,
# and `fpos`, `bpos` the position of each row. A position's entries
# outside its block are `feptr` (`beptr`) into the columns `fecol`
# (`becol`) and the slots `lslot` (`uslot`) of their values; a top row's
# entries in a part's columns form instead a segment of its own (`fseg`
# per position into the segments, each `segptr` into the entries after
# all positions' own ones), summed apart and added to the row's value in
# order, so that every route of a solve, one block per condition or the
# parts' blocks and the top's, sums each row alike. `pseg` lists the
# segments by part, from `pptr`. A position of a dense block's row reads
# its block's inverse from `fdinv` (`bdinv`), `fdlen` (`bdlen`) entries
# against the rows of its block in the level's scratch, negative outside
# blocks; `nscratch` is the most rows of a level holding blocks. A
# level's rows are each summed by `2^fshift` lanes (`bshift` backward),
# its blocks' rows by `2^fbshift` (`bbshift`), negative where the level
# holds no block, and the narrow levels' lanes are a warp at most
# (`fnarrow`, `bnarrow`); a segment is summed by `2^segshift` lanes.
# `partweight` is each part's entries, by which parts are shared among
# blocks.
struct StaticLUPlan{I}
    n::Int
    nslots::Int
    nlevels::Int
    nblocks::Int
    ninv::Int
    rowperm::I
    colperm::I
    amap::I
    colptr::I
    diag::I
    slotrow::I
    pairptr::I
    pairslot::I
    pairk::I
    pairtarget::I
    targets::I
    bstart::I
    bstop::I
    blockof::I
    invoff::I
    levels::I
    cols::I
    lblockptr::I
    lblocks::I
    parts::Int
    nfpart::Int
    nbtop::Int
    nscratch::Int
    segshift::Int
    fptr::I
    frow::I
    fpos::I
    feptr::I
    fecol::I
    fseg::I
    fdinv::I
    fdlen::I
    fshift::I
    fbshift::I
    fnarrow::I
    segptr::I
    pptr::I
    pseg::I
    bptr::I
    brow::I
    bpos::I
    beptr::I
    becol::I
    bdinv::I
    bdlen::I
    bshift::I
    bbshift::I
    bnarrow::I
    lslot::I
    uslot::I
    rowpart::I
    plo::I
    phi::I
    partweight::I
    # the dependent products along the longest chain of the two
    # substitutions, which a solve's latency follows, and whether the
    # sequence is the nested dissection's rather than KLU's
    path::Int
    dissected::Bool
    # the square of the largest magnitude each column's pivot may take,
    # `(r_i/REUSEDPIVOTTOL)^2` for its row `i` (see `staticpivotbound`)
    pivotbound::Vector{Float64}
end

# the plan's index arrays on a backend, as a named tuple the kernels read:
# the factorization's, with each pair's first multiplier and their count
# (`pairfirst`, `paircount`, from its column `k`) and each level's longest
# column and most pairs of a column (`flen`, `fpairs`, see
# `staticcolumnlengths`), the slots of the
# substitutions' entries, and `solve`, those the substitutions read
function staticdevice(backend::Backend, P::StaticLUPlan)
    on = f -> tobackend(backend, getfield(P, f))
    names = (:amap, :colptr, :diag, :pairptr, :pairslot, :pairtarget, :targets, :bstart, :bstop, :blockof,
        :invoff, :levels, :cols, :lblockptr, :lblocks, :lslot, :uslot, :pivotbound)
    pairfirst = Int32[P.diag[k] + 1 for k in P.pairk]
    paircount = Int32[P.colptr[k + 1] - P.diag[k] - 1 for k in P.pairk]
    forward = (row = on(:frow), eptr = on(:feptr), ecol = on(:fecol), seg = on(:fseg), dinv = on(:fdinv),
        dlen = on(:fdlen))
    backward = (row = on(:brow), eptr = on(:beptr), ecol = on(:becol), dinv = on(:bdinv), dlen = on(:bdlen))
    solve = (rowperm = on(:rowperm), colperm = on(:colperm), f = forward, b = backward, segptr = on(:segptr),
        pseg = on(:pseg))
    return merge(NamedTuple{names}(map(on, names)), (; pairfirst = tobackend(backend, pairfirst),
        paircount = tobackend(backend, paircount), flane = tobackend(backend, staticcolumnlanes(P)),
        flen = tobackend(backend, staticcolumnlengths(P, staticlongest)),
        fpairs = tobackend(backend, staticcolumnlengths(P, staticmostpairs)), solve))
end

# the longest column (`staticlongest`) or the most pairs of a column
# (`staticmostpairs`) of each level of the factorization
staticcolumnlengths(P::StaticLUPlan, most) = Int32[most(P, view(P.cols, Int(P.levels[l]):Int(P.levels[l + 1]) - 1))
    for l in 1:P.nlevels]

# the longest of the columns `cols`, its slots
staticlongest(P::StaticLUPlan, cols) = maximum(j -> Int(P.colptr[Int(j) + 1]) - Int(P.colptr[Int(j)]), cols; init = 0)

# the most pairs one of the columns `cols` applies, those from outside its
# block
staticmostpairs(P::StaticLUPlan, cols) = maximum(cols; init = 0) do j
    b = Int(P.blockof[Int(j)])
    Int(P.pairptr[Int(j) + 1]) - Int(P.pairptr[Int(j)]) - (b == 0 ? 0 : Int(j) - Int(P.bstart[b]))
end

# The lanes a column's updates take at each level of the factorization,
# `2^shift` of at most a warp (see `columnshift`), the level's columns
# dealt to the group's `threads` in turn.
staticcolumnlanes(P::StaticLUPlan; threads::Int = STATICLUGROUP) =
    Int32[columnshift(P, view(P.cols, Int(P.levels[l]):Int(P.levels[l + 1]) - 1), threads) for l in 1:P.nlevels]

# The shift that leaves the longest load of the columns `cols`, dealt to
# `threads >> shift` slots in turn, the least: a column's load its pairs'
# targets over its lanes, rounded up pair by pair; the fewest lanes on a tie.
function columnshift(P::StaticLUPlan, cols, threads::Int)
    best, chosen = typemax(Int), 0
    loads = zeros(Int, threads)
    for shift in 0:trailing_zeros(STATICWARP)
        slots = threads >> shift
        fill!(loads, 0)
        for (q, j) in enumerate(cols)
            j = Int(j)
            b = Int(P.blockof[j])
            p1 = Int(P.pairptr[j + 1]) - 1
            b == 0 || (p1 -= j - Int(P.bstart[b]))
            for p in Int(P.pairptr[j]):p1
                k = Int(P.pairk[p])
                loads[mod1(q, slots)] += cld(Int(P.colptr[k + 1]) - Int(P.diag[k]) - 1, 1 << shift)
            end
        end
        m = maximum(loads)
        if m < best
            best, chosen = m, shift
        end
    end
    return chosen
end

# The program of the factorization split over at most `ctas` blocks per
# condition: the parts dealt to the blocks in runs of consecutive parts
# (see `staticruns`), `nb` of them, and for each level and block its parts' columns (`acols`
# from `aptr[(level - 1) nb + block]`), their lanes (`ashift`), the
# longest of them and the most pairs of one (`alen`, `apairs`) and its
# parts' dense blocks (`ablocks` from `abptr`); for each level the top's
# columns (`tcols` from `tptr`), a warp each, dealt to the blocks in turn,
# the longest of them and the most pairs of one (`tlen`, `tpairs`), and
# its dense blocks (`tblocks` from `tbptr`), dealt to the blocks in turn.
function staticfactorprogram(P::StaticLUPlan, ctas::Int; threads::Int = STATICLUGROUP)
    runs = staticruns(P.partweight, ctas)
    nb = length(runs)
    runof = zeros(Int, P.parts)
    for (r, run) in enumerate(runs)
        runof[run] .= r
    end
    owner = j -> (p = Int(P.rowpart[j]); p > P.parts ? 0 : runof[p])
    acols, aptr, ashift, alen, apairs, ablocks, abptr = Int32[], Int32[1], Int32[], Int32[], Int32[], Int32[], Int32[1]
    tcols, tptr, tlen, tpairs, tblocks, tbptr = Int32[], Int32[1], Int32[], Int32[], Int32[], Int32[1]
    for level in 1:P.nlevels
        cols = [Int(P.cols[i]) for i in Int(P.levels[level]):Int(P.levels[level + 1]) - 1]
        blocks = [Int(P.lblocks[i]) for i in Int(P.lblockptr[level]):Int(P.lblockptr[level + 1]) - 1]
        for r in 1:nb
            mine = filter(j -> owner(j) == r, cols)
            append!(acols, mine)
            push!(aptr, length(acols) + 1)
            push!(ashift, columnshift(P, mine, threads))
            push!(alen, staticlongest(P, mine))
            push!(apairs, staticmostpairs(P, mine))
            own = filter(b -> owner(Int(P.bstart[b])) == r, blocks)
            append!(ablocks, own)
            push!(abptr, length(ablocks) + 1)
        end
        top = filter(j -> owner(j) == 0, cols)
        append!(tcols, top)
        push!(tptr, length(tcols) + 1)
        push!(tlen, staticlongest(P, top))
        push!(tpairs, staticmostpairs(P, top))
        append!(tblocks, filter(b -> owner(Int(P.bstart[b])) == 0, blocks))
        push!(tbptr, length(tblocks) + 1)
    end
    return (; nb, acols, aptr, ashift, alen, apairs, ablocks, abptr, tcols, tptr, tlen, tpairs, tblocks, tbptr)
end

# the elimination tree of the symmetric pattern whose column `k` holds
# the rows `rows[ptr[k]:ptr[k + 1] - 1]` above its diagonal (repeats
# allowed), by Liu's algorithm with path compression, `parent[j]` zero at
# a root
function staticetree(ptr::Vector{Int}, rows::Vector{Int})
    n = length(ptr) - 1
    parent, ancestor = zeros(Int, n), zeros(Int, n)
    for k in 1:n, e in ptr[k]:ptr[k + 1] - 1
        i = rows[e]
        while i != 0 && i < k
            next = ancestor[i]
            ancestor[i] = k
            next == 0 && (parent[i] = k)
            i = next
        end
    end
    return parent
end

# the lanes, as a power of two, which sum each of `nrows` rows of at most
# `longest` products together, at most `STATICLANES`: those whose rounds
# of a solve's rows, by a block of `STATICSOLVETHREADS` threads, take the
# fewest dependent steps, the products of the longest row over its lanes
# and the pairwise sums of their partial sums, the fewer lanes on a tie
function staticlanes(longest::Int, nrows::Int)
    best, bestshift = typemax(Int), 0
    shift = 0
    while (1 << shift) <= STATICLANES
        steps = cld(nrows, STATICSOLVETHREADS >> shift)*(cld(longest, 1 << shift) + shift)
        steps < best && ((best, bestshift) = (steps, shift))
        shift += 1
    end
    return bestshift
end

# the rows of each level, `lev[i]` that of row `i`: the pointers of the
# levels into the rows taken level after level, in order within each
function staticgroups(lev::Vector{Int})
    nl = maximum(lev; init = 0)
    counts = zeros(Int, nl)
    for l in lev
        counts[l] += 1
    end
    return nl, cumsum(vcat(1, counts)), sortperm(lev; alg = Base.Sort.DEFAULT_STABLE)
end

# The lanes of each level of a substitution whose positions `ptr[l]:ptr[l
# + 1] - 1` are at level `l`, position `t` with `len[t]` entries outside
# its block and in a dense block of `bsize[t]` rows (zero outside blocks):
# the shift of the lanes summing those entries, and of those taking the
# inverses of the level's blocks, negative where it holds none; whether
# the level is narrow, its rows' lanes, in both passes, a warp at most;
# and the critical path, per level the products along its longest row
# over its lanes and the steps of their sum.
function staticlevellanes(ptr::Vector{Int}, len::Vector{Int}, bsize::Vector{Int})
    nl = length(ptr) - 1
    shifts, bshifts, narrow = zeros(Int, nl), fill(-1, nl), zeros(Int, nl)
    path = 0
    for l in 1:nl
        ts = ptr[l]:ptr[l + 1] - 1
        longest = maximum((len[t] for t in ts); init = 0)
        shifts[l] = staticlanes(longest, length(ts))
        path += cld(length(ts), STATICSOLVETHREADS >> shifts[l])*(cld(longest, 1 << shifts[l]) + shifts[l]) + 1
        widest = maximum((bsize[t] for t in ts); init = 0)
        if widest > 0
            bshifts[l] = staticlanes(widest, length(ts))
            path += cld(length(ts), STATICSOLVETHREADS >> bshifts[l])*(cld(widest, 1 << bshifts[l]) + bshifts[l]) + 1
        end
        narrow[l] = (length(ts) << max(shifts[l], bshifts[l])) <= STATICWARP
    end
    return shifts, bshifts, narrow, path
end

# The split of the substitutions of a factorization whose elimination
# tree is `parent`, with `lcptr[c + 1] - lcptr[c]` rows of L below column
# `c` and the dense block of each row from `first[i]` to `last[i]` (the
# row alone outside blocks), for at most `most` blocks of threads per
# condition: the tree's nodes are the blocks and the rows outside them,
# each weighing its columns' entries of L and of U and its rows; from the
# roots, the heaviest subtree is moved to the top in turn, its children
# becoming subtrees, while it has children and they leave at most `most`
# subtrees, and each subtree at the last move that leaves two or more is
# a part.
# The top is closed upwards: it holds every ancestor of its rows. Returns
# each row's part (`parts + 1` for the top), the parts, numbered by their
# first rows, each part's weight, and for each row the first and the last
# part below its node (its own part outside the top); nothing where no
# move leaves two subtrees.
function staticcut(parent::Vector{Int}, lcptr::Vector{Int}, first::Vector{Int}, last::Vector{Int}, most::Int)
    n = length(parent)
    most >= 2 || return nothing
    sub = zeros(Int, n)
    # each node's parent node (zero at a root), the nodes from their first
    # rows in order
    up = zeros(Int, n)
    roots = Int[]
    a = 1
    while a <= n
        b = last[a]
        for c in a:b
            sub[a] += 1 + 2(lcptr[c + 1] - lcptr[c])
        end
        if parent[b] == 0
            push!(roots, a)
        else
            q = first[parent[b]]
            up[a] = q
            sub[q] += sub[a]
        end
        a = b + 1
    end
    # each node's children, in order, from `cptr[u]`
    cptr = zeros(Int, n + 1)
    for a in 1:n
        up[a] == 0 || (cptr[up[a] + 1] += 1)
    end
    cumsum!(cptr, cptr)
    cind = Vector{Int}(undef, cptr[n + 1])
    next = copy(cptr)
    for a in 1:n
        q = up[a]
        q == 0 && continue
        next[q] += 1
        cind[next[q]] = a
    end
    children = u -> view(cind, cptr[u] + 1:cptr[u + 1])
    heap = copy(roots)
    taken = Int[]
    cut = length(heap) >= 2 ? 0 : -1
    cut == 0 && length(heap) > most && return nothing
    while !isempty(heap)
        k = argmax(j -> sub[heap[j]], eachindex(heap))
        u = heap[k]
        (isempty(children(u)) || length(heap) - 1 + length(children(u)) > most) && break
        deleteat!(heap, k)
        push!(taken, u)
        append!(heap, children(u))
        length(heap) >= 2 && (cut = length(taken))
    end
    cut < 0 && return nothing
    resize!(taken, cut)
    # the subtrees left, by their first rows: each node's part from its
    # parent's, the nodes from the last
    istop = falses(n)
    for u in taken
        istop[u:last[u]] .= true
    end
    root = falses(n)
    for u in taken, c in children(u)
        istop[c] || (root[c] = true)
    end
    for r in roots
        istop[r] || (root[r] = true)
    end
    part = zeros(Int, n)
    nodes = Int[]
    a = 1
    while a <= n
        push!(nodes, a)
        a = last[a] + 1
    end
    for a in Iterators.reverse(nodes)
        istop[a] && continue
        part[a] = root[a] ? a : part[first[parent[last[a]]]]
    end
    # the parts numbered by their first rows
    lowest = Dict{Int, Int}()
    for a in nodes
        istop[a] || haskey(lowest, part[a]) || (lowest[part[a]] = a)
    end
    order = sort!(collect(keys(lowest)); by = r -> lowest[r])
    number = Dict(r => k for (k, r) in enumerate(order))
    parts = length(order)
    rowpart = zeros(Int, n)
    plo, phi = zeros(Int, n), zeros(Int, n)
    lo, hi = fill(typemax(Int), n), zeros(Int, n)
    for a in nodes
        if istop[a]
            rowpart[a:last[a]] .= parts + 1
        else
            p = number[part[a]]
            rowpart[a:last[a]] .= p
            lo[a], hi[a] = p, p
        end
        if parent[last[a]] != 0
            q = first[parent[last[a]]]
            lo[q], hi[q] = min(lo[q], lo[a]), max(hi[q], hi[a])
        end
    end
    for a in nodes
        plo[a:last[a]] .= lo[a]
        phi[a:last[a]] .= hi[a]
    end
    weight = [sub[r] for r in order]
    return rowpart, parts, weight, plo, phi
end

# The substitutions' layout (see `StaticLUPlan`) of the factors whose rows
# of L have their entries outside their blocks in `lrow` and those of U in
# `urow` (row `i`'s slots and columns from `ptr[i]` to `ptr[i + 1] - 1`,
# columns ascending), split by `cut` (of `staticcut`, or nothing), with the
# blocks `bstart`, `bstop` (`blockof` the block of each row) and their
# inverses from `invoff`.
function staticsolvelayout(n::Int, lrow, urow, blockof::Vector{Int}, bstart::Vector{Int}, bstop::Vector{Int},
        invoff::Vector{Int}, cut)
    rowpart, parts, weight, plo, phi = isnothing(cut) ? (ones(Int, n), 1, [0], ones(Int, n), ones(Int, n)) : cut
    istop = i -> rowpart[i] > parts
    # the rows of either substitution by level: a row (a dense block's rows
    # together) one level after the deepest row of its own side (the
    # parts' or the top's) whose entries it reads outside its block; in the
    # forward substitution, a row without entries outside a dense block and
    # in none takes no level
    flev = zeros(Int, n)
    i = 1
    while i <= n
        b = blockof[i]
        last = b == 0 ? i : bstop[b] - 1
        deps, work = 0, b != 0
        for r in i:last, q in lrow.ptr[r]:lrow.ptr[r + 1] - 1
            k = lrow.col[q]
            work = true
            istop(k) == istop(r) && (deps = max(deps, flev[k]))
        end
        flev[i:last] .= work ? deps + 1 : 0
        i = last + 1
    end
    blev = zeros(Int, n)
    i = n
    while i >= 1
        b = blockof[i]
        first = b == 0 ? i : bstart[b]
        deps = 0
        for r in first:i, q in urow.ptr[r]:urow.ptr[r + 1] - 1
            k = urow.col[q]
            istop(k) == istop(r) && (deps = max(deps, blev[k]))
        end
        blev[first:i] .= deps + 1
        i = first - 1
    end
    nfpart = maximum((flev[i] for i in 1:n if !istop(i)); init = 0)
    nbtop = maximum((blev[i] for i in 1:n if istop(i)); init = 0)
    # the forward levels: the parts', then the top's; the backward ones:
    # the top's, then the parts'; a level's rows by part, the top's by the
    # first part below them
    flevel = [flev[i] == 0 ? 0 : istop(i) ? nfpart + flev[i] : flev[i] for i in 1:n]
    blevel = [istop(i) ? blev[i] : nbtop + blev[i] for i in 1:n]
    key = i -> istop(i) ? plo[i] : rowpart[i]
    frow = sort!([i for i in 1:n if flevel[i] > 0]; by = i -> (flevel[i], key(i), i))
    brow = sort!(collect(1:n); by = i -> (blevel[i], key(i), i))
    levelptr = (rows, lev) -> begin
        nl = maximum((lev[i] for i in rows); init = 0)
        counts = zeros(Int, nl)
        for i in rows
            counts[lev[i]] += 1
        end
        cumsum(vcat(1, counts))
    end
    fptr, bptr = levelptr(frow, flevel), levelptr(brow, blevel)
    fpos, bpos = zeros(Int, n), zeros(Int, n)
    fpos[frow] .= eachindex(frow)
    bpos[brow] .= eachindex(brow)
    # the forward entries: each position's own, then the segments
    feptr, fecol, lslot = [1], sizehint!(Int32[], length(lrow.col)), sizehint!(Int32[], length(lrow.col))
    fseg, segentries = [1], Vector{Tuple{Int, Vector{Tuple{Int, Int}}}}()
    for i in frow
        own = lrow.ptr[i]:lrow.ptr[i + 1] - 1
        if istop(i)
            byparts = sort!([(rowpart[lrow.col[q]], lrow.col[q], lrow.slot[q]) for q in own if !istop(lrow.col[q])])
            own = [q for q in own if istop(lrow.col[q])]
            e = 1
            while e <= length(byparts)
                p = byparts[e][1]
                run = Tuple{Int, Int}[]
                while e <= length(byparts) && byparts[e][1] == p
                    push!(run, (byparts[e][3], byparts[e][2]))
                    e += 1
                end
                push!(segentries, (p, run))
            end
        end
        for q in own
            push!(lslot, lrow.slot[q])
            push!(fecol, lrow.col[q])
        end
        push!(feptr, length(lslot) + 1)
        push!(fseg, length(segentries) + 1)
    end
    nseg = length(segentries)
    segptr = [length(lslot) + 1]
    for (_, run) in segentries
        for (s, k) in run
            push!(lslot, s)
            push!(fecol, k)
        end
        push!(segptr, length(lslot) + 1)
    end
    segpart = [p for (p, _) in segentries]
    pseg = sortperm(segpart; alg = Base.Sort.DEFAULT_STABLE)
    pptr = cumsum(vcat(1, [count(==(p), segpart) for p in 1:parts]))
    beptr, becol, uslot = [1], sizehint!(Int32[], length(urow.col)), sizehint!(Int32[], length(urow.col))
    for i in brow
        for q in urow.ptr[i]:urow.ptr[i + 1] - 1
            push!(uslot, urow.slot[q])
            push!(becol, urow.col[q])
        end
        push!(beptr, length(uslot) + 1)
    end
    # each position's block entries: the inverse's row of its block from
    # its first entry, its length (negative outside blocks)
    blockentries = (rows, backward) -> begin
        first, len = zeros(Int, length(rows)), fill(-1, length(rows))
        for (t, i) in enumerate(rows)
            b = blockof[i]
            b == 0 && continue
            s = bstop[b] - bstart[b]
            rr = i - bstart[b]
            first[t] = invoff[b] + rr*s + (backward ? rr : 0)
            len[t] = backward ? s - rr : rr
        end
        first, len
    end
    fdinv, fdlen = blockentries(frow, false)
    bdinv, bdlen = blockentries(brow, true)
    bsize = i -> blockof[i] == 0 ? 0 : bstop[blockof[i]] - bstart[blockof[i]]
    fshift, fbshift, fnarrow, _ = staticlevellanes(fptr, diff(feptr), bsize.(frow))
    bshift, bbshift, bnarrow, _ = staticlevellanes(bptr, diff(beptr), bsize.(brow))
    scratch = (ptr, bsh) -> maximum((ptr[l + 1] - ptr[l] for l in eachindex(bsh) if bsh[l] >= 0); init = 0)
    nscratch = max(scratch(fptr, fbshift), scratch(bptr, bbshift))
    segshift = staticlanes(maximum(diff(segptr); init = 0), nseg)
    return (; parts, nfpart, nbtop, nscratch, segshift, fptr, frow, fpos, feptr, fecol, fseg, fdinv, fdlen, fshift,
        fbshift, fnarrow, segptr, pptr, pseg, bptr, brow, bpos, beptr, becol, bdinv, bdlen, bshift, bbshift, bnarrow,
        lslot, uslot, rowpart, plo, phi, partweight = weight)
end

# The structure of the factorization of `B`'s pattern on the diagonal
# pivots, given as the rows `brow` and columns `bcol` of the stored values
# of `A` placed in `B`: the elimination tree of the symmetric pattern of
# `B + B'`, the columns of each row's entries of L left of the diagonal
# and the rows of each column's below it (each list in one vector, from
# its pointers), the dense diagonal blocks (`blockof`, `bstart`, `bstop`),
# the level of each row (`level`, a block's rows together), and the
# dependent products along the longest chain of the two substitutions on
# the levels of the rows forward and backward (see `StaticLUPlan`), by
# which sequences are compared before one is planned.
function staticstructure(n::Int, brow::Vector{Int}, bcol::Vector{Int})
    # each column's rows above its diagonal in the pattern of `B + B'`
    uptr = zeros(Int, n + 1)
    for e in eachindex(brow)
        brow[e] == bcol[e] || (uptr[max(brow[e], bcol[e]) + 1] += 1)
    end
    staticpointers!(uptr)
    urows = Vector{Int}(undef, uptr[n + 1] - 1)
    next = uptr[1:n]
    for e in eachindex(brow)
        r, c = brow[e], bcol[e]
        r == c && continue
        k = max(r, c)
        urows[next[k]] = min(r, c)
        next[k] += 1
    end
    parent = staticetree(uptr, urows)
    # the columns of each row of L (`lrind` from `lrptr`), by the reach of
    # the row's entries up the tree, ascending, and the rows of each column
    # (`lcind` from `lcptr`), ascending
    mark = zeros(Int, n)
    lrptr = Vector{Int}(undef, n + 1)
    lrptr[1] = 1
    lrind = Int[]
    for k in 1:n
        mark[k] = k
        for e in uptr[k]:uptr[k + 1] - 1
            i = urows[e]
            while i < k && mark[i] != k
                push!(lrind, i)
                mark[i] = k
                i = parent[i]
            end
        end
        lrptr[k + 1] = length(lrind) + 1
        sort!(view(lrind, lrptr[k]:lrptr[k + 1] - 1))
    end
    lcptr = zeros(Int, n + 1)
    for j in lrind
        lcptr[j + 1] += 1
    end
    staticpointers!(lcptr)
    lcind = Vector{Int}(undef, length(lrind))
    next .= view(lcptr, 1:n)
    for k in 1:n, q in lrptr[k]:lrptr[k + 1] - 1
        j = lrind[q]
        lcind[next[j]] = k
        next[j] += 1
    end
    # the fundamental supernodes of at least the fewest columns, split at
    # the most
    blockof = zeros(Int, n)
    bstart, bstop = Int[], Int[]
    j = 1
    while j <= n
        e = j
        while e < n && e - j + 1 < STATICBLOCKMOST && parent[e] == e + 1 &&
                lcptr[e + 1] - lcptr[e] == lcptr[e + 2] - lcptr[e + 1] + 1
            e += 1
        end
        if e - j + 1 >= STATICBLOCKLEAST
            push!(bstart, j)
            push!(bstop, e + 1)
            blockof[j:e] .= length(bstart)
        end
        j = e + 1
    end
    # the block's own rows are the last entries of a row of L and the
    # first of a row of U: they are left to its inverses
    inblock = (i, k) -> blockof[i] != 0 && blockof[i] == blockof[k]
    # the levels of the rows, a block's rows at the level of its rows'
    # entries outside it, forward in order and backward in reverse
    level = zeros(Int, n)
    i = 1
    while i <= n
        b = blockof[i]
        last = b == 0 ? i : bstop[b] - 1
        deps = 0
        for r in i:last, q in lrptr[r]:lrptr[r + 1] - 1
            inblock(r, lrind[q]) || (deps = max(deps, level[lrind[q]]))
        end
        level[i:last] .= deps + 1
        i = last + 1
    end
    blevel = zeros(Int, n)
    i = n
    while i >= 1
        b = blockof[i]
        first = b == 0 ? i : bstart[b]
        deps = 0
        for r in first:i, q in lcptr[r]:lcptr[r + 1] - 1
            inblock(r, lcind[q]) || (deps = max(deps, blevel[lcind[q]]))
        end
        blevel[first:i] .= deps + 1
        i = first - 1
    end
    _, levels, cols = staticgroups(level)
    _, blevels, brows = staticgroups(blevel)
    # the critical path of the substitutions on these levels, each row's
    # entries outside its block
    rowsize = i -> blockof[i] == 0 ? 0 : bstop[blockof[i]] - bstart[blockof[i]]
    lout = [count(q -> !inblock(i, lrind[q]), lrptr[i]:lrptr[i + 1] - 1) for i in cols]
    uout = [count(q -> !inblock(i, lcind[q]), lcptr[i]:lcptr[i + 1] - 1) for i in brows]
    _, _, _, fpath = staticlevellanes(levels, lout, rowsize.(cols))
    _, _, _, bpath = staticlevellanes(blevels, uout, rowsize.(brows))
    return (; parent, lrptr, lrind, lcptr, lcind, blockof, bstart, bstop, level, path = fpath + bpath)
end

# the pointers of runs counted by `ptr[k + 1]`, in place: run `k` from
# `ptr[k]` to `ptr[k + 1] - 1`
function staticpointers!(ptr::Vector{Int})
    ptr[1] = 1
    for k in 2:length(ptr)
        ptr[k] += ptr[k - 1]
    end
    return ptr
end

# The symbolic factorization of `B`'s pattern, given as the rows `brow`
# and columns `bcol` of the stored values of `A` placed in `B`, on the
# diagonal pivots, whose structure is `T` (see `staticstructure`): the
# plan, with the permutations `rowperm` and `colperm` it was formed under,
# its substitutions split for at most `most` blocks of threads per
# condition, and the bound of each column's pivot, none without values.
function staticsymbolic(n::Int, brow::Vector{Int}, bcol::Vector{Int}, rowperm, colperm, dissected::Bool, most::Int,
        T; pivotbound::Vector{Float64} = fill(Inf, n))
    (; parent, lrptr, lrind, lcptr, lcind, blockof, bstart, bstop, level, path) = T
    nblocks = length(bstart)
    inblock = (i, k) -> blockof[i] != 0 && blockof[i] == blockof[k]
    # each column's slots
    colptr = Vector{Int}(undef, n + 1)
    diag = Vector{Int}(undef, n)
    colptr[1] = 1
    for j in 1:n
        diag[j] = colptr[j] + lrptr[j + 1] - lrptr[j]
        colptr[j + 1] = diag[j] + 1 + lcptr[j + 1] - lcptr[j]
    end
    nslots = colptr[n + 1] - 1
    slotrow = Vector{Int32}(undef, nslots)
    for j in 1:n
        slotrow[colptr[j]:diag[j] - 1] .= view(lrind, lrptr[j]:lrptr[j + 1] - 1)
        slotrow[diag[j]] = j
        slotrow[diag[j] + 1:colptr[j + 1] - 1] .= view(lcind, lcptr[j]:lcptr[j + 1] - 1)
    end
    # the entries of each row of L and of U outside its block, slot and
    # column, columns ascending, each list in one vector from its pointers
    lrow = (ptr = zeros(Int, n + 1), slot = Int[], col = Int[])
    urow = (ptr = zeros(Int, n + 1), slot = Int[], col = Int[])
    for i in 1:n
        lrow.ptr[i + 1] = count(q -> !inblock(i, lrind[q]), lrptr[i]:lrptr[i + 1] - 1)
        urow.ptr[i + 1] = count(q -> !inblock(i, lcind[q]), lcptr[i]:lcptr[i + 1] - 1)
    end
    for r in (lrow, urow)
        staticpointers!(r.ptr)
        resize!(r.slot, r.ptr[n + 1] - 1)
        resize!(r.col, r.ptr[n + 1] - 1)
    end
    lnext, unext = lrow.ptr[1:n], urow.ptr[1:n]
    # the updates of each column, the entries of L and U outside the
    # blocks by row, and the place of each value of `B`
    where = zeros(Int, n)
    pairptr = Vector{Int}(undef, n + 1)
    npairs = length(lrind)
    ntargets = sum((lcptr[k + 1] - lcptr[k] for k in lrind); init = 0)
    pairslot, pairk, pairtarget = Vector{Int32}(undef, npairs), Vector{Int32}(undef, npairs), Vector{Int32}(undef, npairs)
    targets = Vector{Int32}(undef, ntargets)
    byb = zeros(Int, length(brow))
    order = sortperm(bcol)
    o = 1
    p = 0
    t = 0
    pairptr[1] = 1
    for j in 1:n
        for (m, q) in enumerate(lrptr[j]:lrptr[j + 1] - 1)
            i = lrind[q]
            where[i] = colptr[j] + m - 1
            if !inblock(i, j)
                urow.slot[unext[i]], urow.col[unext[i]] = where[i], j
                unext[i] += 1
            end
        end
        where[j] = diag[j]
        for (m, q) in enumerate(lcptr[j]:lcptr[j + 1] - 1)
            i = lcind[q]
            where[i] = diag[j] + m
            if !inblock(i, j)
                lrow.slot[lnext[i]], lrow.col[lnext[i]] = where[i], j
                lnext[i] += 1
            end
        end
        for q in lrptr[j]:lrptr[j + 1] - 1
            k = lrind[q]
            p += 1
            pairslot[p], pairk[p], pairtarget[p] = where[k], k, t + 1
            for q2 in lcptr[k]:lcptr[k + 1] - 1
                t += 1
                targets[t] = where[lcind[q2]]
            end
        end
        pairptr[j + 1] = p + 1
        while o <= length(order) && bcol[order[o]] == j
            byb[order[o]] = where[brow[order[o]]]
            o += 1
        end
        for q in lrptr[j]:lrptr[j + 1] - 1
            where[lrind[q]] = 0
        end
        for q in lcptr[j]:lcptr[j + 1] - 1
            where[lcind[q]] = 0
        end
        where[j] = 0
    end
    nlevels, levels, cols = staticgroups(level)
    bsize = b -> bstop[b] - bstart[b]
    invoff = cumsum(vcat(1, [bsize(b)^2 for b in 1:nblocks]))
    # the substitutions' layout split for `most` blocks
    first = [blockof[i] == 0 ? i : bstart[blockof[i]] for i in 1:n]
    last = [blockof[i] == 0 ? i : bstop[blockof[i]] - 1 for i in 1:n]
    S = staticsolvelayout(n, lrow, urow, blockof, bstart, bstop, invoff, staticcut(parent, lcptr, first, last, most))
    # the blocks of each level, ascending, from `lblockptr`
    lblockptr = zeros(Int, nlevels + 1)
    for b in 1:nblocks
        lblockptr[level[bstart[b]] + 1] += 1
    end
    staticpointers!(lblockptr)
    lblocks = Vector{Int}(undef, nblocks)
    next = lblockptr[1:nlevels]
    for b in 1:nblocks
        l = level[bstart[b]]
        lblocks[next[l]] = b
        next[l] += 1
    end
    I32 = a -> convert(Vector{Int32}, a)
    return StaticLUPlan(n, nslots, nlevels, nblocks, invoff[end] - 1, I32(rowperm), I32(colperm), I32(byb),
        I32(colptr), I32(diag), I32(slotrow), I32(pairptr), I32(pairslot), I32(pairk), I32(pairtarget), I32(targets),
        I32(bstart), I32(bstop), I32(blockof), I32(invoff), I32(levels), I32(cols), I32(lblockptr), I32(lblocks),
        S.parts, S.nfpart, S.nbtop, S.nscratch, S.segshift, I32(S.fptr), I32(S.frow), I32(S.fpos),
        I32(S.feptr), I32(S.fecol), I32(S.fseg), I32(S.fdinv), I32(S.fdlen), I32(S.fshift), I32(S.fbshift),
        I32(S.fnarrow), I32(S.segptr), I32(S.pptr), I32(S.pseg), I32(S.bptr), I32(S.brow), I32(S.bpos), I32(S.beptr),
        I32(S.becol), I32(S.bdinv), I32(S.bdlen), I32(S.bshift), I32(S.bbshift), I32(S.bnarrow), I32(S.lslot),
        I32(S.uslot), I32(S.rowpart), I32(S.plo), I32(S.phi), I32(S.partweight), path, dissected, pivotbound)
end

# the rows and columns in `B = A[rowperm, colperm]` of the stored values
# of `A` at rows `arow` and columns `acol`
staticplaced(arow::Vector{Int}, acol::Vector{Int}, rowperm::Vector{Int}, colperm::Vector{Int}) =
    invperm(rowperm)[arow], invperm(colperm)[acol]

# One condition's factors on the host from the stored values `vals` of
# its matrix, into `lu` (`nslots`) and the inverted pivots `dinv` (`n`):
# every column's updates in the order of the device's, its outside
# updates and then its block's being the same sequence. Returns the first
# column whose pivot failed (see `staticinverse`), zero if none; with
# `pivottol` positive also the first whose pivot is smaller than
# `pivottol` times the largest magnitude of its column at or below the
# diagonal on the rows scaled by `rowscale`, the partial pivoting test.
function staticfactor!(lu::AbstractVector{T}, dinv::AbstractVector{T}, P::StaticLUPlan, vals::AbstractVector{T};
        pivottol::Float64 = 0.0, rowscale = nothing) where {T<:Union{Float64, ComplexF64}}
    fill!(lu, zero(T))
    @inbounds for e in eachindex(vals)
        lu[P.amap[e]] = vals[e]
    end
    failed = 0
    @inbounds for j in 1:P.n
        for p in P.pairptr[j]:P.pairptr[j + 1] - 1
            u = lu[P.pairslot[p]]
            k = P.pairk[p]
            first = P.diag[k] + 1
            off = P.pairtarget[p]
            for m in 0:Int(P.colptr[k + 1]) - 1 - first
                t = P.targets[off + m]
                lu[t] = csubmul(lu[t], lu[first + m], u)
            end
        end
        d = lu[P.diag[j]]
        inv, good = staticinverse(d, P.pivotbound[j])
        if good && pivottol > 0
            pivot = abs(d)*rowscale[P.rowperm[j]]
            big = pivot
            for s in P.diag[j] + 1:P.colptr[j + 1] - 1
                big = max(big, abs(lu[s])*rowscale[P.rowperm[P.slotrow[s]]])
            end
            good = pivot >= pivottol*big
        end
        good || (failed == 0 && (failed = j))
        good || (inv = zero(d))
        dinv[j] = inv
        for s in P.diag[j] + 1:P.colptr[j + 1] - 1
            lu[s] = cmul(lu[s], inv)
        end
    end
    return failed
end

# one condition's solve on the host into `z` from `b` with the work `w`,
# each `n`: each row's value less its products in the order of the
# plan's entries, a top row's segments each summed apart and added first,
# as one lane of the device takes them; the blocks substituted row by row
function staticsolve!(z::AbstractVector, w::AbstractVector{T}, P::StaticLUPlan, lu::AbstractVector{T},
        dinv::AbstractVector{T}, b::AbstractVector) where {T<:Union{Float64, ComplexF64}}
    @inbounds begin
        for i in 1:P.n
            w[i] = b[P.rowperm[i]]
        end
        for i in 1:P.n
            t = P.fpos[i]
            t == 0 && continue
            acc = w[i]
            for s in P.fseg[t]:P.fseg[t + 1] - 1
                part = zero(T)
                for e in P.segptr[s]:P.segptr[s + 1] - 1
                    part -= lu[P.lslot[e]]*w[P.fecol[e]]
                end
                acc += part
            end
            for e in P.feptr[t]:P.feptr[t + 1] - 1
                acc -= lu[P.lslot[e]]*w[P.fecol[e]]
            end
            b0 = P.blockof[i]
            if b0 != 0
                for k in P.bstart[b0]:i - 1
                    acc -= lu[P.diag[k] + (i - k)]*w[k]
                end
            end
            w[i] = acc
        end
        for i in P.n:-1:1
            t = P.bpos[i]
            acc = w[i]
            for e in P.beptr[t]:P.beptr[t + 1] - 1
                acc -= lu[P.uslot[e]]*w[P.becol[e]]
            end
            b0 = P.blockof[i]
            if b0 != 0
                for k in i + 1:P.bstop[b0] - 1
                    acc -= lu[P.diag[k] - (k - i)]*w[k]
                end
            end
            w[i] = acc*dinv[i]
        end
        for i in 1:P.n
            z[P.colperm[i]] = w[i]
        end
    end
    return z
end

# The static sequence for the pattern whose stored values sit at `arow`,
# `acol`, from the values `vals0` of its zero-phase matrix: the nested
# dissection of the symmetric pattern by METIS, where its substitutions'
# critical path is shorter than that of KLU's sequence and it keeps every
# diagonal pivot of the zero-phase matrix within `pivottol` of its column
# on KLU's row scaling, else KLU's ordering and pivots of that matrix;
# its substitutions split for at most `most` blocks of threads per
# condition (see `staticcut`), and its pivots bounded on the zero-phase
# matrix's rows (see `staticpivotbound`). The sequences are compared on
# their structures; only the one taken is planned.
function staticluplan(n::Int, arow::Vector{Int}, acol::Vector{Int}, vals0::Vector{T};
        pivottol::Float64 = STATICPIVOTTOL, most::Int = 1) where {T<:Union{Float64, ComplexF64}}
    A0 = sparse(arow, acol, vals0, n, n)
    At = sparse(transpose(A0))
    rowmax = [maximum(abs, view(nonzeros(At), nzrange(At, i)); init = 0.0) for i in 1:n]
    F = KLU.klu(A0)
    kb = staticplaced(arow, acol, F.p, F.q)
    kt = staticstructure(n, kb...)
    klu = () -> staticsymbolic(n, kb..., F.p, F.q, false, most, kt; pivotbound = staticpivotbound(rowmax, F.p))
    nd = staticdissection(A0)
    isnothing(nd) && return klu()
    db = staticplaced(arow, acol, nd, nd)
    dt = staticstructure(n, db...)
    dt.path < kt.path || return klu()
    plan = staticsymbolic(n, db..., nd, nd, true, most, dt; pivotbound = staticpivotbound(rowmax, nd))
    rowscale = [1/max(r, floatmin()) for r in rowmax]
    lu, dinv = zeros(T, plan.nslots), zeros(T, n)
    staticfactor!(lu, dinv, plan, vals0; pivottol, rowscale) == 0 || return klu()
    return plan
end

# The square of the largest magnitude of each pivot of the sequence whose
# `j`th pivot is on row `rowperm[j]`: KLU's growth test of a
# refactorization (`klurefactor!`), the pivots of the matrix whose rows
# are scaled to a largest entry of one at most `1/REUSEDPIVOTTOL`, on the
# rows' largest magnitudes `rowmax` of the zero-phase matrix the sequence
# is chosen from, which the plan keeps for every matrix it factorizes.
staticpivotbound(rowmax::Vector{Float64}, rowperm) = [(rowmax[i]/REUSEDPIVOTTOL)^2 for i in rowperm]

# METIS's nested dissection of the symmetric pattern of `A`, or nothing
# where CHOLMOD cannot form it
function staticdissection(A::SparseMatrixCSC)
    n = size(A, 1)
    n <= 1 && return nothing
    S = _symmetricpattern(A)
    perm = Vector{Int64}(undef, n)
    ok = try
        LibSuiteSparse.cholmod_l_metis(CHOLMOD.Sparse(S, 1), C_NULL, 0, true, perm, CHOLMOD.getcommon())
    catch e
        e isa CHOLMOD.CHOLMODException || rethrow()
        0
    end
    ok == 1 || return nothing
    return Vector{Int}(perm .+ 1)
end

# `a - v x`, `a + v x` and `a d` by fused multiply-adds, so that the
# batched LU rounds alike on the host and on a device, whose compiler
# would otherwise fuse the products as it chose; and the squared
# magnitude of a pivot alike
@inline csubmul(a::ComplexF64, v::ComplexF64, x::ComplexF64) =
    ComplexF64(fma(imag(v), imag(x), fma(-real(v), real(x), real(a))),
        fma(-imag(v), real(x), fma(-real(v), imag(x), imag(a))))
@inline cmuladd(a::ComplexF64, v::ComplexF64, x::ComplexF64) =
    ComplexF64(fma(-imag(v), imag(x), fma(real(v), real(x), real(a))),
        fma(imag(v), real(x), fma(real(v), imag(x), imag(a))))
@inline cmul(a::ComplexF64, d::ComplexF64) =
    ComplexF64(fma(real(a), real(d), -imag(a)*imag(d)), fma(real(a), imag(d), imag(a)*real(d)))
@inline csubmul(a::Float64, v::Float64, x::Float64) = fma(-v, x, a)
@inline cmuladd(a::Float64, v::Float64, x::Float64) = fma(v, x, a)
@inline cmul(a::Float64, d::Float64) = a*d
@inline staticabs2(d::ComplexF64) = fma(real(d), real(d), imag(d)*imag(d))
@inline staticabs2(d::Float64) = d*d

# the pivot of column `j` of condition `c` of the plan's arrays `P`
# inverted into `dinv`, zero and the column stored in `status` where it
# fails (see `staticinverse`)
@inline function staticpivot!(dinv, status, lu, P, j, c)
    @inbounds begin
        inv, good = staticinverse(lu[Int(P.diag[j]), c], P.pivotbound[j])
        good || (status[c] = Int32(j))
        dinv[j, c] = inv
    end
    return nothing
end

# The inverse of pivot `d`, through one reciprocal of its squared
# magnitude, and whether it passes: a pivot fails where it is zero or its
# inverse is not representable (a squared magnitude or its reciprocal not
# finite, a nonfinite entry of the matrix included), or where its squared
# magnitude exceeds `bound`, the growth test (see `staticpivotbound`).
@inline function staticinverse(d, bound)
    m2 = staticabs2(d)
    r = 1/m2
    good = m2 > 0 && isfinite(m2) && isfinite(r) && m2 <= bound
    return (good ? conj(d)*r : zero(d)), good
end

# One workgroup per block and condition of `conds`: the inverses of the
# block's triangles, `I - L⁻¹` (the negated strict lower part of `L⁻¹`)
# and `U⁻¹`, a column of each per work item, into `linv` and `uinv` by
# rows, as the substitutions read them; each entry's products in the order
# a column's substitution takes them, ascending forward and descending
# backward, as the device's factorization forms the inverses of the blocks
# it holds in `room` entries of shared memory (see `staticpanelroom`),
# which are skipped here.
@kernel function staticinvertkernel!(linv, uinv, @Const(lu), @Const(dinv), @Const(conds), P, nblocks, room)
    g = @index(Group, Linear)
    t = @index(Local, Linear)
    @inbounds begin
        b = (g - 1) % nblocks + 1
        c = Int(conds[(g - 1) ÷ nblocks + 1])
        r0 = Int(P.bstart[b])
        s = Int(P.bstop[b]) - r0
        off = Int(P.invoff[b])
        cc = staticpanelroom(s, Int(P.colptr[r0 + 1]) - Int(P.diag[r0])) <= room ? s : t - 1
        while cc < s
            # column `cc` of L⁻¹, whose diagonal is one: its rows below
            # by forward substitution, stored negated
            for r in cc + 1:s - 1
                acc = lu[Int(P.diag[r0 + cc]) + (r - cc), c]
                for k in cc + 1:r - 1
                    acc = csubmul(acc, lu[Int(P.diag[r0 + k]) + (r - k), c], linv[off + k*s + cc, c])
                end
                linv[off + r*s + cc, c] = acc
            end
            # column `cc` of U⁻¹, from its diagonal up
            uinv[off + cc*s + cc, c] = dinv[r0 + cc, c]
            for r in cc - 1:-1:0
                acc = zero(eltype(uinv))
                for k in cc:-1:r + 1
                    acc = cmuladd(acc, lu[Int(P.diag[r0 + k]) - (k - r), c], uinv[off + k*s + cc, c])
                end
                uinv[off + r*s + cc, c] = -dinv[r0 + r, c]*acc
            end
            cc += STATICLUGROUP
        end
    end
end

# The entries of shared memory the device's factorization takes for a
# dense block of `s` columns and a panel of `m` rows (see the extension's
# `factorblocks!`): its panel, its pivots' inverses, and a column of
# scratch for each warp of a group of `STATICLUGROUP` threads.
staticpanelroom(s::Int, m::Int) = s*m + s + (STATICLUGROUP ÷ STATICWARP)*s
# whether a block's panel of the plan needs more shared memory than `room`
function panelsexceed(plan, room)
    for b in 1:plan.nblocks
        r0 = Int(plan.bstart[b])
        staticpanelroom(Int(plan.bstop[b]) - r0, Int(plan.colptr[r0 + 1]) - Int(plan.diag[r0])) > room && return true
    end
    return false
end

# The entries of L and of U outside the blocks copied from the factors
# into the order of the substitutions' positions, `lval` and `uval` (the
# forward one's segments after its positions' own entries), so that the
# lanes of a row in a substitution read consecutive values: one work item
# per entry and condition of `conds`.
@kernel function staticrowskernel!(lval, uval, @Const(lu), @Const(conds), @Const(lslot), @Const(uslot))
    e, g = @index(Global, NTuple)
    @inbounds begin
        c = Int(conds[g])
        e <= length(lslot) && (lval[e, c] = lu[Int(lslot[e]), c])
        e <= length(uslot) && (uval[e, c] = lu[Int(uslot[e]), c])
    end
end

# The stage matrices of a batch factorized on the static sequence of
# `plan`: every condition's assembled values (`values`, a column each, in
# the order of the stage pattern's stored values on the backend), its
# factors and inverted pivots, the inverses of its blocks, and the solve's
# work, a column per right hand side, sized at the first solve of each
# count; on a device also the plan's arrays, the conditions a launch
# factorizes and each one's failed pivot, a zero per condition, which a
# solve skipping none passes as its skipped conditions, the solve's route
# for the current count of right-hand sides (see `staticprograms`) and the
# factorization's for each count of conditions (see
# `staticfactorprogram`), which the device's extension sets up; and on a
# device under the solve's default, whether a condition whose static pivot
# fails moves to cuDSS, the conditions which have, in order, and their
# cuDSS batch, or nothing without any (see `recovery!`).
mutable struct StaticBatchFactor{P, M, S} <: AbstractBatchFactor
    ncolumns::Int
    plan::StaticLUPlan{Vector{Int32}}
    device::P
    values::M
    lu::M
    dinv::M
    linv::M
    uinv::M
    lval::M
    uval::M
    work::M
    status::S
    conds::S
    noskip::S
    route::Any
    factorroutes::Any
    recover::Bool
    moved::Vector{Int}
    rescue::Any
end

# The parts of weights `w` in runs of consecutive parts, at most `ctas`
# runs, the heaviest as light as runs can be: the runs filled in turn up to
# the least weight that leaves at most `ctas`.
function staticruns(w::AbstractVector, ctas::Int)
    pack = cap -> begin
        out, acc, from = UnitRange{Int}[], 0, 1
        for p in eachindex(w)
            if p > from && acc + w[p] > cap
                push!(out, from:p - 1)
                from, acc = p, 0
            end
            acc += w[p]
        end
        push!(out, from:length(w))
        out
    end
    least, most = Int(maximum(w)), Int(sum(w))
    while least < most
        mid = (least + most) ÷ 2
        length(pack(mid)) <= ctas ? (most = mid) : (least = mid + 1)
    end
    return pack(least)
end

# The programs of a solve whose substitutions take `ctas` blocks of threads
# per right-hand side: one program, which takes every row (`ctas` one, or
# a plan without parts), else the programs of the parts' blocks (the
# first `ctas`), of the top, and of the parts' blocks again for the
# backward substitution (the last `ctas`), and the top's steps among the
# blocks (see `staticsteps!`), a grid barrier weighing `barrier` entries
# and a dense block whose rows' lanes exceed `threads` taking two.
# The parts are shared among the blocks in runs of consecutive parts, the
# heaviest run as light as runs can be; a top row whose parts below all
# lie in one run is taken by that run's block, the others by the top's
# steps. A program (a column of `prog`) is the ranges of `rows` whose
# right-hand sides it reads, of the items of its forward substitution's
# parts' levels, of the segments it sums (into `pseg`), of the items of
# the forward substitution's top levels, of the items of the backward
# substitution, and of `rows` whose solution it writes; the top's reads
# and writes the rows of the top's steps. An item (a column of `items`)
# is a run of positions of one level, its first and end position, the
# level's first position and its lanes: the shift of the lanes of its
# rows' sums, from bit 5 one more than those of its blocks' rows (zero
# where the level holds no block), bit 11 whether its level's runs are
# narrow (their lanes a warp at most), and from bit 16 at a level's first
# item the number of the level's items. Returns the tables, the most lanes
# an item of each kind of program takes (the parts', the top's steps',
# the parts' backward), the blocks per right-hand side and the steps.
function staticprograms(P::StaticLUPlan, ctas::Int; barrier::Real = Inf, threads::Int = STATICSOLVETHREADS)
    nfl, nbl = length(P.fptr) - 1, length(P.bptr) - 1
    top = i -> P.rowpart[i] > P.parts
    runs = P.parts >= 2 && ctas >= 2 ? staticruns(P.partweight, ctas) : UnitRange{Int}[1:P.parts]
    split = length(runs) >= 2
    nb = split ? length(runs) : 1
    runof = zeros(Int, P.parts)
    for (r, run) in enumerate(runs), p in run
        runof[p] = r
    end
    # each row's block: its part's run, a top row's where its parts below
    # lie in one, else zero for the top's
    owner = [split ? (top(i) ? (runof[P.plo[i]] == runof[P.phi[i]] ? runof[P.plo[i]] : 0) : runof[P.rowpart[i]]) : 1
        for i in 1:P.n]
    items = Int32[]
    widest = Int[0, 0, 0]
    # the items of the levels `levels` of a substitution whose rows are
    # taken where `keep(i)`, in runs of consecutive positions; the lanes
    # of the widest into `widest[kind]`
    function additems!(ptr, row, shift, bshift, narrow, levels, keep, kind)
        first = length(items) ÷ 4 + 1
        for l in levels
            k0 = length(items) ÷ 4 + 1
            t = ptr[l]
            while t < ptr[l + 1]
                if keep(row[t])
                    t1 = t
                    while t1 < ptr[l + 1] && keep(row[t1])
                        t1 += 1
                    end
                    lanes = (t1 - t) << max(shift[l], bshift[l])
                    widest[kind] = max(widest[kind], lanes)
                    append!(items, (t, t1, ptr[l], shift[l] | (bshift[l] + 1) << 5 | narrow[l] << 11))
                    t = t1
                else
                    t += 1
                end
            end
            count = length(items) ÷ 4 + 1 - k0
            count > 0 && (items[4k0] |= Int32(count) << 16)
        end
        return first, length(items) ÷ 4 + 1
    end
    rows = Int32[]
    prog = Int32[]
    nseg = length(P.pseg)
    # the narrowness of a level's runs in a program: a level is narrow
    # where each of its runs is
    fnarrow, bnarrow = copy(P.fnarrow), copy(P.bnarrow)
    if !split
        r0 = length(rows) + 1
        append!(rows, 1:P.n)
        f1 = additems!(P.fptr, P.frow, P.fshift, P.fbshift, fnarrow, 1:P.nfpart, i -> true, 1)
        f2 = additems!(P.fptr, P.frow, P.fshift, P.fbshift, fnarrow, P.nfpart + 1:nfl, i -> true, 1)
        bk = additems!(P.bptr, P.brow, P.bshift, P.bbshift, bnarrow, 1:nbl, i -> true, 1)
        widest[1] = max(widest[1], nseg << P.segshift)
        append!(prog, (r0, length(rows) + 1, f1..., 1, nseg + 1, f2..., bk..., r0, length(rows) + 1))
        return reshape(prog, 12, :), reshape(items, 4, :), rows, widest, 1, zeros(Int32, 3, 0)
    end
    # the narrowness of each level's runs of a split: those of the level
    # alone, or of a run's rows where fewer
    narrowruns = (ptr, row, shift, bshift) -> begin
        out = zeros(Int, length(ptr) - 1)
        for l in eachindex(out)
            most = 0
            t = ptr[l]
            while t < ptr[l + 1]
                o = owner[row[t]]
                t1 = t
                while t1 < ptr[l + 1] && owner[row[t1]] == o
                    t1 += 1
                end
                most = max(most, t1 - t)
                t = t1
            end
            out[l] = (most << max(shift[l], bshift[l])) <= STATICWARP
        end
        out
    end
    fnarrow = narrowruns(P.fptr, P.frow, P.fshift, P.fbshift)
    bnarrow = narrowruns(P.bptr, P.brow, P.bshift, P.bbshift)
    starts = Int[]
    for r in 1:nb
        push!(starts, length(rows) + 1)
        append!(rows, (i for i in 1:P.n if owner[i] == r))
    end
    push!(starts, length(rows) + 1)
    append!(rows, (i for i in 1:P.n if owner[i] == 0))
    push!(starts, length(rows) + 1)
    for r in 1:nb
        f1 = additems!(P.fptr, P.frow, P.fshift, P.fbshift, fnarrow, 1:P.nfpart, i -> owner[i] == r, 1)
        f2 = additems!(P.fptr, P.frow, P.fshift, P.fbshift, fnarrow, P.nfpart + 1:nfl, i -> owner[i] == r, 1)
        s0, s1 = P.pptr[first(runs[r])], P.pptr[last(runs[r]) + 1]
        widest[1] = max(widest[1], (s1 - s0) << P.segshift)
        append!(prog, (starts[r], starts[r + 1], f1..., s0, s1, f2..., 1, 1, 1, 1))
    end
    append!(prog, (starts[nb + 1], starts[nb + 2], 1, 1, 1, 1, 1, 1, 1, 1, starts[nb + 1], starts[nb + 2]))
    for r in 1:nb
        bk = additems!(P.bptr, P.brow, P.bshift, P.bbshift, bnarrow, 1:nbl, i -> owner[i] == r, 3)
        append!(prog, (1, 1, 1, 1, 1, 1, 1, 1, bk..., starts[r], starts[r + 1]))
    end
    steps = staticsteps!(items, widest, P, owner, nb, barrier, threads)
    return reshape(prog, 12, :), reshape(items, 4, :), rows, widest, nb, steps
end

# A top level of a split solve (see `staticsteps!`): its substitution and
# level, the positions of the top steps' rows, those each block takes in
# one step, in the first of two (the rows' sums outside their blocks) and
# in the second (the blocks' rows from their inverses; none where the
# level takes one step), and its weight alone, in one step and in two.
struct StaticTopLevel
    backward::Bool
    level::Int
    positions::Vector{Int}
    shared::Vector{Vector{Int}}
    sums::Vector{Vector{Int}}
    blocks::Vector{Vector{Int}}
    alone::Float64
    one::Float64
    two::Float64
end

# the heaviest of the runs of consecutive weights `w` shared among at most
# `nb` blocks (see `staticruns`), and the runs
function staticshare(w::Vector{Int}, nb::Int)
    runs = staticruns(w, nb)
    return maximum(r -> sum(view(w, r)), runs), runs
end

# The top's steps of a split solve among `nb` blocks per right-hand side:
# the rows of its top levels whose parts below lie in more than one run
# (`owner` zero), the forward substitution's levels, then the backward
# one's. A level is taken by the first block alone, the levels next to it
# so taken with it in one run, or shared among the blocks as runs of
# consecutive units (a dense block's rows together, a row outside blocks
# alone), the heaviest run as light as runs can be; or, where a dense block's
# rows take more lanes than `threads`, a block's, in two steps: the rows' sums
# outside the blocks, shared by rows, into the scratch the blocks of a
# right-hand side share, then the blocks' rows from their inverses, shared
# by rows. A step ends in a grid barrier, a run in one at its end. A row
# weighs its entries outside its block, its segments, its entries in its
# block's inverse, and one; a barrier weighs `barrier`: each level takes
# the way which leaves the levels' steps lightest, the heaviest block of
# each step and the barriers counted (all alone where a barrier weighs
# infinitely much). A step (a column of the result) is its kind, bit 0 the
# backward substitution, bits 1 and 2 the rows' sums alone (1) or the
# blocks' rows alone (2), bit 3 a grid barrier after it, then the first of
# each block's items, which follow one another, and their end.
function staticsteps!(items::Vector{Int32}, widest::Vector{Int}, P::StaticLUPlan, owner::Vector{Int}, nb::Int,
        barrier::Real, threads::Int)
    levels = vcat([(false, l) for l in P.nfpart + 1:length(P.fptr) - 1], [(true, l) for l in 1:P.nbtop])
    tops = StaticTopLevel[]
    for (bw, l) in levels
        ptr, row, eptr, dlen = bw ? (P.bptr, P.brow, P.beptr, P.bdlen) : (P.fptr, P.frow, P.feptr, P.fdlen)
        lanes = bw ? max(P.bshift[l], P.bbshift[l]) : max(P.fshift[l], P.fbshift[l])
        ts = [Int(t) for t in ptr[l]:ptr[l + 1] - 1 if owner[row[t]] == 0]
        isempty(ts) && continue
        sums = [Int(eptr[t + 1] - eptr[t]) + (bw ? 0 : Int(P.fseg[t + 1] - P.fseg[t])) + 1 for t in ts]
        invs = [max(Int(dlen[t]), 0) for t in ts]
        # the units, from their first positions in `ts`
        ustart = Int[]
        wide = false
        for k in eachindex(ts)
            b = P.blockof[row[ts[k]]]
            (k == 1 || b == 0 || P.blockof[row[ts[k - 1]]] != b) && push!(ustart, k)
        end
        push!(ustart, length(ts) + 1)
        for u in 1:length(ustart) - 1
            P.blockof[row[ts[ustart[u]]]] != 0 && (ustart[u + 1] - ustart[u]) << lanes > threads &&
                (wide = true)
        end
        uw = [sum(view(sums, ustart[u]:ustart[u + 1] - 1)) + sum(view(invs, ustart[u]:ustart[u + 1] - 1))
            for u in 1:length(ustart) - 1]
        heavy, runs = staticshare(uw, nb)
        shared = [ts[ustart[first(r)]:ustart[last(r) + 1] - 1] for r in runs]
        sumshare, blockshare, two = Vector{Int}[], Vector{Int}[], Inf
        if wide
            hs, rs = staticshare(sums, nb)
            inblock = [k for k in eachindex(ts) if dlen[ts[k]] >= 0]
            hb, rb = staticshare(invs[inblock] .+ 1, nb)
            sumshare = [ts[r] for r in rs]
            blockshare = [ts[inblock[r]] for r in rb]
            two = hs + hb + 2barrier
        end
        push!(tops, StaticTopLevel(bw, l, ts, shared, sumshare, blockshare, sum(uw), heavy + barrier, two))
    end
    # the least weight of the levels to each, the last alone (in a run,
    # which a barrier ends) or in steps of its own, and whether the level
    # before was alone
    n = length(tops)
    run, own = fill(Inf, n), fill(Inf, n)
    runfrom, ownfrom = falses(n), falses(n)
    for k in 1:n
        prun, pown = k == 1 ? (Inf, 0.0) : (run[k - 1], own[k - 1])
        a, b = prun + tops[k].alone, pown + tops[k].alone + barrier
        run[k], runfrom[k] = a <= b ? (a, true) : (b, false)
        w = min(tops[k].one, tops[k].two)
        own[k], ownfrom[k] = prun <= pown ? (prun + w, true) : (pown + w, false)
    end
    # the ways: 0 alone, 1 one step, 2 two steps
    way = zeros(Int, n)
    if isfinite(barrier) && n > 0
        inrun = run[n] <= own[n]
        for k in n:-1:1
            way[k] = inrun ? 0 : tops[k].one <= tops[k].two ? 1 : 2
            inrun = inrun ? runfrom[k] : ownfrom[k]
        end
    end
    steps = Int32[]
    k = 1
    while k <= n
        if way[k] == 0
            # a run of levels alone, the first block's items, a step for
            # each substitution's levels, the barrier after the run's last
            k1 = k
            while k1 < n && way[k1 + 1] == 0
                k1 += 1
            end
            j = k
            while j <= k1
                j1 = j
                while j1 < k1 && tops[j1 + 1].backward == tops[j].backward
                    j1 += 1
                end
                start = length(items) ÷ 4 + 1
                for q in j:j1
                    staticitems!(items, widest, P, tops[q], tops[q].positions, 0)
                end
                stop = length(items) ÷ 4 + 1
                append!(steps, (tops[j].backward | (j1 == k1) << 3, start, fill(stop, nb)...))
                j = j1 + 1
            end
            k = k1 + 1
        else
            T = tops[k]
            for (phase, share) in (way[k] == 1 ? ((0, T.shared),) : ((1, T.sums), (2, T.blocks)))
                append!(steps, T.backward | phase << 1 | 1 << 3)
                for r in 1:nb
                    push!(steps, length(items) ÷ 4 + 1)
                    r <= length(share) && staticitems!(items, widest, P, T, share[r], phase)
                end
                push!(steps, length(items) ÷ 4 + 1)
            end
            k += 1
        end
    end
    return reshape(steps, nb + 2, :)
end

# The items of the positions `ts` (ascending) of the top level `T` which a
# block takes in a step, in runs of consecutive positions, with the lanes
# of the rows' sums and their blocks' rows (`phase` 0), of the sums (1) or
# of the blocks' rows (2) narrow where every run's are; the lanes of the
# widest into `widest[2]`.
function staticitems!(items::Vector{Int32}, widest::Vector{Int}, P::StaticLUPlan, T::StaticTopLevel, ts::Vector{Int},
        phase::Int)
    isempty(ts) && return nothing
    l = T.level
    ptr = T.backward ? P.bptr : P.fptr
    shift, bshift = T.backward ? (Int(P.bshift[l]), Int(P.bbshift[l])) : (Int(P.fshift[l]), Int(P.fbshift[l]))
    lanes = phase == 0 ? max(shift, bshift) : phase == 1 ? shift : bshift
    runs = UnitRange{Int}[]
    k = 1
    while k <= length(ts)
        k1 = k
        while k1 < length(ts) && ts[k1 + 1] == ts[k1] + 1
            k1 += 1
        end
        push!(runs, ts[k]:ts[k1])
        k = k1 + 1
    end
    narrow = all(r -> length(r) << lanes <= STATICWARP, runs)
    k0 = length(items) ÷ 4 + 1
    for r in runs
        widest[2] = max(widest[2], length(r) << lanes)
        append!(items, (first(r), last(r) + 1, ptr[l], shift | (bshift + 1) << 5 | narrow << 11))
    end
    items[4k0] |= Int32(length(runs)) << 16
    return nothing
end

# the static plan of a system's stage pattern, chosen at its first batch
# and kept on the stage for the batches after
function staticplan!(sys::TransientSystem)
    g = sys.collocation
    isnothing(g.staticplan[]) || return g.staticplan[]::StaticLUPlan{Vector{Int32}}
    nj = length(sys.lmolj)
    allocate = (T, dims...) -> backendzeros(sys.backend, T, dims...)
    values = allocate(ComplexF64, nnz(sys.jacobian), 1)
    stagevalues!(values, sys, allocate(Float64, nj, 1, stagecount(g.coefficients)), allocate(ComplexF64, nj, 1),
        allsinusoidal(sys.relations) ? allocate(Float64, nj, 0) : allocate(Float64, nj, 1), [true])
    arow, acol = stagepositions(g.cjacobian)
    plan = staticluplan(size(sys.jacobian, 1), arow, acol, vec(Array(values)); most = Int(levelprocessors(sys.backend)))
    g.staticplan[] = plan
    return plan
end

# the rows and the columns of the stored values of the stage pattern in
# the order a batch holds them: by column on the host, by row on a device
function stagepositions(A::SparseMatrixCSC)
    acol = Vector{Int}(undef, nnz(A))
    for j in 1:size(A, 2)
        acol[nzrange(A, j)] .= j
    end
    return Vector{Int}(rowvals(A)), acol
end
function stagepositions(A::DeviceValuedSparseMatrix)
    rowptr, colind = Array(rowpointer(A)), Array(columnindices(A))
    arow = Vector{Int}(undef, length(colind))
    for i in 1:length(rowptr) - 1
        arow[rowptr[i]:rowptr[i + 1] - 1] .= i
    end
    return arow, Vector{Int}(colind)
end

staticbatchfactor(sys::TransientSystem, ncolumns::Int, ::Type{T} = ComplexF64) where {T} =
    staticbatchfactor(staticplan!(sys), sys.backend, T, nnz(sys.jacobian), ncolumns)

# a batch of `ncolumns` conditions on `plan` with values of type `T`, each
# condition's matrix `nstored` of them, in `values` where given
function staticbatchfactor(plan::StaticLUPlan, backend, ::Type{T}, nstored::Int, ncolumns::Int;
        values = backendzeros(backend, T, nstored, ncolumns)) where {T}
    allocate = (E, dims...) -> backendzeros(backend, E, dims...)
    device = backend isa CPU ? nothing : staticdevice(backend, plan)
    m = max(plan.ninv, 1)
    return StaticBatchFactor(ncolumns, plan, device, values, allocate(T, plan.nslots, ncolumns),
        allocate(T, plan.n, ncolumns), allocate(T, m, ncolumns), allocate(T, m, ncolumns),
        allocate(T, backend isa CPU ? 0 : max(length(plan.lslot), 1), ncolumns),
        allocate(T, backend isa CPU ? 0 : max(length(plan.uslot), 1), ncolumns),
        allocate(T, plan.n, 0), allocate(Int32, ncolumns), allocate(Int32, ncolumns), allocate(Int32, ncolumns), nothing,
        nothing, false, Int[], nothing)
end

# the bytes of one condition of a batch on `plan` on `backend` (see
# `staticbatchfactor`), the host's without the device's slot lists
staticbatchbytes(plan::StaticLUPlan, backend, ::Type{T}, nstored::Int) where {T} = sizeof(T)*(nstored + plan.nslots + plan.n +
    2max(plan.ninv, 1) + (backend isa CPU ? 0 : max(length(plan.lslot), 1) + max(length(plan.uslot), 1))) + 3sizeof(Int32)

# the conditions whose static pivots failed, which the step names
struct StaticPivotError <: Exception
    conditions::Vector{Int}
end

# The stage matrices of the columns asked for (see `batchjacobian!`
# of the cuDSS and host batches) assembled and factorized on the static
# sequence, every asked condition in one launch, the inverses of the
# blocks after; a column's factors depend on its own values alone. A
# pivot which fails throws a `StaticPivotError` naming its conditions,
# or, where the batch recovers, moves them to cuDSS, which factorizes
# the moved conditions asked for from the same values (see
# `rescuefactorize!`). `fresh` changes nothing: the pivots are the
# sequence's, and the cuDSS batch is made anew whenever its conditions
# change.
function batchjacobian!(bf::StaticBatchFactor, sys::TransientSystem, phi, cosphi, dwork, columns = nothing;
        fresh::Bool = false)
    asked = isnothing(columns) ? fill(true, bf.ncolumns) : columns
    any(asked) || return bf
    stagevalues!(bf.values, sys, phi, cosphi, dwork, asked)
    return factorvalues!(bf, sys, asked)
end

# a batch's values, which `stagevalues!` writes, and the factorization of
# the columns `asked` from them (see `batchjacobian!`)
batchvalues(bf::StaticBatchFactor) = bf.values
function factorvalues!(bf::StaticBatchFactor, sys::TransientSystem, asked; fresh::Bool = false)
    conds = findall(asked)
    isempty(bf.moved) || filter!(j -> !insorted(j, bf.moved), conds)
    if !isempty(conds)
        try
            staticfactorize!(bf, sys.backend, conds)
        catch e
            (e isa StaticPivotError && bf.recover) || rethrow()
            recovery!(bf, sys, true, sort!(union(bf.moved, e.conditions)))
        end
    end
    isnothing(bf.rescue) || Base.invokelatest(rescuefactorize!, bf.rescue, bf, sys, asked)
    return bf
end

# The conditions of a device batch on cuDSS set to `moved`, sorted, the
# others on the static sequence, and whether a condition whose static
# pivot fails moves to cuDSS as well (`recover`). The cuDSS batch of the
# moved conditions, the uniform batches of `CUDSSFactorization()`'s
# defaults over them, is made anew when they change, and factorized at
# the next refresh; a solve begins with none moved, and a replay of its
# record with those it had moved before the window. The host's batch
# moves none, nor does a device's without CUDSS.jl, whose failed pivot
# is the step's error. The cuDSS batch is made, factorized and solved by calls
# invoked dynamically, which a solve that moves no condition neither
# infers nor compiles.
function recovery!(bf::StaticBatchFactor, sys::TransientSystem, recover::Bool, moved::Vector{Int} = Int[])
    bf.recover = recover && !(sys.backend isa CPU) && cudssloaded()
    moved == bf.moved && return bf
    bf.moved = moved
    bf.rescue = isempty(moved) ? nothing : Base.invokelatest(rescuebatch, sys, moved, eltype(bf.values))
    return bf
end
recovery!(bf::AbstractBatchFactor, sys::TransientSystem, recover::Bool, moved::Vector{Int} = Int[]) = bf

# the cuDSS batch of the moved conditions `moved`, their indices on the
# device, and the complex right hand sides and solutions of their stage
# transform
function rescuebatch(sys::TransientSystem, moved::Vector{Int}, ::Type{T} = ComplexF64) where {T}
    n, m = length(sys.problem), length(moved)
    allocate = () -> backendzeros(sys.backend, T, n, m)
    return (; factor = cudssbatchfactor(sys, m, T), cols = tobackend(sys.backend, moved), rc = allocate(), zc = allocate())
end

# the step `step` noted against each condition the batch has moved to
# cuDSS and `steps` has none for
function notemoves!(steps::Vector{Int}, bf::StaticBatchFactor, step::Int)
    for j in bf.moved
        iszero(steps[j]) && (steps[j] = step)
    end
    return steps
end
notemoves!(steps::Vector{Int}, bf::AbstractBatchFactor, step::Int) = steps

# The moved conditions' stage matrices factorized by their cuDSS batch
# `R` from the values the batch `bf` assembled for them: those of the
# columns `asked`, or all of them in a cuDSS batch made anew, whose chunks
# hold no factorization yet.
function rescuefactorize!(R, bf::StaticBatchFactor, sys::TransientSystem, asked)
    F = R.factor
    gathercolumnskernel!(sys.backend, 64)(F.jacobians, bf.values, R.cols; ndrange = size(F.jacobians))
    made = any(isnothing, F.factors)
    chunkfactorize!(F, sys, made ? fill(true, length(bf.moved)) : asked[bf.moved], solverkwargs(pivotingfactorization(sys)))
    return bf
end

# The stage transform of the moved conditions by their cuDSS batch `R`
# (see `batchtransform!`), over the columns the batched LU's solve
# wrote for them: the complex right hand sides of their stage pairs `r`
# gathered, solved, and their real pairs scattered into `d`.
function rescuetransform!(R, d, r, tab::LobattoCoefficients)
    backend = KernelAbstractions.get_backend(d)
    rescuegatherkernel!(backend, 64)(R.rc, r, R.cols, tab.tinv11, tab.tinv12; ndrange = size(R.rc))
    batchsolve!(R.zc, R.factor, R.rc)
    rescuescatterkernel!(backend, 64)(d, R.zc, R.cols, tab.t11, tab.t21; ndrange = size(R.zc))
    return d
end

# the columns `cols` of `src` into the columns of `dst`, in order
@kernel function gathercolumnskernel!(dst, @Const(src), @Const(cols))
    i, k = @index(Global, NTuple)
    @inbounds dst[i, k] = src[i, cols[k]]
end

# the complex right hand side `t1 r_1 + t2 r_2` of the stage pair of
# column `cols[k]` of `r` into column `k` of `rc`, as the host's broadcast
@kernel function rescuegatherkernel!(rc, @Const(r), @Const(cols), t1, t2)
    i, k = @index(Global, NTuple)
    @inbounds begin
        j = cols[k]
        rc[i, k] = t1*r[i, j, 1] + t2*r[i, j, 2]
    end
end

# the real stage pair `2 Re(t_i z)` of column `k` of `z` into column
# `cols[k]` of `d`, as `stagerealkernel!`
@kernel function rescuescatterkernel!(d, @Const(z), @Const(cols), t1, t2)
    i, k = @index(Global, NTuple)
    @inbounds begin
        j, zik = cols[k], z[i, k]
        d[i, j, 1] = 2*real(t1*zik)
        d[i, j, 2] = 2*real(t2*zik)
    end
end

# the conditions `conds` of a batch factorized from their values, on the
# host or on a device, and on a device the copies of their factors the
# substitutions read; none, where every condition asked for has moved to
# cuDSS, launches nothing
function staticfactorize!(bf::StaticBatchFactor, backend, conds::Vector{Int})
    isempty(conds) && return bf
    plan = bf.plan
    if backend isa CPU
        failed = Int[]
        for c in conds
            staticfactor!(view(bf.lu, :, c), view(bf.dinv, :, c), plan, view(bf.values, :, c)) == 0 || push!(failed, c)
        end
        isempty(failed) || throw(StaticPivotError(failed))
        return bf
    end
    copyto!(view(bf.conds, 1:length(conds)), Int32.(conds))
    fill!(bf.status, 0)
    room = staticfactorlaunch!(backend, bf, length(conds))
    staticrowskernel!(backend, 64)(bf.lval, bf.uval, bf.lu, bf.conds, bf.device.lslot, bf.device.uslot;
        ndrange = (max(length(plan.lslot), length(plan.uslot), 1), length(conds)))
    panelsexceed(plan, room) && staticinvertkernel!(backend, STATICLUGROUP)(bf.linv, bf.uinv, bf.lu,
        bf.dinv, bf.conds, bf.device, plan.nblocks, room; ndrange = STATICLUGROUP*plan.nblocks*length(conds))
    status = Array(bf.status)
    failed = findall(!iszero, status)
    isempty(failed) || throw(StaticPivotError(failed))
    return bf
end

# every condition's block of right hand sides solved, the columns of `R`
# `nrhs` per condition, condition after condition; on a device the
# conditions `conds` alone where given, a range of the batch's
function batchsolve!(Z::AbstractMatrix, bf::StaticBatchFactor, R::AbstractMatrix; conds = nothing, skip = nothing)
    plan = bf.plan
    nrhs = size(R, 2) ÷ (isnothing(conds) ? bf.ncolumns : length(conds))
    if R isa Array
        size(bf.work, 2) == size(R, 2) || (bf.work = similar(bf.work, plan.n, size(R, 2)))
        for col in axes(R, 2)
            c = (col - 1) ÷ nrhs + 1
            staticsolve!(view(Z, :, col), view(bf.work, :, col), plan, view(bf.lu, :, c), view(bf.dinv, :, c),
                view(R, :, col))
        end
        return Z
    end
    staticsolvelaunch!(KernelAbstractions.get_backend(R), Z, bf, R, nrhs; conds, skip)
    return Z
end

# The stage transform of a step on a device in the launches of the solve:
# the complex right hand side of the real stage pair `r`, the solve of
# every condition, and the real pair into `d` (see `batchtransform!`);
# `rc` and `zc` are left as they were. The conditions whose entry of the
# device vector `skip` is nonzero are not solved, their columns of `d`
# left as they were.
function statictransform!(d, r, bf::StaticBatchFactor, tab::LobattoCoefficients, rc, zc; skip = nothing)
    transform = (; r, d, tinv11 = tab.tinv11, tinv12 = tab.tinv12, t11 = tab.t11, t21 = tab.t21)
    staticsolvelaunch!(KernelAbstractions.get_backend(rc), zc, bf, rc, 1; transform, skip)
    return d
end

# the factorization's launch on a device, one block of `STATICLUGROUP`
# threads per condition (see `staticfactorize!`), which the CUDA extension
# supplies: its lanes of a column synchronize as a warp
staticfactorlaunch!(backend, bf::StaticBatchFactor, nconds::Int) = throw(ArgumentError(
    "the batched LU factorizes on a CUDA device; load CUDA, or pass CUDSSFactorization() or a host backend."))

# the solve's launch on a device, which the CUDA extension supplies (its
# warp primitives, shared memory and launch bounds are CUDA's)
staticsolvelaunch!(backend, Z, bf::StaticBatchFactor, R, nrhs; transform = nothing, conds = nothing, skip = nothing) =
    throw(ArgumentError(
        "the batched LU solves on a CUDA device; load CUDA, or pass CUDSSFactorization() or a host backend."))
