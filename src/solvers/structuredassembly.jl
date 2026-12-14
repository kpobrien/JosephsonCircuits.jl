# The real pump preconditioner stamps its node blocks directly. The
# circuit equations remain those of the package's sparse assembly.
# `seek` marks a stencil whose column node has a column of the linear
# matrices longer than `SEEKSCAN` rows (see `seekrow`), decided once from
# their patterns
struct DirectStencil
    block::InputBlock
    junction::Bool
    lineardiagonal::Bool
    seek::Bool
end
# `pieces` decodes the rows of a node, the same for every node: the part
# (real or imaginary), the width and the mode of each row. The stencils
# are sorted by their row node; those of node `a` are
# `rowstencils[a]:rowstencils[a + 1] - 1`. `input` holds their blocks, each
# its own slot of the input blocks, and `diagonal` whether each is compact,
# as a schedule holds those of the factors' slots.
struct DirectPlan{M,L}
    m::Int
    n::Int
    modeblocks::M
    layout::L
    pieces::@NamedTuple{rows::Int, dr::Vector{Int}, wr::Vector{Int}, mode::Vector{Int}}
    stencils::Vector{DirectStencil}
    rowstencils::Vector{Int}
    input::Vector{InputBlock}
    diagonal::BitVector
end
struct InputBlocks{T}
    blocks::Vector{Matrix{T}}
    scalars::Vector{T}
    rowmax::Vector{Float64}
end
mutable struct DirectSource{T,P,J,C}
    const plan::P
    const junctions::J
    const linear::Vector{Matrix{T}}
    const phases::Vector{C}
    matrix::Union{Nothing,SparseMatrixCSC{T,Int}}
    factorization::StructuredFactorization
    symbolic::Union{Nothing,Symbolic}
    inputs::Union{Nothing,InputBlocks{T}}
    # on a device, the system the linear blocks were refreshed from, whose
    # linear terms the device assembly reads, and the factors of the last
    # factorization (`devicefactorize`); `nothing` on the host
    system::Any
    device::Any
    # the shift of the linear blocks, `K(jw + shift)`, zero but in a solve
    # whose growth recovery acted (`JC.growthrecovery!`)
    shift::Float64
    # the device schedule of the analysis `symbolic` was last scheduled
    # from, `(symbolic, schedule)`, which the storage bound and the device
    # factors share (`sourceschedule`), or `nothing`
    schedule::Any
    # the analysis' row matching and workers, and the blocks its
    # factorizations delayed to the end of the order (`delay!`),
    # by their node, not their step
    roworder::Vector{Int}
    workers::Int
    delayed::Vector{Int}
    # the memory budget the factors were admitted in (`JC.sizedcoupling`),
    # which a delay's analysis is held to, `typemax(Int)` where none was
    budget::Int
end
Base.eltype(::DirectSource{T}) where T = T
Base.size(S::DirectSource) = (S.plan.n, S.plan.n)
Base.size(S::DirectSource, i::Integer) = i <= 2 ? S.plan.n : 1

# specialized on the storage of the mask `keep`. The source of every mode
# pair, the one the precompile workload builds, is inferred through this
# call, and with it the analysis below; a restricted set's source is
# inferred at its first use rather than wherever a factorization is
# inferred abstractly.
function directsource(::Type{T}, pcplan, S::JC.AbstractModeCoupling, sys,
    f::StructuredFactorization) where T
    keep = JC.couplingmask(S, pcplan.Nmodes, pcplan.Amatrixmodes)
    keep isa JC.AllModePairs && return directsource(T, pcplan, keep, sys, f)
    return Base.inferencebarrier(directsource)(T, pcplan, keep, sys, f)
end
function directsource(::Type{T}, pcplan, keep::AbstractMatrix{Bool}, sys,
    f::StructuredFactorization) where T
    (; Amatrixindices, Amatrixconjindices, Rbnm, Nmodes, Nbranches, Nfreq,
        layout) = pcplan
    ami = JC.restrictmodecoupling(Amatrixindices, keep)
    amc = JC.restrictmodecoupling(Amatrixconjindices, keep)
    js = JC.junctionstructure(T, ami, amc, sys.Ljb, sys.Lscale, Rbnm, Nmodes, Nbranches,
        Nfreq, JC.CPU())
    m = JC.noderows(layout)
    N = layout.dim÷Nmodes
    # one of two types, by value: what is made of it below is compiled for
    # the one at run time
    mode = Base.inferencebarrier(layoutmodeblocks(layout, m))
    stencils, lin, rowstencils = directstencils(T, linearmatrices(sys), m, Int(Nmodes), N,
        modecolumns(mode)::Int, js.hostpairptr, js.hostpairrow,
        couplesmodes(ami, amc, keep, Nmodes))
    lead = JC.realslottable(layout, Nmodes)[1:m]
    pieces = (rows = m, dr = Int[x[1] for x in lead], wr = Int[x[2] for x in lead],
        mode = Int[x[4] for x in lead])
    dp = DirectPlan(m, m*N, mode, layout, pieces, stencils, rowstencils,
        [st.block for st in stencils], BitVector(st.block.diagonal for st in stencils))
    # the element type only: the system's phases need not be set yet
    C = eltype(sys.cosfd)
    source = DirectSource{T,typeof(dp),typeof(js),C}(dp, js, lin, C[], nothing, f, nothing,
        nothing, nothing, nothing, 0.0, nothing, Int[], 1, Int[], typemax(Int))
    return JC.refreshcoupling!(source, nothing, sys)::DirectSource
end
# the matrices of the linear terms of `sys`: what the plan of a source and
# the refresh of its linear blocks read of the system, whose type holds the
# transforms of its tones as well
linearmatrices(sys) = (sys.invLnm, sys.Gnm, sys.Cnm)
# The stencils of a source's plan, the storage of their linear blocks and
# the stencils of each row node, from the patterns of the `matrices` of the
# linear terms and the pair table of the junctions; a block diagonal in the
# modes has `columns` columns.
function directstencils(::Type{T}, matrices, m::Int, Nmodes::Int, N::Int, columns::Int,
        pairptr, pairrow, coupled::Bool) where T
    linear, original, junctionpairs = inputpattern(matrices, Nmodes, N, pairptr, pairrow,
        coupled)
    stencils = DirectStencil[]
    lin = Matrix{T}[]
    for (k, ((a, b), diagonal)) in enumerate(sort!(collect(original); by = first))
        b = InputBlock(a, b, k, diagonal)
        pair = (Int(b.row), Int(b.col))
        diag = get(linear, pair, true)
        push!(stencils, DirectStencil(b, pair in junctionpairs, diag, longcolumns(matrices, pair[2], Nmodes)))
        push!(lin, haskey(linear, pair) ? zeros(T, m,
            diag ? columns : m) : zeros(T, 0, 0))
    end
    rowstencils = zeros(Int, N + 1)
    rowstencils[1] = 1
    for st in stencils
        rowstencils[Int(st.block.row) + 1] += 1
    end
    return stencils, lin, cumsum(rowstencils)
end

# The node pairs of the input blocks and the kind of each block, from the
# patterns alone: `linear` maps each pair a linear component stamps to
# whether its entries are mode diagonal, `original` each pair of the inputs
# to whether its block is compact, holding mode diagonal entries alone, a
# junction's pair being dense where the pump `coupled` the modes, and
# `junctionpairs` holds the pairs a junction stamps, from its pair table
# (`JC.junctionpairtable`).
function inputpattern(matrices, Nmodes::Integer, N::Integer, pairptr, pairrow,
    coupled::Bool)
    # the pairs of each column node `b` gathered over its columns of the
    # three matrices, `seen` and `diagonal` per row node, then stored
    linear = Dict{Tuple{Int,Int},Bool}()
    seen = falses(maximum(A -> cld(size(A, 1), Nmodes), matrices))
    diagonal = trues(length(seen))
    rows = Int[]
    for b in 1:maximum(A -> cld(size(A, 2), Nmodes), matrices)
        for A in matrices
            gatherpairs!(seen, diagonal, rows, A, b, Nmodes)
        end
        for a in rows
            linear[(a, b)] = diagonal[a]
            seen[a] = false
            diagonal[a] = true
        end
        empty!(rows)
    end
    original = copy(linear)
    junctionpairs = Set{Tuple{Int,Int}}()
    for b in 1:N, k in pairptr[b]:pairptr[b + 1] - 1
        a = Int(pairrow[k])
        push!(junctionpairs, (a, b))
        original[(a, b)] = get(original, (a, b), true) && !coupled
    end
    return linear, original, junctionpairs
end
# the row nodes of the entries of `A` in the columns of node `b`, each
# marked `seen` and listed in `rows` once, and whether all of a row node's
# are mode diagonal (`diagonal`)
function gatherpairs!(seen, diagonal, rows, A::SparseMatrixCSC, b, Nmodes)
    @inbounds for j in (b - 1)*Nmodes + 1:min(b*Nmodes, size(A, 2)), p in nzrange(A, j)
        i = rowvals(A)[p]
        a = (i - 1)÷Nmodes + 1
        seen[a] || (seen[a] = true; push!(rows, a))
        diagonal[a] &= (i - 1)%Nmodes == (j - 1)%Nmodes
    end
    return rows
end
# whether the restricted index matrices `ami` and `amc` couple two modes
couplesmodes(ami, amc, keep, Nmodes) = any(i != j && (ami[i, j] != 0 ||
    amc[i, j] != 0) for j in 1:Nmodes for i in JC.keptrows(keep, j))
# the mode blocks of a node's `m` rows: one column for a self conjugate
# mode, two for the real and imaginary parts of any other
layoutmodeblocks(layout, m) = modeblocks(m, [r ? 1 : 2 for r in layout.isreal])

# Inline the callback so column values can stay outside the row loop.
# Compact tiles contain one or two rows per column; dense fill does not
# change which entries of the original operator are stamped.
@inline function inputcolumns(f, mode::ScalarModes, m, diagonal)
    if diagonal
        for c in 1:m
            @inline f(c, c, c)
        end
    else
        for c in 1:m
            @inline f(c, 1, m)
        end
    end
end
@inline function inputcolumns(f, mode::PairedModes, m, diagonal)
    if diagonal
        for (s, w) in zip(mode.starts, mode.widths)
            for c in s:s + w - 1
                @inline f(c, s, s + w - 1)
            end
        end
    else
        for c in 1:m
            @inline f(c, 1, m)
        end
    end
end
@inline function inputentries(f, mode, m, diagonal)
    inputcolumns(mode, m, diagonal) do c, lo, hi
        for r in lo:hi
            @inline f(r, c)
        end
    end
end
Base.@propagate_inbounds storedposition(mode, r, c, m,
    diagonal) = diagonal ? modeoffset(mode, r, c, m) : r + (c - 1)*m

# Whether a column of the node `b` in any of the linear `matrices`
# holds more than `SEEKSCAN` rows: a hub's, which many stencils read a
# few rows of, and whose cursor `seekrow` starts by bisection, so that it
# is not scanned from its start by each. A shorter column, which the cursor
# steps over as fast, starts at its first row.
const SEEKSCAN = 16
function longcolumns(matrices, b::Integer, Nmodes::Integer)
    for A in matrices, j in (b - 1)*Nmodes + 1:min(b*Nmodes, size(A, 2))
        length(nzrange(A, j)) > SEEKSCAN && return true
    end
    return false
end

# the stored position in the column `j` of `A` of its first row at or past
# the complex index `layout.inv[ri]`, or the column's end, by bisection
@inline function seekrow(A::SparseMatrixCSC, j, layout, ri)
    lo = Int(SparseArrays.getcolptr(A)[j])
    hi = Int(SparseArrays.getcolptr(A)[j + 1])
    rows = rowvals(A)
    i = Int(layout.inv[ri])
    @inbounds while lo < hi
        mid = (lo + hi) >>> 1
        rows[mid] < i ? (lo = mid + 1) : (hi = mid)
    end
    return lo
end

# the entry `(i, j)` of `A`, `A[i, j]`, read from the column `j` at or
# after the stored position `p`, and the position the next row at or past
# `i` starts from
@inline function storedentry(A::SparseMatrixCSC, j, i, p)
    rows = rowvals(A)
    last = Int(SparseArrays.getcolptr(A)[j + 1]) - 1
    @inbounds while p <= last && rows[p] < i
        p += 1
    end
    @inbounds return (p <= last && rows[p] == i ? nonzeros(A)[p] : zero(eltype(A))), p
end

# where a stencil's cursor starts in a column of a linear matrix: at the
# column's head, or for a long column (`longcolumns`) at the stencil's
# first row (`seekrow`)
struct ColumnHead end
struct ColumnSeek end
@inline columnstart(::ColumnHead, A, j, layout, ri) = first(nzrange(A, j))
@inline columnstart(::ColumnSeek, A, j, layout, ri) = seekrow(A, j, layout, ri)

# the linear block `L` of the stencil `st` at the values of the linear
# `matrices` and the diagonals `w` and `w2` of the frequencies and their
# squares, with the shift `σ`
@inline function refreshlinear!(L::Matrix{T}, start, st::DirectStencil, plan, matrices, w, w2,
        σ) where T
    invL, G, C = matrices
    layout = plan.layout
    m = plan.m
    mode = plan.modeblocks
    ro = (Int(st.block.row) - 1)*m
    co = (Int(st.block.col) - 1)*m
    # a column's rows ascend with their complex index, so each linear
    # matrix's entries are read off the column by a cursor
    inputcolumns(mode, m, st.lineardiagonal) do c, lo, hi
        ci = co + c
        j = Int(layout.inv[ci])
        dc = ci - Int(layout.ptr[j])
        pl = columnstart(start, invL, j, layout, ro + lo)
        pg = columnstart(start, G, j, layout, ro + lo)
        pc = columnstart(start, C, j, layout, ro + lo)
        for r in lo:hi
            ri = ro + r
            i = Int(layout.inv[ri])
            dr = ri - Int(layout.ptr[i])
            l, pl = storedentry(invL, j, i, pl)
            g, pg = storedentry(G, j, i, pg)
            cnm, pc = storedentry(C, j, i, pc)
            if !iszero(σ)
                # K(jw + σ): invL + σG + σ²C, and jw(G + 2σC)
                l += σ*g + σ^2*cnm
                g += 2σ*cnm
            end
            v = JC.realblockterm(l, dr, dc)
            v += JC.realblockterm((im*w[j])*g, dr, dc)
            v += JC.realblockterm((-w2[j])*cnm, dr, dc)
            L[storedposition(mode, r, c, m, st.lineardiagonal)] = T(v)
        end
    end
    return L
end

function refreshlinears!(linear, plan, matrices, w, w2, σ)
    for (k, st) in enumerate(plan.stencils)
        L = linear[k]
        isempty(L) && continue
        # the start of a column's cursor, chosen once per stencil
        st.seek ? refreshlinear!(L, ColumnSeek(), st, plan, matrices, w, w2, σ) :
            refreshlinear!(L, ColumnHead(), st, plan, matrices, w, w2, σ)
    end
    return linear
end

function JC.refreshcoupling!(S::DirectSource, unused, sys)
    JC.refreshvalues!(S.junctions, sys.Ljb, sys.Lscale)
    refreshlinears!(S.linear, S.plan, linearmatrices(sys), sys.wmodesm.diag,
        sys.wmodes2m.diag, S.shift)
    S.matrix = nothing
    S.inputs = nothing
    S.system = sys.nonlineartermplan.backend isa JC.CPU ? nothing : sys
    return S
end

# The junction terms of a node piece, the rule of `realjosephsonentry`
# applied a piece at a time as the host's block assembly applies it
# (`JC.josephsontemplate`), with the junctions' Fourier coefficients of
# `cos(phi)` at the snapshot point; one per call, shared by the workers.
function piececontext(S::DirectSource{T}) where T
    plan = S.plan
    js = S.junctions
    A = promote_type(T, real(eltype(S.phases)))
    # with every stencil diagonal in the modes, the tables and the workers'
    # terms hold the entries of a mode diagonal block alone, in its layout
    compact = all(st -> st.block.diagonal, plan.stencils)
    sel1, f1, sel2, f2 = if compact
        mode = plan.modeblocks
        JC.josephsontemplate(A, plan.pieces, js.ami, js.amc, js.nfreq,
            plan.m*modecolumns(mode)) do f, m
            inputentries(mode, m, true) do r, c
                f(r, c, modeoffset(mode, r, c, m))
            end
        end
    else
        JC.josephsontemplate(A, plan.pieces, js.ami, js.amc, js.nfreq)
    end
    nfreq = js.nfreq
    nj = length(js.lmolj)
    Wj = zeros(A, 2nfreq + 1, nj)
    @inbounds for b in 1:nj, f in 1:nfreq
        w = S.phases[f + nfreq*(b - 1)]
        Wj[f, b] = real(w)
        Wj[nfreq + f, b] = imag(w)
    end
    return (; compact, sel1, f1, sel2, f2, Wj, pairptr = js.pairptr,
        pairrow = js.pairrow, pairjunc = js.pairjunc, paircoef = js.paircoef,
        lmolj = js.lmolj)
end
# the work of one worker: the junction terms of a piece and a junction's
# coefficients
piecework(S::DirectSource, ctx) =
    (zeros(eltype(ctx.Wj), length(ctx.sel1)), zeros(eltype(ctx.Wj), size(ctx.Wj, 1)))

# The entries of stencil `k`, each handed to `f(r, c, v)`: the junction
# pairs of its two nodes, each adding its coefficients to the entries
# stored (in the order of the pair table, the coupling and then its
# conjugate partner), then the linear terms, so that each entry sums the
# terms of the sparse assembly in its order.
@inline function stencilentries(f, S::DirectSource{T}, k, ctx, work) where T
    acc, cx = work
    plan = S.plan
    st = plan.stencils[k]
    m = plan.m
    mode = plan.modeblocks
    diagonal = st.block.diagonal
    inputentries(mode, m, diagonal) do r, c
        @inbounds acc[storedposition(mode, r, c, m, ctx.compact)] = zero(eltype(acc))
    end
    @inbounds if st.junction
        a = Int(st.block.row)
        b = Int(st.block.col)
        (; sel1, f1, sel2, f2, Wj) = ctx
        for q in Int(ctx.pairptr[b]):Int(ctx.pairptr[b + 1]) - 1
            Int(ctx.pairrow[q]) == a || continue
            jb = Int(ctx.pairjunc[q])
            coef = ctx.paircoef[q]*ctx.lmolj[jb]
            for s in eachindex(cx)
                cx[s] = coef*Wj[s, jb]
            end
            inputentries(mode, m, diagonal) do r, c
                # the tables hold an entry of every position, and read the
                # coefficients in `cx`; the closure takes no `@inbounds`
                # from outside it
                @inbounds begin
                    e = storedposition(mode, r, c, m, ctx.compact)
                    acc[e] += f1[e]*cx[sel1[e]]
                    acc[e] += f2[e]*cx[sel2[e]]
                end
            end
        end
    end
    linear = S.linear[k]
    inputentries(mode, m, diagonal) do r, c
        @inbounds begin
            value = acc[storedposition(mode, r, c, m, ctx.compact)]
            if !isempty(linear) &&
                    (!st.lineardiagonal || modegroup(mode, r) == modegroup(mode, c))
                value += linear[storedposition(mode, r, c, m, st.lineardiagonal)]
            end
            @inline f(r, c, T(value))
        end
    end
    return nothing
end

# Initial matching stores only the original blocks, in their compact layout.
# Refactors stamp the same entries into the selected elimination schedule.
# Both are handed over as `InputBlocks`, with the slots `input` of the
# stencils and whether each slot is compact (`diagonal`), so that the loop
# compiles once for them and for the factors of every block width.
stamp!(W::InputBlocks, S::DirectSource, kind::Val; kw...) =
    stamp!(W, S.plan.input, S.plan.diagonal, S, kind; kw...)
stamp!(F::Factors, S::DirectSource, kind::Val; kw...) =
    stamp!(InputBlocks(F.blocks, F.scalars, F.rowmax), F.symbolic.input,
        F.symbolic.diagonal, S, kind; kw...)

function snapshot!(S::DirectSource, phases)
    resize!(S.phases, length(phases))
    copyto!(S.phases, vec(phases))
    S.matrix = nothing
    return S
end
# The original blocks stamped into the slots `input` of `W`, with each
# row's largest entry: the row nodes shared by the host's workers
# (`JC.blockworkers`), each stamping the stencils of its rows, so that no
# two write one row's maximum.
function stamp!(W::InputBlocks, input, diagonal, S::DirectSource, ::Val{K};
        workers::Integer = JC.blockworkers(JC.CPU())) where K
    plan = S.plan
    N = length(plan.rowstencils) - 1
    ctx = piececontext(S)
    nw = clamp(Int(workers), 1, max(N, 1))
    work = [piecework(S, ctx) for _ in 1:nw]
    fill!(W.rowmax, 0)
    if nw == 1
        for a in 1:N
            stamprow!(W, input, diagonal, S, a, ctx, work[1], Val(K))
        end
    else
        JC.runqueue((w, _, a) -> stamprow!(W, input, diagonal, S, a, ctx, work[w],
            Val(K)), 1:N, nw)
    end
    return W
end
function stamprow!(W::InputBlocks, input, diagonal, S::DirectSource, a, ctx, work,
        ::Val{K}) where K
    plan = S.plan
    m = plan.m
    mode = plan.modeblocks
    rowmax = W.rowmax
    ro = (a - 1)*m
    for k in plan.rowstencils[a]:plan.rowstencils[a + 1] - 1
        slot = Int(input[k].slot)
        compact = diagonal[slot]
        block = K == 1 ? W.scalars : W.blocks[slot]
        stencilentries(S, k, ctx, work) do r, c, v
            @inbounds begin
                if K == 1
                    block[slot] = v
                else
                    block[storedposition(mode, r, c, m, compact)] = v
                end
                rowmax[ro + r] = max(rowmax[ro + r], component(v))
            end
        end
    end
    return nothing
end
function inputblocks(S::DirectSource{T}) where T
    p = S.plan
    m = p.m
    N = length(p.stencils)
    blocks = m == 1 ? Matrix{T}[] :
        [zeros(T, m, st.block.diagonal ? modecolumns(p.modeblocks) : m)
            for st in p.stencils]
    return InputBlocks(blocks, m == 1 ? zeros(T, N) : T[], zeros(p.n))
end
function assembleinputs!(S::DirectSource, phases)
    snapshot!(S, phases)
    S.inputs = stamp!(inputblocks(S), S, Val(S.plan.m == 1 ? 1 : 0))
    return S.inputs
end
# the wrappers of a factorization from a direct assembly take the factors
# unspecialized: they run once a factorization, and the loops they call
# compile for the factors' type
function assemble!(@nospecialize(F::Factors), A::JC.BlockJacobian{<:DirectSource})
    S = A.structure
    F.source === S || throw(ArgumentError("the block assembly source changed"))
    snapshot!(S, A.phimatrix)
    S.inputs = nothing
    F.fallback = nothing
    F.checkvalid = false
    F.peak = 1.0
    clearblocks!(F, F.symbolic.clear)
    stamp!(F, S, Val(scalarfactors(F) ? 1 : 0))
    return F
end

function equilibrate!(F::Factors)
    inverserows!(F)
    equilibrateblocks!(InputBlocks(F.blocks, F.scalars, F.rowmax), F.inverserowmax,
        F.symbolic, Val(scalarfactors(F)))
    return F
end
# the entries of the original blocks in the slots of `F`, the factors of
# the schedule `plan`, scaled by their rows' largest
function equilibrateblocks!(F::InputBlocks, inverserowmax, plan, ::Val{scalar}) where scalar
    m = plan.m
    mode = plan.modeblocks
    rowmax = F.rowmax
    for b in plan.input
        slot = Int(b.slot)
        ro = (Int(b.row) - 1)*m
        block = scalar ? F.scalars : F.blocks[slot]
        diagonal = plan.diagonal[slot]
        inputentries(mode, m, b.diagonal) do r, c
            @inbounds begin
                d = rowmax[ro + r]
                inv = inverserowmax[ro + r]
                if scalar
                    block[slot] = iszero(d) ? block[slot] : divide(block[slot], d, inv)
                else
                    pos = storedposition(mode, r, c, m, diagonal)
                    v = block[pos]
                    block[pos] = iszero(d) ? v : divide(v, d, inv)
                end
            end
        end
    end
    return nothing
end

function refactor!(@nospecialize(F::Factors), A::JC.BlockJacobian{<:DirectSource})
    assemble!(F, A)
    finishfactor!(equilibrate!(F))
end

# Construct sparse storage only for KLU recovery or an explicit matrix
# request. The saved coefficients describe the factorized point,
# including when a refresh is deferred.
function originalmatrix(S::DirectSource{T}) where T
    !isnothing(S.matrix) && return S.matrix
    rows = Int[]
    cols = Int[]
    vals = T[]
    plan = S.plan
    m = plan.m
    ctx = piececontext(S)
    work = piecework(S, ctx)
    for (k, st) in enumerate(S.plan.stencils)
        ro = (Int(st.block.row) - 1)*m
        co = (Int(st.block.col) - 1)*m
        stencilentries(S, k, ctx, work) do r, c, v
            if !iszero(v)
                push!(rows, ro + r)
                push!(cols, co + c)
                push!(vals, v)
            end
        end
    end
    S.matrix = sparse(rows, cols, vals, plan.n, plan.n)
    return S.matrix
end

checkoperator(S::DirectSource) = S
JC.singularfallback(::DirectSource) = true
checkdata(S::DirectSource, T) =
    stamp!(inputblocks(S), S, Val(S.plan.m == 1 ? 1 : 0))
refreshcheckdata!(data::InputBlocks, S::DirectSource, T) =
    stamp!(data, S, Val(S.plan.m == 1 ? 1 : 0))

# Read unscaled original blocks, never the overwritten factors. As with CSC
# assembly, exact zeros are omitted. Each row's terms retain column order;
# transposed products retain row order, so both use the existing reduction.
function JC.residualplanes!(rt, scale, xt, S::DirectSource,
        data::InputBlocks, transposed::Val)
    residualblockplanes!(rt, scale, xt, S.plan, data,
        Val(S.plan.m == 1), transposed)
end

# Select scalar storage outside the entry loop so block accesses have one type.
function residualblockplanes!(rt, scale, xt, plan::DirectPlan,
        data::InputBlocks, ::Val{scalar}, ::Val{transposed}) where {scalar,transposed}
    m = plan.m
    mode = plan.modeblocks
    W = size(scale, 1)
    for (q, st) in enumerate(plan.stencils)
        ro = (Int(st.block.row) - 1)*m
        co = (Int(st.block.col) - 1)*m
        D = scalar ? data.scalars : data.blocks[q]
        inputcolumns(mode, m, st.block.diagonal) do j, lo, hi
            @inbounds for i in lo:hi
                a = D[scalar ? q : storedposition(mode, i, j, m, st.block.diagonal)]
                iszero(a) && continue
                am = checkmagnitude(complex(eltype(xt)), a)
                to, from = transposed ? (co + j, ro + i) : (ro + i, co + j)
                JC.subtractproduct!(rt, scale, xt, to, from, a, am, W)
            end
        end
    end
    return nothing
end

function JC.buildcoupling(plan::JC.PreconditionerPlan, S::JC.AbstractModeCoupling, sys,
    f::StructuredFactorization)
    source = directsource(something(f.precision, JC.factorprecision(plan, sys)), plan, S,
        sys, f)
    return source, nothing, nothing
end
JC.couplingoperator(S::DirectSource, nzval, plan, cosfd) = JC.BlockJacobian(S, cosfd)
# the stencil of each block by its row and column
function stencilindices(p::DirectPlan)
    index = Dict{Tuple{Int,Int},Int}()
    for k in eachindex(p.stencils)
        block = p.stencils[k].block
        index[(Int(block.row)::Int, Int(block.col)::Int)] = k
    end
    return index
end
# Matching reads the unscaled original blocks, before factor storage exists.
function matchblocks(S::DirectSource{T}, W::InputBlocks{T}, original;
        paired = Tuple{Int,Int}[]) where T
    p = S.plan
    m = p.m
    mode = p.modeblocks
    indices = stencilindices(p)
    entries = (a, b) -> begin
        k = indices[(a, b)]
        if m == 1
            value = W.scalars[k]
            (r, c) -> value
        else
            values = W.blocks[k]
            diagonal = p.stencils[k].block.diagonal
            (r, c) -> @inbounds values[storedposition(mode, r, c, m, diagonal)]
        end
    end
    return matchblocks(original, UniformPartition(m, p.n÷m), mode, W.rowmax, entries, T;
        paired)
end

function prepare!(S::DirectSource, f::StructuredFactorization, phases)
    KernelAbstractions.get_backend(phases) isa JC.CPU || return deviceprepare!(S, f, phases)
    p = S.plan
    W = assembleinputs!(S, phases)
    original = Dict((Int(st.block.row),
        Int(st.block.col)) => st.block.diagonal for st in p.stencils)
    roworder = f.matching ? matchblocks(S, W, original; f.paired) : collect(1:p.n÷p.m)
    return analyze!(S, f, original, roworder, JC.blockworkers(JC.CPU()))
end
# the analysis of the source `S` for `f` with the row matching `roworder`,
# for `workers` workers, and no block delayed
function analyze!(S::DirectSource, f::StructuredFactorization, original, roworder, workers)
    p = S.plan
    S.symbolic = symbolic(original, UniformPartition(p.m, p.n÷p.m), p.modeblocks, p.m, f;
        roworder, workers)
    S.factorization = f
    S.roworder, S.workers = roworder, workers
    empty!(S.delayed)
    return S
end
# the input blocks of the source's plan: (row node, column node) => whether
# the block is compact
inputoriginal(S::DirectSource) = Dict((Int(st.block.row), Int(st.block.col)) =>
    st.block.diagonal for st in S.plan.stencils)

"""
    DELAYROUNDS

The most rounds of delays a factorization of a direct source makes before
its failure goes to the preconditioner's recovery, `2`
([`delay!`](@ref JosephsonCircuits.StructuredLU.delay!)). A round delays
every block which fails in one elimination, on a device those of the
first level where one fails, so the first takes the blocks which the
order of the analysis makes singular; the second moves
the delayed blocks which are singular until another delayed block is
eliminated behind the others. A block which fails after that is singular
in the factors' precision or in a chain of delayed blocks, which the
recovery (promotion, perturbed pivots, then the sparse factorization of
an escalation, which pivots across the nodes) answers in one step.
"""
const DELAYROUNDS = 2

"""
    delay!(S::DirectSource, steps)

Delay the blocks of the steps `steps` of the source's analysis, whose
pivot blocks failed ([`PIVOTDELAY`](@ref
JosephsonCircuits.StructuredLU.PIVOTDELAY)), to the end of the
elimination, in the order of their steps, after the blocks delayed before
them which did not fail, and analyse again with the same row matching
and workers: returns `true`, or `false` when the steps
name no block or leave the order as it was, which another delay cannot
change, and when the factors of the new analysis would exceed the memory
budget the source was admitted in, which keeps the analysis it had.

This is the delayed pivot of multifrontal and supernodal solvers, taken
at the level of node blocks: a pivot block which is singular after the
Schur updates of the blocks before it, as a node block whose direct current
the circuit ties to the rest only through the promoted currents of coupled
inductors is until those currents are eliminated, is eliminated after
every other, when the elimination of the blocks it couples to has made it
regular. The order is decided by the pivots the factorization meets, not
by the circuit, and kept: the later factorizations of the solve reuse the
analysis, and one whose pivot fails delays its blocks in turn
(`tryfactorize!` factorizes afresh). The failed steps are those of the
failing factorization itself, an elimination which skips the Schur
updates of each failed step and goes on ([`failedsteps!`](@ref
JosephsonCircuits.StructuredLU.failedsteps!)): the blocks after a failed
one take the updates they take once it is delayed, so the one pass finds
every block which the order makes singular, with no elimination or
factors besides those of the factorization. The device factors read theirs from the statuses of their own
failed elimination, those of the first level where a step failed
(`devicefailedsteps`), whose blocks took no update of a failed step: a
host elimination would cost the factorization the device takes over, on
one thread and in the host's memory. An analysis is repeated once a
round of delays, at most
[`DELAYROUNDS`](@ref JosephsonCircuits.StructuredLU.DELAYROUNDS) times a
factorization. A
delayed block fails again where a pivot of it is at or below the
threshold of a perturbed pivot ([`PIVOTPERTURBATION`](@ref
JosephsonCircuits.PIVOTPERTURBATION)), a block singular in the factors'
precision rather than in the order, and leaves the factors singular, to
the preconditioner's recovery ([`refactorize!`](@ref
JosephsonCircuits.refactorize!)), once the rounds or the order run out. A
round which fails so costs one more elimination before the promotion,
that of the delayed analysis.

A delay changes the fill: a block moved behind the blocks it couples to
joins them in a clique, which can make the factors many times those of
the analysis the budget admitted. A source admitted in a memory budget,
as an [`Automatic`](@ref JosephsonCircuits.Automatic) request's full
Jacobian and a coupling set the preconditioner grows into are, sizes the
new analysis (`storagebound`) before its factors are allocated and
refuses a delay past that budget: the failure goes to the
preconditioner's recovery, whose last step is the backend's sparse
factorization.
"""
function delay!(S::DirectSource, steps)
    p = S.plan
    N = p.n÷p.m
    # the failed steps named by their blocks, which the new analysis keeps
    blocks = [S.symbolic.nodeorder[k] for k in steps if 1 <= k <= N]
    delayed = vcat(filter(b -> !(b in blocks), S.delayed), unique!(blocks))
    (isempty(blocks) || delayed == S.delayed) && return false
    kept = (S.symbolic, S.schedule)
    S.symbolic = symbolic(inputoriginal(S), UniformPartition(p.m, N), p.modeblocks, p.m,
        S.factorization; roworder = S.roworder, workers = S.workers, delayed,
        hint = first(kept))
    if S.budget < typemax(Int) && planbytes(S, !isnothing(S.system)) > S.budget
        S.symbolic, S.schedule = kept
        return false
    end
    copyto!(resize!(S.delayed, length(delayed)), delayed)
    return true
end
function copyinputs!(F::Factors{T,K}, W::InputBlocks{T}) where {T,K}
    plan = F.symbolic
    m = plan.m
    mode = plan.modeblocks
    copyto!(F.rowmax, W.rowmax)
    for (k, b) in enumerate(plan.input)
        slot = Int(b.slot)
        if K == 1
            F.scalars[slot] = W.scalars[k]
        elseif b.diagonal == plan.diagonal[slot]
            F.blocks[slot] === W.blocks[k] || copyto!(F.blocks[slot], W.blocks[k])
        else
            inputentries(mode, m, b.diagonal) do r, c
                src = storedposition(mode, r, c, m, b.diagonal)
                dst = storedposition(mode, r, c, m, plan.diagonal[slot])
                @inbounds F.blocks[slot][dst] = W.blocks[k][src]
            end
        end
    end
    return F
end

# Consume prepared inputs, keeping their buffers where the selected
# schedule preserves storage kind. Only promotions and fill need new blocks.
function inputworkspace(S::DirectSource{T};
        check = checkseverysolve(S.factorization)) where T
    plan = S.symbolic
    W = S.inputs
    blocks = plan.m == 1 ? Matrix{T}[] : Vector{Matrix{T}}(undef, length(plan.shapes))
    if plan.m != 1
        for (k, b) in enumerate(plan.input)
            slot = Int(b.slot)
            b.diagonal == plan.diagonal[slot] && (blocks[slot] = W.blocks[k])
        end
        for slot in eachindex(blocks)
            isassigned(blocks, slot) || (blocks[slot] = zeros(T, plan.shapes[slot]))
        end
    end
    F = workspace(plan, S, T; blocks, check)
    copyinputs!(F, W)
    S.inputs = nothing
    return F
end

function JC.factorize(f::StructuredFactorization, A::JC.BlockJacobian{<:DirectSource})
    S = A.structure
    checkfactorprecision(f, S)
    KernelAbstractions.get_backend(A.phimatrix) isa JC.CPU ||
        return devicefactorize(f, S, A.phimatrix)
    if S.symbolic === nothing || !sameplan(f, S.factorization)
        prepare!(S, f, A.phimatrix)
    elseif S.inputs === nothing || !isequal(vec(A.phimatrix), S.phases)
        assembleinputs!(S, A.phimatrix)
    end
    S.factorization = f
    rounds = 0
    while true
        F = inputworkspace(S; check = checkseverysolve(f))
        F.pivotfloor = pivotfloor(f, eltype(S))
        # an elimination which may delay records its failed steps and goes
        # on past them (`failedsteps!`)
        search = iszero(F.pivotfloor) && rounds < DELAYROUNDS
        failed = search ? zeros(Bool, length(S.symbolic.steps)) : NOSEARCH
        try
            return finishfactor!(equilibrate!(F); failed)
        catch e
            # the failed pivot blocks delayed to the end of the order
            # (`delay!`), a round at a time
            e isa SingularException && search || rethrow()
            rounds += 1
            steps = findall(failed)
            delay!(S, isempty(steps) ? [e.info] : steps) || rethrow()
            assembleinputs!(S, A.phimatrix)
        end
    end
end
# the linear blocks of the factors' source shifted to `K(jw + shift)` from
# their next factorization on (`JC.growthrecovery!`)
JC.shiftfactors!(@nospecialize(F::Factors), shift, @nospecialize(sys)) =
    shiftsource!(F.source, shift, sys)
function shiftsource!(S::DirectSource, shift, @nospecialize(sys))
    S.shift = shift
    JC.refreshcoupling!(S, nothing, sys)
    return true
end
shiftsource!(@nospecialize(S), shift, @nospecialize(sys)) = false
JC.factorshift(@nospecialize(F::Factors)) = sourceshift(F.source)
sourceshift(S::DirectSource) = S.shift
sourceshift(S) = 0.0
function JC.refactorize!(f::StructuredFactorization, @nospecialize(F::Factors),
    A::JC.BlockJacobian{<:DirectSource})
    checkfactorprecision(f, A.structure)
    F.checkall = checkseverysolve(f)
    F.pivotfloor = pivotfloor(f, eltype(A.structure))
    return refactor!(F, A)
end

# Size the selected schedule without allocating its numeric factors. Input
# assembly is temporary; count retained assembly data, symbolic analysis,
# scaling, pivots, one RHS, the small dense kernels' work and conservative
# array/object overhead. Residual
# work and KLU recovery, when needed later, require additional storage.
# `arraybytes` is the overhead counted per array, of the blocks and of the
# retained data (`retainedbytes`), `objectbytes` once.
function storagebound(S::DirectSource, sys; arraybytes = 256, objectbytes = 512)
    S.symbolic === nothing && prepare!(S, S.factorization, JC.cosphimatrix(sys))
    return planbytes(S, !(sys.nonlineartermplan.backend isa JC.CPU); arraybytes,
        objectbytes)
end
# the bound of the source's analysis, with the device factors where
# `device`
function planbytes(S::DirectSource{T}, device::Bool; arraybytes = 256,
        objectbytes = 512) where T
    p = S.symbolic
    n = p.n
    N = length(p.steps)
    metadata = retainedbytes((S.plan, S.junctions, S.linear, S.phases, S.matrix, p,
        S.factorization), arraybytes)
    values = sum(prod, p.shapes; init = 0) + 2p.m*N
    # each worker's work of the small dense kernels, two arrays
    small = max(p.workers, 1)*(smallkernelbytes(T, smallwidth(p, T)) + 2arraybytes)
    # on a device, the device factors besides (`devicebytes`)
    return metadata + values*sizeof(T) +
        n*(2sizeof(Float64) + sizeof(LinearAlgebra.BlasInt)) +
        arraybytes*length(p.shapes) + small + objectbytes + (device ? devicebytes(S) : 0)
end
# The bytes the object `x` holds, counted by its structure: an array its
# contents and `arraybytes` for its object, a non-isbits element its own;
# an object its own size and what its references hold. An object reached
# twice is counted twice, so this bounds the memory from above.
retainedbytes(x, arraybytes) = isbits(x) ? sizeof(x) : structurebytes(x, arraybytes)
retainedbytes(::Union{Module,Function,Type,Symbol}, arraybytes) = 0
retainedbytes(x::String, arraybytes) = sizeof(x)
retainedbytes(x::BitArray, arraybytes) = sizeof(x.chunks) + 2arraybytes
function retainedbytes(x::Union{Array,Memory}, arraybytes)
    bytes = sizeof(x) + arraybytes
    isbitstype(eltype(x)) && return bytes
    for i in eachindex(x)
        isassigned(x, i) && (bytes += retainedbytes(x[i], arraybytes))
    end
    return bytes
end
function structurebytes(x, arraybytes)
    bytes = sizeof(x)
    for k in 1:nfields(x)
        isdefined(x, k) || continue
        f = getfield(x, k)
        isbits(f) || (bytes += retainedbytes(f, arraybytes))
    end
    return bytes
end

function sizedsource(plan, S, sys, f::StructuredFactorization)
    source = directsource(something(f.precision, JC.factorprecision(plan, sys)), plan, S,
        sys, f)
    prepare!(source, f, JC.cosphimatrix(sys))
    return storagebound(source, sys), source
end
# A lower bound on the candidate's storage (`storagebound`) from the
# patterns alone, before any block is assembled: its factors keep every
# input block (`inputworkspace`), compact where the block holds mode
# diagonal entries alone and dense elsewhere, with the scaling, the pivots
# and the two columns a node block's solve takes. A candidate whose bound
# exceeds the budget is refused without assembling its inputs.
function inputstoragebound(plan, S, sys, f)
    T = something(f.precision, JC.factorprecision(plan, sys))
    (; Amatrixindices, Amatrixconjindices, Rbnm, Nmodes, Nbranches, layout) = plan
    keep = JC.couplingmask(S, Nmodes, plan.Amatrixmodes)
    coupled = couplesmodes(JC.restrictmodecoupling(Amatrixindices, keep),
        JC.restrictmodecoupling(Amatrixconjindices, keep), keep, Nmodes)
    N = layout.dim÷Nmodes
    pairptr, pairrow, _, _ = JC.junctionpairtable(Int32, Float32, sys.Ljb,
        JC.branchnodesandsigns(Rbnm, Nmodes, Nbranches), N)
    _, original, _ = inputpattern(linearmatrices(sys), Nmodes, N, pairptr, pairrow, coupled)
    m = JC.noderows(layout)
    compact = m == 1 ? 1 : m*modecolumns(layoutmodeblocks(layout, m))
    entries = sum(diagonal -> diagonal ? compact : m^2, values(original);
        init = 0) + 2m*N
    return entries*sizeof(T) +
        layout.rdim*(2sizeof(Float64) + sizeof(LinearAlgebra.BlasInt))
end
function JC.couplingsize(plan::JC.PreconditionerPlan, S::JC.AbstractModeCoupling, sys,
        f::StructuredFactorization; budget::Integer = typemax(Int))
    chosen = something(S.factorization, f)
    chosen isa StructuredFactorization || return JC.couplingsize(plan, S, sys,
        chosen; budget)
    lower = inputstoragebound(plan, S, sys, chosen)
    lower > budget && return lower, nothing, false
    bytes, source = sizedsource(plan, S, sys, chosen)
    return bytes, nothing, true
end
function JC.sizedcoupling(plan::JC.PreconditionerPlan, S::JC.AbstractModeCoupling, sys,
        f::StructuredFactorization; budget::Integer)
    lower = inputstoragebound(plan, S, sys, f)
    lower > budget && return lower, nothing
    bytes, source = sizedsource(plan, S, sys, f)
    JC.admitted!(source, budget)
    return bytes, (source, nothing, nothing)
end
# the delays of the source's factors are held to the budget (`delay!`)
function JC.admitted!(S::DirectSource, budget::Integer)
    S.budget = budget
    return S
end
JC.couplingsizeisstructural(f::StructuredFactorization) = !f.matching
function JC.preparecoupling(pc::JC.ModeCouplingPreconditioner, S::JC.AbstractModeCoupling,
        f::StructuredFactorization, plan::JC.PreconditionerPlan; budget::Integer)
    if !f.matching
        bytes, ordering = JC.couplingsize!(pc, S, f, plan; budget)
        return bytes, ordering, nothing
    end
    pc.sizings += 1
    bytes, prepared = JC.sizedcoupling(plan, S, pc.sys, f; budget)
    return bytes, nothing, prepared
end
