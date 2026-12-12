# The device sweep on the structured factors (`StructuredLU.SweepFactors`),
# the default factorization of a device sweep (`StructuredFactorization`),
# cuDSS's uniform batch (`CUDSSFactorization`) the alternative: the sweep
# matrix's structured plan in the nested dissection order of its nodes,
# made once on the host from its pattern, matched to the first frequency's
# values and with the blocks whose pivots fail there delayed, both decided
# on the device and the plan made again; each batch scattered into the
# factors from the values the sweep assembles and equilibrates, eliminated,
# and solved with one step of refinement against the residual of those
# values, as cuDSS refines a solve by `DEVICEREFINESTEPS`. The sweep's
# backward error check follows as it does for cuDSS, and a system which
# misses it is factorized again with a matching of its own values
# (`structuredmatched`), as cuDSS's recovery does.

"""
    SweepStructure

The structured plan of a device sweep's matrix and what it is made again
from, on the host: the matrix's block partition `input`, mode `layout`,
the candidate blocks `original` (`true` for a mode diagonal one), the
blocks eliminated first, `leading`, the pivots in their coupled groups
of the promoted currents which are not, `coupled`, by which the matching
judges their diagonal blocks too, the matching of the row blocks,
`roworder`, whether it has been made (`matched`), the blocks delayed to
the end of the order, `delayed`, the sparsity `pattern` of the matrix,
its factorization, and the plan and its schedule. The plan of the
pattern is made once a sweep in the identity matching; the matching of
the values of the first system of the sweep's first batch
([`matchsweep!`](@ref)) and the blocks whose pivots that batch replaced
([`delaysweep!`](@ref)) make it again, and a sweep which takes this one
over keeps them. A system factorized again with its own matching
(`structuredmatched`) takes the partition, the pattern and the leading
and delayed blocks.
"""
mutable struct SweepStructure{P<:StructuredLU.BlockPartition,L<:StructuredLU.ModeBlocks,F}
    const input::P
    const layout::L
    const original::Dict{Tuple{Int,Int},Bool}
    const leading::Vector{Int}
    const coupled::Dict{Int,Float64}
    const roworder::Vector{Int}
    matched::Bool
    const delayed::Vector{Int}
    const pattern::SparseMatrixCSC{Bool,Int}
    const factorization::F
    plan::StructuredLU.Symbolic
    schedule::StructuredLU.SweepSchedule
end

# The structured plan of a sweep's matrix, `lsys.Asparse`, for a
# structured factorization `f`, from its pattern, in the identity matching,
# the matching of a factorization with one left to `matchsweep!`; `nothing`
# for any other factorization, which is cuDSS's. The leading blocks are
# admitted by the first entries of the matrix's blocks, as the pump solve
# admits them from its linear blocks (`admitleading`).
function sweepstructure(lsys::HBLinearizedSystem, f::StructuredFactorization)
    A = lsys.Asparse
    input, layout = StructuredLU.matrixpartition(A, f)
    original = StructuredLU.blockpattern(A, input, layout)
    leading, coupled = StructuredLU.leadingblocks(A, input, original, f)
    roworder = collect(1:StructuredLU.blockcount(input))
    plan = StructuredLU.symbolic(original, input, layout, f.m, f; roworder, leading)
    pattern = SparseMatrixCSC(size(A)..., copy(SparseArrays.getcolptr(A)), copy(rowvals(A)),
        zeros(Bool, nnz(A)))
    return SweepStructure(input, layout, original, leading, coupled, roworder, !f.matching, Int[],
        pattern, f, plan, StructuredLU.sweepschedule(pattern, input, layout, plan))
end
sweepstructure(lsys::HBLinearizedSystem, f) = nothing

# The device bytes of the structured factors of a sweep on the schedule
# `s`, with `nrhs` right-hand sides, as `(fixed, system)`: the schedule's
# tables, which the batch shares, and each system's slots, pivots and
# substitution work and the residual and correction of its refinement.
function schedulebytes(s::StructuredLU.SweepSchedule, nrhs::Integer)
    T = Complex{Float64}
    return (fixed = StructuredLU.sweeptablebytes(s),
        system = StructuredLU.sweepsystembytes(s, T, nrhs) + 2*s.n*nrhs*sizeof(T))
end

# the options of a device sweep's factorization which a kept sweep must
# have been built with: its kind and its settings
sweepoptions(f) = (nameof(typeof(f)), solverkwargs(f))

"""
    StructuredSweep

The structured factors of a batch of the device sweep, bound to the
batch's values `nzval` in the stored order of the system matrix, with the
batch's structure (`rowptr`, `colind`, the stored entries grouped by
`colind` in `order`, `segptr`, and the column of each, `colof`) for the
residual of the refinement, its residual `R` and correction `D`, and the
steps of refinement each solve takes, `refinesteps`.
"""
struct StructuredSweep{F,V,I,J,A}
    factors::F
    nzval::V
    rowptr::I
    colind::I
    order::J
    segptr::J
    colof::I
    R::A
    D::A
    refinesteps::Int
end

# the structured factors of the systems whose values are `nzval`, with the
# right-hand sides `B`, on the schedule of the batch `b` or `schedule`
function structuredsweep(b, nzval, B, schedule, backend; refinesteps::Integer = DEVICEREFINESTEPS)
    T = eltype(nzval)
    n, nrhs, nb = size(B)
    F = StructuredLU.sweepfactors(schedule, T, nb, nrhs, backend)
    return StructuredSweep(F, nzval, b.rowptr, b.colind, b.equil.order, b.equil.segptr,
        b.plan.colof, similar(B), similar(B), Int(refinesteps))
end
structuredsweep(b, backend) = structuredsweep(b, b.nzval, b.B, b.structured.schedule, backend)

"""
    SWEEPRECOVERYSTEPS

The steps of iterative refinement each solve of a device sweep's system
factorized again with its own matching takes ([`resolvematched!`](@ref)):
two, as cuDSS refines the solves of a factorization which replaced a pivot
(its `ir_n_steps` in the package's settings): a pivot the factors
replaced ([`SWEEPPIVOTEPS`](@ref StructuredLU.SWEEPPIVOTEPS)) perturbs
them, and the refinement takes the perturbation out.
"""
const SWEEPRECOVERYSTEPS = 2

# The plan of one system of a sweep with the matching `roworder` of its own
# values (`systemmatching`) and the blocks `delayed` at the end of the
# order: of the sweep's pattern, with its leading blocks, symbolic.
function matchedplan(st::SweepStructure, roworder, delayed)
    f = st.factorization
    return StructuredLU.symbolic(st.original, st.input, st.layout, f.m, f; roworder,
        st.leading, delayed)
end
# the structured factors of one system of a sweep, whose values `nzval`
# hold, on the schedule of its plan `plan` (`matchedplan`): a batch of
# one, its solves refined by `SWEEPRECOVERYSTEPS` steps
function structuredmatched(b, nzval, B, backend, plan)
    st = b.structured
    schedule = StructuredLU.sweepschedule(st.pattern, st.input, st.layout, plan)
    return structuredsweep(b, nzval, B, schedule, backend; refinesteps = SWEEPRECOVERYSTEPS)
end
# the matching of the row blocks of one system of a sweep, the values
# `nzval` hold, equilibrated, made on the device (`devicematching`), which
# permutes the row blocks so that the diagonal blocks hold the system's
# largest entries; the sweep's for a factorization without matching
systemmatching(b, nzval) = b.structured.factorization.matching ?
    devicematching(b, b.structured, nzval) : b.structured.roworder

"""
    SWEEPMATCHSCRATCH

The device bytes the candidate blocks of a device sweep's matching
(`devicematching`) are filled and factorized in at once: `2^28`, the
scratch of the pump solve's matching (`deviceprepare!`). The candidates
are taken in groups which fit in it.
"""
const SWEEPMATCHSCRATCH = 2^28

# The matching of the row blocks of the system `k` of the values `nzval`
# of a sweep's batch `b`, equilibrated, to the column blocks of the plan
# `st`, `StructuredLU.matchblocks`'s, the qualities of the candidate blocks
# computed on the device (`sweepqualities`) from the rows' largest entries
# (`sweeprowmax!`): the diagonal candidates first, which keep the identity
# where they are all adequate, and every candidate of a width otherwise, as
# the pump solve's matching takes them (`deviceprepare!`); a move the
# coupled current blocks ask for kept where the plan of the matching by
# the blocks' own pivots needs it (`StructuredLU.coupledmoves`). Only the
# qualities, a number a candidate, are read back, and the first entries of
# the rows that judgment reads.
function devicematching(b, st::SweepStructure, nzval, k::Integer = 1;
        scratchbytes::Integer = SWEEPMATCHSCRATCH)
    backend = KernelAbstractions.get_backend(nzval)
    n = size(st.pattern, 1)
    N = StructuredLU.blockcount(st.input)
    starts = tobackend(backend, [StructuredLU.blockstart(st.input, a) for a in 1:N + 1])
    rowmax = KernelAbstractions.allocate(backend, Float64, n)
    try
        sweeprowmax!(backend, 256)(rowmax, nzval, b.equil.order, b.equil.segptr, k; ndrange = n)
        quality(pairs) = sweepqualities(st, nzval, k, rowmax, starts, pairs, backend; scratchbytes)
        known = quality(StructuredLU.diagonalcandidates(st.original, N))
        if !StructuredLU.diagonaladequate(known, N, sqrt(eps(Float64)), st.coupled)
            merge!(known, quality(filter(((a, c),) -> StructuredLU.blockwidth(st.input, a) ==
                StructuredLU.blockwidth(st.input, c), StructuredLU.othercandidates(st.original, known))))
        end
        good = (a, c) -> known[(a, c)]
        roworder = StructuredLU.matchblocks(good, st.original, st.input, eltype(nzval); st.leading,
            st.coupled)
        rematch() = StructuredLU.matchblocks(good, st.original, st.input, eltype(nzval); st.leading)
        order(ro) = matchedplan(st, ro, st.delayed).nodeorder
        return StructuredLU.coupledmoves(firstentries(b, nzval, k, st.input), roworder, rematch,
            order, st.original, st.coupled, eltype(nzval))
    finally
        foreach(releasearray!, (starts, rowmax))
    end
end

# The first entry of the block (a, c), at the first row of the row block
# `a` and the first column of the column block `c`, of the system `k` of
# the values `nzval`, in the compressed rows of the batch `b`, zero where
# the matrix stores none: the entries of a row copied from the device
# straight to the host at the first entry asked of it, and nothing read
# before one is
function firstentries(b, nzval, k, input)
    rows = Dict{Int,Tuple{Vector{Int},Vector{eltype(nzval)}}}()
    fetch(x, i, n) = copyto!(Vector{eltype(x)}(undef, n), 1, x, i, n)
    offset = (k - 1)*size(nzval, 1)
    return (a, c) -> begin
        i = StructuredLU.blockstart(input, a)
        columns, values = get!(rows, i) do
            base = Int(only(fetch(b.rowptr, 1, 1)))
            lo, hi = Int.(fetch(b.rowptr, i, 2)) .- base .+ 1
            Int.(fetch(b.colind, lo, hi - lo)) .- base .+ 1, fetch(nzval, offset + lo, hi - lo)
        end
        p = findfirst(==(StructuredLU.blockstart(input, c)), columns)
        isnothing(p) ? zero(eltype(nzval)) : values[p]
    end
end

# The qualities of the candidate blocks `pairs` (row block, column block)
# of the system `k` of `nzval`, those of `StructuredLU.blockquality`: each
# candidate's entries, its rows divided by their largest entries `rowmax`,
# filled into the device scratch and factorized there with partial
# pivoting, its quality the smallest pivot, zero for a candidate which is
# singular or not finite; in groups of candidates which fit in
# `scratchbytes`.
function sweepqualities(st::SweepStructure, nzval, k, rowmax, starts, pairs, backend;
        scratchbytes::Integer)
    T = eltype(nzval)
    out = Dict{Tuple{Int,Int},Float64}()
    isempty(pairs) && return out
    width(p) = StructuredLU.blockwidth(st.input, first(p))
    colptr = rowvals = nothing
    lo = 1
    try
        colptr = tobackend(backend, SparseArrays.getcolptr(st.pattern))
        rowvals = tobackend(backend, SparseArrays.rowvals(st.pattern))
        while lo <= length(pairs)
            hi, bytes = lo, width(pairs[lo])^2*sizeof(T)
            while hi < length(pairs) && bytes + width(pairs[hi + 1])^2*sizeof(T) <= scratchbytes
                hi += 1
                bytes += width(pairs[hi])^2*sizeof(T)
            end
            group = view(pairs, lo:hi)
            offsets = cumsum([0; [width(p)^2 for p in group]])
            cand = tobackend(backend, reduce(vcat, [[a, c, st.original[(a, c)]] for (a, c) in group]))
            offs = tobackend(backend, offsets)
            D = KernelAbstractions.allocate(backend, T, offsets[end])
            q = KernelAbstractions.allocate(backend, Float64, length(group))
            sweepcandidatequality!(backend, 64)(q, D, cand, offs, starts, nzval, k, colptr,
                rowvals, rowmax; ndrange = length(group))
            for (p, v) in zip(group, Array(q))
                out[p] = v
            end
            foreach(releasearray!, (cand, offs, D, q))
            lo = hi + 1
        end
    finally
        foreach(x -> isnothing(x) || releasearray!(x), (colptr, rowvals))
    end
    return out
end

# one work item per row: the largest entry of the row of the system `k`,
# by `max(|re|, |im|)`, the stored entries of the row grouped by `order`
# and `segptr`
@kernel function sweeprowmax!(rowmax, @Const(nzval), @Const(order), @Const(segptr), k)
    i = @index(Global)
    @inbounds begin
        x = 0.0
        for q in Int(segptr[i]):Int(segptr[i + 1]) - 1
            x = max(x, Float64(StructuredLU.component(nzval[Int(order[q]), k])))
        end
        rowmax[i] = x
    end
end

# one work item per candidate block, `cand` holding its row block, column
# block and whether it is mode diagonal: its entries of the system `k`,
# divided by their rows' largest entries, into `D` from `offsets`, then
# its LU with partial pivoting there, a mode diagonal block's pivots chosen
# by magnitude as its tiles' are (`StructuredLU.blockquality`), a dense
# one's by `|re| + |im|` as LAPACK's are; the quality the smallest pivot's
# magnitude, zero for a zero pivot or an entry which is not finite
@kernel function sweepcandidatequality!(q, D, @Const(cand), @Const(offsets), @Const(starts),
        @Const(nzval), k, @Const(colptr), @Const(rowvals), @Const(rowmax))
    t = @index(Global)
    @inbounds begin
        T = eltype(D)
        a = Int(cand[3t - 2]); c = Int(cand[3t - 1]); compact = cand[3t] != 0
        ra = Int(starts[a]) - 1; m = Int(starts[a + 1]) - 1 - ra
        cb = Int(starts[c]) - 1
        o = Int(offsets[t])
        for x in 1:m*m
            D[o + x] = zero(T)
        end
        # a row whose largest entry is not finite is not finite
        for r in 1:m
            s = rowmax[ra + r]
            if !isfinite(s)
                for j in 1:m
                    D[o + r + (j - 1)*m] = zero(T)/s
                end
            end
        end
        for j in 1:m
            for p in Int(colptr[cb + j]):Int(colptr[cb + j + 1]) - 1
                i = Int(rowvals[p]) - ra
                if 1 <= i <= m
                    s = rowmax[ra + i]
                    D[o + i + (j - 1)*m] = iszero(s) ? zero(T) : T(nzval[p, k]/s)
                end
            end
        end
        finite = true
        for x in 1:m*m
            finite &= isfinite(D[o + x])
        end
        quality = finite ? Inf : 0.0
        for j in 1:m
            finite || break
            # the pivot of the column, the first of the largest
            pr = j
            best = compact ? abs(D[o + j + (j - 1)*m]) : abs1(D[o + j + (j - 1)*m])
            for i in j + 1:m
                v = compact ? abs(D[o + i + (j - 1)*m]) : abs1(D[o + i + (j - 1)*m])
                if v > best
                    pr, best = i, v
                end
            end
            if pr != j
                for x in 1:m
                    D[o + j + (x - 1)*m], D[o + pr + (x - 1)*m] =
                        D[o + pr + (x - 1)*m], D[o + j + (x - 1)*m]
                end
            end
            d = D[o + j + (j - 1)*m]
            if iszero(d)
                quality = 0.0
                break
            end
            quality = min(quality, Float64(abs(d)))
            for i in j + 1:m
                l = D[o + i + (j - 1)*m]/d
                D[o + i + (j - 1)*m] = l
                for x in j + 1:m
                    D[o + i + (x - 1)*m] -= l*D[o + j + (x - 1)*m]
                end
            end
        end
        q[t] = isfinite(quality) ? quality : 0.0
    end
end
@inline abs1(z) = abs(real(z)) + abs(imag(z))

"""
    matchsweep!(ds::DeviceSweep, S::StructuredSweep)

Match the row blocks of a device sweep's structured plan to the values of
the first system of its first batch, assembled and equilibrated, before
the batch is factorized: the qualities of the candidate blocks computed
on the device and the matching made from them (`devicematching`), and,
for a matching which moves a row block, the plan made again in it, a
symbolic plan of the sweep's pattern, and the batch's factors rebuilt on
its schedule, the old ones given back; once for the sweep's structure,
which the sweeps that take it over keep. A plan whose factors the free
memory does not hold beside the batch's keeps the identity matching. The
matching is made from the equilibrated values the factors take, as the
recovery's is (`structuredmatched`), rather than on the host from the
sweep's matrix at the first frequency, which is not equilibrated; the
device's qualities cost no more than the host's at a few hundred node
blocks and less beyond. The factors of cuDSS are returned as they are.
"""
function matchsweep!(ds, S::StructuredSweep)
    st = ds.batch.structured
    st.matched && return S
    st.matched = true
    roworder = devicematching(ds.batch, st, ds.batch.nzval)
    roworder == st.roworder && return S
    f = st.factorization
    next = StructuredLU.symbolic(st.original, st.input, st.layout, f.m, f; roworder, st.leading,
        st.delayed)
    S, replanned = replansweep!(ds, S, next)
    replanned && copyto!(st.roworder, roworder)
    return S
end
matchsweep!(ds, S) = S

# The batch's structured factors `S` rebuilt on the schedule of the plan
# `next` of the sweep's pattern, the old ones given back, and the plan and
# schedule the sweep's structure holds replaced, with whether they were: a
# plan whose factors the free memory does not hold beside the batch's
# leaves `S` as it is.
function replansweep!(ds, S::StructuredSweep, next)
    b = ds.batch
    st = b.structured
    schedule = StructuredLU.sweepschedule(st.pattern, st.input, st.layout, next)
    old, new = schedulebytes(S.factors.schedule, S.factors.nrhs), schedulebytes(schedule, S.factors.nrhs)
    extra = new.fixed - old.fixed + ds.nb*(new.system - old.system)
    extra <= 0 || extra <= memorybudget(ds.backend) || return S, false
    ds.factorization[] = nothing
    _cudss_release!(S)
    S = structuredsweep(b, b.nzval, b.B, schedule, ds.backend)
    ds.factorization[] = S
    st.plan, st.schedule = next, schedule
    return S, true
end

"""
    delaysweep!(ds::DeviceSweep, S::StructuredSweep, count; rounds = DELAYROUNDS)

Delay the node blocks whose pivots the first batch of a device sweep's
structured factors `S` replaced, the batch's first `count` systems: the
steps of each system whose pivots were at or below the rounding of their
row ([`SWEEPPIVOTEPS`](@ref StructuredLU.SWEEPPIVOTEPS)), those of the
first level of the plan where any was (`sweepfailedsteps`), name their
blocks, and the plan is made
again with the union of those blocks delayed to the end of the order, a
symbolic plan of the sweep's pattern, matching and leading blocks, with
no matrix values read. The batch's factors are rebuilt on the new
schedule, of the same batch, the old ones given back, and the batch
factorized again, at most [`DELAYROUNDS`](@ref
StructuredLU.DELAYROUNDS) times; the later batches of the sweep, and the
sweeps which take it over, keep the plan. A block singular in the order,
as that of a node joined only by perfectly coupled inductors is, is so at
every frequency. No system with a replaced pivot, or a plan whose
factors the free memory does not hold beside the batch's, leaves the
factors as they are, for the backward error check and the recovery of
`resolvematched!`. The factors of cuDSS are returned as they are.
"""
function delaysweep!(ds, S::StructuredSweep, count::Integer; rounds::Integer = StructuredLU.DELAYROUNDS)
    st = ds.batch.structured
    f = st.factorization
    for _ in 1:rounds
        blocks = unique!(st.plan.nodeorder[sweepfailedsteps(S.factors, st.plan.levels, count)])
        delayed = vcat(filter(x -> !(x in blocks), st.delayed), blocks)
        (isempty(blocks) || delayed == st.delayed) && break
        next = StructuredLU.symbolic(st.original, st.input, st.layout, f.m, f; st.roworder,
            st.leading, delayed)
        S, replanned = replansweep!(ds, S, next)
        replanned || break
        copyto!(resize!(st.delayed, length(delayed)), delayed)
        _cudss_sweeprefactorize!(S)
    end
    return S
end
delaysweep!(ds, S, count::Integer) = S

# The steps whose pivots the last elimination of the sweep factors `F`
# replaced in its first `count` systems, those of each system's first
# level of `levels`, the plan's, where any was: the blocks of that level
# take the updates of the levels before it alone, where none was replaced,
# while those of later levels took the updates of a replaced pivot, as
# the factors of a direct source take theirs (`devicefailedsteps`). The
# first status of each system is read from the device in one copy, and
# the flags of the steps only where one is set, copied rather than viewed,
# so that no derived array holds the factors' memory.
function sweepfailedsteps(F::StructuredLU.SweepFactors, levels, count::Integer)
    nb, N = F.nb, F.schedule.N
    first = copyto!(Vector{Int32}(undef, count), 1, F.status, 1, count)
    all(iszero, first) && return Int[]
    flags = copyto!(Vector{Int32}(undef, count*N), 1, F.status, nb + 1, count*N)
    failed = Int[]
    for k in 1:count
        iszero(first[k]) && continue
        for level in levels
            any(st -> !iszero(flags[(k - 1)*N + st]), level) || continue
            for st in level
                iszero(flags[(k - 1)*N + st]) || push!(failed, st)
            end
            break
        end
    end
    return unique!(failed)
end

# the residual `R = B - M X` of each system of the batch, a work item a
# group of `BACKWARDERRORCHUNK` right-hand sides of a row and system, as the
# backward error takes it (`rowresidual`), the groups of a row adjacent
# work items, so that they read each entry of the row together and it is
# read once from memory: `M` the batch's systems, the transposes of the
# matrix, rows contiguous in the stored values, `entry` the identity and
# `unknown` the column index array, or `transposed` the matrix, whose rows
# are read through the grouping of the stored entries by column
@kernel function sweepresidualkernel!(R, @Const(nzval), @Const(ptr), @Const(entry),
        @Const(unknown), @Const(X), @Const(B), n, nrhs)
    gid = @index(Global)
    @inbounds begin
        groups = cld(nrhs, BACKWARDERRORCHUNK)
        r0 = ((gid - 1) % groups)*BACKWARDERRORCHUNK
        i = ((gid - 1) ÷ groups) % n + 1
        k = (gid - 1) ÷ (groups*n) + 1
        res, _ = rowresidual(nzval, X, B, i, k, Int(ptr[i]), Int(ptr[i + 1]) - 1,
            entry, unknown, r0, nrhs, nothing, Val(BACKWARDERRORCHUNK))
        for c in 1:BACKWARDERRORCHUNK
            r0 + c <= nrhs && (R[i, r0 + c, k] = res[c])
        end
    end
end

# the residual of the solutions `X` of the batch's systems, or `transposed`
# of the matrix itself, into `S.R`
function sweepresidual!(S::StructuredSweep, X, B; transposed::Bool = false)
    n, nrhs, nb = size(X)
    ptr, entry, unknown = transposed ? (S.segptr, S.order, S.colof) :
        (S.rowptr, Base.OneTo(length(S.colind)), S.colind)
    sweepresidualkernel!(KernelAbstractions.get_backend(X), BACKWARDERRORTHREADS)(S.R,
        S.nzval, ptr, entry, unknown, X, B, n, nrhs;
        ndrange = n*cld(nrhs, BACKWARDERRORCHUNK)*nb)
    return S.R
end

_cudss_sweeprefactorize!(S::StructuredSweep; count::Bool = false, check::Bool = true) =
    (StructuredLU.sweeprefactor!(S.factors, S.nzval); S)
_cudss_sweeprestart!(S::StructuredSweep) = S
_cudss_sweepcheck(S::StructuredSweep) = nothing
_cudss_sweeppivots(S::StructuredSweep) = 0
function _cudss_sweepbytes(S::StructuredSweep)
    F = S.factors
    bytes = schedulebytes(F.schedule, F.nrhs)
    return bytes.fixed + F.nb*bytes.system
end
_cudss_sweepheldbytes(S::StructuredSweep) = _cudss_sweepbytes(S)

# The device bytes of a sweep's factorization, as `(fixed, system)`: the
# structured factors' follow from the schedule of the sweep's `structure`;
# cuDSS's are not known before its analysis of a batch (`nothing`), and
# after it are its estimate for the batch of `nb` systems made, shared
# among them.
factorbytes(structure::Nothing, nrhs::Integer) = nothing
factorbytes(structure::SweepStructure, nrhs::Integer) = schedulebytes(structure.schedule, nrhs)
factorbytes(S::StructuredSweep, nb::Integer) = schedulebytes(S.factors.schedule, S.factors.nrhs)
factorbytes(S, nb::Integer) = (fixed = 0, system = cld(_cudss_sweepbytes(S), nb))
function _cudss_release!(S::StructuredSweep)
    F = S.factors
    releasearrays!((F.buf, F.origin, F.inverse, F.reciprocal, F.status, F.work, S.R, S.D, F.dest,
        F.rowperm, F.perm))
    releasearrays!(F.tables)
    return nothing
end

# A solve of the batch's systems, the transposes of the matrix, or
# `transposed` of the matrix itself, which is the structured factors' own
# system, refined: the residual of the batch's values, its
# solve, and the correction added, `refinesteps` times.
function _cudss_sweepapply!(S::StructuredSweep, X, B; transposed::Bool = false)
    F = S.factors
    StructuredLU.sweepapply!(X, F, B; transposed = !transposed)
    for _ in 1:S.refinesteps
        sweepresidual!(S, X, B; transposed)
        StructuredLU.sweepapply!(S.D, F, S.R; transposed = !transposed)
        X .+= S.D
    end
    return X
end
# a further step of that refinement, its correction added where `mask` is
# one
refines(::StructuredSweep) = true
function sweeprefine!(S::StructuredSweep, X, B, mask; transposed::Bool)
    sweepresidual!(S, X, B; transposed)
    StructuredLU.sweepapply!(S.D, S.factors, S.R; transposed = !transposed)
    X .+= mask .* S.D
    return X
end
