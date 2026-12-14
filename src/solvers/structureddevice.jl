# The numeric phase of the structured factorization on a device, for the
# pump preconditioner. The plan, the matching included, is the host's
# (`prepare!` of the `DirectSource`, from the values at the first point,
# copied once); the device assembles the input blocks, equilibrates their
# rows and eliminates the plan level by level, every slot a part of one
# buffer: the dense pivots of a level by one batched LU, those diagonal in
# their modes by a kernel, the panels of the dense pivots by blocks of
# columns, batched products and a kernel of each block's triangle
# (`panelsolves!`), then a kernel of their column interchanges, the Schur
# updates of dense blocks by batched products in rounds which reach a block
# once each, and those of a block diagonal in its modes by a kernel. The
# batched calls take tables of pointers into the buffer, built once
# (`devicepointers`, `pointergemm!`, `blocktrsm!`, the CUDA extension).

function devicepointers end
function pointergemm! end
function blocktrsm! end
function registerlu! end
function pivotlusolves! end
function structuredpanels! end
function recursivelu! end
function structuredsolve! end
function structuredchainforward! end
function structuredchainbackward! end

# the fewest levels of one step the chain kernels of the solve take as a run,
# and the most blocks a level's panels reach there, those of a line's
# neighbours: one block of threads takes a run, which the wide levels of a
# meshed circuit's separators would hold back
const CHAINLEVELS = 4
const CHAINRECEIVERS = 2
# each level's one step for the backward chain kernel: its pivot's offset,
# the offset of its rows' origins, its position in the work vector, the
# first and last of its dense upper panels' receivers and of the receivers
# of those diagonal in their modes (zero for a level of several steps)
function chainsteps(s, p)
    out = zeros(Int, 7length(p.levels))
    for (l, level) in enumerate(p.levels)
        length(level) == 1 || continue
        k = only(level)
        g = s.levels[l].backwardgroups
        d = s.levels[l].backwarddiag
        out[7l - 6] = s.offset[p.steps[k].pivot]
        out[7l - 5] = (s.position[k] - 1)*s.m
        out[7l - 4] = (k - 1)*s.m
        out[7l - 3] = first(g)
        out[7l - 2] = last(g)
        out[7l - 1] = first(d)
        out[7l] = last(d)
    end
    return out
end
function singlelu! end
function singletrsm! end

# The batches of one block, the levels of a chain (one step a level, which
# KLU's order of a line makes), take the device's single block calls where
# the batched ones keep a floor: the LU of a pivot beyond the register LU,
# its panels' triangular solves and its solve's; and the column
# interchanges of at most `PERMUTEDPANELS` panels of a level go through a
# scratch of their blocks, a column a work item, where the interchange
# kernel would run a row's interchanges one after another
const PERMUTEDPANELS = 8

# whether the factors' dense pivots take the register LU, its panels the
# fused panel solve and their solves the fused pivot solve
registered(F) = registered(F.symbolic.m, eltype(F), KernelAbstractions.get_backend(F.buf))
registered(m, ::Type{T}, backend) where T = m <= JC.registerrows(backend, T) &&
    JC.levelpanels(m, sizeof(T))


# A step of the panels' blocked solves (`panelsolves!`): the product
# `C -= A B` of the pointer tables `a`, `b`, `c`, `C` of `w` columns and
# `r` the inner order, or, for empty tables, the triangle of the columns
# `j0+1:j0+w` of U (`upper`) or L
struct PanelStep
    a::UnitRange{Int}
    b::UnitRange{Int}
    c::UnitRange{Int}
    j0::Int
    w::Int
    r::Int
    upper::Bool
end

# The operations of one level of the elimination and of its substitutions.
# Ranges index the pointer table `bufptrs` into the buffer and the rows of
# the kernels' tables.
struct DeviceLevel
    getrf::UnitRange{Int}           # dense pivots: their blocks
    registers::UnitRange{Int}       #   and their rows of the register LU's table
    pivotstart::Int                 # their first pivot position
    trsma::UnitRange{Int}           # dense panels: the pivot, repeated
    trsmb::UnitRange{Int}           #   and the panel
    panelsteps::Vector{PanelStep}   # their blocked solves (`panelsolves!`)
    swaps::UnitRange{Int}           # dense panels' column interchanges
    modes::UnitRange{Int}           # pivots diagonal in their modes
    rightmodes::UnitRange{Int}      # their panels
    densetargets::UnitRange{Int}    # updates with a diagonal operand, dense targets
    compacttargets::UnitRange{Int}  # and compact targets
    gemm::Vector{NTuple{3,UnitRange{Int}}} # dense updates, by round
    forward::UnitRange{Int}         # forward substitution: the work items of the dense lower panels
    forwardgroups::UnitRange{Int}   #   and their receivers
    forwarddiag::UnitRange{Int}     #   and diagonal ones, by receiver
    backward::UnitRange{Int}        # back substitution: those of the dense upper panels
    backwardgroups::UnitRange{Int}  #   and their receivers
    backwarddiag::UnitRange{Int}    #   and diagonal ones, by receiver
    interchanges::UnitRange{Int}    # the dense pivots' positions in the work vector
    panels::UnitRange{Int}          # the dense panels' work items of the fused panel solve
end

# the runs of levels the chain kernels of the solve take, forward and back
# (`chainruns`)
struct ChainRuns
    forward::Vector{UnitRange{Int}}
    backward::Vector{UnitRange{Int}}
end

# A step of the recursive LU of the dense pivots (`recursivelu!`), on every
# pivot of a level alike: a leaf, the columns `j0+1:j0+w` factorized from
# their row `j0+1` down (no tables); the unit triangle of L of order `w` at
# table `a` solved into the `r` columns at table `b` (no table `c`); or the
# product `C -= A B` of `p` by `q` with inner order `r`. A table is a
# position in the plan's offsets into a pivot's block.
struct LUStep
    j0::Int
    w::Int
    p::Int
    q::Int
    r::Int
    a::Int
    b::Int
    c::Int
end

# The device's schedule of a structured plan (`deviceschedule`): the node
# block order `m` and the steps `N`, the buffer's length, the offset of
# every slot, the pivot position of every step (`position`, step to
# position) and the step of every pivot position (`step`, its inverse:
# the kernels and the statuses they set are indexed by position, the
# pivot thresholds and a failure's report by step), the pointer tables of
# the batched calls as offsets, the kernels' tables on the host, the
# operations of every level and the runs of levels of the chain kernels.
struct DeviceSchedule
    m::Int
    N::Int
    length::Int
    offset::Vector{Int}
    position::Vector{Int}
    step::Vector{Int}
    bufptrs::Vector{Int}
    swaps::Vector{Int}
    panels::Vector{Int}
    modes::Vector{Int}
    right::Vector{Int}
    densetargets::Vector{Int}
    compacttargets::Vector{Int}
    updates::Vector{Int}
    diagtargets::Vector{Int}
    diagentries::Vector{Int}
    interchanges::Vector{Int}
    registers::Vector{Int}
    panelsup::Vector{Int}
    panelitems::Vector{Int}
    fitems::Vector{Int}
    fgroups::Vector{Int}
    fcontribs::Vector{Int}
    bitems::Vector{Int}
    bgroups::Vector{Int}
    bcontribs::Vector{Int}
    lusteps::Vector{LUStep}
    luoffsets::Vector{Int}
    levels::Vector{DeviceLevel}
    chains::ChainRuns
end

# The recursive LU of a block of order `m` (`recursivelu!`), its steps and
# the offsets of their tables: the columns `a+1:b` from their row `a+1`
# down halved at a multiple of the leaf `nb` until a leaf, the first half
# factorized, the second's rows of U solved against the first half's L,
# the rows below less their product, and the second half factorized; the
# triangular solves halved alike into leaves and products
function luplan(m, nb)
    steps = LUStep[]
    offsets = Int[]
    lufactor!(steps, offsets, m, nb, 0, m)
    return steps, offsets
end

# the table of the offset of entry `(i, j)` of a block of order `m`,
# appended to `offsets`, and its index
lutable!(offsets, m, i, j) = (push!(offsets, i + j*m); length(offsets))

# the steps of the columns `a+1:b` of the recursive LU of `luplan`, into
# `steps` and `offsets`
function lufactor!(steps, offsets, m, nb, a, b)
    if b - a <= nb
        push!(steps, LUStep(a, b - a, 0, 0, 0, 0, 0, 0))
        return
    end
    h = a + nb*cld(cld(b - a, nb), 2)
    lufactor!(steps, offsets, m, nb, a, h)
    lutriangle!(steps, offsets, m, nb, a, h, h, b)
    push!(steps, LUStep(0, 0, m - h, b - h, h - a, lutable!(offsets, m, h, a),
        lutable!(offsets, m, a, h), lutable!(offsets, m, h, h)))
    lufactor!(steps, offsets, m, nb, h, b)
    return
end

# the steps of the triangular solve of the rows `a+1:b` of U in the columns
# `c0+1:c1` against the first half's L, halved alike into leaves and
# products
function lutriangle!(steps, offsets, m, nb, a, b, c0, c1)
    if b - a <= nb
        push!(steps, LUStep(a, b - a, 0, 0, c1 - c0, lutable!(offsets, m, a, a),
            lutable!(offsets, m, a, c0), 0))
        return
    end
    h = a + nb*cld(cld(b - a, nb), 2)
    lutriangle!(steps, offsets, m, nb, a, h, c0, c1)
    push!(steps, LUStep(0, 0, b - h, c1 - c0, h - a, lutable!(offsets, m, h, a),
        lutable!(offsets, m, a, c0), lutable!(offsets, m, h, c0)))
    lutriangle!(steps, offsets, m, nb, h, b, c0, c1)
    return
end
# the columns of a leaf of the recursive LU (`luplan`)
const LULEAF = 32

# The steps of the panels' blocked solves of the columns `a+1:b` against
# U (`upper`) or L, the pivots and panels at the offsets `pa` and `pb`: the
# columns halved at a multiple of `PANELBLOCK` until a block; through U the
# first half solved, the second less its product with the first and U's
# rows of it, then solved; through L the second half first
function panelhalves!(steps, bufptrs, pa, pb, m, a, b, upper)
    if b - a <= PANELBLOCK
        push!(steps, PanelStep(1:0, 1:0, 1:0, a, b - a, 0, upper))
        return steps
    end
    mid = a + PANELBLOCK*cld(cld(b - a, PANELBLOCK), 2)
    h1, h2 = upper ? ((a, mid), (mid, b)) : ((mid, b), (a, mid))
    panelhalves!(steps, bufptrs, pa, pb, m, h1..., upper)
    # the solved half's columns `s0+1:` times the triangle's rows `s0+1:` of
    # the other half's columns `s1+1:`
    s0, s1 = h1[1], h2[1]
    t = length(bufptrs)
    append!(bufptrs, (x + s0*m for x in pb))
    append!(bufptrs, (x + s0 + s1*m for x in pa))
    append!(bufptrs, (x + s1*m for x in pb))
    n = length(pb)
    push!(steps, PanelStep(t + 1:t + n, t + n + 1:t + 2n, t + 2n + 1:t + 3n, s1,
        h2[2] - h2[1], h1[2] - h1[1], upper))
    panelhalves!(steps, bufptrs, pa, pb, m, h2..., upper)
    return steps
end

# Rounds of the updates `dd` (target, operands) of one level which reach
# the same target, into `round`: round `r` holds the `r`-th update of every
# target, in the order of the steps; `count` is scratch, a zero per slot,
# left zero
function rounds!(round, count, dd)
    resize!(round, length(dd))
    for (i, x) in enumerate(dd)
        t = first(x)
        round[i] = count[t] += 1
    end
    for x in dd
        count[first(x)] = 0
    end
    return maximum(round; init = 0)
end

# the positions of the updates of `round` by their round, `nr` of them, and
# in their order within a round: a counting sort into `byround`, `starts`
# its scratch
function byround!(byround, starts, round, nr)
    fill!(resize!(starts, nr + 1), 0)
    for r in round
        starts[r + 1] += 1
    end
    starts[1] = 1
    cumsum!(starts, starts)
    resize!(byround, length(round))
    for (i, r) in enumerate(round)
        byround[starts[r]] = i
        starts[r] += 1
    end
    return byround
end

"""
    deviceschedule(p::Symbolic{<:ModeBlocks,UniformPartition}; hint = nothing)

The device's schedule of the structured plan `p`, of node blocks of one
width: the offset of every slot in one buffer, each step's pivot position
(those of a level's dense pivots consecutive, the layout of a batched LU's
pivots) and each position's step, the pointer tables of the batched
calls as offsets, the kernels' tables, and the operations of every level
(`DeviceLevel`). The schedule `hint` of a neighbouring plan, that of the
order before a delay, sizes the tables, which then grow once at most.
"""
function deviceschedule(p::Symbolic{<:ModeBlocks,UniformPartition};
        hint::Union{Nothing,DeviceSchedule} = nothing)
    p.m <= ORIGINROWS || throw(ArgumentError(
        "the device structured factorization takes node blocks of at most $(ORIGINROWS) rows"))
    m = p.m
    N = length(p.steps)
    offset = zeros(Int, length(p.shapes))
    at = 0
    for (s, shape) in enumerate(p.shapes)
        offset[s] = at
        at += prod(shape)
    end
    position = zeros(Int, N)
    q = 0
    for level in p.levels
        for k in level
            p.steps[k].diagonal || (position[k] = (q += 1))
        end
        for k in level
            p.steps[k].diagonal && (position[k] = (q += 1))
        end
    end
    # the pointer tables' length: of each step its pivot, of each panel its
    # pivot and itself and their blocks' (`panelsolves!`), of each update
    # three
    blocks = cld(m, PANELBLOCK)
    bufptrs = sizehint!(Int[], sum(st -> 1 + length(st.lower)*(2 + 6blocks) +
        3length(st.lower)*length(st.upper), p.steps; init = 0))
    swaps = Int[]
    panels = Int[]
    modes = Int[]
    right = Int[]
    densetargets = Int[]
    compacttargets = Int[]
    updates = Int[]
    diagtargets = Int[]
    diagentries = Int[]
    interchanges = Int[]
    registers = Int[]
    panelsup = Int[]
    panelitems = Int[]
    fitems = Int[]
    fgroups = Int[]
    fcontribs = Int[]
    bitems = Int[]
    bgroups = Int[]
    bcontribs = Int[]
    if !isnothing(hint)
        for (v, h) in ((swaps, hint.swaps), (panels, hint.panels), (modes, hint.modes),
                (right, hint.right), (densetargets, hint.densetargets),
                (compacttargets, hint.compacttargets), (updates, hint.updates),
                (diagtargets, hint.diagtargets), (diagentries, hint.diagentries),
                (interchanges, hint.interchanges), (registers, hint.registers),
                (panelsup, hint.panelsup), (panelitems, hint.panelitems),
                (fitems, hint.fitems), (fgroups, hint.fgroups), (fcontribs, hint.fcontribs),
                (bitems, hint.bitems), (bgroups, hint.bgroups), (bcontribs, hint.bcontribs))
            sizehint!(v, length(h))
        end
    end
    yoff(k) = (Int(k) - 1)*m
    # the pointers of `offs` into the buffer (or the work vector), and their range
    function table!(v, offs)
        a = length(v) + 1
        append!(v, offs)
        return a:length(v)
    end
    # a target-major table of items: targets (target, start, stop) and items
    function grouped!(targets, items, groups, width)
        a = length(targets) ÷ 3 + 1
        for (t, list) in groups
            start = length(items) ÷ width + 1
            for x in list
                append!(items, x)
            end
            append!(targets, (t, start, length(items) ÷ width))
        end
        return a:length(targets) ÷ 3
    end
    levels = DeviceLevel[]
    # scratch of the levels' dense updates and their rounds
    dd = Tuple{Int,Int,Int}[]
    round = Int[]
    byround = Int[]
    count = zeros(Int, length(p.shapes))
    starts = Int[]
    # and of the substitution tables (`substitutiontable!`)
    scratch = (index = Dict{Int,Int}(), receivers = Int[], starts = Int[],
        sorted = Tuple{Int,Int}[])
    for level in p.levels
        dense = [k for k in level if !p.steps[k].diagonal]
        diag = [k for k in level if p.steps[k].diagonal]
        getrf = table!(bufptrs, [offset[p.steps[k].pivot] for k in dense])
        pivotstart = isempty(dense) ? 0 : position[first(dense)]
        g0 = length(registers) ÷ 4 + 1
        for k in dense
            append!(registers, (offset[p.steps[k].pivot], (position[k] - 1)*m, m, position[k]))
        end
        registerrange = g0:length(registers) ÷ 4
        # the dense pivots' panels: two triangular solves and the interchanges
        pa = Int[]; pb = Int[]
        s0 = length(swaps) ÷ 2 + 1
        for k in dense, li in p.steps[k].lower
            panel = p.lower[li]
            push!(pa, offset[p.steps[k].pivot])
            push!(pb, offset[panel.slot])
            append!(swaps, (offset[panel.slot], position[k]))
            append!(panels, (offset[panel.slot], offset[p.steps[k].pivot]))
        end
        trsma = table!(bufptrs, pa)
        trsmb = table!(bufptrs, pb)
        # the blocked solves of the panels: the columns halved at a
        # multiple of `PANELBLOCK` until a block, through U the first half
        # solved, the second less its product with the first's U above it,
        # then solved; through L from the second half
        panelsteps = PanelStep[]
        if length(pa) > 1
            panelhalves!(panelsteps, bufptrs, pa, pb, m, 0, m, true)
            panelhalves!(panelsteps, bufptrs, pa, pb, m, 0, m, false)
        end
        swaprange = s0:length(swaps) ÷ 2
        m0 = length(modes) ÷ 3 + 1
        r0 = length(right) ÷ 4 + 1
        for k in diag
            append!(modes, (offset[p.steps[k].pivot], position[k], yoff(k)))
            for li in p.steps[k].lower
                panel = p.lower[li]
                append!(right, (offset[panel.slot], offset[p.steps[k].pivot], position[k],
                    panel.diagonal))
            end
        end
        moderange = m0:length(modes) ÷ 3
        rightrange = r0:length(right) ÷ 4
        # the Schur updates of the level, in the order of its steps
        empty!(dd)
        elementwise = Dict{Int,Vector{NTuple{3,Int}}}()
        order = Int[]
        for k in level
            st = p.steps[k]
            for li in st.lower, ui in st.upper
                l = p.lower[li]
                u = p.upper[ui]
                target = Int(targetslot(p, l.node, u.node))
                if !l.diagonal && !u.diagonal
                    push!(dd, (target, Int(l.slot), Int(u.slot)))
                else
                    haskey(elementwise, target) || push!(order, target)
                    push!(get!(elementwise, target, NTuple{3,Int}[]), (offset[l.slot],
                        offset[u.slot], Int(l.diagonal) + 2Int(u.diagonal)))
                end
            end
        end
        dt = [(offset[t], elementwise[t]) for t in order if !p.diagonal[t]]
        ct = [(offset[t], elementwise[t]) for t in order if p.diagonal[t]]
        denserange = grouped!(densetargets, updates, dt, 3)
        compactrange = grouped!(compacttargets, updates, ct, 3)
        nr = rounds!(round, count, dd)
        gemm = NTuple{3,UnitRange{Int}}[]
        # the updates by round, in the order of the steps within a round
        byround!(byround, starts, round, nr)
        i = 1
        for r in 1:nr
            j = i
            while j <= length(byround) && round[byround[j]] == r
                j += 1
            end
            sel = view(byround, i:j - 1)
            i = j
            push!(gemm, (table!(bufptrs, (offset[dd[q][2]] for q in sel)),
                table!(bufptrs, (offset[dd[q][3]] for q in sel)),
                table!(bufptrs, (offset[dd[q][1]] for q in sel))))
        end
        # forward substitution, right looking: the lower panels of the
        # level's steps reach their receivers, those of dense panels by round
        fd = Tuple{Int,Int,Int}[]
        fdiag = Dict{Int,Vector{NTuple{2,Int}}}()
        forder = Int[]
        for k in level, li in p.steps[k].lower
            panel = p.lower[li]
            if panel.diagonal
                haskey(fdiag, Int(panel.node)) || push!(forder, Int(panel.node))
                push!(get!(fdiag, Int(panel.node), NTuple{2,Int}[]), (offset[panel.slot],
                    yoff(k)))
            else
                push!(fd, (Int(panel.node), offset[panel.slot], k))
            end
        end
        fg0 = length(fgroups) ÷ 4 + 1
        forward = substitutiontable!(fitems, fgroups, fcontribs, fd, yoff, m, scratch)
        forwardgroups = fg0:length(fgroups) ÷ 4
        forwarddiag = grouped!(diagtargets, diagentries,
            [(yoff(i), fdiag[i]) for i in forder], 2)
        # back substitution, right looking from the last level: the upper
        # panels of the columns of the level's steps, solved, reach their
        # receivers, those of dense panels by round
        bd = Tuple{Int,Int,Int}[]
        bdiag = Dict{Int,Vector{NTuple{2,Int}}}()
        border = Int[]
        for k in level, qi in p.upperstart[k]:p.upperstart[k + 1] - 1
            panel = p.forwardupper[qi]
            i = Int(panel.node)
            if panel.diagonal
                haskey(bdiag, i) || push!(border, i)
                push!(get!(bdiag, i, NTuple{2,Int}[]), (offset[panel.slot], yoff(k)))
            else
                push!(bd, (i, offset[panel.slot], k))
            end
        end
        bg0 = length(bgroups) ÷ 4 + 1
        backward = substitutiontable!(bitems, bgroups, bcontribs, bd, yoff, m, scratch)
        backwardgroups = bg0:length(bgroups) ÷ 4
        backwarddiag = grouped!(diagtargets, diagentries,
            [(yoff(i), bdiag[i]) for i in border], 2)
        i0 = length(interchanges) ÷ 2 + 1
        for k in dense
            append!(interchanges, (position[k], yoff(k)))
        end
        interrange = i0:length(interchanges) ÷ 2
        # the fused panel solve against a register LU (`structuredpanels!`):
        # each panel in the level panel kernel's layout (its origins' offset, the
        # pivot's order, the panel's rows, the pivot's and the panel's
        # offsets), solved `LEVELPANELROWS` rows a work item
        q0 = length(panelitems) ÷ 2 + 1
        for k in dense, li in p.steps[k].lower
            append!(panelsup, ((position[k] - 1)*m, m, m, offset[p.steps[k].pivot],
                offset[p.lower[li].slot], 0, 0))
            P = length(panelsup) ÷ 7
            for r0 in 0:JC.LEVELPANELROWS:m - 1
                append!(panelitems, (P, r0))
            end
        end
        panelrange = q0:length(panelitems) ÷ 2
        push!(levels, DeviceLevel(getrf, registerrange, pivotstart, trsma, trsmb, panelsteps,
            swaprange, moderange,
            rightrange, denserange, compactrange, gemm, forward, forwardgroups, forwarddiag,
            backward, backwardgroups, backwarddiag, interrange, panelrange))
    end
    return DeviceSchedule(m, N, at, offset, position, invperm(position), bufptrs, swaps,
        panels, modes, right, densetargets, compacttargets, updates, diagtargets,
        diagentries, interchanges, registers, panelsup, panelitems, fitems, fgroups,
        fcontribs, bitems, bgroups, bcontribs, luplan(m, LULEAF)..., levels, chainruns(p, levels))
end
# The runs of levels the chain kernels of the solve take
# (`structuredchainforward!`, `structuredchainbackward!`), at least
# `CHAINLEVELS` consecutive levels of one step each whose panels reach at
# most `CHAINRECEIVERS` blocks: in the forward substitution those with no
# panel diagonal in its modes, in the back substitution those whose step is
# dense; as ranges of the levels
function chainruns(p::Symbolic, levels)
    single(l) = length(p.levels[l]) == 1
    fok(l) = single(l) && isempty(levels[l].forwarddiag) &&
        length(levels[l].forwardgroups) <= CHAINRECEIVERS
    bok(l) = single(l) && !p.steps[only(p.levels[l])].diagonal &&
        length(levels[l].backwardgroups) + length(levels[l].backwarddiag) <= CHAINRECEIVERS
    function runs(ok)
        out = UnitRange{Int}[]
        l = 1
        while l <= length(levels)
            if ok(l)
                r = l
                while r < length(levels) && ok(r + 1)
                    r += 1
                end
                r - l + 1 >= CHAINLEVELS && push!(out, l:r)
                l = r + 1
            else
                l += 1
            end
        end
        return out
    end
    return ChainRuns(runs(fok), runs(bok))
end
# The dense panels `list` (receiving step, panel offset, sending step) of a
# level's substitution for the level elimination's forward kernel
# (`structuredsolve!`), each receiver a group of its table (position, rows,
# first and number of contributions), each panel a contribution (offset,
# leading dimension, stride, the sender's position, order), each 64 rows of
# a receiver a work item; the range of the level's work items
function substitutiontable!(items, groups, contribs, list, yoff, m, scratch)
    i0 = length(items) ÷ 2 + 1
    # the receivers in the order they first appear, and the panels of each
    # in the order of the list, by a counting sort into scratch
    (; index, receivers, starts, sorted) = scratch
    empty!(index); empty!(receivers)
    for (i, o, k) in list
        haskey(index, i) || (push!(receivers, i); index[i] = length(receivers))
    end
    fill!(resize!(starts, length(receivers) + 1), 0)
    for (i, o, k) in list
        starts[index[i] + 1] += 1
    end
    starts[1] = 1
    cumsum!(starts, starts)
    resize!(sorted, length(list))
    for (i, o, k) in list
        q = index[i]
        sorted[starts[q]] = (o, k)
        starts[q] += 1
    end
    for (q, i) in enumerate(receivers)
        n = q == 1 ? starts[1] - 1 : starts[q] - starts[q - 1]
        e0 = starts[q] - n
        append!(groups, (yoff(i), m, length(contribs) ÷ 5, n))
        for e in e0:starts[q] - 1
            o, k = sorted[e]
            append!(contribs, (o, m, 0, yoff(k), m))
        end
        g = length(groups) ÷ 4
        for r0 in 0:JC.LEVELTILE:m - 1
            append!(items, (g, r0))
        end
    end
    return i0:length(items) ÷ 2
end

# the tile of every row of a node block: its first row and its width, one
# and one for scalar modes; and the first row of every tile
function tiles(l::ScalarModes, m)
    return collect(Int32, 1:m), ones(Int32, m), collect(Int32, 1:m)
end
function tiles(l::PairedModes, m)
    w = Int32[l.widths[l.group[i]] for i in 1:m]
    return Int32.(l.first), w, Int32.(l.starts)
end
# the entries (row, column) of a block diagonal in its modes, in the order
# `inputentries` takes them
function compactentries(mode, m)
    e = Int32[]
    inputentries(mode, m, true) do r, c
        append!(e, (r, c))
    end
    return e
end

"""
    DeviceFactors

The structured factors on a device: the plan, the host source it was
matched and analysed from, the device schedule ([`deviceschedule`](@ref))
and its tables on the device, the buffer of every slot, the pivots and
the status of every step, the row scales, the work vector of the solves,
the assembly's tables and the linear part of its input entries, and the
largest entry of the last factors (`peak`).
"""
mutable struct DeviceFactors{T,V<:AbstractVector{T},I,P,D,S,Y<:Symbolic,TB,A}
    const symbolic::Y
    const source::S
    const schedule::DeviceSchedule
    const buf::V
    const Y::V
    const rowmax::D
    const pivots::I
    const status::I
    const lustatus::I
    const counter::I
    const origin::I
    const scratch::V
    const lupointers::P
    const bufptrs::P
    const tables::TB
    # the assembly's tables and the junctions' (`assemblytables`), a named
    # tuple the kernels take whole, which the backend's argument conversion
    # takes field by field
    const assembly::A
    const constants::V
    # the linear part of the input entries (`lineartable`)
    linear::D
    system::Any
    # the rebind of `system` (`JC.rebind!`) the linear part and the
    # junctions' coefficients were taken at
    generation::Int
    peak::Float64
    # the threshold of a perturbed pivot (`pivotfloor`), zero for factors
    # which do not perturb, and the pivots the last factorization perturbed
    floor::Float64
    perturbed::Int
    # the shift of the factors' linear part, `K(jw + shift)` (`shiftfactors!`)
    shift::Float64
end
Base.eltype(::DeviceFactors{T}) where T = T
JC.growthpeak(@nospecialize(F::DeviceFactors)) = F.peak

# the schedule's tables on the device: those of the offsets into the
# buffer `L`, which can pass `typemax(Int32)`, and the permutations `I`
struct DeviceTables{L,I}
    swaps::L
    panels::L
    modes::L
    right::L
    densetargets::L
    compacttargets::L
    updates::L
    diagtargets::L
    diagentries::L
    interchanges::L
    registers::L
    panelsup::L
    panelitems::L
    fitems::L
    fgroups::L
    fcontribs::L
    bitems::L
    bgroups::L
    bcontribs::L
    chainsteps::L
    luoffsets::L
    rowperm::I
    perm::I
    # the step of each pivot position (`DeviceSchedule`)
    steps::I
end
# the tables of the schedule the device holds as they are, by name
const SCHEDULETABLES = Tuple(intersect(fieldnames(DeviceTables), fieldnames(DeviceSchedule)))
Base.size(F::DeviceFactors) = (F.symbolic.n, F.symbolic.n)
Base.size(F::DeviceFactors, i::Integer) = i <= 2 ? F.symbolic.n : 1

dI(backend, x) = JC.tobackend(backend, Vector{Int32}(x))
# the tables which hold offsets into the buffer, which can pass `typemax(Int32)`
dL(backend, x) = JC.tobackend(backend, Vector{Int}(x))
dL(backend, x::Vector{Int}) = JC.tobackend(backend, x)

# The input entries of every input block: per row node its pieces (offset,
# column node, the piece's row of the linear table, its layout: 0 dense, 1
# compact, 2 diagonal in its modes in a dense slot, and the range of its
# junction pairs in `terms`), the pairs of the junction table which reach
# each piece (`terms`), the ranges of the buffer outside the dense pieces,
# which the assembly clears (`clears`, in chunks of `CLEARCHUNK`), the
# junctions' tables in double precision and their coefficients
# (`coefs`, `junctioncoefs!`)
function assemblytables(S::DirectSource{T}, p::Symbolic, offset, len, backend) where T
    plan = S.plan
    js = S.junctions
    m = plan.m
    mode = plan.modeblocks
    dense = Int[]
    compact = Int[]
    for b in p.input
        slot = Int(b.slot)
        if b.diagonal
            append!(compact, (offset[slot], Int(b.row), b.col, p.diagonal[slot] ? 1 : 2))
        else
            append!(dense, (offset[slot], Int(b.row), b.col, 0))
        end
    end
    nd = length(dense) ÷ 4
    # the pairs of the junction table of row node `a` in the column of node
    # `b`, in the table's order
    terms = Int32[]
    pairrange(a, b) = (t0 = length(terms) + 1;
        for k in js.hostpairptr[b]:js.hostpairptr[b + 1] - 1
            js.hostpairrow[k] == a && push!(terms, k)
        end; (t0, length(terms)))
    rows = [Int[] for _ in 1:length(plan.rowstencils) - 1]
    for (k, x) in enumerate(Iterators.flatten((Iterators.partition(dense, 4),
            Iterators.partition(compact, 4))))
        o, a, b, kind = x
        append!(rows[a], (o, b, k - 1, kind, pairrange(a, b)...))
    end
    rowptr = cumsum(vcat(1, [length(r) ÷ 6 for r in rows]))
    # the nodes of every piece, dense then compact, which the linear part
    # takes (`devlinear!`), and the position of each entry of a node block
    # among the tiles' entries, zero outside the tiles
    linearpieces = Int[]
    for x in Iterators.flatten((Iterators.partition(dense, 4), Iterators.partition(compact, 4)))
        append!(linearpieces, (x[2], x[3]))
    end
    entries = compactentries(mode, m)
    tileentry = zeros(Int32, m*m)
    for q in 1:length(entries) ÷ 2
        tileentry[entries[2q - 1] + (entries[2q] - 1)*m] = q
    end
    ing = ingredients(S, backend)
    return merge(ing, (; linearpieces = dI(backend, linearpieces),
        tileentry = dI(backend, tileentry), ndense = nd, ncompact = length(compact) ÷ 4,
        rowptr = dI(backend, rowptr), rowpieces = dL(backend, foldl(append!, rows; init = Int[])),
        terms = dI(backend, terms),
        coefs = JC.backendzeros(backend, Float64, length(js.hostpairrow)),
        clears = dL(backend, clearchunks(sort!(dense[1:4:end]), m*m, len))))
end
# the ranges (offset, length) of `0:len-1` outside the dense pieces at the
# sorted offsets `dense`, each of `size` entries, in chunks of at most
# `CLEARCHUNK` entries
function clearchunks(dense, size, len)
    out = Int[]
    function chunks!(a, b)
        for c in a:CLEARCHUNK:b - 1
            append!(out, (c, min(CLEARCHUNK, b - c)))
        end
    end
    at = 0
    for o in dense
        chunks!(at, o)
        at = o + size
    end
    chunks!(at, len)
    return out
end
const CLEARCHUNK = 1 << 16
# the junctions' tables of the source in double precision, the mode layout
# and the tiles of a node block, on the device
function ingredients(S::DirectSource, backend)
    plan = S.plan
    m = plan.m
    mode = plan.modeblocks
    js = S.junctions
    d(x) = JC.tobackend(backend, x)
    ami = js.ami isa AbstractMatrix ? d(Matrix{Int32}(js.ami)) : map(d, js.ami)
    amc = js.amc isa AbstractMatrix ? d(Matrix{Int32}(js.amc)) : map(d, js.amc)
    tfirst, width, starts = tiles(mode, m)
    rlinv = dI(backend, collect(plan.layout.inv)); rlptr = dI(backend, collect(plan.layout.ptr))
    slots, pairs = blocktables(rlinv, rlptr, ami, amc, js.nmodes, m, backend)
    return (; entries = dI(backend, compactentries(mode, m)),
        nentries = length(compactentries(mode, m)) ÷ 2,
        pairptr = d(Vector{Int32}(js.hostpairptr)), pairrow = d(Vector{Int32}(js.hostpairrow)),
        pairjunc = d(Vector{Int32}(Array(js.pairjunc))),
        paircoef = d(Vector{Float64}(Array(js.paircoef))),
        lmolj = d(Vector{Float64}(Array(js.lmolj))), ami, amc,
        rlinv, rlptr, slots, pairs, nmodes = js.nmodes, nfreq = js.nfreq,
        first = dI(backend, tfirst), width = dI(backend, width), starts = dI(backend, starts),
        ntiles = length(starts))
end

# --- the plan on the device's values -----------------------------------

"""
    deviceprepare!(S::DirectSource, f, phimatrix; scratchbytes = 2^28)

The plan of the source `S` at the point `phimatrix` on a device: the row
blocks matched to the column blocks by the rule of `matchblocks`, from the
qualities of the candidate blocks computed on the device
(`devicequalities`), and the elimination schedule of that matching in the
order of `f`. Nothing of the inputs is assembled on the host; the
candidates' scaled blocks take at most `scratchbytes` of the device at a
time.
"""
function deviceprepare!(S::DirectSource{T}, f::StructuredFactorization, phimatrix;
        scratchbytes::Integer = 2^28) where T
    plan = S.plan
    m = plan.m
    N = plan.n ÷ m
    original = Dict((Int(st.block.row), Int(st.block.col)) => st.block.diagonal
        for st in plan.stencils)
    input = UniformPartition(m, N)
    roworder = if f.matching
        backend = KernelAbstractions.get_backend(phimatrix)
        ing = ingredients(S, backend)
        lin = linearterms(S.system, backend)
        rowmax = devicerowmax(S, T, ing, lin, phimatrix, backend)
        # the diagonal candidates first, which keep the identity where
        # they are all adequate, and every candidate otherwise
        known = devicequalities(S, T, diagonalcandidates(original, N), original, ing, lin,
            rowmax, phimatrix, backend; scratchbytes)
        if !diagonaladequate(known, N, sqrt(eps(real(T))); f.paired)
            merge!(known, devicequalities(S, T, othercandidates(original, known), original,
                ing, lin, rowmax, phimatrix, backend; scratchbytes))
        end
        good = (a, b) -> known[(a, b)]
        matchblocks(good, original, input, T; f.paired)
    else
        collect(1:N)
    end
    analyze!(S, f, original, roworder, 1)
    S.inputs = nothing
    return S
end

# the diagonal candidates of the matching, the input's diagonal blocks
function diagonalcandidates(original, N)
    pairs = Tuple{Int,Int}[]
    for k in 1:N
        haskey(original, (k, k)) && push!(pairs, (k, k))
    end
    return pairs
end
# whether every diagonal candidate's quality, the smaller of its own and
# its pivot in its group of `coupled` blocks (`matchblocks`), reaches
# `threshold`, but those of the `paired` blocks, whose rows are exchanged
function diagonaladequate(known, N, threshold; coupled = Dict{Int,Float64}(),
        paired = Tuple{Int,Int}[])
    exchanged = falses(N)
    for (a, b) in paired
        exchanged[a] = exchanged[b] = true
    end
    for k in 1:N
        exchanged[k] && continue
        min(get(known, (k, k), 0.0), get(coupled, k, Inf)) >= threshold || return false
    end
    return true
end
# the candidates whose quality is not yet known
function othercandidates(original, known)
    pairs = Tuple{Int,Int}[]
    for pair in keys(original)
        haskey(known, pair) || push!(pairs, pair)
    end
    return pairs
end

# every row's largest entry over the input blocks of its node, computed from
# the point without storing them
function devicerowmax(S::DirectSource, ::Type{T}, ing, lin, phimatrix, backend) where T
    plan = S.plan
    m = plan.m
    pieces = Int[]
    for st in plan.stencils
        append!(pieces, (st.block.col, st.block.diagonal))
    end
    rowmax = JC.backendzeros(backend, Float64, plan.n)
    launch!(devrowmaxdirect!, backend, plan.n, rowmax, dL(backend, plan.rowstencils),
        dL(backend, pieces), m, phimatrix, ing, lin, T)
    return rowmax
end
@kernel function devrowmaxdirect!(rowmax, @Const(rowptr), @Const(pieces), m, phimatrix, ing, lin,
        ::Type{T}) where T
    g = @index(Global)
    @inbounds begin
        a = (g - 1) ÷ m + 1; r = (g - 1) % m + 1
        s = Int(ing.first[r]); w = Int(ing.width[r])
        x = 0.0
        for k in Int(rowptr[a]):Int(rowptr[a + 1]) - 1
            b = Int(pieces[2k - 1])
            c0, c1 = pieces[2k] != 0 ? (s, s + w - 1) : (1, m)
            for c in c0:c1
                x = max(x, abs(Float64(assembledentry(T, a, b, r, c, m, ing, lin,
                    phimatrix))))
            end
        end
        rowmax[g] = x
    end
end

# The qualities of the candidate blocks `pairs` (row node, column node) on
# the device, `blockquality`'s: the smallest pivot of a compact block's
# tiles, and of a dense block's LU with partial pivoting, of the rows
# equilibrated by `rowmax`, zero for one which is singular or not finite
function devicequalities(S::DirectSource{T}, ::Type{T}, pairs, original, ing, lin, rowmax,
        phimatrix, backend; scratchbytes) where T
    m = S.plan.m
    out = Dict{Tuple{Int,Int},Float64}()
    compact = [p for p in pairs if original[p]]
    dense = [p for p in pairs if !original[p]]
    if !isempty(compact)
        q = JC.backendzeros(backend, Float64, length(compact))
        launch!(devcompactquality!, backend, length(compact), q,
            dL(backend, reduce(vcat, [[a, b] for (a, b) in compact])), m, rowmax, phimatrix,
            ing, lin, T)
        for (p, v) in zip(compact, Array(q))
            out[p] = v
        end
    end
    chunk = clamp(scratchbytes ÷ (m*m*sizeof(T)), 1, max(length(dense), 1))
    isempty(dense) && return out
    D = JC.backendzeros(backend, T, m*m*chunk)
    origin = JC.backendzeros(backend, Int32, m*chunk)
    pivots = JC.backendzeros(backend, Int32, m*chunk)
    status = JC.backendzeros(backend, Int32, chunk + 1)
    q = JC.backendzeros(backend, Float64, chunk)
    items = dL(backend, reduce(vcat, [[(i - 1)*m*m, (i - 1)*m, m, i] for i in 1:chunk]))
    ptrs = devicepointers(D, [(i - 1)*m*m for i in 1:chunk])
    register = registered(m, T, backend)
    steps, offs = register ? (LUStep[], Int[]) : luplan(m, LULEAF)
    offsets = dL(backend, offs)
    work = devicepointers(D, zeros(Int, chunk*length(offs)))
    c = JC.tobackend(backend, T[1, -1, 0])
    for r in Iterators.partition(eachindex(dense), chunk)
        n = length(r)
        cand = dL(backend, reduce(vcat, [[dense[i]...] for i in r]))
        launch!(devcandidate!, backend, n*m*m, D, cand, m, rowmax, phimatrix, ing, lin)
        # through `invokelatest`, so that only the LU this order of block
        # takes is compiled
        if register
            Base.invokelatest(registerlu!, D, items, 1, n, m, origin,
                view(status, chunk + 1:chunk + 1))
        else
            Base.invokelatest(recursivelu!, D, items, 4, 1, n, m, ptrs, 1, pivots, status,
                steps, offsets, work, c)
        end
        launch!(devdensequality!, backend, n, q, D, m)
        for (i, v) in zip(r, Array(q)[1:n])
            out[dense[i]] = v
        end
    end
    foreach(JC.releasearray!, (D, origin, pivots, status, q, ptrs, offsets, work))
    return out
end
@inline function scaledentry(::Type{T}, a, b, r, c, m, ing, lin, phimatrix, rowmax) where T
    d = rowmax[(a - 1)*m + r]
    v = assembledentry(T, a, b, r, c, m, ing, lin, phimatrix)
    return iszero(d) ? zero(T) : T(Float64(v)/d)
end
@kernel function devcandidate!(D, @Const(cand), m, @Const(rowmax), phimatrix, ing, lin)
    g = @index(Global)
    @inbounds begin
        e = g - 1
        k = e ÷ (m*m); q = e % (m*m)
        r = q % m + 1; c = q ÷ m + 1
        D[g] = scaledentry(eltype(D), Int(cand[2k + 1]), Int(cand[2k + 2]), r, c, m, ing,
            lin, phimatrix, rowmax)
    end
end
@kernel function devdensequality!(q, @Const(D), m)
    k = @index(Global)
    @inbounds begin
        o = (k - 1)*m*m
        v = Inf
        for i in 1:m
            d = abs(Float64(D[o + i + (i - 1)*m]))
            v = isfinite(d) ? min(v, d) : 0.0
        end
        q[k] = isfinite(v) ? v : 0.0
    end
end
@kernel function devcompactquality!(q, @Const(cand), m, @Const(rowmax), phimatrix, ing, lin,
        ::Type{T}) where T
    k = @index(Global)
    @inbounds begin
        a = Int(cand[2k - 1]); b = Int(cand[2k])
        v = Inf
        for t in 1:ing.ntiles
            s = Int(ing.starts[t])
            x = scaledentry(T, a, b, s, s, m, ing, lin, phimatrix, rowmax)
            if ing.width[s] == 1
                v = min(v, abs(Float64(x)))
            else
                y = scaledentry(T, a, b, s, s + 1, m, ing, lin, phimatrix, rowmax)
                z = scaledentry(T, a, b, s + 1, s, m, ing, lin, phimatrix, rowmax)
                u = scaledentry(T, a, b, s + 1, s + 1, m, ing, lin, phimatrix, rowmax)
                if abs(z) > abs(x)
                    x, z = z, x
                    y, u = u, y
                end
                v = iszero(x) ? 0.0 : min(v, abs(Float64(x)), abs(Float64(u - (z/x)*y)))
            end
        end
        q[k] = isfinite(v) ? v : 0.0
    end
end

# the linear terms of the system `sys` on the device, which the assembly
# reads (`JC.blockentry`)
function linearterms(sys, backend; shift::Real = 0.0)
    d = x -> JC.backendcopy(backend, x)
    i = x -> dI(backend, x)
    # the terms of K(jw + shift) = invL + (jw + shift) G + (jw + shift)^2 C:
    # invL + shift G + shift^2 C, the part times jw G + 2 shift C, and C
    L, G = iszero(shift) ? (sys.invLnm, sys.Gnm) : shiftedterms(sys, shift)
    return (lcolptr = i(SparseArrays.getcolptr(L)), lrowval = i(rowvals(L)),
        lnzval = d(nonzeros(L)),
        gcolptr = i(SparseArrays.getcolptr(G)), growval = i(rowvals(G)),
        gnzval = d(nonzeros(G)), wm = d(sys.wmodesm.diag),
        ccolptr = i(SparseArrays.getcolptr(sys.Cnm)), crowval = i(rowvals(sys.Cnm)),
        cnzval = d(nonzeros(sys.Cnm)), wm2 = d(sys.wmodes2m.diag))
end

# `invLnm + shift*Gnm + shift^2*Cnm` and `Gnm + 2shift*Cnm` of the system
# `sys`, each in one merge of the three matrices with the values sparse
# arithmetic gives: a product or a sum which is zero is not stored, and
# counts as the zero of its type in the next sum
function shiftedterms(sys, shift::Real)
    s1, s2, s3 = shift, shift^2, 2shift
    l0, g0, c0 = zero(eltype(sys.invLnm)), zero(eltype(sys.Gnm)), zero(eltype(sys.Cnm))
    # a product of a stored entry, the zero of its type where it is zero or
    # there is no entry
    scaled(s, x, x0) = (v = s*something(x, x0); iszero(v) ? zero(v) : v)
    T1 = typeof(l0 + s1*g0)
    stored(v) = iszero(v) ? nothing : v
    L = JC.mergecolumns(typeof(zero(T1) + s2*c0), sys.invLnm, sys.Gnm, sys.Cnm) do _, l, g, c
        a = something(l, l0) + scaled(s1, g, g0)
        stored((iszero(a) ? zero(a) : a) + scaled(s2, c, c0))
    end
    G = JC.mergecolumns(typeof(g0 + s3*c0), sys.invLnm, sys.Gnm, sys.Cnm) do _, _, g, c
        stored(something(g, g0) + scaled(s3, c, c0))
    end
    return L, G
end

# The device schedule of the analysis of `S`, built once for it and kept
# in `S` until the device factors are built from it, so that sizing the
# factors and building them schedule once; sized by the schedule `hint`
function sourceschedule(S::DirectSource; hint = nothing)
    p = S.symbolic
    cached = S.schedule
    cached isa Tuple && first(cached) === p && return last(cached)
    s = deviceschedule(p; hint)
    S.schedule = (p, s)
    return s
end

# The bytes the device factors of `S` hold (`devicefactors`), counted from
# the schedule of its analysis: the numeric buffer and the solve vector,
# the scaling, the pivots and statuses, the schedule's tables and its
# pointer list. An analysis whose node blocks are not of one width, which
# a device does not take, holds none.
function devicebytes(S::DirectSource{T}) where T
    p = S.symbolic
    p isa Symbolic{<:Any,UniformPartition} || return 0
    s = sourceschedule(S)
    tables = sum(k -> sizeof(getfield(s, k)), SCHEDULETABLES) + 7length(p.levels)*sizeof(Int) +
        (2p.n + length(p.steps))*sizeof(Int32)
    N = length(p.steps)
    return (s.length + p.n)*sizeof(T) + 2p.n*sizeof(Float64) + (2p.m*N + 2N + 3)*sizeof(Int32) +
        tables + length(s.bufptrs)*sizeof(Ptr{Cvoid})
end

function devicefactors(S::DirectSource{T,DirectPlan{M,L}}, backend;
        hint = nothing) where {T,M,L}
    # the plan's analysis, of node blocks of one width (`deviceprepare!`),
    # whose type the factors and their kernels are specialized on
    p = S.symbolic
    p isa Symbolic{M,UniformPartition} ||
        throw(ArgumentError("the device structured factorization takes node blocks of one width"))
    s = sourceschedule(S; hint)
    # the factors hold the schedule on the device from here on
    S.schedule = nothing
    m = p.m
    buf = JC.backendzeros(backend, T, s.length)
    Y = JC.backendzeros(backend, T, p.n)
    assembly = assemblytables(S, p, s.offset, s.length, backend)
    tables = DeviceTables(dL(backend, s.swaps), dL(backend, s.panels), dL(backend, s.modes), dL(backend, s.right),
        dL(backend, s.densetargets), dL(backend, s.compacttargets), dL(backend, s.updates),
        dL(backend, s.diagtargets), dL(backend, s.diagentries), dL(backend, s.interchanges),
        dL(backend, s.registers), dL(backend, s.panelsup), dL(backend, s.panelitems),
        dL(backend, s.fitems), dL(backend, s.fgroups), dL(backend, s.fcontribs),
        dL(backend, s.bitems), dL(backend, s.bgroups), dL(backend, s.bcontribs),
        dL(backend, chainsteps(s, p)), dL(backend, s.luoffsets), dI(backend, p.rowperm),
        dI(backend, p.perm), dI(backend, s.step))
    constants = JC.tobackend(backend, T[1, -1, 0])
    # each row's largest entry, then the factors its entries are scaled by
    rowmax = JC.backendzeros(backend, Float64, 2p.n)
    pivots = JC.backendzeros(backend, Int32, m*length(p.steps))
    # a step's status, that of the dense LUs, the last the register LUs' of
    # all, and the count of the pivots perturbed with the flag of a singular
    # step or a zero row
    status = JC.backendzeros(backend, Int32, length(p.steps))
    lustatus = JC.backendzeros(backend, Int32, length(p.steps) + 1)
    counter = JC.backendzeros(backend, Int32, 2)
    origin = JC.backendzeros(backend, Int32, m*length(p.steps))
    # the pointer tables of the recursive LU's steps, of the widest level's
    # pivots each, where the pivots take it
    widest = registered(m, T, backend) ? 0 : maximum(op -> length(op.getrf), s.levels; init = 0)
    lupointers = devicepointers(buf, zeros(Int, widest*length(s.luoffsets)))
    # the column interchanges' scratch of `PERMUTEDPANELS` panels, where a
    # level of the unregistered pivots has so few
    few = registered(m, T, backend) ? 0 : min(PERMUTEDPANELS,
        maximum(op -> length(op.swaps), s.levels; init = 0))
    scratch = JC.backendzeros(backend, T, m*m*few)
    bufptrs = devicepointers(buf, s.bufptrs)
    return DeviceFactors{T,typeof(buf),typeof(pivots),typeof(bufptrs),typeof(rowmax),
        typeof(S),typeof(p),typeof(tables),typeof(assembly)}(p, S, s, buf, Y, rowmax, pivots, status, lustatus, counter, origin, scratch, lupointers, bufptrs, tables,
        assembly, constants, lineartable(assembly, S.system, m, backend), S.system,
        systemgeneration(S.system), 1.0, 0.0, 0, 0.0)
end

# --- kernels: the assembly and the equilibration of the input blocks ----

# the entry (r, c) of the input block of row node `a` and column node `b`,
# the junctions' part in double precision and the linear part, rounded once
@inline function assembledentry(::Type{T}, a, b, r, c, m, ing, l, phimatrix) where T
    return T(JC.blockentry(Float64, (a - 1)*m + r, (b - 1)*m + c, ing.nmodes, ing.nfreq,
        ing.ami, ing.amc, ing.pairptr, ing.pairrow, ing.pairjunc, ing.paircoef, ing.lmolj,
        ing.rlinv, ing.rlptr, phimatrix, l.lcolptr, l.lrowval, l.lnzval, l.gcolptr,
        l.growval, l.gnzval, l.wm, l.ccolptr, l.crowval, l.cnzval, l.wm2))
end
# The decode of the rows of a node block, every node's alike: per row its
# offset in the real block of its mode and that block's width (`slots`),
# and per entry the indices of its pair of modes in `ami` and `amc`
# (`pairs`), which the assembly's entries read instead of decoding each
# and searching the coupling sets
@kernel function devblocktables!(slots, pairs, @Const(rlinv), @Const(rlptr), ami, amc, nmodes, m)
    g = @index(Global)
    @inbounds begin
        r = (g - 1) % m + 1; c = (g - 1) ÷ m + 1
        dr, wr, _, m1 = JC.realslot(r, rlinv, rlptr, nmodes)
        _, _, _, m2 = JC.realslot(c, rlinv, rlptr, nmodes)
        pairs[2g - 1] = JC.pairindex(ami, m1, m2)
        pairs[2g] = JC.pairindex(amc, m1, m2)
        if c == 1
            slots[2r - 1] = dr
            slots[2r] = wr
        end
    end
end
function blocktables(rlinv, rlptr, ami, amc, nmodes, m, backend)
    slots = KernelAbstractions.allocate(backend, Int32, 2m)
    pairs = KernelAbstractions.allocate(backend, Int32, 2m*m)
    launch!(devblocktables!, backend, m*m, slots, pairs, rlinv, rlptr, ami, amc, nmodes, m)
    return slots, pairs
end
# The linear part of the entries of the input blocks, which couples no
# modes and so lies in the tiles of a node block: for every piece, dense
# then compact, the entries of `entries` in turn
@kernel function devlinear!(tab, @Const(pieces), @Const(entries), ne, m, ing, l)
    g = @index(Global)
    @inbounds begin
        k = (g - 1) ÷ ne; q = (g - 1) % ne
        r = Int(entries[2q + 1]); c = Int(entries[2q + 2])
        a = Int(pieces[2k + 1]); b = Int(pieces[2k + 2])
        rri = (a - 1)*m + r; rci = (b - 1)*m + c
        ci = Int(ing.rlinv[rri]); dr = rri - Int(ing.rlptr[ci])
        cj = Int(ing.rlinv[rci]); dc = rci - Int(ing.rlptr[cj])
        tab[g] = JC.linearentry(l.lcolptr, l.lrowval, l.lnzval, l.gcolptr, l.growval,
            l.gnzval, l.wm, l.ccolptr, l.crowval, l.cnzval, l.wm2, ci, cj, dr, dc)
    end
end
# the linear part of the input entries of the factors (`devlinear!`) from
# the system's linear terms, once per factors and system
function lineartable(a, sys, m, backend; shift::Real = 0.0)
    l = linearterms(sys, backend; shift)
    tab = JC.backendzeros(backend, Float64, (a.ndense + a.ncompact)*a.nentries)
    launch!(devlinear!, backend, length(tab), tab, a.linearpieces, a.entries, a.nentries, m,
        a, l)
    # the system's terms copied for the kernel, given back once it is queued
    foreach(JC.releasearray!, l)
    return tab
end
# The ranges of the buffer outside the dense pieces cleared, a chunk of
# `clears` a group
@kernel function devclear!(buf, @Const(clears))
    g = @index(Group, Linear)
    t = @index(Local, Linear)
    @inbounds begin
        o = Int(clears[2g - 1]); l = Int(clears[2g])
        for i in t:CLEARTHREADS:l
            buf[o + i] = zero(eltype(buf))
        end
    end
end
const CLEARTHREADS = 256
# every junction pair's coefficient, `paircoef[k] lmolj[pairjunc[k]]`, in
# double precision
@kernel function junctioncoefs!(coefs, @Const(pairjunc), @Const(paircoef), @Const(lmolj))
    k = @index(Global)
    @inbounds coefs[k] = paircoef[k]*lmolj[pairjunc[k]]
end
# a junction pair's summand of `josephsonsum` added to `acc`: its
# coefficient `coef` times the phase `w` of its junction at the mode index
# `v`, of the conjugate coupling or not, of row and column offsets `dr` and
# `dc` in their real blocks, each product added by one fused operation
@inline function junctionterm(acc, coef, w, v, conjpart, dr, dc)
    if dr == dc
        x = real(w); neg = dr == 1 && conjpart
    else
        x = imag(w); neg = (v < 0) ⊻ (dr != 1 && !conjpart)
    end
    return fma(neg ? -coef : coef, Float64(x), acc)
end
# the entry of an input block whose junction pairs are `terms[t0:t1]` and
# whose linear part is row `li` of the linear table, from the decode of its
# position: the indices `ind` and `indc` of its pair of modes, the offsets
# `dr` and `dc` of its row and column in their real blocks, the column's
# block width `wc` and its position `e` among the tiles' entries; the
# junctions' part in double precision and the linear part, rounded once, as
# `assembledentry` gives it
@inline function inputentry(::Type{T}, ind, indc, dr, dc, wc, e, t0, t1, li, ing, lin,
        phimatrix) where T
    @inbounds begin
        acc = 0.0
        if !(ind == 0 && indc == 0)
            for u in t0:t1
                k = Int(ing.terms[u])
                coef = ing.coefs[k]
                o = ing.nfreq*(Int(ing.pairjunc[k]) - 1)
                ind != 0 && (acc = junctionterm(acc, coef, phimatrix[o + abs(ind)], ind, false,
                    dr, dc))
                indc != 0 && wc != 1 && (acc = junctionterm(acc, coef,
                    phimatrix[o + abs(indc)], indc, true, dr, dc))
            end
        end
        # `acc` is never -0.0, which an added zero would make 0.0
        return e == 0 ? T(acc) : T(acc + lin[li*ing.nentries + e])
    end
end
# The input rows, a row a work item: the row's entries over the pieces of
# its node (`rowpieces`) stored with their largest magnitude, the row's
# scale and its reciprocal after the `n` rows (one for a zero row, flagged
# in `counter[2]`), then the row's entries read back and divided by the
# largest (`scaled`): the dense pieces whole, the others at their tiles'
# entries
@kernel function devassemblerows!(buf, rowmax, counter, @Const(lin), m, n, ing, phimatrix)
    i = @index(Global)
    @inbounds begin
        a = (i - 1) ÷ m + 1; r = i - (a - 1)*m
        x = rowentries!(buf, a, r, m, ing, lin, phimatrix)
        d = Float64(x)
        s = iszero(d) ? 1.0 : inv(d)
        rowmax[i] = d
        rowmax[n + i] = s
        iszero(d) && (counter[2] = Int32(1))
        scalerow!(buf, s, a, r, m, ing)
    end
end
# the entries of row `r` of row node `a` stored, and their largest
# magnitude; the dense pieces, which lead the node's pieces, a column of all
# of them at a time over the decode of the column
@inline function rowentries!(buf, a, r, m, ing, lin, phimatrix)
    T = eltype(buf)
    x = zero(T)
    @inbounds begin
        dr = Int(ing.slots[2r - 1])
        p0 = Int(ing.rowptr[a]); p1 = Int(ing.rowptr[a + 1]) - 1
        pd = densepieces(ing, p0, p1)
        for c in 1:m
            q = r + (c - 1)*m
            ind = Int(ing.pairs[2q - 1]); indc = Int(ing.pairs[2q])
            dc = Int(ing.slots[2c - 1]); wc = Int(ing.slots[2c])
            e = Int(ing.tileentry[q])
            for p in p0:pd - 1
                t0 = Int(ing.rowpieces[6p - 1]); t1 = Int(ing.rowpieces[6p])
                v = inputentry(T, ind, indc, dr, dc, wc, e, t0, t1, Int(ing.rowpieces[6p - 3]),
                    ing, lin, phimatrix)
                buf[Int(ing.rowpieces[6p - 5]) + q] = v
                x = max(x, abs(v))
            end
        end
        f = Int(ing.first[r]); w = Int(ing.width[r])
        for p in pd:p1
            o = Int(ing.rowpieces[6p - 5]); li = Int(ing.rowpieces[6p - 3])
            kind = ing.rowpieces[6p - 2]
            t0 = Int(ing.rowpieces[6p - 1]); t1 = Int(ing.rowpieces[6p])
            for c in f:f + w - 1
                q = r + (c - 1)*m
                e = Int(ing.tileentry[q])
                e == 0 && continue
                v = inputentry(T, Int(ing.pairs[2q - 1]), Int(ing.pairs[2q]), dr,
                    Int(ing.slots[2c - 1]), Int(ing.slots[2c]), e, t0, t1, li, ing, lin, phimatrix)
                buf[o + (kind == 2 ? q : r + (c - f)*m)] = v
                x = max(x, abs(v))
            end
        end
    end
    return x
end
# the stored entries of row `r` of row node `a` scaled by `s`
@inline function scalerow!(buf, s, a, r, m, ing)
    @inbounds begin
        p0 = Int(ing.rowptr[a]); p1 = Int(ing.rowptr[a + 1]) - 1
        pd = densepieces(ing, p0, p1)
        for c in 1:m, p in p0:pd - 1
            at = Int(ing.rowpieces[6p - 5]) + r + (c - 1)*m
            buf[at] = scaled(buf[at], s)
        end
        f = Int(ing.first[r]); w = Int(ing.width[r])
        for p in pd:p1
            o = Int(ing.rowpieces[6p - 5]); kind = ing.rowpieces[6p - 2]
            for c in f:f + w - 1
                q = r + (c - 1)*m
                ing.tileentry[q] == 0 && continue
                at = o + (kind == 2 ? q : r + (c - f)*m)
                buf[at] = scaled(buf[at], s)
            end
        end
    end
    return nothing
end
# the end of the dense pieces among a node's pieces `p0:p1`, which lead
@inline function densepieces(ing, p0, p1)
    pd = p0
    @inbounds while pd <= p1 && ing.rowpieces[6pd - 2] == 0
        pd += 1
    end
    return pd
end
# an entry divided by its row's largest, by the reciprocal `s`, one for a
# zero row
@inline scaled(v, s) = oftype(v, Float64(v)*s)

# --- kernels: the elimination ------------------------------------------

# the pivots diagonal in their modes, a tile a work item: the tile's LU
# with its rows interchanged where the second leads (`factormodes!`); the
# pivot of position `q` is that of step `k`, whose threshold it is held to
@inline function modepivot(d, q, k, at, status, counter, floor, from, delayed)
    if !isfinite(d)
        status[q] = at
        counter[2] = Int32(1)
    elseif floor > 0 && abs(d) <= floor
        JC.Atomix.@atomic counter[1] += Int32(1)
        d = iszero(d) ? oftype(d, floor) : oftype(d, floor)*sign(d)
    elseif abs(d) <= smallpivot(typeof(d), k, from, delayed)
        status[q] = at
        counter[2] = Int32(1)
    end
    return d
end
@kernel function devfactormodes!(buf, pivots, status, counter, floor, from, delayed,
        @Const(steps), @Const(table),
        @Const(starts), @Const(width), ntiles, m, start)
    g = @index(Global)
    @inbounds begin
        i = start + (g - 1) ÷ ntiles
        s = Int(starts[(g - 1) % ntiles + 1])
        o = Int(table[3i - 2]); q = Int(table[3i - 1]); k = Int(steps[q])
        pv = (q - 1)*m
        if width[s] == 1
            buf[o + s] = modepivot(buf[o + s], q, k, s, status, counter, floor, from, delayed)
            pivots[pv + s] = s
        else
            a = buf[o + s]; b = buf[o + s + m]
            c = buf[o + s + 1]; d = buf[o + s + 1 + m]
            swap = abs(c) > abs(a)
            if swap
                a, c = c, a
                b, d = d, b
            end
            a = modepivot(a, q, k, s, status, counter, floor, from, delayed)
            c = c/a
            d = modepivot(d - c*b, q, k, s + 1, status, counter, floor, from, delayed)
            buf[o + s] = a; buf[o + s + m] = b
            buf[o + s + 1] = c; buf[o + s + 1 + m] = d
            pivots[pv + s] = swap ? s + 1 : s
            pivots[pv + s + 1] = s + 1
        end
    end
end
# a panel of a pivot diagonal in its modes solved against it, a row a work
# item: the tile of the row of a compact panel, every tile of a dense one
# (`rightmodes!`)
@kernel function devrightmodes!(buf, @Const(pivots), @Const(table), @Const(first),
        @Const(width), @Const(starts), ntiles, m, start)
    g = @index(Global)
    @inbounds begin
        k = start + (g - 1) ÷ m
        i = (g - 1) % m + 1
        lo = Int(table[4k - 3]); dof = Int(table[4k - 2]); q = Int(table[4k - 1])
        compact = table[4k] != 0
        pv = (q - 1)*m
        t0 = compact ? 0 : 1
        t1 = compact ? 0 : ntiles
        for t in t0:t1
            s = t == 0 ? Int(first[i]) : Int(starts[t])
            w = Int(width[s])
            # the panel's entries (i, s) and (i, s + 1)
            e1 = compact ? lo + i : lo + i + (s - 1)*m
            e2 = e1 + m
            a = buf[dof + s]
            if w == 1
                buf[e1] = buf[e1]/a
            else
                b = buf[dof + s + m]; c = buf[dof + s + 1]; d = buf[dof + s + 1 + m]
                x = buf[e1]/a
                y = (buf[e2] - x*b)/d
                x -= y*c
                if pivots[pv + s] != s
                    x, y = y, x
                end
                buf[e1] = x
                buf[e2] = y
            end
        end
    end
end
# the column interchanges of a dense pivot's LU applied to a panel solved
# against its triangles, a row a work item
@kernel function devswapcolumns!(buf, @Const(pivots), @Const(table), m, start)
    g = @index(Global)
    @inbounds begin
        k = start + (g - 1) ÷ m
        i = (g - 1) % m + 1
        o = Int(table[2k - 1]); pv = (Int(table[2k]) - 1)*m
        for j in m:-1:1
            p = Int(pivots[pv + j])
            if p != j
                x = buf[o + i + (j - 1)*m]
                buf[o + i + (j - 1)*m] = buf[o + i + (p - 1)*m]
                buf[o + i + (p - 1)*m] = x
            end
        end
    end
end
# the product of the entry (i, j) of `L U`, a block diagonal in its modes
# among them (`flags`: 1 for `L`, 2 for `U`), at offsets `lo` and `uo`
@inline function tileproduct(buf, lo, uo, flags, i, j, first, width, m)
    T = eltype(buf)
    ld = flags & 1 != 0
    ud = flags & 2 != 0
    v = zero(T)
    @inbounds if ld && ud
        s = Int(first[i])
        s == Int(first[j]) || return v
        for q in s:s + Int(width[s]) - 1
            v += buf[lo + i + (q - s)*m]*buf[uo + q + (j - s)*m]
        end
    elseif ld
        s = Int(first[i])
        for q in s:s + Int(width[s]) - 1
            v += buf[lo + i + (q - s)*m]*buf[uo + q + (j - 1)*m]
        end
    else
        s = Int(first[j])
        for q in s:s + Int(width[s]) - 1
            v += buf[lo + i + (q - 1)*m]*buf[uo + q + (j - s)*m]
        end
    end
    return v
end
# the updates with an operand diagonal in its modes of dense targets, an
# entry a work item, each summing every update of its target in order
@kernel function devupdatedense!(buf, @Const(targets), @Const(updates), @Const(first),
        @Const(width), m, start)
    g = @index(Global)
    @inbounds begin
        t = start + (g - 1) ÷ (m*m)
        e = (g - 1) % (m*m)
        i = e % m + 1; j = e ÷ m + 1
        o = Int(targets[3t - 2])
        v = buf[o + e + 1]
        for u in Int(targets[3t - 1]):Int(targets[3t])
            v -= tileproduct(buf, Int(updates[3u - 2]), Int(updates[3u - 1]),
                Int(updates[3u]), i, j, first, width, m)
        end
        buf[o + e + 1] = v
    end
end
# the same for targets diagonal in their modes, a compact entry a work item
@kernel function devupdatecompact!(buf, @Const(targets), @Const(updates), @Const(entries),
        @Const(first), @Const(width), ne, m, start)
    g = @index(Global)
    @inbounds begin
        t = start + (g - 1) ÷ ne
        q = (g - 1) % ne
        i = Int(entries[2q + 1]); j = Int(entries[2q + 2])
        o = Int(targets[3t - 2])
        pos = o + i + (j - Int(first[j]))*m
        v = buf[pos]
        for u in Int(targets[3t - 1]):Int(targets[3t])
            v -= tileproduct(buf, Int(updates[3u - 2]), Int(updates[3u - 1]),
                Int(updates[3u]), i, j, first, width, m)
        end
        buf[pos] = v
    end
end

# --- kernels: the substitutions ----------------------------------------

@kernel function devgather!(Y, @Const(B), @Const(rowperm), @Const(rowmax))
    e = @index(Global)
    @inbounds begin
        p = Int(rowperm[e])
        d = rowmax[p]
        Y[e] = iszero(d) ? B[p] : B[p]/d
    end
end
@kernel function devscatter!(X, @Const(Y), @Const(perm))
    e = @index(Global)
    @inbounds X[perm[e]] = Y[e]
end
# the panels diagonal in their modes of the substitutions, a row of a
# receiving block a work item: its row less the products of the tile of
# the row of every panel with the block it reaches from
@kernel function devdiagpanels!(Y, @Const(buf), @Const(targets), @Const(entries),
        @Const(first), @Const(width), m, start)
    g = @index(Global)
    @inbounds begin
        t = start + (g - 1) ÷ m
        r = (g - 1) % m + 1
        s = Int(first[r]); w = Int(width[s])
        yo = Int(targets[3t - 2])
        v = Y[yo + r]
        for u in Int(targets[3t - 1]):Int(targets[3t])
            o = Int(entries[2u - 1]); xo = Int(entries[2u])
            for q in s:s + w - 1
                v -= buf[o + r + (q - s)*m]*Y[xo + q]
            end
        end
        Y[yo + r] = v
    end
end
# the solve of the pivots diagonal in their modes, a tile a work item
@kernel function devsolvemodes!(Y, @Const(buf), @Const(pivots), @Const(table),
        @Const(starts), @Const(width), ntiles, m, start)
    g = @index(Global)
    @inbounds begin
        i = start + (g - 1) ÷ ntiles
        s = Int(starts[(g - 1) % ntiles + 1])
        o = Int(table[3i - 2]); q = Int(table[3i - 1]); yo = Int(table[3i])
        if width[s] == 1
            Y[yo + s] = Y[yo + s]/buf[o + s]
        else
            a = buf[o + s]; b = buf[o + s + m]; c = buf[o + s + 1]; d = buf[o + s + 1 + m]
            x = Y[yo + s]; y = Y[yo + s + 1]
            if pivots[(q - 1)*m + s] != s
                x, y = y, x
            end
            y = (y - c*x)/d
            x = (x - b*y)/a
            Y[yo + s] = x
            Y[yo + s + 1] = y
        end
    end
end

# --- the numeric phase -------------------------------------------------

launch!(kernel, backend, n, args...) =
    n > 0 && JC.launch(kernel(backend, 256), args...; ndrange = n)

# the rebinds of a system's values, none for no system
systemgeneration(sys) = isnothing(sys) ? 0 : sys.generation[]

# The input blocks at the point `phimatrix` assembled into the buffer, the
# rest of which is cleared, their rows equilibrated by their largest entries
function assemble!(F::DeviceFactors{T}, phimatrix) where T
    backend = KernelAbstractions.get_backend(F.buf)
    a = F.assembly
    m = F.symbolic.m
    if F.system !== F.source.system || F.generation != systemgeneration(F.source.system)
        # the linear part and the junctions' coefficients of a system the
        # source was rebound to, or whose values a rebind moved in place
        JC.releasearray!(F.linear)
        F.linear = lineartable(a, F.source.system, m, backend; F.shift)
        copyto!(a.lmolj, Vector{Float64}(Array(F.source.junctions.lmolj)))
        F.system = F.source.system
        F.generation = systemgeneration(F.source.system)
    end
    fill!(F.counter, 0)
    nc = length(a.clears) ÷ 2
    nc > 0 && devclear!(backend, CLEARTHREADS)(F.buf, a.clears; ndrange = nc*CLEARTHREADS)
    launch!(junctioncoefs!, backend, length(a.coefs), a.coefs, a.pairjunc, a.paircoef, a.lmolj)
    n = F.symbolic.n
    launch!(devassemblerows!, backend, n, F.buf, F.rowmax, F.counter, F.linear, m, n, a,
        phimatrix)
    return F
end
"""
    factor!(F::DeviceFactors)

The level by level elimination of the device factors, assembled and
equilibrated: each level's pivots factorized and their panels solved, then
its Schur updates. Throws a `SingularException` for a pivot which is
exactly zero or not finite, for factors with an entry which is not finite,
and for a row of the matrix which is zero, after reading back the largest
entry of the factors and the flags the kernels set (`counter`: the pivots
perturbed, and whether a step's pivot was singular or a row zero).
"""
function factor!(F::DeviceFactors{T}) where T
    backend = KernelAbstractions.get_backend(F.buf)
    s = F.schedule
    t = F.tables
    a = F.assembly
    m = F.symbolic.m
    fill!(F.status, 0)
    for op in s.levels
        pivotlus!(F, op, backend)
        launch!(devfactormodes!, backend, length(op.modes)*a.ntiles, F.buf, F.pivots,
            F.status, F.counter, F.floor, F.symbolic.delayedfrom, delayedpivot(eltype(F)),
            t.steps, t.modes, a.starts, a.width, a.ntiles, m, first(op.modes))
        if registered(F)
            structuredpanels!(F.buf, F.origin, t.panelitems, t.panelsup, first(op.panels),
                length(op.panels), m)
        elseif !isempty(op.trsmb)
            if length(op.trsmb) == 1
                a0 = s.bufptrs[first(op.trsma)]; b0 = s.bufptrs[first(op.trsmb)]
                singletrsm!(F.buf, a0, b0, m, 'U', false, F.constants)
                singletrsm!(F.buf, a0, b0, m, 'L', true, F.constants)
            else
                panelsolves!(F, op)
            end
            interchangecolumns!(F, op, backend)
        end
        launch!(devrightmodes!, backend, length(op.rightmodes)*m, F.buf, F.pivots,
            t.right, a.first, a.width, a.starts, a.ntiles, m, first(op.rightmodes))
        launch!(devupdatedense!, backend, length(op.densetargets)*m*m, F.buf,
            t.densetargets, t.updates, a.first, a.width, m, first(op.densetargets))
        launch!(devupdatecompact!, backend, length(op.compacttargets)*a.nentries, F.buf,
            t.compacttargets, t.updates, a.entries, a.first, a.width, a.nentries, m,
            first(op.compacttargets))
        for (A, B, C) in op.gemm
            pointergemm!(F.bufptrs, A, B, C, m, F.constants)
        end
    end
    # the largest entry and the flags, read back in one copy
    largest = mapreduce(abs, max, F.buf; dims = 1, init = zero(T))
    readback = similar(F.rowmax, 3)
    launch!(devreadback!, backend, 1, readback, largest, F.counter)
    peak, perturbed, singular = Array(readback)
    foreach(JC.releasearray!, (largest, readback))
    F.peak = isfinite(peak) ? peak : Inf
    F.perturbed = iszero(F.floor) ? 0 : Int(perturbed)
    if singular != 0 || !isfinite(peak)
        # a singular step, that of the first position whose status is set,
        # none for a zero row or an entry which is not finite
        q = findfirst(!iszero, Array(F.status))
        throw(SingularException(isnothing(q) ? 0 : s.step[q]))
    end
    return F
end

# the largest entry of the factors and the flags of `counter` in one array
@kernel function devreadback!(readback, @Const(largest), @Const(counter))
    @inbounds begin
        readback[1] = Float64(largest[1])
        readback[2] = counter[1]
        readback[3] = counter[2]
    end
end

# The panels of a level's dense pivots solved against their LUs,
# `B := B inv(U) inv(L)`, a block of `PANELBLOCK` columns at a time: the
# block less the product of the panel's solved columns with the triangle's
# entries off the block by a batched product, then the block solved
# against the triangle's diagonal block by a kernel, a row of a panel a
# work item (`blocktrsm!`); through U from the first block, through L from
# the last
function panelsolves!(F::DeviceFactors, op)
    m = F.symbolic.m
    n = length(op.trsmb)
    for st in op.panelsteps
        if isempty(st.a)
            blocktrsm!(F.buf, F.tables.panels, first(op.swaps), n, m, st.j0, st.w, st.upper)
        else
            pointergemm!(F.bufptrs, st.a, st.b, st.c, m, m, st.w, st.r, F.constants)
        end
    end
    return F
end
# the columns of a block of the panels' blocked solves (`panelsolves!`)
const PANELBLOCK = 64

# The LUs of a level's dense pivots: in the registers of a block of threads
# where they fit (`registered`), which record their rows' origins, and by
# the recursive batched LU (`recursivelu!`), with LAPACK's interchanges,
# otherwise
function pivotlus!(F::DeviceFactors{T}, op, backend) where T
    isempty(op.getrf) && return F
    m = F.symbolic.m
    if registered(F)
        n = length(op.registers)
        registerlu!(F.buf, F.tables.registers, first(op.registers), n, m, F.origin,
            view(F.lustatus, length(F.lustatus):length(F.lustatus)))
    elseif length(op.registers) == 1
        g = first(op.registers)
        o = F.schedule.registers[4g - 3]; q = F.schedule.registers[4g]
        singlelu!(F.buf, o, m, F.pivots, (q - 1)*m + 1, F.lustatus, q)
    else
        recursivelu!(F.buf, F.tables.registers, 4, first(op.registers), length(op.registers),
            m, F.bufptrs, first(op.getrf), F.pivots, F.lustatus, F.schedule.lusteps,
            F.tables.luoffsets, F.lupointers, F.constants)
    end
    registered(F) || devpivotorigins!(backend, ORIGINTHREADS)(F.origin, F.pivots,
        F.tables.registers, m, first(op.registers);
        ndrange = ORIGINTHREADS*length(op.registers))
    launch!(devcheckpivots!, backend, length(op.registers)*m, F.buf, F.status, F.counter,
        F.floor, F.symbolic.delayedfrom, delayedpivot(eltype(F)), F.tables.steps,
        F.tables.registers, m,
        first(op.registers))
    return F
end
# the origins of the rows of a dense pivot's LU, from zero, which the panels'
# column interchanges and the solve read, from LAPACK's interchanges, run
# in local memory, a block a group; for pivots of at most `ORIGINROWS` rows
const ORIGINROWS = 4096
const ORIGINTHREADS = 256
@kernel function devpivotorigins!(origin, @Const(pivots), @Const(table), m, start)
    gi = @index(Group, Linear)
    li = @index(Local, Linear)
    rows = @localmem Int32 (ORIGINROWS,)
    @inbounds begin
        k = start + gi - 1
        o = Int(table[4k - 2])
        for i in li:ORIGINTHREADS:m
            rows[i] = i - 1
        end
        @synchronize
        if li == 1
            for i in 1:m
                p = Int(pivots[o + i])
                if p != i
                    x = rows[i]; rows[i] = rows[p]; rows[p] = x
                end
            end
        end
        @synchronize
        for i in li:ORIGINTHREADS:m
            origin[o + i] = rows[i]
        end
    end
end
# the pivots of a level's dense LUs, a pivot a work item: one which is not
# finite is singular, and so is one at or below `smallpivot` unless the
# factors perturb their pivots, which replace a zero one by the threshold,
# the perturbation the elimination would have made since partial pivoting
# left the column below it zero; the library LUs' own status is not read
@kernel function devcheckpivots!(buf, status, counter, floor, from, delayed,
        @Const(steps), @Const(table), m, start)
    g = @index(Global)
    @inbounds begin
        k = start + (g - 1) ÷ m
        i = (g - 1) % m + 1
        o = Int(table[4k - 3]); q = Int(table[4k])
        at = o + i + (i - 1)*m
        d = buf[at]
        if !isfinite(d)
            status[q] = i
            counter[2] = Int32(1)
        elseif floor > 0
            if iszero(d)
                JC.Atomix.@atomic counter[1] += Int32(1)
                buf[at] = oftype(d, floor)
            end
        elseif abs(d) <= smallpivot(typeof(d), Int(steps[q]), from, delayed)
            status[q] = i
            counter[2] = Int32(1)
        end
    end
end
# The column interchanges of a level's dense panels against their pivots'
# LUs: by the interchange kernel, a row of a panel a work item, or, for at
# most `PERMUTEDPANELS` panels, as one permutation of each panel's columns
# into the factors' scratch and back, an entry a work item
function interchangecolumns!(F::DeviceFactors, op, backend)
    m = F.symbolic.m
    t = F.tables
    n = length(op.swaps)
    if n > PERMUTEDPANELS
        return launch!(devswapcolumns!, backend, n*m, F.buf, F.pivots, t.swaps, m,
            first(op.swaps))
    end
    launch!(devscattercolumns!, backend, n*m*m, F.scratch, F.buf, F.origin, t.swaps, m,
        first(op.swaps))
    launch!(devcopypanels!, backend, n*m*m, F.buf, F.scratch, t.swaps, m, first(op.swaps))
    return F
end
# the columns of solved panels to the columns their pivot's rows' origins
# name, into the scratch, an entry a work item
@kernel function devscattercolumns!(scratch, @Const(buf), @Const(origin), @Const(table), m, start)
    g = @index(Global)
    @inbounds begin
        e = g - 1
        k = e ÷ (m*m); q = e % (m*m)
        i = q % m + 1; c = q ÷ m + 1
        o = Int(table[2(start + k) - 1]); oo = (Int(table[2(start + k)]) - 1)*m
        scratch[k*m*m + i + Int(origin[oo + c])*m] = buf[o + i + (c - 1)*m]
    end
end
@kernel function devcopypanels!(buf, @Const(scratch), @Const(table), m, start)
    g = @index(Global)
    @inbounds begin
        e = g - 1
        k = e ÷ (m*m); q = e % (m*m)
        buf[Int(table[2(start + k) - 1]) + q + 1] = scratch[g]
    end
end

function refactor!(F::DeviceFactors, phimatrix)
    assemble!(F, phimatrix)
    return factor!(F)
end

"""
    rawsolve!(x, F::DeviceFactors, b)

The solve of the device factors for one right-hand side: `b` gathered in
the elimination's row order and equilibrated, the forward substitution
level by level, each level's lower panels reaching the blocks they
update, and the back substitution level by level from the last, each
level's blocks solved against their pivots and their columns' upper
panels reaching the blocks they update, scattered to `x` in the column
order. `b` and `x` may be held in another precision than the factors,
which the gather and the scatter convert.
"""
function rawsolve!(x::AbstractVector, F::DeviceFactors{T}, b::AbstractVector) where T
    backend = KernelAbstractions.get_backend(F.buf)
    s = F.schedule
    t = F.tables
    a = F.assembly
    m = F.symbolic.m
    n = F.symbolic.n
    launch!(devgather!, backend, n, F.Y, b, t.rowperm, F.rowmax)
    # the chain kernels take runs of levels of the pivots the register LU
    # takes; a block of threads is slower than a level's kernels for larger
    runs = registered(F) ? s.chains : ChainRuns(UnitRange{Int}[], UnitRange{Int}[])
    l = 1; r = 1
    while l <= length(s.levels)
        if r <= length(runs.forward) && first(runs.forward[r]) == l
            run = runs.forward[r]
            structuredchainforward!(F.Y, F.buf, t.fgroups, t.fcontribs,
                first(s.levels[first(run)].forwardgroups),
                last(s.levels[last(run)].forwardgroups), n)
            l = last(run) + 1; r += 1
            continue
        end
        op = s.levels[l]
        structuredsolve!(F.Y, F.buf, t.fitems, t.fgroups, t.fcontribs,
            first(op.forward), length(op.forward), n)
        launch!(devdiagpanels!, backend, length(op.forwarddiag)*m, F.Y, F.buf,
            t.diagtargets, t.diagentries, a.first, a.width, m, first(op.forwarddiag))
        l += 1
    end
    l = length(s.levels); r = length(runs.backward)
    while l >= 1
        if r >= 1 && last(runs.backward[r]) == l
            run = runs.backward[r]
            structuredchainbackward!(F.Y, F.buf, F.origin, t.chainsteps, t.bgroups,
                t.bcontribs, t.diagtargets, t.diagentries, a.first, a.width, first(run),
                last(run), m, n)
            l = first(run) - 1; r -= 1
            continue
        end
        op = s.levels[l]
        pivotlusolves!(F.Y, F.buf, F.origin, t.registers, t.interchanges, m,
            first(op.registers), first(op.interchanges), length(op.getrf))
        launch!(devsolvemodes!, backend, length(op.modes)*a.ntiles, F.Y, F.buf, F.pivots,
            t.modes, a.starts, a.width, a.ntiles, m, first(op.modes))
        structuredsolve!(F.Y, F.buf, t.bitems, t.bgroups, t.bcontribs,
            first(op.backward), length(op.backward), n)
        launch!(devdiagpanels!, backend, length(op.backwarddiag)*m, F.Y, F.buf,
            t.diagtargets, t.diagentries, a.first, a.width, m, first(op.backwarddiag))
        l -= 1
    end
    launch!(devscatter!, backend, n, x, F.Y, t.perm)
    return x
end

JC.myldiv!(x::AbstractVector, F::DeviceFactors, b::AbstractVector) = rawsolve!(x, F, b)
# the solves gather the right-hand side and scatter the solution in the
# precision of the vectors they are handed (`devgather!`, `devscatter!`),
# so a preconditioner's solve takes the iteration's vectors without copies
# in the factors' precision
JC.solveprecision(F::DeviceFactors, pc::JC.ModeCouplingPreconditioner) =
    JC.iterationprecision(pc.sys)

# the factors' linear part shifted to `K(jw + shift)` from their next
# factorization on (`JC.growthrecovery!`)
function JC.shiftfactors!(F::DeviceFactors, shift, sys)
    F.shift = shift
    JC.releasearray!(F.linear)
    F.linear = lineartable(F.assembly, F.system, F.symbolic.m,
        KernelAbstractions.get_backend(F.buf); shift)
    return true
end
JC.factorshift(F::DeviceFactors) = F.shift
# The arrays the factors hold on the device, every field's, through the
# tables and the assembly's named tuple, but those of the fields they share:
# the analysis, the source, the host schedule and the system
const SHAREDFIELDS = (:symbolic, :source, :schedule, :system)
function ownedarrays(f, F::DeviceFactors)
    for k in fieldnames(DeviceFactors)
        k in SHAREDFIELDS || ownedarrays(f, getfield(F, k))
    end
    return nothing
end
ownedarrays(f, x) = nothing
ownedarrays(f, x::AbstractArray) = (f(x); nothing)
ownedarrays(f, x::AbstractArray{<:AbstractArray}) = foreach(y -> ownedarrays(f, y), x)
ownedarrays(f, x::Union{Tuple,NamedTuple}) = foreach(y -> ownedarrays(f, y), x)
ownedarrays(f, x::DeviceTables) =
    foreach(k -> ownedarrays(f, getfield(x, k)), fieldnames(DeviceTables))
JC._cudss_release!(F::DeviceFactors) = ownedarrays(JC.releasearray!, F)

# The device factors of the source `S` at the point `phimatrix`: the plan
# analysed and matched on the host from that point where it has none, the
# factors of its last factorization in this precision refactorized in
# place where it holds them
#
# The matching is the first point's and is kept: factors which meet a
# singular pivot leave the recovery to the preconditioner's ladder
# (`JC.refactorize!`), whose double precision source is prepared, and so
# matched, at the point of the recovery.
function devicefactorize(f::StructuredFactorization, S::DirectSource{T}, phimatrix) where T
    F = S.device
    if S.symbolic === nothing || !sameplan(f, S.factorization)
        prepare!(S, f, phimatrix)
        F = nothing
    end
    S.inputs = nothing
    if !(F isa DeviceFactors{T})
        F = devicefactors(S, KernelAbstractions.get_backend(phimatrix))
        S.device = F
    end
    S.factorization = f
    F.floor = pivotfloor(f, T)
    rounds = 0
    while true
        try
            return Base.invokelatest(refactor!, F, phimatrix)::DeviceFactors
        catch e
            # the failed pivot blocks delayed to the end of the order
            # (`delay!`), a round at a time, as the statuses of the failed
            # elimination name them (`devicefailedsteps`), and the factors
            # of the new analysis built
            e isa SingularException && iszero(F.floor) && rounds < DELAYROUNDS ||
                rethrow()
            rounds += 1
            delay!(S, devicefailedsteps(F, e.info)) || rethrow()
            shift = F.shift
            JC._cudss_release!(F)
            # the tables sized by those of the factors they replace
            F = devicefactors(S, KernelAbstractions.get_backend(phimatrix); hint = F.schedule)
            S.device = F
            F.floor = pivotfloor(f, T)
            iszero(shift) || JC.shiftfactors!(F, shift, F.system)
        end
    end
end
# The steps whose pivot blocks failed in the device factors' last
# elimination, of the first level where any did, from the statuses its
# kernels set: the blocks of that level take the updates of the levels
# before it alone, where none failed, while those of later levels took the
# updates of a failed step. The step `k` the failure reported where no
# status is set (a zero row or an entry which is not finite).
function devicefailedsteps(F::DeviceFactors, k)
    status = Array(F.status)
    position = F.schedule.position
    failed = Int[]
    for level in F.symbolic.levels
        for st in level
            iszero(status[position[st]]) || push!(failed, st)
        end
        isempty(failed) || return failed
    end
    return [k]
end
# The numeric phase is called through `invokelatest`, a barrier inference
# does not cross: from factors of a type it cannot see whole it would infer
# the elimination's every kernel launch, those of the host as well, before
# the call of the factors' own type compiles them again.
function JC.refactorize!(f::StructuredFactorization, F::DeviceFactors,
        A::JC.BlockJacobian{<:DirectSource})
    F.floor = pivotfloor(f, eltype(F))
    return Base.invokelatest(refactor!, F, A.phimatrix)::DeviceFactors
end
JC.pivotsperturbed(F::DeviceFactors) = F.perturbed
JC.rebuildsolves(F::DeviceFactors) = F.symbolic.flops/(2*length(F.buf))
# whether two factorizations differ in their perturbation alone, which keeps
# the plan
sameplan(f::StructuredFactorization, g::StructuredFactorization) =
    all(k === :perturb || getfield(f, k) == getfield(g, k) for k in fieldnames(StructuredFactorization))
