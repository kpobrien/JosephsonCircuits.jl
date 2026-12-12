# The scattering parameter sensitivities of a device sweep contracted where
# its solutions are: the derivative entries of each stamp against the
# forward and adjoint solutions of a batch, reduced on the backend, so that
# only the contractions, a port mode matrix per stamp, come back.

"""
    OperatingPointShift

The contribution of the shift of the pump operating point to the
sensitivity contraction of a device sweep, in the form the device
contracts it ([`DeviceOperatingPointShift`](@ref)), built once a sweep by
[`operatingpointshift`](@ref).

The linearized system depends on the operating point through the Fourier
coefficients of `cos(phi_j(t))` of each junction `j` alone, which enter
the Josephson map: the entry at the rows of mode `m1` and the columns of
mode `m2` of the junction's nodes is `lmolj[j]` times the coefficient the
coupling index of `(m1, m2)` names, conjugated where the index is
negative (see [`addjosephsonterm!`](@ref)). So the contraction of stamp
`k`'s operating point contribution against an adjoint solution `z` and a
forward one `x` is

    sum_j sum_(m1,m2) lmolj[j] zb[j,m1] xb[j,m2] dcos_k[j, ami[m1,m2]],

with `zb` and `xb` the junction's branch fluxes in the two solutions and
`dcos_k` the directional derivative of the coefficients along the
stamp's operating point shift ([`cosdirectionalderivative!`](@ref)). Over
the places `g` of a junction's coefficients, the stored ones and then
their conjugates, the products of the branch fluxes are summed into one
row per pair of solutions, and the sum over the junctions and the places
is one product with the matrix `D` of `lmolj[j]*dcos_k[j, g]`, the
conjugates in the second half of each junction's places, a column per
stamp.

# Fields
- `D`: that matrix, `2*Nfreq*NLj` by stamp.
- `node1`, `sign1`, `node2`, `sign2`: the nodes of each junction's branch
    and the sign of each in its flux, node zero where it has one node.
- `placeptr`, `placem1`, `placem2`: the pairs of modes each place of a
    junction's coefficients couples, `placem1[p]` and `placem2[p]` for
    `p` in `placeptr[g]:(placeptr[g+1] - 1)`.
- `Nfreq`: the coefficients of one junction.
"""
struct OperatingPointShift
    D::Matrix{Complex{Float64}}
    node1::Vector{Int32}
    sign1::Vector{Float64}
    node2::Vector{Int32}
    sign2::Vector{Float64}
    placeptr::Vector{Int32}
    placem1::Vector{Int32}
    placem2::Vector{Int32}
    Nfreq::Int
end

"""
    SensitivityEntries

The derivative entries of the [`SensitivityStamp`](@ref)s of a sweep and
of their operating point contributions, as a device contracts them
([`plandevicesensitivity`](@ref)), built once a sweep by
[`sensitivityentries`](@ref).

The contraction of stamp `k` is `transpose(Z)*dA_k*X` over the forward
solutions `X` and the adjoint solutions `Z` (see
[`calcSsensitivity!`](@ref)), and `dA_k` is a sum of entries, each at a row
and a column of the system matrix, whose value at a mode frequency `wm`
follows from a coefficient and a kind: the coefficient as it stands for a
constant (the junction stamps and the operating point shift), and otherwise
the coefficient conjugated where `wm < 0`, times `wm^2` for a capacitance,
`im*wm` for a conductance and one for an inverse inductance. The signs of
[`sensitivitystampvalue`](@ref) are folded into the coefficients. An entry
of a scattering block parameter's stamp is staged: its value at each
system of a batch is the value of one contribution of the block
parameters' derivative system `derivatives`, which the device evaluates
per batch ([`DeviceBlockDerivatives`](@ref)).

An item is one row a stamp's entries reach, holding those entries; the
items of a stamp are consecutive, and stamp `k` holds the items
`stampitems[k]:(stampitems[k+1] - 1)`.

# Fields
- `rows`, `cols`: the rows of the adjoint solutions and of the forward
    solutions the entries read, sorted.
- `itemrow`: the position in `rows` of each item's row.
- `entryptr`: the entries of each item, `entryptr[j]:(entryptr[j+1] - 1)`.
- `entrycol`, `entrymode`, `entrykind`, `entrycoef`: of each entry, the
    position in `cols` of its column, the mode of its column, its kind (0 a
    constant, 1 a capacitance, 2 a conductance, 3 an inverse inductance, 4
    staged) and its coefficient.
- `entryvalue`: of each staged entry, the contribution of `derivatives`
    whose value it is, and zero for the others.
- `stampitems`: the first item of each stamp, and the end.
- `derivatives`: the derivative system of every block parameter, their
    contributions concatenated ([`mergederivativesystems`](@ref)), or
    `nothing`.
- `shift`: the [`OperatingPointShift`](@ref) of the stamps, contracted
    beside their entries, or `nothing`.
"""
struct SensitivityEntries
    rows::Vector{Int}
    cols::Vector{Int}
    itemrow::Vector{Int32}
    entryptr::Vector{Int32}
    entrycol::Vector{Int32}
    entrymode::Vector{Int32}
    entrykind::Vector{Int8}
    entrycoef::Vector{Complex{Float64}}
    entryvalue::Vector{Int32}
    stampitems::Vector{Int}
    derivatives::Union{Nothing,ScatteringStampSystem}
    shift::Union{Nothing,OperatingPointShift}
end

const SENSITIVITYCONSTANT = Int8(0)
const SENSITIVITYCAPACITANCE = Int8(1)
const SENSITIVITYCONDUCTANCE = Int8(2)
const SENSITIVITYINVERSEINDUCTANCE = Int8(3)
const SENSITIVITYSTAGED = Int8(4)

# the kind of the entries of a stamp and the sign folded into their
# coefficients, as `sensitivitystampvalue` evaluates them
function sensitivityentrykind(kind::Symbol)
    kind == :C && return SENSITIVITYCAPACITANCE, -1
    kind == :G && return SENSITIVITYCONDUCTANCE, -1
    kind == :invL && return SENSITIVITYINVERSEINDUCTANCE, -1
    kind == :Lj && return SENSITIVITYCONSTANT, 1
    throw(ArgumentError(lazy"a stamp of kind $(kind) is not contracted on a device."))
end

"""
    sensitivityentries(stamps, dAop, A::SparseMatrixCSC, Nmodes;
        blockentries = (), shift = nothing)

The [`SensitivityEntries`](@ref) of the sensitivity `stamps` of a sweep,
each with its operating point contribution `dAop[k]`, the values of a
matrix of the structure of the system matrix `A`, when `dAop` is not
empty. A stamp of kind `:P`, a port which owns no termination, has no
entries. The stamps of the scattering block parameters, of kind `:S`,
depend on the frequency through the blocks' data: their entries are
staged, one per contribution of each `(stamp, derivative system,
positions)` of `blockentries` (see [`linearizedsensitivity`](@ref)), at
the row and the column of its position in the stamp. `shift`, an
[`OperatingPointShift`](@ref) with a column per stamp, is contracted beside
the entries, in place of `dAop`.
"""
function sensitivityentries(stamps::AbstractVector{SensitivityStamp},
        dAop::AbstractVector, A::SparseMatrixCSC, Nmodes::Integer;
        blockentries = (), shift::Union{Nothing,OperatingPointShift} = nothing)
    isnothing(shift) || size(shift.D, 2) == length(stamps) || throw(
        DimensionMismatch("the shift of the operating point has one column per stamp."))
    isempty(dAop) || length(dAop) == length(stamps) || throw(
        DimensionMismatch("there must be one operating point contribution per stamp."))
    # (row, column, kind, coefficient) of each entry of each stamp
    erow, ecol, ekind, ecoef, estamp = Int[], Int[], Int8[],
        Complex{Float64}[], Int[]
    evalue = Int32[]
    colof = storedcolumns(A)
    rv = rowvals(A)
    # the staged entries of the block parameters, each the value of one
    # contribution of their concatenated derivative systems
    offset = 0
    for (k, _, position) in blockentries
        st = stamps[k]
        for c in eachindex(position)
            push!(erow, st.rows[position[c]]); push!(ecol, st.cols[position[c]])
            push!(ekind, SENSITIVITYSTAGED); push!(ecoef, one(Complex{Float64}))
            push!(estamp, k); push!(evalue, Int32(offset + c))
        end
        offset += length(position)
    end
    for (k, st) in enumerate(stamps)
        if st.kind != :P && st.kind != :S
            kind, sgn = sensitivityentrykind(st.kind)
            for t in eachindex(st.rows)
                v = st.vals[t]
                iszero(v) && continue
                push!(erow, st.rows[t]); push!(ecol, st.cols[t])
                push!(ekind, kind); push!(ecoef, sgn*v); push!(estamp, k)
                push!(evalue, Int32(0))
            end
        end
        isempty(dAop) && continue
        d = dAop[k]
        length(d) == nnz(A) || throw(DimensionMismatch(
            "an operating point contribution has a value per stored entry of the system matrix."))
        for p in eachindex(d)
            iszero(d[p]) && continue
            push!(erow, rv[p]); push!(ecol, colof[p])
            push!(ekind, SENSITIVITYCONSTANT); push!(ecoef, d[p])
            push!(estamp, k); push!(evalue, Int32(0))
        end
    end
    rows = sort!(unique(erow))
    cols = sort!(unique(ecol))
    # the entries by stamp and then by row, each run of one row an item,
    # sorted by one integer key, stably, as the pairs would sort
    nr = size(A, 1)
    order = sortperm([(estamp[e] - 1)*nr + erow[e] for e in eachindex(erow)])
    itemrow = Int32[]
    entryptr = Int32[]
    items = zeros(Int, length(stamps))
    for (q, e) in enumerate(order)
        if q == 1 || estamp[order[q-1]] != estamp[e] ||
                erow[order[q-1]] != erow[e]
            push!(entryptr, Int32(q))
            push!(itemrow, Int32(searchsortedfirst(rows, erow[e])))
            items[estamp[e]] += 1
        end
    end
    push!(entryptr, Int32(length(order) + 1))
    stampitems = cumsum(vcat(1, items))
    entrycol = Int32[searchsortedfirst(cols, ecol[e]) for e in order]
    entrymode = Int32[(ecol[e] - 1) % Nmodes + 1 for e in order]
    return SensitivityEntries(rows, cols, itemrow, entryptr, entrycol,
        entrymode, ekind[order], ecoef[order], evalue[order], stampitems,
        isempty(blockentries) ? nothing :
            mergederivativesystems([e[2] for e in blockentries]), shift)
end

"""
    mergederivativesystems(dsyss)

One stamp system of the derivative systems `dsyss` of the block
parameters ([`targetstampsystems`](@ref)), their blocks in turn and their
contributions concatenated in that order, each block its own definition,
which [`DeviceBlockDerivatives`](@ref) evaluates in one pass.
"""
function mergederivativesystems(dsyss::AbstractVector)
    d1 = first(dsyss)
    blocks = StampedScatteringBlock[]
    blockindex = Int32[]
    for d in dsyss
        append!(blockindex, d.blockindex .+ Int32(length(blocks)))
        append!(blocks, d.blocks)
    end
    cat(f) = reduce(vcat, (getfield(d, f) for d in dsyss))
    n = length(blockindex)
    return ScatteringStampSystem(blocks, d1.kcl, d1.pattern,
        cat(:patternindex), cat(:Aindex), blockindex, cat(:pindex),
        cat(:qindex), cat(:coeff), cat(:sign), cat(:modeindex),
        cat(:inmodeindex), zeros(Int32, n), Int[], Matrix{Int}[], d1.Nmodes,
        d1.scale, d1.iscale, collect(1:length(blocks)))
end

"""
    DeviceBlockDerivatives

The values of the staged entries of a sweep's sensitivity contraction
([`SensitivityEntries`](@ref)) for a batch of systems on a backend:
`values`, a contribution of the block parameters' derivative system
`ssys` per row and a system per column. Tabulated or constant derivatives
are evaluated by the kernel of the scattering blocks
([`DeviceProviders`](@ref), with `derivative`) and never touch the host;
a callable is an arbitrary Julia function, so its values are evaluated on
the host at every batch, the one host step, and sent.
"""
struct DeviceBlockDerivatives{M,P}
    ssys::ScatteringStampSystem
    providers::P
    values::M
    host::Matrix{Complex{Float64}}
    wmodes::Vector{Float64}
    wpumpmodes::Vector{Float64}
    work::ScatteringWorkspace
end

# the derivatives of `ssys` for batches of `nb` systems on `backend`
function DeviceBlockDerivatives(ssys::ScatteringStampSystem, nb::Integer,
        wpumpmodes, backend)
    n = length(ssys.Aindex)
    providers = plandeviceproviders(ssys, nb, backend, wpumpmodes, ssys.scale;
        derivative = true)
    return DeviceBlockDerivatives(ssys, providers,
        KernelAbstractions.allocate(backend, Complex{Float64}, n, nb),
        isnothing(providers) ? Matrix{Complex{Float64}}(undef, n, nb) :
            Matrix{Complex{Float64}}(undef, 0, 0),
        zeros(Float64, length(wpumpmodes)), collect(Float64, wpumpmodes),
        ScatteringWorkspace())
end

foreacharray(f, d::DeviceBlockDerivatives) =
    foreacharray(f, (d.providers, d.values))

# the values of the batch of the `k` frequencies of `w` from `lo`, a short
# batch repeating its last frequency, as the assembly does
function stageblockderivatives!(d::DeviceBlockDerivatives, w, lo::Integer,
        k::Integer)
    isnothing(d.providers) || return stagedeviceproviders!(d.values,
        d.providers, w, lo, k)
    for j in 1:size(d.host, 2)
        wi = w[lo + min(j, k) - 1]
        d.wmodes .= wi .+ d.wpumpmodes
        scatteringvalues!(view(d.host, :, j), d.ssys, d.wmodes, d.work;
            derivative = true)
    end
    copyto!(d.values, d.host)
    return d.values
end

"""
    DeviceSensitivityPlan

The [`SensitivityEntries`](@ref) of a sweep on a backend, with the scratch
of their contraction against a batch of `nb` systems
([`contractsensitivities!`](@ref)), the contractions of the batch
`out`, `nrhs` by `nrhs` by stamp by system, on the backend and in `host`.

The items of each stamp are summed in chunks, which never span two
stamps, `chunkitem[h]:(chunkitem[h+1] - 1)` the items of chunk `h` and
`stampchunk[k]:(stampchunk[k+1] - 1)` the chunks of stamp `k`, and the
chunks in groups, `groups`, of `(first chunk, chunks, first item, items)`,
whose intermediate products fit the plan's workspace. `derivatives` is
the [`DeviceBlockDerivatives`](@ref) of the staged entries, or `nothing`,
and `shift` the [`DeviceOperatingPointShift`](@ref) of the stamps, or
`nothing`.
"""
struct DeviceSensitivityPlan{VI,VK,VC,VR,M3,M4,D,M,S,B}
    rows::VI
    cols::VI
    itemrow::VI
    entryptr::VI
    entrycol::VI
    entrymode::VI
    entrykind::VK
    entrycoef::VC
    entryvalue::VI
    chunkitem::VI
    stampchunk::VI
    groups::Vector{NTuple{4,Int}}
    wpump::VR
    # the forward solutions at `cols` and the adjoint ones at `rows`, the
    # right-hand side fastest, dA_k X at a group's items, the chunks'
    # partial sums of a group, and the contractions
    xg::M3
    zg::M3
    y::M3
    partial::M4
    out::M4
    host::Array{Complex{Float64},4}
    derivatives::D
    # the staged values the kernel reads: those of `derivatives`, or a
    # placeholder where there are none
    staged::M
    shift::S
    nrhs::Int
    backend::B
end

"""
    DEVICESENSITIVITYWORKSPACE

The device memory, in bytes, the intermediate products of the sensitivity
contraction of a device sweep take at most ([`plandevicesensitivity`](@ref)),
which the sweep's batch leaves free for them ([`devicesolutions`](@ref)).
"""
const DEVICESENSITIVITYWORKSPACE = 2^28

"""
    sensitivitychunks(stampitems; chunk = 256, chunks = 64)

The chunks of the items of each stamp, `(chunkitem, stampchunk)` in the
form of [`DeviceSensitivityPlan`](@ref): at least `chunk` items a chunk,
and at most `chunks` chunks a stamp, so that a stamp which reaches the whole
circuit, as the operating point shift does, is summed by a bounded number
of partial sums.
"""
function sensitivitychunks(stampitems::AbstractVector{<:Integer};
        chunk::Integer = 256, chunks::Integer = 64)
    chunkitem = Int[1]
    stampchunk = Int[1]
    for k in 1:(length(stampitems) - 1)
        lo, hi = stampitems[k], stampitems[k+1]
        len = max(chunk, cld(hi - lo, chunks))
        at = lo
        while at < hi
            at = min(at + len, hi)
            push!(chunkitem, at)
        end
        push!(stampchunk, length(chunkitem))
    end
    return chunkitem, stampchunk
end

"""
    plandevicesensitivity(entries::SensitivityEntries, nrhs, nb, wpumpmodes,
        backend; workspace = DEVICESENSITIVITYWORKSPACE)

The [`DeviceSensitivityPlan`](@ref) of `entries` for batches of `nb`
systems with `nrhs` right-hand sides on `backend`: the chunks of
[`sensitivitychunks`](@ref), taken in groups whose products of the
derivatives with the forward solutions and whose partial sums take at most
`workspace` bytes, a group holding at least one chunk, beside the
contraction of the shift of the operating point
([`DeviceOperatingPointShift`](@ref)), whose arrays are taken from the
workspace first; a shift which the workspace cannot hold is refused.
"""
function plandevicesensitivity(entries::SensitivityEntries, nrhs::Integer,
        nb::Integer, wpumpmodes, backend;
        workspace::Integer = DEVICESENSITIVITYWORKSPACE)
    T = Complex{Float64}
    # the shift of the operating point is held within the workspace, and
    # the products of the entries take what it leaves
    held = isnothing(entries.shift) ? 0 :
        shiftbytes(entries.shift, nrhs, length(wpumpmodes))
    held <= workspace || throw(ArgumentError(lazy"the shift of the operating point in the sensitivities of this sweep takes $(held) bytes on the device, beyond the $(workspace) of the sensitivity workspace (DEVICESENSITIVITYWORKSPACE); sweep on the host (`backend = CPU()`)."))
    workspace -= held
    chunkitem, stampchunk = sensitivitychunks(entries.stampitems)
    nchunks = length(chunkitem) - 1
    # the groups of consecutive chunks which fit the workspace
    groups = NTuple{4,Int}[]
    itembytes = nrhs*nb*sizeof(T)
    chunkbytes = nrhs*nrhs*nb*sizeof(T)
    h = 1
    while h <= nchunks
        h1 = h
        while h1 < nchunks && (chunkitem[h1+2] - chunkitem[h])*itembytes +
                (h1 + 2 - h)*chunkbytes <= workspace
            h1 += 1
        end
        push!(groups, (h, h1 - h + 1, chunkitem[h], chunkitem[h1+1] - chunkitem[h]))
        h = h1 + 1
    end
    maxitems = maximum(g -> g[4], groups; init = 1)
    maxchunks = maximum(g -> g[2], groups; init = 1)
    nstamps = length(entries.stampitems) - 1
    d = x -> tobackend(backend, Vector{Int32}(x))
    alloc = (dims...) -> KernelAbstractions.allocate(backend, T, dims...)
    derivatives = isnothing(entries.derivatives) ? nothing :
        DeviceBlockDerivatives(entries.derivatives, nb, wpumpmodes, backend)
    return DeviceSensitivityPlan(d(entries.rows), d(entries.cols),
        d(entries.itemrow), d(entries.entryptr), d(entries.entrycol),
        d(entries.entrymode), tobackend(backend, copy(entries.entrykind)),
        tobackend(backend, copy(entries.entrycoef)), d(entries.entryvalue),
        d(chunkitem), d(stampchunk), groups,
        tobackend(backend, Vector{Float64}(wpumpmodes)),
        alloc(nrhs, max(length(entries.cols), 1), nb),
        alloc(nrhs, max(length(entries.rows), 1), nb),
        alloc(nrhs, maxitems, nb), alloc(nrhs, nrhs, maxchunks, nb),
        alloc(nrhs, nrhs, max(nstamps, 1), nb),
        zeros(T, nrhs, nrhs, nstamps, nb), derivatives,
        isnothing(derivatives) ? alloc(1, 1) : derivatives.values,
        isnothing(entries.shift) ? nothing :
            DeviceOperatingPointShift(entries.shift, nrhs,
                length(wpumpmodes), backend),
        Int(nrhs), backend)
end

# The device memory of the plan of `entries` per system of a batch, beyond
# its workspace: the gathered solutions, the contractions and the staged
# values.
sensitivitysystembytes(entries::SensitivityEntries, nrhs::Integer) =
    ((length(entries.rows) + length(entries.cols) +
        nrhs*(length(entries.stampitems) - 1))*nrhs +
        (isnothing(entries.derivatives) ? 0 :
            length(entries.derivatives.Aindex)))*sizeof(Complex{Float64})

foreacharray(f, p::DeviceSensitivityPlan) = foreacharray(f,
    (p.rows, p.cols, p.itemrow, p.entryptr, p.entrycol, p.entrymode,
        p.entrykind, p.entrycoef, p.entryvalue, p.chunkitem, p.stampchunk,
        p.wpump, p.xg, p.zg, p.y, p.partial, p.out, p.derivatives, p.staged,
        p.shift))

# one work item per (right-hand side, gathered row, system): the named rows
# of every solution, the right-hand side fastest
@kernel function gathertransposedkernel!(out, @Const(X), @Const(rows), nrows,
        nrhs)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        o = q % nrhs + 1
        r = (q ÷ nrhs) % nrows + 1
        b = q ÷ (nrhs*nrows) + 1
        out[o, r, b] = X[Int(rows[r]), o, b]
    end
end

# one work item per (right-hand side, item, system) of the items item0 ..
# item0 + nitems - 1: dA_k X on the item's row, the sum over its entries of
# the entry's value at its mode frequency times the forward solutions at
# its column; a staged entry's value is the batch's value of its
# contribution
@kernel function sensitivityrowskernel!(y, @Const(entryptr), @Const(entrycol),
        @Const(entrymode), @Const(entrykind), @Const(entrycoef),
        @Const(entryvalue), @Const(staged), @Const(wpump), @Const(ws),
        @Const(xg), item0, nitems, nrhs)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        i = q % nrhs + 1
        j = (q ÷ nrhs) % nitems + 1
        b = q ÷ (nrhs*nitems) + 1
        item = item0 + j - 1
        acc = zero(eltype(y))
        for e in Int(entryptr[item]):(Int(entryptr[item+1]) - 1)
            wm = ws[b] + wpump[Int(entrymode[e])]
            kind = entrykind[e]
            c = entrycoef[e]
            c = (kind != SENSITIVITYCONSTANT && kind != SENSITIVITYSTAGED &&
                wm < 0) ? conj(c) : c
            c = kind == SENSITIVITYCAPACITANCE ? (wm*wm)*c :
                kind == SENSITIVITYCONDUCTANCE ? (im*wm)*c :
                kind == SENSITIVITYSTAGED ? c*staged[Int(entryvalue[e]), b] : c
            acc += c*xg[i, Int(entrycol[e]), b]
        end
        y[i, j, b] = acc
    end
end

# one work item per (output, input, chunk, system) of the chunks chunk0 ..
# chunk0 + nchunks - 1: the chunk's sum over its items of the adjoint
# solution at the item's row times dA_k X there
@kernel function sensitivityreducekernel!(partial, @Const(chunkitem),
        @Const(itemrow), @Const(zg), @Const(y), item0, chunk0, nchunks, nrhs)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        o = q % nrhs + 1
        u = q ÷ nrhs
        i = u % nrhs + 1
        u = u ÷ nrhs
        h = u % nchunks + 1
        b = u ÷ nchunks + 1
        chunk = chunk0 + h - 1
        acc = zero(eltype(partial))
        for item in Int(chunkitem[chunk]):(Int(chunkitem[chunk+1]) - 1)
            acc += zg[o, Int(itemrow[item]), b]*y[i, item - item0 + 1, b]
        end
        partial[o, i, h, b] = acc
    end
end

# one work item per (output, input, stamp, system): the stamp's chunks
# among chunk0 .. chunk0 + nchunks - 1 added, in order, to its contraction
@kernel function sensitivitycombinekernel!(out, @Const(stampchunk),
        @Const(partial), chunk0, nchunks, nrhs, nstamps)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        o = q % nrhs + 1
        u = q ÷ nrhs
        i = u % nrhs + 1
        u = u ÷ nrhs
        k = u % nstamps + 1
        b = u ÷ nstamps + 1
        lo = max(Int(stampchunk[k]), chunk0)
        hi = min(Int(stampchunk[k+1]) - 1, chunk0 + nchunks - 1)
        if lo <= hi
            s = out[o, i, k, b]
            for h in lo:hi
                s += partial[o, i, h - chunk0 + 1, b]
            end
            out[o, i, k, b] = s
        end
    end
end

"""
    contractsensitivities!(p::DeviceSensitivityPlan, X, Z, ws, w, lo, k)

The contractions `transpose(Z)*dA_k*X` of every stamp of `p` against the
forward solutions `X` and the adjoint solutions `Z` of a batch of systems
at the signal frequencies `ws`, all on the backend, into `p.out`, and from
there into `p.host`, which [`contractedSsensitivity!`](@ref) reads in
place of contracting on the host. `X` and `Z` are `n` by `nrhs` by system,
and the solutions of the unscaled systems. The batch is the `k`
frequencies of `w` from `lo`, at which the values of the staged entries
are evaluated first ([`DeviceBlockDerivatives`](@ref)).
"""
function contractsensitivities!(p::DeviceSensitivityPlan, X, Z, ws, w,
        lo::Integer, k::Integer)
    backend = p.backend
    isnothing(p.derivatives) || stageblockderivatives!(p.derivatives, w, lo, k)
    nrhs = p.nrhs
    nb = size(p.out, 4)
    nstamps = size(p.host, 3)
    fill!(p.out, zero(eltype(p.out)))
    if !iszero(nstamps) && !isempty(p.groups)
        nc, nr = length(p.cols), length(p.rows)
        gathertransposedkernel!(backend, 64)(p.xg, X, p.cols, nc, nrhs;
            ndrange = nrhs*nc*nb)
        gathertransposedkernel!(backend, 64)(p.zg, Z, p.rows, nr, nrhs;
            ndrange = nrhs*nr*nb)
        for (chunk0, nchunks, item0, nitems) in p.groups
            sensitivityrowskernel!(backend, 64)(p.y, p.entryptr, p.entrycol,
                p.entrymode, p.entrykind, p.entrycoef, p.entryvalue, p.staged,
                p.wpump, ws, p.xg, item0, nitems, nrhs;
                ndrange = nrhs*nitems*nb)
            sensitivityreducekernel!(backend, 64)(p.partial, p.chunkitem,
                p.itemrow, p.zg, p.y, item0, chunk0, nchunks, nrhs;
                ndrange = nrhs*nrhs*nchunks*nb)
            sensitivitycombinekernel!(backend, 64)(p.out, p.stampchunk,
                p.partial, chunk0, nchunks, nrhs, nstamps;
                ndrange = nrhs*nrhs*nstamps*nb)
        end
    end
    isnothing(p.shift) || iszero(nstamps) ||
        contractshift!(p.out, p.shift, X, Z, backend)
    KernelAbstractions.synchronize(backend)
    iszero(nstamps) || copyto!(p.host, p.out)
    return p
end

# ---------------------------------------------------------------------------
# the shift of the pump operating point, contracted on the device
# ---------------------------------------------------------------------------

"""
    DEVICESHIFTCOLUMNS

The columns of the residual derivatives a device sweep's shift of the
operating point solves together ([`devicenodefluxsensitivity`](@ref)).
"""
const DEVICESHIFTCOLUMNS = 512

"""
    devicenodefluxsensitivity(op::HBOperatingPoint, dFr::AbstractMatrix,
        backend; columns = DEVICESHIFTCOLUMNS, backwardtol = sweepacceptance())

`dx/dr = -inv(J)*(dF/dr)` as [`calcnodefluxsensitivity`](@ref) solves it,
for a sweep on `backend`: [`sensitivityjacobian`](@ref) factorized once by
cuDSS on the device and the columns of `dFr` solved there `columns` at a
time, each block sent dense and its solutions brought back to the host,
where the shift of the operating point is formed
([`operatingpointshift`](@ref)). The pump Jacobian is the size of the
pump solve and has a right-hand side per component, so its solve grows
with the circuit, which is why it is the device's; refused without
CUDSS.jl, naming the host sweep.

The solves of each block are checked as a sweep's are: cuDSS's
device-side error information is read, and their backward error
measured on the device ([`backwarderrors!`](@ref)). A block above
`backwardtol` is solved again on cuDSS's factorization of `J` with
matching, refined, as a sweep's unresolved system is ([`SWEEPMATCHING`](@ref),
[`resolvematched!`](@ref)), made at the first block which needs it and
kept for the rest; a column whose backward error still exceeds
`backwardtol` has a shift of `NaN`, so that every sensitivity read from it
is `NaN`, and the sweep warns of them.
"""
function devicenodefluxsensitivity(op::HBOperatingPoint, dFr::AbstractMatrix,
        backend; columns::Integer = DEVICESHIFTCOLUMNS,
        backwardtol::Real = sweepacceptance())
    cudssloaded() || throw(ArgumentError("the shift of the operating point in the sensitivities of a device sweep solves the pump Jacobian with cuDSS, which needs CUDSS.jl: load it (`using CUDSS`), or sweep on the host (`backend = CPU()`)."))
    J = sensitivityjacobian(op)
    n = size(J, 1)
    ncol = size(dFr, 2)
    dx = zeros(Complex{Float64}, length(op.x), ncol)
    iszero(ncol) && return dx
    w = min(columns, ncol)
    F = factorize(CUDSSFactorization(), J)
    # the rows of `J`, its transpose's columns, on the device, which the
    # backward error reads, and cuDSS's factorization with matching reads
    # where it is made
    Jt = copy(transpose(J))
    rowptr = tobackend(backend, Vector{Int32}(SparseArrays.getcolptr(Jt)))
    colind = tobackend(backend, Vector{Int32}(rowvals(Jt)))
    nzval = tobackend(backend, reshape(nonzeros(Jt), :, 1))
    entry = Base.OneTo(nnz(Jt))
    matched = nothing
    unresolved = Tuple{Int,Float64}[]
    try
        B = KernelAbstractions.allocate(backend, Float64, n, w)
        X = KernelAbstractions.allocate(backend, Float64, n, w)
        B3, X3 = reshape(B, n, w, 1), reshape(X, n, w, 1)
        omega = KernelAbstractions.allocate(backend, Float64, n, 1)
        worst = KernelAbstractions.allocate(backend, Float64, 1)
        xnorm = KernelAbstractions.allocate(backend, Float64, w)
        blockerror() = only(rowbackwarderrors!(omega, worst, xnorm, nzval, rowptr,
            entry, colind, X3, B3, backend))
        Bh = zeros(Float64, n, w)
        Xh = zeros(Float64, n, w)
        L = isnothing(op.dc) ? nothing : op.dc.work.layout
        dxr = isnothing(L) ? nothing : zeros(Float64, L.rdim)
        for c0 in 1:w:ncol
            cols = c0:min(c0 + w - 1, ncol)
            k = length(cols)
            fill!(Bh, 0.0)
            Bh[:, 1:k] .= view(dFr, :, cols)
            copyto!(B, Bh)
            if isnothing(matched)
                matrixsolve!(X, F, B)
                checksolves(F)
            end
            if !isnothing(matched) || !(blockerror() <= backwardtol)
                if isnothing(matched)
                    matched = cudssmatched(rowptr, colind, nzval, X3, B3, (;))
                    _cudss_sweeprefactorize!(matched)
                end
                _cudss_sweepapply!(matched, X3, B3)
                _cudss_sweepcheck(matched)
                if !(blockerror() <= backwardtol)
                    # the columns which miss the tolerance, each measured
                    # alone
                    for j in 1:k
                        Xj = reshape(view(X, :, j), n, 1, 1)
                        Bj = reshape(view(B, :, j), n, 1, 1)
                        e = only(rowbackwarderrors!(omega, worst, xnorm, nzval,
                            rowptr, entry, colind, Xj, Bj, backend))
                        e <= backwardtol && continue
                        push!(unresolved, (cols[j], e))
                        fill!(Xj, NaN)
                    end
                end
            end
            copyto!(Xh, X)
            for (j, col) in enumerate(cols)
                xj = view(Xh, :, j)
                rmul!(xj, -1)
                if isnothing(L)
                    real_to_complex!(view(dx, :, col), xj, op.modelayout.isreal)
                else
                    # the canonical solution scattered back to the node
                    # fluxes, as on the host
                    scattercanonical!(dxr, xj, L)
                    real_to_complex!(view(dx, :, col), dxr,
                        op.modelayout.isreal)
                end
            end
        end
    finally
        _cudss_release!(F)
        isnothing(matched) || _cudss_release!(matched)
    end
    warnunresolvedshift(unresolved; backwardtol)
    return dx
end

# a warning naming the columns of the residual derivatives, the
# components and block parameters in the order of the sensitivities,
# whose shift of the operating point missed the backward error tolerance
# on cuDSS's factorization with matching (`devicenodefluxsensitivity`),
# the first `maxlisted` of them, and the largest backward error, when
# there are any: the sensitivities read from them are `NaN`
function warnunresolvedshift(unresolved::AbstractVector{<:Tuple{Integer,Real}};
        backwardtol::Real = sweepacceptance(), maxlisted::Integer = 10)
    isempty(unresolved) && return nothing
    cols = first.(unresolved)
    worst = maximum(last, unresolved)
    listed = join(string.(cols[1:min(end, maxlisted)]), ", ") *
        (length(cols) > maxlisted ? " and $(length(cols) - maxlisted) more" : "")
    @warn "The device sweep's shift of the operating point along $(length(cols)) of its sensitivity parameters (columns $(listed)) has a backward error above $(backwardtol), the largest $(worst), after the pump Jacobian was factorized again with matching; their sensitivities are NaN. A sweep on the host (backend = CPU()) solves the shift with KLU, which pivots across the whole matrix."
    return nothing
end

"""
    operatingpointshift(op::HBOperatingPoint, lsys, dx)

The [`OperatingPointShift`](@ref) of the operating point shifts `dx`, a
column per stamp, of the linearized system `lsys`. The directional
derivatives are taken on the host, on a system of the operating point's
own ([`pointsystem`](@ref)): a transform pair over the pump grid per
stamp, once a sweep, which the host does in less time than a device
launches it.
"""
function operatingpointshift(op::HBOperatingPoint, lsys, dx::AbstractMatrix)
    sys = pointsystem(op)
    js = lsys.complexjacobianplan.junctions
    Nfreq = js.nfreq
    branches = sys.Ljb.nzind
    NLj = length(branches)
    Nmodes = lsys.Nmodes
    lmolj = Vector{Float64}(js.lmolj)
    dcos = similar(sys.phimatrix)
    flat = reshape(dcos, Nfreq, NLj)
    D = zeros(Complex{Float64}, 2*Nfreq*NLj, size(dx, 2))
    for k in axes(dx, 2)
        cosdirectionalderivative!(dcos, sys,
            Vector{Complex{Float64}}(view(dx, :, k)))
        for j in 1:NLj, g in 1:Nfreq
            v = lmolj[j]*flat[g, j]
            D[(j - 1)*2*Nfreq + g, k] = v
            D[(j - 1)*2*Nfreq + Nfreq + g, k] = conj(v)
        end
    end
    node1 = zeros(Int32, NLj); sign1 = zeros(Float64, NLj)
    node2 = zeros(Int32, NLj); sign2 = zeros(Float64, NLj)
    for (j, b) in enumerate(branches)
        ns = js.nodesandsigns[b]
        length(ns) <= 2 || throw(ArgumentError("a junction's branch reaches at most two nodes."))
        if length(ns) >= 1
            node1[j] = ns[1][1]; sign1[j] = ns[1][2]
        end
        if length(ns) == 2
            node2[j] = ns[2][1]; sign2[j] = ns[2][2]
        end
    end
    # the pairs of modes of each place, the stored coefficients first and
    # their conjugates after
    place = Int[]; m1s = Int32[]; m2s = Int32[]
    for m2 in 1:Nmodes, m1 in 1:Nmodes
        ind = Int(pairindex(js.ami, m1, m2))
        ind == 0 && continue
        push!(place, ind > 0 ? ind : Nfreq - ind)
        push!(m1s, m1); push!(m2s, m2)
    end
    order = sortperm(place)
    counts = zeros(Int32, 2*Nfreq)
    for g in place
        counts[g] += 1
    end
    placeptr = cumsum(vcat(Int32(1), counts))
    return OperatingPointShift(D, node1, sign1, node2, sign2, placeptr,
        m1s[order], m2s[order], Nfreq)
end

# The device bytes of the contraction of the shift `s` against `nrhs`
# right-hand sides of `Nmodes` modes: the matrix `D` of the shift, the
# products of the branch fluxes of one system and the branch fluxes.
shiftbytes(s::OperatingPointShift, nrhs::Integer, Nmodes::Integer) =
    shiftbytes(size(s.D, 1), size(s.D, 2), length(s.node1), nrhs, Nmodes)
# the same from the sizes of the shift: the `rows` and `components` of its
# `D` and its junctions `NLj`
shiftbytes(rows::Integer, components::Integer, NLj::Integer, nrhs::Integer,
    Nmodes::Integer) = sizeof(Complex{Float64})*(rows*(components + nrhs^2) +
        2*nrhs*Nmodes*NLj)

"""
    DeviceOperatingPointShift

An [`OperatingPointShift`](@ref) on a backend, with the branch fluxes of
the solutions of one system and their products, `PQ`, a row per pair of
an adjoint and a forward solution and a column per place of each
junction, which [`contractshift!`](@ref) multiplies by `D` into the
contractions, one system of a batch at a time.
"""
struct DeviceOperatingPointShift{M,VI,VR,A3}
    D::M
    node1::VI
    sign1::VR
    node2::VI
    sign2::VR
    placeptr::VI
    placem1::VI
    placem2::VI
    xb::A3
    zb::A3
    PQ::M
    Nfreq::Int
    Nmodes::Int
end

function DeviceOperatingPointShift(s::OperatingPointShift, nrhs::Integer,
        Nmodes::Integer, backend)
    T = Complex{Float64}
    NLj = length(s.node1)
    places = 2*s.Nfreq*NLj
    d = x -> tobackend(backend, x)
    alloc = (dims...) -> KernelAbstractions.allocate(backend, T, dims...)
    return DeviceOperatingPointShift(d(s.D), d(s.node1), d(s.sign1),
        d(s.node2), d(s.sign2), d(s.placeptr), d(s.placem1), d(s.placem2),
        alloc(nrhs, Nmodes, NLj), alloc(nrhs, Nmodes, NLj),
        alloc(nrhs^2, places), s.Nfreq, Int(Nmodes))
end

foreacharray(f, s::DeviceOperatingPointShift) = foreacharray(f,
    (s.D, s.node1, s.sign1, s.node2, s.sign2, s.placeptr, s.placem1,
        s.placem2, s.xb, s.zb, s.PQ))

# one work item per (solution, mode, junction): the junction's branch flux
# in solution `i` of system `b`
@kernel function junctionfluxkernel!(out, @Const(X), b, @Const(node1),
        @Const(sign1), @Const(node2), @Const(sign2), Nmodes, nrhs)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        i = q % nrhs + 1
        m = (q ÷ nrhs) % Nmodes + 1
        j = q ÷ (nrhs*Nmodes) + 1
        acc = zero(eltype(out))
        n1 = Int(node1[j]); n2 = Int(node2[j])
        n1 > 0 && (acc += sign1[j]*X[(n1 - 1)*Nmodes + m, i, b])
        n2 > 0 && (acc += sign2[j]*X[(n2 - 1)*Nmodes + m, i, b])
        out[i, m, j] = acc
    end
end

# one work item per (adjoint solution, forward solution, place of a
# junction): the sum over the pairs of modes of the place of the products of
# the junction's branch fluxes in the two
@kernel function placeproductkernel!(PQ, @Const(zb), @Const(xb),
        @Const(placeptr), @Const(placem1), @Const(placem2), nrhs, nplaces)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        o = q % nrhs + 1
        i = (q ÷ nrhs) % nrhs + 1
        r = q ÷ (nrhs*nrhs)
        g = r % nplaces + 1
        j = r ÷ nplaces + 1
        acc = zero(eltype(PQ))
        for p in Int(placeptr[g]):(Int(placeptr[g+1]) - 1)
            acc += zb[o, Int(placem1[p]), j]*xb[i, Int(placem2[p]), j]
        end
        PQ[(i - 1)*nrhs + o, r + 1] = acc
    end
end

"""
    contractshift!(out, s::DeviceOperatingPointShift, X, Z, backend)

Add the contraction of each stamp's operating point contribution against
the forward solutions `X` and the adjoint solutions `Z` of a batch of
systems into its contraction in `out`, `nrhs` by `nrhs` by stamp by
system, all on the backend (see [`OperatingPointShift`](@ref)).
"""
function contractshift!(out, s::DeviceOperatingPointShift, X, Z, backend)
    nrhs = size(out, 1)
    nstamps = size(out, 3)
    nplaces = 2*s.Nfreq
    for b in axes(out, 4)
        junctionfluxkernel!(backend, 64)(s.xb, X, b, s.node1, s.sign1,
            s.node2, s.sign2, s.Nmodes, nrhs; ndrange = length(s.xb))
        junctionfluxkernel!(backend, 64)(s.zb, Z, b, s.node1, s.sign1,
            s.node2, s.sign2, s.Nmodes, nrhs; ndrange = length(s.zb))
        placeproductkernel!(backend, 64)(s.PQ, s.zb, s.xb, s.placeptr,
            s.placem1, s.placem2, nrhs, nplaces; ndrange = length(s.PQ))
        # the scalars in the matrices' type: cuBLAS reads them as such
        mul!(reshape(view(out, :, :, :, b), nrhs^2, nstamps), s.PQ, s.D,
            one(eltype(out)), one(eltype(out)))
    end
    return out
end
