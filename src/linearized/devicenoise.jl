# The noise scattering parameters, covariance, quantum efficiency and
# commutation relations formed on the backend from the adjoint solutions of
# a device sweep.

# ---------------------------------------------------------------------------
# the noise scattering parameters on the backend
# ---------------------------------------------------------------------------

# the linear index of entry `(r, k)` of frequency `f` of a batch of
# matrices, `A[:, :, f]`, which a matrix holds for one frequency
@inline batchindex(A, r, k, f) =
    r + (k - 1)*size(A, 1) + (f - 1)*size(A, 1)*size(A, 2)

"""
    noiseoutputwavekernel!

The output power waves at the noise ports, from the adjoint solutions of a
batch of frequencies, one work item per (noise port, mode, right hand side,
frequency).

This is [`calcoutputwaves!`](@ref) with no source current, as the host reads
the noise ports; the input waves it is divided by come from the source terms
alone and are applied on the host. `values` holds the value of each noise
port at each mode, a column per port, for each frequency `vstride` apart
(zero when no value depends on the frequency); `wmodes` the mode
frequencies, a column per frequency.
"""
@kernel function noiseoutputwavekernel!(out, @Const(phin), @Const(node1),
        @Const(node2), @Const(values), vstride, @Const(codes),
        @Const(wmodes), Nmodes, Nnoise, nrhs)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        j = q % Nmodes + 1
        i = (q ÷ Nmodes) % Nnoise + 1
        k = (q ÷ (Nmodes*Nnoise)) % nrhs + 1
        f = q ÷ (Nmodes*Nnoise*nrhs) + 1
        w = wmodes[(f - 1)*Nmodes + j]
        c = values[(f - 1)*vstride + (i - 1)*Nmodes + j]
        z = impedance(c, codes[i], w)
        k1 = Int(node1[i]); k2 = Int(node2[i])
        v = if k1 == 1
            -phin[batchindex(phin, (k2-2)*Nmodes+j, k, f)]
        elseif k2 == 1
            phin[batchindex(phin, (k1-2)*Nmodes+j, k, f)]
        else
            phin[batchindex(phin, (k1-2)*Nmodes+j, k, f)] -
                phin[batchindex(phin, (k2-2)*Nmodes+j, k, f)]
        end
        v *= im*w
        # no source current at a noise port, so the whole port current is the
        # one the port voltage drives through the port impedance
        out[batchindex(out, (i-1)*Nmodes+j, k, f)] =
            noisewavescale(z, w, openbranch(c, codes[i]))*v
    end
end

# Of each row of the noise scattering matrix at each frequency of a batch,
# `msigns` the sign of its mode frequency, which the adjoint route signs
# the row by, and `cmsigns` its weight in the commutation relations: the
# sign of its mode frequency, reversed for the row of a noise port whose
# impedance has a negative real part at that mode, an active element,
# whose channel emits the conjugate of a mode, when `active`, and for the
# row of a block channel of sign kind `blocksigns[c]`, read when
# `byblock`, that sign times the sign of the mode, or the fixed sign of a
# pumped block's kinds `2` and `-2` (see `noiserowkinds!` and
# `noisereduction!`). One work item per (row, frequency).
@kernel function rowsignkernel!(msigns, cmsigns, @Const(values), vstride,
        @Const(codes), @Const(wmodes), Nmodes, nrows, lumpedrows,
        active::Bool, byblock::Bool, @Const(blocksigns))
    gid = @index(Global)
    @inbounds begin
        r = (gid - 1) % nrows + 1
        f = (gid - 1) ÷ nrows + 1
        m = (r - 1) % Nmodes + 1
        w = wmodes[(f - 1)*Nmodes + m]
        s = sign(w)
        msigns[gid] = s
        if r <= lumpedrows
            i = (r - 1) ÷ Nmodes + 1
            active && real(impedance(values[(f - 1)*vstride +
                (i - 1)*Nmodes + m], codes[i], w)) < 0 && (s = -s)
        elseif byblock
            cs = blocksigns[(r - lumpedrows - 1) ÷ Nmodes + 1]
            s = abs(cs) == 2 ? cs/2 : s*cs
        end
        cmsigns[gid] = s
    end
end

# The covariance the channels add at each frequency of a batch before the
# columns are scaled, `C[a, b, f] = sum_c out[c, a, f] weighted[c, b, f]`,
# one work item per (a, b, frequency).
@kernel function batchedgramkernel!(C, @Const(out), @Const(weighted), nrows,
        nrhs)
    gid = @index(Global)
    @inbounds begin
        a = (gid - 1) % nrhs + 1
        b = ((gid - 1) ÷ nrhs) % nrhs + 1
        f = (gid - 1) ÷ (nrhs*nrhs) + 1
        acc = zero(eltype(C))
        for c in 1:nrows
            acc += out[batchindex(out, c, a, f)]*
                weighted[batchindex(weighted, c, b, f)]
        end
        C[gid] = acc
    end
end


"""
    DeviceNoisePlan

The noise ports of a circuit, on a backend, for
[`noiseoutputwavekernel!`](@ref): their nodes, impedance codes, and the
value of each at each mode, a column per port. A port whose component value
depends on the frequency is the row of its function in the linearized
system's table of their values (a `TableRow`): the ports
`tableports`, of the rows `tablerows`, whose columns of `valueshost` each
signal frequency fills from the table and sends. `active` says whether a
port can be active at some mode, whose rows the commutation relations then
weight by its impedance there (see `mayactive`).
"""
struct DeviceNoisePlan{VI,VC,VZ,B}
    node1::VI
    node2::VI
    values::VC
    codes::VZ
    nmodes::Int
    nnoise::Int
    backend::B
    tableports::Vector{Int}
    tablerows::Vector{Int}
    valueshost::Matrix{Complex{Float64}}
    active::Bool
end

# the arrays a noise plan holds on the backend
foreacharray(f, p::DeviceNoisePlan) =
    foreacharray(f, (p.node1, p.node2, p.values, p.codes))

"""
    plandevicenoise(nodeindices, componenttypes, noiseportimpedanceindices,
        noiseportimpedances, Nmodes, backend)

Build a [`DeviceNoisePlan`](@ref) for the noise ports of a circuit, whose
values `noiseportimpedances` are numbers or, where they depend on the
frequency, rows of the linearized system's table of their functions'
values.
"""
function plandevicenoise(nodeindices, componenttypes,
    noiseportimpedanceindices, noiseportimpedances, Nmodes::Integer, backend)

    nn = length(noiseportimpedanceindices)
    node1 = Int[nodeindices[1, p] for p in noiseportimpedanceindices]
    node2 = Int[nodeindices[2, p] for p in noiseportimpedanceindices]
    codes = Int32[impedancecode(componenttypes[p])
        for p in noiseportimpedanceindices]
    # a constant value at every mode; one which depends on the frequency is
    # filled for each signal frequency of a batch
    valueshost = zeros(Complex{Float64}, Nmodes, nn)
    tableports, tablerows = Int[], Int[]
    for (i, z) in enumerate(noiseportimpedances)
        if z isa TableRow
            push!(tableports, i)
            push!(tablerows, z.k)
        else
            valueshost[:, i] .= convert(Complex{Float64}, z)
        end
    end
    return DeviceNoisePlan(tobackend(backend, node1),
        tobackend(backend, node2), tobackend(backend, copy(valueshost)),
        tobackend(backend, codes), Int(Nmodes), nn, backend, tableports,
        tablerows, valueshost, mayactive(noiseportimpedanceindices,
            noiseportimpedances, componenttypes))
end

"""
    devicenoise(plan::DeviceNoisePlan, blockplan, providers, nb, nrhs,
        wpumpmodes, w, keepmatrix, covariance, temperatures;
        workspace = nothing)

The noise scattering parameters of a device sweep, formed and reduced on
the backend a batch of up to `nb` frequencies at a time from the adjoint
solutions of the batch: every kernel runs once a batch over its
frequencies, and the reductions come back in one transfer, so the cost
that does not grow with the circuit is paid once a batch rather than at
each frequency.

`temperatures` is one temperature per noise channel; the state of each
channel, its symmetrized noise `nbar + 1/2`, weighs its waves where they
are reduced, so nothing downstream of this knows about temperature.

`blockplan` is the [`DeviceBlockNoisePlan`](@ref) of the dissipative
scattering blocks, evaluated through the same [`DeviceProviders`](@ref)
`providers` the stamps are, or their [`DeviceStagedBlockNoise`](@ref),
formed from the data the host evaluates at each frequency of the batch and
sends in one transfer, or `nothing` when there are none; their channels
follow the noise ports of the lumped components in the rows, as they do on
the host.

Returns a named tuple of two callbacks. `prepare!(lo, hi, X, tableof)`
forms the batch of frequencies `lo:hi` from their adjoint solutions `X`,
the solution of frequency `i` at `X[:, :, i - lo + 1]`, with `tableof(i)`
the table of the values of the frequency dependent functions at the modes
of frequency `i` (see `providertable`), from which the values of the noise
ports which depend on the frequency are read. `noise`, in the form
[`hblinsolve_inner!`](@ref) takes as `presolvednoise`, is called with a
frequency index of the prepared batch, its input waves, the destination
for the noise scattering matrix and that for the noise covariance or
`nothing`, and returns the [`NoiseReduction`](@ref) the quantum efficiency
and the commutation relations read. The covariance is formed when
`covariance` says it is read.

`workspace`, a vector or `nothing`, receives the arrays the callbacks hold
on the backend, for the caller to give back when the sweep ends
([`releasearray!`](@ref)).

The adjoint solution never leaves the backend, and neither does the noise
scattering matrix unless `keepmatrix`: on a line with loss spread along it
that matrix has a row per noise port mode and is the largest thing in the
sweep, while what is read of it is one number per port mode.

`Snoise` is each column of the noise output waves divided by the input wave
of its port mode, with the sign the adjoint route owes it (see
[`adjointnoisesigns!`](@ref)). The scale of a column is the same for every
row, so the backend reduces the unscaled waves and the host, where the
input waves are, scales the reductions, the covariance and the matrix.
"""
function devicenoise(plan::DeviceNoisePlan, blockplan, providers,
    nb::Integer, nrhs::Integer, wpumpmodes, w, keepmatrix::Bool,
    covariance::Bool, temperatures::AbstractVector; workspace = nothing)

    backend = plan.backend
    T = Complex{Float64}
    Nmodes = plan.nmodes
    lumpedrows = plan.nnoise*Nmodes
    nrows = lumpedrows +
        (isnothing(blockplan) ? 0 : blockplan.nchannels*Nmodes)
    # each array on the backend goes to the workspace as it is allocated,
    # so that the caller gives back the ones made before a failure
    held(x) = (isnothing(workspace) || push!(workspace, x); x)
    onbackend(S, dims...) =
        held(KernelAbstractions.allocate(backend, S, dims...))
    # the noise output waves of each frequency of the batch, signed by the
    # adjoint route, and the squares the two reductions sum
    out = onbackend(T, nrows, nrhs, nb)
    absq = onbackend(Float64, nrows, nrhs, nb)
    # of each row at each frequency, the sign of its mode and its weight in
    # the commutation relations, shaped to broadcast against the waves: a
    # reshaped array on a device holds its parent's memory until it is
    # collected, past the parent's release at the end of the sweep
    msigns = onbackend(Float64, nrows, 1, nb)
    cmsigns = onbackend(Float64, nrows, 1, nb)
    blocksigns = something(channelsigns(blockplan), msigns)
    byblock = blocksigns !== msigns
    # the two reductions go through the backend's own `sum!`, a tree over
    # the noise index; summing each column in one work item would be a
    # dozen threads each walking every noise port in turn
    symmetrizedd = onbackend(Float64, 1, nrhs, nb)
    signedd = onbackend(Float64, 1, nrhs, nb)
    symmetrizedh = zeros(Float64, nrhs, nb)
    signedh = zeros(Float64, nrhs, nb)
    wmodesh = zeros(Float64, Nmodes, nb)
    wmodesd = onbackend(Float64, Nmodes, nb)
    symmetrized = zeros(Float64, nrhs)
    signed = zeros(Float64, nrhs)
    reduction = NoiseReduction(symmetrized, signed)
    colscale = zeros(T, nrhs)
    # The symmetrized noise of each channel mode, when any channel is warm;
    # the vacuum's is 1/2 for every channel. It depends on the mode
    # frequencies, so it is built for each frequency of the batch and sent;
    # one entry per channel mode, which is small beside the waves. It enters
    # the sum the quantum efficiency reads and not the one the commutation
    # relations read, which do not depend on the state of a channel.
    warm = !all(iszero, temperatures)
    channelnoisehost = zeros(Float64, warm ? nrows : 0, warm ? nb : 0)
    channelnoised = onbackend(Float64, warm ? nrows : 0, 1, warm ? nb : 0)
    # the added noise covariance, when it is read, is formed here rather
    # than by bringing the noise scattering matrix home: one product of the
    # matrix with itself per frequency, which comes back as a port mode
    # square
    Cwork = onbackend(T, covariance ? nrows : 0, nrhs, covariance ? nb : 0)
    Cdev = onbackend(T, nrhs, nrhs, covariance ? nb : 0)
    Chost = Array{T,3}(undef, nrhs, nrhs, covariance ? nb : 0)
    # the host copy of the noise scattering matrices, when they are kept
    Snoisehost = Array{T,3}(undef, keepmatrix ? nrows : 0, nrhs,
        keepmatrix ? nb : 0)
    # the values of the noise ports at each mode: the plan's, or, when a
    # port's depends on the frequency, those of each frequency of the batch
    tableports = plan.tableports
    valueshost = isempty(tableports) ? plan.valueshost :
        repeat(plan.valueshost, 1, 1, nb)
    values = isempty(tableports) ? plan.values :
        held(tobackend(backend, copy(valueshost)))
    vstride = isempty(tableports) ? 0 : Nmodes*plan.nnoise
    buffers = blocknoisebuffers(blockplan, nb, onbackend)
    # the first frequency of the prepared batch
    batchlo = Ref(0)

    prepare! = function(lo, hi, X, tableof)
        nf = hi - lo + 1
        @inbounds for f in 1:nf, m in 1:Nmodes
            wmodesh[m, f] = w[lo + f - 1] + wpumpmodes[m]
        end
        copyto!(wmodesd, wmodesh)
        if !isempty(tableports)
            for f in 1:nf
                table = tableof(lo + f - 1)
                @inbounds for (p, k) in zip(tableports, plan.tablerows),
                        m in 1:Nmodes
                    valueshost[m, p, f] = table[k, m]
                end
            end
            copyto!(values, valueshost)
        end
        if lumpedrows > 0
            noiseoutputwavekernel!(backend, 64)(out, X, plan.node1,
                plan.node2, values, vstride, plan.codes, wmodesd, Nmodes,
                plan.nnoise, nrhs; ndrange = lumpedrows*nrhs*nf)
        end
        isnothing(blockplan) || blocknoisewaves!(out, blockplan, buffers,
            providers, X, wmodesh, wmodesd, Nmodes, lumpedrows, nrhs, nf,
            backend)
        rowsignkernel!(backend, 64)(msigns, cmsigns, values, vstride,
            plan.codes, wmodesd, Nmodes, nrows, lumpedrows, plan.active,
            byblock, blocksigns; ndrange = nrows*nf)
        KernelAbstractions.synchronize(backend)
        out .*= msigns
        # the same two passes and two reductions as in the vacuum, with the
        # state of the channels folded into the one the quantum efficiency
        # reads
        if warm
            for f in 1:nf
                thermalnoise!(view(channelnoisehost, :, f), temperatures,
                    view(wmodesh, :, f), Nmodes)
            end
            copyto!(channelnoised, channelnoisehost)
            absq .= abs2.(out) .* channelnoised
        else
            absq .= abs2.(out) ./ 2
        end
        sum!(symmetrizedd, absq)
        absq .= abs2.(out) .* cmsigns
        sum!(signedd, absq)
        if covariance
            # C[a,b] = sum_c channelnoise[c] Snoise[c,a] conj(Snoise[c,b])
            if warm
                Cwork .= channelnoised .* conj.(out)
            else
                Cwork .= conj.(out) ./ 2
            end
            batchedgramkernel!(backend, 64)(Cdev, out, Cwork, nrows, nrhs;
                ndrange = nrhs*nrhs*nf)
        end
        KernelAbstractions.synchronize(backend)
        copyto!(symmetrizedh, symmetrizedd)
        copyto!(signedh, signedd)
        covariance && copyto!(Chost, Cdev)
        keepmatrix && copyto!(Snoisehost, out)
        batchlo[] = lo
        return nothing
    end

    noise = function(i, inputwave, Snoiseview, Cnoiseview = nothing,
            table = nothing)
        f = i - batchlo[] + 1
        @inbounds for k in 1:nrhs
            colscale[k] = sign(wmodesh[(k - 1) % Nmodes + 1, f])/inputwave[k]
            a = abs2(colscale[k])
            symmetrized[k] = a*symmetrizedh[k, f]
            signed[k] = a*signedh[k, f]
        end
        if keepmatrix && !isempty(Snoiseview)
            @inbounds for k in 1:nrhs, c in 1:nrows
                Snoiseview[c, k] = Snoisehost[c, k, f]*colscale[k]
            end
        end
        if !isnothing(Cnoiseview)
            @inbounds for b in 1:nrhs, a in 1:nrhs
                Cnoiseview[a, b] = colscale[a]*conj(colscale[b])*
                    Chost[a, b, f]
            end
        end
        return reduction
    end
    return (prepare! = prepare!, noise = noise)
end

# The noise of the batch `lo:hi` of the device sweep `solutions` formed on
# the device by `batch.prepare!`, from the adjoint solutions and the
# frequency dependent values `table` of each frequency; nothing where there
# is no batch. The host method does nothing: the host sweep forms no device
# noise, and its inference, which the image keeps, never reaches the kernel
# launches.
preparenoisebatch!(::CPU, batch, lo, hi, solutions, table) = nothing
function preparenoisebatch!(backend, batch, lo, hi, solutions, table)
    isnothing(batch) && return nothing
    batch.prepare!(lo, hi, solutions.adj.X,
        i -> stagedtable!(table, solutions, i))
    return nothing
end

"""
    blocknoisefactorkernel!

The factor `L` of the commutator `I - S S'` of the noise wave of each
dissipative scattering block definition at each mode frequency of each
frequency of a batch, one work item per (definition, mode, frequency), the
factors of each frequency `fstride` apart, from tabulated or constant
scattering data. The
entries of `factorentries` are the first instances of the definitions,
whose factors the other instances read.

The factorization is [`psdcholesky!`](@ref), which the host path runs too, so
the two agree on the channels themselves and not only on the sums over them.
Its covariance is built from `2 n^3` interpolations rather than caching the
`n^2` scattering parameters, because a work item has nowhere to cache them
and a block has few ports.
"""
@kernel function blocknoisefactorkernel!(L, @Const(factorentries),
        @Const(blockindex), @Const(factoroff), @Const(nports),
        @Const(freqoff), @Const(nfreq), @Const(freqs), @Const(valoff),
        @Const(vals), @Const(curv), @Const(slopeoff), @Const(eslopes),
        @Const(conjsym), @Const(zeroout), @Const(atols), @Const(wmodes), Nmodes,
        nfactors, fstride)
    gid = @index(Global)
    @inbounds begin
        g = gid - 1
        m = g % Nmodes + 1
        e = Int(factorentries[(g ÷ Nmodes) % nfactors + 1])
        f = g ÷ (Nmodes*nfactors) + 1
        bi = Int(blockindex[e])
        n = Int(nports[bi])
        zo = zeroout[bi] != 0
        fo = Int(freqoff[bi]); nf = Int(nfreq[bi]); vo = Int(valoff[bi])
        so = Int(slopeoff[bi])
        entry = (p, l, w) -> tableentry(freqs, vals, curv, eslopes, fo, nf,
            vo, so, n, p, l, w, zo)
        blocknoisefactor!(L, (f - 1)*fstride + Int(factoroff[e]) +
            (m-1)*n*n, n, wmodes[(f - 1)*Nmodes + m], conjsym[bi] != 0, entry,
            atols[e])
    end
end

# The factor, at `off` in `L`, of the commutator `I - S S'` of the noise
# wave of an `n` port block at the mode frequency `wm`, nonzero in a sweep,
# from its scattering entries `entry(p, q, w)`, which the kernel above reads
# from the block's table. A block which states its data at positive
# frequencies only (`isconj`) is read at `abs(wm)` and conjugated at a
# negative one. A commutator the block's `atol` admitted below zero is
# factored as the matrix it was admitted on (see `passivenoisefactor!`).
@inline function blocknoisefactor!(L, off, n, wm, isconj::Bool, entry::F, atol) where {F}
    T = eltype(L)
    wq = isconj ? abs(wm) : wm
    neg = isconj && wm < 0
    for pass in 1:2
        @inbounds for c in 1:n
            for p in c:n
                acc = p == c ? one(T) : zero(T)
                for l in 1:n
                    spl = entry(p, l, wq)
                    scl = entry(c, l, wq)
                    if neg
                        spl = conj(spl); scl = conj(scl)
                    end
                    acc -= spl*conj(scl)
                end
                L[off + (c-1)*n + p] = acc
            end
        end
        psdcholesky!(L, off, n, pass == 1 ? zero(atol) : admittedshift(atol, n)) && break
    end
    return nothing
end

"""
    blocknoisecontractkernel!

The noise output waves of the scattering block channels at each frequency
of a batch, one work item per (channel, mode, right hand side,
frequency), the factors of each frequency `fstride` apart.

The noise a block adds is a source in its auxiliary port current rows, so by
the adjoint identity its contribution at an output port is that source
contracted against those same rows of the adjoint solution:
`sqrt(abs(w)) sum_p L[p,c] i[p]`. Nothing else of the solution is read, which
is why the adjoint solutions of a circuit with dissipative blocks need not
come back from the backend at all.
"""
@kernel function blocknoisecontractkernel!(out, @Const(phin), @Const(L),
        @Const(blockindex), @Const(factoroff), @Const(auxbase),
        @Const(nports), @Const(channelentry), @Const(channellocal),
        @Const(wmodes), Nmodes, nchannels, rowoffset, nrhs, fstride)
    gid = @index(Global)
    @inbounds begin
        g = gid - 1
        m = g % Nmodes + 1
        ch = (g ÷ Nmodes) % nchannels + 1
        k = (g ÷ (Nmodes*nchannels)) % nrhs + 1
        f = g ÷ (Nmodes*nchannels*nrhs) + 1
        e = Int(channelentry[ch]); c = Int(channellocal[ch])
        bi = Int(blockindex[e])
        n = Int(nports[bi])
        off = (f - 1)*fstride + Int(factoroff[e]) + (m-1)*n*n
        ab = Int(auxbase[e])
        acc = zero(eltype(out))
        for p in 1:n
            acc += L[off + (c-1)*n + p]*
                phin[batchindex(phin, ab + (p-1)*Nmodes + m, k, f)]
        end
        out[batchindex(out, rowoffset + (ch-1)*Nmodes + m, k, f)] =
            sqrt(abs(wmodes[(f - 1)*Nmodes + m]))*acc
    end
end

"""
    DeviceBlockNoisePlan

The noise channels of the dissipative scattering blocks, on a backend.

Where the host path reads the auxiliary port current rows of an adjoint
solution it has brought back, this describes the same channels as flat
tables, so [`blocknoisefactorkernel!`](@ref) and
[`blocknoisecontractkernel!`](@ref) can form them where the solution already
is. The scattering data itself comes from the [`DeviceProviders`](@ref) the
stamps are evaluated through, so this holds only what those do not: which
block each entry is, where its auxiliary rows and its factor live, which
entry each channel belongs to, which entries form the factors: the
instances of one definition share its factors, formed at its first, and
the `atol` of each entry's block, which its factor is admitted to. The
factors of one frequency take `factorlength` values, which
[`devicenoise`](@ref) holds for each frequency of a batch.
"""
struct DeviceBlockNoisePlan{VI,VR}
    blockindex::VI
    factoroff::VI
    auxbase::VI
    channelentry::VI
    channellocal::VI
    factorentries::VI
    atols::VR
    factorlength::Int
    nfactors::Int
    nchannels::Int
end

# the arrays a block noise plan holds on the backend
foreacharray(f, bp::DeviceBlockNoisePlan) = foreacharray(f,
    (bp.blockindex, bp.factoroff, bp.auxbase, bp.channelentry,
        bp.channellocal, bp.factorentries, bp.atols))

"""
    plandeviceblocknoise(ssys, noiseplan, Nmodes, backend)

Build a [`DeviceBlockNoisePlan`](@ref) from a
[`ScatteringNoisePlan`](@ref), or `nothing` when there is none.
"""
plandeviceblocknoise(ssys, ::Nothing, Nmodes, backend) = nothing
function plandeviceblocknoise(ssys, noiseplan::ScatteringNoisePlan,
    Nmodes::Integer, backend)

    ne = length(noiseplan.blockindices)
    # the kernels form the channels of a block's loss and not the two
    # kinds of a block which states its noise, whose circuit stays on
    # the host
    all(e -> noiseplan.channelcounts[e] ==
        ssys.blocks[noiseplan.blockindices[e]].block.nports, 1:ne) ||
        throw(ArgumentError("a block which states its noise with a NoiseCovariance has channels of two kinds, which `plandevicestagedblocknoise` plans."))
    blockindex = Int32[bi for bi in noiseplan.blockindices]
    auxbase = Int32[ssys.blocks[bi].auxbase for bi in noiseplan.blockindices]
    factoroff = Vector{Int32}(undef, ne)
    channelentry = Vector{Int32}(undef, noiseplan.Nchannels)
    channellocal = Vector{Int32}(undef, noiseplan.Nchannels)
    # the entry which forms each definition's factors, by the definition's
    # first block
    factorentries = Int32[]
    formedat = Dict{Int,Int}()
    off = 0
    for (e, bi) in enumerate(noiseplan.blockindices)
        n = ssys.blocks[bi].block.nports
        f = get!(formedat, ssys.firstof[bi], e)
        if f == e
            push!(factorentries, e)
            factoroff[e] = off
            off += n*n*Nmodes
        else
            factoroff[e] = factoroff[f]
        end
        for c in 1:n
            channelentry[noiseplan.channelbase[e] + c] = e
            channellocal[noiseplan.channelbase[e] + c] = c
        end
    end
    return DeviceBlockNoisePlan(tobackend(backend, blockindex),
        tobackend(backend, factoroff), tobackend(backend, auxbase),
        tobackend(backend, channelentry), tobackend(backend, channellocal),
        tobackend(backend, factorentries),
        tobackend(backend, Float64[ssys.blocks[bi].block.atol for bi in noiseplan.blockindices]),
        off, length(factorentries), noiseplan.Nchannels)
end

# ---------------------------------------------------------------------------
# the channels of blocks whose data the host evaluates
# ---------------------------------------------------------------------------

"""
    DeviceStagedBlockNoise

The noise channels of the dissipative scattering blocks of a circuit whose
blocks a kernel cannot all evaluate (a callable block, or a pumped one,
anywhere in the circuit) or among which one states its noise with a
[`NoiseCovariance`](@ref), on a backend.

At each signal frequency of a batch the host evaluates the data each
block's channels are formed from, at the frequency's modes, and sends the
batch's in one transfer: the
scattering parameters of a block which does not couple modes, and its
stated covariance, completed to the commutation relations where its model
is completed ([`completecovariance`](@ref)); the evaluation of a block's
stated noise model, its completion included, is the block's own data and
the host's, as a callable's values are. A pumped block's channels span
its modes: the host forms its multi-mode matrices and the factors of
`V + K/2` and `V - K/2` by an eigendecomposition
([`pumpedblocknoisewaves!`](@ref)), small dense matrices of the block's
ports and modes, and sends the factors. The factors of the other blocks
are formed on the backend ([`stagedfactorkernel!`](@ref)), by the
[`psdcholesky!`](@ref) the host runs, and every channel is contracted
against the adjoint solution there, which never leaves the backend.

# Fields
- `blocks`: of each entry, the stamped block, its kind (0 its loss, 1 a
    stated covariance, 2 pumped), and, for a pumped one, its harmonic map.
- `n`, `kind`, `auxbase`, `stagedoff`, `factoroff`: of each entry on the
    backend, its ports, its kind, its first auxiliary row, the offset of its
    data among the staged values and of its factors.
- `factorentries`: the entries whose factors the backend forms.
- `channelentry`, `channellocal`: of each channel, its entry and its
    place among the entry's channels.
- `hostoff`: of each entry, the offset of its data among the staged
    values on the host.
- `stagedlength`, `factorlength`: the number of staged values and of
    factors of one frequency, which [`devicenoise`](@ref) holds for each
    frequency of a batch.
- `blocksigns`: the sign kind of each channel in the commutation
    relations ([`noisechannelsigns`](@ref)), empty when no block states its
    noise.
- `atols`: of each entry, the tolerance its data was admitted to, which
    its factors are formed at where the data is below zero (see
    [`noiseatol`](@ref)).
"""
struct DeviceStagedBlockNoise{VI,VR}
    blocks::Vector{Tuple{StampedScatteringBlock,Int,Matrix{Int}}}
    n::VI
    kind::VI
    auxbase::VI
    stagedoff::VI
    factoroff::VI
    factorentries::VI
    channelentry::VI
    channellocal::VI
    hostoff::Vector{Int}
    stagedlength::Int
    factorlength::Int
    blocksigns::VR
    atols::VR
    nfactors::Int
    nchannels::Int
    work::ScatteringNoiseWorkspace
end

foreacharray(f, bp::DeviceStagedBlockNoise) = foreacharray(f,
    (bp.n, bp.kind, bp.auxbase, bp.stagedoff, bp.factoroff,
        bp.factorentries, bp.channelentry, bp.channellocal, bp.blocksigns, bp.atols))

"""
    plandevicestagedblocknoise(ssys, noiseplan, signs, Nmodes, backend)

Build a [`DeviceStagedBlockNoise`](@ref) from a
[`ScatteringNoisePlan`](@ref) and the sign kinds `signs` of the sweep's
channels, those of the lumped components first ([`noisechannelsigns`](@ref)),
or `nothing`.
"""
function plandevicestagedblocknoise(ssys, noiseplan::ScatteringNoisePlan,
        signs, Nmodes::Integer, backend)
    ne = length(noiseplan.blockindices)
    blocks = Tuple{StampedScatteringBlock,Int,Matrix{Int}}[]
    n = Int32[]; kind = Int32[]; auxbase = Int32[]
    stagedoff = Int32[]; factoroff = Int32[]; factorentries = Int32[]
    hostoff = Int[]
    channelentry = zeros(Int32, noiseplan.Nchannels)
    channellocal = zeros(Int32, noiseplan.Nchannels)
    so = 0; fo = 0
    for (e, bi) in enumerate(noiseplan.blockindices)
        sb = ssys.blocks[bi]
        np = sb.block.nports
        j = findfirst(==(bi), ssys.pumped)
        k = isnothing(j) ? (statednoise(sb.block) ? 1 : 0) : 2
        push!(blocks, (sb, k, isnothing(j) ? zeros(Int, 0, 0) : ssys.pumpedk[j]))
        push!(n, np); push!(kind, k); push!(auxbase, sb.auxbase)
        push!(stagedoff, so); push!(hostoff, so)
        if k == 2
            # the two factors over the block's ports and modes
            N = np*Nmodes
            so += 2*N*N
            push!(factoroff, 0)
        else
            so += (k == 1 ? 2 : 1)*np*np*Nmodes
            push!(factoroff, fo)
            push!(factorentries, e)
            fo += (k == 1 ? 2 : 1)*np*np*Nmodes
        end
        for c in 1:noiseplan.channelcounts[e]
            channelentry[noiseplan.channelbase[e] + c] = e
            channellocal[noiseplan.channelbase[e] + c] = c
        end
    end
    d(x) = tobackend(backend, x)
    nl = isnothing(signs) ? 0 : length(signs) - noiseplan.Nchannels
    return DeviceStagedBlockNoise(blocks, d(n), d(kind), d(auxbase),
        d(stagedoff), d(factoroff), d(factorentries), d(channelentry),
        d(channellocal), hostoff, so, fo,
        d(isnothing(signs) ? Float64[] : Vector{Float64}(signs[(nl + 1):end])),
        d(Float64[noiseatol(b[1].block) for b in blocks]),
        length(factorentries), noiseplan.Nchannels, ScatteringNoiseWorkspace())
end

# The data of every entry at the mode frequencies `wmodes` into the host
# staging vector `stagedhost` from `off`: the scattering parameters, `n` by
# `n` by mode, of a block which does not couple modes, then its stated
# covariance, laid out alike, completed where its model is; the two
# factors of a pumped block, `N` by `N` each with `N` its ports times the
# modes.
function stageblocknoise!(stagedhost, off, bp::DeviceStagedBlockNoise,
        wmodes)
    work = bp.work
    Nmodes = length(wmodes)
    for (e, (sb, k, K)) in enumerate(bp.blocks)
        stageentry!(stagedhost, off + bp.hostoff[e], sb.block, k, K, wmodes,
            Nmodes, work)
    end
    return stagedhost
end
# behind a function barrier, the block being held untyped
function stageentry!(out, off, block::ScatteringParameters, k, K, wmodes,
        Nmodes, work::ScatteringNoiseWorkspace)
    n = block.nports
    if size(work.S) != (n, n, Nmodes)
        work.S = Array{Complex{Float64},3}(undef, n, n, Nmodes)
    end
    evaluatescattering!(work.S, block, wmodes, work.absws)
    copyto!(out, off + 1, work.S, 1, length(work.S))
    if k == 1
        if size(work.V) != (n, n, Nmodes)
            work.V = Array{Complex{Float64},3}(undef, n, n, Nmodes)
        end
        evaluatecovariance!(work.V, block, wmodes, work.absws)
        block.noise.completed && completestated!(work.V, work.S)
        copyto!(out, off + length(work.S) + 1, work.V, 1, length(work.V))
    end
    return out
end
function stageentry!(out, off, block::LinearizedScattering, k, K, wmodes,
        Nmodes, work::ScatteringNoiseWorkspace)
    S, Kc, V = pumpednoisematrices(block, wmodes, K)
    L = psdfactor(V .+ Kc ./ 2)
    M = psdfactor(V .- Kc ./ 2)
    copyto!(out, off + 1, L, 1, length(L))
    copyto!(out, off + length(L) + 1, M, 1, length(M))
    return out
end

"""
    stagedfactorkernel!

The factors of the channels of each entry of a
[`DeviceStagedBlockNoise`](@ref) which does not couple modes at each mode
frequency of each frequency of a batch, one work item per (entry, mode,
frequency), the staged values and the factors of each frequency `sstride`
and `fstride` apart, from its staged scattering
parameters and, for a block which states its noise, its staged
covariance: the factor of `I - S S'`, or those of `V + K/2` and `V - K/2`
with `K = I - S S'`, by [`passivenoisefactor!`](@ref) and
[`statednoisefactors!`](@ref) with each entry's `atols`, as
`blockdatanoisewaves!` forms them on the host.
"""
@kernel function stagedfactorkernel!(L, @Const(staged), @Const(factorentries),
        @Const(n), @Const(kind), @Const(stagedoff), @Const(factoroff), @Const(atols),
        Nmodes, nfactors, sstride, fstride)
    gid = @index(Global)
    @inbounds begin
        g = gid - 1
        m = g % Nmodes + 1
        e = Int(factorentries[(g ÷ Nmodes) % nfactors + 1])
        f = g ÷ (Nmodes*nfactors) + 1
        np = Int(n[e])
        s = np*np
        sb = (f - 1)*sstride + Int(stagedoff[e])
        so = sb + (m - 1)*s
        lo = (f - 1)*fstride + Int(factoroff[e]) + (m - 1)*s
        if kind[e] == 1
            # the conjugate kind's factor after the first kind's, at every
            # mode
            mo = lo + Nmodes*s
            vo = sb + Nmodes*s + (m - 1)*s
            statednoisefactors!(L, lo, L, mo, np, staged, so, staged, vo, atols[e])
        else
            passivenoisefactor!(L, lo, np, staged, so, atols[e])
        end
    end
end

"""
    stagedcontractkernel!

The noise output waves of the channels of a [`DeviceStagedBlockNoise`](@ref)
at each frequency of a batch, one work item per (channel, mode, right hand
side, frequency), the staged values and the factors of each frequency
`sstride` and `fstride` apart: a channel of a block which does not couple
modes reads the auxiliary rows of its own mode, `sqrt(abs(w)) sum_p F[p, c]
i[p]`, and one of a pumped block reads them at every mode, weighted by the
frequency of each, and is signed by its own mode's frequency, which the
adjoint route's sign of the row undoes (see
[`pumpedblocknoisewaves!`](@ref)).
"""
@kernel function stagedcontractkernel!(out, @Const(phin), @Const(L),
        @Const(staged), @Const(n), @Const(kind), @Const(auxbase),
        @Const(stagedoff), @Const(factoroff), @Const(channelentry),
        @Const(channellocal), @Const(wmodes), Nmodes, nchannels, rowoffset,
        nrhs, sstride, fstride)
    gid = @index(Global)
    @inbounds begin
        g = gid - 1
        m = g % Nmodes + 1
        ch = (g ÷ Nmodes) % nchannels + 1
        k = (g ÷ (Nmodes*nchannels)) % nrhs + 1
        f = g ÷ (Nmodes*nchannels*nrhs) + 1
        wo = (f - 1)*Nmodes
        e = Int(channelentry[ch]); c = Int(channellocal[ch])
        np = Int(n[e])
        ab = Int(auxbase[e])
        acc = zero(eltype(out))
        if kind[e] == 2
            # column (c', m) of the factor of the channel's kind, with c'
            # the channel among its kind
            N = np*Nmodes
            second = c > np
            col = ((second ? c - np : c) - 1)*Nmodes + m
            off = (f - 1)*sstride + Int(stagedoff[e]) + (second ? N*N : 0) +
                (col - 1)*N
            for p in 1:np, mm in 1:Nmodes
                acc += sqrt(abs(wmodes[wo + mm]))*
                    staged[off + (p-1)*Nmodes + mm]*
                    phin[batchindex(phin, ab + (p-1)*Nmodes + mm, k, f)]
            end
            acc *= sign(wmodes[wo + m])
        else
            s = np*np
            second = c > np
            cc = second ? c - np : c
            off = (f - 1)*fstride + Int(factoroff[e]) +
                (second ? Nmodes*s : 0) + (m - 1)*s
            for p in 1:np
                acc += L[off + (cc-1)*np + p]*
                    phin[batchindex(phin, ab + (p-1)*Nmodes + m, k, f)]
            end
            acc *= sqrt(abs(wmodes[wo + m]))
        end
        out[batchindex(out, rowoffset + (ch-1)*Nmodes + m, k, f)] = acc
    end
end

# the noise output waves of the block channels at the `nf` frequencies of a
# batch into the rows of `out` after the `lumpedrows` of the lumped
# channels, from the adjoint solutions `phin` at the modes `wmodes`, a
# column per frequency, on the host, and `wmodesd`, on the backend, into
# the factors and staged values of `buffers`: the table plan's from its
# providers, the staged plan's from the data the host evaluates, one
# transfer a batch
function blocknoisewaves!(out, blockplan::DeviceBlockNoisePlan, buffers,
        providers, phin, wmodes, wmodesd, Nmodes, lumpedrows, nrhs, nf,
        backend)
    # the factor of each block's covariance at each mode frequency, then
    # the contraction of the adjoint solution against it
    fstride = blockplan.factorlength
    blocknoisefactorkernel!(backend, 64)(buffers.factors,
        blockplan.factorentries, blockplan.blockindex,
        blockplan.factoroff, providers.nports, providers.freqoff,
        providers.nfreq, providers.freqs, providers.valoff,
        providers.vals, providers.curv, providers.slopeoff,
        providers.eslopes, providers.conjsym, providers.zeroout,
        blockplan.atols, wmodesd, Nmodes, blockplan.nfactors, fstride;
        ndrange = blockplan.nfactors*Nmodes*nf)
    KernelAbstractions.synchronize(backend)
    blocknoisecontractkernel!(backend, 64)(out, phin, buffers.factors,
        blockplan.blockindex, blockplan.factoroff, blockplan.auxbase,
        providers.nports, blockplan.channelentry, blockplan.channellocal,
        wmodesd, Nmodes, blockplan.nchannels, lumpedrows, nrhs, fstride;
        ndrange = blockplan.nchannels*Nmodes*nrhs*nf)
    return out
end
function blocknoisewaves!(out, bp::DeviceStagedBlockNoise, buffers,
        providers, phin, wmodes, wmodesd, Nmodes, lumpedrows, nrhs, nf,
        backend)
    sstride = bp.stagedlength
    fstride = bp.factorlength
    for f in 1:nf
        stageblocknoise!(buffers.stagedhost, (f - 1)*sstride, bp,
            view(wmodes, :, f))
    end
    copyto!(buffers.staged, 1, buffers.stagedhost, 1, nf*sstride)
    iszero(bp.nfactors) || stagedfactorkernel!(backend, 64)(buffers.factors,
        buffers.staged, bp.factorentries, bp.n, bp.kind, bp.stagedoff,
        bp.factoroff, bp.atols, Nmodes, bp.nfactors, sstride, fstride;
        ndrange = bp.nfactors*Nmodes*nf)
    KernelAbstractions.synchronize(backend)
    stagedcontractkernel!(backend, 64)(out, phin, buffers.factors,
        buffers.staged, bp.n, bp.kind, bp.auxbase, bp.stagedoff,
        bp.factoroff, bp.channelentry, bp.channellocal, wmodesd, Nmodes,
        bp.nchannels, lumpedrows, nrhs, sstride, fstride;
        ndrange = bp.nchannels*Nmodes*nrhs*nf)
    return out
end

# the factors and staged values of a block noise plan for each of `nb`
# frequencies, allocated by `onbackend`
blocknoisebuffers(::Nothing, nb, onbackend) = nothing
blocknoisebuffers(bp::DeviceBlockNoisePlan, nb, onbackend) =
    (factors = onbackend(Complex{Float64}, max(bp.factorlength, 1)*nb),)
blocknoisebuffers(bp::DeviceStagedBlockNoise, nb, onbackend) =
    (factors = onbackend(Complex{Float64}, max(bp.factorlength, 1)*nb),
        staged = onbackend(Complex{Float64}, max(bp.stagedlength, 1)*nb),
        stagedhost = zeros(Complex{Float64}, max(bp.stagedlength, 1)*nb))

# the sign kinds of the block channels in the commutation relations, where
# a block states its noise
channelsigns(::Nothing) = nothing
channelsigns(::DeviceBlockNoisePlan) = nothing
channelsigns(bp::DeviceStagedBlockNoise) =
    isempty(bp.blocksigns) ? nothing : bp.blocksigns
