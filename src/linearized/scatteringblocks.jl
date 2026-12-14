# === hybrid wave to modified nodal analysis coefficients ===

"""
    HybridWorkspace()

Reusable scratch for [`evaluatehybrid!`](@ref).

Every call needs the same six small buffers: which frequencies are nonzero,
those frequencies, the scattering parameters there, the two square roots of
the reference impedances, and the unsigned frequencies the providers are
evaluated at. A line whose every cell is its own block evaluates thousands
of blocks at every signal frequency, so the buffers are kept and reused:
they are reallocated only when a block needs a larger one, which for a
circuit whose blocks are all the same size is once.

A workspace is mutable and is written by every call, so it belongs to one
task: [`scatteringvalues!`](@ref) takes one, which its callers make per
call when they are not given one, and a caller which passes one gives each
thread its own.
"""
mutable struct HybridWorkspace
    nonzeroindices::Vector{Int}
    wnz::Vector{Float64}
    S::Array{Complex{Float64},3}
    rinv2::Vector{Float64}
    r2::Vector{Float64}
    absws::Vector{Float64}
end

HybridWorkspace() = HybridWorkspace(Int[], Float64[],
    Array{Complex{Float64},3}(undef, 0, 0, 0), Float64[], Float64[],
    Float64[])

"""
    evaluatehybrid!(B, C, block::ScatteringParameters, ws::AbstractVector,
        work::HybridWorkspace; derivative = false)

Evaluate the coefficient matrices of the hybrid (wave to modified nodal
analysis) constitutive equations of `block` at the signed angular
frequencies `ws`:

    B(w) v - C(w) i = 0,  B = (I - S(w)) R^(-1/2),  C = (I + S(w)) R^(1/2),

with `R` the diagonal of the reference impedances, `v` the port voltages
and `i` the port currents (which the solvers carry as auxiliary variables).
The diagonal multiplies on the right: with the power waves
`a = (R^(-1/2) v + R^(1/2) i)/2` and `b = (R^(-1/2) v - R^(1/2) i)/2` and
`b = S a`, the entry `(p, q)` of `I - S` scales with the impedance of port
`q`, the port whose voltage it multiplies, so a block whose ports have
different reference impedances is not symmetric between the two sides.
This representation exists for every scattering matrix: unlike the
admittance `Y = R^(-1/2)(I-S)(I+S)^(-1)R^(-1/2)`, nothing is inverted, so
blocks whose `I+S` is singular somewhere (an ideal short `S = -1`, or a
lossless through line at each of its half wavelength resonances, where
`det(I+S) = 1-exp(-2*im*theta) = 0`) are stamped exactly.

The scattering parameters are evaluated with the negative frequency rule of
the block through [`evaluatescattering!`](@ref) at the native reference
impedances; no renormalization of the data is performed. At exactly zero
frequency the rows are replaced by `i = 0` (`B = 0`, `C = I`): the node
flux basis carries no DC voltage, and direct currents flow only through the
inductive branches of the static flux stiffness graph, so a scattering
block carries no direct current, consistent with the treatment of
resistors.

With `derivative`, the data of `block` is the derivative `dS/dtheta` of
a block's scattering matrix with respect to a parameter, and `B` and `C`
are the derivatives of that block's coefficients, `-dS R^(-1/2)` and
`dS R^(1/2)`: the identity parts do not depend on the parameter, and
neither do the zero frequency rows, which are zero.

`work` is the [`HybridWorkspace`](@ref) whose scratch is reused across
calls.
"""
function evaluatehybrid!(B::AbstractArray{Complex{Float64},3},
    C::AbstractArray{Complex{Float64},3}, block::ScatteringParameters,
    ws::AbstractVector, work::HybridWorkspace; derivative::Bool = false)

    # the block's data at the nonzero frequencies, the one step which reads
    # its provider; the coefficients follow from the data alone
    S = nonzeroscattering!(work, block.nports, ws)
    evaluatescattering!(S, block, work.wnz, work.absws)
    return hybridcoefficients!(B, C, S, block.zref, ws, work; derivative = derivative)
end

# the nonzero frequencies of `ws` into `work`, and the scratch for the
# scattering parameters of a block of `n` ports there
function nonzeroscattering!(work::HybridWorkspace, n::Int, ws::AbstractVector)
    empty!(work.nonzeroindices)
    empty!(work.wnz)
    for i in eachindex(ws)
        if !iszero(ws[i])
            push!(work.nonzeroindices, i)
            push!(work.wnz, ws[i])
        end
    end
    k = length(work.nonzeroindices)
    if size(work.S) != (n, n, k)
        work.S = Array{Complex{Float64},3}(undef, n, n, k)
    end
    return work.S
end

# the coefficients `B` and `C` of `evaluatehybrid!` at the frequencies
# `ws` from the scattering parameters `S` at the nonzero ones, which
# `work` lists, and the reference impedances `zref`
function hybridcoefficients!(B::AbstractArray{Complex{Float64},3}, C::AbstractArray{Complex{Float64},3},
    S::Array{Complex{Float64},3}, zref::Vector{Float64}, ws::AbstractVector,
    work::HybridWorkspace; derivative::Bool = false)

    n = size(S, 1)
    if size(B) != (n, n, length(ws)) || size(C) != (n, n, length(ws))
        throw(DimensionMismatch(lazy"The destination arrays have sizes $(size(B)) and $(size(C)) but ($(n), $(n), $(length(ws))) is required."))
    end
    nonzeroindices = work.nonzeroindices
    resize!(work.rinv2, n)
    resize!(work.r2, n)
    rinv2 = work.rinv2
    r2 = work.r2
    @inbounds for p in 1:n
        r2[p] = sqrt(zref[p])
        rinv2[p] = 1/r2[p]
    end
    fill!(B, zero(Complex{Float64}))
    fill!(C, zero(Complex{Float64}))
    # zero frequency rows: i = 0
    for i in eachindex(ws)
        if iszero(ws[i]) && !derivative
            for p in 1:n
                C[p,p,i] = one(Complex{Float64})
            end
        end
    end
    for (kk, i) in enumerate(nonzeroindices)
        for q in 1:n
            for p in 1:n
                B[p,q,i] = -rinv2[q]*S[p,q,kk]
                C[p,q,i] = r2[q]*S[p,q,kk]
            end
        end
        derivative && continue
        for p in 1:n
            B[p,p,i] += rinv2[p]
            C[p,p,i] += r2[p]
        end
    end
    return B, C
end

# === the stamp system ===

"""
    StampedScatteringBlock

One scattering block instance, with the nodes its ports attach to and the
position of the auxiliary port current variables which carry its currents.

`auxbase` locates them: port `p` at mode `m` is the state index
`auxbase + (p-1)*Nmodes + m`. That is the same current the zero frequency
row treats as an unknown, which is how a block becomes visible at direct
current; see [`DCBlockRows`](@ref).
"""
struct StampedScatteringBlock
    block::Any            # the shared definition, a ScatteringParameters or a LinearizedScattering
    signalnodes::Vector{Int}
    refnodes::Vector{Int}
    auxbase::Int          # aux index of port p mode m: auxbase+(p-1)*Nmodes+m
    name::String          # the instance path with a "/port1" suffix, for
                          # messages and `scatteringblockindex`
end

"""
    ScatteringStampSystem

The contribution of the [`ScatteringParameters`](@ref) components of a parsed
circuit to the harmonic balance system matrix, as hybrid (wave to modified
nodal analysis) stamps: one auxiliary port current variable per port and
mode, the constant Kirchhoff current law couplings `kcl` of those currents
into the node equations, and the constitutive equations

    im*w_m*scale*B(w_m) phi - C(w_m) i = 0

per port and mode, whose frequency dependent coefficient entries are
described by the sparsity `pattern` plus, per scalar contribution, the
block, port pair, sign, mode, destination index, and which coefficient
(`B`, stamped with the `im*w_m*scale` factor which turns a node flux into
a voltage, or `C`, stamped as `-C`). The contribution of a time invariant block is
diagonal in mode space, since it cannot convert frequencies; a pumped block
([`LinearizedScattering`](@ref)) couples the modes its pump connects. This
representation exists for every scattering matrix (see
[`evaluatehybrid!`](@ref)); no admittance conversion is performed.

The values side is a pure gather-add over precomputable per (block, mode)
coefficients, so the values are computed here and a device adds them with
a kernel; see [`DeviceScatteringStamps`](@ref).

# Fields
- `blocks`: the [`StampedScatteringBlock`](@ref)s.
- `kcl`: the constant Kirchhoff current law couplings of the auxiliary port
    currents, folded into the modified nodal analysis augmentation.
- `pattern`: the sparsity pattern of the constitutive rows.
- `patternindex`, `Aindex`: where each stored entry of `pattern` lands in
    the system matrix, and the stored position it is added at.
- `blockindex`, `pindex`, `qindex`, `modeindex`: for each contribution, the
    block, the port pair and the mode it reads its coefficient from.
- `coeff`, `sign`: the per contribution coefficient buffer and sign.
- `inmodeindex`, `coupled`: for each contribution, the mode of its column,
    the row's own except for a pumped block, and the ordinal among
    `pumped` of the pumped block it belongs to, zero for a block which does
    not convert.
- `pumped`, `pumpedk`: the pumped blocks, as indices into `blocks`, and
    the harmonic by which each couples each pair of modes (see
    [`pumpedharmonics`](@ref)).
- `Nmodes`: the mode count.
- `scale`: the solver scale the rows are written in.
- `iscale`: the scale of the auxiliary port current unknowns. The stored
    unknown is `i/iscale`, so every auxiliary column is `iscale` times the
    unscaled one; with `iscale` one over the solver inductance scale (see
    [`auxcurrentscale`](@ref)) a port current is written in the same units
    as a node flux. The outputs are unaffected: they are read from the nodal
    components of a solution, and the block noise is contracted against the
    auxiliary rows of an adjoint solution, which a scale on the unknowns
    leaves alone. Anything which reads a forward auxiliary component as a
    current multiplies it by `iscale`.
- `firstof`: for each block, the first block holding its definition, whose
    coefficients and data its instances read.
"""
struct ScatteringStampSystem
    blocks::Vector{StampedScatteringBlock}
    # the constant Kirchhoff current law couplings of the auxiliary port
    # currents into the node equations
    kcl::SparseMatrixCSC{Complex{Float64},Int}
    # the frequency dependent constitutive entries
    pattern::SparseMatrixCSC{Complex{Float64},Int}
    # per scalar contribution: destination nonzero index in the pattern and
    # in the target system matrix (set by setscatteringindexmap!)
    patternindex::Vector{Int}
    Aindex::Vector{Int}
    blockindex::Vector{Int32}
    pindex::Vector{Int32}
    qindex::Vector{Int32}
    # 1 for a B entry (times sign*im*w_m*scale), 2 for a C entry (times
    # -iscale)
    coeff::Vector{Int8}
    sign::Vector{Int8}
    modeindex::Vector{Int32}
    # the input mode of each contribution, the output mode's own except
    # for a pumped block, and which pumped block a contribution belongs
    # to (its ordinal among `pumped`, zero for a block which does not
    # couple modes)
    inmodeindex::Vector{Int32}
    coupled::Vector{Int32}
    # the pumped blocks, as indices into `blocks`, and the harmonic each
    # couples each pair of modes by (see [`pumpedharmonics`](@ref))
    pumped::Vector{Int}
    pumpedk::Vector{Matrix{Int}}
    Nmodes::Int
    scale::Float64
    iscale::Float64
    # the first block holding each block's definition object: elaboration
    # shares one definition among its instances, whose hybrid coefficients
    # and scattering parameters depend on it and the mode frequencies alone
    firstof::Vector{Int}
end

"""
    countscatteringports(psc::CompiledCircuit)

The total number of scattering block ports of the circuit, which is the
number of auxiliary port current variables per mode.
"""
countscatteringports(psc::CompiledCircuit) =
    sum(b -> b.definition.nports, psc.scatteringblocks; init = 0)

"""
    scatteringstampsystem(blocks::Vector{StampedScatteringBlock}, Nmodes,
        Ntotal, scale; modeoffsets, iscale = 1.0)

The positional inner form of [`scatteringstampsystem`](@ref), everything
past the point where the blocks and their terminals are known: the
Kirchhoff current law couplings, the constitutive pattern and the
contribution tables of a [`ScatteringStampSystem`](@ref). Unlike the
keyword form it never returns `nothing`.

`modeoffsets` are the frequency offsets of the modes from the signal, in
radians per second. A [`LinearizedScattering`](@ref) block couples the modes
whose offsets differ by a harmonic of its pump, and the contributions
between such pairs are entered on top of the diagonal ones; a block which
does not convert takes no notice of them.

`iscale` is the scale of the auxiliary port current unknowns; see
[`ScatteringStampSystem`](@ref).
"""
function scatteringstampsystem(blocks::Vector{StampedScatteringBlock},
    Nmodes::Integer, Ntotal::Integer, scale::Real; modeoffsets,
    iscale::Real = 1.0)

    # the pumped blocks and the harmonic by which each couples each pair
    # of modes
    pumped = Int[]
    pumpedk = Matrix{Int}[]
    offsets = Float64.(collect(modeoffsets))
    length(offsets) == Nmodes || throw(DimensionMismatch(lazy"$(length(offsets)) mode offsets were given for $(Nmodes) modes."))
    for (bi, sb) in enumerate(blocks)
        sb.block isa LinearizedScattering || continue
        push!(pumped, bi)
        push!(pumpedk, pumpedharmonics(sb.block, offsets))
    end

    # the constant Kirchhoff current law couplings: the port current of
    # port p enters the signal node and leaves the reference node, as the
    # current of a branch between them does
    kclrows = Int[]
    kclcols = Int[]
    kclvals = Complex{Float64}[]
    # the frequency dependent constitutive entries, with their metadata.
    # sparse() sums duplicate positions, so contributions map onto the
    # pattern afterwards.
    rows = Int[]
    cols = Int[]
    blockindex = Int32[]
    pindex = Int32[]
    qindex = Int32[]
    coeff = Int8[]
    sign = Int8[]
    modeindex = Int32[]
    inmodeindex = Int32[]
    coupled = Int32[]
    # one contribution: the row of output port p at mode m, and the
    # columns of input port q at mode nn, its auxiliary current and the
    # node fluxes of its two terminals
    function contribute!(bi, sb, p, m, q, nn, j)
        auxp = sb.auxbase + (p-1)*Nmodes + m
        auxq = sb.auxbase + (q-1)*Nmodes + nn
        # -C[p,q] on the auxiliary current columns
        push!(rows, auxp); push!(cols, auxq)
        push!(blockindex, bi); push!(pindex, p); push!(qindex, q)
        push!(coeff, 2); push!(sign, 1); push!(modeindex, m)
        push!(inmodeindex, nn); push!(coupled, j)
        # im*w*scale*B[p,q] times the node flux of the signal
        # terminal minus that of the reference terminal
        for (node, s) in ((sb.signalnodes[q], Int8(1)),
                          (sb.refnodes[q], Int8(-1)))
            node == 1 && continue # grounded terminal: phi = 0
            push!(rows, auxp)
            push!(cols, (node-2)*Nmodes + nn)
            push!(blockindex, bi); push!(pindex, p)
            push!(qindex, q); push!(coeff, 1); push!(sign, s)
            push!(modeindex, m); push!(inmodeindex, nn); push!(coupled, j)
        end
        return nothing
    end
    for (bi, sb) in enumerate(blocks)
        n = sb.block.nports
        j = something(findfirst(==(bi), pumped), 0)
        for p in 1:n
            for m in 1:Nmodes
                auxp = sb.auxbase + (p-1)*Nmodes + m
                if sb.signalnodes[p] != 1
                    noderow = (sb.signalnodes[p]-2)*Nmodes + m
                    push!(kclrows, noderow); push!(kclcols, auxp)
                    push!(kclvals, iscale)
                end
                if sb.refnodes[p] != 1
                    noderow = (sb.refnodes[p]-2)*Nmodes + m
                    push!(kclrows, noderow); push!(kclcols, auxp)
                    push!(kclvals, -iscale)
                end
                for q in 1:n
                    contribute!(bi, sb, p, m, q, m, j)
                end
                j == 0 && continue
                # a pumped block: the columns of every other mode a
                # harmonic of its pump away
                K = pumpedk[j]
                for nn in 1:Nmodes
                    nn == m && continue
                    K[m, nn] == typemin(Int) && continue
                    for q in 1:n
                        contribute!(bi, sb, p, m, q, nn, j)
                    end
                end
            end
        end
    end

    kcl = sparse(kclrows, kclcols, kclvals, Ntotal, Ntotal)
    pattern = sparse(rows, cols, ones(Complex{Float64}, length(rows)),
        Ntotal, Ntotal)

    # map each contribution to its nonzero index in the pattern
    patternindex = [nzposition(pattern, rows[c], cols[c]) for c in eachindex(rows)]

    seen = IdDict{Any,Int}()
    firstof = [get!(seen, sb.block, bi) for (bi, sb) in enumerate(blocks)]
    return ScatteringStampSystem(blocks, kcl, pattern, patternindex,
        copy(patternindex), blockindex, pindex, qindex, coeff, sign,
        modeindex, inmodeindex, coupled, pumped, pumpedk, Int(Nmodes),
        Float64(scale), Float64(iscale), firstof)
end

"""
    setscatteringindexmap!(ssys::ScatteringStampSystem,
        A::SparseMatrixCSC)

Point the destination indices of the frequency dependent contributions at
the nonzero values of the system matrix `A`, whose sparsity structure must
contain the pattern of `ssys` (ensure this by merging `ssys.pattern` into
the structure before calling, as [`HBLinearizedSystem`](@ref) does; the
constant `ssys.kcl` couplings are folded into the constant augmentation
matrix instead).
"""
function setscatteringindexmap!(ssys::ScatteringStampSystem,
    A::SparseMatrixCSC)
    indexmap = sparseaddmap(A, ssys.pattern)
    for c in eachindex(ssys.patternindex)
        ssys.Aindex[c] = indexmap[ssys.patternindex[c]]
    end
    return ssys
end

"""
    ScatteringWorkspace()

Reusable scratch for [`scatteringvalues!`](@ref): a [`HybridWorkspace`](@ref)
and the coefficient arrays of every block.

Those arrays have to be live at once, because the contributions are ordered
by their destination in the system matrix rather than by block, so they
cannot be one buffer reused block by block. They can be reused from one
frequency to the next, which is what this is for: a sweep over a line whose
every cell is its own block otherwise allocates two arrays per block at every
signal frequency.

A workspace is written by every call, so it belongs to one task. A caller
which sweeps on several threads gives each one its own.
"""
mutable struct ScatteringWorkspace
    hybrid::HybridWorkspace
    Bs::Vector{Array{Complex{Float64},3}}
    Cs::Vector{Array{Complex{Float64},3}}
    # the coefficient arrays of the pumped blocks, over (output port,
    # input port, output mode, input mode), the harmonic transfer
    # functions at the mode frequencies and at their negatives, and the
    # input modes an entry reads a harmonic at
    Bp::Vector{Array{Complex{Float64},4}}
    Cp::Vector{Array{Complex{Float64},4}}
    Hpos::Array{Complex{Float64},4}
    Hneg::Array{Complex{Float64},4}
    negws::Vector{Float64}
    readmodes::Vector{Int}
    # the value of every contribution at one frequency
    values::Vector{Complex{Float64}}
end

ScatteringWorkspace() = ScatteringWorkspace(HybridWorkspace(),
    Array{Complex{Float64},3}[], Array{Complex{Float64},3}[],
    Array{Complex{Float64},4}[], Array{Complex{Float64},4}[],
    Array{Complex{Float64},4}(undef, 0, 0, 0, 0),
    Array{Complex{Float64},4}(undef, 0, 0, 0, 0), Float64[], Int[],
    Complex{Float64}[])

# grow the caches to the shapes this stamp system and mode count need,
# reallocating only what has the wrong shape. The coefficients of a block
# which does not convert are held at the first instance of its
# definition, which the other instances read, and a pumped block's in
# `Bp` and `Cp`, so the others hold none
function preparecoefficients!(work::ScatteringWorkspace,
    ssys::ScatteringStampSystem, nw::Integer)
    nb = length(ssys.blocks)
    if length(work.Bs) != nb
        resize!(work.Bs, nb)
        resize!(work.Cs, nb)
        for bi in 1:nb
            work.Bs[bi] = Array{Complex{Float64},3}(undef, 0, 0, 0)
            work.Cs[bi] = Array{Complex{Float64},3}(undef, 0, 0, 0)
        end
    end
    # every block's shape, since one workspace serves stamp systems whose
    # blocks differ in their port counts
    for bi in 1:nb
        block = ssys.blocks[bi].block
        n = (ssys.firstof[bi] == bi && !(block isa LinearizedScattering)) ?
            block.nports : 0
        if size(work.Bs[bi]) != (n, n, nw)
            work.Bs[bi] = Array{Complex{Float64},3}(undef, n, n, nw)
            work.Cs[bi] = Array{Complex{Float64},3}(undef, n, n, nw)
        end
    end
    np = length(ssys.pumped)
    if length(work.Bp) != np
        resize!(work.Bp, np)
        resize!(work.Cp, np)
        for j in 1:np
            work.Bp[j] = Array{Complex{Float64},4}(undef, 0, 0, 0, 0)
            work.Cp[j] = Array{Complex{Float64},4}(undef, 0, 0, 0, 0)
        end
    end
    for j in 1:np
        n = ssys.blocks[ssys.pumped[j]].block.nports
        if size(work.Bp[j]) != (n, n, nw, nw)
            work.Bp[j] = Array{Complex{Float64},4}(undef, n, n, nw, nw)
            work.Cp[j] = Array{Complex{Float64},4}(undef, n, n, nw, nw)
        end
    end
    return work
end

# The entry of a pumped block's conversion from port `q` at the input
# frequency of index `nn` to port `p` through the harmonic `k`, whose
# magnitude is the block's harmonic of index `j`: `H_k` at the input
# frequency for `k >= 0`, and for `k < 0` the conjugate of `H_{-k}` at the
# negative of the input frequency, since `H_{-k}(nu) = conj(H_k(-nu))`.
# `Hin` holds the harmonics at the input frequencies and `Hnegin` at
# their negatives, as `(p, q, j, nn)`.
conversionentry(Hin, Hnegin, k, j, p, q, nn) = k >= 0 ? Hin[p, q, j, nn] : conj(Hnegin[p, q, j, nn])

"""
    checkpumpconjugates(blocks::Vector{StampedScatteringBlock}, wmodes)

Refuse a pumped block of `blocks` which converts, with an entry above its
tolerance, the conjugate of one retained mode of a pump solve into
another, the two frequencies of `wmodes` summing to a harmonic of its
pump: the pump solve's linear term is complex linear in the retained
modes and does not carry a term in their conjugates, so with a source
the operating point would be wrong. Called for every solve with a
source, whether its operator is new or reused.
"""
function checkpumpconjugates(blocks::Vector{StampedScatteringBlock}, wmodes::AbstractVector)
    for sb in blocks
        block = sb.block
        block isa LinearizedScattering || continue
        n, nk, nm = block.nports, length(block.harmonics), length(wmodes)
        # the conjugate of a retained mode is the input, at the negative of
        # its frequency, so the entries are read as the stamp reads them
        # with the input frequencies negated; an entry the block's data
        # does not cover is none it converts by
        Hin = Array{Complex{Float64},4}(undef, n, n, nk, nm)
        Hnegin = Array{Complex{Float64},4}(undef, n, n, nk, nm)
        evaluatecoveredharmonics!(Hin, block, -wmodes)
        evaluatecoveredharmonics!(Hnegin, block, wmodes)
        # an entry below the tolerance of the block's data is zero
        tol = block.atol*max(1.0, maximum(abs, Hin), maximum(abs, Hnegin))
        for m in 1:nm, nn in 1:nm
            (iszero(wmodes[m]) || iszero(wmodes[nn])) && continue
            d = wmodes[m] + wmodes[nn]
            k = round(Int, d/block.wp)
            (isharmonic(d, k, block.wp) && abs(k) in block.harmonics) || continue
            j = findfirst(==(abs(k)), block.harmonics)
            worst = maximum(abs(conversionentry(Hin, Hnegin, k, j, p, q, nn)) for p in 1:n, q in 1:n)
            worst <= tol && continue
            throw(ArgumentError(lazy"the pumped block at $(sb.name) converts the conjugate of the mode at $(wmodes[nn]) rad/s into the mode at $(wmodes[m]) rad/s through its harmonic $(k), with an entry of $(worst) against the $(tol) its atol takes as zero, which the pump solve, complex linear in its retained modes, does not carry: solve the circuit with no source, its pump being the block's, give the pumped device as its junctions, or raise the block's atol if an entry of that size is to be taken as zero."))
        end
    end
    return nothing
end

"""
    evaluatehybridpumped!(B, C, block::LinearizedScattering, ws, K,
        work::ScatteringWorkspace)

The coefficient matrices of the hybrid constitutive equations of a pumped
block over the modes at the signed frequencies `ws`, as
[`evaluatehybrid!`](@ref) gives them for a block which does not convert,
with the modes coupled: `B[p, q, m, n]` and `C[p, q, m, n]` are the
entries of `(I - S) R^(-1/2)` and `(I + S) R^(1/2)` from input port `q`
at mode `n` to output port `p` at mode `m`, where the multi-mode
scattering matrix is `S[(p, m), (q, n)] = H_k[p, q](ws[n])` for the
harmonic `k = K[m, n]` (see [`pumpedharmonics`](@ref)), the negative
harmonics by `H_{-k}(nu) = conj(H_k(-nu))`, and zero where the modes are
not coupled. The rows and columns of a mode at zero frequency carry only
the identity, the `i = 0` row of the stamp.
"""
function evaluatehybridpumped!(B::AbstractArray{Complex{Float64},4},
    C::AbstractArray{Complex{Float64},4}, block::LinearizedScattering,
    ws::AbstractVector, K::AbstractMatrix{Int}, work::ScatteringWorkspace)

    n = block.nports
    nw = length(ws)
    nk = length(block.harmonics)
    if size(work.Hpos) != (n, n, nk, nw)
        work.Hpos = Array{Complex{Float64},4}(undef, n, n, nk, nw)
        work.Hneg = Array{Complex{Float64},4}(undef, n, n, nk, nw)
    end
    resize!(work.negws, nw)
    @inbounds for i in 1:nw
        work.negws[i] = -ws[i]
    end
    Hpos = work.Hpos
    Hneg = work.Hneg
    readharmonics!(Hpos, Hneg, block, ws, work.negws, K, work.readmodes)
    fill!(B, zero(Complex{Float64}))
    fill!(C, zero(Complex{Float64}))
    @inbounds for m in 1:nw
        if iszero(ws[m])
            for p in 1:n
                C[p, p, m, m] = one(Complex{Float64})
            end
            continue
        end
        for p in 1:n
            B[p, p, m, m] = 1/sqrt(block.zref[p])
            C[p, p, m, m] = sqrt(block.zref[p])
        end
        for nn in 1:nw
            iszero(ws[nn]) && continue
            k = K[m, nn]
            k == typemin(Int) && continue
            j = findfirst(==(abs(k)), block.harmonics)
            for q in 1:n
                rinv2 = 1/sqrt(block.zref[q])
                r2 = sqrt(block.zref[q])
                for p in 1:n
                    s = conversionentry(Hpos, Hneg, k, j, p, q, nn)
                    B[p, q, m, nn] -= rinv2*s
                    C[p, q, m, nn] += r2*s
                end
            end
        end
    end
    return B, C
end

# The harmonics of a pumped block which the entries of its stamp read,
# for the harmonic map `K` over the modes at the signed frequencies `ws`:
# the harmonic of index `j` at the input frequency into `Hpos[:, :, j, n]`
# where an entry from input mode `n` reads it through a harmonic `k >= 0`,
# and at the negative of the input frequency, `negws`, into
# `Hneg[:, :, j, n]` where one reads it through `k < 0` (see
# `conversionentry`), rotated by the pump phase as
# `evaluatecoveredharmonics!` rotates them. Only those are evaluated, so a
# table need cover only the frequencies the solve reads; the rest of `Hpos`
# and `Hneg` is left as it was. `readmodes` is scratch for the input modes
# of one harmonic.
function readharmonics!(Hpos, Hneg, block::LinearizedScattering,
        ws::AbstractVector, negws::AbstractVector, K::AbstractMatrix{Int},
        readmodes::Vector{Int})
    nw = length(ws)
    for (j, kk) in enumerate(block.harmonics)
        rot = cis(kk*block.phase)
        for positive in (true, false)
            empty!(readmodes)
            for nn in 1:nw
                iszero(ws[nn]) && continue
                for m in 1:nw
                    k = K[m, nn]
                    (k == typemin(Int) || abs(k) != kk || (k >= 0) != positive ||
                        iszero(ws[m])) && continue
                    push!(readmodes, nn)
                    break
                end
            end
            isempty(readmodes) && continue
            H = view(positive ? Hpos : Hneg, :, :, j, readmodes)
            evaluateprovider!(H, block.providers[j],
                view(positive ? ws : negws, readmodes))
            isone(rot) || (H .*= rot)
        end
    end
    return Hpos, Hneg
end

"""
    assemblescattering!(A::SparseMatrixCSC, ssys::ScatteringStampSystem,
        wmodes::AbstractVector, work::ScatteringWorkspace = ScatteringWorkspace())

Add the frequency dependent constitutive entries of the scattering blocks
at the signed mode frequencies `wmodes` into the values of the system
matrix `A`: `sign*im*w_m*scale*B[p,q](w_m)` on the node flux columns and
`-C[p,q](w_m)` on the auxiliary current columns, with the coefficients
evaluated per block by [`evaluatehybrid!`](@ref) (which applies the
negative frequency rule of each block, so the negative mode entries carry
the complex conjugate data exactly as the conjugation of the conductance
matrix does for resistors). The destination indices must have been set with
[`setscatteringindexmap!`](@ref). Thread safe when each thread has its own
`work` and its own `A`: blocks are read only.
"""
function assemblescattering!(A::SparseMatrixCSC,
    ssys::ScatteringStampSystem, wmodes::AbstractVector,
    work::ScatteringWorkspace = ScatteringWorkspace())

    values = work.values
    length(values) == length(ssys.Aindex) ||
        resize!(values, length(ssys.Aindex))
    scatteringvalues!(values, ssys, wmodes, work)
    nzval = A.nzval
    @inbounds for c in eachindex(ssys.Aindex)
        nzval[ssys.Aindex[c]] += values[c]
    end
    return A
end

"""
    scatteringvalues!(values::AbstractVector, ssys::ScatteringStampSystem,
        wmodes::AbstractVector, work::ScatteringWorkspace;
        derivative = false)

The value each scalar contribution of the scattering blocks adds to the
system matrix at the signed mode frequencies `wmodes`, in the order of
`ssys.Aindex`. With `derivative` the blocks, none of them pumped, hold
the derivatives of scattering matrices, and the values are the
derivatives of the contributions (see [`evaluatehybrid!`](@ref)).

This is the half of [`assemblescattering!`](@ref) which has to run on the
host, because it evaluates each block through its provider, which may be an
arbitrary callable or an interpolation of tabulated data. What is left is a
gather-add of these values into the stored entries, which is where the two
backends part company: the host adds them here, and a device adds them with
a kernel (see [`DeviceScatteringStamps`](@ref)). Splitting it this way is
what lets both backends stamp identical values.
"""
function scatteringvalues!(values::AbstractVector,
    ssys::ScatteringStampSystem, wmodes::AbstractVector,
    work::ScatteringWorkspace; derivative::Bool = false)

    if length(wmodes) != ssys.Nmodes
        throw(DimensionMismatch(lazy"scatteringvalues! received $(length(wmodes)) mode frequencies but the stamp system was built for $(ssys.Nmodes) modes."))
    end
    if length(values) != length(ssys.Aindex)
        throw(DimensionMismatch(lazy"`values` has length $(length(values)) but the stamp system has $(length(ssys.Aindex)) contributions."))
    end

    preparecoefficients!(work, ssys, length(wmodes))
    Bs = work.Bs
    Cs = work.Cs
    Bp = work.Bp
    Cp = work.Cp
    # once per definition: the instances of one read its coefficients
    for (bi, sb) in enumerate(ssys.blocks)
        (sb.block isa LinearizedScattering || ssys.firstof[bi] != bi) && continue
        evaluatehybrid!(Bs[bi], Cs[bi], sb.block, wmodes, work.hybrid;
            derivative = derivative)
    end
    for (j, bi) in enumerate(ssys.pumped)
        evaluatehybridpumped!(Bp[j], Cp[j], ssys.blocks[bi].block, wmodes,
            ssys.pumpedk[j], work)
    end

    @inbounds for c in eachindex(ssys.Aindex)
        m = ssys.modeindex[c]
        bi = ssys.firstof[ssys.blockindex[c]]
        p = ssys.pindex[c]
        q = ssys.qindex[c]
        j = ssys.coupled[c]
        if j == 0
            values[c] = if ssys.coeff[c] == 1
                ssys.sign[c] * (im*wmodes[m]*ssys.scale) * Bs[bi][p, q, m]
            else
                -ssys.iscale * Cs[bi][p, q, m]
            end
        else
            # a pumped block: the column's own mode frequency scales the
            # node flux, whichever mode the row is
            nn = ssys.inmodeindex[c]
            values[c] = if ssys.coeff[c] == 1
                ssys.sign[c] * (im*wmodes[nn]*ssys.scale) * Bp[j][p, q, m, nn]
            else
                -ssys.iscale * Cp[j][p, q, m, nn]
            end
        end
    end
    return values
end

"""
    scatteringlinearterm(ssys::ScatteringStampSystem, wmodes::AbstractVector)

The constant sparse matrix of the scattering block contribution of the
stamp system `ssys` at the fixed mode frequencies `wmodes` (the
constitutive entries plus the Kirchhoff current law couplings of the
auxiliary port currents). Used by the nonlinear (pump) solver, where the
mode frequencies do not change: the contribution is folded into the
frequency independent linear term alongside the augmentation matrix of the
coupled inductor branches, so the residual, Jacobian, and solver machinery
operate on the augmented system unchanged.
"""
function scatteringlinearterm(ssys::ScatteringStampSystem,
    wmodes::AbstractVector)
    Snm = copy(ssys.pattern)
    fill!(Snm.nzval, zero(Complex{Float64}))
    values = scatteringvalues!(similar(Snm.nzval, length(ssys.patternindex)),
        ssys, wmodes, ScatteringWorkspace())
    # added at the pattern's own entries, whatever matrix the stamp
    # system's destinations are mapped into
    @inbounds for c in eachindex(values)
        Snm.nzval[ssys.patternindex[c]] += values[c]
    end
    return spaddkeepzeros(Snm, ssys.kcl)
end

# === the noise of dissipative blocks ===

"""
    ScatteringNoisePlan

The noise channels of the dissipative [`ScatteringParameters`](@ref)
components of a circuit: which blocks of a [`ScatteringStampSystem`](@ref)
carry noise and where their channels sit in the rows of the noise
scattering matrix.

A block which absorbs must add noise, or its output would violate the
commutation relations. In the wave domain its constitutive equation is
`b = S a + n` with an added noise wave whose commutator is `K = I - S S'`
and whose symmetrized covariance in the vacuum is `K/2`, and in the hybrid
stamp

    im*w_m*scale*B(w_m) phi - C(w_m) i = 2 n

that noise is a source in the auxiliary port current rows. A block with `n`
ports therefore carries `n` noise channels, one per column of the
triangular factor of `I - S S'` ([`psdcholesky!`](@ref)), each weighted by
its symmetrized noise `nbar + 1/2`; those of a lossless block are
identically zero, so only blocks which are not [`provablylossless`](@ref)
are given channels.

A block which states its noise with a [`NoiseCovariance`](@ref) `V`,
which is how an active block declares it, carries `2n` channels: `n`
from the factor of `V + K/2`, which emit like modes in their vacuum, and
`n` from the factor of `V - K/2`, which emit like the conjugates of modes
and enter the commutation relations with the opposite sign (see
[`noisechannelsigns`](@ref)). Every channel carries the vacuum's half
photon, so the block adds half their sum, `V`, and their difference is
`K`: the block adds the noise it states and its output obeys the
commutation relations, and neither kind carries a temperature.

The channels of the blocks follow the noise ports of the dissipative
lumped components in the rows of `Snoise`, with the same
channel-major-mode-minor ordering.
"""
struct ScatteringNoisePlan
    # index into the blocks of the stamp system, the 0 based channel
    # offset of each, in channel (not row) units, and how many channels
    # each carries
    blockindices::Vector{Int}
    channelbase::Vector{Int}
    channelcounts::Vector{Int}
    Nchannels::Int
    Nmodes::Int
end

"""
    statednoise(block)

Whether a block states its noise with a [`NoiseCovariance`](@ref), and so
carries the channels of both kinds rather than those of its loss.
"""
statednoise(block::ScatteringParameters) = block.noise isa NoiseCovariance
statednoise(block::LinearizedScattering) = block.noise isa NoiseCovariance
"""
    planscatteringnoise(ssys)

The [`ScatteringNoisePlan`](@ref) of a [`ScatteringStampSystem`](@ref), or
`nothing` when the circuit has no scattering blocks or every block either
declares [`Lossless`](@ref) or is [`provablylossless`](@ref).

[`Passive`](@ref) and [`ThermalEquilibrium`](@ref) carry the covariance
of the block's loss, differing only in the temperature the channels are
at, and give a block one channel per port; [`Lossless`](@ref) declares
there are none; and a [`NoiseCovariance`](@ref) states the covariance
outright and gives a block two channels per port. A block's constructor
admits no other noise model, and a pumped block's only the last two.
"""
planscatteringnoise(::Nothing) = nothing
function planscatteringnoise(ssys::ScatteringStampSystem)
    blockindices = Int[]
    channelbase = Int[]
    channelcounts = Int[]
    nch = 0
    # whether each block carries channels, decided once per definition,
    # since showing a table lossless reads all of it
    carries = Vector{Bool}(undef, length(ssys.blocks))
    for (bi, sb) in enumerate(ssys.blocks)
        f = ssys.firstof[bi]
        carries[bi] = if f == bi
            # a block asserted lossless, or shown to be, adds nothing; a
            # block which states its noise adds it whatever its loss
            statednoise(sb.block) || !(sb.block.noise isa Lossless ||
                provablylossless(sb.block))
        else
            carries[f]
        end
        carries[bi] || continue
        push!(blockindices, bi)
        push!(channelbase, nch)
        count = statednoise(sb.block) ? 2*sb.block.nports : sb.block.nports
        push!(channelcounts, count)
        nch += count
    end
    isempty(blockindices) && return nothing
    return ScatteringNoisePlan(blockindices, channelbase, channelcounts, nch,
        ssys.Nmodes)
end

"""
    scatteringnoisenames(plan::ScatteringNoisePlan,
        ssys::ScatteringStampSystem)

The name of each noise channel of the plan, for labelling the rows of a
keyed noise scattering matrix. A block with more than one port has one
channel per port, distinguished by a channel number, because the columns
of the factor of `I - S S'` mix the ports and no single port owns a channel.
The channels of the conjugate kind of a block which states its noise
follow its channels of the first kind, marked with a prime.
"""
function scatteringnoisenames(plan::ScatteringNoisePlan,
    ssys::ScatteringStampSystem)
    names = Vector{String}(undef, plan.Nchannels)
    for (e, bi) in enumerate(plan.blockindices)
        sb = ssys.blocks[bi]
        n = sb.block.nports
        for c in 1:n
            names[plan.channelbase[e]+c] = n == 1 ? sb.name :
                string(sb.name, "#", c)
        end
        if plan.channelcounts[e] == 2n
            for c in 1:n
                names[plan.channelbase[e]+n+c] = n == 1 ? string(sb.name, "'") :
                    string(sb.name, "#", c, "'")
            end
        end
    end
    return names
end

"""
    noisecovariance!(L, off, n, S, soff)

The commutator `I - S S'` of the noise wave of an `n` port block, twice
its covariance in the vacuum, into the length `n*n` column major block of
`L` at `off`, from the scattering matrix in the same layout at `soff` in
`S`.

Only the lower triangle is written, which is all
[`psdcholesky!`](@ref) reads: the covariance is Hermitian.
"""
@inline function noisecovariance!(L, off::Integer, n::Integer, S, soff::Integer)
    T = eltype(L)
    @inbounds for c in 1:n
        for p in c:n
            acc = p == c ? one(T) : zero(T)
            for l in 1:n
                acc -= S[soff + (l-1)*n + p]*conj(S[soff + (l-1)*n + c])
            end
            L[off + (c-1)*n + p] = acc
        end
    end
    return nothing
end

"""
    ScatteringNoiseWorkspace()

The scratch of [`scatteringnoisewaves!`](@ref): the scattering parameters
at the mode frequencies, the noise covariance and its factor in one flat
array, and the buffer of unsigned frequencies. Reused across frequencies
by one worker.
"""
mutable struct ScatteringNoiseWorkspace
    S::Array{Complex{Float64},3}
    # the covariance and its factor, flat and column major, so that the
    # factorization is the one the kernel runs
    L::Vector{Complex{Float64}}
    absws::Vector{Float64}
    # for a block which states its noise: the stated covariance at the
    # mode frequencies, and the covariance and factor of its channels of
    # the conjugate kind
    V::Array{Complex{Float64},3}
    M::Vector{Complex{Float64}}
end

function ScatteringNoiseWorkspace()
    return ScatteringNoiseWorkspace(
        Array{Complex{Float64},3}(undef, 0, 0, 0),
        Complex{Float64}[], Float64[],
        Array{Complex{Float64},3}(undef, 0, 0, 0), Complex{Float64}[])
end

"""
    scatteringnoisewaves!(noiseoutputwave, plan::ScatteringNoisePlan,
        ssys::ScatteringStampSystem, phiadj, wmodes, rowoffset,
        work = ScatteringNoiseWorkspace())

Write the noise output waves of the scattering block channels of `plan`
into the rows of `noiseoutputwave` after `rowoffset`, from the adjoint
solution `phiadj` at the mode frequencies `wmodes`.

The noise wave `n` of a block enters its constitutive equation as a source
in the auxiliary port current rows, so by the adjoint identity its
contribution to the output is that source contracted against those same rows
of the adjoint solution, weighted by the factor `L` of the commutator
`L L' = I - S S'`, which a channel's symmetrized noise then weighs:

    noiseoutputwave[channel c] = sqrt(abs(w)) sum_p L[p,c] i[p]

`phiadj` must be the solution of the *transposed* system, which is what
[`hblinsolve`](@ref) solves for its adjoint. The conjugated pump system,
which is the same matrix for a circuit without blocks, is not: it agrees with
the transposed system in the node flux rows and not in the auxiliary port
current rows, and on a non reciprocal block the two differ by the direction
the block transmits in, so contracting it would give a block which emits its
noise backwards.

A block which states its noise with a [`NoiseCovariance`](@ref) `V` has
its channels of the first kind weighted by the factor of `V + K/2` and,
in the rows after them, its channels of the conjugate kind by the factor
of `V - K/2`, with `K = I - S S'`, which [`checkblockdeclarations`](@ref)
has admitted at every mode frequency of the sweep, or which a completed
covariance meets by construction.
"""
function scatteringnoisewaves!(noiseoutputwave::AbstractMatrix,
    plan::ScatteringNoisePlan, ssys::ScatteringStampSystem,
    phiadj::AbstractMatrix, wmodes::AbstractVector, rowoffset::Integer,
    work::ScatteringNoiseWorkspace = ScatteringNoiseWorkspace())

    Nmodes = plan.Nmodes
    if length(wmodes) != Nmodes
        throw(DimensionMismatch(lazy"scatteringnoisewaves! received $(length(wmodes)) mode frequencies but the plan was built for $(Nmodes) modes."))
    end
    if size(noiseoutputwave,1) < rowoffset + plan.Nchannels*Nmodes
        throw(DimensionMismatch(lazy"`noiseoutputwave` has $(size(noiseoutputwave,1)) rows but the scattering block channels need $(rowoffset + plan.Nchannels*Nmodes)."))
    end
    for (e, bi) in enumerate(plan.blockindices)
        sb = ssys.blocks[bi]
        # the block is stored untyped, so the per port and per mode work
        # goes behind a function barrier; a pumped block's channels span
        # its modes and read which harmonic couples each pair
        if sb.block isa LinearizedScattering
            j = findfirst(==(bi), ssys.pumped)
            pumpedblocknoisewaves!(noiseoutputwave, sb.block, sb, wmodes,
                phiadj, rowoffset + plan.channelbase[e]*Nmodes, Nmodes,
                ssys.pumpedk[j])
        else
            # the scattering parameters of a definition the previous block
            # holds too are the ones the workspace has
            same = e > 1 && ssys.firstof[plan.blockindices[e-1]] == ssys.firstof[bi]
            blocknoisewaves!(noiseoutputwave, sb.block, sb, wmodes, phiadj,
                rowoffset + plan.channelbase[e]*Nmodes, Nmodes, work;
                evaluate = !same)
        end
    end
    return noiseoutputwave
end

"""
    pumpednoisematrices(block::LinearizedScattering, wmodes, K;
        complete = true)
    pumpednoisematrices(block::LinearizedScattering, rows, cols, K;
        complete = true)

The multi-mode matrices of a pumped block at the signed mode frequencies
`wmodes`, over the index `(p - 1)*Nmodes + m` of port `p` at mode `m`,
in the units of the solver's outputs, waves of photons per second: its
scattering matrix `S`, from its harmonic transfer functions on power
waves through the harmonic `K[m, n]` coupling each pair of modes (see
[`pumpedharmonics`](@ref)) and the square root of the frequency ratio;
the commutator `J - S J S'` of the noise its output needs, with `J` the
signs of the mode frequencies; and, for a block which states its noise,
the covariance `V` from its harmonic covariances, `V_{-k}(nu)` being
`V_k(nu - k wp)'`, or `nothing`. The rows and columns of a mode at zero
frequency are left zero, the wave normalization being singular there.
With the output modes `rows` and the input modes `cols` given apart,
`K[m, n]` coupling `rows[m]` to `cols[n]`, `S` is the block from the
inputs to the outputs, the commutator `J_rows - S J_cols S'` is that of
the outputs with every input which reaches them, and `V` is over the
outputs: what validates a set of outputs without truncating the inputs
they are fed by (see [`pumpedfamily`](@ref)). The covariance of a
block whose noise model is completed is the completed one, from
[`completedcovariance`](@ref), unless `complete = false` asks for the
covariance as stated.
"""
pumpednoisematrices(block::LinearizedScattering, wmodes::AbstractVector, K::AbstractMatrix{Int}; complete::Bool = true) =
    pumpednoisematrices(block, wmodes, wmodes, K; complete = complete)
function pumpednoisematrices(block::LinearizedScattering, rows::AbstractVector, cols::AbstractVector, K::AbstractMatrix{Int};
        complete::Bool = true)
    n = block.nports
    nr, nc = length(rows), length(cols)
    size(K) == (nr, nc) || throw(DimensionMismatch(lazy"the harmonic map has size $(size(K)) for $(nr) output and $(nc) input modes."))
    nk = length(block.harmonics)
    Hp = Array{Complex{Float64},4}(undef, n, n, nk, nc)
    Hn = Array{Complex{Float64},4}(undef, n, n, nk, nc)
    evaluatecoveredharmonics!(Hp, block, cols)
    evaluatecoveredharmonics!(Hn, block, -cols)
    S = zeros(Complex{Float64}, n*nr, n*nc)
    idxr = (p, m) -> (p-1)*nr + m
    idxc = (q, nn) -> (q-1)*nc + nn
    for m in 1:nr, nn in 1:nc
        (iszero(rows[m]) || iszero(cols[nn])) && continue
        k = K[m, nn]
        k == typemin(Int) && continue
        j = findfirst(==(abs(k)), block.harmonics)
        photon = sqrt(abs(cols[nn])/abs(rows[m]))
        for q in 1:n, p in 1:n
            h = conversionentry(Hp, Hn, k, j, p, q, nn)
            S[idxr(p, m), idxc(q, nn)] = photon*h
        end
    end
    Jr = Diagonal([iszero(rows[m]) ? 0.0 : sign(rows[m]) for p in 1:n for m in 1:nr])
    Jc = Diagonal([iszero(cols[nn]) ? 0.0 : sign(cols[nn]) for q in 1:n for nn in 1:nc])
    Kc = Matrix(Jr) - S*Jc*S'
    V = complete && block.noise isa NoiseCovariance && block.noise.completed ?
        completedcovariance(block, rows, cols) : statedcovariance(block, rows)
    return S, Kc, V
end

# the covariance a block states over the output modes `rows`, laid out
# over the modes and the ports as `pumpednoisematrices` lays out its
# multi-mode matrices, and `nothing` for a block which states none: the
# harmonic covariance of the difference of two modes where they are a
# harmonic apart, the negative harmonics from
# `V_{-k}(nu) = V_k(nu - k wp)'`, which makes the matrix Hermitian
# wherever each `V_0` is
function statedcovariance(block::LinearizedScattering, rows::AbstractVector)
    block.noise isa NoiseCovariance || return nothing
    n = block.nports
    nr = length(rows)
    nk = length(block.harmonics)
    Vp = Array{Complex{Float64},4}(undef, n, n, nk, nr)
    evaluatecoveredharmonics!(Vp, block, rows; covariance = true)
    V = zeros(Complex{Float64}, n*nr, n*nr)
    for m in 1:nr, nn in 1:nr
        (iszero(rows[m]) || iszero(rows[nn])) && continue
        d = rows[m] - rows[nn]
        k = round(Int, d/block.wp)
        (isharmonic(d, k, block.wp) && abs(k) in block.harmonics) || continue
        j = findfirst(==(abs(k)), block.harmonics)
        for q in 1:n, p in 1:n
            V[(p-1)*nr + m, (q-1)*nr + nn] = k >= 0 ? Vp[p, q, j, nn] : conj(Vp[q, p, j, m])
        end
    end
    return V
end

"""
    completedcovariance(block::LinearizedScattering, rows, cols)

The covariance of a pumped block whose noise model is completed, over
the output modes `rows` fed by the input modes `cols` of a solve: the
covariance the block states, completed to the commutation relations
(see [`completecovariance`](@ref)) over the ladder of the rows padded
by the noise model's `padding` multiples of the pump frequency on
either side, with every input which feeds it, and restricted to the
rows, so that the block's noise is one model whatever modes a solve
keeps, to the precision of the padding; plus the vacuum of the inputs
which feed the rows and are not among `cols`, `S_c S_c'/2` for the
scattering `S_c` from them, which a solve without those modes traces
out, so that the covariance meets the commutator of the rows over the
inputs the solve has.

Every row a solve asks for is completed, including one the block's data
does not reach, which scatters nothing and so absorbs everything and
carries the vacuum its commutator requires, as the stamp of the block
takes it. The block couples nothing between frequencies which are not a
multiple of the pump apart, so the rows are completed one ladder at a
time (see `pumpladders`), the negative part of a matrix of independent
blocks being the negative part of each; a block which does not convert
couples nothing along a ladder either and needs no padding around a row.
"""
function completedcovariance(block::LinearizedScattering, rows::AbstractVector, cols::AbstractVector)
    n = block.nports
    nr = length(rows)
    out = zeros(Complex{Float64}, n*nr, n*nr)
    nr == 0 && return out
    for g in pumpladders(block.wp, rows)
        ng = length(g)
        Vg = completedladder(block, Float64[rows[i] for i in g], cols)
        for mm in 1:ng, m in 1:ng, q in 1:n, p in 1:n
            out[(p-1)*nr + g[m], (q-1)*nr + g[mm]] = Vg[(p-1)*ng + m, (q-1)*ng + mm]
        end
    end
    return out
end

# the indices of the frequencies `nus` grouped into the ladders of the
# pump, the sets whose members are a multiple of `wp` apart, which is
# the only way a pumped block couples two frequencies, in the order the
# groups first appear. Two frequencies are on one ladder when their
# residues modulo the pump agree, so they are grouped by sorted residue
# rather than compared with one another, which a bath of many ladders
# would make quadratic; the residues lie in a half open interval of one
# pump frequency whose two ends are the same ladder, which is why the
# outermost groups can still be one
function pumpladders(wp::Real, nus::AbstractVector)
    tol = harmonictolerance*wp
    res = Float64[nu - round(nu/wp)*wp for nu in nus]
    groups = Vector{Int}[]
    for i in sortperm(res)
        if !isempty(groups) && abs(res[i] - res[first(groups[end])]) <= tol
            push!(groups[end], i)
        else
            push!(groups, [i])
        end
    end
    if length(groups) > 1 && abs(abs(res[first(groups[end])] - res[first(groups[1])]) - wp) <= tol
        append!(groups[1], pop!(groups))
    end
    foreach(sort!, groups)
    return sort!(groups; by = first)
end

# the modes the completion of one ladder of rows reads: the rows padded
# by the noise model's multiples of the pump frequency on either side,
# with frequencies within roundoff of one another taken as one, and no
# padding for a block which does not convert, since it couples nothing
# along a ladder. This is the whole domain the negative part is taken
# over, so it is the domain a covariance is checked on
function paddedladder(block::LinearizedScattering, rows::AbstractVector)
    wp = block.wp
    pad = maximum(block.harmonics) == 0 ? 0 : block.noise.padding
    out = Float64[]
    for w in sort(Float64[r + j*wp for r in rows for j in -pad:pad])
        (isempty(out) || !samefrequency(w, out[end], wp)) && push!(out, w)
    end
    return out
end

# the completed covariance of one ladder of rows, the body of
# completedcovariance over a set of frequencies the block couples
function completedladder(block::LinearizedScattering, rows::Vector{Float64}, cols::AbstractVector)
    n = block.nports
    wp = block.wp
    near(a, b) = samefrequency(a, b, wp)
    nr = length(rows)
    prows, pcols, pK = pumpedfamily(block, paddedladder(block, rows); reach = false, keep = true)
    S, Kc, V = pumpednoisematrices(block, prows, pcols, pK; complete = false)
    Vc = completecovariance(V, Kc)
    np, npc = length(prows), length(pcols)
    # every row is kept, so each is one of the padded rows
    index = Int[findfirst(r -> near(r, x), prows)::Int for x in rows]
    out = zeros(Complex{Float64}, n*nr, n*nr)
    # the inputs of the rows the solve lacks, whose vacuum is traced out
    absent = [nn for nn in 1:npc if !any(c -> near(c, pcols[nn]), cols)]
    for mm in 1:nr, m in 1:nr
        for q in 1:n, p in 1:n
            v = Vc[(p-1)*np + index[m], (q-1)*np + index[mm]]
            for nn in absent, pp in 1:n
                v += S[(p-1)*np + index[m], (pp-1)*npc + nn]*conj(S[(q-1)*np + index[mm], (pp-1)*npc + nn])/2
            end
            out[(p-1)*nr + m, (q-1)*nr + mm] = v
        end
    end
    return out
end

# the negative part of a Hermitian matrix, `-lambda v v'` summed over its
# negative eigenvalues, which is positive semidefinite
function negativepart(A::AbstractMatrix)
    e = eigen(Hermitian(Matrix{Complex{Float64}}(A)))
    return e.vectors*Diagonal([l < 0 ? -l : 0.0 for l in e.values])*e.vectors'
end

"""
    completecovariance(V, K)

The symmetrized covariance `V` completed to the commutation relations of
the commutator `K`: `V + neg(V - K/2) + neg(V + K/2)` with `neg` the
negative part, which makes `V - K/2` and `V + K/2` positive
semidefinite, so that the channels formed from them exist (see
[`NoiseCovariance`](@ref)); each addition is positive semidefinite and
vanishes where `V` already meets the relations. For `V = 0` it is
`|K|/2`, the least total noise a Gaussian channel with the map of `K`
can add for its output to obey the commutation relations, the least in
the trace, which is the `Ymin` of the quantum optics functions in the
basis of the modes; for a stated `V` the addition is sufficient and not
in general the least.
The negative part of a matrix is not that of its parts, so a pumped
block is completed over a padded ladder (see
[`completedcovariance`](@ref)).
"""
completecovariance(V::AbstractMatrix, K::AbstractMatrix) = V + negativepart(V - K/2) + negativepart(V + K/2)

# a factor `F F' = A` of a Hermitian positive semidefinite matrix by its
# eigendecomposition, of its Hermitian part, which the contract judged
# (see commutationmet!): every positive eigenvalue is kept, however small,
# since a block with little loss emits little noise and not none, and a
# negative one is roundoff or a violation the check before the solve
# admitted, and is taken as zero
function psdfactor(A::AbstractMatrix)
    e = eigen(Hermitian((A + A')/2))
    return e.vectors*Diagonal([l > 0 ? sqrt(l) : 0.0 for l in e.values])
end

"""
    checkpumpedblock(block::LinearizedScattering, wmodes, K, name, at)
    checkpumpedblock(block::LinearizedScattering, rows, cols, K, name, at)

Check the noise model of a pumped block over the signed mode frequencies
`wmodes` coupled by the harmonics `K`, or over the output modes `rows`
fed by the input modes `cols` (see [`pumpednoisematrices`](@ref)):
a declared [`Lossless`](@ref) requires `J - S J S'` to vanish there, to
the block's `atol` of the scale of the entry's row and column, and a
stated [`NoiseCovariance`](@ref) requires `V - K/2` and `V + K/2` to be
positive semidefinite (see [`commutationmet!`](@ref)), and a covariance
to have finite entries, Hermitian to the same tolerance (see
[`hermitianskew`](@ref)), the block's `atol` or the covariance's,
whichever is larger. Each row, a port at a mode, is held at its own
scale, the terms its diagonal entry is formed from (see
[`commutationscale`](@ref)), as an ordinary block's port is: a high gain
path loosens no other row's verdict. Throws otherwise, naming the block
`name` and the frequency `at`.

The covariance a completed noise model states is held to its entries
like any other, since the completion repairs a covariance and does not
stand in for one: what it adds is the negative part of a Hermitian
matrix, which is not defined for data that is neither. It is held to
them over the whole domain the completion reads, the modes of each
ladder padded by the noise model's multiples of the pump frequency (see
`paddedladder`), and not over the modes of the solve alone, since that
is the matrix the negative part is taken of; the completion then reads
data this has passed. Only the positive semidefiniteness a completed
model establishes is left unchecked, so such a block reads its stated
covariance alone and never assembles the scattering matrix it would be
completed against.
"""
checkpumpedblock(block::LinearizedScattering, wmodes::AbstractVector, K::AbstractMatrix{Int}, name, at) =
    checkpumpedblock(block, wmodes, wmodes, K, name, at)
function checkpumpedblock(block::LinearizedScattering, rows::AbstractVector, cols::AbstractVector, K::AbstractMatrix{Int}, name, at)
    if block.noise isa NoiseCovariance && block.noise.completed
        for g in pumpladders(block.wp, rows)
            prows = paddedladder(block, Float64[rows[i] for i in g])
            checkcovarianceentries(block, statedcovariance(block, prows), name,
                lazy"$(at), over the ladder from $(first(prows)) to $(last(prows)) rad/s its completion is formed on")
        end
        return nothing
    end
    S, Kc, V = pumpednoisematrices(block, rows, cols, K)
    r = commutationscales!(Vector{Float64}(undef, size(S, 1)), V, S)
    if isnothing(V)
        worst = hermitianskew(Kc, r, false)
        worst <= block.atol || throw(ArgumentError(lazy"the pumped block at $(name) declares noise = Lossless(), but at $(at) the largest entry of J - S J S' over the modes of the solve, with J the signs of the mode frequencies, is $(worst) of the scale of its row and column, against the block's atol of $(block.atol): a device with loss or gain states its noise with NoiseCovariance, and a fit states the noise its commutator requires."))
        return nothing
    end
    checkcovarianceentries(block, V, name, at, r)
    tol = declaredtolerance(block)
    commutationmet!(Vector{Complex{Float64}}(undef, length(r)^2), V, Kc, r, tol) && return nothing
    throw(ArgumentError(lazy"the stated covariance of the pumped block at $(name) is less than the commutation relations require at $(at): the smallest eigenvalue of V - K/2 or V + K/2, with K = J - S J S', J the signs of the mode frequencies and each row in units of its own scale, is $(commutationmargin(V, Kc, r)) against a tolerance of $(tol); see NoiseCovariance."))
end

# the entries a covariance must have wherever it is stated, finite and
# Hermitian, to the block's tolerance or the covariance's, whichever is
# larger, of the scale of each pair of rows (see hermitianskew): what the
# completion of a covariance assumes of it, and what the channels formed
# from one assume
function checkcovarianceentries(block::LinearizedScattering, V::AbstractMatrix, name, at,
        r = commutationscales!(Vector{Float64}(undef, size(V, 1)), V, nothing))
    all(isfinite, V) || throw(ArgumentError(lazy"the stated covariance of the pumped block at $(name) is not finite at $(at)."))
    skew = hermitianskew(V, r)
    skew <= declaredtolerance(block) || throw(ArgumentError(lazy"the stated covariance of the pumped block at $(name) is not Hermitian at $(at): the largest entry of V - V' over those modes, relative to the scale of its two rows, is $(skew); a covariance is Hermitian, V_{-k}(nu) = V_k(nu - k wp)'."))
    return nothing
end

# a provider at the signed frequencies its data covers, into
# `dest[:, :, i]`, and zero where it does not; compiled once for every
# provider, whose own method evaluates it
Base.@nospecializeinfer function evaluatecovered!(dest::AbstractArray{Complex{Float64},3},
        @nospecialize(p::AbstractMatrixProvider), ws::AbstractVector)
    n = size(dest, 1)
    fill!(dest, 0)
    inside = fill(false, length(ws))
    for i in eachindex(ws)
        inside[i] = providercovers(p, ws[i])
    end
    any(inside) || return dest
    buf = Array{Complex{Float64},3}(undef, n, n, count(inside))
    evaluateprovider!(buf, p, ws[inside])
    dest[:, :, inside] .= buf
    return dest
end

# the image of the signed frequency `nu` on the conjugate ladder of the
# harmonic `k`: the frequency whose harmonic covariance is the transpose
# of the one at `nu` (see conjugateladder)
ladderimage(k::Int, wp::Real, nu::Real) = -nu - k*wp

# a harmonic covariance of a block's stated noise at the signed
# frequencies `ws`, into `dest[:, :, i]`, zero where neither the
# frequency nor its image on the conjugate ladder is covered: the noise
# of a real wave obeys `V_k(-nu - k wp) = transpose(V_k(nu))` (see
# conjugateladder), so data of one sign states the noise at the other,
# which a covariance built from a solve needs, holding its rows at the
# modes of the solve and not at their conjugates; compiled once for every
# provider, as `evaluatecovered!` is
Base.@nospecializeinfer function evaluatecoveredcovariance!(dest::AbstractArray{Complex{Float64},3},
        @nospecialize(p::AbstractMatrixProvider), k::Int, wp::Real, ws::AbstractVector)
    n = size(dest, 1)
    fill!(dest, 0)
    inside, mirrored = fill(false, length(ws)), fill(false, length(ws))
    for i in eachindex(ws)
        inside[i] = providercovers(p, ws[i])
        mirrored[i] = !inside[i] && providercovers(p, ladderimage(k, wp, ws[i]))
    end
    if any(inside)
        buf = Array{Complex{Float64},3}(undef, n, n, count(inside))
        evaluateprovider!(buf, p, [ws[i] for i in eachindex(ws) if inside[i]])
        dest[:, :, inside] .= buf
    end
    if any(mirrored)
        buf = Array{Complex{Float64},3}(undef, n, n, count(mirrored))
        evaluateprovider!(buf, p, [ladderimage(k, wp, ws[i]) for i in eachindex(ws) if mirrored[i]])
        c = 0
        for i in eachindex(ws)
            mirrored[i] || continue
            c += 1
            dest[:, :, i] .= transpose(view(buf, :, :, c))
        end
    end
    return dest
end

# the harmonic transfer functions of a block, or with `covariance` the
# harmonic covariances of its stated noise, at the signed frequencies
# each harmonic's data covers, the harmonic `k` rotated by the pump phase,
# `cis(k*phase)`, and zero where the data does not reach, which the
# harmonic map of a family never reads. A covariance is read on the
# conjugate ladder as well, the relation carrying it there being the same
# at either sign of the rotation
function evaluatecoveredharmonics!(dest::AbstractArray{Complex{Float64},4}, block::LinearizedScattering,
        ws::AbstractVector; covariance::Bool = false)
    n = block.nports
    buf = Array{Complex{Float64},3}(undef, n, n, length(ws))
    for (j, k) in enumerate(block.harmonics)
        if covariance
            evaluatecoveredcovariance!(buf, block.noise.provider[j], k, block.wp, ws)
        else
            evaluatecovered!(buf, block.providers[j], ws)
        end
        dest[:, :, j, :] .= cis(k*block.phase) .* buf
    end
    return dest
end

# whether the block holds the entry from the input frequency `nu`
# through the signed harmonic `k`, read as the stamp reads it: the
# harmonic `k` at `nu`, or the conjugate of the harmonic `-k` at `-nu`
function entrycovered(block::LinearizedScattering, k::Int, nu::Real)
    j = findfirst(==(abs(k)), block.harmonics)
    isnothing(j) && return false
    return providercovers(block.providers[j], k >= 0 ? nu : -nu)
end

# whether the block's declaration reaches the output mode at `nu`: a
# stated covariance must hold its own row there, `V_0(nu)`, for the
# commutation relations to be checked, at the frequency or at its image
# on the conjugate ladder, `-nu`, which states the same row transposed
# (see conjugateladder); a completed covariance reaches every output the
# harmonics do, being zero where it holds no data and completed to what
# the commutator requires there
function outputcovered(block::LinearizedScattering, nu::Real)
    block.noise isa NoiseCovariance || return true
    block.noise.completed && return true
    p = block.noise.provider[1]
    return providercovers(p, nu) || providercovers(p, ladderimage(0, block.wp, nu))
end

"""
    conjugateladder(block::LinearizedScattering)

Check the stated harmonic covariances of a pumped block against the
conjugate ladder and throw where they disagree. The noise of a real
wave has the covariance between the conjugates of two modes equal to
the conjugate of the covariance between the modes, so the harmonic
covariances obey

    V_k(-nu - k wp) = transpose(V_k(nu)),

which is how the noise at a frequency a covariance holds no data at is
read from the data at its image (see [`NoiseCovariance`](@ref)). Where
a table holds both a knot and its image the two state the same noise
and must agree, to the block's `atol` or the covariance's, whichever is
larger, of the largest entry of the table; a constant covariance is its
own image and so is symmetric, a Hermitian one real. A rotation (see
[`RotatedMatrixProvider`](@ref)) is checked on the covariance it
returns, at the knots of the table it turns or at zero for a constant,
each with its image. A callable is what it is at each frequency and is
not checked.
"""
function conjugateladder(block::LinearizedScattering)
    block.noise isa NoiseCovariance || return nothing
    n = block.nports
    wp = block.wp
    atol = max(block.atol, block.noise.atol)
    for (j, k) in enumerate(block.harmonics)
        p = block.noise.provider[j]
        # a constant, or a rotation of one, meets the relation at every
        # frequency or at none, since a rotation turns the two sides of
        # it by phases whose difference does not depend on the frequency,
        # so it is checked at zero and its image, on what the provider
        # returns there: a constant of its own is its own image, and so
        # symmetric
        if unrotated(p) isa ConstantMatrixProvider
            M = Array{Complex{Float64},3}(undef, n, n, 2)
            evaluateprovider!(M, p, [0.0, ladderimage(k, wp, 0.0)])
            d = maximum(abs, view(M, :, :, 2) .- transpose(view(M, :, :, 1)))
            d <= atol*max(1.0, maximum(abs, M)) || throw(ArgumentError(lazy"the constant covariance of the harmonic $(k) is not that of a real wave: at the image of zero frequency on the conjugate ladder it differs from its transpose at zero by $(d), where the two state the same noise, V_k(-nu - k wp) = transpose(V_k(nu)), which makes a constant symmetric. State a covariance which depends on frequency as a table or a callable."))
            continue
        end
        nus = tableknots(p)
        isempty(nus) && continue
        images = [ladderimage(k, wp, nu) for nu in nus]
        both = findall(im -> holdsdata(p, im), images)
        isempty(both) && continue
        A = Array{Complex{Float64},3}(undef, n, n, length(both))
        B = Array{Complex{Float64},3}(undef, n, n, length(both))
        evaluateprovider!(A, p, [nus[i] for i in both])
        evaluateprovider!(B, p, [images[i] for i in both])
        scale = max(1.0, maximum(abs, A))
        for c in eachindex(both)
            d = maximum(abs, view(B, :, :, c) .- transpose(view(A, :, :, c)))
            d <= atol*scale || throw(ArgumentError(lazy"the stated covariance of the harmonic $(k) is not that of a real wave: at $(nus[both[c]]) rad/s and at its image $(images[both[c]]) rad/s on the conjugate ladder the table differs from its transpose by $(d) against the largest entry $(scale), where the two state the same noise, V_k(-nu - k wp) = transpose(V_k(nu)); raise atol to admit a discrepancy of the data."))
        end
    end
    return nothing
end

"""
    pumpedfamily(block::LinearizedScattering, nus; reach = true, keep = false)

The output modes a pumped block's data reaches from the frequencies
`nus`, every input mode which feeds them, and the harmonic coupling
each pair, as `(rows, cols, K)` for [`pumpednoisematrices`](@ref): the
outputs are the signed frequencies a harmonic of the block apart from
one of `nus`, or `nus` themselves with `reach = false`, into which the
block holds an entry from an input a harmonic apart that its data
covers, and at which a stated covariance holds its row, and the inputs
are every such input, which reach one harmonic further out than the
outputs where the data goes so far. Frequencies within roundoff of one
another are one mode, and `K[m, n]` is `typemin(Int)` where the block
holds no entry from `cols[n]` to `rows[m]`. Validating the outputs
against every input which reaches them, rather than one set of modes
against itself, keeps a truncation of the inputs at the edge of the set
from counting as a violation by the data.

With `keep` every frequency is an output whether the block's data
reaches it or not, which is how a completed covariance is formed (see
[`completedcovariance`](@ref)): a frequency the data does not reach is
one the block scatters nothing at, an output of the circuit all the
same, and its row of the commutator is the one it has there.
"""
function pumpedfamily(block::LinearizedScattering, nus; reach::Bool = true, keep::Bool = false)
    kmax = maximum(block.harmonics)
    wp = block.wp
    near(a, b) = samefrequency(a, b, wp)
    function dedupe(ws)
        out = Float64[]
        for w in sort(ws)
            (isempty(out) || !near(w, out[end])) && push!(out, w)
        end
        return out
    end
    reached = reach ? dedupe(Float64[nu + j*wp for nu in nus for j in -kmax:kmax]) : dedupe(Float64.(collect(nus)))
    rows = Float64[]
    entries = Tuple{Int,Float64,Int}[]
    for r in reached
        (keep || outputcovered(block, r)) || continue
        found = false
        for kk in block.harmonics, k in (kk == 0 ? (0,) : (kk, -kk))
            c = r - k*wp
            entrycovered(block, k, c) || continue
            found || push!(rows, r)
            found = true
            push!(entries, (length(rows), c, k))
        end
        (found || !keep) || push!(rows, r)
    end
    cols = dedupe(Float64[c for (_, c, _) in entries])
    K = fill(typemin(Int), length(rows), length(cols))
    for (m, c, k) in entries
        i = searchsortedfirst(cols, c)
        nn = i <= length(cols) && near(cols[i], c) ? i : i - 1
        K[m, nn] = k
    end
    return rows, cols, K
end

# whether a pumped block meets its declaration to `atol` over the signed
# output modes `rows` fed by the input modes `cols` through `K` (see
# pumpedfamily), or over one set of modes coupled by `K`, as
# checkpumpedblock holds it: `nothing` where it does, and otherwise the
# violation in units of the scale of each row, the largest entry of
# `J - S J S'` for a declared lossless block, and the larger of the
# Hermitian skew of a stated covariance and how far below zero the
# smallest eigenvalue of `V - K/2` or `V + K/2` falls
pumpedviolation(block::LinearizedScattering, wmodes::AbstractVector, K::AbstractMatrix{Int}, atol::Real) =
    pumpedviolation(block, wmodes, wmodes, K, atol)
function pumpedviolation(block::LinearizedScattering, rows::AbstractVector, cols::AbstractVector,
        K::AbstractMatrix{Int}, atol::Real)
    isempty(rows) && return nothing
    S, Kc, V = pumpednoisematrices(block, rows, cols, K)
    r = commutationscales!(Vector{Float64}(undef, size(S, 1)), V, S)
    if isnothing(V)
        worst = hermitianskew(Kc, r, false)
        return worst <= atol ? nothing : worst
    end
    skew = hermitianskew(V, r)
    skew <= atol && commutationmet!(Vector{Complex{Float64}}(undef, length(r)^2), V, Kc, r, atol) &&
        return nothing
    return max(skew, -commutationmargin(V, Kc, r))
end

"""
    pumpedblocknoisewaves!(noiseoutputwave, block::LinearizedScattering, sb,
        wmodes, phiadj, rowoffset, Nmodes, K)

The noise output waves of the channels of a pumped block which states
its noise, into the rows of `noiseoutputwave` after `rowoffset`, as
`blocknoisewaves!` does for a block which does not convert.

The block's noise is one wave over all its ports and modes at once, of
covariance `V` and commutator `K = J - S J S'` (see
[`pumpednoisematrices`](@ref)), so its channels are the columns of the
factors of `V + K/2`, which emit like modes in their vacuum, and of
`V - K/2`, which emit like their conjugates, each channel carrying the
vacuum's half photon; each column spans the
port current rows of every mode. The block has `2 nports` channel slots
of `Nmodes` rows each in the noise scattering matrix, and the columns
are laid out over those rows, a column per row, the first `nports`
slots holding the first kind and the rest the second, so that every row
is one channel; their sign kinds are fixed (see
[`noisechannelsigns`](@ref)). Each row is the contraction of its column
against the adjoint solution over all the block's rows, with the square
root of each mode's frequency, and is multiplied by the sign of its own
row's mode frequency, which the adjoint route's sign (see
[`adjointnoisesigns!`](@ref)) then undoes, so that after it the entry
carries the sign of the output port mode's frequency, as the entry of a
lumped channel does.
"""
function pumpedblocknoisewaves!(noiseoutputwave::AbstractMatrix,
    block::LinearizedScattering, sb::StampedScatteringBlock,
    wmodes::AbstractVector, phiadj::AbstractMatrix, rowoffset::Integer,
    Nmodes::Integer, K::AbstractMatrix{Int})

    n = block.nports
    N = n*Nmodes
    nrhs = size(phiadj, 2)
    S, Kc, V = pumpednoisematrices(block, wmodes, K)
    # the factors by eigendecomposition: the covariance of a block with a
    # few internal channels is far from full rank, and the pivot rule of
    # the triangular factor cannot tell a pivot of roundoff from a small
    # one, where an eigenvalue can; the covariance was checked against
    # the commutator before the sweep (see checkpumpedblockmodels)
    L = psdfactor(V .+ Kc ./ 2)
    M = psdfactor(V .- Kc ./ 2)
    @inbounds for kind in 1:2
        F = kind == 1 ? L : M
        for c in 1:N
            # the slot and the row of column c: the first nports slots
            # hold the first kind
            row = rowoffset + ((kind-1)*n)*Nmodes + (c-1) + 1
            mrow = (c-1) % Nmodes + 1
            srow = sign(wmodes[mrow])
            for k in 1:nrhs
                acc = zero(Complex{Float64})
                for p in 1:n, m in 1:Nmodes
                    acc += sqrt(abs(wmodes[m]))*F[(p-1)*Nmodes + m, c]*
                        phiadj[sb.auxbase + (p-1)*Nmodes + m, k]
                end
                # the sign of the row's own mode, which the adjoint route's
                # sign for the row undoes
                noiseoutputwave[row, k] = srow*acc
            end
        end
    end
    return noiseoutputwave
end

# the noise output waves of one block, behind a function barrier because
# the block is stored untyped: its data at the modes, the one step which
# reads its providers, and the formula of `scatteringnoisewaves!`, which
# reads the data alone (blockdatanoisewaves!)
function blocknoisewaves!(noiseoutputwave::AbstractMatrix,
    block::ScatteringParameters, sb::StampedScatteringBlock,
    wmodes::AbstractVector, phiadj::AbstractMatrix, rowoffset::Integer,
    Nmodes::Integer, work::ScatteringNoiseWorkspace; evaluate::Bool = true)

    n = block.nports
    stated = statednoise(block)
    if size(work.S) != (n, n, Nmodes)
        work.S = Array{Complex{Float64},3}(undef, n, n, Nmodes)
        resize!(work.L, n*n)
    end
    evaluate && evaluatescattering!(work.S, block, wmodes, work.absws)
    if stated
        if size(work.V) != (n, n, Nmodes)
            work.V = Array{Complex{Float64},3}(undef, n, n, Nmodes)
            resize!(work.M, n*n)
        end
        evaluatecovariance!(work.V, block, wmodes, work.absws)
        block.noise.completed && completestated!(work.V, work.S)
    end
    return blockdatanoisewaves!(noiseoutputwave, n, stated, sb, wmodes, phiadj, rowoffset, Nmodes, work, noiseatol(block))
end

"""
    noiseatol(block)

The tolerance the noise of `block` was admitted to, which its factors are
formed at where its data lies below zero within it: the covariance's
`atol` for a block which states its noise, and the block's own otherwise
(see [`checkblockcontract`](@ref)).
"""
noiseatol(block::ScatteringParameters) = statednoise(block) ? block.noise.atol : block.atol
noiseatol(block::LinearizedScattering) = declaredtolerance(block)

# the noise output waves of a block of `n` ports from its scattering
# parameters at the modes, and its stated covariance there where it
# states one, which `work` holds (see blocknoisewaves!)
function blockdatanoisewaves!(noiseoutputwave::AbstractMatrix, n::Int, stated::Bool,
    sb::StampedScatteringBlock, wmodes::AbstractVector, phiadj::AbstractMatrix, rowoffset::Integer,
    Nmodes::Integer, work::ScatteringNoiseWorkspace, atol::Float64)

    nrhs = size(phiadj, 2)
    S = work.S
    L = work.L
    M = work.M
    for m in 1:Nmodes
        # the factors of the channels, in the flat layout the kernel of
        # the device path uses so that the two compute the same channels
        soff = (m-1)*n*n
        if stated
            statednoisefactors!(L, 0, M, 0, n, S, soff, work.V, soff, atol)
        else
            passivenoisefactor!(L, 0, n, S, soff, atol)
        end
        # the noise wave enters the constitutive equation as the source
        # `2n` of the auxiliary port current rows, in the sqrt(power)
        # normalization of the hybrid stamp; `sqrt(abs(w))` carries it to
        # the sqrt(photons/second) normalization the outputs are in
        kw = sqrt(abs(wmodes[m]))
        @inbounds for k in 1:nrhs
            for c in 1:n
                acc = zero(Complex{Float64})
                for p in 1:n
                    acc += L[(c-1)*n + p]*
                        phiadj[sb.auxbase + (p-1)*Nmodes + m, k]
                end
                noiseoutputwave[rowoffset + (c-1)*Nmodes + m, k] = kw*acc
            end
            stated || continue
            for c in 1:n
                acc = zero(Complex{Float64})
                for p in 1:n
                    acc += M[(c-1)*n + p]*
                        phiadj[sb.auxbase + (p-1)*Nmodes + m, k]
                end
                noiseoutputwave[rowoffset + (n+c-1)*Nmodes + m, k] = kw*acc
            end
        end
    end
    return noiseoutputwave
end

# the stated covariance of an ordinary block at every mode completed to
# the commutation relations of its scattering matrix there (see
# completecovariance), for a block whose covariance is completed
function completestated!(V::AbstractArray{<:Complex,3}, S::AbstractArray{<:Complex,3})
    n = size(S, 1)
    for m in axes(S, 3)
        Sm = view(S, :, :, m)
        K = Matrix{Complex{Float64}}(I, n, n) - Sm*Sm'
        V[:, :, m] .= completecovariance(view(V, :, :, m), K)
    end
    return V
end

"""
    passivenoisefactor!(L, off, n, S, soff, atol)

The factor of the commutator `I - S S'` of the noise wave of a block which
does not state its noise, by [`psdcholesky!`](@ref), into the length
`n*n` block of `L` at `off`, from the scattering matrix in the same
layout at `soff` in `S`. A commutator the block's `atol` admitted below
zero (see [`passivitymet!`](@ref)) is factored as the matrix it was
admitted on, `atol` and the rounding of the factorization
([`admittedshift`](@ref)) of each row's scale added to the diagonal, so
that the noise of a row errs by at most that and the factor does not
divide by a raised pivot. Returns whether the commutator was semidefinite to
rounding.
"""
@inline function passivenoisefactor!(L, off::Integer, n::Integer, S, soff::Integer, atol)
    noisecovariance!(L, off, n, S, soff)
    psdcholesky!(L, off, n) && return true
    noisecovariance!(L, off, n, S, soff)
    psdcholesky!(L, off, n, admittedshift(real(eltype(L))(atol), n))
    return false
end

"""
    statednoisefactors!(L, lo, M, mo, n, S, soff, V, voff, atol)

The factors of the channels of an `n` port block which states its noise,
from its scattering matrix at `soff` in `S` and its stated covariance at
`voff` in `V`, each a length `n*n` column major block: the triangular
factor of `V + K/2` into the block of `L` at `lo` and that of `V - K/2`
into the block of `M` at `mo`, with `K = I - S S'` and `V` read as its
Hermitian part, the matrices [`commutationmet!`](@ref) judges, by
[`psdcholesky!`](@ref) at the scale of each port's terms,
`|V[c,c]| + (1 + sum_l |S[c,l]|^2)/2` and at least one. `L` and `M` may
be one array. A covariance the contract admitted below zero is factored
as the matrices it was admitted on, `atol` and the rounding of the
factorization ([`admittedshift`](@ref)) of each row's scale added to the
diagonal, so that what a port emits errs by at most that. Returns
whether both were semidefinite to rounding.
"""
@inline function statednoisefactors!(L, lo::Integer, M, mo::Integer, n::Integer, S, soff::Integer,
        V, voff::Integer, atol)
    T = real(eltype(L))
    # the type is read from the captured array, not captured itself, so
    # that the closure infers on every Julia the device kernels compile on
    scale = c -> begin
        g = one(real(eltype(L)))
        @inbounds for l in 1:n
            g += abs2(S[soff + (l-1)*n + c])
        end
        max(one(g), abs(real(@inbounds V[voff + (c-1)*n + c])) + g/2)
    end
    ok = true
    for pass in 1:2
        noisecovariance!(L, lo, n, S, soff)
        @inbounds for c in 1:n, p in c:n
            k = L[lo + (c-1)*n + p]
            v = (V[voff + (c-1)*n + p] + conj(V[voff + (p-1)*n + c]))/2
            L[lo + (c-1)*n + p] = v + k/2
            M[mo + (c-1)*n + p] = v - k/2
        end
        shift = pass == 1 ? zero(T) : admittedshift(T(atol), n)
        ok = psdcholesky!(L, lo, n, scale, shift) & psdcholesky!(M, mo, n, scale, shift)
        ok && break
    end
    return ok
end

"""
    checkblockdeclarations(ssys::Union{Nothing,ScatteringStampSystem}, w,
        wpumpmodes; covariances = true)

Hold every block of `ssys` which does not convert to what it declares
(see [`checkblockcontract`](@ref)), to its own `atol`, at the frequencies
the sweep solves at, every signal frequency at every pump mode, where its
construction could not: wherever a callable is evaluated, beyond the
knots of a table, and wherever a block which states its noise is read,
since its covariance and its scattering matrix meet in the commutation
relations, which construction checks only at a sample holding both.
Throws where the data is not what the block declares: a block which is
not passive unless it states its noise, one declared [`Lossless`](@ref)
which is not unitary, or a covariance less than the commutation
relations require.

Each definition is checked once, whatever its instances. Runs at every
solve, whether or not a noise output is asked for: a block is accepted
or refused on its declaration and not on the outputs. A pumped block is
checked by [`checkpumpedblockmodels`](@ref). With `covariances = false`, for
the pump solve, which reads no covariance, a block which states its noise
is left to the sweep.
"""
function checkblockdeclarations(ssys::Union{Nothing,ScatteringStampSystem},
    w, wpumpmodes; covariances::Bool = true)

    isnothing(ssys) && return nothing
    ws = Float64[w[i] + m for i in eachindex(w) for m in wpumpmodes]
    # the zero frequency rows are i = 0 or the direct current relation of
    # the block, which is checked where it is read (`dcblockdescriptor`)
    filter!(!iszero, ws)
    absws = Float64[]
    for (bi, sb) in enumerate(ssys.blocks)
        (sb.block isa LinearizedScattering || ssys.firstof[bi] != bi) && continue
        (covariances || !statednoise(sb.block)) || continue
        checkdeclaration(sb.block, sb.name, ws, absws)
    end
    return nothing
end

# behind a function barrier, since the block is stored untyped: the
# frequencies of `ws` at which the construction of `block` did not hold
# its data to the declaration, a few at a time, so that a block of many
# ports over a long sweep holds little at once. It takes the block
# unspecialized, compiled once for every block: what the block declares is
# read once, and its data through `evaluatescattering!`, which is all a new
# kind of block compiles.
Base.@nospecializeinfer function checkdeclaration(@nospecialize(block::ScatteringParameters), name, ws, absws)
    unchecked = uncheckedfrequencies(block, ws)
    isempty(unchecked) && return nothing
    n = block.nports
    stated = statednoise(block)
    lossless, atol = block.noise isa Lossless, noiseatol(block)::Float64
    completed = stated && block.noise.completed::Bool
    chunk = 64
    S = Array{Complex{Float64},3}(undef, n, n, min(chunk, length(unchecked)))
    V = stated ? similar(S) : nothing
    # scratch of the tests, which the frequencies share
    W, K = Vector{Complex{Float64}}(undef, n*n), Matrix{Complex{Float64}}(undef, n, n)
    r = Vector{Float64}(undef, n)
    for lo in 1:chunk:length(unchecked)
        wc = view(unchecked, lo:min(lo + chunk - 1, length(unchecked)))
        Sc = view(S, :, :, 1:length(wc))
        evaluatescattering!(Sc, block, wc, absws)
        stated && evaluatecovariance!(view(V, :, :, 1:length(wc)), block, wc, absws)
        for k in eachindex(wc)
            Sk = view(Sc, :, :, k)
            Vk = isnothing(V) ? nothing : view(V, :, :, k)
            met = !isnothing(Vk) ? statednoisemet!(W, K, r, Vk, Sk, atol, completed) :
                lossless ? unitaritydeviation(Sk) <= atol : passivitymet!(W, Sk, atol)
            met || checkblockcontract(block, Sk, Vk, wc[k]; name = name, remedy = interpolationremedy(block))
        end
    end
    return nothing
end

# The signed frequencies of `ws` at which the construction of `block` did
# not hold its data to what the block declares (see `checkstoreddata` and
# `checkbeyondsamples`): none for a realization and a line, whose
# passivity or unitarity holds over the whole axis, and for a stored table
# declared lossless, which is bounded between and beyond its knots; those
# beyond the knots of a constant or of a table interpolated linearly,
# whose samples were checked and whose chords between them are passive,
# the passive matrices being a convex set; and every one for any other
# interpolant, which no form keeps passive between passive samples, for a
# callable, and for a block which states its noise.
Base.@nospecializeinfer function uncheckedfrequencies(@nospecialize(block::ScatteringParameters), ws)
    statednoise(block) && return collect(Float64, ws)
    p = unrotated(block.provider)
    (p isa RationalScatteringProvider || p isa TransmissionLineProvider) && return Float64[]
    isstored(p) || return collect(Float64, ws)
    block.noise isa Lossless && return Float64[]
    chordal(p) || return collect(Float64, ws)
    return unheldfrequencies(p, block.negative_frequency isa Native, ws)
end
# whether a stored provider takes its values between samples on the chords
# between them
chordal(p::ConstantMatrixProvider) = true
chordal(p::TabulatedMatrixProvider) = p.interpolation == :linear
chordal(p::PiecewiseTabulatedProvider) = all(chordal, p.tables)
# what a refusal of the data `block` holds between its samples adds: what
# makes a table pass there
interpolationremedy(block::ScatteringParameters) =
    isstored(block.provider) && !statednoise(block) && !chordal(unrotated(block.provider)) ?
    " The table is held wherever its interpolant is read, and a cubic through passive samples can exceed them. Sample it more finely, or state its accuracy as `atol`; interpolation = :linear keeps passive samples passive, at a larger error." : ""
# the frequencies of `ws` at which the stored provider `p` holds no data,
# read at the signed frequency for a natively signed block and at its
# magnitude otherwise
unheldfrequencies(p, native::Bool, ws) = Float64[w for w in ws if !holdsdata(p, native ? w : abs(w))]

"""
    checkpumpedblockmodels(ssys::Union{Nothing,ScatteringStampSystem}, w,
        wpumpmodes)

Check what every pumped block of `ssys` declares, its losslessness or
its stated covariance, over the modes of the solve at each signal
frequency (see [`checkpumpedblock`](@ref)), and throw where it is not
met. The sweep's modes are the one place the multi-mode matrices of a
pumped block are known, and the family its noise is completed over.
Runs at every solve, whether or not a noise output is asked for, since
a lossless pumped block emits nothing only if it is lossless: a block
is accepted or refused on its declaration and not on the outputs. A
block whose covariance is completed has what it states checked for
finite, Hermitian entries and the relations it meets by construction
left alone. Each definition is checked once, whatever its instances.
"""
function checkpumpedblockmodels(ssys::Union{Nothing,ScatteringStampSystem}, w,
    wpumpmodes)

    isnothing(ssys) && return nothing
    wmodes = zeros(Float64, length(wpumpmodes))
    for (bi, sb) in enumerate(ssys.blocks)
        (sb.block isa LinearizedScattering && ssys.firstof[bi] == bi) || continue
        j = findfirst(==(bi), ssys.pumped)
        for i in eachindex(w)
            wmodes .= w[i] .+ wpumpmodes
            checkpumpedblock(sb.block, wmodes, ssys.pumpedk[j], sb.name, lazy"the signal frequency $(w[i]) rad/s")
        end
    end
    return nothing
end

"""
    noisechanneltemperatures(psc::CompiledCircuit,
        noiseportimpedanceindices, noiseplan, ssys, temperature)

The temperature of each row of the noise scattering matrix, in the order
[`noisechannelnames`](@ref) gives them.

`temperature` is the analysis default, which every dissipative element takes
unless it states one of its own. A lumped component states it as
`Resistor(R; temperature = T)` and a [`ScatteringParameters`](@ref) as
`noise = ThermalEquilibrium(T)`, both of which are recorded by
[`compile`](@ref) as it lowers the circuit; a component which states
none takes the default.

The channels of a block which states its noise with a
[`NoiseCovariance`](@ref) are at zero temperature: the covariance it
states is the whole of its noise, which the vacuum's half photon on each
of its channels gives back (see [`ScatteringNoisePlan`](@ref)).
"""
function noisechanneltemperatures(psc, noiseportimpedanceindices, noiseplan,
    ssys, temperature)

    stated = psc.componenttemperatures
    # a stated temperature was checked when its component was built
    ts = Float64[haskey(stated, i) ? Float64(stated[i]) :
        Float64(temperature) for i in noiseportimpedanceindices]
    isnothing(noiseplan) && return ts
    # a block states its temperature on its own noise model
    for (e, bi) in enumerate(noiseplan.blockindices)
        sb = ssys.blocks[bi]
        t = sb.block.noise isa ThermalEquilibrium ?
            Float64(sb.block.noise.temperature) :
            statednoise(sb.block) ? 0.0 : Float64(temperature)
        for _ in 1:noiseplan.channelcounts[e]
            push!(ts, t)
        end
    end
    return ts
end

"""
    noisechannelsigns(noiseportimpedanceindices, noiseplan, ssys)

The sign kind of each channel of the noise scattering matrix in the
commutation relations, in the order [`noisechannelnames`](@ref) gives
them, or `nothing` when every channel is of the first kind: `1` for a
channel which emits like a mode in its vacuum, whose rows count with
the sign of their mode frequency; `-1` for a channel of the conjugate
kind, the second half of the channels of a block which states its noise
(see [`ScatteringNoisePlan`](@ref)), whose rows count with the opposite
sign, since what it emits is the conjugate of a mode; and `2` and `-2`
for the channels of a pumped block which states its noise, which span
all its modes at once, so that every row of one counts with the fixed
sign of its kind (see [`pumpedblocknoisewaves!`](@ref)). A lumped channel
is given the first kind here; its kind at each mode, the conjugate kind
where it is active there, is decided by [`noiserowkinds!`](@ref).
"""
function noisechannelsigns(noiseportimpedanceindices, noiseplan, ssys)
    isnothing(noiseplan) && return nothing
    any(e -> statednoise(ssys.blocks[noiseplan.blockindices[e]].block),
        eachindex(noiseplan.blockindices)) || return nothing
    signs = ones(Float64, length(noiseportimpedanceindices))
    for (e, bi) in enumerate(noiseplan.blockindices)
        block = ssys.blocks[bi].block
        n = block.nports
        count = noiseplan.channelcounts[e]
        fixed = block isa LinearizedScattering ? 2.0 : 1.0
        for c in 1:count
            push!(signs, c > n ? -fixed : fixed)
        end
    end
    return signs
end

"""
    noisechannelnames(componentnames, noiseportimpedanceindices, noiseplan,
        ssys)

The name of each row of the noise scattering matrix: the dissipative lumped
components first, then the channels of the dissipative scattering blocks.
"""
function noisechannelnames(componentnames, noiseportimpedanceindices,
    noiseplan, ssys)
    names = String[String(componentnames[i]) for i in noiseportimpedanceindices]
    isnothing(noiseplan) && return names
    return vcat(names, scatteringnoisenames(noiseplan, ssys))
end
