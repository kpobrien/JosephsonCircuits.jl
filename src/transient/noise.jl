# The physical baths of a transient circuit: one independent equilibrium
# bath per matched port termination and per finite internal resistor, the
# amplitudes of the Norton currents that represent one quadrature pair of
# a bath at one frequency, and the accumulation of covariance and
# commutator from responses. The port owned resistor is the external
# environment, not a second internal source. The noise itself is
# [`transientnoise`](@ref), the tangent or the adjoint of the recorded
# steps driven at the baths.

"""
    TransientNoiseBath

One bath: its name, the rows of the equations its source enters with
its weights there, the port it terminates (zero otherwise), its
resistance (zero for a block channel) and its temperature. A resistor's
source is a Norton current delivered to the node at its first terminal
and drawn from the node at its second, the opposite sense of a
`CurrentSource` there, which its noise does not see; a port's is
delivered to the port's first (positive) terminal and drawn from its
second, the port's own source convention, so the current enters the port
wave as a port source's does; a block channel's source is an emitted
noise wave, a combination of the block's ports weighted by an
eigenvector of `I - S S'` times the square root of its eigenvalue, or
one port of a block whose channels are correlated by a group (see
[`TransientNoiseBaths`](@ref)), entering the port current rows as the
source `2 eta` of the hybrid equation. [`transientinjection`](@ref)
builds the columns.
"""
struct TransientNoiseBath
    name::String
    # the rows of the equations the bath's source enters and its weights
    # there: a resistor's Norton current into its two nodes, a block
    # channel's emitted wave into the block's port current rows
    rows::Vector{Int}
    weights::Vector{Float64}
    port::Int
    # the resistance of a resistor bath, or zero for a wave channel
    resistance::Float64
    temperature::Float64
end

"""
    TransientNoiseBaths

The baths of a [`TransientProblem`](@ref), from [`transientnoisebaths`](@ref).
"""
struct TransientNoiseBaths
    problem::TransientProblem
    channels::Vector{TransientNoiseBath}
    # the groups of channels whose covariance is contracted directly
    # rather than factored into independent channels: the ports of a
    # rational block, whose scattering matrix at a frequency gives the
    # commutator `I - S S'` of its emitted wave, and of a block which
    # states its noise with a NoiseCovariance, whose covariance and
    # commutator differ; as channels `first:last` of the list, and the
    # block
    groups::Vector{@NamedTuple{channels::UnitRange{Int}, block::Int}}
end
Base.length(b::TransientNoiseBaths) = length(b.channels)

# the scattering matrix of a group's block at the angular frequency `w`
# and the commutator `I - S S'` of its emitted wave; a block in
# equilibrium, a rational one, was proved passive at every frequency by
# its construction, to its own tolerance
function groupcovariance(baths::TransientNoiseBaths, group, w)
    b = baths.problem.blocks[group.block]
    S = zeros(ComplexF64, length(b.signal), length(b.signal), 1)
    evaluateprovider!(S, b.definition.provider, [w])
    S1 = S[:, :, 1]
    return S1, Hermitian(I - S1*S1')
end

# The symmetrized covariance and the commutator of a group's emitted
# wave at the angular frequency `w`, in quanta, where a vacuum channel has the
# variance 1/2, the normalization of both solvers: for a block in
# equilibrium the commutator `K = I - S S'` and `(nbar + 1/2) K`, and for
# a block which states its noise `K` and `V`, with `V` held to the minimum
# the commutator requires, `V - K/2` and `V + K/2` positive semidefinite,
# at this frequency, since a callable cannot be checked before, or
# completed to it (see NoiseCovariance).
function groupnoise(baths::TransientNoiseBaths, group, w)
    b = baths.problem.blocks[group.block]
    S, K = groupcovariance(baths, group, w)
    noise = b.definition.noise
    if noise isa NoiseCovariance
        V = zeros(ComplexF64, length(b.signal), length(b.signal), 1)
        evaluatecovariance!(V, b.definition, [w])
        # the block's contract, which the linearized solver holds it to,
        # and its Hermitian part, which the contract judges
        V1 = view(V, :, :, 1)
        checkblockcontract(b.definition, S, V1, w; name = b.path)
        Vh = Hermitian((V1 + V1')/2)
        noise.completed && return Matrix(completecovariance(Vh, Matrix(K))), Matrix(K)
        return Matrix(Vh), Matrix(K)
    end
    thermal = thermalnoise(w, baths.channels[first(group.channels)].temperature)
    return thermal .* Matrix(K), Matrix(K)
end

"""
    transientnoisebaths(problem; temperature = 0.0)

The independent equilibrium baths of a circuit in time: every matched,
port owned termination is one external bath, every finite internal
resistor one internal bath, a negative one an inverted bath whose
commutator has the opposite sign, and every lossy constant scattering block the
independent channels of its emitted noise wave, whose covariance is
`(nbar + 1/2)(I - S S')` (Bosma's relation, as the linearized solver has
it), one channel per positive eigenvalue of the commutator `I - S S'`, while a rational block, whose `S`
depends on frequency, has one channel per port, correlated by its group
at each bath frequency; from the compiler's termination
ownership, the bound values, the component temperatures and the
blocks' noise models, `ThermalEquilibrium(T)` stating a block's
temperature, `Passive()` taking the default, `Lossless()` asserting the
block emits nothing, which is checked, and `NoiseCovariance(V)` stating
the noise outright, as an amplifier given by its scattering parameters
does: such a block's ports are channels correlated by its group, whose
covariance is `V` and whose commutator is `I - S S'`, so the block adds
the noise it states, held to the minimum the commutation relations
require, and its output obeys them; a pumped block which states its
noise is a group whose channels are correlated across the bath
frequencies its harmonics relate (see [`PairLadder`](@ref)), and one
declared lossless is no bath. `temperature` is the default in kelvin
of every internal resistor and block, which a component's own stated
temperature overrides; a port's termination is a bath at its own
temperature, zero unless `MatchedTermination(temperature = T)` states
one, which the analysis temperature does not change. Every port must own
a matched finite termination; an open resistor adds no bath. The same
temperatures and models set the noise of [`hblinsolve`](@ref), so the
two solvers compare at any temperature.
"""
function transientnoisebaths(p::TransientProblem; temperature = 0.0)
    c, vvn = p.circuit, p.matrices.vvn
    t = checktemperature(temperature, "the keyword `temperature`")
    channels = TransientNoiseBath[]
    groups = @NamedTuple{channels::UnitRange{Int}, block::Int}[]
    for (j, port) in enumerate(p.ports)
        isapprox(p.portconductances[j]*p.portimpedances[j], 1; rtol = 1e-12) || throw(ArgumentError(
            lazy"port $(port.number) needs its own matched termination for a bath."))
        push!(channels, TransientNoiseBath("port $(port.number)", noderows(p.portpositive[j], p.portnegative[j])...,
            j, p.portimpedances[j], port.bath))
    end
    for k in noiseindices(c, vvn)
        c.componenttypes[k] == :R || throw(ArgumentError("the transient baths are real resistors and scattering blocks."))
        r = vvn[k]
        isfinite(r) || continue
        push!(channels, TransientNoiseBath(c.componentnames[k], noderows(c.nodeindices[1, k] - 1, c.nodeindices[2, k] - 1)...,
            0, r, get(c.componenttemperatures, k, t)))
    end
    # A block emits the noise its loss requires, the wave with commutator
    # I - S S' and covariance (nbar + 1/2)(I - S S') per Bosma, as the
    # linearized solver computes it: the independent channels are the
    # eigenvectors of the commutator scaled by the square roots of its
    # eigenvalues, each entering the block's
    # port current rows as the source 2 eta of the hybrid equation. A
    # block declared lossless emits nothing, which its construction proved
    # to its own tolerance, or the checks of a pumped block's family do
    # (see `checkpumpedblocks`). A block which states its noise emits the
    # covariance it states, whose commutator is that of its loss or gain.
    for (k, b) in enumerate(p.blocks)
        noise = b.definition.noise
        noise isa Lossless && continue
        K = Symmetric(I - b.S*transpose(b.S))
        temp = noise isa ThermalEquilibrium ? Float64(noise.temperature) : noise isa NoiseCovariance ? 0.0 : t
        n = length(b.signal)
        if size(b.A, 1) > 0 || noise isa NoiseCovariance
            # a rational block's covariance depends on frequency, and a
            # stated covariance and its commutator differ: one channel
            # per port, correlated by the group's covariance and
            # commutator in the contraction, and for a pumped block with
            # the pairs of bath frequencies its noise over their family
            # correlates
            first = length(channels) + 1
            for q in 1:n
                push!(channels, TransientNoiseBath(string(b.path, " port ", q), [b.auxbase + q], [2.0], 0, 0.0, temp))
            end
            push!(groups, (channels = first:first + n - 1, block = k))
            continue
        end
        values, vectors = eigen(K)
        for c in 1:n
            values[c] > 1e-12 || continue
            push!(channels, TransientNoiseBath(string(b.path, " channel ", c), collect(b.auxbase + 1:b.auxbase + n),
                2sqrt(values[c]) .* vectors[:, c], 0, 0.0, temp))
        end
    end
    # the stated temperatures were checked when their components and noise
    # models were built
    isempty(channels) && throw(ArgumentError("the circuit has no dissipative element to be a bath."))
    return TransientNoiseBaths(p, channels, groups)
end

# The contraction of the covariance and the commutator for the groups
# whose channels are correlated: the group's emitted wave has the
# symmetrized covariance `V(f)` and the commutator `K(f) = I - S S'`, so
# the real part of `H conj(V) H'` is added to the covariance and the
# imaginary part of `H conj(K) H'` to the commutator, with
# `H = R_c - i R_s` the complex response of the group's cosine and sine
# quadratures in the demodulation's phasor convention, as the
# independent channels are; for a block in equilibrium `V` is `K` times
# the symmetrized noise `nbar + 1/2` and the two are one product, while a
# block which states
# its noise has a covariance and a commutator of different shape. The
# group's columns are not among the independent baths' (see `bathsplit`),
# so a nearly lossless block's small covariance is never the difference
# of two large ones. That convention is the conjugate of the linearized
# solver's, whose `S` gives `K`, so the wave's covariance reads
# `conj(K)` here; the conjugate only matters when `K` has imaginary
# off-diagonal entries, which a scalar or real `K` has not. The matrices
# of every group at every frequency are evaluated once, since they depend
# on no condition, and the group's columns of a condition's response are
# gathered and contracted where the response lives, on the backend, so
# nothing of the response is copied to the host.
struct GroupCorrection{C, M, H, I, P}
    columns::Vector{Vector{I}}
    covariances::Vector{Vector{C}}
    # the commutator of each group at each frequency where it is not the
    # covariance matrix itself, and the weight of that matrix in the
    # covariance: the symmetrized noise nbar + 1/2 of a block in
    # equilibrium, whose matrix is its commutator, and one for a block
    # which states its covariance
    commutators::Vector{Vector{Union{Nothing,C}}}
    weights::Vector{Vector{Float64}}
    # the ladders of a pumped block's group (see [`PairLadder`](@ref)),
    # empty for a group of one frequency at a time
    ladders::Vector{Vector{P}}
    R::M
    H::H
    T::H
    A::H
    # the scratch of the ladders: their frequencies' columns, a real
    # product and a real contraction
    Rl::M
    Tl::M
    Ar::M
end

"""
    PairLadder

The covariance `E` and the commutator `C` of the quadratures of a pumped
block's noise wave over one ladder of its bath frequencies, the indices
`frequencies` of those the ladder relates, square over their quadratures
in the order `(frequency, port, quadrature)`. The block between the
frequencies `a` and `b` holds the four real blocks `xx`, `xp`, `px` and
`pp` from the symmetrized normal correlator `N` and anomalous one `M` of
the wave's amplitudes at the two frequencies, in quanta, the vacuum's `N`
being one half: `xx = Re(N + M)`, `pp = Re(N - M)`, `xp = Im N - Im M`,
`px = -(Im N + Im M)`, and `C` the same with `N` and `M` replaced by `i`
times the commutators of the amplitudes.
`N` can be nonzero when the frequencies differ by a multiple of the
pump frequency and `M` when they sum to one, both read from the block's
noise over the family of the bath frequencies, its harmonic covariances
and the commutator of its multi-mode scattering matrix as
[`pumpednoisematrices`](@ref) assembles and completes them over the
modes of a solve at once (see [`bathfamily`](@ref)), so the two
solvers share one definition of the block's noise. The contraction of
a response's columns at the ladder's frequencies, `R`, is `R E R'` and
`R C R'`, two products per ladder.
"""
struct PairLadder{M}
    frequencies::Vector{Int}
    E::M
    C::M
end

"""
    checkpumpedblocks(p::TransientProblem, frequencies)

Check the noise model of every pumped block of `p` over the family of
the bath frequencies, angular in rad/s, the signed frequencies as its
outputs with every input which feeds them (see [`bathfamily`](@ref)), a declared
[`Lossless`](@ref) or a stated [`NoiseCovariance`](@ref) (see
[`checkpumpedblock`](@ref)), and throw where one is not met: the pair
terms of the noise are read from this family. A fitted block, whose
covariance is completed to the commutation relations of its filters,
meets them by construction and has what it states checked for finite,
Hermitian entries; a block built from filters by hand is checked as its
data.
"""
function checkpumpedblocks(p::TransientProblem, frequencies)
    for b in p.blocks
        block = b.definition
        block isa LinearizedScattering || continue
        covered = falses(length(frequencies))
        for L in bathfamily(block, frequencies)
            for a in L.positive
                covered[a] = any(r -> abs(r - frequencies[a]) <= 1e-9*(frequencies[a] + block.wp), L.rows)
            end
            checkpumpedblock(block, L.rows, L.cols, L.K, b.path, "the bath frequencies")
        end
        # a bath frequency the data does not reach, of the transfer
        # functions or of a stated covariance, has no noise to read
        all(covered) || throw(ArgumentError(
            lazy"the pumped block at $(b.path) holds no data at the bath frequency $(frequencies[findfirst(!, covered)]) rad/s, of its harmonic transfer functions or of the covariance it states: compute the noise at frequencies the block's data covers."))
    end
    return nothing
end

"""
    BathLadder

One ladder of the pump of a pumped block over a transient's bath
frequencies: the family `(rows, cols, K)` of the signed frequencies on
it (see [`pumpedfamily`](@ref)), and the bath frequencies whose positive
and whose negative mode it holds, by their index among the frequencies
of the calculation. A pair of bath frequencies has a normal term when
both their positive modes are on one ladder and an anomalous one when
the positive mode of one and the negative mode of the other are, so a
ladder carries exactly the pair terms of the frequencies it holds.
"""
struct BathLadder
    rows::Vector{Float64}
    cols::Vector{Float64}
    K::Matrix{Int}
    positive::Vector{Int}
    negative::Vector{Int}
end

"""
    bathfamily(block::LinearizedScattering, frequencies)

The bath frequencies, angular in rad/s, for a pumped block as the
ladders of its pump, one [`BathLadder`](@ref) each: the modes of a
transient's noise are the signed frequencies `w` and `-w`, as the linearized
solver's modes are its, and a block couples nothing between frequencies
which are not a multiple of its pump apart, so the modes are grouped by
ladder (see `pumpladders`) and each ladder gets the outputs its data
covers with every input which feeds them.

Its noise is assembled, completed and read one ladder at a time (see
[`pumpednoisematrices`](@ref)), so every pair term of the group is an
entry of the matrix of one ladder and nothing of the block's noise is
ever a matrix over all the bath frequencies, whose size would grow with
the square of their number.
"""
function bathfamily(block::LinearizedScattering, frequencies)
    wp = block.wp
    signed = Float64[s*w for w in frequencies for s in (1, -1)]
    ladders = BathLadder[]
    for g in pumpladders(wp, signed)
        nus = Float64[]
        for w in sort(Float64[signed[i] for i in g])
            (isempty(nus) || abs(w - nus[end]) > 1e-9*(abs(w) + wp)) && push!(nus, w)
        end
        rows, cols, K = pumpedfamily(block, nus; reach = false)
        push!(ladders, BathLadder(rows, cols, K,
            sort!([(i + 1) ÷ 2 for i in g if isodd(i)]), sort!([i ÷ 2 for i in g if iseven(i)])))
    end
    return ladders
end

# The ladders of a pumped block's group over the angular bath frequencies
# (see `PairLadder`), read from the block's noise one ladder of the pump
# at a time (see bathfamily): the normal correlator between `a` and `b`
# is the entry
# of the covariance at `(a, b)` and the anomalous one the entry at
# `(a, -b)`, the commutators likewise, and a pair not on one ladder of
# the pump, neither its difference nor its sum a multiple of the pump
# frequency, has no term, the block coupling nothing across ladders.
# The bath quadratures are referred to the time `reference`, a
# cosine there being `cos(w (t - reference))`, while the block's
# correlators are those of the absolute time its pump phase is stated
# in, so a correlator between the frequencies `wa` and `wb` is carried
# into the baths' reference by `exp(i (wa - wb) reference)` for the
# normal one and `exp(i (wa + wb) reference)` for the anomalous one,
# the complex amplitude of a quadrature pair at `w` referred to
# `reference` being `exp(i w reference)` times the absolute one.
function pumpedladders(block::LinearizedScattering, frequencies, backend, reference::Real)
    n = block.nports
    wp = block.wp
    ladder(d) = abs(d - round(d/wp)*wp) <= 1e-6*wp
    ladders = PairLadder[]
    for L in bathfamily(block, frequencies)
        terms = Tuple{Int,Int,NTuple{4,Matrix{Float64}},NTuple{4,Matrix{Float64}}}[]
        rows = L.rows
        _, Kc, V = pumpednoisematrices(block, rows, L.cols, L.K)
        isnothing(V) && (V = zeros(ComplexF64, size(Kc)))
        nr = length(rows)
        index(nu) = findfirst(r -> abs(r - nu) <= 1e-9*(abs(nu) + wp), rows)
        idx(p, m) = (p-1)*nr + m
        # the block of a matrix over the ladder between two of its rows,
        # zero where the data holds neither
        entry(A, ia, ib) = (isnothing(ia) || isnothing(ib)) ? zeros(ComplexF64, n, n) :
            ComplexF64[A[idx(p, ia), idx(q, ib)] for p in 1:n, q in 1:n]
        # the partners of this ladder's frequencies are its own, for a
        # normal term, and those whose negative mode it holds, for an
        # anomalous one
        partners = sort!(union(L.positive, L.negative))
        for a in L.positive, b in partners
            nua, nub = frequencies[a], frequencies[b]
            normal, anomalous = ladder(nua - nub), ladder(nua + nub)
            (normal || anomalous) || continue
            ia, ib, ibm = index(nua), index(nub), index(-nub)
            isnothing(ia) && continue
            N, Kn = normal ? (entry(V, ia, ib), entry(Kc, ia, ib)) : (zeros(ComplexF64, n, n), zeros(ComplexF64, n, n))
            M, Km = anomalous ? (entry(V, ia, ibm), entry(Kc, ia, ibm)) : (zeros(ComplexF64, n, n), zeros(ComplexF64, n, n))
            rn, ra = cis((nua - nub)*reference), cis((nua + nub)*reference)
            N, Kn, M, Km = rn .* N, rn .* Kn, ra .* M, ra .* Km
            # the quadrature blocks of a pair of symmetrized ladder
            # correlators, and of the commutator through `im .* K`
            blocks = (N, M) -> (real.(N .+ M), imag.(N) .- imag.(M), .-(imag.(N) .+ imag.(M)), real.(N .- M))
            push!(terms, (a, b, map(x -> Matrix{Float64}(x), blocks(N, M)), map(x -> Matrix{Float64}(x), blocks(im .* Kn, im .* Km))))
        end
        isempty(terms) && continue
        # the pairs' blocks placed on the ladder's quadratures
        fl = sort!(unique!(reduce(vcat, [[t[1], t[2]] for t in terms])))
        E, C = zeros(2n*length(fl), 2n*length(fl)), zeros(2n*length(fl), 2n*length(fl))
        for (a, b, Eab, Cab) in terms
            ra, rb = 2n*(searchsortedfirst(fl, a) - 1), 2n*(searchsortedfirst(fl, b) - 1)
            for (i, (qa, qb)) in enumerate(((1, 1), (1, 2), (2, 1), (2, 2))), p in 1:n, q in 1:n
                E[ra + 2(p - 1) + qa, rb + 2(q - 1) + qb] += Eab[i][p, q]
                C[ra + 2(p - 1) + qa, rb + 2(q - 1) + qb] += Cab[i][p, q]
            end
        end
        push!(ladders, PairLadder(fl, tobackend(backend, E), tobackend(backend, C)))
    end
    return ladders
end

function groupcorrection(baths::TransientNoiseBaths, frequencies, m::Int, backend, reference::Real)
    nb = length(baths)
    columns, covariances, weights = Vector{Vector{Int}}[], Vector{Matrix{ComplexF64}}[], Vector{Float64}[]
    commutators = Vector{Union{Nothing,Matrix{ComplexF64}}}[]
    D = typeof(tobackend(backend, zeros(ComplexF64, 1, 1)))
    DR = typeof(tobackend(backend, zeros(Float64, 1, 1)))
    ladders = Vector{PairLadder{DR}}[]
    pmax, lmax = 0, 0
    for group in baths.groups
        cols = [[2*((f - 1)*nb + b - 1) + q for b in group.channels for q in 1:2] for f in eachindex(frequencies)]
        block = baths.problem.blocks[group.block].definition
        pmax = max(pmax, length(group.channels))
        push!(columns, cols)
        if block isa LinearizedScattering
            # correlated across the bath frequencies: pair terms, and no
            # term of one frequency
            push!(covariances, Matrix{ComplexF64}[]); push!(commutators, Union{Nothing,Matrix{ComplexF64}}[]); push!(weights, Float64[])
            gl = PairLadder{DR}[PairLadder(L.frequencies, L.E, L.C) for L in pumpedladders(block, frequencies, backend, reference)]
            lmax = max(lmax, maximum(L -> size(L.E, 1), gl; init = 0))
            push!(ladders, gl)
            continue
        end
        stated = block.noise isa NoiseCovariance
        gpairs = [groupnoise(baths, group, w) for w in frequencies]
        Ks = [Matrix(conj(stated ? V : K)) for (V, K) in gpairs]
        Cs = Union{Nothing,Matrix{ComplexF64}}[stated ? Matrix(conj(K)) : nothing for (V, K) in gpairs]
        weight = [stated ? 1.0 : thermalnoise(w, baths.channels[first(group.channels)].temperature) for w in frequencies]
        push!(covariances, Ks); push!(commutators, Cs); push!(weights, weight)
        push!(ladders, PairLadder{DR}[])
    end
    allocate = (T, dims...) -> backendzeros(backend, T, dims...)
    return GroupCorrection([[tobackend(backend, c) for c in cols] for cols in columns],
        [D[tobackend(backend, K) for K in Ks] for Ks in covariances],
        [Union{Nothing,D}[isnothing(K) ? nothing : tobackend(backend, K) for K in Cs] for Cs in commutators],
        weights, ladders, allocate(Float64, m, 2pmax), allocate(ComplexF64, m, pmax), allocate(ComplexF64, m, pmax),
        allocate(ComplexF64, m, m), allocate(Float64, m, lmax), allocate(Float64, m, lmax), allocate(Float64, m, m))
end

# a group correction sharing the matrices of `gc`, which the contraction
# only reads, with scratch of its own, for a worker of its own
groupscratch(gc::GroupCorrection) = GroupCorrection(gc.columns, gc.covariances, gc.commutators, gc.weights, gc.ladders,
    similar(gc.R), similar(gc.H), similar(gc.T), similar(gc.A), similar(gc.Rl), similar(gc.Tl), similar(gc.Ar))

function groupcorrection!(covariance, commutator, response, gc::GroupCorrection)
    # the ladders of the pumped blocks' groups: the quadrature responses
    # at the ladder's frequencies contracted with its covariance and its
    # commutator
    for g in eachindex(gc.ladders), L in gc.ladders[g]
        q = size(L.E, 1)
        w = q ÷ length(L.frequencies)
        R = view(gc.Rl, :, 1:q)
        for (i, f) in enumerate(L.frequencies)
            view(R, :, (i - 1)*w + 1:i*w) .= view(response, :, gc.columns[g][f])
        end
        T = view(gc.Tl, :, 1:q)
        mul!(T, R, L.E)
        mul!(gc.Ar, T, transpose(R))
        covariance .+= gc.Ar
        mul!(T, R, L.C)
        mul!(gc.Ar, T, transpose(R))
        commutator .+= gc.Ar
    end
    for g in eachindex(gc.columns), f in eachindex(gc.covariances[g])
        K = gc.covariances[g][f]
        p = size(K, 1)
        R = view(gc.R, :, 1:2p)
        R .= view(response, :, gc.columns[g][f])
        H = view(gc.H, :, 1:p)
        H .= view(R, :, 1:2:2p) .- im .* view(R, :, 2:2:2p)
        T = view(gc.T, :, 1:p)
        mul!(T, H, K)
        mul!(gc.A, T, H')
        covariance .+= gc.weights[g][f] .* real.(gc.A)
        C = gc.commutators[g][f]
        if isnothing(C)
            commutator .+= imag.(gc.A)
        else
            mul!(T, H, C)
            mul!(gc.A, T, H')
            commutator .+= imag.(gc.A)
        end
    end
    return nothing
end

# the baths as targets of the tangent and the adjoint: the injection of
# each bath's unit current, delivered to the node at its first terminal
# and drawn from the node at its second, and the port each bath terminates
function transientinjection(p::TransientProblem, baths::TransientNoiseBaths)
    # the baths are the circuit's, shared by every rebinding of its sources
    (baths.problem.circuit === p.circuit && baths.problem.matrices === p.matrices) || throw(ArgumentError(
        "the baths belong to another circuit."))
    rows, cols, vals = Int[], Int[], Float64[]
    for (k, b) in enumerate(baths.channels), (r, w) in zip(b.rows, b.weights)
        push!(rows, r); push!(cols, k); push!(vals, w)
    end
    return sparse(rows, cols, vals, length(p), length(baths))
end
targetports(::TransientProblem, baths::TransientNoiseBaths) = [b.port for b in baths.channels]

"""
    bathamplitude(bath, w, dw)

The peak amplitude `2 sqrt(hbar w dw/(2pi |R|))` of the cosine and sine
Norton currents representing one quadrature pair of `bath` at the angular
frequency `w` with the quadrature weight `dw`, both in rad/s; a negative
resistor is an inverted bath, of the same amplitude, whose commutator is
the negative of a resistor's (see `bathpart`). With the
independent quadratures at variance `nbar + 1/2` the current's variance
over the band is `(2 hbar w/|R|) coth(hbar w/2kT) dw/(2pi)`, Johnson's
`4kT/R dw/(2pi)` classically. A block channel's wave has the amplitude
`sqrt(hbar w dw/(2pi))`.
"""
bathamplitude(b::TransientNoiseBath, w, dw) = iszero(b.resistance) ?
    sqrt(reduced_planck_constant*w*dw/(2pi)) : 2sqrt(reduced_planck_constant*w*dw/(2pi*abs(b.resistance)))

# the rows and weights of a Norton current delivered to the first node and
# drawn from the second, skipping ground
function noderows(n1::Int, n2::Int)
    rows, weights = Int[], Float64[]
    n1 > 0 && (push!(rows, n1); push!(weights, 1.0))
    n2 > 0 && (push!(rows, n2); push!(weights, -1.0))
    return rows, weights
end

# the commutator of the quadrature pairs `response[:, 2j-1:2j]`
function pairaccumulate!(commutator, response)
    x = view(response, :, 1:2:size(response, 2))
    p = view(response, :, 2:2:size(response, 2))
    mul!(commutator, x, transpose(p), 1.0, 1.0)
    mul!(commutator, p, transpose(x), -1.0, 1.0)
    return nothing
end

# The independent baths of a response whose columns are in the order
# (quadrature, bath, frequency) at the angular `frequencies`, split into the
# port baths, which bring in the noise of the terminations, and the rest,
# the noise the circuit adds with the groups, whose baths are neither: for
# each, on the backend, the baths and the square roots of the symmetrized
# noise of each at each frequency, the weight of its pair's columns.
function bathsplit(baths::TransientNoiseBaths, frequencies, backend)
    nb = length(baths)
    grouped = falses(nb)
    foreach(g -> (grouped[g.channels] .= true), baths.groups)
    ports = [baths.channels[b].port > 0 for b in 1:nb]
    return (; nb, ports = bathpart(baths, findall(ports), frequencies, backend),
        internal = bathpart(baths, findall(.!ports .& .!grouped), frequencies, backend))
end
function bathpart(baths::TransientNoiseBaths, selected::Vector{Int}, frequencies, backend)
    amplitudes = [sqrt(thermalnoise(w, baths.channels[b].temperature)) for b in selected, w in frequencies]
    # a negative resistor is an inverted bath, whose sine quadrature enters
    # with the opposite sign: its commutator is the negative of a
    # resistor's, its symmetrized noise the same
    signs = [q == 1 || baths.channels[b].resistance >= 0 ? 1.0 : -1.0 for q in 1:2, b in selected]
    return (; baths = tobackend(backend, selected),
        amplitudes = tobackend(backend, reshape(amplitudes, 1, 1, length(selected), length(frequencies))),
        signs = tobackend(backend, reshape(signs, 1, 2, length(selected), 1)))
end

# The noise of one condition from its responses: the groups' correction
# into `added`, the noise the circuit adds, and the commutator; the port
# baths' pairs, gathered into the scratch `portresponse`, into the
# covariance `external`; and those of the other baths, gathered into
# `internalresponse`, into `added`, each pair into the commutator before
# it is weighted. `split` is the split of the baths (see `bathsplit`), and
# each scratch is (objective, quadrature, bath, frequency).
function splitaccumulate!(external, added, commutator, response, split, portresponse, internalresponse, correction)
    isnothing(correction) || groupcorrection!(added, commutator, response, correction)
    byquadrature = reshape(response, size(response, 1), 2, split.nb, :)
    partaccumulate!(external, commutator, portresponse, byquadrature, split.ports)
    partaccumulate!(added, commutator, internalresponse, byquadrature, split.internal)
    return nothing
end
function partaccumulate!(covariance, commutator, gathered, response, part)
    isempty(gathered) && return nothing
    gathered .= view(response, :, :, part.baths, :) .* part.signs
    columns = reshape(gathered, size(gathered, 1), :)
    pairaccumulate!(commutator, columns)
    gathered .*= part.amplitudes
    mul!(covariance, columns, transpose(columns), 1.0, 1.0)
    return nothing
end

# the conditions grouped by identical initial state, since a stationary
# operator depends on nothing else: the groups as lists of condition
# indices
function initialstategroups(x0s)
    groups = Vector{Int}[]
    keys = Vector{Float64}[]
    for j in axes(x0s, 2)
        x = Array(view(x0s, :, j))
        g = findfirst(==(x), keys)
        isnothing(g) ? (push!(keys, x); push!(groups, [j])) : push!(groups[g], j)
    end
    return groups
end

# The stationary operator of the circuit linearized at an initial state
# at an angular frequency `w`, on the flux phasors and, with lines, the
# phasors of the waves leaving the line ports: the step's own equations
# in frequency, `-w^2 C + i w G + L + J'(x0)` on the nodes with the
# lines' forced currents `2 q / sqrt(Z)` from the far ports' waves a
# delay earlier, `q = P a` with `P` the swap times `exp(-i w tau)`, and
# the waves' own equations `a = i w phi0 (E' x) / sqrt(Z) - P a`. Nothing
# is inverted in the lines, so the operator is regular at a line's half
# wave resonances, where its admittance is not.
#
# The pattern is the circuit's, so it is built once, with the position
# in its values of every entry of every term, and refilled in place at
# each state and frequency, and it is refactorized in place across the
# frequencies of a bath (`tryfactorize!`), as the stage operator of the
# rule is across the steps, by the system's factorization on the host;
# a device factorizes the same pattern in batches of frequencies (see
# `DeviceStationary`).
struct StationaryOperator
    problem::TransientProblem
    Lscale::Float64
    n::Int
    F::SparseMatrixCSC{ComplexF64, Int}
    # the capacitance, the conductance and the stiffness: the position of
    # each entry and its value
    cmap::Vector{Int}
    cvals::Vector{Float64}
    gmap::Vector{Int}
    gvals::Vector{Float64}
    lmap::Vector{Int}
    lvals::Vector{Float64}
    # the junction stiffness: the position of each entry, its coefficient
    # `RJ[k, i] RJ[k, j] Lscale/Lj` and its junction `k`, and the
    # derivative of the relations at the state
    jmap::Vector{Int}
    jcoef::Vector{Float64}
    jjunction::Vector{Int}
    dphi::Vector{Float64}
    RJ::SparseMatrixCSC{Float64, Int}
    relations::JunctionRelations
    # the rational blocks' term, in the order `rationalmatrix` lays it out
    rmap::Vector{Int}
    # the lines: the forced currents from the far ports' waves, each entry
    # with its coefficient and the delay it carries, the waves from the
    # port rates, each with its coefficient, the far ports' waves in the
    # waves' own rows with their delays, and the waves' identity
    bmap::Vector{Int}
    bcoef::Vector{Float64}
    bdelay::Vector{Float64}
    emap::Vector{Int}
    ecoef::Vector{Float64}
    dmap::Vector{Int}
    ddelay::Vector{Float64}
    imap::Vector{Int}
    factorization::AbstractFactorization
    cache::FactorizationCache
end

# the positions in the values of `F` of the entries `(rows[k], cols[k])`,
# every one of which `F` holds
patternpositions(F::SparseMatrixCSC, rows, cols) = [nzposition(F, rows[k], cols[k]) for k in eachindex(rows)]
# the entries of a sparse matrix appended to the pattern's lists, offset
function patternentries!(rows, cols, A::SparseMatrixCSC, r0::Int, c0::Int)
    for j in axes(A, 2), k in nzrange(A, j)
        push!(rows, r0 + rowvals(A)[k])
        push!(cols, c0 + j)
    end
    return nothing
end

function stationaryoperator(sys::TransientSystem)
    p = sys.problem
    n = length(p)
    nl2 = 2length(p.lines)
    C, G, L, RJ, lmolj = p.C, p.G, p.L, p.RJ, p.lmolj
    rows, cols = Int[], Int[]
    patternentries!(rows, cols, C, 0, 0)
    patternentries!(rows, cols, G, 0, 0)
    patternentries!(rows, cols, L, 0, 0)
    # the junction stiffness `RJ' diag(Lscale/Lj dphi) RJ`: an entry for
    # every pair of nodes of every junction
    RJt = sparse(transpose(RJ))
    jrows, jcols, jcoef, jjunction = Int[], Int[], Float64[], Int[]
    for k in axes(RJt, 2), a in nzrange(RJt, k), b in nzrange(RJt, k)
        push!(jrows, rowvals(RJt)[a]); push!(jcols, rowvals(RJt)[b])
        push!(jcoef, nonzeros(RJt)[a]*nonzeros(RJt)[b]*lmolj[k]); push!(jjunction, k)
    end
    append!(rows, jrows); append!(cols, jcols)
    # the rational blocks' term at a reference frequency, whose pattern is
    # every frequency's
    R = blockstates(p) > 0 ? rationalmatrix(p, 1.0im, sys.Lscale, n) : spzeros(ComplexF64, n, n)
    patternentries!(rows, cols, R, 0, 0)
    # the lines: `P` swaps the two ports of a line with the phase of its
    # delay, so column `q` of the forced currents is column `swap(q)` of
    # the injection, and the waves' rows carry the swap in the same way
    Linj, E = (sys.Lscale/phi0) .* p.lineE, p.lineE
    z = [line.Z for line in p.lines for _ in 1:2]
    delays = [line.delay for line in p.lines for _ in 1:2]
    swap = [isodd(q) ? q + 1 : q - 1 for q in 1:nl2]
    brows, bcols, bcoef, bdelay = Int[], Int[], Float64[], Float64[]
    for q in 1:nl2, k in nzrange(Linj, swap[q])
        push!(brows, rowvals(Linj)[k]); push!(bcols, n + q)
        push!(bcoef, -2/sqrt(z[swap[q]])*nonzeros(Linj)[k]); push!(bdelay, delays[q])
    end
    # the waves from the port rates, `i w phi0 E' x / sqrt(Z)`: `E` is
    # `(state, port)`, so an entry of it goes to the row of its port and
    # the column of its state, scaled by the port's impedance
    erows, ecols, ecoef = Int[], Int[], Float64[]
    for q in 1:nl2, k in nzrange(E, q)
        state = rowvals(E)[k]
        push!(erows, n + q); push!(ecols, state); push!(ecoef, -phi0/sqrt(z[q])*nonzeros(E)[k])
    end
    drows, dcols, ddelay = [n + swap[q] for q in 1:nl2], [n + q for q in 1:nl2], delays
    irows = [n + q for q in 1:nl2]
    append!(rows, brows, erows, drows, irows); append!(cols, bcols, ecols, dcols, irows)
    F = sparse(rows, cols, ones(ComplexF64, length(rows)), n + nl2, n + nl2)
    position = (r, c) -> patternpositions(F, r, c)
    crows, ccols = Int[], Int[]; patternentries!(crows, ccols, C, 0, 0)
    grows, gcols = Int[], Int[]; patternentries!(grows, gcols, G, 0, 0)
    lrows, lcols = Int[], Int[]; patternentries!(lrows, lcols, L, 0, 0)
    rrows, rcols = Int[], Int[]; patternentries!(rrows, rcols, R, 0, 0)
    return StationaryOperator(p, sys.Lscale, n, F,
        position(crows, ccols), copy(nonzeros(C)), position(grows, gcols), copy(nonzeros(G)),
        position(lrows, lcols), copy(nonzeros(L)),
        position(jrows, jcols), jcoef, jjunction, zeros(length(lmolj)), RJ, hostrelations(sys.relations),
        position(rrows, rcols),
        position(brows, bcols), bcoef, bdelay, position(erows, ecols), ecoef, position(drows, dcols), ddelay,
        position(irows, irows), pivotingfactorization(sys),
        FactorizationCache())
end

# the operator at the initial state `x0`: the derivative of the junction
# relations there, which the stiffness reads
function stationarystate!(op::StationaryOperator, x0)
    op.dphi .= derivativeat(op.relations, op.RJ*Array(x0))
    return op
end

# `values[positions[k]] += scale[k] * coefficients[k]`, with one scale
# for every entry or one each
function addentries!(values, positions, coefficients, scale::AbstractVector)
    for k in eachindex(positions)
        values[positions[k]] += scale[k]*coefficients[k]
    end
    return nothing
end
function addentries!(values, positions, coefficients, scale::Number)
    for k in eachindex(positions)
        values[positions[k]] += scale*coefficients[k]
    end
    return nothing
end

# the operator refilled at the angular frequency `w` and refactorized,
# the rate `s = i w` of the stationary response on the capacitance and
# the conductance
function stationaryfactor!(op::StationaryOperator, w)
    s = im*w
    values = nonzeros(op.F)
    fill!(values, 0)
    addentries!(values, op.cmap, op.cvals, s^2)
    addentries!(values, op.gmap, op.gvals, s)
    addentries!(values, op.lmap, op.lvals, 1.0)
    addentries!(values, op.jmap, op.jcoef, view(op.dphi, op.jjunction))
    if !isempty(op.rmap)
        R = rationalmatrix(op.problem, im*w, op.Lscale, op.n)
        nnz(R) == length(op.rmap) || error("the rational blocks' term changed its pattern with the frequency.")
        addentries!(values, op.rmap, nonzeros(R), 1.0)
    end
    # the lines' delays as phases, entry by entry
    for k in eachindex(op.bmap)
        values[op.bmap[k]] += cis(-w*op.bdelay[k])*op.bcoef[k]
    end
    addentries!(values, op.emap, op.ecoef, im*w)
    for k in eachindex(op.dmap)
        values[op.dmap[k]] += cis(-w*op.ddelay[k])
    end
    for k in op.imap
        values[k] += 1
    end
    Threads.atomic_add!(STATIONARYHOSTFACTORIZATIONS, 1)
    return tryfactorize!(op.cache, op.factorization, op.F).factorization
end

# The host factorizations of the stationary operators made in this
# session, which a device's noise makes none of (see `DeviceStationary`)
const STATIONARYHOSTFACTORIZATIONS = Threads.Atomic{Int}(0)

# the incident waves of the rational blocks as a linear map on the
# stationary solution, `(nports, n + nl2)` complex: the port voltage
# phasor `i w phi0 (x_signal - x_ref)` and the current `phi0 u / Lscale`
function incidentmap(sys::TransientSystem, w, ncols)
    p = sys.problem
    rows, cols, vals = Int[], Int[], ComplexF64[]
    prow = 0
    for b in p.blocks
        for q in eachindex(b.signal)
            b.signal[q] > 0 && (push!(rows, prow + q); push!(cols, b.signal[q]); push!(vals, im*w*phi0/(2sqrt(b.R[q]))))
            b.ref[q] > 0 && (push!(rows, prow + q); push!(cols, b.ref[q]); push!(vals, -im*w*phi0/(2sqrt(b.R[q]))))
            push!(rows, prow + q); push!(cols, b.auxbase + q); push!(vals, sqrt(b.R[q])*phi0/(2sys.Lscale))
        end
        prow += length(b.signal)
    end
    return sparse(rows, cols, vals, prow, ncols)
end

# the state phasors of the rational blocks from the incident wave
# phasors, `(i w I - A)^(-1) B a` per block
function statephasors(p::TransientProblem, w, a)
    z = zeros(ComplexF64, blockstates(p), size(a, 2))
    prow = 0
    for b in p.blocks
        np, nz = length(b.signal), size(b.A, 1)
        nz > 0 && (z[b.zbase + 1:b.zbase + nz, :] .= (im*w*I - b.A) \ (b.B*a[prow + 1:prow + np, :]))
        prow += np
    end
    return z
end

# The stationary response to a drive `cos(w t)` is `Re(X exp(i w t_n))` on
# the grid with rate `Re(i w X exp(i w t_n))`, `X` solving
# `(-w^2 C + i w G + L + J') X = B` for the drive's phasor `B`: the
# continuous state, which the rule's own stationary response matches to
# its fifth order.

# The stationary response of the circuit at the initial state to a
# sinusoidal drive of the baths, in the scaled system of the step: the
# fluctuations already stored in the capacitors, inductors and lines
# before the drive, and their correlation with the drive to come, which
# starting the responses from zero would drop. The real and imaginary
# parts of the complex response are the initial flux and rate of the
# cosine and sine quadratures, and the samples of the waves leaving the
# line ports over the prehistory the responses read, each port's over
# the columns its own line's reads reach and zero before them.
function stationaryresponses(sys::TransientSystem, x0, injection, frequencies, t0, reference)
    p = sys.problem
    n = length(p)
    nl2 = 2length(p.lines)
    nzs = blockstates(p)
    npre = lineprehistory(p, sys.h)
    starts = lineprehistorystarts(p, sys.h)
    # the injection in the scaled system, as the tangent scales it
    inj = Matrix((sys.Lscale/phi0) .* injection)
    nb = size(inj, 2)
    nf = length(frequencies)
    flux = zeros(n, 2nb*nf)
    rate = zeros(n, 2nb*nf)
    waves = zeros(nl2, npre, 2nb*nf)
    states = zeros(nzs, 2nb*nf)
    tpre = [t0 - (npre - j)*sys.h for j in 1:npre]
    phases = zeros(ComplexF64, npre)
    op = stationarystate!(stationaryoperator(sys), x0)
    rhs = zeros(ComplexF64, n + nl2, nb)
    Y = similar(rhs)
    for (f, w) in enumerate(frequencies)
        s = im*w
        F = stationaryfactor!(op, w)
        # a unit cosine current `cos(w (t - reference))` at every bath, one
        # column each: the complex amplitude `exp(-i w reference)`, and the
        # sine `-i` times it, whose response is `-i` times the cosine's; at
        # time t the response is Re(x exp(i w t)) and its rate
        # Re(s x exp(i w t)); the cosine and the sine of a bath are
        # adjacent columns of the responses
        rhs[1:n, :] .= cis(-w*reference) .* inj
        trysolve!(Y, F, rhs)
        cosines, sines = 2*(f - 1)*nb .+ (1:2:2nb), 2*(f - 1)*nb .+ (2:2:2nb)
        Z = view(Y, 1:n, :) .* cis(w*t0)
        flux[:, cosines] .= real.(Z)
        rate[:, cosines] .= real.(s .* Z)
        flux[:, sines] .= real.(-im .* Z)
        rate[:, sines] .= real.(-im*s .* Z)
        for j in 1:npre
            phases[j] = cis(w*tpre[j])
        end
        for b in 1:nb, r in 1:nl2, j in starts[r]:npre
            a = Y[n + r, b]*phases[j]
            waves[r, j, cosines[b]] = real(a)
            waves[r, j, sines[b]] = real(-im*a)
        end
        if nzs > 0
            ZC = statephasors(p, w, incidentmap(sys, w, n + nl2)*Y) .* cis(w*t0)
            states[:, cosines] .= real.(ZC)
            states[:, sines] .= real.(-im .* ZC)
        end
    end
    all(isfinite, flux) && all(isfinite, rate) && all(isfinite, waves) && all(isfinite, states) || throw(ArgumentError(
        "the stationary response of a bath is singular: an undamped mode at that frequency needs an explicit initial state."))
    return flux, rate, waves, states
end

# the terms of every condition, `(n, m, N)` initial fluxes and rates, one
# factorization per frequency and group of conditions sharing an initial
# state, solved for the objectives of the whole group together. The
# cotangents are read on the host, unspecialized, so that a system's terms
# compile once whether or not the circuit has lines and blocks.
Base.@nospecializeinfer function stationaryinitialterms(sys::TransientSystem, x0s, injection, frequencies, t0, reference,
        @nospecialize(initialflux), @nospecialize(initialrate), @nospecialize(initialwaves = nothing),
        @nospecialize(initialstates = nothing))
    p = sys.problem
    n = length(p)
    nl2 = 2length(p.lines)
    nzs = blockstates(p)
    npre = lineprehistory(p, sys.h)
    starts = lineprehistorystarts(p, sys.h)
    phases = zeros(ComplexF64, npre)
    injection = (sys.Lscale/phi0) .* injection
    injectiont = sparse(transpose(injection))
    nb, nf = size(injection, 2), length(frequencies)
    lx, lv = Array(initialflux)::Array{Float64, 3}, Array(initialrate)::Array{Float64, 3}
    la = (nl2 > 0 ? Array(initialwaves) : zeros(0, npre, size(lx, 2), size(lx, 3)))::Array{Float64, 4}
    lz = (nzs > 0 ? Array(initialstates) : zeros(0, size(lx, 2), size(lx, 3)))::Array{Float64, 3}
    m, N = size(lx, 2), size(lx, 3)
    terms = [zeros(m, 2nb*nf) for _ in 1:N]
    op = stationaryoperator(sys)
    for group in initialstategroups(x0s)
        LX = reshape(view(lx, :, :, group), :, m*length(group))
        LV = reshape(view(lv, :, :, group), :, m*length(group))
        LZ = reshape(view(lz, :, :, group), nzs, m*length(group))
        stationarystate!(op, view(x0s, :, first(group)))
        rhs, Y = zeros(ComplexF64, n + nl2, m*length(group)), zeros(ComplexF64, n + nl2, m*length(group))
        P = zeros(ComplexF64, nb, m*length(group))
        for (f, w) in enumerate(frequencies)
            # the adjoint's stationary solve is the transposed system, the
            # same as the system where the operator is symmetric; the
            # prehistory's cotangents enter on the wave rows with the
            # phase of each sample's time relative to the start, a port's
            # over the columns its own line's reads reach, its cotangents
            # before them being zero
            s = im*w
            F = stationaryfactor!(op, w)
            rhs[1:n, :] .= LX .+ s .* LV
            for j in 1:npre
                phases[j] = cis(-w*(npre - j)*sys.h)
            end
            for (jj, g) in enumerate(group), q in 1:m, r in 1:nl2
                total = zero(ComplexF64)
                for j in starts[r]:npre
                    total += phases[j]*la[r, j, q, g]
                end
                rhs[n + r, (jj - 1)*m + q] = total
            end
            if nzs > 0
                # the states' cotangents through the transposed state map
                # and the transposed incident wave map onto the solution
                Ga = incidentmap(sys, w, n + nl2)
                abar = zeros(ComplexF64, size(Ga, 1), size(rhs, 2))
                prow = 0
                for b in p.blocks
                    np, nz = length(b.signal), size(b.A, 1)
                    nz > 0 && (abar[prow + 1:prow + np, :] .= transpose(b.B)*(transpose(im*w*I - b.A) \ view(LZ, b.zbase + 1:b.zbase + nz, :)))
                    prow += np
                end
                rhs .+= transpose(Ga)*abar
            end
            trysolvetranspose!(Y, F, rhs)
            mul!(P, injectiont, view(Y, 1:n, :))
            P .*= cis(w*(t0 - reference))
            all(isfinite, P) || throw(ArgumentError(
                "the stationary response of a bath is singular: an undamped mode at that frequency needs an explicit initial state."))
            for (jj, j) in enumerate(group), b in 1:nb
                col = 2*((f - 1)*nb + b - 1)
                cols = (jj - 1)*m + 1:jj*m
                terms[j][:, col + 1] .= real.(view(P, b, cols))
                terms[j][:, col + 2] .= imag.(view(P, b, cols))
            end
        end
    end
    return terms
end

# The stationary operators on a device. Every frequency's operator has the
# pattern of `StationaryOperator`, so the frequencies are factorized as
# uniform cuDSS batches of at most `UNIFORMBATCHLIMIT` systems, equal in size
# (a short last batch repeats its last frequency), on one analysis per
# number of right hand sides: the values of a batch are assembled on the
# device from the coefficients of each term in the row major order the
# device matrix stores, with the junctions' stiffness at the initial
# state's slopes, which the device evaluates from the state, and the
# rational blocks' term, evaluated on the host from the problem's
# matrices at the batch's frequencies, as the system's stage matrices
# are. The right hand sides, the solutions and what is read from them
# stay on the device.

struct DeviceStationary
    op::StationaryOperator
    n::Int
    nl2::Int
    rowptr::Any
    colind::Any
    # the terms by entry, in the order of the device matrix: the constant
    # part, the capacitance (on `s^2`), the conductance and the waves'
    # port rates (on `s`), and the lines' delayed entries, each with its
    # coefficient and its delay
    base::Any
    cap::Any
    cond::Any
    dcoef::Any
    ddelay::Any
    # the junction stiffness as a list per entry of the junctions and
    # their coefficients `RJ[k, i] RJ[k, j] Lscale/Lj`
    jptr::Any
    jjunction::Any
    jcoef::Any
    # the entries of the rational blocks' term, in the order of its values
    rslots::Any
    # the incident waves' columns the blocks' states read (see `statemap`)
    touched::Vector{Int}
    # the analyzed batch of the last number of right hand sides, or
    # nothing, and the batch size the frequencies take
    sweep::Base.RefValue{Any}
    batch::Int
    kwargs::NamedTuple
end

# an initial array of a device solution on the device, which the solve
# may have left on the host, there a view of a batch's array where the
# solution is one condition of it, copied contiguous before it moves
ondevice(backend, a) = KernelAbstractions.get_backend(a) isa CPU ? tobackend(backend, a isa Array ? a : Array(a)) : a

function devicestationary(sys::TransientSystem, nf::Int, budget::Integer)
    op = stationaryoperator(sys)
    backend = sys.backend
    F = op.F
    n, nl2 = op.n, size(F, 1) - op.n
    nz = nnz(F)
    perm = cscvaluepermutation(F)
    slot = invperm(perm)
    Ft = sparse(transpose(F))
    base, cap, cond, dcoef, ddelay = zeros(nz), zeros(nz), zeros(nz), zeros(nz), zeros(nz)
    for (k, p) in enumerate(op.lmap); base[slot[p]] += op.lvals[k]; end
    for p in op.imap; base[slot[p]] += 1; end
    for (k, p) in enumerate(op.cmap); cap[slot[p]] += op.cvals[k]; end
    for (k, p) in enumerate(op.gmap); cond[slot[p]] += op.gvals[k]; end
    for (k, p) in enumerate(op.emap); cond[slot[p]] += op.ecoef[k]; end
    # every delayed entry is the only one at its place: the far ports'
    # forcing on a node's row and a wave's column, the far wave on a
    # wave's row
    for (map, coef, delay) in ((op.bmap, op.bcoef, op.bdelay), (op.dmap, ones(length(op.dmap)), op.ddelay)),
            k in eachindex(map)
        e = slot[map[k]]
        iszero(dcoef[e]) || error("two delayed entries of the stationary operator share a place.")
        dcoef[e], ddelay[e] = coef[k], delay[k]
    end
    order = sortperm(slot[op.jmap])
    counts = zeros(Int, nz)
    for k in op.jmap
        counts[slot[k]] += 1
    end
    jptr = cumsum(vcat(1, counts))
    v = Base.Fix1(tobackend, backend)
    touched = sort!(unique!(rowvals(sparse(transpose(incidentmap(sys, 1.0, n + nl2))))))
    # a batch within the budget: its values, right hand sides and
    # solutions, the solutions as many as the circuit's states for each
    # bath, and cuDSS's factors, which the analysis sizes, below it
    batch = evenbatch(nf, UNIFORMBATCHLIMIT)
    return DeviceStationary(op, n, nl2, v(Int32.(SparseArrays.getcolptr(Ft))), v(Int32.(rowvals(Ft))),
        v(base), v(cap), v(cond), v(dcoef), v(ddelay), v(jptr), v(op.jjunction[order]), v(op.jcoef[order]),
        v(slot[op.rmap]), touched, Ref{Any}(nothing), batch, solverkwargs(op.factorization))
end

# the frequencies of every batch, `batch` indices each, the last batch's
# short end repeating its last frequency, and the place of each among the
# frequencies, zero for a repeat
function stationarybatches(nf::Int, batch::Int)
    return map(1:batch:nf) do f0
        idx = [min(f0 + k - 1, nf) for k in 1:batch]
        place = [f0 + k - 1 <= nf ? f0 + k - 1 : 0 for k in 1:batch]
        (; idx, place)
    end
end

# the slopes of the junctions at the initial state `x0`, a column on the
# device, which the stiffness reads
function stationaryslopes(ds::DeviceStationary, sys::TransientSystem, x0)
    nj = size(ds.op.RJ, 1)
    phi = backendzeros(sys.backend, Float64, nj, 1)
    nj > 0 && stepmul!(phi, sys.RJ, reshape(x0, :, 1))
    dphi = similar(phi)
    nj > 0 && derivativeinto!(dphi, sys.relations, phi)
    return vec(dphi)
end

# The analyzed batch for `nrhs` right hand sides, kept until another
# number is asked for, which releases it: its batch size reduced, once,
# to what cuDSS's estimate of its factors and the batch's arrays fit in
# `budget` bytes, to one system at least
function stationarysweep!(ds::DeviceStationary, sys::TransientSystem, nrhs::Int, budget::Integer)
    kept = ds.sweep[]
    !isnothing(kept) && size(kept.X, 2) == nrhs && return kept
    releasestationary!(ds)
    backend = sys.backend
    nz, N = length(ds.cap), ds.n + ds.nl2
    make(b) = (vals = backendzeros(backend, ComplexF64, nz, b);
        X = backendzeros(backend, ComplexF64, N, nrhs, b); B = backendzeros(backend, ComplexF64, N, nrhs, b);
        (; S = _cudss_sweep(ds.rowptr, ds.colind, vals, X, B; (; refinesteps = DEVICEREFINESTEPS, ds.kwargs...)...),
            vals, X, B, batch = b))
    each = 16*(nz + 2N*nrhs)
    b = clamp(min(ds.batch, budget ÷ max(each, 1)), 1, ds.batch)
    s = make(b)
    bytes = _cudss_sweepbytes(s.S) + b*each
    if bytes > budget && b > 1
        _cudss_release!(s.S)
        s = make(clamp(floor(Int, b*budget/bytes), 1, b))
    end
    ds.sweep[] = s
    return s
end
function releasestationary!(ds::DeviceStationary)
    isnothing(ds.sweep[]) || _cudss_release!(ds.sweep[].S)
    ds.sweep[] = nothing
    return nothing
end

# The operators at the batch's frequencies `ws` (the device vector `wd`)
# at the slopes `dphi`, assembled into the batch's values and factorized
function stationaryfactor!(s, ds::DeviceStationary, sys::TransientSystem, dphi, ws::Vector{Float64}, wd)
    backend = sys.backend
    stationaryvalueskernel!(backend, 64)(s.vals, ds.base, ds.cap, ds.cond, ds.dcoef, ds.ddelay, ds.jptr, ds.jjunction,
        ds.jcoef, dphi, wd; ndrange = size(s.vals))
    if !isempty(ds.op.rmap)
        p = ds.op.problem
        R = zeros(ComplexF64, length(ds.op.rmap), length(ws))
        for (k, w) in enumerate(ws)
            Rk = rationalmatrix(p, im*w, ds.op.Lscale, ds.n)
            nnz(Rk) == length(ds.op.rmap) || error("the rational blocks' term changed its pattern with the frequency.")
            R[:, k] .= nonzeros(Rk)
        end
        scatteraddkernel!(backend, 64)(s.vals, ds.rslots, tobackend(backend, R); ndrange = size(R))
    end
    _cudss_sweeprefactorize!(s.S)
    return s
end

@kernel function stationaryvalueskernel!(vals, @Const(base), @Const(cap), @Const(cond), @Const(dcoef), @Const(ddelay),
        @Const(jptr), @Const(jjunction), @Const(jcoef), @Const(dphi), @Const(ws))
    e, k = @index(Global, NTuple)
    @inbounds begin
        w = ws[k]
        s = complex(0.0, w)
        v = complex(base[e]) + s*s*cap[e] + s*cond[e] + dcoef[e]*cis(-w*ddelay[e])
        for c in jptr[e]:jptr[e + 1] - 1
            v += jcoef[c]*dphi[jjunction[c]]
        end
        vals[e, k] = v
    end
end

# `vals[slots[i], k] += R[i, k]`, the slots distinct
@kernel function scatteraddkernel!(vals, @Const(slots), @Const(R))
    i, k = @index(Global, NTuple)
    @inbounds vals[slots[i], k] += R[i, k]
end

# The rational blocks' states from the solution at each frequency of a
# batch, `(nzs, touched, batch)`: the state phasors `(i w I - A)^(-1) B`
# of each block times its incident waves (`incidentmap`) on the columns
# they read, from the problem's matrices; their transpose takes the
# states' cotangents to the adjoint's right hand side
function statemap(sys::TransientSystem, ds::DeviceStationary, ws::Vector{Float64})
    p = sys.problem
    nzs = blockstates(p)
    M = zeros(ComplexF64, nzs, length(ds.touched), length(ws))
    for (k, w) in enumerate(ws)
        Ga = incidentmap(sys, w, ds.n + ds.nl2)[:, ds.touched]
        prow = 0
        for b in p.blocks
            np, nz = length(b.signal), size(b.A, 1)
            nz > 0 && (M[b.zbase + 1:b.zbase + nz, :, k] .= (im*w*I - b.A) \ (b.B*Matrix(Ga[prow + 1:prow + np, :])))
            prow += np
        end
    end
    return M
end

# the stationary responses of `stationaryresponses` on a device, from the
# initial state `x0` on it, as device arrays
function stationaryresponses(ds::DeviceStationary, sys::TransientSystem, x0, injection, frequencies, t0, reference,
        budget::Integer)
    p = sys.problem
    backend = sys.backend
    n, nl2 = ds.n, ds.nl2
    nzs = blockstates(p)
    npre = lineprehistory(p, sys.h)
    v = Base.Fix1(tobackend, backend)
    starts = v(lineprehistorystarts(p, sys.h))
    inj = v(Matrix((sys.Lscale/phi0) .* injection))
    nb, nf = size(inj, 2), length(frequencies)
    flux, rate = backendzeros(backend, Float64, n, 2nb*nf), backendzeros(backend, Float64, n, 2nb*nf)
    waves = backendzeros(backend, Float64, nl2, npre, 2nb*nf)
    states = backendzeros(backend, Float64, nzs, 2nb*nf)
    tpre = v([t0 - (npre - j)*sys.h for j in 1:npre])
    dphi = stationaryslopes(ds, sys, x0)
    s = stationarysweep!(ds, sys, nb, budget)
    touched = v(ds.touched)
    for (; idx, place) in stationarybatches(nf, s.batch)
        ws = frequencies[idx]
        wd, pd = v(ws), v(place)
        stationaryfactor!(s, ds, sys, dphi, ws, wd)
        fill!(s.B, 0)
        view(s.B, 1:n, :, :) .= inj .* reshape(cis.(-reference .* wd), 1, 1, :)
        _cudss_sweepapply!(s.S, s.X, s.B)
        stationaryfluxkernel!(backend, 64)(flux, rate, s.X, wd, pd, t0, nb; ndrange = (n, nb, s.batch))
        nl2 > 0 && npre > 0 && stationarywaveskernel!(backend, 64)(waves, s.X, wd, pd, tpre, starts, n, nb;
            ndrange = (nl2, npre, nb, s.batch))
        nzs > 0 && stationarystateskernel!(backend, 64)(states, s.X, v(statemap(sys, ds, ws)), touched, wd, pd, t0, nb;
            ndrange = (nzs, nb, s.batch))
    end
    _cudss_sweepcheck(s.S)
    all(isfinite, flux) && all(isfinite, rate) && all(isfinite, waves) && all(isfinite, states) || throw(ArgumentError(
        "the stationary response of a bath is singular: an undamped mode at that frequency needs an explicit initial state."))
    return flux, rate, waves, states
end

@kernel function stationaryfluxkernel!(flux, rate, @Const(X), @Const(ws), @Const(place), t0, nb)
    i, b, k = @index(Global, NTuple)
    @inbounds f = place[k]
    if f > 0
        @inbounds begin
            w = ws[k]
            s = complex(0.0, w)
            Z = X[i, b, k]*cis(w*t0)
            c = 2*((f - 1)*nb + b - 1) + 1
            flux[i, c] = real(Z)
            rate[i, c] = real(s*Z)
            flux[i, c + 1] = real(-im*Z)
            rate[i, c + 1] = real(-im*s*Z)
        end
    end
end

@kernel function stationarywaveskernel!(waves, @Const(X), @Const(ws), @Const(place), @Const(tpre), @Const(starts), n, nb)
    r, j, b, k = @index(Global, NTuple)
    @inbounds f = place[k]
    if f > 0 && j >= starts[r]
        @inbounds begin
            a = X[n + r, b, k]*cis(ws[k]*tpre[j])
            c = 2*((f - 1)*nb + b - 1) + 1
            waves[r, j, c] = real(a)
            waves[r, j, c + 1] = real(-im*a)
        end
    end
end

@kernel function stationarystateskernel!(states, @Const(X), @Const(M), @Const(touched), @Const(ws), @Const(place), t0, nb)
    z, b, k = @index(Global, NTuple)
    @inbounds f = place[k]
    if f > 0
        @inbounds begin
            acc = zero(eltype(X))
            for t in eachindex(touched)
                acc += M[z, t, k]*X[touched[t], b, k]
            end
            Z = acc*cis(ws[k]*t0)
            c = 2*((f - 1)*nb + b - 1) + 1
            states[z, c] = real(Z)
            states[z, c + 1] = real(-im*Z)
        end
    end
end

# The initial terms of `stationaryinitialterms` on a device, as one
# `(m, 2 nb nf, N)` device array: per group of conditions sharing an
# initial state, grouped on the device, the transposed systems of each
# batch of frequencies solved for the cotangents of the whole group,
# which stay on the device.
function stationaryinitialterms(ds::DeviceStationary, sys::TransientSystem, x0s, injection, frequencies, t0, reference,
        initialflux, initialrate, initialwaves, initialstates, budget::Integer)
    p = sys.problem
    backend = sys.backend
    n, nl2 = ds.n, ds.nl2
    nzs = blockstates(p)
    npre = lineprehistory(p, sys.h)
    v = Base.Fix1(tobackend, backend)
    starts = v(lineprehistorystarts(p, sys.h))
    inj = sparse((sys.Lscale/phi0) .* injection)
    iptr, irow, ival = v(SparseArrays.getcolptr(inj)), v(rowvals(inj)), v(nonzeros(inj))
    nb, nf = size(inj, 2), length(frequencies)
    m, N = size(initialflux, 2), size(initialflux, 3)
    terms = backendzeros(backend, Float64, m, 2nb*nf, N)
    touched = v(ds.touched)
    for group in deviceinitialgroups(x0s)
        g = length(group)
        gd = v(group)
        LX = reshape(initialflux[:, :, group], n, m*g)
        LV = reshape(initialrate[:, :, group], n, m*g)
        LA = nl2 > 0 ? reshape(initialwaves[:, :, :, group], nl2, size(initialwaves, 2), m*g) : nothing
        LZ = nzs > 0 ? reshape(initialstates[:, :, group], nzs, m*g) : nothing
        dphi = stationaryslopes(ds, sys, view(x0s, :, first(group)))
        s = stationarysweep!(ds, sys, m*g, budget)
        for (; idx, place) in stationarybatches(nf, s.batch)
            ws = frequencies[idx]
            wd, pd = v(ws), v(place)
            stationaryfactor!(s, ds, sys, dphi, ws, wd)
            fill!(s.B, 0)
            view(s.B, 1:n, :, :) .= LX .+ reshape(complex.(0.0, wd), 1, 1, :) .* LV
            nl2 > 0 && npre > 0 && adjointwaveskernel!(backend, 64)(s.B, LA, wd, starts, n, npre, sys.h;
                ndrange = (nl2, m*g, s.batch))
            nzs > 0 && adjointstateskernel!(backend, 64)(s.B, LZ, v(statemap(sys, ds, ws)), touched;
                ndrange = (length(ds.touched), m*g, s.batch))
            _cudss_sweepapply!(s.S, s.X, s.B; transposed = true)
            adjointtermskernel!(backend, 64)(terms, s.X, iptr, irow, ival, wd, pd, gd, t0 - reference, nb, m;
                ndrange = (nb, m*g, s.batch))
        end
        _cudss_sweepcheck(s.S)
    end
    all(isfinite, terms) || throw(ArgumentError(
        "the stationary response of a bath is singular: an undamped mode at that frequency needs an explicit initial state."))
    return terms
end

# the prehistory's cotangents on the wave rows, with the phase of each
# sample's time relative to the start, over the columns its line reads
@kernel function adjointwaveskernel!(B, @Const(LA), @Const(ws), @Const(starts), n, npre, h)
    r, q, k = @index(Global, NTuple)
    @inbounds begin
        w = ws[k]
        total = zero(eltype(B))
        for j in starts[r]:npre
            total += cis(-w*(npre - j)*h)*LA[r, j, q]
        end
        B[n + r, q, k] = total
    end
end

# the states' cotangents through the transposed state map
@kernel function adjointstateskernel!(B, @Const(LZ), @Const(M), @Const(touched))
    t, q, k = @index(Global, NTuple)
    @inbounds begin
        acc = zero(eltype(B))
        for z in axes(LZ, 1)
            acc += M[z, t, k]*LZ[z, q]
        end
        B[touched[t], q, k] += acc
    end
end

# the solution at each bath's injection, with the phase of the start
# relative to the reference, as the cosine and the sine terms of the
# group's conditions
@kernel function adjointtermskernel!(terms, @Const(Y), @Const(iptr), @Const(irow), @Const(ival), @Const(ws), @Const(place),
        @Const(group), dt, nb, m)
    b, q, k = @index(Global, NTuple)
    @inbounds f = place[k]
    if f > 0
        @inbounds begin
            acc = zero(eltype(Y))
            for c in iptr[b]:iptr[b + 1] - 1
                acc += ival[c]*Y[irow[c], q, k]
            end
            P = acc*cis(ws[k]*dt)
            j = group[(q - 1) ÷ m + 1]
            qq = (q - 1) % m + 1
            col = 2*((f - 1)*nb + b - 1)
            terms[qq, col + 1, j] = real(P)
            terms[qq, col + 2, j] = imag(P)
        end
    end
end

# The conditions grouped by identical initial state, `x0s` on a device:
# each group's columns found by one comparison of every column with its
# first on the device, of which only the matches are read, in the order
# `initialstategroups` takes on the host
function deviceinitialgroups(x0s)
    N = size(x0s, 2)
    left = trues(N)
    groups = Vector{Int}[]
    while any(left)
        r = findfirst(left)
        same = Array(vec(all(x0s .== view(x0s, :, r:r); dims = 1)))
        members = findall(same .& left)
        left[members] .= false
        push!(groups, members)
    end
    return groups
end

# the Fourier bins of an input plan the bath frequencies fall on, for the
# incremental gain from the input modes; the bath is then the periodic
# Fourier mode of the record
function noiseinputbins(inputs, measurement, frequencies, weights)
    isnothing(inputs) && return Int[]
    inputs.times == measurement.times || throw(ArgumentError("the input and output modes must share the record."))
    period = length(inputs.times)*inputs.dt
    all(dw -> isapprox(dw, 2pi/period; rtol = 1e-10), weights) || throw(ArgumentError(
        "the gain from input modes needs the Fourier bath weights 2pi/(N dt) of the input plan's window: give `frequencies` and `weights` on its bins."))
    bins = round.(Int, frequencies .* period ./ 2pi)
    all(k -> 1 <= k <= length(inputs.frequencies), bins) &&
        all(j -> isapprox(frequencies[j], inputs.frequencies[bins[j]]; rtol = 1e-10), eachindex(bins)) ||
        throw(ArgumentError("the gain from input modes needs bath frequencies on the Fourier bins of the input plan's window."))
    all(j -> isapprox(sum(abs2, view(inputs.coefficients, bins, j)), 1; rtol = 1e-10), eachindex(inputs.ports)) ||
        throw(ArgumentError("the bath grid must cover every input mode."))
    return bins
end

function accumulatenoisegain!(gain, response, inputs, bins, frequencies, baths)
    isnothing(inputs) && return nothing
    nb, nf = length(baths), length(frequencies)
    mixing = zeros(size(response, 2), 2length(inputs.ports))
    for f in 1:nf, b in 1:nb, k in eachindex(inputs.ports)
        baths.channels[b].port == inputs.rows[k] || continue
        c = inputs.coefficients[bins[f], k]
        j = (f - 1)*nb + b
        mixing[2j - 1, 2k - 1] = mixing[2j, 2k] = real(c)
        mixing[2j, 2k - 1] = imag(c)
        mixing[2j - 1, 2k] = -imag(c)
    end
    mul!(gain, response, tobackend(KernelAbstractions.get_backend(gain), mixing), 1.0, 1.0)
    return nothing
end

# The memory the noise contraction may take on its backend, in bytes:
# the caller's `memorybudget`, or without one the share
# `NOISEMEMORYSHARE` of the free memory.
const NOISEMEMORYSHARE = 0.25
noisebudget(backend, memorybudget::Union{Nothing,Int}) = isnothing(memorybudget) ?
    floor(Int, NOISEMEMORYSHARE*freememory(backend)) : memorybudget

# The memory beyond which the noise refuses work it cannot tile, the
# directions of the forward method and the frequencies a pumped block
# correlates: the caller's `memorybudget`, and without one the same share
# of the memory a refusal is measured against (`memorycapacity`), the
# device's free memory or the host's total.
noiserefusalbudget(backend, memorybudget::Union{Nothing,Int}) = isnothing(memorybudget) ?
    floor(Int, NOISEMEMORYSHARE*memorycapacity(backend)) : memorybudget

# The columns of the adjoint a tile of the noise buffers before it
# contracts them with the quadratures of its frequencies by one product
# (see `noisetile!`).
const NOISEBLOCK = 64

# The bytes the matrices of the blocks' correlated baths take at the
# frequencies `ws` (see `GroupCorrection`), for `m` objectives: shared by
# the workers, each group's covariance and commutator at every frequency,
# `32 p^2` bytes a frequency for `p` channels, and a pumped block's
# ladders (see `pumpedladders`), a covariance and a commutator over the
# quadratures of the `P` frequencies each ladder of the pump relates,
# `64 p^2 P^2`; and each worker's scratch on them.
function groupbytes(baths::TransientNoiseBaths, m::Int, ws::AbstractVector)
    isempty(baths.groups) && return (; shared = 0, worker = 0)
    shared, pmax, lmax = 0, 0, 0
    for g in baths.groups
        p = length(g.channels)
        pmax = max(pmax, p)
        block = baths.problem.blocks[g.block].definition
        if block isa LinearizedScattering
            signed = Float64[s*w for w in ws for s in (1, -1)]
            for ladder in pumpladders(block.wp, signed)
                P = length(unique((i + 1) ÷ 2 for i in ladder))
                shared += 64*p^2*P^2
                lmax = max(lmax, 2p*P)
            end
        else
            shared += 32*p^2*length(ws)
        end
    end
    return (; shared, worker = 48*m*pmax + 24*m^2 + 16*m*lmax)
end

# The tiles of the noise contraction of `N` conditions within `budget`
# bytes, for `nb` baths, `m` objectives, `nt` recorded times and `nf`
# frequencies: whether the sums are taken on the bins, the conditions and
# the frequencies of a tile, the workers `workers(c)` of a tile of `c`
# conditions, and the bytes the tile holds, or no frequency (`nft = 0`)
# where one condition at one frequency exceeds the budget; with the bytes
# of one condition at every frequency, `whole`, and at one, `least`, the
# smallest tile. The bytes are
# those of the contraction's own arrays, which grow with the baths and
# the frequencies; the adjoint's stepping, the solution and the results
# are not among them. Each worker takes `k` conditions at once, one on
# the host and the tile on a device, and holds for them the sums of
# their columns against the quadratures, `16 nb m f k` bytes, with the
# block of `NOISEBLOCK` columns buffered, `8 NOISEBLOCK nb m k`, and
# their quadratures, `16 NOISEBLOCK f`; or on the bins each condition's
# kept columns at every time, `24 nb m nt k` bytes, as much again for
# their transform, and the transform's work, `32 nb m nt k`, with the
# bins' sums, `16 nb m f k`, twice on a device; the conditions'
# stationary initial terms, `16 nb m f k`; the scratch
# of one condition's response, its gathered baths' columns and its
# initial terms, `48 nb m f` bytes, and on a device their copy, and the
# bath amplitudes of the tile's frequencies, `8 nb f`, twice on a
# device; and the scratch of the blocks' groups, whose matrices the
# workers share (`groups(f)`, see `groupbytes`). The largest tile of
# conditions which holds every frequency is taken, on the bins where
# they are asked for and one condition fits there; where no condition
# fits with every frequency, one condition takes as many frequencies as
# fit.
function noisetiling(budget::Integer, nb::Int, m::Int, nt::Int, nf::Int, N::Int, host::Bool, workers, onbins::Bool;
        groups = f -> (; shared = 0, worker = 0))
    copies = host ? 1 : 2
    function bytes(c, f, bins)
        k = host ? 1 : c
        g = groups(f)
        sums = bins ? 80*nb*m*nt*k + 16*copies*nb*m*f*k : 16*nb*m*f*k + 8*NOISEBLOCK*nb*m*k + 16*NOISEBLOCK*f + 8f
        call = sums + 16*nb*m*f*k + (32 + 16*copies)*nb*m*f + 8*copies*nb*f + g.worker
        return workers(c)*call + g.shared
    end
    for bins in (onbins ? (true, false) : (false,))
        c = N
        while c > 0 && bytes(c, nf, bins) > budget
            c -= 1
        end
        c > 0 && return (; onbins = bins, ctile = c, nft = nf, workers = workers(c), bytes = bytes(c, nf, bins),
            whole = bytes(1, nf, false), least = bytes(1, 1, false))
    end
    nft = nf - 1
    while nft > 0 && bytes(1, nft, false) > budget
        nft -= 1
    end
    return (; onbins = false, ctile = 1, nft, workers = workers(1), bytes = bytes(1, max(nft, 1), false),
        whole = bytes(1, nf, false), least = bytes(1, 1, false))
end

# The bytes the forward noise holds at once, of `ndir` directions over
# `N` conditions of `n` states, `nj` junctions, `nl2` line waves of
# `npre` columns of prehistory, `nz` block states and `m` objectives on
# `nt` recorded times, its tangent stepped by `workers` workers of `per`
# conditions each (see `measuredtangent`): the directions' currents at
# the grid and the stage times, three a time, and each worker's copy of
# them; for every condition its initial perturbations, the flux, the
# rate, the prehistory and the states, and its responses twice over;
# and for each condition a worker holds, its copy of the perturbations
# and, per direction, the tangent's work, a dozen vectors over the
# states and one over the junctions (see `responsebytes`), the lines'
# ring of waves and their three vectors, and with blocks (`blocks`) the
# blocks' stage work; and the amplitude, the scale and the target of
# each direction.
function forwardnoisebytes(ndir::Int, nt::Int, N::Int, workers::Int, per::Int, n::Int, nj::Int, nl2::Int, npre::Int,
        nz::Int, m::Int, blocks::Bool)
    perturbation = 2n + nl2*npre + nz
    work = perturbation + 12n + nj + nl2*(linering(npre) + 3) + (blocks ? 17n + 9nz : 0)
    return sizeof(Float64)*ndir*(3nt*(1 + workers) + N*(perturbation + 2m) + workers*per*work + 3)
end

# The classical equilibrium the noise starts from. The state must be a
# fixed point of the circuit under the drive at that time: the drift
# balances the drive, no inductive flux and no junction phase moves, the
# drive did not change just before, the waves the lines hold over their
# delays before the start, `history` as `(port, column)`, which arrive
# during the record, up to its last time `stop`, force what the latest
# does, each line port's at its own arrival, and the linearization
# there, whose stationary response is the prehistory, is stable (see
# `stationarystable`). A node with only conductance and capacitance may
# carry a constant voltage, since its flux never enters an equation. The
# prehistory of an arbitrary waveform cannot be proved from its values,
# so that the drive was constant before the record remains the user's
# contract. Each check holds equation by equation, so that a part of the
# circuit nothing couples to an equation does not move its verdict: a
# current to `rtol` of that equation's own currents, the inductive and
# the conductive ones element by element, each element at the difference
# of the fluxes or the rates across it (`elementterms`), with their
# rounding at the fluxes and the rates as given, a junction's through its
# stiffness at the fluxes its phase is the difference of, so that neither the
# flux offset of a subnetwork nor the voltage it sits at allows a
# current within it, whatever weak element ties it to ground, and to the
# current the state's own tolerance makes through that equation's terms
# (`equilibriumallowance`), each phase to `atol` of the trajectory
# (`transientsolve`), so that a state within the trajectory's tolerance
# of a balanced one is at rest and a current the state carries beyond it
# is not; a motion to the same tolerance over a step `h`: the rates an
# equation's inductive terms sum, and those a junction's phase sums,
# each to the rate its state's own tolerance makes over a step and to
# `rtol` of itself, and to `rtol` over a step of the flux an inductive
# term reads or of the phase a junction holds (`heldphases`, a
# sinusoidal junction's within one period, whose turns no equation
# reads), so that the rate a solve leaves on a flux it holds balanced,
# which grows with the flux, is rest and a motion the trajectory
# resolves in a step, a running junction's at any number of turns, is
# not. The relative parts of the inductive terms are again element by
# element, so that neither that offset nor the voltage the subnetwork
# sits at allows a motion within it, the rates beside them at their
# rounding and at that of the fluxes over a step, `fluxrounding` of each:
# a rate which moves a flux by less than its rounding a step is the
# rest of a flux far from zero, a junction's many turns on. The rate of
# a scattering block's port current is left out of
# it: no equation reads it and a solve does not carry it, and that
# current rests where the block's states and the rates of its nodes do.
# A block's drift to `rtol` of its two terms and `blockatol` of its
# state matrix on its states, the rounding of a fit whose poles span
# decades.
function transientstationary(sys::TransientSystem, x, v, t, p::TransientProblem = sys.problem, waves = zeros(2length(p.lines)),
        states = zeros(blockstates(p)); history = nothing, stop = t, rtol::Float64 = 1e-6, atol::Float64,
        blockatol::Float64 = 1e-12, fluxrounding::Float64 = eps(Float64))
    G, L, RJ, lmolj = p.G, p.L, p.RJ, p.lmolj
    xh, vh = Array(x), Array(v)
    # the drive with the lines' arriving waves and the blocks' resting
    # waves, the rest of the equilibrium
    linevalues = lineforcing(p, arrivingwaves(p, Array(waves)))
    resting = blockstates(p) > 0 ? restingwaves(sys, reshape(Array(states), :, 1), t)[:, 1] : nothing
    b = hostdrivecurrent(sys, t, p, linevalues, resting)
    phi = RJ*xh
    hr = hostrelations(sys.relations)
    junctions = lmolj .* relationat(hr, phi)
    r = G*vh .+ L*xh .+ transpose(RJ)*junctions .- b
    allowance, tau = equilibriumallowance(p, atol, sys.h)
    aRJ = abs.(RJ)
    # through each junction's stiffness, the tolerance of its phase and
    # the rounding of the node fluxes it is the difference of
    allowance .+= transpose(aRJ)*(abs.(lmolj .* derivativeat(hr, phi)) .* (aRJ*(tau .+ RESIDUALROUNDOFF .* abs.(xh))))
    gterms, lterms = elementterms(G, p), elementterms(L, p)
    scale = rtol .* (termmagnitudes(vh, gterms, CPU()) .+ termmagnitudes(xh, lterms, CPU()) .+
        transpose(aRJ)*abs.(junctions) .+ abs.(b)) .+ RESIDUALROUNDOFF .* (abs.(G)*abs.(vh) .+ abs.(L)*abs.(xh)) .+ allowance
    # a rational block's states are at rest under the incident waves of
    # the state: `A z + B a = 0`
    for bl in p.blocks
        nz = size(bl.A, 1)
        nz == 0 && continue
        rate = [(bl.signal[q] > 0 ? vh[bl.signal[q]] : 0.0) - (bl.ref[q] > 0 ? vh[bl.ref[q]] : 0.0) for q in eachindex(bl.signal)]
        current = xh[bl.auxbase + 1:bl.auxbase + length(bl.signal)] .* (phi0/sys.Lscale)
        a = (phi0 .* rate ./ sqrt.(bl.R) .+ sqrt.(bl.R) .* current) ./ 2
        z = Array(states)[bl.zbase + 1:bl.zbase + nz]
        drift = bl.A*z .+ bl.B*a
        norm(drift, Inf) <= rtol*max(norm(bl.A*z, Inf), norm(bl.B*a, Inf)) + blockatol*norm(bl.A, Inf)*max(norm(z, Inf), 1.0) ||
            throw(ArgumentError(lazy"the noise needs a classical equilibrium at the start of the record: the states of the scattering block at $(bl.path) are not at rest under the incident waves there; start the solve before the drive."))
    end
    all(abs.(r) .<= scale) || throw(ArgumentError(
        "the noise needs a classical equilibrium at the start of the record, where the stationary response of the baths is the circuit's prehistory: the drift does not balance the drive there; start the solve before the drive."))
    vm = copy(vh)
    for bl in p.blocks
        vm[bl.auxbase + 1:bl.auxbase + length(bl.signal)] .= 0
    end
    xm = copy(xh)
    for bl in p.blocks
        xm[bl.auxbase + 1:bl.auxbase + length(bl.signal)] .= 0
    end
    still = tau ./ sys.h .+ RESIDUALROUNDOFF .* abs.(vm) .+ (fluxrounding/sys.h) .* abs.(xm)
    inductive = abs.(L)*still .+ rtol .* termmagnitudes(vm, lterms, CPU()) .+ (rtol/sys.h) .* termmagnitudes(xh, lterms, CPU())
    phases = RJ*vm
    all(abs.(L*vm) .<= inductive) &&
        all(abs.(phases) .<= aRJ*still .+ rtol .* abs.(phases) .+ (rtol/sys.h) .* heldphases(phi, hr)) || throw(ArgumentError(
        "the noise needs a classical equilibrium at the start of the record: an inductive flux or a junction phase is moving there, so the circuit is not stationary; start the solve before the drive."))
    before = hostdrivecurrent(sys, t - sys.h, p, linevalues, resting)
    all(abs.(before .- b) .<= scale) || throw(ArgumentError(
        "the noise needs a constant drive before the start of the record, whose stationary state is the circuit's prehistory; start the solve before the drive changes."))
    if !isnothing(history)
        # each line port's own arrivals, held constant one port at a time
        # over the columns the integrator's stencils read at `t - delay`
        # for the times `t` of the record, from its start to `stop`: waves
        # of lines of different delays which meet at a node arrive at
        # their own times, so their sum over one departure column does not
        # show what arrives
        npre = size(history, 2)
        inject, tpre, weights = hostsparse(sys.lineinjection), linestart(t, npre, sys.h), zeros(6)
        reads = map(axes(inject, 2)) do k
            delay = p.lines[(k + 1) ÷ 2].delay
            lo, _ = linestencil!(weights, t - delay, tpre, sys.h, typemax(Int) ÷ 2)
            hi, nst = linestencil!(weights, stop - delay, tpre, sys.h, typemax(Int) ÷ 2)
            return lo + 1:min(hi + nst, npre)
        end
        # each line port's largest change of its forcing over the columns
        # it reads, and the currents those inject into each equation
        change = zeros(length(reads))
        for c in axes(history, 2)
            arriving = lineforcing(p, arrivingwaves(p, view(history, :, c)))
            for k in eachindex(reads)
                c in reads[k] && (change[k] = max(change[k], abs(arriving[k] - linevalues[k])))
            end
        end
        all(abs.(inject)*change .<= scale) || throw(ArgumentError(
            "the noise needs a classical equilibrium at the start of the record: a transmission line holds a wave in flight, which arrives during the record; start the solve before the drive."))
    end
    stationarystable(p, derivativeat(hr, phi); rtol)
    return nothing
end

# The magnitudes of the terms of the equations `A x` at the values `X`, a
# column per condition, element by element: a two terminal element
# between nodes `i` and `j`, their entry of `A`, as its value times
# `|x_i - x_j|`, and the elements from node `i` to ground, the part of
# its row the entries between nodes leave, times `|x_i|`, so that
# neither the offset of a subnetwork nothing ties to ground nor a weak
# element that does sets the scale of a difference within it; the row of
# a scattering block's port current reads each port across its
# terminals, and every other entry, those of the auxiliary currents, is
# `|A_ij| |x_j|`. Returns the sparse maps `(D, W, g, P)` of the terms
# `W |D X| + g |X| + P |X|` (see `termmagnitudes`).
function elementterms(A::SparseMatrixCSC, p::TransientProblem)
    n, nn = size(A, 1), p.Nnodal
    di, dj, dv, wi, wv = Int[], Int[], Float64[], Int[], Float64[]
    # a term `w |x_a - x_b|` of `row`, `a` or `b` zero for ground
    function difference!(row, a, b, w)
        e = length(wv) + 1
        a > 0 && (push!(di, e); push!(dj, a); push!(dv, 1.0))
        b > 0 && (push!(di, e); push!(dj, b); push!(dv, -1.0))
        push!(wi, row); push!(wv, w)
    end
    ported = Set{Tuple{Int,Int}}()
    for bl in p.blocks, q in eachindex(bl.signal), r in eachindex(bl.signal)
        aux, a, b = bl.auxbase + q, bl.signal[r], bl.ref[r]
        # a port with both terminals on ground has no voltage, and no term
        a == b == 0 && continue
        w = abs(A[aux, a > 0 ? a : b])
        iszero(w) && continue
        push!(ported, (aux, a), (aux, b))
        difference!(aux, a, b, w)
    end
    g = zeros(n)
    pi_, pj, pv = Int[], Int[], Float64[]
    for (i, j, a) in zip(findnz(A)...)
        iszero(a) && continue
        if i <= nn && j <= nn
            g[i] += a
            i != j && difference!(i, i, j, abs(a))
        elseif (i, j) ∉ ported
            push!(pi_, i); push!(pj, j); push!(pv, abs(a))
        end
    end
    E = length(wv)
    return sparse(di, dj, dv, E, n), sparse(wi, 1:E, wv, n, E), abs.(g), sparse(pi_, pj, pv, n, n)
end

termmagnitudes(X, (D, W, g, P), ::CPU) = W*abs.(D*X) .+ g .* abs.(X) .+ P*abs.(X)
function termmagnitudes(X, (D, W, g, P), backend)
    out = tobackend(backend, g) .* abs.(X)
    work = backendzeros(backend, Float64, size(X)...)
    if nnz(P) > 0
        stepmul!(work, devicesparse(P, backend), abs.(X))
        out .+= work
    end
    if size(D, 1) > 0
        differences = backendzeros(backend, Float64, size(D, 1), size(X, 2))
        stepmul!(differences, devicesparse(D, backend), X)
        differences .= abs.(differences)
        stepmul!(work, devicesparse(W, backend), differences)
        out .+= work
    end
    return out
end

# The magnitude of the phase each junction holds, `phi` its branch phase:
# a sinusoidal relation's within one period of zero, the turns of which
# no equation reads, and a polynomial relation's as it is. A junction is
# held to `rtol` of it over a step in the motion check, as an inductor to
# `rtol` of its flux.
function heldphases(phi, r::JunctionRelations, backend = CPU())
    within = phi .- (2pi) .* round.(phi ./ (2pi))
    allsinusoidal(r) && return abs.(within)
    return abs.(ifelse.(tobackend(backend, sinusoidalmask(r)), within, phi))
end

# The absolute allowance of each equation of the equilibrium checks: the
# current that a state within the trajectory's tolerance of the given one
# makes through that equation's own terms, so that a residual below it is
# the residual of a balanced state that close. Each node's phase is held
# to `atol`, the absolute tolerance of the trajectory in the units of its
# state, a flux of `atol*phi0`, and its rate to `atol/h`, the rate that
# flux makes over a step `h`; a coupled inductor's current to the current
# that flux drives through its self inductance, and a scattering block's
# port current to the current that rate drives through its reference
# resistance. The conductances and the stiffness carry these into each
# equation, in magnitude, the junctions' at their phases by the caller
# from the tolerances `tau` returned; neither the inductance scale of the
# equations nor any part of the circuit an equation's terms do not reach
# enters. Returns the allowance without the junctions' and `tau`.
function equilibriumallowance(p::TransientProblem, atol::Float64, h::Float64)
    n, nn = length(p), p.Nnodal
    tau, rate = fill(atol, n), zeros(n)
    rate[1:nn] .= atol/h
    for k in eachindex(p.coupledbranches)
        a = nn + k
        self = abs(p.L[a, a])
        tau[a] = iszero(self) ? 0.0 : atol/self
    end
    for bl in p.blocks, q in eachindex(bl.signal)
        tau[bl.auxbase + q] = p.Lscale*(atol/h)/bl.R[q]
    end
    return abs.(p.L)*tau .+ abs.(p.G)*rate, tau
end

# The tolerance of the energy tests of the stationary check, relative to
# the terms a pivot of theirs cancels: the elements of a capacitance, a
# conductance or a stiffness which cancel in the sum of a node's elements
# (`elementssemidefinite`), each within a few roundings, and for the
# inductance matrix of coupled inductors, whose entries are coefficients,
# the largest row sum of the matrix on its unit diagonal scale
# (`semidefinite`), as its rank is found (`COUPLEDRANKRTOL`). A smaller
# negative energy than that is not resolved by the matrix formed; a
# larger one is.
const SEMIDEFINITERTOL = 16*eps(Float64)


# The checks of `transientstationary` for every condition of a batch on a
# device at once, the states where the solve left them: the drift against
# the drive, the motion, the drive's constancy, the waves in flight and
# the blocks' states at rest, each a reduction per condition on the
# device of which the host reads one value per condition and check. The
# drives are evaluated on the host, as the steps evaluate them, and their
# currents formed on the device. The stability of the linearization
# (`stationarystable`) is decided once per distinct initial state, from
# the junctions' phases there, which the host reads: a certification
# depends on nothing else. Its sparse factorizations, of setup size, run
# on the host, where they are faster than an analysis on the device; the
# finite eigenvalues of an active part's pencil, dense, on the device
# (`pencilmodes`), and their verdicts on the host (`stationarymodes`).
function devicestationarychecks(sys::TransientSystem, sol::TransientBatchSolution; rtol::Float64 = 1e-6,
        atol::Float64, blockatol::Float64 = 1e-12, fluxrounding::Float64 = eps(Float64))
    p = sys.problem
    problems = sol.problems
    backend = sys.backend
    n, N = length(p), length(problems)
    t = first(sol.times)
    v = Base.Fix1(tobackend, backend)
    X, V = ondevice(backend, reshape(sol.initialflux, n, N)), ondevice(backend, reshape(sol.initialrate, n, N))
    nd = length(p.drives)
    hostvalues = zeros(nd, N)
    drivevalues!(hostvalues, problems, t)
    b = backendzeros(backend, Float64, n, N)
    stepmul!(b, sys.injection, v(hostvalues))
    b .+= sys.constant
    # the lines' forcing from the far ports' initial waves, and the blocks'
    # resting waves at their states
    nl2 = 2length(p.lines)
    linemap = nothing
    if nl2 > 0
        W0 = ondevice(backend, reshape(sol.initialwaves, nl2, N))
        swap = [isodd(k) ? k + 1 : k - 1 for k in 1:nl2]
        linemap = sparse(1:nl2, swap, [2/sqrt(p.lines[(k + 1) ÷ 2].Z) for k in 1:nl2], nl2, nl2)
        lb = backendzeros(backend, Float64, n, N)
        stepmul!(lb, devicesparse(hostsparse(sys.lineinjection)*linemap, backend), W0)
        b .+= lb
    end
    nzs = blockstates(p)
    if nzs > 0
        Z0 = ondevice(backend, reshape(sol.initialstates, nzs, N))
        cp = sys.collocation.coupling
        w = modulationweights!(ones(length(cp.terms)), p, cp, t)
        Cz = sum(w[j] .* cp.Cblk[j] for j in eachindex(cp.terms))
        zb = backendzeros(backend, Float64, n, N)
        stepmul!(zb, devicesparse(sparse(hostsparse(sys.blockscatter)*Cz), backend), Z0)
        b .+= zb
        # each block's states at rest under the incident waves of the state
        gi, gj, gv, xi, xj, xv = Int[], Int[], Float64[], Int[], Int[], Float64[]
        prow = 0
        for bl in p.blocks, q in eachindex(bl.signal)
            r = prow + q
            bl.signal[q] > 0 && (push!(gi, r); push!(gj, bl.signal[q]); push!(gv, phi0/(2sqrt(bl.R[q]))))
            bl.ref[q] > 0 && (push!(gi, r); push!(gj, bl.ref[q]); push!(gv, -phi0/(2sqrt(bl.R[q]))))
            push!(xi, r); push!(xj, bl.auxbase + q); push!(xv, sqrt(bl.R[q])*phi0/(2sys.Lscale))
            q == length(bl.signal) && (prow += length(bl.signal))
        end
        np = prow
        a = backendzeros(backend, Float64, np, N)
        ax = backendzeros(backend, Float64, np, N)
        stepmul!(a, devicesparse(sparse(gi, gj, gv, np, n), backend), V)
        stepmul!(ax, devicesparse(sparse(xi, xj, xv, np, n), backend), X)
        a .+= ax
        Ab = blockdiag([sparse(bl.A) for bl in p.blocks]...)
        Bb = blockdiag([sparse(bl.B) for bl in p.blocks]...)
        Az, Ba = backendzeros(backend, Float64, nzs, N), backendzeros(backend, Float64, nzs, N)
        stepmul!(Az, devicesparse(Ab, backend), Z0)
        stepmul!(Ba, devicesparse(Bb, backend), a)
        for bl in p.blocks
            nz = size(bl.A, 1)
            nz == 0 && continue
            rows = bl.zbase + 1:bl.zbase + nz
            drift = Array(vec(maximum(abs, view(Az, rows, :) .+ view(Ba, rows, :); dims = 1)))
            az = Array(vec(maximum(abs, view(Az, rows, :); dims = 1)))
            ba = Array(vec(maximum(abs, view(Ba, rows, :); dims = 1)))
            zn = Array(vec(maximum(abs, view(Z0, rows, :); dims = 1)))
            all(drift .<= rtol .* max.(az, ba) .+ blockatol*norm(bl.A, Inf) .* max.(zn, 1.0)) ||
                throw(ArgumentError(lazy"the noise needs a classical equilibrium at the start of the record: the states of the scattering block at $(bl.path) are not at rest under the incident waves there; start the solve before the drive."))
        end
    end
    nj = length(p.lmolj)
    phi = backendzeros(backend, Float64, nj, N)
    current = backendzeros(backend, Float64, nj, N)
    if nj > 0
        stepmul!(phi, sys.RJ, X)
        relationinto!(current, sys.relations, phi)
        current .*= sys.lmolj
    end
    r, work = backendzeros(backend, Float64, n, N), backendzeros(backend, Float64, n, N)
    stepmul!(r, sys.G, V)
    stepmul!(work, sys.L, X); r .+= work
    nj > 0 && (stepmul!(work, sys.RJt, current); r .+= work)
    r .-= b
    # each equation's own currents, the conductive and the inductive
    # element by element (`elementterms`), the junctions' and the drive
    # from the magnitudes of the matrices and of the state
    absolute = A -> devicesparse(abs.(hostsparse(A)), backend)
    aG, aL, aRJ = absolute(sys.G), absolute(sys.L), absolute(sys.RJ)
    lterms = elementterms(p.L, p)
    scale = abs.(b) .+ termmagnitudes(V, elementterms(p.G, p), backend) .+ termmagnitudes(X, lterms, backend)
    nj > 0 && (stepmul!(work, absolute(sys.RJt), abs.(current)); scale .+= work)
    # and the current the state's tolerance makes through them
    # (`equilibriumallowance`), the junctions' at each condition's phases,
    # and the rounding of the conductive and the inductive currents at
    # the rates and the fluxes as given
    allowance, tau = equilibriumallowance(p, atol, sys.h)
    scale .= rtol .* scale .+ v(allowance)
    stepmul!(work, aG, abs.(V)); scale .+= RESIDUALROUNDOFF .* work
    stepmul!(work, aL, abs.(X)); scale .+= RESIDUALROUNDOFF .* work
    if nj > 0
        slope = backendzeros(backend, Float64, nj, N)
        derivativeinto!(slope, sys.relations, phi)
        # through each junction's stiffness, the tolerance of its phase
        # and the rounding of the node fluxes it is the difference of
        reach = backendzeros(backend, Float64, nj, N)
        stepmul!(reach, aRJ, abs.(X))
        slope .= abs.(slope .* sys.lmolj) .* (v(abs.(hostsparse(sys.RJ))*tau) .+ RESIDUALROUNDOFF .* reach)
        stepmul!(work, absolute(sys.RJt), slope); scale .+= work
    end
    exceeds(e) = any(Array(vec(maximum(e .- scale; dims = 1))) .> 0)
    exceeds(abs.(r)) && throw(ArgumentError(
        "the noise needs a classical equilibrium at the start of the record, where the stationary response of the baths is the circuit's prehistory: the drift does not balance the drive there; start the solve before the drive."))
    # the rate each state's tolerance makes over a step and its
    # rounding, summed as the inductive terms and the junctions' phases
    # sum the rates, without those of the blocks' port currents, and
    # `rtol` of the inductive terms at the rates and over a step at the
    # fluxes (`elementterms`), and of a junction's phase rate and over a
    # step of the phase it holds (`heldphases`)
    carried = ones(n)
    for bl in p.blocks
        carried[bl.auxbase + 1:bl.auxbase + length(bl.signal)] .= 0
    end
    Vm = isempty(p.blocks) ? V : V .* v(carried)
    still = v(tau) ./ sys.h .+ RESIDUALROUNDOFF .* abs.(Vm) .+ (fluxrounding/sys.h) .* abs.(isempty(p.blocks) ? X : X .* v(carried))
    stepmul!(work, sys.L, Vm)
    stepmul!(r, aL, still)
    r .+= rtol .* termmagnitudes(Vm, lterms, backend) .+ (rtol/sys.h) .* termmagnitudes(X, lterms, backend)
    moving = any(Array(vec(maximum(abs.(work) .- r; dims = 1))) .> 0)
    if nj > 0
        rates = backendzeros(backend, Float64, nj, N)
        held = heldphases(phi, sys.relations, backend)
        stepmul!(phi, sys.RJ, Vm)
        stepmul!(rates, aRJ, still)
        rates .+= rtol .* abs.(phi) .+ (rtol/sys.h) .* held
        moving |= any(Array(vec(maximum(abs.(phi) .- rates; dims = 1))) .> 0)
    end
    moving && throw(ArgumentError(
        "the noise needs a classical equilibrium at the start of the record: an inductive flux or a junction phase is moving there, so the circuit is not stationary; start the solve before the drive."))
    # the drive a step before: the lines and the blocks force the same
    before = zeros(nd, N)
    drivevalues!(before, problems, t - sys.h)
    stepmul!(work, sys.injection, v(before .- hostvalues))
    exceeds(abs.(work)) && throw(ArgumentError(
        "the noise needs a constant drive before the start of the record, whose stationary state is the circuit's prehistory; start the solve before the drive changes."))
    if nl2 > 0 && !isnothing(sol.history)
        # each line port's arrivals over the columns its stencils read for
        # the times of the record, against the forcing of the initial waves
        H = ondevice(backend, reshape(sol.history, nl2, :, N))
        npre = size(H, 2)
        inject, tpre, weights = hostsparse(sys.lineinjection), linestart(t, npre, sys.h), zeros(6)
        reads = zeros(nl2, npre)
        for k in 1:nl2
            delay = p.lines[(k + 1) ÷ 2].delay
            lo, _ = linestencil!(weights, t - delay, tpre, sys.h, typemax(Int) ÷ 2)
            hi, nst = linestencil!(weights, last(sol.times) - delay, tpre, sys.h, typemax(Int) ÷ 2)
            reads[k, lo + 1:min(hi + nst, npre)] .= 2/sqrt(p.lines[(k + 1) ÷ 2].Z)
        end
        swap = [isodd(k) ? k + 1 : k - 1 for k in 1:nl2]
        # each line port's largest change of its forcing over the columns
        # it reads, and the currents those inject into each equation
        change = reshape(maximum(v(reads) .* abs.(H[swap, :, :] .- reshape(W0[swap, :], nl2, 1, N)); dims = 2), nl2, N)
        stepmul!(work, devicesparse(abs.(inject), backend), change)
        exceeds(work) && throw(ArgumentError(
            "the noise needs a classical equilibrium at the start of the record: a transmission line holds a wave in flight, which arrives during the record; start the solve before the drive."))
    end
    # the stability, once per distinct initial state, from its phases
    hr = hostrelations(sys.relations)
    for group in deviceinitialgroups(X)
        j = first(group)
        stationarystable(problems[j], derivativeat(hr, Array(view(initialphases(sys, X, j), :))); rtol, backend)
    end
    return nothing
end

# the junctions' phases at the initial state of condition `j`
function initialphases(sys::TransientSystem, X, j::Int)
    phi = backendzeros(sys.backend, Float64, length(sys.problem.lmolj), 1)
    length(phi) > 0 && stepmul!(phi, sys.RJ, X[:, j:j])
    return phi
end

# Refuse a linearization at an equilibrium which is not stable: the
# circuit `p` with its junctions at the slopes `slope`, the derivatives of
# their relations, its stiffness `K = L + RJ' diag(lmolj slope) RJ`. Where
# the capacitance, the conductance and the stiffness are symmetric entry by
# entry and the first two positive semidefinite (`semidefinite`, to the
# rounding `semidefinitertol` of their unit diagonal scale), the
# conductance without the lines' admittance (`lumpedconductance`), a
# passive circuit, the energy
# `v'Cv/2 + x'Kx/2` decays and the circuit is stable where `K` is positive
# definite, which a sparse Cholesky factorization of `K` scaled to a unit
# diagonal decides without a shift, so that no stiff element elsewhere sets
# the scale a negative stiffness is measured against; without blocks and
# coupled inductors, where `K` positive semidefinite, each part's
# stiffness, decides as well. Where neither does, each part of the circuit nothing couples to the rest is stable
# where it is passive (`passivereason`: its stiffness through the coupled
# inductors' inductance matrix and its blocks' passivity), which no
# pencil's rounding moves. Otherwise, an active block or a stiffness not
# positive semidefinite, a part without lines or pumped
# blocks has the modes `det(s^2 C + s G + K + R(s)) = 0`, with the
# rational blocks' term `R(s)` carried by their states, the finite
# generalized eigenvalues of its companion pencil (`stationarymodes`), and
# none may grow beyond the rounding of the circuit's entries: a mode with
# a positive real part is accepted only where a circuit whose entries are
# moved within that rounding has it decaying, as for a lossless mode or a
# free flux, a mode at zero which the rounding moves by up to its square
# root where two such modes meet, and is refused otherwise, its growth
# resolved or its sign not; modes whose reaches overlap, as near a
# repeated mode, where each one's is wide, are judged together, so that
# no decaying member averages away a growing one (`modeverdicts`). The
# parts of the circuit nothing couples to each other are judged apart
# (`coupledparts`). Lines, whose delays give modes no pencil holds, are lossless, so a part with lines is stable where
# it is passive (`passivewithlines`), and one which is not is refused
# rather than vouched for. A part joined to a pumped block, whose periodic
# conversion none of this follows, is judged by its junctions alone: its
# stability is not certified, and is the caller's.
function stationarystable(p::TransientProblem, slope::AbstractVector; rtol::Float64 = 1e-6,
        semidefinitertol::Float64 = SEMIDEFINITERTOL, backend::Backend = CPU())
    K = p.L + transpose(p.RJ)*Diagonal(p.lmolj .* slope)*p.RJ
    C, G = p.C, isempty(p.lines) ? p.G : lumpedconductance(p)
    pumped = any(b -> !isempty(b.modulations), p.blocks)
    passive = !pumped && blockstates(p) == 0 && symmetricentries(K; rtol) && symmetricentries(G; rtol) &&
        symmetricentries(C; rtol) && elementssemidefinite(G; rtol = semidefinitertol) && elementssemidefinite(C; rtol = semidefinitertol)
    passive && positivedefinite(K) && return nothing
    # without blocks and coupled inductors, the stiffness of every part is
    # its block of `K`, whose energy test is the parts' at once
    passive && isempty(p.blocks) && isempty(p.coupledbranches) && elementssemidefinite(K; rtol = semidefinitertol) && return nothing
    # each part of the circuit which nothing couples to the rest is judged
    # by itself: joined to a pumped block, by its junctions; else by its
    # passivity, which the energy decides at any scale, else by its
    # pencil, or, with a line, refused
    for part in coupledparts(p)
        if any(b -> !isempty(b.modulations) && b.auxbase + 1 in part, p.blocks)
            # a pumped block's conversion is periodic, and the time
            # invariant checks below do not hold it: such a part is judged
            # by its junctions, as the stability of the amplifier the block
            # stands for is its fit's and the caller's
            for j in part, k in nzrange(p.RJ, j)
                slope[rowvals(p.RJ)[k]] > 0 || throw(ArgumentError(
                    "a junction starts beyond a quarter flux quantum, where its differential inductance is negative and the stationary linearization is not a stable prehistory."))
            end
            continue
        end
        if any(line -> any(node -> node > 0 && node in part, (line.signal..., line.ref...)), p.lines)
            passivewithlines(p, K, part; rtol, semidefinitertol)
            continue
        end
        isnothing(passivereason(p, K, part; rtol, semidefinitertol)) && continue
        found = stationarymodes(p, K, part; backend)
        isnothing(found) && throw(ArgumentError("the noise needs a stable equilibrium at the start of the record, and the circuit linearized there is neither shown passive nor holds the modes its structure has, the generalized eigenvalues of its pencil being too far apart to resolve; a stable equilibrium is not established."))
        _, _, growing, unresolved = found
        isempty(growing) || throw(ArgumentError(lazy"the noise needs a stable equilibrium at the start of the record: the circuit linearized there has a mode growing at $(real(first(growing))) s^-1, which its refinement in extended precision confirms beyond the rounding of the circuit's entries, so a stationary state does not exist; start from a stable equilibrium."))
        isempty(unresolved) || throw(ArgumentError(lazy"the noise needs a stable equilibrium at the start of the record, and the circuit linearized there has a mode at $(first(unresolved)) s^-1 whose growth the computation does not resolve from the rounding of the circuit's entries; a stable equilibrium is not established."))
    end
    return nothing
end

# The parts of the circuit `p` which nothing couples to each other, as
# sorted lists of its unknowns: the `parts` of the problem's subnetworks,
# which the elements, the lines, the blocks and the mutual inductances
# join, each auxiliary current in the part of a node its column reaches
function coupledparts(p::TransientProblem)
    nn, n = p.Nnodal, length(p)
    parts = p.subnetworks.parts
    label = zeros(Int, n)
    for i in 1:nn
        label[i] = parts.groupof[i + 1]
    end
    for j in nn+1:n, A in (p.L, p.G)
        iszero(label[j]) || continue
        r = view(rowvals(A), nzrange(A, j))
        k = findfirst(<=(nn), r)
        isnothing(k) || (label[j] = label[r[k]])
    end
    out = [Int[] for _ in parts.groups]
    for i in 1:n
        iszero(label[i]) ? push!(out, [i]) : push!(out[label[i]], i)
    end
    return filter!(!isempty, out)
end

# Whether the symmetric matrix `K` is positive definite: its diagonal
# positive, and its Cholesky factorization scaled to a unit diagonal
# without a shift, which no entry's size elsewhere in the matrix moves
function positivedefinite(K::SparseMatrixCSC)
    d = diag(K)
    all(>(0), d) || return false
    scale = Diagonal(1 ./ sqrt.(d))
    return issuccess(cholesky(Symmetric(SparseMatrixCSC{Float64,Int}(scale*((K + transpose(K))/2)*scale)); check = false))
end

# Whether the sparse matrix `A` is symmetric, each pair of entries to
# `rtol` of the larger of the two, so that no entry elsewhere sets the
# scale an asymmetry is measured against
function symmetricentries(A::SparseMatrixCSC; rtol::Float64)
    excess = abs.(A - transpose(A)) .- rtol .* max.(abs.(A), abs.(transpose(A)))
    return all(<=(0), nonzeros(excess))
end

# Whether the symmetric matrix of coefficients `A`, the inductance matrix
# of coupled inductors, is positive semidefinite: its diagonal not
# negative, a row whose diagonal is zero zero, and the rest scaled to a
# unit diagonal factorizable with the shift `rtol` times its largest row
# sum, a tolerance in a unit which neither the matrix's scale nor an
# entry elsewhere moves. A matrix summed from two terminal elements is
# judged by them instead (`elementssemidefinite`).
function semidefinite(A::SparseMatrixCSC; rtol::Float64)
    S = SparseMatrixCSC{Float64,Int}((A + transpose(A))/2)
    d = diag(S)
    all(>=(0), d) || return false
    for j in findall(iszero, d)
        all(iszero, view(nonzeros(S), nzrange(S, j))) || return false
    end
    kept = findall(>(0), d)
    isempty(kept) && return true
    scale = Diagonal(1 ./ sqrt.(d[kept]))
    U = scale*S[kept, kept]*scale
    shift = rtol*maximum(sum(abs, U; dims = 2))
    return issuccess(cholesky(Symmetric(U) + shift*I; check = false))
end

# Whether the symmetric matrix `A` summed from two terminal elements, a
# capacitance, a conductance or a stiffness, is positive semidefinite,
# element by element: `x' A x` is the sum of each element between two
# nodes, the negative of their entry, on the square of the difference of
# their values, and of each node's elements to ground, its row's sum, on
# the square of its value. A row's sum is known to the rounding of the
# entries it cancels, `rounding` of each, and one within that is taken
# as none, the node floating. Without a negative element the sum is not
# negative. With one, the nodes are eliminated in turn in this form (the
# star to mesh transformation: the eliminated node's elements become
# elements between its neighbours and to ground, without a
# cancellation), each pivot, the sum of the node's elements, judged
# against the rounding its own elements carry there, `rtol` of those of
# them which cancel: so that an element far larger than the others, a
# bridge between two nodes, does not set the rounding their elements to
# ground are judged at, as it does in the entries of the matrix.
function elementssemidefinite(A::SparseMatrixCSC; rtol::Float64, rounding::Float64 = eps(Float64)/2)
    S = SparseMatrixCSC{Float64,Int}((A + transpose(A))/2)
    n = size(S, 1)
    rows, vals = rowvals(S), nonzeros(S)
    # each node's elements to ground, its row's sum compensated, and the
    # rounding of the entries summed
    ground, unresolved = zeros(n), zeros(n)
    negative = false
    for j in 1:n
        total, carry, magnitude = 0.0, 0.0, 0.0
        for q in nzrange(S, j)
            a = vals[q]
            t = total + a
            carry += abs(total) >= abs(a) ? (total - t) + a : (a - t) + total
            total = t
            magnitude += abs(a)
            negative |= rows[q] != j && a > 0
        end
        unresolved[j] = rounding*length(nzrange(S, j))*magnitude
        g = total + carry
        ground[j] = abs(g) <= unresolved[j] ? 0.0 : g
        negative |= ground[j] < 0
    end
    negative || return true
    between = [Dict{Int,Float64}() for _ in 1:n]
    for j in 1:n, q in nzrange(S, j)
        i = rows[q]
        i == j || iszero(vals[q]) || (between[j][i] = -vals[q])
    end
    for k in sortperm(length.(between))
        tied = between[k]
        cancelling = any(<(0), values(tied))
        tolerance = unresolved[k] + (cancelling ? rtol*sum(abs, values(tied)) : 0.0)
        pivot = ground[k] + sum(values(tied); init = 0.0)
        pivot < -tolerance && return false
        for i in keys(tied)
            delete!(between[i], k)
        end
        if pivot <= tolerance
            # a node without elements of its own, which nothing may move
            all(w -> abs(w) <= tolerance, values(tied)) || return false
            continue
        end
        for (i, wi) in tied
            ground[i] += wi*ground[k]/pivot
            unresolved[i] += abs(wi/pivot)*unresolved[k]
            for (j, wj) in tied
                j > i && (w = wi*wj/pivot; between[i][j] = get(between[i], j, 0.0) + w; between[j][i] = between[i][j])
            end
        end
    end
    return true
end

# Why a part of the circuit `p`, the `unknowns` nothing else couples to,
# is not shown passive, or `nothing` where it is, at the stiffness `K`:
# its capacitance and conductance `G` among its nodes symmetric and positive
# semidefinite, its scattering blocks passive (`passivityassessment`, to
# `passivityatol`, by default the rounding `semidefinitertol`, so that a block
# passive only within a looser tolerance is judged by the pencil, and
# with `nothing` the assessment's own tolerance), the inductance matrix of its coupled inductors positive semidefinite to
# the tolerance its perfect couplings' null vectors were found at (see
# `couplednull`), and so positive definite off them, and its stiffness in
# the node fluxes, of its inductors, its coupled inductors through their
# inductance matrix and its junctions at their slopes, positive
# semidefinite on the fluxes the perfect couplings' constraints
# `w' Rc phi = 0` allow, which are the only ones the circuit reaches.
# Then its stored energy `v'Cv/2 + x'Kx/2`, with the lines' and the
# blocks' own, bounds its state and does not grow, so no mode grows.
# The coupled inductors' energy is not negative, so where the stiffness
# of the other inductors and the junctions is positive semidefinite by
# itself, the sum is, and the sum is judged with their energy, by the
# inertia of the stiffness augmented with their currents
# (`negativeeigenvalues`), dense, only where it must make up for a
# negative stiffness. Each test is scale free (`elementssemidefinite`, at the
# rounding `semidefinitertol`), so an element elsewhere does not move it.
function passivereason(p::TransientProblem, K::SparseMatrixCSC, unknowns::Vector{Int}; rtol::Float64 = 1e-6,
        semidefinitertol::Float64 = SEMIDEFINITERTOL, passivityatol::Union{Nothing,Float64} = semidefinitertol,
        G::SparseMatrixCSC = p.G)
    nodes = filter(<=(p.Nnodal), unknowns)
    coupled = filter(i -> p.Nnodal < i <= p.Nnodal + length(p.coupledbranches), unknowns)
    for (A, what) in ((p.C, "capacitance"), (G, "conductance"))
        a = A[nodes, nodes]
        symmetricentries(a; rtol) && elementssemidefinite(a; rtol = semidefinitertol) || return "the $(what) of the circuit is not passive"
    end
    for b in p.blocks
        b.auxbase + 1 in unknowns || continue
        verdict = (isnothing(passivityatol) ? passivityassessment(b.A, b.B, b.C, b.S) :
            passivityassessment(b.A, b.B, b.C, b.S; atol = passivityatol)).verdict
        verdict === :passive || return "the scattering block at $(b.path) is $(verdict === :active ? "active" : "not shown passive")"
    end
    stiffness = K[nodes, nodes]
    stiff = "the stiffness of its inductors and junctions is not positive semidefinite, as with a negative inductance or a junction beyond a quarter flux quantum"
    symmetricentries(stiffness; rtol) || return stiff
    isempty(coupled) && return elementssemidefinite(stiffness; rtol = semidefinitertol) ? nothing : stiff
    # the rows of the coupled inductors' currents hold `-Lc/Lscale`, whose
    # null vectors `W` are the perfect couplings'; at the tolerance they
    # were found at, its other eigenvalues are not small, and it is
    # positive semidefinite exactly where it is positive definite off them
    lc = -K[coupled, coupled]
    Wall = p.couplednull[coupled .- p.Nnodal, :]
    W = Wall[:, [q for q in axes(Wall, 2) if !isempty(nzrange(Wall, q))]]
    symmetricentries(lc; rtol) && semidefinite(lc; rtol = 2*COUPLEDRANKRTOL) || return isempty(W) ?
        "the inductance matrix of the coupled inductors is not positive definite" :
        "the inductance matrix of the coupled inductors is not positive semidefinite with the null vectors of its perfect couplings"
    elementssemidefinite(stiffness; rtol = semidefinitertol) && return nothing
    # their energy in the node fluxes is the Schur complement on the nodes
    # they touch, `e Lc^+ e'`, on the fluxes the constraints `W' e' phi =
    # 0` allow, `phi = T psi` (`constraintmap`): the stiffness with it is
    # positive semidefinite where the augmented matrix
    # `[T' Kn T, T' e, 0; e' T, -Lc, W; 0, W', 0]` has as many negative
    # eigenvalues as its block `[-Lc W; W' 0]` (Haynsworth's inertia
    # additivity), each counted by a symmetric indefinite factorization of
    # the matrix scaled to unit rows, the node block shifted by
    # `semidefinitertol` of the largest row sum, as `semidefinite` shifts.
    # These are the entries the circuit holds, which the complement,
    # whose entries grow as `1/(L (1 - k^2))` near a perfect coupling and
    # cancel to the stiffness they leave, would not resolve.
    e = K[nodes, coupled]
    k = size(W, 2)
    constraints = isempty(W) ? zeros(0, length(nodes)) : Matrix(transpose(W)*transpose(e))
    T = constraintmap(constraints, length(nodes))
    Tt = sparse(transpose(T))
    nt = size(T, 2)
    M = [-lc W; transpose(W) spzeros(k, k)]
    B = [Tt*e spzeros(nt, k)]
    A = [Tt*stiffness*T B; transpose(B) M]
    negativeeigenvalues(A, nt; rtol = semidefinitertol) == negativeeigenvalues(M, 0; rtol = semidefinitertol) || return stiff
    return nothing
end

# The number of negative eigenvalues of the symmetric matrix `A`, scaled
# to unit largest rows, its first `shifted` unknowns shifted by `rtol`
# of its largest row sum, by the Bunch-Kaufman factorization `A = U D U'`,
# whose `D` has the inertia of `A` (Sylvester): a 1 by 1 block negative,
# a 2 by 2 block one negative eigenvalue where its determinant is
# negative and two where it is not and its trace is
function negativeeigenvalues(A::SparseMatrixCSC, shifted::Int; rtol::Float64)
    S = Matrix((A + transpose(A))/2)
    rows = vec(maximum(abs, S; dims = 2))
    scale = [r > 0 ? 1/sqrt(r) : 1.0 for r in rows]
    S .= scale .* S .* transpose(scale)
    shift = rtol*maximum(sum(abs, S; dims = 2); init = 0.0)
    for i in 1:shifted
        S[i, i] += shift
    end
    D = bunchkaufman(Symmetric(S); check = false).D
    count, i = 0, 1
    while i <= size(D, 1)
        if i < size(D, 1) && !iszero(D[i + 1, i])
            a, b, c = D[i, i], D[i + 1, i], D[i + 1, i + 1]
            count += a*c - b*b < 0 ? 1 : a + c < 0 ? 2 : 0
            i += 2
        else
            count += D[i, i] < 0
            i += 1
        end
    end
    return count
end

# The map `T` from the unconstrained fluxes to all `n` of them under the
# constraints `C x = 0`, rows of a dense matrix over the fluxes: each
# independent constraint solved for the flux of its largest remaining
# entry, by the column pivoted QR of the constraints, the identity
# without a constraint.
function constraintmap(C::Matrix{Float64}, n::Int)
    size(C, 1) == 0 && return sparse(1.0I, n, n)
    cols = [j for j in axes(C, 2) if any(!iszero, view(C, :, j))]
    F = qr(C[:, cols], ColumnNorm())
    d = abs.(diag(F.R))
    r = count(>(sqrt(eps())*maximum(d; init = 0.0)), d)
    pivots, free = cols[F.p[1:r]], cols[F.p[r + 1:end]]
    X = -(UpperTriangular(F.R[1:r, 1:r]) \ F.R[1:r, r + 1:end])
    kept = setdiff(1:n, pivots)
    column = zeros(Int, n)
    column[kept] = 1:length(kept)
    ti, tj, tv = collect(kept), collect(1:length(kept)), ones(length(kept))
    for (a, pv) in enumerate(pivots), (b, fr) in enumerate(free)
        iszero(X[a, b]) || (push!(ti, pv); push!(tj, column[fr]); push!(tv, X[a, b]))
    end
    return sparse(ti, tj, tv, n, length(kept))
end

# The stability of a part of the circuit `p` with lines, the `unknowns`
# nothing else couples to, which the pencil does not hold: established
# where the part is passive (`passivereason`), the lines being lossless,
# and refused otherwise, with the reason. Its conductance is that of its
# elements without the lines' admittance at their impedance, which the
# conductance `p.G` holds on their terminals for the step and which would
# make up for a negative resistor there; a line is passive by itself. A
# block is judged at its assessment's own tolerance, as no pencil can
# judge one passive only within it, so that a block fitted passive to
# that tolerance is accepted.
function passivewithlines(p::TransientProblem, K::SparseMatrixCSC, unknowns::Vector{Int}; rtol::Float64 = 1e-6,
        semidefinitertol::Float64 = SEMIDEFINITERTOL)
    reason = passivereason(p, K, unknowns; rtol, semidefinitertol, passivityatol = nothing, G = lumpedconductance(p))
    isnothing(reason) || throw(ArgumentError(lazy"the noise needs a stable equilibrium at the start of the record, and $(reason): with transmission lines, whose delays the check does not follow, a stable equilibrium is not established; the stationary noise of such a circuit is not computed."))
    return nothing
end

# The conductance of the circuit `p` without its lines' admittance at
# their impedance: its elements' and its blocks' stamps, summed as
# `transientlinearmatrices` sums them
function lumpedconductance(p::TransientProblem)
    G = mnapad(p.Lscale .* real.(p.matrices.Gnm), p.Naux)
    return isempty(p.blocks) ? G : spaddkeepzeros(G, first(transientblockstamps(p.blocks, length(p), p.Lscale)))
end

# The finite modes, in s^-1, of the circuit `p` without lines or pumped
# blocks at the stiffness `K`, or of the part of it on the `unknowns`
# which nothing else couples to, the roots of `det Q(l) = 0` of its
# polynomial in the frequency unit `w0`, `l = s/w0` (`stationarypolynomial`),
# which is returned with them, and the modes which grow beyond the rounding
# of the circuit's entries and those whose growth is not resolved from it
# (`modeverdicts`); `nothing` where the modes are not resolved. A column
# of the polynomial whose constant coefficients are zero, the flux of a
# node no stiffness holds, carries an exact mode at zero, which neither
# the rounding nor the computation moves: it is factored out of the column
# and returned as a mode at zero, as is the flux offset of a subnetwork
# no inductor and no junction connects to ground, whose columns' sum
# takes the place of one of them. How many of the others are finite is the
# degree of the determinant, decided as `hbstability`'s dense spectrum
# decides it (`columnreduce!`), and where a singular value of the leading
# coefficients is undecided, between the rounding of the stored entries
# and the worst case of their decomposition, a mode may be finite or not
# and the modes are not resolved. The finite ones are the eigenvalues of
# the pencil of the column reduced polynomial farthest from infinity, its
# infinite ones of index one, so that no eigenvalue is judged against
# infinity by a tolerance; on a device they are found by a shift-invert
# there (`pencilmodes`), in complex arithmetic, and made closed under
# conjugation as the real pencil's are (`conjugateclosed`). Each mode's
# vectors and verdict come from the polynomial itself, whichever found
# it, on the host.
function stationarymodes(p::TransientProblem, K, unknowns = 1:size(K, 1); margin::Float64 = 100.0,
        precision::Int = 128, maxprecision::Int = 1024, attempts::Int = 4, backend::Backend = CPU())
    built = stationarypolynomial(p, K, unknowns)
    isnothing(built) && return nothing
    Q, Qp, w0, zeromodes = built
    m = size(Q[1], 1)
    # the rounding of the circuit's entries, that of the pencil's order
    rtol = margin*(m + length(unknowns))*eps()
    P = map(Matrix, Q)
    reduced = try
        columnreduce!(P)
    catch err
        err isa ArgumentError || rethrow()
        nothing
    end
    isnothing(reduced) && return nothing
    degrees, _, undecided = reduced
    undecided > 0 && return nothing
    A, E, nfinite = stationarypencil(P, degrees)
    if nfinite == 0
        lambda = ComplexF64[]
    elseif !(backend isa CPU)
        rounding = margin*size(A, 1)*eps()
        modes = pencilmodes(A, E, backend; nfinite, rounding, chain = 1)
        isnothing(modes) && return nothing
        lambda = conjugateclosed(modes; rtol = rounding)
        isnothing(lambda) && return nothing
    else
        alphar, alphai, beta = LAPACK.ggev!('N', 'N', A, E)
        alpha = complex.(alphar, alphai)
        # the eigenvalues farthest from infinity in the chordal metric
        chordal = [abs(beta[k])/max(hypot(abs(alpha[k]), abs(beta[k])), floatmin(Float64)) for k in eachindex(beta)]
        keep = partialsortperm(chordal, 1:nfinite; rev = true)
        lambda = ComplexF64[alpha[k]/beta[k] for k in keep]
    end
    all(isfinite, lambda) || return nothing
    verdicts = modeverdicts(Q, Qp, lambda; rtol, precision, maxprecision, attempts)
    isnothing(verdicts) && return nothing
    growing, unresolved = verdicts
    modes = vcat(w0 .* lambda, zeros(ComplexF64, zeromodes))
    return modes, w0, w0 .* growing, w0 .* unresolved
end

# The polynomial `Q(l) = Q[1] + l Q[2] + l^2 Q[3]` of the part of the
# circuit `p` on the `unknowns` at the stiffness `K`, in the frequency unit
# `w0`, `l = s/w0`: `K + l w0 G + l^2 w0^2 C` on the unknowns, and the
# rational blocks' states `z`, `l z = A z/w0 + B a/w0` under the incident
# waves `a` their port rates and currents make, whose outputs `C z` enter
# the blocks' constitutive rows as `rationalmatrix` has them, each state
# scaled by the size of its block's outputs. The unit is the fastest rate
# an unknown has on its own, its conductance's row sum over its
# capacitance, the root of its stiffness's over its capacitance, without
# capacitance its stiffness's over its conductance's, and a rational
# block's fastest pole, rounded to a power of two, and each row is
# scaled by a power of two, so that every coefficient is the circuit's
# value scaled exactly. Returns the
# coefficients as sparse matrices, the magnitudes of their entries with
# the states' unit rates, the only entries not the circuit's, left out
# (`Qp`, which the rounding of the circuit moves), the unit, and the
# number of exact modes at zero factored out of the columns whose
# constant coefficients vanish, a node no stiffness holds, and of the
# flux offset of each subnetwork no inductor connects to ground, which
# takes the place of one of its fluxes; `nothing` where a column vanishes
# altogether, an unknown nothing determines.
function stationarypolynomial(p::TransientProblem, K, unknowns)
    C, G, Kp = p.C[unknowns, unknowns], p.G[unknowns, unknowns], K[unknowns, unknowns]
    place = zeros(Int, size(p.C, 1))
    place[unknowns] .= 1:length(unknowns)
    blocks = [b for b in p.blocks if size(b.A, 1) > 0 && place[b.auxbase + 1] > 0]
    nz = sum(b -> size(b.A, 1), blocks; init = 0)
    n = size(Kp, 1)
    w0 = 0.0
    for i in 1:n
        c, g, k = abs(C[i, i]), norm(view(G, i, :), 1), norm(view(Kp, i, :), 1)
        w0 = max(w0, c > 0 ? max(g/c, sqrt(k/c)) : g > 0 ? k/g : 0.0)
    end
    for b in blocks
        w0 = max(w0, opnorm(b.A, Inf))
    end
    w0 = isfinite(w0) && w0 > 0 ? exp2(round(log2(w0))) : 1.0
    m = n + nz
    Q0, Q1, Q2, rates = zeros(m, m), zeros(m, m), zeros(m, m), zeros(m, m)
    Q0[1:n, 1:n] .= Matrix(Kp)
    Q1[1:n, 1:n] .= w0 .* Matrix(G)
    Q2[1:n, 1:n] .= w0^2 .* Matrix(C)
    zbase = n
    for b in blocks
        k = size(b.A, 1)
        zs = zbase .+ (1:k)
        zbase += k
        outputs = norm(b.C, Inf)
        c = outputs > 0 ? outputs : 1.0
        Q0[zs, zs] .= .-b.A ./ w0
        rates[zs, zs] .= Matrix(1.0I, k, k)
        for q in eachindex(b.signal)
            aux = place[b.auxbase + q]
            Q0[aux, zs] .-= view(b.C, q, :) ./ c
            for (node, sign) in ((b.signal[q], 1.0), (b.ref[q], -1.0))
                node > 0 && (Q1[zs, place[node]] .-= sign*c*p.Lscale/sqrt(b.R[q]) .* view(b.B, :, q))
            end
            Q0[zs, aux] .-= c*sqrt(b.R[q])/w0 .* view(b.B, :, q)
        end
    end
    # the magnitudes of the entries, which the rounding moves
    A0, A1, A2 = abs.(Q0), abs.(Q1), abs.(Q2)
    # the flux offset of a subnetwork no inductor and no junction connects
    # to ground (the `inductive` groups of the problem's `subnetworks`)
    # enters no inductive term, so the sum of its columns of the constant
    # coefficients vanishes but for the rounding of their stamps: the
    # offset in the place of its first node's flux, the columns' sum, has
    # an exact mode at zero, which the columns below factor out, and the
    # entries its column sums, whose magnitudes add, `det` unchanged; one
    # a gauge row holds is left as it is
    gauged = falses(length(place))
    gauged[p.gaugeindices] .= true
    islands = filter!(z -> length(z) > 1, stategroups(p.subnetworks.inductive))
    for island in islands
        all(i -> place[i] > 0, island) || continue
        any(i -> gauged[i], island) && continue
        cols = place[island]
        j = first(cols)
        for (P, A) in ((Q1, A1), (Q2, A2))
            P[:, j] .= vec(sum(view(P, :, cols); dims = 2))
            A[:, j] .= vec(sum(view(A, :, cols); dims = 2))
        end
        Q0[:, j] .= 0
        A0[:, j] .= 0
    end
    # the exact modes at zero of the columns without constant coefficients
    zeromodes = 0
    for j in 1:n
        while all(iszero, view(Q0, :, j))
            all(iszero, view(Q1, :, j)) && all(iszero, view(Q2, :, j)) && return nothing
            for P in ((Q0, Q1, Q2), (A0, A1, A2))
                P[1][:, j] .= view(P[2], :, j)
                P[2][:, j] .= view(P[3], :, j)
                P[3][:, j] .= 0
            end
            zeromodes += 1
        end
    end
    # each row scaled by a power of two to a unit largest entry, which
    # moves neither a mode nor an entry's rounding
    for i in 1:m
        r = max(norm(view(Q0, i, :), Inf), norm(view(Q1, i, :), Inf), norm(view(Q2, i, :), Inf), norm(view(rates, i, :), Inf))
        r > 0 && (f = exp2(-exponent(r)); foreach(P -> P[i, :] .*= f, (Q0, Q1, Q2, rates, A0, A1, A2)))
    end
    Qp = (sparse(A0), sparse(A1), sparse(A2))
    Q = (sparse(Q0), sparse(Q1) + sparse(rates), sparse(Q2))
    return Q, Qp, w0, zeromodes
end

# The linearization of the column reduced polynomial `P` of column degrees
# `degrees` as `hbstability`'s dense spectrum forms it (see
# `reducedpencil`), in real arithmetic, so that its complex eigenvalues
# come in exact conjugate pairs, `A w = l E w` for `w = (x, l x[D2])`, each
# row scaled by a power of two to a unit largest entry, which moves no
# eigenvalue, and the number of its finite eigenvalues, the degree of the
# determinant; its other eigenvalues are infinite, of index one.
function stationarypencil(P::NTuple{3,Matrix{Float64}}, degrees::Vector{Int})
    n = size(P[1], 1)
    D1, D2 = findall(==(1), degrees), findall(==(2), degrees)
    N = n + length(D2)
    A, E = zeros(N, N), zeros(N, N)
    A[1:n, 1:n] .= P[1]
    A[1:n, n+1:N] .= P[2][:, D2]
    E[1:n, D1] .= .-P[2][:, D1]
    E[1:n, n+1:N] .= .-P[3][:, D2]
    for (i, j) in enumerate(D2)
        A[n+i, n+i] = 1
        E[n+i, j] = 1
    end
    for i in 1:N
        r = max(norm(view(A, i, :), Inf), norm(view(E, i, :), Inf))
        r > 0 && (s = exp2(-exponent(r)); A[i, :] .*= s; E[i, :] .*= s)
    end
    return A, E, sum(degrees)
end

# The modes `lambda` of a real pencil from complex arithmetic, as the
# device's, made closed under conjugation as the real pencil's are, which
# the verdicts pair by: a mode whose imaginary part is within `rtol` of
# its size, at least the unit, real, and each other mode in the upper half
# plane and the nearest conjugate of one in the lower the mean of the two
# and its conjugate, or `nothing` where the two halves do not match.
function conjugateclosed(lambda::Vector{ComplexF64}; rtol::Float64)
    closed = ComplexF64[real(l) for l in lambda if abs(imag(l)) <= rtol*max(abs(l), 1.0)]
    upper = [l for l in lambda if imag(l) > rtol*max(abs(l), 1.0)]
    lower = [l for l in lambda if -imag(l) > rtol*max(abs(l), 1.0)]
    length(upper) == length(lower) || return nothing
    for l in upper
        k = argmin(abs.(conj.(lower) .- l))
        mean = (l + conj(lower[k]))/2
        push!(closed, mean, conj(mean))
        deleteat!(lower, k)
    end
    return closed
end

# The verdicts on the finite modes `lambda` of the polynomial `Q` (see
# `stationarypolynomial`), `(growing, unresolved)`, the modes which grow
# beyond the rounding `rtol` of the circuit's entries, those of `Qp`, and
# those whose growth is not resolved from it, or `nothing` where a mode's
# vectors cannot be formed. Each mode's right and left vectors `x` and `y`
# come from inverse iteration on the polynomial (`modevectors`), and give
# three quantities, each divided by the derivative `|y' Q'(l) x|`: the
# error of the computed mode `E = |y|'|r|`, the residual `r = Q(l) x`
# projected on its left vector, exact to first order in the error of `y`;
# the reach of the rounding, `rtol` of each entry of `Qp`, in the mode's
# real part, `D = rtol sum |Qp[i, k]| |Re(conj(y[i]) l^p x[k])|` over the
# coefficients `p`, which moves a mode on the imaginary axis along it
# where the entries keep it there, as the capacitance and the stiffness of
# a lossless mode do, so that it is the conductance and the blocks which
# decide it; and that reach in any direction, `Dm`, with `|.|` for
# `|Re(.)|`, the disk the mode is held in. A mode grows where
# `real(l) - E > D2`, with `E` that of the mode refined in extended
# precision (below). It decays by more than the rounding reaches where
# `real(l) + E + D + Dm <= 0`, or `real(l) + E + D2 <= 0` with the reach
# `D2` taken to second order through the other modes (`secondreach`),
# which moves a lossless mode no conductance reaches off the axis by the
# coupling the rounding makes to the modes the conductance does. Between
# these it is within the rounding of the axis, `real(l) + E <= D2`, as a
# lossless mode or a free flux is, but a bound on each such mode does not
# show that one circuit within the rounding has them all decaying, which
# the modes within the rounding together have to show (below). Otherwise
# its growth is not resolved by the computation in double precision, or
# it grows by its first order estimate, and the mode, with its
# conjugate, is refined in extended precision
# (`refineinvariant`), from `precision` bits, doubling to `maxprecision`,
# which leaves `E` at the rounding of that precision: a growth the double
# precision computation does not resolve, or a mode it puts on the axis
# while it grows, as beside an unknown many orders of magnitude faster, is
# resolved. A mode which is still not decided is not resolved. So is a
# mode whose disk reaches infinity in the chordal metric,
# `E + Dm >= sqrt(1 + |l|^2)`, a mode faster than any unknown on its own
# which the rounding of a leading coefficient makes infinite or sends
# through infinity to the other side, whatever its real part.
#
# A mode and its conjugate are judged once, by the mode in the upper half
# plane, so that the pair has one verdict. These bounds are first order
# in a mode which stays apart from the others: modes whose disks overlap, each with its conjugate, form a
# cluster the rounding does not resolve into its members, as near a
# defective eigenvalue, where every member's reach is large. A multiple
# mode, whose members' own reaches are infinite, has its members within
# the root of the rounding of each other, `split`, and modes so near are
# grouped first, their disks given the radius their deflating subspace
# gives (`groupradius`). A cluster with a disk which reaches infinity is not
# resolved (`clusterverdict`). A cluster grows
# where a part of its members of the largest real parts, closed under
# conjugation, has a mean real part which grows beyond the reach of the
# rounding in their sum, refined in extended precision, so that no
# decaying part averages away a growing one; it decays where every member's disk lies
# left of the axis, and is otherwise within the rounding, or not resolved
# where its subspace cannot be formed.
#
# The modes within the rounding, single or in clusters, are within it only
# where a circuit whose entries are the circuit's moved by at most `rtol`
# has every one of them decaying, the modes outside them decaying by more
# than the move reaches. Such a circuit is sought among the vertices of the
# moves' first order change in the modes' restricted pencil, up to
# `attempts` of them (`decayingneighbour`), and its modes are refined and
# tested in extended precision; where none is found, the modes within the
# rounding are not resolved.
function modeverdicts(Q, Qp, lambda::Vector{ComplexF64}; rtol::Float64, precision::Int, maxprecision::Int,
        attempts::Int, split::Float64 = sqrt(rtol))
    growing, unresolved = ComplexF64[], ComplexF64[]
    nm, m = length(lambda), size(Q[1], 1)
    nm == 0 && return growing, unresolved
    absQ = map(A -> abs.(A), Qp)
    X, Y = zeros(ComplexF64, m, nm), zeros(ComplexF64, m, nm)
    den, E, Dm, D = zeros(ComplexF64, nm), zeros(nm), zeros(nm), zeros(nm)
    for j in 1:nm
        vectors = modevectors(Q, lambda[j])
        isnothing(vectors) && return nothing
        x, y = vectors
        X[:, j], Y[:, j] = x, y
        l = lambda[j]
        Qx = (Q[1]*x, Q[2]*x, Q[3]*x)
        den[j] = dot(y, Qx[2] .+ 2l .* Qx[3])
        r = Qx[1] .+ l .* Qx[2] .+ l^2 .* Qx[3]
        ax = abs.(x)
        E[j] = dot(abs.(y), abs.(r))/abs(den[j])
        Dm[j] = rtol*dot(abs.(y), absQ[1]*ax .+ abs(l) .* (absQ[2]*ax) .+ abs2(l) .* (absQ[3]*ax))/abs(den[j])
        D[j] = rtol*realreach(Qp, (y,), (x,), (l,), (den[j],))
    end
    # each mode's conjugate: itself for a real mode, which real arithmetic
    # leaves exactly real
    partner = [isreal(lambda[j]) ? j : something(findfirst(k -> k != j && lambda[k] == conj(lambda[j]), 1:nm),
        argmin(k -> k == j ? Inf : abs(lambda[k] - conj(lambda[j])), 1:nm)) for j in 1:nm]
    # each mode's radius, and the modes nearer than the root of the
    # rounding, where it splits a double mode, grouped with their
    # conjugates and given their group's (`groupradius`), as the reach of
    # each of the members of a multiple mode alone is infinite
    root = collect(1:nm)
    function find(i)
        while root[i] != i
            root[i] = root[root[i]]
            i = root[i]
        end
        return i
    end
    join(i, j) = (root[find(i)] = find(j); nothing)
    for j in 1:nm
        join(j, partner[j])
        for k in j + 1:nm
            abs(lambda[j] - lambda[k]) <= split*max(abs(lambda[j]), abs(lambda[k]), 1.0) && join(j, k)
        end
    end
    radius = E .+ Dm
    companionform = Ref{Any}(nothing)
    for c in unique(find.(1:nm))
        group = [j for j in 1:nm if find(j) == c]
        (length(group) == 1 || length(group) == 2 && partner[group[1]] == group[2]) && continue
        radius[group] .= groupradius(Q, Qp, rtol, lambda, group; split)
    end
    # the clusters, of the modes whose disks overlap
    for j in 1:nm, k in j + 1:nm
        abs(lambda[j] - lambda[k]) <= radius[j] + radius[k] && join(j, k)
    end
    clusters = [[j for j in 1:nm if find(j) == c] for c in unique(find.(1:nm))]
    vectors = (; Q, Qp, absQ, X, Y, den, lambda, rtol)
    # the modes within the rounding of the axis, with the companion
    # pencil's right and left subspaces of each and its restricted matrix
    within, spaces = ComplexF64[], Tuple{Matrix{Float64}, Matrix{Float64}, Matrix{Float64}}[]
    for members in clusters
        if length(members) == 1 || length(members) == 2 && partner[members[1]] == members[2]
            # a pair once, by its mode in the upper half plane, whose
            # conjugate has its verdict
            j = members[argmax(imag.(lambda[members]))]
            chordal = !(E[j] + Dm[j] < sqrt(1 + abs2(lambda[j])))
            verdict, refined = chordal ? (:unresolved, nothing) : singleverdict(vectors, j, partner, E, D, Dm; precision, maxprecision)
            verdict === :growing && append!(growing, refined)
            verdict === :unresolved && append!(unresolved, lambda[members])
            verdict === :within || continue
            append!(within, lambda[members])
            # as the real basis of the mode
            l, x, y = lambda[j], X[:, j], Y[:, j]
            z, w = [x; l .* x], [(Q[2] + l .* Q[3])'*y; y]
            push!(spaces, isreal(l) ? (real.(z[:, :]), fill(real(l), 1, 1), real.(w[:, :])) :
                ([real.(z) imag.(z)], [real(l) imag(l); -imag(l) real(l)], [real.(w) imag.(w)]))
            continue
        end
        verdict, values, space = any(j -> !(radius[j] < sqrt(1 + abs2(lambda[j]))), members) ?
            (:unresolved, lambda[members], nothing) :
            clusterverdict(vectors, companionform, members, partner, radius; precision, maxprecision)
        verdict === :growing && append!(growing, values)
        verdict === :unresolved && append!(unresolved, values)
        verdict === :within && (append!(within, values); push!(spaces, space))
    end
    # the modes within the rounding of the axis together, which a circuit
    # whose entries are moved by at most `rtol` has to show decaying
    if isempty(growing) && isempty(unresolved) && !isempty(within)
        Z, L, V = reduce(hcat, first.(spaces)), cat(getindex.(spaces, 2)...; dims = (1, 2)), reduce(hcat, last.(spaces))
        B = blockdiag(sparse(1.0I, m, m), Q[3])
        factor = lu(transpose(V)*(B*Z); check = false)
        decaying = issuccess(factor) &&
            decayingneighbour(Q, Qp, rtol, Z, L, factor \ Matrix(transpose(V)), within, lambda; precision, maxprecision,
                attempts)
        decaying || append!(unresolved, within)
    end
    return growing, unresolved
end

# The verdict on the mode `j` apart from the others (see `modeverdicts`):
# `:growing`; `:stable`, decaying by more than the rounding reaches;
# `:within`, within the rounding of the axis, which a moved circuit has to
# show; or `:unresolved`, with the refined modes where it grows;
# refined in extended precision where double
# precision does not decide it, and always before it is called growing:
# the mode, with its conjugate, as a real invariant pair of the
# polynomial (`refineinvariant`), whose error is its residual projected
# on the left vector, so that a growth stated is that of the circuit's
# entries and not of a first order estimate of the computation's error.
# A mode whose first order reach and modulus reach together leave it left
# of the axis decays; the second order term (`secondreach`) is taken
# only for the others, on both sides.
function singleverdict(v, j::Int, partner::Vector{Int}, E::Vector{Float64}, D::Vector{Float64},
        Dm::Vector{Float64}; precision::Int, maxprecision::Int)
    l = v.lambda[j]
    real(l) + E[j] + D[j] + Dm[j] <= 0 && return :stable, nothing
    reach = D[j] + secondreach(v, j, (j, partner[j]))
    real(l) + E[j] + reach <= 0 && return :stable, nothing
    real(l) + E[j] <= reach && return :within, nothing
    x, y = view(v.X, :, j), view(v.Y, :, j)
    X0, S0 = isreal(l) ? (real.(x[:, :]), fill(real(l), 1, 1)) :
        ([real.(x) imag.(x)], [real(l) imag(l); -imag(l) real(l)])
    bits = precision
    while bits <= maxprecision
        refined = refineinvariant(v.Q, X0, S0; bits)
        isnothing(refined) && return :unresolved, nothing
        staysnear(refined[2], (l, v.lambda[partner[j]]), v.lambda) || return :unresolved, nothing
        decided = setprecision(BigFloat, bits) do
            X, S, R = refined
            k = size(S, 1)
            mean = tr(S)/k
            # the mode's vector `X u` and residual `R u` along the
            # eigenvector `u` of `S` of its eigenvalue on the mode's side of
            # the real axis
            u = k == 1 ? ones(Complex{BigFloat}, 1) : begin
                root = sqrt(complex((S[1, 1] - S[2, 2])^2/4 + S[1, 2]*S[2, 1]))
                mu = (S[1, 1] + S[2, 2])/2 + ((imag(root) >= 0) == (imag(l) >= 0) ? root : -root)
                iszero(S[1, 2]) ? Complex{BigFloat}[mu - S[2, 2], S[2, 1]] : Complex{BigFloat}[S[1, 2], mu - S[1, 1]]
            end
            r = R*u
            scale = maximum(abs, X*u)
            error = sum(BigFloat.(abs.(y)) .* abs.(r))/(abs(v.den[j])*scale)
            mean - error > reach ? :growing : mean + error + reach <= 0 ? :stable : mean + error <= reach ? :within : nothing
        end
        isnothing(decided) || return decided, decided === :growing ? ComplexF64.(eigvals(Float64.(refined[2]))) : nothing
        bits *= 2
    end
    return :unresolved, nothing
end

# The verdict on the cluster of the modes `members` (see `modeverdicts`),
# whose disks have the radii `radius`, and the modes it is reported with:
# those of the growing part, refined, where it grows. It decays where every disk
# lies left of the axis. Otherwise the cluster and its parts, each the
# members of the largest real
# parts closed under conjugation, are judged by their deflating subspaces
# of the companion pencil `A - l B`, `A = [0 I; -Q[1] -Q[2]]`,
# `B = [I 0; 0 Q[3]]`, ordered to the front of its generalized Schur form,
# the right `X` with the restricted pencil's `Lambda = T11 \ S11`, and to
# the back, the left `Y` (`companionsubspace`, from the companion pencil
# `formref`, formed there once for the clusters which need it). With `W = (Y' B X) \ Y'`, the mean
# `m = tr(Lambda)/k` of a part's `k` members is the pencil's within
# `E = sum |W'| .* |R|/k` of the residual `R = A X - B X Lambda`, and the
# rounding `rtol` of the entries of `Qp` moves it by up to
# `D = rtol (sum |dA| .* |X W|' + sum |dB| .* |X Lambda W|')/k`, `dA` and
# `dB` the magnitudes of the circuit's entries in `A` and `B`, its
# first-order change `tr(W (dA X - dB X Lambda))/k` taken entry by entry,
# with the second order term of its members (`secondreach`) through the
# modes outside it. A part grows where `m - E > D` holds for its
# invariant pair refined in extended precision (`refineinvariant`), so
# that no decaying part averages away a growing one and no first order
# estimate states a growth.
#
# Where no part grows, the cluster is within the rounding only where a circuit whose entries
# are the circuit's moved by at most `rtol` has it decaying: a single
# bound on a mean cannot show it, as the members of a part which does not
# stand apart from the rest, as near a defective eigenvalue, move by more
# than its mean's first order reach. It is returned `:within` with its
# deflating subspace, right `X` and `Lambda` and left `Y`, for the moved
# circuit to show it (`decayingneighbour`).
function clusterverdict(v, formref::Ref{Any}, members::Vector{Int}, partner::Vector{Int}, radius::Vector{Float64}; precision::Int,
        maxprecision::Int)
    lambda, Q, Qp = v.lambda, v.Q, v.Qp
    all(j -> real(lambda[j]) + radius[j] <= 0, members) && return :stable, lambda[members], nothing
    m = size(Q[1], 1)
    isnothing(formref[]) && (formref[] = companion(Q))
    form = formref[]
    A, B = form.A, form.B
    place = companionplace(form, lambda, members)
    isnothing(place) && return :unresolved, lambda[members], nothing
    # the deflating subspaces of the members `part`
    subspace(part) = companionsubspace(form, [place[findfirst(==(j), members)] for j in part])
    part = Int[]
    for i in sortperm(real.(lambda[members]); rev = true)
        members[i] in part && continue
        push!(part, members[i])
        partner[members[i]] != members[i] && push!(part, partner[members[i]])
        length(part) == length(members) && break
        k = length(part)
        spaces = subspace(part)
        isnothing(spaces) && continue
        Xp, Lp, Wp = spaces
        mean = tr(Lp)/k
        error = sum(abs.(transpose(Wp)) .* abs.(A*Xp .- B*Xp*Lp))/k
        XW, XLW = Xp*Wp, Xp*(Lp*Wp)
        total = 0.0
        for (p, rows, cols, M) in ((1, m, 0, XW), (2, m, m, XW), (3, m, m, XLW))
            C = Qp[p]
            for c in axes(C, 2), idx in nzrange(C, c)
                total += abs(nonzeros(C)[idx])*abs(M[cols + c, rows + rowvals(C)[idx]])
            end
        end
        reach = v.rtol*total/k + sum(j -> secondreach(v, j, part), part)/k
        isfinite(error + reach) || continue
        mean + error <= reach && continue
        bits = precision
        while bits <= maxprecision
            refined = refineinvariant(Q, Xp[1:m, :], Lp; bits)
            isnothing(refined) && break
            staysnear(refined[2], lambda[part], lambda) || break
            verdict = setprecision(BigFloat, bits) do
                Xr, S, R = refined
                mr = tr(S)/k
                er = sum(abs.(BigFloat.(transpose(Wp[:, m+1:2m]))) .* abs.(R))/k
                mr - er > reach ? :growing : mr + er <= reach ? :stable : nothing
            end
            verdict === :growing && return :growing, ComplexF64.(eigvals(Float64.(refined[2]))), nothing
            isnothing(verdict) || break
            bits *= 2
        end
    end
    spaces = subspace(members)
    isnothing(spaces) && return :unresolved, lambda[members], nothing
    return :within, lambda[members], (spaces[1], spaces[2], spaces[4])
end

# The companion pencil `A - l B` of the polynomial `Q`, `A = [0 I; -Q0
# -Q1]` and `B = [I 0; 0 Q2]`, of the states `[x; l x]`, with its real
# generalized Schur form `F` and eigenvalues
function companion(Q)
    m = size(Q[1], 1)
    A = [zeros(m, m) Matrix(1.0I, m, m); -Matrix(Q[1]) -Matrix(Q[2])]
    B = [Matrix(1.0I, m, m) zeros(m, m); zeros(m, m) Matrix(Q[3])]
    F = schur(A, B)
    return (; A, B, F, values = F.alpha ./ F.beta)
end

# the other eigenvalue of the block of the quasi-triangular form `S` the
# eigenvalue `q` is in, or `q` itself
companionpair(S, q) = q < size(S, 1) && !iszero(S[q + 1, q]) ? q + 1 : q > 1 && !iszero(S[q, q - 1]) ? q - 1 : q

# The eigenvalue of the companion pencil each of the modes `members` is,
# the nearest one not taken, whether the rounding left the members real or
# a pair, or `nothing` where they do not take whole blocks of the
# quasi-triangular form
function companionplace(form, lambda::Vector{ComplexF64}, members::Vector{Int})
    n = length(form.values)
    taken = falses(n)
    place = zeros(Int, length(members))
    for (i, j) in enumerate(members)
        free = [q for q in 1:n if !taken[q] && isfinite(form.values[q])]
        isempty(free) && return nothing
        q = free[argmin(abs.(form.values[free] .- lambda[j]))]
        taken[q], place[i] = true, q
    end
    return all(q -> taken[companionpair(form.F.S, q)], place) ? place : nothing
end

# The deflating subspace of the eigenvalues `qs` of the companion pencil:
# its right basis `X`, restricted matrix `Lambda`, left subspace `W`
# normalized to `W B X = I` and left basis `Y`, or `nothing` where `qs`
# splits a block of the quasi-triangular form, the reordering fails, as
# LAPACK's does where the eigenvalues it swaps are too close to separate,
# or `Y' B X` is singular
function companionsubspace(form, qs::Vector{Int})
    F, B = form.F, form.B
    n, k = size(B, 1), length(qs)
    select = falses(n)
    select[qs] .= true
    all(q -> select[companionpair(F.S, q)] == select[q], 1:n) || return nothing
    ahead, behind = try
        ordschur(F, select), ordschur(F, .!select)
    catch err
        err isa LAPACKException || rethrow()
        return nothing
    end
    right = ahead.Z[:, 1:k]
    restricted = UpperTriangular(ahead.T[1:k, 1:k]) \ ahead.S[1:k, 1:k]
    left = behind.Q[:, n - k + 1:n]
    factor = lu(transpose(left)*B*right; check = false)
    issuccess(factor) || return nothing
    return right, restricted, factor \ Matrix(transpose(left)), left
end

# The radius of the disks about the modes `members`, a group within
# `split`, the root of the rounding, of each other, which hold the modes
# of every circuit whose entries `Qp` are moved by at most `rtol`, to
# first order. The deflating subspace `(X, Lambda, W)` of the members on
# or above the real axis, within `split` (their conjugates have the same
# radius), is found by subspace iteration from random bases of the
# generator seeded by `seed`, `iterations` steps, with the companion
# pencil `A - l B` (see `companion`) shifted by `s`, `split` right of
# them, and inverted through the
# polynomial, `(A - s B)^(-1) B`, one sparse factorization of `Q(s)`, and
# its transpose for the left one. The move of the restricted matrix is at
# most `t = |W R| + rtol sum |Qp[i, c]| |W[:, i]| |Z[c, :]|`, in the
# Frobenius norm, `R = A X - B X Lambda` the residual, which bounds what
# the iteration left, and `Z` the rows of `X` or `X Lambda` each
# coefficient multiplies, and moves its eigenvalues by at most
# `max(b, b^(1/k))`, `b = t sum_j |N|^j` over `j < k`, `N` the strictly
# upper part of its Schur form (Henrici), or by `cond(V) t`, `V` its
# eigenvectors (Bauer and Fike), whichever is smaller, the first growing
# as the root of the move where a multiple mode has many members and the
# second where they are defective; to which the distance of each member
# from the nearest of them is added; infinite where the shifted
# polynomial or the subspace's projection is singular
function groupradius(Q, Qp, rtol::Float64, lambda::Vector{ComplexF64}, members::Vector{Int}; iterations::Int = 8,
        split::Float64 = sqrt(rtol), seed::Int = 0)
    m = size(Q[1], 1)
    upper = [j for j in members if imag(lambda[j]) >= -split*max(abs(lambda[j]), 1.0)]
    k = length(upper)
    c = sum(lambda[upper])/k
    s = c + maximum(j -> abs(lambda[j] - c), upper) + split*max(abs(c), 1.0)
    F = lu(Q[1] + s*Q[2] + s^2*Q[3]; check = false)
    issuccess(F) || return Inf
    Q1s = Q[2] + s*Q[3]
    # `(A - s B) z = B v` and `(A - s B)' z = B' v`, `'` the transpose
    right(v1, v2) = (x = -(F \ (Q[3]*v2 + Q1s*v1)); [x; v1 + s*x])
    left(w1, w2) = (y = -(transpose(F) \ (w1 + s*(transpose(Q[3])*w2))); [transpose(Q[3])*w2 + transpose(Q1s)*y; y])
    X = Matrix(qr(randn(Random.Xoshiro(seed), ComplexF64, 2m, k)).Q)
    Y = Matrix(qr(randn(Random.Xoshiro(seed + 1), ComplexF64, 2m, k)).Q)
    for _ in 1:iterations
        X = Matrix(qr(right(X[1:m, :], X[m+1:2m, :])).Q)
        Y = Matrix(qr(left(Y[1:m, :], Y[m+1:2m, :])).Q)
    end
    AX = [X[m+1:2m, :]; -(Q[1]*X[1:m, :] + Q[2]*X[m+1:2m, :])]
    BX = [X[1:m, :]; Q[3]*X[m+1:2m, :]]
    factor = lu(transpose(Y)*BX; check = false)
    issuccess(factor) || return Inf
    W = factor \ Matrix(transpose(Y))
    Lambda = W*AX
    all(isfinite, Lambda) || return Inf
    t = norm(W*(AX - BX*Lambda))
    XL = X*Lambda
    wn = [norm(view(W, :, m + i)) for i in 1:m]
    for (p, Z, cols) in ((1, X, 0), (2, X, m), (3, XL, m))
        C = Qp[p]
        for col in axes(C, 2)
            zn = norm(view(Z, cols + col, :))
            for idx in nzrange(C, col)
                t += rtol*abs(nonzeros(C)[idx])*wn[rowvals(C)[idx]]*zn
            end
        end
    end
    T = schur(Lambda).T
    nN = norm(triu(T, 1))
    b = t*sum(j -> nN^j, 0:k - 1)
    mu = diag(T)
    spread = maximum(j -> minimum(abs.(mu .- lambda[j])), upper)
    V = eigvecs(Lambda)
    fike = all(isfinite, V) ? cond(V)*t : Inf
    return spread + min(max(b, b^(1/k)), isfinite(fike) ? fike : Inf)
end

# Whether a circuit whose entries `Qp` are moved by at most `rtol` has the
# modes `targets` of the companion pencil's deflating subspace
# `(X, Lambda)`, with `W` its left subspace normalized to `W B X = I`,
# decaying, the moved modes staying nearer to them than to the circuit's
# other `modes` (see `modeverdicts`). The first order change of the restricted pencil by the
# move `t` of the entry at `(i, c)` of `Qp[p]` is `-t W[:, m + i] r'`, `r`
# the row `c` of `X[1:m, :]` for `p = 1`, of `X[m+1:2m, :]` for `p = 2` and
# of `(X Lambda)[m+1:2m, :]` for `p = 3`, and the moves tried are the
# vertices which move every entry by `rtol` against a functional of it:
# none, the trace, then up to `attempts` times the rightmost eigenvalue of
# the last moved circuit's restricted pencil. Each moved circuit's subspace
# is refined from the circuit's in extended precision (`refineinvariant`)
# and its restricted pencil passes or fails the test of its eigenvalues'
# disks (`hurwitzstable`), at the accuracy the refinement's last step
# leaves, the precision doubled to `maxprecision` while the test is not
# decided.
function decayingneighbour(Q, Qp, rtol::Float64, X::Matrix{Float64}, Lambda::Matrix{Float64}, W::Matrix{Float64},
        targets::Vector{ComplexF64}, modes::Vector{ComplexF64}; precision::Int, maxprecision::Int, attempts::Int)
    m, k = size(Q[1], 1), size(Lambda, 1)
    rowsof = (X[1:m, :], X[m+1:2m, :], (X*Lambda)[m+1:2m, :])
    Wb = W[:, m+1:2m]
    # the direction moving each entry against the change `u' dLambda v`,
    # `(u, v)` the left and right sides of a functional of the restricted
    # pencil, the trace where they are `nothing`
    function direction(u, v)
        return ntuple(3) do p
            C = Qp[p]
            t = similar(nonzeros(C))
            for c in axes(C, 2), idx in nzrange(C, c)
                i = rowvals(C)[idx]
                change = isnothing(u) ? -dot(view(rowsof[p], c, :), view(Wb, :, i)) :
                    -(u'*view(Wb, :, i))*(transpose(view(rowsof[p], c, :))*v)
                t[idx] = -sign(real(change))*rtol*abs(nonzeros(C)[idx])
            end
            SparseMatrixCSC(size(C)..., C.colptr, rowvals(C), t)
        end
    end
    moved = (map(zero, Qp), direction(nothing, nothing))
    for attempt in 0:attempts + 1
        dQ = attempt < 2 ? moved[attempt + 1] : moved[3]
        Qt = (Q[1] + dQ[1], Q[2] + dQ[2], Q[3] + dQ[3])
        S, decaying, bits = nothing, nothing, precision
        while isnothing(decaying) && bits <= maxprecision
            refined = refineinvariant(Qt, X[1:m, :], Lambda; bits)
            (isnothing(refined) || !staysnear(refined[2], targets, modes)) && break
            S = refined[2]
            decaying = hurwitzstable(S; bits, accuracy = refined[4]*max(maximum(abs, S), 1))
            bits *= 2
        end
        decaying === true && return true
        attempt == 0 && continue
        isnothing(S) && return false
        # the next moves every entry against the rightmost eigenvalue of
        # the last moved cluster
        S64 = Float64.(S)
        right, left = eigen(S64), eigen(transpose(S64))
        j = argmax(real.(right.values))
        jl = argmin(abs.(left.values .- right.values[j]))
        v, u = right.vectors[:, j], conj.(left.vectors[:, jl])
        abs(u'*v) > 0 || return false
        moved = (moved[1], moved[2], direction(u ./ conj(u'*v), v))
    end
    return false
end

# Whether the real matrix `S`, refined in `bits` of precision to within
# `accuracy` in each entry, has every eigenvalue in the open left half
# plane: `true` where every Gershgorin disk of `M = V^(-1) S V`, formed in
# that precision, lies left of the axis, `false` where the disks of a
# connected component, which holds as many eigenvalues as disks, all lie
# right of it, and `nothing` otherwise. Each disk's radius is its row's
# off diagonal sum and the move `|V^(-1)| k accuracy |V|`, in the maximum
# row sum norm, that the error of `S` makes in `M`. `M` is similar to `S`
# for any `V`, and the disks hold its eigenvalues to the precision
# whatever their spread, which the characteristic polynomial's
# coefficients do not where the eigenvalues span many orders of
# magnitude. Near a nearly defective eigenvalue `V^(-1)` magnifies the
# residual `S V - V diag(M)` into the off diagonal of `M`, so each
# eigenpair `(v, l)` in double precision is refined in that precision by
# Newton's iteration on `S v = l v` with the largest entry of `v` held at
# one, its residual formed in that precision and its Jacobian
# `[S - l I  -v; e'  0]` factorized once in double precision, at most
# `iterations` steps and while the step shrinks by `shrink`; at a
# defective eigenvalue `V` stays ill conditioned, the disks overlap the
# axis and the test is not decided.
function hurwitzstable(S::Matrix{BigFloat}; bits::Int, accuracy::Real, iterations::Int = cld(bits, 8) + 4,
        shrink::Float64 = 0.5)
    return setprecision(BigFloat, bits) do
        k = size(S, 1)
        S64 = Float64.(S)
        found = eigen(S64)
        V = Matrix{Complex{BigFloat}}(undef, k, k)
        for j in 1:k
            v0 = ComplexF64.(found.vectors[:, j])
            i = argmax(abs.(v0))
            v0 ./= v0[i]
            l0 = ComplexF64(found.values[j])
            e = zeros(ComplexF64, 1, k)
            e[i] = 1
            J = lu([S64 - l0*I -v0; e 0]; check = false)
            v, l = Complex{BigFloat}.(v0), Complex{BigFloat}(l0)
            previous = Inf
            for _ in 1:(issuccess(J) ? iterations : 0)
                step = J \ ComplexF64.([S*v - l*v; v[i] - 1])
                all(isfinite, step) || break
                change = norm(step, Inf)
                change <= shrink*previous || break
                v .-= view(step, 1:k)
                l -= step[k + 1]
                previous = change
            end
            V[:, j] = v
        end
        F = lu(V; check = false)
        issuccess(F) || return nothing
        Vi = F \ Matrix{Complex{BigFloat}}(I, k, k)
        M = Vi*(S*V)
        move = opnorm(Vi, Inf)*k*accuracy*opnorm(V, Inf)
        centre = real.(diag(M))
        radius = [sum(abs(M[i, j]) for j in 1:k if j != i; init = zero(BigFloat)) + move for i in 1:k]
        all(i -> centre[i] + radius[i] < 0, 1:k) && return true
        # the connected components of the disks
        root = collect(1:k)
        top(i) = root[i] == i ? i : (root[i] = top(root[i]))
        for i in 1:k, j in i + 1:k
            abs(M[i, i] - M[j, j]) <= radius[i] + radius[j] && (root[top(i)] = top(j))
        end
        any(c -> all(i -> top(i) != c || centre[i] - radius[i] > 0, 1:k), unique(top.(1:k))) && return false
        return nothing
    end
end

# The real invariant pair `(X, S)` of the polynomial `Q`, `m` by `k` and
# `k` by `k`, `Q[1] X + Q[2] X S + Q[3] X S^2 = 0` with `W' [X; X S] = I`,
# `W = Z0 (Z0' Z0)^(-1)` for `Z0 = [X0; X0 S0]`, the companion pencil's
# subspace, which has full rank where `X` alone need not, as for a free
# flux, whose chain lies along its own vector, refined from `(X0, S0)` by
# Newton's iteration (Kressner, Numer. Math. 114, 2009, 355),
# its residual formed in `bits` of precision and its step solved with the
# Jacobian factorized in double precision, at every step while the step is
# above `freeze`, the root of double precision's rounding, and at that
# step for the rest. Returns `(X, S, R, change)` in that precision, `R`
# the residual and `change` the relative size of the last step, once a
# step reaches `converged`, a few roundings of the precision, or the
# steps stop shrinking by `shrink` at or below `stalled`, its root, within
# `iterations` steps, enough for the frozen iteration to gain the
# precision's bits; or `nothing` where the Jacobian is singular, as for a
# part of a cluster its other members do not stand apart from, or the
# steps stop shrinking short of that, or Newton's
# iteration has not reached the root of the rounding within
# `factorizations` factorizations of the Jacobian, where from a start at
# the double precision mode it converges in a few, so that an iteration
# outside its basin ends as not resolved rather than refactorizing for
# every step of the extended precision. The Jacobian has `k^2 m` entries
# in the columns of `S` and its factor grows faster, so a pair of more
# than `maxorder` modes is not refined.
function refineinvariant(Q, X0::Matrix{Float64}, S0::Matrix{Float64}; bits::Int, maxorder::Int = 32,
        factorizations::Int = 8, iterations::Int = cld(bits, 4) + 8, converged::Float64 = exp2(8 - bits),
        stalled::Float64 = exp2(-bits/2), freeze::Float64 = exp2(-26), shrink::Float64 = 0.5)
    m, k = size(X0)
    k <= maxorder || return nothing
    Z0 = [X0; X0*S0]
    W = Z0/(transpose(Z0)*Z0)
    Wx, Ws = W[1:m, :], W[m+1:2m, :]
    Ik = Matrix(1.0I, k, k)
    function jacobian(X, S)
        top = [kron(sparse(Ik), Q[1]) + kron(sparse(transpose(S)), Q[2]) + kron(sparse(transpose(S*S)), Q[3]) sparse(
            kron(Ik, Q[2]*X) + kron(transpose(S), Q[3]*X) + kron(Ik, Q[3]*X*S))]
        bottom = sparse([kron(Ik, transpose(Wx)) + kron(transpose(S), transpose(Ws)) kron(Ik, transpose(Ws)*X)])
        factor = lu([top; bottom]; check = false)
        return issuccess(factor) ? factor : nothing
    end
    J0 = jacobian(X0, S0)
    isnothing(J0) && return nothing
    return setprecision(BigFloat, bits) do
        F = J0
        X, S = BigFloat.(X0), BigFloat.(S0)
        R = invariantresidual(Q, X, S)
        last, frozen, factored = Inf, false, 1
        for _ in 1:iterations
            step = F \ Float64.(vcat(vec(R), vec(transpose(Wx)*X + transpose(Ws)*(X*S) - I)))
            all(isfinite, step) || return nothing
            X .-= reshape(view(step, 1:m*k), m, k)
            S .-= reshape(view(step, m*k + 1:m*k + k*k), k, k)
            R = invariantresidual(Q, X, S)
            change = max(norm(view(step, 1:m*k), Inf)/Float64(maximum(abs, X)),
                norm(view(step, m*k + 1:m*k + k*k), Inf)/max(Float64(maximum(abs, S)), 1.0))
            change <= converged && return X, S, R, change
            # steps which stop shrinking have reached the rounding of the
            # residual, or do not converge
            change > shrink*last && frozen && return change <= stalled ? (X, S, R, change) : nothing
            if !frozen
                factored < factorizations || return nothing
                F = jacobian(Float64.(X), Float64.(S))
                factored += 1
                isnothing(F) && return nothing
                frozen = change <= freeze
            end
            last = change
        end
        return nothing
    end
end

# Whether every eigenvalue of the refined restricted pencil `S` is nearer
# to one of the modes `targets` it was refined from than to any other of
# the `modes`: Newton's iteration from a subspace the rounding leaves ill
# determined, as a cluster's, can converge to another
function staysnear(S, targets, modes)
    return all(eigvals(Float64.(S))) do mu
        near = minimum(t -> abs(mu - t), targets)
        all(l -> l in targets || abs(mu - l) > near, modes)
    end
end

# the residual `Q[1] X + Q[2] X S + Q[3] X S^2` of an invariant pair, in
# the precision of `X` and `S`
function invariantresidual(Q, X, S)
    XS = X*S
    return Q[1]*X .+ Q[2]*XS .+ Q[3]*(XS*S)
end

# The reach of the rounding, one of each entry of `Qp`, in the real part
# of the sum of the modes `lambda`, right vectors `xs`, left vectors `ys`
# and derivatives `dens`: `sum |Qp[i, k]| |Re(sum conj(y[i]) l^p x[k]/den)|`
# over the entries of each coefficient `p`, the sum over the modes taken
# inside, entry by entry, at the precision of the vectors
function realreach(Qp, ys::Tuple, xs::Tuple, lambdas::Tuple, dens::Tuple)
    total = zero(real(eltype(first(xs))))
    for p in 1:3, k in axes(Qp[p], 2), idx in nzrange(Qp[p], k)
        i = rowvals(Qp[p])[idx]
        s = zero(eltype(first(xs)))
        for (y, x, l, d) in zip(ys, xs, lambdas, dens)
            s += conj(y[i])*l^(p - 1)*x[k]/d
        end
        total += abs(nonzeros(Qp[p])[idx])*abs(real(s))
    end
    return total
end

# The reach of the rounding in the mode `j`'s eigenvalue to second order,
# through each other mode `k` outside `exclude`: the bound
# `rtol^2 sum (|y_j|' M |x_k|)(|y_k|' M |x_j|)/(|d_j| |d_k| |l_j - l_k|)`,
# `M = |Qp[1]| + |l_j| |Qp[2]| + |l_j|^2 |Qp[3]|`, of the second order term,
# which moves a mode whose first order reach in its real part vanishes,
# as a lossless mode the conductance does not reach, off the axis by the
# coupling the rounding makes to the modes the conductance does. The
# conjugate of a mode moves it along the axis alone, and is left out.
function secondreach(v, j::Int, exclude)
    l = v.lambda[j]
    ax, ay = abs.(view(v.X, :, j)), abs.(view(v.Y, :, j))
    Mx = v.absQ[1]*ax .+ abs(l) .* (v.absQ[2]*ax) .+ abs2(l) .* (v.absQ[3]*ax)
    My = transpose(v.absQ[1])*ay .+ abs(l) .* (transpose(v.absQ[2])*ay) .+ abs2(l) .* (transpose(v.absQ[3])*ay)
    total = 0.0
    for k in eachindex(v.lambda)
        k in exclude && continue
        a = dot(My, abs.(view(v.X, :, k)))
        b = dot(abs.(view(v.Y, :, k)), Mx)
        total += a*b/(abs(v.den[k])*abs(l - v.lambda[k]))
    end
    return v.rtol^2*total/abs(v.den[j])
end

# The right and left vectors of the polynomial `Q` at its eigenvalue `l`,
# by `steps` steps of inverse iteration from a fixed start on its sparse
# factorization at `l`, each normalized to a unit largest entry; a shift
# exactly at the eigenvalue, where the factorization fails, is moved off
# it by `offset` of its size, at least the unit, in a direction off both
# axes, and `nothing` is returned where it fails there too
function modevectors(Q, l::ComplexF64; steps::Int = 2, offset::ComplexF64 = 16eps()*cis(1.0))
    m = size(Q[1], 1)
    start = [cis(k) for k in 1:m]
    for shift in (l, l + offset*max(abs(l), 1.0))
        F = lu(Q[1] .+ shift .* Q[2] .+ shift^2 .* Q[3]; check = false)
        issuccess(F) || continue
        x, y = start, start
        for _ in 1:steps
            x, y = F \ (x ./ norm(x, Inf)), F' \ (y ./ norm(y, Inf))
        end
        all(isfinite, x) && all(isfinite, y) || continue
        return x ./ x[argmax(abs.(x))], y ./ y[argmax(abs.(y))]
    end
    return nothing
end

# The shifts of a device's shift-invert of the companion pencil, in its
# frequency unit: off the real axis, so that neither a decaying nor a
# growing real mode lies at one, the second taken once where the first
# falls on an eigenvalue
const PENCILSHIFT = complex(0.25, 0.75)
const PENCILRESHIFT = complex(-0.35, 1.25)

# The `nfinite` finite eigenvalues of the pencil `A - s B`, `d` by `d` on
# the host, on a device: the shifted pencil `A - sigma B` factorized there
# and `X = (A - sigma B)^(-1) B` formed, whose eigenvalues
# `mu = 1/(s - sigma)` cuSOLVER's geev finds with their vectors
# (`pencileigen`). An infinite eigenvalue, that of a node without
# capacitance, has `mu` at the rounding, so the `nfinite` of the largest
# `|mu|` are kept, the degree of the determinant the host decides from
# the column reduced polynomial (`stationarymodes`), and must stand apart
# from the others as the host's do: each kept eigenvalue's `1/|s| = |mu/(1 + sigma mu)|`, the
# host's `|beta/alpha|`, above `rounding`, and each other's at or below
# it; otherwise, or where an eigenvalue is not a number, they are not
# resolved, and `nothing` is returned. The vectors are taken through
# `chain` steps of `v -> X v/mu`, the longest Jordan chain of the infinite
# eigenvalues, on which `X` is nilpotent of that index: the vectors of a
# balanced geev can carry components along those eigenvalues' cluster far
# above the rounding, which the steps remove while leaving an eigenvector
# as it is. Each finite pair is then checked
# against the original pencil on the device, its residual `|(A - s B) v|`
# within `residualrtol` of `(|A| + |s| |B|) |v|` in the Frobenius norms. A shift
# whose factorization has a pivot within `pivotrtol` of the largest is at
# an eigenvalue: the second shift is taken once, and a pencil singular at
# both, or a pair beyond its residual, is refused.
function pencilmodes(A::Matrix{Float64}, B::Matrix{Float64}, backend::Backend;
        nfinite::Int = size(A, 1), rounding::Float64 = 0.0, chain::Int = 0,
        shifts::NTuple{2,ComplexF64} = (PENCILSHIFT, PENCILRESHIFT), pivotrtol::Float64 = size(A, 1)*eps(),
        residualrtol::Float64 = sqrt(eps()))
    d = size(A, 1)
    Ad, Bd = tobackend(backend, complex.(A)), tobackend(backend, complex.(B))
    nA, nB = norm(Ad), norm(Bd)
    for sigma in shifts
        found = pencileigen(Ad .- sigma .* Bd, Bd, pivotrtol, backend)
        isnothing(found) && continue
        mu = Array(found.values)
        any(isnan, mu) && return nothing
        order = sortperm(abs.(mu); rev = true)
        finite, infinite = order[1:nfinite], order[nfinite + 1:end]
        ratio(m) = abs(m)/abs(1 + sigma*m)
        all(k -> ratio(mu[k]) <= rounding, infinite) || return nothing
        all(k -> ratio(mu[k]) > rounding, finite) || return nothing
        modes = sigma .+ 1 ./ mu[finite]
        isempty(modes) && return modes
        V = found.vectors[:, tobackend(backend, finite)]
        kept = transpose(tobackend(backend, mu[finite]))
        for _ in 1:chain
            V = (found.X*V) ./ kept
        end
        R = Ad*V .- (Bd*V) .* transpose(tobackend(backend, modes))
        residual = Array(vec(sqrt.(sum(abs2, R; dims = 1))))
        lengths = Array(vec(sqrt.(sum(abs2, V; dims = 1))))
        all(k -> residual[k] <= residualrtol*(nA + abs(modes[k])*nB)*lengths[k], eachindex(modes)) ||
            throw(ArgumentError("the stability of the stationary state could not be decided on the device: an eigenpair of the linearized circuit misses its residual; use backend = CPU()."))
        return modes
    end
    throw(ArgumentError("the stability of the stationary state could not be decided on the device: the linearized circuit's pencil is singular at both shifts; use backend = CPU()."))
end

# the shift-invert's eigenvalues and right vectors, `(; values, vectors)`
# on the device, from the shifted pencil `M` (overwritten) and `B`, or
# nothing where a pivot of `M` is within `pivotrtol` of the largest; a
# device's comes with its extension
pencileigen(M, B, pivotrtol, backend) = throw(ArgumentError(
    "the stability eigenproblem is not implemented for $(typeof(backend)). Load CUDA for the CUDA backend."))

# the periodic bath of a record of `nt` samples at the step `dt`: the
# positive Fourier bins `2pi k/T` of the period `T = nt dt`, below the
# Nyquist frequency and the cutoff, with the weights `2pi/T` of the sum
# over them. A bin at the cutoff to the relative `rtol` is below it,
# whichever way the two round.
function recordbath(nt, dt, cutoff; rtol = 1e-10)
    T = nt*dt
    c = isnothing(cutoff) ? Inf : Float64(cutoff)
    (c > 0 && !isnan(c)) || throw(ArgumentError("the bath cutoff must be positive."))
    ws = [2pi*k/T for k in 1:fld(nt - 1, 2) if 2pi*k/T <= c*(1 + rtol)]
    isempty(ws) && throw(ArgumentError(lazy"no Fourier bin of the record lies below the cutoff of $(c) rad/s; the first is at $(2pi/T) rad/s."))
    return ws, fill(2pi/T, length(ws))
end

"""
    transientnoise(solution, measurement; frequencies = the bins of the
        record or of the input window, weights = 2pi/T, cutoff = nothing,
        baths = transientnoisebaths(solution.problem), method = :adjoint,
        inputs = nothing, commutationrtol = 1e-3, factorization = nothing,
        reuse = nothing, memorybudget = nothing)

The symmetrized quantum noise of a recorded transient, or of every
condition of a [`TransientBatchSolution`](@ref) on one pass, in the temporal
modes of `measurement`, a [`TransientQuantumPlan`](@ref) on a window of
the recorded times: the physical baths, the port terminations and the internal
resistors, propagated through the linearization about the complete
recorded trajectory, pump and signals together. For a batch the
covariance, the commutator and the gain carry the conditions as the
trailing dimension and the diagnostics are a vector; on the host the
conditions are tiled across the threads of the session, each tile its
own responses, as the solve splits them. `frequencies` are the
positive nodes of a quadrature over the bath spectrum, angular in rad/s,
and `weights` its weights in rad/s. By default the bath is periodic over
the record, of duration `T = length(solution.times)*solution.dt`: its
positive Fourier bins `w = 2pi*k/T` with weights `2pi/T`, up to `cutoff`
in rad/s when one is given and to the Nyquist frequency of the record
otherwise, which is the complete bath of the recorded steps. The adjoint
method contracts the bins of the default bath by fast Fourier transforms
over the recorded times, and frequencies given by a sum per bath,
frequency and time; it
factorizes the stationary operator once per frequency and distinct
initial state of the conditions it contracts together, a device's tile
and on the host one condition; the forward method drives two directions per bath and
frequency, all at once, and refuses those beyond its memory budget, so a
long record wants a cutoff there, and loss spread along a line a few bands given as `frequencies`. Each bath at each frequency is a pair of
cosine and sine Norton currents of amplitude `2 sqrt(hbar w dw/(2pi R))`, whose
independent quadratures have variance `nbar + 1/2`, started from the
stationary response of the circuit to them at the initial state, so that the
fluctuations stored before the record and their correlation with the
forcing are kept; the trajectory must therefore start at a
classical equilibrium under a constant drive, with no inductive flux or
junction phase moving, the drive one step before the start the same,
and each line port's arriving wave constant over the stored samples its
reads during the record reach, each equation to `1e-6` of its own
currents and to the current its own elements carry from a state within
the trajectory's tolerance of the given one, each node's phase within the
`atol` the trajectory was solved with (see [`transientsolve`](@ref)), a
flux of `atol*phi0`, and its rate within `atol/dt` at the trajectory's
step `dt`, and an inductive flux or a junction phase at rest when it
moves over a step by no more than that tolerance and `1e-6` of the
fluxes it is formed from, so that a part of the circuit nothing couples
to an equation does not change its verdict, a state the solve left
balanced is one, whatever bias it holds, and a current or a motion the
state carries beyond that tolerance is not taken for rest,
and the measurement window may begin after the drive has settled. That the drive was constant before the
record remains the caller's contract. With an input plan the bath is the periodic Fourier
bath of the measurement window, by default its bins with weights
`2pi/(N dt)` for a window of `N` samples, its tones extended over the whole record
and started stationary, and the gain is the response to those periodic
modes; a probe applied only inside the window is a different quantity,
to be computed by driving that waveform.

`method = :forward` propagates the bath quadratures forward, two tangent
directions per bath and frequency through [`transienttangent`](@ref);
`method = :adjoint` propagates the measured quadratures backward through
[`transientadjoint`](@ref), whose derivatives with respect to the bath
currents at every recorded time are the bath kernels, contracted against
the frequencies as a discrete Fourier sum at the grid and the stage
times the adjoint hands over, by fast transforms on the bins of the
record, so the frequency count costs sums rather than integrations;
`factorization` is
the sparse factorization the responses step on, as for
[`transienttangent`](@ref), which on the host also factorizes the
stationary operator at every bath frequency; a device factorizes the
stationary operators with cuDSS, the frequencies in uniform batches,
and keeps every array of the contraction on the device, the
equilibrium checks of every condition included; the stability of each
distinct initial state is decided by sparse factorizations of setup size
on the host and, for an active part of the circuit, by the eigenvalues
of its pencil on the device. `reuse` is a [`TransientReuse`](@ref). `memorybudget`
bounds, in bytes on the solution's backend, the arrays the contraction
holds over the baths and the frequencies: for the adjoint each worker's
sums over its conditions, its buffered columns or on the bins the
columns its transforms keep, its scratch, the bath amplitudes and the
matrices of the blocks' correlated baths; for the forward method every
direction's currents, perturbations, responses and tangent work. The
recorded solution, the stepping's factorizations and workspaces and the
results are outside it. The adjoint tiles its conditions and then its
frequencies within the budget, and refuses one below its smallest tile,
one condition at one frequency; the forward method, and the frequencies
a pumped block correlates, which one tile must hold, are refused beyond
it. By default the adjoint tiles within a quarter of the backend's free
memory, and the refusals are measured against a quarter of the host's
total memory or of a device's free memory.
Both return the
same `covariance`, `addedcovariance`, `commutator`, `expectedcommutator`,
`diagnostics` (from [`transientquantumdiagnostics`](@ref)), and, with an
input plan `inputs` on the same record, the incremental quadrature `gain`
from its modes. `covariance` is the whole noise of the measured modes, the
counterpart of harmonic balance's `Vout`, and `addedcovariance` its part
from the internal baths, the resistors and the blocks, the noise the
circuit adds, the counterpart of `Cnoise`; the rest is the port
terminations'. The noise is the response of the linearization about the
record and assumes it stable: at the start, a part of the circuit
without lines must have no mode growing beyond the rounding of its
entries, a mode within the reach of that rounding of the imaginary axis,
as a lossless mode or a free flux, being accepted where a circuit with
its entries moved within the rounding has every such mode decaying,
modes the rounding does not resolve apart, as near a repeated mode, being
judged together so that no decaying one averages away a growing one, and
one whose sign is not resolved refused, a part with lines must be
passive, its capacitance, conductance and stiffness (inductors, coupled
inductors and junctions together) positive semidefinite and its blocks
passive, or it is refused; a part joined to a pumped block is judged by
its junctions alone, so its stability is not certified, while every
other part is checked as without it. For a circuit with an active element check the
linearization with [`hbstability`](@ref), with `pumpfrequency` where a
block is pumped, a tabulated block first fitted with
[`RationalScattering`](@ref). A failed diagnostic is returned as such, not rescaled
away; refine the bath cutoff, the frequency spacing, the record and the
step independently before reading a quantum efficiency with
[`transientquantumefficiency`](@ref).
"""
function transientnoise(sol::TransientSolution, measurement::TransientQuantumPlan; kwargs...)
    # the noise runs on a batch, of which a solution is one condition
    r = transientnoise(batchof(sol), measurement; kwargs...)
    return (; covariance = r.covariance[:, :, 1], addedcovariance = r.addedcovariance[:, :, 1],
        commutator = r.commutator[:, :, 1], expectedcommutator = r.expectedcommutator,
        diagnostics = r.diagnostics[1], gain = r.gain[:, :, 1],
        r.measurement, r.inputs, r.baths, r.frequencies, r.weights)
end
Base.@nospecializeinfer function transientnoise(sol::TransientBatchSolution, measurement::TransientQuantumPlan;
        frequencies = nothing, weights = nothing, cutoff = nothing, baths = nothing,
        method::Symbol = :adjoint, inputs = nothing, commutationrtol = 1e-3,
        factorization = nothing, reuse = nothing, memorybudget = nothing)
    # compiled once whatever the options are: they are brought to the forms
    # the contraction takes here, and it is invoked dynamically
    @nospecialize frequencies weights cutoff baths inputs commutationrtol factorization reuse memorybudget
    recordedsolution(sol)
    isnothing(memorybudget) || (memorybudget isa Integer && memorybudget > 0) || throw(ArgumentError(
        "memorybudget must be nothing, for a share of the free memory, or a positive number of bytes."))
    # the default bath lies on the bins of the record, which the adjoint
    # contracts with fast Fourier transforms, or with an input plan on
    # those of its window, the periodic modes its gain is the response to
    onbins = isnothing(frequencies)
    if onbins
        isnothing(weights) || throw(ArgumentError("the weights go with the frequencies; give both, or neither for the periodic bath of the record."))
        nt = length(sol.times)
        if inputs isa TransientQuantumPlan && length(inputs.times) != nt
            frequencies, weights = recordbath(length(inputs.times), inputs.dt, cutoff)
            onbins = false
        else
            frequencies, weights = recordbath(nt, sol.dt, cutoff)
        end
    else
        isnothing(weights) && throw(ArgumentError("give the weights of the bath frequencies in rad/s."))
        isnothing(cutoff) || throw(ArgumentError("a cutoff bounds the default bath; the frequencies given are the bath."))
    end
    p = first(sol.problems)
    baths = (isnothing(baths) ? transientnoisebaths(p) : baths)::TransientNoiseBaths
    baths.problem.circuit === p.circuit || throw(ArgumentError("the baths belong to another circuit."))
    method in (:forward, :adjoint) || throw(ArgumentError("method must be :forward or :adjoint."))
    isnothing(inputs) || inputs isa TransientQuantumPlan || throw(ArgumentError("inputs must be a TransientQuantumPlan."))
    ws, dws = Float64.(collect(frequencies))::Vector{Float64}, Float64.(collect(weights))::Vector{Float64}
    !isempty(ws) && length(ws) == length(dws) && all(x -> isfinite(x) && x > 0, ws) &&
        all(x -> isfinite(x) && x > 0, dws) && issorted(ws) && allunique(ws) || throw(ArgumentError(
        "give distinct increasing positive bath frequencies and positive weights in rad/s."))
    backend = KernelAbstractions.get_backend(sol.finalflux)
    KernelAbstractions.get_backend(measurement.weights) == backend || throw(ArgumentError(
        "the measurement and the solution must share a backend."))
    # the measurement's record is a window of the recorded times, whose
    # start is the phase reference of the bath quadratures; the baths are
    # driven from the record's start, which must be a classical equilibrium
    offset = windowoffset(sol, measurement)
    # a pumped block's declaration is checked over the modes its pair
    # terms are read from
    checkpumpedblocks(baths.problem, ws)
    maximum(ws) < pi/measurement.dt || throw(ArgumentError("the bath cutoff must lie below the Nyquist frequency of the record."))
    np = length(p.portimpedances)
    # the plans' ports, read on this circuit
    measurement = planrows(measurement, p)
    isnothing(inputs) || (inputs = planrows(inputs, p))
    bins = noiseinputbins(inputs, measurement, ws, dws)
    fact = responsefactorization(sol, factorization)
    sys = transientsystem(reuse, p, sol.dt, sol.method, backend, fact)
    # invoked dynamically on the untyped kept system (see transientsolve)
    return Base.invokelatest(noisecore, sol, measurement, ws, dws, baths, method, inputs, Float64(commutationrtol),
        reuse, sys, factorization, offset, bins, onbins, isnothing(memorybudget) ? nothing : Int(memorybudget))
end

# the noise on the forms the entry made of its arguments and on the
# system in hand, its responses on the `factorization` the caller asked
# for, within the caller's `memorybudget` (see `noisebudget`); the input
# plan and the reuse unspecialized, since each is read at the setup and
# at a tile, not at a step
function noisecore(sol::TransientBatchSolution, measurement::TransientQuantumPlan, ws::Vector{Float64},
        dws::Vector{Float64}, baths::TransientNoiseBaths, method::Symbol, @nospecialize(inputs), commutationrtol::Float64,
        @nospecialize(reuse), sys::TransientSystem, @nospecialize(factorization), offset::Int, bins::Vector{Int},
        onbins::Bool, memorybudget::Union{Nothing,Int})
    problems = sol.problems
    N = length(problems)
    p = first(problems)
    backend = sys.backend
    nm = length(measurement.times)
    reference = first(measurement.times)
    np = length(p.portimpedances)
    # the classical equilibrium at the start of every condition, whose
    # stationary response to the baths is the circuit's prehistory: on
    # the host from the initial states there, where the stationary setup
    # reads them, and on a device where they are
    if backend isa CPU
        x0s, v0s = hostmatrix(sol.initialflux, length(p), N), hostmatrix(sol.initialrate, length(p), N)
        w0s = isnothing(sol.initialwaves) ? zeros(2length(p.lines), N) : hostmatrix(sol.initialwaves, 2length(p.lines), N)
        z0s = isnothing(sol.initialstates) ? zeros(blockstates(p), N) : hostmatrix(sol.initialstates, blockstates(p), N)
        histories = isempty(p.lines) || isnothing(sol.history) ? nothing : reshape(sol.history, 2length(p.lines), :, N)
        for j in 1:N
            transientstationary(sys, view(x0s, :, j), view(v0s, :, j), first(sol.times), problems[j], view(w0s, :, j),
                view(z0s, :, j); history = isnothing(histories) ? nothing : view(histories, :, :, j), stop = last(sol.times),
                atol = sol.stats.atol)
        end
    else
        x0s = nothing
        devicestationarychecks(sys, sol; atol = sol.stats.atol)
    end
    nb, nf, nt = length(baths), length(ws), length(sol.times)
    m = 2length(measurement.ports)
    stageoffsets = stagetimeoffsets(sol)
    injection = transientinjection(p, baths)
    # the amplitude of each bath at the frequencies `fs`, formed for the
    # frequencies a method holds once it has checked their memory
    amplitudes = fs -> [bathamplitude(b, ws[f], dws[f]) for b in baths.channels, f in fs]
    ngain = isnothing(inputs) ? 0 : 2length(inputs.ports)
    # the noise the port baths bring in and the noise the circuit adds,
    # whose sum is the covariance
    external, added, commutator, gain = zeros(m, m, N), zeros(m, m, N), zeros(m, m, N), zeros(m, ngain, N)
    if method == :forward
        # every direction is held at once, refused before any is formed
        # where they exceed the budget
        ndir, budget = 2nb*nf, noiserefusalbudget(backend, memorybudget)
        tiles = conditionchunks(backend, N)
        need = forwardnoisebytes(ndir, nt, N, queueworkers(backend, length(tiles)), maximum(length, tiles), length(p),
            length(sys.lmolj), 2length(p.lines), lineprehistory(p, sys.h), blockstates(p), m, !isempty(p.blocks))
        need <= budget || throw(ArgumentError(lazy"the forward noise drives two tangent directions per bath and frequency at once, $(ndir) over $(N) conditions and $(nt) times, which need $(need) bytes against a budget of $(budget); give a cutoff or fewer frequencies, use method = :adjoint, which tiles its work within the budget, or give a larger memorybudget."))
        bathamplitudes = amplitudes(1:nf)
        # the responses of every quadrature pair in the measured modes of
        # every condition, as the columns of one matrix per condition in
        # the order (frequency, bath, cosine/sine)
        correction = isempty(baths.groups) ? nothing : groupcorrection(baths, ws, m, backend, reference)
        # the bath quadratures as the directions of one tangent over the
        # batch, the currents shared and the stationary response of each
        # condition's initial state, for unit currents scaled by the
        # amplitudes, as its initial perturbation
        scale = [bathamplitudes[b, f] for f in 1:nf for b in 1:nb for _ in 1:2]
        # the quadratures at the grid and at the stage times of each step,
        # each direction's waveform at its own bath alone, which the
        # tangent spreads over the baths at each time
        grid, stages, targets = zeros(1, nt, ndir), zeros(1, length(stageoffsets) - 1, nt, ndir), zeros(Int, ndir)
        for f in 1:nf, b in 1:nb, s in eachindex(stageoffsets)
            col = 2*((f - 1)*nb + b - 1)
            ts = sol.times .+ stageoffsets[s] .- reference
            wave = s == 1 ? view(grid, 1, :, :) : view(stages, 1, s - 1, :, :)
            wave[:, col + 1] .= bathamplitudes[b, f] .* cos.(ws[f] .* ts)
            wave[:, col + 2] .= bathamplitudes[b, f] .* sin.(ws[f] .* ts)
            targets[col + 1] = targets[col + 2] = b
        end
        currents = TangentCurrents(grid, stages, true, false, false, targets)
        n = length(p)
        npre = lineprehistory(p, sys.h)
        flux0s, rate0s, waves0s = zeros(n, ndir, N), zeros(n, ndir, N), zeros(2length(p.lines), npre, ndir, N)
        states0s = zeros(blockstates(p), ndir, N)
        # the stationary responses once per distinct initial state, which
        # the conditions starting from it share; a device's on the device
        if backend isa CPU
            for group in initialstategroups(x0s)
                flux0, rate0, waves0, states0 = stationaryresponses(sys, view(x0s, :, first(group)), injection, ws,
                    first(sol.times), reference)
                for j in group
                    flux0s[:, :, j] .= flux0 .* transpose(scale)
                    rate0s[:, :, j] .= rate0 .* transpose(scale)
                    waves0s[:, :, :, j] .= waves0 .* reshape(scale, 1, 1, :)
                    states0s[:, :, j] .= states0 .* transpose(scale)
                end
            end
        else
            sbudget = noisebudget(backend, memorybudget)
            ds = devicestationary(sys, nf, sbudget)
            x0d = ondevice(backend, reshape(sol.initialflux, n, N))
            sd = tobackend(backend, scale)
            flux0s, rate0s = backendzeros(backend, Float64, n, ndir, N), backendzeros(backend, Float64, n, ndir, N)
            waves0s = backendzeros(backend, Float64, 2length(p.lines), npre, ndir, N)
            states0s = backendzeros(backend, Float64, blockstates(p), ndir, N)
            try
                for group in deviceinitialgroups(x0d)
                    flux0, rate0, waves0, states0 = stationaryresponses(ds, sys, view(x0d, :, first(group)), injection, ws,
                        first(sol.times), reference, sbudget)
                    for j in group
                        view(flux0s, :, :, j) .= flux0 .* reshape(sd, 1, :)
                        view(rate0s, :, :, j) .= rate0 .* reshape(sd, 1, :)
                        view(waves0s, :, :, :, j) .= waves0 .* reshape(sd, 1, 1, :)
                        view(states0s, :, :, j) .= states0 .* reshape(sd, 1, :)
                    end
                end
            finally
                releasestationary!(ds)
            end
        end
        # the responses measured as the tangent produces them, and
        # accumulated where they are, on the backend
        response = measuredtangent(sol, sys, factorization, currents, baths, (flux0s, rate0s, waves0s, states0s), measurement,
            offset, reuse)
        split = bathsplit(baths, ws, backend)
        portresponse = backendzeros(backend, Float64, m, 2, length(split.ports.baths), nf)
        internalresponse = backendzeros(backend, Float64, m, 2, length(split.internal.baths), nf)
        fexternal, fadded, fcomm = [backendzeros(backend, Float64, m, m, N) for _ in 1:3]
        fgain = backendzeros(backend, Float64, m, ngain, N)
        for j in 1:N
            splitaccumulate!(view(fexternal, :, :, j), view(fadded, :, :, j), view(fcomm, :, :, j),
                view(response, :, :, j), split, portresponse, internalresponse, correction)
            accumulatenoisegain!(view(fgain, :, :, j), view(response, :, :, j), inputs, bins, ws, baths)
        end
        copyto!(external, fexternal); copyto!(added, fadded); copyto!(commutator, fcomm); copyto!(gain, fgain)
    else
        # the bath kernels: the derivatives of the measured quadratures with
        # respect to a current at each bath and recorded time
        weightsout = zeros(np, nt, m)
        w = Array(measurement.weights)
        for (j, port) in enumerate(measurement.rows), q in 1:2
            weightsout[port, offset:offset + nm - 1, 2(j - 1) + q] .= w[:, 2(j - 1) + q]
        end
        # Each column of the bath kernels, as the adjoint hands it over
        # with the objectives of every condition, at a grid time or at a
        # stage time, is contracted with the cosine and the sine of every
        # frequency at that time into a (bath, objective, condition) by
        # (frequency, quadrature) accumulator on the backend, so no kernel
        # is stored: the columns are buffered over a block of times and
        # contracted by one product, so the accumulator is read and
        # written once per block rather than once per time. Within a
        # quarter of the backend's free memory the accumulator is one;
        # beyond it the conditions are tiled, each tile one adjoint over
        # its conditions, and then the frequencies, each tile one more
        # adjoint over the same conditions, a trade of passes for memory
        # (see `noisetiling`, which counts what a tile holds). The
        # covariance, the commutator and the gain are accumulated from
        # each tile on the backend, so the host never holds a kernel. On
        # the bins of the record the sums over the times are discrete
        # Fourier transforms, taken by fast real ones on the backend over the
        # columns of every grid and stage time kept for one adjoint, which
        # the conditions are then tiled by; a condition beyond the budget
        # alone is contracted by the sums.
        budget = noisebudget(backend, memorybudget)
        groups = f -> groupbytes(baths, m, view(ws, 1:f))
        tiling = noisetiling(budget, nb, m, nt, nf, N, backend isa CPU, c -> length(batchchunks(backend, c)), onbins; groups)
        # the pair terms of a pumped block's group correlate the bath
        # frequencies, which one tile must then hold together; the bytes
        # of a tile grow in proportion to its frequencies. Where the
        # budget splits them, the tiles are those of the budget a refusal
        # is measured against (`noiserefusalbudget`), and frequencies
        # which that splits as well are refused
        if tiling.nft < nf && any(g -> baths.problem.blocks[g.block].definition isa LinearizedScattering, baths.groups)
            budget = noiserefusalbudget(backend, memorybudget)
            tiling = noisetiling(budget, nb, m, nt, nf, N, backend isa CPU, c -> length(batchchunks(backend, c)), onbins; groups)
            tiling.nft < nf && throw(ArgumentError(lazy"the noise of a pumped block correlates the bath frequencies, which must be contracted in one tile: $(nf) frequencies over one condition, on $(tiling.workers) worker, need $(tiling.whole) bytes against a budget of $(budget); use fewer frequencies or measured quadratures, or a larger memorybudget."))
        end
        tiling.nft > 0 || throw(ArgumentError(lazy"the noise contraction's smallest tile, one condition at one frequency, needs $(tiling.least) bytes against a budget of $(budget); give a larger memorybudget."))
        (; onbins, ctile, nft) = tiling
        # a device's stationary operators, analyzed once for the tiles
        tilebudget = budget
        stationary = backend isa CPU ? nothing : devicestationary(sys, nft, tilebudget)
        x0t = backend isa CPU ? x0s : ondevice(backend, reshape(sol.initialflux, length(p), N))
        dexternal, dadded, dcomm = [backendzeros(backend, Float64, m, m, N) for _ in 1:3]
        dgain = backendzeros(backend, Float64, m, ngain, N)
        # the memory's tiles one after another, the frequency tiles
        # outermost, so that the loss matrices of the blocks' groups over a
        # tile are evaluated once for every tile of conditions, and no more
        # than one tile's accumulators are live; on the host the workers
        # of the session take a tile's conditions one at a time, each
        # worker with its own reuse on the shared system and its own group
        # correction, whose work is its own
        schedule = conditionschedule(backend, N, ctile)
        nworkers = maximum(t -> length(t[2]), schedule)
        reuses = workerreuses(reuse, sys, nworkers)
        try
            for ftile in [f:min(f + nft - 1, nf) for f in 1:nft:nf]
                # the groups' matrices built once per tile of frequencies, and
                # every other worker given scratch of its own on them
                shared = isempty(baths.groups) ? nothing : groupcorrection(baths, ws[ftile], m, backend, reference)
                corrections = [c == 1 || isnothing(shared) ? shared : groupscratch(shared) for c in 1:nworkers]
                amplitude = amplitudes(ftile)
                tile! = (c, conditions) -> begin
                    sub = length(conditions) == N ? sol : sol[conditions]
                    noisetile!(view(dexternal, :, :, conditions), view(dadded, :, :, conditions), view(dcomm, :, :, conditions),
                        view(dgain, :, :, conditions), sub, sys, view(x0t, :, conditions), weightsout, baths, injection, ws, ftile,
                        amplitude, reference, stageoffsets, inputs, bins, reuses[c], corrections[c], onbins, factorization,
                        stationary, tilebudget)
                    nothing
                end
                # on the host each worker takes the conditions of the tile one
                # at a time, on its own reuse and correction (see
                # `conditionchunks`), its first its own (see `firstqueue`); a
                # device takes the tile as one adjoint
                for (tile, chunks) in schedule
                    firstqueue(tile!, backend isa CPU ? [j:j for j in tile] : [tile], length(chunks))
                end
            end
        finally
            isnothing(stationary) || releasestationary!(stationary)
        end
        copyto!(external, dexternal); copyto!(added, dadded); copyto!(commutator, dcomm); copyto!(gain, dgain)
    end
    covariance = external .+ added
    expected = copy(measurement.commutator)
    diagnostics = map(1:N) do j
        transientquantumdiagnostics(covariance[:, :, j], commutator[:, :, j], expected; rtol = commutationrtol)
    end
    return (; covariance, addedcovariance = added, commutator, expectedcommutator = expected, diagnostics, gain,
        measurement, inputs, baths, frequencies = ws, weights = dws)
end

# The schedule of the conditions of a batch: the tiles of at most
# `ctile` conditions the memory allows, taken one after another, each
# with the chunks its workers step at once, the tile split across the
# threads of the session on the host and whole on a device. The
# accumulators live at once are one tile's, whatever the threads.
function conditionschedule(backend, N::Int, ctile::Int)
    schedule = Tuple{UnitRange{Int}, Vector{UnitRange{Int}}}[]
    for j in 1:ctile:N
        first, last = j, min(j + ctile - 1, N)
        push!(schedule, (first:last, [first + ch.start - 1:first + ch.stop - 1 for ch in batchchunks(backend, last - first + 1)]))
    end
    return schedule
end

# `f(w, chunk)` for every chunk on `nw` workers: the first `nw` chunks one
# to each worker at once, then the rest from the queue, each to the
# worker free first (see `runqueue`). Every worker's reuse then builds its
# workspaces and its replay stepper in a call, whatever the scheduling,
# and a caller keeping the reuses across calls gets each of them back.
function firstqueue(f, chunks, nw::Int)
    first = min(nw, length(chunks))
    runchunks((w, ch) -> f(w, ch), chunks[1:first])
    first < length(chunks) && runqueue((w, _, ch) -> f(w, ch), chunks[first + 1:end], nw)
    return nothing
end

# The reuse of every worker of a noise or a gain: the caller's for the
# first, and for the rest the caller's children, one of their own on
# the same system, kept by the caller's across its calls so that their
# workspaces and their replay steppers are taken over as the first's
# are; a call without a reuse keeps nothing.
function workerreuses(@nospecialize(reuse), sys::TransientSystem, nworkers::Int)
    parent = isnothing(reuse) ? TransientReuse(sys, nothing, nothing, nothing, nothing) : reuse
    children = parent.children isa Vector ? filter(c -> c.system === sys, parent.children) : TransientReuse[]
    while length(children) < nworkers - 1
        push!(children, TransientReuse(sys, nothing, nothing, nothing, nothing))
    end
    parent.children = children
    return Any[parent; children[1:nworkers - 1]]
end

# The outgoing waves of a tangent of every condition of a batch along
# `currents` at `targets`, from an initial perturbation or none, measured
# in the modes of `measurement` on its window at `offset`, as `(2 nports,
# directions, conditions)` on the backend. On the host the workers of the
# session take the conditions one at a time, each its own tangent on the
# worker's reuse and its own sink; a device takes the batch at once.
function measuredtangent(sol::TransientBatchSolution, sys::TransientSystem, @nospecialize(factorization), currents, targets,
        initial, measurement::TransientQuantumPlan, offset::Int, @nospecialize(reuse))
    N, m = length(sol.problems), 2length(measurement.ports)
    ndir = currents isa TangentCurrents ? directions(currents) : size(currents, ndims(currents))
    backend = sys.backend
    tiles = conditionchunks(backend, N)
    nw = queueworkers(backend, length(tiles))
    reuses = workerreuses(reuse, sys, nw)
    response = backendzeros(backend, Float64, m, ndir, N)
    tile! = (c, conditions) -> begin
        sub = length(conditions) == N ? sol : sol[conditions]
        measured, outputsink = measurementsink(measurement, offset, ndir*length(conditions), backend)
        initialstate = isnothing(initial) || length(conditions) == N ? initial :
            map(a -> selectdim(a, ndims(a), conditions)[ntuple(_ -> Colon(), ndims(a))...], initial)
        transienttangent(sub, currents; targets, initialstate, factorization, reuse = reuses[c], outputsink, stephistory = true)
        view(response, :, :, conditions) .= reshape(measured, m, ndir, length(conditions))
        nothing
    end
    firstqueue(tile!, tiles, nw)
    return response
end

# One tile of the noise contraction: the adjoint of the conditions of
# `sub` with the measured quadratures as objectives, its columns
# contracted against the frequencies of the tile at the grid and the
# stage times through a block buffer, the stationary initial terms of
# the conditions through the adjoint's initial flux and rate, and the
# responses formed on the backend, scaled by the amplitudes of the baths
# at the tile's frequencies, and
# accumulated into the port baths' covariance `external`, the covariance
# the circuit adds, the commutator and the gain.
function noisetile!(external, added, commutator, gain, sub::TransientBatchSolution, sys::TransientSystem, x0s, weightsout,
        baths::TransientNoiseBaths, injection, ws, ftile, amplitudes, reference, stageoffsets, @nospecialize(inputs), bins,
        @nospecialize(reuse), @nospecialize(correction), onbins::Bool, @nospecialize(factorization),
        @nospecialize(stationary), budget::Integer)
    backend = KernelAbstractions.get_backend(external)
    nb, m, Nt = length(baths), size(external, 1), size(external, 3)
    wsl = ws[ftile]
    nfl = length(wsl)
    if onbins
        # the columns at every grid and stage time kept, and contracted
        # with every bin by the fast transforms along the times
        kept = backendzeros(backend, Float64, nb*m*Nt, length(sub.times), length(stageoffsets))
        sink = (k, values) -> (copyto!(view(kept, :, k, 1), vec(values)); nothing)
        stagesink = (k, i, values) -> (copyto!(view(kept, :, k, i + 1), vec(values)); nothing)
        adjoint = transientadjoint(sub, weightsout; quantity = :outgoing, targets = baths, factorization,
            reuse, sink, stagesink, stephistory = true)
        accumulator = bincontraction(kept, wsl, sub.times, sub.dt, stageoffsets, reference)
    else
        # the sums the block flushes into, which the closures below capture
        sums = backendzeros(backend, Float64, nb*m*Nt, 2nfl)
        wsb = tobackend(backend, wsl)
        # the block of columns and their quadratures, contracted when full
        block = NOISEBLOCK
        columns = backendzeros(backend, Float64, nb*m*Nt, block)
        quadratures = backendzeros(backend, Float64, block, 2nfl)
        filled = Ref(0)
        flush! = () -> begin
            filled[] == 0 && return nothing
            mul!(sums, view(columns, :, 1:filled[]), view(quadratures, 1:filled[], :), 1.0, 1.0)
            filled[] = 0
            nothing
        end
        contract! = (t, values) -> begin
            filled[] == block && flush!()
            filled[] += 1
            copyto!(view(columns, :, filled[]), vec(values))
            view(quadratures, filled[], 1:nfl) .= cos.(wsb .* t)
            view(quadratures, filled[], nfl + 1:2nfl) .= sin.(wsb .* t)
            nothing
        end
        sink = (k, values) -> contract!(sub.times[k] - reference, values)
        stagesink = (k, i, values) -> contract!(sub.times[k] + stageoffsets[i + 1] - reference, values)
        adjoint = transientadjoint(sub, weightsout; quantity = :outgoing, targets = baths, factorization,
            reuse, sink, stagesink, stephistory = true)
        flush!()
        accumulator = sums
    end
    # the stationary initial terms of every condition of the tile, a
    # device's on the device
    cotangents = (reshape(adjoint.initialflux, :, m, Nt), reshape(adjoint.initialrate, :, m, Nt),
        isnothing(adjoint.initialwaves) ? nothing : reshape(adjoint.initialwaves, size(adjoint.initialwaves, 1), size(adjoint.initialwaves, 2), m, Nt),
        isnothing(adjoint.initialstates) ? nothing : reshape(adjoint.initialstates, size(adjoint.initialstates, 1), m, Nt))
    initials = isnothing(stationary) ? stationaryinitialterms(sys, x0s, injection, wsl, first(sub.times), reference, cotangents...) :
        stationaryinitialterms(stationary, sys, x0s, injection, wsl, first(sub.times), reference, cotangents..., budget)
    acc = reshape(accumulator, nb, m, Nt, 2nfl)
    amp = tobackend(backend, amplitudes)
    split = bathsplit(baths, wsl, backend)
    portresponse = backendzeros(backend, Float64, m, 2, length(split.ports.baths), nfl)
    internalresponse = backendzeros(backend, Float64, m, 2, length(split.internal.baths), nfl)
    response = backendzeros(backend, Float64, m, 2, nb, nfl)
    flat = reshape(response, m, 2nb*nfl)
    for j in 1:Nt
        # the (objective, quadrature, bath, frequency) response of the
        # condition from the accumulator's cosine and sine halves and the
        # initial term, times the bath amplitudes
        view(response, :, 1, :, :) .= permutedims(view(acc, :, :, j, 1:nfl), (2, 1, 3))
        view(response, :, 2, :, :) .= permutedims(view(acc, :, :, j, nfl + 1:2nfl), (2, 1, 3))
        flat .+= initials isa Vector ? initials[j] : view(initials, :, :, j)
        response .*= reshape(amp, 1, 1, nb, nfl)
        accumulatenoisegain!(view(gain, :, :, j), flat, inputs, isempty(bins) ? bins : bins[ftile], wsl, baths)
        splitaccumulate!(view(external, :, :, j), view(added, :, :, j), view(commutator, :, :, j), flat,
            split, portresponse, internalresponse, isempty(baths.groups) ? nothing : correction)
    end
    return nothing
end

# the sink of a tangent that measures the outgoing waves of every column
# in the modes of a plan on its window, accumulating the `(2 nports,
# columns)` quadratures on the backend, and that accumulator
function measurementsink(measurement::TransientQuantumPlan, offset, ncolumns, backend)
    m = 2length(measurement.ports)
    nm = length(measurement.times)
    w = Array(measurement.weights)
    measured = backendzeros(backend, Float64, m, ncolumns)
    sink = (k, voltage, incident, outgoing) -> begin
        offset <= k <= offset + nm - 1 || return nothing
        kk = k - offset + 1
        for (j, port) in enumerate(measurement.rows), q in 1:2
            view(measured, 2(j - 1) + q, :) .+= w[kk, 2(j - 1) + q] .* view(outgoing, port, :)
        end
        nothing
    end
    return measured, sink
end

# the offsets from a recorded time of the three times a staged current
# holds, the grid time and the two stage times of the step from it
stagetimeoffsets(sol) = (0.0, map(c -> sol.dt*c, rulecoefficients(sol.method).c)...)

# The contraction of the columns `kept`, `(row, time, s)` at the grid
# times (`s = 1`) and at the two stage times of each step, with the
# cosine and the sine of every angular frequency of `ws`, bins `2 pi b/T`
# of the record of `nt` times at the spacing `h`, `T = nt h`, into
# `(row, 2 nf)`, the cosines first: at the times `t_k + o_s - reference`,
# the offsets `o_s` of the stages,
# `sum_k c_k exp(-i w (t_k + o_s - reference))` is the
# phase of `t_1 + o_s - reference` times the discrete Fourier transform
# of the columns at the bin, whose real part is the cosine sum and whose
# imaginary part the sine sum negated. The columns are real and the bins
# positive, so the transform is the real one, which holds the bins up to
# the Nyquist frequency.
function bincontraction(kept::Array{Float64,3}, ws, times, h, offsets, reference)
    nt = size(kept, 2)
    T = nt*h
    F = FFTW.rfft(kept, 2)
    nf = length(ws)
    out = zeros(size(kept, 1), 2nf)
    for (j, w) in enumerate(ws)
        b = round(Int, w*T/(2pi))
        for s in axes(kept, 3)
            phase = cis(-w*(times[1] + offsets[s] - reference))
            for r in axes(kept, 1)
                c = phase*F[r, b + 1, s]
                out[r, j] += real(c)
                out[r, nf + j] -= imag(c)
            end
        end
    end
    return out
end

# The same contraction of columns kept on a device: the real transform
# along the times on the device (`binrfft`), and the phases of the bins
# and the stages applied by a kernel, so nothing of the columns leaves it.
function bincontraction(kept::AbstractArray{Float64,3}, ws, times, h, offsets, reference)
    backend = KernelAbstractions.get_backend(kept)
    T = size(kept, 2)*h
    F = binrfft(kept, backend)
    bins = tobackend(backend, [round(Int, w*T/(2pi)) + 1 for w in ws])
    phases = tobackend(backend, [cis(-w*(times[1] + offsets[s] - reference)) for w in ws, s in axes(kept, 3)])
    out = backendzeros(backend, Float64, size(kept, 1), 2length(ws))
    bincontractionkernel!(backend, 64)(out, F, bins, phases; ndrange = (size(kept, 1), length(ws)))
    return out
end

# the real transform along the times of the kept columns, on their
# backend; a device's comes with its extension
binrfft(kept, backend) = throw(ArgumentError(
    "the noise's transform on the bins is not implemented for $(typeof(backend)). Load CUDA for the CUDA backend."))

# one row and bin of the contraction: the stages' transforms at the bin,
# each times its phase, summed in the order of the stages
@kernel function bincontractionkernel!(out, @Const(F), @Const(bins), @Const(phases))
    r, j = @index(Global, NTuple)
    nf = length(bins)
    c = zero(eltype(F))
    @inbounds for s in axes(F, 3)
        c += phases[j, s]*F[r, bins[j], s]
    end
    @inbounds out[r, j] = real(c)
    @inbounds out[r, nf + j] = -imag(c)
end

# the index of a plan's window in a solution's times, the plan's record
# being a contiguous window of them
function windowoffset(sol, plan::TransientQuantumPlan)
    nm = length(plan.times)
    offset = findfirst(t -> isapprox(t, first(plan.times); atol = 1e-6*sol.dt), sol.times)
    (!isnothing(offset) && offset + nm - 1 <= length(sol.times) &&
        isapprox(view(sol.times, offset:offset + nm - 1), plan.times; atol = 1e-6*sol.dt)) ||
        throw(ArgumentError("a plan's record must be a window of the recorded times of the solution."))
    return offset
end

"""
    transientgain(solution, measurement, inputs; factorization = nothing,
        reuse = nothing)

The quadrature gain from the temporal modes of `inputs` to those of
`measurement`, both [`TransientQuantumPlan`](@ref)s on windows of the
record, for a probe applied inside the input window only: each input
mode's two quadratures are the incident waves of unit `X` and unit `P`
at the input's port, evaluated at the grid and the stage times inside
the window and zero outside it, driven through [`transienttangent`](@ref)
and read in the measurement's modes. Returns
the `(2 nout, 2 nin)` matrix, with the conditions as a trailing
dimension for a [`TransientBatchSolution`](@ref). This is the causal,
pulsed gain, carrying the transients of the probe's own edges; the
`gain` of [`transientnoise`](@ref) with an input plan is the response to
the periodic Fourier mode of the window, extended over the record and
started stationary, which is what a stationary amplifier's harmonic
balance gain is. The two agree as the window grows past the circuit's
memory. `factorization` and `reuse` are the tangent's.
"""
function transientgain(sol::TransientSolution, measurement::TransientQuantumPlan, inputs::TransientQuantumPlan;
        factorization = nothing, reuse = nothing)
    # the gain runs on a batch, of which a solution is one condition
    return transientgain(batchof(sol), measurement, inputs; factorization, reuse)[:, :, 1]
end
Base.@nospecializeinfer function transientgain(sol::TransientBatchSolution, measurement::TransientQuantumPlan,
        inputs::TransientQuantumPlan; factorization = nothing, reuse = nothing)
    # compiled once whatever the options are (see transientnoise)
    @nospecialize factorization reuse
    recordedsolution(sol)
    p = first(sol.problems)
    backend = KernelAbstractions.get_backend(sol.finalflux)
    (KernelAbstractions.get_backend(measurement.weights) == backend && KernelAbstractions.get_backend(inputs.weights) == backend) ||
        throw(ArgumentError("the plans and the solution must share a backend."))
    np = length(p.portimpedances)
    # the plans' ports, read on this circuit
    measurement, inputs = planrows(measurement, p), planrows(inputs, p)
    mo, io = windowoffset(sol, measurement), windowoffset(sol, inputs)
    ni, nt = length(inputs.times), length(sol.times)
    nin = length(inputs.ports)
    # the incident wave of a unit quadrature of each input mode on its
    # window, `Re` and `-Im` of the mode's spectrum with the bin
    # amplitudes `sqrt(hbar w / T)`, brought to the grid and, with the phase
    # of each bin advanced to the stage time, to the stages of every step
    # inside the window, as the drive currents `2 a / sqrt(Z)` at its port
    T = ni*inputs.dt
    offsets = stagetimeoffsets(sol)
    currents = zeros(np, length(offsets), nt, 2nin)
    spectrum = zeros(ComplexF64, ni)
    for j in 1:nin, s in eachindex(offsets)
        fill!(spectrum, 0)
        spectrum[2:length(inputs.frequencies) + 1] .= sqrt.(reduced_planck_constant .* inputs.frequencies ./ T) .*
            view(inputs.coefficients, :, j) .* cis.(-inputs.frequencies .* offsets[s])
        wave = FFTW.fft(spectrum)
        port = inputs.rows[j]
        scale = 2/sqrt(p.portimpedances[port])
        last = s == 1 ? io + ni - 1 : min(io + ni - 1, nt - 1)
        currents[port, s, io:last, 2j - 1] .= scale .* real.(view(wave, 1:last - io + 1))
        currents[port, s, io:last, 2j] .= -scale .* imag.(view(wave, 1:last - io + 1))
    end
    # the modes measured as the tangent produces the waves
    fact = responsefactorization(sol, factorization)
    sys = transientsystem(reuse, p, sol.dt, sol.method, backend, fact)
    return Array(measuredtangent(sol, sys, factorization, currents, porttargets(p), nothing, measurement, mo, reuse))
end
