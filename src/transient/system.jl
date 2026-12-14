# The circuit in time, on the state harmonic balance solves for: the node
# fluxes in units of the reduced flux quantum, the auxiliary branch
# currents of the mutually coupled inductors, and the gauge rows of the
# floating inductive subnetworks, at one mode. The matrices are the ones
# `numericmatrices` builds and the augmentation is the one `hbnlsolve`
# folds into its linear term, so the transient adds integration in time to
# the circuit machinery and no assembly of its own. The equations are
#
#     C phi'' + G phi' + invL phi + Ic sin(phi_b) + A_mna = I(t),
#
# scaled row by row by `Lscale/phi0` as harmonic balance scales them, so
# that a junction enters as `Lscale/Lj` and the drive as `Lscale*I/phi0`.
# The scale is a property of the problem, not of a step, so that a state
# means the same thing at every step size.

const TransientWaveform = FunctionWrapper{Float64, Tuple{Float64}}

transientwaveform(w::Number) = TransientWaveform(Returns(Float64(w)))
transientwaveform(w) = TransientWaveform(w)

"""
    TransientSource(target, current)

A real instantaneous current in Amperes, a number or a callable
`current(t)` of the time in seconds. An integer `target` is a port
number: a Norton source injects the current into the port's first
(positive) terminal, and the port's termination is part of the compiled
circuit already. A string or symbol names a `CurrentSource` component,
whose constant value the waveform replaces, and which drives its current
through itself from its first terminal to its second: it draws the
current from the node at its first terminal and delivers it to the node
at its second, the opposite sense of a port source. Several sources on
one target add. Unlike a harmonic balance source the callable
returns the physical waveform, not a Fourier coefficient, and it must be
deterministic, since the tangent and the adjoint evaluate it again on the
recorded grid.
"""
struct TransientSource
    target::Union{Int,String}
    # untyped, so that sources are one type whatever their waveforms: the
    # drives bound from them step through wrappers
    current::Any
    TransientSource(target::Integer, @nospecialize(current)) = new(Int(target), current)
    TransientSource(target::Union{AbstractString,Symbol}, @nospecialize(current)) = new(String(target), current)
end

# A bound drive: the column of the injection matrix it scales, the port it
# drives (zero for a named source, whose current does not enter a port
# wave), and its waveform through a wrapper, so that a problem has one type
# whatever its waveforms are. The waveform object is kept for setup code
# that reads it.
struct TransientDrive
    portindex::Int
    current::TransientWaveform
    waveform::Any
end
TransientDrive(portindex::Integer, waveform) =
    TransientDrive(Int(portindex), transientwaveform(waveform), waveform)

"""
    BlockModulation

One modulated output of a pumped block realized in time: the output
matrix `C` over the block's states of the cosine (`quadrature = 1`) or
sine (`quadrature = 2`) filter of the harmonic `k`, whose output the
reflected wave carries multiplied by `2 cos(k wp t)` or `-2 sin(k wp t)`
and by the block's envelope.
"""
struct BlockModulation
    harmonic::Int
    quadrature::Int
    C::Matrix{Float64}
end

"""
    TransientBlock

A scattering parameter block as the transient realizes it: the real
constant scattering matrix `S` at the reference impedances `R` of its
ports, the node of the signal and the reference terminal of each port
(zero for ground), the index of the first of its port current unknowns,
and the block's path. Its ports carry the hybrid constitutive equation
of the linearized solver, `(I - S) R^(-1/2) v - (I + S) R^(1/2) i = 0`,
with `v` the port voltages and `i` the port currents entering the block
through the signal terminals, as auxiliary unknowns whose Kirchhoff
couplings enter the node equations; nothing is inverted, so a short or
an open is stamped exactly, and a scattering entry within roundoff of
one is snapped to it, so a fitted feedthrough on the unit circle
carries the exact zeros of its hybrid coefficients (see
[`snapscattering`](@ref)). A block whose matrix depends on frequency
carries its rational part as states, and a pumped block the states of
every filter of its harmonics, the unconverted output on `C` and the
converted ones modulated (see [`BlockModulation`](@ref)).
"""
struct TransientBlock
    definition::Any
    S::Matrix{Float64}
    R::Vector{Float64}
    signal::Vector{Int}
    ref::Vector{Int}
    auxbase::Int
    path::String
    # the rational part, `S(s) = S + C (s I - A)^(-1) B`, empty for a
    # constant block, and where its states begin in the states of all
    # blocks
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    zbase::Int
    # the modulated outputs of a pumped block (see
    # [`BlockModulation`](@ref)), its pump frequency and the envelope of
    # its conversion in time; empty, zero and nothing for a block which
    # does not convert
    modulations::Vector{BlockModulation}
    wp::Float64
    envelope::Any
end

# the weight of a modulated output at the time `t`: the modulation, and
# the envelope of the block's conversion
function modulationweight(b::TransientBlock, m::BlockModulation, t)
    env = isnothing(b.envelope) ? 1.0 : Float64(b.envelope(t))
    return m.quadrature == 1 ? 2env*cos(m.harmonic*b.wp*t) : -2env*sin(m.harmonic*b.wp*t)
end

"""
    TransientLine

An ideal lossless transmission line as the transient realizes it: its
characteristic impedance `Z`, its delay, and the signal and reference
node of each of its two ports (zero for ground). In time the line is the
method of characteristics: at each port the current into the line is
`v/Z - 2 q/sqrt(Z)`, a conductance `1/Z` at the line's own impedance
plus a current from the wave `q` that entered the far port a delay
earlier, and the wave leaving a port, `a = v/sqrt(Z) - q`, is kept as
the port's history for the far port to read a delay later. Nothing is
inverted and nothing resonates in the equations, since the round trips
that make the line's admittance singular in frequency are the recursion
through the history; a mismatch to the connected circuit is the shared
node. The delay must be at least one step, so that every wave a step
reads is accepted history, and the read interpolates the endpoint
history with the centered Lagrange stencil of up to six samples, a
quintic where the delay leaves three accepted samples past the query and
of lower order for a shorter delay.
"""
struct TransientLine
    Z::Float64
    delay::Float64
    signal::NTuple{2,Int}
    ref::NTuple{2,Int}
    path::String
end

"""
    FloatingBalance

The floating subnetworks of a [`TransientProblem`](@ref) which its drives
feed, judged whenever the drives are evaluated (`checkbalance`): a net
current into a subnetwork no element connects to ground has no path back.
`islands` indexes the `connected` groups of the problem's `subnetworks` and `nodes` names
their nodes; `net[k, r]` is the net injection of a unit current of drive
`k` into island `r`, a column for each island holding the drives which
feed it, two islands at most for a drive's two terminals, `constant[r]`
the net constant current into it and `magnitude[r]` the sum of the
magnitudes that net gathers, and the total may differ from zero by the
rounding of a sum of `terms` terms (`isnumericallyzero`).
"""
struct FloatingBalance
    islands::Vector{Int}
    nodes::Vector{String}
    net::SparseMatrixCSC{Float64,Int}
    constant::Vector{Float64}
    magnitude::Vector{Float64}
    terms::Int
end

"""
    TransientProblem

A compiled circuit with its matrices at one mode, its modified nodal
analysis augmentation, its bound drives and its port data, ready to be
integrated in time by [`transientsolve`](@ref). Built by
[`transientproblem`](@ref).

# Fields
- `circuit`, `matrices`: the compiled circuit and its
    [`CircuitMatrices`](@ref) at one mode, with real values.
- `Nnodal`, `Naux`: the node flux unknowns and the auxiliary branch
    currents of the mutually coupled inductors; the state has
    `Nnodal + Naux` entries.
- `Lscale`: the inductance scale of the equations, the mean inductance
    of the circuit as harmonic balance uses at zero frequency, fixed for
    the problem so that a state is independent of the step: an auxiliary
    current `i` is stored as `Lscale*i/phi0`.
- `coupledbranches`, `subnetworks`, `gaugeindices`: the branch of each
    coupled inductor the augmentation promotes, the topology of the
    circuit ([`Subnetworks`](@ref)), whose `connected` groups no element
    connects to ground and have a free flux offset, and the gauge rows
    fixing it.
- `couplednull`: the null vectors of the inductance matrix of the coupled
    inductors, the constraints `w' Rc phi = 0` of their perfect
    couplings, as the orthonormal columns of a sparse matrix over the
    coupled currents, none without a perfect coupling. The current along
    such a vector has no
    constitutive row of its own: it is the multiplier of the constraint,
    which the node equations determine.
- `inertialess`: the directions of the state that carry no inertia, one
    set of state indices per subnetwork of the capacitive graph no
    capacitor connects to ground, including every unknown no capacitor
    touches; the algebraic constraints a state must satisfy at the start
    lie along them.
- `algebraic`: the directions among them that carry no dissipation
    either, one set per subnetwork no capacitor or resistor connects to
    ground, each a union of inertialess ones; along them the equations
    constrain the flux alone, and the rate enters no equation.
- `directions`, `constraints`: the algebraic directions as the columns
    of a sparse matrix over the state, in the order of `algebraic`, and
    the constraints along them as the rows of one over the equations, the
    combinations of the equations which no rate enters.
- `injection`: the unscaled injection of a unit current of each drive
    into the node equations, one sparse column per drive, in the
    orientation of the drive.
- `drives`: the bound drives, in the order of `injection`'s columns.
- `constantcurrent`: the unscaled constant node current of the netlist's
    current sources not replaced by a drive.
- `balance`: the floating subnetworks the drives feed, whose net current
    is judged whenever the drives are evaluated, see
    [`FloatingBalance`](@ref).
- `ports`: the compiled ports in the order of their numbers, the order
    of every port axis of the transient, as of harmonic balance's.
- `portpositive`, `portnegative`, `portimpedances`, `portconductances`:
    the node of each port terminal (zero for ground), the reference
    impedance and the conductance of the termination the port owns, in
    the order of `ports`, for the port waves.
- `blocks`: the scattering parameter blocks with a realization in time,
    see [`TransientBlock`](@ref), whose port currents are auxiliary
    unknowns after the coupled inductor currents.
- `lines`: the ideal transmission lines, see [`TransientLine`](@ref),
    whose wave histories the solve keeps.
- `relations`: the current-phase relation of every junction, in the
    order of the junction rows of `RJ`, or `nothing` where every junction
    is sinusoidal.
- `C`, `G`, `L`, `lineE`: the scaled capacitance, conductance and
    augmented inverse inductance the transient steps, with the stamps of
    the blocks and the lines, and the lines' incidence, on the host.
- `RJ`, `lmolj`: the junction rows of the incidence and the
    coefficients `Lscale/Lj`, in the order of `relations`.
"""
struct TransientProblem
    circuit::CompiledCircuit
    matrices::CircuitMatrices
    Nnodal::Int
    Naux::Int
    Lscale::Float64
    coupledbranches::Vector{Int}
    couplednull::SparseMatrixCSC{Float64,Int}
    subnetworks::Subnetworks
    gaugeindices::Vector{Int}
    inertialess::Vector{Vector{Int}}
    algebraic::Vector{Vector{Int}}
    directions::SparseMatrixCSC{Float64,Int}
    constraints::SparseMatrixCSC{Float64,Int}
    injection::SparseMatrixCSC{Float64,Int}
    drives::Vector{TransientDrive}
    constantcurrent::Vector{Float64}
    balance::FloatingBalance
    ports::Vector{CompiledPort}
    portpositive::Vector{Int}
    portnegative::Vector{Int}
    portimpedances::Vector{Float64}
    portconductances::Vector{Float64}
    blocks::Vector{TransientBlock}
    lines::Vector{TransientLine}
    # the current-phase relation of every junction, in the order of the
    # nonzero entries of `matrices.Ljb`, which is the order of the junction
    # rows of `RJ` and of `lmolj`. `nothing` when every one of them is the
    # sinusoidal Josephson relation.
    relations::Union{Nothing,JunctionRelations{Matrix{Float64},Vector{Int}}}
    # the scaled matrices and the junction incidence, built once for the
    # classification and for every system of the problem
    C::SparseMatrixCSC{Float64,Int}
    G::SparseMatrixCSC{Float64,Int}
    L::SparseMatrixCSC{Float64,Int}
    lineE::SparseMatrixCSC{Float64,Int}
    RJ::SparseMatrixCSC{Float64,Int}
    lmolj::Vector{Float64}
end

Base.length(p::TransientProblem) = p.Nnodal + p.Naux

# The problem `p` with its drives or its blocks replaced and every other
# field shared, the one place which lists the fields for such a copy.
function TransientProblem(p::TransientProblem; injection = p.injection, drives = p.drives,
        constantcurrent = p.constantcurrent, balance = p.balance, blocks = p.blocks)
    return TransientProblem(p.circuit, p.matrices, p.Nnodal, p.Naux, p.Lscale, p.coupledbranches, p.couplednull,
        p.subnetworks, p.gaugeindices, p.inertialess, p.algebraic, p.directions, p.constraints,
        injection, drives, constantcurrent, balance, p.ports, p.portpositive, p.portnegative, p.portimpedances,
        p.portconductances, blocks, p.lines, p.relations, p.C, p.G, p.L, p.lineE, p.RJ, p.lmolj)
end

# a real value of a component, or an argument error naming it. The values
# of the table are already numbers, from `numericvalues`; a port impedance
# is checked here too and may not be
function transientreal(value, name)
    (value isa Number && !checkissymbolic(value)) || throw(ArgumentError(
        lazy"the component $(name) has the value $(value); the transient needs real, frequency independent values."))
    iszero(imag(value)) || throw(ArgumentError(
        lazy"the component $(name) has the complex value $(value); dissipation in time needs a real resistor, not an imaginary part."))
    v = Float64(real(value))
    (isfinite(v) || v == Inf) || throw(ArgumentError(
        lazy"the component $(name) has the nonfinite value $(value)."))
    return v
end

"""
    transientproblem(circuit, circuitdefs = Dict(); sources = ())

Compile a circuit for integration in time: the same compiler and
[`numericmatrices`](@ref) as harmonic balance, at one mode, with the
mutually coupled inductors promoted to their currents as auxiliary
unknowns and the
floating inductive subnetworks gauge fixed as [`hbnlsolve`](@ref) does.
`sources` is a tuple or vector of [`TransientSource`](@ref)s; the
netlist's constant `CurrentSource` components keep their constant values
unless a source names them. The circuit may be a typed [`Circuit`](@ref)
or a compiled circuit.

Supported are real, constant resistors, capacitors, inductors, mutual
inductors, perfect couplings `|k| = 1` included, Josephson junctions and
nonlinear inductors with a polynomial current-phase relation (see
[`PolynomialCPR`](@ref)), current sources and ports. A perfect coupling
makes the inductance matrix of its group of coupled inductors singular
to its rounding, judged at the tolerance `COUPLEDRANKRTOL`, and
constrains their fluxes (see [`LobattoIIIA`](@ref)); a start given to
[`transientstate`](@ref) must meet the constraint, and the current along
the null vector, which the fluxes leave free, is read at the start where
a node without capacitance determines it. A group of nodes which
capacitors tie to each other and none ties to ground has no inertia as
a whole: the sum of its equations holds no rate, and a start must
satisfy it. A capacitor to ground, however small, gives the group that
inertia. A system of the problem at a step, as [`transientsolve`](@ref)
builds it, refuses a group tied to the rest of the circuit and to ground
over the step more weakly than the part `STAGERESOLUTION`, the square
root of the rounding, of the elements among its nodes, since the step's
equations carry what it moves against as the difference of entries that
much larger. A DC block far larger than the capacitance behind it is
such a tie unless a resistance holds the node over the step: 1 uF into a
node of 10 fF is refused at short steps, where a block that only passes
the circuit's frequencies, or more capacitance at the node, is not.
Frequency dependent or complex
values are rejected, since they need a causal realization in time, which
a block may carry: a
[`ScatteringParameters`](@ref) block with a constant real matrix is
realized as it is, a [`RationalScattering`](@ref) block and a pumped
block fitted for time with `RationalScattering(block, npoles)` by their
states, see [`TransientBlock`](@ref), and an ideal
[`TransmissionLine`](@ref) by its delay, see [`TransientLine`](@ref).
Any other block is rejected.
"""
Base.@nospecializeinfer function transientproblem(circuit::CompilableCircuit,
        circuitdefs::AbstractDict = Dict{Symbol,Any}();
        sources = ())
    # compiled once for every kind of circuit and every waveform: the body
    # reads the compiled circuit and binds the drives through wrappers
    @nospecialize circuit sources
    psc = compile(circuit)::CompiledCircuit
    vvn = numericvalues(psc, circuitdefs)
    for k in eachindex(vvn)
        v = transientreal(vvn[k], psc.componentnames[k])
        psc.componenttypes[k] == :R || isfinite(v) || throw(ArgumentError(
            lazy"the component $(psc.componentnames[k]) has an infinite value; only a resistor may be an open."))
        vvn[k] = v
    end
    nm = numericmatrices(psc, vvn; Nmodes = 1)
    for (name, A) in (("capacitance", nm.Cnm), ("conductance", nm.Gnm),
            ("inverse inductance", nm.invLnm))
        all(isfinite, nonzeros(A)) || throw(ArgumentError(
            lazy"the $(name) matrix has a nonfinite entry."))
    end
    # every capacitance nonnegative, so that the capacitance matrix, a
    # weighted Laplacian with the capacitances to ground on its diagonal,
    # is positive semidefinite, as the time stepping needs it
    for k in eachindex(vvn)
        psc.componenttypes[k] == :C && vvn[k] < 0 && throw(ArgumentError(
            lazy"the capacitor $(psc.componentnames[k]) has the negative value $(vvn[k]); a negative capacitance has no meaning in time."))
    end

    Nnodal = psc.Nnodes - 1
    coupledbranches = nm.coupledbranches
    # the auxiliary unknowns: the coupled inductor currents, then the
    # port currents of the scattering blocks
    blocks = transientblocks(psc, Nnodal + length(coupledbranches))
    lines = transientlines(psc)
    Naux = length(coupledbranches) + sum(b -> length(b.signal), blocks; init = 0)
    # the topology, read once: the gauge fixes the flux offset of each
    # subnetwork no element connects to ground
    sn = subnetworks(psc, vvn)
    floatingcomponents = sn.connected.groups
    gaugeindices = calcdcgaugeindices(floatingcomponents, [0.0], 1)
    # the scale of the equations, which no step size enters: the package's
    # at zero frequency, the mean inductance, and for a circuit without
    # inductance the impedance scale times the impedance and mean
    # capacitance, or a picosecond
    Lscale = transientscale(psc, vvn, nm)
    C, G, L, lineE = transientlinearmatrices(nm, coupledbranches, psc.topology.Rbn, gaugeindices, blocks, lines, Lscale, Nnodal, Naux)
    inertialess, algebraic, directions, constraints =
        transientclassification(sn, G, L, Nnodal, length(coupledbranches), blocks)
    RJ, lmolj = junctionincidence(nm, Naux, Lscale)

    # the port terminals and terminations, for the port waves, in the
    # order of the ports' numbers
    ports = orderedports(psc)
    np = length(ports)
    portpositive = [p.positivenode - 1 for p in ports]
    portnegative = [p.negativenode - 1 for p in ports]
    portimpedances = [transientreal(nm.portimpedances[findfirst(==(ports[k].number), nm.portnumbers)],
        "the impedance of port $(ports[k].number)") for k in 1:np]
    all(>(0), portimpedances) || throw(ArgumentError("port reference impedances must be positive."))
    portconductances = [p.environment == 0 ? 0.0 : 1/vvn[p.environment] for p in ports]

    drives, injection, constantcurrent, balance = bindsources(psc, vvn, ports, portpositive, portnegative, Nnodal + Naux,
        floatingcomponents, sources)
    return TransientProblem(psc, nm, Nnodal, Naux, Lscale, coupledbranches, couplednull(nm.Lc),
        sn, gaugeindices, inertialess, algebraic, directions, constraints,
        injection, drives, constantcurrent, balance, ports, portpositive, portnegative, portimpedances, portconductances, blocks, lines,
        calcjunctionrelations(psc.componenttypes, psc.nodeindices,
            psc.junctioncprs, psc.topology.edge2indexdict, nm.Ljb), C, G, L, lineE, RJ, lmolj)
end

# the junction rows of the incidence, over the state with its `Naux`
# auxiliary unknowns, and the coefficients `Lscale/Lj`, in the order of
# the junctions of the matrices
function junctionincidence(nm::CircuitMatrices, Naux::Int, Lscale::Float64)
    Rbnm = hcat(nm.Rbnm, spzeros(eltype(nm.Rbnm), size(nm.Rbnm, 1), Naux))
    Ljb = nm.Ljb
    return SparseMatrixCSC{Float64,Int}(Rbnm[Ljb.nzind, :]), Float64[Lscale/Ljb.nzval[i] for i in eachindex(Ljb.nzval)]
end

# The drives of `sources` bound to a compiled circuit with `n` unknowns
# and the ports `ports` with their terminals: a unit current of each
# source as a node injection, one column per source, a port's into its
# positive terminal and a named current source's through itself from its
# first terminal to its second, the constant current of the netlist's
# current sources no source replaced, from the values `vvn`, and the
# balance of the floating subnetworks. A subnetwork of `floating`, the
# node sets no element connects to ground, has no path back for a net
# current driven into it, which would flow through its gauge row, an
# inductor of the problem's scale to ground, and set its flux by that
# scale, and harmonic balance refuses the subnetwork itself. What counts
# is the sources' total: sources whose net currents into a subnetwork
# cancel, two drives of one waveform into it and out of it say, give it
# the forcing of one source across it. A subnetwork no drive feeds has its
# constant currents judged here, beyond the rounding of their sum; one a
# drive feeds is judged with its drives whenever they are evaluated
# (`checkbalance`). Compiled once for every collection of sources, whose
# waveforms the drives wrap.
Base.@nospecializeinfer function bindsources(psc::CompiledCircuit, vvn::Vector, ports::Vector{CompiledPort}, portpositive,
        portnegative, n::Int, floating::Vector{Vector{Int}}, @nospecialize(sources))
    drives = TransientDrive[]
    rows, cols, vals = Int[], Int[], Float64[]
    replaced = Set{Int}()
    for (k, source) in enumerate(sources)
        source isa TransientSource || throw(ArgumentError("sources must contain TransientSource objects."))
        if source.target isa Int
            q = portindex(ports, source.target)
            n1, n2 = portpositive[q], portnegative[q]
            push!(drives, TransientDrive(q, source.current))
        else
            c = get(psc.componentnamedict, source.target, 0)
            (c > 0 && psc.componenttypes[c] == :I) || throw(ArgumentError(
                lazy"$(source.target) does not name a CurrentSource of the circuit."))
            push!(replaced, c)
            n1, n2 = psc.nodeindices[2, c] - 1, psc.nodeindices[1, c] - 1
            push!(drives, TransientDrive(0, source.current))
        end
        n1 > 0 && (push!(rows, n1); push!(cols, k); push!(vals, 1.0))
        n2 > 0 && (push!(rows, n2); push!(cols, k); push!(vals, -1.0))
    end
    injection = sparse(rows, cols, vals, n, length(drives))
    # the constant current into each node and the magnitudes it sums
    constantcurrent, magnitude = zeros(n), zeros(n)
    for c in psc.currentsources
        c in replaced && continue
        n1, n2 = psc.nodeindices[2, c] - 1, psc.nodeindices[1, c] - 1
        n1 > 0 && (constantcurrent[n1] += vvn[c]; magnitude[n1] += abs(vvn[c]))
        n2 > 0 && (constantcurrent[n2] -= vvn[c]; magnitude[n2] += abs(vvn[c]))
    end
    # the net injection of each drive into each subnetwork, gathered from
    # the drives' terminals, a column for each subnetwork; a drive with
    # both terminals in one subnetwork feeds it nothing
    islandof = zeros(Int, n)
    for (r, island) in enumerate(floating), i in island
        islandof[i - 1] = r
    end
    ks, rs, vs = Int[], Int[], Float64[]
    for k in axes(injection, 2), q in nzrange(injection, k)
        r = islandof[rowvals(injection)[q]]
        r > 0 && (push!(ks, k); push!(rs, r); push!(vs, nonzeros(injection)[q]))
    end
    nets = dropzeros!(sparse(ks, rs, vs, length(drives), length(floating)))
    fed = Int[]; constants = Float64[]; magnitudes = Float64[]
    for (r, island) in enumerate(floating)
        net = sum(constantcurrent[i - 1] for i in island)
        scale = sum(i -> magnitude[i - 1], island)
        if !isempty(nzrange(nets, r))
            push!(fed, r); push!(constants, net); push!(magnitudes, scale)
        else
            nodes = join(psc.nodenames[island], ", ")
            isnumericallyzero(net, scale, length(psc.currentsources)) || throw(ArgumentError(
                lazy"the constant current sources drive a net current into the nodes ($(nodes)), which no element connects to ground, so the current has no path back; connect them to ground (a resistor or a capacitor will do)."))
        end
    end
    balance = FloatingBalance(fed, [join(psc.nodenames[floating[r]], ", ") for r in fed],
        nets[:, fed], constants, magnitudes, length(psc.currentsources) + length(drives))
    return drives, injection, constantcurrent, balance
end

# the net current of the drives, at the `values` they take at `t`, and of
# the constant sources into each floating subnetwork a drive feeds,
# refused beyond the rounding of its sum; each subnetwork reads the drives
# which feed it
function checkbalance(p::TransientProblem, values::AbstractVector, t)
    b = p.balance
    drives, nets = rowvals(b.net), nonzeros(b.net)
    for r in eachindex(b.islands)
        net, scale = b.constant[r], b.magnitude[r]
        for q in nzrange(b.net, r)
            x = nets[q]*values[drives[q]]
            net += x
            scale += abs(x)
        end
        isnumericallyzero(net, scale, b.terms) || throw(ArgumentError(
            lazy"the sources drive a net current of $(net) A into the nodes ($(b.nodes[r])) at t = $(t) s, which no element connects to ground, so the current has no path back; balance the sources, or connect the nodes to ground (a resistor or a capacitor will do)."))
    end
    return nothing
end

# the index of the port numbered `number` among `ports`, the row of its
# trace
function portindex(ports::Vector{CompiledPort}, number)
    number isa Integer || throw(ArgumentError(lazy"a port is named by its number, not $(number)."))
    q = findfirst(port -> port.number == number, ports)
    isnothing(q) && throw(ArgumentError(lazy"there is no port $(number)."))
    return q
end

# the ideal lines of a compiled circuit, in compiled order
function transientlines(psc::CompiledCircuit)
    lines = TransientLine[]
    for cb in psc.scatteringblocks
        cb.definition isa LinearizedScattering && continue
        provider = cb.definition.provider
        provider isa TransmissionLineProvider || continue
        (isfinite(provider.Z0) && provider.Z0 > 0 && isfinite(provider.delay) && provider.delay >= 0) || throw(ArgumentError(
            lazy"the transmission line at $(cb.path) needs a finite positive impedance and a finite delay."))
        provider.delay > 0 || throw(ArgumentError(
            lazy"the transmission line at $(cb.path) has no length; write it as a through block, ScatteringParameters([0 1; 1 0]; zref)."))
        push!(lines, TransientLine(provider.Z0, provider.delay, (cb.signalnodes[1] - 1, cb.signalnodes[2] - 1),
            (cb.refnodes[1] - 1, cb.refnodes[2] - 1), cb.path))
    end
    return lines
end


"""
    snapscattering(S::AbstractMatrix)

The real scattering matrix `S` with every entry within `1e-12` of a
perfect open, short or isolation snapped to the exact `1`, `-1` or `0`,
which is how a block realized in time stamps it. The hybrid
coefficients `I - S` and `I + S` of a port whose feedthrough reaches
the unit circle then hold exact zeros where the algebra has them, so
the endpoint's rate system sees a zero row rather than the roundoff
residue of one, which its balancing would otherwise scale up into an
equation whose inverted singular value multiplies the residual by the
reciprocal of machine epsilon at every step. The snap moves an entry
by less than `1e-12`, far below any scattering the data resolves.
"""
function snapscattering(S::AbstractMatrix)
    snap = x -> abs(x) < 1e-12 ? zero(x) :
        abs(x - 1) < 1e-12 ? one(x) :
        abs(x + 1) < 1e-12 ? -one(x) : x
    return snap.(Matrix{Float64}(real.(S)))
end

# the blocks of a compiled circuit the transient realizes, in compiled
# order, their port currents laid out from `offset`
function transientblocks(psc::CompiledCircuit, offset::Int)
    blocks = TransientBlock[]
    zbase = 0
    for cb in psc.scatteringblocks
        def = cb.definition
        if def isa LinearizedScattering
            # a pumped block fitted for time: the states of every filter
            # in one realization, the unconverted output on the constant
            # rows, and the converted outputs modulated, its pump phase
            # folded into them
            realizedintime(def) || throw(ArgumentError(
                lazy"the pumped scattering block at $(cb.path) has no realization in time; fit it with RationalScattering(block, npoles)."))
            n = def.nports
            As, Bs = Matrix{Float64}[], Matrix{Float64}[]
            modulations = BlockModulation[]
            p0 = def.providers[1]
            push!(As, p0.A); push!(Bs, p0.B)
            outputs = Tuple{Int,Int,Matrix{Float64}}[]
            for (j, k) in enumerate(def.harmonics)
                j == 1 && continue
                p = def.providers[j]
                for (q, part) in enumerate((p.cosine, p.sine))
                    push!(As, part.A); push!(Bs, part.B)
                    push!(outputs, (k, q, part.C))
                end
            end
            nz = sum(size(A, 1) for A in As)
            A = zeros(nz, nz)
            B = zeros(nz, n)
            z = 0
            for (Ab, Bb) in zip(As, Bs)
                m = size(Ab, 1)
                A[z + 1:z + m, z + 1:z + m] .= Ab
                B[z + 1:z + m, :] .= Bb
                z += m
            end
            C = zeros(n, nz)
            C[:, 1:size(p0.A, 1)] .= p0.C
            z = size(p0.A, 1)
            for (k, q, Cpart) in outputs
                m = size(Cpart, 2)
                Cm = zeros(n, nz)
                Cm[:, z + 1:z + m] .= Cpart
                push!(modulations, BlockModulation(k, q, Cm))
                z += m
            end
            # the pump phase turns each harmonic's two outputs into each
            # other, `exp(i k phase) (G_c + i G_s)`, as harmonic balance
            # turns the harmonic (see readharmonics!)
            if !iszero(def.phase)
                for j in 1:2:length(modulations)
                    mc, ms = modulations[j], modulations[j + 1]
                    c, s = cos(mc.harmonic*def.phase), sin(mc.harmonic*def.phase)
                    modulations[j] = BlockModulation(mc.harmonic, 1, c .* mc.C .- s .* ms.C)
                    modulations[j + 1] = BlockModulation(ms.harmonic, 2, s .* mc.C .+ c .* ms.C)
                end
            end
            push!(blocks, TransientBlock(def, snapscattering(p0.D), Float64.(def.zref), cb.signalnodes .- 1, cb.refnodes .- 1,
                offset, cb.path, A, B, C, zbase, modulations, def.wp, def.envelope))
            zbase += nz
            offset += n
            continue
        end
        provider = def.provider
        provider isa TransmissionLineProvider && continue
        if provider isa RationalScatteringProvider
            push!(blocks, TransientBlock(def, snapscattering(provider.D), Float64.(def.zref), cb.signalnodes .- 1, cb.refnodes .- 1,
                offset, cb.path, copy(provider.A), copy(provider.B), copy(provider.C), zbase, BlockModulation[], 0.0, nothing))
            zbase += size(provider.A, 1)
        else
            provider isa ConstantMatrixProvider || throw(ArgumentError(
                lazy"the scattering block at $(cb.path) depends on frequency without a realization in time; give it as RationalScattering or as a TransmissionLine."))
            S = provider.A
            all(x -> isreal(x) && isfinite(x), S) || throw(ArgumentError(
                lazy"the scattering block at $(cb.path) has a complex or nonfinite matrix; a block realized in time is real."))
            push!(blocks, TransientBlock(def, snapscattering(S), Float64.(def.zref), cb.signalnodes .- 1, cb.refnodes .- 1,
                offset, cb.path, zeros(0, 0), zeros(0, def.nports), zeros(def.nports, 0), zbase, BlockModulation[], 0.0, nothing))
        end
        offset += def.nports
    end
    return blocks
end

# the number of states of the rational blocks of a problem
blockstates(p::TransientProblem) = sum(b -> size(b.A, 1), p.blocks; init = 0)

# the inductance scale of a problem: the mean inductance of the circuit,
# or without one `Z0^2 * Cmean`, or `Z0 * 1 ps`
function transientscale(psc::CompiledCircuit, vvn::Vector, nm::CircuitMatrices)
    Lscale = real(calcsolverscale((0.0,), psc.componenttypes, vvn, nm.portimpedances, nm.Lmean))
    isfinite(Lscale) && Lscale > 0 && any(t -> t in (:L, :Lj), psc.componenttypes) && return Lscale
    Z0 = real(calcsolverscale((1.0,), psc.componenttypes, vvn, nm.portimpedances, 1.0))
    caps = Float64[vvn[k] for k in eachindex(psc.componenttypes) if psc.componenttypes[k] == :C && vvn[k] > 0]
    return isempty(caps) ? Z0*1e-12 : Z0^2*exp(sum(log, caps)/length(caps))
end

# the rank tolerance of the rate system, relative to its largest
# singular value, and the part of its orthonormal null vectors below
# which an entry is roundoff, which the classification and the rate
# constraints read the null vectors at, as the rate system formed them
const RATESYSTEMRTOL = 1e-8
# the entries of the algebraic directions and constraints, of unit size,
# and of the products formed from them, below which they are negligible
const ALGEBRAICDROPTOL = 1e-14
# The part of a node's diagonal entry in the stage matrix of a step that
# must remain once the nodes eliminated before it move with it, for the
# matrix to resolve the node (see `checkstage`): half the digits. The
# entries of the matrix and the products with them are rounded per unit
# of the node's whole entry, so that what remains carries the rounding
# `eps/STAGERESOLUTION`, the other half.
const STAGERESOLUTION = sqrt(eps(Float64))
# The rank tolerance of a group of coupled inductors, relative to the
# largest row sum of its inductance matrix on the unit diagonal scale,
# `U = D Lc D` with `D = diag(|Lc_ii|^(-1/2))`. A perfect coupling is
# singular in exact arithmetic only: each entry `K sqrt(|L1 L2|)` and its
# balancing carry about four roundings, so the matrix formed is `U + E`
# with `|E| <= 4 eps |U|`, whose smallest singular value is then at most
# `||E|| <= 4 eps max_i sum_j |U_ij|` whatever the size of the group, and
# the decomposition that reads it adds a few roundings of that norm more.
# Sixteen roundings keep a margin of two over both; a coupling closer to
# one than that, `1 - k` below about `7e-15`, is a leakage inductance
# below the rounding of the inductances themselves, and is perfect.
const COUPLEDRANKRTOL = 16*eps(Float64)

# The null vectors of the inductance matrix `Lc` of the coupled inductors,
# the flux constraints of the perfect couplings, as the orthonormal
# columns of a sparse matrix over the coupled currents, each within one
# group of inductors coupled to each other (a connected component of
# `Lc`), none when every group is regular. Each group is judged on its
# unit diagonal scale `U` at the tolerance `rtol` times its largest row
# sum (see `COUPLEDRANKRTOL`): a group whose diagonal dominates its rows
# by more than that is regular by Gershgorin's theorem, with no
# factorization; a small group, of at most `maxdense` inductors, is
# decomposed densely; a larger one by inverse subspace iteration with the
# sparse LU of `U + tol I`, shifted so that an exactly singular group
# factorizes, which converges on the null space at the ratio of the
# tolerance to the next singular value, and whose Ritz values below the
# tolerance are its null vectors.
function couplednull(Lc::SparseMatrixCSC; rtol::Real = COUPLEDRANKRTOL, maxdense::Integer = 64,
        iterations::Integer = 4)
    nc = size(Lc, 1)
    dominant(Lc, rtol) && return spzeros(Float64, nc, 0)
    wr, wc, wv = Int[], Int[], Float64[]
    nnull = 0
    for (g, _) in blockcomponents(Lc)
        isempty(g) && continue
        d = [1/sqrt(abs(real(Lc[i, i]))) for i in g]
        U = Diagonal(d)*real.(Lc[g, g])*Diagonal(d)
        rowsum = vec(sum(abs, U; dims = 2))
        tol = rtol*maximum(rowsum)
        # Gershgorin: every eigenvalue of the symmetric `U` lies within
        # `sum_{j != i} |U_ij|` of a diagonal entry of magnitude one
        margin = minimum(2 .- rowsum)
        margin > tol && continue
        W = if length(g) <= maxdense
            e = eigen(Symmetric(Matrix(U)))
            e.vectors[:, abs.(e.values) .<= tol]
        else
            nullsubspace(U, tol, iterations)
        end
        size(W, 2) == 0 && continue
        # back to the inductors' scale, `Lc (D W) = D^-1 U W = 0`, and
        # orthonormal there
        W = Matrix(qr(Diagonal(d)*W).Q)[:, 1:size(W, 2)]
        for j in axes(W, 2), (i, c) in enumerate(g)
            iszero(W[i, j]) || (push!(wr, c); push!(wc, nnull + j); push!(wv, W[i, j]))
        end
        nnull += size(W, 2)
    end
    return sparse(wr, wc, wv, nc, nnull)
end

# Whether every group of the symmetric `Lc` is regular by the test
# `couplednull` makes of each, Gershgorin's on the unit diagonal scale,
# taken over the whole matrix at once: each row's sum dominated by its
# diagonal by more than `rtol` times the largest row sum of any group.
# One pass over the entries, so that the check of a sweep's refill costs
# no more than the refill where no coupling is near perfect.
function dominant(Lc::SparseMatrixCSC, rtol::Real)
    n = size(Lc, 1)
    d = [1/sqrt(abs(real(Lc[i, i]))) for i in 1:n]
    rowsum = zeros(n)
    for j in 1:n, q in nzrange(Lc, j)
        i = rowvals(Lc)[q]
        rowsum[i] += abs(d[i]*real(nonzeros(Lc)[q])*d[j])
    end
    largest = maximum(rowsum; init = 0.0)
    return all(r -> 2 - r > rtol*largest, rowsum)
end

# The null space of the symmetric `U` at the tolerance `tol` by inverse
# subspace iteration with the LU of `U + tol I`: a block of two columns,
# doubled while every Ritz value of the block is below the tolerance, so
# that the block holds one direction more than the null space. The start
# is deterministic, so that a problem is the same at every build.
function nullsubspace(U::SparseMatrixCSC, tol::Real, iterations::Integer)
    n = size(U, 1)
    F = lu(U + tol*I)
    p = 2
    while true
        p = min(p, n)
        X = Matrix(qr([cospi(0.618*i*j + 0.25*j) for i in 1:n, j in 1:p]).Q)[:, 1:p]
        for _ in 1:iterations
            X = Matrix(qr(F \ X).Q)[:, 1:p]
        end
        e = eigen(Symmetric(transpose(X)*(U*X)))
        small = abs.(e.values) .<= tol
        (count(small) < p || p == n) && return X*e.vectors[:, small]
        p *= 2
    end
end

# The directions of the state without inertia, and among them those the
# equations constrain instead of driving. The capacitance matrix is the
# Laplacian of the capacitive graph, so its left null space is spanned by
# the indicators of the subnetworks no capacitor connects to ground: a
# node without a capacitor is such a subnetwork of one node, and so is
# every auxiliary current. Along each of them the equations are
# algebraic, `z' (G v + L x + J(x)) = z' b(t)`, and nothing integrates
# them; a state must satisfy them at the start, and the solver checks
# that it does. Which of them determine a rate and which constrain the
# flux is read off the rate system of those equations: with `Z0` the
# indicators of the capacitor free node subnetworks and `Ea` the block
# current rows, the equations along `Q = [Z0'; Ea']` are linear in the
# rates `alpha` along `Z0` and the block currents `u` through
# `K = [Z0' G Z0  Z0' L Ea; Ea' G Z0  Ea' L Ea]`, the conductances of
# the resistors and the lines and the blocks' hybrid rows, which relate
# a port's current to the rate across it or, where `I + S` is singular,
# constrain the rates. A right null vector of `K` is a flux direction no
# equation's rate determines, an algebraic direction the rule projects;
# the left null vector with it is the combination of the equations, the
# node rows and the block rows, that constrains it, in which the block
# currents cancel; and the rest of `K` determines the other rates and
# the currents, which the endpoint reads. So an open block port adds
# no conductance and leaves a junction's node algebraic, a short or a
# through joins the nodes it ties, and a resistive port grounds one, as
# the equations say rather than as a graph of the ports would guess. A
# coupled inductor current is an algebraic direction of its own, its row
# constraining the flux. Returns the inertialess subnetworks, the
# supports of the algebraic directions, the directions as the columns of
# a sparse matrix, and the constraints as its rows over every equation.
# The rate system is decomposed at the tolerance `rtol`, which its null
# vectors are read at.
function transientclassification(sn::Subnetworks, G::SparseMatrixCSC, L::SparseMatrixCSC,
        Nnodal::Int, Naux::Int, blocks = TransientBlock[]; rtol = RATESYSTEMRTOL)
    n = size(G, 1)
    (; islands, Z0, auxrows, rs) = circuitratesystem(sn, G, L, blocks; rtol)
    inertialess = copy(islands)
    for k in 1:Naux
        push!(inertialess, [Nnodal + k])
    end
    for b in blocks, q in eachindex(b.signal)
        push!(inertialess, [b.auxbase + q])
    end
    k0 = length(islands)
    # The algebraic directions are the null vectors without a current: a
    # null vector with one, a through's current between two nodes with
    # capacitance, is a current the differential equations determine, of
    # no concern to the projection; a null vector with both a flux and a
    # current part would be a flux direction tied to an undetermined
    # current, which the circuit does not support. A block of the rate
    # system has null vectors of its own (see ratesystem), so its
    # directions are formed within it.
    # the null vectors are orthonormal, so a part below `rtol` is roundoff
    vr, vc, vv = Int[], Int[], Float64[]
    d = 0
    for b in rs.blocks
        size(b.rightnull, 2) == 0 && continue
        flux, current = findall(<=(k0), b.cols), findall(>(k0), b.cols)
        Nalpha = b.rightnull[flux, :]
        cu = isempty(current) ? Matrix(1.0I, size(Nalpha, 2), size(Nalpha, 2)) :
            nullspace(b.rightnull[current, :]; atol = rtol)
        V = orthonormalcolumns(Nalpha*cu)
        rank(Nalpha; atol = rtol) == size(V, 2) || throw(ArgumentError(
            "a flux direction without capacitance is tied to a scattering block's port current that no equation determines; the circuit is singular in time."))
        for j in axes(V, 2), (i, c) in enumerate(b.cols[flux])
            push!(vr, c); push!(vc, d + j); push!(vv, V[i, j])
        end
        d += size(V, 2)
    end
    Valpha = sparse(vr, vc, vv, k0, d)
    directions = Z0*Valpha
    # the constraints are the combinations of the equations without any
    # rate: the block currents cancel in every left null vector and the
    # rates along the islands too, and the combinations without the rate
    # of any other node are kept, as many as the directions. The left
    # null vectors over every equation, one row each, a node row taking
    # its island's coefficient; those whose leaks reach no node in common
    # are combined apart
    rowst = nullcombinations(rs, islands, auxrows, n)
    leak = sparse(transpose(rowst))*G
    leakt = sparse(transpose(leak))
    atol = Float64(rtol*max(norm(G, Inf), floatmin(Float64)))::Float64
    cr, cc, cv = Int[], Int[], Float64[]
    f = 0
    at = zeros(Int, n)
    for (R, C) in blockcomponents(leak)
        isempty(R) && continue
        cl = isempty(C) ? Matrix(1.0I, length(R), length(R)) : nullspace(densesub!(at, leakt, C, R); atol)
        # the group's constraints on the nodes its combinations span
        span = sort!(unique!([rowvals(rowst)[q] for r in R for q in nzrange(rowst, r)]))
        D = densesub!(at, rowst, span, R)*cl
        for j in axes(D, 2), i in axes(D, 1)
            iszero(D[i, j]) && continue
            push!(cr, span[i]); push!(cc, f + j); push!(cv, D[i, j])
        end
        f += size(cl, 2)
    end
    constraints = sparse(cc, cr, cv, f, n)
    size(constraints, 1) == d || throw(ArgumentError(
        "a scattering block ties the rate of a node with capacitance to a constraint on a node without one; that coupling is not supported in time."))
    algebraic = [Int[] for _ in 1:d]
    for j in 1:d, q in nzrange(Valpha, j)
        abs(nonzeros(Valpha)[q]) > rtol && append!(algebraic[j], islands[rowvals(Valpha)[q]])
    end
    foreach(sort!, algebraic)
    # the coupled inductor currents, each its own direction
    coupled = sparse(Nnodal .+ (1:Naux), 1:Naux, ones(Naux), n, Naux)
    directions = hcat(directions, coupled)
    constraints = vcat(constraints, sparse(transpose(coupled)))
    append!(algebraic, [[Nnodal + k] for k in 1:Naux])
    order = sortperm(algebraic; by = z -> (first(z), length(z)))
    return inertialess, algebraic[order], directions[:, order], constraints[order, :]
end

# The rate system of the equations without capacitance (see
# `ratesystem` and `transientclassification`): the capacitor free
# islands, their indicators `Z0`, the rows of the blocks' port equations
# `auxrows`, and the system of the islands' rates and the blocks' port
# currents in the islands' summed rows and the blocks' rows, decomposed at
# the tolerance `rtol`.
function circuitratesystem(sn::Subnetworks, G::SparseMatrixCSC,
        L::SparseMatrixCSC, blocks; rtol = RATESYSTEMRTOL)
    n = size(G, 1)
    islands = stategroups(sn.capacitive)
    Z0 = sparse(foldl(append!, islands; init = Int[]), [c for (c, z) in enumerate(islands) for _ in z],
        ones(sum(length, islands; init = 0)), n, length(islands))
    auxrows = [b.auxbase + q for b in blocks for q in eachindex(b.signal)]
    Ea = sparse(auxrows, 1:length(auxrows), ones(length(auxrows)), n, length(auxrows))
    return (; islands, Z0, auxrows, rs = ratesystem(G, L, Z0, Ea; rtol))
end

# The left null vectors of the rate system `rs` of `circuitratesystem` as
# combinations of the `n` equations, a column each, a node row taking its
# island's coefficient.
function nullcombinations(rs, islands, auxrows, n)
    k0 = length(islands)
    lr, lc, lv = Int[], Int[], Float64[]
    e = 0
    for b in rs.blocks, j in axes(b.leftnull, 2)
        e += 1
        for (i, r) in enumerate(b.rows)
            x = b.leftnull[i, j]
            for node in (r <= k0 ? islands[r] : (auxrows[r - k0],))
                push!(lr, e); push!(lc, node); push!(lv, x)
            end
        end
    end
    return sparse(lc, lr, lv, n, e)
end

# A block of the rate system, its rows and its columns, which no other
# block shares, and its right and left null vectors as orthonormal columns
struct RateBlock
    rows::Vector{Int}
    cols::Vector{Int}
    rightnull::Matrix{Float64}
    leftnull::Matrix{Float64}
end

# A block of the rate system too large to decompose densely, factorized by
# the sparse QR factorization of its balanced matrix, which sets last the
# columns whose remaining norm falls below the rank tolerance and so
# reveals the block's rank as the singular values reveal a small block's:
# its rows and columns, the factorization's `Q`, its rank and the leading
# triangle of its `R`, its row and column permutations, `Q R` being the
# balanced block permuted, the balancing of the block's rows and columns,
# and the null vectors of the balanced block as orthonormal columns, which
# the minimum norm solution leaves out
struct RateFactor
    rows::Vector{Int}
    cols::Vector{Int}
    Q::SparseArrays.SPQR.QRSparseQ{Float64,Int}
    rank::Int
    R11::SparseMatrixCSC{Float64,Int}
    prow::Vector{Int}
    pcol::Vector{Int}
    dr::Vector{Float64}
    dc::Vector{Float64}
    null::Matrix{Float64}
end

# The pseudoinverse of a rate system on its range, from its rows to its
# columns: the small blocks' as one sparse matrix, and the factorized
# blocks' applied through their factorizations (see ratesolve!)
struct RatePseudoinverse
    dense::SparseMatrixCSC{Float64,Int}
    factors::Vector{RateFactor}
end

# The rate system along the capacitor free islands `Z0` and the block
# current rows `Ea`, balanced by its columns' and rows' magnitudes and
# decomposed: its rank to a relative tolerance, the right and left null
# vectors of the unbalanced system as orthonormal columns, and its
# pseudoinverse on the range, which reads the rates and the currents at
# an endpoint and leaves the null directions alone. The balancing keeps
# a conductance small in the equations' scale from being taken for zero
# next to a block's rows, while an exact dependence, a through's two
# rows, stays one. The islands and the block rows couple only through
# the nodes they share, so the system falls into blocks which share no
# row or column, the connected components of its pattern; each is
# decomposed alone, its singular values held against the largest of them
# all, which is the decomposition of the whole system, and its
# pseudoinverse and null vectors are its own. A block of more than
# `maxdense` rows or columns, a cascade of blocks through nodes without
# capacitance say, is factorized by sparse QR instead (see RateFactor),
# whose cost grows with its pattern rather than as the cube of its size,
# at the same tolerance, the largest singular value bounded there by the
# norms of its balanced matrix. The rows `hidden`, over the state and
# acting on the rates, are appended below the system's own: the hidden
# constraints `w' Rc v = 0` of the perfect couplings, which no row of an
# island or a current holds (see `ConstraintProjection`); the system is
# then rectangular, and its pseudoinverse maps its rows to its columns.
# The rows `extra`, over the equations, are combinations of them which
# hold the index three constraints of the perfect couplings, appended to
# the system's own before the hidden ones.
# Returns the blocks, the pseudoinverse and the number of rows.
function ratesystem(G::SparseMatrixCSC, L::SparseMatrixCSC, Z0::SparseMatrixCSC, Ea::SparseMatrixCSC;
        rtol = RATESYSTEMRTOL, maxdense::Integer = 64, hidden::SparseMatrixCSC = spzeros(0, size(G, 1)),
        extra::SparseMatrixCSC = spzeros(0, size(G, 1)))
    Q = vcat(sparse(transpose(hcat(Z0, Ea))), extra)
    own = dropzeros!(hcat(SparseMatrixCSC{Float64,Int}(Q*G*Z0), SparseMatrixCSC{Float64,Int}(Q*L*Ea)))
    K = size(hidden, 1) > 0 ? dropzeros!(vcat(own, hcat(hidden*Z0, spzeros(size(hidden, 1), size(Ea, 2))))) : own
    m, nk = size(K)
    # the columns balanced by the system's own rows: a hidden row, of unit
    # size on the rates, would otherwise set the scale of a rate column
    # whose conductance is small in the equations' scale, and hide it
    m0 = m - size(hidden, 1)
    dc = ones(nk)
    for j in 1:nk
        r = nzrange(K, j)
        x = maximum((abs(nonzeros(K)[q]) for q in r if rowvals(K)[q] <= m0); init = 0.0)
        x > 0 || (x = maximum(abs, view(nonzeros(K), r); init = 0.0))
        x > 0 && (dc[j] = 1/x)
    end
    # The rate columns a hidden row weighs share one scale, the largest
    # of their own rows' entries, per set of them the hidden rows join: a
    # hidden row holds a relation between rates, which a scale of each
    # column apart would distort, and the rate of a direction with no row
    # of its own, a node no capacitor or resistor touches, would vanish
    # beside a rate scaled up by a small conductance.
    if size(hidden, 1) > 0
        Kh = sparse(transpose(K[m0 + 1:end, 1:size(Z0, 2)]))
        for (cols, _) in blockcomponents(Kh)
            isempty(cols) && continue
            x = maximum((abs(nonzeros(K)[q]) for j in cols for q in nzrange(K, j) if rowvals(K)[q] <= m0); init = 0.0)
            x > 0 && (dc[cols] .= 1/x)
        end
    end
    Kc = K*Diagonal(dc)
    rmax = zeros(m)
    for (i, x) in zip(rowvals(Kc), nonzeros(Kc))
        rmax[i] = max(rmax[i], abs(x))
    end
    dr = [x > 0 ? 1/x : 1.0 for x in rmax]
    Kb = Diagonal(dr)*Kc
    parts = blockcomponents(Kb)
    large = ((R, C),) -> max(length(R), length(C)) > maxdense
    at = zeros(Int, m)
    F = [isempty(R) || isempty(C) || large((R, C)) ? nothing : svd(densesub!(at, Kb, R, C); full = true) for (R, C) in parts]
    smax = maximum((first(f.S) for f in F if !isnothing(f)); init = 0.0)
    for (R, C) in Iterators.filter(large, parts)
        B = Kb[R, C]
        smax = max(smax, sqrt(opnorm(B, 1)*opnorm(B, Inf)))
    end
    tol = rtol*smax
    blocks, factors = RateBlock[], RateFactor[]
    pr, pc, pv = Int[], Int[], Float64[]
    for ((R, C), f) in zip(parts, F)
        if large((R, C))
            q = qr(Kb[R, C]; tol)
            r = rank(q)
            R11 = q.R[1:r, 1:r]
            prow, pcol = q.prow, q.pcol
            # the null vectors: each dependent column a unit step, the
            # independent ones solved for through the triangle
            X = Matrix(q.R[1:r, r + 1:end])
            ldiv!(UpperTriangular(R11), X)
            N = zeros(length(C), length(C) - r)
            N[pcol, :] = vcat(-X, Matrix(1.0I, length(C) - r, length(C) - r))
            Lb = zeros(length(R), length(R) - r)
            Lb[prow, :] = q.Q*vcat(zeros(r, length(R) - r), Matrix(1.0I, length(R) - r, length(R) - r))
            push!(blocks, RateBlock(R, C, orthonormalcolumns(dc[C] .* N), orthonormalcolumns(dr[R] .* Lb)))
            push!(factors, RateFactor(R, C, q.Q, r, R11, prow, pcol, dr[R], dc[C], orthonormalcolumns(N)))
        elseif isnothing(f)
            # a row or a column without an entry, its own null vector
            push!(blocks, RateBlock(R, C, Matrix(1.0I, length(C), length(C)), Matrix(1.0I, length(R), length(R))))
        else
            r = count(s -> s > tol, f.S)
            pinv = (dc[C] .* f.V[:, 1:r])*Diagonal(1 ./ f.S[1:r])*transpose(f.U[:, 1:r] .* dr[R])
            for (jj, row) in enumerate(R), (ii, col) in enumerate(C)
                push!(pr, col); push!(pc, row); push!(pv, pinv[ii, jj])
            end
            push!(blocks, RateBlock(R, C, orthonormalcolumns(dc[C] .* f.V[:, r + 1:end]),
                orthonormalcolumns(dr[R] .* f.U[:, r + 1:end])))
        end
    end
    return (; blocks, pinv = RatePseudoinverse(sparse(pr, pc, pv, nk, m), factors), m)
end

# `theta = P g`, or with `transposed` `theta = P' g`, for the
# pseudoinverse `P` of a rate system, over the columns of `g`: the small
# blocks through their sparse matrix and each factorized block through its
# factorization, with `work` the buffers of `ratework`
function ratesolve!(theta, P::RatePseudoinverse, g, work; transposed::Bool = false)
    transposed ? mul!(theta, transpose(P.dense), g) : mul!(theta, P.dense, g)
    for (f, w) in zip(P.factors, work)
        transposed ? factorsolvetranspose!(theta, f, g, w) : factorsolve!(theta, f, g, w)
    end
    return theta
end

# the buffers of the factorized blocks' solves over `m` columns: for each
# block a column over its rows, a column over its columns, and the
# coefficients along its null vectors
ratework(P::RatePseudoinverse, m::Integer) =
    [(zeros(length(f.rows), m), zeros(length(f.cols), m), zeros(size(f.null, 2), m)) for f in P.factors]

# The minimum norm solution through a factorized block,
# `theta[cols] = dc .* (B^+ (dr .* g[rows]))` for its balanced matrix `B`:
# the right hand side along `Q'`, the triangle solved for the independent
# columns, the dependent ones zero, and the null vectors taken out
function factorsolve!(theta, f::RateFactor, g, (b, x, c))
    r = f.rank
    for (k, i) in enumerate(f.prow), j in axes(g, 2)
        b[k, j] = f.dr[i]*g[f.rows[i], j]
    end
    lmul!(adjoint(f.Q), b)
    ldiv!(UpperTriangular(f.R11), view(b, 1:r, :))
    fill!(x, 0)
    for q in 1:r, j in axes(g, 2)
        x[f.pcol[q], j] = b[q, j]
    end
    mul!(c, transpose(f.null), x)
    mul!(x, f.null, c, -1.0, 1.0)
    for (k, col) in enumerate(f.cols), j in axes(g, 2)
        theta[col, j] = f.dc[k]*x[k, j]
    end
    return theta
end

# Its transpose, `theta[rows] = dr .* (B^+' (dc .* g[cols]))`: the right
# hand side with the null vectors taken out, the transposed triangle solved
# along the independent columns, and the solution along `Q`
function factorsolvetranspose!(theta, f::RateFactor, g, (b, x, c))
    r = f.rank
    for (k, col) in enumerate(f.cols), j in axes(g, 2)
        x[k, j] = f.dc[k]*g[col, j]
    end
    mul!(c, transpose(f.null), x)
    mul!(x, f.null, c, -1.0, 1.0)
    fill!(b, 0)
    for q in 1:r, j in axes(g, 2)
        b[q, j] = x[f.pcol[q], j]
    end
    ldiv!(transpose(UpperTriangular(f.R11)), view(b, 1:r, :))
    lmul!(f.Q, b)
    for (k, i) in enumerate(f.prow), j in axes(g, 2)
        theta[f.rows[i], j] = f.dr[i]*b[k, j]
    end
    return theta
end

# The dense submatrix of `A` on the rows `R` and the columns `C`, read from
# the entries of its columns through `at`, a vector over its rows which
# holds zeros and is left so: work in proportion to the entries read,
# whatever the size of `A`.
function densesub!(at::Vector{Int}, A::SparseMatrixCSC, R, C)
    for (i, r) in enumerate(R)
        at[r] = i
    end
    B = zeros(length(R), length(C))
    for (j, c) in enumerate(C), q in nzrange(A, c)
        i = at[rowvals(A)[q]]
        i > 0 && (B[i, j] = nonzeros(A)[q])
    end
    for r in R
        at[r] = 0
    end
    return B
end

# The connected components of the pattern of `A`, its rows and its
# columns joined by its entries: blocks which share no row or column,
# each as its sorted rows and columns, in the order of their first
# column, and a row without an entry a block of its own after them.
function blockcomponents(A::SparseMatrixCSC)
    m, n = size(A)
    At = sparse(transpose(A))
    rowblock, colblock = falses(m), falses(n)
    blocks = Tuple{Vector{Int},Vector{Int}}[]
    queue = Int[]
    for j0 in 1:n
        colblock[j0] && continue
        rows, cols = Int[], Int[]
        colblock[j0] = true
        push!(queue, j0)
        while !isempty(queue)
            j = pop!(queue)
            push!(cols, j)
            for q in nzrange(A, j)
                i = rowvals(A)[q]
                rowblock[i] && continue
                rowblock[i] = true
                push!(rows, i)
                for p in nzrange(At, i)
                    k = rowvals(At)[p]
                    colblock[k] && continue
                    colblock[k] = true
                    push!(queue, k)
                end
            end
        end
        push!(blocks, (sort!(rows), sort!(cols)))
    end
    for i in 1:m
        rowblock[i] || push!(blocks, ([i], Int[]))
    end
    return blocks
end

# an orthonormal basis of the span of the columns of `M`
function orthonormalcolumns(M::AbstractMatrix; rtol = 1e-10)
    size(M, 2) == 0 && return zeros(size(M, 1), 0)
    F = svd(M)
    r = count(s -> s > rtol*max(F.S[1], floatmin(Float64)), F.S)
    return F.U[:, 1:r]
end

# Refuses a step whose stage matrix does not resolve a group of nodes:
# one the elements tie to each other more strongly, by `1/rtol`, than
# anything holds the group as a whole over the step `h`, its capacitance,
# conductance and stiffness to ground and to the rest of the circuit. The
# equations of such a group hold what it moves against as the difference
# of entries that large, of which their rounding leaves less than the part
# `eps/rtol`, or nothing, or the wrong sign, and a step follows the
# rounding. `alpha` and `beta` weigh the capacitance and the conductance
# in the real part of the stage matrix, `alpha C + beta G + L`, as the
# step holds it, its junctions taken at their inductance. The pivot of a
# node in the matrix's `L D L'` factorization is what the node keeps with
# the nodes before it floating and those after it held (see
# `keptparts`), so a group tied to the rest more weakly than the part `r`
# of its own ties yields a pivot of no more than that part, whatever the
# order. A node whose flux or voltage the row of an auxiliary current
# reads is held by that row, and is left out as held, as is one at a port
# which the states of its block answer over the step, as `response`, the
# blocks' matrix at the stage frequency (see `rationalmatrix`), has it; an
# ideal open, whose row holds its current alone at zero, holds nothing,
# whatever states its block is written with. A subnetwork
# no element connects to ground is not such a group: its common flux is
# the gauge's, so one of its nodes is left out as the reference of the
# others, the one of the smallest diagonal entry. Were it inside such a group, every node across
# the group's ties would have a larger entry than it, so those nodes
# would form such a group too, the reference outside them: the verdict
# depends on the elements, not on the names of the nodes. The part it
# needs is half the digits, `STAGERESOLUTION`, since the step's
# recurrence carries the rounding over many steps.
function checkstage(p::TransientProblem, h::Real, alpha::Real, beta::Real,
        response::SparseMatrixCSC; rtol::Float64 = STAGERESOLUTION)
    nn = p.Nnodal
    nn == 0 && return nothing
    held = falses(nn)
    for A in (p.G, p.L), i in 1:nn, q in nzrange(A, i)
        rowvals(A)[q] > nn && !iszero(nonzeros(A)[q]) && (held[i] = true)
    end
    for b in p.blocks, (q, r) in enumerate(b.auxbase .+ eachindex(b.signal))
        # the states' reflection at the port, above its rounding
        abs(response[r, r]) > ALGEBRAICDROPTOL*sqrt(b.R[q]) || continue
        for i in (b.signal[q], b.ref[q])
            i > 0 && (held[i] = true)
        end
    end
    nodal = 1:nn
    RJ = p.RJ[:, nodal]
    M = alpha .* p.C[nodal, nodal] .+ beta .* p.G[nodal, nodal] .+ p.L[nodal, nodal] .+
        sparse(transpose(RJ))*(Diagonal(abs.(p.lmolj))*RJ)
    # without the gauge's unit rows
    for i in p.gaugeindices
        M[i, i] -= 1
    end
    d = diag(M)
    for z in stategroups(p.subnetworks.connected)
        held[z[argmin(view(d, z))]] = true
    end
    free = findall(!, held)
    kept = keptparts(M[free, free])
    for (k, i) in enumerate(free)
        kept[k] > rtol && continue
        throw(ArgumentError(
            lazy"the elements tie the node $(p.circuit.nodenames[i + 1]) to the nodes around it so much more strongly than anything holds the group over a step of $(h) s that the step's matrix keeps only the part $(max(kept[k], 0.0)) of what holds it, below the $(rtol) the equations resolve in time; make the strong capacitors smaller (a DC block need only pass the frequencies of the circuit), give the group more capacitance, conductance or inductance to ground or remove the weak elements, join the nodes the strong ones tie, or change the step."))
    end
    return nothing
end

"""
    TransientState

The state a transient starts from or ends at, in the solver's units: the
scaled node fluxes `flux/phi0` with the auxiliary currents of the coupled
inductors and the scattering blocks appended in the problem's fixed units
`Lscale*i/phi0`, their rates, the history of the wave leaving each port
of each transmission line in sqrt(W), two per line in compiled order, as
the columns of `waves` at the spacing `wavesdt` ending at the start, or a
single column the lines carry unchanged before the start, and the states
of the rational blocks. Built by [`transientstate`](@ref), from the
physical node fluxes and voltages of a problem or from the end of a
solution, and given to [`transientsolve`](@ref) as `initialstate`, which
takes nothing else, since a bare pair of arrays does not say which units
it is in. A state does not depend on the step: a history recorded at one
step is read at another through the same interpolation the lines read
their history with.
"""
struct TransientState
    # host vectors of `Float64`, to which the constructor converts the
    # vectors it is given, a device's among them: the one form the step
    # drivers take, so that they compile once whatever form a state is
    # given in
    flux::Vector{Float64}
    rate::Vector{Float64}
    waves::Matrix{Float64}
    wavesdt::Float64
    blockstates::Vector{Float64}
end

Base.:(==)(a::TransientState, b::TransientState) = a.flux == b.flux && a.rate == b.rate && a.waves == b.waves &&
    a.wavesdt == b.wavesdt && a.blockstates == b.blockstates

"""
    transientstate(problem; flux = zeros(...), voltage = zeros(...),
        linecurrents = zeros(...))
    transientstate(solution)

The initial state of a transient, a [`TransientState`](@ref), from the
node fluxes in Weber and the node voltages in Volts, in the compiled node
order without ground: the scaled fluxes `flux/phi0`, augmented with the
auxiliary currents the coupled inductors' constitutive equations imply
and normalized into the gauge of the floating subnetworks, and the scaled
flux rates `voltage/phi0` with the auxiliary rates the same equations
imply. A perfect coupling, `|k| = 1`, leaves the current along each null
vector of its inductance matrix free of those equations: it is zero here,
and [`transientsolve`](@ref) reads it at the start from the node
equations, with the drive at the start; the voltages of the coupled
nodes meet the coupling's constraint differentiated, which the check
holds them to. The default is the zero state. [`transientsolve`](@ref) checks
that a state satisfies the algebraic equations of the circuit at the
start; it does not project one that does not. With transmission lines
the waves leaving the ports of each line come from the port voltages and
`linecurrents`, the direct current into the first port of each line,
zero by default; before the start the lines carry those waves unchanged.

From a solution, the state at its end, to start another solve from: its
final fluxes and rates, the waves leaving each line port over the delay
window before the end, which is what the lines read after the start, so
a continuation is the uninterrupted solve to the solver's tolerance at
the same step and to the interpolation of the history at another, and
the final states of the rational blocks, which every solve of the
package's rule keeps whatever it records. The rate along a direction
with neither capacitance nor conductance, which no equation reads, is
the exception: the first step after a start or a continuation takes it
second order, having no last step to read, and the steps after it third
order (see [`LobattoIIIA`](@ref)). A replay from a checkpoint retraces
the steps exactly.
"""
function transientstate(p::TransientProblem; flux = zeros(p.Nnodal), voltage = zeros(p.Nnodal),
        linecurrents = zeros(length(p.lines)))
    length(flux) == p.Nnodal && length(voltage) == p.Nnodal || throw(DimensionMismatch(
        lazy"the circuit has $(p.Nnodal) nodes without ground; give one flux and one voltage per node."))
    all(isfinite, flux) && all(isfinite, voltage) || throw(ArgumentError("the initial state must be finite."))
    x = vcat(Float64.(flux) ./ phi0, zeros(p.Naux))
    v = vcat(Float64.(voltage) ./ phi0, zeros(p.Naux))
    # the gauge and the auxiliary currents, as hbnlsolve normalizes an
    # initial guess; the constitutive rows are algebraic, so the auxiliary
    # rates follow the node rates the same way
    xc = complex(x)
    mnagaugenormalize!(xc, p.subnetworks.connected.groups, [0.0], 1)
    mnainitialauxind!(xc, p.coupledbranches, p.matrices.Lc,
        p.circuit.topology.Rbn, 1, p.Nnodal, p.Lscale; null = p.couplednull)
    vc = complex(v)
    mnagaugenormalize!(vc, p.subnetworks.connected.groups, [0.0], 1)
    mnainitialauxind!(vc, p.coupledbranches, p.matrices.Lc,
        p.circuit.topology.Rbn, 1, p.Nnodal, p.Lscale; null = p.couplednull)
    xr = real.(xc)
    # the port currents of the blocks from their constitutive rows at the
    # port voltages, where the rows determine them
    for b in p.blocks
        vE = [(b.signal[q] > 0 ? voltage[b.signal[q]] : 0.0) - (b.ref[q] > 0 ? voltage[b.ref[q]] : 0.0) for q in eachindex(b.signal)]
        Cb = (I + b.S) .* transpose(sqrt.(b.R))
        rank(Cb) == size(Cb, 1) || continue
        Bb = (I - b.S) .* transpose(1 ./ sqrt.(b.R))
        xr[b.auxbase + 1:b.auxbase + length(b.signal)] .= Cb \ (p.Lscale .* (Bb*vE) ./ phi0)
    end
    # the states of the rational blocks at rest under the port voltages,
    # `z = -A^(-1) B a` with the incident waves `a` of the direct current
    # solution of each block's own equations at zero frequency
    zs = zeros(blockstates(p))
    for b in p.blocks
        nz = size(b.A, 1)
        nz == 0 && continue
        vE = [(b.signal[q] > 0 ? voltage[b.signal[q]] : 0.0) - (b.ref[q] > 0 ? voltage[b.ref[q]] : 0.0) for q in eachindex(b.signal)]
        S0 = b.S .- b.C*(b.A \ b.B)
        Cb = (I + S0) .* transpose(sqrt.(b.R))
        rank(Cb) == size(Cb, 1) || continue
        i0 = Cb \ (((I - S0) .* transpose(1 ./ sqrt.(b.R)))*vE)
        a0 = (vE ./ sqrt.(b.R) .+ sqrt.(b.R) .* i0) ./ 2
        zs[b.zbase + 1:b.zbase + nz] .= -(b.A \ (b.B*a0))
        xr[b.auxbase + 1:b.auxbase + length(b.signal)] .= p.Lscale .* i0 ./ phi0
    end
    length(linecurrents) == length(p.lines) || throw(DimensionMismatch(lazy"give one direct current per transmission line ($(length(p.lines)))."))
    waves = zeros(2length(p.lines))
    for (l, line) in enumerate(p.lines)
        vp = [(line.signal[q] > 0 ? voltage[line.signal[q]] : 0.0) - (line.ref[q] > 0 ? voltage[line.ref[q]] : 0.0) for q in 1:2]
        waves[2l - 1] = (vp[1]/sqrt(line.Z) + sqrt(line.Z)*linecurrents[l])/2
        waves[2l] = (vp[2]/sqrt(line.Z) - sqrt(line.Z)*linecurrents[l])/2
    end
    return TransientState(xr, real.(vc), reshape(waves, :, 1), 0.0, zs)
end

# The drive of a harmonic balance solution in time, one source for each
# of its sources: at a nonzero mode of the frequency `f` the current
# `2 real(current*cis(f t))`, and at the zero mode the current itself.
# Both solvers drive a port into its positive terminal.
function orbitsources(nonlinear::NonlinearHB)
    w = collect(Float64, nonlinear.w)
    return map(nonlinear.sources) do s
        all(iszero, s.mode) && return TransientSource(s.port, real(s.current))
        current, f = s.current, sum(s.mode .* w)
        return TransientSource(s.port, t -> 2real(current*cis(f*t)))
    end
end

# The problem with the conversion of every pumped block always on: the
# periodic device harmonic balance and the pole analysis describe, which
# the envelope of a block gates only for a record that starts it.
function alwayson(p::TransientProblem)
    all(b -> isnothing(b.envelope), p.blocks) && return p
    blocks = [TransientBlock(b.definition, b.S, b.R, b.signal, b.ref, b.auxbase, b.path, b.A, b.B, b.C, b.zbase,
        b.modulations, b.wp, nothing) for b in p.blocks]
    return TransientProblem(p; blocks)
end

# The state of a transient on a harmonic balance orbit at time zero, the
# origin of its phases: the node fluxes and voltages of the orbit's
# Fourier series, with the direct voltage the solution holds apart, the
# port currents of the blocks as the solution determined them with the
# whole circuit, the states of each block's filters in the steady state
# of every mode, under the incident waves the port voltages and currents
# make, and the history of the wave leaving each line port,
# `(v + Z i)/(2 sqrt(Z))` from the port's voltage and the current into the
# line the solution determined, over the prehistory a solve at the step
# `dt` reads, at that step. A pumped block's filters are driven by its
# incident waves alone, its modulations acting on their outputs, so the
# states of every mode are formed as an unpumped block's are.
function orbitstate(p::TransientProblem, nonlinear::NonlinearHB; dt::Union{Nothing,Real} = nothing)
    isempty(p.lines) || !isnothing(dt) || throw(ArgumentError(
        "a transient on a harmonic balance orbit through a transmission line starts from the line's history, sampled at the step: give dt."))
    modes = nonlinear.modes
    F = reshape(initialguess(nonlinear.nodeflux), length(modes), :)
    size(F, 2) == p.Nnodal || throw(DimensionMismatch(
        "the harmonic balance solution is of a circuit with another number of nodes."))
    w = collect(Float64, nonlinear.w)
    f = [sum(mode .* w) for mode in modes]
    # the real signal: the zero mode once, every other mode twice its
    # real part
    c = [all(iszero, mode) ? 1.0 : 2.0 for mode in modes]
    dc = isnothing(nonlinear.dcnodevoltage) ? zeros(p.Nnodal) : real.(initialguess(nonlinear.dcnodevoltage))
    flux = phi0 .* vec(sum(real.(c .* F); dims = 1))
    voltage = dc .+ phi0 .* vec(sum(real.(c .* (im .* f) .* F); dims = 1))
    state = transientstate(p; flux, voltage)
    x, v, zs = copy(state.flux), copy(state.rate), copy(state.blockstates)
    modevoltage(k) = all(iszero, modes[k]) ? complex(dc) : phi0 .* (im*f[k]) .* F[k, :]
    block = Dict(cb.path => j for (j, cb) in enumerate(p.circuit.scatteringblocks))
    for b in p.blocks
        n, nz = length(b.signal), size(b.A, 1)
        currents = nonlinear.blockcurrents[block[b.path]]
        current, rate, states = zeros(n), zeros(n), zeros(nz)
        for k in eachindex(modes)
            V = modevoltage(k)
            vk = [(b.signal[q] > 0 ? V[b.signal[q]] : zero(eltype(V))) - (b.ref[q] > 0 ? V[b.ref[q]] : zero(eltype(V))) for q in 1:n]
            ik = currents[k, :]
            all(iszero, vk) && all(iszero, ik) && continue
            current .+= real.(c[k] .* ik)
            rate .+= real.(c[k] .* (im*f[k]) .* ik)
            ak = (vk ./ sqrt.(b.R) .+ sqrt.(b.R) .* ik) ./ 2
            nz > 0 && (states .+= real.(c[k] .* ((im*f[k]*I - b.A) \ (b.B*ak))))
        end
        x[b.auxbase + 1:b.auxbase + n] .= p.Lscale .* current ./ phi0
        v[b.auxbase + 1:b.auxbase + n] .= p.Lscale .* rate ./ phi0
        zs[b.zbase + 1:b.zbase + nz] .= states
    end
    isempty(p.lines) && return TransientState(x, v, state.waves, state.wavesdt, zs)
    # the columns end at zero, as a solve's history ends at its start
    npre = lineprehistory(p, dt)
    times = -(npre - 1:-1:0) .* dt
    waves = zeros(2length(p.lines), npre)
    for k in eachindex(modes)
        V = modevoltage(k)
        weight = all(iszero, modes[k]) ? 1.0 : 2.0
        for (l, line) in enumerate(p.lines), e in 1:2
            vk = (line.signal[e] > 0 ? V[line.signal[e]] : zero(eltype(V))) - (line.ref[e] > 0 ? V[line.ref[e]] : zero(eltype(V)))
            ak = (vk + line.Z*nonlinear.blockcurrents[block[line.path]][k, e])/(2sqrt(line.Z))
            iszero(ak) || (view(waves, 2(l - 1) + e, :) .+= weight .* real.(cis.(f[k] .* times) .* ak))
        end
    end
    return TransientState(x, v, waves, Float64(dt), zs)
end

# the initial states of the rational blocks of a state, zero when the
# state has none
initialblockstates(state::TransientState, p::TransientProblem) = isempty(state.blockstates) ? zeros(blockstates(p)) : Float64.(collect(state.blockstates))

# The history of the waves leaving the line ports before the start, the
# `npre` columns at the step `h` a solve reads, from a state: a single
# column carried unchanged, a history at the same step as it is, its
# earliest column repeated before it begins, and a history at another
# step read at the columns' times through the same stencil the lines
# read their history with. Zero for a circuit without lines. Linear in
# the waves, so a perturbation of a state's waves maps the same way.
initialwaves(state::TransientState, p::TransientProblem, h, npre::Int) = initialwaves(state.waves, state.wavesdt, p, h, npre)
function initialwaves(w::AbstractMatrix, wavesdt, p::TransientProblem, h, npre::Int)
    nl = 2length(p.lines)
    out = zeros(nl, npre)
    (nl == 0 || isempty(w)) && return out
    size(w, 1) == nl || throw(DimensionMismatch(lazy"the state needs $(nl) line waves; use transientstate."))
    historyreads((c, k, weight) -> (view(out, :, c) .+= weight .* view(w, :, k)), size(w, 2), wavesdt, h, npre)
    return out
end

# the transpose of `initialwaves`: the cotangent of the `nh` columns at
# the spacing `wavesdt` a state carries from that of the `npre` columns
# at the step `h` a solve reads, `(port, column)`
function initialwavescotangent(abar::AbstractMatrix, nh::Int, wavesdt, h, npre::Int)
    out = zeros(size(abar, 1), nh)
    (size(abar, 1) == 0 || nh == 0) && return out
    historyreads((c, k, weight) -> (view(out, :, k) .+= weight .* view(abar, :, c)), nh, wavesdt, h, npre)
    return out
end

# The reads `initialwaves` is made of: `read(c, k, weight)` for each
# column `k` of the `nh` a state carries at the spacing `wavesdt` that
# column `c` of the `npre` at the step `h` takes with `weight`.
function historyreads(read, nh::Int, wavesdt, h, npre::Int)
    if nh == 1 || wavesdt <= 0
        for c in 1:npre
            read(c, nh, 1.0)
        end
    elseif wavesdt == h
        for c in 1:npre
            read(c, max(nh - (npre - c), 1), 1.0)
        end
    else
        weights = zeros(6)
        tpre = -(nh - 1)*wavesdt
        for c in 1:npre
            first, nst = linestencil!(weights, -(npre - c)*h, tpre, wavesdt, nh)
            for k in 1:nst
                read(c, first + k, weights[k])
            end
        end
    end
    return nothing
end

# the current each line port forces into its node from the far port's
# wave a delay earlier, `2 q / sqrt(Z)` in Amperes, for the waves `q`
# arriving at the ports
lineforcing(p::TransientProblem, q) = [2q[k]/sqrt(p.lines[(k + 1) ÷ 2].Z) for k in eachindex(q)]

# The waves arriving at the line ports at the start of a solve from a
# state's own history at its own step: the far
# port's wave a delay earlier, read with the same stencil the lines read
# theirs with at the endpoint of a step, through the column before the
# last (`last = 1`; `last = 0` reads through the last), and the far
# port's single wave for a constant history.
# The check of the algebraic equations reads these, so a state is judged
# against the history it carries; the interpolation which resamples that
# history onto another step is an error of the continuation and not an
# inconsistency of the state. `shift` moves each stencil that many
# samples into the past, where the history holds them, for the estimate
# of the read's own error (see `stateforcing`).
initialarrivals(state::TransientState, p::TransientProblem; shift::Int = 0, last::Int = 1) =
    initialarrivals(state.waves, state.wavesdt, p; shift, last)
function initialarrivals(w::AbstractMatrix, wavesdt, p::TransientProblem; shift::Int = 0, last::Int = 1)
    nl = 2length(p.lines)
    q = zeros(nl)
    (nl == 0 || isempty(w)) && return q
    arrivalreads((row, far, k, weight) -> (q[row] += weight*w[far, k]), size(w, 2), wavesdt, p; shift, last)
    return q
end

# The reads `initialarrivals` is made of: `read(row, far, k, weight)` for
# each column `k` of the `nh` a state carries at the spacing `wavesdt`
# that the arrival at port `row` takes of the far port's waves with
# `weight`.
function arrivalreads(read, nh::Int, wavesdt, p::TransientProblem; shift::Int = 0, last::Int = 1)
    if nh == 1 || wavesdt <= 0
        for row in 1:2length(p.lines)
            read(row, isodd(row) ? row + 1 : row - 1, nh, 1.0)
        end
        return nothing
    end
    weights = zeros(6)
    tpre = -(nh - 1)*wavesdt
    for (l, line) in enumerate(p.lines), e in 1:2
        row = 2(l - 1) + e
        far = isodd(row) ? row + 1 : row - 1
        first, nst = linestencil!(weights, -line.delay, tpre, wavesdt, nh - last; shift)
        for k in 1:nst
            read(row, far, first + k, weights[k])
        end
    end
    return nothing
end

# the currents the lines force at the start from the waves `w` a state
# carries at the spacing `wavesdt`, as the start reads them, linear in
# the waves, so the tangent maps a perturbation of them the same way
startlineforcing(w::AbstractMatrix, wavesdt, p::TransientProblem) = lineforcing(p, initialarrivals(w, wavesdt, p))

# the transpose of `startlineforcing`: the cotangent of the `nh` columns
# at the spacing `wavesdt` a state carries from that of the currents the
# lines force at the start, `(port, column)`
function startlineforcingcotangent(fbar::AbstractVector, nh::Int, wavesdt, p::TransientProblem)
    out = zeros(length(fbar), nh)
    (isempty(fbar) || nh == 0) && return out
    qbar = lineforcing(p, fbar)
    arrivalreads((row, far, k, weight) -> (out[far, k] += weight*qbar[row]), nh, wavesdt, p)
    return out
end

# The currents the lines force at the start of a solve from a state's own
# history, `2 q / sqrt(Z)` of the arriving waves, as the stepper read them
# at the endpoint of a step, which the check of a start reads, and the
# estimate of the error of the read: its difference from the read through
# the last column, of an order as high or higher, and that read's
# difference from the read on the stencil of the same width a sample
# earlier, which is of its own order. A state a solve left at its step
# meets the read exactly; a history sampled at the step, as a harmonic
# balance orbit's is, is consistent with the state within the estimate.
function stateforcing(state::TransientState, p::TransientProblem)
    forced = startlineforcing(state.waves, state.wavesdt, p)
    full = lineforcing(p, initialarrivals(state, p; last = 0))
    shifted = lineforcing(p, initialarrivals(state, p; last = 0, shift = 1))
    return forced, abs.(forced .- full) .+ abs.(full .- shifted)
end
