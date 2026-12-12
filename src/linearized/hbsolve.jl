
# The result types of the harmonic balance solves, and the entry point
# `hbsolve` which runs the nonlinear pump solve and the linearized signal
# sweep in sequence.

"""
    NonlinearHB(w, frequencies, nodeflux, Rbnm, Ljb, Lb, Ljbm, Nmodes,
        Nbranches, nodes, ports, modes, S, solverinfo, operatingpoint,
        dcnodevoltage, sources, blockcurrents, circuit, equationhashes)

The solution of the nonlinear harmonic balance problem returned by
[`hbnlsolve`](@ref).

# Fields
- `w`: the tuple of pump angular frequencies in radians per second, one
    per non-commensurate pump.
- `frequencies`: the [`Frequencies`](@ref) describing the retained pump
    harmonics and intermodulation products.
- `nodeflux`: the node fluxes at each retained mode. With
    `keyedarrays = true` an `Nmodes` by `Nnodes - 1` keyed array with axes
    `:outputmode` and `:node`; otherwise a vector of length
    `Nmodes*(Nnodes - 1)` with the mode index varying fastest.
- `Rbnm`: the incidence matrix between the branch and node bases, with
    each entry repeated `Nmodes` times.
- `Ljb`: sparse vector of the Josephson junction inductances by branch.
- `Lb`: sparse vector of the linear inductances by branch.
- `Ljbm`: `Ljb` with each entry repeated `Nmodes` times.
- `Nmodes`: the number of retained modes.
- `Nbranches`: the number of branches in the circuit graph.
- `nodes`: the node names, ground (`"0"`) first.
- `ports`: the port numbers.
- `modes`: the retained modes as tuples of harmonic indices; `(1,)` is
    the pump of a single pump solve, `(1,0)` the first of two pumps.
- `S`: the scattering matrix at the pump frequencies, relating the inputs
    and outputs at each combination of port and mode. `S[i,j]` is the
    output wave of the solution at the port mode `i` divided by the
    incident wave at the driven port mode `j`, so a column is the column
    of the scattering matrix only when its port mode is the only one a
    source drives; with sources at several port modes, as commensurate
    pumps are given (see [`hbsolve`](@ref)), each column holds the
    response to all of them, and the columns of undriven port modes are
    zero. Its zero frequency entries are identically zero: the waves are
    in units of `sqrt(photons/second)`, whose normalization `1/sqrt(|w|)`
    (see [`portwavescale`](@ref)) has no limit at zero, so there is no
    direct current wave to report. The direct current operating point is
    in `dcnodevoltage`.
- `solverinfo`: diagnostics of the solution process; see
    [`SolverInfo`](@ref).
- `operatingpoint`: the converged operating point with the exact real
    Jacobian there, when the solver was called with
    `returnoperatingpoint = true`; otherwise `nothing`. See
    [`HBOperatingPoint`](@ref).
- `dcnodevoltage`: the average voltage of each non-ground node in volts,
    keyed by node name like `nodeflux`, when the analysis has a zero
    frequency mode; otherwise `nothing`. This is distinct from the zero
    mode of `nodeflux`, which is the static flux setting the inductor
    currents and junction phases. A vector of zeros is an answer (a node
    shorted to ground sits at zero volts, and so does every node of a
    circuit into which no direct current is injected) and differs from
    `nothing`.
- `sources`: the drive of the solution, the sources as named tuples
    `(mode, port, current)` with a complex current: at a nonzero mode the
    current in time is `2 real(current*cis(f*t))`, `f` the mode's
    frequency, and at the zero mode the current itself.
- `blockcurrents`: the port currents of the scattering blocks in
    amperes, entering each block at its signal terminals, as the solve
    determined them with the whole circuit: one matrix per block of the
    compiled circuit, in its order (a [`TransmissionLine`](@ref) is
    one), indexed `[mode, port]` with the modes of `modes`; in time they
    are the series `nodeflux` is.
- `circuit`, `equationhashes`: the [`CompiledCircuit`](@ref) the
    solution is of, and the content hashes of the data of its equations
    it holds by reference as the solve found them
    ([`EquationHashes`](@ref)), which [`hblinsolve`](@ref) and
    [`hbstability`](@ref) hold a circuit linearized about the solution to,
    record by record in the circuit's order, so that the same circuit
    with its components listed in another order is refused (see
    [`checkoperatingpoint`](@ref)).
"""
struct NonlinearHB
    w
    frequencies
    nodeflux
    Rbnm
    Ljb
    Lb
    Ljbm
    Nmodes
    Nbranches
    nodes
    ports
    modes
    S
    solverinfo
    operatingpoint
    dcnodevoltage
    sources
    blockcurrents
    circuit
    equationhashes
end

"""
    EquationHashes(relations, blocks)

The content hashes of the data of the equations of a compiled circuit
which its objects hold by reference, so that a caller can change it in
place, as [`equationhashes`](@ref) forms them: `relations`, of the
current-phase relations, each with the table index of its junction, in
the order of the junctions; and `blocks`, one a scattering block in the
circuit's order, of its terminals and its definition but for its
noise, its scattering data, reference impedances and zero frequency model
among them (see [`contenthash`](@ref)). A [`NonlinearHB`](@ref) holds the
hashes of the circuit as the solve found it, and
[`checkoperatingpoint`](@ref) compares them with a circuit's.
"""
struct EquationHashes
    relations::UInt
    blocks::Vector{UInt}
end

"""
    checkoperatingpoint(nonlinear, psc::CompiledCircuit)

Refuse `nonlinear` as the operating point of the circuit `psc` unless it
is a [`NonlinearHB`](@ref) solved for the equations of `psc`: the same
compiled circuit, or one with the same components of the same kinds
between the same nodes, couplings, ports and scattering block terminals,
listed in the same order, so that the same circuit with its components
listed in another order is refused; and, whichever it is, the same
current-phase relations and scattering blocks as the solve found them,
which are compared by the content hashes it stored
([`EquationHashes`](@ref)), so that one changed in place since is refused
too. The component values are not compared: a circuit linearized at other
values than its operating point's holds the pump fixed while they move,
which the sensitivities at a fixed operating point are the derivatives
of. Nor are the temperatures, which an analysis takes from the circuit it
is given: a component's, a port termination's, and a block's noise,
which a block is compared without.
"""
function checkoperatingpoint(nonlinear, psc::CompiledCircuit)
    nonlinear isa NonlinearHB || throw(ArgumentError(
        "nonlinear must be the NonlinearHB solution hbnlsolve returns."))
    what = equationsdifference(nonlinear.circuit::CompiledCircuit,
        nonlinear.equationhashes::EquationHashes, psc)
    isnothing(what) || throw(ArgumentError(lazy"the operating point `nonlinear` belongs to another circuit: $(what). Solve this circuit's operating point with `hbnlsolve`, or analyze the circuit it was solved for."))
    return nothing
end

# what other circuit than `b` the compiled circuit `a` is, whose relations
# and blocks the solve found with the hashes `hashes`, or `nothing` when
# the two have the same equations, each record compared in its order; the
# structure of a compiled circuit is compared only when the two are not
# one object
function equationsdifference(a::CompiledCircuit, hashes::EquationHashes,
        b::CompiledCircuit)
    a === b || structurehash(a) == structurehash(b) ||
        return "one with other components, kinds of component, nodes, mutual couplings, ports or scattering block terminals, or with its components listed in another order"
    now = equationhashes(b)
    hashes.relations == now.relations ||
        return "one with other current-phase relations, or this one before they were changed"
    for k in eachindex(hashes.blocks, now.blocks)
        hashes.blocks[k] == now.blocks[k] ||
            return "one whose scattering block $(b.scatteringblocks[k].path) holds other data, or this one before that block was changed"
    end
    return nothing
end

# The hash of the structure of the equations of `c`, its records in their
# order: the node count, each table entry's kind and nodes, the couplings
# by the entries they couple, each port's number, nodes, termination and
# entry, and each scattering block's terminals.
function structurehash(c::CompiledCircuit)
    h = hash(c.Nnodes)
    for t in c.componenttypes
        h = hash(t, h)
    end
    h = contenthash(c.nodeindices, h)
    for k in c.couplings
        h = hash(k, h)
    end
    for p in c.ports
        h = hash((p.number, p.positivenode, p.negativenode, p.environment,
            p.component), h)
    end
    for b in c.scatteringblocks
        h = contenthash(b.refnodes, contenthash(b.signalnodes, h))
    end
    return h
end

"""
    equationhashes(c::CompiledCircuit)

The [`EquationHashes`](@ref) of `c`, formed from its data where it is,
without a copy.
"""
function equationhashes(c::CompiledCircuit)
    relations = UInt(0)
    if !isempty(c.junctioncprs)
        for k in c.junctions
            cpr = get(c.junctioncprs, k, nothing)
            isnothing(cpr) || (relations = contenthash(cpr, hash(k, relations)))
        end
    end
    blocks = UInt[]
    for b in c.scatteringblocks
        h = contenthash(b.refnodes, contenthash(b.signalnodes, UInt(0)))
        d = b.definition
        T = typeof(d)
        # the kind of the definition, whose type names the kind of noise
        h = hash(Base.typename(T), h)
        for f in fieldnames(T)
            f === :noise || (h = contenthash(getfield(d, f), h))
        end
        push!(blocks, h)
    end
    return EquationHashes(relations, blocks)
end

"""
    contenthash(x, h::UInt)

A hash of the data `x` mixed into `h`, read where it is: a symbol, a
string, a type or a plain bits value, a number among them, by `hash`; an
array of numbers by every entry (`hash` of an array reads only some); an
array of other things, or a structure, by its type and its entries or
fields. A callable is the object it is, with the values of the variables
it captures that can be bound anew (a `Core.Box`): what it computes from
its other captures or from global state cannot be read, so a callable is
the same only as the same object over the same bindings. Past `depth`
levels an object is hashed as `hash` hashes it. Two data with the same
content have the same hash in one session; ones which differ, almost
surely not.
"""
function contenthash(@nospecialize(x), h::UInt, depth::Int = 16)
    if x isa Union{Symbol,AbstractString,Type} || isbits(x) || depth == 0
        return hash(x, h)
    elseif x isa AbstractArray{<:Number}
        return numbershash(x, hash(size(x), h))
    elseif x isa Function
        h = hash(objectid(x), h)
        T = typeof(x)
        for i in 1:fieldcount(T)
            isdefined(x, i) || continue
            v = getfield(x, i)
            v isa Core.Box && (h = isdefined(v, :contents) ?
                contenthash(v.contents, h, depth - 1) : hash(nothing, h))
        end
        return h
    elseif x isa AbstractArray
        h = hash(typeof(x), hash(size(x), h))
        for e in x
            h = contenthash(e, h, depth - 1)
        end
        return h
    else
        T = typeof(x)
        h = hash(T, h)
        for i in 1:fieldcount(T)
            h = isdefined(x, i) ? contenthash(getfield(x, i), h, depth - 1) :
                hash(nothing, h)
        end
        return h
    end
end

# The hash of every entry of an array of numbers: a dense array of 64 bit
# words by its words, in four interleaved chains for speed, and any other
# entry by entry.
function numbershash(x::AbstractArray{<:Number}, h::UInt)
    T = eltype(x)
    if !(x isa DenseArray && isbitstype(T) && sizeof(T) % 8 == 0)
        for e in x
            h = hash(e, h)
        end
        return h
    end
    v = reinterpret(UInt64, vec(x))
    a, b, c, d = h, hash(1, h), hash(2, h), hash(3, h)
    n = length(v)
    i = 1
    @inbounds while i + 3 <= n
        a, b = hash(v[i], a), hash(v[i + 1], b)
        c, d = hash(v[i + 2], c), hash(v[i + 3], d)
        i += 4
    end
    @inbounds while i <= n
        a = hash(v[i], a)
        i += 1
    end
    return hash(d, hash(c, hash(b, a)))
end

"""
    LinearizedHB(w, modes, S, Snoise, Cnoise, Vout, Ssensitivity, QE,
        QEideal, CM, nbar, nodeflux, nodefluxadjoint, voltage,
        voltageadjoint, nodenames, nodeindices, componentnames,
        componenttypes, componentnamedict, mutualinductorbranchnames,
        portnumbers, portindices, portimpedances, porttemperatures,
        portterminated, noiseportimpedanceindices, channeltemperatures,
        sensitivitynames,
        sensitivityindices, Nmodes, Nnodes, Nbranches, Nports, signalindex,
        solverinfo)

The solution of the linearized harmonic balance problem returned by
[`hblinsolve`](@ref). An output which was not requested is an empty
array. As plain arrays the scattering parameters and the quantum
efficiencies are indexed `[output, input, frequency]` and the
sensitivities `[output, input, component, frequency]`, with the mode and
the port of each flattened (mode fastest); with `keyedarrays = true` they
are keyed arrays with the axes `outputmode`, `outputport`, `inputmode`,
`inputport`, `component` and `freqindex`. `CM`, `nbar`, `Snoise`,
`Cnoise`, `Vout` and the node outputs have axes of their own, named in
their keys.

# Fields
- `w`: the signal angular frequencies in radians per second.
- `modes`: the retained signal modes as tuples of harmonic indices; `(0,)`
    is the signal itself and `(k,)` the idler offset by `k` pump harmonics.
- `S`: the scattering matrix relating the inputs and outputs at each
    combination of port, mode and signal frequency.
- `Snoise`: the scattering matrix from the noise channels of the
    dissipative elements to the ports, in the same signed frequency
    convention as `S`: a resistor's channel is a port of its impedance in
    vacuum, and its row of `Snoise` is what that port's column of `S`
    would be (see [`adjointnoisesigns!`](@ref)). The channels are the
    dissipative lumped components (see [`noiseindices`](@ref)) followed by
    one per port of each dissipative [`ScatteringParameters`](@ref). Being
    a scattering matrix it describes a transformation and does not depend
    on temperature.
- `Cnoise`: the symmetrized noise covariance the circuit adds at the
    output ports, in quanta,
    `sum_c (nbar_c + 1/2)*Snoise[c,i]*conj(Snoise[c,j])` over its noise
    channels `c`, when `returnCnoise = true`. A vacuum channel counts as
    `1/2`, the vacuum's half photon, and a channel at temperature `T` as
    `nbar + 1/2`, `nbar` its [`thermaloccupation`](@ref). Together with `S`
    this is the Gaussian channel the circuit implements, taking the
    symmetrized covariance of the inputs `sigma`, `I/2` for the vacuum, to
    `S*sigma*S' + Cnoise`; the temperature of each channel enters here.
    It is the noise the circuit adds and never that of its ports, so
    `NoiseCovariance(Cnoise)` embeds the circuit as a block. Both of its port
    mode indices are outputs: keyed, its axes are `outputmode` and
    `outputport` for `i`, `conjoutputmode` and `conjoutputport` for `j`,
    and `freqindex` (see [`Cnoisetokeyed`](@ref)).
- `Vout`: the symmetrized covariance of the waves leaving the ports,
    `S*Diagonal(sigma)*S' + Cnoise` with `sigma` the noise every input
    brings, `nbar + 1/2` at the temperature of its port's termination (see
    [`MatchedTermination`](@ref)) and zero at a port without one
    (`termination = nothing`, see `portterminated`), when
    `returnVout = true`. Its axes are those of `Cnoise`, and its diagonal
    is `nbar + 1/2`.
- `Ssensitivity`: the derivative of `S` with respect to a relative
    (logarithmic) perturbation of each component in `sensitivitynames`, or
    of each design parameter when the sensitivity pair interface is used,
    at a fixed pump operating point or including the shift of the operating
    point: by default from [`hbsolve`](@ref) (`sensitivityoperatingpoint`),
    and from [`hblinsolve`](@ref) when it is given `sensitivityresidual`.
- `QE`: the quantum efficiency at each combination of port, mode and
    frequency: `abs2(S[i,j])/(2*Vout[i,i])`, the photon gain over twice the
    noise at the output, with every input in its state, the input `j`
    included, so a warm source lowers the efficiency of a measurement of
    its signal. A port without a termination brings no noise.
- `QEideal`: the quantum efficiency of an ideal amplifier with the same
    gain.
- `CM`: the bosonic commutation relations of each output, `sum_j
    |S[i,j]|^2 sign(w_j)` over the input modes of the ports with a
    termination and the noise channels, which equal `+1` for an output at
    positive frequency and `-1` for one at negative frequency when the
    scattering matrix is complete. A port without a termination is no
    input: the resistor which terminates it is a channel.
- `nbar`: the occupation of each output port mode, the mean number of
    photons per mode of the wave leaving the port, `Vout[i,i] - 1/2`: zero
    in the vacuum, and the photons an amplifier emits from the vacuum it
    amplifies included. At an input port it is what the circuit sends
    back toward the device there. Its axes are those of `CM`.
- `nodeflux`: the node fluxes resulting from a unit current source at each
    port and mode.
- `nodefluxadjoint`: the node fluxes of the adjoint problem, the
    transposed linearized system driven by a unit current source at each
    port and mode, which the noise outputs read (see
    [`assemblesystemmatrix!`](@ref)).
- `voltage`: the node voltages resulting from a unit current source at
    each port and mode.
- `voltageadjoint`: the node voltages of the adjoint problem.
- `nodenames`: the node names, ground first.
- `nodeindices`: the 2 by `Ncomponents` matrix of component node indices
    from the [`CompiledCircuit`](@ref).
- `componentnames`, `componenttypes`, `componentnamedict`: the
    corresponding fields of the [`CompiledCircuit`](@ref).
- `mutualinductorbranchnames`: the names of the two inductors each mutual
    inductor couples, see [`coupledinductornames`](@ref).
- `portnumbers`: the port numbers, in the order the port axes use.
- `portindices`: the flat component index of each port.
- `portimpedances`: the reference impedance of each port, which the
    scattering parameters are normalized to.
- `porttemperatures`: the physical temperature in kelvin of each port's
    termination, in the order of `portnumbers`.
- `portterminated`: whether each port owns a termination, in the order of
    `portnumbers`. A port without one (`termination = nothing`) is a
    source and a probe with no environment: no field enters the circuit
    there, so it is no input of `Vout`, `QE` and `nbar`, and the noise of
    a resistor which terminates it in the circuit is in `Cnoise`.
- `noiseportimpedanceindices`: the flat component indices of the internal
    dissipative components, in the order of the noise channel axis of
    `Snoise`.
- `channeltemperatures`: the physical temperature in kelvin of each noise
    channel, in the order of the channel axis of `Snoise`: with `Snoise` it
    gives each channel's share of the noise at an output,
    `(thermaloccupation(w, T) + 1/2)*abs2(Snoise[c, i])`; a channel of a
    block which states its noise is at zero.
- `sensitivitynames`: the component names the sensitivities were taken
    with respect to.
- `sensitivityindices`: their flat component indices.
- `Nmodes`: the number of retained signal modes.
- `Nnodes`: the number of nodes, including ground.
- `Nbranches`: the number of branches in the circuit graph.
- `Nports`: the number of ports.
- `signalindex`: the position of the signal mode `(0,)` in `modes`, which
    is always 1.
- `solverinfo`: the [`RefinementInfo`](@ref) of the sweep's checked
    solves. On the host, the solves measured against the matrix,
    `checked`, every solve unless `StructuredFactorization(check = false)`
    asks for none, and the frequencies factorized again, `recovered`. On
    a device, the frequencies whose solves in the batch missed the
    acceptance, `checked`, and those factorized again with a matching of
    their own values, `recovered`. On both, the frequencies whose solves
    still miss it, `unresolved`, whose outputs are `NaN` and which a
    warning names.
"""
struct LinearizedHB
    w
    modes
    S
    Snoise
    Cnoise
    Vout
    Ssensitivity
    QE
    QEideal
    CM
    nbar
    nodeflux
    nodefluxadjoint
    voltage
    voltageadjoint
    nodenames
    nodeindices
    componentnames
    componenttypes
    componentnamedict
    mutualinductorbranchnames
    portnumbers
    portindices
    portimpedances
    porttemperatures
    portterminated
    noiseportimpedanceindices
    channeltemperatures
    sensitivitynames
    sensitivityindices
    Nmodes
    Nnodes
    Nbranches
    Nports
    signalindex
    solverinfo
end

"""
    HB(nonlinear, linearized)

The result of [`hbsolve`](@ref): the [`NonlinearHB`](@ref) solution for
the pump and its harmonics in `nonlinear`, and the [`LinearizedHB`](@ref)
solution for the signals in `linearized`.
"""
struct HB
    nonlinear
    linearized
end

# Docstring fragments shared by `hbsolve`, `hbnlsolve` and `hblinsolve`, so
# that one keyword is described in one place.
const _DOC_FTOL = """
- `atol = 0.0`: an absolute tolerance of each equation of the nonlinear
    solve, a current in amperes, added to its relative one (`rtol`). A
    negative `atol` is an `ArgumentError`."""

const _DOC_RTOL = """
- `rtol = 1e-8`: the tolerance of each equation of the nonlinear solve,
    the current law of a node at a mode, relative to the currents its own
    elements carry, those of its node summed over the modes: each element
    between two nodes on the difference of their fluxes, each to ground on
    its node's, the inductive, conductive and capacitive ones each in
    magnitude, a junction on the root mean square of its current over the
    period, and the source. No scale of the whole system enters, so a
    weak part of a circuit is held to its own currents beside a strong
    one, down to the rounding of the currents it is connected to. The
    solution is converged
    when every equation is within its tolerance and the step which met it
    contracts toward a root: the Newton correction at the point reached,
    the step the iteration solves for next with the Jacobian there, is at
    most a quarter of the step (see [`tracecontracted!`](@ref)). The
    solution takes that correction, so that its error on a resonance is not
    the tolerance times the quality factor. A residual
    within the tolerances at a point where the Jacobian is nearly singular,
    where Newton contracts by half a step or less, is not a root, and the
    iteration goes on. A start which meets them, an `x0` or the warm
    start of a cache, is not accepted as it is: a step is taken from it,
    and the point that reaches is judged. An
    equation whose residual is within the rounding of its own terms, in
    the precision of the iteration, cannot be evaluated closer: it is met
    there after a step, without the contraction, which is rounding error
    there too. The steps come from linear solves which are accurate in
    the norm, so that an equation whose own terms are far smaller than
    those of the part of the circuit it is connected to, a node at which
    the pump cancels, is not resolved below the rounding of that part,
    and no step contracts there: a point where the residual of every
    connected part of the circuit is, in norm, within the rounding of
    that part's terms, reached within tolerance, by a step which the
    line search shortened or where the solve would otherwise give up,
    ends the iteration, converged. Parts which no element connects excuse
    nothing of each other; an element however small connects two, so
    that a junction biased just past its critical current, joined by
    `1e-15` farads to a part which carries a million times its current,
    can be accepted although it has no solution. A part whose rounding is
    more than a thousandth of the currents in it is not resolved in this
    precision, and the solve is not converged: a resistance or an inductance between
    two nodes so small that its admittance rounds away the currents
    beside it, `1e-12` ohms or `1e-21` henries in a circuit of tens of
    ohms. Join such nodes instead. A `Staged` method holds its interior
    stages to its own `interiorrtol`."""

const _DOC_WARNNOTCONVERGED = """
- `warnnotconverged = true`: warn when the nonlinear solve does not
    converge, and run the checks of a converged point which warn (a
    junction carrying nearly its critical current at direct current). A
    continuation whose stage solves are expected to fail passes `false`,
    and reports and checks its own outcome."""

const _DOC_METHOD = """
- `method = DEFAULTMETHOD`: the nonlinear solver, an
    [`AbstractHBNonlinearSolver`](@ref) carrying its own options:
    [`NewtonKrylov`](@ref) (the matrix-free real Jacobian with a
    preconditioner), [`Newton`](@ref) (the assembled real
    Jacobian; given alone with a search equal to its default,
    `Backtracking()`, it takes the merit's search as a second attempt, as
    the default does, in `hbsolve`, `hbcache` and every method of
    `hbnlsolve`, that of `CircuitMatrices` included), [`Fallback`](@ref)
    (a second method for a solve whose first stalls after a damped step; the default,
    [`DEFAULTMETHOD`](@ref), is `Fallback(NewtonKrylov(),
    NewtonKrylov(linesearch = Backtracking(model = :merit)))`, the cubic
    residual model's search and the merit's as its second attempt from the
    start point, each with one trial below a range of trials none of which
    decreased the merit), [`Staged`](@ref) (source
    continuation on an adaptively grown harmonic grid, see
    [`stagedhbnlsolve`](@ref), the strategy for operating points the
    direct methods fail outright; a search which ends without the point
    reports where it stalled, which does not prove that no operating point
    exists), [`Continuation`](@ref) (continuation in the drive scale from
    zero on the system of its inner `NewtonKrylov`, past the folds and
    nearly singular Jacobians where a solve at full drive stalls, within
    `iterations` and ending when its progress stalls; it starts from `x0`
    at no drive, ignores `rtol` and is not available through
    [`hbcache`](@ref)) or [`ExternalSolver`](@ref). Explicit choices can be
    faster where they apply, and are not the default because they do not
    apply everywhere: `Staged()` for a large multi-tone pump solve from a cold
    start (it takes no `x0`, ignores `rtol` and is not available through
    [`hbcache`](@ref)), and on the host
    `Newton(factorization = StructuredFactorization())`, which factorizes
    the exact real Jacobian in node blocks that keep the modes' diagonal
    structure and the direct current unknowns as scalar blocks, the solve
    supplying the layout. The default preconditioner, on the host and on a
    device alike, holds the same node blocks of the full Jacobian in single
    precision under a double precision iteration (see [`Automatic`](@ref)):
    a preconditioner rather than an exact solve, which stops the iteration
    nearer `atol` than exact factors do. `NewtonKrylov(preconditioner =
    JosephsonCircuits.FullJacobian(StructuredFactorization(precision =
    Float64)))` in its place, or a lower `atol`, carries the operating point
    and its scattering matrix further beyond the tolerance, near the pump
    limit too. On a device with CUDSS.jl loaded, cuDSS's factors are the
    alternative, `JosephsonCircuits.FullJacobian(CUDSSFactorization(precision
    = Float32))` or `Float64`, with `matching_alg = "algo5"` on a
    flux-biased circuit, whose zero diagonals an analysis without matching
    cannot pivot ([`FALLBACKMATCHING`](@ref)); a device solve which needs
    cuDSS without it (the clusters the default falls back to, the direct
    method, a linearized sweep given `CUDSSFactorization()`) throws an
    `ArgumentError` naming the choices."""

const _DOC_RETURNS = """
- `returnS = true`: return the scattering parameters of the linearized
    solve.
- `returnSnoise = false`: return the noise scattering parameters.
- `returnCnoise = false`: return the added noise covariance at the output
    ports; see [`LinearizedHB`](@ref).
- `returnVout = false`: return the covariance of the waves leaving the
    ports, the inputs' noise at the temperatures of their terminations
    included.
- `returnnbar = true`: return the occupation of each output port mode,
    the photons of the wave leaving it.
- `returnQE = true`: return the quantum efficiency.
- `returnCM = true`: return the commutation relations.
- `returnnodeflux = false`, `returnvoltage = false`: return the node fluxes
    and voltages of the linearized solve.
- `returnnodefluxadjoint = false`, `returnvoltageadjoint = false`: return
    the node fluxes and voltages of the adjoint linearized solve, the
    transposed system driven at each port and mode.
- `keyedarrays = true`: return the outputs as keyed arrays with named,
    labeled axes rather than plain arrays."""

const _DOC_STABLELINEARIZATION = """
The scattering and noise outputs are the response of the linearization
about the operating point, and assume that it is stable, which the solve
does not check: for a circuit with an active element, a pump or an active
or pumped scattering block, check it with [`hbstability`](@ref), with
`pumpfrequency` where a block is pumped. A tabulated block without a
Laplace realization is first fitted with [`RationalScattering`](@ref)
for the pole analysis."""

const _DOC_TEMPERATURE = """
- `temperature = 0.0`: the physical temperature in kelvin of every
    dissipative element which does not state its own, and so of the noise
    it adds. A channel at temperature `T` carries the symmetrized noise
    `nbar + 1/2`, `nbar` its [`thermaloccupation`](@ref), which at zero
    temperature is the vacuum's half photon. Raising it lowers the quantum
    efficiency and changes `Cnoise`
    but leaves `Snoise` and the commutation relations alone, since those
    describe the transformation rather than the state. It does not warm
    the ports: a port's termination states its own temperature,
    `Port(n; termination = MatchedTermination(temperature = T))`, zero
    unless given. A component may state its own temperature
    (`Resistor(R; temperature = T)`, or a [`ScatteringParameters`](@ref)
    with `noise = ThermalEquilibrium(T)`), and takes this default
    otherwise. A block
    which states its noise with a [`NoiseCovariance`](@ref), as an
    amplifier given by its scattering parameters does, adds that
    covariance whatever the temperature."""

const _DOC_SENSNAMES = """
- `sensitivitynames = String[]`: the components to take sensitivities
    with respect to, named by their identifiers as symbols or strings. Supported types are
    `C`, `L`, `R` and `Lj` with numeric values. A
    [`ScatteringParameters`](@ref) block has no scalar value to perturb and
    cannot be named; see [`designsensitivities`](@ref) for sensitivities
    with respect to the parameters of a block.
- `sensitivitypairs`, `sensitivityblockpairs`, `nsensitivityparameters`,
    `sensitivitylabels`: the design parameter interface used by
    [`designsensitivities`](@ref), which names physical parameters rather
    than components; each pair `(componentname, parameterindex, alpha)`
    gives the relative direction `alpha = (dv/dp)/v` of a component value
    under a parameter. Not intended to be passed directly."""

const _DOC_SENSMODE = """
- `sensitivitymode = :auto`: the order in which the operating point shift
    is contracted into the sensitivities. `:forward` costs one product
    against the linearized system per component and signal frequency;
    `:reverse` pushes the output functionals through the transposed pump
    Jacobian once per output port and mode pair, so its solves do not grow
    with the number of components, only a sparse inner product per
    component and pair does. `:auto` chooses the order which costs less,
    by the operations each counts from the sizes of the sweep and of the
    pump Jacobian's factors, their entries those KLU's fill reducing
    ordering predicts whatever factorization the pump Jacobian takes
    ([`reverseorder`](@ref)), and `:reverse`
    whatever the counts when the forward order's stamps, a value per
    stored entry of the linearized system per component, would exceed
    [`FORWARDSENSITIVITYSTAMPBYTES`](@ref). Both take the parameters of
    scattering blocks as they take components, and support any number of
    pumps. A device sweep solves the shift of the operating point once a
    sweep by cuDSS on the device, a right-hand side per component (refused
    without CUDSS.jl, naming the host sweep), its solves checked by their
    backward error as a sweep's are, and a shift which misses it with
    matching `NaN` with a warning ([`devicenodefluxsensitivity`](@ref)),
    and chooses the order as the host does: the forward order's stamps are contracted on the device as
    the components' own are, and in place of the reverse order the
    directional derivative of the pump's coefficients along each shift is
    contracted on the device against the junctions' branch fluxes in its
    solutions, a product per component and frequency over the junctions'
    coefficients (see [`OperatingPointShift`](@ref)), within the
    sensitivity workspace
    ([`DEVICESENSITIVITYWORKSPACE`](@ref)). `:auto` takes the forward
    order where that contraction exceeds the workspace
    ([`deviceshiftorder`](@ref)); with `:reverse` such a sweep is refused
    before it starts, for the host (`backend = CPU()`)."""

const _DOC_SSENS = """
- `returnSsensitivity = false`: return `dS/dr`, the derivative of the
    scattering matrix with respect to a relative perturbation `r` of each
    named component value (`p -> r*p` at `r = 1`), computed by the adjoint
    method."""

const _DOC_NBATCHES = """
- `nbatches = Base.Threads.nthreads()`: the number of batches the signal
    frequencies are split into for multithreading; `1` runs single
    threaded. On the host the batches whose factors are sized
    (structured) are fewer when not all of them fit in the
    free memory less a margin ([`concurrentbatches`](@ref)). On a device backend the batches are sized by the device's
    memory instead, and `nbatches` is not read."""

const _DOC_LINBACKEND = """
- `backend = CPU()`: the KernelAbstractions backend the sweep is solved
    on. On a device the system matrices of a batch of signal frequencies,
    which share one sparsity pattern, are assembled by one kernel and
    factorized and solved together in double precision at every tone
    count, one factorization a frequency serving both directions: in
    structured node blocks by default, which needs CUDA.jl alone, or as a
    uniform batch by cuDSS ([`CUDSSFactorization`](@ref)), which needs
    CUDSS.jl (see `factorization`). The adjoint (transposed) solve and the noise
    scattering parameters run on the device too, and so does the
    contraction of the sensitivities of `S`, of which only a port mode
    matrix per stamp comes back, the shift of the operating point
    included, in the order `sensitivitymode` chooses. A
    component whose value depends on the frequency is stamped on the
    device from its function's values, which the host evaluates per batch,
    each distinct function once a mode frequency. The stamps of
    scattering block parameters (`sensitivityblockpairs`) are evaluated
    on the device from tabulated or constant derivatives, and on the host
    per batch from a callable one, and contracted on the device as the
    other stamps are. The noise channels of the scattering blocks are
    formed and contracted on the device; the data of a block a kernel
    cannot evaluate (a callable, a pumped block) or of a block which states
    its noise is evaluated on the host at each frequency's modes and sent
    a batch at a time, the completion of a stated covariance and the
    factors of a pumped block's channels with it. The noise kernels run
    once a batch over its frequencies and the reductions come back in one
    transfer a batch. A `CUDSSFactorization` without CUDSS.jl loaded
    is refused before anything is solved, and a cuDSS phase which cannot
    complete stops the sweep with cuDSS's status as an error (see
    [`CUDSSFactorization`](@ref))."""

"""
    checksweepoptions(w, nbatches, psc, backend, factorization,
        temperature, sensitivitynames, sensitivitypairs,
        sensitivityblockpairs, nsensitivityparameters, sensitivitymode,
        returnSsensitivity)

Refuse the inputs and options of the sweep which do not need the pump
before anything is built: [`hblinsolve`](@ref) checks them first, and
[`hbsolve`](@ref) before it solves the pump. Refused are signal
frequencies which are not finite or none at all, fewer than one batch, a
temperature which is not finite and nonnegative, an unknown
`sensitivitymode`, sensitivity pairs without `nsensitivityparameters` or
beside `sensitivitynames`, a [`CUDSSFactorization`](@ref) or a
[`StructuredFactorization`](@ref) asking for a `precision` other than
double, which the sweep does not take, a `CUDSSFactorization` for a
sweep on the host or, without CUDSS.jl loaded, on a device, any other
factorization, [`KLUFactorization`](@ref) or
[`LUFactorization`](@ref) among them, for a sweep on a device, a
[`QRFactorization`](@ref), whose factors have no transposed
solve ([`trysolvetranspose!`](@ref)) for the outputs which read the noise,
the sensitivities or the adjoint node outputs, and, when the
sensitivities are asked for, a component named for one which is not a
capacitor, an inductor, a resistor or a junction, where a pair may also
name a port which owns no termination.
"""
function checksweepoptions(w, nbatches, psc::CompiledCircuit, backend,
        factorization, temperature, sensitivitynames, sensitivitypairs,
        sensitivityblockpairs, nsensitivityparameters, sensitivitymode,
        returnSsensitivity::Bool)
    all(isfinite, w) || throw(ArgumentError("All signal frequencies must be finite."))
    isempty(w) && throw(ArgumentError("At least one signal frequency is required."))
    nbatches >= 1 || throw(ArgumentError(lazy"`nbatches` = $(nbatches) must be at least 1."))
    checktemperature(temperature, "the keyword `temperature`")
    sensitivitymode in (:auto, :forward, :reverse) || throw(ArgumentError(
        lazy"sensitivitymode must be :auto, :forward or :reverse, not $(sensitivitymode)."))
    if !isempty(sensitivitypairs) || !isempty(sensitivityblockpairs)
        isempty(sensitivitynames) || throw(ArgumentError(
            "pass either sensitivitynames or sensitivitypairs, not both"))
        nsensitivityparameters > 0 || throw(ArgumentError(
            "sensitivitypairs requires nsensitivityparameters"))
    end
    if returnSsensitivity
        for name in Iterators.flatten((sensitivitynames,
                (t[1] for t in sensitivitypairs
                    if !unterminatedport(psc, t[1]))))
            i = sensitivitycomponentindex(psc, name)
            psc.componenttypes[i] in (:C, :L, :R, :Lj) || throw(ArgumentError(
                lazy"Sensitivities are only supported for C, L, R, and Lj components, not $(psc.componenttypes[i]), the type of $(psc.componentnames[i])."))
        end
    end
    checksweepprecision(factorization)
    factorization isa CUDSSFactorization && backend isa CPU &&
        throw(ArgumentError(lazy"the sweep runs on the host on the backend $(backend), and CUDSSFactorization factorizes on a device; leave `factorization` to its default or pass a host factorization such as JosephsonCircuits.KLUFactorization()."))
    factorization isa CUDSSFactorization && !cudssloaded() && throw(ArgumentError(
        "a CUDSSFactorization sweep needs CUDSS.jl, which is not loaded: load it (`using CUDSS`), or leave `factorization` to its default, the structured factors, which a device sweep takes with CUDA.jl alone."))
    # a device sweep factorizes with the structured factors or cuDSS; the
    # host's sparse factorizations run only where the sweep is on the host
    ondevice = !(backend isa CPU)
    ondevice && !(factorization isa Union{Nothing,StructuredFactorization,CUDSSFactorization}) && throw(ArgumentError(
        lazy"the sweep runs on the device backend $(backend), and $(nameof(typeof(factorization)))() does not factorize there; leave `factorization` to its default, the structured factors, pass CUDSSFactorization() with CUDSS.jl loaded, or sweep on the host (`backend = CPU()`)."))
    factorization isa QRFactorization && throw(ArgumentError(
        "the sweep solves the transposed system on the factors of each frequency, which JosephsonCircuits.QRFactorization() does not provide; leave `factorization` to its default or pass JosephsonCircuits.KLUFactorization() or JosephsonCircuits.LUFactorization()."))
    return nothing
end

# A linearized sweep factorizes in double precision; a factorization
# asking for another precision is refused rather than ignored.
function checksweepprecision(factorization)
    factorization isa Union{CUDSSFactorization,StructuredFactorization} ||
        return nothing
    p = factorization.precision
    name = nameof(typeof(factorization))
    isnothing(p) || p === Float64 || throw(ArgumentError(
        lazy"a linearized sweep factorizes in double precision, and a $(name) with `precision` = $(p) is refused; leave `precision` at its default, `nothing`, which is double. A single precision $(name) is a setting of a NewtonKrylov preconditioner."))
    return nothing
end

# the flat index of the component a sensitivity names; a scattering block
# has no scalar value to perturb and is named through a block derivative
function sensitivitycomponentindex(psc::CompiledCircuit, name)
    haskey(psc.componentnamedict, string(name)) ||
        iszero(scatteringblockindex(psc, name)) || throw(ArgumentError(
        lazy"Sensitivities with respect to scattering blocks require a block derivative; got $(name) as a plain component."))
    return componentindex(psc, name)
end

"""
    hbsolve(ws, wp::NTuple{N,Any}, sources::Vector,
        Nmodulationharmonics::NTuple{M,Int}, Npumpharmonics::NTuple{N,Int},
        circuit, circuitdefs; dc = false, threewavemixing = false,
        fourwavemixing = true, maxpumpintermodorder = Inf,
        maxmodulationintermodorder = Inf,
        Nevaluationharmonics = map(i -> 2i, Npumpharmonics),
        frequencywindow = (0, Inf),
        maxmodulationharmonics = Nmodulationharmonics,
        iterations = 1000, rtol = 1e-8, atol = 0.0, method = DEFAULTMETHOD,
        x0 = nothing, warnnotconverged = true,
        nbatches = Base.Threads.nthreads(),
        returnS = true, returnSnoise = false,
        returnQE = true, returnCM = true, returnnodeflux = false,
        returnvoltage = false, returnnodefluxadjoint = false,
        returnvoltageadjoint = false, keyedarrays = true,
        temperature = 0.0, returnCnoise = false, returnVout = false,
        returnnbar = true, sensitivitynames::AbstractVector = String[],
        sensitivityoperatingpoint = true, sensitivitymode = :auto,
        returnSsensitivity = false, factorization = nothing,
        backend = CPU())

Solve a circuit driven by one or more strong pumps, then linearize about
that operating point and sweep the weak signal frequencies `ws`. This
calls [`hbnlsolve`](@ref) for the pump and [`hblinsolve`](@ref) for the
signals and returns both solutions in an [`HB`](@ref). Any number of
pumps, ports and modes is supported, for three and four wave mixing.

The system is solved in a modified nodal analysis formulation in the node
flux basis. Mutually coupled inductor branches are given auxiliary branch
current variables, which keeps the system matrix bounded as a coupling
coefficient approaches one,
and one gauge fixing equation per floating inductive or Josephson
subnetwork and zero frequency mode makes circuits with no inductive path
to ground solvable without workaround inductors (see `src/circuit/mna.jl`). The
nonlinear system is nondimensionalized by the scale `Z0/w0` (see
[`calcsolverscale`](@ref)), so `atol` does not depend on the unit system.
The returned node fluxes and voltages contain only the node coordinates,
not the auxiliary variables. The linearized solve throws an
`ArgumentError` when any signal plus pump mode frequency is numerically
zero; estimate a direct current limit from a sequence of decreasing
nonzero frequencies instead.

$(_DOC_STABLELINEARIZATION)

# Arguments
- `ws`: the signal angular frequency or frequencies in radians per second,
    such as `2*pi*5.0e9` or `2*pi*(4.5:0.001:5.0)*1e9`; a real number or
    any iterable of them.
- `wp::NTuple{N,Any}`: the pump angular frequencies in radians per
    second, `(2*pi*5.0e9,)` for a single pump or `(2*pi*5.0e9, 2*pi*6.0e9)`
    for two, as real numbers or names, as a component value may be,
    which `circuitdefs` defines. The pumps should be non-commensurate; for
    commensurate pumps give the lowest frequency here and add the others to
    `sources` with a mode index equal to the frequency ratio: pumps with
    two retained modes at the same frequency, of the pump solve or of the
    linearization, are refused with an `ArgumentError`. The pump
    solution's `S` then drives several port modes at once, so it is not a
    scattering matrix (see [`NonlinearHB`](@ref)); the linearized
    solution's is.
- `sources`: the sources, as named tuples `(mode, port, current)` in any
    iterable. `mode` is a tuple of harmonic indices, one per pump
    frequency, `port` the port number, and `current` the complex current
    amplitude in Amperes; see [`sourcetable`](@ref) for the checks. `[(mode=(1,0), port=1, current=Ip1), (mode=(0,1), port=1,
    current=Ip2)]` applies a source at `1*wp[1] + 0*wp[2]` and one at
    `0*wp[1] + 1*wp[2]`, both at port 1. A source drives its current into
    the port's first terminal (see [`Port`](@ref)). A source with
    `mode = (0,)` and `dc = true` is a direct current bias. A current may
    be written in terms of parameters, as a component value is, and
    `circuitdefs` then gives them their values.
- `Nmodulationharmonics::NTuple{M,Int}`: how many harmonics of each pump to
    retain around the signal in the linearized solve, which sets the
    signal and idler modes.
- `Npumpharmonics::NTuple{N,Int}`: how many harmonics of each pump to
    retain as unknowns in the nonlinear solve. Its length is the number of
    non-commensurate pumps. The nonlinearity is evaluated on the larger
    `Nevaluationharmonics` grid.
- `circuit`: a typed [`Circuit`](@ref) or a [`CompiledCircuit`](@ref). A
    `Circuit` is compiled with the default node ordering; for another one,
    pass `compile(circuit; sorting = ...)`.
- `circuitdefs`: a dictionary from the symbols or symbolic variables used
    as component values or source currents to their numerical values.
    Optional when every component value and current is numeric.

# Keywords
- `dc = false`: retain the zero frequency mode in the nonlinear solve. A
    [`CurrentSource`](@ref) component of the netlist drives this mode with
    a constant current through itself from its first terminal to its
    second: it draws the current from the node at its first terminal and
    delivers it to the node at its second, the opposite sense of a port
    source, which injects its current into the port's first (positive)
    terminal. A nonzero one without the mode is an error.
- `threewavemixing = false`: retain the even pump harmonics in the
    nonlinear solve, which are what three wave mixing processes couple
    through, and the signal modes offset from the signal by odd pump
    harmonics, the idlers of three wave mixing.
- `fourwavemixing = true`: retain the odd pump harmonics in the nonlinear
    solve, and the signal modes offset by even pump harmonics, the idlers
    of four wave mixing.
- `maxpumpintermodorder = Inf`: keep a pump mode which mixes two or more
    pumps only when its absolute harmonic indices sum to at most this
    order. Every harmonic of a single pump is kept up to its count in
    `Npumpharmonics` whatever the order, so with one pump it removes
    nothing (see [`truncfreqs`](@ref)).
- `maxmodulationintermodorder = Inf`: the same truncation for the signal
    modes, every offset by the harmonics of a single pump kept up to its
    cap in `maxmodulationharmonics`.
- `Nevaluationharmonics = map(i -> 2i, Npumpharmonics)`: the
    harmonics of each pump on the grid where the nonlinearity is sampled,
    at least `Npumpharmonics`; twice the retained set by default, which
    dealiases the products of order three, the leading ones of a junction.
    See [`hbnlsolve`](@ref).
- `maxpumpharmonics`: deprecated and ignored with a warning;
    `Npumpharmonics` is the retained set and `Nevaluationharmonics` the
    sampling grid.
- `maxmodulationharmonics = Nmodulationharmonics`: an upper bound on the
    absolute harmonic index retained for each pump in the signal modes,
    applied together with the intermodulation truncation; see
    [`truncfreqs`](@ref).
- `frequencywindow = (0, Inf)`: a lower and upper bound, in the units of
    `wp`, on the absolute frequency of the retained pump modes; see
    [`hbnlsolve`](@ref). The signal modes are not windowed.
- `iterations = 1000`: the maximum number of nonlinear solver iterations
    before it returns unconverged; for a [`Staged`](@ref) method, those of
    every solve of its walk together.
$(_DOC_FTOL)
$(_DOC_RTOL)
$(_DOC_METHOD)
- `x0 = nothing`: an initial value for the node fluxes of the nonlinear
    solve, used by the direct and Krylov methods; a `Staged` method warm
    starts each stage from the last and refuses it.
$(_DOC_WARNNOTCONVERGED)
$(_DOC_NBATCHES)
$(_DOC_RETURNS)
$(_DOC_TEMPERATURE)
$(_DOC_SENSNAMES)
$(_DOC_SENSMODE)
- `sensitivityoperatingpoint = true`: include the shift of the pump
    operating point in the sensitivities, making them total derivatives
    rather than derivatives at a fixed operating point. Near the gain peak
    of a strongly pumped amplifier the operating point term is comparable
    to or larger than the fixed point term. Requires the exact real
    Jacobian of the nonlinear solution, which is assembled once and
    factorized once for the forward contraction order and once per batch
    of signal frequencies for the reverse one, whose transposed solves run
    on the batch's thread: a sparse factorization cannot be solved against
    from several threads at once. Without Josephson junctions the
    operating point contribution is identically zero and is skipped.
$(_DOC_SSENS)
- `factorization = nothing`: the factorization of the linearized solve at
    each signal frequency. `nothing` takes [`StructuredFactorization`](@ref),
    node blocks which stay diagonal in the modes where only linear
    components fill them, on the host and on a device at every tone count
    ([`linearizedfactorization`](@ref)), with as many host batches at once
    as hold their factors in the free memory less a margin
    ([`concurrentbatches`](@ref)). It, [`CUDSSFactorization`](@ref) on a
    device with CUDSS.jl loaded, and [`KLUFactorization`](@ref) or
    [`LUFactorization`](@ref) on the host can be given explicitly where
    they run. The structured factorization pivots only within its node
    blocks: on the host the solves of factors which have grown are checked
    against the assembled matrix, and at a frequency with a singular block
    or a solve which fails the check it factorizes the frequency again
    with a matching and a plan of its own values, and with KLU where those
    factors fail too; on a device every solve is refined once and its
    backward error measured, and a frequency which misses the tolerance is
    factorized again with a matching of its own values, and by cuDSS's
    where those factors still miss it and CUDSS.jl is loaded (see
    [`hblinsolve`](@ref)).
    [`QRFactorization`](@ref) is refused (see [`hblinsolve`](@ref)). The
    nonlinear solve's factorization is an option of its `method`. The
    linearized sweep factorizes in double precision: a
    `CUDSSFactorization` or `StructuredFactorization` with another
    `precision` is refused. The nonlinear solve's precision is
    `NewtonKrylov(precision = ...)`.
- `backend = CPU()`: the KernelAbstractions backend both solves run on. The
    nonlinear solve assembles, factorizes and iterates there; the
    linearized sweep solves batches of signal frequencies there and falls
    back to the host for what it cannot serve (see [`hblinsolve`](@ref)).
- `ftol`: deprecated, read as `rtol` with a warning.
- `switchofflinesearchtol`, `alphamin`: deprecated and ignored with a
    warning.
- `symfreqvar = nothing`: deprecated, the parameter a frequency dependent
    value was written as an expression in. Write the value as a
    [`FrequencyDependent`](@ref) closure of the frequency instead.
- `returnZ`, `returnZadjoint`, `returnZsensitivity`,
    `returnZsensitivityadjoint`: removed; passing any of them warns.
    Compute impedances from the scattering parameters instead.

# Returns
- `HB`: the nonlinear and linearized solutions; see [`HB`](@ref).

"""
function hbsolve(ws, wp::NTuple{N,Any}, sources,
    Nmodulationharmonics::NTuple{M,Int}, Npumpharmonics::NTuple{N,Int},
    circuit::CompilableCircuit, circuitdefs::AbstractDict = Dict{Symbol,Any}();
    kwargs...) where {N,M}
    # the circuit compiled and the inputs in their canonical forms, so that
    # the solve is compiled once for every way of writing them
    psc = compile(circuit)
    defs = definitiontable(circuitdefs)
    wp = tonefrequencies(wp, defs)
    # every keyword is the solve's, with its defaults there. They are handed
    # over through `invokelatest`, as `hblinsolve` hands over its own, a
    # barrier inference does not cross: keywords of unknown type, as from a
    # first call in a closure, would otherwise have the solve inferred for
    # the declared type of each of its keywords, the paths of every option
    # the call does not take included, rather than compiled for the ones it
    # is given
    return Base.invokelatest(hbsolve, sweepfrequencies(ws), wp,
        sourcetable(sources, wp, defs), Nmodulationharmonics, Npumpharmonics,
        psc, defs; kwargs...)
end

"""
    hbsolve(ws::Vector{Float64}, wp::NTuple{N,Float64},
        sources::Vector{SourceTuple{N}}, Nmodulationharmonics::NTuple{M,Int},
        Npumpharmonics::NTuple{N,Int}, psc::CompiledCircuit,
        circuitdefs::Dict{Any,Any}; kwargs...)

The method on a compiled circuit `psc` with the inputs in their
canonical forms ([`sweepfrequencies`](@ref), [`tonefrequencies`](@ref),
[`sourcetable`](@ref), [`definitiontable`](@ref)). The method on a
`Circuit` converts its inputs and calls this one, so that the solve is
compiled once for every way of writing them; it takes the keywords
documented for that method.
"""
function hbsolve(ws::Vector{Float64}, wp::NTuple{N,Float64},
    sources::Vector{SourceTuple{N}},
    Nmodulationharmonics::NTuple{M,Int}, Npumpharmonics::NTuple{N,Int},
    psc::CompiledCircuit, circuitdefs::Dict{Any,Any};
    symfreqvar = nothing,
    dc::Bool = false, threewavemixing::Bool = false,
    fourwavemixing::Bool = true, maxpumpintermodorder=Inf,
    maxmodulationintermodorder=Inf,
    Nevaluationharmonics::NTuple{N,Int} = map(i -> 2i, Npumpharmonics),
    maxpumpharmonics = nothing,
    frequencywindow = (0, Inf),
    maxmodulationharmonics::NTuple{M,Number} = Nmodulationharmonics,
    iterations = 1000, rtol = 1e-8, atol = 0.0, ftol = nothing,
    switchofflinesearchtol = nothing, alphamin = nothing,
    method::AbstractHBNonlinearSolver = DEFAULTMETHOD, x0 = nothing,
    warnnotconverged::Bool = true, nbatches = Base.Threads.nthreads(),
    returnS::Bool = true, returnSnoise::Bool = false,
    returnQE::Bool = true, returnCM::Bool = true, returnnodeflux::Bool = false,
    returnvoltage::Bool = false, returnnodefluxadjoint::Bool = false,
    returnvoltageadjoint::Bool = false, keyedarrays::Bool = true,
    temperature = 0.0, returnCnoise::Bool = false,
    returnVout::Bool = false, returnnbar::Bool = true,
    sensitivitynames::AbstractVector = String[],
    sensitivitypairs::AbstractVector =
        Tuple{String,Int,Complex{Float64}}[],
    sensitivityblockpairs::AbstractVector = Tuple{String,Int,Any}[],
    nsensitivityparameters::Integer = 0,
    sensitivitylabels::Union{Nothing,Vector{String}} = nothing,
    sensitivityoperatingpoint::Bool = true,
    sensitivitymode::Symbol = :auto,
    returnSsensitivity::Bool = false, returnZ = nothing,
    returnZadjoint = nothing, returnZsensitivity = nothing,
    returnZsensitivityadjoint = nothing,
    factorization = nothing, backend = CPU()) where {N,M}

    # the deprecations of this call, the symbolic frequency variable here
    # and the keywords below, warn together; in circuit/legacy.jl
    deprecations = String[]
    isnothing(symfreqvar) || (psc = frequencydependentcircuit(psc,
        circuitdefs, symfreqvar, deprecations))

    # the signal modes are modulation harmonics of each pump tone, so there
    # is one count per tone; checked before the pump is solved, as is every
    # input of the sweep which does not need the pump
    M == N || throw(ArgumentError(lazy"`Nmodulationharmonics` = $(Nmodulationharmonics) gives $(M) tones but there are $(N) pump frequencies."))
    # the continuation warm starts each of its stages from the last, so a
    # start has nothing to apply to
    method isa Staged && !isnothing(x0) && throw(ArgumentError(
        "`method = Staged()` warm starts each stage from the last and takes no `x0`; solve with the method of its stages to start from a point."))
    checksweepoptions(ws, nbatches, psc, backend, factorization,
        temperature, sensitivitynames, sensitivitypairs,
        sensitivityblockpairs, nsensitivityparameters, sensitivitymode,
        returnSsensitivity)

    # the deprecated keywords join them whichever method solves the pump,
    # and `ftol` is read as `rtol`
    rtol = deprecatedsolverkeywords(deprecations, rtol; ftol,
        switchofflinesearchtol, alphamin, maxpumpharmonics)
    removedimpedancekeywords(deprecations; returnZ, returnZadjoint,
        returnZsensitivity, returnZsensitivityadjoint)
    warndeprecations(deprecations, :hbsolve)

    # the pump modes: harmonics of each pump and their intermodulation
    # products, truncated, with the conjugate (negative frequency) modes
    # removed since the real signal determines them; the nonlinearity is
    # sampled on the larger `Nevaluationharmonics` grid
    freq, indices = pumpmodeset(wp, Npumpharmonics, Nevaluationharmonics;
        dc = dc, odd = fourwavemixing, even = threewavemixing,
        maxintermodorder = maxpumpintermodorder,
        frequencywindow = frequencywindow)

    Nmodes = length(freq.modes)

    # the matrices at the pump mode count, whose type depends on the values
    # of the definitions. The pump solve takes them, and the sweep its
    # result, through `invokelatest`, a barrier inference does not cross: a
    # plain call is also inferred for the abstract signature (one method
    # matches), the whole solve and each method's path of an instance which
    # never runs
    nm = numericmatrices(psc, circuitdefs; Nmodes = Nmodes)

    # whether a sensitivity is taken through the shift of the operating
    # point: one is asked for, a component or pair is named, and there is a
    # junction for the linearized system to depend on the pump through. The
    # operating point, with its assembled Jacobian, is kept only then.
    throughoperatingpoint = sensitivityoperatingpoint && returnSsensitivity &&
        !isempty(nm.Ljb.nzind) && (!isempty(sensitivitynames) ||
        !isempty(sensitivitypairs) || !isempty(sensitivityblockpairs))

    # The nonlinear solve. `:staged` runs the source continuation driver,
    # which rebuilds its own truncations from the same arguments and
    # manages its own warm starts; every other method solves the system
    # assembled above.
    # `factorization` is the linearized solve's; the nonlinear solve's is
    # an option of its method. A `Fallback` with a `Staged` method runs
    # each of its methods so, the `Staged` one cold. `psc` is bound anew,
    # so that the closure captures no variable this function assigns twice
    nonlinear = let psc = psc
        pumpsolve(m, n) = if m isa Staged
            stagedhbnlsolve(m, wp, Npumpharmonics, sources, psc,
                circuitdefs;
                iterations = n, rtol = rtol, atol = atol,
                Nevaluationharmonics = Nevaluationharmonics,
                maxintermodorder = maxpumpintermodorder,
                frequencywindow = frequencywindow,
                dc = dc, odd = fourwavemixing, even = threewavemixing,
                keyedarrays = keyedarrays, sensitivitynames = sensitivitynames,
                returnoperatingpoint = throughoperatingpoint,
                backend = backend, warnnotconverged = warnnotconverged)
        else
            Base.invokelatest(solvemethod, wp, sources, freq, indices, psc, nm;
                iterations = n, x0 = initialguess(x0), atol = atol,
                rtol = rtol, method = m,
                keyedarrays = keyedarrays,
                sensitivitynames = sensitivitynames,
                returnoperatingpoint = throughoperatingpoint,
                backend = backend, warnnotconverged = warnnotconverged)
        end
        # the attempts the caller's method runs (`withfallback`)
        attempts = withfallback(method)
        attempts isa Fallback && hasstaged(attempts) ?
            fallbacksolve(pumpsolve, attempts, iterations) :
            pumpsolve(attempts, iterations)
    end

    # The derivative of the harmonic balance residual with respect to each
    # sensitivity component, needed for sensitivities which include the
    # shift of the operating point. The matrices `nm` were built at the
    # pump mode count, which is what `calcresidualsensitivity` expects. The
    # operating point derivatives dx/dr are computed in `hblinsolve` only
    # when it selects the forward contraction order. Without Josephson
    # junctions the linearized system does not depend on the operating
    # point at all, so the contribution is zero and is skipped.
    sensitivityresidual = if throughoperatingpoint
        cols = if isempty(sensitivitypairs) && isempty(sensitivityblockpairs)
            calcresidualsensitivity(nonlinear.operatingpoint, psc, nm,
                Int[componentindex(psc, n) for n in sensitivitynames])
        elseif isempty(sensitivitypairs)
            nothing
        else
            # one column per (component, parameter) pair with the direction
            # alpha folded in; hblinsolve merges them per parameter
            calcresidualsensitivity(nonlinear.operatingpoint, psc, nm,
                Int[componentindex(psc, t[1]) for t in sensitivitypairs],
                [Complex{Float64}(t[3]) for t in sensitivitypairs])
        end
        # the scattering block pairs add their columns after the lumped
        # ones, in the order hblinsolve expects
        if !isempty(sensitivityblockpairs)
            blockcols = calcblockresidualsensitivity(
                nonlinear.operatingpoint, psc, sensitivityblockpairs)
            cols = isnothing(cols) ? blockcols : hcat(cols, blockcols)
        end
        cols
    else
        nothing
    end

    signalfreq = signalfrequencies(Nmodulationharmonics; threewavemixing,
        fourwavemixing, maxintermodorder = maxmodulationintermodorder,
        maxharmonics = maxmodulationharmonics)

    # The linearized solve. The component values were resolved for the
    # nonlinear solve, so the signal side matrices are built from `nm.vvn`
    # rather than resolving the values again at the signal mode count.
    linearized = Base.invokelatest(hblinsolve, ws, psc, nm.vvn, signalfreq;
        nonlinear = nonlinear, nbatches = nbatches,
        returnS = returnS, returnSnoise = returnSnoise, returnQE = returnQE,
        returnCM = returnCM, returnnodeflux = returnnodeflux,
        returnnodefluxadjoint = returnnodefluxadjoint,
        returnvoltage = returnvoltage,
        returnvoltageadjoint = returnvoltageadjoint, 
        keyedarrays = keyedarrays, temperature = temperature,
        returnCnoise = returnCnoise, returnVout = returnVout,
        returnnbar = returnnbar, sensitivitynames = sensitivitynames,
        sensitivitypairs = sensitivitypairtable(sensitivitypairs),
        sensitivityblockpairs = sensitivityblockpairtable(sensitivityblockpairs),
        nsensitivityparameters = nsensitivityparameters,
        sensitivitylabels = sensitivitylabels,
        sensitivityresidual = sensitivityresidual,
        sensitivitymode = sensitivitymode,
        returnSsensitivity = returnSsensitivity,
        factorization = factorization, backend = backend)

    return HB(nonlinear, linearized)
end
