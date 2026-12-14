"""
    HBReuse()

What one solve builds and a later solve of the same circuit at new
component values, drive or tone frequencies takes over: the aliased mode
coupling index, the padded linear term with its augmentation
([`PaddedLinearTerm`](@ref)), the [`HBSystem`](@ref) with its transforms
and workspaces, and what the method solves with: under [`NewtonKrylov`](@ref) the mode coupling
preconditioner with its structure and symbolic factorization, and the
Krylov vectors; under [`Newton`](@ref) the
assembled Jacobian with its plan and the factorization with its fill
reducing ordering. A circuit which injects direct current is solved by
`Newton` in the canonical coordinates of its direct current block, whose
Jacobian plan, ordering, factorization and state buffers are kept while
their structure stays fixed. Its DC coefficients are refreshed at every
point; a changed DC pattern or reference rebuilds the canonical workspace
and discards the previous factors. Hand one
as `reuse` to the method of [`hbnlsolve`](@ref) on a mode set and circuit
matrices already built, which is the one [`hbcache`](@ref) calls; it is
filled by the first solve and rebound to the new values by every later
one, so a sweep pays for its transforms, index maps, orderings and
factorization symbolics once. The preconditioner keeps the coupling set
an escalation or a measurement grew it to, since the next point of a sweep
generally needs it too; [`JosephsonCircuits.reset!`](@ref) drops it.
[`hbcache`](@ref) carries one for its sweeps. An [`ExternalSolver`](@ref) does not read it.
The kept objects are mutable and belong to one solve at a time: do not
share a reuse between concurrent solves.

Every solve which shares it must be of the same circuit topology on the
same mode grid with the same options, which is what a cache guarantees; a
solve on another set of modes, at tone frequencies at which the frequency
of a mode changes its sign (which decides whether the mode is conjugated),
of a system whose sparse structure moved, or of junctions whose
current-phase relation changed its kind or its degree, is refused rather
than rebound. The component values, the drive, the tone frequencies, the
port impedances and the coefficients of the relations among them move
freely: other tone frequencies rewrite the mode frequencies the linear
term, the system, its plans and the preconditioner read, and restamp the
scattering blocks. A solve whose method asks for another preconditioner builds that
one in place of the one held.
"""
mutable struct HBReuse
    # the tone frequencies the mode frequency diagonals of the linear term
    # hold, recorded when they are built or retuned, and the retained
    # modes the index maps and the system are built for, recorded with the
    # first of them
    w::Any
    modes::Any
    indicesaliased::Any
    linear::Any        # the `PaddedLinearTerm`, refilled at each point
    sys::Any
    maps::Any          # the system's `ValueMaps`, found on first rebind
    # the assembled real Jacobian (its structure and value storage), whose
    # plan the system holds and refreshes on rebind, and the factorization
    # of the direct method with its fill reducing ordering, refactorized
    # at the next point
    jacobian::Any
    factorization::Any
    canonical::Union{Nothing,CanonicalNewtonWorkspace}
    preconditioner::Any
    # the preconditioner spec of the method which built `preconditioner`
    preconditionerspec::Any
    krylov::Base.RefValue{Any}
    krylovcanonical::Base.RefValue{Any}
    # what the system was last built or rebound from (`BoundInputs`): a
    # solve from the same inputs, as a staged walk's polish at the point of
    # its last probe is, rebinds nothing
    bound::Any
end

HBReuse() = HBReuse(nothing, nothing, nothing, nothing, nothing, nothing,
    nothing, nothing, nothing, nothing, nothing, Ref{Any}(nothing),
    Ref{Any}(nothing), nothing)

# the factors a reuse holds for its next solve given back at once, for a
# reuse no solve follows (see `releasefactors!`): the preconditioner's and
# the direct methods'. Only the reuses a solver makes for itself (a staged
# walk's grids) are given back by the solver; a caller's (`hbcache`, a
# `reuse` passed in) keeps its factors until `reset!` or the collector.
function releasefactors!(reuse::HBReuse)
    isnothing(reuse.preconditioner) || releasefactors!(reuse.preconditioner)
    isnothing(reuse.factorization) || releasefactors!(reuse.factorization)
    return reuse
end

# Everything a reuse holds given up, its factors given back first, so that
# the next solve which takes it builds afresh as from a new one: a staged
# walk's grid which the walk has grown past, which a retreat may still
# solve on. On a device a collection then returns the arrays it dropped to
# the memory pool, whose free part the budgets of the next grid measure
# ([`freememory`](@ref)); cuDSS's factors were given back with the
# factors. The host's collector finds them as it needs the memory.
function discard!(reuse::HBReuse, backend)
    releasefactors!(reuse)
    fresh = HBReuse()
    for f in fieldnames(HBReuse)
        setfield!(reuse, f, getfield(fresh, f))
    end
    backend isa CPU || GC.gc(true)
    return reuse
end

# The factors of each of `items` given back in a `finally`, every one
# whatever another's release throws: the first release error is thrown
# once all are released, unless the block the `finally` closes did not
# finish (`finished` false), whose own error a release's must not mask.
function releaseeach!(items, finished::Bool)
    failure = nothing
    for item in items
        try
            releasefactors!(item)
        catch e
            isnothing(failure) && (failure = e)
        end
    end
    finished && !isnothing(failure) && throw(failure)
    return nothing
end

"""
    BoundInputs

What a system is bound from, as an [`HBReuse`](@ref) records it: the
circuit matrices `nm` and the mode set `frequencies`, held as objects, a
copy of the `sources`, since a caller may refill its vector, and the tone
frequencies `w`; `valid` is cleared while a setup rebinds the system and
set once it has ([`recordinputs!`](@ref)). The record is written in
place at each solve, so a reuse which solves point after point, as a gain
map does, allocates none of it after the first.
"""
mutable struct BoundInputs{M<:CircuitMatrices,N}
    nm::M
    frequencies::Frequencies{N}
    sources::Vector{SourceTuple{N}}
    w::NTuple{N,Float64}
    valid::Bool
end

"""
    sameinputs(held, nm, frequencies, sources, w)

Whether the record `held` ([`BoundInputs`](@ref)) is of these inputs: the
same circuit matrices and mode set, and equal sources and tone
frequencies. Every number the setup derives comes from these, so a system
bound from `held` holds the numbers of these inputs already.

The matrices are compared by identity, not by their numbers, which the
caller may change: [`hbcache`](@ref) refills the arrays of the matrices it
holds in place at each point (`assemblematrices!`). `CircuitMatrices` is
immutable, so `===` compares its fields, and the refill returns one which
shares the held arrays and differs from the held one in the vector of the
component values it was refilled from, new at each point; a refill which
kept that vector would make a moved point the held one here. A caller who
writes other numbers into the matrices it hands in again hands in a new
[`HBReuse`](@ref) with them.
"""
sameinputs(held, nm::M, frequencies::Frequencies{N}, sources, w) where {M,N} =
    held isa BoundInputs{M,N} && held.valid && held.nm === nm &&
    held.frequencies === frequencies && isequal(held.sources, sources) &&
    held.w == w

"""
    recordinputs!(reuse::HBReuse, nm, frequencies, sources, w)
    recordinputs!(reuse::HBReuse)

Record in `reuse` that its system is bound from these inputs
([`BoundInputs`](@ref)), in place when it holds a record of their types;
without the inputs, mark the record it holds as of no system, which a
setup does before it binds one, so that a setup which fails leaves no
record of inputs the system does not hold.
"""
function recordinputs!(reuse::HBReuse, nm::M, frequencies::Frequencies{N},
        sources::Vector{SourceTuple{N}}, w::NTuple{N,Float64}) where {M,N}
    held = reuse.bound
    if held isa BoundInputs{M,N}
        held.nm = nm
        held.frequencies = frequencies
        copyto!(resize!(held.sources, length(sources)), sources)
        held.w = w
        held.valid = true
    else
        reuse.bound = BoundInputs{M,N}(nm, frequencies, copy(sources), w, true)
    end
    return reuse
end
function recordinputs!(reuse::HBReuse)
    held = reuse.bound
    held isa BoundInputs && (held.valid = false)
    return reuse
end

# =========================================================================
# The nonlinear harmonic balance solve.
# =========================================================================

# The keywords of `hbnlsolve` as they apply to the nonlinear solve alone,
# as a docstring fragment beside the shared ones of hbsolve.jl
const _DOC_NLKWARGS = """
- `x0 = nothing`: an initial value for the node fluxes, either of the node
    flux length or of the full augmented length including the auxiliary
    variables of the modified nodal analysis formulation. `x0`, `rtol`,
    `debugJacobian`, `returnsystem` and `assemblejacobian` apply to the
    direct and Krylov methods. A `Staged` method builds and warm starts its
    own stages: it refuses `x0`, as the primary of a `Fallback` too,
    `debugJacobian = true` and `returnsystem = true`, ignores
    `assemblejacobian`, and holds its last stage to `rtol` and the
    interior ones to its own `interiorrtol`. A `Continuation`
    solves its walk's first point, at no drive, from `x0`, and ignores
    `rtol`.
- `keyedarrays = true`: return `nodeflux` and `S` as keyed arrays with named
    axes rather than plain arrays.
- `sensitivitynames = String[]`: the components, named by their
    identifiers as symbols or strings, of a sensitivity calculation which
    uses this solve's operating point. The pump solve takes no
    sensitivities itself, and refuses a name the circuit does not have.
- `returnoperatingpoint = false`: assemble and return the exact real
    Jacobian at the converged solution in the `operatingpoint` field, for
    sensitivities which include the shift of the operating point.
- `backend = CPU()`: the KernelAbstractions backend the solve runs on.
    The node blocks of two or more tones are eliminated level by level, on
    the host's threads in KLU's order of the circuit graph or its nested
    dissection, whichever a model of the host's elimination makes faster
    (on one thread KLU's order), and on a device's multiprocessors in the
    nested dissection. A device needs CUDA.jl for the default
    preconditioner's structured factors, and CUDSS.jl as well for cuDSS's
    ([`CUDSSFactorization`](@ref)): the direct method's, `Clusters()` and
    `FullJacobian()` given without a factorization, and the clusters the
    default falls back to where its structured factors do not fit, each
    refused without it by an `ArgumentError` naming the choices left.
    `BlockDiagonal()` takes single precision structured factors on a
    device.
- `debugJacobian = false`: instead of solving, return a named tuple with
    the residual and Jacobian functions and the ingredients they are
    assembled from, for building reference implementations in tests.
- `returnsystem = false`: instead of solving, return a named tuple with
    the [`HBSystem`](@ref), the initial real state and residual, the real
    representation layout and (when `assemblejacobian = true`) the
    assembled real Jacobian, for driving an external solver.
- `assemblejacobian = true`: assemble the real Jacobian for `returnsystem`
    and for an [`ExternalSolver`](@ref); `false` skips the assembly when
    the external solver is matrix free.
- `ftol`: deprecated, read as `rtol` with a warning.
- `switchofflinesearchtol`, `alphamin`: deprecated and ignored with a
    warning.
- `factorization`: deprecated and ignored with a warning: the
    factorization is an option of the method, such as
    `Newton(factorization = ...)`.

A solve which does not converge returns with `solverinfo.converged =
false` and warns with the reason it stopped, which is also the `reason` of
its [`IterationInfo`](@ref) (`:iterations`, `:work`, `:linesearch`,
`:progress`, `:precision`, `:stagnation`, `:memory`, `:nonfinite` or
`:external`;
[`stallmessage`](@ref) spells each out). Check `solverinfo.converged`
before using the result. Its `nodeflux`, and the scattering parameters,
the operating point and the direct current voltages taken from it, are
those of one state, the drive at which `solverinfo.finalresidual` is the
residual's norm being always the full drive asked for:
- [`Newton`](@ref) and [`NewtonKrylov`](@ref): the last iterate the line
    search accepted, which is the start when it accepted none (a line
    search which found no decrease leaves the point it searched from).
- [`Continuation`](@ref): the walk's last accepted point, at its own drive
    scale, which is below one when the walk stopped short, its residual
    taken at full drive; the start's last iterate, at no drive, when the
    start did not converge.
- [`Staged`](@ref): its final solve's last iterate, or, when it gave up
    before one, the point it evaluates at full drive on the finest grid
    (its last attempt at full drive on that grid, else its last converged
    point, carried there; see [`stagedhbnlsolve`](@ref)).
- [`Fallback`](@ref): the last attempt's, the fallback's when it ran,
    with the primary's warning; a primary which does not fall back returns
    its own.
- [`ExternalSolver`](@ref): the `u` its function returned.
Through [`hbcache`](@ref) a point which fails warm and cold returns the
cold attempt's state, and the stored warm start stays as it was.

A solve holds every equation, the current law of a node at a mode, to
`rtol` of the currents its own elements carry, those of its node summed
over the modes, plus `atol`, a current in amperes: each element between
two nodes on the difference of their fluxes, each to ground on its node's,
the inductive, conductive and capacitive ones each in magnitude, a
junction on the root mean square of its current over the period, and the
source. No other equation enters, so a weak part of a circuit is
converged relative to itself whatever a strong part beside it carries. An
equation whose residual is within the rounding of its own terms in the
iteration's precision cannot be evaluated closer and is met there, after
a step."""

"""
    hbnlsolve(w::NTuple{N,Any}, Nharmonics::NTuple{N,Int}, sources,
        circuit, circuitdefs; iterations = 1000,
        Nevaluationharmonics = map(i -> 2i, Nharmonics),
        maxintermodorder = Inf, dc = false, odd = true, even = false,
        rtol = 1e-8, atol = 0.0, method = DEFAULTMETHOD, x0 = nothing,
        keyedarrays = true,
        sensitivitynames = String[], returnoperatingpoint = false,
        frequencywindow = (0, Inf), backend = CPU(), debugJacobian = false,
        returnsystem = false, assemblejacobian = true,
        warnnotconverged = true)

Solve the nonlinear harmonic balance problem of a circuit driven by any
number of strong tones (pumps) at any number of ports, including direct
current biases and flux pumping through a current source and a mutual
inductor. [`hblinsolve`](@ref) linearizes the circuit about the operating
point found here; [`hbsolve`](@ref) runs the two in sequence.

The system is solved in a modified nodal analysis (MNA) formulation in the
node flux basis: the mutually coupled inductors and the ports of
scattering blocks are assigned auxiliary variables, their currents, with
their constitutive relations kept as explicit equations, which is
algebraically equivalent to the nodal formulation wherever the latter is
well posed. Promoting the
coupled inductors keeps the system matrix entries bounded as the coupling
coefficient approaches one, where the nodal inverse inductance entries
diverge as `1/(1-k^2)`. The system is nondimensionalized by the solver
inductance scale `Z0/w0` (see [`calcsolverscale`](@ref)), the geometric
mean port impedance over the geometric mean nonzero drive frequency, so
the residual tolerance `atol` is independent of the unit system and the
auxiliary variables have magnitudes comparable to the node fluxes. One
gauge fixing equation per floating inductive or Josephson subnetwork and
zero frequency mode makes circuits which are singular at direct current in
a purely nodal formulation (nodes or subnetworks with no inductive path to
ground) solvable without workaround inductors; if the net direct current
injected into such a subnetwork is nonzero no periodic solution exists and
an `ArgumentError` is thrown. The reported residual norms are those of the
augmented system, and the returned structure contains only the node fluxes
and the original incidence matrix. Commensurate drive frequencies whose
retained intermodulation products reach (numerically) zero frequency are
rejected with an `ArgumentError`. See `src/circuit/mna.jl`.

# Arguments
- `w::NTuple{N,Any}`: a tuple containing the angular frequencies of the
    strong tones (or pumps) such as (2\\*pi\\*5.0e9,) for a single tone at 5
    GHz and (2\\*pi\\*5.0e9,2\\*pi\\*6.0e9) for a tone at 5 GHz and a tone at
    6 GHz. The frequencies should be non-commensurate. For commensurate
    frequencies, the lowest frequency should be provided here, and the other
    added to `sources` with a mode index equal to the ratio: tones with
    two retained modes at the same frequency, the zero frequency included,
    are refused with an `ArgumentError`, while tones commensurate only
    through modes which are not retained are accepted. A frequency is
    a real number, or a name, as a component value may be, which
    `circuitdefs` gives a number.
- `Nharmonics::NTuple{N,Int}`: the largest absolute harmonic index of each
    tone retained as an unknown, so the modes of the returned solution. The
    length of the tuple must equal the number of non-commensurate tones. The
    nonlinearity is evaluated on the larger `Nevaluationharmonics` grid.
- `sources`: the sources, as named tuples with the fields mode, port and
    current: mode is a tuple of one harmonic index per tone, port is the
    integer port number and current the (complex) current amplitude. Any
    iterable of them is accepted and converted to the canonical
    [`SourceTuple`](@ref) form by [`sourcetable`](@ref). For example:
    [(mode=(1,0),port=1,current=Ip1),(mode=(0,1),port=1,current=Ip2)]
    specifies two pumps where the frequency of the first pump would be
    1\\*wp1 + 0\\*wp2 and the second 0\\*wp1+1\\*wp2 where wp1 is the first
    pump frequency and wp2 is the second pump frequency. Both of the pumps are
    applied to port 1 with currents Ip1 and Ip2, respectively. A source
    drives its current into the port's first terminal (see [`Port`](@ref)).
    A current may be a name, as a component value may be, which
    `circuitdefs` gives a number.
- `circuit`: a typed [`Circuit`](@ref) or a [`CompiledCircuit`](@ref). A
    `Circuit` is compiled with the default node ordering; for another one,
    pass `compile(circuit; sorting = ...)`.
- `circuitdefs`: a dictionary from the symbols or symbolic variables used
    as component values or source currents to their numerical values.
    Optional when every component value and current is numeric.

# Keywords
- `iterations = 1000`: the maximum number of nonlinear solver iterations
    before it returns unconverged; for a [`Staged`](@ref) method, those of
    every solve of its walk together. An [`ExternalSolver`](@ref) given
    none is not called, and its start is held to the tolerance.
- `Nevaluationharmonics = map(i -> 2i, Nharmonics)`: the harmonics
    of each tone on the grid where the nonlinearity is sampled, at least
    `Nharmonics`. The nonlinear products of the retained modes reach
    higher orders, and a grid with `M` harmonics folds order `p` back to
    `p - (2M + 1)` (aliasing). Products of two retained modes reach twice
    `Nharmonics` and fold outside the retained set once the grid is half
    again as large, the three halves rule, but the leading nonlinearity of
    a junction is cubic, and products of three retained modes reach three
    times `Nharmonics`, which the three halves grid folds onto the tone
    itself. Twice the retained set is the default: it dealiases the cubic
    products and leaves the fifth order ones, whose folded contributions
    land outside the retained set. Only the transforms grow, the unknowns
    are the same.
- `maxharmonics`: deprecated and ignored with a warning; `Nharmonics` is
    the retained set and `Nevaluationharmonics` the sampling grid.
- `symfreqvar = nothing`: deprecated, the parameter a frequency dependent
    value was written as an expression in. Write the value as a
    [`FrequencyDependent`](@ref) closure of the frequency instead.
- `frequencywindow = (0, Inf)`: a lower and upper bound, in the units of
    `w`, on the absolute frequency `abs(dot(w, mode))` of the retained
    modes, a truncation by frequency beside the truncations by order; the
    zero frequency mode follows `dc`. See [`truncfreqs`](@ref) for why a
    floor matters on incommensurate tones.
- `maxintermodorder = Inf`: the largest intermodulation order retained. A
    mode which mixes two or more tones is kept when the absolute values of
    its harmonic indices sum to at most this order; every harmonic of a
    single tone is kept up to that tone's cap in `Nharmonics`, whatever
    the order, so for one tone this removes nothing.
- `dc = false`: retain the zero frequency mode. A `CurrentSource`
    component of the netlist is a constant current, which drives this
    mode; a nonzero one without the mode is an error. It drives its current
    through itself from its first terminal to its second: it draws the
    current from the node at its first terminal and delivers it to the
    node at its second, the opposite sense of a port source, which injects
    its current into the port's first (positive) terminal.
- `odd = true`: retain the odd harmonics, which four wave mixing couples
    through.
- `even = false`: retain the even harmonics, which three wave mixing
    couples through.
$(_DOC_FTOL)
$(_DOC_RTOL)
$(_DOC_METHOD)
$(_DOC_NLKWARGS)
$(_DOC_WARNNOTCONVERGED)

# Returns
- `NonlinearHB`: A simple structure to hold the harmonic balance solutions.
    See [`NonlinearHB`](@ref).

# Examples
```jldoctest
circuit = Circuit(
    [:p1 => Port(1; Z0 = :Rleft),
     :l1 => Inductor(:Lm),
     :l2 => Inductor(:Lm),
     :k1 => MutualInductor(:K1, :l1, :l2),
     :cc => Capacitor(:Cc),
     :jj3 => JosephsonJunction(:Lj),
     :jj4 => JosephsonJunction(:Lj),
     :cj => Capacitor(:Cj),
     :gnd => Ground()],
    [[(:p1, 1), (:l1, 1), (:cc, 1)],
     [(:cc, 2), (:l2, 1), (:jj4, 1), (:cj, 1)],
     [(:l2, 2), (:jj3, 1)],
     [(:p1, 2), (:l1, 2), (:jj3, 2), (:jj4, 2), (:cj, 2), (:gnd, 1)]])
circuitdefs = Dict{Symbol,Complex{Float64}}(
    :Lj =>2000e-12,
    :Lm =>10e-12,
    :Cc => 200.0e-15,
    :Cj => 900e-15,
    :Rleft => 50.0,
    :Rright => 50.0,
    :K1 => 0.9,
)

Idc = 50e-5
Ip=0.0001e-6
wp=2*pi*5e9
Npumpmodes = 2
out=hbnlsolve(
    (wp,),
    (Npumpmodes,),
    [
        (mode=(0,),port=1,current=Idc),
        (mode=(1,),port=1,current=Ip),
    ],
    circuit,circuitdefs;dc=true,odd=true,even=false)
# each entry, the direct current fluxes and the much smaller pump ones,
# within what the residual tolerance leaves of the pump ones
all(isapprox.(out.nodeflux[:],
    ComplexF64[15.190313925948457 + 0.0im, 3.0295193148601166e-6 - 1.8979297617655687e-8im, 6.835392097204295 + 0.0im, -2.3940362470180187e-6 + 1.4998131089887555e-8im, -6.835392097216894 + 0.0im, -5.116465430387518e-6 + 3.2053573997775784e-8im];
    rtol = 1e-6))

# output
true
```
"""
function hbnlsolve(w::NTuple{N,Any}, Nharmonics::NTuple{N,Int}, sources,
    circuit::CompilableCircuit, circuitdefs::AbstractDict = Dict{Symbol,Any}();
    kwargs...) where {N}
    # the circuit compiled and the inputs in their canonical forms, so that
    # the solve is compiled once for every way of writing them
    psc = compile(circuit)
    defs = definitiontable(circuitdefs)
    w = tonefrequencies(w, defs)
    # every keyword is the solve's, with its defaults there, handed over
    # through `invokelatest` for the reason `hbsolve` hands over its own
    return Base.invokelatest(hbnlsolve, w, Nharmonics,
        sourcetable(sources, w, defs), psc, defs; kwargs...)
end

"""
    hbnlsolve(w::NTuple{N,Float64}, Nharmonics::NTuple{N,Int},
        sources::Vector{SourceTuple{N}}, psc::CompiledCircuit,
        circuitdefs::Dict{Any,Any}; kwargs...)

The general method on a compiled circuit `psc`, with
the inputs in their canonical forms ([`tonefrequencies`](@ref),
[`sourcetable`](@ref), [`definitiontable`](@ref)): it builds the mode set
and the matrices at its mode count, then solves. It takes every keyword of
the general method.
"""
function hbnlsolve(w::NTuple{N,Float64}, Nharmonics::NTuple{N,Int},
    sources::Vector{SourceTuple{N}}, psc::CompiledCircuit,
    circuitdefs::Dict{Any,Any};
    method::AbstractHBNonlinearSolver = DEFAULTMETHOD, kwargs...) where {N}
    return solvemethod(w, Nharmonics, sources, psc, circuitdefs;
        method = withfallback(method), kwargs...)
end

# The solves of `hbnlsolve` with `method` run as given. Each public method
# of `hbnlsolve` hands over the attempts the caller's method runs
# (`withfallback`), once, where it enters; the attempts of a `Fallback`, the
# stages of a `Staged` and the walk of a `Continuation` reenter here, as do
# `hbsolve` and `hbcache`, which choose the attempts where they enter, and
# the checks which solve a point again with a method of their own.
function solvemethod(w::NTuple{N,Float64}, Nharmonics::NTuple{N,Int},
    sources::Vector{SourceTuple{N}}, psc::CompiledCircuit,
    circuitdefs::Dict{Any,Any}; rtol = 1e-8,
    symfreqvar = nothing,
    iterations = 1000,
    Nevaluationharmonics::NTuple{N,Int} = map(i -> 2i, Nharmonics),
    maxharmonics = nothing,
    frequencywindow = (0, Inf),
    maxintermodorder = Inf, dc::Bool = false, odd::Bool = true,
    even::Bool = false, x0 = nothing, atol = 0.0, ftol = nothing,
    switchofflinesearchtol = nothing, alphamin = nothing,
    factorization = nothing,
    method::AbstractHBNonlinearSolver = DEFAULTMETHOD,
    keyedarrays::Bool = true,
    sensitivitynames::AbstractVector = String[],
    returnoperatingpoint::Bool = false,
    backend = CPU(), debugJacobian = false,
    returnsystem::Bool = false, assemblejacobian::Bool = true,
    warnnotconverged::Bool = true,
    ) where {N}
    # the deprecated symbolic frequency variable and keywords warn
    # together, whichever method solves, and `ftol` is read as `rtol`; in
    # circuit/legacy.jl
    deprecations = String[]
    isnothing(symfreqvar) || (psc = frequencydependentcircuit(psc,
        circuitdefs, symfreqvar, deprecations))
    rtol = deprecatedsolverkeywords(deprecations, rtol; ftol,
        switchofflinesearchtol, alphamin, maxharmonics)
    deprecatedfactorization(deprecations, factorization)
    warndeprecations(deprecations, :hbnlsolve)

    # a `Fallback` with a `Staged` method runs each method as a solve of
    # its own here, the `Staged` one cold, from no drive; any other is
    # composed by the solve of the compiled circuit below. A system handed
    # back is the primary's
    if method isa Fallback && hasstaged(method)
        # a start is refused by a `Staged` primary as by `Staged` alone, and
        # cleared for a `Staged` retry, which starts cold
        method.primary isa Staged && !isnothing(x0) &&
            throw(ArgumentError(STAGEDSTART))
        if !(returnsystem || debugJacobian)
            # bound anew, so that the closure captures no variable this
            # function assigns twice
            return let psc = psc, rtol = rtol
                fallbacksolve(method, iterations) do m, n
                    solvemethod(w, Nharmonics, sources, psc, circuitdefs;
                        rtol, iterations = n, Nevaluationharmonics,
                        frequencywindow, maxintermodorder, dc, odd, even,
                        x0 = m isa Staged ? nothing : x0, atol, method = m,
                        keyedarrays, sensitivitynames, returnoperatingpoint,
                        backend, assemblejacobian, warnnotconverged)
                end
            end
        end
        method = method.primary
    end

    if method isa Staged
        # the continuation builds and warm starts the system of each of its
        # stages itself, so a start, or the system of one solve handed
        # back, has nothing to apply to
        isnothing(x0) || throw(ArgumentError(STAGEDSTART))
        (returnsystem || debugJacobian) && throw(ArgumentError(
            "`returnsystem = true` and `debugJacobian = true` hand back the system of one solve, and `method = Staged()` solves a continuation of systems at its own truncations and drives; build the system with the method of its stages."))
        return stagedhbnlsolve(method, w, Nharmonics, sources, psc,
            circuitdefs; iterations = iterations,
            Nevaluationharmonics = Nevaluationharmonics,
            frequencywindow = frequencywindow,
            maxintermodorder = maxintermodorder, dc = dc, odd = odd,
            even = even, rtol = rtol, atol = atol,
            keyedarrays = keyedarrays,
            sensitivitynames = sensitivitynames,
            returnoperatingpoint = returnoperatingpoint, backend = backend,
            warnnotconverged = warnnotconverged)
    end

    freq, indices = pumpmodeset(w, Nharmonics, Nevaluationharmonics;
        dc = dc, odd = odd, even = even, maxintermodorder = maxintermodorder,
        frequencywindow = frequencywindow)
    Nmodes = length(freq.modes)

    # the matrices at the mode count, whose type depends on the values of
    # the definitions. The solve of the compiled circuit is called through
    # `invokelatest`, a barrier inference does not cross: a plain call is
    # also inferred for the abstract signature (one method matches), the
    # whole solve and each method's path of an instance which never runs
    nm = numericmatrices(psc, circuitdefs; Nmodes = Nmodes)
    return Base.invokelatest(solvemethod, w, sources, freq, indices, psc, nm;
        rtol = rtol,
        iterations = iterations, x0 = initialguess(x0), atol = atol,
        method = method,
        keyedarrays = keyedarrays,
        sensitivitynames = sensitivitynames,
        returnoperatingpoint = returnoperatingpoint,
        backend = backend, debugJacobian = debugJacobian,
        returnsystem = returnsystem,
        assemblejacobian = assemblejacobian,
        warnnotconverged = warnnotconverged,
        )
end

# why a `Staged` method refuses a start point
const STAGEDSTART = "`method = Staged()` warm starts each stage from the last and takes no `x0`; solve with the method of its stages to start from a point."

"""
    pumpmodeset(w, Nharmonics, Nevaluationharmonics; dc = false,
        odd = true, even = false, maxintermodorder = Inf,
        frequencywindow = (0, Inf), retained = Nharmonics)

The modes of a nonlinear (pump) solve and their Fourier indices, as
`(frequencies, indices)`: the modes of the transform grid of
`Nevaluationharmonics` harmonics of each tone of `w` which the
truncations keep, with at most `retained` harmonics of each tone
([`truncfreqs`](@ref)), without their conjugates
([`removeconjfreqs`](@ref)), and their [`fourierindices`](@ref).
`Nevaluationharmonics` must be at least `Nharmonics` in every tone, and is
an `ArgumentError` otherwise; `retained` is `Nharmonics` except on a stage
of a continuation which retains fewer. A truncation which retains no mode
is an `ArgumentError` naming the options which make it.
"""
function pumpmodeset(w::NTuple{N,Real}, Nharmonics::NTuple{N,Int},
        Nevaluationharmonics::NTuple{N,Int}; dc::Bool = false,
        odd::Bool = true, even::Bool = false, maxintermodorder = Inf,
        frequencywindow = (0, Inf),
        retained::NTuple{N,Int} = Nharmonics) where {N}
    all(map(>=, Nevaluationharmonics, Nharmonics)) || throw(ArgumentError(
        lazy"`Nevaluationharmonics` = $(Nevaluationharmonics) must be at least the retained harmonics $(Nharmonics) in every tone."))
    frequencies = removeconjfreqs(truncfreqs(
        calcfreqsrdft(Nevaluationharmonics); dc = dc, odd = odd, even = even,
        maxintermodorder = maxintermodorder, maxharmonics = retained, w = w,
        frequencywindow = frequencywindow))
    isempty(frequencies.modes) && throw(ArgumentError(
        lazy"the truncation retains no mode: at most $(retained) harmonics of each tone, `dc` = $(dc), `odd` = $(odd), `even` = $(even) (`fourwavemixing` and `threewavemixing` of `hbsolve`), `maxintermodorder` = $(maxintermodorder) and `frequencywindow` = $(frequencywindow)."))
    return frequencies, fourierindices(frequencies)
end

"""
    hbnlsolve(w::NTuple{N,Number}, sources, frequencies::Frequencies{N},
        indices::FourierIndices{N}, psc::CompiledCircuit,
        nm::CircuitMatrices; kwargs...)

The nonlinear harmonic balance solve on an already compiled circuit `psc`
with its matrices `nm`, at the mode set `frequencies` with
its Fourier indices `indices`. It takes every keyword
of the general method except the ones which describe the mode set
(`Nharmonics`, `Nevaluationharmonics`, `maxintermodorder`,
`frequencywindow`, `dc`, `odd`, `even`) and the deprecated ones (`ftol`,
`switchofflinesearchtol`, `alphamin`, `factorization`, `maxharmonics` and
`symfreqvar`), and it does not accept `method = Staged()`, whose
continuation builds each stage's own system. It takes one keyword the
general method does not: `reuse = nothing`, an [`HBReuse`](@ref) which a
solve fills and every later solve of the same topology, mode grid, tone
frequencies, precision and backend rebinds (a mismatch is an
`ArgumentError`); an [`ExternalSolver`](@ref) ignores it. It is refused with
`returnsystem = true` and `debugJacobian = true`, whose system would be
rebound under the caller.

# Examples
```jldoctest
circuit = Circuit(
    [:p1 => Port(1; Z0 = :Rleft),
     :l1 => Inductor(:Lm),
     :l2 => Inductor(:Lm),
     :k1 => MutualInductor(:K1, :l1, :l2),
     :cc => Capacitor(:Cc),
     :jj3 => JosephsonJunction(:Lj),
     :jj4 => JosephsonJunction(:Lj),
     :cj => Capacitor(:Cj),
     :gnd => Ground()],
    [[(:p1, 1), (:l1, 1), (:cc, 1)],
     [(:cc, 2), (:l2, 1), (:jj4, 1), (:cj, 1)],
     [(:l2, 2), (:jj3, 1)],
     [(:p1, 2), (:l1, 2), (:jj3, 2), (:jj4, 2), (:cj, 2), (:gnd, 1)]])
circuitdefs = Dict{Symbol,Complex{Float64}}(
    :Lj =>2000e-12,
    :Lm =>10e-12,
    :Cc => 200.0e-15,
    :Cj => 900e-15,
    :Rleft => 50.0,
    :Rright => 50.0,
    :K1 => 0.9,
)

Idc = 50e-5
Ip=0.0001e-6
wp=2*pi*5e9
Nharmonics = (2,)
frequencies = JosephsonCircuits.removeconjfreqs(
    JosephsonCircuits.truncfreqs(
        JosephsonCircuits.calcfreqsrdft(Nharmonics),
        dc=true, odd=true, even=false, maxintermodorder=Inf,
    )
)
fi = JosephsonCircuits.fourierindices(frequencies)
Nmodes = length(frequencies.modes)
psc = JosephsonCircuits.compile(circuit)
nm = JosephsonCircuits.numericmatrices(psc, circuitdefs, Nmodes = Nmodes)

out=hbnlsolve(
    (wp,),
    [
        (mode=(0,),port=1,current=Idc),
        (mode=(1,),port=1,current=Ip),
    ],
    frequencies, fi, psc, nm)
# each entry, the direct current fluxes and the much smaller pump ones,
# within what the residual tolerance leaves of the pump ones
all(isapprox.(out.nodeflux[:],
    ComplexF64[15.190313925948457 + 0.0im, 3.029519314860909e-6 - 1.8979297619056064e-8im, 6.835392097204296 + 0.0im, -2.394036246881364e-6 + 1.4998130573195207e-8im, -6.835392097216894 + 0.0im, -5.116465430251802e-6 + 3.2053573482853094e-8im];
    rtol = 1e-6))

# output
true
```

See the general [`hbnlsolve`](@ref) docstring for the formulation and the
keywords.
"""
function hbnlsolve(w::NTuple{N,Number}, sources, frequencies::Frequencies{N},
    indices::FourierIndices{N}, psc::CompiledCircuit,
    nm::CircuitMatrices; x0 = nothing, kwargs...) where {N}
    return hbnlsolve(tonefrequencies(w), sourcetable(sources, w), frequencies,
        indices, psc, nm; x0 = initialguess(x0), kwargs...)
end

function hbnlsolve(w::NTuple{N,Float64}, sources::Vector{SourceTuple{N}},
    frequencies::Frequencies{N}, indices::FourierIndices{N},
    psc::CompiledCircuit, nm::CircuitMatrices;
    method::AbstractHBNonlinearSolver = DEFAULTMETHOD, kwargs...) where {N}
    return solvemethod(w, sources, frequencies, indices, psc, nm;
        method = withfallback(method), kwargs...)
end

function solvemethod(w::NTuple{N,Float64}, sources::Vector{SourceTuple{N}},
    frequencies::Frequencies{N}, indices::FourierIndices{N},
    psc::CompiledCircuit, nm::CircuitMatrices;
    iterations = 1000, x0::Vector{ComplexF64} = ComplexF64[],
    rtol = 1e-8, atol = 0.0,
    method::AbstractHBNonlinearSolver = DEFAULTMETHOD,
    keyedarrays::Bool = true,
    sensitivitynames::AbstractVector = String[],
    returnoperatingpoint::Bool = false,
    backend = CPU(), debugJacobian = false,
    returnsystem::Bool = false, assemblejacobian::Bool = true,
    reuse::Union{Nothing,HBReuse} = nothing,
    warnnotconverged::Bool = true, driver = nothing,
    ) where {N}

    method isa Staged && throw(ArgumentError(
        "a `Staged` method is solved by the general `hbnlsolve` method, which builds each stage's system."))
    method isa Fallback && hasstaged(method) && throw(ArgumentError(
        "a `Fallback` with a `Staged` method is solved by the general `hbnlsolve` method or `hbsolve`, which build each stage's system."))
    # a `Fallback` runs each of its methods as a solve of its own from the
    # start point `x0`, and a system handed back is the primary's, whose
    # solve is behind the barrier below, so that nothing past this branch is
    # compiled for a `Fallback`. A retry which cannot solve with what the
    # primary's reuse holds (`sharesreuse`) builds its own, so that the
    # reuse stays the primary's for the next point
    if method isa Fallback
        primary = method.primary
        (returnsystem || debugJacobian) && return Base.invokelatest(solvemethod,
            w, sources, frequencies, indices, psc, nm; iterations, x0, atol, rtol,
            method = primary, keyedarrays, sensitivitynames, returnoperatingpoint,
            backend, debugJacobian, returnsystem, assemblejacobian, reuse,
            warnnotconverged, driver)
        return fallbacksolve(method, iterations) do m, n
            Base.invokelatest(solvemethod, w, sources, frequencies, indices, psc, nm;
                iterations = n, x0, atol, rtol, method = m, keyedarrays,
                sensitivitynames, returnoperatingpoint, backend,
                assemblejacobian, warnnotconverged,
                reuse = sharesreuse(primary, m, backend) ? reuse : nothing)
        end
    end
    # a `Continuation` walks the drive on the system of its inner
    # Newton-Krylov method, which this function solves with the walk as its
    # driver. The walk's solve is handed over through `invokelatest`, a
    # barrier inference does not cross, so that a solve of another method
    # inferred with its method unknown does not compile the walk
    method isa Continuation && return Base.invokelatest(solvemethod, w, sources,
        frequencies, indices, psc, nm; iterations, x0, atol, rtol,
        method = method.inner,
        keyedarrays, sensitivitynames, returnoperatingpoint, backend,
        debugJacobian, returnsystem, assemblejacobian, reuse,
        warnnotconverged, driver = ContinuationRun(method.path, 0.0, 1.0))
    # the problem object an external solver is handed lives on the host
    method isa ExternalSolver && !(backend isa CPU) && throw(ArgumentError(
        lazy"an `ExternalSolver` is handed the problem on the host, and `backend` = $(backend) is not; solve it with the default `backend = CPU()`."))
    # the system handed back is the caller's, and a reuse would rebind it
    # under them at its next solve
    !isnothing(reuse) && (returnsystem || debugJacobian) && throw(ArgumentError(
        "`returnsystem = true` and `debugJacobian = true` hand the system back, which a reuse would rebind at its next solve; build it without `reuse`."))
    precision = solverprecision(method)
    # the sparse factorization of the direct method, chosen for where the
    # solve runs when none is given
    directfactorization = something(
        method isa Newton ? method.factorization : nothing,
        defaultfactorization(backend))
    method isa Newton && !(backend isa CPU) &&
        directfactorization isa CUDSSFactorization && !cudssloaded() &&
        throw(ArgumentError(
            "`Newton()` on a device factorizes with cuDSS (CUDSSFactorization), which needs CUDSS.jl, which is not loaded: load it (`using CUDSS`), solve with the default `method`, Newton-Krylov (`Fallback(NewtonKrylov(), NewtonKrylov(linesearch = Backtracking(model = :merit)))`), whose structured factors need CUDA.jl alone, or solve on the host (`backend = CPU()`)."))

    # what the method asks of the setup: which Jacobians are assembled and
    # whether a previous solve's objects are taken over; see
    # `nonlinearsetup`
    reusing = !isnothing(reuse) && !(method isa ExternalSolver)
    # A problem returned to the caller never enters the nonlinear solver.
    needjx = !returnsystem && debugJacobian
    needjr = returnsystem ? assemblejacobian :
        (method isa Newton || debugJacobian || returnoperatingpoint ||
        (method isa ExternalSolver && assemblejacobian))
    atol >= 0 || throw(ArgumentError(lazy"`atol` = $(atol) must be nonnegative."))
    0 <= rtol < Inf || throw(ArgumentError(
        lazy"`rtol` = $(rtol) must be finite and nonnegative."))
    # fail immediately, with the actual cause, if any component value
    # still depends on a parameter which was not assigned a numerical
    # value in circuitdefs (a frequency dependent value carries a closure
    # rather than a parameter and is accepted)
    checkcomponentvaluesdefined(psc.componentnames, nm.vvn)
    # the pump solve takes no sensitivities, and refuses a component name
    # the circuit does not have as every entry point does
    foreach(n -> componentindex(psc, n), sensitivitynames)
    m = nonlinearmatrices(nm, w, psc.componenttypes,
        calcmodefreqs(w, frequencies.modes))
    # a reused system bound from these inputs keeps its numbers; the
    # record holds none while the setup binds, and these once it has
    samebound = reusing && sameinputs(reuse.bound, nm, frequencies, sources, w)
    reusing && recordinputs!(reuse)
    s = nonlinearsetup(w, sources, frequencies, indices, psc, m, x0,
        backend, precision, reusing ? reuse : nothing;
        needjx = needjx, needjr = needjr, samebound = samebound)
    reusing && recordinputs!(reuse, nm, frequencies, sources, w)
    (; sys, x, F, xr, Fr, modelayout, Jx, Jr, complexjacobianplan,
        realjacobianplan, canonwork, dcplan, dcsol, dcexplicit,
        bnm, bnmsource, Lscale, gaugeindices, floatingcomponents,
        subnetworks, coupledbranches, Nnodal, wmodes, wmodesm, wmodes2m, parts,
        Amatrixindices, Ljb, Ljbm, Lb, Rbnmout, invLnm, Gnm, Cnm, Nmodes,
        Nbranches, phimatrix, relations, modes, portindices, portnumbers,
        portimpedances, nodeindices, componenttypes, Nnodes, fj!,
        fjreal!) = s

    # the canonical Jacobian is assembled as a host `SparseMatrixCSC`; on a
    # device backend `Jr` is not one, and there is no device assembly yet
    if dcexplicit && method isa Newton && !(backend isa CPU)
        throw(ArgumentError("a circuit which injects direct current is solved with an assembled canonical Jacobian under `Newton()`, and that assembly is host only. Use `NewtonKrylov()` on this backend, which is matrix free, or run `Newton()` on the CPU."))
    end

    # Each equation is held to `rtol` of the currents its own elements
    # carry, those of its node over the modes, plus `atol`, a current in
    # amperes, in the units of the equations, and to the rounding of its
    # own terms in the precision the iteration evaluates the residual in
    # (`HBResidualScale`): no other equation, no norm of the source and no
    # scale of the system enters its verdict. A continuation holds each of
    # its points to the scale at that point's drive.
    scale = HBResidualScale(sys, Nnodal, Nmodes, subnetworks; rtol,
        atol = atol*currentscale(Lscale))
    isnothing(canonwork) || (scale = CanonicalResidualScale(scale, canonwork))

    # use this for debugging purposes to return the residual and Jacobian
    # functions along with the ingredients from which the Jacobians are
    # assembled, so reference implementations can be constructed, eg. in the
    # tests.
    if returnsystem
        # Everything an external solver needs, without solving: the
        # evaluation object, the initial value, the real representation
        # layout, and the assembled real Jacobian if it was asked for.
        return (sys=sys, xr=xr, Fr=Fr, modelayout=modelayout,
            Jr=(assemblejacobian ? Jr : nothing), Nnodal=Nnodal,
            dcplan=dcplan, dcsol=dcsol, bnmsource=bnmsource,
            # with direct current active `sys` alone is not the system: the
            # average voltages and the blocks' zero frequency rows are here
            canonicalwork=canonwork, dcexplicit=dcexplicit,
            frequencies=frequencies,
            # the structure the preconditioner of the problem reads
            parts..., Ljb=Ljb, Lscale=Lscale, invLnm=invLnm, Gnm=Gnm,
            Cnm=Cnm,
            # the scale a solve would hold its root to, and the norm of
            # the residual it asks for at the start point
            scale=scale,
            atol=starttolerance(scale, fjreal!, canonwork, xr, backend, precision))
    end
    if debugJacobian
        return (F=F, x=x, Fr=Fr, xr=xr, Jx=Jx, Jr=Jr, fj=fj!, fjreal=fjreal!,
            canonicalwork=canonwork, dcexplicit=dcexplicit,
            sys=sys, Nnodal=Nnodal,
            gaugeindices=gaugeindices, floatingcomponents=floatingcomponents,
            coupledbranches=coupledbranches,
            complexjacobianplan=complexjacobianplan,
            realjacobianplan=realjacobianplan, phimatrix=phimatrix,
            cosphimatrix=(x -> (setpoint!(sys, x); cosphimatrix(sys))),
            modelayout=modelayout, Amatrixindices=Amatrixindices,
            modes=modes, parts..., Ljb=Ljb, Ljbm=Ljbm, Lscale=Lscale,
            invLnm=invLnm, Gnm=Gnm, Cnm=Cnm, wmodesm=wmodesm,
            wmodes2m=wmodes2m)
    end

    # The direct method factorizes into a cache which a reuse carries to
    # the next point, with the fill reducing ordering chosen for the
    # Jacobian's pattern and the last factorization's symbolic analysis
    # with the node blocks of the Jacobian, whose graph the ordering takes:
    # every mode of a node, its real and imaginary parts and the real part
    # alone of a self conjugate mode
    nscalar = isnothing(canonwork) ? 0 : canonicaldim(canonwork.layout) - modelayout.rdim
    directfactorization = factorizationlayout(directfactorization,
        modelayout; nscalar, backend, paired = parts.paired)
    nodeblock = !isnothing(canonwork) ? 1 : noderows(modelayout)
    direct = method isa Newton
    factorizationcache = if !reusing || !direct
        FactorizationCache(; blocksize = nodeblock)
    elseif isnothing(reuse.factorization)
        reuse.factorization = FactorizationCache(; blocksize = nodeblock)
    else
        reuse.factorization
    end
    finished = false
    # the setup's objects are not inferred here: each method is called
    # through `invokelatest`, on their own types
    info, dccanonical = try
        solved = if method isa Newton
            Base.invokelatest(solvenewton!, method; x, F, xr, Fr, modelayout, Jr, canonwork,
                fjreal!, backend, iterations, scale,
                directfactorization, factorizationcache,
                reuse = reusing ? reuse : nothing)
        elseif method isa NewtonKrylov
            Base.invokelatest(solvenewtonkrylov!, method; sys, x, F, xr, Fr, modelayout,
                canonwork, parts, fjreal!, backend, iterations, scale,
                reuse = reusing ? reuse : nothing, precision,
                recoveryshift = RECOVERYSHIFT*Float64(first(w)), driver)
        elseif method isa ExternalSolver
            Base.invokelatest(solveexternal!, method; sys, x, F, xr, Fr, modelayout, Jr,
                canonwork, parts, backend, iterations, scale)
        else
            throw(ArgumentError("Method $(method) is not defined."))
        end
        finished = true
        solved
    finally
        # the direct method's factors, which no reuse carries to another
        # point, given back however the solve ends (see `releasefactors!`)
        direct && !reusing && releaseeach!((factorizationcache,), finished)
    end
    # the converged canonical state of an explicit direct current block is
    # the point the whole system is differentiated at, and its average
    # voltages are the direct current solution; without the block every
    # average voltage sits at the zero the setup gave it
    isnothing(dccanonical) || (dcsol = dcsolutionfrom(dcplan,
        dccanonical[voltagerange(canonwork.layout)]))

    if !info.converged && warnnotconverged
        @warn lazy"Solver did not converge: $(stallmessage(info))."
    end
    info.converged && warnnotconverged &&
        acceptjunctions(sys, x, Ljb, wmodes, psc)
    nodeflux, S = pumpoutputs(x, Nnodal, sources, modes, portindices,
        portnumbers, portimpedances, nodeindices, componenttypes, wmodes,
        psc.nodenames, keyedarrays)
    operatingpoint = returnoperatingpoint ? Base.invokelatest(solveoperatingpoint, sys, x, Jr,
        phimatrix, reusing, Nbranches, bnm, relations, dccanonical, canonwork,
        modelayout, Lscale, wmodes, Nmodes) : nothing
    solverinfo = SolverInfo(AbstractStageInfo[info], info.normresidual[1],
        info.normresidual[end], info.converged, NaN, rtol, atol, precision)
    # the branch vectors are those of the circuit matrices handed in, which
    # a cache refills in place at its next point, so the solution holds
    # copies; the incidence matrix is topology and never written, nor are
    # the tables of the compiled circuit, while the data its relations and
    # blocks hold by reference is hashed as the solve found it
    return NonlinearHB(w, frequencies, nodeflux, Rbnmout, copy(Ljb), copy(Lb),
        copy(Ljbm), Nmodes, Nbranches, psc.nodenames, portnumbers, modes, S,
        solverinfo, operatingpoint, dcvoltages(dcsol, psc.nodenames, keyedarrays),
        copy(sources), scatteringblockcurrents(x, psc, Nmodes, Lscale), psc,
        equationhashes(psc))
end

"""
    fallbacksolve(solve, m::Fallback, iterations)

The solve of a [`Fallback`](@ref): `solve(method, n)` with the primary
within `iterations` Newton steps, and, when it stalled after a damped step
(`fallsback`), with the fallback from the start point within the steps
left, a fallback which is a `Fallback` itself by this function, so that
`solve` is handed plain methods only. The messages of each attempt are
held until it is known which is the outcome (`HeldMessages`): the
fallback's when it converged, otherwise the primary's, whose reason the
solve reports; an attempt which throws is the outcome, and its messages
are released before the error goes on. The record holds every attempt, the primary's first, and
the residual at the start point the primary began from.
"""
function fallbacksolve(solve, m::Fallback, iterations)
    held = HeldMessages(Base.CoreLogging.current_logger())
    attempt = withheld(() -> solve(m.primary, iterations), held)
    if !fallsback(attempt.solverinfo, iterations)
        release!(held)
        return attempt
    end
    heldagain = HeldMessages(Base.CoreLogging.current_logger())
    again = withheld(heldagain) do
        left = iterations - stepsof(attempt.solverinfo)
        m.fallback isa Fallback ? fallbacksolve(solve, m.fallback, left) :
            solve(m.fallback, left)
    end
    release!(again.solverinfo.converged ? heldagain : held)
    si = again.solverinfo
    prepend!(si.stages, attempt.solverinfo.stages)
    return withsolverinfo(again, SolverInfo(si.stages,
        attempt.solverinfo.initialresidual, si.finalresidual, si.converged,
        si.sourcefold, si.rtol, si.atol, si.precision))
end

# the solution `out` with the record `si` in place of its own
function withsolverinfo(out, si::SolverInfo)
    names = fieldnames(typeof(out))
    vals = Any[getfield(out, f) for f in names]
    vals[findfirst(==(:solverinfo), names)] = si
    return typeof(out)(vals...)
end

"""
    sharesreuse(primary, m, backend)

Whether the method `m` of a [`Fallback`](@ref) solves with the
[`HBReuse`](@ref) its `primary` fills on `backend`: a system in the same
precision, and under two [`NewtonKrylov`](@ref) methods a Krylov workspace
of the same restart length, under two [`Newton`](@ref) methods
factorizations of the same type. Every other retry builds what it solves
with afresh, and the reuse keeps the primary's for the next point.
"""
function sharesreuse(primary::AbstractHBNonlinearSolver,
        m::AbstractHBNonlinearSolver, backend)
    solverprecision(primary) == solverprecision(m) || return false
    primary isa NewtonKrylov && m isa NewtonKrylov &&
        return restartlength(primary.linearsolver) ==
            restartlength(m.linearsolver)
    factorizationof(n) = something(n.factorization, defaultfactorization(backend))
    primary isa Newton && m isa Newton &&
        return typeof(factorizationof(primary)) == typeof(factorizationof(m))
    return true
end

"""
    currentscale(Lscale)

The factor from a current in amperes to the units of the equations, in
which a current `I` is `Lscale*I/phi0` (see [`calcsolverscale`](@ref)); a
circuit with no scale to take leaves its equations as they are.
"""
function currentscale(Lscale)
    L = abs(float(real(Lscale)))
    return (isfinite(L) && L > 0 ? L : 1.0)/phi0
end

"""
    starttolerance(scale, fjreal!, canonwork, xr, backend, precision)

The norm the residual would have at the start point `xr` with its largest
equation at its tolerance under `scale` ([`normtolerance`](@ref)): the
tolerance of a solver which measures the norm of the residual, as the
problem interface hands one out.
"""
function starttolerance(scale, fjreal!, canonwork, xr, backend, precision)
    xb = tobackend(backend, convert(Vector{precision}, xr))
    u, f! = if isnothing(canonwork)
        xb, fjreal!
    else
        L = canonwork.layout
        uc = fill!(similar(xb, canonicaldim(L)), 0)
        gathercanonical!(uc, xb, L)
        uc, canonicalresidual(fjreal!, canonwork)
    end
    F = similar(u)
    f!(F, nothing, u)
    rowverdict(scale, F, u)
    return normtolerance(scale, norm(F), false)
end

"""
    nonlinearmatrices(nm::CircuitMatrices, w, componenttypes, wmodes)

The linear term of the nonlinear solve from the circuit matrices `nm`: the
solver scale (see [`calcsolverscale`](@ref)) and the reference impedance
`Z0` it is built on, and the capacitance,
conductance and inverse inductance matrices with the mode frequencies
`wmodes` resolved in frequency dependent values, the entries of the
negative frequency modes conjugated and the rows scaled, as
`SparseMatrixCSC{ComplexF64,Int}` whatever the element types of `nm`; the
branch vectors and the port lists come along. A stage of its own in front
of [`nonlinearsetup`](@ref), so that the setup and everything after it is
compiled once for every way the circuit's values were typed rather than
once per combination of them.
"""
function nonlinearmatrices(nm::CircuitMatrices, w, componenttypes, wmodes)
    # if there are no inductors, then Lmean will be zero so set it to be one
    Lscale = iszero(nm.Lmean) ? one(nm.Lmean) : nm.Lmean
    # Nondimensionalize with the solver inductance scale Z0/w0 (see
    # `calcsolverscale`): the scaled entries are of order one for circuits
    # driven near their characteristic impedance and frequency, and `atol`
    # is independent of the unit system. The scale multiplies rows only, so
    # the node fluxes and all physical outputs are unchanged.
    # a real number of one type, so that what is built from it is compiled
    # once
    Lscale = Float64(calcsolverscale(w, componenttypes, nm.vvn, nm.portimpedances,
        Lscale))
    # the reference impedance of that scale, the scale at a unit frequency,
    # in which the direct current classification measures its voltages
    Z0 = Float64(calcsolverscale((1.0,), componenttypes, nm.vvn,
        nm.portimpedances, 1.0))
    # the frequency dependent components at the mode frequencies, added to
    # the matrices which hold them open; the result is complex whatever the
    # input, each function evaluated once a mode for the three
    fd = nm.frequencydependent
    table = providertable(fd, wmodes)
    Cnm = freqsubst(nm.Cnm, fd, TERM_CAPACITANCE, wmodes, table)
    Gnm = freqsubst(nm.Gnm, fd, TERM_CONDUCTANCE, wmodes, table)
    invLnm = freqsubst(nm.invLnm, fd, TERM_INVINDUCTANCE, wmodes, table)
    # take the complex conjugate of the terms associated with modes with
    # negative frequencies. this is the same operation hblinsolve performs
    # with sparseaddconjsubst!. these matrices are used in both the residual
    # and the Jacobian.
    conjnegfreq!(Cnm, wmodes)
    conjnegfreq!(Gnm, wmodes)
    conjnegfreq!(invLnm, wmodes)
    # scale the matrices for numerical reasons
    rmul!(Cnm, Lscale)
    rmul!(Gnm, Lscale)
    rmul!(invLnm, Lscale)
    return (; Ljb = nm.Ljb, Ljbm = nm.Ljbm, Rbnm = nm.Rbnm, Lb = nm.Lb,
        Lc = nm.Lc, coupledbranches = nm.coupledbranches, Cnm, Gnm,
        invLnm, Lscale, Z0, wmodes, portindices = nm.portindices,
        portnumbers = nm.portnumbers,
        portimpedances = Vector{Any}(nm.portimpedances), vvn = nm.vvn)
end

"""
    nonlinearsetup(w, sources, frequencies, indices, psc, m, x0,
        backend, precision, reuse; needjx, needjr, samebound = false)

Everything the nonlinear solve of [`hbnlsolve`](@ref) needs before a
method is applied: the mode frequencies and the checks on them, the
scaled and frequency substituted linear term, the modified nodal analysis
augmentation with its direct current block, the initial value in the real
representation, the assembled Jacobians the method asked for (`needjx`
the complex one on the host, `needjr` the real one), the [`HBSystem`](@ref) with its residual closures `fj!` and
`fjreal!`, and the canonical work of an explicit direct current block.
`reuse` is an [`HBReuse`](@ref) whose objects are taken over, or `nothing`;
with `samebound`, which the caller decides from the record of the inputs
the reused system was bound from ([`sameinputs`](@ref)), the system keeps
its numbers rather than being rebound.

Returned as a named tuple, whose fields the solve and the outputs stages
read by name; it is the seam between them. This stage depends on the tone
count, the matrices, the precision, the backend and the reuse, and not on
the method, so a solve with a different method compiles it again only when
one of those differs.
"""
function nonlinearsetup(w::NTuple{N,Float64}, sources::Vector{SourceTuple{N}},
    frequencies::Frequencies{N}, indices::FourierIndices{N},
    psc::CompiledCircuit, m,
    x0::Vector{ComplexF64}, backend, precision::Type{<:AbstractFloat},
    reuse::Union{Nothing,HBReuse}; needjx::Bool, needjr::Bool,
    samebound::Bool = false) where {N}

    # the topology every stage below reads, built once
    sn = subnetworks(psc, m.vvn; zerofrequency = any(iszero, m.wmodes))
    checkisolatedsubnetworks(psc, sn)
    # Reject non-finite inputs up front: the frequency and source checks
    # below compare against bounds built from these values, and an infinite
    # or NaN value would pass or fail those comparisons silently.
    all(isfinite, w) || throw(ArgumentError("All drive frequencies must be finite."))
    for source in sources
        if !isfinite(abs(source[:current]))
            throw(ArgumentError("All source currents must be finite."))
        end
    end
    reusing = !isnothing(reuse)
    # The index maps a reuse holds are those of the modes it was first
    # built for, so it serves those modes and no others. Other tone
    # frequencies on the same modes retune it: the mode frequencies are
    # values of the linear term, refilled with the rest, as long as no
    # mode's frequency changes its sign, which decides whether the mode is
    # conjugated. The tone frequencies are recorded once the linear term
    # holds them, below, so that a setup which fails before leaves the
    # reuse as it was and the next solve retunes it.
    retune = false
    if reusing
        if !isnothing(reuse.modes) && reuse.modes != frequencies.modes
            throwreusemodes(reuse.modes, frequencies.modes)
        elseif !isnothing(reuse.linear) && reuse.w != w
            checkretune(reuse.w, w, frequencies.modes, m.wmodes)
            retune = true
        end
    end
    # the linear term and the branch vectors, from `nonlinearmatrices`
    (; Ljb, Ljbm, Rbnm, Lb, Lc, coupledbranches, Cnm, Gnm, invLnm, Lscale,
        Z0, portindices, portnumbers, portimpedances, vvn) = m
    # the nonlinearity is written for real junction inductances, and every
    # method builds its structures from them below, so a complex one is
    # refused here
    isempty(Ljb.nzval) || all(isreal, Ljb.nzval) || throw(ArgumentError(
        "A Josephson junction has a complex inductance; the harmonic balance solve requires real Josephson inductances."))
    any(iszero, m.wmodes) &&
        checkdcinductances(psc.componenttypes, psc.componentnames, vvn)

    Nw = frequencies.Nw
    modes = frequencies.modes

    freqindexmap = indices.vectomatmap
    conjsourceindices = indices.conjsourceindices
    conjtargetindices = indices.conjtargetindices
    Amatrixmodes = indices.hbmatmodes
    Amatrixconjindices = indices.hbconjmatindices
    # The harmonic balance residual is computed with cyclic Fourier
    # transforms, so its exact Jacobian couples modes whose differences
    # alias back onto the sampled grid; hbmatindices with `alias = true`
    # includes those couplings (the sum couplings of `hbconjmatindices`
    # always alias). The exact real Jacobian of `Newton()` is assembled from
    # the aliased difference indices, so it is the exact derivative of the
    # residual for multi-tone problems as well, matching the matrix free
    # Jacobian-vector products of HBSystem. The complex holomorphic
    # Jacobian `debugJacobian` returns keeps the truncated (non-aliased)
    # indices. Both place the mode differences on the untruncated grid of
    # the transform.
    grid = fullmodeaxes(frequencies)
    Amatrixindices = needjx ? differenceindices(grid, frequencies.Nt, Amatrixmodes, false) : nothing
    # what a previous solve of this circuit built and this one takes over;
    # see `HBReuse`
    Amatrixindicesaliased = if reusing && !isnothing(reuse.indicesaliased)
        reuse.indicesaliased
    else
        a = FourierPairMap(frequencies, false, Amatrixmodes.modes)
        if reusing
            reuse.indicesaliased = a
            reuse.modes = frequencies.modes
        end
        a
    end

    Nmodes = length(modes)
    wmodes = m.wmodes

    # Only the all-zero mode tuple may have zero frequency: it is exactly
    # 0.0 by construction, which is what the `iszero` tests of the gauge
    # fixing and source checks rely on. Any other mode whose frequency
    # cancels to zero, or to within roundoff (commensurate drives), would
    # duplicate the direct current coordinate with different conjugacy
    # assumptions and give vanishing capacitor and resistor stamps, so it
    # is rejected here rather than allowed to form a singular system.
    for m in 1:Nmodes
        if any(!iszero, modes[m])
            terms = [float(real(modes[m][j]*w[j])) for j in eachindex(w)]
            if isnumericallyzero(wmodes[m], terms)
                throw(ArgumentError("The mode tuple $(modes[m]) has a "*
                    "(numerically) zero physical frequency for the drive "*
                    "frequencies $(w) rad/s, so it would duplicate "*
                    "the DC coordinate: the drive frequencies are "*
                    "commensurate at the retained intermodulation order. "*
                    "Choose incommensurate drive frequencies (for example "*
                    "by a small offset) or reduce the number of "*
                    "harmonics."))
            end
        end
    end
    # The zero frequency is the special case of two retained modes at one
    # frequency, which independent tones would carry as two unknowns where
    # the periodic state of commensurate tones has one, so the pair is
    # refused; the modes stand for their conjugates, so opposite
    # frequencies coincide too.
    checkcoincidentmodes(modes, w; conjugates = true)

    # extract the elements we need
    Nnodes = psc.Nnodes
    componentnames = psc.componentnames
    componentnamedict = psc.componentnamedict
    componenttypes = psc.componenttypes
    nodeindices = psc.nodeindices
    topology = psc.topology
    Nbranches = topology.Nbranches
    # the current-phase relation of every junction, in the order of the
    # junction axis of the time domain arrays. `nothing` when they are all
    # the sinusoidal Josephson relation, which is the path the system takes
    # unchanged
    relations = calcjunctionrelations(componenttypes, nodeindices,
        psc.junctioncprs, topology.edge2indexdict, Ljb)
    edge2indexdict = topology.edge2indexdict

    # calculate the source terms in the branch basis, and the constant
    # current sources of the netlist on the zero frequency mode
    bbm = calcsources(modes, sources, portindices, portnumbers,
        nodeindices, edge2indexdict, Lscale, Nnodes, Nbranches, Nmodes)
    addconstantsources!(bbm, componenttypes, componentnames, nodeindices,
        vvn, topology, modes, Lscale, Nmodes)

    # convert from the node basis to the branch basis
    bnm = transpose(Rbnm)*bbm

    # calculate the dimensions of the array which holds the frequency
    # domain information for the fourier transform
    Nwtuple = NTuple{length(Nw)+1,Int}((Nw..., length(Ljb.nzval)))

    # create an array to hold the frequency domain data for the
    # fourier transform
    # on the backend: the time domain array and every workspace of the system
    # derive from it with similar, so they follow it there.
    # a reused system already holds this array, its time domain twin and
    # the plans, and they are read from it below rather than allocated
    reusesys = reusing && !isnothing(reuse.sys)
    heldphimatrix, heldrealplan = reusesys ?
        reusedparts(reuse.sys, Nwtuple, precision, backend) :
        (nothing, nothing)
    phimatrix, phimatrixtd, irfftplan, rfftplan = if reusesys
        heldphimatrix, nothing, nothing, nothing
    else
        pm = tobackend(backend, zeros(Complex{precision}, Nwtuple))
        # create an array to hold the time domain data for the RFFT. also
        # generate the plans, which come from the package extension on a
        # device backend.
        (pm, plan_applynl(pm, backend)...)
    end

    # the number of frequency entries per Josephson junction in phimatrix
    Nfreq = prod(i -> Nwtuple[i], 1:length(Nwtuple)-1; init = 1)

    x = if isempty(x0)
        zeros(Complex{Float64}, (Nnodes-1)*Nmodes)
    else
        copy(x0)
    end
    # substitute in the mode frequencies for components which have frequency
    # defined symbolically.
    # The inductors which participate in mutual coupling are promoted to
    # auxiliary current variables by the modified nodal analysis
    # formulation below, instead of being eliminated through the inverse of
    # their inductance matrix: the inverse inductance entries of the nodal
    # formulation diverge as 1/(1-k^2) as the coupling coefficient k
    # approaches one (and do not exist at |k| = 1), while the inductance
    # entries of the promoted constitutive equations remain bounded.
    # numericmatrices already leaves the coupled inductors out of the
    # inverse inductance matrix, and gives the branch of each.

    # Set up the modified nodal analysis (MNA) formulation, which assigns
    # auxiliary branch current variables to the port resistors, keeping their
    # constitutive relations as explicit equations, and adds one gauge
    # fixing equation per floating component of the static flux-stiffness
    # graph and zero-frequency mode. Eliminating the auxiliary variables
    # recovers the nodal equations exactly, so the results are identical
    # whenever the nodal formulation is well posed. Because the MNA
    # equations are linear, the whole augmentation reduces to padding the
    # incidence matrix with empty columns and folding the constant matrix
    # Amna into the static linear term, after which the plan machinery,
    # HBSystem, and the solvers operate on the augmented system unchanged.
    # See circuit/mna.jl for details.
    Rbnmout = Rbnm
    Nnodal = (Nnodes-1)*Nmodes
    # the auxiliary unknowns: the currents of the mutually coupled
    # inductors and the port currents of the scattering blocks; resistors
    # are node conductances, which is algebraically identical to carrying
    # their currents and keeps the system smaller
    Nauxscattering = countscatteringports(psc)*Nmodes
    Naux = length(coupledbranches)*Nmodes + Nauxscattering
    # gauge fixing is based on the connected components of the static
    # flux-stiffness graph (edges are inductors and Josephson junctions),
    # which handles floating inductive and Josephson subnetworks as well
    # as individually isolated nodes. before adding the gauge equations,
    # check that the net direct current injected into each floating
    # component is zero, because otherwise no periodic solution exists and
    # the gauge equation would silently absorb the incompatible source
    # into the flux reference.
    floatingcomponents = sn.inductive.groups

    # Direct current through resistors. The zero frequency mode of a
    # periodic flux carries no voltage, so a resistor is an open circuit at
    # DC. The missing coordinate is the average voltage, constant on each
    # static flux component because an inductor or zero-voltage junction is
    # a short there. The average voltages are unknowns with their own
    # transport rows, and the resistor and block currents they drive reach
    # the nodes through the coupling, so the system is built on the applied
    # source and nothing is subtracted from it. `bnmsource` is a copy and
    # not an alias: `bnm` is handed to the `HBSystem`, which owns it from
    # then on and writes into it when the drive is scaled, while the
    # transport rows read the drive as applied and the continuation
    # interface scales their constant term itself.
    bnmsource = copy(bnm)
    dcplan = dcconductanceplan(sn, componenttypes,
        nodeindices, vvn, Lscale, wmodes, Nnodes, Z0/Lscale)

    # The direct current block exists when there is something in it: an
    # average voltage to find, or a scattering block whose zero frequency
    # current the stamp's `i = 0` row may or may not have right. It is
    # classified in either case, below, once the system exists to classify
    # it against; it is carried through the solve only when it has
    # something to find. Nothing injects direct current in most circuits,
    # and then every average voltage and every determined block current is
    # zero: the explicit block would carry a subsystem whose answer is the
    # zero it starts at and charge for it on every residual, product and
    # preconditioner application. The periodic system as stamped is then
    # exact, and is solved alone.
    hasdc = !isnothing(dcplan) &&
        (!isempty(dcplan.components) || Nauxscattering > 0)
    dcexplicit = hasdc && dcinjected(dcplan, bnmsource, Nmodes)

    # The average voltages, their transport rows and the blocks' zero
    # frequency rows live in a wrapper around the system rather than in it,
    # so the raw `HBSystem` is not the system being solved: its scattering
    # rows still say `i = 0` and its resistors still carry no direct
    # current. Handing that object out, or differentiating it, would define
    # a second and different operating point. Refuse instead, until the
    # composite system exists to hand out.
    # the zero every average voltage sits at when none is injected, which
    # is the answer for a circuit with a zero frequency mode and no direct
    # current, and is replaced by the solved voltages when there is some
    dcsol = isnothing(dcplan) ? nothing :
        dcsolutionfrom(dcplan, zeros(Float64, length(dcplan.components)))

    gaugeindices = calcdcgaugeindices(floatingcomponents, wmodes, Nmodes)
    # The padding, the augmentation and their union are structure; a sweep
    # assembles them once and refills the values (see PaddedLinearTerm).
    # The coupled inductor rows are the augmentation's only value
    # dependent entries and are reassembled, small, at every point.
    linear = reusing ? reuse.linear : nothing
    AmnaL = calcAmnaind(coupledbranches, Lc, topology.Rbn, Nmodes,
        Nnodal, Nnodal + Naux, Lscale)
    # the nodes and promoted currents whose rows a structured factorization
    # exchanges, where a zero frequency mode needs them
    paired = any(iszero, wmodes) ? pairedcurrents(psc, vvn, coupledbranches) :
        Tuple{Int,Int}[]
    # a complex (lossy) coupled inductance is conjugated at the negative
    # frequency modes, as every other linear term is
    conjnegfreq!(AmnaL, wmodes)
    # The scattering block contribution: the pump mode frequencies are
    # fixed, so the blocks' constitutive equations
    # im*w_m*Lscale*B(w_m)*phi - C(w_m)*i = 0 and the Kirchhoff current law
    # couplings of their auxiliary port currents form a constant matrix,
    # folded into the augmentation like the coupled inductor equations
    # (see `scatteringlinearterm`). It is built on the host; the augmented
    # system it produces is what every backend then solves. Its node flux
    # columns carry the solver scale, which a port impedance moves, so a
    # reused term is restamped when the scale has moved.
    stampsystem() = scatteringstampsystem(psc.scatteringblocks, Nmodes;
        auxoffset = Nnodal + Naux - Nauxscattering, Ntotal = Nnodal + Naux,
        scale = Lscale, modeoffsets = wmodes)
    if isnothing(linear)
        # the gauge rows, and the coupled inductors' constitutive equations
        # and Kirchhoff current law couplings, which are frequency
        # independent (see calcAmnaind)
        Amna = spaddkeepzeros(calcAmna(gaugeindices, Nnodal + Naux), AmnaL)
        # The stamped blocks are kept because the explicit direct current
        # path needs each block's auxiliary base.
        stampedblocks = StampedScatteringBlock[]
        Sblocks = nothing
        if Nauxscattering > 0
            ssys = stampsystem()
            checkblockdeclarations(ssys, wmodes, (0.0,); covariances = false)
            append!(stampedblocks, ssys.blocks)
            Sblocks = scatteringlinearterm(ssys, wmodes)
            Amna = spaddkeepzeros(Amna, Sblocks)
        end
        # pad the system matrices and vectors with the auxiliary variables.
        # the incidence matrix gains empty columns so the branch fluxes and
        # the Josephson junction terms are unaffected, and the constant MNA
        # equations are folded into the static linear term, which is added
        # with unit coefficient and is its own contribution to the Jacobian.
        Rbnm = hcat(Rbnm, spzeros(eltype(Rbnm), size(Rbnm,1), Naux))
        invLnm0 = invLnm
        invLnm = spaddkeepzeros(mnapad(invLnm, Naux), Amna)
        Cnm = mnapad(Cnm, Naux)
        Gnm = mnapad(Gnm, Naux)
        bnm = vcat(bnm, zeros(eltype(bnm), Naux))
        wmodesm = Diagonal(repeat(wmodes,
            outer = Nnodes-1+length(coupledbranches)+countscatteringports(psc)))
        wmodes2m = Diagonal(repeat(wmodes.^2,
            outer = Nnodes-1+length(coupledbranches)+countscatteringports(psc)))
        if reusing
            reuse.linear = PaddedLinearTerm(Rbnm, invLnm, Gnm, Cnm, Amna,
                AmnaL, Sblocks, Lscale, invLnm0, bnm, wmodesm, wmodes2m,
                stampedblocks)
            reuse.w = w
        end
    else
        restamp = Nauxscattering > 0 && (retune || Lscale != linear.scale[])
        ssys = restamp ? stampsystem() : nothing
        retune && checkblockdeclarations(ssys, wmodes, (0.0,); covariances = false)
        refill!(linear, invLnm, Gnm, Cnm,
            isempty(coupledbranches) ? nothing : AmnaL, bbm, Rbnm;
            blockterm = restamp ? scatteringlinearterm(ssys, wmodes) : nothing,
            scale = Lscale)
        # other tone frequencies move the mode frequency diagonals, which
        # the system shares and its plans and the preconditioner read when
        # they refresh, and the blocks stamped at the mode frequencies:
        # written once the refill, which can refuse the point, is done, and
        # recorded with them
        if retune
            copyto!(linear.wmodesm.diag,
                repeat(wmodes, outer = length(linear.wmodesm.diag) ÷ Nmodes))
            copyto!(linear.wmodes2m.diag,
                repeat(wmodes.^2, outer = length(linear.wmodes2m.diag) ÷ Nmodes))
            restamp && copyto!(linear.stampedblocks, ssys.blocks)
            reuse.w = w
        end
        Rbnm = linear.Rbnm
        invLnm = linear.invLnm
        Gnm = linear.Gnm
        Cnm = linear.Cnm
        Amna = linear.Amna
        bnm = linear.bnm
        wmodesm = linear.wmodesm
        wmodes2m = linear.wmodes2m
        stampedblocks = linear.stampedblocks
    end
    # a pumped block which converts the conjugate of a retained mode into
    # another is beyond the complex linear term, and is refused with a
    # source, whether the operator is new or reused (see checkpumpconjugates)
    isempty(sources) || checkpumpconjugates(stampedblocks, wmodes)
    if length(x) == Nnodal
        # accept a nodal initial guess, materializing keyed arrays or
        # other array types into a plain vector. transform it into the
        # selected gauge (a physically irrelevant common DC shift of a
        # floating component would otherwise enter the gauge fixing rows)
        # and initialize the auxiliary currents consistently with the node
        # fluxes, so the initial augmented residual equals the initial
        # nodal Kirchhoff current law residual.
        x = vcat(Vector{Complex{Float64}}(vec(x)),
            zeros(Complex{Float64}, Naux))
        mnagaugenormalize!(x, floatingcomponents, wmodes, Nmodes)
        mnainitialauxind!(x, coupledbranches, Lc, topology.Rbn, Nmodes, Nnodal,
            Lscale)
        # the port currents of the scattering blocks too, which a cold
        # start's zero fluxes leave at zero
        Nauxscattering > 0 && !isempty(x0) && initialblockcurrents!(x,
            Amna, Nnodal, Nnodal + Naux - Nauxscattering)
    elseif length(x) == Nnodal + Naux
        # accept a full augmented state, with the layout documented in
        # calcAmna, applying the same gauge normalization and reconciling
        # the auxiliary currents with the constitutive relations.
        x = Vector{Complex{Float64}}(vec(x))
        mnagaugenormalize!(x, floatingcomponents, wmodes, Nmodes)
        mnainitialauxind!(x, coupledbranches, Lc, topology.Rbn, Nmodes, Nnodal,
            Lscale)
    else
        throw(DimensionMismatch(lazy"The initial value x0 has length $(length(x)) but the solver expects $(Nnodal) node flux unknowns, optionally followed by $(Naux) auxiliary current unknowns."))
    end
    F = zeros(Complex{Float64}, Nnodal + Naux)

    modelayout = ModeLayout(selfconjmodes(frequencies), Nnodal + Naux)
    Fr = complex_to_real(F, modelayout.isreal)
    xr = complex_to_real(x, modelayout.isreal)

    # The Jacobian and its assembly plan for the chosen method. A plan maps
    # the Fourier coefficients of cos(phi(t)) and the linear term matrices
    # straight into the nonzeros of the Jacobian, so no branch matrices,
    # incidence products or real conversions are formed while iterating.
    # Only the chosen method's machinery is built.
    #
    # The complex (holomorphic) Jacobian, on the host, which only
    # `debugJacobian` asks for, to compare against: the Josephson map plus
    # the linear term gathered once at these mode frequencies. A reuse is
    # refused with `debugJacobian`, so none holds it.
    Jx, complexjacobianplan = if needjx
        Jxh, complexjosephson = Base.invokelatest(plancomplexjacobian, Amatrixindices, Ljb,
            Lscale, Rbnm, Nmodes, Nbranches, Nfreq, invLnm, Gnm, Cnm)
        Jxh, Base.invokelatest(planstructurecomplexjacobian, Jxh, complexjosephson.junctions,
            invLnm, Gnm, Cnm, wmodesm, wmodes2m;
            josephson = complexjosephson)
    else
        nothing, nothing
    end

    # `NewtonKrylov()` is deliberately absent: its steps come from the
    # matrix-free Jacobian-vector product, and its preconditioner assembles
    # its own much sparser restricted plan, so the full Jacobian plan (the
    # largest object in a multi-tone solve) is never built.
    reusejr = needjr && reusesys && !isnothing(reuse.jacobian) &&
        !isnothing(heldrealplan)
    Jr, realjacobianplan = if reusejr
        reuse.jacobian, heldrealplan
    elseif needjr
        # on a backend the structure is built there, transposed, because a
        # device factorization is compressed by rows, and the assembly writes
        # its values there too; on a host it is the matrix KLU factorizes
        devicej = !(backend isa CPU)
        # the Jacobian couples every pair of modes, so its index matrices
        # are built in full; a solve which assembles none reads no pair
        ami = denseindices(Amatrixindicesaliased)
        amc = denseindices(Amatrixconjindices)
        Jrs = Base.invokelatest(realjacobianstructure, ami, amc, Ljb, Rbnm, Nmodes, Nbranches,
            invLnm, Gnm, Cnm, modelayout, Float64;
            transposed = devicej, backend = backend)
        # the junction structure of the exact Jacobian: the aliased mode
        # coupling, in the solver's precision, on the backend
        junctions = junctionstructure(Float64, ami, amc, Ljb, Lscale, Rbnm,
            Nmodes, Nbranches, Nfreq, backend)
        rjp = Base.invokelatest(planstructurerealjacobian, Jrs, Float64, junctions, invLnm, Gnm,
            Cnm, wmodesm, wmodes2m, modelayout, backend;
            transposed = devicej)
        (devicej ? DeviceValuedSparseMatrix(Jrs,
            backendzeros(backend, Float64, nnz(Jrs))) : Jrs), rjp
    else
        nothing, nothing
    end
    reusing && needjr && !reusejr && (reuse.jacobian = Jr)

    # The evaluation object of the nonlinear system: the residual, the
    # matrix-free Jacobian-vector and Hessian-vector products and the
    # assembled Jacobians are all computed through it, in the complex or the
    # equivalent real representation.
    sys = if reusesys && samebound &&
            realjacobianplan === reuse.sys.realjacobianplan
        # bound from these inputs, with these plans, already: its numbers
        # are this solve's, and only what was evaluated at its point is
        # dropped
        invalidate!(reuse.sys)
        reuse.sys
    elseif reusesys
        # the same transforms, maps, kernels and workspaces at the new
        # values, written through maps found once so nothing is allocated
        isnothing(reuse.maps) && (reuse.maps = valuemaps(reuse.sys))
        # a plan the system already holds is refreshed to these values by
        # the rebind; one built above, for a Jacobian the previous point
        # did not need, is installed
        s = rebind!(reuse.sys, invLnm, Gnm, Cnm, bnm, Ljb, Ljbm, Lscale;
            maps = reuse.maps, relations = relations,
            realjacobianplan = realjacobianplan,
            complexjacobianplan = complexjacobianplan)
        reuse.sys = s
        s
    else
        s = Base.invokelatest(HBSystem, Rbnm, invLnm, Gnm, Cnm, wmodesm, wmodes2m, bnm,
            Ljb, Ljbm, Lscale, Nbranches, freqindexmap, conjsourceindices,
            conjtargetindices, phimatrix, phimatrixtd, irfftplan, rfftplan,
            modelayout, realjacobianplan, complexjacobianplan, backend;
            relations = relations)
        reusing && (reuse.sys = s)
        s
    end

    # the residual and the complex (holomorphic) Jacobian, an approximation
    # to the exact Jacobian, which `debugJacobian` returns, and the residual
    # and the exact Jacobian of the equivalent real system, for the methods
    # which solve the real system (`SystemResidual`)
    fj! = SystemResidual(sys)
    fjreal! = SystemResidual(sys)

    # The canonical layout, built once for whichever method uses it. Both
    # the matrix free path and the direct one solve the same system in the
    # same coordinates; only the way they apply the Jacobian differs.
    #
    # Built whenever the block exists, because building it is what
    # classifies it: the complete descriptor -- every transport row and
    # every block relation -- is what says whether the direct current is
    # determined, and a short or an ideal through in parallel with an
    # inductive path is refused here whether or not anything drives it.
    # When nothing does, the classification is all that is wanted of it and
    # the periodic system is solved as stamped, so the work is not kept.
    canonwork = if hasdc
        tr = transportrows(dcplan, bnmsource, Nmodes)
        Lc = compositelayout(modelayout, frequencies.modes;
            nvdc = nvoltages(tr))
        # a block's zero frequency row is `i = 0` in the stamp; with an
        # average voltage to respond to it becomes the block's own relation,
        # which is what makes it visible at direct current. A block with no
        # zero frequency data has to give one only when it is asked to
        # carry direct current, and stays open otherwise.
        br = Nauxscattering > 0 ?
            dcblockrows(stampedblocks, dcplan.componentof, Nmodes,
                dcplan.modeindex, Nnodes - 1, Lscale;
                required = dcexplicit) : nothing
        # the zero frequency block holds one entry per node and then one per
        # auxiliary unknown; only the nodal ones carry the coupling.
        #
        # not named `w`, which is the drive frequency the solution reports
        work = CanonicalWork(Lc, tobackend(backend,
                convert(Vector{precision}, xr));
            transport = tr, blockrows = br, nnodaldc = Nnodes - 1)
        dcexplicit ? work : nothing
    else
        nothing
    end

    # the structure of the Jacobian a mode coupling preconditioner is built
    # from, which the Newton-Krylov solve and the problem handed to an
    # external solver take as one, and the system handed back holds (see
    # `ModeCouplingPreconditioner`)
    parts = (; Amatrixindicesaliased, Amatrixconjindices, Rbnm, Nmodes,
        Nbranches, Nfreq, Amatrixmodes, paired)

    return (; sys, x, F, xr, Fr, modelayout, Jx, Jr, complexjacobianplan, realjacobianplan, canonwork, dcplan, dcsol, dcexplicit, bnm, bnmsource, Lscale, gaugeindices, floatingcomponents, subnetworks = sn, coupledbranches, Nnodal, wmodes, wmodesm, wmodes2m, parts, Amatrixindices, Ljb, Ljbm, Lb, Rbnmout, invLnm, Gnm, Cnm, Nmodes, Nbranches, phimatrix, relations, modes, portindices, portnumbers, portimpedances, nodeindices, componenttypes, Nnodes, fj!, fjreal!)
end

# A reuse held at the tone frequencies `held` retuned to `w` on `modes`,
# refused when a mode's frequency changes its sign, which decides whether
# the mode is conjugated and so the structure of the linear term.
function checkretune(held, w, modes, after = calcmodefreqs(w, modes))
    before = calcmodefreqs(held, modes)
    k = findfirst(i -> sign(before[i]) != sign(after[i]), eachindex(modes))
    isnothing(k) || throw(ArgumentError(lazy"the mode $(modes[k]) has the frequency $(before[k]) rad/s at the tone frequencies $(held) the reuse was built at, and $(after[k]) rad/s at $(w), of the other sign; hand in a fresh `HBReuse`."))
    return nothing
end

# a reuse handed a solve on another set of modes, refused naming the first
# mode where the two sets part
function throwreusemodes(held, modes)
    k = findfirst(i -> i > length(held) || i > length(modes) ||
        held[i] != modes[i], 1:max(length(held), length(modes)))
    part = k > length(held) ? lazy"retains the mode $(modes[k]) beyond them" :
        k > length(modes) ? lazy"stops before the mode $(held[k])" :
        lazy"retains the mode $(modes[k]) where the reuse has $(held[k])"
    throw(ArgumentError(lazy"the reuse handed in was built for $(length(held)) modes, and this solve, on $(length(modes)), $(part); hand in a fresh `HBReuse`."))
end

"""
    initialblockcurrents!(x, Amna, Nnodal, auxoffset)

Set the port currents of the scattering blocks, the unknowns of `x` after
`auxoffset`, to the values the blocks' constitutive rows of the
augmentation `Amna` give at the node fluxes `x[1:Nnodal]`, so that a start
from node fluxes begins with those rows at zero, as the coupled inductor
currents do ([`mnainitialauxind!`](@ref)), rather than with a residual
which is the blocks' whole response. The rows are linear in the fluxes
and the currents, and are solved for the currents by a sparse QR, so a
current they do not determine (that of a block which is a short at a
mode) stays at zero.
"""
function initialblockcurrents!(x::AbstractVector, Amna::SparseMatrixCSC,
        Nnodal::Integer, auxoffset::Integer)
    aux = auxoffset+1:size(Amna, 1)
    rhs = Amna[aux, 1:Nnodal]*view(x, 1:Nnodal)
    i = qr(Amna[aux, aux]) \ rmul!(rhs, -1)
    all(isfinite, i) && copyto!(view(x, aux), i)
    return x
end

"""
    solvenewton!(method; ...)
    solvenewtonkrylov!(method; ...)
    solveexternal!(method; ...)

Solve the system [`nonlinearsetup`](@ref) built, each with the fields it
reads passed by name: Newton's method on the equivalent real system, the
Newton-Krylov iteration with its mode coupling preconditioner, or the
caller's own solver through a problem object. The state `x`, `xr`, `F` and
`Fr` of the setup is updated in place; `scale` is the scale of the
residual, whose verdict decides at every point ([`rowverdict`](@ref)).
`canonwork` is the explicit direct current block, or `nothing` without
one, in which case the system is solved as stamped. Returns the
[`IterationInfo`](@ref) of the solve, the converged canonical state on the
host, `nothing` without an explicit direct current block.
"""
function solvenewton!(method::Newton;
        x, F, xr, Fr, modelayout, Jr, canonwork, fjreal!, backend,
        iterations, scale, directfactorization,
        factorizationcache, reuse = nothing)
    # solve the equivalent real system with the exact real Jacobian,
    # then convert back to complex
    dccanonical = nothing
    info = if !isnothing(canonwork)
        Lc = canonwork.layout
        held = isnothing(reuse) ? nothing : reuse.canonical
        work, changed = canonicalnewtonworkspace(held, Jr, canonwork)
        isnothing(reuse) || (reuse.canonical = work)
        changed && clearcanonicalfactors!(factorizationcache, 1)
        jplan = work.plan
        Jc = jplan.J
        uc, Fc = work.x, work.F
        # A cold start must not retain the last point's explicit voltages.
        fill!(uc, 0)
        gathercanonical!(uc, xr, Lc)
        out = solveonbackend!(
            canonicalfj(fjreal!, canonwork, Jr, jplan), Fc, Jc, uc, backend;
            iterations = iterations, scale = ErasedScale(scale),
            factorization = directfactorization, cache = factorizationcache,
            linesearch = method.linesearch)
        dccanonical = canonicalresult!(xr, Fr, uc, Fc, canonwork)
        out
    else
        if !isnothing(reuse) && !isnothing(reuse.canonical)
            reuse.canonical = nothing
            clearcanonicalfactors!(factorizationcache, noderows(modelayout))
        end
        solveonbackend!(fjreal!, Fr, Jr, xr, backend;
            iterations = iterations, scale = ErasedScale(scale),
            factorization = directfactorization,
            cache = factorizationcache, linesearch = method.linesearch)
    end
    real_to_complex!(x,xr,modelayout.isreal)
    real_to_complex!(F,Fr,modelayout.isreal)
    return info, dccanonical
end

# A change between canonical and harmonic coordinates, or in the canonical
# sparsity pattern, invalidates both the factors and their ordering.
function clearcanonicalfactors!(cache::FactorizationCache, blocksize)
    # through `invokelatest`, as `checksolves`: the factorization is held
    # untyped, and the CUDSS extension adds a method
    Base.invokelatest(_cudss_release!, cache.factorization)
    cache.factorization = nothing
    cache.ordering = nothing
    cache.pattern = nothing
    cache.blocksize = blocksize
    return cache
end

# The residual `F` and the Jacobian `J` of a system at the point `x`, either
# `nothing` where it is not wanted, the complex or the real form by the
# arrays they are handed. `x` is read and not rewritten: the real
# representation has one slot per real entry and no redundant ones, so the
# round trip through the complex form is a copy, and writing it back would
# be a pass over the state, and on a device a crossing of the bus, per
# residual for nothing. A residual is asked for at a point the solver has
# just made, its start or a trial of its line search, which is set without
# the comparison with the held one (`newpoint!`); a Jacobian alone, or
# neither, at the point a step accepted or a rebuild left, which the system
# mostly holds already (`setpoint!`).
struct SystemResidual{S} <: Function
    sys::S
end
function (f::SystemResidual)(F, J, x)
    isnothing(F) ? setpoint!(f.sys, x) : newpoint!(f.sys, x)
    isnothing(F) || residual!(F, f.sys)
    isnothing(J) || jacobian!(J, f.sys)
    return nothing
end
# the matrix free real Jacobian of a system, at its point
struct SystemJacobianProduct{S} <: Function
    sys::S
end
(f::SystemJacobianProduct)(Jv, v) = jacobianvectorproduct!(Jv, f.sys, v)

function solvenewtonkrylov!(method::NewtonKrylov;
        sys, x, F, xr, Fr, modelayout, canonwork, parts, fjreal!, backend,
        iterations, scale, reuse, precision, recoveryshift = 0.0,
        driver = nothing)
    reusing = !isnothing(reuse)
    dcexplicit = !isnothing(canonwork)
    # the matrix free real Jacobian
    jvpreal! = SystemJacobianProduct(sys)

    # The right preconditioner is the Jacobian with its mode coupling
    # restricted (see `ModeCouplingPreconditioner`), so its factorization
    # is a fraction of the full Jacobian's; the residual, the
    # Jacobian-vector product and the solution are always those of the
    # requested truncation.
    #
    # The default is `Automatic()`: on the host the full Jacobian in
    # single precision structured factors, for two or more tones when they
    # fit in memory; on a device the full Jacobian in single precision
    # block factors at every tone count when they fit; clusters of modes
    # measured from the operator when they do not (see
    # `resolveautomatic`). On a strongly pumped line a block
    # diagonal alone stalls; escalation rescues it, growing the base
    # only when a linear solve fails.
    spec = method.preconditioner
    # a preconditioner built for another spec is dropped rather than
    # rebound, its factors released
    if reusing && !isnothing(reuse.preconditioner) &&
            reuse.preconditionerspec != spec
        releasefactors!(reuse.preconditioner)
        reuse.preconditioner = nothing
    end
    base = if reusing && !isnothing(reuse.preconditioner)
        # the same structure, coupling set and symbolic factorization,
        # with the linear term and the junction coefficients refreshed
        rebind!(reuse.preconditioner, sys)
    else
        # the system at the starting point, where an automatic choice sizes
        # the factors it builds
        setpoint!(sys, xr)
        # the Krylov basis at the width it is born with, on the unknowns
        # the iteration solves for, which the factors an automatic choice
        # sizes leave free; nothing when a reuse holds it already. Its
        # growth is judged against the memory at the time
        n = dcexplicit ? canonicaldim(canonwork.layout) : length(xr)
        kept = reusing ?
            (dcexplicit ? reuse.krylovcanonical : reuse.krylov)[] : nothing
        reserve = isnothing(kept) ? krylovbasisbytes(n,
            min(restartlength(method.linearsolver) + 1, n + 1,
                GMRESINITIALCOLUMNS), precision) : 0
        b = ModeCouplingPreconditioner(sys, parts.Amatrixindicesaliased,
            parts.Amatrixconjindices, parts.Rbnm, parts.Nmodes,
            parts.Nbranches, parts.Nfreq, modelayout; spec = spec,
            precision = precision, Amatrixmodes = parts.Amatrixmodes,
            reserve = reserve, paired = parts.paired)
        if reusing
            reuse.preconditioner = b
            reuse.preconditionerspec = spec
        end
        b
    end
    # the Krylov workspaces are allocated `similar` to the vectors handed
    # in, so device vectors put the whole iteration on the device; on
    # `CPU()` these are no-ops
    xrb = tobackend(backend, convert(Vector{precision}, xr))
    Frb = tobackend(backend, convert(Vector{precision}, Fr))

    # With direct current the iteration runs on the canonical state, the
    # internal state untouched followed by the average voltages `vdc` of
    # the direct current block.
    #
    # The residual, the product and the preconditioner are erased here
    # (see `ErasedFunction`), so that the iteration is compiled once per
    # vector type rather than once per system.
    if dcexplicit
        work = canonwork
        L = work.layout
        ucb = similar(xrb, canonicaldim(L))
        Fcb = similar(Frb, canonicaldim(L))
        # the explicit voltages start at zero, which is the answer when
        # nothing injects direct current; `gathercanonical!` writes the
        # flux blocks only and would leave them undefined
        fill!(ucb, zero(eltype(ucb)))
        gathercanonical!(ucb, xrb, L)
        pc = ErasedPreconditioner(CanonicalPreconditioner(base, work))
        fsolve = ErasedFunction(canonicalresidual(fjreal!, work))
        jvsolve = ErasedFunction(canonicaljvp(jvpreal!, work))
        usolve, Fsolve = ucb, Fcb
    else
        pc = ErasedPreconditioner(base)
        fsolve = ErasedFunction(fjreal!)
        jvsolve = ErasedFunction(jvpreal!)
        usolve, Fsolve = xrb, Frb
    end

    # the linear solver, the refresh policy and the escalation are read
    # off the method; see `NewtonKrylov`
    workspace = !reusing ? nothing :
        dcexplicit ? reuse.krylovcanonical : reuse.krylov
    finished = false
    info = try
        # the vectors are of the precision asked for, a type not inferred
        solved = isnothing(driver) ?
            Base.invokelatest(nlsolvekrylov!, fsolve, jvsolve, Fsolve, usolve, pc, method;
                iterations = iterations, scale = ErasedScale(scale),
                workspace = workspace, recoveryshift) :
            # a continuation in the drive scale in place of the one solve,
            # on the same residual, product and preconditioner, each point
            # held to the scale at its drive
            Base.invokelatest(runcontinuation!, driver, fsolve, jvsolve, Fsolve, usolve, pc,
                method, DriveScaling(sys, modelayout.isreal, ErasedScale(scale));
                iterations = iterations, workspace = workspace, recoveryshift)
        finished = true
        solved
    finally
        # the factors of a preconditioner no reuse holds are not used again,
        # given back however the iteration ends
        reusing || releaseeach!((base,), finished)
    end
    dccanonical = dcexplicit ?
        canonicalresult!(xrb, Frb, usolve, Fsolve, canonwork) : nothing
    # back to the host for the complex representation returned to the
    # caller; the conversion walks a BitVector serially
    copyto!(xr, tohost(xrb))
    copyto!(Fr, tohost(Frb))
    real_to_complex!(x,xr,modelayout.isreal)
    real_to_complex!(F,Fr,modelayout.isreal)
    return info, dccanonical
end

function solveexternal!(method::ExternalSolver;
        sys, x, F, xr, Fr, modelayout, Jr, canonwork, parts, backend,
        iterations, scale)
    # hand the caller's root finder the system as a problem object. With
    # direct current the problem carries the augmentation too, so the
    # caller solves the posed system in the canonical unknowns.
    dcexplicit = !isnothing(canonwork)
    aug = dcexplicit ? DCAugmentation(canonwork, Jr) : nothing
    u0 = if dcexplicit
        v = zeros(Float64, canonicaldim(canonwork.layout))
        gathercanonical!(v, xr, canonwork.layout)
        v
    else
        copy(xr)
    end
    # the caller's solver measures the norm of the residual, and is handed
    # the norm the scale asks for at the start point
    p = HBNonlinearProblem(sys, modelayout, u0,
        dcexplicit ? (isnothing(aug.jplan) ? nothing : aug.jplan.J) : Jr,
        parts; augmentation = aug, atol = 0.0)
    F0 = hbresidual!(similar(u0), p, u0)
    normF0 = norm(F0)
    rowverdict(scale, F0, u0)
    prob = HBNonlinearProblem(p.sys, p.modelayout, p.u0, p.jacobian, p.parts,
        p.bnm0, p.tplan, p.Pwork, p.Qwork, p.betawork, p.dirtd3,
        p.augmentation, p.pointstamp, normtolerance(scale, normF0, false))
    # a solve with no iterations, as the evaluation a staged schedule ends
    # with is, calls no root finder, and its start is no root
    returned, extconverged = iterations > 0 ? method.f(prob, copy(u0)) :
        (copy(u0), false)
    # the state handed back, in the problem's precision, whatever element
    # type the caller's solver returned it in, so that its residual is
    # measured there and not in a coarser one, and a copy of it, which the
    # step below moves: the array stays the caller's
    u = convert(typeof(u0), returned)
    u === returned && (u = copy(u))
    # the root is the problem's at the drive asked for, whatever drive the
    # caller's solver left it at, and so is the system the outputs read
    setdrive!(prob, 1)
    Fc = similar(u)
    hbresidual!(Fc, prob, u)
    # the caller's solver says whether it converged, and the point it
    # returns is held to the verdict of every outcome: it meets the
    # tolerances, and one step of the package's Newton-Krylov iteration
    # from it, which is exact, reaches a point which is a root, its
    # residual at its rounding or the correction there contracting
    # (`tracecontracted!`). A norm which is not finite is refused
    info = if extconverged && rowverdict(scale, Fc, u)[2]
        certificate = nlsolvekrylov!(ErasedFunction(ProblemResidual(prob)),
            ErasedFunction(ProblemProduct(prob)), Fc, u,
            ErasedPreconditioner(preconditioner(prob, u)),
            NewtonKrylov(); iterations = 1, scale = ErasedScale(scale))
        IterationInfo(certificate.converged, certificate.iterations,
            pushfirst!(certificate.normresidual, normF0), certificate.alpha,
            certificate.backtracks, certificate.krylov,
            certificate.converged ? certificate.reason : :external)
    else
        IterationInfo(false, 0, [normF0, norm(Fc)], Float64[], Int[],
            KrylovSolveInfo[], :external)
    end
    dccanonical = if dcexplicit
        canonicalresult!(xr, Fr, u, Fc, canonwork)
    else
        copyto!(xr, u); copyto!(Fr, Fc)
        nothing
    end
    real_to_complex!(x, xr, modelayout.isreal)
    real_to_complex!(F, Fr, modelayout.isreal)
    return info, dccanonical
end

# the residual and the Jacobian product of a problem, as the Newton-Krylov
# iteration takes them: the residual at a point, which it sets, and the
# product at the point set
struct ProblemResidual{P} <: Function
    prob::P
end
function (f::ProblemResidual)(F, J, u)
    isnothing(F) ? (isaugmented(f.prob) ? _setcanonical!(f.prob, u) :
        _movepoint!(f.prob, u)) : hbresidual!(F, f.prob, u)
    return nothing
end
struct ProblemProduct{P} <: Function
    prob::P
end
(f::ProblemProduct)(Jv, v) = isaugmented(f.prob) ?
    _canonicaljvp!(Jv, f.prob, v) : jacobianvectorproduct!(Jv, f.prob.sys, v)

"""
    canonicalresult!(xr, Fr, u, Fc, work)

The outcome of a solve in the canonical coordinates of an explicit direct
current block: its state `u` and residual `Fc` scattered back into the
real harmonic state `xr` and residual `Fr`, and the canonical state
returned on the host, which is the point the whole system is
differentiated at and whose average voltages are the direct current
solution. The block currents beside the voltages stay in the state, where
the operating point and the sensitivities read them.
"""
function canonicalresult!(xr, Fr, u, Fc, work)
    L = work.layout
    scattercanonical!(xr, u, L)
    scattercanonical!(Fr, Fc, L)
    return Array(u)
end

# The stages of the outputs of a solve, after [`hbnlsolve`](@ref) accepted
# its point. Each runs once a solve and takes its arguments unspecialized,
# so that it compiles once for every tone count, backend and treatment of
# the direct current; the loops it calls compile for their types.

"""
    acceptjunctions(sys, x, Ljb, wmodes, psc)

The check [`checkjunctiondc`](@ref) of the junctions at the accepted point
`x`. The static flux partition treats a junction as a short at zero
frequency, which is a statement about the junction being in the zero
voltage state. The direct current each junction carries is the mean of the
sine of its branch flux
over the reconstructed period, which is the pointwise sine the residual
caches: setting the point is a transform and the sine a pass over the
grid, and neither the backward transform nor the linear term is needed to
read it. Without a zero frequency mode there is no partition and no
direct current to carry, and nothing is checked. A solve whose outcome is
not the caller's (a stage of a continuation) leaves the check to the
outcome; see [`checkjunctioncurrents`](@ref).
"""
function acceptjunctions(@nospecialize(sys), @nospecialize(x),
        @nospecialize(Ljb), @nospecialize(wmodes), psc::CompiledCircuit)
    (isempty(Ljb.nzind) || !any(iszero, wmodes)) && return nothing
    setpoint!(sys, x)
    _ensuresin!(sys)
    checkjunctiondc(sys.sintd, Ljb.nzind, junctionbranchnames(psc),
        allsinusoidal(sys.relations) ? nothing : sinusoidalmask(sys.relations))
    return nothing
end

"""
    pumpoutputs(x, Nnodal, sources, modes, portindices, portnumbers,
        portimpedances, nodeindices, componenttypes, wmodes, nodenames,
        keyedarrays)

The node fluxes of the state `x`, without its auxiliary variables, and
the scattering parameters at the pump modes, keyed by node name, mode and
port when `keyedarrays`.
"""
function pumpoutputs(@nospecialize(x), @nospecialize(Nnodal), @nospecialize(sources),
        @nospecialize(modes), @nospecialize(portindices),
        @nospecialize(portnumbers), @nospecialize(portimpedances),
        @nospecialize(nodeindices), @nospecialize(componenttypes),
        @nospecialize(wmodes), @nospecialize(nodenames), keyedarrays::Bool)
    nodeflux = x[1:Nnodal]
    Nmodes = length(modes)
    Nports = length(portindices)
    S = zeros(Complex{Float64}, Nports*Nmodes, Nports*Nmodes)
    if !isempty(S)
        inputwave = zeros(Complex{Float64}, Nports*Nmodes)
        outputwave = zeros(Complex{Float64}, Nports*Nmodes)
        sourcecurrents = pumpsourcecurrents(sources, modes, portnumbers)
        calcinputwaves!(inputwave, sourcecurrents, portindices,
            portimpedances, componenttypes, wmodes)
        calcoutputwaves!(outputwave, nodeflux, sourcecurrents, portindices,
            portimpedances, nodeindices, componenttypes, wmodes)
        calcscatteringmatrix!(S, inputwave, outputwave)
    end
    keyedarrays || return nodeflux, S
    return nodevariabletokeyed(nodeflux, modes, nodenames),
        isempty(S) ? S : Stokeyed(S, modes, portnumbers, modes, portnumbers)
end

"""
    solveoperatingpoint(sys, x, Jr, phimatrix, reused, Nbranches, bnm,
        relations, dccanonical, canonwork, modelayout, Lscale, wmodes, Nmodes)

The [`HBOperatingPoint`](@ref) of the accepted point `x`: the exact
Jacobian of the equivalent real system there, with everything else needed
to propagate a component perturbation through the operating point by the
implicit function theorem. The Jacobian held during the iteration is from
the last Newton step, so it is reassembled here.

The augmentation the solver assembled (the coupled inductor blocks and
the gauge fixing rows) is kept rather than rebuilt, so the operating point
cannot drift from the system which was solved. An operating point is a
host object in double precision whichever backend and precision solved
for it: what differentiates it evaluates transforms one direction at a
time, per component, and doing that across a device transfer would spread
the cost over every caller, while its sensitivities are taken in double
precision. So a solve on a backend or in single precision gets a host
twin of the system in double precision, built once here from the same
ingredients, and the Jacobian, read by sparse direct factorizations and a
row mask, comes back to the host as well. Both are retained once per pump
solve; the signal sweep still runs wherever it was asked to. A `reused`
solve's system, Jacobian and augmentation are rebound in place by the next
solve (see `HBReuse`), so its operating point gets a twin and copies too,
which it then owns. A system which is not reused owns its values already:
its linear term matrices are this solve's and its junction vectors copies.
"""
function solveoperatingpoint(@nospecialize(sys), @nospecialize(x),
        @nospecialize(Jr), @nospecialize(phimatrix), reused::Bool,
        @nospecialize(Nbranches), @nospecialize(bnm), @nospecialize(relations),
        @nospecialize(dccanonical), @nospecialize(canonwork),
        @nospecialize(modelayout), @nospecialize(Lscale),
        @nospecialize(wmodes), @nospecialize(Nmodes))
    opsys = if phimatrix isa Array{ComplexF64} && !reused
        sys
    else
        hostsystem(sys, Nbranches, bnm, relations)
    end
    setpoint!(opsys, x)
    # the Jacobian of the solver's plan, assembled on the host from the
    # operating point's system, and on a device from the solver's
    if Jr isa SparseMatrixCSC
        jacobian!(Jr, sys.realjacobianplan, opsys)
    else
        setpoint!(sys, x)
        jacobian!(Jr, sys)
    end
    J = hostsparse(Jr)
    reused && J === Jr && (J = copy(J))
    # with an explicit direct current block the implicit function theorem
    # applies to the canonical system, so the point carries its work, its
    # state and its Jacobian too
    dcop = if !isnothing(dccanonical)
        jp = canonicaljacobianplan(J, canonwork)
        canonicaljacobian!(jp, J)
        DCOperatingPoint(canonwork, dccanonical, copy(jp.J),
            dckeep(canonwork))
    else
        nothing
    end
    return HBOperatingPoint(opsys, copy(x), J, modelayout, Lscale, wmodes,
        Nmodes, dcop)
end

# the direct current node voltages of a solution, ground dropped and keyed
# by node name like the node fluxes
function dcvoltages(@nospecialize(dcsol), @nospecialize(nodenames),
        keyedarrays::Bool)
    isnothing(dcsol) && return nothing
    v = dcsol.nodevoltage[2:end]
    return keyedarrays ? nodevariabletokeyed(v, nodenames) : v
end

# the port currents of the scattering blocks, the last auxiliary unknowns
# of the state `x`, port by port with the mode index fastest, in amperes
function scatteringblockcurrents(@nospecialize(x), psc::CompiledCircuit, @nospecialize(Nmodes),
        @nospecialize(Lscale))
    currents = Matrix{Complex{Float64}}[]
    offset = length(x) - countscatteringports(psc)*Nmodes
    for cb in psc.scatteringblocks
        n = cb.definition.nports
        push!(currents, reshape(x[offset + 1:offset + n*Nmodes] .*
            (phi0/Lscale), Nmodes, n))
        offset += n*Nmodes
    end
    return currents
end


# the names of the junctions on each branch, for the messages of
# `checkjunctiondc`
function junctionbranchnames(psc::CompiledCircuit)
    branchnames = Dict{Int,Vector{String}}()
    for i in eachindex(psc.componenttypes)
        psc.componenttypes[i] === :Lj || continue
        key = (psc.nodeindices[1,i], psc.nodeindices[2,i])
        b = get(psc.topology.edge2indexdict, key, 0)
        iszero(b) || push!(get!(Vector{String}, branchnames, b),
            String(psc.componentnames[i]))
    end
    return branchnames
end

"""
    checkjunctioncurrents(nl::NonlinearHB, psc::CompiledCircuit)

The check [`checkjunctiondc`](@ref) of the junctions of a converged
solution with a zero frequency mode, from its node fluxes: the junction
phases on the time grid of its transforms, and the mean of their sine. A
continuation, whose stage solves leave the check to the outcome, runs it
once on its outcome with this.
"""
function checkjunctioncurrents(nl::NonlinearHB, psc::CompiledCircuit)
    Ljb = nl.Ljb
    (isempty(Ljb.nzind) || !any(m -> all(iszero, m), nl.modes)) &&
        return nothing
    frequencies = nl.frequencies
    # the maps between the flux vector and its transform array
    vectomatmap, conjsourceindices, conjtargetindices =
        calcphiindices(frequencies, conjsym(frequencies))
    NLj = length(Ljb.nzval)
    phimatrix = zeros(Complex{Float64}, (frequencies.Nw..., NLj))
    phitd, irfftplan, _ = plan_applynl(phimatrix, CPU())
    branchflux = nl.Rbnm*initialguess(nl.nodeflux)
    phivectortomatrix!(branchflux[nl.Ljbm.nzind], phimatrix, vectomatmap,
        conjsourceindices, conjtargetindices, NLj)
    applyifft!(phitd, phimatrix, irfftplan)
    relations = calcjunctionrelations(psc.componenttypes, psc.nodeindices,
        psc.junctioncprs, psc.topology.edge2indexdict, Ljb)
    phitd .= sin.(phitd)
    checkjunctiondc(phitd, Ljb.nzind, junctionbranchnames(psc),
        isnothing(relations) ? nothing : sinusoidalmask(relations))
    return nothing
end

# The frequency domain array and the real Jacobian plan of a reused system, once it is checked to be built for the frequency domain
# array size `Nwtuple`, the precision and the backend of this solve. A
# function barrier: a reuse holds its system untyped, and each field read
# from it outside one boxes a copy of the system.
function reusedparts(sys::HBSystem, Nwtuple::Dims, precision, backend)
    pm = sys.phimatrix
    (size(pm) == Nwtuple && eltype(pm) == Complex{precision} &&
     KernelAbstractions.get_backend(pm) == backend) ||
        throw(ArgumentError("the system handed in for reuse was built for a different mode grid, precision or backend; hand in a fresh `HBReuse`."))
    return pm, sys.realjacobianplan
end

"""
    hostsystem(sys::HBSystem, Nbranches::Integer, bnm, relations)

An [`HBSystem`](@ref) on the host in double precision at the values of
`sys`, with its own transforms, workspaces and copies of the value arrays
and of the mode frequency diagonals, which a reuse retuned to other tone
frequencies rewrites: the system the operating point of a solve on a
device, in single precision, or through a reuse is differentiated on.
The source `bnm` and the junction relations `relations` (`nothing` when
every junction is sinusoidal) are the double precision ones the solve was
set up with, rather than the copies `sys` holds in the precision of its
iteration.
"""
function hostsystem(sys::HBSystem, Nbranches::Integer, bnm, relations)
    phimatrix = zeros(ComplexF64, size(sys.phimatrix))
    phimatrixtd, irfftplan, rfftplan = plan_applynl(phimatrix, CPU())
    return HBSystem(sys.Rbnm, copy(sys.invLnm), copy(sys.Gnm), copy(sys.Cnm),
        copy(sys.wmodesm), copy(sys.wmodes2m), bnm, sys.Ljb, sys.Ljbm,
        sys.Lscale, Nbranches, sys.freqindexmap, sys.conjsourceindices,
        sys.conjtargetindices, phimatrix, phimatrixtd, irfftplan, rfftplan,
        sys.modelayout, nothing, nothing, CPU(); relations = relations)
end

"""
    calcsources(modes, sources, portindices, portnumbers, nodeindices,
        edge2indexdict, Lscale, Nnodes, Nbranches, Nmodes)

The source vector in the branch basis: for each source, the current at
its port and mode scaled by `Lscale/phi0`, at the index of that port's
branch and mode; zero elsewhere. A source drives its current into the
port's first terminal, as written, and draws it from the second, as the
transient does: a branch runs from its lower node index to its higher
(see [`circuittopology`](@ref)), so the current enters the branch with the
sign of the port's orientation along it. A source at a port the circuit
does not have, at a mode the truncation removed, or at the zero frequency
mode with a complex amplitude is an `ArgumentError`.

# Examples
```jldoctest
modes = [(0,), (1,)]
sources = [(mode = (0,), port = 1, current = 0.0005), (mode = (1,), port = 1, current = 1.0e-10)]
portindices = [1]
portnumbers = [1]
nodeindices = [2 2 2 2 0 2 3 4 3 3; 1 1 1 1 0 3 4 1 1 1]
edge2indexdict = Dict((1, 2) => 1, (3, 1) => 2, (1, 3) => 2, (4, 1) => 3, (2, 1) => 1, (1, 4) => 3, (3, 4) => 4, (4, 3) => 4)
Lscale = 1.005e-9 + 0.0im
Nnodes = 4
Nbranches = 4
Nmodes = 2
JosephsonCircuits.calcsources(modes, sources, portindices, portnumbers,
    nodeindices, edge2indexdict, Lscale, Nnodes, Nbranches, Nmodes)

# output
8-element Vector{ComplexF64}:
    1526.8637851180192 + 0.0im
 0.0003053727570236038 + 0.0im
                   0.0 + 0.0im
                   0.0 + 0.0im
                   0.0 + 0.0im
                   0.0 + 0.0im
                   0.0 + 0.0im
                   0.0 + 0.0im
```
"""
function calcsources(modes, sources, portindices, portnumbers, nodeindices,
    edge2indexdict, Lscale, Nnodes, Nbranches, Nmodes)

    bbm = zeros(Complex{Float64}, Nbranches*Nmodes)

    # port number -> position, and mode -> position
    portdict = Dict{eltype(portnumbers), eltype(portindices)}()
    for i in eachindex(portindices)
        portdict[portnumbers[i]] = portindices[i]
    end

    modedict = Dict{eltype(modes), Int}()
    for i in eachindex(modes)
        modedict[modes[i]] = i
    end

    for source in sources

        port = source[:port]
        mode = source[:mode]
        current = source[:current]

        # a direct current is real: the phase of a complex amplitude has no
        # meaning at zero frequency, and stamping its real part would drop
        # the imaginary part without a word
        if all(iszero, mode) && !iszero(imag(current))
            throw(ArgumentError(lazy"The direct current source at port $(port) has the complex amplitude $(current); a source at the zero frequency mode $(mode) must be real."))
        end


        if haskey(portdict, port)
            portindex = portdict[port]

            if haskey(modedict, mode)
                # the current at this port's branch and this mode, scaled by
                # the solver scale over the flux quantum, into the port's
                # first terminal: along the branch when that is the higher
                # node, which the branch enters
                modeindex = modedict[mode]
                n1, n2 = nodeindices[1, portindex], nodeindices[2, portindex]
                sign = n1 > n2 ? 1 : -1
                bbm[(edge2indexdict[(n1, n2)]-1)*Nmodes+modeindex] +=
                    sign*Lscale*current/phi0
            else
                throw(ArgumentError(lazy"Source mode $(mode) is not among the retained modes; the truncation (`Nharmonics`, `maxintermodorder`, `dc`, `odd`, `even`, `frequencywindow`) removed it."))
            end
        else
            throw(ArgumentError(lazy"Source port $(port) not found."))
        end
    end

    return bbm
end

"""
    addconstantsources!(bbm, componenttypes, componentnames, nodeindices,
        vvn, topology, modes, Lscale, Nmodes)

Add the constant current sources of the netlist to the source vector in
the branch basis: a `CurrentSource` component of value `I` drives the zero
frequency mode, on its own branch and in the orientation the graph gave
that branch, as the transient reads it. It drives `I` through itself from
its first terminal to its second: it draws the current from the node at
its first terminal and delivers it to the node at its second, the
opposite sense of a port source, which injects its current into the
port's first (positive) terminal. The mode must be retained: a nonzero
source without it is an error, so that a netlist carrying a constant
source is never solved without its bias in silence.
"""
function addconstantsources!(bbm, componenttypes, componentnames, nodeindices,
    vvn, topology, modes, Lscale, Nmodes)

    dcmode = findfirst(m -> all(iszero, m), modes)
    endpoints = nothing
    for (k, t) in enumerate(componenttypes)
        t == :I || continue
        value = vvn[k]
        (value isa Number && !checkissymbolic(value)) || throw(ArgumentError(
            lazy"The current source $(componentnames[k]) has the value $(value); a constant current source needs a numeric value."))
        iszero(imag(value)) || throw(ArgumentError(
            lazy"The current source $(componentnames[k]) has the complex value $(value); a constant current is real."))
        current = real(value)
        iszero(current) && continue
        isnothing(dcmode) && throw(ArgumentError(
            lazy"The circuit has the constant current source $(componentnames[k]) of $(current) A, which drives the zero frequency mode; retain the mode with dc = true, or remove the source."))
        n1, n2 = nodeindices[1, k], nodeindices[2, k]
        b = topology.edge2indexdict[(n1, n2)]
        isnothing(endpoints) && (endpoints = branchendpoints(topology.Rbn, topology.Nbranches))
        # the branch current is positive toward the branch's destination,
        # the source's toward its second terminal
        sign = (endpoints[1][b], endpoints[2][b]) == (n1, n2) ? 1 : -1
        bbm[(b - 1)*Nmodes + dcmode] += sign*Lscale*current/phi0
    end
    return bbm
end
