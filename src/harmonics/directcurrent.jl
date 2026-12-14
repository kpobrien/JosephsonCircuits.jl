# Direct current in the harmonic balance system.
#
# The zero frequency mode of the periodic state is the static node flux, and
# a voltage is its time derivative, so the periodic state alone carries no
# average voltage: a resistor is an open circuit there and a scattering
# block sees `i = 0`. This file is everything the solver does about that,
# in the order it happens: the gauge which pins the static flux of every
# floating inductive subnetwork; the average voltages carried as unknowns
# beside the periodic state, with the resistor conductance as their
# equations and the resistor current as their coupling into the nodal rows;
# the zero frequency pencil of each scattering block, whose port currents
# the solver already carries; the direct current subsystem those rows form,
# its classification (which redundant equations to give up, and when a free
# direction is refused), its exact factorization where the state lives; and
# the block as a matrix, so that its contribution to the residual and the
# Jacobian-vector product is three array operations on the window.
#
# The canonical state layout these rows are written against, `[internal |
# vdc]`, is in harmonics/layout.jl; the canonical operators and the
# preconditioner wrapper which apply them are in harmonics/canonical.jl.

# =====================================================================
# The gauge at zero frequency: the static flux of a floating inductive
# subnetwork is fixed to a reference, one node per subnetwork.

"""
    pairedcurrents(psc::CompiledCircuit, vvn, coupledbranches)

The pairs of blocks `(node, current)` of a solve with a zero frequency mode
whose row blocks a structured factorization exchanges
([`factorizationlayout`](@ref)): a node of each group which coupled
inductors tie to the rest of the circuit, and the promoted current of the
inductor which ties it. The groups are those the other inductors and the
junctions join, without a tie to ground at zero frequency (the `inductive`
groups of [`Subnetworks`](@ref) without the coupled inductors), single nodes
included. The sum of a group's rows holds no node flux at zero frequency,
only the currents which enter it, so its node blocks are singular however
its nodes are ordered: the last one's pivot has to be an entry of such a
current. The coupled inductors between different groups join them in trees,
grown breadth first from ground and, for groups no such inductor joins to
ground, from a group which keeps its own rows, held by the gauge. Each group
is paired with the inductor which joins it to its tree, at the node that
inductor ends on: the node's flux is eliminated by the inductor's row and
the current by the node's, both by an entry of the incidence matrix, one in
magnitude whatever the inductances and their coupling. There are no pairs
where every group so tied is one node, whose zero diagonal the matching
pairs with a current by its values. `coupledbranches` are the branch of each
coupled inductor, in the order of their currents.
"""
function pairedcurrents(psc::CompiledCircuit, vvn, coupledbranches)
    paired = Tuple{Int,Int}[]
    isempty(coupledbranches) && return paired
    types, nodes, Nnodes = psc.componenttypes, psc.nodeindices, psc.Nnodes
    coupled = falses(length(types))
    for (_, i, j) in psc.couplings
        coupled[i] = coupled[j] = true
    end
    stiff = [(t === :L || t === :Lj) && !coupled[k] && joins(t, vvn[k], true)
        for (k, t) in enumerate(types)]
    apart = nodegroups(Nnodes, nodes[1, :], nodes[2, :], stiff)
    # the inductors between different groups, at each group the group of the
    # other end, the node block there and the inductor; ground, the group
    # zero, has no row, and the nodes of `apart` have it first
    joined = [NTuple{3,Int}[] for _ in 0:length(apart.groups)]
    Rnb = sparse(transpose(psc.topology.Rbn))
    several = false
    for (r, b) in enumerate(coupledbranches)
        # ground is left out of `Rnb`, and so is a node at both ends
        ends = rowvals(Rnb)[nzrange(Rnb, b)]
        p, q = get(ends, 1, 0), get(ends, 2, 0)
        g, h = apart.groupof[p + 1], apart.groupof[q + 1]
        g == h && continue
        push!(joined[g + 1], (h, q, r))
        push!(joined[h + 1], (g, p, r))
        several |= any(k -> k > 0 && length(apart.groups[k]) > 1, (g, h))
    end
    several || return paired
    seen = falses(length(joined))
    for root in eachindex(joined)
        seen[root] && continue
        seen[root] = true
        queue = [root]
        while !isempty(queue)
            for (h, q, r) in joined[popfirst!(queue)]
                (iszero(h) || seen[h + 1]) && continue
                seen[h + 1] = true
                push!(queue, h + 1)
                push!(paired, (q, Nnodes - 1 + r))
            end
        end
    end
    return paired
end

"""
    isnumericallyzero(value, terms)

Return `true` if `value`, the floating point result of a linear combination of
the given `terms`, is approximately zero up to roundoff error.

# Examples
```jldoctest
julia> JosephsonCircuits.isnumericallyzero(2*pi*1.0 + (2*pi*(5e9-1) - 2*pi*5e9), (2*pi*1.0, -2*pi*5e9, 2*pi*(5e9-1)))
true

julia> JosephsonCircuits.isnumericallyzero(2*pi*1.0, (2*pi*1.0, 0.0, 0.0))
false
```
"""
function isnumericallyzero(value, terms)
    isfinite(value) || throw(ArgumentError("The combined mode frequency "*
        "must be finite."))
    all(isfinite, terms) || throw(ArgumentError("Every contributing "*
        "frequency term must be finite."))
    return isnumericallyzero(value, sum(abs, terms; init = 0.0), length(terms))
end

# the core of the criterion from a precomputed magnitude sum and term
# count, so callers checking many combinations against the same terms (the
# per signal frequency, per mode validation of hblinsolve) can precompute
# the scale once instead of materializing a term vector per combination.
# this is the single definition of the tolerance: `margin` times the
# rounding error bound `gamma_n` of the `n` operations which combine the
# terms, times their magnitude sum.
function isnumericallyzero(value, scale::Real, nterms::Integer;
        margin::Real = 4)
    n = max(1, 2*nterms - 1)
    epsT = eps(one(float(real(scale))))
    gamma = n*epsT/(1 - n*epsT)
    return abs(value) <= margin*gamma*scale
end

# The largest imaginary part, relative to the real part of a resistor's
# conductance, to the magnitude of an inductance's inverse, or of a source
# coefficient or the largest one, which a zero frequency conductance,
# inverse inductance or source current may carry as roundoff: each is real
# by construction, and an expression whose imaginary part cancels
# analytically leaves roundoff when evaluated.
const DCIMAGTOL = sqrt(eps(Float64))

"""
    calcdcgaugeindices(floatingcomponents::Vector{Vector{Int}},
        wmodes::Vector, Nmodes::Int)

Return the indices of the node flux variables to which a gauge fixing
equation will be added. For each floating component of the static
flux-stiffness graph (the `inductive` groups of [`Subnetworks`](@ref)) and each mode
with zero frequency (DC), one index is returned, corresponding to the
lowest-numbered node of the component (the reference node). The DC flux of
a floating component only enters the equations through differences of node
fluxes within the component, so exactly one constraint per component and
zero-frequency mode removes the gauge degree of freedom without
overconstraining the system. The DC node flux reported as zero depends on the
node ordering (the `sorting` keyword of [`compile`](@ref)): the reference is the
lowest-numbered node of each component after sorting. All physical quantities
are gauge independent and unaffected by this choice.

# Examples
```jldoctest
julia> JosephsonCircuits.calcdcgaugeindices([[2],[3,4]],[0.0,2pi*4e9],2)
2-element Vector{Int64}:
 1
 3

julia> JosephsonCircuits.calcdcgaugeindices([[2],[3,4]],[2pi*4e9,2pi*8e9],2)
Int64[]
```
"""
function calcdcgaugeindices(floatingcomponents::Vector{Vector{Int}},
    wmodes::Vector, Nmodes::Int)

    gaugeindices = Int[]
    for component in floatingcomponents
        # the reference node of the component. nodes are "one indexed" so
        # subtract 2 to find the position in the matrices, which exclude the
        # ground node.
        p = first(component)
        for m in 1:Nmodes
            if iszero(wmodes[m])
                push!(gaugeindices, (p-2)*Nmodes + m)
            end
        end
    end
    sort!(gaugeindices)

    return gaugeindices
end

# Direct current through resistors.
#
# The harmonic balance state is periodic node flux, so a voltage is its time
# derivative and appears as `V = i*w*phi0*phi`. At zero frequency that is
# identically zero, and the linear term
#
#     K = invLnm + im*Gnm*wmodesm - Cnm*wmodes2m
#
# carries no conductance in its direct current rows: a resistor is an open
# circuit at DC. That is right for a capacitor and wrong for a resistor, so a
# current source driving a resistor could not develop I*R.
#
# The missing coordinate is the linear in time part of the flux, equivalently
# the average node voltage:
#
#     Phi(t) = phi0*phitilde(t) + P*v*t
#
# with `phitilde` periodic and `v` the average voltages. A finite inductor or
# a zero voltage Josephson junction requires zero average voltage across its
# branch, so `v` is constant on each connected component of the finite L/Lj
# graph, the `inductive` groups of `Subnetworks`.
#
# Summing the DC Kirchhoff equation over the nodes of a component cancels
# every inductor and junction branch current, because both of its terminals
# lie inside the component and the current appears with both signs. That
# holds whatever produced the current, rectification of the drive by the
# junction nonlinearity included, so what remains is linear in the average
# voltages alone:
#
#     Y v = j,   Y = P'G0P,   j = P'i_source,0
#
# The average voltages are carried as unknowns beside the periodic state,
# with these rows as their equations and the resistor current `G0 P v` as
# their coupling into the zero frequency nodal rows; a scattering block adds
# its own zero frequency relation between its port voltages and the port
# currents the solver already carries. That block of unknowns, one per
# floating component and one per block port current, has rows which see no
# periodic state, and it is built, classified and solved apart from the
# periodic problem, as a sparse system (see the sections below).
#
# It is classified whenever a zero frequency mode exists, and solved only
# when it has something to find. With no direct current injected every
# average voltage is zero, and so is every block current a nonsingular
# relation determines from them, so the periodic system as stamped -- a
# resistor open at zero frequency, a block with `i = 0` -- is exact and is
# solved alone. What the classification decides is whether that is so: a
# short or an ideal through in parallel with an inductive path leaves a
# current undetermined whether or not anything drives it, and is refused
# either way rather than given the zero it happens to start at.
#
# The conductance is stamped from the resistors, the port environments
# among them, rather than read from the assembled `Gnm`. A resistor whose
# terminals lie on one static flux component carries no direct current and
# is left out: summed into the diagonal of `Gnm` beside a small conductance
# to the rest of the circuit, its conductance rounds that one away, and the
# reduction to components, which cancels it again, cannot recover it.

"""
    DCConductancePlan

The topology of the direct current voltage block.

Built from the circuit and the conductance of its resistors; holds nothing
which depends on the sources. It exists whenever there is a zero frequency
mode, with no components when every node is held at zero by an inductive
path to ground, so that the block relations and the classification have the
nodal rows and the conductance to work from.

# Fields
- `modeindex`: the zero frequency mode.
- `components`: the nodes of each floating static flux component.
- `componentof`: the component index of each node, zero for a node whose
    average voltage is fixed at zero by a path to ground through inductance.
- `lift`: `P`, mapping a component voltage to its nodes.
- `conductance`: `G0`, the direct current conductance in the solver's scaled
    units, of the resistors which can carry direct current (see
    [`dcconductance`](@ref)).
- `reduced`: `Y = P'G0P`, the conductance seen between components.
- `voltagescale`: `Z0/Lscale`, which puts an average voltage in the units of
    a block current. In the solver's units a voltage is `V/phi0` and a
    current `I Lscale/phi0`, so the voltage across the reference impedance
    `Z0` is `Z0/Lscale` times the current through it. The classification
    scales the average voltages by it (see [`dcpinning`](@ref)).
- `dcgroup`: the `dc` group of [`Subnetworks`](@ref) of each component,
    zero for one a resistor ties to ground.
- `positive`: whether every resistor between the component and another one
    or ground carries a positive conductance, so that the component's rows
    are those of a weighted Laplacian, whose null vectors `dcgroup` gives.
"""
struct DCConductancePlan{Tv,Ti}
    modeindex::Int
    components::Vector{Vector{Int}}
    componentof::Vector{Int}
    lift::SparseMatrixCSC{Tv,Ti}
    conductance::SparseMatrixCSC{Tv,Ti}
    reduced::SparseMatrixCSC{Tv,Ti}
    voltagescale::Float64
    dcgroup::Vector{Int}
    positive::Vector{Bool}
end

"""
    DCConductanceSolution

The solved average voltages.

`nodevoltage` is in volts, indexed by node with ground first and identically
zero. On a floating island only voltage differences are physical; one
component of it is held at zero as a reference.

A solution exists exactly when the analysis has a zero frequency mode. When
no direct current is injected it is the zero every average voltage sits at,
which is an answer and not the absence of one: a node shorted to ground
sits at zero volts. Only an analysis with no zero frequency mode has no
average voltage to report.

# Fields
- `nodevoltage`: volts, indexed by node with ground first and identically
    zero.
"""
struct DCConductanceSolution{T}
    nodevoltage::Vector{T}
end

"""
    dcconductance(componenttypes, nodeindices, vvn, componentof, n)

The direct current conductance of the resistors, an `n` by `n` matrix of
`ComplexF64` over the nodes with ground dropped, stamped as the nodal
conductance matrix is: the frequency independent resistors in table order,
then the frequency dependent ones, each at its value at zero frequency.

A resistor whose terminals have one `componentof`, the same static flux
component or both held at zero, carries no direct current, and its stamp is
left out. Those are the stamps a conductance between components loses
precision to: added to a diagonal beside a small conductance to the rest of
the circuit, a large one rounds the small one away, and the reduction to
components, which cancels the large one again, cannot recover it.

Throws an `ArgumentError` for an entry which is not finite, or has an
imaginary part above `DCIMAGTOL` times the sum of the magnitudes of the
stamps it sums.

# Examples
```jldoctest
julia> Matrix(JosephsonCircuits.dcconductance([:R, :R], [2 2; 3 1], Any[1e-6, 1e9], [0, 1, 1], 2))
2×2 Matrix{ComplexF64}:
 1.0e-9+0.0im  0.0+0.0im
    0.0+0.0im  0.0+0.0im
```
"""
function dcconductance(componenttypes::Vector{Symbol},
        nodeindices::Matrix{Int}, vvn::AbstractVector,
        componentof::Vector{Int}, n::Integer)
    I, J, V = Int[], Int[], ComplexF64[]
    # the frequency dependent resistors after the others, as `freqsubst`
    # adds them to the assembled matrix, so that a stamp sums as it does
    # there
    for frequencydependent in (false, true), i in eachindex(componenttypes)
        componenttypes[i] == :R || continue
        v = vvn[i]
        (v isa FrequencyDependent) == frequencydependent || continue
        n1, n2 = nodeindices[1, i], nodeindices[2, i]
        componentof[n1] == componentof[n2] && continue
        g, h = dcconductances(v)
        n1 > 1 && (push!(I, n1-1); push!(J, n1-1); push!(V, g))
        n2 > 1 && (push!(I, n2-1); push!(J, n2-1); push!(V, g))
        if n1 > 1 && n2 > 1
            push!(I, n1-1); push!(J, n2-1); push!(V, h)
            push!(I, n2-1); push!(J, n1-1); push!(V, h)
        end
    end
    G = sparse(I, J, V, n, n)
    # each entry is judged against the magnitudes of the stamps it sums, on
    # the same pattern
    scale = sparse(I, J, abs.(V), n, n)
    for k in eachindex(nonzeros(G))
        checkdcconductance(nonzeros(G)[k], nonzeros(scale)[k])
    end
    return G
end

# A conductance carries direct current only if it is finite and real: a
# complex one at zero frequency has no steady state meaning, and would come
# from a frequency dependent law whose limit at DC is not a conductance, so
# it is refused rather than partly used. An entry `g` of the conductance is
# held to that, and its imaginary part to a tolerance rather than an exact
# zero, because one which cancels analytically, between resistors of
# conjugate values in parallel or within an expression, leaves roundoff;
# the scale is `scale`, the sum of the magnitudes of the stamps the entry
# sums, so the decision depends neither on the circuit's units nor on
# what else it holds.
function checkdcconductance(g::Number, scale::Real)
    isfinite(g) ||
        throw(ArgumentError(lazy"The zero frequency conductance of this circuit has the entry $(g), which is not finite. A component whose conductance at zero frequency is unbounded has no direct current behavior for the solver to use; give it a finite value at DC or remove the direct current drive."))
    abs(imag(g)) <= DCIMAGTOL*scale ||
        throw(ArgumentError(lazy"The zero frequency conductance of this circuit has the entry $(g), whose imaginary part is not roundoff. A component whose conductance at zero frequency is complex has no direct current behavior for the solver to use; give it a real value at DC or remove the direct current drive."))
    return nothing
end

"""
    checkdcinductances(componenttypes, componentnames, vvn)

Throw an `ArgumentError`, naming the component, for an inductor whose
inverse inductance at zero frequency, or a mutual inductor whose coupling
coefficient, has an imaginary part above `DCIMAGTOL` times its magnitude.
The flux of a direct current is real, so a complex inductance, which stands
for a loss at a nonzero frequency, has no direct current behavior. An inductor open at zero frequency, of infinite
inductance there, passes.
"""
function checkdcinductances(componenttypes::Vector{Symbol},
        @nospecialize(componentnames), @nospecialize(vvn))
    for (i, type) in enumerate(componenttypes)
        v = vvn[i]
        type === :K && abs(imag(v)) > DCIMAGTOL*abs(v) && throw(ArgumentError(
            lazy"The mutual inductor $(componentnames[i]) has the complex coupling coefficient $(v) at zero frequency, where a mutual inductance is real. Use a real coupling, with the loss in a resistor."))
        type === :L || continue
        L = ComplexF64(v isa FrequencyDependent ? v.f(0.0) : v)
        y = inv(L)
        abs(imag(y)) > DCIMAGTOL*abs(y) && throw(ArgumentError(
            lazy"The inductor $(componentnames[i]) has the complex inductance $(L) at zero frequency, where an inductance is real. Use a real inductance with its loss in a resistor, across the inductor for a superconductor and in series for a normal metal, or, for an inductor which is not coupled, a `FrequencyDependent` value which is real at zero frequency."))
    end
    return nothing
end

# the diagonal and the off diagonal stamp of a resistor at zero frequency,
# computed as the nodal assembly and `freqsubst` compute them
function dcconductances(v::FrequencyDependent)
    r = ComplexF64(v.f(0.0))
    return termvalue(TERM_CONDUCTANCE, Int8(1), r),
        termvalue(TERM_CONDUCTANCE, Int8(-1), r)
end
dcconductances(v::Real) = (1/Float64(v), 1/(-Float64(v)))
dcconductances(v::Complex) = (1/ComplexF64(v), 1/(-ComplexF64(v)))

"""
    dcconductanceplan(sn::Subnetworks, componenttypes, nodeindices, vvn,
        Lscale, wmodes, Nnodes, voltagescale)

Build the [`DCConductancePlan`](@ref), or `nothing` when there is no zero
frequency mode and so no average voltage at all, on the `inductive` groups
of `sn`, the components. The conductance is that of
the resistors (`componenttypes` `:R`) at zero frequency, a frequency
dependent one evaluated there, in the solver's units, `Lscale` times the
conductance; a resistor with both terminals on one static flux component, or
both held at zero, carries no direct current and is left out (see
[`dcconductance`](@ref)). `voltagescale` is `Z0/Lscale`, the reference
impedance over the solver scale (see [`calcsolverscale`](@ref)).

Neither an empty conductance nor an empty set of floating components is a
reason to build none. A circuit whose only direct current devices are
scattering blocks has an empty `G0` and still needs the block rows; a
circuit whose every node is held at zero by an inductive path to ground
has no voltage to solve for and still has block currents to classify, and
gating on either left such a block with the artificial `i = 0` row the
stamp writes and nothing looking at whether that row is right.

Throws an `ArgumentError` when an entry of the zero frequency conductance
is not finite or not real to the scale of its stamps, which has no direct
current meaning.
"""
function dcconductanceplan(sn::Subnetworks,
        componenttypes::Vector{Symbol}, nodeindices::Matrix{Int},
        vvn::AbstractVector, Lscale::Real, wmodes::AbstractVector,
        Nnodes::Integer, voltagescale::Real)
    floatingcomponents = sn.inductive.groups

    m0 = findfirst(iszero, wmodes)
    isnothing(m0) && return nothing

    n = Nnodes - 1
    # node -> component, zero for ground and for anything held at zero by an
    # inductive path to it
    componentof = zeros(Int, Nnodes)
    for (k, nodes) in enumerate(floatingcomponents), p in nodes
        componentof[p] = k
    end
    G0c = dcconductance(componenttypes, nodeindices, vvn, componentof, n)
    rmul!(G0c, Lscale)
    G0 = SparseMatrixCSC(size(G0c)..., G0c.colptr, G0c.rowval,
        real.(nonzeros(G0c)))

    nc = length(floatingcomponents)

    # The conductance seen between components, Y = P'G0P. A conductance to
    # ground appears in G0 only as a diagonal entry, because the ground node
    # has no row of its own; a floating one contributes +g to two diagonals
    # and -g to two off diagonals. So the row sum of G0 at a node is exactly
    # its conductance to ground, which is what tells a grounded component
    # from a floating one. Each entry of G0 between two floating nodes adds
    # to the entry of their two components.
    rows = rowvals(G0)
    vals = nonzeros(G0)
    Yi, Yj, Yv = Int[], Int[], eltype(G0)[]
    for col in 1:n
        b = componentof[col+1]
        iszero(b) && continue
        for r in nzrange(G0, col)
            a = componentof[rows[r]+1]
            iszero(a) && continue
            push!(Yi, a); push!(Yj, b); push!(Yv, vals[r])
        end
    end
    Y = sparse(Yi, Yj, Yv, nc, nc)

    nlift = sum(c -> count(>(1), c), floatingcomponents; init = 0)
    lift = sparse(
        [p-1 for c in floatingcomponents for p in c if p > 1],
        [k for (k, c) in enumerate(floatingcomponents) for p in c if p > 1],
        ones(eltype(G0), nlift), n, nc)

    dcgroup = [sn.dc.groupof[first(c)] for c in floatingcomponents]
    positive = fill(true, nc)
    for i in eachindex(componenttypes)
        componenttypes[i] === :R || continue
        a, b = componentof[nodeindices[1, i]], componentof[nodeindices[2, i]]
        a == b && continue
        g = first(dcconductances(vvn[i]))
        (iszero(g) || (isreal(g) && real(g) > 0)) && continue
        iszero(a) || (positive[a] = false)
        iszero(b) || (positive[b] = false)
    end
    return DCConductancePlan(Int(m0), [Int.(c) for c in
        floatingcomponents], componentof, lift, G0, Y, Float64(voltagescale),
        dcgroup, positive)
end

# =====================================================================
# The equation as explicit rows.
#
# Eliminating the average voltages before Newton -- solving `Y v = j` once
# and folding the resistor current `G0 P v` into the zero frequency source
# -- is exact only while the direct current devices are linear conductances
# and the sources are prescribed. A scattering block's direct current
# relation is a pencil between its port voltages and its port currents, so
# the current is a genuine unknown and there is nothing to eliminate; a
# short or an ideal through has a free current direction and no determined
# value at all. Reaching those needs `v` carried as an unknown with its
# equation as a row, which is what this builds.
#
# The row is the component sum. Adding the zero frequency Kirchhoff
# equations over the nodes of one static flux component cancels every
# inductor and junction branch current, because both terminals of such a
# branch lie inside the component and the current enters with both signs --
# rectified mixing products included, since the cancellation is a statement
# about the topology and not about what produced the current. So the row
# sees no periodic state, and the Jacobian is block triangular:
#
#     [ Jpp  Jpv ]      Jpv = G0 P on the zero frequency nodal rows
#     [  0   Y   ]
#
# which is why an explicit `v` costs a constant sparse solve and does not
# make the nonlinear problem harder. Solving that triangular system by
# substitution is exactly the elimination, which is the sense in which the
# explicit rows and a hand elimination must agree and the reason the tests
# can demand it.
#
# A floating island fixes no absolute voltage, so `Y` is singular on it and
# only differences are physical. Something has to choose a reference, but
# nothing here does: these rows are the physics, and which of them is
# redundant is not decided by the resistors alone. A block joining an island
# to the rest of the circuit can make a row the resistors called redundant
# necessary, and a reference chosen before the blocks were assembled would
# have thrown that row away. The reference is chosen once the whole
# descriptor exists, in `dcpinning`.

"""
    TransportRows

The transport rows `Y v = j` of the explicit direct current block,
together with the coupling into the zero frequency nodal rows.

# Fields
- `plan`: the topology.
- `Y`: `P'G0P`, unreferenced. It is singular on a floating island, which is
  correct: these rows state the physics and say nothing about where the
  potential is measured from.
- `j`: the injected current.
- `jscale`: the magnitude of the injection into each component, the sum of
  the magnitudes of the zero frequency source coefficients `j` sums, which
  the solvability of a floating component is judged against (see
  [`dcpinning`](@ref)).
- `coupling`: `G0 P`, the resistor current each component's voltage drives
  into the nodes, indexed by node with ground dropped.

See [`transportrows`](@ref) and [`DCConductancePlan`](@ref).
"""
struct TransportRows{T}
    plan::DCConductancePlan
    Y::SparseMatrixCSC{T,Int}
    j::Vector{T}
    jscale::Vector{T}
    coupling::SparseMatrixCSC{T,Int}
end

"""
    nvoltages(t::TransportRows)

The number of explicit average voltages, one per floating static flux
component.
"""
nvoltages(t::TransportRows) = length(t.j)

"""
    transportrows(plan::DCConductancePlan, bnm, Nmodes)

Build the [`TransportRows`](@ref) for a source `bnm`.

`bnm` must be the applied source, not one corrected for the resistor
current: that current appears here as the coupling term, and taking it
from a corrected source would count it twice.
"""
function transportrows(plan::DCConductancePlan, bnm::AbstractVector,
        Nmodes::Integer)
    T = float(real(eltype(plan.reduced)))
    j, jscale = dcsourcecurrent(plan, bnm, Nmodes)
    coupling = SparseMatrixCSC{T,Int}(plan.conductance * plan.lift)
    return TransportRows(plan, SparseMatrixCSC{T,Int}(plan.reduced), j,
        jscale, coupling)
end

"""
    transportresidual!(Fv, t::TransportRows, v)

The transport row residual `Y v - j`, in place.
"""
function transportresidual!(Fv::AbstractVector, t::TransportRows,
        v::AbstractVector)
    mul!(Fv, t.Y, v)
    Fv .-= t.j
    return Fv
end

"""
    transportcurrent!(d, t::TransportRows, v)

The direct resistor current `G0 P v` each node carries, in place, indexed by
node with ground dropped. This is the coupling `Jpv` applied to `v`, and it
is the quantity a hand elimination would subtract from the source.
"""
function transportcurrent!(d::AbstractVector, t::TransportRows,
        v::AbstractVector)
    mul!(d, t.coupling, v)
    return d
end

"""
    dcsolutionfrom(plan::DCConductancePlan, v::AbstractVector)

Package the solved component voltages as a
[`DCConductanceSolution`](@ref), the one form in which the direct current
answer is reported.
"""
function dcsolutionfrom(plan::DCConductancePlan, v::AbstractVector)
    T = float(real(eltype(v)))
    n = size(plan.lift, 1)
    nv = zeros(T, n + 1)
    for (k, nodes) in enumerate(plan.components), p in nodes
        p > 1 && (nv[p] = v[k])
    end
    return DCConductanceSolution(phi0 .* nv)
end

"""
    dcsourcecurrent(plan::DCConductancePlan, bnm, Nmodes)

The direct current injected into each static flux component, validated,
and the sum of the magnitudes of the source coefficients it sums.

The zero frequency mode is self conjugate, so its source coefficient is real
by construction; an imaginary part there is not a small direct current but a
sign that the source assembly or the mode layout is wrong, and taking the
real part of it would carry that error silently into the answer. It is
refused instead, against a tolerance relative to the largest coefficient of
the zero frequency source, so the decision does not depend on the units the
circuit is written in.
"""
function dcsourcecurrent(plan::DCConductancePlan, bnm::AbstractVector,
        Nmodes::Integer)
    T = float(real(eltype(plan.reduced)))
    nc = size(plan.reduced, 1)
    # the scale the imaginary parts are judged against, from the source
    # itself rather than from a fixed number
    scale = zero(T)
    for nodes in plan.components, p in nodes
        p > 1 || continue
        b = bnm[(p-2)*Nmodes + plan.modeindex]
        isfinite(b) || throw(ArgumentError(lazy"The zero frequency source at node $(p) is $(b), which is not finite. A direct current drive has to be a finite real current."))
        scale = max(scale, abs(b))
    end
    j = zeros(T, nc)
    jscale = zeros(T, nc)
    for (k, nodes) in enumerate(plan.components), p in nodes
        p > 1 || continue
        b = bnm[(p-2)*Nmodes + plan.modeindex]
        if abs(imag(b)) > DCIMAGTOL*max(abs(real(b)), scale)
            throw(ArgumentError(lazy"The zero frequency source at node $(p) is $(b), which has an imaginary part. The zero frequency mode is self conjugate, so its source is real; an imaginary part there is a source or mode layout error rather than a current, and is refused rather than discarded."))
        end
        j[k] += real(b)
        jscale[k] += abs(real(b))
    end
    return j, jscale
end

"""
    dcinjected(plan::DCConductancePlan, bnm::AbstractVector, Nmodes)

Whether any direct current is injected into a static flux component.

When none is, every average voltage is zero, and so is every block port
current a nonsingular relation determines from them, so the explicit block
has nothing to find: the `i = 0` rows the scattering stamp writes are then
the right answer rather than a simplification, and the block is classified
but not carried. Whether the relations are nonsingular in a way the circuit
can see is what the classification decides, and it does not depend on this.

The test is an exact zero and not a tolerance. A drive is either declared at
the zero frequency mode or it is not: `calcsources` writes the coefficient
of a mode which no source names as exactly zero, so this asks a structural
question and gets a structural answer. A small but nonzero direct current is
a direct current, and is solved for.
"""
dcinjected(plan::DCConductancePlan, bnm::AbstractVector, Nmodes::Integer) =
    any(!iszero, first(dcsourcecurrent(plan, bnm, Nmodes)))

"""
    checkjunctiondc(sintd::AbstractArray, junctionbranches, branchnames,
        sinusoidal = nothing; atol = 1e-2)

Warn about a Josephson junction carrying nearly its critical current at zero
frequency.

The static flux partition treats a junction of finite inductance as a short
at zero frequency, which puts its two terminals in one component and is what
lets the transport rows be the component sum of the nodal equations. That is
true of a junction in the zero voltage state and false of one which is
running, and the difference is whether the junction can carry the direct
current asked of it: the branch current is `Ic*sin(phi)`, so its zero
frequency part is `Ic` times the time average of `sin(phi)`, and no zero
voltage state exists once that average would have to exceed `Ic`.

A junction whose current-phase relation is a [`PolynomialCPR`](@ref) is
skipped: the bound below is the one of the sinusoidal relation, and what a
polynomial does past the range it was fitted on is the user's to judge.

The solver cannot report the failure itself. `sin` is bounded, so the
average it finds is always a fraction of one, and a circuit which has no
periodic solution converges to the nearest thing which is one rather than
announcing that it does not exist. What can be reported is the approach: a
junction whose direct current is within a percent of its critical current is
at the edge of the partition's assumption, and a result there should be
checked against a run at a lower drive.

This is a heuristic about the operating point and not a proof of dynamic
stability, which harmonic balance does not decide.
"""
function checkjunctiondc(sintd::AbstractArray, junctionbranches,
        branchnames::Dict{Int,Vector{String}}, sinusoidal = nothing;
        atol::Real = 1e-2)
    # the last axis is the junction branch and the ones before it are the
    # time grid, which has one axis per tone; the zero frequency Fourier
    # coefficient is the average over all of them
    nt = div(length(sintd), max(size(sintd)[end], 1))
    (iszero(nt) || isempty(junctionbranches)) && return nothing
    # the mean of each junction where the samples are, so that a device
    # reads back one value a junction
    means = tohost(vec(sum(reshape(sintd, nt, :); dims = 1)))
    for k in eachindex(junctionbranches)
        # the reasoning is about the sinusoidal relation, whose current
        # cannot exceed the critical one; a junction given another relation
        # is the user's to reason about
        isnothing(sinusoidal) || sinusoidal[k] || continue
        f = means[k]/nt
        abs(f) < 1 - atol && continue
        b = junctionbranches[k]
        who = join(get(branchnames, b, ["branch $(b)"]), ", ")
        @warn "A Josephson junction is carrying nearly its critical current at zero frequency, so the assumption that it is in the zero voltage state -- which is what lets the static flux partition treat it as a short at direct current -- is marginal here. A junction which cannot carry the direct current asked of it has no zero voltage state at all, and the solver cannot tell you so: the branch current is Ic*sin(phi), which is bounded, so it converges to the nearest periodic thing instead. Check this result against one at a lower drive." junction=who fractionofcritical=abs(f)
    end
    return nothing
end

# =====================================================================
# Scattering blocks at zero frequency: the constitutive pencil of each
# block replaces its `i = 0` row when the circuit injects direct current.

# A scattering block at zero frequency.
#
# `evaluatehybrid!` writes `B = 0`, `C = I` at zero frequency, the equation
# `i = 0`: in the harmonic system alone every block is an open circuit at
# direct current, since the periodic state carries no average voltage for
# a block to respond to. When the circuit injects direct current the
# explicit block (above) carries the average port voltages,
# and each scattering block's zero frequency row is replaced by the same
# pencil it satisfies at every other frequency,
#
#     B(0) V - C(0) i = 0,   B(0) = (I - S(0)) R^(-1/2),
#                            C(0) = (I + S(0)) R^(1/2),
#
# with `V` the average port voltage and `i` the average port current, the
# auxiliary unknown the `i = 0` row would otherwise pin to zero. This adds
# no coordinate; it removes a constraint.
#
# Nothing is inverted, which is the point of the pencil form. A resistive
# block has `I + S(0)` invertible and a determined current. An ideal short
# has `S(0) = -1`, so `C(0) = 0` and the row reads `B(0) V = 0`: the
# voltage is constrained and the current is free, which is why the current
# has to be an unknown rather than a value to be computed.

"""
    DCBlockDescriptor

The zero frequency constitutive pencil of one scattering block.

# Fields
- `B0`, `C0`: `(I - S(0)) R^(-1/2)` and `(I + S(0)) R^(1/2)`, so the block's
  rows read `B0 V - C0 i = 0`.
- `signalnodes`, `refnodes`: the terminals of each port.
- `auxbase`: the auxiliary index base, as in [`StampedScatteringBlock`](@ref).
- `name`: the block's first port, for messages.
"""
struct DCBlockDescriptor
    B0::Matrix{Float64}
    C0::Matrix{Float64}
    signalnodes::Vector{Int}
    refnodes::Vector{Int}
    auxbase::Int
    name::String
end

nports(d::DCBlockDescriptor) = length(d.signalnodes)

"""
    dclimit(sb::StampedScatteringBlock, n, atol)

The zero frequency scattering matrix read from a block's own data, or
`nothing` and the reason the data has none: `:range` when it is tabulated
and does not reach zero, `:nonfinite` when the value there is unbounded,
`:complex` when it has no real limit.

A table which does not reach zero states `S(0)` only by holding or
continuing its end values there; one which refuses to extrapolate, one
which is zero beyond its band, which is a statement about the band and not
about direct current, and a piecewise table outside its bands have no data
at zero.

Read and not decided: what to do about a block with no zero frequency data
depends on whether direct current is asked of it, which is the caller's
question. See [`dcblockdescriptor`](@ref).
"""
function dclimit(sb::StampedScatteringBlock, n::Integer, atol::Real)
    blk = sb.block
    # a pumped block's zero frequency behavior is that of its unconverted
    # response
    pr = blk isa LinearizedScattering ? blk.providers[1] : blk.provider
    holdsdclimit(pr) || return nothing, :range
    S = Array{Complex{Float64},3}(undef, n, n, 1)
    evaluatescattering!(S, blk, [0.0])
    S0 = @view S[:,:,1]
    all(isfinite, S0) || return nothing, :nonfinite
    m = maximum(abs∘imag, S0)
    m <= atol*max(1, maximum(abs, S0)) || return nothing, :complex
    return Matrix{Float64}(real.(S0)), :ok
end

# whether a provider states a zero frequency value; see `dclimit`
holdsdclimit(p::TabulatedMatrixProvider) = holdsdata(p, 0.0) ||
    p.extrapolation === :constant || p.extrapolation === :linear
holdsdclimit(p::PiecewiseTabulatedProvider) = holdsdata(p, 0.0)
holdsdclimit(p) = true

"""
    dcblockdescriptor(sb::StampedScatteringBlock; atol = 1e-10,
        required = true)

Evaluate the zero frequency pencil of a stamped block.

The matrix comes from the block's [`AbstractDCModel`](@ref): by default from
its own scattering data evaluated at zero, and from the stated model when
the block declared one.

Evaluated or stated, `S(0)` must be real and finite. A complex zero
frequency scattering matrix describes a block with no direct current limit,
which is refused here rather than resolved by a convention, on the same
principle as a complex direct current conductance.

A block which states no model and whose data has no zero frequency value is
refused when `required`, which is the case when direct current is injected
and the block would have to carry its share. When none is, the block is
open at zero frequency, which is the `i = 0` row the stamp already writes,
and `nothing` is returned so the caller leaves that row alone: a block
which cannot say what it does at direct current, and is asked to carry
none, carries none. Tabulated data which starts above zero is the common
case, and a circuit driven at its pump alone is not refused for it.
"""
function dcblockdescriptor(sb::StampedScatteringBlock; atol::Real = 1e-10,
        required::Bool = true)
    blk = sb.block
    n = blk.nports
    model = blk.dcmodel
    S0 = if model isa ScatteringLimit
        S0, why = dclimit(sb, n, atol)
        if isnothing(S0)
            required || return nothing
            if why === :range
                throw(ArgumentError(lazy"the scattering block $(sb.name) is tabulated over a frequency range which does not reach zero, so its direct current behavior cannot be read from it, and this circuit injects direct current. State the zero frequency limit with the dcmodel keyword: OpenDC(), ShortDC(), ThroughDC() or ScatteringDC(S0), or pass extrapolation = :constant to hold the lowest tabulated value down to zero."))
            elseif why === :nonfinite
                throw(ArgumentError(lazy"the scattering block $(sb.name) returned a non-finite S(0), so its direct current behavior cannot be read from it. A block whose limit exists but is not evaluable at zero -- a series capacitance written as 1/(im*w*C), whose limit is the open circuit -- has to state that limit with the dcmodel keyword: OpenDC(), ShortDC(), ThroughDC() or ScatteringDC(S0)."))
            else
                throw(ArgumentError(lazy"the scattering block $(sb.name) has a complex S(0); a block with no real zero frequency limit has no direct current behavior to stamp. State the limit with the dcmodel keyword if the block has one."))
            end
        end
        # held to what the block declares, as at every other frequency
        blk isa LinearizedScattering || statednoise(blk) ||
            checkdeclaration(blk, sb.name, [0.0], Float64[])
        S0
    else
        # checked for size and passivity when the block was constructed
        dcscatteringmatrix(model, n)
    end

    r2 = sqrt.(float.(blk.zref))
    B0 = Matrix{Float64}(undef, n, n)
    C0 = Matrix{Float64}(undef, n, n)
    @inbounds for q in 1:n, p in 1:n
        d = p == q ? 1.0 : 0.0
        B0[p,q] = (d - S0[p,q]) / r2[q]
        C0[p,q] = (d + S0[p,q]) * r2[q]
    end
    return DCBlockDescriptor(B0, C0, sb.signalnodes, sb.refnodes, sb.auxbase,
        sb.name)
end

"""
    DCBlockRows

The zero frequency rows of every scattering block in a circuit, ready to be
applied to a canonical state.

# Fields
- `descriptors`: one [`DCBlockDescriptor`](@ref) per block.
- `currentindex`: for each block, the window position of each port's zero
  frequency current: its slot among the zero frequency entries of the state,
  one per node and then one per auxiliary unknown.
- `signalcomponent`, `refcomponent`: for each block, the static flux
  component of each port terminal, or zero where the average voltage is held
  at zero by a path to ground through inductance.
- `scale`: the solver scale (see [`calcsolverscale`](@ref)), which carries
  the average voltage into the units the stamp's rows are written in.
- `transportterms`: `(component, window position of the current, sign)` for
  each block current which crosses a static flux component boundary.

The units are the stamp's throughout. At a nonzero frequency the block's row
is `B (im w scale phi) - C i`, so the stamp's voltage is `scale/phi0` times
the physical one; the explicit direct current coordinate is `v = V/phi0`, so
the same voltage is `scale * v` and the row is `B0 (scale dv) - C0 i` with
the current the solver already carries.
"""
struct DCBlockRows{T}
    descriptors::Vector{DCBlockDescriptor}
    currentindex::Vector{Vector{Int}}
    signalcomponent::Vector{Vector{Int}}
    refcomponent::Vector{Vector{Int}}
    scale::T
    # (component, window position of the current, sign): the block currents
    # which cross a static flux component's boundary and so survive its
    # transport row's sum. A port with both terminals inside one component cancels,
    # exactly as an inductor branch does.
    transportterms::Vector{Tuple{Int,Int,Int}}
end

"""
    dcblockrows(blocks, componentof, Nmodes, modeindex, nnodaldc, scale;
        required = true)

Build the [`DCBlockRows`](@ref) for the stamped blocks of a circuit.

`nnodaldc` is the point in the zero frequency block where the nodal entries
end and the auxiliary ones begin. A block with no zero frequency data is
refused when `required` and left open otherwise; see
[`dcblockdescriptor`](@ref).
"""
function dcblockrows(blocks::AbstractVector, componentof::Vector{Int},
        Nmodes::Integer, modeindex::Integer, nnodaldc::Integer, scale;
        required::Bool = true)
    descriptors = DCBlockDescriptor[]
    currentindex = Vector{Int}[]
    signalcomponent = Vector{Int}[]
    refcomponent = Vector{Int}[]
    for sb in blocks
        d = dcblockdescriptor(sb; required = required)
        isnothing(d) && continue
        n = nports(d)
        idx = Vector{Int}(undef, n)
        for p in 1:n
            # the complex state index of this port's zero frequency current,
            # and the slot it belongs to; the window holds one entry per slot
            # in the same order
            s = sb.auxbase + (p-1)*Nmodes + modeindex
            idx[p] = (s - 1) ÷ Nmodes + 1
        end
        push!(descriptors, d)
        push!(currentindex, idx)
        push!(signalcomponent, [componentof[k] for k in d.signalnodes])
        push!(refcomponent, [componentof[k] for k in d.refnodes])
    end
    # The transport row of a component is the sum of its nodes' zero
    # frequency Kirchhoff equations, in which a port current enters at its
    # signal node and leaves at its reference node. Both inside one
    # component and it cancels; otherwise it is a current the component
    # exchanges with the rest of the circuit, and the row has to carry it or
    # the block is invisible to the average voltages.
    terms = Tuple{Int,Int,Int}[]
    for b in eachindex(descriptors)
        for p in eachindex(currentindex[b])
            sc, rc = signalcomponent[b][p], refcomponent[b][p]
            sc == rc && continue
            iszero(sc) || push!(terms, (sc, currentindex[b][p], 1))
            iszero(rc) || push!(terms, (rc, currentindex[b][p], -1))
        end
    end
    return DCBlockRows(descriptors, currentindex, signalcomponent,
        refcomponent, scale, terms)
end

"""
    addblocktransport!(Fv, r::DCBlockRows, u)

Add the block currents which cross a component boundary to that component's
transport row, reading each current from `u` at the position
`r.currentindex` gives it.

Every one of them, unconditionally. A reference row is chosen after this,
from the assembled descriptor, so there is no row here which is known in
advance to be redundant and no current which may be dropped on the grounds
that it lands in one.
"""
function addblocktransport!(Fv::AbstractVector, r::DCBlockRows,
        u::AbstractVector)
    @inbounds for (c, idx, sgn) in r.transportterms
        Fv[c] += sgn * u[idx]
    end
    return Fv
end

# the average voltage of a node in the explicit coordinate, zero where a
# path to ground through inductance holds it there
@inline _vof(v, c) = iszero(c) ? zero(eltype(v)) : @inbounds v[c]

"""
    addblockdc!(Fc, r::DCBlockRows, u, v)

Replace each block's zero frequency row in `Fc`, which holds `-i`, by the
block's own relation `B0 (scale dv) - C0 i`, with the block currents read
from `u` at the positions `r.currentindex` gives them and the
average voltages from `v`.

The correction is added rather than written, because the row also carries
the Kirchhoff coupling of the current into the node equations, which is
unchanged and must survive.
"""
function addblockdc!(Fc::AbstractVector, r::DCBlockRows, u::AbstractVector,
        v::AbstractVector)
    for (b, d) in enumerate(r.descriptors)
        idx = r.currentindex[b]
        n = length(idx)
        sc, rc = r.signalcomponent[b], r.refcomponent[b]
        @inbounds for p in 1:n
            # B0 (scale dv) - C0 i, less the -i already in the row
            acc = u[idx[p]]
            for q in 1:n
                acc -= d.C0[p,q] * u[idx[q]]
                acc += d.B0[p,q] * r.scale * (_vof(v, sc[q]) - _vof(v, rc[q]))
            end
            Fc[idx[p]] += acc
        end
    end
    return Fc
end

# =====================================================================
# The block's contribution to a canonical residual or product: the
# transport rows and the coupling, on the window of the state.

# The explicit direct current block's contribution: the resistor current the
# average voltages drive into the zero frequency nodal rows, and the
# transport rows themselves.
#
# The sign is the elimination's, read backwards. The residual is
# `A x - bnm`, and eliminating replaces `bnm` by `bnm - G0 P v`, so carrying
# `v` instead means adding `G0 P v` here and leaving the applied source
# alone. Doing both would count the resistor current twice.
#
# Everything the block reads and writes is the window: the zero frequency
# entries, scattered through the internal state, and the explicit voltages
# after it. The window is gathered by index into a buffer of its own, worked
# on with local indices, and scattered back, which is what lets the
# arithmetic run on a device without scalar indexing; it is a few hundred
# numbers where the state is tens of thousands.
function addtransport!(Fc::AbstractVector, work::CanonicalWork,
        u::AbstractVector; residual::Bool = true)
    Fw, uw = work.Fwindow, work.uwindow
    _gatherwindow!(Fw, Fc, work.window)
    _gatherwindow!(uw, u, work.window)
    if isnothing(work.update)
        addtransportwindow!(Fw, uw, work; residual)
    else
        # in place, where the state is: three array operations and no copy
        applydcupdate!(Fw, uw, work.update; residual)
    end
    _scatterwindow!(Fc, Fw, work.window)
    return Fc
end

# `Fw` and `uw` are the window; every index below is local to it.
function addtransportwindow!(Fw::AbstractVector, uw::AbstractVector,
        work::CanonicalWork; residual::Bool = true)
    t = work.transport
    L = work.layout
    vr = (L.ndc + 1):(L.ndc + L.nvdc)
    v = view(uw, vr)
    d = work.dwork
    transportcurrent!(d, t, v)
    @inbounds for k in eachindex(d)
        Fw[k] += d[k]
    end
    if residual
        transportresidual!(view(Fw, vr), t, v)
    else
        mul!(view(Fw, vr), t.Y, v)
    end
    # the blocks' own zero frequency rows, which replace `i = 0`, and the
    # currents they exchange across a component boundary
    br = work.blockrows
    if !isnothing(br)
        addblockdc!(Fw, br, uw, v)
        addblocktransport!(view(Fw, vr), br, uw)
    end
    # the rows spent on the directions nothing determines, written over what
    # was there: the equation they replaced was the redundant one
    pn = work.pinning
    if !isnothing(pn)
        idx = work.dclocal
        @inbounds for j in eachindex(pn.rows)
            Fw[idx[pn.rows[j]]] = uw[idx[pn.cols[j]]]
        end
    end
    return Fw
end

# =====================================================================
# The direct current solve, where the state is.
#
# The subsystem is constant, so its exact solve is a fixed linear map, but
# that map cannot be stored as a matrix: the subsystem's condition number is
# of the order of the ratio of the circuit's largest impedance to its
# smallest, and its unknowns are large in the solver's scaled units, so an
# explicit inverse leaves an absolute error the solve cannot drive to zero.
# It stays a linear solve, factorized sparse on the host: there is one
# unknown per floating static flux component and one per scattering block
# port current, which a long chain of islands or of blocks makes many. What
# moves to the device is the factorization rather than the answer: a
# subsystem of a handful of unknowns is factorized dense and solved there
# in a kernel with one work item, so the window does not cross the bus per
# application.
#
# One work item because the substitutions are sequential, so the kernel's
# cost grows with the subsystem while copying it to the host and back costs
# a fixed latency. It wins for a handful of unknowns and loses badly beyond
# that. A handful is the common case; a larger subsystem is gathered on the
# backend, solved on the host with the host's sparse factors and scattered
# back.

# the largest subsystem the sequential device solve is launched for; beyond
# it the kernel costs more than the copies to the host and back
const DCDEVICESOLVEMAX = 8

"""
    DCFactorization

The factorization of the direct current subsystem and the indices it acts
on, resident on a backend.

# Fields
- `index`: the canonical position of each subsystem coordinate.
- `perm`, `factors`: for a subsystem of at most `DCDEVICESOLVEMAX`
    unknowns, the row permutation and the packed unit lower and upper
    triangle of its dense `lu`, which the kernel substitutes through; empty
    for a larger one.
- `work`: a device scratch vector of length `n`, the permuted right hand
    side and then the solution.
- `n`: the subsystem size.
- `lu`, `host`: the sparse factorization on the host and a host vector of
    length `n`, which a subsystem larger than `DCDEVICESOLVEMAX` is solved
    with.
"""
struct DCFactorization{V,I,F}
    index::I
    perm::I
    factors::V
    work::V
    n::Int
    lu::F
    host::Vector{Float64}
end

function DCFactorization(A::SparseMatrixCSC, F, index::Vector{Int}, backend)
    n = size(A, 1)
    # the dense factors the kernel substitutes through, for a subsystem it
    # is launched for
    D = n <= DCDEVICESOLVEMAX ? lu(Matrix(A)) : nothing
    perm = isnothing(D) ? Int[] : Vector{Int}(D.p)
    factors = isnothing(D) ? Float64[] : Vector{Float64}(vec(D.factors))
    return DCFactorization(tobackend(backend, index), tobackend(backend, perm),
        tobackend(backend, factors), tobackend(backend, zeros(Float64, n)), n,
        F, zeros(Float64, n))
end

# One work item: the substitutions are sequential and the system is a
# handful of unknowns, so what is being avoided is the bus and not the
# arithmetic.
@kernel function dcsolvekernel!(z, @Const(r), @Const(index),
        @Const(perm), @Const(factors), b, n)
    @index(Global)
    @inbounds begin
        for k in 1:n
            b[k] = r[index[perm[k]]]
        end
        for k in 1:n, i in (k+1):n            # L y = P b, unit lower
            b[i] -= factors[i + (k-1)*n]*b[k]
        end
        for k in n:-1:1                       # U x = y
            for i in (k+1):n
                b[k] -= factors[k + (i-1)*n]*b[i]
            end
            b[k] /= factors[k + (k-1)*n]
        end
        for k in 1:n
            z[index[k]] = b[k]
        end
    end
end

"""
    applydcsolve!(z, r, d::DCFactorization)

Solve the direct current subsystem for the coordinates of `r` it owns and
write the answer into the same coordinates of `z`, in place: on the backend
the factorization lives on, or, for a subsystem larger than
`DCDEVICESOLVEMAX`, on the host between a gather and a scatter there.
"""
function applydcsolve!(z::AbstractVector, r::AbstractVector,
        d::DCFactorization)
    backend = KernelAbstractions.get_backend(z)
    if d.n <= DCDEVICESOLVEMAX
        dcsolvekernel!(backend)(z, r, d.index, d.perm, d.factors, d.work,
            d.n; ndrange = 1)
    else
        # the subsystem's coordinates of `r`, solved on the host, and back
        # into the same coordinates of `z`
        gathervalues!(d.work, r, d.index)
        copyto!(d.host, d.work)
        ldiv!(d.lu, d.host)
        copyto!(d.work, d.host)
        scattervalues!(z, d.work, d.index)
    end
    KernelAbstractions.synchronize(backend)
    return z
end

"""
    dcsubsystem(work::CanonicalWork)

The direct current block `[v; i]` of the canonical Jacobian, as a sparse
matrix: the transport rows and the blocks' zero frequency rows, in the
order [`dcsubsystemindices`](@ref) gives, with the reference rows of the
work's pinning in place of the equations they replace.
"""
function dcsubsystem(work::CanonicalWork)
    I, J, V = dcsubsystemterms(work)
    n = length(dcsubsystemlocal(work))
    # an entry which cancels, a block whose two terminals share a
    # component, is no entry
    A = dropzeros!(sparse(I, J, V, n, n))
    # the reference rows are written last and unconditionally: the transport
    # rows carry none, so a circuit with no blocks still needs them
    pn = work.pinning
    return isnothing(pn) ? A : dcreferenced(A, pn)
end

# The terms of the unreferenced subsystem as triplets `(I, J, V)`: the
# transport rows' conductances, the block currents each component exchanges
# across its boundary, and each block's own relation `B0 (scale dv) - C0 i`,
# a term for each terminal of each port. Summed, they are the subsystem;
# their pattern, before anything cancels, holds every entry of it which the
# block's walk (`addtransportwindow!`) writes.
function dcsubsystemterms(work::CanonicalWork)
    t, br = work.transport, work.blockrows
    nc = nvoltages(t)
    slots = dcsubsystemlocal(work)
    I, J, V = Int[], Int[], Float64[]
    Y = t.Y
    for col in axes(Y, 2), k in nzrange(Y, col)
        push!(I, rowvals(Y)[k]); push!(J, col); push!(V, nonzeros(Y)[k])
    end
    if !isnothing(br)
        # a block current is named by its window position, as the block
        # rows name it
        local_ = Dict(slots[k] => k for k in (nc + 1):length(slots))
        # the block currents each component exchanges across its boundary
        for (c, ci, sgn) in br.transportterms
            push!(I, c); push!(J, local_[ci]); push!(V, sgn)
        end
        # and the blocks' own rows: B0 (scale dv) - C0 i
        for (b, d) in enumerate(br.descriptors)
            ci = br.currentindex[b]
            sc, rc = br.signalcomponent[b], br.refcomponent[b]
            for p in eachindex(ci)
                row = local_[ci[p]]
                for q in eachindex(ci)
                    push!(I, row); push!(J, local_[ci[q]]); push!(V, -d.C0[p,q])
                    iszero(sc[q]) || (push!(I, row); push!(J, sc[q]);
                        push!(V, d.B0[p,q]*br.scale))
                    iszero(rc[q]) || (push!(I, row); push!(J, rc[q]);
                        push!(V, -(d.B0[p,q]*br.scale)))
                end
            end
        end
    end
    return I, J, V
end

# the subsystem `A` with each reference row of `pn` in place of the
# equation it replaces: the single entry which fixes its coordinate
function dcreferenced(A::SparseMatrixCSC, pn::DCPinning)
    replaced = falses(size(A, 1))
    replaced[pn.rows] .= true
    B = copy(A)
    rv, nz = rowvals(B), nonzeros(B)
    for k in eachindex(nz)
        replaced[rv[k]] && (nz[k] = 0.0)
    end
    pins = sparse(pn.rows, pn.cols, ones(Float64, length(pn.rows)), size(A)...)
    return dropzeros!(B + pins)
end

"""
    dcsubsystemindices(work::CanonicalWork)

The canonical positions the direct current subsystem occupies: the explicit
voltage block, then every block port's zero frequency current.
"""
function dcsubsystemindices(work::CanonicalWork)
    L = work.layout
    return [windowindex(L, k) for k in dcsubsystemlocal(work)]
end

"""
    dcsubsystemlocal(work::CanonicalWork)

The same positions, local to the window.
"""
function dcsubsystemlocal(work::CanonicalWork)
    L, br = work.layout, work.blockrows
    idx = collect(L.ndc .+ (1:L.nvdc))
    isnothing(br) || for v in br.currentindex, i in v
        push!(idx, i)
    end
    return idx
end

# =====================================================================
# Classifying the direct current subsystem: its constant side, its
# equilibration, the coupling into the nodal rows, and the references a
# singular subsystem needs.

"""
    dcsubsystemrhs(work::CanonicalWork)

The constant side of the direct current subsystem: the injected current on
the transport rows, zero on the blocks' own rows.
"""
function dcsubsystemrhs(work::CanonicalWork)
    t = work.transport
    n = length(dcsubsystemindices(work))
    b = zeros(Float64, n)
    b[1:nvoltages(t)] .= t.j
    return b
end

# the magnitude of the injections each entry of `dcsubsystemrhs` sums
function dcsubsystemrhsscale(work::CanonicalWork)
    t = work.transport
    b = zeros(Float64, length(dcsubsystemindices(work)))
    b[1:nvoltages(t)] .= t.jscale
    return b
end

# The direct current subsystem mixes volts and amperes, and its rows are
# Kirchhoff sums in one place and constitutive relations in another, so its
# entries carry the circuit's impedance scale. A rank decision on the raw
# matrix would then depend on that scale: the same circuit written at a
# different impedance could be called singular or not.
#
# Its unknowns are first put in one unit. In the solver's units an average
# voltage is `V/phi0` and a block current `I Lscale/phi0`, so the voltage
# across the reference impedance is `Z0/Lscale` times the current through
# it, and the first `nc` columns, the average voltages, are multiplied by
# `voltagescale = Z0/Lscale`. Scaling the rows and the columns to unit
# infinity norm (`sweeps` passes) then removes the circuit's own scale
# from a question whose answer is a structural fact about the circuit. The
# passes alone do not balance the units: they stop at the first scaling
# whose rows and columns all have their largest entry at one, and that is one
# where a row of conductances alone has set its voltage columns there and a
# row which mixes average voltages with block currents keeps its voltages
# at the size of the conductances, far below its currents, which can take
# a well posed subsystem for a singular one. A subsystem without block
# currents has one unit only and is left in it.
#
# An entry which the scaling takes to zero is dropped, so the pattern of the
# result is that of its values. The column scaling returned includes the
# voltages' factor.
function equilibrate(A::SparseMatrixCSC, nc::Integer, voltagescale::Real;
        sweeps::Integer = 2)
    dr = ones(Float64, size(A, 1))
    dc = ones(Float64, size(A, 2))
    B = copy(A)
    rv, nz = rowvals(B), nonzeros(B)
    if nc < size(A, 2)
        dc[1:nc] .= voltagescale
        for j in 1:nc, k in nzrange(B, j)
            nz[k] *= voltagescale
        end
    end
    rmax = zeros(Float64, size(B, 1))
    for _ in 1:sweeps
        fill!(rmax, 0.0)
        for k in eachindex(nz)
            rmax[rv[k]] = max(rmax[rv[k]], abs(nz[k]))
        end
        for i in axes(B, 1)
            iszero(rmax[i]) || (dr[i] /= rmax[i])
        end
        for k in eachindex(nz)
            m = rmax[rv[k]]
            iszero(m) || (nz[k] /= m)
        end
        for j in axes(B, 2)
            m = maximum(k -> abs(nz[k]), nzrange(B, j); init = 0.0)
            iszero(m) && continue
            dc[j] /= m
            for k in nzrange(B, j)
                nz[k] /= m
            end
        end
    end
    return dropzeros!(B), dr, dc
end

"""
    dccoupling(work::CanonicalWork)

`H`: the zero frequency nodal current each direct current unknown drives,
with the unknowns in the order [`dcsubsystemindices`](@ref) gives.

This is everything outside the direct current subsystem which can see those
unknowns. The average voltages reach the rest of the residual only as the
resistor current `G0 P v` added to the zero frequency nodal rows, and a
block port current only as the `+1` and `-1` it contributes at its two
terminals. Nothing else in the harmonic residual reads them, so a direction
with `H N = 0` is invisible to the whole problem and not only to the
subsystem, which is the condition a reference has to meet.

The transport rows are the component sums of these same nodal rows, which is
why `H` and the subsystem cannot disagree about a sign: `Y = P' (G0 P)` and
a block current enters its signal component's row with the sign it enters
its signal node's row.
"""
function dccoupling(work::CanonicalWork)
    t, br = work.transport, work.blockrows
    nc = nvoltages(t)
    n = size(t.coupling, 1)
    nb = length(dcsubsystemindices(work)) - nc
    I, J, V = Int[], Int[], Float64[]
    C = t.coupling
    for j in axes(C, 2), k in nzrange(C, j)
        push!(I, C.rowval[k]); push!(J, j); push!(V, C.nzval[k])
    end
    if !isnothing(br)
        c = nc
        for (b, d) in enumerate(br.descriptors)
            for p in eachindex(br.currentindex[b])
                c += 1
                # node 1 is ground and has no row
                d.signalnodes[p] > 1 &&
                    (push!(I, d.signalnodes[p]-1); push!(J, c); push!(V, 1.0))
                d.refnodes[p] > 1 &&
                    (push!(I, d.refnodes[p]-1); push!(J, c); push!(V, -1.0))
            end
        end
    end
    return sparse(I, J, V, n, nc + nb)
end

# the name of the block each block current coordinate belongs to, for
# messages; the voltage coordinates come first and have none
function dccoordinatenames(work::CanonicalWork)
    t, br = work.transport, work.blockrows
    names = fill("", nvoltages(t))
    isnothing(br) && return names
    for (b, d) in enumerate(br.descriptors)
        for _ in eachindex(br.currentindex[b])
            push!(names, d.name)
        end
    end
    return names
end

"""
    dcpinning(work::CanonicalWork; maxdense = 64, visibletol = sqrt(eps()))

Return the [`DCPinning`](@ref) a singular direct current subsystem needs,
`nothing` when it is nonsingular, or throw when it has no solution or an
undetermined direction the rest of the circuit can see.

The subsystem this reads, `dcsubsystem(work)`, must be the complete
unreferenced descriptor: every transport row and every block relation,
with no reference chosen, which is why this is called once at
[`CanonicalWork`](@ref) construction, before any reference exists. Choosing
one earlier, from the resistors alone, can discard a row a block has made
necessary, and no later check can recover it.

The subsystem is decided in the units of the block currents, its average
voltages scaled by the plan's `voltagescale`, and equilibrated (see
`equilibrate`). It falls into blocks which share no row or column, an
island on its own or the islands and block currents a chain of blocks
joins, each decided alone. A block of average voltages joined by
resistors of positive conductance is decided by the topology
([`Subnetworks`](@ref)): one floating in the `dc` groups has its
indicator as its null vector, and its injections must sum to zero within
the rounding of their sum (`isnumericallyzero`); a grounded one is
refused when a component keeps no more than `length eps` of its diagonal
as its pivot (`keptparts`), where the matrix does not resolve its tie to
ground. Any other block, one a scattering block's current or a negative
conductance enters, is decomposed by its singular values, or by sparse QR
when it has more than `maxdense` rows or columns, at its own tolerance
(see `dcnullblocks`). An undetermined direction is visible to the rest of
the circuit when it moves a current of the rows it couples to by more
than `visibletol` times the largest entry of the block's coupling (one at
least) and the larger of its row count and the number of directions; the
refusal names the blocks whose currents the directions move by more than
`visibletol`.
"""
function dcpinning(work::CanonicalWork; maxdense::Integer = 64,
        visibletol::Real = sqrt(eps()))
    A = dcsubsystem(work)
    size(A, 1) == 0 && return nothing
    plan = work.transport.plan
    nc, s = nvoltages(work.transport), plan.voltagescale
    B, dr, dc = equilibrate(A, nc, s)
    b, bscale = dcsubsystemrhs(work), dcsubsystemrhsscale(work)

    # The parts the subnetworks decide: average voltages alone, joined by
    # resistors of positive conductance. Their rows are a weighted
    # Laplacian of the components, with each one's conductance to ground
    # on its diagonal, so a part is nonsingular when a resistor ties it to
    # ground, and otherwise has the one null vector of its indicator, on
    # the left and on the right: the injections into it must balance, to
    # the rounding of their sum, and one of its components is the
    # reference of the others. No rank is decided and no null vector
    # computed, so neither the spread of the conductances nor another part
    # of the circuit moves the verdict.
    rows, cols = Int[], Int[]
    numeric = Tuple{Vector{Int},Vector{Int}}[]
    for (R, C) in blockcomponents(B)
        S = isempty(R) ? C : R
        decided = all(<=(nc), R) && all(<=(nc), C) &&
            (R == C || (isempty(R) || isempty(C)) && length(S) == 1) &&
            all(k -> plan.positive[k], S)
        if !decided
            push!(numeric, (R, C))
        elseif iszero(plan.dcgroup[first(S)])
            checkdcresolution(A, R, plan)
        else
            if !isempty(R)
                # every node of the part's components adds a coefficient
                nterms = sum(k -> length(plan.components[k]), R)
                isnumericallyzero(sum(view(b, R)), sum(view(bscale, R)),
                    nterms) || throw(ArgumentError(DCUNMET))
                push!(rows, first(R))
            end
            isempty(C) || push!(cols, first(C))
        end
    end
    isempty(numeric) && return isempty(rows) ? nothing :
        DCPinning(sort!(rows), sort!(cols))
    blocks = dcnullblocks(B, numeric; maxdense)
    k = sum(blk -> size(blk.right, 2), blocks; init = 0)
    k == 0 && return isempty(rows) ? nothing :
        DCPinning(sort!(rows), sort!(cols))

    # the left null space: directions in which the equations say nothing, so
    # a constant side with a component along one of them cannot be met. A
    # block is judged against the injections into it alone, the magnitudes
    # of the source coefficients its constant side sums, whose rounding is
    # all that can leave a component along such a direction when the
    # injections balance; a scale taken from the whole circuit would let an
    # unrelated drive hide an injection with no path
    be, bescale = b .* dr, bscale .* abs.(dr)
    unmet = any(blocks) do blk
        isempty(blk.left) && return false
        norm(transpose(blk.left) * be[blk.rows]) >
            max(blk.tol, eps()) * norm(bescale[blk.rows])
    end
    unmet && throw(ArgumentError(DCUNMET))

    # Which of the undetermined directions are gauges: a direction is one
    # only if the rest of the residual cannot see it, `H N = 0`. Anything
    # else is a physical quantity the circuit leaves undetermined, which is
    # refused rather than pinned to one of infinitely many answers.
    H = dccoupling(work) * Diagonal(dc)
    at = zeros(Int, size(H, 1))
    if any(blk -> dcvisible(H, blk, at, visibletol), blocks)
        names = dccoordinatenames(work)
        involved = Int[]
        for blk in blocks, (i, c) in enumerate(blk.cols)
            isempty(names[c]) && continue
            maximum(abs, view(blk.right, i, :); init = 0.0) <= visibletol &&
                continue
            push!(involved, c)
        end
        # the joined list is built outside the message: a comma inside a
        # `lazy` interpolation ends the interpolated expression
        involved = join(unique!(names[sort!(involved)]), ", ")
        throw(ArgumentError(lazy"The direct current network leaves a branch current undetermined, and that current is visible to the rest of the circuit: changing it moves the current at a node, and with it the static flux of any inductor or junction in parallel. The blocks whose zero frequency currents are involved are $(involved). An ideal short or through in parallel with an inductive branch has no unique direct current solution; give the block a finite series impedance at zero frequency, or give the parallel branch one, so that the division is determined."))
    end

    # Which equations to give up, and which coordinate each one fixes.
    # Pivoting on the left null space picks rows which carry the redundancy,
    # so what is left still spans the row space; pivoting on the null space
    # picks coordinates the directions move, so the references are
    # independent. Both are done in the equilibrated coordinates, block by
    # block, since a block's null vectors are its own.
    for blk in blocks
        kl, kr = size(blk.left, 2), size(blk.right, 2)
        kl > 0 && append!(rows,
            blk.rows[qr(transpose(blk.left), ColumnNorm()).p[1:kl]])
        kr > 0 && append!(cols,
            blk.cols[qr(transpose(blk.right), ColumnNorm()).p[1:kr]])
    end
    pn = DCPinning(sort!(rows), sort!(cols))

    # the references have to leave a nonsingular system, which the two
    # pivoted choices give but do not guarantee jointly
    Bp, _, _ = equilibrate(dcreferenced(A, pn), nc, s)
    if dcsingular(Bp, Set(c for (_, C) in numeric for c in C); maxdense)
        error("the direct current references left a singular subsystem, which they must not: this is a bug in `dcpinning`, not a property of the circuit.")
    end
    return pn
end

# A block of the equilibrated direct current subsystem which shares no row
# or column with another: its rows and its columns, and its left and right
# null vectors as orthonormal columns
struct DCNullBlock
    rows::Vector{Int}
    cols::Vector{Int}
    left::Matrix{Float64}
    right::Matrix{Float64}
    tol::Float64
end

# The null spaces of the equilibrated subsystem `B` on its blocks
# `parts`, the connected components of its pattern (see blockcomponents),
# each decomposed alone and its rank decided against its own largest
# singular value and its own size, `max(m, n) eps smax`, so that nothing
# beside a block moves its verdict; the block keeps that tolerance. A
# block of more than `maxdense` rows or columns, a cascade of blocks say,
# is factorized by sparse QR at its tolerance, whose cost grows with its
# pattern rather than as the cube of its size: the QR sets last the
# columns whose remaining norm falls below the tolerance, the largest
# singular value is bounded there by the norms of the block, and the null
# vectors are the dependent columns solved through the triangle and the
# trailing columns of `Q`.
function dcnullblocks(B::SparseMatrixCSC, parts = blockcomponents(B);
        maxdense::Integer = 64)
    empty = ((R, C),) -> isempty(R) || isempty(C)
    large = ((R, C),) -> max(length(R), length(C)) > maxdense
    at = zeros(Int, size(B, 1))
    blocks = DCNullBlock[]
    for p in parts
        R, C = p
        m, n = length(R), length(C)
        f = empty(p) ? nothing : large(p) ? B[R, C] :
            svd(densesub!(at, B, R, C); full = true)
        smax = f isa SVD ? first(f.S) : f isa SparseMatrixCSC ?
            sqrt(opnorm(f, 1)*opnorm(f, Inf)) : 0.0
        tol = smax*max(m, n)*eps()
        if isnothing(f)
            # a row or a column without an entry, its own null vector
            push!(blocks, DCNullBlock(R, C, Matrix(1.0I, m, m),
                Matrix(1.0I, n, n), tol))
        elseif f isa SparseMatrixCSC
            q = qr(f; tol)
            r = rank(q)
            X = Matrix(q.R[1:r, r+1:end])
            ldiv!(UpperTriangular(q.R[1:r, 1:r]), X)
            N = zeros(n, n - r)
            N[q.pcol, :] = vcat(-X, Matrix(1.0I, n - r, n - r))
            L = zeros(m, m - r)
            L[q.prow, :] = q.Q*vcat(zeros(r, m - r), Matrix(1.0I, m - r, m - r))
            push!(blocks, DCNullBlock(R, C, L, r == n ? N : Matrix(qr(N).Q), tol))
        else
            r = count(>(tol), f.S)
            push!(blocks, DCNullBlock(R, C, f.U[:, r+1:end], f.V[:, r+1:end], tol))
        end
    end
    return blocks
end

# Whether the null directions of a block move the current at a node: the
# largest singular value of `H N` over the nodes its columns reach, held
# against `visibletol` times the largest entry of that coupling (one at
# least) and the larger of the number of those nodes and of the
# directions, the block's own. `at` is the work of `densesub!` over the
# rows of `H`.
function dcvisible(H::SparseMatrixCSC, blk::DCNullBlock, at::Vector{Int},
        visibletol::Real)
    isempty(blk.right) && return false
    nodes = Int[]
    hs = 0.0
    for c in blk.cols, q in nzrange(H, c)
        push!(nodes, rowvals(H)[q])
        hs = max(hs, abs(nonzeros(H)[q]))
    end
    isempty(nodes) && return false
    unique!(sort!(nodes))
    gtol = max(hs, 1.0)*max(length(nodes), size(blk.right, 2))*visibletol
    G = densesub!(at, H, nodes, blk.cols)*blk.right
    return any(>(gtol), svdvals(G))
end

# Whether the equilibrated subsystem `B` is singular, block by block: a
# block with more rows than columns or fewer is, and so is one whose
# smallest singular value is at most its size times `eps`, or, beyond
# `maxdense` rows, one whose sparse QR finds a column below that norm.
# With `only`, the blocks without one of its columns are left out.
function dcsingular(B::SparseMatrixCSC, only = nothing; maxdense::Integer = 64)
    at = zeros(Int, size(B, 1))
    for (R, C) in blockcomponents(B)
        isnothing(only) || isempty(C) || any(in(only), C) || continue
        length(R) == length(C) || return true
        tol = length(C)*eps()
        singular = length(C) > maxdense ?
            rank(qr(B[R, C]; tol)) < length(C) :
            minimum(svdvals(densesub!(at, B, R, C))) <= tol
        singular && return true
    end
    return false
end

# Refuses a grounded part of the direct current subsystem, the rows and
# columns `R` of the conductance between components, whose tie to ground
# its diagonal does not resolve: the pivot a component keeps in the
# `L D L'` factorization of the part (`keptparts`) is its conductance to
# ground with the components before it joined, and where that is within
# the rounding of the diagonal, `length(R) eps` of it, the matrix is that
# of a floating part and its voltage is the rounding's. Local to the part.
function checkdcresolution(A::SparseMatrixCSC, R::Vector{Int}, plan)
    kept = keptparts(A[R, R])
    for (i, part) in enumerate(kept)
        part > length(R)*eps() && continue
        nodes = sum(k -> count(>(1), plan.components[k]), R)
        throw(ArgumentError(lazy"The direct current network ties a subnetwork of $(nodes) nodes to ground through a conductance below the rounding of the conductances within it (a node keeps the part $(max(part, 0.0)) of its conductance); its average voltage is not resolved in double precision. Give it a stronger path to ground or none."))
    end
    return nothing
end

# the refusal of a direct current injected where nothing carries it away
const DCUNMET = "No direct current solution exists: direct current is injected into a subnetwork which has no path carrying it away. The zero frequency mode is the average voltage, so a subnetwork whose average voltage is unconstrained cannot absorb a net current; give it a path to ground, or drive it differentially."

# =====================================================================
# The direct current block as a matrix.
#
# Every term of `addtransportwindow!` is linear in the window, and some rows
# are added to while others are overwritten, so the whole update is
#
#     Fw <- keep .* Fw + M uw + c
#
# with `keep` zero on the overwritten rows. In that form it is three array
# operations rather than a walk over scattered indices, so it can run where
# the state lives instead of being copied to the host and back.
#
# `M` and `c` are read off the scalar implementation by probing it rather
# than assembled a second time by hand, which makes the two forms agree by
# construction; the canonical Jacobian takes its direct current entries
# from the same probe. The block reads the window only at the coordinates
# of the direct current subsystem, the average voltages and the block port
# currents, so only those columns of `M` can be nonzero and only those are
# probed. A probe is a pass over the window, and one pass reads several
# columns when no row holds an entry of two of them, each from rows of its
# own (see `dcprobes`), so a chain of islands or of blocks takes as many
# passes whatever its length.

"""
    DCUpdate

The direct current block's contribution to the residual as `keep .* Fw +
M*uw + c`, in whatever array type the state uses.

`cresidual` carries the injected current; the Jacobian vector product uses
the same `M` and `keep` with no constant, the two differing only by that.
"""
struct DCUpdate{V,I}
    keep::V
    rowptr::I          # the matrix by rows, so one work item owns one row
    colval::I
    nzval::V
    cresidual::V
end

# One work item per row of the window: its own entry, kept or not, plus its
# row of the matrix, plus the constant when this is a residual. A row which
# is written over does not read what it held: the internal residual does
# not write it, and on a device it holds whatever the memory did, a NaN
# included, which a product with zero would keep.
@kernel function dcupdatekernel!(Fw, @Const(keep), @Const(rowptr),
        @Const(colval), @Const(nzval), @Const(uw), @Const(c), alpha)
    i = @index(Global)
    @inbounds begin
        acc = (iszero(keep[i]) ? zero(eltype(Fw)) : keep[i]*Fw[i]) + alpha*c[i]
        for k in rowptr[i]:(rowptr[i+1] - 1)
            acc += nzval[k]*uw[colval[k]]
        end
        Fw[i] = acc
    end
end

"""
    dcupdate(work::CanonicalWork)

Build the [`DCUpdate`](@ref) by probing `addtransportwindow!`, so the matrix
form and the scalar form agree by construction. The probes are the
coordinates of the direct current subsystem (`work.dclocal`), the only ones
the block reads, in the groups [`dcprobes`](@ref) forms.
"""
function dcupdate(work::CanonicalWork)
    L = work.layout
    nw = L.ndc + L.nvdc
    nw == 0 && return nothing
    Fw = zeros(Float64, nw); uw = zeros(Float64, nw)

    # `keep` is one where the row is added to and zero where it is written
    fill!(Fw, 1.0); fill!(uw, 0.0)
    addtransportwindow!(Fw, uw, work; residual = false)
    keep = copy(Fw)

    # the constant, from a zero point
    fill!(Fw, 0.0)
    addtransportwindow!(Fw, uw, work; residual = true)
    c = copy(Fw)

    # and the linear part, a group of columns at a time, against the
    # product form which carries no constant: each entry a pass writes is
    # read from the rows of the column it belongs to, and one outside them
    # is a row the pattern does not know of
    groups, reach = dcprobes(work)
    I, J, V = Int[], Int[], Float64[]
    for group in groups
        fill!(Fw, 0.0); fill!(uw, 0.0)
        for s in group
            uw[work.dclocal[s]] = 1.0
        end
        addtransportwindow!(Fw, uw, work; residual = false)
        for s in group, q in nzrange(reach, s)
            i = rowvals(reach)[q]
            iszero(Fw[i]) && continue
            push!(I, i); push!(J, work.dclocal[s]); push!(V, Fw[i])
            Fw[i] = 0.0
        end
        all(iszero, Fw) || error("a probe of the direct current block wrote a row its coordinates do not reach: this is a bug in `dcprobes`, not a property of the circuit.")
    end
    # by rows: the transpose of a column major sparse matrix is the row
    # major form of the original, which is what the kernel walks
    Mt = sparse(J, I, V, nw, nw)
    return DCUpdate(keep, Mt.colptr, Mt.rowval, Mt.nzval, c)
end

"""
    dcprobes(work::CanonicalWork)

The coordinates of the direct current subsystem which [`dcupdate`](@ref)
probes together, as groups, and the window rows each coordinate reaches,
as the columns of a pattern over the window. Coordinates in one group reach
no row in common, so one pass reads each of them from rows of its own.

A coordinate reaches the rows of its terms in the subsystem, before
anything cancels (a cancelling sum depends on the order its terms are
added in), the reference row which fixes it, its coupling into the nodal
rows for an average voltage, and its own row for a block current, which
the block's relation adds to. The groups are a greedy coloring of the
coordinates which share a row, so their number is bounded by how many
coordinates one row reaches, not by the size of the circuit.
"""
function dcprobes(work::CanonicalWork)
    I, J, _ = dcsubsystemterms(work)
    loc = work.dclocal
    rows, cols = loc[I], copy(J)
    pn = work.pinning
    if !isnothing(pn)
        append!(rows, loc[pn.rows]); append!(cols, pn.cols)
    end
    C = work.transport.coupling
    for s in axes(C, 2), q in nzrange(C, s)
        push!(rows, rowvals(C)[q]); push!(cols, s)
    end
    for s in (nvoltages(work.transport) + 1):length(loc)
        push!(rows, loc[s]); push!(cols, s)
    end
    L = work.layout
    reach = sparse(rows, cols, ones(length(rows)), L.ndc + L.nvdc, length(loc))
    shared = sparse(transpose(reach))
    # each coordinate takes the first group holding none it shares a row
    # with; `taken[g] == s` marks a group which holds one
    group = zeros(Int, length(loc))
    taken = Int[]
    groups = Vector{Int}[]
    for s in axes(reach, 2)
        for q in nzrange(reach, s), p in nzrange(shared, rowvals(reach)[q])
            g = group[rowvals(shared)[p]]
            g > 0 && (taken[g] = s)
        end
        g = something(findfirst(!=(s), taken), length(groups) + 1)
        if g > length(groups)
            push!(taken, 0); push!(groups, Int[])
        end
        group[s] = g
        push!(groups[g], s)
    end
    return groups, reach
end

"""
    applydcupdate!(Fw, uw, up::DCUpdate; residual = true)

Apply the direct current block in its matrix form.
"""
function applydcupdate!(Fw::AbstractVector, uw::AbstractVector,
        up::DCUpdate; residual::Bool = true)
    backend = KernelAbstractions.get_backend(Fw)
    launch(dcupdatekernel!(backend), Fw, up.keep, up.rowptr, up.colval, up.nzval, uw, up.cresidual,
        residual ? one(eltype(Fw)) : zero(eltype(Fw));
        ndrange = length(Fw))
    KernelAbstractions.synchronize(backend)
    return Fw
end
