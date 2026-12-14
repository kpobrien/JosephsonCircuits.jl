# The tangent and the exact discrete adjoint of the steps taken: the
# derivative of a recorded trajectory on its own grid, linearized about the
# full loaded state, with respect to currents injected at the ports and to
# the initial state; here the entries of the responses, the pieces of
# them the responses of batch.jl share, and the perturbation of the
# component values, which they read.

# the outputs of a state as linear maps: the port voltage is `phi0*P*v`,
# a wave is `(V + s*Z*(I - G*V))/(2 sqrt(Z))` with `s = +1` incident and
# `-1` outgoing, so a wave is `cv .* V + cd .* I` per port
function outputcoefficients(sys::TransientSystem, quantity::Symbol)
    quantity in (:voltage, :incident, :outgoing) || throw(ArgumentError(
        lazy"quantity must be :voltage, :incident or :outgoing, not $(quantity)."))
    z, g = Array(sys.portimpedances), Array(sys.portconductances)
    np = length(z)
    cv, cd = ones(np), zeros(np)
    if quantity != :voltage
        s = quantity == :incident ? 1.0 : -1.0
        cv .= (1 .- s .* z .* g) ./ (2 .* sqrt.(z))
        cd .= s .* sqrt.(z) ./ 2
    end
    return tobackend(sys.backend, cv), tobackend(sys.backend, cd)
end

# the system a response of a recorded solution or batch `s` of the problem
# `p` steps on, the reuse's kept one where it serves
function responsesystem(s, p::TransientProblem, factorization, reuse)
    recordedsolution(s)
    backend = KernelAbstractions.get_backend(s.finalflux)
    return transientsystem(reuse, p, s.dt, s.method, backend, responsefactorization(s, factorization))
end

# the factorization a response steps on: the one given, by default the
# one the solve stepped on
responsefactorization(s, factorization) = isnothing(factorization) ? s.stats.factorization : factorization

function recordedsolution(sol::TransientSolution)
    sol.method isa WRspice && throw(ArgumentError(
        "the derivatives and the noise replay the package's own stepping rule; solve with LobattoIIIA() rather than WRspice()."))
    isnothing(sol.phases) && isnothing(sol.checkpoints) && throw(ArgumentError(
        "the derivatives read the junction phases at every step: solve with record = :phases, :states or :checkpoints and saveevery = 1."))
    length(sol.times) == sol.stats.steps + 1 || throw(ArgumentError("the complete trajectory is needed."))
    return nothing
end

"""
    transientinjection(problem, targets)

The unscaled injection of a unit current at each of `targets` into the node
equations, one sparse column per target: a port number injects into the
port's first (positive) terminal, as a port source does, and a component
name drives the current through the component from its first terminal to
its second, as a named `CurrentSource` does, whatever the component is:
it draws the current from the node at its first terminal and delivers it
to the node at its second. The default targets of
[`transienttangent`](@ref) and [`transientadjoint`](@ref) are the ports
in the order of their numbers.
"""
function transientinjection(p::TransientProblem, targets)
    psc = p.circuit
    rows, cols, vals = Int[], Int[], Float64[]
    for (k, target) in enumerate(targets)
        if target isa Integer
            q = portindex(p, target)
            n1, n2 = p.portpositive[q], p.portnegative[q]
        elseif target isa Union{AbstractString,Symbol}
            c = get(psc.componentnamedict, String(target), 0)
            c > 0 || throw(ArgumentError(lazy"there is no component $(target)."))
            n1, n2 = psc.nodeindices[2, c] - 1, psc.nodeindices[1, c] - 1
        else
            throw(ArgumentError(lazy"a target is a port number or a component name, not $(target)."))
        end
        n1 > 0 && (push!(rows, n1); push!(cols, k); push!(vals, 1.0))
        n2 > 0 && (push!(rows, n2); push!(cols, k); push!(vals, -1.0))
    end
    return sparse(rows, cols, vals, length(p), length(targets))
end

# the ports in the order of their numbers, as targets
porttargets(p::TransientProblem) = [port.number for port in p.ports]

# The targets as the edges of a multigraph whose vertices are the floating
# subnetworks of `p` and the grounded rest of the circuit, 1 the grounded
# rest and 1 + r subnetwork r: a unit current of target `k` enters vertex
# `ends[1, k]` and leaves `ends[2, k]`, as the rows of its injection in the
# problem's units (`targetinjection`) give them, a terminal at ground
# holding none. A target whose terminals an element joins, a port with its
# termination or any component but a current source, has equal ends; one
# whose ends differ drives a net current into a subnetwork, which has no
# path back but through the gauge row, and a response to it is set by
# which node of the subnetwork that row sits on (see `bindsources`).
function targetedges(p::TransientProblem, injection::SparseMatrixCSC)
    vertex = ones(Int, size(injection, 1))
    for (r, island) in enumerate(p.subnetworks.connected.groups), i in island
        vertex[i - 1] = 1 + r
    end
    ends = ones(Int, 2, size(injection, 2))
    rows, vals = rowvals(injection), nonzeros(injection)
    for k in axes(injection, 2), t in nzrange(injection, k)
        iszero(vals[t]) || (ends[vals[t] > 0 ? 1 : 2, k] = vertex[rows[t]])
    end
    return ends
end

# The currents of a tangent in the form the steps read them
# (`TangentCurrents`), judged as the solve judges its drives
# (`checkbalance`): their net into each floating subnetwork at every
# recorded time and direction, and at the stages of every step, refused
# beyond the rounding of its sum. The stages a staged current gives at the
# last time begin no step. Along a net current the tangent would
# differentiate a solve that refuses it.
function checktangentbalance(p::TransientProblem, injection::SparseMatrixCSC, currents::TangentCurrents)
    (currents.constant || isempty(p.subnetworks.connected.groups)) && return nothing
    ends = targetedges(p, injection)
    all(k -> ends[1, k] == ends[2, k], axes(ends, 2)) && return nothing
    terms = size(ends, 2)
    net, scale = zeros(1 + length(p.subnetworks.connected.groups)), zeros(1 + length(p.subnetworks.connected.groups))
    grid, stages = currents.grid, currents.stages
    if !isempty(currents.targets)
        # each direction's waveform at its target, judged in a column of
        # every target as the values of every target are
        column = zeros(size(ends, 2))
        for d in axes(grid, 3), k in axes(grid, 2)
            r = unbalancedtarget!(net, scale, ends, terms, column, currents.targets[d], grid[1, k, d])
            r > 0 && unbalancedtangent(p, currents, r, net[1 + r], 1, k, d)
        end
        for d in axes(stages, 4), k in 1:size(stages, 3) - 1, i in axes(stages, 2)
            r = unbalancedtarget!(net, scale, ends, terms, column, currents.targets[d], stages[1, i, k, d])
            r > 0 && unbalancedtangent(p, currents, r, net[1 + r], i + 1, k, d)
        end
        return nothing
    end
    for d in axes(grid, 3), k in axes(grid, 2)
        r = unbalancedsubnetwork!(net, scale, ends, terms, grid, (k, d))
        r > 0 && unbalancedtangent(p, currents, r, net[1 + r], 1, k, d)
    end
    for d in axes(stages, 4), k in 1:size(stages, 3) - 1, i in axes(stages, 2)
        r = unbalancedsubnetwork!(net, scale, ends, terms, stages, (i, k, d))
        r > 0 && unbalancedtangent(p, currents, r, net[1 + r], i + 1, k, d)
    end
    return nothing
end

# the judgment of one direction's `value` at its target `q` alone, in the
# work `column` of every target, which it leaves zero
function unbalancedtarget!(net::Vector{Float64}, scale::Vector{Float64}, ends::Matrix{Int}, terms::Int,
        column::Vector{Float64}, q::Int, value::Float64)
    column[q] = value
    r = unbalancedsubnetwork!(net, scale, ends, terms, column, ())
    column[q] = 0.0
    return r
end

# The net currents of the targets' currents `c[:, I...]` into the vertices
# of their graph (`targetedges`) and the sums of their terms' magnitudes,
# a target within one vertex adding to neither: the first floating
# subnetwork whose net is beyond the rounding of its `terms`, or zero.
function unbalancedsubnetwork!(net::Vector{Float64}, scale::Vector{Float64}, ends::Matrix{Int}, terms::Int,
        c::Array{Float64}, I::NTuple{N, Int}) where {N}
    fill!(net, 0.0)
    fill!(scale, 0.0)
    for q in axes(ends, 2)
        u, v = ends[1, q], ends[2, q]
        u == v && continue
        x = c[q, I...]
        net[u] += x
        net[v] -= x
        scale[u] += abs(x)
        scale[v] += abs(x)
    end
    for r in 2:length(net)
        isnumericallyzero(net[r], scale[r], terms) || return r - 1
    end
    return 0
end

# the refusal of a tangent's net current `net` into floating subnetwork
# `r` at stage `s` (1 the grid value), recorded time `k` and direction
# `d`, named by its index in the array the caller gave
@noinline function unbalancedtangent(p::TransientProblem, currents::TangentCurrents, r::Int, net::Float64,
        s::Int, k::Int, d::Int)
    nodes = join(p.circuit.nodenames[p.subnetworks.connected.groups[r]], ", ")
    index = currents.staged ? "$(s), $(k), $(d)" : currents.single ? "$(k)" : "$(k), $(d)"
    throw(ArgumentError(lazy"the currents of the tangent drive a net current of $(net) A into the nodes ($(nodes)) at currents[:, $(index)], which no element connects to ground, so the current has no path back; perturb the sources so that their currents into the nodes cancel, as the solve requires of them."))
end

# The targets of an adjoint judged by the floating subnetworks they feed:
# the derivative along a target that drives a net current into one is
# set by the gauge row, and only a combination of the targets whose net
# currents cancel in every subnetwork means anything, as the sum along two
# sources of one waveform into a subnetwork and out of it. A target is a
# unit current between its two terminals, so the targets are the edges of
# a multigraph on the floating subnetworks and the grounded rest of the
# circuit (`targetedges`), and the balanced combinations are the
# circulations on it. A target takes part in one exactly when its edge
# lies on a cycle. A bridge, whose removal separates its ends, alone
# carries the net current into the side it cuts off, which no other target
# returns, and is refused; a target whose terminals lie in one vertex
# balances alone.
function checkadjointtargets(p::TransientProblem, injection::SparseMatrixCSC, targets)
    islands = p.subnetworks.connected.groups
    isempty(islands) && return nothing
    beyond = multigraphbridges(targetedges(p, injection), 1 + length(islands))
    k = findfirst(>(0), beyond)
    isnothing(k) && return nothing
    nodes = join(p.circuit.nodenames[islands[beyond[k] - 1]], ", ")
    target = collect(targets)[k]
    throw(ArgumentError(lazy"the target $(target) drives a net current into the nodes ($(nodes)), which no element connects to ground, and no combination of the targets returns it, so its derivative means nothing: request it with the targets whose currents return its own and combine their derivatives so that the currents cancel, or connect the nodes to ground (a resistor or a capacitor will do)."))
end

# The bridges of the multigraph on the vertices `1:nv` whose edge `k`
# joins `ends[1, k]` and `ends[2, k]`: for each edge, the vertex its
# removal cuts off from the root of a depth-first search, or zero for an
# edge on a cycle or from a vertex to itself. Tarjan's search, without
# recursion: the edge to a vertex of the search tree is a bridge exactly
# when no edge from the vertex's subtree reaches above the vertex. The
# search steps back over the edge it came by alone, so two edges between
# the same vertices are each the other's way back. Each component is
# searched from its lowest vertex, so a bridge cuts off the side without
# vertex 1.
function multigraphbridges(ends::Matrix{Int}, nv::Int)
    # the edges at each vertex `u`, entries `start[u]:start[u + 1] - 1` of
    # `neighbor` and `edge`
    start = zeros(Int, nv + 1)
    start[1] = 1
    for k in axes(ends, 2)
        u, v = ends[1, k], ends[2, k]
        u == v && continue
        start[u + 1] += 1
        start[v + 1] += 1
    end
    cumsum!(start, start)
    neighbor, edge = zeros(Int, start[end] - 1), zeros(Int, start[end] - 1)
    cursor = start[1:nv]
    for k in axes(ends, 2)
        u, v = ends[1, k], ends[2, k]
        u == v && continue
        neighbor[cursor[u]], edge[cursor[u]] = v, k
        neighbor[cursor[v]], edge[cursor[v]] = u, k
        cursor[u] += 1
        cursor[v] += 1
    end
    # the search's path, each vertex with the edge it was reached by and
    # its next entry, and each vertex's discovery time and the earliest
    # its subtree reaches
    discovery, low = zeros(Int, nv), zeros(Int, nv)
    beyond = zeros(Int, size(ends, 2))
    path = Tuple{Int, Int, Int}[]
    clock = 0
    for root in 1:nv
        discovery[root] > 0 && continue
        clock += 1
        discovery[root] = low[root] = clock
        push!(path, (root, 0, start[root]))
        while !isempty(path)
            u, by, i = path[end]
            if i < start[u + 1]
                path[end] = (u, by, i + 1)
                w, k = neighbor[i], edge[i]
                k == by && continue
                if discovery[w] == 0
                    clock += 1
                    discovery[w] = low[w] = clock
                    push!(path, (w, k, start[w]))
                else
                    low[u] = min(low[u], discovery[w])
                end
            else
                pop!(path)
                isempty(path) && continue
                parent = first(path[end])
                low[parent] = min(low[parent], low[u])
                low[u] > discovery[parent] && (beyond[by] = u)
            end
        end
    end
    return beyond
end

# the problem a plan or a bath is built against, from whatever names it
transientproblemof(p::TransientProblem) = p
transientproblemof(s::TransientSolution) = s.problem
transientproblemof(b::TransientBatchSolution) = first(b.problems)

# the row of a port's trace from its number, which is what the user
# facing functions take; the traces of a solution are in the order of
# the ports' numbers
portindex(p::TransientProblem, number) = portindex(p.ports, number)
portrows(p::TransientProblem, ports) = Int[portindex(p, number) for number in ports]

# which ports the targets are, zero for a component, for the direct
# feedthrough of a target's current into a port wave
targetports(p::TransientProblem, targets) = [t isa Integer ? portindex(p, t) : 0 for t in targets]

"""
    ComponentPerturbation

The derivative of the scaled equations of a [`TransientProblem`](@ref) with
respect to a relative perturbation `p -> r*p` at `r = 1` of the value of
each of a set of named components, which the tangent and the adjoint of a
recorded transient carry as directions and objectives of their own (see
[`transientsensitivity`](@ref)). The equations are affine in `C`, `1/R`,
`1/L` and `1/Lj`, so the derivative is the component's own contribution to
each matrix, with a sign, as [`SensitivityStamp`](@ref) has it for the
linearized solve, built from the same classification
([`componentstamp`](@ref)) so that the two solvers support the same
components and reject the same ones. A component which is a port's own
termination moves the port's reference impedance and conductance with
it, as the linearized solve has it, which enters the port waves directly
(see [`directcoefficients`](@ref)).

# Fields
- `names`: the component names, in the order of the directions.
- `entries`, `hostentries`: the derivatives as their stored entries, one
    [`PerturbationEntries`](@ref) per kind on the backend and on the
    host, which the adjoint contracts its multipliers against; a
    component touches a few entries, so the contraction and its work are
    the size of the entries, not of the state times the components.
- `forcing`: for a tangent, the derivatives of the scaled capacitance,
    conductance, stiffness and junction current of every component
    stacked, `dC`, `dG`, `dL`, `dJ` on the backend with rows
    `(c - 1)n + 1` to `cn` holding component `c`'s, so one product gives
    every component's forcing at once, and `hdC`, `hdG`, `hdL`, `hdJ` on
    the host; the tangent's directions are dense right hand sides in any
    case. `nothing` for an
    adjoint, which never forms them.
- `states`: whether any component reads the state; the junctions alone
    read only the phases the record always holds.
- `ports`: the row of the port whose termination each component is, the
    row of its trace, or zero.
"""
struct ComponentPerturbation{E, H, F}
    names::Vector{String}
    n::Int
    entries::E
    hostentries::H
    forcing::F
    states::Bool
    ports::Vector{Int}
end

"""
    PerturbationEntries

The stored entries of one kind of derivative of the components, for the
contraction of an adjoint: the forcing of component `c` is `-dM_c A` for
the derivative `dM_c` and the state `A` its kind reads, so its
contraction against the multipliers `M` is the sum over the entries
`(i, j, v)` of `dM_c` of `-v A[j] M[i]`, taken as the gather of the rows
`j` of `A` and `i` of `M` by two selection matrices, their product, and
the sum into the components by a matrix carrying the values, every one
the size of the entries.
"""
struct PerturbationEntries{M}
    gatherstate::M
    gathermultiplier::M
    sum::M
    count::Int
end

# the stored entries of one kind of derivative: the row `i`, the column
# `j` and the value `v` of each, and the component `c` it belongs to, of
# a derivative with `k` columns
struct PerturbationTriplets
    i::Vector{Int}
    j::Vector{Int}
    v::Vector{Float64}
    c::Vector{Int}
    k::Int
end
PerturbationTriplets(k::Int) = PerturbationTriplets(Int[], Int[], Float64[], Int[], k)

# the entries of one kind of derivative, on the backend
function perturbationentries(t::PerturbationTriplets, n::Int, nc::Int, backend)
    m = length(t.v)
    d = A -> devicesparse(A, backend)
    return PerturbationEntries(d(sparse(1:m, t.j, ones(m), m, t.k)), d(sparse(1:m, t.i, ones(m), m, n)),
        d(sparse(t.c, 1:m, -t.v, nc, m)), m)
end

# the stacked derivative of one kind, `(ncomponents n, k)`, from its
# entries, for the forcing of a tangent
stackedderivative(t::PerturbationTriplets, n::Int, nc::Int) = sparse((t.c .- 1) .* n .+ t.i, t.j, t.v, nc*n, t.k)

# The perturbation of the named components of a problem, on the backend:
# the stored entries of every component's derivative, and, with
# `forcing`, the stacked derivatives a tangent's forcing is one product
# of; an adjoint asks for the entries alone, so nothing it holds grows
# with the state times the components. The entries are read here, once,
# from each component's stamp, which no step builds.
function componentperturbation(p::TransientProblem, names, backend; forcing::Bool)
    psc, nm = p.circuit, p.matrices
    n, Lscale = length(p), p.Lscale
    Ljb = nm.Ljb
    nj = length(Ljb.nzval)
    RJ, lmolj = p.RJ, p.lmolj
    RJt = sparse(transpose(RJ))
    lookups = componentlookups(psc, Ljb)
    isempty(names) && throw(ArgumentError("name at least one component."))
    nc = length(names)
    tC, tG, tL, tJ = PerturbationTriplets(n), PerturbationTriplets(n), PerturbationTriplets(n), PerturbationTriplets(nj)
    ports = zeros(Int, nc)
    for (c, name) in enumerate(names)
        idx = componentindex(psc, name)
        s = componentstamp(idx, psc, nm, lookups, 1)
        # the capacitance enters as `r C`, the others inversely, so their
        # derivatives carry the minus of `d(1/(r p))/dr`; the entries are
        # on the node rows, which lead the state, a junction's those of
        # its column of the incidence, read from that column alone
        if s.kind == :Lj
            info = s.junction
            for q in nzrange(RJt, info)
                v = -lmolj[info]*nonzeros(RJt)[q]
                iszero(v) && continue
                push!(tJ.i, rowvals(RJt)[q]); push!(tJ.j, info); push!(tJ.v, v); push!(tJ.c, c)
            end
        else
            t, sc = s.kind == :C ? (tC, Lscale) : s.kind == :G ? (tG, -Lscale) : (tL, -Lscale)
            for q in eachindex(s.vals)
                v = sc*real(s.vals[q])
                iszero(v) && continue
                push!(t.i, s.rows[q]); push!(t.j, s.cols[q]); push!(t.v, v); push!(t.c, c)
            end
        end
        # a port's own termination: the environments are listed by port
        # number, as the traces are
        pos = findfirst(==(idx), nm.portenvironmentindices)
        isnothing(pos) || (ports[c] = portindex(p, nm.portnumbers[pos]))
    end
    states = !isempty(tC.v) || !isempty(tG.v) || !isempty(tL.v)
    entries = b -> (C = perturbationentries(tC, n, nc, b), G = perturbationentries(tG, n, nc, b),
        L = perturbationentries(tL, n, nc, b), J = perturbationentries(tJ, n, nc, b))
    stacked = if forcing
        d = A -> devicesparse(A, backend)
        dG, dL, dJ = stackedderivative(tG, n, nc), stackedderivative(tL, n, nc), stackedderivative(tJ, n, nc)
        dC = stackedderivative(tC, n, nc)
        (dC = d(dC), dG = d(dG), dL = d(dL), dJ = d(dJ), hdC = dC, hdG = dG, hdL = dL, hdJ = dJ)
    else
        nothing
    end
    return ComponentPerturbation(String.(collect(names)), n, entries(backend), entries(CPU()), stacked, states, ports)
end

# whether two perturbations built on one system are the same: a response
# builds its perturbation anew from the names it is given, so a kept
# workspace is matched on the names, in order, which resolve to the same
# components and the same entries on the system the workspace holds
sameperturbation(a, b) = isnothing(a) && isnothing(b)
sameperturbation(a::ComponentPerturbation, b::ComponentPerturbation) = a.names == b.names

# The forcing of the linearized equations by the perturbations, the
# negative of the derivative of the residual, `-(dC a + dG w + dL X + dJ f)`
# for the quantities the residual reads, each `(n, N)` over the
# conditions, into `F`, `(ncomponents n, N)`, whose reshaping to
# `(n, ncomponents N)` is the batch layout of the directions.
function perturbationforcing!(F, cp::ComponentPerturbation, pw, work)
    fill!(F, 0)
    st = cp.forcing
    if cp.states
        stepmul!(work, st.dC, pw.a); F .-= work
        stepmul!(work, st.dG, pw.w); F .-= work
        stepmul!(work, st.dL, pw.X); F .-= work
    end
    stepmul!(work, st.dJ, pw.f); F .-= work
    return F
end

# `S[:, :, j] += weight * (the forcing of condition j)' * (the multipliers
# of condition j)` for one kind of entries, on the state `A`, `(rows, N)`,
# and the multipliers `M`, `(n, nobj N)`, the objectives of a condition
# contiguous in the columns
function contractentries!(S, e::PerturbationEntries, cw, A, M, weight)
    e.count == 0 && return S
    stepmul!(cw.GA, e.gatherstate, A)
    stepmul!(cw.GM, e.gathermultiplier, M)
    N, nobj = size(A, 2), size(cw.prod, 2)
    for j in 1:N
        cw.prod .= view(cw.GA, :, j) .* view(cw.GM, :, (j - 1)*nobj + 1:j*nobj)
        stepmul!(cw.out, e.sum, cw.prod)
        view(S, :, :, j) .+= weight .* cw.out
    end
    return S
end

# the contraction of a step's quantities against its multipliers, every
# kind of entries
function contractperturbation!(S, cp::ComponentPerturbation, entries, cw, pw, M, weight)
    if cp.states
        contractentries!(S, entries.C, cw.C, pw.a, M, weight)
        contractentries!(S, entries.G, cw.G, pw.w, M, weight)
        contractentries!(S, entries.L, cw.L, pw.X, M, weight)
    end
    contractentries!(S, entries.J, cw.J, pw.f, M, weight)
    return S
end

# the state at the start of the step from time `k` to
# `k + 1` and the step's stage increments, from the window's record or
# replay
function stagestates!(pw, window, k::Int)
    window.state!(pw.x, pw.v, k)
    window.stages!(pw.delta, k)
    return nothing
end

# The quantities stage `i` of a collocation step reads: the stage
# residual's acceleration, rate and flux from the increments and the
# state at the start of the step, and the relation values at the stage
# phases `phi`. The rate takes the start's, `-r_i v`, and the
# acceleration is the part the capacitance multiplies at the stage, the
# start's capacitive current being carried on its own.
function stagequantities!(pw, cp::ComponentPerturbation, sys::TransientSystem, tab::LobattoCoefficients, phi, i::Int)
    if cp.states
        h = sys.h
        S = Val(stagecount(tab))
        ds = ntuple(l -> stage(pw.delta, l), S)
        accel = StageSum(ntuple(l -> entry(tab.ainv2, i, l), S))
        rate = StageSum(ntuple(l -> entry(tab.ainv, i, l), S))
        w1 = tab.ainvone[i]/h
        broadcast!((v, d...) -> accel(d...)/h^2 - w1*v, pw.a, pw.v, ds...)
        r = tab.force[i]
        broadcast!((v, d...) -> rate(d...)/h - r*v, pw.w, pw.v, ds...)
        pw.X .= pw.x .+ stage(pw.delta, i)
    end
    relationinto!(pw.f, sys.relations, phi)
    return pw
end

"""
    directcoefficients(sys, quantity)

The derivative of the port wave coefficients of `outputcoefficients`
with respect to a relative perturbation of a port's own termination,
which moves the port's reference impedance and its termination
conductance together, `z -> r z` and `g -> g/r`, as the linearized solve
moves them: `-cv/2` and `cd/2` for a wave, since `z g` is unchanged, and
nothing for the voltage.
"""
function directcoefficients(sys::TransientSystem, quantity::Symbol)
    cv, cd = outputcoefficients(sys, quantity)
    quantity == :voltage && return zero(cv), zero(cd)
    return -cv ./ 2, cd ./ 2
end

# the current the drives of every condition push into each port at time
# `t`, on the host, `(nports, N)`
function portdrivecurrents!(I, problems, t)
    fill!(I, 0)
    for (j, q) in enumerate(problems), d in q.drives
        d.portindex > 0 && (I[d.portindex, j] += d.current(t))
    end
    return I
end

# The direct term of the port waves of a tangent along the components
# which are port terminations: at time `k`, for each such component `c`
# of port `q`, the derivative of the wave coefficients times the recorded
# port voltage and the drive current of each condition, into the
# `(nports, ndir N)` outputs of each quantity: on the host through the
# matrices `direct`, on a device by a kernel (see `directtermkernel!`),
# the drive currents evaluated on the host into `I` and staged into
# `dev`, as the stepping's drives are, and the coefficients and the
# components' ports held on the device.
struct DirectTerm{V, P, B}
    ports::Vector{Int}
    dcv::Dict{Symbol, Vector{Float64}}
    dcd::Dict{Symbol, Vector{Float64}}
    I::Matrix{Float64}
    V::Matrix{Float64}
    direct::Matrix{Float64}
    dev::V
    devports::P
    coefficients::Vector{V}
    backend::B
end
function directterm(cp::ComponentPerturbation, sys::TransientSystem, N::Int, ndir::Int)
    any(>(0), cp.ports) || return nothing
    np = length(sys.portimpedances)
    dcv = Dict{Symbol, Vector{Float64}}(); dcd = Dict{Symbol, Vector{Float64}}()
    for q in (:voltage, :incident, :outgoing)
        a, b = directcoefficients(sys, q)
        dcv[q], dcd[q] = Array(a), Array(b)
    end
    host = sys.backend isa CPU
    coefficients = host ? Matrix{Float64}[] :
        [tobackend(sys.backend, reshape(c[q], :, 1)) for q in (:incident, :outgoing) for c in (dcv, dcd)]
    return DirectTerm(cp.ports, dcv, dcd, zeros(np, N), host ? zeros(np, N) : zeros(0, 0), host ? zeros(np, ndir*N) : zeros(0, 0),
        backendzeros(sys.backend, Float64, np, host ? ndir*N : N), host ? nothing : tobackend(sys.backend, Int32.(cp.ports)),
        coefficients, sys.backend)
end
# the term of time `k` added to the outputs `outs` of the three quantities
function adddirectterm!(outs, dt::DirectTerm, sol, problems, k::Int)
    portdrivecurrents!(dt.I, problems, sol.times[k])
    N, ndir = size(dt.I, 2), length(dt.ports)
    if !(dt.backend isa CPU)
        copyto!(dt.dev, dt.I)
        cvi, cdi, cvo, cdo = dt.coefficients
        launch(directtermkernel!(dt.backend, 64), outs[2], outs[3], dt.devports, cvi, cdi, cvo, cdo,
            view(sol.voltage, :, k, :), dt.dev, ndir; ndrange = (ndir, N))
        return nothing
    end
    copyto!(dt.V, view(sol.voltage, :, k, :))
    for (s, q) in enumerate((:voltage, :incident, :outgoing))
        q == :voltage && continue
        fill!(dt.direct, 0)
        for j in 1:N, (c, port) in enumerate(dt.ports)
            port > 0 || continue
            dt.direct[port, (j - 1)*ndir + c] = dt.dcv[q][port]*dt.V[port, j] + dt.dcd[q][port]*dt.I[port, j]
        end
        copyto!(dt.dev, dt.direct)
        outs[s] .+= dt.dev
    end
    return nothing
end

# one work item per port termination component `c` and condition `j`:
# the direct term of the incident and the outgoing waves, `cvi V + cdi I`
# and `cvo V + cdo I` at the component's port, added to the outputs'
# column of the component and the condition, which no other item writes
@kernel function directtermkernel!(incident, outgoing, @Const(ports), @Const(cvi), @Const(cdi), @Const(cvo), @Const(cdo),
        @Const(V), @Const(I), ndir)
    c, j = @index(Global, NTuple)
    @inbounds begin
        port = Int(ports[c])
        if port > 0
            col = (j - 1)*ndir + c
            v, i = V[port, j], I[port, j]
            incident[port, col] += cvi[port]*v + cdi[port]*i
            outgoing[port, col] += cvo[port]*v + cdo[port]*i
        end
    end
end

# The direct term of an adjoint's objective along the port termination
# components: the weights of the objective on the port waves times the
# derivative of the wave coefficients times the recorded port voltage and
# the drive current, summed over the record, into `S`, `(nc, nobj, N)` on
# the host. On a device the drive currents of every recorded time,
# evaluated on the host, are staged and the sums formed by a kernel (see
# `directsensitivitykernel!`), whose result alone is read.
function adddirectsensitivity!(S, cp::ComponentPerturbation, sys::TransientSystem, sol, problems, weights, quantity::Symbol)
    (quantity != :voltage && any(>(0), cp.ports)) || return S
    dcv, dcd = Array.(directcoefficients(sys, quantity))
    np, nt = size(weights, 1), size(weights, 2)
    N, nobj = length(problems), (ndims(weights) == 3 ? size(weights, 3) : 1)
    w = reshape(hostvalues(weights), np, nt, nobj)
    if !(sys.backend isa CPU)
        I = zeros(np, nt, N)
        for k in 1:nt
            portdrivecurrents!(view(I, :, k, :), problems, sol.times[k])
        end
        b = sys.backend
        Sd = tobackend(b, S)
        launch(directsensitivitykernel!(b, 64), Sd, tobackend(b, Int32.(cp.ports)), tobackend(b, dcv), tobackend(b, dcd),
            tobackend(b, w), reshape(sol.voltage, np, nt, N), tobackend(b, I); ndrange = size(S))
        return copyto!(S, Sd)
    end
    V = reshape(hostvalues(sol.voltage), np, nt, N)
    I = zeros(np, N)
    for k in 1:nt
        portdrivecurrents!(I, problems, sol.times[k])
        for j in 1:N, (c, port) in enumerate(cp.ports)
            port > 0 || continue
            d = dcv[port]*V[port, k, j] + dcd[port]*I[port, j]
            for o in 1:nobj
                S[c, o, j] += w[port, k, o]*d
            end
        end
    end
    return S
end

# one work item per component `c`, objective `o` and condition `j`: the
# sum over the record of the objective's weight at the component's port
# times the direct term there, in the order of the recorded times
@kernel function directsensitivitykernel!(S, @Const(ports), @Const(dcv), @Const(dcd), @Const(w), @Const(V), @Const(I))
    c, o, j = @index(Global, NTuple)
    @inbounds begin
        port = Int(ports[c])
        if port > 0
            acc = S[c, o, j]
            for k in axes(V, 2)
                acc += w[port, k, o]*(dcv[port]*V[port, k, j] + dcd[port]*I[port, k, j])
            end
            S[c, o, j] = acc
        end
    end
end

# `X = F \ B` on every column at once, through the package's solve
# (`trysolve!`), which falls back to `\` for a method without an in place
# one (QR); cuDSS's in its extension
matrixsolve!(X, factor, B) = trysolve!(X, factor, B)

"""
    transienttangent(solution, currents; targets = the ports,
        initialstate = nothing, factorization = nothing, reuse = nothing,
        outputsink = nothing, statesink = nothing)

The tangent of a recorded transient along a perturbation: `currents[q, k]`
is an additional Norton current in Amperes at target `q` (a port number,
or a component name, see [`transientinjection`](@ref)) at recorded time
`k`, and `initialstate` an optional tuple of perturbations at the start:
of the scaled flux and rate, `(flux, rate)`, each `(state, direction)`,
and optionally of the waves the lines carried before it, `(line port,
column, direction)` on the columns of the history the initial state
carried (`initialgrid`, see [`TransientSolution`](@ref)), and of
the rational blocks' states, `(state, direction)`, as its third and
fourth members, each with a trailing dimension of the conditions of a
batch when it differs between them. The tangent reads the waves as the
solve read the state's: resampled at the solve's step for the steps,
and on their own columns for the currents the lines force at the start. A third dimension of `currents` is a set of
directions propagated together, each step's factorization serving them
all. The currents into a subnetwork no element connects to ground, which
current sources alone feed, must cancel at every recorded time and at
every stage the rule reads, as the solve requires of its sources: a
tangent along a net current into one is refused. A current on the grid
is read at the stage times through a cubic Lagrange stencil, through the line between
the step's grid values on a record shorter than four points; a current
given as `currents[q, s, k, direction]`, with `s = 1` its value at
recorded time `k` and `s = 2, ..., 1 + ns` its values at the `ns` stage
times of the step from `k` to `k + 1`, two under [`LobattoIIIA`](@ref),
at the middle and the end of the step, is read as it is, so a pulse
keeps its support and a tone its exact phase at the stages. Returns `(voltage,
incident, outgoing, finalflux, finalrate, finalwaves, finalstates)` in
the units of the solve, on its backend, with the directions as the
trailing dimension, `finalwaves` the waves
leaving each line port over the delay window before the end, `(line
port, column, direction)` as the third member of `initialstate` takes
them, so that a tangent of a record continued from
[`transientstate`](@ref), at any step, continues this one, and
`finalstates` the rational blocks' states at the end, each `nothing`
without lines or blocks; with an `outputsink`, a
function `outputsink(k, voltage, incident, outgoing)` receiving the
three port by direction matrices of recorded time `k` on the backend,
valid until the next call, the histories are not stored and those three
are `nothing`, so a measurement of a long record needs no memory per
time. A `statesink(k, flux, rate, states, waves)` receives the
tangent's state at each recorded time `k` in the same way, its scaled
fluxes and rates, its blocks' states as `finalstates` holds them and
the waves leaving its line ports at the time as `finalwaves` holds them, state or port by direction, each
`nothing` without blocks or lines.
`factorization` is the sparse factorization the steps solve on, by
default the one the solve stepped on (`solution.stats.factorization`):
KLU, LU or QR on the host, and on a device
[`BatchedLUFactorization`](@ref), which factorizes the stage pairs of
every condition over a run of steps in one launch, as many steps as fill
the device's multiprocessors within a gigabyte of factors, and solves
them step by step, or `CUDSSFactorization()`, which pivots. A record of
checkpoints is replayed on the factorization the solve stepped on,
whatever this one is, so that the replay retraces the solve's steps.
The linearization is about the full recorded state, so the loaded
junction phases enter every response; both the trajectory and its grid
are held fixed.
"""
Base.@nospecializeinfer function transienttangent(sol::TransientSolution,
        @nospecialize(currents::Union{Nothing,AbstractArray{<:Real}});
        targets = porttargets(sol.problem), initialstate = nothing,
        factorization = nothing, reuse = nothing, outputsink = nothing, statesink = nothing, perturbation = nothing,
        stephistory::Bool = false)
    # compiled once whatever the arguments are: the responses run on a
    # batch, of which a solution is one condition, and its entry brings
    # them to the forms the steps take
    @nospecialize targets initialstate factorization reuse outputsink statesink perturbation
    return map(dropcondition, transienttangent(batchof(sol), currents;
        targets, initialstate, factorization, reuse, outputsink, statesink, perturbation, stephistory))
end

# the directions of a tangent: those of its currents, or, along the
# components alone with no currents, one per component
function tangentdirections(currents, perturbation, nq, nt, ns)
    if isnothing(currents)
        isnothing(perturbation) && throw(ArgumentError("a tangent needs currents, or components to differentiate along."))
        return length(perturbation.names)
    end
    ndir = currentshape(currents, nq, nt, ns)
    isnothing(perturbation) || ndir == length(perturbation.names) || throw(DimensionMismatch(
        "the perturbation gives one direction per component."))
    return ndir
end

# the shape of a tangent's currents, on the grid or at the `ns` stages,
# and the number of directions
function currentshape(currents, nq, nt, ns)
    ongrid = ndims(currents) in (2, 3) && size(currents, 1) == nq && size(currents, 2) == nt
    staged = ndims(currents) == 4 && size(currents, 1) == nq && size(currents, 2) == 1 + ns && size(currents, 3) == nt
    ongrid || staged || throw(DimensionMismatch(
        lazy"currents must have one row per target ($(nq)), one column per recorded time ($(nt)) and optionally a third dimension of directions, or be (targets, $(1 + ns), times, directions) at the grid and the rule's $(ns) stages."))
    all(isfinite, currents) || throw(ArgumentError("the current perturbations must be finite."))
    return ndims(currents) == 2 ? 1 : size(currents, ndims(currents))
end
# currents built in the steps' form, as the noise builds its baths'
# quadratures: one column per recorded time, and each direction's target,
# where it has one, among the targets
function currentshape(c::TangentCurrents, nq, nt, ns)
    rows = isempty(c.targets) ? nq : 1
    (size(c.grid, 1) == rows && size(c.grid, 2) == nt && (isempty(c.targets) || length(c.targets) == directions(c)) &&
        all(q -> 1 <= q <= nq, c.targets)) || throw(DimensionMismatch(
        lazy"the currents need one column per recorded time ($(nt)) and their targets among the $(nq) given."))
    (all(isfinite, c.grid) && all(isfinite, c.stages)) || throw(ArgumentError("the current perturbations must be finite."))
    return directions(c)
end

"""
    transientadjoint(solution, weights; quantity = :outgoing, targets = the ports,
        factorization = nothing, reuse = nothing, sink = nothing, stagesink = nothing,
        components = String[])

The exact discrete adjoint of `sum(weights .* getproperty(solution,
quantity))` on the recorded grid, `weights` having one row per port and
one column per recorded time and `quantity` being `:voltage`, `:incident`
or `:outgoing`; a third dimension of `weights` is a set of objectives
propagated together on each step's factorization. Returns `(currents,
initialflux, initialrate, initialwaves, initialstates, sensitivity)`:
the derivatives with respect to a Norton current at every target (a
port number or a component name, see [`transientinjection`](@ref)) and
recorded time, in Amperes, including the direct feedthrough of a port's
current into its wave; with respect to the scaled initial flux and
rate; with respect to the waves of the
lines' history the initial state carried, on its columns, and the
rational blocks' initial states, the cotangents of
the third and fourth members of the tangent's `initialstate`, or
`nothing` without them; and with respect to the relative values of the
named `components`, `(component, objective)`, as
[`transientsensitivity`](@ref) perturbs them, or `nothing` without any;
all with the objectives as the trailing dimension. For a consistent
perturbation the contraction equals
the weighted output of [`transienttangent`](@ref); a complex demodulation
is two real objectives, and a time integral carries its quadrature
weights in `weights`. The derivative along a target that drives a net
current into a subnetwork no element connects to ground, a current
source between it and the rest of the circuit, depends on which node of
the subnetwork the solver takes as its flux reference: only a combination
of the targets whose currents cancel there means anything, as the sum
along two sources of one waveform into it and out of it, and a target
that no such combination includes is refused. With a `sink`, a function
`sink(k, values)`, the currents are not stored: each column, a targets
by objectives matrix on the backend valid until the next call, is handed
to the sink once it is final, in decreasing recorded time, and
`currents` is `nothing`; a contraction over a long record then needs no
memory per time. With a
`stagesink` as well, a function `stagesink(k, i, values)`, the
multipliers of the two implicit stages of each step from `k` to
`k + 1` go to it as they are, at their stage times, in a buffer which,
like the sink's columns, is valid until the next call, and the grid columns
hold only what the grid reads; that pair is the transpose of the staged
form of the tangent's currents, and it is what the noise contracts.
`factorization` is as for [`transienttangent`](@ref).
"""
Base.@nospecializeinfer function transientadjoint(sol::TransientSolution, @nospecialize(weights::AbstractArray{<:Real});
        quantity::Symbol = :outgoing, targets = porttargets(sol.problem),
        factorization = nothing, reuse = nothing, sink = nothing, stagesink = nothing,
        components = String[], stephistory::Bool = false)
    # compiled once whatever the arguments are, on the batch of one
    # condition the solution is (see transienttangent)
    @nospecialize targets factorization reuse sink stagesink components
    return map(dropcondition, transientadjoint(batchof(sol), weights;
        quantity, targets, factorization, reuse, sink, stagesink, components, stephistory))
end

# what a perturbation reads of the record: the junction phases every
# record holds, and for a component other than a junction the states, or
# the checkpoints the rule replays them from
function recordedstates(sol, cp::ComponentPerturbation)
    cp.states || return nothing
    (isnothing(sol.flux) && isnothing(sol.checkpoints)) && throw(ArgumentError(
        "the sensitivity to a capacitor, inductor or resistor reads the recorded states: solve with record = :states or record = :checkpoints; a junction alone reads the phases."))
    return nothing
end

"""
    transientsensitivity(solution, names; factorization = nothing,
        reuse = nothing, outputsink = nothing)

The derivative of the port responses of a recorded transient, or of every
condition of a [`TransientBatchSolution`](@ref) on one pass, with respect
to a relative perturbation `r` of the value of each component `names`
names (`p -> r*p` at `r = 1`), as `Ssensitivity` of [`hblinsolve`](@ref)
is of the scattering parameters. Returns `(voltage, incident, outgoing,
finalflux, finalrate, finalwaves, finalstates)` as [`transienttangent`](@ref) does, with the
components as the trailing dimension, before the conditions of a batch.
The components supported are those of the linearized solve, `C`, `L`, `R`
and `Lj` with numeric values and no mutual coupling. The equations of a
step are differentiated as they were taken, so the derivative is exact
for the recorded steps; a capacitor, inductor or resistor reads the
recorded states, `record = :states`, or `record = :checkpoints`, which
replays them, while a junction reads the
phases every record holds. The adjoint counterpart is the `components`
keyword of [`transientadjoint`](@ref), whose `sensitivity` is the
derivative of its objective with respect to the same perturbations.
"""
Base.@nospecializeinfer function transientsensitivity(sol::Union{TransientSolution,TransientBatchSolution}, @nospecialize(names);
        factorization = nothing, reuse = nothing, outputsink = nothing)
    # compiled once whatever the arguments are (see transienttangent)
    @nospecialize factorization reuse outputsink
    recordedsolution(sol)
    p = transientproblemof(sol)
    backend = KernelAbstractions.get_backend(sol.finalflux)
    cp = componentperturbation(p, names, backend; forcing = true)
    recordedstates(sol, cp)
    return transienttangent(sol, nothing; factorization, reuse, outputsink, perturbation = cp)
end
