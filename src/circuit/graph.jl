# The graph of a compiled circuit: the groups of nodes each kind of
# element joins, and the branches its incidence matrix is built from.

# =====================================================================
# The topology analysis: which nodes each kind of element joins to each
# other and to ground, read once from the component table when a problem
# is built, and read by every path that depends on whether a group of
# nodes floats (a gauge, a reference, an inertialess direction, the
# consistency of an injected current, the locality of a verdict). Whether
# a group floats is decided by the elements, never by the sums of an
# assembled matrix; how well a matrix resolves a group that is tied is
# the one numerical question, `keptparts`.

"""
    NodeGroups

A partition of the nodes by the elements of some kinds: `groupof[p]`, for
the node `p` with ground first, is zero for a node those elements join to
ground and the index of its group otherwise, and `groups` are the groups
no such element joins to ground, each a sorted vector of nodes, in the
order of their first node. A node none of the elements touches is a group
of its own.
"""
struct NodeGroups
    groupof::Vector{Int}
    groups::Vector{Vector{Int}}
end

# The groups of `Nnodes` nodes, ground first, joined by the edges `(n1[k],
# n2[k])` whose `mask` is set: a union-find with path halving, unioning
# toward the lower node so that the root of a group is its first node and
# ground the root of its own.
function nodegroups(Nnodes::Int, n1::Vector{Int}, n2::Vector{Int}, mask,
        parent::Vector{Int} = Vector{Int}(undef, Nnodes))
    parent .= 1:Nnodes
    function root(i)
        while parent[i] != i
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        return i
    end
    @inbounds for k in eachindex(n1)
        mask[k] || continue
        a, b = root(n1[k]), root(n2[k])
        a == b || (parent[max(a, b)] = min(a, b))
    end
    groupof = zeros(Int, Nnodes)
    groups = Vector{Int}[]
    # a pass in the order of the nodes meets a group's root first
    @inbounds for p in 2:Nnodes
        r = root(p)
        r == 1 && continue
        if r == p
            push!(groups, [p])
            groupof[p] = length(groups)
        else
            g = groupof[r]
            groupof[p] = g
            push!(groups[g], p)
        end
    end
    return NodeGroups(groupof, groups)
end

# the groups as sorted vectors of state indices, ground left out
stategroups(g::NodeGroups) = [z .- 1 for z in g.groups]

"""
    Subnetworks

The groups of nodes each kind of element leaves without a tie to ground
([`NodeGroups`](@ref)), the topology every solver reads:

- `inductive`: by the inductors and junctions with a static stiffness. A
    group's static flux has a free offset, the gauge of harmonic balance at
    zero frequency, and one average voltage.
- `capacitive`: by the capacitors. The sum of a group's equations holds no
    rate: it has no inertia as a whole.
- `dc`: by the inductors and junctions with a static stiffness and the
    resistors which carry a direct current. A group is a subnetwork whose
    average voltage nothing ties to ground, along which the injected direct
    current must balance.
- `connected`: by every element and scattering block port. A group's
    potential is free at every frequency.
- `parts`: the nodes the elements, the ports of each scattering block or
    line and the mutual inductances join without passing through ground,
    every node in one: the parts of the circuit which share no unknown, so
    that no equation of one reads a value of another.

An element joins its terminals where its value carries a current (see
`joins`).
"""
struct Subnetworks
    inductive::NodeGroups
    capacitive::NodeGroups
    dc::NodeGroups
    connected::NodeGroups
    parts::NodeGroups
end

# Whether an element of the type `type` and the value `v` joins its
# terminals: a finite nonzero number does, an infinite resistance or
# inductance and a zero capacitance stamp nothing. A symbolic value is
# assumed to, and one which depends on the frequency is read at zero
# frequency when `zerofrequency`, as the matrices of an analysis with that
# mode hold it, and assumed to otherwise.
function joins(type::Symbol, v, zerofrequency::Bool)
    if v isa FrequencyDependent
        zerofrequency || return true
        v = v.f(0.0)
    end
    (v isa Number && !checkissymbolic(v)) || return true
    return isfinite(abs(v)) && !iszero(v)
end

"""
    subnetworks(psc::CompiledCircuit, values; zerofrequency = false)

The [`Subnetworks`](@ref) of the compiled circuit `psc` with the component
values `values`. The static stiffness of an inductor or a junction and the
direct current of a resistor are read at zero frequency when
`zerofrequency` (see `joins`); every other class takes a value which
depends on the frequency to join its terminals.
"""
function subnetworks(psc::CompiledCircuit, values::AbstractVector;
        zerofrequency::Bool = false)
    types, nodes, N = psc.componenttypes, psc.nodeindices, psc.Nnodes
    blocks, couplings = psc.scatteringblocks, psc.couplings
    nports = sum(cb -> length(cb.signalnodes), blocks; init = 0)
    ne = length(types) + 2nports + length(couplings)
    n1, n2 = Vector{Int}(undef, ne), Vector{Int}(undef, ne)
    isL, isC, isD, isA = falses(ne), falses(ne), falses(ne), falses(ne)
    @inbounds for k in eachindex(types)
        t, v = types[k], values[k]
        n1[k], n2[k] = nodes[1, k], nodes[2, k]
        if t === :L || t === :Lj
            isL[k] = isD[k] = joins(t, v, zerofrequency)
            isA[k] = joins(t, v, false)
        elseif t === :C
            isC[k] = isA[k] = joins(t, v, false)
        elseif t === :R
            isA[k] = joins(t, v, false)
            isD[k] = joins(t, v, zerofrequency)
        end
    end
    # each port of a block joins its terminals, and the parts join the
    # terminals of a block to each other through one which is not ground
    k = length(types)
    for cb in blocks
        terminals = (cb.signalnodes..., cb.refnodes...)
        anchor = something(findfirst(>(1), terminals), 1)
        for q in eachindex(cb.signalnodes)
            n1[k+1], n2[k+1] = cb.signalnodes[q], cb.refnodes[q]
            isA[k+1] = true
            n1[k+2], n2[k+2] = terminals[q] == 1 ? cb.refnodes[q] : cb.signalnodes[q], terminals[anchor]
            k += 2
        end
    end
    # a mutual inductance joins the parts of its two inductors, through
    # whichever of their terminals is not ground
    live(c) = nodes[1, c] == 1 ? nodes[2, c] : nodes[1, c]
    for (_, i, j) in couplings
        k += 1
        n1[k], n2[k] = live(i), live(j)
    end
    parent = Vector{Int}(undef, N)
    inductive = nodegroups(N, n1, n2, isL, parent)
    capacitive = nodegroups(N, n1, n2, isC, parent)
    dc = nodegroups(N, n1, n2, isD, parent)
    connected = nodegroups(N, n1, n2, isA, parent)
    # every element which joins, and every edge of a block or a coupling,
    # that does not end on ground
    isA[length(types)+1:end] .= true
    @inbounds for k in 1:ne
        (n1[k] == 1 || n2[k] == 1) && (isA[k] = false)
    end
    parts = nodegroups(N, n1, n2, isA, parent)
    return Subnetworks(inductive, capacitive, dc, connected, parts)
end

# =====================================================================
# The resolution of a group.
#
# A symmetric matrix of two terminal elements of one sign, a weighted
# Laplacian with what ties its nodes to ground on its diagonal, holds what
# a group of strongly tied nodes moves against as a whole, its ties to
# ground and to the rest, as the difference of the entries of the strong
# ties. The pivot of a node in the `L D L'` factorization of the matrix is
# what the node keeps with the nodes before it floating and those after it
# held, and its ratio to the node's diagonal entry is the part of the
# entries the rounding leaves of it. The nodes are eliminated in the order
# of their distance from ground, the nearest first, so the last node of a
# group is one of its farthest from ground and keeps what holds the whole
# group, whatever the names of the nodes: for a group tied to the rest
# more weakly than `r` times its own ties, no more than the part `r`. Each
# use states the part it needs: a single solve its rounding (`eps` per
# node), a recurrence over many steps half the digits (`STAGERESOLUTION`).

"""
    keptparts(A::SparseMatrixCSC)

The part of its diagonal entry each row of the symmetric positive
semidefinite matrix `A` keeps as its pivot in the `L D L'` factorization,
zero or less for one the matrix does not resolve at all, in the order of
the rows. A row without a diagonal entry keeps one. The rows are
eliminated in the order of their distance in the graph of `A` from the
rows whose sum exceeds their rounding, those tied to ground, the nearest
first, and within a distance in the fill reducing order.
"""
function keptparts(A::SparseMatrixCSC)
    n = size(A, 1)
    parts = ones(n)
    d = Vector(diag(A))
    keep = findall(!iszero, d)
    isempty(keep) && return parts
    B = length(keep) == n ? A : A[keep, keep]
    F = ldlt(Symmetric(B); check = false)
    level = groundlevels(B)
    if any(>(0), level)
        # sortperm is stable: the fill reducing order within a distance
        F = ldlt(Symmetric(B); perm = F.p[sortperm(level[F.p])], check = false)
    end
    pivots = diag(F)
    for (k, i) in enumerate(F.p)
        parts[keep[i]] = pivots[k]/d[keep[i]]
    end
    return parts
end

# the distance in the graph of the symmetric `B` of each row from the rows
# whose sum exceeds its rounding, zero for a row no such row reaches
function groundlevels(B::SparseMatrixCSC)
    n = size(B, 1)
    level = fill(-1, n)
    queue = Int[]
    rows, vals = rowvals(B), nonzeros(B)
    for j in 1:n
        total, scale = 0.0, 0.0
        for q in nzrange(B, j)
            total += real(vals[q])
            scale += abs(vals[q])
        end
        isnumericallyzero(total, scale, length(nzrange(B, j))) && continue
        level[j] = 0
        push!(queue, j)
    end
    head = 1
    while head <= length(queue)
        j = queue[head]
        head += 1
        for q in nzrange(B, j)
            i = rows[q]
            level[i] < 0 || continue
            level[i] = level[j] + 1
            push!(queue, i)
        end
    end
    return max.(level, 0)
end

"""
    tuple2edge(tuplevector::Vector{Tuple{Int, Int}})

Convert a vector of `(src, dst)` tuples to a vector of `Graphs` edges.

# Examples
```jldoctest
julia> JosephsonCircuits.tuple2edge([(1,2),(3,4)])
2-element Vector{Graphs.SimpleGraphs.SimpleEdge{Int64}}:
 Edge 1 => 2
 Edge 3 => 4
```
"""
function tuple2edge(tuplevector::Vector{Tuple{Int, Int}})
    edgevector = Vector{Graphs.SimpleGraphs.SimpleEdge{Int}}(undef, 0)

    for i in 1:length(tuplevector)
        push!(edgevector,Graphs.Edge(tuplevector[i][1],tuplevector[i][2]))
    end
    return edgevector
end

"""
    extractbranches(componenttypes::Vector{Symbol},nodeindexarray::Matrix{Int})

The `(node1, node2)` branches of the components which define the circuit
graph: inductors (`:L`), Josephson junctions (`:Lj`), current sources
(`:I`) and ports (`:P`). Capacitors, resistors and mutual inductors do
not create branches.

Components sharing a branch produce duplicate tuples, which
[`circuittopology`](@ref) merges into one branch.

# Examples
```jldoctest
julia> JosephsonCircuits.extractbranches([:P,:I,:R,:C,:Lj,:C],[2 2 2 2 3 3; 1 1 1 3 1 1])
3-element Vector{Tuple{Int64, Int64}}:
 (2, 1)
 (2, 1)
 (3, 1)
```
"""
function extractbranches(componenttypes::Vector{Symbol},nodeindexarray::Matrix{Int})

    if  length(componenttypes) != size(nodeindexarray,2)
        throw(DimensionMismatch(lazy"componenttypes must have the same length as the number of node indices"))
    end

    if size(nodeindexarray,1) != 2
        throw(DimensionMismatch(lazy"the length of the first axis must be 2"))
    end

    branchvector = Tuple{Int,Int}[]
    for i in eachindex(componenttypes)
        if componenttypes[i] in (:Lj, :L, :I, :P)
            push!(branchvector,(nodeindexarray[1,i],nodeindexarray[2,i]))
        end
    end

    return branchvector
end
