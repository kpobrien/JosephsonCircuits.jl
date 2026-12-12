"""
    FrequencyDependentTerms

The stamps of the frequency dependent components of a circuit on its
capacitance, conductance and inverse inductance matrices, at one mode:
for each, the matrix (`kind`, 1 the capacitance, 2 the conductance, 3 the
inverse inductance), the row and column of its entry in the one mode
matrix, the sign of the stamp, and the index of its function among
`providers`. The matrices hold the circuit without these components; a
term adds at its entry of every mode, of frequency `w`, the sign times the
value of its function at `abs(w)`, the capacitance, or its inverse, the
conductance of a resistance or the inverse of an inductance, conjugated
where `w` is negative, as any value of those matrices is.
"""
struct FrequencyDependentTerms
    providers::Vector{Any}
    kind::Vector{Int8}
    row::Vector{Int}
    col::Vector{Int}
    sign::Vector{Int8}
    provider::Vector{Int}
end

# the kinds of `FrequencyDependentTerms`, and whether a term of a kind
# inverts its value
const TERM_CAPACITANCE = Int8(1)
const TERM_CONDUCTANCE = Int8(2)
const TERM_INVINDUCTANCE = Int8(3)
terminverts(kind::Integer) = kind != TERM_CAPACITANCE

# the value a term adds from the value `v` of its function at a mode, before
# the conjugation of a negative mode frequency
@inline termvalue(kind::Integer, sign::Integer, v) =
    terminverts(kind) ? sign/v : sign*v

"""
    CircuitMatrices(Cnm::SparseMatrixCSC, Gnm::SparseMatrixCSC, Lb::SparseVector,
        Ljb::SparseVector, Ljbm::SparseVector, Lc::SparseMatrixCSC,
        coupledbranches::Vector{Int}, invLnm::SparseMatrixCSC,
        Rbnm::SparseMatrixCSC{Int, Int},
        portindices::Vector{Int}, portnumbers::Vector{Int},
        portimpedances::Vector, portenvironmentindices::Vector{Int}, Lmean,
        vvn)

The matrices of a compiled circuit at a given mode count: the capacitance,
conductance and inverse inductance matrices in the node basis, the
inductance vectors in the branch basis, the inductance matrix of the
mutually coupled inductors, the incidence matrix, the port data, and the
resolved component values. Built
by [`numericmatrices`](@ref) and [`symbolicmatrices`](@ref).

# Fields
- `Cnm`: the capacitance matrix in the node basis with each
    element duplicated along the diagonal Nmodes times.
- `Gnm`: the conductance matrix in the node basis with each
    element duplicated along the diagonal Nmodes times.
- `Lb`: vector of branch linear inductances, the inductors of a branch
    combined in parallel as if none were coupled.
- `Ljb`: vector of branch Josephson junction inductances.
- `Ljbm`: vector of branch Josephson junction inductances with
    each element duplicated Nmodes times.
- `Lc`: the inductance matrix of the mutually coupled inductors, a row for
    each inductor a coupling names: its inductance on the diagonal and its
    mutual inductances off it, in the orientation of the branches.
- `coupledbranches`: the branch each coupled inductor is on, in the order
    of the rows of `Lc`. A branch appears once for each coupled inductor
    on it.
- `invLnm`: the inverse inductance matrix in the node basis, with each
    element duplicated along the diagonal Nmodes times. It holds every
    inductor apart from the mutually coupled ones, which the solvers
    represent with auxiliary current variables (see circuit/mna.jl); an
    inductor between the nodes of a coupled one is held here.
- `Rbnm::SparseMatrixCSC{Int, Int}`: incidence matrix to convert between the
    node and branch bases.
- `portindices::Vector{Int}`: vector of indices at which ports occur.
- `portnumbers::Vector{Int}`: vector of port numbers.
- `portimpedances::Vector`: the reference impedance of each port, ordered by
    port number. This is what the waves are normalized to, and it is defined
    for every port whether or not the port owns an environment.
- `portenvironmentindices::Vector{Int}`: vector of indices at which the port
    owned environments occur, ordered by port number, with zero for a port
    which owns none.
- `Lmean`: the mean of the linear and Josephson inductances, zero when the
    circuit has none; the solvers replace it by the solver scale of
    [`calcsolverscale`](@ref) under the same name.
- `vvn`: the vector of component values with the definitions substituted.
- `frequencydependent`: the [`FrequencyDependentTerms`](@ref) of the
    components whose values depend on the frequency, which the matrices
    hold open, a zero capacitance or an infinite resistance or inductance,
    so that `Lb` holds the inductance of a branch's other inductors and an
    infinite one on a branch without any; or `nothing`.
"""
struct CircuitMatrices{TC,TG,TLb,TLj,TLjm,TM,TiL,TLmean}
    Cnm::TC
    Gnm::TG
    Lb::TLb
    Ljb::TLj
    Ljbm::TLjm
    Lc::TM
    coupledbranches::Vector{Int}
    invLnm::TiL
    Rbnm::SparseMatrixCSC{Int, Int}
    portindices::Vector{Int}
    portnumbers::Vector{Int}
    portimpedances::Vector
    portenvironmentindices::Vector{Int}
    Lmean::TLmean
    vvn::Vector{Any}
    frequencydependent::Union{Nothing,FrequencyDependentTerms}
end

# the flat value table is stored as `Vector{Any}` whatever it was built as,
# so that the matrices of a circuit have one type per element type of the
# assembled groups rather than one per way the table was typed
function CircuitMatrices(Cnm, Gnm, Lb, Ljb, Ljbm, Lc,
        coupledbranches::Vector{Int}, invLnm,
        Rbnm::SparseMatrixCSC{Int,Int}, portindices::Vector{Int},
        portnumbers::Vector{Int}, portimpedances::Vector,
        portenvironmentindices::Vector{Int}, Lmean, vvn::AbstractVector,
        frequencydependent = nothing)
    return CircuitMatrices(Cnm, Gnm, Lb, Ljb, Ljbm, Lc, coupledbranches,
        invLnm, Rbnm, portindices, portnumbers, portimpedances, portenvironmentindices,
        Lmean, Vector{Any}(vvn), frequencydependent)
end

"""
    symbolicmatrices(circuit; Nmodes = 1)
    symbolicmatrices(psc::CompiledCircuit; Nmodes = 1)

The [`CircuitMatrices`](@ref) of a circuit with its component values left
symbolic, so that the capacitance and inverse inductance matrices can be
inspected as expressions. The mutually coupled inductors are
excluded from the inverse inductance matrix and represented by their
currents instead (see circuit/mna.jl), so no symbolic linear solve is
needed. The expressions are those of Symbolics, which is loaded for them
(`using Symbolics`): a value written as a name is the variable of that
name, and one written as a Symbolics value is itself.

See also  [`CircuitMatrices`](@ref), [`numericmatrices`](@ref),
[`assemblematrices`](@ref), [`orderedports`](@ref),
[`portreferenceimpedances`](@ref), and [`noiseindices`](@ref).

# Examples
```julia
julia> using Symbolics

julia> circuit = Circuit(
           [:p1 => Port(1; Z0 = :Rleft),
            :i1 => CurrentSource(:Ipump),
            :cc => Capacitor(:Cc),
            :jj => JosephsonJunction(:Lj),
            :cj => Capacitor(:Cj),
            :gnd => Ground()],
           [[(:p1, 1), (:i1, 1), (:cc, 1)],
            [(:cc, 2), (:jj, 1), (:cj, 1)],
            [(:p1, 2), (:i1, 2), (:jj, 2), (:cj, 2), (:gnd, 1)]]);

julia> m = symbolicmatrices(circuit);

julia> m.Cnm[1, 2], m.Cnm[2, 2]
(-Cc, Cc + Cj)

julia> m.Gnm[1, 1], m.Ljb[2]
(1 / Rleft, Lj)
```
"""
function symbolicmatrices(circuit::CompilableCircuit; Nmodes::Int = 1)
    psc = compile(circuit)
    values = Any[symbolicvalue(v) for v in psc.componentvalues]
    return numericmatrices(psc, values; Nmodes = Nmodes)
end

# A component value of `symbolicmatrices`: a name as the Symbolics
# variable of that name, which the extension makes, and any other value as
# it is written.
symbolicvalue(v) = v
function symbolicvalue(v::Union{Symbol,AbstractString})
    ext = Base.get_extension(@__MODULE__, :JosephsonCircuitsSymbolicsExt)
    isnothing(ext) && throw(ArgumentError(lazy"The circuit has a value written as the name $(v), which symbolicmatrices writes as a Symbolics variable: load Symbolics, `using Symbolics`."))
    return ext.variable(definitionname(v))
end

"""
    numericmatrices(circuit, circuitdefs; Nmodes = 1)
    numericmatrices(psc::CompiledCircuit, circuitdefs;
        Nmodes = 1)
    numericmatrices(psc::CompiledCircuit, vvn; Nmodes = 1)

The [`CircuitMatrices`](@ref) of a circuit with its component values
resolved to numbers with `circuitdefs`, at the mode count `Nmodes`, with
every matrix entry repeated `Nmodes` times along the diagonal. The third
form takes the already resolved values `vvn`, so that a second call at a
different mode count (the signal grid of [`hblinsolve`](@ref) after the
pump grid of [`hbnlsolve`](@ref)) does not resolve them again.

See also [`CircuitMatrices`](@ref), [`numericmatrices`](@ref),
[`assemblematrices`](@ref), [`orderedports`](@ref),
[`portreferenceimpedances`](@ref), and [`noiseindices`](@ref).

# Examples
```jldoctest
circuit = Circuit(
    [:p1 => Port(1; Z0 = :Rleft),
     :i1 => CurrentSource(:Ipump),
     :cc => Capacitor(:Cc),
     :jj => JosephsonJunction(:Lj),
     :cj => Capacitor(:Cj),
     :gnd => Ground()],
    [[(:p1, 1), (:i1, 1), (:cc, 1)],
     [(:cc, 2), (:jj, 1), (:cj, 1)],
     [(:p1, 2), (:i1, 2), (:jj, 2), (:cj, 2), (:gnd, 1)]])
circuitdefs = Dict(:Lj => 1000.0e-12, :Cc => 100.0e-15, :Cj => 1000.0e-15, :Rleft => 50.0, :Ipump => 1.0e-8)
JosephsonCircuits.testshow(stdout,numericmatrices(circuit,circuitdefs))

# output
JosephsonCircuits.CircuitMatrices(sparse([1, 2, 1, 2], [1, 1, 2, 2], [1.0e-13, -1.0e-13, -1.0e-13, 1.1e-12], 2, 2), sparse([1], [1], [0.02], 2, 2), sparsevec(Int64[], Float64[], 2), sparsevec([2], [1.0e-9], 2), sparsevec([2], [1.0e-9], 2), sparse(Int64[], Int64[], Float64[], 0, 0), Int64[], sparse(Int64[], Int64[], Float64[], 2, 2), sparse([1, 2], [1, 2], [1, 1], 2, 2), [1], [1], [50.0], [2], 1.0e-9, Any[50.0, 50.0, 1.0e-8, 1.0e-13, 1.0e-9, 1.0e-12], nothing)
```
```jldoctest
circuit = Circuit(
    [:p1 => Port(1; Z0 = :Rleft),
     :i1 => CurrentSource(:Ipump),
     :cc => Capacitor(:Cc),
     :jj => JosephsonJunction(:Lj),
     :cj => Capacitor(:Cj),
     :gnd => Ground()],
    [[(:p1, 1), (:i1, 1), (:cc, 1)],
     [(:cc, 2), (:jj, 1), (:cj, 1)],
     [(:p1, 2), (:i1, 2), (:jj, 2), (:cj, 2), (:gnd, 1)]])
circuitdefs = Dict(:Lj => 1000.0e-12, :Cc => 100.0e-15, :Cj => 1000.0e-15, :Rleft => 50.0, :Ipump => 1.0e-8)
psc = JosephsonCircuits.compile(circuit)
JosephsonCircuits.testshow(stdout,numericmatrices(psc, circuitdefs))

# output
JosephsonCircuits.CircuitMatrices(sparse([1, 2, 1, 2], [1, 1, 2, 2], [1.0e-13, -1.0e-13, -1.0e-13, 1.1e-12], 2, 2), sparse([1], [1], [0.02], 2, 2), sparsevec(Int64[], Float64[], 2), sparsevec([2], [1.0e-9], 2), sparsevec([2], [1.0e-9], 2), sparse(Int64[], Int64[], Float64[], 0, 0), Int64[], sparse(Int64[], Int64[], Float64[], 2, 2), sparse([1, 2], [1, 2], [1, 1], 2, 2), [1], [1], [50.0], [2], 1.0e-9, Any[50.0, 50.0, 1.0e-8, 1.0e-13, 1.0e-9, 1.0e-12], nothing)
```
"""
function numericmatrices(circuit::CompilableCircuit,
    circuitdefs::AbstractDict; Nmodes::Int = 1)
    return numericmatrices(compile(circuit), circuitdefs, Nmodes = Nmodes)
end

function numericmatrices(psc::CompiledCircuit,
    circuitdefs::AbstractDict; Nmodes::Int = 1)

    # convert as many values as we can to numerical values using definitions
    # from circuitdefs, in the one dictionary type the solvers take, so that
    # a dictionary of another type is accepted and compiles nothing new
    vvn = componentvaluestonumber(psc.componentvalues,
        definitiontable(circuitdefs))
    return numericmatrices(psc, vvn; Nmodes = Nmodes)
end

# the same, from already resolved component values, so a second call at a
# different mode count (the signal grid of hblinsolve after the pump grid
# of hbnlsolve) does not redo the symbolic value resolution.
function numericmatrices(psc::CompiledCircuit,
    vvn::AbstractVector; Nmodes::Int = 1)
    return assemblematrices(circuitmatrixplan(psc; Nmodes = Nmodes),
        bindvalues(psc, vvn))
end

"""
    calcjunctionrelations(componenttypes::Vector{Symbol},
        nodeindices::Matrix{Int}, junctioncprs::AbstractDict,
        edge2indexdict::Dict, Ljb::SparseVector)

The [`JunctionRelations`](@ref) of the junctions of a circuit, ordered by
the nonzero entries of the branch inductance vector `Ljb`, which is the
order every solver indexes its junction axis by. Returns `nothing` when
every junction is the sinusoidal Josephson one, which is the case the
solvers evaluate as plain `sin` and `cos`.

`junctioncprs` is keyed by the flat component index, as it is on a
[`CompiledCircuit`](@ref); a junction is placed by the branch its two
nodes make, the same way the assembly places its inductance. The phase of
a branch is that of its higher node against its lower (see
[`circuittopology`](@ref)), so a relation written from the lower node to
the higher is reversed onto its branch, `-f(-φ)`.
"""
function calcjunctionrelations(componenttypes::Vector{Symbol},
        nodeindices::Matrix{Int}, junctioncprs::AbstractDict,
        edge2indexdict::Dict, Ljb::SparseVector)
    isempty(junctioncprs) && return nothing
    # the relation of each branch which holds a junction, along the branch
    bycpr = Dict{Int,Any}()
    for (i, type) in enumerate(componenttypes)
        type === :Lj || continue
        n1, n2 = nodeindices[1,i], nodeindices[2,i]
        cpr = get(junctioncprs, i, nothing)
        bycpr[edge2indexdict[(n1, n2)]] =
            isnothing(cpr) || n1 > n2 ? cpr : reversedcpr(cpr)
    end
    return junctionrelations([get(bycpr, b, nothing) for b in Ljb.nzind])
end

# two inductances on one branch, in parallel; an infinite one, which a
# frequency dependent inductor holds (see `gather`), is an open circuit
combine_reciprocal_sum(x1,x2) =
    isopen(x2) ? x1 : isopen(x1) ? x2 : x1*x2/(x1+x2)
isopen(x::Number) = !checkissymbolic(x) && isinf(x)
isopen(x) = false

"""
    branchendpoints(Rbn::SparseMatrixCSC, Nbranches::Int)

The two nodes of every branch in the order the incidence matrix `Rbn`
oriented it, as `(from, to)`: branch `b` leaves `from[b]` and enters
`to[b]`. `Rbn` carries `-1` at a branch's source and `1` at its
destination, and has no column for the ground node, which is node 1, so a
branch with a terminal there keeps the initial value at that end.

One walk over the stored entries names the endpoints of every branch at
once, which is where the mutual couplings read theirs from.
"""
function branchendpoints(Rbn::SparseMatrixCSC, Nbranches::Int)
    from = fill(1, Nbranches)
    to = fill(1, Nbranches)
    rows = rowvals(Rbn)
    vals = nonzeros(Rbn)
    for j in axes(Rbn, 2)
        for p in nzrange(Rbn, j)
            if vals[p] < 0
                from[rows[p]] = j + 1
            else
                to[rows[p]] = j + 1
            end
        end
    end
    return from, to
end
