"""
    AllModePairs <: AbstractMatrix{Bool}

The mask of every pair of `n` modes, which holds the count alone. With a
sparse matrix of the rows each column retains, for the mode diagonal, it
is one of the selections [`couplingmask`](@ref) builds, which hold their
retained pairs and no more.
"""
struct AllModePairs <: AbstractMatrix{Bool}
    n::Int
end
Base.size(a::AllModePairs) = (a.n, a.n)
Base.@propagate_inbounds function Base.getindex(a::AllModePairs, i::Int, j::Int)
    @boundscheck checkbounds(a, i, j)
    return true
end
# the rows column `j` of a mask retains, in order, each read from what the
# mask stores
keptrows(a::AbstractMatrix{Bool}, j) = (i for i in axes(a, 1) if a[i, j])
keptrows(a::AllModePairs, j) = axes(a, 1)
keptrows(a::SparseMatrixCSC{Bool}, j) =
    (rowvals(a)[k] for k in nzrange(a, j) if nonzeros(a)[k])

# the mode diagonal of `n` modes, as a sparse matrix of its retained pairs
modediagonal(n::Integer) =
    SparseMatrixCSC(n, n, collect(1:n+1), collect(1:n), fill(true, n))

"""
    restrictmodecoupling(Amatrixindices::AbstractMatrix, keep::AbstractMatrix{Bool})

Return a mode coupling index matrix (`Amatrixindices` or
`Amatrixconjindices`, see [`hbmatindices`](@ref)) with the couplings not
selected by `keep` set to zero, in the storage of the selection
([`couplingmask`](@ref)): a sparse matrix on the pattern of the mode
diagonal, the matrix of every pair itself
([`denseindices`](@ref)) for [`AllModePairs`](@ref), and a new matrix for
any other mask. Only the retained entries of the index matrix are read.

This is the whole of the coarse frequency grid transformation. A zero entry of
these matrices already means "this coupling falls outside the retained grid and
is dropped", which [`planstructurerealjacobian`](@ref) honors when it builds
the sparsity structure (through [`activemoderows`](@ref)) and when it assembles
the values. Zeroing entries therefore produces a Jacobian assembly plan for the
mode restricted operator directly: the restricted Jacobian is *materialized*
with the restricted structure rather than assembled in full and masked
afterwards, so the saving is realized in the sparsity, the fill in, and the
factorization, not just in the arithmetic.

The frequency dependent linear terms `invLnm`, `Gnm` and `Cnm` (including the
modified nodal analysis augmentation and the gauge fixing equations) are mode
diagonal by construction, so they are unaffected by the restriction and are
kept exactly. All of the mode coupling of the Jacobian lives in these two index
matrices.
"""
function restrictmodecoupling(Amatrixindices::AbstractMatrix,
    keep::AbstractMatrix{Bool})
    size(Amatrixindices) == size(keep) || throw(DimensionMismatch(
        lazy"the index matrix is $(size(Amatrixindices)) but the mask is $(size(keep))."))
    return [keep[i, j] ? Amatrixindices[i, j] : zero(eltype(Amatrixindices))
        for i in axes(Amatrixindices, 1), j in axes(Amatrixindices, 2)]
end

function restrictmodecoupling(a::AbstractMatrix, keep::AllModePairs)
    size(a) == size(keep) || throw(DimensionMismatch(
        lazy"the index matrix is $(size(a)) but the mask is $(size(keep))."))
    return denseindices(a)
end

function restrictmodecoupling(a::AbstractMatrix, keep::SparseMatrixCSC{Bool})
    size(a) == size(keep) || throw(DimensionMismatch(
        lazy"the index matrix is $(size(a)) but the mask is $(size(keep))."))
    # both index matrices of a coupling set are held on the pattern of its
    # mask, sorted by row, so an index which is zero keeps its slot
    vals = similar(nonzeros(keep), eltype(a))
    for j in axes(keep, 2), k in nzrange(keep, j)
        vals[k] = nonzeros(keep)[k] ? a[rowvals(keep)[k], j] : 0
    end
    return SparseMatrixCSC(size(a)..., SparseArrays.getcolptr(keep), rowvals(keep),
        vals)
end

"""
    modeslotindex(layout::ModeLayout)

The vector, of length `layout.rdim`, giving the mode index of each slot of the
real representation.
"""
function modeslotindex(layout::ModeLayout)
    nmodes = layout.nmodes
    return Int[(Int(layout.inv[j]) - 1) % nmodes + 1 for j in 1:layout.rdim]
end

"""
    ClusterProbe

The state of a [`Clusters`](@ref) request: the block diagonal preconditioner
the probe solves with, the probe vector and its per mode norms, the probed
strength matrix `W`, the couplings taken so far and the current cluster
mask, the flag [`stalled!`](@ref) raises to remeasure, the number of
probes, and the bytes the factors of the last mask a probe grew would take
when the memory budget refused it, zero when none was refused. See
[`probecouplings!`](@ref) and [`spectralclusters`](@ref).
"""
mutable struct ClusterProbe
    const bd
    const r
    const slot
    const rnorm::Vector{Float64}
    const W::Matrix{Float64}
    const v
    const y
    const zz
    const w
    const pairs::Set{Tuple{Int,Int}}   # the couplings taken into clusters so far
    mask::Matrix{Bool}
    reprobe::Bool                      # set by `stalled!`
    probes::Int
    refusedbytes::Int                  # the last grown mask the budget refused
end

"""
    probevector(n::Integer; modulus = 1_000_003)

The probe vector of a [`Clusters`](@ref) request, of length `n`, fixed so
that the clusters are reproducible, without a random number dependency:
entry `i` is `2*(splitmix64(i) % modulus)/modulus - 1`, in `[-1, 1)`.
SplitMix64's output function is written out ([`splitmix64`](@ref)), so the
vector is the same on every Julia version, which `hash` is not.
"""
probevector(n::Integer; modulus::Integer = 1_000_003) =
    [2*(splitmix64(UInt64(i)) % modulus)/modulus - 1 for i in 1:n]

"""
    splitmix64(z::UInt64)

The output function of the SplitMix64 generator of Steele, Lea and Flood
(2014) on the state `z` advanced by one step, `0x9e3779b97f4a7c15`: the
first output of the generator seeded with `z`. The arithmetic wraps.
"""
function splitmix64(z::UInt64)
    z += 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30))*0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27))*0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

# the squared norm of `zz` on each mode, accumulated into `w` by slot: in
# order on the host, by atomic adds on a device
function modenorms!(w, zz, slot, backend)
    fill!(w, 0)
    if backend isa CPU
        @inbounds for i in eachindex(zz)
            w[slot[i]] += abs2(zz[i])
        end
    else
        launch(modenormkernel!(backend, 256), w, zz, slot; ndrange = length(zz))
        KernelAbstractions.synchronize(backend)
    end
    return w
end
@kernel function modenormkernel!(w, @Const(zz), @Const(slot))
    i = @index(Global)
    @inbounds Atomix.@atomic w[slot[i]] += abs2(zz[i])
end

"""
    probecouplings!(pr::ClusterProbe, sys::HBSystem, Nmodes::Integer)

Measure the block norms of the block Jacobi iteration matrix at the current
point, one Jacobian product and one block diagonal solve per mode: the
column `j` of `pr.W` holds, for every mode, the norm of what the block
diagonal solve of the product of the Jacobian with a random vector on mode
`j`'s slots leaves on that mode, relative to the input. This is the
coupling strength the cluster rule sorts by, and it includes the gain of
the receiving mode's block, which a coefficient of `cos(phi(t))` alone
does not: a large coefficient into a stiff mode's block moves little, and
a small one into a soft mode's block can move much.
"""
function probecouplings!(pr::ClusterProbe, sys::HBSystem, Nmodes::Integer)
    refactorize!(pr.bd)
    backend = sys.nonlineartermplan.backend
    for j in 1:Nmodes
        pr.v .= pr.r .* (pr.slot .== j) ./ pr.rnorm[j]
        jacobianvectorproduct!(pr.y, sys, pr.v)
        applypreconditioner!(pr.zz, pr.bd, pr.y)
        modenorms!(pr.w, pr.zz, pr.slot, backend)
        col = sqrt.(tohost(pr.w))
        col[j] = 0
        pr.W[:, j] .= col
    end
    pr.probes += 1
    return pr.W
end

"""
    spectralclusters(W::AbstractMatrix)

Cluster the modes by coupling strength: starting from every mode alone,
merge the two clusters of the strongest coupling not yet inside a cluster,
in decreasing strength `W[i,j] + W[j,i]`, until the spectral radius of the
strengths left between clusters is below one. Returns the cluster index of
every mode, bounds from above on the radius before and after
([`perronbound`](@ref)), and the couplings taken.

For a comparison matrix of exact block norms, a radius below one is where
the block Jacobi iteration on the omitted couplings would contract. The
strengths [`probecouplings!`](@ref) measures are not that, so the rule is a
measured heuristic, not a certificate: a strength is what one probe vector
leaves, a sample of a block's action that a direction the probe misses
escapes, and a merged cluster is factorized whole, its inverse able to
amplify the couplings left outside beyond what the single modes' strengths
measured. The residual checks of the Newton-Krylov solve and the probe
after a slow linear solve are its safeguards. The rule finds collective
chains that no pairwise threshold does: on a two tone line every single
coupling of the difference ladder is weak but the ladder as a whole is
not, and the rule closes it.

A merge only removes couplings from between the clusters, and the spectral
radius of a nonnegative matrix does not grow when its entries shrink, so
the first point of the merge sequence at which the bound is below one is
found by bisection over the sorted couplings.
"""
function spectralclusters(W::AbstractMatrix)
    N = size(W, 1)
    pairs = [(W[i, j] + W[j, i], i, j) for i in 1:N for j in i+1:N
        if W[i, j] > 0 || W[j, i] > 0]
    sort!(pairs; by = p -> -p[1])
    nzs = [(i, j) for i in 1:N for j in 1:N if i != j && W[i, j] > 0]
    # the cluster of every mode, named by a root, after the first `k` merges
    function clustersafter(k)
        parent = collect(1:N)
        function find(i)
            while parent[i] != i
                parent[i] = parent[parent[i]]
                i = parent[i]
            end
            return i
        end
        for m in 1:k
            a = find(pairs[m][2]); b = find(pairs[m][3])
            a != b && (parent[a] = b)
        end
        return [find(i) for i in 1:N]
    end
    radius(k) = perronbound(W, nzs, clustersafter(k))
    r0 = radius(0)
    k, r = 0, r0
    if r0 >= 1
        # with every coupling taken nothing is left between the clusters
        lo, hi = 0, length(pairs)
        r = radius(hi)
        while hi - lo > 1
            mid = (lo + hi) ÷ 2
            rmid = radius(mid)
            rmid < 1 ? ((hi, r) = (mid, rmid)) : (lo = mid)
        end
        k = hi
    end
    roots = clustersafter(k)
    names = unique(roots)::Vector{Int}
    ids = Dict{Int,Int}(zip(names, eachindex(names)))
    return [ids[x] for x in roots], r0, r, [(p[2], p[3]) for p in pairs[1:k]]
end

"""
    perronbound(W::AbstractMatrix, nzs, roots; rtol = 1e-6, maxiter = 1000)

An upper bound on the spectral radius of the couplings of the nonnegative
matrix `W` between clusters, `roots[i]` naming the cluster of mode `i`
and `nzs` listing the positions `(i, j)` at which `W` is positive.

For any positive vector `v` the Collatz-Wielandt ratios `(Wv)_i/v_i`
bracket the spectral radius of a nonnegative matrix, their largest from
above and their smallest from below, and along a power iteration the
bracket narrows. The iteration is that of `W + I`, whose vectors stay
positive and which converges where that of `W` alternates: on a pattern of
period two, a coupling strong one way and weak the other, the norm of
`W^k v` alternates between two values neither of which is the radius. It
stops once the largest ratio is below one, when the bracket has closed to
`rtol`, or when the largest ratio has stopped falling, and returns the
smallest largest ratio seen.
"""
function perronbound(W::AbstractMatrix, nzs, roots; rtol = 1e-6,
    maxiter::Integer = 1000)
    N = size(W, 1)
    out = [(i, j, Float64(W[i, j])) for (i, j) in nzs if roots[i] != roots[j]]
    isempty(out) && return 0.0
    v = ones(N)
    u = zeros(N)
    upper = Inf
    for _ in 1:maxiter
        fill!(u, 0.0)
        for (i, j, w) in out
            u[i] += w*v[j]
        end
        hi, lo = 0.0, Inf
        for i in 1:N
            q = u[i]/v[i]
            hi = max(hi, q)
            lo = min(lo, q)
        end
        fell = upper - hi
        upper = min(upper, hi)
        (upper < 1 || upper - lo <= rtol*upper || fell <= rtol*upper) && break
        v .+= u
        # held above zero, where an uncoupled mode's entry would go by
        # underflow and its ratio be no number
        v .= max.(v ./ maximum(v), floatmin(Float64))
    end
    return upper
end

"""
    PreconditionerPlan

The structural ingredients from which a [`ModeCouplingPreconditioner`](@ref)
rebuilds its pattern, its assembly plan and its values for a new coupling
set ([`buildcoupling`](@ref)) and sizes the factors a coupling set would
take ([`couplingsize`](@ref)): the Jacobian index matrices, the incidence
matrix, the counts, the mode layout, the mode offsets, the requested
precision and the nodes and promoted currents whose rows a structured
factorization exchanges ([`pairedcurrents`](@ref)). Everything with a value
in it is read from the system at the time of the rebuild, so a system rebound to new values is what a rebuild
sees. The preconditioner holds it in a field of abstract type; the two
parameters, the mode offsets (whose tuple length is the tone count) and
the precision, are what a rebuild dispatches on. The index matrices, held
as the maps they were handed in (a [`FourierPairMap`](@ref) reads an entry
when asked, without a matrix of every pair), are read where a coupling set
is selected from them ([`restrictmodecoupling`](@ref)), behind a call which
specializes on them.
"""
struct PreconditionerPlan{A,P<:Union{Nothing,Type{<:AbstractFloat}}}
    Amatrixindices::AbstractMatrix{Int}
    Amatrixconjindices::AbstractMatrix{Int}
    Rbnm::SparseMatrixCSC{Int,Int}
    Nmodes::Int
    Nbranches::Int
    Nfreq::Int
    layout::ModeLayout
    # `nothing`, or the harmonic offset of every mode pair
    Amatrixmodes::A
    # the floating point type of the factorization, `nothing` for the
    # system's own
    precision::P
    # the nodes and promoted currents whose rows a structured factorization
    # exchanges
    paired::Vector{Tuple{Int,Int}}
end

# the plan's precision parameter: the type of a requested precision (so a
# `Float32` is held as `Type{Float32}`, not as a `DataType`), or `Nothing`
planprecision(::Nothing) = Nothing
planprecision(::Type{T}) where {T<:AbstractFloat} = Type{T}

# the floating point type the iteration runs in: the working precision of
# the system, that of its point on the backend
iterationprecision(sys) = real(eltype(sys.xr))

# the floating point type of the factors: the requested precision, or the
# iteration's
factorprecision(precision::Union{Nothing,Type{<:AbstractFloat}}, sys) =
    isnothing(precision) ? iterationprecision(sys) : precision
factorprecision(plan::PreconditionerPlan, sys) =
    factorprecision(plan.precision, sys)

# the plan with its precision replaced by `T`: what a promotion of the
# factors to the iteration's precision rebuilds the matrix from
withprecision(plan::PreconditionerPlan, ::Type{T}) where {T<:AbstractFloat} =
    PreconditionerPlan{typeof(plan.Amatrixmodes), Type{T}}(
        plan.Amatrixindices, plan.Amatrixconjindices, plan.Rbnm, plan.Nmodes,
        plan.Nbranches, plan.Nfreq, plan.layout, plan.Amatrixmodes, T,
        plan.paired)

"""
    buildcoupling(plan::PreconditionerPlan, S::AbstractModeCoupling, sys,
        factorization)

The pattern `P`, the assembly plan and the values it writes for the
coupling set `S` of the system `sys`, factorized by `factorization`: the
triple a [`ModeCouplingPreconditioner`](@ref) holds, rebuilt when its
coupling set grows. On a device backend the Jacobian is built transposed,
because its stored order is then the row major order a device sparse
matrix and a device direct solver want; on a host the assembly writes
straight into the stored values of `P`.
"""
function buildcoupling(plan::PreconditionerPlan, S::AbstractModeCoupling,
        sys, factorization)
    (; Amatrixindices, Amatrixconjindices, Rbnm, Nmodes, Nbranches, Nfreq,
        layout, Amatrixmodes) = plan
    keep = couplingmask(S, Nmodes, Amatrixmodes)
    backend = sys.nonlineartermplan.backend
    Tv = factorprecision(plan, sys)
    return restrictedcoupling(Tv, sys, keep, Amatrixindices,
        Amatrixconjindices, Rbnm, Nmodes, Nbranches, Nfreq, layout, backend)
end

# The pattern, the assembly plan and the values of the coupling set of the
# mask `keep`, in precision `Tv`: specialized on the storage of the mask,
# whose restricted index matrices it builds, and not on the system or the
# index maps it reads them from.
Base.@nospecializeinfer function restrictedcoupling(::Type{Tv},
    @nospecialize(sys), keep::AbstractMatrix{Bool},
    @nospecialize(Amatrixindices::AbstractMatrix{Int}),
    @nospecialize(Amatrixconjindices::AbstractMatrix{Int}),
    Rbnm::SparseMatrixCSC, Nmodes::Int, Nbranches::Int, Nfreq::Int,
    layout::ModeLayout, backend) where {Tv}
    Ami = restrictmodecoupling(Amatrixindices, keep)
    Amc = restrictmodecoupling(Amatrixconjindices, keep)
    transposed = !(backend isa CPU)

    # the precision and the index maps are not inferred here: the plans are
    # built behind barriers, on their own types
    P = Base.invokelatest(realjacobianstructure, Ami, Amc, sys.Ljb, Rbnm, Nmodes,
        Nbranches, sys.invLnm, sys.Gnm, sys.Cnm, layout, Tv;
        transposed = transposed, backend = backend)

    # the junction structure of the restricted coupling, in the
    # preconditioner's precision; the linear term ingredients come from
    # the system, so the precomputed contribution is by construction the
    # one the assembly would have scattered
    junctions = junctionstructure(Tv, Ami, Amc, sys.Ljb, sys.Lscale, Rbnm,
        Nmodes, Nbranches, Nfreq, backend)
    dp = Base.invokelatest(planstructurerealjacobian, P, Tv, junctions, sys.invLnm, sys.Gnm,
        sys.Cnm, sys.wmodesm, sys.wmodes2m, layout, backend;
        transposed = transposed)
    # on a host the assembly writes into the matrix which is factorized; on
    # a device the values are allocated there, nothing crossing to it
    nzval = transposed ? backendzeros(backend, Tv, nnz(P)) :
        nonzeros(P)
    return P, dp, nzval
end

"""
    couplingsize(plan::PreconditionerPlan, S::AbstractModeCoupling, sys,
        factorization; budget = typemax(Int))

The memory the factors of the coupling set `S` would take, sized from the
selected factorization schedule, as `(bytes, ordering, exact)`: `bytes` from the
block predictor for block factors, and for a sparse factorization from the
fill of the ordering a KLU factorization of the host pattern takes
([`sparsefactorbytes`](@ref)), in the precision the factorization holds
its factors in ([`sparseheldprecision`](@ref)), with that fill reducing
ordering, which the factorization of the pattern can be handed rather
than choose again (`nothing` for block factors); and whether `bytes` is
the size or a bound from below. A coupling set carrying its own factorization is sized with
that one. This is what lets a coupling set be refused before it is built;
a preconditioner caches structural sizes ([`couplingsize!`](@ref)). Numerical
block matching is analyzed at the current point, since it can change fill.
Its estimate includes the structured factors, retained assembly and analysis,
scaling, pivots and one RHS; temporary matching inputs, residual work and
KLU recovery require additional space. A sparse
pattern is built only when the bound its mask gives
([`sparsefactorbound`](@ref)) is within `budget`; a set whose bound
exceeds it is refused with the bound, so that sizing a set too large for
the memory does not build its pattern, which takes more than its factors.
A grown coupling factorized by cuDSS on a device is sized by cuDSS's own
analysis instead (`preparecoupling`), since this fill undercounts cuDSS's
factors.
"""
function couplingsize(plan::PreconditionerPlan, S::AbstractModeCoupling,
        sys, factorization; budget::Integer = typemax(Int))
    (; Amatrixindices, Amatrixconjindices, Rbnm, Nmodes, Nbranches,
        layout, Amatrixmodes) = plan
    keep = couplingmask(S, Nmodes, Amatrixmodes)
    f = something(S.factorization, factorization)
    Tv = factorprecision(plan, sys)
    # the factors of the sparse factorization `g` of the pattern assembled
    # in `Tv`, in the precision `g` holds them in
    function sparsesize(mask, room, g)
        Tf = sparseheldprecision(g, Tv)
        bound = sparsefactorbound(Tf, mask, plan, sys)
        bound > room && return bound, nothing, false
        Ami = restrictmodecoupling(Amatrixindices, mask)
        Amc = restrictmodecoupling(Amatrixconjindices, mask)
        P = Base.invokelatest(realjacobianstructure, Ami, Amc, sys.Ljb, Rbnm, Nmodes,
            Nbranches, sys.invLnm, sys.Gnm, sys.Cnm, layout, Tv)
        ordering = fillordering(KLUFactorization(), P;
            blocksize = noderows(layout))
        return sparsefactorbytes(P, Tf, ordering), ordering, true
    end
    return sparsesize(keep, budget, f)
end

"""
    sparseheldprecision(factorization::AbstractFactorization, ::Type{Tv})

The floating point type the sparse `factorization` holds the factors of a
real matrix assembled in `Tv` in: double precision for a host
factorization, which KLU, UMFPACK and SPQR hold whatever they are handed
([`factorizationprecision`](@ref)), and for a [`CUDSSFactorization`](@ref)
its own precision, or `Tv` when it has none.
"""
sparseheldprecision(::AbstractFactorization, ::Type{Tv}) where {Tv} = Float64
sparseheldprecision(f::CUDSSFactorization, ::Type{Tv}) where {Tv} =
    something(factorizationprecision(f), Tv)

"""
    sparsefactorbound(::Type{T}, keep::AbstractMatrix{Bool},
        plan::PreconditionerPlan, sys)

A bound from below on the bytes of the sparse factors of the coupling mask
`keep` in precision `T`, from the mask and the junction incidence, with no
pattern built: the real Jacobian holds, for every ordered pair of nodes a
junction couples and every retained mode pair with a coupling, the real
block of that mode pair, and the factors hold at least the pattern and the
diagonal, each entry with its index, as [`sparsefactorbytes`](@ref) counts
them.
"""
function sparsefactorbound(::Type{T}, keep::AbstractMatrix{Bool},
    plan::PreconditionerPlan, sys) where {T}
    (; Amatrixindices, Amatrixconjindices, Rbnm, Nmodes, Nbranches,
        layout) = plan
    nodesandsigns = branchnodesandsigns(Rbnm, Nmodes, Nbranches)
    pairs = sum(length, jjnodeadjacency(sys.Ljb, nodesandsigns,
        layout.dim ÷ Nmodes); init = 0)
    block = retainedblocks(keep, Amatrixindices, Amatrixconjindices, layout)
    return (pairs*block + layout.rdim)*(sizeof(T) + sizeof(Int))
end

# the entries of the real blocks of the mode pairs `keep` retains with a
# coupling, read from the index maps the plan holds
function retainedblocks(keep::AbstractMatrix{Bool}, Amatrixindices,
    Amatrixconjindices, layout::ModeLayout)
    width(m) = Int(layout.ptr[m+1] - layout.ptr[m])
    block = 0
    for m2 in axes(keep, 2), m1 in keptrows(keep, m2)
        (!iszero(Amatrixindices[m1, m2]) ||
            !iszero(Amatrixconjindices[m1, m2])) || continue
        block += width(m1)*width(m2)
    end
    return block
end

"""
    ModeCouplingPreconditioner

A preconditioner for the matrix-free Newton-Krylov solve of the harmonic
balance system: the Jacobian materialized with its mode coupling restricted to
a coupling set ([`couplingmask`](@ref)) and reduced to the mode diagonal
everywhere else, then factorized.

The restriction is applied *while the Jacobian is materialized*, not afterwards:
the assembly plan is built from mode coupling index matrices whose dropped
couplings have been zeroed by [`restrictmodecoupling`](@ref), so the restricted
operator is assembled directly into its own, sparser, structure by the same
[`assemblerealjacobian!`](@ref) which assembles the full Jacobian, from the same
Fourier coefficients of `cos(phi(t))` and the same linear term matrices. No
submatrices are extracted, and the sparsity of the restricted structure is what
makes its sparse LU cheap.

The default is [`BlockDiagonal`](@ref), the mode block diagonal. Its
factorization is a batch of small independent per mode factorizations rather
than one large sparse factorization, which is what makes it scale. On a
strongly pumped device the block diagonal alone stalls, and
[`escalatepreconditioner!`](@ref) is the safety net.

# Fields
- `P`: the restricted Jacobian's sparsity structure. A `SparseMatrixCSC` on
    the host, and on a backend a [`DeviceSparsePattern`](@ref) of the
    transpose, which is the row major structure a device sparse matrix wants.
- `sys`: the [`HBSystem`](@ref) the Jacobian is assembled from.
- `cache`: the [`FactorizationCache`](@ref) holding the factorization of `P`.
- `factorization`: the [`AbstractFactorization`](@ref) of `P`. A block
    or structured factorization which meets a singular supernode, one its
    delay to the end of the order does not make regular, is replaced on a
    device by cuDSS, and on the host by the same in the iteration's
    precision, then with perturbed pivots (see [`refactorize!`](@ref)).
- `coupling`: the coupling set currently factorized, a
    [`BlockDiagonal`](@ref), [`FullJacobian`](@ref) or
    [`CouplingMask`](@ref); a [`Clusters`](@ref) request is held as the
    mask it has grown to so far.
- `escalations`: the number of times the coupling set has been grown.
- `promotions`, `perturbations`: the recoveries from a singular
    supernode ([`refactorize!`](@ref)): the promotions of reduced
    precision factors to the iteration's precision and the pivots
    perturbed, summed over the factorizations.
- `plan`: the [`PreconditionerPlan`](@ref), the structural ingredients
    from which [`buildcoupling`](@ref) rebuilds the pattern, the assembly
    plan and the values for a new coupling set, so the set can be grown
    after construction, among them the mode count and the harmonic offset
    of every mode pair; it carries the precision of the factors, and is
    replaced when they are promoted to the iteration's.
- `deviceplan`, `nzval`: the assembly plan and the values it writes, rebuilt
    on escalation; on a host `nzval` aliases the stored values of `P`.
- `clusterprobe`: the state of a [`Clusters`](@ref) request, `nothing`
    otherwise.
- `budget`: the memory the factors of a grown coupling set may take, by
    escalation, by the growth of a cluster mask, or by
    the recovery from a singular supernode, or `nothing` for the pump
    solve's budget at the time ([`pumpbudget`](@ref)), which reserves
    nothing for a growth of the Krylov basis; set by tests, not by a
    constructor keyword.
- `rT`, `xT`: a residual and a correction in the factors' precision, for
    factors held in another precision than the iteration's, allocated at
    their first application ([`applypreconditioner!`](@ref)); `nothing`
    until then.
- `stale`: whether the constant values of the assembly, the linear term
    and the junction coefficients, are those of an earlier system than
    `sys`: set by [`rebind!`](@ref) and cleared by the refresh at the next
    [`refactorize!`](@ref).
- `sizes`, `sizings`: cached structural sizes and the number of sizings
    ([`couplingsize!`](@ref)). Numerically matched sizes are not cached.
- `attempt`, `memoryfallback`: whether the coupling set is the full
    Jacobian an [`Automatic`](@ref) request attempts on a device and has
    not yet factorized, and whether the device ran out of memory, in such
    an attempt, after which the preconditioner took [`Clusters`](@ref)
    instead ([`updatepreconditioner!`](@ref)), or while a grown coupling
    set was built, analyzed or first factorized.
- `growthstopped`: whether a grown coupling set ran out of device
    memory, after which the preconditioner keeps the set it has: its
    clusters probe and grow no more, and it is not escalated
    ([`growcoupling!`](@ref)).
- `recovered`: whether the growth recovery acted on the factors in this
    solve ([`growthrecovery!`](@ref)), cleared at the next
    (`resetrecovery!`).
- `shift`: the shift the growth recovery put on the factors and which is
    still on, zero when none is: factors which replace them, as a
    promotion's do, take it on at their first factorization.
"""
mutable struct ModeCouplingPreconditioner <: AbstractPreconditioner
    # untyped, because on a backend `P` is a `DeviceSparsePattern` rather
    # than a host sparse matrix
    P
    # the system, replaced when it is rebound to new values; untyped, so
    # that the methods of the preconditioner are compiled once rather than
    # once per system: they reach the system through a dynamic call per
    # rebuild, beside the assembly and the factorization it starts
    sys
    const cache::FactorizationCache
    factorization::AbstractFactorization
    # the structural ingredients from which `buildcoupling` rebuilds
    # `(P, plan, nzval)` for a coupling set, so the set can be grown after
    # construction; replaced when the factors are promoted to the
    # iteration's precision, since it carries theirs
    plan::PreconditionerPlan
    # the coupling set currently factorized: a `BlockDiagonal`,
    # `FullJacobian` or `CouplingMask`
    coupling::AbstractModeCoupling
    escalations::Int
    # the recoveries from a singular pivot (`refactorize!`): promotions to
    # the iteration's precision and pivots perturbed
    promotions::Int
    perturbations::Int
    # the assembly plan and the values it writes, untyped because they are
    # rebuilt on escalation with a possibly different index type; on a host
    # `nzval` aliases the stored values of `P`
    deviceplan
    nzval
    # the state of a `Clusters` request, `nothing` otherwise; replaced by
    # the fallback from an automatic full Jacobian's attempt
    clusterprobe
    # the memory the factors of a grown coupling set may take; `nothing`
    # for the backend's memory budget at the time
    budget::Union{Nothing,Int}
    # scratch in the factors' precision, for the case where the factors are
    # held in a different one than the iteration; `nothing` when they agree,
    # which is every solve that does not ask for a mixed precision
    # preconditioner
    rT
    xT
    # whether the constant values of the assembly, the linear term and the
    # junction coefficients, are those of an earlier system than `sys`: set
    # by `rebind!`, cleared by the refresh at the next `refactorize!`
    stale::Bool
    # the size of every coupling set sized so far, by the pairs it retains
    # (`sizedset`), its factorization and the precision of its factors
    # (`couplingsize!`)
    const sizes::Dict{Tuple{Any,AbstractFactorization,DataType},
        Tuple{Int,Union{Nothing,FillOrdering},Bool}}
    sizings::Int
    # whether the coupling set is the full Jacobian an `Automatic` request
    # attempts on a device and has not yet factorized, and whether such an
    # attempt ran out of device memory and the preconditioner took
    # `Clusters` instead
    attempt::Bool
    # the precision the preconditioner was asked for, before a factorization
    # carrying its own overrode it, which the clusters of a fallback take
    const requested::Union{Nothing,Type{<:AbstractFloat}}
    memoryfallback::Bool
    # whether the growth recovery acted in this solve, once a solve, and the
    # shift it put on the factors while it is on
    recovered::Bool
    growthstopped::Bool
    shift::Float64
    # the fields in their order and of their types, unspecialized: the
    # constructor is compiled once, not once per system
    ModeCouplingPreconditioner(@nospecialize(fields...)) = new(fields...)
end

"""
    ModeCouplingPreconditioner(sys::HBSystem, Amatrixindices::AbstractMatrix,
        Amatrixconjindices::AbstractMatrix, Rbnm::SparseMatrixCSC, Nmodes::Integer,
        Nbranches::Integer, Nfreq::Integer, layout::ModeLayout;
        spec::AbstractModeCoupling = BlockDiagonal(), precision = nothing,
        Amatrixmodes = nothing, reserve = 0, fallback = nothing,
        paired = Tuple{Int,Int}[])

Build a [`ModeCouplingPreconditioner`](@ref) of the system `sys`, whose
junctions and linear terms its assembly reads, from the structure of its
Jacobian: the mode coupling index matrices, the incidence matrix, the
counts and the mode layout (the [`PreconditionerPlan`](@ref)). `spec` is the
member of the mode coupling family to build ([`BlockDiagonal`](@ref),
[`FullJacobian`](@ref), [`Clusters`](@ref), [`CouplingMask`](@ref), or
[`Automatic`](@ref), which is
resolved by [`resolveautomatic`](@ref) at construction to the member which
fits this problem and this backend's free memory), carrying the
factorization it is built with, the backend's default (KLU on the host,
cuDSS on a device) when it carries none. `precision` is the
floating point type of the factorization, `nothing` for that of the
system. `Amatrixmodes` is the harmonic offset of every mode pair, from
which [`Automatic`](@ref) counts the tones. `reserve` is the bytes the solve has
still to allocate, its Krylov basis at the width it is born with
([`krylovbasisbytes`](@ref)), which the factors an automatic choice
sizes leave free ([`automaticbudget`](@ref)). The full Jacobian an
automatic choice takes on a device is an attempt, which falls back once to
[`Clusters`](@ref) when the device runs out of memory while it is built
here or first factorized ([`updatepreconditioner!`](@ref)). On a device
the clusters factorize with cuDSS, and without CUDSS.jl loaded they, and
any coupling set which would factorize with cuDSS, throw an
`ArgumentError` naming the choices left; `fallback` is why an automatic
choice fell back to them, which the error states. `paired` names the
nodes and promoted currents whose rows a structured factorization
exchanges ([`pairedcurrents`](@ref)).
"""
function ModeCouplingPreconditioner(@nospecialize(sys), Amatrixindices::AbstractMatrix,
    Amatrixconjindices::AbstractMatrix, Rbnm::SparseMatrixCSC, Nmodes::Integer,
    Nbranches::Integer, Nfreq::Integer, layout::ModeLayout;
    spec::AbstractModeCoupling = BlockDiagonal(),
    precision::Union{Nothing,Type{<:AbstractFloat}} = nothing,
    Amatrixmodes = nothing, reserve::Integer = 0,
    fallback::Union{Nothing,AbstractString} = nothing,
    paired::Vector{Tuple{Int,Int}} = Tuple{Int,Int}[])

    # built once per solve, so the system, which only the calls below and
    # the rebuilds read, is not specialized on
    backend = sys.nonlineartermplan.backend
    requested = precision
    # an automatic choice which sized its coupling by building it hands
    # that over, built with its factorization laid out; on a device its
    # full Jacobian is an attempt, which falls back to the clusters once
    # when the device runs out of memory
    prepared = nothing
    attempt = false
    if spec isa Automatic
        # the structure, which the clusters a fallback takes are built from
        structure = PreconditionerPlan{typeof(Amatrixmodes),Nothing}(Amatrixindices,
            Amatrixconjindices, Rbnm, Int(Nmodes), Int(Nbranches),
            Int(Nfreq), layout, Amatrixmodes, nothing, paired)
        try
            spec, prepared = resolveautomatic(sys, structure, backend;
                budget = automaticbudget(backend, reserve))
        catch e
            # the sizing of a device's full Jacobian builds it
            (backend isa CPU || !isoutofmemory(e)) && rethrow()
            return clustersfallback(sys, structure, requested)
        end
        attempt = !(backend isa CPU) && spec isa FullJacobian
        spec isa Clusters && (fallback = AUTOMATICNOFIT)
    end
    factorization = something(spec.factorization,
        couplingfactorization(spec, backend))
    checkdevicecudss(backend, spec, factorization; fallback)
    isnothing(prepared) &&
        (factorization = factorizationlayout(factorization, layout; backend,
            preconditioner = true, paired))
    # `Clusters` starts from the block diagonal (an empty mask) and grows
    # it by probing; the probe solves with its own block diagonal, sparse
    # whatever the base factorization is
    clusterprobe = if spec isa Clusters
        bd = ModeCouplingPreconditioner(sys, Amatrixindices, Amatrixconjindices,
            Rbnm, Nmodes, Nbranches, Nfreq, layout;
            spec = BlockDiagonal(factorization), precision = precision)
        slot = modeslotindex(layout)
        n = layout.rdim
        rh = probevector(n)
        rnorm = zeros(Nmodes)
        for i in 1:n
            rnorm[slot[i]] += abs2(rh[i])
        end
        rnorm .= sqrt.(rnorm)
        dV = x -> tobackend(backend, x)
        ClusterProbe(bd, dV(rh), tobackend(backend, Int32.(slot)), rnorm,
            zeros(Nmodes, Nmodes), dV(zeros(n)), dV(zeros(n)), dV(zeros(n)),
            dV(zeros(Nmodes)), Set{Tuple{Int,Int}}(),
            Matrix{Bool}(I, Nmodes, Nmodes), false, 0, 0)
    else
        nothing
    end
    # what is factorized first, carrying the factorization it is built with
    spec isa CouplingMask && size(spec.mask) != (Nmodes, Nmodes) &&
        throw(DimensionMismatch(
            lazy"a coupling mask is $(size(spec.mask)) but there are $(Nmodes) modes."))
    coupling = if spec isa Clusters
        CouplingMask(clusterprobe.mask, factorization)
    else
        setfactorization(spec, factorization)
    end

    # a factorization carrying its own precision overrides the requested
    # one: the factors of a preconditioner need only make the Krylov solve
    # converge, and `applypreconditioner!` converts around them
    precision = something(factorizationprecision(factorization), precision,
        Some(nothing))

    # the structural ingredients of every rebuild; the values are read from
    # the system at the time
    plan = PreconditionerPlan{typeof(Amatrixmodes), planprecision(precision)}(
        Amatrixindices, Amatrixconjindices, Rbnm, Int(Nmodes), Int(Nbranches),
        Int(Nfreq), layout, Amatrixmodes, precision, paired)
    P, dp, nzval = if attempt
        try
            injectallocationfailure(:build)
            isnothing(prepared) ? buildcoupling(plan, coupling, sys, factorization) :
                prepared
        catch e
            isoutofmemory(e) || rethrow()
            return clustersfallback(sys, plan, requested)
        end
    elseif !isnothing(prepared)
        prepared
    else
        buildcoupling(plan, coupling, sys, factorization)
    end
    # the rows of every mode of a node are a block of the operator, whose
    # node graph the ordering takes; the fields are typed by the struct, so
    # the constructor is not inferred for each combination of the optional
    # parts this call could hand it
    return Base.inferencebarrier(ModeCouplingPreconditioner)(P, sys,
        FactorizationCache(; blocksize = noderows(layout)),
        factorization, plan, coupling, 0, 0, 0, dp, nzval,
        clusterprobe, nothing, nothing, nothing, false,
        Dict{Tuple{Any,AbstractFactorization,DataType},
            Tuple{Int,Union{Nothing,FillOrdering},Bool}}(), 0, attempt,
        requested, false, false, false, 0.0)::ModeCouplingPreconditioner
end

"""
    isoutofmemory(e)

Whether the error `e` is a device's allocation failure, the one an
attempt of [`Automatic`](@ref)'s full Jacobian on a device falls back to
[`Clusters`](@ref) from: `false` here, and `true` for CUDA.jl's
`OutOfGPUMemoryError` (defined by the CUDA extension). A host
allocation does not fail where its pages are touched beyond the memory
(the process is killed instead), so the host sizes its choice in advance.
"""
isoutofmemory(e) = false

"""
    reclaimmemory!(backend)

Give back to `backend` the memory an attempt which failed allocated, so
that the choice after it measures it as free: nothing on the host; on a
CUDA backend (the CUDA extension) a collection, which frees the arrays
the attempt dropped, and the return of CUDA.jl's pool to the device,
where cuDSS allocates outside the pool.
"""
reclaimmemory!(backend) = nothing

# the cache of `backend`'s memory pool returned to the device, the state
# of its libraries kept: nothing on the host; on a CUDA backend (the CUDA
# extension) a collection and the trim of the pool, which keep the task's
# library handles, so that the calls after it create none anew. What a
# grow takes before it sizes a cuDSS coupling (`growcoupling!`).
trimmemorypool!(backend) = nothing

# an allocation failure a test injects into the attempt of an automatic
# full Jacobian on a device or into the preparation of a grown coupling
# set: `(site, error)`, thrown once at `site`, `:build`, `:factorization`,
# `:grow` or `:sizing` (a cuDSS candidate's build and analysis), and then
# cleared; `nothing` otherwise
const injectedallocationfailure = Ref{Any}(nothing)
function injectallocationfailure(site::Symbol)
    injected = injectedallocationfailure[]
    (isnothing(injected) || first(injected) !== site) && return nothing
    injectedallocationfailure[] = nothing
    throw(last(injected))
end

# why an automatic request on a device falls back to the clusters
const AUTOMATICNOFIT = "the single precision structured factors of the full Jacobian do not fit the device's memory budget"
const OUTOFMEMORYFULLJACOBIAN = "the device ran out of memory while the single precision structured factors of the full Jacobian were built or first factorized"

# The clusters an automatic request takes on a device which ran out of
# memory while its full Jacobian was sized, built or first factorized, on
# the structure of `plan` in the precision `requested` first asked for:
# what the attempt allocated is given back before the clusters measure the
# memory
function clustersfallback(sys, plan::PreconditionerPlan, requested)
    reclaimmemory!(sys.nonlineartermplan.backend)
    pc = ModeCouplingPreconditioner(sys, plan.Amatrixindices,
        plan.Amatrixconjindices, plan.Rbnm, plan.Nmodes, plan.Nbranches,
        plan.Nfreq, plan.layout; spec = Clusters(), precision = requested,
        Amatrixmodes = plan.Amatrixmodes, fallback = OUTOFMEMORYFULLJACOBIAN,
        paired = plan.paired)
    pc.memoryfallback = true
    return pc
end

# The full Jacobian an automatic request attempted on a device, which ran
# out of memory at its first factorization, replaced by `Clusters`: its
# arrays and factors are given up before the clusters are built, from the
# same plan in the precision first asked for (`clustersfallback`)
function fallbacktoclusters!(pc::ModeCouplingPreconditioner)
    releasefactors!(pc.cache)
    pc.cache.ordering = nothing
    pc.cache.pattern = nothing
    pc.P = pc.deviceplan = pc.nzval = nothing
    c = clustersfallback(pc.sys, pc.plan, pc.requested)
    pc.P, pc.deviceplan, pc.nzval = c.P, c.deviceplan, c.nzval
    pc.factorization, pc.plan, pc.coupling = c.factorization, c.plan, c.coupling
    pc.clusterprobe = c.clusterprobe
    pc.rT = pc.xT = nothing
    empty!(pc.sizes)
    pc.attempt = false
    pc.memoryfallback = true
    return pc
end

couplingsizeisstructural(::AbstractFactorization) = true

# what identifies the pairs a coupling set retains on the modes of one
# preconditioner: its kind, or the mask
sizedset(S::AbstractModeCoupling) = typeof(S)
sizedset(S::CouplingMask) = S.mask

"""
    couplingsize!(pc::ModeCouplingPreconditioner, S::AbstractModeCoupling,
        factorization, plan; budget)

The bytes and ordering of [`couplingsize`](@ref) for the coupling set `S`
factorized by `factorization` from the matrix `plan` assembles. Sizes that
only depend on structure are kept by the pairs the set retains (its kind
or the mask), factorization and precision, and
compared with the budget of the moment. A bound kept from
a refusal is replaced by the size when a larger `budget` asks for it.
Numerical block matching can change fill at a new point or after a
[`rebind!`](@ref), so its size is recomputed from the selected schedule.
On a device no ordering is kept or returned (`nothing`): its sparse
factorization chooses its own, and only a host pattern is handed one.
"""
function couplingsize!(pc::ModeCouplingPreconditioner,
    S::AbstractModeCoupling, factorization, plan::PreconditionerPlan;
    budget::Integer)
    chosen = something(S.factorization, factorization)
    if !couplingsizeisstructural(chosen)
        bytes, ordering, _ = couplingsize(plan, S, pc.sys, chosen; budget)
        pc.sizings += 1
        return bytes, ordering
    end
    set = sizedset(S)
    key = (set, chosen, factorprecision(plan, pc.sys))
    known = get(pc.sizes, key, nothing)
    if !isnothing(known)
        bytes, ordering, exact = known
        (exact || bytes > budget) && return bytes, ordering
    end
    bytes, ordering, exact = couplingsize(plan, S, pc.sys, factorization;
        budget)
    # a mask kept as the key is a copy: a coupling set's mask is the
    # caller's array; the ordering is kept only for the host's sparse
    # pattern, which is handed it (`seedordering!`), a device's
    # factorization choosing its own
    kept = pc.sys.nonlineartermplan.backend isa CPU ? ordering : nothing
    pc.sizes[(set isa AbstractMatrix ? copy(set) : set, key[2], key[3])] =
        (bytes, kept, exact)
    pc.sizings += 1
    return bytes, kept
end

# the backend's default sparse factorization: KLU on the host, cuDSS on a
# device, where a host factorization could not be applied to the device
# vectors of the Krylov iteration
defaultfactorization(backend) = backend isa CPU ? KLUFactorization() :
    CUDSSFactorization()

# the sparse factorization the full set of a preconditioner whose
# structured factors perturb their pivots escalates to
# (`escalatepreconditioner!`): KLU on the host, and cuDSS on a device with
# its matching (`FALLBACKMATCHING`), which keeps the pivots of the zero
# diagonal rows that made a node block singular
fallbackfactorization(backend) = backend isa CPU ? KLUFactorization() :
    CUDSSFactorization(matching_alg = FALLBACKMATCHING)

# the factorization of a mode coupling set given without one: the
# backend's sparse factorization, except a device's block diagonal, which
# takes single precision structured factors, its pivots diagonal in their
# modes, on CUDA.jl alone
couplingfactorization(spec::AbstractModeCoupling, backend) =
    defaultfactorization(backend)
couplingfactorization(::BlockDiagonal, backend) = backend isa CPU ?
    KLUFactorization() : StructuredFactorization(precision = Float32)

# A device's sparse factorization is cuDSS's, which the CUDSS extension
# provides. Without it a coupling set `spec` which would factorize with
# cuDSS on a device, the clusters among them, is refused before it is
# built, with the choices that remain; the clusters an automatic request
# falls back to where the structured factors of the full Jacobian do not
# fit (`fallback`, why) are refused too rather than replaced by a host
# factorization, whose transfers every Krylov iteration would pay.
function checkdevicecudss(backend, spec, factorization; fallback = nothing)
    (backend isa CPU || !(factorization isa CUDSSFactorization) ||
        cudssloaded()) && return nothing
    name = nameof(typeof(spec))
    isnothing(fallback) && throw(ArgumentError(
        lazy"`$(name)` on a device factorizes with cuDSS (CUDSSFactorization), which needs CUDSS.jl, which is not loaded: load it (`using CUDSS`), or leave the preconditioner at its default, whose structured factors need CUDA.jl alone."))
    throw(ArgumentError(string(fallback,
        ", and the clusters it falls back to, `JosephsonCircuits.Clusters()`, factorize with cuDSS, which needs CUDSS.jl, which is not loaded. Load it (`using CUDSS`), solve a smaller problem (fewer nodes or harmonics) or on a device with more free memory, or solve on the host (`backend = CPU()`).")))
end

"""
    sizedcoupling(plan::PreconditionerPlan, S::AbstractModeCoupling, sys,
        factorization; budget)

The bytes the factors of the coupling set `S` factorized by
`factorization` take, and the coupling built for them, as
[`buildcoupling`](@ref) returns it, when sizing it builds it and it fits
in `budget`, `nothing` otherwise: a [`StructuredFactorization`](@ref)
sizes its factors from the analysis of the assembled blocks, which its
first factorization then keeps.
"""
function sizedcoupling end

"""
    resolveautomatic(sys, plan::PreconditionerPlan, backend;
        budget = automaticbudget(backend, 0))

The member of the mode coupling family an [`Automatic`](@ref) request
stands for on this problem, and the coupling built while sizing it
([`sizedcoupling`](@ref)), `nothing` when none was. On the host it is
[`FullJacobian`](@ref) with single precision
[`StructuredFactorization`](@ref) factors, on the host for one tone
without sizing them and otherwise when they fit in `budget`; a device
eliminates them in the nested dissection of the node graph. The budget
([`automaticbudget`](@ref)) is the pump solve's on the host and the free
memory itself on a device, whose full Jacobian is an attempt: when the
device runs out of memory while it is built or first factorized, the
preconditioner falls back once to [`Clusters`](@ref)
([`updatepreconditioner!`](@ref)). When the factors do not fit,
on either backend, it is [`Clusters`](@ref) with the backend's sparse
factorization, which on a device is cuDSS's: without CUDSS.jl loaded
([`cudssloaded`](@ref)) the clusters, of this choice or of either
fallback, throw an `ArgumentError` naming what is left when they are
built, rather than take a host factorization whose transfers every Krylov
iteration would pay. The clusters start as
the mode block diagonal and grow where the measured coupling asks for it,
within the pump solve's budget at the time ([`pumpbudget`](@ref)). The
choice looks
at the backend, the tones and the memory alone, not at the kind of
circuit. `plan` gives the structure of the Jacobian (its precision is not
read).

One tone on the host takes the full Jacobian without sizing its factors
first: they grow with the square of the mode count, which one tone keeps
low, and a problem too large for them wants `preconditioner =
BlockDiagonal()`. Single precision structured factors are a
preconditioner rather than an exact solve, which seldom costs a Krylov
iteration, and a linear solve they fail escalates them to double
precision. A singular pivot, which a near cancellation rounded in single
precision or the promoted current of a flux line's coupled inductor makes,
has its block delayed to the end of the order, and one which that does
not make regular has the factors factorized again in double precision,
within the budget, then perturbed ([`refactorize!`](@ref)).
`FullJacobian(StructuredFactorization(precision = Float64))` gives an
exact step on either backend. The exact step is no more robust from a cold start
than an inexact one; a cold start no line search reaches is the
continuation problem [`Staged`](@ref) exists for.
"""
function resolveautomatic(sys, plan::PreconditionerPlan, backend;
    budget::Integer = automaticbudget(backend, 0))
    (; Rbnm, Nmodes, Nbranches, layout, Amatrixmodes) = plan
    ntones = isnothing(Amatrixmodes) ? 1 : length(first(Amatrixmodes))
    f = factorizationlayout(StructuredFactorization(precision = Float32),
        layout; backend, preconditioner = true, paired = plan.paired)
    backend isa CPU && ntones == 1 && return FullJacobian(f), nothing
    bytes, prepared = sizedcoupling(plan, FullJacobian(f), sys, f; budget)
    bytes <= budget && return FullJacobian(f), prepared
    return Clusters(), nothing
end

"""
    couplingmask(S::AbstractModeCoupling, Nmodes::Integer, Amatrixmodes)

The `Nmodes` x `Nmodes` mask of the mode couplings the set `S` retains, in
a storage of the retained pairs alone: a sparse matrix for the mode
diagonal and [`AllModePairs`](@ref) for every pair. A [`CouplingMask`](@ref)
gives its own matrix.
"""
couplingmask(::BlockDiagonal, Nmodes::Integer, Amatrixmodes) =
    modediagonal(Nmodes)
couplingmask(::FullJacobian, Nmodes::Integer, Amatrixmodes) =
    AllModePairs(Nmodes)
couplingmask(S::CouplingMask, Nmodes::Integer, Amatrixmodes) = S.mask

"""
    escalatepreconditioner!(pc::ModeCouplingPreconditioner)

Grow the coupling set to every mode, the full Jacobian, and rebuild,
returning `true` if it grew. Returns `false` when
the set is already full, and when the factors of the grown set are
predicted ([`couplingsize!`](@ref)) to exceed `pc.budget`, unless set
the pump solve's budget at the time ([`pumpbudget`](@ref)), of the free
memory with the Krylov basis the solve holds out of it already and no
reserve for its growth, in which case nothing is built: the driver records the refusal and carries on with the set it
has rather than let a rescue exhaust the machine, and ends the solve as
stagnated when its linear solves keep stagnating ([`nlsolvekrylov!`](@ref)).
A block diagonal asked for explicitly grows to the full Jacobian or not at
all, never to [`Clusters`](@ref), which grow their own mask.

This is the safety net of the block diagonal. A block diagonal preconditioner
is cheap, but on a strongly pumped device it leaves the preconditioned operator
nearly singular in a few directions, which stalls GMRES: the residual
polynomial is pinned at `p(0) = 1` and so cannot be made small near the origin.

Escalation goes straight to the full Jacobian rather than growing the set
gradually, because there is no reliable way to know in advance *which*
modes carry those directions. Criteria based on the linear response of the circuit,
on the mode frequencies, and on the mode diagonal blocks were each measured and
none generalized across devices: the deficiency is a specific direction inside
a mode's subspace rather than a property of the mode, and any per mode score
averages it away. The full set is exact, so the method is never less robust
than a direct solve, only faster when the block diagonal suffices.

The full set held in less precision than the iteration, a
[`CUDSSFactorization`](@ref) or [`StructuredFactorization`](@ref) with a
`precision`, is
not exact either: its factors approximate the Jacobian to their own
precision and can be too poor to converge the Krylov solve. Its
escalation is the same coupling set in the iteration's precision, the
factorization and the plan the matrix is assembled from promoted by
[`withprecision`](@ref); a reduced precision factorization of a smaller
set grows the set first and escalates its precision once the set is
full. Nor is the full set in the iteration's precision whose structured
factors perturb their pivots ([`perturbedpivots`](@ref)), the last
recovery from a singular pivot ([`refactorize!`](@ref)): no order of
its node blocks avoided the pivot, and its escalation is the full set
factorized by the backend's sparse factorization, KLU on the host and
cuDSS on a device with its matching ([`FALLBACKMATCHING`](@ref)), which
pivots across the nodes.
"""
function escalatepreconditioner!(pc::ModeCouplingPreconditioner)
    (pc.growthstopped || isexactpreconditioner(pc)) && return false
    # the growth is handed over through `invokelatest`, a barrier inference
    # does not cross: it rebuilds the preconditioner from its untyped system,
    # which the iteration would otherwise infer, every factorization's
    # sizing and building included, at its first call for each vector type
    grew = if isfullcoupling(pc) && reducedprecision(pc)
        # the full set held in less precision than the iteration: the
        # factorization, the plan the matrix is assembled from and the
        # coupling set which carries the factorization are all promoted
        T = iterationprecision(pc.sys)
        f = withprecision(pc.factorization, T)
        Base.invokelatest(growcoupling!, pc, setfactorization(pc.coupling, f), f;
            plan = withprecision(pc.plan, T))
    elseif isfullcoupling(pc)
        # the full set whose factors perturb their pivots: the backend's
        # sparse factorization, which pivots across the nodes, where it is
        # loaded
        backend = pc.sys.nonlineartermplan.backend
        f = fallbackfactorization(backend)
        f isa CUDSSFactorization && !cudssloaded() && return false
        Base.invokelatest(growcoupling!, pc, FullJacobian(f), f)
    else
        # every coupling set jumps straight to the full Jacobian, since
        # nothing identifies which modes carried the deficiency
        Base.invokelatest(growcoupling!, pc, FullJacobian(pc.factorization))
    end::Bool
    grew && (pc.escalations += 1)
    return grew
end

# the memory the factors a preconditioner grows into may take: its
# `budget`, or the pump solve's budget at the time, whose Krylov basis is
# held then and so out of the free memory
escalationbudget(pc::ModeCouplingPreconditioner) =
    something(pc.budget, pumpbudget(pc.sys.nonlineartermplan.backend, 0))

# Rebuild the preconditioner for the coupling set `S` factorized by
# `factorization`, its matrix assembled from `plan`: the pattern, the
# assembly plan and the values it writes, from the plan and the system; the
# cached factorization, of the previous structure, is released
# (`releasefactors!`), and so are the device arrays of the coupling it
# replaces (`releasecoupling!`). A coupling `prepared` with its
# factorization (`preparecoupling`) installs that factorization. The
# factors given up are read and the new structure is built before any of
# it is installed, so an error in either leaves the preconditioner as it
# was.
function setcoupling!(pc::ModeCouplingPreconditioner, S::AbstractModeCoupling,
    factorization::AbstractFactorization = pc.factorization;
    plan::PreconditionerPlan = pc.plan, prepared = nothing)
    checksolves(pc.cache.factorization)
    P, deviceplan, nzval = isnothing(prepared) ?
        buildcoupling(plan, S, pc.sys, factorization) : prepared
    replaced = (pc.P, pc.deviceplan, pc.nzval)
    pc.plan, pc.factorization, pc.coupling = plan, factorization, S
    pc.P, pc.deviceplan, pc.nzval = P, deviceplan, nzval
    # a cluster probe's block diagonal is kept, for the probes to come
    releasefactors!(pc.cache)
    # a coupling prepared with its factorization hands it over
    prepared isa Tuple && length(prepared) == 4 &&
        (pc.cache.factorization = prepared[4])
    releasecoupling!(pc.sys.nonlineartermplan.backend, replaced)
    # built from the system it holds
    pc.stale = false
    return pc
end

# The device arrays of a coupling's pattern, assembly plan and values,
# `(P, deviceplan, nzval)`, given back to the memory pool at once rather
# than when the collector finds them, so that the budget of the next
# growth sees the memory as free (`freememory`); the coupling is not used
# again. The host's arrays are left to the collector. Arrays two parts
# share, the plan's structure and the pattern's, are freed once, a second
# free being a no-op.
releasecoupling!(::CPU, coupling) = nothing
releasecoupling!(backend, coupling) = foreacharray(releasearray!, coupling)
foreacharray(f, p::DeviceSparsePattern) = foreacharray(f, (p.colptr, p.rowval))
foreacharray(f, p::StructureRealJacobianPlan) = foreacharray(f,
    (p.colptr, p.rowval, p.lin, p.linear, p.junctions, p.linv, p.lptr))
foreacharray(f, g::LinearTermGather) =
    foreacharray(f, (g.pos, g.row, g.col, g.part, g.inputs))
# the device arrays of a junction structure; its host copies stay
foreacharray(f, js::JunctionStructure) = foreacharray(f,
    (js.pairptr, js.pairrow, js.pairjunc, js.paircoef, js.lmolj, js.ami,
        js.amc))

# A cached factorization given back at once and dropped, the next update
# factorizing afresh: a preconditioner's where its coupling set changes,
# and, with that of the block diagonal its cluster probe solves with, at
# the end of a solve no reuse holds it for and where a reuse drops it or
# is itself done with. cuDSS allocates its factors outside CUDA.jl's memory
# pool, so until the collector finds them they take device memory which
# neither the pool's allocations nor the memory budgets see as free
# (`freememory`). What a solve makes for itself, a preconditioner or a
# direct method's cache which no reuse holds and a staged walk's reuses,
# it gives back in a `finally`, however it ends; a caller's reuse
# (`hbcache`, a `reuse` passed in) keeps its factors for its next solve,
# until `reset!` or the collector.
function releasefactors!(cache::FactorizationCache)
    # through `invokelatest`, as `checksolves`: the factorization is held
    # untyped, and the CUDSS extension adds a method
    Base.invokelatest(_cudss_release!, cache.factorization)
    cache.factorization = nothing
    return cache
end
function releasefactors!(pc::ModeCouplingPreconditioner)
    releasefactors!(pc.cache)
    isnothing(pc.clusterprobe) || releasefactors!(pc.clusterprobe.bd)
    return pc
end

# Size a candidate and optionally prepare its assembly and analysis for
# installation, avoiding a second analysis after the budget accepts it.
function preparecoupling(pc::ModeCouplingPreconditioner,S::AbstractModeCoupling,
    factorization::AbstractFactorization,plan::PreconditionerPlan;budget::Integer)
    bytes, ordering = couplingsize!(pc,S,factorization,plan;budget)
    return bytes,ordering,nothing
end

# A candidate for cuDSS on a device, sized by cuDSS's own analysis rather
# than by the fill of a host ordering of its pattern, which undercounts
# cuDSS's factors: the coupling is built and assembled at the current
# point on the device, analyzed, and sized by cuDSS's estimate of its
# factorization's peak with the arrays the coupling and the factorization
# hold (`_cudss_bytes`). An accepted candidate is factorized here and
# handed over with its factorization, which the next update refactorizes;
# a refused one is given back at once, its analysis spent. Its size is
# kept by its pairs, as a structural size is (`couplingsize!`), so that a
# set refused once is not analyzed again at a budget it exceeds, and a
# set whose bound from its mask (`sparsefactorbound`) exceeds the budget
# is refused without being built. A candidate whose build or analysis runs
# out of device memory is refused too, its size bounded below by the
# budget; one which runs out in its first factorization, after its
# estimate fit, is the grow's error (`growcoupling!`). On the host cuDSS
# is sized as KLU is.
function preparecoupling(pc::ModeCouplingPreconditioner, S::AbstractModeCoupling,
    factorization::CUDSSFactorization, plan::PreconditionerPlan; budget::Integer)
    backend = pc.sys.nonlineartermplan.backend
    backend isa CPU && return invoke(preparecoupling,
        Tuple{ModeCouplingPreconditioner,AbstractModeCoupling,
            AbstractFactorization,PreconditionerPlan}, pc, S, factorization,
        plan; budget)
    set = sizedset(S)
    Tv = factorprecision(plan, pc.sys)
    key = (set, factorization, Tv)
    known = get(pc.sizes, key, nothing)
    !isnothing(known) && first(known) > budget &&
        return first(known), nothing, nothing
    keep = couplingmask(S, plan.Nmodes, plan.Amatrixmodes)
    bound = sparsefactorbound(sparseheldprecision(factorization, Tv), keep,
        plan, pc.sys)
    bound > budget && return bound, nothing, nothing
    pc.sizings += 1
    built = F = nothing
    sizing = true
    try
        injectallocationfailure(:sizing)
        built = buildcoupling(plan, S, pc.sys, factorization)
        P, deviceplan, nzval = built
        F = _cudss_analyze(couplingoperator(P, nzval, deviceplan,
            cosphimatrix(pc.sys)); factorization.kwargs...)
        bytes = _cudss_bytes(F) + couplingbytes(built)
        pc.sizes[(set isa AbstractMatrix ? copy(set) : set, factorization,
            Tv)] = (bytes, nothing, true)
        if bytes > budget
            _cudss_release!(F)
            releasecoupling!(backend, built)
            return bytes, nothing, nothing
        end
        sizing = false
        _cudss_firstfactorization!(F)
        return bytes, nothing, (P, deviceplan, nzval, F)
    catch e
        isnothing(F) || _cudss_release!(F)
        isnothing(built) || releasecoupling!(backend, built)
        (sizing && isoutofmemory(e)) || rethrow()
        # a candidate whose build or analysis runs out of the device's
        # memory takes more than its budget, which bounds it from below
        # from then on: refused as one which was sized
        reclaimmemory!(backend)
        pc.sizes[(set isa AbstractMatrix ? copy(set) : set, factorization,
            Tv)] = (budget + 1, nothing, false)
        return budget + 1, nothing, nothing
    end
end

# the bytes of the distinct arrays a built coupling holds on its backend
function couplingbytes(coupling)
    arrays = IdDict{Any,Nothing}()
    foreacharray(a -> (arrays[a] = nothing), coupling)
    return sum(sizeof, keys(arrays); init = 0)
end

"""
    growcoupling!(pc::ModeCouplingPreconditioner, S::AbstractModeCoupling,
        factorization = pc.factorization; plan = pc.plan)

Rebuild the preconditioner for the coupling set `S` factorized by
`factorization`, its matrix assembled from `plan`, when the factors are
predicted to fit the budget (`escalationbudget`), and return whether it
did: every change of the coupling set but a shrink keeps to the budget,
and one which would not fit leaves the preconditioner as it is. On a
device a cuDSS candidate is sized after CUDA.jl's memory pool has given
its cache back to the device: cuDSS allocates
outside the pool, so the cache, which [`freememory`](@ref) counts as
free, is memory cuDSS cannot take. The
ordering the prediction chose for a sparse pattern is handed to the
factorization of that pattern which follows. On a device the candidate is
built, and for cuDSS analyzed and factorized, before the set it replaces
is given up: when the device runs out of memory there
([`isoutofmemory`](@ref)), what the candidate allocated is given back
([`reclaimmemory!`](@ref)), the preconditioner keeps the set it has and
grows no more (`growthstopped`), and the solve records it
(`memoryfallback` in its [`IterationInfo`](@ref)) without a warning. An
error of any other kind is thrown.
"""
function growcoupling!(pc::ModeCouplingPreconditioner, S::AbstractModeCoupling,
    factorization::AbstractFactorization = pc.factorization;
    plan::PreconditionerPlan = pc.plan)
    backend = pc.sys.nonlineartermplan.backend
    chosen = something(S.factorization, factorization)
    factorization = chosen === pc.factorization && plan.layout === pc.plan.layout ?
        chosen : factorizationlayout(chosen, plan.layout; backend,
            preconditioner = true, paired = plan.paired)
    # cuDSS allocates outside CUDA.jl's memory pool, whose cache the free
    # memory counts (`freememory`) because the pool's own allocations take
    # it first: on a device the cache is given back before a cuDSS
    # candidate is sized, so that its budget is memory cuDSS can take
    factorization isa CUDSSFactorization && !(backend isa CPU) &&
        trimmemorypool!(backend)
    budget = escalationbudget(pc)
    bytes, ordering, prepared = try
        injectallocationfailure(:grow)
        b, o, p = preparecoupling(pc, S, factorization, plan; budget)
        # a candidate is built before the set it replaces is given up
        b <= budget && isnothing(p) && !(backend isa CPU) &&
            (p = buildcoupling(plan, S, pc.sys, factorization))
        (b, o, p)
    catch e
        isoutofmemory(e) || rethrow()
        reclaimmemory!(backend)
        pc.growthstopped = pc.memoryfallback = true
        @debug "the device ran out of memory while the coupling set $(S) was prepared; the preconditioner keeps $(pc.coupling) and grows no more"
        return false
    end
    if bytes > budget
        @debug "the coupling set $(S) is refused: its factors would take $(bytes) bytes of a budget of $(budget)"
        return false
    end
    setcoupling!(pc, S, factorization; plan, prepared)
    admitted!(pc.P, budget)
    if !isnothing(ordering) && pc.P isa SparseMatrixCSC &&
            length(ordering.perm) == size(pc.P, 2)
        seedordering!(pc.cache, pc.P, ordering)
    end
    return true
end

# the budget a coupling's factors were admitted in, which a coupling whose
# factorization can change its plan later holds it to
admitted!(P, budget::Integer) = P

# Whether the coupling set is the full one: the full Jacobian, or a mask
# with no zero.
function isfullcoupling(pc::ModeCouplingPreconditioner)
    S = pc.coupling
    S isa FullJacobian && return true
    S isa CouplingMask && all(S.mask) && return true
    return false
end

# the floating point type the factors are held in, the plan's, which
# assembles the matrix they factorize
factorprecision(pc::ModeCouplingPreconditioner) = factorprecision(pc.plan, pc.sys)

# whether the factors are held in less precision than the iteration, so
# that they approximate the matrix they factorize
reducedprecision(pc::ModeCouplingPreconditioner) =
    eps(factorprecision(pc)) > eps(iterationprecision(pc.sys))

# exact: the full coupling set, held in the iteration's precision by
# factors whose pivots are the matrix's (`exactpivots`)
isexactpreconditioner(pc::ModeCouplingPreconditioner) =
    isfullcoupling(pc) && !reducedprecision(pc) && exactpivots(pc.factorization)

# whether the factors of `f` keep the pivots of the matrix: not those of a
# factorization which perturbs its pivots (`perturbedpivots`)
exactpivots(f) = true

"""
    updatepreconditioner!(pc::ModeCouplingPreconditioner, x)

Rebuild the preconditioner at the point `x`: set the system's point, let a
[`Clusters`](@ref) request reprobe its couplings at the first point or
after [`stalled!`](@ref) and grow its mask, then assemble and refactorize.
The full Jacobian an [`Automatic`](@ref) request attempts on a device
falls back once to [`Clusters`](@ref) when the device runs out of memory
([`isoutofmemory`](@ref)) while it is built or first factorized: what it
allocated is given back ([`reclaimmemory!`](@ref)), the clusters are
built in its place and probe at `x`, and the solve records it
(`memoryfallback` in its [`IterationInfo`](@ref)) without a warning, the
attempt being the solver's own. Only the first factorization is an
attempt; a failure after it, or of the clusters, is thrown.
A mask grows only when its factors fit the memory budget an escalation
keeps to ([`escalatepreconditioner!`](@ref)); one which would not keeps
the set it has, and one which runs out of device memory while it is
prepared keeps the set it has and grows no more ([`growcoupling!`](@ref)). For structural sizes, a cluster request reprobes only once
the budget admits its last refused size, used as a bound for later masks.
Numerical matching can change that size at a new point, so it permits
reprobing when the driver reports another slow solve.
"""
function updatepreconditioner!(pc::ModeCouplingPreconditioner,
    x::AbstractVector)
    setpoint!(pc.sys, x)
    # `Clusters` probes at the first point and whenever the driver reports
    # a slow linear solve (`stalled!`), the sign that the coupling has
    # outgrown the clusters; the mask only grows, so the structure is
    # rebuilt only when a probe adds to it
    pr = pc.clusterprobe
    if !isnothing(pr) && pc.coupling isa CouplingMask && !pc.growthstopped
        if pr.probes == 0 || pr.reprobe
            pr.reprobe = false
            probecouplings!(pr, pc.sys, pc.plan.Nmodes)
            taken = last(Base.invokelatest(spectralclusters, pr.W))
            # the couplings taken accumulate across probes and the clusters
            # are their components: monotone, and two probes which agree on
            # the families keep them apart
            union!(pr.pairs, taken)
            edges = Matrix{Bool}(I, pc.plan.Nmodes, pc.plan.Nmodes)
            for (i, j) in pr.pairs
                edges[i, j] = edges[j, i] = true
            end
            grown = copy(edges)
            for g in modeclusters(edges), i in g, j in g
                grown[i, j] = true
            end
            if grown != pr.mask
                S = CouplingMask(grown, pc.coupling.factorization)
                if growcoupling!(pc, S)
                    pr.mask = grown
                    pr.refusedbytes = 0
                else
                    # Structural refusals stay cached. Numerical matching
                    # cannot reuse this bound at later points.
                    pr.refusedbytes = first(couplingsize!(pc, S,
                        pc.factorization, pc.plan; budget = 0))
                end
            end
        end
    end
    pc.attempt || return refactorize!(pc)
    # the first factorization of an automatic full Jacobian on a device,
    # which falls back to the clusters once when the device runs out of
    # memory; the clusters then probe at this point
    try
        injectallocationfailure(:factorization)
        refactorize!(pc)
    catch e
        isoutofmemory(e) || rethrow()
        fallbacktoclusters!(pc)
        return updatepreconditioner!(pc, x)
    end
    pc.attempt = false
    return pc
end

# A slow solve has a cluster request remeasure at the next update while a
# probe may add to its mask: the mask in force has a coupling left to take,
# and the budget admits the bytes the last mask a probe grew was refused
# at. The masks of later probes contain that one, the couplings taken only
# accumulating, but their predicted bytes need not be as large: the sparse
# factors of the whole block diagonal are counted while any mode is single,
# and the fill of an ordering is not monotone in the pattern. The refused
# size is taken as their bound, a rule rather than a proof, which can keep
# a mask smaller than the budget would admit. A remeasure at a point
# already probed finds what it found. Numerically matched fill is not a
# structural bound and cannot suppress a probe at a different point.
function stalled!(pc::ModeCouplingPreconditioner)
    pr = pc.clusterprobe
    (isnothing(pr) || !(pc.coupling isa CouplingMask) || all(pr.mask) ||
        pc.growthstopped) && return false
    couplingsizeisstructural(pc.factorization) &&
        pr.refusedbytes > 0 && escalationbudget(pc) < pr.refusedbytes &&
        return false
    pr.reprobe = true
    return true
end

"""
    RECOVERYSHIFT

The shift of the growth recovery ([`growthrecovery!`](@ref)), as a fraction
of the first tone's frequency: `3e-3`.
"""
const RECOVERYSHIFT = 3e-3

growthrecoverable(f) = false
shiftfactors!(F, shift, sys) = false
factorshift(F) = 0.0
# the growth screen's peak of the factors `F`, the largest entry of their
# last factorization, `nothing` for factors which keep none: the structured
# factors have their own methods
growthpeak(F) = nothing

"""
    growthrecovery!(pc; growth, shift)

The recovery of structured factors ([`StructuredFactorization`](@ref)),
in either precision, on the host or a device, from a nearly singular
Jacobian, such as the nested dissection's where it closes off a lossless
piece of the circuit near one of its resonances: when the Newton-Krylov
([`nlsolvekrylov!`](@ref)) calls it, at the first rebuild after a damped
step (a line search step below one), on factors whose largest entry
exceeds `growth/eps(Float32)`, the factors' linear part is shifted to
`K(jw + shift)`, `shift` in rad/s, from their next factorization to the
end of the solve, once. The shift regularizes the
damped iteration of a nearly singular Jacobian: it damps the resonances,
so that the directions GMRES takes from the shifted factors, while it
solves the unshifted Jacobian, keep the iteration on the path in either
precision. `growth` bounds the growth of the equilibrated factors, a
measure of how nearly singular the Jacobian is on the path, the same for
both precisions; no growth separates the solves the shift saves from
those it leaves alone, and the Newton-Krylov's default, `growth = 0`,
acts on any factors. A damped step is where the directions of nearly
singular factors, inexact in single precision and close to the Newton step
of a nearly singular Jacobian in double, lead a long line's iteration
astray, and the shifted factors' damped directions keep it on the path,
while a solve that takes full steps is left as it is. Returns whether it
acted, which forces a rebuild. `shift = 0` turns it off.
"""
growthrecovery!(pc; kwargs...) = false
growthrecovery!(pc::AbstractWrappedPreconditioner; kwargs...) =
    growthrecovery!(innerpreconditioner(pc); kwargs...)
function growthrecovery!(pc::ModeCouplingPreconditioner; growth::Real, shift::Real)
    (shift > 0 && growthrecoverable(pc.factorization)) || return false
    F = pc.cache.factorization
    peak = growthpeak(F)::Union{Nothing,Float64}
    (!isnothing(peak) && iszero(factorshift(F))) || return false
    (peak*eps(Float32) > growth && !pc.recovered) || return false
    pc.recovered = true
    shifted = shiftfactors!(F, shift, pc.sys)
    shifted && (pc.shift = Float64(shift))
    return shifted
end

# the growth recovery undone at the start of a solve: the shift of the
# factors it acted on (`growthrecovery!`) is one solve's
resetrecovery!(pc) = pc
resetrecovery!(pc::AbstractWrappedPreconditioner) = resetrecovery!(innerpreconditioner(pc))
function resetrecovery!(pc::ModeCouplingPreconditioner)
    pc.recovered || return pc
    pc.recovered = false
    pc.shift = 0.0
    F = pc.cache.factorization
    iszero(factorshift(F)) || shiftfactors!(F, 0.0, pc.sys)
    return pc
end

# the Jacobian products the preconditioner took itself: a probe of a
# `Clusters` request takes one per mode
rebuildsolves(pc::ModeCouplingPreconditioner) =
    rebuildsolves(pc.cache.factorization)
preconditionerproducts(pc::ModeCouplingPreconditioner) =
    isnothing(pc.clusterprobe) ? 0 : pc.clusterprobe.probes*pc.plan.Nmodes

memoryfallback(pc::ModeCouplingPreconditioner) = pc.memoryfallback

function couplingoperator(P,nzval,plan,cosfd)
    assemblerealjacobian!(nzval,plan,cosfd)
    return P isa SparseMatrixCSC ? P : DeviceValuedSparseMatrix(P,nzval)
end

# whether a singular pivot of the factors of the structure `P` is one the
# preconditioner recovers from (`refactorize!`): those of a structured
# factorization, which pivots within node blocks only
singularfallback(P) = false

"""
    PIVOTPERTURBATION

The threshold of a perturbed pivot as a power of the precision's machine
epsilon, `1/2`: `sqrt(eps(T))`, about `1.5e-8` in double precision and
`3.5e-4` in single. The rows are equilibrated, their largest entry one, so
the threshold is relative to the pivot's row. It is above the pivot a
structured factorization takes for zero and delays
([`PIVOTDELAY`](@ref JosephsonCircuits.StructuredLU.PIVOTDELAY)), which
perturbing factors perturb instead, and the pivots of a delayed block
are held to it. Factors with perturbed
pivots, a [`StructuredFactorization`](@ref) a preconditioner configures
with `perturb = true`, replace a finite pivot whose real and imaginary
parts are at most the threshold by the threshold with the pivot's sign or
phase, the threshold itself for a zero, and count it; a pivot which is
not finite, and a row with no nonzero, stay singular and throw a
`SingularException`.
A dense pivot block of LAPACK's or the small dense kernels' LU, which
pivot by rows within the block, has a pivot replaced only where it is
zero, and then its column below is zero, so the replacement afterwards is
the perturbation the elimination would have made. Only a preconditioner
perturbs, once its factors in the iteration's precision meet a singular
pivot ([`refactorize!`](@ref)): the Krylov iteration makes up the
perturbation, which a direct solve could not.
"""
const PIVOTPERTURBATION = 1//2

"""
    perturbedpivots(f)

The factorization `f` with perturbed pivots ([`PIVOTPERTURBATION`](@ref)),
which a host preconditioner whose structured factors in the iteration's
precision met a singular pivot takes from then on ([`refactorize!`](@ref));
`nothing` for a factorization which perturbs already or cannot.
"""
perturbedpivots(f) = nothing

# the pivots the last factorization of the factors `F` perturbed
pivotsperturbed(F) = 0

"""
    PromotionRefused(precision, promoted, budget)

The error of a preconditioner whose factors in `precision`, less than the
iteration's, met a singular pivot, and whose factors in the iteration's
precision `promoted` the memory budget of `budget` bytes refused
([`refactorize!`](@ref)). [`nlsolvekrylov!`](@ref) ends the solve on it,
not converged, with the reason `:memory`.
"""
struct PromotionRefused <: Exception
    precision::DataType
    promoted::DataType
    budget::Int
end
Base.showerror(io::IO, e::PromotionRefused) = print(io,
    "the $(e.precision) factors of the preconditioner met a singular pivot, and the memory budget of $(e.budget) bytes refuses them in $(e.promoted)")

"""
    refactorize!(pc::ModeCouplingPreconditioner)

Assemble the restricted Jacobian at the system's current point and
factorize it: what [`updatepreconditioner!`](@ref) does after setting the
point and choosing the coupling set. The constant values of the assembly
which a [`rebind!`](@ref) left to be refreshed are refreshed first.

A structured factorization does not pivot across supernodes, so a supernode whose diagonal block is singular stops it
although the whole matrix need not be singular. Three things make one: a
reduced precision rounds a near cancelling difference to zero in a matrix
of full rank; a node whose stiffness at some mode frequency lives in a
promoted branch current (the current of a coupled inductor, the port
current of a scattering block) has an exactly zero diagonal there when its
own elements resonate, in every precision; and a node whose direct
current only the promoted currents of perfectly coupled inductors tie to
the rest of the circuit is singular until those currents are eliminated.
The factorization itself delays such blocks to the end of its order
first, in at most two rounds ([`StructuredFactorization`](@ref)), which
answers the last; when that does not make its pivots regular, the
preconditioner recovers, and keeps what it took for the rest of the
solve:
1. factors in less precision than the iteration are
   factorized again in the iteration's, the same coupling set from a
   matrix assembled in that precision, as an escalation promotes them,
   within the same budget; when the budget refuses them, a
   [`PromotionRefused`](@ref) ends the solve ([`nlsolvekrylov!`](@ref)
   gives the reason `:memory`), since factors in the reduced precision
   carry no correct digit along the direction which made the pivot
   vanish;
2. structured factors in the iteration's precision perturb
   their pivots from then on ([`perturbedpivots`](@ref),
   [`PIVOTPERTURBATION`](@ref)), which leaves the Krylov iteration a
   perturbation of low rank to make up, and are no longer exact: a
   linear solve they fail escalates them to the backend's sparse
   factorization ([`escalatepreconditioner!`](@ref)), which a device has
   only with CUDSS.jl, the solve going on with the perturbed factors
   without it; a row with no
   nonzero is not perturbed, and a Jacobian which is singular throws its
   `SingularException`.
The preconditioner counts what it took (`promotions`, `perturbations`), which
the solve records ([`IterationInfo`](@ref)) without a warning.
"""
function refactorize!(pc::ModeCouplingPreconditioner)
    pc.stale && refreshvalues!(pc)
    # the Fourier coefficients are on the backend, the assembly runs there
    # and writes the order the factorization stores, so on a device nothing
    # crosses to the host
    cosfd = cosphimatrix(pc.sys)
    A = couplingoperator(pc.P,pc.nzval,pc.deviceplan,cosfd)
    try
        tryfactorize!(pc.cache, pc.factorization, A)
    catch e
        (e isa SingularException && singularfallback(pc.P) &&
            recoversingular!(pc)) || rethrow()
        return refactorize!(pc)
    end
    # factors which replaced shifted ones, as a promotion's do, take the
    # growth recovery's shift on, and are factorized again with it
    F = pc.cache.factorization
    !iszero(pc.shift) && iszero(factorshift(F)) &&
        shiftfactors!(F, pc.shift, pc.sys) && return refactorize!(pc)
    pc.perturbations += pivotsperturbed(pc.cache.factorization)
    return pc
end

# The next step of the recovery from a singular pivot (`refactorize!`),
# taken, or `false` when none is left
function recoversingular!(pc::ModeCouplingPreconditioner)
    T = iterationprecision(pc.sys)
    if reducedprecision(pc)
        # the coupling set carries the factorization of its factors, which
        # is handed a matrix assembled in their precision: widening a
        # reduced precision assembly would keep a difference it rounded to
        # zero. The growth is handed over through `invokelatest`, as
        # `escalatepreconditioner!` hands over its own
        f = withprecision(pc.factorization, T)
        Base.invokelatest(growcoupling!, pc, setfactorization(pc.coupling, f), f;
            plan = withprecision(pc.plan, T))::Bool || throw(PromotionRefused(
                factorprecision(pc), T, escalationbudget(pc)))
        pc.promotions += 1
        return true
    end
    f = perturbedpivots(pc.factorization)
    isnothing(f) && return false
    # the same factors, which keep their analysis
    pc.factorization = f
    pc.coupling = setfactorization(pc.coupling, f)
    return true
end

# the promotions and perturbed pivots of `pc`'s recoveries from a
# singular pivot (`refactorize!`), those of a cluster probe's block
# diagonal included
function singularpivots(pc::ModeCouplingPreconditioner)
    own = (pc.promotions, pc.perturbations)
    isnothing(pc.clusterprobe) && return own
    return own .+ singularpivots(pc.clusterprobe.bd)
end

# the errors the solves of the factors and of a cluster probe's block
# diagonal left, which a device factorization reports at the end of the
# operation taking their results
function checksolves(pc::ModeCouplingPreconditioner)
    checksolves(pc.cache.factorization)
    isnothing(pc.clusterprobe) || checksolves(pc.clusterprobe.bd)
    return nothing
end

function applypreconditioner!(z::AbstractVector,
    pc::ModeCouplingPreconditioner, r::AbstractVector)
    F = pc.cache.factorization
    Tf = solveprecision(F, pc)
    eltype(r) === Tf && return trysolve!(z, F, r)
    # the factors solve in another precision than the iteration's: convert
    # the residual and the correction through scratch in the factors' type;
    # the Krylov solve keeps its own precision, so this costs the accuracy
    # of the preconditioner and not of the answer
    if isnothing(pc.rT) || length(pc.rT) != length(r) || eltype(pc.rT) !== Tf
        pc.rT = similar(r, Tf)
        pc.xT = similar(z, Tf)
    end
    pc.rT .= r
    trysolve!(pc.xT, F, pc.rT)
    z .= pc.xT
    return z
end

# The floating point type the factors of a preconditioner solve in: that
# of a host factorization's factors, which KLU and UMFPACK hold in double
# precision whatever the matrix they were handed, so that a matrix
# assembled in single precision is solved in double; and that of the
# matrix the factors were built from otherwise.
solveprecision(F::Factorization, pc::ModeCouplingPreconditioner) =
    real(eltype(F))
solveprecision(F, pc::ModeCouplingPreconditioner) =
    factorprecision(pc.plan, pc.sys)

"""
    rebind!(pc::ModeCouplingPreconditioner, sys::HBSystem)

The same preconditioner over a system rebound to new component values: the
structure, the coupling set and the factorization's symbolic analysis are
kept, and the constant linear contribution of its assembly plan and the
junction coefficients are refreshed from the system at the next
refactorization ([`refactorize!`](@ref)), so that a solve which takes no
step pays nothing for them. The next [`updatepreconditioner!`](@ref)
refactorizes the numbers.
"""
function rebind!(pc::ModeCouplingPreconditioner, sys::HBSystem)
    pc.sys = sys
    isnothing(pc.clusterprobe) || rebind!(pc.clusterprobe.bd, sys)
    pc.stale = true
    return pc
end

# the constant values of the assembly refreshed from the system the
# preconditioner holds, which `rebind!` deferred to the refactorization
function refreshvalues!(pc::ModeCouplingPreconditioner)
    sys = pc.sys
    refreshcoupling!(pc.P,pc.deviceplan,sys)
    pc.stale = false
    return pc
end

function refreshcoupling!(P,plan,sys)
    refreshvalues!(plan,sys.invLnm,sys.Gnm,sys.Cnm,
        sys.wmodesm,sys.wmodes2m,sys.Ljb,sys.Lscale)
end
