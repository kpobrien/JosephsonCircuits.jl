# The scale of the harmonic balance residual, equation by equation.
#
# Each equation is a sum of the currents of its own elements, and two
# magnitudes of that sum are what its verdict needs:
#
# - the currents its elements carry: an element between two nodes on the
#   difference of their fluxes, one to ground on its node's, by the
#   identity `(M x)_i = sum_{j != i} M_ij (x_j - x_i) + (sum_j M_ij) x_i`
#   of a weighted Laplacian plus a part to ground, the inverse inductances,
#   the conductances and the capacitances each summed in magnitude, so
#   that a resonance which cancels them does not hide them; an auxiliary
#   current as it is; a junction on the root mean square of its current
#   over the period; a source as it is. An equation is met when its
#   residual is within `rtol` of them, plus `atol`;
# - the magnitudes its evaluation rounds: every stored entry times the
#   unknown it multiplies, the junctions' currents and the fluxes their
#   phases are the differences of, and the source; and, for every
#   unknown it reads which another equation determines, the equation with
#   the largest coefficient of that unknown, the rounding that equation
#   leaves in the unknown, its own magnitudes over that coefficient, times
#   the coefficient here. An equation whose residual is within
#   `ROUNDOFFUNITS` rounding units of them cannot be evaluated closer.
#
# Both are local: an offset of a subnetwork nothing ties to ground enters
# no difference, a part of the circuit no equation but its own and its
# neighbors', through the coefficients which tie them, and a scaling of an
# equation both of them and its residual alike. The
# equations of a node, one a mode, share the sum of their currents over
# the modes, as the node's equation in time has one current.
#
# An iteration's steps come from linear solves which are accurate in the
# norm, so it has ended where the residual of every connected part of
# the circuit is, in norm, within the rounding of that part's equations
# (`rowsatrounding`): no step decreases it or contracts there. No part
# excuses another.

# the rounding units an equation's terms are taken to carry, in every
# residual of the package
const ROUNDOFFUNITS = 8

# the largest share of the currents of a connected part of the circuit the
# rounding of its equations may be for a point to be a solution of it
const MAXROUNDINGSHARE = 1e-3

"""
    rowverdict(scale, F, x)

The verdict of the residual `F` at the point `x` against `scale`, equation
by equation: `(ratio, met, atfloor)`, the largest ratio of an equation's
residual to its tolerance, whether every equation is within its tolerance
or within the rounding of its own terms, and whether every one is within
that rounding.
"""
function rowverdict end

"""
    rowratio(scale, r)

The largest ratio of an entry of `r` to the tolerance of its equation at
the point of the last verdict of `scale` ([`rowverdict`](@ref)), which it
leaves as it is: the measure of a vector in the equations' own units, for
a linear solve at that point.
"""
function rowratio end

"""
    rowweights!(d, scale; span = sqrt(eps(real(eltype(d)))))

The weight of every equation into `d`, in the layout of the residual, at
the point of the last verdict of `scale` ([`rowverdict`](@ref)): the
residual at which the equation is met, its tolerance or the rounding of
its own terms, whichever is larger, as a fraction of the largest. A
residual divided by them is measured in the equations' own units, in
which a linear solve brings every equation down alike, whatever currents
its neighbors carry. No weight is below `span`, half the digits of the
arithmetic of `d`: an equation with few terms at the point, which a step
from it may fill, is then not held to less than the rounding of the terms
it comes to carry. With no weight positive they are all one.
"""
function rowweights! end

"""
    rowsatrounding(scale, F)

Whether the residual `F`, at the point of the last verdict of `scale`
([`rowverdict`](@ref)), is within the rounding of its evaluation part by
part: in every connected part of the circuit, the residuals of the
part's equations are together, in norm, within `ROUNDOFFUNITS` rounding
units of the magnitudes those equations round. The steps of an iteration
come from linear solves which are accurate in the norm, so that within a
part no step resolves an equation below the rounding of the part's
largest terms, and no step contracts there: an iteration has ended at
such a point, and one part excuses no other. The direct current equations
of the average voltages belong to the part of their nodes. A scale which
knows no parts answers false.
"""
rowsatrounding(scale, F) = false

"""
    roundedrows!(F, scale)

The entries of the residual `F` within the rounding of their equation's
own terms at the point of the last verdict of `scale`
([`rowverdict`](@ref)) set to zero: what remains is the residual of the
equations a step can still resolve, from which the Newton correction a
verdict measures is solved ([`tracecontracted!`](@ref)). A scale which
knows no rounding leaves `F` as it is.
"""
roundedrows!(F, scale) = F

"""
    rowsresolved(scale; maxshare = MAXROUNDINGSHARE)

Whether the equations are resolved by the arithmetic at the point of the
last verdict of `scale` ([`rowverdict`](@ref)): in every connected part of
the circuit which a source drives, the rounding of no equation is more than
`maxshare` of the largest current of a node of the part. A part no source
drives may rest at a state which carries no current. An element whose own admittance
times the flux or voltage of its nodes is larger than the currents around
it by the digits there are, such as a resistor of `1e-12` ohms between two
nodes, rounds those currents away, and a residual at its rounding says
nothing of the state. A scale which knows no rounding answers true.
"""
rowsresolved(scale) = true

# A scale held untyped, so that the iterations it is handed to compile
# once for every system (see `ErasedFunction`)
struct ErasedScale
    scale::Any
end
rowverdict(e::ErasedScale, F, x) =
    rowverdict(e.scale, F, x)::Tuple{Float64,Bool,Bool}
rowratio(e::ErasedScale, r) = rowratio(e.scale, r)::Float64
rowsatrounding(e::ErasedScale, F) = rowsatrounding(e.scale, F)::Bool
rowsresolved(e::ErasedScale) = rowsresolved(e.scale)::Bool
roundedrows!(F, e::ErasedScale) = (roundedrows!(F, e.scale); F)
rowweights!(d, e::ErasedScale) = (rowweights!(d, e.scale); d)
scalesource!(e::ErasedScale, args...) = (scalesource!(e.scale, args...); e)
lastratio(e::ErasedScale) = lastratio(e.scale)::Float64

struct HBResidualScale{S}
    sys::S
    # the magnitudes of the linear terms, the three kinds summed, and each
    # equation's part to ground, kind by kind in magnitude
    mag::SparseMatrixCSC{Float64,Int}
    ground::Vector{Float64}
    # the magnitudes of the entries of the linear term as stored, and per
    # unknown the equation which determines it, the one with its largest
    # coefficient, with that coefficient
    kabs::SparseMatrixCSC{Float64,Int}
    pivotrow::Vector{Int}
    pivot::Vector{Float64}
    inherited::Vector{Float64}
    # the connected part of the circuit each equation belongs to, and
    # their number
    part::Vector{Int}
    nparts::Int
    # the equations and unknowns up to this index are a node's, whose
    # elements read differences; the mode count
    nnodal::Int
    nmodes::Int
    source::Vector{Float64}
    # the junctions each equation sums, with the magnitudes of their
    # coefficients, and the unknowns each slot of a junction's phase reads
    jptr::Vector{Int}
    jidx::Vector{Int}
    jcoef::Vector{Float64}
    slot1::Vector{Int}
    slot2::Vector{Int}
    # per junction: its current and the fluxes its phase is a difference of
    jcurrent::Vector{Float64}
    jflux::Vector{Float64}
    # per equation: its currents, the magnitudes it rounds, its tolerance
    current::Vector{Float64}
    rounding::Vector{Float64}
    tolerance::Vector{Float64}
    rtol::Float64
    atol::Float64
    roundoff::Float64
    # the largest ratio of an equation to its tolerance at the last verdict
    ratio::Base.RefValue{Float64}
end

"""
    HBResidualScale(sys::HBSystem, nnodal, nmodes, sn::Subnetworks; rtol,
        atol = 0.0, roundoff = ROUNDOFFUNITS*eps(real(eltype(sys.x))))

The scale of the equations of `sys`, measured from its linear terms, its
junctions and its source as it holds them: the first `nnodal` unknowns
are node fluxes, `nmodes` to a node. An equation is held to `rtol` of the
currents of its node over the modes plus `atol`, a current in the units
of the equations. The rounding is judged part by part, the `parts` of the
circuit's [`Subnetworks`](@ref) `sn`.
"""
function HBResidualScale(sys, nnodal::Integer, nmodes::Integer,
        sn::Subnetworks; rtol, atol = 0.0,
        roundoff = ROUNDOFFUNITS*Float64(eps(real(eltype(sys.x)))))
    n = size(sys.Knm, 1)
    n % nmodes == 0 || throw(ArgumentError(
        lazy"the system's $(n) equations are not $(nmodes) to a node or auxiliary unknown."))
    w, w2 = abs.(Array(sys.wmodesm.diag)), abs.(Array(sys.wmodes2m.diag))
    # the three kinds on the pattern of the linear term, which holds
    # every entry of theirs
    K = hostsparse(sys.Knm)
    kabs = SparseMatrixCSC(n, n, SparseArrays.getcolptr(K), rowvals(K),
        Vector{Float64}(abs.(nonzeros(K))))
    mag = SparseMatrixCSC(n, n, SparseArrays.getcolptr(K), rowvals(K),
        zeros(Float64, nnz(K)))
    ground = zeros(Float64, n)
    sums = zeros(ComplexF64, n)
    for (A, c) in ((sys.invLnm, nothing), (sys.Gnm, w), (sys.Cnm, w2))
        kindmagnitudes!(mag, ground, sums, hostsparse(A), c, Int(nnodal))
    end
    plan = sys.nonlineartermplan
    fd = sys.phimatrix
    njj = isempty(fd) ? 0 : size(fd, ndims(fd))
    nslot = njj == 0 ? 1 : length(fd) ÷ njj
    jptr = Vector{Int}(Array(plan.bptr))
    jidx = njj == 0 ? Int[] : [(Int(q) - 1) ÷ nslot + 1 for q in Array(plan.bsrc)]
    jcoef = njj == 0 ? Float64[] : Vector{Float64}(abs.(Array(plan.bcoef)))
    # a junction's own coefficient stiffens the equation of its node
    stiffness = zeros(Float64, n)
    for k in 1:min(n, length(jptr) - 1), t in jptr[k]:jptr[k+1]-1
        stiffness[k] += jcoef[t]
    end
    pivotrow, pivot = zeros(Int, n), zeros(Float64, n)
    for j in 1:n, t in nzrange(kabs, j)
        i = rowvals(kabs)[t]
        a = nonzeros(kabs)[t] + (i == j ? stiffness[i] : 0.0)
        a > pivot[j] && ((pivotrow[j], pivot[j]) = (i, a))
    end
    for j in 1:n
        iszero(pivot[j]) && stiffness[j] > 0 &&
            ((pivotrow[j], pivot[j]) = (j, stiffness[j]))
    end
    slot1, slot2 = Vector{Int}(Array(plan.cn1)), Vector{Int}(Array(plan.cn2))
    part, nparts = equationparts(kabs, sn.parts, Int(nnodal), Int(nmodes))
    rs = HBResidualScale(sys, mag, ground, kabs, pivotrow, pivot, zeros(n),
        part, nparts, Int(nnodal), Int(nmodes),
        zeros(Float64, n), jptr, jidx, jcoef,
        slot1, slot2,
        zeros(njj), zeros(njj), zeros(n), zeros(n), zeros(n), Float64(rtol),
        Float64(atol), Float64(roundoff), Ref(Inf))
    return scalesource!(rs, Array(sys.bnm))
end

# The part of every equation, the `nmodes` equations of a node in its
# part of `parts`, those of an auxiliary unknown in the part of a node
# equation its column of the linear term `K` reaches, else in a part of
# their own; and the number of parts.
function equationparts(K::SparseMatrixCSC, parts::NodeGroups, nnodal::Int, nmodes::Int)
    n = size(K, 1)
    part = zeros(Int, n)
    for k in 1:nnodal
        part[k] = parts.groupof[(k - 1) ÷ nmodes + 2]
    end
    nparts = length(parts.groups)
    for k in nnodal+1:nmodes:n
        r = view(rowvals(K), nzrange(K, k))
        q = findfirst(<=(nnodal), r)
        label = isnothing(q) ? (nparts += 1) : part[r[q]]
        part[k:min(k + nmodes - 1, n)] .= label
    end
    return part, nparts
end

# the magnitudes of the entries of `A`, each column's weighted by `c`,
# added to `mag` on its pattern, and the magnitude of each equation's sum
# over the node columns, its part to ground, added to `ground`; an
# auxiliary equation's own entry in its place. `sums` is scratch.
function kindmagnitudes!(mag::SparseMatrixCSC, ground, sums,
        A::SparseMatrixCSC, c, nnodal::Int)
    rows, vals = rowvals(A), nonzeros(A)
    mrows, mvals = rowvals(mag), nonzeros(mag)
    fill!(sums, 0)
    @inbounds for j in axes(A, 2)
        cj = isnothing(c) ? 1.0 : Float64(c[j])
        r = nzrange(mag, j)
        for t in nzrange(A, j)
            i = rows[t]
            a = abs(vals[t])*cj
            iszero(a) && continue
            k = searchsortedfirst(view(mrows, r), i) + first(r) - 1
            (k <= last(r) && mrows[k] == i) || throw(ArgumentError(
                "the linear term of the system does not hold an entry of its inverse inductance, conductance or capacitance matrix."))
            mvals[k] += a
            ((i <= nnodal && j <= nnodal) || i == j) && (sums[i] += vals[t]*cj)
        end
    end
    ground .+= abs.(sums)
    return nothing
end

# the source of the scale set to `b`, or to `dc + t pump`
function scalesource!(rs::HBResidualScale, b::AbstractVector)
    rs.source .= abs.(b)
    return rs
end
function scalesource!(rs::HBResidualScale, dc::AbstractVector,
        pump::AbstractVector, t::Real)
    rs.source .= abs.(ComplexF64.(dc) .+ Float64(t) .* ComplexF64.(pump))
    return rs
end

# an array the host can index: itself, or a copy of a device's
onhost(a::AbstractArray) = parent(a) isa Array ? a : Array(a)

# The currents and the rounded magnitudes of every equation at the point
# the system holds
function rowscales!(rs::HBResidualScale)
    sys = rs.sys
    x = onhost(sys.x)
    linearscales!(rs.current, rs.rounding, rs.mag, rs.ground, rs.source,
        rs.nnodal, x)
    if !isempty(rs.jcurrent)
        _ensuresin!(sys)
        td = sys.sintd
        samples = length(td) ÷ length(rs.jcurrent)
        sums = Array(vec(sum(abs2, td; dims = ntuple(identity, ndims(td) - 1))))
        junctionscales!(rs.current, rs.rounding, rs.jcurrent, rs.jflux,
            sums, samples, rs.slot1, rs.slot2, rs.jptr, rs.jidx, rs.jcoef, x,
            rs.nmodes)
    end
    return rs
end

# the rounding each equation inherits through the unknowns it reads, from
# the equations which determine them, added to its own; after every term
# of its own is in
function inheritrounding!(rs::HBResidualScale)
    e, h, K = rs.rounding, rs.inherited, rs.kabs
    rows, vals = rowvals(K), nonzeros(K)
    fill!(h, 0.0)
    @inbounds for j in axes(K, 2)
        p = rs.pivotrow[j]
        p == 0 && continue
        d = e[p]/rs.pivot[j]
        for t in nzrange(K, j)
            i = rows[t]
            i == p || (h[i] += vals[t]*d)
        end
    end
    e .+= h
    return rs
end

# the squares, part by part, of the entries of `F` and of the magnitudes
# every equation rounds
function partsquares(rs::HBResidualScale, F)
    over, rounded = zeros(rs.nparts), zeros(rs.nparts)
    e, inv = rs.rounding, rs.sys.modelayout.inv
    @inbounds for c in eachindex(e)
        rounded[rs.part[c]] += e[c]^2
    end
    @inbounds for p in eachindex(inv)
        over[rs.part[inv[p]]] += abs2(Float64(F[p]))
    end
    return over, rounded
end

rowsatrounding(rs::HBResidualScale, F::AbstractVector{<:Real}) =
    squaresatrounding(partsquares(rs, onhost(F))..., rs.roundoff)
squaresatrounding(over, rounded, roundoff) =
    all(i -> over[i] <= roundoff^2*rounded[i], eachindex(over))

function rowsresolved(rs::HBResidualScale; maxshare = MAXROUNDINGSHARE)
    largest, rounded = zeros(rs.nparts), zeros(rs.nparts)
    driven = falses(rs.nparts)
    nm = rs.nmodes
    @inbounds for g in 1:(length(rs.current) ÷ nm)
        a = 0.0
        for k in (g - 1)*nm + 1:g*nm
            a += rs.current[k]
            rounded[rs.part[k]] = max(rounded[rs.part[k]], rs.rounding[k])
            driven[rs.part[k]] |= rs.source[k] > 0
        end
        p = rs.part[g*nm]
        largest[p] = max(largest[p], a)
    end
    return all(p -> !driven[p] ||
        rs.roundoff*rounded[p] <= maxshare*largest[p], eachindex(largest))
end

function linearscales!(s, e, M::SparseMatrixCSC, ground, source, nnodal, x)
    rows, mags = rowvals(M), nonzeros(M)
    @inbounds for i in eachindex(s)
        s[i] = source[i] + ground[i]*abs(x[i])
        e[i] = source[i]
    end
    @inbounds for j in axes(M, 2)
        xj = x[j]
        axj = Float64(abs(xj))
        nodal = j <= nnodal
        for t in nzrange(M, j)
            i = rows[t]
            m = mags[t]
            e[i] += m*axj
            i == j && continue
            s[i] += m*((nodal && i <= nnodal) ? Float64(abs(xj - x[i])) : axj)
        end
    end
    return nothing
end

# the junctions' terms: each junction's current, the root mean square of
# its samples over the period, once to each of the `share` equations of a
# node, and in the rounding with the fluxes its phase reads
function junctionscales!(s, e, jcurrent, jflux, sums, samples, slot1, slot2,
        jptr, jidx, jcoef, x, share)
    nslot = length(slot1) ÷ length(jcurrent)
    fill!(jflux, 0.0)
    @inbounds for q in eachindex(slot1)
        j = (q - 1) ÷ nslot + 1
        p1, p2 = slot1[q], slot2[q]
        iszero(p1) || (jflux[j] += abs(x[p1]))
        iszero(p2) || (jflux[j] += abs(x[p2]))
    end
    @inbounds for j in eachindex(jcurrent)
        jcurrent[j] = sqrt(Float64(sums[j])/samples)
    end
    @inbounds for k in eachindex(s), t in jptr[k]:jptr[k+1]-1
        j, c = jidx[t], jcoef[t]
        s[k] += c*jcurrent[j]/share
        e[k] += c*(jcurrent[j] + jflux[j])
    end
    return nothing
end

# each equation's tolerance from its currents: `rtol` of those of its
# node over the modes, plus `atol`
function rowtolerances!(rs::HBResidualScale)
    s, tol, nm = rs.current, rs.tolerance, rs.nmodes
    @inbounds for g in 1:(length(s) ÷ nm)
        r = (g - 1)*nm + 1:g*nm
        a = 0.0
        for k in r
            a += s[k]
        end
        for k in r
            tol[k] = rs.rtol*a + rs.atol
        end
    end
    return rs
end

# the verdict of the real residual `F` whose slot `p` is of equation
# `inv[p]`, folded into `(ratio, met, atfloor)`
function rowsmet(F, tol, e, inv, roundoff, ratio, met, atfloor)
    @inbounds for p in eachindex(inv)
        r = abs(Float64(F[p]))
        iszero(r) && continue
        c = inv[p]
        t, f = tol[c], roundoff*e[c]
        ratio = max(ratio, r/t)
        floored = r <= f
        met &= (r <= t) | floored
        atfloor &= floored
    end
    return ratio, met, atfloor
end

function rowverdict(rs::HBResidualScale, F::AbstractVector{<:Real},
        xr::AbstractVector{<:Real})
    setpoint!(rs.sys, xr)
    rowscales!(rs)
    inheritrounding!(rs)
    rowtolerances!(rs)
    verdict = rowsmet(onhost(F), rs.tolerance, rs.rounding,
        rs.sys.modelayout.inv, rs.roundoff, 0.0, true, true)
    rs.ratio[] = first(verdict)
    return verdict
end
rowratio(rs::HBResidualScale, r::AbstractVector{<:Real}) =
    first(rowsmet(onhost(r), rs.tolerance, rs.rounding,
        rs.sys.modelayout.inv, rs.roundoff, 0.0, true, true))

# the entries of the real residual `F`, whose slot `p` is of equation
# `inv[p]`, within `roundoff` rounding units of the magnitudes `e` that
# equation rounds, set to zero
function zerorounded!(F, e, inv, roundoff)
    @inbounds for p in eachindex(inv)
        abs(Float64(F[p])) <= roundoff*e[inv[p]] && (F[p] = 0)
    end
    return F
end
function roundedrows!(F::AbstractVector{<:Real}, rs::HBResidualScale)
    Fh = zerorounded!(copy(onhost(F)), rs.rounding, rs.sys.modelayout.inv,
        rs.roundoff)
    return copyto!(F, Fh)
end

# the weights of the equations of the system, slot by slot, into `w` on
# the host
function hostweights!(w, rs::HBResidualScale)
    tol, e, inv = rs.tolerance, rs.rounding, rs.sys.modelayout.inv
    @inbounds for p in eachindex(inv)
        c = inv[p]
        w[p] = max(tol[c], rs.roundoff*e[c])
    end
    return w
end
# the weights `w` as fractions of the largest, floored at `span`, into `d`
function spanweights!(d, w, span)
    top = maximum(w; init = 0.0)
    if top > 0 && isfinite(top)
        w .= max.(w ./ top, span)
    else
        fill!(w, 1.0)
    end
    copyto!(d, convert(Vector{eltype(d)}, w))
    return d
end
rowweights!(d, rs::HBResidualScale; span = sqrt(eps(real(eltype(d))))) =
    spanweights!(d, hostweights!(zeros(length(d)), rs), span)

"""
    normtolerance(scale, normF, met::Bool)

The norm a residual of norm `normF` would have with its largest equation
at its tolerance, by the last verdict of `scale`: the tolerance a rule or
a record which measures the norm takes, and `normF` itself where the
rounding `met` a tolerance below it.
"""
function normtolerance(scale, normF, met::Bool)
    ratio = lastratio(scale)
    tol = isfinite(ratio) && ratio > 0 && isfinite(normF) ? Float64(normF)/ratio : 0.0
    return met ? max(tol, Float64(normF)) : tol
end
lastratio(rs::HBResidualScale) = rs.ratio[]

# The scale of the canonical residual of an explicit direct current
# block: the system's equations, with the resistors' currents the average
# voltages drive added to the zero frequency ones of the nodes, each
# conductance on the difference of the voltages of its nodes, and the
# blocks' own zero frequency relations; the transport equations, the same
# on the components' voltages with the injected current and the block
# currents which cross a component's boundary; and an equation spent on a
# reference, which holds one coordinate of the subsystem, to the largest
# of the subsystem's.
struct CanonicalResidualScale{R<:HBResidualScale,W}
    inner::R
    work::W
    vcurrent::Vector{Float64}
    vrounding::Vector{Float64}
    # the part of each transport equation, that of its component's nodes
    vpart::Vector{Int}
end
function CanonicalResidualScale(inner::HBResidualScale, work)
    vpart = [inner.part[(last(nodes) - 2)*inner.nmodes + 1]
        for nodes in work.transport.plan.components]
    return CanonicalResidualScale(inner, work, zeros(work.layout.nvdc),
        zeros(work.layout.nvdc), vpart)
end

scalesource!(cs::CanonicalResidualScale, args...) =
    (scalesource!(cs.inner, args...); cs)
function rowweights!(d, cs::CanonicalResidualScale; span = sqrt(eps(real(eltype(d)))))
    rs, L = cs.inner, cs.work.layout
    w = hostweights!(zeros(length(d)), rs)
    @inbounds for i in 1:L.nvdc
        w[L.rdim + i] = max(rs.rtol*cs.vcurrent[i] + rs.atol,
            rs.roundoff*cs.vrounding[i])
    end
    return spanweights!(d, w, span)
end
lastratio(cs::CanonicalResidualScale) = cs.inner.ratio[]
# the transport equations sum the currents the equations of the nodes hold
rowsresolved(cs::CanonicalResidualScale) = rowsresolved(cs.inner)

# the magnitudes of the terms of `A v` in pair form into `s`, and entry
# by entry into `e`, at the equations `row(i)`
function pairterms!(s, e, A::SparseMatrixCSC, v, row)
    rows, vals = rowvals(A), nonzeros(A)
    sums = zeros(Float64, size(A, 1))
    @inbounds for j in axes(A, 2), t in nzrange(A, j)
        i = rows[t]
        a = Float64(abs(vals[t]))
        sums[i] += Float64(real(vals[t]))
        e[row(i)] += a*abs(v[j])
        i == j || (s[row(i)] += a*abs(v[j] - v[i]))
    end
    @inbounds for i in eachindex(sums)
        s[row(i)] += abs(sums[i])*abs(v[i])
    end
    return nothing
end

# the canonical terms added to the scales of the inner system, at the
# canonical state `u` on the host
function canonicalscales!(cs::CanonicalResidualScale, u::AbstractVector)
    rs, work = cs.inner, cs.work
    L = work.layout
    inv = rs.sys.modelayout.inv
    s, e = rs.current, rs.rounding
    t = work.transport
    v = Float64[u[L.rdim + i] for i in 1:L.nvdc]
    # the resistors' currents in the zero frequency equations of the nodes
    vn = t.plan.lift*v
    pairterms!(s, e, t.plan.conductance, vn, k -> inv[L.dcpos[k]])
    # the transport equations
    sv, ev = cs.vcurrent, cs.vrounding
    sv .= t.jscale
    ev .= t.jscale
    pairterms!(sv, ev, t.Y, v, identity)
    uw(k) = abs(Float64(u[windowindex(L, k)]))
    br = work.blockrows
    if !isnothing(br)
        for (b, d) in enumerate(br.descriptors)
            idx = br.currentindex[b]
            sc, rc = br.signalcomponent[b], br.refcomponent[b]
            for p in eachindex(idx), q in eachindex(idx)
                a = abs(d.C0[p, q])*uw(idx[q]) + abs(d.B0[p, q]*br.scale)*
                    abs(_vof(v, sc[q]) - _vof(v, rc[q]))
                c = inv[L.dcpos[idx[p]]]
                s[c] += a
                e[c] += a
            end
        end
        for (c, idx, _) in br.transportterms
            sv[c] += uw(idx)
            ev[c] += uw(idx)
        end
    end
    pn = work.pinning
    if !isnothing(pn)
        idx = work.dclocal
        a = maximum(uw, idx; init = 0.0)
        for j in eachindex(pn.rows)
            lr = idx[pn.rows[j]]
            if lr <= L.ndc
                c = inv[L.dcpos[lr]]
                s[c], e[c] = a, a
            else
                sv[lr - L.ndc], ev[lr - L.ndc] = a, a
            end
        end
    end
    return cs
end

function rowverdict(cs::CanonicalResidualScale, F::AbstractVector{<:Real},
        u::AbstractVector{<:Real})
    rs = cs.inner
    L = cs.work.layout
    setpoint!(rs.sys, internalpart(u, L))
    rowscales!(rs)
    canonicalscales!(cs, onhost(u))
    inheritrounding!(rs)
    rowtolerances!(rs)
    Fh = onhost(F)
    ratio, met, atfloor = rowsmet(Fh, rs.tolerance, rs.rounding,
        rs.sys.modelayout.inv, rs.roundoff, 0.0, true, true)
    @inbounds for i in 1:L.nvdc
        r = abs(Float64(Fh[L.rdim + i]))
        iszero(r) && continue
        t, f = rs.rtol*cs.vcurrent[i] + rs.atol, rs.roundoff*cs.vrounding[i]
        ratio = max(ratio, r/t)
        floored = r <= f
        met &= (r <= t) | floored
        atfloor &= floored
    end
    rs.ratio[] = ratio
    return ratio, met, atfloor
end

function rowratio(cs::CanonicalResidualScale, r::AbstractVector{<:Real})
    rs = cs.inner
    L = cs.work.layout
    rh = onhost(r)
    ratio = first(rowsmet(rh, rs.tolerance, rs.rounding,
        rs.sys.modelayout.inv, rs.roundoff, 0.0, true, true))
    @inbounds for i in 1:L.nvdc
        ratio = max(ratio, abs(Float64(rh[L.rdim + i]))/
            (rs.rtol*cs.vcurrent[i] + rs.atol))
    end
    return ratio
end

# the canonical equations beyond the system's within the rounding of
# their own terms set to zero as well
function roundedrows!(F::AbstractVector{<:Real}, cs::CanonicalResidualScale)
    rs, L = cs.inner, cs.work.layout
    Fh = copy(onhost(F))
    zerorounded!(Fh, rs.rounding, rs.sys.modelayout.inv, rs.roundoff)
    @inbounds for i in 1:L.nvdc
        abs(Float64(Fh[L.rdim + i])) <= rs.roundoff*cs.vrounding[i] &&
            (Fh[L.rdim + i] = 0)
    end
    return copyto!(F, Fh)
end

# the transport equations share the rounding of their part, so that one of
# a component at rest, whose own terms vanish, ends at that of the currents
# beside it; one which meets its own tolerance adds no residual
function rowsatrounding(cs::CanonicalResidualScale, F::AbstractVector{<:Real})
    rs = cs.inner
    L = cs.work.layout
    Fh = onhost(F)
    over, rounded = partsquares(rs, Fh)
    @inbounds for i in 1:L.nvdc
        r, e = abs(Float64(Fh[L.rdim + i])), cs.vrounding[i]
        rounded[cs.vpart[i]] += e^2
        r <= max(rs.rtol*cs.vcurrent[i] + rs.atol, rs.roundoff*e) ||
            (over[cs.vpart[i]] += r^2)
    end
    return squaresatrounding(over, rounded, rs.roundoff)
end
