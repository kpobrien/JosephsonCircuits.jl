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
    rowsresolved(scale)

Whether the equations are resolved by the arithmetic at the point of the
last verdict of `scale` ([`rowverdict`](@ref)): in every connected part of
the circuit which a source drives, the rounding of no equation is more than
`MAXROUNDINGSHARE` of the largest current of a node of the part. A part no
source drives may rest at a state which carries no current. An element
whose own admittance times the flux or voltage of its nodes is larger than
the currents around it by the digits there are, such as a resistor of
`1e-12` ohms between two nodes, rounds those currents away, and a residual
at its rounding says nothing of the state. A scale which knows no rounding
answers true.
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

# The arrays a verdict reads and writes live where the point of the system
# does, and every row of them is formed by one item function, run by a
# loop on the host and by a kernel on a device (`foreachitem!`).
struct HBResidualScale{S,V<:AbstractVector{Float64},I<:AbstractVector{Int},
        J<:AbstractVector,M<:AbstractMatrix{Float64},W<:AbstractVector{Float64}}
    sys::S
    # the rows of the linear term: the magnitudes of the three kinds
    # summed, and of the entries as stored, and each equation's part to
    # ground, kind by kind in magnitude
    rowptr::I
    colind::I
    mag::V
    kabs::V
    ground::V
    # per unknown the equation which determines it, the one with its
    # largest coefficient, and one over that coefficient
    pivotrow::I
    invpivot::V
    # the connected part of the circuit each equation belongs to, and
    # their number
    part::Vector{Int}
    nparts::Int
    # the equations and unknowns up to this index are a node's, whose
    # elements read differences; the mode count
    nnodal::Int
    nmodes::Int
    source::V
    # the junctions each equation sums, with the magnitudes of their
    # coefficients, and the unknowns each slot of a junction's phase reads
    jptr::J
    jidx::I
    jcoef::V
    slot1::J
    slot2::J
    # the fluxes the phase of a junction is a difference of, a column of
    # slots per junction, and per junction their sum and its current
    slotflux::M
    jflux::V
    jcurrent::V
    # per equation: its currents, the magnitudes its own terms round, those
    # with what its unknowns inherit, and its tolerance
    current::V
    own::V
    rounding::V
    tolerance::V
    # the rounded magnitudes and the tolerance of the equation of each slot
    # of the real residual, views kept for the check of their indices a
    # device makes and waits for when one is taken
    slotrounding::W
    slottolerance::W
    rtol::Float64
    atol::Float64
    roundoff::Float64
    # at the last verdict: the largest ratio of an equation to its
    # tolerance, the largest weight of an equation, and whether the
    # residual of the whole was within the rounding of the whole, without
    # which no verdict of the parts is
    ratio::Base.RefValue{Float64}
    top::Base.RefValue{Float64}
    whole::Base.RefValue{Bool}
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
    plan = sys.nonlineartermplan
    fd = sys.phimatrix
    njj = isempty(fd) ? 0 : size(fd, ndims(fd))
    nslot = njj == 0 ? 1 : length(fd) ÷ njj
    # measured from host arrays of one type each, not from the system, whose
    # type holds the transforms of its tones
    fields = residualmagnitudes(hostsparse(sys.Knm), hostsparse(sys.invLnm),
        hostsparse(sys.Gnm), hostsparse(sys.Cnm),
        Vector{Float64}(abs.(Array(sys.wmodesm.diag))),
        Vector{Float64}(abs.(Array(sys.wmodes2m.diag))),
        Vector{Int}(Array(plan.bptr)),
        njj == 0 ? Int[] : Vector{Int}(Array(plan.bsrc)),
        njj == 0 ? Float64[] : Vector{Float64}(abs.(Array(plan.bcoef))),
        nslot, sn, Int(nnodal), Int(nmodes))
    backend = KernelAbstractions.get_backend(sys.x)
    d = v -> tobackend(backend, v)
    z = (m...) -> d(zeros(Float64, m...))
    inv, rounding, tolerance = d(sys.modelayout.inv), z(n), z(n)
    rs = HBResidualScale(sys, d(fields.rowptr), d(fields.colind), d(fields.mag),
        d(fields.kabs), d(fields.ground), d(fields.pivotrow), d(fields.invpivot),
        fields.part, fields.nparts, Int(nnodal), Int(nmodes), z(n), plan.bptr,
        d(fields.jidx), d(fields.jcoef), plan.cn1, plan.cn2,
        z(nslot, njj), z(njj), z(njj), z(n), z(n), rounding, tolerance,
        view(rounding, inv), view(tolerance, inv), Float64(rtol),
        Float64(atol), Float64(roundoff), Ref(Inf), Ref(0.0), Ref(false))
    return scalesource!(rs, sys.bnm)
end

# What an `HBResidualScale` measures of a system's linear term `K`, its
# three kinds `invL`, `G` and `C` with the magnitudes of their frequencies
# `w` and `w2`, and its junctions, whose coefficients `jcoef` the equations
# sum by `jptr` from the entries `source` of the junctions' spectra, `nslot`
# to a junction: the fields of the same names.
function residualmagnitudes(K::SparseMatrixCSC, invL, G, C, w::Vector{Float64},
        w2::Vector{Float64}, jptr::Vector{Int}, source::Vector{Int},
        jcoef::Vector{Float64}, nslot::Int, sn::Subnetworks, nnodal::Int,
        nmodes::Int)
    n = size(K, 1)
    # the three kinds on the pattern of the linear term, which holds
    # every entry of theirs
    kabs = SparseMatrixCSC(n, n, SparseArrays.getcolptr(K), rowvals(K),
        Vector{Float64}(abs.(nonzeros(K))))
    mag = SparseMatrixCSC(n, n, SparseArrays.getcolptr(K), rowvals(K),
        zeros(Float64, nnz(K)))
    ground = zeros(Float64, n)
    sums = zeros(ComplexF64, n)
    for (A, c) in ((invL, nothing), (G, w), (C, w2))
        kindmagnitudes!(mag, ground, sums, A, c, nnodal)
    end
    jidx = [(q - 1) ÷ nslot + 1 for q in source]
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
    part, nparts = equationparts(kabs, sn.parts, nnodal, nmodes)
    magrows, kabsrows = SparseMatrixCSC(transpose(mag)), SparseMatrixCSC(transpose(kabs))
    return (; rowptr = SparseArrays.getcolptr(kabsrows), colind = rowvals(kabsrows),
        mag = nonzeros(magrows), kabs = nonzeros(kabsrows), ground, pivotrow,
        invpivot = 1 ./ pivot, part, nparts, jidx, jcoef)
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
    copyto!(rs.source, abs.(ComplexF64.(dc) .+ Float64(t) .* ComplexF64.(pump)))
    return rs
end

# an array the host can index: itself, or a copy of a device's
onhost(a::AbstractArray{T,N}) where {T,N} =
    parent(a) isa Array ? a : Base.invokelatest(Array, a)::Array{T,N}

# The modulus of an entry of a state, in double precision: the fluxes and
# scaled currents of a circuit are far from where the squares overflow,
# and `abs`, which guards against it, is most of a row's cost
@inline modulus(z) = sqrt(abs2(ComplexF64(z)))

# The currents and the rounded magnitudes of every equation at the point
# the system holds
function rowscales!(rs::HBResidualScale)
    sys = rs.sys
    backend = KernelAbstractions.get_backend(rs.current)
    if !isempty(rs.jcurrent)
        # a junction's current is the root mean square of its samples
        _ensuresin!(sys)
        td = sys.sintd
        samples = length(td) ÷ length(rs.jcurrent)
        sums = vec(sum(abs2, td; dims = ntuple(identity, ndims(td) - 1)))
        rs.jcurrent .= sqrt.(Float64.(sums) ./ samples)
        foreachitem!(slotfluxitem!, slotfluxkernel!, backend,
            length(rs.slotflux), rs.slotflux, rs.slot1, rs.slot2, sys.x)
        sum!(reshape(rs.jflux, 1, :), rs.slotflux)
    end
    foreachitem!(rowscaleitem!, rowscalekernel!, backend, length(rs.current),
        rs.current, rs.own, rs.source, rs.ground, rs.rowptr, rs.colind,
        rs.mag, sys.x, rs.nnodal, rs.jptr, rs.jidx, rs.jcoef, rs.jcurrent,
        rs.jflux, rs.nmodes)
    return rs
end

# the fluxes slot `q` of the junctions' phases is the difference of
@inline function slotfluxitem!(slotflux, slot1, slot2, x, q)
    @inbounds begin
        p1, p2 = slot1[q], slot2[q]
        slotflux[q] = (iszero(p1) ? 0.0 : modulus(x[p1])) +
            (iszero(p2) ? 0.0 : modulus(x[p2]))
    end
    return nothing
end
@kernel function slotfluxkernel!(slotflux, @Const(slot1), @Const(slot2), @Const(x))
    q = @index(Global)
    slotfluxitem!(slotflux, slot1, slot2, x, q)
end

# equation `i`: the currents of its elements into `s` and the magnitudes
# of its own terms into `e`; a junction's current goes once to each of the
# `share` equations of a node, and into the rounding with the fluxes its
# phase reads
@inline function rowscaleitem!(s, e, source, ground, rowptr, colind, mag, x,
        nnodal, jptr, jidx, jcoef, jcurrent, jflux, share, i)
    @inbounds begin
        xi = x[i]
        axi = modulus(xi)
        a, b = source[i] + ground[i]*axi, source[i]
        for t in rowptr[i]:rowptr[i+1]-1
            j, m = colind[t], mag[t]
            if i == j
                b += m*axi
            else
                xj = x[j]
                axj = modulus(xj)
                b += m*axj
                a += m*(i <= nnodal && j <= nnodal ? modulus(xj - xi) : axj)
            end
        end
        for t in jptr[i]:jptr[i+1]-1
            j, c = jidx[t], jcoef[t]
            a += c*jcurrent[j]/share
            b += c*(jcurrent[j] + jflux[j])
        end
        s[i], e[i] = a, b
    end
    return nothing
end
@kernel function rowscalekernel!(s, e, @Const(source), @Const(ground),
        @Const(rowptr), @Const(colind), @Const(mag), @Const(x), nnodal,
        @Const(jptr), @Const(jidx), @Const(jcoef), @Const(jcurrent),
        @Const(jflux), share)
    i = @index(Global)
    rowscaleitem!(s, e, source, ground, rowptr, colind, mag, x, nnodal, jptr,
        jidx, jcoef, jcurrent, jflux, share, i)
end

# the rounding of equation `i`, its own magnitudes and what it inherits
# through the unknowns it reads from the equations which determine them,
# after every term of every equation's own is in
@inline function inherititem!(rounding, own, rowptr, colind, kabs, pivotrow,
        invpivot, i)
    @inbounds begin
        h = own[i]
        for t in rowptr[i]:rowptr[i+1]-1
            j = colind[t]
            p = pivotrow[j]
            (p == 0 || p == i) && continue
            h += kabs[t]*(own[p]*invpivot[j])
        end
        rounding[i] = h
    end
    return nothing
end
@kernel function inheritkernel!(rounding, @Const(own), @Const(rowptr),
        @Const(colind), @Const(kabs), @Const(pivotrow), @Const(invpivot))
    i = @index(Global)
    inherititem!(rounding, own, rowptr, colind, kabs, pivotrow, invpivot, i)
end
function inheritrounding!(rs::HBResidualScale)
    foreachitem!(inherititem!, inheritkernel!,
        KernelAbstractions.get_backend(rs.own), length(rs.own), rs.rounding,
        rs.own, rs.rowptr, rs.colind, rs.kabs, rs.pivotrow, rs.invpivot)
    return rs
end

# the squares, part by part, of the entries of `F` and of the magnitudes
# every equation rounds
function partsquares(rs::HBResidualScale, F)
    over, rounded = zeros(rs.nparts), zeros(rs.nparts)
    e, inv = onhost(rs.rounding), rs.sys.modelayout.inv
    @inbounds for c in eachindex(e)
        rounded[rs.part[c]] += e[c]^2
    end
    @inbounds for p in eachindex(inv)
        over[rs.part[inv[p]]] += abs2(Float64(F[p]))
    end
    return over, rounded
end

# Every part within its rounding has the whole within the sum of theirs, so
# the parts are summed, on the host, only where the whole is, near the end
# of an iteration.
function rowsatrounding(rs::HBResidualScale, F::AbstractVector{<:Real})
    rs.whole[] || return false
    return squaresatrounding(partsquares(rs, onhost(F))..., rs.roundoff)
end
squaresatrounding(over, rounded, roundoff) =
    all(i -> over[i] <= roundoff^2*rounded[i], eachindex(over))

function rowsresolved(rs::HBResidualScale; maxshare = MAXROUNDINGSHARE)
    largest, rounded = zeros(rs.nparts), zeros(rs.nparts)
    driven = falses(rs.nparts)
    nm = rs.nmodes
    current, rounding, source = onhost(rs.current), onhost(rs.rounding), onhost(rs.source)
    @inbounds for g in 1:(length(current) ÷ nm)
        a = 0.0
        for k in (g - 1)*nm + 1:g*nm
            a += current[k]
            rounded[rs.part[k]] = max(rounded[rs.part[k]], rounding[k])
            driven[rs.part[k]] |= source[k] > 0
        end
        p = rs.part[g*nm]
        largest[p] = max(largest[p], a)
    end
    return all(p -> !driven[p] ||
        rs.roundoff*rounded[p] <= maxshare*largest[p], eachindex(largest))
end

# the tolerance of the equations of node `g` from their currents: `rtol` of
# those of the node over the `nm` modes, plus `atol`
@inline function toleranceitem!(tol, s, rtol, atol, nm, g)
    @inbounds begin
        a = 0.0
        for k in (g - 1)*nm + 1:g*nm
            a += s[k]
        end
        for k in (g - 1)*nm + 1:g*nm
            tol[k] = rtol*a + atol
        end
    end
    return nothing
end
@kernel function tolerancekernel!(tol, @Const(s), rtol, atol, nm)
    g = @index(Global)
    toleranceitem!(tol, s, rtol, atol, nm, g)
end
function rowtolerances!(rs::HBResidualScale)
    foreachitem!(toleranceitem!, tolerancekernel!,
        KernelAbstractions.get_backend(rs.current),
        length(rs.current) ÷ rs.nmodes, rs.tolerance, rs.current, rs.rtol,
        rs.atol, rs.nmodes)
    return rs
end

# the verdict of a slot of the real residual from its value `F`, the
# tolerance `t` and the rounded magnitudes `e` of its equation, `(ratio,
# met, atfloor)` with the squares of the value and of the magnitudes and
# the weight of the equation, and the fold of two
@inline function slotverdict(F, t, e, roundoff)
    r, floor = abs(Float64(F)), roundoff*e
    iszero(r) && return (0.0, true, true, 0.0, e^2, max(t, floor))
    floored = r <= floor
    return (r/t, (r <= t) | floored, floored, r^2, e^2, max(t, floor))
end
@inline foldverdict(a, b) =
    (max(a[1], b[1]), a[2] & b[2], a[3] & b[3], a[4] + b[4], a[5] + b[5],
        max(a[6], b[6]))
const CLEARVERDICT = (0.0, true, true, 0.0, 0.0, 0.0)

# the verdict of the real residual `F`
function rowsmet(rs::HBResidualScale, F)
    roundoff = rs.roundoff
    parent(F) isa Array && return hostrowsmet(F, rs.tolerance, rs.rounding,
        rs.sys.modelayout.inv, roundoff)
    return mapreduce((f, t, e) -> slotverdict(f, t, e, roundoff), foldverdict,
        F, rs.slottolerance, rs.slotrounding; init = CLEARVERDICT)
end
function hostrowsmet(F, tol, e, inv, roundoff)
    v = CLEARVERDICT
    @inbounds for p in eachindex(inv)
        c = inv[p]
        v = foldverdict(v, slotverdict(F[p], tol[c], e[c], roundoff))
    end
    return v
end

# The verdict of the residual `F` of the system's equations at the currents
# and the magnitudes in place, `more` the squares of magnitudes other
# equations of the circuit round. The squares of an equation's are counted
# once a slot, which is no less than once.
function verdict!(rs::HBResidualScale, F, more = 0.0)
    inheritrounding!(rs)
    rowtolerances!(rs)
    ratio, met, atfloor, over, rounded, top = rowsmet(rs, F)
    rs.ratio[] = ratio
    rs.top[] = top
    rs.whole[] = over <= rs.roundoff^2*(rounded + more)
    return ratio, met, atfloor
end
function rowverdict(rs::HBResidualScale, F::AbstractVector{<:Real},
        xr::AbstractVector{<:Real})
    setpoint!(rs.sys, xr)
    rowscales!(rs)
    return verdict!(rs, F)
end
rowratio(rs::HBResidualScale, r::AbstractVector{<:Real}) = first(rowsmet(rs, r))

# the entries of the real residual `F` within the rounding of their
# equations set to zero
function roundedrows!(F::AbstractVector{<:Real}, rs::HBResidualScale)
    f = rs.roundoff
    F .= ((r, e) -> abs(Float64(r)) <= f*e ? zero(r) : r).(F, rs.slotrounding)
    return F
end

# the weights of the equations of the system at the last verdict, slot by
# slot, into `d`, as fractions of the largest of them and of `more`,
# floored at `span`, all one where no weight is positive; returns the
# largest, zero in that case
rowweights!(d, rs::HBResidualScale; span = sqrt(eps(real(eltype(d))))) =
    (weights!(d, rs, span, 0.0); d)
function weights!(d, rs::HBResidualScale, span, more)
    f = rs.roundoff
    top = max(rs.top[], more)
    (top > 0 && isfinite(top)) || (fill!(d, 1); return 0.0)
    d .= ((t, e) -> max(max(t, f*e)/top, span)).(rs.slottolerance,
        rs.slotrounding)
    return top
end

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
# of the subsystem's, with the rounding of that coordinate alone: it sums
# no currents, and the rounding of its part is none of its.
struct CanonicalResidualScale{R<:HBResidualScale,W,I<:AbstractVector{Int}}
    inner::R
    work::W
    vcurrent::Vector{Float64}
    vrounding::Vector{Float64}
    # the part of each transport equation, that of its component's nodes
    vpart::Vector{Int}
    # the equations of the zero frequency entries, where the scale lives
    dcrows::I
end
function CanonicalResidualScale(inner::HBResidualScale, work)
    vpart = [inner.part[(last(nodes) - 2)*inner.nmodes + 1]
        for nodes in work.transport.plan.components]
    dcrows = tobackend(KernelAbstractions.get_backend(inner.current),
        inner.sys.modelayout.inv[work.layout.dcpos])
    return CanonicalResidualScale(inner, work, zeros(work.layout.nvdc),
        zeros(work.layout.nvdc), vpart, dcrows)
end

scalesource!(cs::CanonicalResidualScale, args...) =
    (scalesource!(cs.inner, args...); cs)
function rowweights!(d, cs::CanonicalResidualScale; span = sqrt(eps(real(eltype(d)))))
    rs, L = cs.inner, cs.work.layout
    w = [max(transporttolerance(cs, i), rs.roundoff*cs.vrounding[i]) for i in 1:L.nvdc]
    top = weights!(internalpart(d, L), rs, span, maximum(w; init = 0.0))
    w .= iszero(top) ? 1.0 : max.(w ./ top, span)
    copyto!(view(d, voltagerange(L)), convert(Vector{eltype(d)}, w))
    return d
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

# the canonical terms added to the scales of the inner system at the
# canonical state `u`: those of the zero frequency equations are read to
# the host and written back, the rest of the system staying where it is
function canonicalscales!(cs::CanonicalResidualScale, u::AbstractVector)
    rs, work = cs.inner, cs.work
    L = work.layout
    s, e = Array(rs.current[cs.dcrows]), Array(rs.own[cs.dcrows])
    t = work.transport
    window = convert(Vector{Float64}, Array(u[work.window]))
    v = window[L.ndc + 1:end]
    # the resistors' currents in the zero frequency equations of the nodes
    vn = t.plan.lift*v
    pairterms!(s, e, t.plan.conductance, vn, identity)
    # the transport equations
    sv, ev = cs.vcurrent, cs.vrounding
    sv .= t.jscale
    ev .= t.jscale
    pairterms!(sv, ev, t.Y, v, identity)
    uw(k) = abs(window[k])
    br = work.blockrows
    if !isnothing(br)
        for (b, d) in enumerate(br.descriptors)
            idx = br.currentindex[b]
            sc, rc = br.signalcomponent[b], br.refcomponent[b]
            for p in eachindex(idx), q in eachindex(idx)
                a = abs(d.C0[p, q])*uw(idx[q]) + abs(d.B0[p, q]*br.scale)*
                    abs(_vof(v, sc[q]) - _vof(v, rc[q]))
                c = idx[p]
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
            lr, b = idx[pn.rows[j]], uw(idx[pn.cols[j]])
            if lr <= L.ndc
                s[lr], e[lr] = a, b
            else
                sv[lr - L.ndc], ev[lr - L.ndc] = a, b
            end
        end
    end
    view(rs.current, cs.dcrows) .= tobackend(KernelAbstractions.get_backend(rs.own), s)
    view(rs.own, cs.dcrows) .= tobackend(KernelAbstractions.get_backend(rs.own), e)
    return cs
end

# the residuals of the transport equations, on the host
transportresidual(cs::CanonicalResidualScale, F) =
    convert(Vector{Float64}, Array(view(F, voltagerange(cs.work.layout))))
# the tolerance of transport equation `i`
transporttolerance(cs::CanonicalResidualScale, i) =
    cs.inner.rtol*cs.vcurrent[i] + cs.inner.atol

function rowverdict(cs::CanonicalResidualScale, F::AbstractVector{<:Real},
        u::AbstractVector{<:Real})
    rs, L = cs.inner, cs.work.layout
    setpoint!(rs.sys, internalpart(u, L))
    rowscales!(rs)
    Base.invokelatest(canonicalscales!, cs, u)
    ratio, met, atfloor = verdict!(rs, internalpart(F, L),
        sum(abs2, cs.vrounding; init = 0.0))
    for (i, f) in enumerate(transportresidual(cs, F))
        a = slotverdict(f, transporttolerance(cs, i), cs.vrounding[i], rs.roundoff)
        ratio, met, atfloor = max(ratio, a[1]), met & a[2], atfloor & a[3]
    end
    rs.ratio[] = ratio
    return ratio, met, atfloor
end

function rowratio(cs::CanonicalResidualScale, r::AbstractVector{<:Real})
    ratio = rowratio(cs.inner, internalpart(r, cs.work.layout))
    for (i, f) in enumerate(transportresidual(cs, r))
        iszero(f) || (ratio = max(ratio, abs(f)/transporttolerance(cs, i)))
    end
    return ratio
end

# the canonical equations beyond the system's within the rounding of
# their own terms set to zero as well
function roundedrows!(F::AbstractVector{<:Real}, cs::CanonicalResidualScale)
    L = cs.work.layout
    roundedrows!(internalpart(F, L), cs.inner)
    r = transportresidual(cs, F)
    r[abs.(r) .<= cs.inner.roundoff .* cs.vrounding] .= 0
    copyto!(view(F, voltagerange(L)), convert(Vector{eltype(F)}, r))
    return F
end

# the transport equations share the rounding of their part, so that one of
# a component at rest, whose own terms vanish, ends at that of the currents
# beside it; one which meets its own tolerance adds no residual
function rowsatrounding(cs::CanonicalResidualScale, F::AbstractVector{<:Real})
    rs = cs.inner
    rs.whole[] || return false
    L = cs.work.layout
    Fh = onhost(F)
    over, rounded = partsquares(rs, Fh)
    @inbounds for i in 1:L.nvdc
        r, e = abs(Float64(Fh[L.rdim + i])), cs.vrounding[i]
        rounded[cs.vpart[i]] += e^2
        r <= max(transporttolerance(cs, i), rs.roundoff*e) ||
            (over[cs.vpart[i]] += r^2)
    end
    return squaresatrounding(over, rounded, rs.roundoff)
end
