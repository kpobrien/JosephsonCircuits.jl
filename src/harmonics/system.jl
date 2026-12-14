# The harmonic balance system at a point: the residual, the Jacobian-vector
# and Hessian-vector products through the transforms, the assembled real and
# complex Jacobians, and rebinding to new component values.

"""
    HBSystem

Everything needed to evaluate the harmonic balance nonlinear system and its
derivatives at a point: the linear term matrices, the Josephson junction
data, the frequency domain packing maps and Fourier transform plans, the
real representation layout, optional precomputed Jacobian assembly plans,
and preallocated workspaces.

Set the evaluation point with [`setpoint!`](@ref), then evaluate any of:

- [`residual!`](@ref): the residual `F(x) = B(sin.(A*x)) + K*x - b`,
- [`jacobianvectorproduct!`](@ref): the exact matrix-free Jacobian-vector
  product `J(x)*v = B(cos.(A*x) .* (A*v)) + K*v`,
- [`hessianvectorproduct!`](@ref): the exact matrix-free second directional
  derivative `H(x)[v, w] = B(-sin.(A*x) .* (A*v) .* (A*w))`,
- [`jacobian!`](@ref): the assembled complex (holomorphic) or exact real
  Jacobian via the precomputed plans,

where `A` is the linear map from the unknowns to the time domain branch
fluxes on the Josephson junctions, `B` the linear map from a time domain
signal back to the node vector, and `K` the frequency dependent linear
terms. Each entry point evaluates in the complex representation or in the
equivalent real one, whichever the element type of the output (and
direction) vectors is, so the same object serves the [`Newton`](@ref) and
[`NewtonKrylov`](@ref) methods of [`hbnlsolve`](@ref), which solve the real
system, and the complex representation `debugJacobian` returns.

The time domain branch fluxes and the pointwise sine and cosine at the
current point are cached, so repeated products at the same point (eg. the
many Jacobian-vector products of a Krylov solve) cost only two Fourier
transforms and the linear term each.

Every field the evaluations read is typed by a parameter of the struct,
and the loops are behind function barriers which specialize on the concrete
argument types. The Jacobian assembly plans are held untyped, so that the
type of a system, and everything compiled for it, is the same whichever
method's plans it holds; an assembly reaches its plan through one dynamic
dispatch.
The workspaces of the residual and the matrix-free products are
parameterized on their array types rather than fixed to `Array`, so they can
live on whichever KernelAbstractions backend the system was built for.
"""
struct HBSystem{TR,TinvL,TG,TC,TWm,TK,Tb,TLjb,TLjbm,TLm,TIP,TFP,TNP,TVC,TVR,TAC,TAR,TAM,TAB}
    # linear term matrices and source vector (complex representation, scaled
    # by Lscale, conjugated for negative frequency modes with conjnegfreq!)
    Rbnm::TR
    invLnm::TinvL
    Gnm::TG
    Cnm::TC
    wmodesm::TWm
    wmodes2m::TWm
    # the frequency dependent linear terms collapsed into a single matrix,
    # K = invLnm + im*Gnm*wmodesm - Cnm*wmodes2m. The mode frequencies move
    # only between solves, when the system is rebound, so this is formed
    # there rather than at every residual and Jacobian-vector product. The
    # individual matrices are retained because the Jacobian assembly plans
    # scatter them separately, with the current frequencies, at assembly
    # time.
    Knm::TK
    # the source vector, on the backend: the complex representation residual
    # subtracts it from a vector which lives there, so it cannot stay on the
    # host the way it was handed in. bnmr below is the same vector in the
    # real representation and moves with it.
    bnm::Tb
    # Josephson junction data, the system's own copies: `rebind!` writes
    # into them, and a caller refilling the vectors it handed in (a cache
    # at its next point) does not reach a system built on them
    Ljb::TLjb
    Ljbm::TLjbm
    Lscale::TLm
    # frequency domain packing and Fourier transform plans
    freqindexmap::Vector{Int}
    conjsourceindices::Vector{Int}
    conjtargetindices::Vector{Int}
    irfftplan::TIP
    rfftplan::TFP
    # real mode layout
    modelayout::ModeLayout
    # optional precomputed Jacobian assembly plans, untyped (see above)
    realjacobianplan::Any
    complexjacobianplan::Any
    # the precomputed, device-generic plan for the two linear maps which
    # surround the pointwise time domain nonlinearity, used by the real
    # representation entry points
    nonlineartermplan::TNP
    # the source vector in the equivalent real representation, formed once
    # so the residual subtracts it as a plain vector operation
    bnmr::TVR
    # the current point (set with setpoint!), in both representations
    x::TVC
    xr::TVR
    # cached time domain branch fluxes and pointwise nonlinearities at the
    # current point
    phitd::TAR
    sintd::TAR
    costd::TAR
    sincurrent::Base.RefValue{Bool}
    coscurrent::Base.RefValue{Bool}
    # the negative of the second derivative of the relation at the point,
    # which the Hessian and the derivative of the linearized system with
    # respect to the operating point are written in. The sinusoidal
    # relation has `-f'' = sin`, so that case reads `sintd` and this array
    # is empty; a polynomial one fills it.
    negsecondtd::TAR
    negsecondcurrent::Base.RefValue{Bool}
    # the third derivative of the relation at the point, `-cos` for the
    # Josephson one, which the trilinear form of the problem interface
    # takes; empty for the Josephson relation, whose caller reads `-costd`
    thirdtd::TAR
    thirdcurrent::Base.RefValue{Bool}
    # the current-phase relation of every junction. The empty table is
    # every junction sinusoidal, which is every circuit that does not ask
    # for another, and the evaluations then take `sin` and `cos` directly.
    # Held as a table rather than as `nothing` so that the type
    # of a system, and with it everything compiled for it, does not depend
    # on what the circuit holds.
    relations::JunctionRelations{TAM,TAB}
    # workspaces: `phimatrix` is the frequency domain scratch of every
    # residual and product
    phimatrix::TAC
    dirtd::TAR
    dirtd2::TAR
    worktd::TAR
    # the Fourier coefficients of cos(phi(t)) at the current point, which
    # the Jacobian assemblies read, in a buffer of their own so that no
    # product between an update and an assembly can overwrite them;
    # `cosfdcurrent` says whether they are those of the current point
    cosfd::TAC
    cosfdcurrent::Base.RefValue{Bool}
    # the count of the rebinds of the values, shared by the system a rebind
    # returns, so that what keeps a copy of the values (the device factors'
    # linear part and junction coefficients) knows they moved under it
    generation::Base.RefValue{Int}
end

"""
    HBSystem(Rbnm, invLnm, Gnm, Cnm, wmodesm, wmodes2m, bnm, Ljb,
        Ljbm, Lscale, Nbranches, freqindexmap, conjsourceindices, conjtargetindices,
        phimatrix, phimatrixtd, irfftplan, rfftplan, modelayout,
        realjacobianplan, complexjacobianplan, backend = CPU();
        relations = nothing)

Construct an [`HBSystem`](@ref) from the ingredients assembled by
[`hbnlsolve`](@ref), allocating the workspaces. `phimatrix` and
`phimatrixtd` are adopted as the frequency domain and one of the time domain
workspaces. `realjacobianplan` and `complexjacobianplan` may be `nothing`,
in which case the corresponding [`jacobian!`](@ref) method is unavailable.
`backend` is the KernelAbstractions backend on which the index mapped
kernels run and on which the plan and the workspaces of the residual and the
matrix-free products are allocated; `CPU()` is the default and the reference.
`phimatrix` and `phimatrixtd` are adopted as given, so pass them already on
the backend, and the time domain workspaces derived from them with `similar`
follow.
`relations` are the [`JunctionRelations`](@ref) of the junctions, or
`nothing` when every one of them is the sinusoidal Josephson relation, for
which the evaluations take `sin` and `cos` directly. They are moved to the
backend and to the working precision here, and the cache of the second
derivative is allocated only when there is one to hold.
"""
function HBSystem(Rbnm, invLnm, Gnm, Cnm, wmodesm, wmodes2m, bnm,
    Ljb, Ljbm, Lscale, Nbranches, freqindexmap, conjsourceindices, conjtargetindices,
    phimatrix, phimatrixtd, irfftplan, rfftplan, modelayout,
    realjacobianplan, complexjacobianplan, backend = CPU();
    relations = nothing)

    n = size(Rbnm, 2)
    # the working precision of everything the residual and the matrix-free
    # products touch is the one of the frequency domain array handed in, so
    # allocating `phimatrix` as Complex{Float32} carries the whole evaluation
    # path to Float32. The host side linear term matrices are left as they
    # were: they are only read by the assembly plan builders, which run on
    # the host at plan time and write into a matrix of their own element
    # type; the assembly itself runs on the backend.
    TF = real(eltype(phimatrix))
    # collapse the frequency dependent linear terms into a single matrix. the
    # mode frequencies move only between solves, at a rebind, so the three
    # sparse products and the two diagonal scalings are done here and at
    # each rebind instead of at every evaluation.
    Knm = linearterm(invLnm, Gnm, Cnm, wmodesm, wmodes2m, TF)
    # the index maps of the two linear maps which surround the pointwise time
    # domain nonlinearity, built once here
    nonlineartermplan = plannonlinearterm(Rbnm, Ljb, Lscale, Nbranches,
        freqindexmap, conjsourceindices, conjtargetindices, phimatrix, Knm,
        modelayout, backend)
    # both representations of the source vector live on the backend, as the
    # system's own copies: `rebind!` and a drive scaling write into them.
    # The junction vectors are copied for the same reason.
    return HBSystem(Rbnm, invLnm, Gnm, Cnm, wmodesm, wmodes2m, Knm,
        tobackend(backend, Vector{Complex{TF}}(bnm)),
        copy(Ljb), copy(Ljbm), Lscale, freqindexmap, conjsourceindices,
        conjtargetindices, irfftplan, rfftplan, modelayout,
        realjacobianplan, complexjacobianplan, nonlineartermplan,
        tobackend(backend, convert(Vector{TF},
            complex_to_real(bnm, modelayout.isreal))),
        # no point is held until one is set
        tobackend(backend, fill(Complex{TF}(NaN), n)),
        tobackend(backend, fill(TF(NaN), modelayout.rdim)),
        similar(phimatrixtd), similar(phimatrixtd), similar(phimatrixtd),
        Ref(false), Ref(false),
        # the second derivative is cached only where it is not the sine
        isnothing(relations) ? similar(phimatrixtd, ntuple(_ -> 0,
            ndims(phimatrixtd))) : similar(phimatrixtd),
        Ref(false),
        isnothing(relations) ? similar(phimatrixtd, ntuple(_ -> 0,
            ndims(phimatrixtd))) : similar(phimatrixtd),
        Ref(false), torelations(relations, phimatrixtd),
        phimatrix, similar(phimatrixtd), similar(phimatrixtd), phimatrixtd,
        similar(phimatrix), Ref(false), Ref(0))
end

# the structure of two sparse matrices, compared exactly: a value which
# moved under a fixed structure is a refresh, and one which moved the
# structure is a new system
function samestructure(A::SparseMatrixCSC, B::SparseMatrixCSC)
    return size(A) == size(B) &&
        SparseArrays.getcolptr(A) == SparseArrays.getcolptr(B) &&
        rowvals(A) == rowvals(B)
end

"""
    rebind!(sys::HBSystem, invLnm, Gnm, Cnm, bnm, Ljb, Ljbm, Lscale;
        maps::ValueMaps, relations, realjacobianplan = sys.realjacobianplan,
        complexjacobianplan = sys.complexjacobianplan)

The same system at new component values: the linear term matrices, the
source, the junction inductances, the coefficients of the junctions'
current-phase relations and the scale are replaced by the new ones, in
place where the arrays live and by a new struct sharing them where a
scalar does. The mode frequencies are read from the diagonals the system
holds, which a solve at other tone frequencies rewrites in place before
the rebind (see [`HBReuse`](@ref)). The transforms, the index maps, the kernels and every
workspace stay, and the values are written through `maps`, the
[`ValueMaps`](@ref) of the system, so what it allocates is the two
temporaries of the source vector, the junction length vectors of the
refreshed coefficients, and the temporaries of the relations. `relations`
are the new [`JunctionRelations`](@ref) on the host, or `nothing` when
every junction is sinusoidal, as the constructor takes them.

The structure must not have moved: a sparse pattern which differs from the
one the system was built on is refused, because the plans are built on the
pattern and a value which moves it is a new circuit and not a new point.
So are relations of another shape, a junction which turned from the
sinusoidal relation to a polynomial one or back, or a polynomial of
another degree, whose tables and workspaces the system was not built with.

The assembly plans of the Jacobians hold the gathered linear term and, in
their [`JunctionStructure`](@ref), `Lscale/Lj`; a plan the system holds is
refreshed to the new values here, and a plan passed as `realjacobianplan`
or `complexjacobianplan`, built for the new values by a solve which needs
a Jacobian the system did not hold, is installed instead.
"""
function rebind!(sys::HBSystem, invLnm, Gnm, Cnm, bnm, Ljb, Ljbm, Lscale;
        maps::ValueMaps, relations,
        realjacobianplan = sys.realjacobianplan,
        complexjacobianplan = sys.complexjacobianplan)
    for (old, new, what) in ((sys.invLnm, invLnm, "inverse inductance"),
            (sys.Gnm, Gnm, "conductance"), (sys.Cnm, Cnm, "capacitance"))
        samestructure(old, new) || throw(ArgumentError(
            lazy"the $(what) matrix changed its sparse structure between points, which a reused system cannot follow; build a new one."))
        copyto!(nonzeros(old), nonzeros(new))
    end
    (Ljb.nzind == sys.Ljb.nzind && Ljbm.nzind == sys.Ljbm.nzind) ||
        throw(ArgumentError("the junctions changed between points, which a reused system cannot follow; build a new one."))
    copyto!(sys.Ljb.nzval, Ljb.nzval)
    copyto!(sys.Ljbm.nzval, Ljbm.nzval)
    rel = rebindrelations!(sys.relations, relations)
    TF = real(eltype(sys.phimatrix))
    linearterm!(sys.Knm, maps, sys.invLnm, sys.Gnm, sys.Cnm, sys.wmodesm,
        sys.wmodes2m)
    refreshvalues!(sys.nonlineartermplan, maps, sys.Knm, sys.Ljb, Lscale)
    # the plans the system keeps follow the values; every plan's junction
    # structure is refreshed, harmlessly twice when two plans share one
    if !isnothing(realjacobianplan) && realjacobianplan === sys.realjacobianplan
        refreshvalues!(realjacobianplan, sys.invLnm, sys.Gnm, sys.Cnm,
            sys.wmodesm, sys.wmodes2m, sys.Ljb, Lscale)
    end
    if !isnothing(complexjacobianplan) && complexjacobianplan === sys.complexjacobianplan
        refreshvalues!(complexjacobianplan, sys.invLnm, sys.Gnm, sys.Cnm,
            sys.wmodesm, sys.wmodes2m, sys.Ljb, Lscale)
    end
    copyto!(sys.bnm, convert(Vector{Complex{TF}}, bnm))
    copyto!(sys.bnmr, convert(Vector{TF},
        complex_to_real(bnm, sys.modelayout.isreal)))
    # nothing evaluated at the old values is kept; the branch fluxes at the
    # held point depend on the point alone and stay with it
    invalidate!(sys)
    sys.generation[] += 1
    return HBSystem(sys.Rbnm, sys.invLnm, sys.Gnm, sys.Cnm, sys.wmodesm,
        sys.wmodes2m, sys.Knm, sys.bnm, sys.Ljb, sys.Ljbm, Lscale,
        sys.freqindexmap, sys.conjsourceindices, sys.conjtargetindices,
        sys.irfftplan, sys.rfftplan, sys.modelayout, realjacobianplan,
        complexjacobianplan, sys.nonlineartermplan, sys.bnmr, sys.x,
        sys.xr, sys.phitd, sys.sintd, sys.costd, sys.sincurrent,
        sys.coscurrent, sys.negsecondtd, sys.negsecondcurrent,
        sys.thirdtd, sys.thirdcurrent, rel, sys.phimatrix, sys.dirtd,
        sys.dirtd2, sys.worktd, sys.cosfd, sys.cosfdcurrent, sys.generation)
end

# the relations `new` (host, or `nothing` for every junction sinusoidal)
# written into the table `r` a system holds, in its precision and on its
# backend; a table of another shape is refused
function rebindrelations!(r::JunctionRelations, new)
    if isnothing(new)
        allsinusoidal(r) && return r
    elseif size(r.value) == size(new.value) &&
            Array(r.polynomialjunctions) == Array(new.polynomialjunctions)
        # the same junctions are polynomial and of the same degree, so only
        # the coefficients move
        T = eltype(r.value)
        for (a, b) in ((r.value, new.value), (r.derivative, new.derivative),
                (r.negsecond, new.negsecond), (r.third, new.third))
            copyto!(a, convert(Matrix{T}, b))
        end
        return r
    end
    throw(ArgumentError("the junctions' current-phase relations changed their kind or their degree between points, which a reused system cannot follow; build a new one."))
end

"""
    workspacetwin(sys::HBSystem)

A system which shares with `sys` everything its evaluations only read -- the
linear term, the junction data, the source, the maps, the transform plans,
the nonlinear term plan and the junction relations -- and has a point and
workspaces of its own, and no Jacobian assembly plans. Evaluating the twin
writes nothing `sys` reads, so twins of one system serve calls which
evaluate it at the same time; neither may be rebound (see [`rebind!`](@ref)),
which would move the shared values under the other.
"""
function workspacetwin(sys::HBSystem)
    return HBSystem(sys.Rbnm, sys.invLnm, sys.Gnm, sys.Cnm, sys.wmodesm,
        sys.wmodes2m, sys.Knm, sys.bnm, sys.Ljb, sys.Ljbm, sys.Lscale,
        sys.freqindexmap, sys.conjsourceindices, sys.conjtargetindices,
        sys.irfftplan, sys.rfftplan, sys.modelayout, nothing, nothing,
        sys.nonlineartermplan, sys.bnmr, fill!(similar(sys.x), NaN),
        fill!(similar(sys.xr), NaN),
        similar(sys.phitd), similar(sys.sintd), similar(sys.costd),
        Ref(false), Ref(false), similar(sys.negsecondtd), Ref(false),
        similar(sys.thirdtd), Ref(false), sys.relations,
        similar(sys.phimatrix), similar(sys.dirtd), similar(sys.dirtd2),
        similar(sys.worktd), similar(sys.cosfd), Ref(false), sys.generation)
end

"""
    valuemaps(sys::HBSystem)

The [`ValueMaps`](@ref) of a system, for rebinding it without rebuilding
the plan.
"""
valuemaps(sys::HBSystem) = valuemaps(sys.nonlineartermplan, sys.Knm,
    sys.invLnm, sys.Gnm, sys.Cnm, sys.Rbnm, sys.Ljb, sys.modelayout,
    sys.freqindexmap)

"""
    linearterm!(Knm, maps::ValueMaps, invLnm, Gnm, Cnm, wmodesm, wmodes2m)

[`linearterm`](@ref) in place, through the maps: the same three terms in the
same order, so the values are the ones the allocating form gives.
"""
function linearterm!(Knm::SparseMatrixCSC, maps::ValueMaps, invLnm, Gnm,
        Cnm, wmodesm::Diagonal, wmodes2m::Diagonal)
    knz = nonzeros(Knm)
    lnz, gnz, cnz = nonzeros(invLnm), nonzeros(Gnm), nonzeros(Cnm)
    wm, wm2 = wmodesm.diag, wmodes2m.diag
    ml, mg, mc = maps.ml, maps.mg, maps.mc
    T = eltype(knz)
    @inbounds for j in axes(Knm, 2), t in nzrange(Knm, j)
        v = zero(T)
        iszero(ml[t]) || (v += lnz[ml[t]])
        iszero(mg[t]) || (v += im*(gnz[mg[t]]*wm[j]))
        iszero(mc[t]) || (v -= cnz[mc[t]]*wm2[j])
        knz[t] = v
    end
    return Knm
end

"""
    linearterm(invLnm, Gnm, Cnm, wmodesm::Diagonal, wmodes2m::Diagonal,
        T = Float64)

Collapse the frequency dependent linear terms of the harmonic balance system
into the single sparse matrix of element type `Complex{T}`

    K = invLnm + im*Gnm*wmodesm - Cnm*wmodes2m

so that applying them is one gather over the entries of an output row rather
than three sparse matrix-vector products and two diagonal scalings through
two temporaries. The mode frequency diagonals are fixed for the lifetime of
an [`HBSystem`](@ref), so this is formed once when the system is constructed
and handed to [`plannonlinearterm`](@ref), which stores it transposed in both
representations.

Every stored entry of the three matrices has its place in `K`, a zero valued
one included, so that the structure of `K` is that of the circuit and not of
the values it was formed at, which a system rebound to other values (see
[`rebind!`](@ref)) relies on; only the frequency terms of a zero frequency
column, which vanish whatever the values, are left out.
"""
function linearterm(invLnm, Gnm, Cnm, wmodesm::Diagonal, wmodes2m::Diagonal,
    ::Type{T} = Float64) where {T<:AbstractFloat}
    dg = im .* wmodesm.diag
    dc = .-wmodes2m.diag
    # the element types of `invLnm + Gnm*Diagonal(dg) + Cnm*Diagonal(dc)`
    # summed in that order, stored zeros kept, in one merge of the three
    # columns
    Tg = promote_type(eltype(Gnm), eltype(dg))
    Tc = promote_type(eltype(Cnm), eltype(dc))
    T1 = promote_type(eltype(invLnm), Tg)
    # the zeros the sums start from, a captured type being abstract
    z1, z2 = zero(T1), zero(promote_type(T1, Tc))
    return mergecolumns(Complex{T}, invLnm, Gnm, Cnm) do j, l, g, c
        g = iszero(dg[j]) ? nothing : g
        c = iszero(dc[j]) ? nothing : c
        gs = isnothing(g) ? nothing : g*dg[j]
        cs = isnothing(c) ? nothing : c*dc[j]
        v1 = isnothing(l) ? (isnothing(gs) ? nothing : z1 + gs) :
            z1 + (isnothing(gs) ? l : l + gs)
        return isnothing(v1) ? (isnothing(cs) ? nothing : z2 + cs) :
            z2 + (isnothing(cs) ? v1 : v1 + cs)
    end
end

# The union of the patterns of the sparse matrices `A`, `B` and `C` of one
# size as a matrix of element type `Tv`, its entry in column `j` the value
# of `f(j, a, b, c)` at the entries `a`, `b` and `c` the three hold there,
# `nothing` for one which holds none, not stored where `f` returns
# `nothing`; built in one pass over the three, each column's rows in order
function mergecolumns(f, ::Type{Tv}, A::SparseMatrixCSC, B::SparseMatrixCSC,
    C::SparseMatrixCSC) where Tv
    size(A) == size(B) == size(C) || throw(DimensionMismatch(
        lazy"argument shapes must match"))
    colptr = Vector{Int}(undef, size(A, 2) + 1)
    colptr[1] = 1
    bound = nnz(A) + nnz(B) + nnz(C)
    rowval = Vector{Int}(undef, bound)
    nzval = Vector{Tv}(undef, bound)
    ra, rb, rc = rowvals(A), rowvals(B), rowvals(C)
    k = 1
    @inbounds for j in axes(A, 2)
        p, pend = SparseArrays.getcolptr(A)[j], SparseArrays.getcolptr(A)[j+1]
        q, qend = SparseArrays.getcolptr(B)[j], SparseArrays.getcolptr(B)[j+1]
        r, rend = SparseArrays.getcolptr(C)[j], SparseArrays.getcolptr(C)[j+1]
        while p < pend || q < qend || r < rend
            i = min(p < pend ? Int(ra[p])::Int : typemax(Int),
                q < qend ? Int(rb[q])::Int : typemax(Int),
                r < rend ? Int(rc[r])::Int : typemax(Int))
            a = p < pend && ra[p] == i ? nonzeros(A)[(p += 1) - 1] : nothing
            b = q < qend && rb[q] == i ? nonzeros(B)[(q += 1) - 1] : nothing
            c = r < rend && rc[r] == i ? nonzeros(C)[(r += 1) - 1] : nothing
            v = f(j, a, b, c)
            isnothing(v) && continue
            rowval[k] = i
            nzval[k] = v
            k += 1
        end
        colptr[j+1] = k
    end
    resize!(rowval, k - 1)
    resize!(nzval, k - 1)
    return SparseMatrixCSC(size(A)..., colptr, rowval, nzval)
end

"""
    applyifft!(td::AbstractArray{T}, fd::AbstractArray{Complex{T}}, irfftplan)

The first half of [`applynl!`](@ref): the physical time domain signal `td`
from the frequency domain coefficients `fd`, with the normalization
convention of `applynl!`, so that linear operations can be interleaved
with the pointwise time domain nonlinearities. [`applyfft!`](@ref) is the
other half, and `applynl!` is their composition with a pointwise function
between them. A `nothing` plan (a system with no junctions) is the identity.

NOTE: `applyifft!` may overwrite `fd`.
"""
function applyifft!(td::AbstractArray{T}, fd::AbstractArray{Complex{T}},
    irfftplan) where T
    # the plan is the unnormalized backward transform, which is this
    # convention as it is
    mul!(td, irfftplan, fd)
    return td
end

# a system with no Josephson junctions has nothing to transform, and
# `plan_applynl` gives it no plan; both arrays are empty, so this is the
# identity rather than a special case of the transform
applyifft!(td::AbstractArray{T}, ::AbstractArray{Complex{T}},
    ::Nothing) where T = td

"""
    applyfft!(fd::AbstractArray{Complex{T}}, td::AbstractArray{T}, rfftplan)

The second half of [`applynl!`](@ref): the frequency domain coefficients
`fd` of the time domain signal `td`, the inverse of [`applyifft!`](@ref)
with the same normalization convention. A `nothing` plan is the identity.

The real to complex transform of an out of place plan reads `td` and
leaves it as it was (FFTW and cuFFT alike; only the complex to real
direction of [`applyifft!`](@ref) may destroy its input), so a caller may
hand in a cached time domain array directly.
"""
function applyfft!(fd::AbstractArray{Complex{T}}, td::AbstractArray{T},
    rfftplan) where T
    mul!(fd, rfftplan, td)
    # broadcasting keeps this device generic
    fd .*= fftscale(td)
    return fd
end

# the counterpart of the `applyifft!` method above, for a system with no
# junctions and so no plan
applyfft!(fd::AbstractArray{Complex{T}}, ::AbstractArray{T},
    ::Nothing) where T = fd

# the normalization `1/N` of the forward transform of a time domain array,
# `N` the number of time samples per junction
fftscale(td::AbstractArray) = 1/transformlength(td)
# the number of entries of one junction's transform, the product of every
# dimension of `a` but the last
transformlength(a::AbstractArray) = prod(i -> size(a, i), 1:ndims(a)-1; init = 1)

# the forward transform without its normalization, for a caller which has
# folded `fftscale` into the time domain signal it transforms
applyfftunscaled!(fd::AbstractArray{Complex{T}}, td::AbstractArray{T},
    rfftplan) where T = mul!(fd, rfftplan, td)
applyfftunscaled!(fd::AbstractArray{Complex{T}}, ::AbstractArray{T},
    ::Nothing) where T = fd

"""
    plan_ffttranspose(td::Array{T})

Create the complex transform plan of the transpose of [`applyfft!`](@ref) on
the grid of `td`. Given covectors on the stored frequency domain
coefficients and on their conjugates, placed together on the full spectrum
of the grid as one array `W` ([`fullgridplace`](@ref)), the covector
`alpha` on the time domain samples for which
`sum(alpha .* td) == sum(P .* fd) + sum(Q .* conj.(fd))`, `fd` the
coefficients `applyfft!` stores of any real `td`, is the forward complex
transform of `W` over every dimension but the last, the junction index,
divided by `prod(Nt)`, the normalization of `applyfft!`. This is a forward
transform again, not a new kernel: the discrete Fourier matrix is
symmetric.

A work array the size of the time domain grid is allocated for planning and
discarded; the caller transforms its own arrays. The plan assumes the
alignment every array Julia allocates has, so it serves the per-thread work
arrays each caller allocates; FFTW refuses an array without it rather than
computing on it.
"""
function plan_ffttranspose(td::Array{T}) where T
    work = zeros(Complex{T}, size(td))
    fftplan = FFTW.plan_fft(work, 1:ndims(td)-1; flags = FFTW.ESTIMATE,
        timelimit = Inf)
    return fftplan
end

"""
    fullgridplace(ind, fdims, tdims)

The place on the full spectrum of a grid of time samples of dimensions
`tdims` of its stored Fourier coefficient `ind`, the stored coefficients
having the dimensions `fdims`, and for a negative `ind` that of its
conjugate, the coefficient of the negated frequency. [`applyfft!`](@ref)
stores the non negative harmonics of the first dimension, the only one the
real transform truncates, and every harmonic of the others, each at its own
place on the full spectrum; the negated frequency is at the reflection of
that place in every dimension.
"""
function fullgridplace(ind::Integer, fdims::Dims, tdims::Dims)
    k = Tuple(CartesianIndices(fdims)[abs(ind)])
    if ind < 0
        k = map((kd, n) -> mod(1 - kd, n) + 1, k, tdims)
    end
    return LinearIndices(tdims)[k...]
end

# s .= sin.(x) and c .= cos.(x) in one pass, a loop on the host and a
# kernel on a device
function _applysincos!(s::Array{T}, c::Array{T}, x::Array{T}) where {T}
    @inbounds for i in eachindex(x)
        s[i], c[i] = sincos(x[i])
    end
    return s
end

@kernel function sincoskernel!(s, c, @Const(x))
    i = @index(Global, Linear)
    @inbounds s[i], c[i] = sincos(x[i])
end

function _applysincos!(s, c, x)
    # a kernel launch over nothing fails, and a circuit without junctions
    # has no phases
    isempty(x) && return s
    launch(sincoskernel!(KernelAbstractions.get_backend(x)), s, c, x;
        ndrange = length(x))
    return s
end

# Ensure the cached pointwise current-phase relation, or its derivative,
# of the time domain branch fluxes at the current point is up to date.
#
# A circuit whose junctions are all sinusoidal, which is every circuit that
# does not ask for another relation, takes the sine and the cosine together
# in one pass over the whole array whichever is asked for first: a point
# which is kept needs both, the residual the sine and the Jacobian the
# cosine, and one pass costs little more than either. A circuit which does
# ask evaluates every junction's polynomial by Horner along the junction
# axis, each when it is asked for.
function _ensuresin!(sys::HBSystem)
    if !sys.sincurrent[]
        r = sys.relations
        if allsinusoidal(r)
            _ensuresincos!(sys)
        else
            applyrelationlast!(sys.sintd, sys.phitd, r.value, r, sin)
            sys.sincurrent[] = true
        end
    end
    return sys
end

function _ensurecos!(sys::HBSystem)
    if !sys.coscurrent[]
        r = sys.relations
        if allsinusoidal(r)
            _ensuresincos!(sys)
        else
            applyrelationlast!(sys.costd, sys.phitd, r.derivative, r, cos)
            sys.coscurrent[] = true
        end
    end
    return sys
end

function _ensuresincos!(sys::HBSystem)
    _applysincos!(sys.sintd, sys.costd, sys.phitd)
    sys.sincurrent[] = true
    sys.coscurrent[] = true
    return sys
end

# The array holding the negative of the second derivative of the relation
# at the point, which is what the Hessian and the derivative of the
# linearized system multiply. The sinusoidal relation has `-f'' = sin`, so
# that case returns the cached sine and allocates nothing.
function _negsecond!(sys::HBSystem)
    r = sys.relations
    if allsinusoidal(r)
        _ensuresin!(sys)
        return sys.sintd
    end
    if !sys.negsecondcurrent[]
        applyrelationlast!(sys.negsecondtd, sys.phitd, r.negsecond, r, sin)
        sys.negsecondcurrent[] = true
    end
    return sys.negsecondtd
end

# The array holding the third derivative of the relation at the point, for
# a circuit which has a polynomial one. The Josephson relation has
# `f''' = -cos`, which its caller reads from the cached cosine instead, so
# this is never called for it.
function _third!(sys::HBSystem)
    r = sys.relations
    if !sys.thirdcurrent[]
        applyrelationlast!(sys.thirdtd, sys.phitd, r.third, r, x -> -cos(x))
        sys.thirdcurrent[] = true
    end
    return sys.thirdtd
end

"""
    setpoint!(sys::HBSystem, x::AbstractVector)

Set the point at which [`residual!`](@ref), [`jacobianvectorproduct!`](@ref),
[`hessianvectorproduct!`](@ref) and [`jacobian!`](@ref) evaluate the
harmonic balance nonlinear system, and cache the time domain branch fluxes
there. Accepts the complex vector of node fluxes or the equivalent real
representation, dispatched on the element type. Returns `sys`.

A point equal to the one the system holds, handed in as an array of the
type the system holds it in or as a view of one (as the evaluations of the
canonical state with direct current hand it in), is not set again: the
branch fluxes and every evaluation cached at it (the sine, the cosine and
its transform) stay. A solver resynchronizing the system after a step, or a
preconditioner setting the point it is rebuilt at, pays an O(n) comparison
rather than a transform. The point a system is built with is `NaN`, which no
point equals.
"""
setpoint!(sys::HBSystem, x::AbstractVector{<:Complex}) =
    heldpoint(sys.x, x) ? sys : newpoint!(sys, x)
setpoint!(sys::HBSystem, xr::AbstractVector{<:Real}) =
    heldpoint(sys.xr, xr) ? sys : newpoint!(sys, xr)

# The point `x` set as `setpoint!` sets it, without the comparison with the
# held one, for a caller which has just made the point (a start, or a trial
# of a line search), which the comparison, a read back on a device, would
# find new. A point equal to the held one is transformed again, to the same
# branch fluxes.
function newpoint!(sys::HBSystem, x::AbstractVector{<:Complex})
    copyto!(sys.x, x)
    applycomplextoreal!(sys.xr, sys.nonlineartermplan, sys.x)
    return _setpoint!(sys, sys.x)
end
function newpoint!(sys::HBSystem, xr::AbstractVector{<:Real})
    copyto!(sys.xr, xr)
    applyrealtocomplex!(sys.x, sys.nonlineartermplan, sys.xr)
    return _setpoint!(sys, sys.xr)
end

# whether `x` is the point `held`, compared by value where `x` is held in an
# array of the held one's type, and so on its backend: the array itself or
# a view of one, which `parent` sees through
heldpoint(held, x) = typeof(held) === typeof(parent(x)) && held == x

# the time domain branch fluxes at the point, from the forward map of the
# plan in the representation `z` is in
function _setpoint!(sys::HBSystem, z::AbstractVector)
    applyforwardterm!(sys.phimatrix, sys.nonlineartermplan, z)
    applyifft!(sys.phitd, sys.phimatrix, sys.irfftplan)
    return invalidate!(sys)
end

# mark every evaluation cached at the point out of date
function invalidate!(sys::HBSystem)
    sys.sincurrent[] = false
    sys.coscurrent[] = false
    sys.negsecondcurrent[] = false
    sys.thirdcurrent[] = false
    sys.cosfdcurrent[] = false
    return sys
end

"""
    residual!(F::AbstractVector, sys::HBSystem)

Evaluate the residual of the harmonic balance nonlinear system,
`F = B(sin.(A*x)) + K*x - b`, at the point set with [`setpoint!`](@ref), in
place. Dispatches on the element type of `F`: a complex vector receives the
complex representation and a real vector the equivalent real representation.
"""
function residual!(F::AbstractVector, sys::HBSystem)
    _ensuresin!(sys)
    applyfft!(sys.phimatrix, sys.sintd, sys.rfftplan)
    # the backward map of the plan writes the node vector in the
    # representation of `F` and adds the linear term in the same pass
    applybackwardterm!(F, sys.nonlineartermplan, sys.phimatrix,
        _point(sys, F))
    F .-= _source(sys, F)
    return F
end

# the point and the source vector in the representation of a vector
_point(sys::HBSystem, ::AbstractVector{<:Complex}) = sys.x
_point(sys::HBSystem, ::AbstractVector{<:Real}) = sys.xr
_source(sys::HBSystem, ::AbstractVector{<:Complex}) = sys.bnm
_source(sys::HBSystem, ::AbstractVector{<:Real}) = sys.bnmr

"""
    jacobianvectorproduct!(Jv::AbstractVector, sys::HBSystem,
        v::AbstractVector)

Evaluate the exact matrix-free Jacobian-vector product of the harmonic
balance nonlinear system, `J(x)*v = B(cos.(A*x) .* (A*v)) + K*v`, at the
point set with [`setpoint!`](@ref), in place. Dispatches on the element
types: complex vectors receive the complex representation and real vectors
the equivalent real representation, for which the product equals the
assembled real Jacobian ([`jacobian!`](@ref)) applied to `vr` up to floating
point roundoff, including the self-conjugate (eg. DC) modes. Each product
costs two Fourier transforms and the linear term; the time domain cosine is
cached across products at the same point. Suitable as the operator for
Krylov methods.
"""
function jacobianvectorproduct!(Jv::AbstractVector, sys::HBSystem,
    v::AbstractVector)
    _ensurecos!(sys)
    plan = sys.nonlineartermplan
    applyforwardterm!(sys.phimatrix, plan, v)
    applyifft!(sys.dirtd, sys.phimatrix, sys.irfftplan)
    _scaledproduct!(sys.worktd, fftscale(sys.worktd), sys.costd, sys.dirtd)
    applyfftunscaled!(sys.phimatrix, sys.worktd, sys.rfftplan)
    applybackwardterm!(Jv, plan, sys.phimatrix, v)
    return Jv
end

# out .= a .* b .* s and out .= a .* b .* c .* s behind function barriers:
# the time domain product of a matrix-free product, with the normalization
# `s` of the forward transform which follows it folded in (and its sign,
# where the product is negated), so that the transform needs no pass of its
# own. Only the backward map reads the transformed product. A device's
# arrays take one broadcast; those of the host one loop over their linear
# index, whatever the number of tones, where a broadcast would be compiled
# for, and loop over, every dimension.
_scaledproduct!(out::AbstractArray{T}, s, factors::Vararg{AbstractArray{T}}) where T =
    broadcast!(*, out, factors..., T(s))
function _scaledproduct!(out::Array{T}, s, factors::Vararg{Array{T},K}) where {T,K}
    scale = T(s)
    @inbounds @simd for i in eachindex(out, factors...)
        out[i] = *(map(f -> @inbounds(f[i]), factors)..., scale)
    end
    return out
end

"""
    hessianvectorproduct!(Hvw::AbstractVector, sys::HBSystem,
        v::AbstractVector, w::AbstractVector)

Evaluate the exact matrix-free second directional derivative of the harmonic
balance nonlinear system, `H(x)[v, w] = B(-sin.(A*x) .* (A*v) .* (A*w))`, at
the point set with [`setpoint!`](@ref), in place. The frequency dependent
linear terms are linear in `x` so they do not contribute. Dispatches on the
element types: complex vectors receive the complex representation and real
vectors the equivalent real representation. The product is symmetric in `v`
and `w`. Useful for continuation and bifurcation tracking methods which
require directional second derivatives.
"""
function hessianvectorproduct!(Hvw::AbstractVector, sys::HBSystem,
    v::AbstractVector, w::AbstractVector)
    negsecond = _negsecond!(sys)
    plan = sys.nonlineartermplan
    applyforwardterm!(sys.phimatrix, plan, v)
    applyifft!(sys.dirtd, sys.phimatrix, sys.irfftplan)
    applyforwardterm!(sys.phimatrix, plan, w)
    applyifft!(sys.dirtd2, sys.phimatrix, sys.irfftplan)
    _scaledproduct!(sys.worktd, -fftscale(sys.worktd), negsecond, sys.dirtd,
        sys.dirtd2)
    applyfftunscaled!(sys.phimatrix, sys.worktd, sys.rfftplan)
    # the linear terms are linear in x so they do not contribute
    applybackwardterm!(Hvw, plan, sys.phimatrix, v; addlinearterm = false)
    return Hvw
end

"""
    cosdirectionalderivative!(dcos::Array, sys::HBSystem, v::AbstractVector)

Evaluate the directional derivative, along `v`, of the Fourier coefficients
of `cos(phi_b(t))` of the Josephson junction branch fluxes at the point set
with [`setpoint!`](@ref), in place. Those coefficients parameterize the pump
modulation of the linearized harmonic balance system (see
[`HBLinearizedSystem`](@ref)), so this is what propagates a shift of the pump
operating point into the linearized system matrix. The derivative has the
coefficients of `-sin.(A*x).*(A*v)`, computed on the same time grid and with
the same normalization as the residual, so no separate transform convention
is introduced. Shares the cached time domain sine with
[`hessianvectorproduct!`](@ref), of which this is the first half.

`dcos` is a host array, and so therefore is `sys`: the only caller is the
sensitivity contraction, and an [`HBOperatingPoint`](@ref) holds a host
system whichever backend solved for it.
"""
function cosdirectionalderivative!(dcos::Array, sys::HBSystem,
    v::AbstractVector{<:Complex})
    negsecond = _negsecond!(sys)
    applyforwardterm!(sys.phimatrix, sys.nonlineartermplan, v)
    applyifft!(sys.dirtd, sys.phimatrix, sys.irfftplan)
    _scaledproduct!(sys.worktd, -fftscale(sys.worktd), negsecond, sys.dirtd)
    applyfftunscaled!(dcos, sys.worktd, sys.rfftplan)
    return dcos
end

"""
    tohost(x::AbstractArray)

The array on the host, for the host loops which cannot read a device array.
Returns `x` itself when it is already an `Array`, so nothing about the CPU
path changes; anything else is copied back with `Array`.
"""
tohost(x::Array) = x
tohost(x::AbstractArray) = Array(x)

"""
    jacobian!(Jx::SparseMatrixCSC{<:Complex}, sys::HBSystem)
    jacobian!(Jr::SparseMatrixCSC{<:Real}, sys::HBSystem)
    jacobian!(A::DeviceValuedSparseMatrix, sys::HBSystem)

Assemble the Jacobian of the harmonic balance nonlinear system at the point
set with [`setpoint!`](@ref), in place, using the precomputed plans.
Dispatches on the element type of the matrix: a complex matrix receives the complex
holomorphic Jacobian (an approximation to the exact Jacobian, which
`debugJacobian` returns, via [`assemblecomplexjacobian!`](@ref)) and a
real matrix the exact Jacobian of the equivalent real system (used by the
[`Newton`](@ref) method, via [`assemblerealjacobian!`](@ref)). A
[`DeviceValuedSparseMatrix`](@ref) receives the real one into its device values,
and nothing crosses to the host: the coefficients are already on the backend
and the assembly runs there. The corresponding plan must have been provided
when the [`HBSystem`](@ref) was constructed; the method taking a plan
explicitly is documented below.
"""
function jacobian!(Jx::SparseMatrixCSC{<:Complex}, sys::HBSystem)
    isnothing(sys.complexjacobianplan) && throw(ArgumentError(
        "no complex Jacobian plan was provided to this HBSystem."))
    assemblecomplexjacobian!(nonzeros(Jx), sys.complexjacobianplan,
        tohost(cosphimatrix(sys)))
    return Jx
end

function jacobian!(Jr::SparseMatrixCSC{<:Real}, sys::HBSystem)
    isnothing(sys.realjacobianplan) && throw(ArgumentError(
        "no real Jacobian plan was provided to this HBSystem."))
    return jacobian!(Jr, sys.realjacobianplan, sys)
end

"""
    jacobian!(Jr::SparseMatrixCSC, plan::StructureRealJacobianPlan,
        sys::HBSystem)

Assemble the real Jacobian described by `plan` at the point set with
[`setpoint!`](@ref), in place. This is the method [`jacobian!`](@ref)`(Jr, sys)`
delegates to with the plan stored in `sys`; taking the plan explicitly lets a
*different* plan, built over the same system, be assembled from the same Fourier
coefficients of `cos(phi(t))` and the same linear term matrices.
"""
function jacobian!(Jr::SparseMatrixCSC{<:Real},
    plan::StructureRealJacobianPlan, sys::HBSystem)
    # the assembly writes a host sparse matrix, so on a device backend the
    # coefficients it reads come back first. This is the one host round trip
    # left on this path, and it is the exact Jacobian of the direct solve
    # rather than anything in the Krylov iteration.
    assemblerealjacobian!(nonzeros(Jr), plan, tohost(cosphimatrix(sys)))
    return Jr
end

function jacobian!(A::DeviceValuedSparseMatrix, sys::HBSystem)
    isnothing(sys.realjacobianplan) && throw(ArgumentError(
        "no real Jacobian plan was provided to this HBSystem."))
    assemblerealjacobian!(A.nzval, sys.realjacobianplan, cosphimatrix(sys))
    return A
end

"""
    cosphimatrix(sys::HBSystem)

The Fourier coefficients of `cos(phi(t))` at the current point, from which
the Jacobians are assembled: transformed once per point into a buffer of
the system's own, which no residual or product touches, and returned as is
thereafter. Read it, do not write it.
"""
function cosphimatrix(sys::HBSystem)
    if !sys.cosfdcurrent[]
        _ensurecos!(sys)
        applyfft!(sys.cosfd, sys.costd, sys.rfftplan)
        sys.cosfdcurrent[] = true
    end
    return sys.cosfd
end
