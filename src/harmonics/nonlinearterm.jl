
"""
    NonlinearTermPlan{Ti<:Integer,T<:Real,VI,VT,VC,VF,KF,KB,KFC,KBC,KRC,KCR,B}

Fully precomputed, device-generic plan for the two linear maps which surround
the pointwise time domain nonlinearity of the harmonic balance system:

- the map `A` from the unknowns to the frequency domain coefficients of the
  Josephson junction branch fluxes, which folds together the real to complex
  conversion of the equivalent real representation, the incidence matrix
  product `Rbnm*z`, the gather onto the Josephson branches, and the packing
  into the array the inverse real transform consumes
  ([`phivectortomatrix!`](@ref)), and
- the map `B` from the frequency domain coefficients back to the node vector,
  which folds together the unpacking of the transform's array, the
  `Lscale/Lj` branch scaling, the transposed incidence matrix product, the
  frequency dependent linear term `K`, and the complex to real conversion.

Both are expressed, in the complex representation and in the equivalent real
one, as KernelAbstractions kernels in which **one work item owns one output
slot and reads only precomputed index maps**, so neither contains a
scatter, an atomic, or a write conflict, and both run unchanged on a device
once the arrays are moved there. The index maps are fixed by the sparsity
structure of the system and built once by [`plannonlinearterm`](@ref); the
coefficients they carry, the linear term and the Josephson branch scaling,
are rewritten in place by [`refreshvalues!`](@ref) when the component values
or the mode frequencies move. The topology of the maps does not depend on the
representation, so the two share the incidence entries and the Josephson
segment lists and differ only in how a source is addressed and in which form
of the linear term matrix they gather.

Only the pointwise time domain function between the two maps distinguishes the
entry points of the system, so one plan serves all of them:

| entry point                   | between the transforms          | linear term |
|:------------------------------|:--------------------------------|:------------|
| [`residual!`](@ref)           | `sin(phitd)`                    | `+ K*x - b` |
| [`jacobianvectorproduct!`](@ref) | `cos(phitd) .* dirtd`        | `+ K*v`     |
| [`hessianvectorproduct!`](@ref)  | `-sin(phitd).*dirtd.*dirtd2` | none        |

# Fields

The forward map stores, per slot of the frequency domain array, the at most
two entries of the corresponding row of the incidence matrix. A row of a
branch incidence matrix has at most two entries because a branch is an edge
and one of its two nodes may be the ground node, so no segment structure and
no inner loop is needed:

- `n1`, `n2`: the real slot holding the real part of the source node flux, or
  zero when the entry is absent.
- `cn1`, `cn2`: the same entries addressed as complex indices, for the complex
  representation.
- `s1`, `s2`: the corresponding incidence matrix entries.
- `flags`: [`FCONJ`](@ref) when the slot is a conjugate symmetry target and
  [`FWIDE`](@ref) when the source mode is not self conjugate, so its imaginary
  part occupies the next real slot.

The backward map stores, per complex output index, a segment of contributions
gathered from the frequency domain array, and the linear term in compressed
sparse row form:

- `bptr`, `bsrc`, `bcoef`: the segment of frequency domain slots of the
  Josephson branches incident to that node, with the incidence matrix entry
  times `Lscale/Lj` as the coefficient.
- `kptr`, `kidx`, `kcoef`: the real form of the linear term matrix `K`, stored
  transposed so applying it is a gather over the entries of one output row.
- `cptr`, `cidx`, `ccoef`: the same for the complex form of `K`.
- `kptrzero`, `cptrzero`: the row pointers of an empty linear term of each
  form, for applying the Josephson part alone.
- `lptr`, `lwide`: the first real slot of each complex index and whether that
  mode is not self conjugate.
- `forward!`, `backward!`, `forwardcomplex!`, `backwardcomplex!`,
  `realtocomplex!`, `complextoreal!`: the compiled kernels of the two maps
  in each representation and of the conversions between them.
- `backend`, `nslots`, `ncomplex`: the backend, the number of slots of the
  frequency domain array and the number of complex indices.
"""
struct NonlinearTermPlan{Ti<:Integer,T<:Real,VI,VT,VC,VF,KF,KB,KFC,KBC,KRC,KCR,B}
    # The forward map, one entry per slot of the frequency domain array.
    # The incidence entries `s1`, `s2` and the flags are shared by the two
    # representations; only the addressing of the source differs, so the
    # real representation stores the real slot holding the real part
    # (`n1`, `n2`) and the complex one the complex index (`cn1`, `cn2`).
    n1::VI
    s1::VT
    n2::VI
    s2::VT
    cn1::VI
    cn2::VI
    flags::VF
    # backward map, the Josephson contribution
    bptr::VI
    bsrc::VI
    bcoef::VT
    # the backward map of the linear term, in compressed sparse row form,
    # in the real representation and in the complex one
    kptr::VI
    kidx::VI
    kcoef::VT
    cptr::VI
    cidx::VI
    ccoef::VC
    # the real representation layout
    lptr::VI
    lwide::VF
    # row pointers whose ranges are all empty, which switch the linear term
    # off without a second kernel
    kptrzero::VI
    cptrzero::VI
    # cached kernel objects and the backend they were built for
    forward!::KF
    backward!::KB
    forwardcomplex!::KFC
    backwardcomplex!::KBC
    realtocomplex!::KRC
    complextoreal!::KCR
    backend::B
    # sizes, so applying the plan does not query the arrays
    nslots::Int
    ncomplex::Int
end

"""
    FCONJ

Flag bit marking a slot of the frequency domain array which is a conjugate
symmetry target, so the value gathered for it is conjugated. See
[`NonlinearTermPlan`](@ref).
"""
const FCONJ = Int32(1)

"""
    FWIDE

Flag bit marking a slot of the frequency domain array whose source mode is not
self conjugate, so the imaginary part of the source occupies the real slot
after the one addressed. See [`NonlinearTermPlan`](@ref).
"""
const FWIDE = Int32(2)

"""
    forwardtermkernel!(phimatrix, n1, s1, n2, s2, flags, xr)

Evaluate the map from the equivalent real representation of the unknowns to
the frequency domain coefficients of the Josephson junction branch fluxes, one
work item per slot of `phimatrix`. Each work item gathers the at most two node
fluxes of its branch through the incidence matrix entries held in the plan,
assembles the complex coefficient from the real slots of the real
representation, and conjugates it when the slot is a conjugate symmetry
target. Every slot is written exactly once, so the destination needs no
zeroing and the stores are contiguous. See [`NonlinearTermPlan`](@ref).
"""
@kernel function forwardtermkernel!(phimatrix, @Const(n1), @Const(s1),
        @Const(n2), @Const(s2), @Const(flags), @Const(xr))
    gid = @index(Global)
    forwardtermitem!(phimatrix, n1, s1, n2, s2, flags, xr, gid)
end

# the work item `q` of `forwardtermkernel!`, which the host runs as a loop
@inline function forwardtermitem!(phimatrix, n1, s1, n2, s2, flags, xr, q)
    T = eltype(xr)
    @inbounds begin
        f = flags[q]
        wide = (f & FWIDE) != Int32(0)
        p1 = n1[q]
        p2 = n2[q]
        re = zero(T)
        im_ = zero(T)
        if !iszero(p1)
            c = s1[q]
            re += c*xr[p1]
            wide && (im_ += c*xr[p1+1])
        end
        if !iszero(p2)
            c = s2[q]
            re += c*xr[p2]
            wide && (im_ += c*xr[p2+1])
        end
        phimatrix[q] = (f & FCONJ) != Int32(0) ? Complex(re, -im_) :
            Complex(re, im_)
    end
    return nothing
end

"""
    forwardtermkernelcomplex!(phimatrix, cn1, s1, cn2, s2, flags, xc)

The complex representation counterpart of [`forwardtermkernel!`](@ref), which
gathers the same at most two node fluxes through the same incidence entries
but addresses them as complex indices, so no real slot arithmetic is needed
and the [`FWIDE`](@ref) flag is not consulted. See
[`NonlinearTermPlan`](@ref).
"""
@kernel function forwardtermkernelcomplex!(phimatrix, @Const(cn1), @Const(s1),
        @Const(cn2), @Const(s2), @Const(flags), @Const(xc))
    gid = @index(Global)
    forwardtermitemcomplex!(phimatrix, cn1, s1, cn2, s2, flags, xc, gid)
end

# the work item `q` of `forwardtermkernelcomplex!`
@inline function forwardtermitemcomplex!(phimatrix, cn1, s1, cn2, s2, flags,
        xc, q)
    @inbounds begin
        p1 = cn1[q]
        p2 = cn2[q]
        v = zero(eltype(phimatrix))
        if !iszero(p1)
            v += s1[q]*xc[p1]
        end
        if !iszero(p2)
            v += s2[q]*xc[p2]
        end
        phimatrix[q] = (flags[q] & FCONJ) != Int32(0) ? conj(v) : v
    end
    return nothing
end

"""
    backwardtermkernelcomplex!(out, bptr, bsrc, bcoef, phimatrix, kptr, kidx,
        kcoef, xc)

The complex representation counterpart of [`backwardtermkernel!`](@ref). Each
work item owns one complex output entry, gathers the same segment of
Josephson contributions and one row of the complex form of the linear term
matrix, so the real slot bookkeeping of the real representation is not
needed. Passing the `cptrzero` field of the plan as `kptr` switches the linear
term off. See [`NonlinearTermPlan`](@ref).
"""
@kernel function backwardtermkernelcomplex!(out, @Const(bptr), @Const(bsrc),
        @Const(bcoef), @Const(phimatrix), @Const(kptr), @Const(kidx),
        @Const(kcoef), @Const(xc))
    gid = @index(Global)
    backwardtermitemcomplex!(out, bptr, bsrc, bcoef, phimatrix, kptr, kidx,
        kcoef, xc, gid)
end

# the work item `k` of `backwardtermkernelcomplex!`
@inline function backwardtermitemcomplex!(out, bptr, bsrc, bcoef, phimatrix,
        kptr, kidx, kcoef, xc, k)
    @inbounds begin
        acc = zero(eltype(out))
        for t in bptr[k]:bptr[k+1]-1
            acc += bcoef[t]*phimatrix[bsrc[t]]
        end
        for t in kptr[k]:kptr[k+1]-1
            acc += kcoef[t]*xc[kidx[t]]
        end
        out[k] = acc
    end
    return nothing
end

"""
    backwardtermkernel!(out, bptr, bsrc, bcoef, phimatrix, kptr, kidx, kcoef,
        xr, lptr, lwide)

Evaluate the map from the frequency domain coefficients back to the node
vector in the equivalent real representation, one work item per complex output
index. Each work item gathers the coefficients of the Josephson branches
incident to its node, scaled by the incidence matrix entry and `Lscale/Lj`,
then gathers the one or two rows of the real form of the linear term matrix
applied to `xr`, and writes the one or two real slots it owns. Those slots are
disjoint across work items. Passing the `kptrzero` field of the plan as `kptr`
switches the linear term off. See [`NonlinearTermPlan`](@ref).
"""
@kernel function backwardtermkernel!(out, @Const(bptr), @Const(bsrc),
        @Const(bcoef), @Const(phimatrix), @Const(kptr), @Const(kidx),
        @Const(kcoef), @Const(xr), @Const(lptr), @Const(lwide))
    gid = @index(Global)
    backwardtermitem!(out, bptr, bsrc, bcoef, phimatrix, kptr, kidx, kcoef, xr,
        lptr, lwide, gid)
end

# the work item `k` of `backwardtermkernel!`
@inline function backwardtermitem!(out, bptr, bsrc, bcoef, phimatrix, kptr,
        kidx, kcoef, xr, lptr, lwide, k)
    T = eltype(out)
    @inbounds begin
        p = lptr[k]
        accre = zero(T)
        accim = zero(T)
        for t in bptr[k]:bptr[k+1]-1
            v = phimatrix[bsrc[t]]
            c = bcoef[t]
            accre += c*real(v)
            accim += c*imag(v)
        end
        for t in kptr[p]:kptr[p+1]-1
            accre += kcoef[t]*xr[kidx[t]]
        end
        out[p] = accre
        if lwide[k] == Int32(1)
            for t in kptr[p+1]:kptr[p+2]-1
                accim += kcoef[t]*xr[kidx[t]]
            end
            out[p+1] = accim
        end
    end
    return nothing
end

"""
    realtocomplexkernel!(xc, xr, lptr, lwide)

Expand the equivalent real representation of a node vector into the complex
one, one work item per complex entry, reading the real slot layout the plan
already carries. The imaginary part of a self conjugate mode is written as an
explicit zero, so the result does not depend on what was in `xc` beforehand.
Each work item owns its own entry, so this is conflict free. Unlike the
scalar [`real_to_complex!`](@ref), which advances a serial cursor and reads a
`BitVector`, it runs on a device. See
[`NonlinearTermPlan`](@ref).
"""
@kernel function realtocomplexkernel!(xc, @Const(xr), @Const(lptr),
        @Const(lwide))
    gid = @index(Global)
    realtocomplexitem!(xc, xr, lptr, lwide, gid)
end

# the work item `k` of `realtocomplexkernel!`
@inline function realtocomplexitem!(xc, xr, lptr, lwide, k)
    T = eltype(xr)
    @inbounds begin
        p = lptr[k]
        xc[k] = lwide[k] == Int32(1) ? Complex(xr[p], xr[p+1]) :
            Complex(xr[p], zero(T))
    end
    return nothing
end

"""
    complextorealkernel!(xr, xc, lptr, lwide)

Contract the complex representation of a node vector into the equivalent real
one, one work item per complex entry. The imaginary part of a self conjugate
mode is never read. The one or two real slots each work item writes are
disjoint from every other's, so this is conflict free. The inverse of
[`realtocomplexkernel!`](@ref). See [`NonlinearTermPlan`](@ref).
"""
@kernel function complextorealkernel!(xr, @Const(xc), @Const(lptr),
        @Const(lwide))
    gid = @index(Global)
    complextorealitem!(xr, xc, lptr, lwide, gid)
end

# the work item `k` of `complextorealkernel!`
@inline function complextorealitem!(xr, xc, lptr, lwide, k)
    @inbounds begin
        p = lptr[k]
        v = xc[k]
        xr[p] = real(v)
        if lwide[k] == Int32(1)
            xr[p+1] = imag(v)
        end
    end
    return nothing
end

# one work item per slot `q` of the frequency domain array: the entries of
# the forward map's tables for the junction of its block and the mode of its
# place in the block (`blockmode`, zero for none), from the junction's nodes
# and signs (`jnode`, `jsign`, `jcount` of them) and the real layout's
# pointers `ptr`
@inline function forwardslotitem!(n1, n2, cn1, cn2, s1, s2, flags, blockmode, blockflag,
        jcount, jnode, jsign, ptr, Nmatrix, Nmodes, q)
    @inbounds begin
        i = (q - 1) ÷ Nmatrix + 1
        r = q - (i - 1)*Nmatrix
        j = Int(blockmode[r])
        f = blockflag[r]
        a1 = a2 = b1 = b2 = zero(eltype(n1))
        t1 = t2 = zero(eltype(s1))
        for c in 1:(iszero(j) ? 0 : Int(jcount[i]))
            k = (Int(jnode[2i - 2 + c]) - 1)*Nmodes + j
            # a mode which is not self conjugate has two real slots
            ptr[k + 1] - ptr[k] == 2 && (f |= FWIDE)
            if c == 1
                a1 = ptr[k]; b1 = oftype(b1, k); t1 = jsign[2i - 1]
            else
                a2 = ptr[k]; b2 = oftype(b2, k); t2 = jsign[2i]
            end
        end
        n1[q] = a1; n2[q] = a2; cn1[q] = b1; cn2[q] = b2
        s1[q] = t1; s2[q] = t2
        flags[q] = iszero(j) ? zero(f) : f
    end
    return nothing
end
@kernel function forwardslotkernel!(n1, n2, cn1, cn2, s1, s2, flags, @Const(blockmode),
        @Const(blockflag), @Const(jcount), @Const(jnode), @Const(jsign), @Const(ptr), Nmatrix,
        Nmodes)
    forwardslotitem!(n1, n2, cn1, cn2, s1, s2, flags, blockmode, blockflag, jcount, jnode,
        jsign, ptr, Nmatrix, Nmodes, @index(Global))
end

"""
    plannonlinearterm(Rbnm::SparseMatrixCSC, Ljb::SparseVector, Lscale,
        Nbranches::Integer, freqindexmap::Vector{Int},
        conjsourceindices::Vector{Int}, conjtargetindices::Vector{Int},
        phimatrix::AbstractArray, Knm::SparseMatrixCSC, layout::ModeLayout,
        backend = CPU())

Build the [`NonlinearTermPlan`](@ref) for the harmonic balance system
described by the incidence matrix `Rbnm`, the Josephson inductances `Ljb`,
the frequency domain packing maps, the frequency domain array `phimatrix`
which fixes the slot layout, the collapsed linear term matrix `Knm` (see
[`linearterm`](@ref)) and the real representation `layout`.

The per branch node and sign lists of the forward map come from
[`branchnodesandsigns`](@ref), the same function the assembled Jacobian plans
use, which also verifies that `Rbnm` has the expected mode-diagonal
`diagrepeat` structure. The backward map reads the columns of `Rbnm`
directly, because the entries of column `k` are exactly the branch rows
contributing to output `k`, which is what makes the transposed product a
gather.

Throws an `ArgumentError` if a branch touches more than two nodes, which the
forward map's flat two entry form assumes.
"""
function plannonlinearterm(Rbnm::SparseMatrixCSC, Ljb::SparseVector, Lscale,
    Nbranches::Integer, freqindexmap::Vector{Int},
    conjsourceindices::Vector{Int}, conjtargetindices::Vector{Int},
    phimatrix::AbstractArray, Knm::SparseMatrixCSC, layout::ModeLayout,
    backend = CPU())

    NJJ = length(Ljb.nzval)
    Nmodes = length(freqindexmap)
    Nmatrix = transformlength(phimatrix)
    nc = layout.dim
    nslots = length(phimatrix)
    # 32 bit indices whenever the ranges permit, halving the memory traffic
    # of the plan, as `plancomplexjacobian` does
    # strictly below the limit: a pointer array's last entry is the count
    # plus one
    Ti = (nslots < typemax(Int32) && nc < typemax(Int32) &&
        nnz(Knm) < typemax(Int32) && size(Rbnm, 1) < typemax(Int32)) ?
        Int32 : Int
    # the precision of the plan follows the frequency domain array it is
    # built around: a `Complex{Float32}` phimatrix gives `Float32` incidence
    # entries, branch coefficients and linear term
    T = real(eltype(phimatrix))

    # invert the frequency index map, so that a conjugate symmetry target
    # can be traced back to the entry of the branch flux vector which feeds
    # its source and the forward map is one kernel rather than a scatter
    # followed by a conjugating pass
    invfreqindexmap = Dict{Int,Int}(freqindexmap[j] => j for j in 1:Nmodes)
    # every junction's block of `Nmatrix` slots holds its modes alike: the
    # mode of each slot of a block and its flag, zero for a slot of none;
    # without a junction there is no block
    blockmode = zeros(Int32, NJJ > 0 ? Nmatrix : 0)
    blockflag = zeros(Int32, NJJ > 0 ? Nmatrix : 0)
    if NJJ > 0
        for j in 1:Nmodes
            blockmode[freqindexmap[j]] = j
        end
        for j in eachindex(conjtargetindices)
            haskey(invfreqindexmap, conjsourceindices[j]) || throw(
                ArgumentError(lazy"the conjugate source index $(conjsourceindices[j]) is not in the frequency index map."))
            blockmode[conjtargetindices[j]] = invfreqindexmap[conjsourceindices[j]]
            blockflag[conjtargetindices[j]] = FCONJ
        end
    end
    # the incidence matrix is mode diagonal, so a branch has the same node
    # and sign list for every mode and the list is shared with the assembled
    # Jacobian plans: each junction's nodes and signs, two places each
    nodesandsigns = branchnodesandsigns(Rbnm, Nmodes, Nbranches)
    jcount = zeros(Int32, NJJ)
    jnode = zeros(Int32, 2NJJ)
    jsign = zeros(T, 2NJJ)
    for i in 1:NJJ
        ns = nodesandsigns[Ljb.nzind[i]]
        length(ns) <= 2 || all(iszero, blockmode) || throw(ArgumentError(
            lazy"a branch touches $(length(ns)) nodes; the forward map assumes at most two."))
        jcount[i] = length(ns)
        for (c, (node, sgn)) in enumerate(ns)
            jnode[2i - 2 + c] = node
            jsign[2i - 2 + c] = T(sgn)
        end
    end
    # the forward map's tables of every slot, filled on the backend from the
    # block's and the junctions' tables (`forwardslotitem!`)
    allocate = (E, n) -> backend isa CPU ? Vector{E}(undef, n) :
        KernelAbstractions.allocate(backend, E, n)
    n1, n2, cn1, cn2 = (allocate(Ti, nslots) for _ in 1:4)
    s1, s2 = allocate(T, nslots), allocate(T, nslots)
    flags = allocate(Int32, nslots)
    small = map(x -> tobackend(backend, x), (blockmode, blockflag, jcount, jnode, jsign,
        convert(Vector{Ti}, layout.ptr)))
    foreachitem!(forwardslotitem!, forwardslotkernel!, backend, nslots, n1, n2, cn1, cn2,
        s1, s2, flags, small..., Nmatrix, Nmodes)
    if !(backend isa CPU)
        # the small tables are copies, given back once the kernel has run
        KernelAbstractions.synchronize(backend)
        foreach(releasearray!, small)
    end

    # The backward map: for each complex output index, the frequency domain
    # slots of the Josephson branches incident on it. The entries of column
    # k of `Rbnm` are the branch rows which contribute to output k, so the
    # transposed product is a gather and needs no scatter or atomic.
    bptr, bsrc, bcoef = backwardjosephsonmap(Ti, T, Rbnm, Ljb, Lscale, Nmodes,
        Nmatrix, freqindexmap, nc)

    # The linear term in both representations, each transposed so that
    # applying it is a gather over the entries of one output row
    KnmT = sparse(transpose(Knm))
    kptr, kidx, kcoef = reallinearmap(Ti, T, Knm, layout; KnmT)
    cptr, cidx, ccoef = complexlinearmap(Ti, T, Knm; KnmT)

    lptr = convert(Vector{Ti}, layout.ptr[1:nc])
    # one where the mode is not self conjugate and the index has two slots
    lwide = Int32[layout.ptr[k+1] - layout.ptr[k] - 1 for k in 1:nc]
    kptrzero = ones(Ti, length(kptr))
    cptrzero = ones(Ti, length(cptr))

    # The work sizes are given at each launch (`nslots`, `ncomplex`)
    # rather than baked into the kernel objects: a kernel built with a
    # static size has that size in its type, which would make the plan, the
    # system holding it and every solver method taking the system a new
    # type for every circuit size, compiled again for each.
    groupsize = 64
    forward! = forwardtermkernel!(backend, groupsize)
    backward! = backwardtermkernel!(backend, groupsize)
    forwardcomplex! = forwardtermkernelcomplex!(backend, groupsize)
    backwardcomplex! = backwardtermkernelcomplex!(backend, groupsize)
    realtocomplex! = realtocomplexkernel!(backend, groupsize)
    complextoreal! = complextorealkernel!(backend, groupsize)

    # the index computation above is sequential, so the maps are built on
    # the host and then moved to the backend; on `CPU()` a dense array is
    # adopted without a copy (see `tobackend`)
    d = x -> tobackend(backend, x)
    dn1, ds1, dn2, ds2 = n1, s1, n2, s2
    dcn1, dcn2, dflags = cn1, cn2, flags
    dbptr, dbsrc, dbcoef = d(bptr), d(bsrc), d(bcoef)
    dkptr, dkidx, dkcoef = d(kptr), d(kidx), d(kcoef)
    dcptr, dcidx, dccoef = d(cptr), d(cidx), d(ccoef)
    dlptr, dlwide = d(lptr), d(lwide)
    dkptrzero, dcptrzero = d(kptrzero), d(cptrzero)

    return NonlinearTermPlan{Ti,T,typeof(dn1),typeof(ds1),typeof(dccoef),
        typeof(dflags), typeof(forward!), typeof(backward!),
        typeof(forwardcomplex!), typeof(backwardcomplex!),
        typeof(realtocomplex!), typeof(complextoreal!), typeof(backend)}(
        dn1, ds1, dn2, ds2, dcn1, dcn2, dflags, dbptr, dbsrc, dbcoef,
        dkptr, dkidx, dkcoef, dcptr, dcidx, dccoef, dlptr, dlwide,
        dkptrzero, dcptrzero, forward!, backward!, forwardcomplex!,
        backwardcomplex!, realtocomplex!, complextoreal!, backend,
        nslots, nc)
end

# The three parts of the backward map which carry values rather than
# structure: the Josephson coefficients, the incidence entry times the
# junction's `Lscale/Lj`, and the linear term in each representation.
# `refreshvalues!` rewrites them through the plan's `ValueMaps` when the
# values move under a fixed structure, reading the coefficients from the
# same `junctioncoefficients` and the linear term from the same entries of
# `Knm`, so a refreshed plan holds what a plan built at the new values
# holds.
function backwardjosephsonmap(::Type{Ti}, ::Type{T}, Rbnm::SparseMatrixCSC,
        Ljb::SparseVector, Lscale, Nmodes::Integer, Nmatrix::Integer,
        freqindexmap::Vector{Int}, nc::Integer) where {Ti,T}
    NJJ = length(Ljb.nzval)
    jjofbranch = Dict{Int,Int}(Ljb.nzind[i] => i for i in 1:NJJ)
    lmolj = junctioncoefficients(T, Ljb, Lscale)
    bptr = Vector{Ti}(undef, nc+1)
    bptr[1] = 1
    bsrc = Ti[]
    bcoef = T[]
    rowsrbnm = rowvals(Rbnm)
    valsrbnm = nonzeros(Rbnm)
    @inbounds for k in 1:nc
        for t in nzrange(Rbnm, k)
            r = rowsrbnm[t]
            i = get(jjofbranch, (r-1) ÷ Nmodes + 1, 0)
            iszero(i) && continue
            j = (r-1) % Nmodes + 1
            push!(bsrc, freqindexmap[j] + (i-1)*Nmatrix)
            push!(bcoef, T(valsrbnm[t])*lmolj[i])
        end
        bptr[k+1] = length(bsrc)+1
    end
    return bptr, bsrc, bcoef
end

# The real form of `Knm` transposed, each stored entry its real block
# (`realblockterm`) under `layout` for rows and columns, in compressed
# sparse row form, its pointers and indices of type `Ti` and
# its values of type `T`, read off the transpose `KnmT` of `Knm` in one
# pass: the real rows of a complex row `i` hold the entries of column `i` of
# `KnmT` in its order, each one's real columns in turn
function reallinearmap(::Type{Ti}, ::Type{T}, Knm::SparseMatrixCSC,
        layout::ModeLayout; KnmT = sparse(transpose(Knm))) where {Ti,T}
    _checkdims(Knm, layout, layout)
    ptr = layout.ptr
    Ap, Ai, Av = SparseArrays.getcolptr(KnmT), rowvals(KnmT), nonzeros(KnmT)
    kptr = Vector{Ti}(undef, layout.rdim + 1)
    at = 1
    kptr[1] = at
    @inbounds for i in axes(KnmT, 2)
        width = 0
        for t in Ap[i]:Ap[i+1]-1
            j = Ai[t]
            width += ptr[j+1] - ptr[j]
        end
        for r in ptr[i]:ptr[i+1]-1
            at += width
            kptr[r+1] = at
        end
    end
    kidx = Vector{Ti}(undef, at - 1)
    kcoef = Vector{T}(undef, at - 1)
    k = 1
    @inbounds for i in axes(KnmT, 2), dr in 0:ptr[i+1]-ptr[i]-1
        for t in Ap[i]:Ap[i+1]-1
            j = Ai[t]
            for dc in 0:ptr[j+1]-ptr[j]-1
                kidx[k] = ptr[j] + dc
                kcoef[k] = realblockterm(Av[t], dr, dc)
                k += 1
            end
        end
    end
    return kptr, kidx, kcoef
end

function complexlinearmap(::Type{Ti}, ::Type{T},
        Knm::SparseMatrixCSC; KnmT = sparse(transpose(Knm))) where {Ti,T}
    return (convert(Vector{Ti}, SparseArrays.getcolptr(KnmT)),
        convert(Vector{Ti}, rowvals(KnmT)),
        convert(Vector{Complex{T}}, nonzeros(KnmT)))
end

"""
    ValueMaps

Where each value array of a [`NonlinearTermPlan`](@ref) and the linear term
it was built from read their numbers, under a fixed structure, so that new
component values can be written into them without rebuilding anything.

# Fields
- `ml`, `mg`, `mc`: for each stored entry of `Knm`, the stored entry of
  `invLnm`, `Gnm` and `Cnm` it takes, or zero.
- `kmap`, `kre`, `kim`: for each entry of the real form of the linear term,
  the entry of `Knm` it comes from and the coefficient of its real and its
  imaginary part, which are `0` or `±1`.
- `cmap`: for each entry of the complex form, the entry of `Knm`.
- `bjunc`, `bsgn`: for each Josephson coefficient, its junction and the
  incidence entry, so the coefficient is `bsgn` times the junction's
  `Lscale/Lj`.
- `knz`: the entries of `Knm`, on the backend where the plan lives, refilled
  at each refresh.

Found by [`valuemaps`](@ref), which probes the conversions with tagged
values rather than restating their rules.
"""
struct ValueMaps{VI,VT,VC}
    ml::Vector{Int}
    mg::Vector{Int}
    mc::Vector{Int}
    kmap::VI
    kre::VT
    kim::VT
    cmap::VI
    bjunc::VI
    bsgn::VT
    knz::VC            # the entries of `Knm`, where the plan lives
end

# the entry a probe tagged, read back through a linear map: zero where the
# entry depends on nothing, else the tag with the sign the map gave it
_tagof(v) = (t = round(Int, abs(v)); (t, iszero(t) ? 0.0 : sign(v)))

"""
    valuemaps(plan::NonlinearTermPlan, Knm, invLnm, Gnm, Cnm, Rbnm, Ljb,
        layout, freqindexmap)

The [`ValueMaps`](@ref) of a plan, found by probing.

Each conversion is linear and each of its output entries reads one input
entry, so tagging the inputs with their own indices and reading the outputs
gives the map, and does so for whatever rule the conversion follows. The
conversions keep every stored entry whatever its value, so the structure
under the tags is the plan's; one which is not is refused.
"""
function valuemaps(plan::NonlinearTermPlan{Ti,T}, Knm::SparseMatrixCSC,
        invLnm::SparseMatrixCSC, Gnm::SparseMatrixCSC, Cnm::SparseMatrixCSC,
        Rbnm::SparseMatrixCSC, Ljb::SparseVector, layout::ModeLayout,
        freqindexmap::Vector{Int}) where {Ti,T}
    # The three linear term matrices into `Knm`. The one whose map is read
    # carries its tags on an axis of its own: the inductance and the
    # capacitance contribute on the real axis and the conductance, through
    # the `im`, on the imaginary one, so the other two are given values
    # which keep off the axis being read. Unit frequency diagonals, so a
    # zero frequency does not erase a tag.
    n = size(Knm, 1)
    ones_ = Diagonal(ones(n))
    tagged(A, v) = SparseMatrixCSC(size(A)..., copy(SparseArrays.getcolptr(A)),
        copy(rowvals(A)), v)
    tags(A) = Complex{Float64}.(1:nnz(A))
    fillc(A, v) = fill(Complex{Float64}(v), nnz(A))
    # The probe's structure is the union of the three, which holds every
    # entry of `Knm` and possibly more: a frequency term of a zero frequency
    # column is left out of `Knm` and kept by the probe. So the probe is
    # read onto the structure of `Knm`, entry by entry.
    moved() = throw(ArgumentError("the linear term's structure is not the plan's, which a rebound system cannot follow; build a new one."))
    function probe(zl, zg, zc, part)
        K = linearterm(zl, zg, zc, ones_, ones_, Float64)
        size(K) == size(Knm) || moved()
        m = zeros(Int, nnz(Knm))
        kcol, krow, knz = SparseArrays.getcolptr(K), rowvals(K), nonzeros(K)
        for j in axes(Knm, 2), t in nzrange(Knm, j)
            i = rowvals(Knm)[t]
            r = kcol[j]:(kcol[j+1] - 1)
            q = searchsortedfirst(view(krow, r), i)
            (q <= length(r) && krow[r[q]] == i) || moved()
            m[t] = round(Int, part(knz[r[q]]))
        end
        return m
    end
    ml = probe(tagged(invLnm, tags(invLnm)), tagged(Gnm, fillc(Gnm, 1)),
        tagged(Cnm, fillc(Cnm, 2im)), real)
    mg = probe(tagged(invLnm, fillc(invLnm, 1)), tagged(Gnm, tags(Gnm)),
        tagged(Cnm, fillc(Cnm, 2)), imag)
    mc = probe(tagged(invLnm, fillc(invLnm, im)), tagged(Gnm, fillc(Gnm, 1)),
        tagged(Cnm, tags(Cnm)), v -> -real(v))

    # `Knm` into its real form. Each real entry is one part of one entry
    # of `Knm` with a sign, so tagging the real parts with `k` and the
    # imaginary parts with `nz + k` tells the two apart by size.
    nz = nnz(Knm)
    kmap = zeros(Ti, length(plan.kidx)); kre = zeros(T, length(plan.kidx))
    kim = zeros(T, length(plan.kidx))
    both = tagged(Knm, Complex{Float64}[k + im*(nz + k) for k in 1:nz])
    p1, i1, v1 = reallinearmap(Ti, Float64, both, layout)
    (i1 == Array(plan.kidx) && p1 == Array(plan.kptr)) || moved()
    for t in eachindex(i1)
        a, sa = _tagof(v1[t])
        iszero(a) && continue
        if a <= nz
            kmap[t] = a; kre[t] = sa
        else
            kmap[t] = a - nz; kim[t] = sa
        end
    end
    # and into its complex form, a permutation
    pc, ic, vc = complexlinearmap(Ti, Float64, tagged(Knm, tags(Knm)))
    (ic == Array(plan.cidx) && pc == Array(plan.cptr)) || moved()
    cmap = Ti[round(Ti, real(v)) for v in vc]

    # the Josephson coefficients: the junction and the incidence entry of
    # each, read from a map built with unit inductances
    nc = plan.ncomplex
    Nmodes = length(freqindexmap)
    Nmatrix = plan.nslots ÷ max(length(Ljb.nzval), 1)
    unit = SparseVector(length(Ljb), copy(Ljb.nzind), ones(Float64, length(Ljb.nzval)))
    _, bsrc, bsgn = backwardjosephsonmap(Ti, Float64, Rbnm, unit, 1.0, Nmodes,
        Nmatrix, freqindexmap, nc)
    Array(plan.bsrc) == bsrc || moved()
    bjunc = Ti[(Int(src) - 1) ÷ Nmatrix + 1 for src in bsrc]

    d = x -> tobackend(plan.backend, x)
    return ValueMaps(ml, mg, mc, d(kmap), d(convert(Vector{T}, kre)),
        d(convert(Vector{T}, kim)), d(cmap), d(bjunc),
        d(convert(Vector{T}, bsgn)),
        KernelAbstractions.allocate(plan.backend, Complex{T}, nz))
end

# the three refreshes, one work item per output entry, and the items the
# kernels and the host loops share
@kernel function refreshrealkernel!(kcoef, @Const(knz), @Const(kmap),
        @Const(kre), @Const(kim))
    gid = @index(Global)
    refreshrealitem!(kcoef, knz, kmap, kre, kim, gid)
end

@inline function refreshrealitem!(kcoef, knz, kmap, kre, kim, t)
    @inbounds begin
        v = knz[kmap[t]]
        kcoef[t] = kre[t]*real(v) + kim[t]*imag(v)
    end
    return nothing
end

@kernel function refreshcomplexkernel!(ccoef, @Const(knz), @Const(cmap))
    gid = @index(Global)
    refreshcomplexitem!(ccoef, knz, cmap, gid)
end

@inline function refreshcomplexitem!(ccoef, knz, cmap, t)
    @inbounds ccoef[t] = knz[cmap[t]]
    return nothing
end

@kernel function refreshjosephsonkernel!(bcoef, @Const(lmolj), @Const(bjunc),
        @Const(bsgn))
    gid = @index(Global)
    refreshjosephsonitem!(bcoef, lmolj, bjunc, bsgn, gid)
end

@inline function refreshjosephsonitem!(bcoef, lmolj, bjunc, bsgn, t)
    @inbounds bcoef[t] = bsgn[t]*lmolj[bjunc[t]]
    return nothing
end

"""
    refreshvalues!(plan::NonlinearTermPlan, maps::ValueMaps, Knm, Ljb, Lscale)

Rewrite the value arrays of a plan through its [`ValueMaps`](@ref): up to
three passes over the arrays where they live (the real form only when the
plan has one, the Josephson coefficients only when there are junctions),
plain loops on the host and kernels on a device; nothing the size of the
plan is allocated, a junction length vector of coefficients is.
"""
function refreshvalues!(plan::NonlinearTermPlan{Ti,T}, maps::ValueMaps,
        Knm::SparseMatrixCSC, Ljb::SparseVector, Lscale) where {Ti,T}
    backend = plan.backend
    copyto!(maps.knz, nonzeros(Knm))
    lmolj = tobackend(backend, junctioncoefficients(T, Ljb, Lscale))
    kcoef, ccoef, bcoef = plan.kcoef, plan.ccoef, plan.bcoef
    if backend isa CPU
        hostitems!(refreshrealitem!, length(kcoef), kcoef, maps.knz,
            maps.kmap, maps.kre, maps.kim)
        hostitems!(refreshcomplexitem!, length(ccoef), ccoef, maps.knz,
            maps.cmap)
        hostitems!(refreshjosephsonitem!, length(bcoef), bcoef, lmolj,
            maps.bjunc, maps.bsgn)
        return plan
    end
    launch(refreshrealkernel!(backend, 64), kcoef, maps.knz, maps.kmap,
        maps.kre, maps.kim; ndrange = length(kcoef))
    launch(refreshcomplexkernel!(backend, 64), ccoef, maps.knz, maps.cmap;
        ndrange = length(ccoef))
    if !isempty(bcoef)
        launch(refreshjosephsonkernel!(backend, 64), bcoef, lmolj, maps.bjunc,
            maps.bsgn; ndrange = length(bcoef))
    end
    KernelAbstractions.synchronize(backend)
    return plan
end

"""
    tobackend(backend, v::AbstractArray)

Move a host array to the given KernelAbstractions backend.

On a device backend this allocates there and copies. On `CPU()` the vector is
already the type and in the memory the plan wants, so it is adopted as is
rather than duplicated: `allocate` would return an ordinary `Vector` and the
copy would leave the original as garbage, which for a plan of a large circuit
is a transient copy of every index map. Only a dense `Array` is adopted, so
any other `AbstractArray` (a view, a range) is still materialized.

On `CPU()` the plan and the caller then share the array. Most call sites
hand over arrays built for the plan; those which do not share on purpose:
`solveonbackend!` and the Newton-Krylov solve adopt the caller's state
vectors, so that the copies back to them are between an array and itself,
and the device sparsity pattern adopts the index arrays of the linear
matrices it reads.
"""
tobackend(backend::Backend, v::AbstractArray) = backendcopy(backend, v)

tobackend(::CPU, v::Array) = v

# a new array on `backend` holding the values of `v`, on the host as well,
# where `tobackend` adopts an `Array`
backendcopy(backend::Backend, v::AbstractArray) =
    copyto!(KernelAbstractions.allocate(backend, eltype(v), size(v)...), v)

"""
    applyrealtocomplex!(xc::AbstractVector, plan::NonlinearTermPlan,
        xr::AbstractVector)
    applycomplextoreal!(xr::AbstractVector, plan::NonlinearTermPlan,
        xc::AbstractVector)

Convert a node vector between the complex representation and the equivalent
real one through the layout the plan carries, as a conflict free kernel on
the plan's backend, or as a plain loop on the host. These are the device capable counterparts of
[`real_to_complex!`](@ref) and [`complex_to_real!`](@ref) for the two
representations of an [`HBSystem`](@ref) point, which advance a serial cursor
and read a `BitVector`.
"""
function applyrealtocomplex!(xc::AbstractVector, plan::NonlinearTermPlan,
    xr::AbstractVector)
    lptr, lwide, n = plan.lptr, plan.lwide, plan.ncomplex
    if plan.backend isa CPU
        hostitems!(realtocomplexitem!, n, xc, xr, lptr, lwide)
    else
        plan.realtocomplex!(xc, xr, lptr, lwide; ndrange = n)
    end
    return xc
end

function applycomplextoreal!(xr::AbstractVector, plan::NonlinearTermPlan,
    xc::AbstractVector)
    lptr, lwide, n = plan.lptr, plan.lwide, plan.ncomplex
    if plan.backend isa CPU
        hostitems!(complextorealitem!, n, xr, xc, lptr, lwide)
    else
        plan.complextoreal!(xr, xc, lptr, lwide; ndrange = n)
    end
    return xr
end

"""
    applyforwardterm!(phimatrix::AbstractArray, plan::NonlinearTermPlan,
        z::AbstractVector)

Apply the forward map of a [`NonlinearTermPlan`](@ref), writing the frequency
domain coefficients of the Josephson junction branch fluxes for the point or
direction `z`. Dispatches on the element type: a real vector is taken in the
equivalent real representation and a complex vector in the complex one.
"""
function applyforwardterm!(phimatrix::AbstractArray,
    plan::NonlinearTermPlan, xr::AbstractVector{<:Real})
    n1, s1, n2, s2, flags, n = plan.n1, plan.s1, plan.n2, plan.s2,
        plan.flags, plan.nslots
    if plan.backend isa CPU
        hostitems!(forwardtermitem!, n, phimatrix, n1, s1, n2, s2, flags,
            xr)
    else
        plan.forward!(phimatrix, n1, s1, n2, s2, flags, xr; ndrange = n)
    end
    return phimatrix
end

function applyforwardterm!(phimatrix::AbstractArray,
    plan::NonlinearTermPlan, xc::AbstractVector{<:Complex})
    cn1, s1, cn2, s2, flags, n = plan.cn1, plan.s1, plan.cn2, plan.s2,
        plan.flags, plan.nslots
    if plan.backend isa CPU
        hostitems!(forwardtermitemcomplex!, n, phimatrix, cn1, s1, cn2, s2,
            flags, xc)
    else
        plan.forwardcomplex!(phimatrix, cn1, s1, cn2, s2, flags, xc;
            ndrange = n)
    end
    return phimatrix
end

"""
    applybackwardterm!(out::AbstractVector, plan::NonlinearTermPlan,
        phimatrix::AbstractArray, z::AbstractVector;
        addlinearterm::Bool = true)

Apply the backward map of a [`NonlinearTermPlan`](@ref), writing the node
vector. Dispatches on the element type of `out`: a real vector receives the
equivalent real representation and a complex vector the complex one, and `z`
must be in the same representation. With `addlinearterm = true` the frequency
dependent linear term applied to `z` is added in the same pass; with
`addlinearterm = false` only the Josephson contribution is written, as the
second directional derivative requires, and `z` is not read.
"""
function applybackwardterm!(out::AbstractVector{<:Real},
    plan::NonlinearTermPlan, phimatrix::AbstractArray,
    xr::AbstractVector{<:Real}; addlinearterm::Bool = true)
    kptr = addlinearterm ? plan.kptr : plan.kptrzero
    bptr, bsrc, bcoef, kidx, kcoef, lptr, lwide, n = plan.bptr, plan.bsrc,
        plan.bcoef, plan.kidx, plan.kcoef, plan.lptr, plan.lwide, plan.ncomplex
    if plan.backend isa CPU
        hostitems!(backwardtermitem!, n, out, bptr, bsrc, bcoef, phimatrix,
            kptr, kidx, kcoef, xr, lptr, lwide)
    else
        plan.backward!(out, bptr, bsrc, bcoef, phimatrix, kptr, kidx, kcoef,
            xr, lptr, lwide; ndrange = n)
    end
    return out
end

function applybackwardterm!(out::AbstractVector{<:Complex},
    plan::NonlinearTermPlan, phimatrix::AbstractArray,
    xc::AbstractVector{<:Complex}; addlinearterm::Bool = true)
    kptr = addlinearterm ? plan.cptr : plan.cptrzero
    bptr, bsrc, bcoef, cidx, ccoef, n = plan.bptr, plan.bsrc, plan.bcoef,
        plan.cidx, plan.ccoef, plan.ncomplex
    if plan.backend isa CPU
        hostitems!(backwardtermitemcomplex!, n, out, bptr, bsrc, bcoef,
            phimatrix, kptr, cidx, ccoef, xc)
    else
        plan.backwardcomplex!(out, bptr, bsrc, bcoef, phimatrix, kptr, cidx,
            ccoef, xc; ndrange = n)
    end
    return out
end
