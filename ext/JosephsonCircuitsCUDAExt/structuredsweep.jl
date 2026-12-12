# The kernels of a sweep's structured factors (`StructuredLU.SweepFactors`):
# a warp a block, a lane a row of it, so that a column of an elimination or
# of a substitution needs only the warp's own shuffles, never a barrier of
# the block; the batch's systems are the second dimension of each launch's
# grid. Offsets are zero-based into a system's slice of the buffer, `len`
# entries long.
import JosephsonCircuits.StructuredLU: sweepeliminate!, sweepsubstitute!
using JosephsonCircuits.StructuredLU: SweepFactors, SWEEPCOLUMNS, SWEEPROWS, SWEEPPIVOTEPS

# the warps of a block of the update and substitution kernels, and the
# shared memory a block of the pivot kernel may take
const SWEEPWARPS = 4
const SWEEPSHARED = 48*1024
# the terms of a substitution's step a warp takes before the step's terms
# are shared among the warps of a block
const SWEEPSTEPTERMS = 8
# the most warps which share a step
const SWEEPSHAREDWARPS = 8
# the columns of a panel or of a pivot's LU a substitution reads ahead
const SWEEPAHEAD = 4

# the magnitude LAPACK's pivoting takes for a complex number
@inline cabs1(z) = abs(real(z)) + abs(imag(z))
# `y - a b` by four fused multiply-adds, and a reciprocal by two real ones,
# of the number scaled by its magnitude first, so that its squared modulus
# neither underflows nor overflows
@inline subprod(y::Complex{R}, a::Complex{R}, b::Complex{R}) where {R} =
    Complex(fma(imag(a), imag(b), fma(-real(a), real(b), real(y))),
        fma(-imag(a), real(b), fma(-real(a), imag(b), imag(y))))
@inline subprod(y::R, a::R, b::R) where {R<:Real} = fma(-a, b, y)
@inline function recip(z::Complex)
    t = inv(cabs1(z))
    w = z*t
    return conj(w)*(inv(abs2(w))*t)
end
@inline recip(z::Real) = inv(z)
# a pivot of the rounding error's size, or not finite, replaced by one of
# magnitude `SWEEPPIVOTEPS` in its own direction (along the real axis for
# a zero or a number which is not finite)
@inline function replacepivot(z::T) where {T}
    e = real(T)(SWEEPPIVOTEPS)
    a = cabs1(z)
    return isfinite(a) && a > 0 ? z*(e/a) : T(e)
end

# a replaced pivot of step `k` (from one) of system `s` (from zero) of a
# batch of `N` steps a system, recorded in its status (`SweepFactors`):
# the system's first such step, and the step's flag, after the batch's
# first statuses, whose number is the launch's systems
@inline function replaced!(status, s::Int, k::Int, N::Int)
    @inbounds begin
        status[s + 1] == 0 && (status[s + 1] = Int32(k))
        status[Int(gridDim().y) + s*N + k] = Int32(1)
    end
    return true
end

# One warp per dense pivot of a level and system: the pivot block in shared
# memory, factorized with partial pivoting by rows, its LU written back in
# the order of its pivots with each factor row's row of the block, its
# origin, and the inverse of that permutation; then each lower panel of the
# step in shared memory, a lane a row, solved against the LU, L inv(P D),
# and written back with its columns in the block's order. A zero pivot
# records its step, from one, in the system's status (`replaced!`).
function sweeppivotkernel!(buf::CuDeviceVector{T}, origin, inverse, reciprocal, status, dense, panels,
        r0::Int, count::Int, len::Int, ostride::Int, m::Int32) where {T}
    lane = (threadIdx().x - Int32(1)) & Int32(31)
    w = (threadIdx().x - Int32(1)) >> Int32(5)
    W = blockDim().x >> Int32(5)
    i = Int((blockIdx().x - Int32(1))*W + w)
    i >= count && return
    s = Int(blockIdx().y - Int32(1))
    mm = m*m
    sh = CuDynamicSharedArray(T, (2*Int(mm) + Int(m))*Int(W))
    so = (2*mm + m)*w
    po = so + mm
    ro = po + mm
    @inbounds begin
        row = 4*(r0 + i)
        doff = dense[row + 1] + s*len
        obase = dense[row + 2] + s*ostride
        pa = dense[row + 3]
        pb = dense[row + 4]
        e = lane
        while e < mm
            sh[so + e + Int32(1)] = buf[doff + Int(e) + 1]
            e += Int32(32)
        end
        org = lane
        sync_warp()
        for k in Int32(0):m - Int32(1)
            v = lane >= k && lane < m ? cabs1(sh[so + lane + k*m + Int32(1)]) : -one(real(T))
            v = isnan(v) ? zero(v) : v
            at = lane
            for h in (Int32(16), Int32(8), Int32(4), Int32(2), Int32(1))
                v2 = shfl_xor_sync(0xffffffff, v, h)
                a2 = shfl_xor_sync(0xffffffff, at, h)
                if v2 > v || (v2 == v && a2 < at)
                    v = v2
                    at = a2
                end
            end
            small = !(v > eps(real(T)))
            lane == Int32(0) && small && replaced!(status, s, dense[row + 2] ÷ Int(m) + 1, ostride ÷ Int(m))
            if at != k
                j = lane
                while j < m
                    t = sh[so + k + j*m + Int32(1)]
                    sh[so + k + j*m + Int32(1)] = sh[so + at + j*m + Int32(1)]
                    sh[so + at + j*m + Int32(1)] = t
                    j += Int32(32)
                end
            end
            # a pivot no larger than the rounding error is replaced
            if small
                lane == Int32(0) && (sh[so + k + k*m + Int32(1)] = replacepivot(sh[so + k + k*m + Int32(1)]))
                sync_warp()
            end
            ip = recip(sh[so + k + k*m + Int32(1)])
            lane == Int32(0) && (sh[ro + k + Int32(1)] = ip)
            ok = shfl_sync(0xffffffff, org, k + Int32(1))
            oa = shfl_sync(0xffffffff, org, at + Int32(1))
            lane == k && (org = oa)
            lane == at && (org = ok)
            sync_warp()
            if lane > k && lane < m
                l = sh[so + lane + k*m + Int32(1)]*ip
                sh[so + lane + k*m + Int32(1)] = l
                for j in k + Int32(1):m - Int32(1)
                    sh[so + lane + j*m + Int32(1)] = subprod(sh[so + lane + j*m + Int32(1)], l,
                        sh[so + k + j*m + Int32(1)])
                end
            end
            sync_warp()
        end
        e = lane
        while e < mm
            buf[doff + Int(e) + 1] = sh[so + e + Int32(1)]
            e += Int32(32)
        end
        if lane < m
            origin[obase + Int(lane) + 1] = org
            inverse[obase + Int(org) + 1] = lane
            reciprocal[obase + Int(lane) + 1] = sh[ro + lane + Int32(1)]
        end
        for p in pa:pb - 1
            poff = panels[p + 1] + s*len
            e = lane
            while e < mm
                sh[po + e + Int32(1)] = buf[poff + Int(e) + 1]
                e += Int32(32)
            end
            sync_warp()
            if lane < m
                # x U = a, then z L = x, L unit lower
                for j in Int32(0):m - Int32(1)
                    v = sh[po + lane + j*m + Int32(1)]
                    for q in Int32(0):j - Int32(1)
                        v = subprod(v, sh[po + lane + q*m + Int32(1)], sh[so + q + j*m + Int32(1)])
                    end
                    sh[po + lane + j*m + Int32(1)] = v*sh[ro + j + Int32(1)]
                end
                for j in m - Int32(1):Int32(-1):Int32(0)
                    v = sh[po + lane + j*m + Int32(1)]
                    for q in j + Int32(1):m - Int32(1)
                        v = subprod(v, sh[po + lane + q*m + Int32(1)], sh[so + q + j*m + Int32(1)])
                    end
                    sh[po + lane + j*m + Int32(1)] = v
                end
            end
            sync_warp()
            for j in Int32(0):m - Int32(1)
                oj = shfl_sync(0xffffffff, org, j + Int32(1))
                lane < m && (buf[poff + Int(lane + oj*m) + 1] = sh[po + lane + j*m + Int32(1)])
            end
            sync_warp()
        end
    end
    return
end

# One warp per pivot diagonal in its modes of a level and system, a lane a
# mode: a zero or infinite pivot recorded in the status, and each lower
# panel divided by the pivot, a dense one by columns
function sweepdiagonalkernel!(buf::CuDeviceVector{T}, reciprocal, status, diagonal, panels, r0::Int,
        count::Int, len::Int, ostride::Int, m::Int32) where {T}
    lane = (threadIdx().x - Int32(1)) & Int32(31)
    w = (threadIdx().x - Int32(1)) >> Int32(5)
    W = blockDim().x >> Int32(5)
    i = Int((blockIdx().x - Int32(1))*W + w)
    i >= count && return
    s = Int(blockIdx().y - Int32(1))
    @inbounds begin
        row = 5*(r0 + i)
        doff = diagonal[row + 1] + s*len
        ds = diagonal[row + 2]
        obase = diagonal[row + 3] + s*ostride
        pa = diagonal[row + 4]
        pb = diagonal[row + 5]
        d = lane < m ? buf[doff + Int(lane)*ds + 1] : one(T)
        small = !(isfinite(d) && cabs1(d) > eps(real(T)))
        lane < m && small && replaced!(status, s, diagonal[row + 3] ÷ Int(m) + 1, ostride ÷ Int(m))
        d = recip(small ? replacepivot(d) : d)
        lane < m && (reciprocal[obase + Int(lane) + 1] = d)
        for p in pa:pb - 1
            poff = panels[2p + 1] + s*len
            ps = panels[2p + 2]
            if ps == 0
                for j in Int32(0):m - Int32(1)
                    dj = shfl_sync(0xffffffff, d, j + Int32(1))
                    lane < m && (buf[poff + Int(lane + j*m) + 1] *= dj)
                end
            else
                lane < m && (buf[poff + Int(lane)*ps + 1] *= d)
            end
        end
    end
    return
end

# One warp per block a level updates and system, a lane a row: the block
# less every product which reaches it, in the order of the level's steps,
# a column at a time held in a register
function sweepupdatekernel!(buf::CuDeviceVector{T}, targets, products, r0::Int, count::Int,
        len::Int, m::Int32) where {T}
    lane = (threadIdx().x - Int32(1)) & Int32(31)
    w = (threadIdx().x - Int32(1)) >> Int32(5)
    W = blockDim().x >> Int32(5)
    # a warp takes `P` blocks, a group of `m` lanes each
    P = Int32(32) ÷ m
    grp = lane ÷ m
    i = Int((blockIdx().x - Int32(1))*W + w)*Int(P) + Int(grp)
    (grp >= P || i >= count) && return
    s = Int(blockIdx().y - Int32(1))
    r = Int(lane - grp*m)
    mi = Int(m)
    @inbounds begin
        row = 4*(r0 + i)
        coff = targets[row + 1] + s*len
        compact = targets[row + 2] == 1
        pa = targets[row + 3]
        pb = targets[row + 4]
        if compact
            c = buf[coff + r + 1]
            for p in pa:pb - 1
                q = 4p
                c = subprod(c, buf[products[q + 1] + s*len + r*products[q + 2] + 1],
                    buf[products[q + 3] + s*len + r*products[q + 4] + 1])
            end
            buf[coff + r + 1] = c
        else
            for j in 0:mi - 1
                c = buf[coff + r + j*mi + 1]
                for p in pa:pb - 1
                    q = 4p
                    lo = products[q + 1] + s*len
                    ls = products[q + 2]
                    uo = products[q + 3] + s*len
                    us = products[q + 4]
                    if ls == 0 && us == 0
                        for k in 0:mi - 1
                            c = subprod(c, buf[lo + r + k*mi + 1], buf[uo + k + j*mi + 1])
                        end
                    elseif ls == 0
                        c = subprod(c, buf[lo + r + j*mi + 1], buf[uo + j*us + 1])
                    elseif us == 0
                        c = subprod(c, buf[lo + r*ls + 1], buf[uo + r + j*mi + 1])
                    elseif r == j
                        c = subprod(c, buf[lo + r*ls + 1], buf[uo + r*us + 1])
                    end
                end
                buf[coff + r + j*mi + 1] = c
            end
        end
    end
    return
end

# One warp per step of a level, system and group of `SWEEPCOLUMNS`
# right-hand sides, a lane a row, the group in registers: substitution `D`
# (1 forward, 2 backward, 3 and 4 those of the transposed system) of the
# step's vector, its terms subtracted, those of the transposed system by
# the transposes of their panels, its pivot solved (backward, and forward
# for the transposed system), and the vector kept in the work `Y` in the
# plan's order; the forward substitutions read the right-hand side through
# `gather`, the backward ones write the solution through `scatter`.
@generated function sweepsubstkernel!(X, B, Y, buf::CuDeviceVector{T}, origin, inverse, reciprocal, steps,
        terms, gather, scatter, r0::Int, count::Int, len::Int, ostride::Int, m::Int32, n::Int,
        nrhs::Int, ::Val{D}, ::Val{V}) where {T,D,V}
    C = SWEEPCOLUMNS
    ys = [Symbol(:y, t) for t in 1:C]
    live(t) = :(c0 + $(t - 1) < nrhs)
    at(t) = :(s*n*nrhs + (c0 + $(t - 1))*n)
    load = D == 1 || D == 3 ?
        [:(act && $(live(t)) && ($(ys[t]) = B[g + $(at(t)) + 1])) for t in 1:C] :
        [:(act && $(live(t)) && ($(ys[t]) = Y[base + r + $(at(t)) + 1])) for t in 1:C]
    transposed = D >= 3
    # the entries a lane reads ahead of their use, `SWEEPAHEAD` columns of a
    # panel and their sources, or of a pivot's LU, so that their loads are
    # in flight together rather than one at a time
    U = SWEEPAHEAD
    as = [Symbol(:a, u) for u in 1:U]
    xs = [Symbol(:x, u, :_, t) for u in 1:U, t in 1:C]
    densea(q) = transposed ? :(buf[moff + $q + r*mi + 1]) : :(buf[moff + r + $q*mi + 1])
    denseload = vcat([:($(as[u]) = act && q0 + $(u - 1) < mi ? $(densea(:(q0 + $(u - 1)))) : zero(T)) for u in 1:U],
        [:($(xs[u, t]) = $(live(t)) && q0 + $(u - 1) < mi ? Y[src + q0 + $(u - 1) + $(at(t)) + 1] : zero(T))
            for u in 1:U for t in 1:C])
    densesub = [:(if q0 + $(u - 1) < mi
            $([:($(live(t)) && ($(ys[t]) = subprod($(ys[t]), $(as[u]), $(xs[u, t])))) for t in 1:C]...)
        end) for u in 1:U]
    diagsub = [:($(live(t)) && ($(ys[t]) = subprod($(ys[t]), a, Y[src + r + $(at(t)) + 1]))) for t in 1:C]
    shuffle(lanev) = [:($(ys[t]) = shfl_sync(0xffffffff, $(ys[t]), $lanev)) for t in 1:C]
    bcast(av, j) = [:($(ys[t]) = subprod($(ys[t]), $av, shfl_sync(0xffffffff, $(ys[t]), gb + $j + Int32(1))))
        for t in 1:C]
    multiply(dv) = [:($(ys[t]) *= $dv) for t in 1:C]
    pick(dv, j) = [:($(ys[t]) = r32 == $j ? $(ys[t])*$dv : $(ys[t])) for t in 1:C]
    # the pivot's LU, `entry(j)` the lane's entry of column (row, transposed)
    # `j`, below its diagonal (`below`) or above it: the columns `j0`,
    # `j0 + step`, ... read ahead, then each applied in turn, after the
    # diagonal's reciprocal where `diagonal`
    lu(entry, below, step, diagonal) = quote
        $([:($(as[u]) = (j = j0 + $(step*(u - 1)); act && Int32(0) <= j < m &&
            $(below ? :(r32 > j) : :(r32 < j)) ? $(entry(:j)) : zero(T))) for u in 1:U]...)
        $([:(let j = j0 + $(step*(u - 1))
            if Int32(0) <= j < m
                $(Expr(:block, (diagonal ? pick(:ir, :j) : [])..., bcast(as[u], :j)...))
            end
        end) for u in 1:U]...)
    end
    column(j) = :(buf[doff + r + Int($j)*mi + 1])
    row(j) = :(buf[doff + Int($j) + r*mi + 1])
    pivot = if D == 2
        quote
            ir = act ? reciprocal[obase + r + 1] : one(T)
            if ds != 0
                $(multiply(:ir)...)
            else
                o = act ? origin[obase + r + 1] : r32
                $(shuffle(:(gb + o + Int32(1)))...)
                for j0 in Int32(0):Int32($U):m - Int32(1)
                    $(lu(column, true, 1, false))
                end
                for j0 in m - Int32(1):Int32(-$U):Int32(0)
                    $(lu(column, false, -1, true))
                end
            end
        end
    elseif D == 3
        quote
            ir = act ? reciprocal[obase + r + 1] : one(T)
            if ds != 0
                $(multiply(:ir)...)
            else
                for j0 in Int32(0):Int32($U):m - Int32(1)
                    $(lu(row, true, 1, true))
                end
                for j0 in m - Int32(1):Int32(-$U):Int32(0)
                    $(lu(row, false, -1, false))
                end
                iv = act ? inverse[obase + r + 1] : r32
                $(shuffle(:(gb + iv + Int32(1)))...)
            end
        end
    else
        nothing
    end
    keep = [:(act && $(live(t)) && (Y[base + r + $(at(t)) + 1] = $(ys[t]))) for t in 1:C]
    store = D == 2 || D == 4 ?
        [:(act && $(live(t)) && (X[x + $(at(t)) + 1] = $(ys[t]))) for t in 1:C] : []
    # `V` warps of a block share the items' terms, a term each in turn; the
    # partial sums of the others are added to the first warp's in their
    # order, in shared memory, and the first goes on alone
    gathersums = V == 1 ? nothing : quote
        part = CuDynamicSharedArray(T, $((V - 1)*32*C))
        if wv > 0
            $([:(part[((wv - 1)*32 + Int(lane))*$C + $t] = $(ys[t])) for t in 1:C]...)
        end
        sync_threads()
        wv > 0 && return
        for u in 1:$(V - 1)
            $([:($(ys[t]) += part[((u - 1)*32 + Int(lane))*$C + $t]) for t in 1:C]...)
        end
    end
    quote
        lane = (threadIdx().x - Int32(1)) & Int32(31)
        w = (threadIdx().x - Int32(1)) >> Int32(5)
        W = blockDim().x >> Int32(5)
        # a warp takes `P` items, a group of `m` lanes each
        P = Int32(32) ÷ m
        grp = lane ÷ m
        r32 = lane - grp*m
        gb = grp*m
        groups = cld(nrhs, $C)
        # the warp's share of its items' terms, and its items
        wv = $(V == 1 ? 0 : :(Int(w)))
        w0 = $(V == 1 ? :(Int((blockIdx().x - Int32(1))*W + w)*Int(P)) : :(Int(blockIdx().x - Int32(1))*Int(P)))
        w0 >= count*groups && return
        item = w0 + Int(grp)
        i = item ÷ groups
        act = grp < P && i < count
        i = act ? i : 0
        c0 = (item % groups)*$C
        s = Int(blockIdx().y - Int32(1))
        mi = Int(m)
        r = Int(r32)
        @inbounds begin
            row = 5*(r0 + i)
            k = steps[row + 1]
            doff = steps[row + 2] + s*len
            ds = steps[row + 3]
            pa = steps[row + 4]
            pb = act ? steps[row + 5] : pa
            base = k*mi
            obase = k*mi + s*ostride
            $([:($(ys[t]) = zero(T)) for t in 1:C]...)
            g = act ? Int(gather[base + r + 1]) : 0
            if wv == 0
                $(load...)
            end
            for p in pa + wv:$V:pb - 1
                moff = terms[3p + 1] + s*len
                ms = terms[3p + 2]
                src = terms[3p + 3]*mi
                if ms == 0
                    for q0 in 0:$U:mi - 1
                        $(denseload...)
                        $(densesub...)
                    end
                elseif act
                    a = buf[moff + r*ms + 1]
                    $(diagsub...)
                end
            end
            $gathersums
            $pivot
            $(keep...)
            x = act ? Int(scatter[base + r + 1]) : 0
            $(store...)
        end
        return
    end
end

# the warps which share a substitution's step of `terms` terms: one a
# `SWEEPSTEPTERMS` of them, a power of two, at most `SWEEPSHAREDWARPS`
sharedwarps(terms::Int) = min(nextpow(2, cld(max(terms, 1), SWEEPSTEPTERMS)), SWEEPSHAREDWARPS)

# the columns a lane of the wide update kernel holds for its `R` rows
widecolumns(R::Int) = max(2, 12 ÷ R)

function sweepeliminate!(F::SweepFactors{T,<:CuVector}, l::Int) where {T}
    s = F.schedule
    s.m > SWEEPROWS && return sweepwideeliminate!(F, l)
    d, g, t, _ = s.levels[l]
    m = Int32(s.m)
    if !isempty(d)
        W = clamp(SWEEPSHARED ÷ ((2*s.m + 1)*s.m*sizeof(T)), 1, SWEEPWARPS)
        @cuda threads = 32W blocks = (cld(length(d), W), F.nb) shmem = (2*s.m + 1)*s.m*W*sizeof(T) sweeppivotkernel!(
            F.buf, F.origin, F.inverse, F.reciprocal, F.status, F.tables.dense, F.tables.densepanels,
            first(d) - 1, length(d), s.length, s.N*s.m, m)
    end
    if !isempty(g)
        @cuda threads = 32SWEEPWARPS blocks = (cld(length(g), SWEEPWARPS), F.nb) sweepdiagonalkernel!(
            F.buf, F.reciprocal, F.status, F.tables.diagonal, F.tables.diagonalpanels, first(g) - 1,
            length(g), s.length, s.N*s.m, m)
    end
    if !isempty(t)
        @cuda threads = 32SWEEPWARPS blocks = (cld(cld(length(t), 32 ÷ s.m), SWEEPWARPS), F.nb) sweepupdatekernel!(
            F.buf, F.tables.targets, F.tables.products, first(t) - 1, length(t), s.length, m)
    end
    return nothing
end

function sweepsubstitute!(X::CuArray{T,3}, F::SweepFactors{T,<:CuVector}, B::CuArray{T,3}, l::Int,
        D::Int) where {T}
    s = F.schedule
    s.m > SWEEPROWS && return sweepwidesubstitute!(X, F, B, l, D)
    steps = s.levels[l][4]
    isempty(steps) && return nothing
    gather = D == 1 ? F.rowperm : F.perm
    scatter = D == 2 ? F.perm : F.rowperm
    items = length(steps)*cld(F.nrhs, SWEEPCOLUMNS)
    args = (X, B, F.work, F.buf, F.origin, F.inverse, F.reciprocal, F.tables.substitutions[D], F.tables.terms[D],
        gather, scatter, first(steps) - 1, length(steps), s.length, s.N*s.m, Int32(s.m), s.n, F.nrhs, Val(D))
    # a level whose steps have many terms shares each step's among the
    # warps of a block (`sharedwarps`)
    V = sharedwarps(s.longest[l][D])
    if V == 1
        @cuda threads = 32SWEEPWARPS blocks = (cld(cld(items, 32 ÷ s.m), SWEEPWARPS), F.nb) sweepsubstkernel!(
            args..., Val(1))
    else
        @cuda threads = 32V blocks = (cld(items, 32 ÷ s.m), F.nb) shmem = (V - 1)*32*SWEEPCOLUMNS*sizeof(T) sweepsubstkernel!(
            args..., Val(V))
    end
    return nothing
end

# Blocks wider than a warp: a warp still takes a block, each lane `R`
# rows of it, `lane + 32t` for `t` below `R`, so that a column needs only
# the warp's barrier. The pivot block is factorized in place in the buffer,
# whose rows a lane reads and writes coalesced with the others', and the
# substitutions' pivot solves hold their vector in shared memory.

# the largest `v`, ties to the smaller `at`, over the warp
@inline function warpargmax(v, at)
    for h in (Int32(16), Int32(8), Int32(4), Int32(2), Int32(1))
        v2 = shfl_xor_sync(0xffffffff, v, h)
        a2 = shfl_xor_sync(0xffffffff, at, h)
        if v2 > v || (v2 == v && a2 < at)
            v = v2
            at = a2
        end
    end
    return v, at
end

# One warp per dense pivot of a level and system, as `sweeppivotkernel!`:
# the pivot factorized with partial pivoting by rows in place, its rows'
# origins kept in shared memory; its lower panels are solved by
# `sweepwidepanelkernel!`.
function sweepwidepivotkernel!(buf::CuDeviceVector{T}, origin, inverse, reciprocal, status, dense,
        r0::Int, count::Int, len::Int, ostride::Int, m::Int32, ::Val{R}) where {T,R}
    lane = (threadIdx().x - Int32(1)) & Int32(31)
    w = (threadIdx().x - Int32(1)) >> Int32(5)
    W = blockDim().x >> Int32(5)
    i = Int((blockIdx().x - Int32(1))*W + w)
    i >= count && return
    s = Int(blockIdx().y - Int32(1))
    mi = Int(m)
    sh = CuDynamicSharedArray(Int32, mi*Int(W))
    org = mi*Int(w)
    @inbounds begin
        row = 4*(r0 + i)
        doff = dense[row + 1] + s*len
        obase = dense[row + 2] + s*ostride
        e = Int(lane)
        while e < mi
            sh[org + e + 1] = Int32(e)
            e += 32
        end
        sync_warp()
        for k in 0:mi - 1
            v = -one(real(T))
            at = lane
            for t in 0:R - 1
                r = Int(lane) + 32t
                if r >= k && r < mi
                    c = cabs1(buf[doff + r + k*mi + 1])
                    c = isnan(c) ? zero(c) : c
                    if c > v
                        v = c
                        at = Int32(r)
                    end
                end
            end
            v, at = warpargmax(v, at)
            small = !(v > eps(real(T)))
            lane == Int32(0) && small && replaced!(status, s, dense[row + 2] ÷ mi + 1, ostride ÷ mi)
            a = Int(at)
            if a != k
                j = Int(lane)
                while j < mi
                    x = buf[doff + k + j*mi + 1]
                    buf[doff + k + j*mi + 1] = buf[doff + a + j*mi + 1]
                    buf[doff + a + j*mi + 1] = x
                    j += 32
                end
                if lane == Int32(0)
                    o = sh[org + k + 1]
                    sh[org + k + 1] = sh[org + a + 1]
                    sh[org + a + 1] = o
                end
            end
            sync_warp()
            if small
                lane == Int32(0) && (buf[doff + k + k*mi + 1] = replacepivot(buf[doff + k + k*mi + 1]))
                sync_warp()
            end
            ip = recip(buf[doff + k + k*mi + 1])
            lane == Int32(0) && (reciprocal[obase + k + 1] = ip)
            for t in 0:R - 1
                r = Int(lane) + 32t
                if r > k && r < mi
                    l = buf[doff + r + k*mi + 1]*ip
                    buf[doff + r + k*mi + 1] = l
                    for j in k + 1:mi - 1
                        buf[doff + r + j*mi + 1] = subprod(buf[doff + r + j*mi + 1], l, buf[doff + k + j*mi + 1])
                    end
                end
            end
            sync_warp()
        end
        e = Int(lane)
        while e < mi
            o = sh[org + e + 1]
            origin[obase + e + 1] = o
            inverse[obase + Int(o) + 1] = Int32(e)
            e += 32
        end
    end
    return
end

# One warp per lower panel of a level's dense pivots and system: the
# panel solved in place against its pivot's LU, row by row, L inv(P D),
# then its columns put in the block's order by rotating each cycle of the
# pivot's row origins, whose leaders (the smallest position of each) the
# warp finds first, in shared memory with the origins.
function sweepwidepanelkernel!(buf::CuDeviceVector{T}, origin, reciprocal, dense, panels, owner,
        p0::Int, count::Int, len::Int, ostride::Int, m::Int32, ::Val{R}) where {T,R}
    lane = (threadIdx().x - Int32(1)) & Int32(31)
    w = (threadIdx().x - Int32(1)) >> Int32(5)
    W = blockDim().x >> Int32(5)
    i = Int((blockIdx().x - Int32(1))*W + w)
    i >= count && return
    s = Int(blockIdx().y - Int32(1))
    mi = Int(m)
    sh = CuDynamicSharedArray(Int32, 2*mi*Int(W))
    org = 2*mi*Int(w)
    lead = org + mi
    @inbounds begin
        p = p0 + i
        row = 4*owner[p + 1]
        doff = dense[row + 1] + s*len
        obase = dense[row + 2] + s*ostride
        poff = panels[p + 1] + s*len
        e = Int(lane)
        while e < mi
            sh[org + e + 1] = origin[obase + e + 1]
            e += 32
        end
        sync_warp()
        e = Int(lane)
        while e < mi
            o = Int(sh[org + e + 1])
            q = o
            least = true
            while q != e
                least &= q > e
                q = Int(sh[org + q + 1])
            end
            sh[lead + e + 1] = Int32(least && o != e)
            e += 32
        end
        sync_warp()
        for t in 0:R - 1
            r = Int(lane) + 32t
            r < mi || continue
            # x U = a, then z L = x, L unit lower
            for j in 0:mi - 1
                x = buf[poff + r + j*mi + 1]
                for q in 0:j - 1
                    x = subprod(x, buf[poff + r + q*mi + 1], buf[doff + q + j*mi + 1])
                end
                buf[poff + r + j*mi + 1] = x*reciprocal[obase + j + 1]
            end
            for j in mi - 1:-1:0
                x = buf[poff + r + j*mi + 1]
                for q in j + 1:mi - 1
                    x = subprod(x, buf[poff + r + q*mi + 1], buf[doff + q + j*mi + 1])
                end
                buf[poff + r + j*mi + 1] = x
            end
            # column j to column origin(j), a cycle at a time
            for j0 in 0:mi - 1
                sh[lead + j0 + 1] == Int32(0) && continue
                carry = buf[poff + r + j0*mi + 1]
                j = j0
                while true
                    q = Int(sh[org + j + 1])
                    x = buf[poff + r + q*mi + 1]
                    buf[poff + r + q*mi + 1] = carry
                    carry = x
                    j = q
                    q == j0 && break
                end
            end
        end
    end
    return
end

# One warp per pivot diagonal in its modes of a level and system, as
# `sweepdiagonalkernel!`, a lane `R` modes
function sweepwidediagonalkernel!(buf::CuDeviceVector{T}, reciprocal, status, diagonal, panels, r0::Int,
        count::Int, len::Int, ostride::Int, m::Int32, ::Val{R}) where {T,R}
    lane = (threadIdx().x - Int32(1)) & Int32(31)
    w = (threadIdx().x - Int32(1)) >> Int32(5)
    W = blockDim().x >> Int32(5)
    i = Int((blockIdx().x - Int32(1))*W + w)
    i >= count && return
    s = Int(blockIdx().y - Int32(1))
    mi = Int(m)
    @inbounds begin
        row = 5*(r0 + i)
        doff = diagonal[row + 1] + s*len
        ds = diagonal[row + 2]
        obase = diagonal[row + 3] + s*ostride
        pa = diagonal[row + 4]
        pb = diagonal[row + 5]
        for t in 0:R - 1
            r = Int(lane) + 32t
            r < mi || continue
            d = buf[doff + r*ds + 1]
            small = !(isfinite(d) && cabs1(d) > eps(real(T)))
            small && replaced!(status, s, diagonal[row + 3] ÷ mi + 1, ostride ÷ mi)
            reciprocal[obase + r + 1] = recip(small ? replacepivot(d) : d)
        end
        sync_warp()
        for p in pa:pb - 1
            poff = panels[2p + 1] + s*len
            ps = panels[2p + 2]
            for t in 0:R - 1
                r = Int(lane) + 32t
                r < mi || continue
                if ps == 0
                    for j in 0:mi - 1
                        buf[poff + r + j*mi + 1] *= reciprocal[obase + j + 1]
                    end
                else
                    buf[poff + r*ps + 1] *= reciprocal[obase + r + 1]
                end
            end
        end
    end
    return
end

# One warp per block a level updates, tile of `J` of its columns and
# system, as `sweepupdatekernel!`, a lane `R` rows of the tile held in
# registers, so that an entry of a dense lower factor is read once for `J`
# columns and one of a dense upper factor once for the warp; a block
# diagonal in its modes is the first tile's alone
@generated function sweepwideupdatekernel!(buf::CuDeviceVector{T}, targets, products, r0::Int, count::Int,
        len::Int, m::Int32, ::Val{R}, ::Val{J}) where {T,R,J}
    acc(t, u) = Symbol(:c_, t, :_, u)
    ok(t, u) = :(rows[$t] < mi && j0 + $(u - 1) < mi)
    cidx(t, u) = :(coff + rows[$t] + (j0 + $(u - 1))*mi + 1)
    loadc = [:($(acc(t, u)) = $(ok(t, u)) ? buf[$(cidx(t, u))] : zero(T)) for t in 1:R for u in 1:J]
    storec = [:($(ok(t, u)) && (buf[$(cidx(t, u))] = $(acc(t, u)))) for t in 1:R for u in 1:J]
    ls = [Symbol(:l_, t) for t in 1:R]
    us = [Symbol(:u_, u) for u in 1:J]
    densek = quote
        for k in 0:mi - 1
            $([:($(ls[t]) = rows[$t] < mi ? buf[lo + rows[$t] + k*mi + 1] : zero(T)) for t in 1:R]...)
            $([:($(us[u]) = j0 + $(u - 1) < mi ? buf[uo + k + (j0 + $(u - 1))*mi + 1] : zero(T)) for u in 1:J]...)
            $([:($(acc(t, u)) = subprod($(acc(t, u)), $(ls[t]), $(us[u]))) for t in 1:R for u in 1:J]...)
        end
    end
    # a diagonal upper factor: (L U)[r, j] = L[r, j] U[j]
    diagu = [:($(ok(t, u)) && ($(acc(t, u)) = subprod($(acc(t, u)), buf[lo + rows[$t] + (j0 + $(u - 1))*mi + 1],
        buf[uo + (j0 + $(u - 1))*us_ + 1]))) for t in 1:R for u in 1:J]
    # a diagonal lower factor: (L U)[r, j] = L[r] U[r, j]
    diagl = [:($(ok(t, u)) && ($(acc(t, u)) = subprod($(acc(t, u)), buf[lo + rows[$t]*ls_ + 1],
        buf[uo + rows[$t] + (j0 + $(u - 1))*mi + 1]))) for t in 1:R for u in 1:J]
    diagd = [:($(ok(t, u)) && rows[$t] == j0 + $(u - 1) && ($(acc(t, u)) = subprod($(acc(t, u)),
        buf[lo + rows[$t]*ls_ + 1], buf[uo + rows[$t]*us_ + 1]))) for t in 1:R for u in 1:J]
    quote
        lane = (threadIdx().x - Int32(1)) & Int32(31)
        w = (threadIdx().x - Int32(1)) >> Int32(5)
        W = blockDim().x >> Int32(5)
        mi = Int(m)
        tiles = cld(mi, $J)
        item = Int((blockIdx().x - Int32(1))*W + w)
        item >= count*tiles && return
        i = item ÷ tiles
        tile = item % tiles
        s = Int(blockIdx().y - Int32(1))
        rows = $(Expr(:tuple, [:(Int(lane) + $(32*(t - 1))) for t in 1:R]...))
        @inbounds begin
            row = 4*(r0 + i)
            coff = targets[row + 1] + s*len
            compact = targets[row + 2] == 1
            compact && tile > 0 && return
            pa = targets[row + 3]
            pb = targets[row + 4]
            if compact
                for t in 1:$R
                    r = rows[t]
                    r < mi || continue
                    c = buf[coff + r + 1]
                    for p in pa:pb - 1
                        q = 4p
                        c = subprod(c, buf[products[q + 1] + s*len + r*products[q + 2] + 1],
                            buf[products[q + 3] + s*len + r*products[q + 4] + 1])
                    end
                    buf[coff + r + 1] = c
                end
            else
                let j0 = tile*$J
                    $(loadc...)
                    for p in pa:pb - 1
                        q = 4p
                        lo = products[q + 1] + s*len
                        ls_ = products[q + 2]
                        uo = products[q + 3] + s*len
                        us_ = products[q + 4]
                        if ls_ == 0 && us_ == 0
                            $densek
                        elseif ls_ == 0
                            $(diagu...)
                        elseif us_ == 0
                            $(diagl...)
                        else
                            $(diagd...)
                        end
                    end
                    $(storec...)
                end
            end
        end
        return
    end
end

# One warp per step of a level, system and group of `SWEEPCOLUMNS`
# right-hand sides, as `sweepsubstkernel!`, a lane `R` rows of the group
# in registers; a dense pivot is solved on the vector in shared memory.
@generated function sweepwidesubstkernel!(X, B, Y, buf::CuDeviceVector{T}, origin, inverse, reciprocal, steps,
        terms, gather, scatter, r0::Int, count::Int, len::Int, ostride::Int, m::Int32, n::Int,
        nrhs::Int, ::Val{D}, ::Val{R}) where {T,D,R}
    C = SWEEPCOLUMNS
    y(t, c) = Symbol(:y_, t, :_, c)
    live(c) = :(c0 + $(c - 1) < nrhs)
    at(c) = :(s*n*nrhs + (c0 + $(c - 1))*n)
    ok(t, c) = :(rows[$t] < mi && $(live(c)))
    all2(f) = [f(t, c) for t in 1:R for c in 1:C]
    load = D == 1 || D == 3 ?
        all2((t, c) -> :($(ok(t, c)) && ($(y(t, c)) = B[Int(gather[base + rows[$t] + 1]) + $(at(c)) + 1]))) :
        all2((t, c) -> :($(ok(t, c)) && ($(y(t, c)) = Y[base + rows[$t] + $(at(c)) + 1])))
    transposed = D >= 3
    densea(t) = transposed ? :(buf[moff + q + rows[$t]*mi + 1]) : :(buf[moff + rows[$t] + q*mi + 1])
    as = [Symbol(:a_, t) for t in 1:R]
    densesub = quote
        for q in 0:mi - 1
            $([:($(as[t]) = rows[$t] < mi ? $(densea(t)) : zero(T)) for t in 1:R]...)
            $([:($(live(c)) && (yq = Y[src + q + $(at(c)) + 1];
                $([:($(y(t, c)) = subprod($(y(t, c)), $(as[t]), yq)) for t in 1:R]...))) for c in 1:C]...)
        end
    end
    diagsub = all2((t, c) -> :($(ok(t, c)) && ($(y(t, c)) = subprod($(y(t, c)), buf[moff + rows[$t]*ms + 1],
        Y[src + rows[$t] + $(at(c)) + 1]))))
    # the vector in shared memory, row r and column c at `v + r + c m`
    sv(r, c) = :(sh[v + $r + $(c - 1)*mi + 1])
    toshared = all2((t, c) -> :(rows[$t] < mi && ($(sv(:(rows[$t]), c)) = $(y(t, c)))))
    fromshared = all2((t, c) -> :(rows[$t] < mi && ($(y(t, c)) = $(sv(:(rows[$t]), c)))))
    permuted(p) = all2((t, c) -> :(rows[$t] < mi && ($(y(t, c)) = $(sv(:(Int($p[obase + rows[$t] + 1])), c)))))
    scaled = all2((t, c) -> :(rows[$t] < mi && ($(y(t, c)) *= reciprocal[obase + rows[$t] + 1])))
    # in shared memory: the rows of `sel` less `a[r]` times row `j`
    eliminate(sel, a) = quote
        for t in 1:$R
            r = rows[t]
            if r < mi && $sel
                a = $a
                $([:($(sv(:r, c)) = subprod($(sv(:r, c)), a, $(sv(:j, c)))) for c in 1:C]...)
            end
        end
        sync_warp()
    end
    scalej = quote
        if lane == Int32(j & 31)
            ir = reciprocal[obase + j + 1]
            $([:($(sv(:j, c)) *= ir) for c in 1:C]...)
        end
        sync_warp()
    end
    pivot = if D == 2
        quote
            if ds != 0
                $(scaled...)
            else
                $(toshared...)
                sync_warp()
                $(permuted(:origin)...)
                sync_warp()
                $(toshared...)
                sync_warp()
                for j in 0:mi - 1
                    $(eliminate(:(r > j), :(buf[doff + r + j*mi + 1])))
                end
                for j in mi - 1:-1:0
                    $scalej
                    $(eliminate(:(r < j), :(buf[doff + r + j*mi + 1])))
                end
                $(fromshared...)
            end
        end
    elseif D == 3
        quote
            if ds != 0
                $(scaled...)
            else
                $(toshared...)
                sync_warp()
                for j in 0:mi - 1
                    $scalej
                    $(eliminate(:(r > j), :(buf[doff + j + r*mi + 1])))
                end
                for j in mi - 1:-1:0
                    $(eliminate(:(r < j), :(buf[doff + j + r*mi + 1])))
                end
                $(permuted(:inverse)...)
            end
        end
    else
        nothing
    end
    keep = all2((t, c) -> :($(ok(t, c)) && (Y[base + rows[$t] + $(at(c)) + 1] = $(y(t, c)))))
    store = D == 2 || D == 4 ?
        all2((t, c) -> :($(ok(t, c)) && (X[Int(scatter[base + rows[$t] + 1]) + $(at(c)) + 1] = $(y(t, c))))) : []
    quote
        lane = (threadIdx().x - Int32(1)) & Int32(31)
        w = (threadIdx().x - Int32(1)) >> Int32(5)
        W = blockDim().x >> Int32(5)
        groups = cld(nrhs, $C)
        item = Int((blockIdx().x - Int32(1))*W + w)
        item >= count*groups && return
        i = item ÷ groups
        c0 = (item % groups)*$C
        s = Int(blockIdx().y - Int32(1))
        mi = Int(m)
        rows = $(Expr(:tuple, [:(Int(lane) + $(32*(t - 1))) for t in 1:R]...))
        sh = CuDynamicSharedArray(T, $C*mi*Int(W))
        v = $C*mi*Int(w)
        @inbounds begin
            row = 5*(r0 + i)
            k = steps[row + 1]
            doff = steps[row + 2] + s*len
            ds = steps[row + 3]
            pa = steps[row + 4]
            pb = steps[row + 5]
            base = k*mi
            obase = k*mi + s*ostride
            $(all2((t, c) -> :($(y(t, c)) = zero(T)))...)
            $(load...)
            for p in pa:pb - 1
                moff = terms[3p + 1] + s*len
                ms = terms[3p + 2]
                src = terms[3p + 3]*mi
                if ms == 0
                    $densesub
                else
                    $(diagsub...)
                end
            end
            $pivot
            $(keep...)
            $(store...)
        end
        return
    end
end

function sweepwideeliminate!(F::SweepFactors{T,<:CuVector}, l::Int) where {T}
    s = F.schedule
    d, g, t, _ = s.levels[l]
    m = Int32(s.m)
    R = Val(cld(s.m, 32))
    if !isempty(d)
        @cuda threads = 32SWEEPWARPS blocks = (cld(length(d), SWEEPWARPS), F.nb) shmem = s.m*SWEEPWARPS*sizeof(Int32) sweepwidepivotkernel!(
            F.buf, F.origin, F.inverse, F.reciprocal, F.status, F.tables.dense,
            first(d) - 1, length(d), s.length, s.N*s.m, m, R)
        # the level's lower panels, those of its dense pivots in turn
        pa = s.dense[4*(first(d) - 1) + 3]
        pb = s.dense[4*(last(d) - 1) + 4]
        if pb > pa
            @cuda threads = 32SWEEPWARPS blocks = (cld(pb - pa, SWEEPWARPS), F.nb) shmem = 2*s.m*SWEEPWARPS*sizeof(Int32) sweepwidepanelkernel!(
                F.buf, F.origin, F.reciprocal, F.tables.dense, F.tables.densepanels, F.tables.denseowner,
                pa, pb - pa, s.length, s.N*s.m, m, R)
        end
    end
    if !isempty(g)
        @cuda threads = 32SWEEPWARPS blocks = (cld(length(g), SWEEPWARPS), F.nb) sweepwidediagonalkernel!(
            F.buf, F.reciprocal, F.status, F.tables.diagonal, F.tables.diagonalpanels, first(g) - 1,
            length(g), s.length, s.N*s.m, m, R)
    end
    if !isempty(t)
        J = widecolumns(cld(s.m, 32))
        @cuda threads = 32SWEEPWARPS blocks = (cld(length(t)*cld(s.m, J), SWEEPWARPS), F.nb) sweepwideupdatekernel!(
            F.buf, F.tables.targets, F.tables.products, first(t) - 1, length(t), s.length, m, R, Val(J))
    end
    return nothing
end

function sweepwidesubstitute!(X::CuArray{T,3}, F::SweepFactors{T,<:CuVector}, B::CuArray{T,3}, l::Int,
        D::Int) where {T}
    s = F.schedule
    steps = s.levels[l][4]
    isempty(steps) && return nothing
    gather = D == 1 ? F.rowperm : F.perm
    scatter = D == 2 ? F.perm : F.rowperm
    items = length(steps)*cld(F.nrhs, SWEEPCOLUMNS)
    perwarp = SWEEPCOLUMNS*s.m*sizeof(T)
    W = clamp(SWEEPSHARED ÷ perwarp, 1, SWEEPWARPS)
    perwarp <= SWEEPSHARED || throw(ArgumentError(
        "the sweep's structured substitutions take node blocks of at most $(SWEEPSHARED ÷ (SWEEPCOLUMNS*sizeof(T))) rows in $(T)"))
    @cuda threads = 32W blocks = (cld(items, W), F.nb) shmem = perwarp*W sweepwidesubstkernel!(
        X, B, F.work, F.buf, F.origin, F.inverse, F.reciprocal, F.tables.substitutions[D], F.tables.terms[D],
        gather, scatter, first(steps) - 1, length(steps), s.length, s.N*s.m, Int32(s.m), s.n,
        F.nrhs, Val(D), Val(cld(s.m, 32)))
    return nothing
end
