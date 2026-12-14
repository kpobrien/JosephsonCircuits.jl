# === the host's small dense kernels ===
#
# The dense operations of the structured factorization, and their solves,
# on complex blocks of order at most
# [`SMALLKERNELORDER`](@ref) and real ones of order at most
# [`REALKERNELORDER`](@ref), in plain loops which take no lock: at these
# orders they are faster than OpenBLAS alone, and OpenBLAS serializes the
# buffers of small calls made by several tasks at once. For complex blocks
# each kernel copies the operand it streams into real and imaginary planes,
# its rows contiguous
# and padded to whole tiles, and forms its products a tile at a time
# (`tilesub!`): `TILEROWS` rows by `TILECOLS` columns of the result held
# in registers through the whole sum, each step one vector load of each
# plane of the operand's column and four real multiply-adds per entry with
# the other operand's entries broadcast, the same flops as the complex
# product. The planes live in a work vector of complex entries the caller
# holds, read through its pointer as reals ([`smallkernelwork`](@ref)).
# Real blocks take the same LU and panel solves on one plane, and a solve
# through the LU (see real blocks below).

"""
    SMALLKERNELORDER

The largest order of a dense block which complex structured factors
eliminate and solve through the small dense kernels ([`smallmul!`](@ref), [`smalllu!`](@ref),
[`smallpanelsolve!`](@ref)) rather than BLAS and LAPACK; real blocks take
them to [`REALKERNELORDER`](@ref). Up to this order the kernels are as
fast as single-threaded OpenBLAS alone, and faster than it beside other
tasks, whose calls OpenBLAS serializes on the lock of its buffers; the
blocks taking the kernels solve a complex right-hand side of several
columns through `splitlusolve!`, whose planes of a pass fit a first level
data cache up to this order.
"""
const SMALLKERNELORDER = 96

# The rows and columns of the tile of a product held in registers: sixteen
# rows, two vectors of double precision or one of single in each plane on
# a machine with 512 bit vectors, by four columns, sixteen accumulators.
const TILEROWS = 16
const TILECOLS = 4
# the columns of a real update's tile and of the real LU's panels: eight,
# eight accumulators of single precision or sixteen of double
const REALTILECOLS = 8

# the rows of a plane, `m` padded to whole tiles
planerows(m::Integer, ::Type) = TILEROWS*cld(m, TILEROWS)

"""
    smallkernelwork(T, m, n)

The entries of work the kernels need for blocks of order at most `n` with
panels of at most `m` rows: for complex blocks the planes of the operand
they pack, the largest of a panel of `m` padded rows by `n` columns, of
its transpose, `n` padded rows by `m` columns, and of the block, padded
and a tile more, and those of a tile of the result, in complex entries;
for real ones, which take no products, the plane of a block or panel of
`n` columns.
"""
smallkernelwork(::Type{T}, m::Integer, n::Integer) where {T} =
    T <: Real ? (planerows(max(m, n), real(T)) + TILEROWS)*n :
        max(planerows(m, real(T))*n, planerows(n, real(T))*m,
            (planerows(n, real(T)) + TILEROWS)*n) + TILEROWS*TILECOLS

# a tile's rows of a plane, from offset `o`
@inline tileload(w::Ptr{R}, o::Int, ::Val{N} = Val(TILEROWS)) where {R,N} =
    unsafe_load(Ptr{NTuple{N,R}}(w + sizeof(R)*o))
@inline tilestore!(w::Ptr{R}, o::Int, x::NTuple{N,R}) where {R,N} =
    unsafe_store!(Ptr{NTuple{N,R}}(w + sizeof(R)*o), x)
# `c + a*b` for a tile's rows and a broadcast `b`
@inline tilefma(a::NTuple{N,R}, b::R, c::NTuple{N,R}) where {N,R} =
    ntuple(i -> muladd(a[i], b, c[i]), Val(N))

# The product's tile: the `TILEROWS` rows from `x` (real) and `y`
# (imaginary) of `TILECOLS` columns `ldx` apart, from zero unless `load`,
# less the sum over `p` in `ps` of the rows from `a + (p - 1)*lda`, `b +
# (p - 1)*lda` times `c(p, j)` for column `j`: the tile held in registers
# through the sum and stored once.
@inline function tilesub!(w::Ptr{R}, x::Int, y::Int, ldx::Int, a::Int,
    b::Int, lda::Int, ps::AbstractUnitRange{Int}, c::F, load::Bool) where {R,F}
    z = ntuple(_ -> zero(R), Val(TILEROWS))
    @nexprs 4 j -> (xr_j = load ? tileload(w, x + (j - 1)*ldx) : z;
        xi_j = load ? tileload(w, y + (j - 1)*ldx) : z)
    for p in ps
        o = (p - 1)*lda
        ar = tileload(w, a + o); ai = tileload(w, b + o)
        @nexprs 4 j -> begin
            c_j = c(p, j); cr_j = R(real(c_j)); ci_j = R(imag(c_j))
            xr_j = tilefma(ai, ci_j, tilefma(ar, -cr_j, xr_j))
            xi_j = tilefma(ar, -ci_j, tilefma(ai, -cr_j, xi_j))
        end
    end
    @nexprs 4 j -> (tilestore!(w, x + (j - 1)*ldx, xr_j);
        tilestore!(w, y + (j - 1)*ldx, xi_j))
    return nothing
end

# The update every kernel is made of: rows `lo:hi` of the column at `x`
# (real plane) and `y` (imaginary plane) less the sum over `p` in `ps` of
# the column at `a + (p - 1)*ld`, `b + (p - 1)*ld` times `c(p)`, in the
# planes of `w`, eight columns at a time with the products summed pairwise,
# so that a pass holds its partial sums in registers and the chain of
# additions through the column is short.
@inline function planesub!(w::Ptr{R}, x::Int, y::Int, a::Int, b::Int, ld::Int,
    ps::AbstractUnitRange{Int}, c::F, lo::Int, hi::Int) where {R,F}
    p = first(ps)
    while p + 7 <= last(ps)
        @nexprs 8 q -> (c_q = c(p + q - 1); nr_q = -real(c_q);
            ci_q = imag(c_q); ni_q = -ci_q; o_q = (p + q - 2)*ld)
        @simd ivdep for i in lo:hi
            @nexprs 8 q -> (ar_q = unsafe_load(w, a + o_q + i);
                ai_q = unsafe_load(w, b + o_q + i))
            @nexprs 8 q -> (sr_q = muladd(ar_q, nr_q, ai_q*ci_q);
                si_q = muladd(ar_q, ni_q, ai_q*nr_q))
            unsafe_store!(w, unsafe_load(w, x + i) + (((sr_1 + sr_2) +
                (sr_3 + sr_4)) + ((sr_5 + sr_6) + (sr_7 + sr_8))), x + i)
            unsafe_store!(w, unsafe_load(w, y + i) + (((si_1 + si_2) +
                (si_3 + si_4)) + ((si_5 + si_6) + (si_7 + si_8))), y + i)
        end
        p += 8
    end
    while p + 1 <= last(ps)
        @nexprs 2 q -> (c_q = c(p + q - 1); nr_q = -real(c_q);
            ci_q = imag(c_q); ni_q = -ci_q; o_q = (p + q - 2)*ld)
        @simd ivdep for i in lo:hi
            @nexprs 2 q -> (ar_q = unsafe_load(w, a + o_q + i);
                ai_q = unsafe_load(w, b + o_q + i))
            @nexprs 2 q -> (sr_q = muladd(ar_q, nr_q, ai_q*ci_q);
                si_q = muladd(ar_q, ni_q, ai_q*nr_q))
            unsafe_store!(w, unsafe_load(w, x + i) + (sr_1 + sr_2), x + i)
            unsafe_store!(w, unsafe_load(w, y + i) + (si_1 + si_2), y + i)
        end
        p += 2
    end
    if p <= last(ps)
        c1 = c(p); nr = -real(c1); ci = imag(c1); ni = -ci; o = (p - 1)*ld
        @simd ivdep for i in lo:hi
            ar = unsafe_load(w, a + o + i); ai = unsafe_load(w, b + o + i)
            unsafe_store!(w, muladd(ar, nr, muladd(ai, ci,
                unsafe_load(w, x + i))), x + i)
            unsafe_store!(w, muladd(ar, ni, muladd(ai, nr,
                unsafe_load(w, y + i))), y + i)
        end
    end
    return nothing
end

# rows `lo:hi` of the column planes at `a`, `b` of `w` times `d`
@inline function planescale!(w::Ptr{R}, a::Int, b::Int, d::Complex,
    lo::Int, hi::Int) where {R}
    dr = R(real(d)); di = R(imag(d))
    @simd ivdep for i in lo:hi
        xr = unsafe_load(w, a + i); xi = unsafe_load(w, b + i)
        unsafe_store!(w, muladd(dr, xr, -di*xi), a + i)
        unsafe_store!(w, muladd(dr, xi, di*xr), b + i)
    end
    return nothing
end

# The kernels read and write their complex blocks through pointers with
# a leading dimension, so that each compiles once for its precision
# whatever the views it is handed: `blockpointer` of a view with unit
# stride down its columns.
function blockpointer(A::AbstractMatrix{T}) where {T}
    stride(A, 1) == 1 || throw(ArgumentError("a block of the small dense kernels has unit stride down its columns."))
    return Ptr{T}(pointer(A)), Int(stride(A, 2))
end

# op(A), `m x k`, at `a` with leading dimension `lda`, into the planes at
# offset 0 (real) and `mp*k` (imaginary) of `w`, `mp` rows each, the
# padding zero; returns the offset of the imaginary planes
function packplanes!(w::Ptr{R}, a::Ptr{Complex{R}}, lda::Int,
    transposed::Bool, m::Int, k::Int, mp::Int) where {R}
    b = mp*k
    for p in 1:k
        o = (p - 1)*mp
        if transposed
            for i in 1:m
                z = unsafe_load(a, (i - 1)*lda + p)
                unsafe_store!(w, real(z), o + i); unsafe_store!(w, imag(z), b + o + i)
            end
        else
            @simd ivdep for i in 1:m
                z = unsafe_load(a, (p - 1)*lda + i)
                unsafe_store!(w, real(z), o + i); unsafe_store!(w, imag(z), b + o + i)
            end
        end
        for i in m+1:mp
            unsafe_store!(w, zero(R), o + i); unsafe_store!(w, zero(R), b + o + i)
        end
    end
    return b
end

# The tiles of `-op(A) B`, op(A) `m x k` packed at offset 0 with `mp` rows
# (`packplanes!`, imaginary planes at `b`), `B` at `pb` with leading
# dimension `ldb`, each handed to `put(i0, j0, nr)` while it is in the
# tile planes at `x` (real) and `y` (imaginary), `TILEROWS` apart: rows
# `i0 + 1:i0 + TILEROWS` of columns `j0 + 1:j0 + nr`; the last columns
# narrower than a tile one at a time.
@inline function producttiles!(put::G, w::Ptr{R}, x::Int, y::Int, b::Int,
    mp::Int, k::Int, n::Int, pb::Ptr{Complex{R}}, ldb::Int) where {G,R}
    for j0 in 0:TILECOLS:n-1
        nr = min(TILECOLS, n - j0)
        for i0 in 0:TILEROWS:mp-1
            if nr == TILECOLS
                tilesub!(w, x, y, TILEROWS, i0, b + i0, mp, 1:k,
                    (p, jj) -> unsafe_load(pb, (j0 + jj - 1)*ldb + p), false)
            else
                for jj in 1:nr
                    xj = x + (jj - 1)*TILEROWS; yj = y + (jj - 1)*TILEROWS
                    for i in 1:TILEROWS
                        unsafe_store!(w, zero(R), xj + i)
                        unsafe_store!(w, zero(R), yj + i)
                    end
                    o = (j0 + jj - 1)*ldb
                    planesub!(w, xj, yj, i0, b + i0, mp, 1:k,
                        p -> unsafe_load(pb, o + p), 1, TILEROWS)
                end
            end
            put(i0, j0, nr)
        end
    end
    return nothing
end

"""
    smallmul!(C, A, B, transposed::Bool, work)

`C - op(A) B` into `C`, `op` the transpose when `transposed` is set, for
complex matrices, through planes held in the complex vector `work`
([`smallkernelwork`](@ref)), without BLAS.
"""
function smallmul!(C::AbstractMatrix{T}, A::AbstractMatrix{T},
    B::AbstractMatrix{T}, transposed::Bool, work::Vector{T}) where {T<:Complex}
    m, n = size(C); k = size(B, 1)
    GC.@preserve C A B work begin
        smallmul!(blockpointer(C)..., blockpointer(A)..., blockpointer(B)...,
            m, n, k, transposed, Ptr{real(T)}(pointer(work)))
    end
    return C
end
@noinline function smallmul!(pc::Ptr{Complex{R}}, ldc::Int, pa::Ptr{Complex{R}},
    lda::Int, pb::Ptr{Complex{R}}, ldb::Int, m::Int, n::Int, k::Int,
    transposed::Bool, w::Ptr{R}) where {R}
    mp = planerows(m, R)
    b = packplanes!(w, pa, lda, transposed, m, k, mp)
    x = 2b; y = x + TILEROWS*TILECOLS
    producttiles!(w, x, y, b, mp, k, n, pb, ldb) do i0, j0, nr
        for jj in 1:nr
            o = (j0 + jj - 1)*ldc; t = (jj - 1)*TILEROWS - i0
            @simd ivdep for i in i0+1:min(i0 + TILEROWS, m)
                unsafe_store!(pc, unsafe_load(pc, o + i) +
                    complex(unsafe_load(w, x + t + i),
                        unsafe_load(w, y + t + i)), o + i)
            end
        end
    end
    return nothing
end

"""
    smalllu!(D, ipiv, work)

The LU with partial pivoting of the complex block `D`, in place and in
LAPACK's layout, its row interchanges into `ipiv` as `getrf!` records
them, without LAPACK: right looking, `TILECOLS` columns at a time, each
column of the panel updated by the panel's columns before it, its pivot the
first entry of largest `|re| + |im|` on and below the diagonal, as LAPACK
chooses, the row interchange applied across the block and the column below
the pivot scaled by its reciprocal where safe, otherwise divided by the
pivot; then the panel's rows of
the later columns solved through its unit lower triangle and the rows
below updated a tile at a time (`tilesub!`). Returns zero on success, or
the index of the first pivot found to be zero or nonfinite.
"""
function smalllu!(D::AbstractMatrix{T}, ipiv::AbstractVector{BlasInt},
    work::Vector{T}) where {T<:Complex}
    n = size(D, 1)
    length(ipiv) >= n || throw(DimensionMismatch("the pivots are fewer than the rows."))
    GC.@preserve D ipiv work begin
        return smalllu!(blockpointer(D)..., n, Ptr{BlasInt}(pointer(ipiv)),
            Ptr{real(T)}(pointer(work)))
    end
end
@noinline function smalllu!(pd::Ptr{Complex{R}}, ldd::Int, n::Int,
    ipiv::Ptr{BlasInt}, w::Ptr{R}) where {R}
    # a tile more than the rows, for the tiles from any row
    mp = planerows(n, R) + TILEROWS
    info = 0
    b = packplanes!(w, pd, ldd, false, n, n, mp)
    re(i, j) = unsafe_load(w, (j - 1)*mp + i)
    im(i, j) = unsafe_load(w, b + (j - 1)*mp + i)
    entry(i, j) = complex(re(i, j), im(i, j))
    for k0 in 1:TILECOLS:n
        k1 = min(k0 + TILECOLS - 1, n)
        for j in k0:k1
            xj = (j - 1)*mp; yj = b + xj
            for p in k0:j-1
                planesub!(w, xj, yj, 0, b, mp, p:p, q -> entry(q, j), p + 1, n)
            end
            # the pivot, the first of the largest on and below the diagonal
            piv = j; big = abs(re(j, j)) + abs(im(j, j))
            for i in j+1:n
                g = abs(re(i, j)) + abs(im(i, j))
                if g > big
                    big = g; piv = i
                end
            end
            unsafe_store!(ipiv, BlasInt(piv), j)
            if piv != j
                for q in 1:n, s in (0, b)
                    o = s + (q - 1)*mp
                    t = unsafe_load(w, o + j)
                    unsafe_store!(w, unsafe_load(w, o + piv), o + j)
                    unsafe_store!(w, t, o + piv)
                end
            end
            if iszero(big) || !isfinite(big)
                info == 0 && (info = j)
            else
                planedivide!(w, xj, yj, entry(j, j), j + 1, n)
            end
        end
        k1 == n && break
        # the panel's rows of the later columns, then the rows below
        for j in k1+1:n, p in k0:k1-1
            xj = (j - 1)*mp
            planesub!(w, xj, b + xj, 0, b, mp, p:p, q -> entry(q, j), p + 1, k1)
        end
        # whole tiles of columns, then the last columns one at a time
        jt = k1 + TILECOLS*fld(n - k1, TILECOLS)
        for j in k1+1:TILECOLS:jt, i0 in k1:TILEROWS:n-1
            xj = (j - 1)*mp
            tilesub!(w, xj + i0, b + xj + i0, mp, i0, b + i0, mp, k0:k1,
                (p, jj) -> entry(p, j + jj - 1), true)
        end
        for j in jt+1:n
            xj = (j - 1)*mp
            planesub!(w, xj, b + xj, 0, b, mp, k0:k1, p -> entry(p, j), k1 + 1, n)
        end
    end
    for q in 1:n
        o = (q - 1)*ldd
        @simd ivdep for i in 1:n
            unsafe_store!(pd, entry(i, q), o + i)
        end
    end
    return info
end

"""
    smallpanelsolve!(Lp, Dp, work; upper::Bool)

The panel `Lp` (`m x n`) solved from the right against the LU `Dp` of its
diagonal block without BLAS: `Lp U^-1` with `upper`, else `Lp L^-1` for the
unit lower factor, `TILECOLS` columns of the solution at a time, from the
first for the upper factor and from the last for the lower: the panel's
columns less the solved columns before them (after them, for the lower
factor) times the factor's entries, a tile at a time (`tilesub!`), then
solved through the factor's triangle among them, by the pivots'
reciprocals for the upper.
"""
function smallpanelsolve!(Lp::AbstractMatrix{T}, Dp::AbstractMatrix{T},
    work::Vector{T}; upper::Bool) where {T<:Complex}
    m, n = size(Lp)
    GC.@preserve Lp Dp work begin
        smallpanelsolve!(blockpointer(Lp)..., blockpointer(Dp)..., m, n,
            upper, Ptr{real(T)}(pointer(work)))
    end
    return Lp
end
@noinline function smallpanelsolve!(pl::Ptr{Complex{R}}, ldl::Int,
    pd::Ptr{Complex{R}}, ldd::Int, m::Int, n::Int, upper::Bool,
    w::Ptr{R}) where {R}
    mp = planerows(m, R)
    b = packplanes!(w, pl, ldl, false, m, n, mp)
    d(p, j) = unsafe_load(pd, (j - 1)*ldd + p)
    # columns `j0:j1` less the solved columns `ps` times the factor's rows
    function update!(j0, j1, ps)
        if j1 - j0 + 1 == TILECOLS
            for i0 in 0:TILEROWS:mp-1
                x = (j0 - 1)*mp + i0
                tilesub!(w, x, b + x, mp, i0, b + i0, mp, ps,
                    (p, jj) -> d(p, j0 + jj - 1), true)
            end
        else
            for j in j0:j1
                x = (j - 1)*mp
                planesub!(w, x, b + x, 0, b, mp, ps, p -> d(p, j), 1, mp)
            end
        end
    end
    if upper
        for j0 in 1:TILECOLS:n
            j1 = min(j0 + TILECOLS - 1, n)
            update!(j0, j1, 1:j0-1)
            for j in j0:j1
                x = (j - 1)*mp
                planesub!(w, x, b + x, 0, b, mp, j0:j-1, p -> d(p, j), 1, mp)
                planedivide!(w, x, b + x, d(j, j), 1, mp)
            end
        end
    else
        j1 = n
        while j1 >= 1
            j0 = max(j1 - TILECOLS + 1, 1)
            update!(j0, j1, j1+1:n)
            for j in j1:-1:j0
                x = (j - 1)*mp
                planesub!(w, x, b + x, 0, b, mp, j+1:j1, p -> d(p, j), 1, mp)
            end
            j1 = j0 - 1
        end
    end
    for j in 1:n
        xj = (j - 1)*mp; oj = (j - 1)*ldl
        @simd ivdep for i in 1:m
            unsafe_store!(pl, complex(unsafe_load(w, xj + i),
                unsafe_load(w, b + xj + i)), oj + i)
        end
    end
    return nothing
end

# === real blocks ===
#
# The LU, the panel solves and the solve through the LU for real blocks:
# the block or panel is copied into one plane, its rows padded to whole
# tiles, and its updates are made a tile at a time, `TILEROWS` rows by
# `REALTILECOLS` columns held in registers, each step one vector load of
# the factor's column and one multiply-add per entry. The work vector holds
# the plane in entries of the blocks' own type. Real products take BLAS:
# its small real products do not serialize, and are faster than the tiles.

# A real update's tile: the `TILEROWS` rows from `x` of `REALTILECOLS`
# columns `ldx` apart, from zero unless `load`, less the sum over `p` in
# `ps` of the rows from `a + (p - 1)*lda` times `c(p, j)` for column `j`.
@inline function realtilesub!(w::Ptr{R}, x::Int, ldx::Int, a::Int, lda::Int,
    ps::AbstractUnitRange{Int}, c::F, load::Bool) where {R,F}
    z = ntuple(_ -> zero(R), Val(TILEROWS))
    @nexprs 8 j -> (x_j = load ? tileload(w, x + (j - 1)*ldx) : z)
    for p in ps
        ar = tileload(w, a + (p - 1)*lda)
        @nexprs 8 j -> (x_j = tilefma(ar, -c(p, j), x_j))
    end
    @nexprs 8 j -> tilestore!(w, x + (j - 1)*ldx, x_j)
    return nothing
end

# rows `lo:hi` of the column at `x` less the sum over `p` in `ps` of the
# column at `a + (p - 1)*ld` times `c(p)`, eight columns at a time with the
# products summed pairwise (see `planesub!`)
@inline function realplanesub!(w::Ptr{R}, x::Int, a::Int, ld::Int,
    ps::AbstractUnitRange{Int}, c::F, lo::Int, hi::Int) where {R,F}
    p = first(ps)
    while p + 7 <= last(ps)
        @nexprs 8 q -> (n_q = -c(p + q - 1); o_q = (p + q - 2)*ld)
        @simd ivdep for i in lo:hi
            @nexprs 8 q -> (s_q = unsafe_load(w, a + o_q + i)*n_q)
            unsafe_store!(w, unsafe_load(w, x + i) + (((s_1 + s_2) +
                (s_3 + s_4)) + ((s_5 + s_6) + (s_7 + s_8))), x + i)
        end
        p += 8
    end
    while p <= last(ps)
        n1 = -c(p); o = (p - 1)*ld
        @simd ivdep for i in lo:hi
            unsafe_store!(w, muladd(unsafe_load(w, a + o + i), n1,
                unsafe_load(w, x + i)), x + i)
        end
        p += 1
    end
    return nothing
end

# rows `lo:hi` of the column at `a` of `w` times `d`
@inline function realplanescale!(w::Ptr{R}, a::Int, d::R, lo::Int,
    hi::Int) where {R}
    @simd ivdep for i in lo:hi
        unsafe_store!(w, d*unsafe_load(w, a + i), a + i)
    end
    return nothing
end

# op(A), `m x k`, at `a` with leading dimension `lda`, into the plane at
# offset 0 of `w`, `mp` rows a column, the padding zero; returns its end
function packplane!(w::Ptr{R}, a::Ptr{R}, lda::Int, transposed::Bool, m::Int,
    k::Int, mp::Int) where {R}
    for p in 1:k
        o = (p - 1)*mp
        if transposed
            for i in 1:m
                unsafe_store!(w, unsafe_load(a, (i - 1)*lda + p), o + i)
            end
        else
            @simd ivdep for i in 1:m
                unsafe_store!(w, unsafe_load(a, (p - 1)*lda + i), o + i)
            end
        end
        for i in m+1:mp
            unsafe_store!(w, zero(R), o + i)
        end
    end
    return mp*k
end

"""
    smalllu!(D, ipiv, work)

For a real block, the LU with partial pivoting as for a complex one,
`REALTILECOLS` columns at a time, each pivot the first entry of largest
magnitude on and below the diagonal, as LAPACK chooses. Returns zero on
success, or the index of the first pivot found to be zero or nonfinite.
"""
function smalllu!(D::AbstractMatrix{T}, ipiv::AbstractVector{BlasInt},
    work::Vector{T}) where {T<:Union{Float32,Float64}}
    n = size(D, 1)
    length(ipiv) >= n || throw(DimensionMismatch("the pivots are fewer than the rows."))
    GC.@preserve D ipiv work begin
        return smalllu!(blockpointer(D)..., n, Ptr{BlasInt}(pointer(ipiv)),
            pointer(work))
    end
end
@noinline function smalllu!(pd::Ptr{R}, ldd::Int, n::Int, ipiv::Ptr{BlasInt},
    w::Ptr{R}) where {R<:Union{Float32,Float64}}
    # a tile more than the rows, for the tiles from any row
    mp = planerows(n, R) + TILEROWS
    info = 0
    packplane!(w, pd, ldd, false, n, n, mp)
    entry(i, j) = unsafe_load(w, (j - 1)*mp + i)
    for k0 in 1:REALTILECOLS:n
        k1 = min(k0 + REALTILECOLS - 1, n)
        for j in k0:k1
            xj = (j - 1)*mp
            # the column's rows in the panel's upper factor, then those on
            # and below the diagonal by every earlier column of the panel
            for p in k0:j-2
                realplanesub!(w, xj, 0, mp, p:p, q -> entry(q, j), p + 1, j - 1)
            end
            realplanesub!(w, xj, 0, mp, k0:j-1, q -> entry(q, j), j, n)
            # the pivot, the first of the largest on and below the diagonal
            piv = j; big = abs(entry(j, j))
            for i in j+1:n
                g = abs(entry(i, j))
                if g > big
                    big = g; piv = i
                end
            end
            unsafe_store!(ipiv, BlasInt(piv), j)
            if piv != j
                for q in 1:n
                    o = (q - 1)*mp
                    t = unsafe_load(w, o + j)
                    unsafe_store!(w, unsafe_load(w, o + piv), o + j)
                    unsafe_store!(w, t, o + piv)
                end
            end
            if iszero(big) || !isfinite(big)
                info == 0 && (info = j)
            else
                realplanedivide!(w, xj, entry(j, j), j + 1, n)
            end
        end
        k1 == n && break
        # the panel's rows of the later columns, then the rows below
        for j in k1+1:n, p in k0:k1-1
            xj = (j - 1)*mp
            realplanesub!(w, xj, 0, mp, p:p, q -> entry(q, j), p + 1, k1)
        end
        # whole tiles of columns, then the last columns one at a time
        jt = k1 + REALTILECOLS*fld(n - k1, REALTILECOLS)
        for j in k1+1:REALTILECOLS:jt, i0 in k1:TILEROWS:n-1
            realtilesub!(w, (j - 1)*mp + i0, mp, i0, mp, k0:k1,
                (p, jj) -> entry(p, j + jj - 1), true)
        end
        for j in jt+1:n
            realplanesub!(w, (j - 1)*mp, 0, mp, k0:k1, p -> entry(p, j), k1 + 1, n)
        end
    end
    for q in 1:n
        o = (q - 1)*ldd
        @simd ivdep for i in 1:n
            unsafe_store!(pd, entry(i, q), o + i)
        end
    end
    return info
end

"""
    smallpanelsolve!(Lp, Dp, work; upper::Bool)

For real blocks, the panel solved from the right against the LU of its
diagonal block as for complex ones, `REALTILECOLS` columns at a time.
"""
function smallpanelsolve!(Lp::AbstractMatrix{T}, Dp::AbstractMatrix{T},
    work::Vector{T}; upper::Bool) where {T<:Union{Float32,Float64}}
    m, n = size(Lp)
    GC.@preserve Lp Dp work begin
        smallpanelsolve!(blockpointer(Lp)..., blockpointer(Dp)..., m, n,
            upper, pointer(work))
    end
    return Lp
end
@noinline function smallpanelsolve!(pl::Ptr{R}, ldl::Int, pd::Ptr{R},
    ldd::Int, m::Int, n::Int, upper::Bool,
    w::Ptr{R}) where {R<:Union{Float32,Float64}}
    mp = planerows(m, R)
    packplane!(w, pl, ldl, false, m, n, mp)
    d(p, j) = unsafe_load(pd, (j - 1)*ldd + p)
    # columns `j0:j1` less the solved columns `ps` times the factor's rows
    function update!(j0, j1, ps)
        if j1 - j0 + 1 == REALTILECOLS
            for i0 in 0:TILEROWS:mp-1
                realtilesub!(w, (j0 - 1)*mp + i0, mp, i0, mp, ps,
                    (p, jj) -> d(p, j0 + jj - 1), true)
            end
        else
            for j in j0:j1
                realplanesub!(w, (j - 1)*mp, 0, mp, ps, p -> d(p, j), 1, mp)
            end
        end
    end
    if upper
        for j0 in 1:REALTILECOLS:n
            j1 = min(j0 + REALTILECOLS - 1, n)
            update!(j0, j1, 1:j0-1)
            for j in j0:j1
                x = (j - 1)*mp
                realplanesub!(w, x, 0, mp, j0:j-1, p -> d(p, j), 1, mp)
                realplanedivide!(w, x, d(j, j), 1, mp)
            end
        end
    else
        j1 = n
        while j1 >= 1
            j0 = max(j1 - REALTILECOLS + 1, 1)
            update!(j0, j1, j1+1:n)
            for j in j1:-1:j0
                realplanesub!(w, (j - 1)*mp, 0, mp, j+1:j1, p -> d(p, j), 1, mp)
            end
            j1 = j0 - 1
        end
    end
    for j in 1:n
        xj = (j - 1)*mp; oj = (j - 1)*ldl
        @simd ivdep for i in 1:m
            unsafe_store!(pl, unsafe_load(w, xj + i), oj + i)
        end
    end
    return nothing
end

"""
    smalltrisolve!(X, D, transposed::Bool)

`X = (L U)^-1 X`, or `(L U)^-T X` when `transposed`, in place, for the
LU `D` in LAPACK's layout, its row interchanges applied by the caller,
without BLAS: column by column of `X`, the unit lower factor forward and
the upper backward by updates down the factor's columns, or the transposed
upper forward and the transposed unit lower backward by dot products with
them, dividing by the pivots as BLAS's triangular solves do. The solve of
real blocks, and of complex ones with fewer columns than
`splitlusolve!`'s planes are padded to (`SPLITSOLVECOLUMNS`).
"""
function smalltrisolve!(X::AbstractMatrix{T}, D::AbstractMatrix{T},
    transposed::Bool) where {T<:LinearAlgebra.BlasFloat}
    GC.@preserve X D begin
        smalltrisolve!(blockpointer(X)..., blockpointer(D)..., size(D, 1),
            size(X, 2), transposed)
    end
    return X
end
@noinline function smalltrisolve!(px::Ptr{R}, ldx::Int, pd::Ptr{R}, ldd::Int,
    n::Int, W::Int, transposed::Bool) where {R<:LinearAlgebra.BlasFloat}
    for j in 1:W
        ox = (j - 1)*ldx
        if transposed
            for k in 1:n
                s = zero(R); od = (k - 1)*ldd
                @simd for i in 1:k-1
                    s = muladd(unsafe_load(pd, od + i), unsafe_load(px, ox + i), s)
                end
                unsafe_store!(px, (unsafe_load(px, ox + k) - s)/
                    unsafe_load(pd, od + k), ox + k)
            end
            for k in n-1:-1:1
                s = zero(R); od = (k - 1)*ldd
                @simd for i in k+1:n
                    s = muladd(unsafe_load(pd, od + i), unsafe_load(px, ox + i), s)
                end
                unsafe_store!(px, unsafe_load(px, ox + k) - s, ox + k)
            end
        else
            for k in 1:n-1
                v = -unsafe_load(px, ox + k); od = (k - 1)*ldd
                @simd ivdep for i in k+1:n
                    unsafe_store!(px, muladd(unsafe_load(pd, od + i), v,
                        unsafe_load(px, ox + i)), ox + i)
                end
            end
            for k in n:-1:1
                od = (k - 1)*ldd
                v = unsafe_load(px, ox + k)/unsafe_load(pd, od + k)
                unsafe_store!(px, v, ox + k)
                v = -v
                @simd ivdep for i in 1:k-1
                    unsafe_store!(px, muladd(unsafe_load(pd, od + i), v,
                        unsafe_load(px, ox + i)), ox + i)
                end
            end
        end
    end
    return nothing
end

# whether the pivot `d`'s reciprocal is safe to scale by: its larger
# component between the square root of the least normal number and its
# inverse, LAPACK's rule; tested once a pivot
@inline function reciprocalrange(d::T) where T
    R = real(T)
    a = max(abs(real(d)), abs(imag(d)))
    return sqrt(floatmin(R)) <= a <= inv(sqrt(floatmin(R)))
end
# rows `lo:hi` of the column planes at `a`, `b` of `w` divided by the pivot
# `d`: times its reciprocal where that is safe (`reciprocalrange`), the
# division otherwise
@inline function planedivide!(w::Ptr{R}, a::Int, b::Int, d::Complex,
        lo::Int, hi::Int) where R
    if reciprocalrange(d)
        planescale!(w, a, b, inv(d), lo, hi)
    else
        @simd ivdep for i in lo:hi
            v = complex(unsafe_load(w, a + i), unsafe_load(w, b + i))/d
            unsafe_store!(w, real(v), a + i)
            unsafe_store!(w, imag(v), b + i)
        end
    end
    return nothing
end
# rows `lo:hi` of the column plane at `a` of `w` divided by the pivot `d`,
# as `planedivide!` divides a complex one
@inline function realplanedivide!(w::Ptr{R}, a::Int, d::R,
        lo::Int, hi::Int) where R
    if reciprocalrange(d)
        realplanescale!(w, a, inv(d), lo, hi)
    else
        @simd ivdep for i in lo:hi
            unsafe_store!(w, unsafe_load(w, a + i)/d, a + i)
        end
    end
    return nothing
end
