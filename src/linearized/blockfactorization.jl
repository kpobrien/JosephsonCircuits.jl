# The checks of the solves of node block factors and the memory budget of
# the host's sweep: the backward errors a direct solve through a
# `StructuredFactorization` is refined against and accepted by, the error a
# solve which fails them throws, and the bytes a batch of the sweep holds.

# the magnitude of an entry in the componentwise backward error, `|re| +
# |im|` as LAPACK's complex refinement takes it, within a factor of
# `sqrt(2)` of the modulus, without its square root
magnitude(z::Complex) = abs(real(z)) + abs(imag(z))
magnitude(x::Real) = abs(x)

# the most steps the refinement of a checked solve against the residual
# takes by default: each step multiplies the error by about the accuracy
# of the factors, the growth of the elimination, so a moderately
# conditioned system reaches double precision within a few,
# and a system stops refining at the first step that fails to reduce its
# error enough (`refinedsolve!`), or at the first that reaches it, so that
# the limit costs only the systems which need the steps. It keeps a margin
# over the steps the solves of a strongly pumped line's sweep take.
const BLOCKREFINESTEPS = 15

# The componentwise backward error, in epsilons of the solution's
# precision, by which every solve of a linearized sweep is accepted, on
# the host through any factorization and on a device: the largest
# `|B - A X|_i/(|A| |X| + |B|)_i` over the entries of the residual
# (`componentwisebackward!`), the relative perturbation of the matrix's
# entries and of the right-hand side of which the solution is the exact
# one. Unlike a normwise error it does not depend on how the rows and the
# columns are scaled, and it bounds the error of each unknown by ten
# epsilons times the system's componentwise condition, the error of a
# backward stable solve. A solve above it is refined while each step at
# least halves its error (`refinedsolve!`, `refinesolves!` on a device),
# then solved by one recovery and, above it still, refused: its outputs
# are `NaN` and its frequency is counted and named in one warning
# (`warnunresolved`). The residual of the exact solution
# rounded is computed with an error of up to `k + 1` epsilons of this
# scale for a row of `k` stored entries, about its square root where the
# roundings are independent.
const LINEARACCEPTEPS = 10

# The level, in epsilons, of the entries of a solution which are the
# rounding of zero: a row whose entries of the solution, right-hand side
# and residual are all within it of the row's scale by row,
# `‖A_i‖₁ ‖X‖∞ + |B_i|`, reads only the rounding of a solution whose
# exact entries there are zero, as an unexcited mode's row or a perfectly
# coupled pair's current without a source. Its componentwise error is
# near one whatever the solve, and it is judged by its error by row,
# `|B - A X|_i/(‖A_i‖₁ ‖X‖∞ + |B_i|)`, against `LINEARACCEPTEPS`
# (`floorerror`, `rowomega` on a device). Entries of rounding size come
# out of an elimination at its growth times an epsilon of the solution's
# largest, which this level stands above. A row which reads a larger entry
# is judged by its componentwise error, its scale `|A_i| |X| + |B_i|` no
# less than one epsilon of `‖A_i‖₁ max_{j: A_ij ≠ 0} |X_j| + |B_i|`
# (`floorscale`).
const ROUNDINGEPS = 1024

# the backward error a double precision solve of a sweep is accepted by
sweepacceptance() = LINEARACCEPTEPS*eps(Float64)

"""
    BlockSolveError(backwarderror, tolerance, transposed, frequency)

A solve through a factorization whose backward error stayed above
`tolerance`, `LINEARACCEPTEPS` epsilons, after its refinement and after
that of its recovery: the componentwise backward error, or on a row
which reads only the rounding of zero the error by row (`floorerror`).
`backwarderror` is the recovery's, infinite for a solution which is not
finite. `transposed` says which system was solved, and `frequency` the
signal frequency of the linearized sweep in rad/s, `NaN` outside a
sweep. A sweep does not throw it: it sets the solutions of the frequency
to `NaN`, counts it as `unresolved` in its [`RefinementInfo`](@ref) and
names it in a warning, on the host as on a device.
"""
struct BlockSolveError <: Exception
    backwarderror::Float64
    tolerance::Float64
    transposed::Bool
    frequency::Float64
end
function Base.showerror(io::IO, e::BlockSolveError)
    print(io, "BlockSolveError: the solve of the ",
        e.transposed ? "transposed " : "", "linear system",
        isnan(e.frequency) ? "" : " at the signal frequency w = $(e.frequency) rad/s",
        " has a backward error of ", e.backwarderror, ", above ", e.tolerance,
        ", after its refinement and that of its recovery.")
end
# the error of a sweep's solve at the signal frequency `w`
atfrequency(e::BlockSolveError, w::Real) =
    BlockSolveError(e.backwarderror, e.tolerance, e.transposed, w)

"""
    SweepCheck()

The record of one worker's solves of a host sweep: the check workspace of
a factorization which does not check its own solves (KLU, UMFPACK, QR),
made at the first solve, the [`RefinementInfo`](@ref) of the solves
checked through it, and the signal frequency and the backward error of
each frequency a solve of which was refused.
"""
mutable struct SweepCheck
    work::Any
    refinement::RefinementInfo
    const unresolved::Vector{Tuple{Float64,Float64}}
end
SweepCheck() = SweepCheck(nothing, RefinementInfo(), Tuple{Float64,Float64}[])

# a warning naming the signal frequencies, in rad/s, whose solves a sweep
# refused, the first `maxlisted` of them, and the largest backward error,
# when there are any: the outputs read from those solves are `NaN`
function warnunresolved(unresolved::AbstractVector{<:Tuple{Real,Real}};
    maxlisted::Integer = 10)
    isempty(unresolved) && return nothing
    ws = first.(unresolved)
    worst = maximum(last, unresolved)
    listed = join(string.(ws[1:min(end, maxlisted)]), ", ") *
        (length(ws) > maxlisted ? " and $(length(ws) - maxlisted) more" : "")
    @warn "The sweep's solves at $(length(ws)) signal frequencies ($(listed) rad/s) have a backward error above $(LINEARACCEPTEPS) epsilons, the largest $(worst), after their refinement and the recovery of their factorization; their outputs are NaN."
    return nothing
end

# The work of the check of `W` right-hand sides of `n` rows in the
# precision `S`, the right-hand sides along the first dimension: the
# solution and the residual, real `W x n` planes, or, complex, `2W x n` with
# the real parts in the first `W` rows and the imaginary parts in the last,
# so that the products are real multiply-adds over contiguous memory, and
# the residual's scale, `W x n`
checkplanes(::Type{S}, W::Integer, n::Integer) where {S} =
    (x = zeros(real(S), planerows(S, W), n), r = zeros(real(S), planerows(S, W), n),
        scale = zeros(real(S), W, n))
planerows(::Type{<:Real}, W) = W
planerows(::Type{<:Complex}, W) = 2W
# value `k` of row `j` of the planes `p` of `W` values a row, its magnitude
# and its storing
@inline planevalue(p, W, k, j) =
    @inbounds size(p, 1) == W ? p[k, j] : complex(p[k, j], p[k + W, j])
@inline planemagnitude(p, W, k, j) =
    @inbounds size(p, 1) == W ? abs(p[k, j]) : abs(p[k, j]) + abs(p[k + W, j])
@inline function setplane!(p, W, k, j, z)
    @inbounds if size(p, 1) == W
        p[k, j] = z
    else
        p[k, j], p[k + W, j] = reim(z)
    end
    return p
end

# the update of row `to` of the residual planes `rt` and of its scale `s` by
# the entry `a`, of magnitude `am`, of column `from`: `rt -= a xt`,
# `s += am |xt|` over the `W` right-hand sides
@inline function subtractproduct!(rt, s, xt, to, from, a, am, W)
    T = eltype(rt)
    @inbounds if size(rt, 1) == W
        ar = T(real(a))
        @simd ivdep for k in 1:W
            x = xt[k, from]
            rt[k, to] = muladd(-ar, x, rt[k, to])
            s[k, to] = muladd(am, abs(x), s[k, to])
        end
    else
        ar, ai = T(real(a)), T(imag(a))
        @simd ivdep for k in 1:W
            x1 = xt[k, from]
            x2 = xt[k + W, from]
            rt[k, to] = muladd(-ar, x1, muladd(ai, x2, rt[k, to]))
            rt[k + W, to] = muladd(-ar, x2, muladd(-ai, x1, rt[k + W, to]))
            s[k, to] = muladd(am, abs(x1) + abs(x2), s[k, to])
        end
    end
    return nothing
end
"""
    RowEntries(A::SparseMatrixCSC)

The stored entries of `A` by rows, of which the check of a solve
([`checkresidual!`](@ref)) forms one row of the residual at a time: those
of row `i` are `ptr[i]:ptr[i + 1] - 1`, entry `q` in column `col[q]` with
the value `nonzeros(A)[pos[q]]`. A transposed system's rows are the
columns of `A`. `sources` marks the rows of the right-hand sides with an
entry which is not zero ([`sourcerows!`](@ref)). A mutable type, so that
reading it from a workspace whose type is not inferred copies nothing.
"""
mutable struct RowEntries
    const ptr::Vector{Int}
    const col::Vector{Int32}
    const pos::Vector{Int32}
    const sources::Vector{Bool}
end
function RowEntries(A::SparseMatrixCSC)
    n, rows = size(A, 1), rowvals(A)
    ptr = zeros(Int, n + 1)
    for p in 1:nnz(A)
        ptr[rows[p] + 1] += 1
    end
    ptr[1] = 1
    cumsum!(ptr, ptr)
    next = ptr[1:n]
    col = Vector{Int32}(undef, nnz(A))
    pos = similar(col)
    for j in axes(A, 2), p in nzrange(A, j)
        q = next[rows[p]]
        next[rows[p]] += 1
        col[q], pos[q] = j, p
    end
    return RowEntries(ptr, col, pos, zeros(Bool, n))
end

"""
    sourcerows!(sources, B)

Mark in `sources` the rows of `B` with an entry which is not zero: a
sweep's right-hand sides have few, and the check reads `B` in those alone.
"""
function sourcerows!(sources::Vector{Bool}, B::AbstractMatrix)
    fill!(sources, false)
    @inbounds for k in axes(B, 2)
        @simd ivdep for i in eachindex(sources)
            b = B[i, k]
            sources[i] |= (real(b) != 0) | (imag(b) != 0)
        end
    end
    return sources
end

# the columns of the solution copied into the planes at a time
const PLANECOLUMNS = 8

"""
    checkresidual!(c, A, Am, X, B, transposed)

The residual `R = B - A X` of the solution `X` of `A X = B` (of
`transpose(A) X = B` with `transposed`) and its componentwise scale
`|A| |X| + |B|`, with `|z| = |re| + |im|`, on the work `c`
(`checkplanes`), which holds the right-hand sides along its first
dimension, so that each entry's products run over every right-hand side
in contiguous memory: one pass over the stored entries, the magnitudes of
`A`'s values taken as they are read. The residual stays in `c`;
[`planeswithin`](@ref) and [`planeerror`](@ref) judge it and
[`planeresidual!`](@ref) copies it out for a correction. `Am` is the
pattern of a sparse `A` by rows ([`RowEntries`](@ref)), `nothing` to take
it here; a [`StructuredFactorization`](@ref)'s directly assembled source
passes its original blocks, which its own `residualplanes!` reads.
"""
function checkresidual!(c::NamedTuple, A, Am, X::AbstractMatrix,
    B::AbstractMatrix, transposed::Bool)
    xt, rt, s = c.x, c.r, c.scale
    W, n = size(s)
    solutionplanes!(xt, X, W)
    # the right-hand sides, of which a sweep's sources fill few entries
    fill!(rt, zero(eltype(rt)))
    fill!(s, zero(eltype(s)))
    @inbounds for k in 1:W, j in 1:n
        b = B[j, k]
        iszero(b) && continue
        setplane!(rt, W, k, j, b)
        s[k, j] = magnitude(b)
    end
    if transposed
        residualplanes!(rt, s, xt, A, Am, Val(true))
    else
        residualplanes!(rt, s, xt, A, Am, Val(false))
    end
    return c
end
checkresidual!(c::NamedTuple, A::SparseMatrixCSC, ::Nothing, X::AbstractMatrix,
    B::AbstractMatrix, transposed::Bool) =
    checkresidual!(c, A, RowEntries(A), X, B, transposed)
function checkresidual!(c::NamedTuple, A::SparseMatrixCSC, Am::RowEntries,
    X::AbstractMatrix, B::AbstractMatrix, transposed::Bool)
    sourcerows!(Am.sources, B)
    solutionplanes!(c.x, X, size(c.scale, 1))
    residualrows!(c, A, Am, B, transposed, nothing)
    return c
end

"""
    checkwithin!(c, A, Am, X, B, transposed, tol)

Whether every entry of the residual of `X` ([`checkresidual!`](@ref)) is
within `tol` of its scale ([`planeswithin`](@ref)). Where one is not, the
residual and its scale are on the work `c`. The rows of a sparse `A` are
judged as they are formed, and the residual is kept only once one fails.
"""
checkwithin!(c::NamedTuple, A, Am, X::AbstractMatrix, B::AbstractMatrix,
    transposed::Bool, tol::Real) =
    planeswithin(checkresidual!(c, A, Am, X, B, transposed), tol)
function checkwithin!(c::NamedTuple, A::SparseMatrixCSC, Am::RowEntries,
    X::AbstractMatrix, B::AbstractMatrix, transposed::Bool, tol::Real)
    sourcerows!(Am.sources, B)
    solutionplanes!(c.x, X, size(c.scale, 1))
    residualrows!(c, A, Am, B, transposed, tol) && return true
    residualrows!(c, A, Am, B, transposed, nothing)
    return false
end

# the products of the check of a directly assembled source, subtracted from
# the residual's planes a block at a time (`subtractproduct!`)
function residualplanes! end

# the solution `X` into its planes `xt`, a few columns at a time, each read
# in order
function solutionplanes!(xt, X, W)
    split = size(xt, 1) != W
    @inbounds for k0 in 1:PLANECOLUMNS:W, j in axes(xt, 2)
        ks = k0:min(k0 + PLANECOLUMNS - 1, W)
        if split
            @simd ivdep for k in ks
                xt[k, j], xt[k + W, j] = reim(X[j, k])
            end
        else
            @simd ivdep for k in ks
                xt[k, j] = X[j, k]
            end
        end
    end
    return xt
end

"""
    componentwisebackward!(c, A, Am, X, B, transposed)

The componentwise backward error of the solution `X` of `A X = B` (of
`transpose(A) X = B` with `transposed`), the largest
`|R_ij|/(|A| |X| + |B|)_ij` over the residual `R = B - A X`: the smallest
relative perturbation of the entries of `A` and `B` of which `X` is the
exact solution (Oettli and Prager), whatever the scaling of the rows and
the columns, from the residual and the scale of
[`checkresidual!`](@ref) on the work `c` ([`planeerror`](@ref)).
"""
componentwisebackward!(c::NamedTuple, A, Am, X::AbstractMatrix,
    B::AbstractMatrix, transposed::Bool) =
    planeerror(checkresidual!(c, A, Am, X, B, transposed))

"""
    planeswithin(c, tol)

Whether every entry of the residual on the work `c`
([`checkresidual!`](@ref)) is within `tol` of its scale, the componentwise
backward error within `tol`, without a division: false too where a
residual or a scale is not finite.
"""
function planeswithin(c::NamedTuple, tol::Real)
    W, n = size(c.scale)
    return all(i -> rowwithin(c.r, c.scale, W, i, tol), 1:n)
end
# whether the entries of row `i` of the residual are
@inline function rowwithin(rt, s, W, i, tol)
    R = eltype(s)
    t = R(tol)
    split = size(rt, 1) != W
    fails = false
    @inbounds @simd for k in 1:W
        r = split ? abs(rt[k, i]) + abs(rt[k + W, i]) : abs(rt[k, i])
        d = s[k, i]
        fails |= !(r <= t*d) | (d == R(Inf))
    end
    return !fails
end
"""
    planeerror(c)

The largest quotient of the residual's magnitude and its scale on the
work `c` ([`checkresidual!`](@ref)): an entry whose residual is zero
contributes zero, one whose scale is zero an infinite error, and the
error is `NaN` where a nonzero residual or its quotient is not finite or
its scale is not finite, so that a solution whose error cannot be judged
is not accepted.
"""
function planeerror(c::NamedTuple)
    rt, s = c.r, c.scale
    W, n = size(s)
    R = eltype(s)
    worst = zero(R)
    bad = false
    split = size(rt, 1) != W
    @inbounds for i in 1:n
        @simd for k in 1:W
            r = split ? abs(rt[k, i]) + abs(rt[k + W, i]) : abs(rt[k, i])
            d = s[k, i]
            q = r/d
            nonzero = !iszero(r)
            bad |= nonzero & (isnan(q) | !isfinite(d))
            worst = ifelse(nonzero & (q > worst), q, worst)
        end
    end
    return bad ? R(NaN) : worst
end
"""
    planeresidual!(R, c)

The residual of the last [`checkresidual!`](@ref) on the work `c` into
`R`, with the right-hand sides along its second dimension.
"""
function planeresidual!(R::AbstractMatrix, c::NamedTuple)
    rt = c.r
    W, n = size(c.scale)
    @inbounds for k0 in 1:PLANECOLUMNS:W, j in 1:n, k in k0:min(k0 + PLANECOLUMNS - 1, W)
        R[j, k] = planevalue(rt, W, k, j)
    end
    return R
end
"""
    floorscale(s, w)

The scale the residual of a row is compared with where its refinement
stalled: its componentwise scale `s = |A_i| |X| + |B_i|`, and no less than
an epsilon of the scale of the entries the row reads, `w = ‖A_i‖₁ max_{j:
A_ij ≠ 0} |X_j| + |B_i|`. A coefficient which is zero in exact
arithmetic, as the coupling of two modes by a harmonic the pump does not
have, can be stored as the rounding of the sum which makes it, up to
about an epsilon of the row's largest. Where such a coefficient is all
that joins a row to the large entries of the solution, the row's exact
solution is of rounding size and its componentwise scale below the
rounding of its own coefficients. `s` is the larger on every row which reads the largest of
its entries through a coefficient above an epsilon of `‖A_i‖₁`.
"""
@inline floorscale(s::T, w::T) where {T<:AbstractFloat} = max(s, eps(T)*w)
"""
    floorerror(c, A::SparseMatrixCSC, B, transposed; level = ROUNDINGEPS*eps)

The backward error by which the solution whose residual the work `c`
holds ([`checkresidual!`](@ref)) is judged where the refinement left its
componentwise error above the acceptance: the largest over the entries
of the residual `R = B - A X` of the componentwise error
`|R_ik|/(|A| |X| + |B|)_ik`, its scale no less than the rounding of the
row's coefficients ([`floorscale`](@ref)), and on a row which reads only
the rounding of zero, the error by row `|R_ik|/(‖A_i‖₁ ‖X_k‖∞ + |B_ik|)`, with
`|z| = |re| + |im|`, `‖A_i‖₁` the sum of the magnitudes of row `i` and
`‖X_k‖∞` the largest magnitude of right-hand side `k`'s solution, both
of the system with each column divided by its largest entry, so that the
unknowns of every kind, fluxes and currents, are compared by what they
contribute to the equations. The rows are not scaled first: a current
which only equations between currents read would then be compared with
the fluxes by its coefficients of one, and the rounding of a node's
currents taken for a signal. A row reads only the rounding of
zero where the entries of the solution it multiplies, each times
`‖A_i‖₁`, its right-hand side and its residual are within `level` of
its scale by row: its exact solution reads zero entries, the computed
one entries of rounding size, and no perturbation of the row on the
scale of those entries explains its residual, whatever the solve. The
entries themselves are compared with the solution's largest, not their
products with the row's coefficients, so a row which reads entries above
the rounding through small coefficients keeps the componentwise error.
It is `NaN` where an error cannot be judged. A device sweep judges the
same rows by row (`rowomega`). Two passes over the stored entries of
`A`, taken only for a solve whose refinement stalled.
"""
function floorerror(c::NamedTuple, A::SparseMatrixCSC, B::AbstractMatrix,
    transposed::Bool; level::Real = ROUNDINGEPS*eps(eltype(c.scale)))
    xt, rt, s = c.x, c.r, c.scale
    W, n = size(s)
    R = eltype(s)
    rows, vals = rowvals(A), nonzeros(A)
    # the row and the column of the solved system an entry of `A` is in
    position(p, j) = transposed ? (j, rows[p]) : (rows[p], j)
    colmax = zeros(R, n)
    @inbounds for j in axes(A, 2), p in nzrange(A, j)
        _, from = position(p, j)
        colmax[from] = max(colmax[from], R(magnitude(vals[p])))
    end
    xnorm = zeros(R, W)
    @inbounds for j in 1:n, k in 1:W
        xnorm[k] = max(xnorm[k], colmax[j]*planemagnitude(xt, W, k, j))
    end
    rownorm = zeros(R, n)
    xread = zeros(R, W, n)
    @inbounds for j in axes(A, 2), p in nzrange(A, j)
        to, from = position(p, j)
        am = R(magnitude(vals[p]))
        # an entry stored as zero reads nothing
        iszero(am) && continue
        rownorm[to] += am/colmax[from]
        for k in 1:W
            xread[k, to] = max(xread[k, to], colmax[from]*planemagnitude(xt, W, k, from))
        end
    end
    worst = zero(R)
    @inbounds for i in 1:n, k in 1:W
        r = planemagnitude(rt, W, k, i)
        iszero(r) && continue
        b = R(magnitude(B[i, k]))
        v = rownorm[i]*xnorm[k] + b
        w = rownorm[i]*xread[k, i] + b
        if isfinite(v)
            byrow = w <= level*v && r <= level*v
            worst = max(worst, byrow ? r/v : r/floorscale(s[k, i], w))
        else
            worst = max(worst, r/s[k, i])
        end
    end
    return worst
end

# the rows whose residuals the check forms together, a tile of right-hand
# sides at a time: the additions of a narrow tile wait for each other, and
# the tiles of neighboring rows run beside each other meanwhile
const CHECKROWS = 8

# the residual of the system of `A`, or of its transpose, `CHECKROWS` rows
# at a time, the solution in the planes of `c`: every row kept there, or,
# with a `tol`, each formed in the place of one of the first rows and
# judged, and whether all are within `tol` of their scale
function residualrows!(c, A, rows::RowEntries, B, transposed::Bool, tol)
    split = size(c.x, 1) != size(c.scale, 1) ? Val(true) : Val(false)
    return transposed ?
        residualrows!(c, nonzeros(A), SparseArrays.getcolptr(A), rowvals(A),
            eachindex(nonzeros(A)), rows.sources, B, tol, split) :
        residualrows!(c, nonzeros(A), rows.ptr, rows.col, rows.pos,
            rows.sources, B, tol, split)
end
function residualrows!(c, vals, ptr, col, pos, sources, B, tol, split::Val)
    W, n = size(c.scale)
    xt, rt, s = c.x, c.r, c.scale
    # the planes are read and written through their pointers
    size(xt) == size(rt) == (split isa Val{true} ? 2W : W, n) && size(B) == (n, W) &&
        length(ptr) == n + 1 && length(sources) == n && length(col) == length(pos) == length(vals) ||
        throw(DimensionMismatch("the work of the check is not that of its system and right-hand sides."))
    GC.@preserve xt rt s begin
        planes = (pointer(xt), pointer(rt), pointer(s))
        for i0 in 0:CHECKROWS:n - 1
            rows = (i0 + 1):min(i0 + CHECKROWS, n)
            # row `i` is stored in row `i - shift`
            shift = isnothing(tol) ? 0 : i0
            rowtiles!(planes, W, 0, rows, shift, vals, ptr, col, pos, sources, B,
                split, Val(TILEROWS))
            isnothing(tol) || all(i -> rowwithin(rt, s, W, i - shift, tol), rows) ||
                return false
        end
    end
    return true
end
# the rows `rows` of the residual and of its scale, the right-hand sides from
# `k + 1` in tiles of `N` held in registers over the entries of a row, the
# rest in tiles of half the width
@inline function rowtiles!(planes, W, k, rows, shift, vals, ptr, col, pos, sources, B,
    split, v::Val{N}) where {N}
    while k + N <= W
        @inbounds for i in rows
            rowtile!(planes, W, k, i, i - shift, vals, col, pos,
                Int(ptr[i]):Int(ptr[i + 1]) - 1, sources[i], B, split, v)
        end
        k += N
    end
    return N == 1 ? nothing : rowtiles!(planes, W, k, rows, shift, vals, ptr, col, pos,
        sources, B, split, Val(N ÷ 2))
end
@inline function rowtile!((x, r, s)::NTuple{3,Ptr{R}}, W, k, i, to, vals, col, pos, qs,
    source, B, ::Val{split}, v::Val{N}) where {R,split,N}
    ld = split ? 2W : W
    r1 = r2 = d = ntuple(_ -> zero(R), v)
    @inbounds if source
        b = ntuple(l -> B[i, k + l], v)
        r1 = ntuple(l -> R(real(b[l])), v)
        r2 = ntuple(l -> R(imag(b[l])), v)
        d = tilemagnitude(r1, r2)
    end
    @inbounds for q in qs
        a = vals[pos[q]]
        ar, ai = R(real(a)), R(imag(a))
        o = (Int(col[q]) - 1)*ld + k
        x1 = tileload(x, o, v)
        x2 = split ? tileload(x, o + W, v) : ntuple(_ -> zero(R), v)
        if split
            r1 = tilefma(x2, ai, r1)
            r2 = tilefma(x2, -ar, tilefma(x1, -ai, r2))
        end
        r1 = tilefma(x1, -ar, r1)
        d = tilefma(tilemagnitude(x1, x2), abs(ar) + abs(ai), d)
    end
    o = (to - 1)*ld + k
    tilestore!(r, o, r1)
    split && tilestore!(r, o + W, r2)
    tilestore!(s, (to - 1)*W + k, d)
    return nothing
end
@inline tilemagnitude(x::NTuple{N,Real}, y::NTuple{N,Real}) where {N} =
    ntuple(l -> abs(x[l]) + abs(y[l]), Val(N))

# the record of the checked and recovered solves a factorization has made:
# none for a factorization which checks none
refinementrecord(F) = RefinementInfo()

"""
    linearizedfactorization()

The factorization of the linearized solve when none is given, on the host
and on a device alike: [`StructuredFactorization`](@ref) in double
precision at every tone count, node blocks which stay diagonal in the
modes where only linear components fill them and become dense where the
pump couples the modes. It pivots within a node block only. Every solve
of a sweep is measured against the assembled matrix and accepted at a
componentwise backward error of ten epsilons, refined while each step at
least halves the error, on the host and on a device. On the host a
singular block or a solve above the acceptance is solved by factors of
a plan of the frequency's own values, then by KLU, which pivots across
the whole matrix (`StructuredFactorization(check = false)` leaves the
solves unchecked); the host's batches run as many at once as hold their
factors within the memory budget ([`concurrentbatches`](@ref)). On a
device the systems of a batch of frequencies are factorized together in
the nested dissection of the node graph, with the matching made once a
sweep, and a system whose solve misses the acceptance is factorized
again with a matching of its own values ([`resolvematched!`](@ref)).
[`CUDSSFactorization`](@ref), with CUDSS.jl loaded, is the device's
alternative.
"""
linearizedfactorization() = StructuredFactorization()

"""
    sweepfactorbytes(factorization, plan, A, Nmodes, nrhs)

The bytes one worker of a host sweep holds in `factorization` of the
matrices of the pattern of `A`, of `Nmodes` modes a node: its factors,
with the work of a solve of `nrhs` right-hand sides and of a check of it,
and its copy of the matrix, from the analysis `plan` the workers share
(`factorizationplan`), which is not counted; `nothing` for a factorization
whose factors are not sized ahead (KLU, UMFPACK).
"""
sweepfactorbytes(factorization, plan, A, Nmodes, nrhs) = nothing

"""
    sweeprecoverybytes(factorization, plan, A, nrhs)

The bytes the recovery of a solve `factorization` fails takes in one
worker of a host sweep solving `nrhs` right-hand sides, which holds it to
the end of its batch; zero for a factorization which does not recover.
For a [`StructuredFactorization`](@ref) it is the structured factors of a
plan of the frequency's own values, sized as those of the analysis `plan`
with that plan beside them, and a KLU factorization of `A`
([`kluarraybytes`](@ref)) whose factors hold as many entries as the
blocks of `plan` store, and one more a row for the diagonal both factors
count, without an ordering of its own. That predicts KLU's fill exactly
when the recovery does not pivot across nodes. A recovery which does,
the case it exists for, can exceed it: on a 20 by 20 mesh of three modes
a node whose blocks pivot across nodes in 17 columns, its factors held 8
per cent more entries, and 21 per cent more under the analysis's own
order. A plan of its own which delays blocks can store more than the
analysis's too. The margin of the memory budget ([`memorybudget`](@ref))
covers those excesses.
"""
sweeprecoverybytes(factorization, plan, A, nrhs) = 0

"""
    sweepbatchbytes(factorization, plan, A, Nmodes, nrhs, Nnoise,
        sensitivitybytes, recoverybytes)

The bytes one batch of a host sweep holds: those of its factorization
([`sweepfactorbytes`](@ref)), its solutions of the `nrhs` port sources,
the noise arrays of `Nnoise` rows, the `sensitivitybytes` of the
sensitivities it contracts ([`sensitivityworkerbytes`](@ref)) and the
`recoverybytes` of one recovery of its factorization
([`sweeprecoverybytes`](@ref)); `nothing` when the factorization's are
not sized.
"""
function sweepbatchbytes(factorization, plan, A::SparseMatrixCSC, Nmodes::Integer,
    nrhs::Integer, Nnoise::Integer, sensitivitybytes::Integer,
    recoverybytes::Integer)
    bytes = sweepfactorbytes(factorization, plan, A, Nmodes, nrhs)
    isnothing(bytes) && return nothing
    return bytes + (size(A, 1) + 2Nnoise)*nrhs*sizeof(Complex{Float64}) +
        sensitivitybytes + recoverybytes
end

"""
    concurrentbatches(bytes, nbatches; budget = nothing, capacity = nothing)

The number of batches of a host sweep which run at once, each holding
`bytes` of its own ([`sweepbatchbytes`](@ref)): `nbatches`, or as many as
fit in `budget`, by default the free memory less a margin
([`memorybudget`](@ref)), when fewer do, each then taking more of the
frequencies, and never fewer than one; `nbatches` when `bytes` is
`nothing`. A batch larger than `capacity`, by default the host's memory
([`memorycapacity`](@ref)), is refused with an `ArgumentError` which
names its bytes, rather than run at the risk of exhausting the memory.
The budget is read only where it can change the count, when more than one
batch is asked for, and the capacity only where one batch exceeds the
budget.
"""
function concurrentbatches(bytes::Union{Nothing,Integer}, nbatches::Integer;
    budget::Union{Nothing,Integer} = nothing,
    capacity::Union{Nothing,Integer} = nothing)
    isnothing(bytes) && return Int(nbatches)
    fits = nbatches > 1 ?
        something(budget, memorybudget(CPU())) ÷ max(bytes, 1) : 0
    if fits < 1
        capacity = something(capacity, memorycapacity(CPU()))
        bytes <= capacity || throw(ArgumentError(lazy"one batch of the sweep holds $(bytes) bytes of factors, solutions and workspace, above the $(capacity) bytes of the host's memory; use `factorization = JosephsonCircuits.KLUFactorization()`, whose factors are not sized ahead, or fewer signal modes (`Nmodulationharmonics`). A batch holds one set of factors whatever its frequencies, so `nbatches` does not shrink it: the sweep already runs one batch at a time."))
    end
    return Int(min(nbatches, max(fits, 1)))
end
