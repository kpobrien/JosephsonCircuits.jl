# === physical contracts ===
#
# One validator per physical contract, called by every entry point which
# accepts an object the contract binds: a scattering block at its samples
# and wherever a solver evaluates it, a pumped block over the modes of a
# solve, a network given to `connectS` or `solveS`, the quantum optics
# predicates, a port's reference impedance. The noise factors of the
# solvers are formed by the same kernel, from the matrix the verdict was
# read from.
#
# A contract on a matrix is judged row by row. Each row (a port, a
# channel, a mode) carries its own scale `r[p]`: the sum of the
# magnitudes of the terms its diagonal entry is formed from, and never
# less than the contract's unit (one quantum for a covariance, one for a
# scattering matrix). The rounding of forming the entry `(p, q)` from
# its terms is bounded by the machine epsilon times `sqrt(r[p]*r[q])`
# (Cauchy and Schwarz), so the tolerance of the entry is `atol` times
# that, and a semidefinite condition `A >= 0` is held as
# `A + atol*Diagonal(r) >= 0`, decided by a Cholesky factorization: a
# port at 1e16 quanta or a path of gain 1e8 loosens no other port's
# verdict, and the tolerance of a port moves with its own terms.

"""
    NOISEPIVOTRTOL

The smallest pivot [`psdcholesky!`](@ref) divides by, relative to the
scale of the row it stands on, and the size, relative to the scales of
its row and its column, below which an entry of a column of the Schur
complement is zero. A matrix which is zero to rounding at the scale of a
row has pivots of any size below it there, and dividing rounding by
rounding would give the factor entries of order one.
"""
const NOISEPIVOTRTOL = 16*eps(Float64)

"""
    psdcholesky!(L, off, n, scale, atol) -> Bool
    psdcholesky!(L, off, n, atol = 0) -> Bool

Overwrite the length `n*n` column major block of `L` at `off`, whose
lower triangle holds a Hermitian matrix `A`, with a lower triangular
factor satisfying `L L' = A + atol*Diagonal(r)` to rounding, `r[c] =
scale(c)` the scale of row `c` (see the contracts above), and return
whether that matrix is positive semidefinite to rounding. Only the lower
triangle is read, and the strict upper triangle is zeroed.

`scale(c)` is called before column `c` is overwritten, so it may read the
diagonal entries of `L` from `c` on. The four argument method is that of
a commutator `I - S S'`, whose row `c` has the scale `max(1, 1 - A[c, c])`,
one for passive data.

Against the floor `tol = NOISEPIVOTRTOL*r[c]`, a column whose pivot is
within `tol` of zero and whose entries are zero to the rounding of their
rows is zeroed, a channel which carries nothing, and a pivot above `tol`
is divided by. Any other pivot, one below `-tol` or one within `tol` over
a column which is not zero, shows a matrix which is not positive
semidefinite: it is raised to `tol`, so that the factor stays finite, and
`false` is returned.

With `atol` the return value is the verdict of a contract: `true` exactly
when the smallest eigenvalue of the matrix scaled to a unit diagonal by
the row scales is no lower than `-atol`, to rounding, since a Hermitian
matrix has a Cholesky factor exactly when it is positive semidefinite.
With `atol = 0` the factor is that of `A`, and `true` says it is exact. A
matrix a contract admitted below zero is factored as the matrix it was
admitted on, with its `atol`, which changes the noise of each row by at
most `atol` of its scale; the factor of `A` itself would divide by the
raised pivot.

Any factor of a covariance describes the same noise: the channels are
defined only up to a unitary mixing among them. A triangular factor is
chosen over an eigendecomposition because it is a few lines of arithmetic
with no iteration, so the host and a kernel share it and agree to the
last bit, and the verdict and the factor are one computation.
"""
@inline function psdcholesky!(L, off::Integer, n::Integer, scale::F, atol) where {F}
    ok = true
    T = real(eltype(L))
    rtol = T(NOISEPIVOTRTOL)
    @inbounds for c in 1:n
        sc = T(scale(c))
        tol = rtol*sc
        d = real(L[off + (c-1)*n + c]) + T(atol)*sc
        for l in 1:c-1
            d -= abs2(L[off + (l-1)*n + c])
        end
        # the column of the Schur complement below the pivot, and whether
        # it is zero to the rounding of its entries
        quiet = true
        for p in c+1:n
            acc = L[off + (c-1)*n + p]
            for l in 1:c-1
                acc -= L[off + (l-1)*n + p]*conj(L[off + (l-1)*n + c])
            end
            L[off + (c-1)*n + p] = acc
            quiet &= abs2(acc) <= rtol*rtol*sc*T(scale(p))
        end
        if d > tol
            rd = sqrt(d)
            L[off + (c-1)*n + c] = rd
            for p in c+1:n
                L[off + (c-1)*n + p] /= rd
            end
        elseif d >= -tol && quiet
            # the whole column is zero to rounding: no channel
            for p in c:n
                L[off + (c-1)*n + p] = 0
            end
        else
            ok = false
            if tol > 0
                rd = sqrt(tol)
                L[off + (c-1)*n + c] = rd
                for p in c+1:n
                    L[off + (c-1)*n + p] /= rd
                end
            else
                for p in c:n
                    L[off + (c-1)*n + p] = 0
                end
            end
        end
    end
    @inbounds for c in 2:n
        for p in 1:c-1
            L[off + (c-1)*n + p] = 0
        end
    end
    return ok
end
"""
    admittedshift(atol, n)

The shift, relative to each row's scale, a matrix of `n` rows which a
contract admitted at `atol` is factored with: `atol` and the rounding of
the factorization, `n` times [`NOISEPIVOTRTOL`](@ref), by which the matrix
formed for the factor may differ from the one the contract was judged on.
"""
@inline admittedshift(atol, n::Integer) = atol + n*oftype(atol, NOISEPIVOTRTOL)

@inline psdcholesky!(L, off::Integer, n::Integer, atol = false) =
    psdcholesky!(L, off, n, c -> (@inbounds max(1, 1 - real(L[off + (c-1)*n + c]))), atol)

"""
    commutationscale(V, S, p)

The scale of the row `p` of the commutation contract of a block with the
scattering matrix `S` (rows the outputs) which adds the covariance `V`,
either `nothing` where it is not known: the size of the terms of the
diagonal of `V +- K/2` with `K = J - S J S'`,
`|V[p,p]| + (1 + sum_l |S[p,l]|^2)/2`, and at least one quantum.
[`commutationscales!`](@ref) fills a vector with those of every row.
"""
function commutationscale(V, S, p::Integer)
    g = 1.0
    if !isnothing(S)
        @inbounds for l in axes(S, 2)
            g += abs2(S[p, l])
        end
    end
    return max(1.0, g/2 + (isnothing(V) ? 0.0 : abs(V[p, p])))
end
"""
    commutationscales!(r, V, S)

Fill `r` with the [`commutationscale`](@ref) of each row.
"""
commutationscales!(r::AbstractVector, V, S) =
    (for p in eachindex(r); r[p] = commutationscale(V, S, p); end; r)

"""
    hermitianskew(V, r)

The largest entry of `V - V'` relative to the scale of its row and
column, `sqrt(r[p]*r[q])`: what a covariance holds to its `atol` to be
Hermitian at every pair of rows, whatever stands at the others. With
`adjoint = false` the largest entry of `V` itself at that scale, what a
commutator `K` which must vanish, that of a lossless block, holds to.
"""
function hermitianskew(V::AbstractMatrix, r::AbstractVector, adjoint::Bool = true)
    worst = 0.0
    @inbounds for q in axes(V, 2), p in (adjoint ? (q:size(V, 1)) : axes(V, 1))
        skew = abs(adjoint ? V[p, q] - conj(V[q, p]) : V[p, q])
        iszero(skew) || (worst = max(worst, skew/sqrt(r[p]*r[q])))
    end
    return worst
end

"""
    commutationmet!(W, V, K, r, atol) -> Bool

Whether the covariance `V` meets the commutation relations of the
commutator `K`: `V + K/2` and `V - K/2`, with `V` read as its Hermitian
part `(V + V')/2`, positive semidefinite to `atol` of the scale `r` of
each row (see [`commutationscale`](@ref) and [`psdcholesky!`](@ref)).
The noise factors are formed from the same Hermitian part, so the verdict
and the noise read one matrix. `W` is scratch of `n*n` entries.
"""
function commutationmet!(W::AbstractVector, V::AbstractMatrix, K::AbstractMatrix,
        r::AbstractVector, atol::Real)
    n = length(r)
    for sgn in (1, -1)
        @inbounds for c in 1:n, p in c:n
            W[(c-1)*n + p] = (V[p, c] + conj(V[c, p]))/2 + sgn*K[p, c]/2
        end
        psdcholesky!(W, 0, n, c -> (@inbounds r[c]), atol) || return false
    end
    return true
end

"""
    statednoisemet!(W, K, r, V, S, atol, completed) -> Bool

Whether the covariance `V` a block states beside its scattering matrix `S`
is finite, Hermitian to `atol` (see [`hermitianskew`](@ref)) and, unless
it is `completed` to them, meets the commutation relations to `atol` (see
[`commutationmet!`](@ref)). `W`, of `n*n` entries, the `n` by `n` matrix
`K` and `r`, of `n`, are scratch.
"""
function statednoisemet!(W::AbstractVector, K::AbstractMatrix, r::AbstractVector,
        V::AbstractMatrix, S::AbstractMatrix, atol::Real, completed::Bool)
    (all(isfinite, V) && all(isfinite, S)) || return false
    commutationscales!(r, V, S)
    hermitianskew(V, r) <= atol || return false
    completed && return true
    noisecovariance!(K, 0, length(r), S)
    return commutationmet!(W, V, K, r, atol)
end

"""
    passivitymet!(W, S, atol) -> Bool

Whether the scattering matrix `S` is passive, `I - S S'` positive
semidefinite to `atol` of the scale of each row, `max(1, sum_l
|S[p,l]|^2)`, which is one for passive data (see [`psdcholesky!`](@ref)).
`W` is scratch of `n*n` entries.
"""
function passivitymet!(W::AbstractVector, S::AbstractMatrix, atol::Real)
    n = size(S, 1)
    all(isfinite, S) || return false
    noisecovariance!(W, 0, n, S)
    return psdcholesky!(W, 0, n, atol)
end
passivitymet(S::AbstractMatrix, atol::Real) =
    passivitymet!(Vector{Complex{Float64}}(undef, length(S)), S, atol)

# the commutator `I - S S'` of the square matrix `S`, into the lower
# triangle of the length `n*n` column major block of `L` at `off`
@inline function noisecovariance!(L, off::Integer, n::Integer, S::AbstractMatrix)
    T = eltype(L)
    @inbounds for c in 1:n, p in c:n
        acc = p == c ? one(T) : zero(T)
        for l in axes(S, 2)
            acc -= S[p, l]*conj(S[c, l])
        end
        L[off + (c-1)*n + p] = acc
    end
    return nothing
end

# The smallest eigenvalue of the Hermitian part of `A` scaled to a unit
# diagonal by the row scales `r`, in units of each row's scale: the size
# of a violation a refusal states, never a verdict.
function scaledmargin(A::AbstractMatrix, r::AbstractVector)
    n = length(r)
    n == 0 && return 0.0
    H = Matrix{Complex{Float64}}(undef, n, n)
    for q in 1:n, p in 1:n
        H[p, q] = ((A[p, q] + conj(A[q, p]))/2)/sqrt(r[p]*r[q])
    end
    return eigmin(Hermitian(H))
end
commutationmargin(V::AbstractMatrix, K::AbstractMatrix, r::AbstractVector) =
    min(scaledmargin(V - K/2, r), scaledmargin(V + K/2, r))
function passivitymargin(S::AbstractMatrix)
    n = size(S, 1)
    r = [max(1.0, sum(abs2, view(S, p, :))) for p in 1:n]
    return scaledmargin(Matrix{Complex{Float64}}(I, n, n) - S*S', r)
end

"""
    isreferenceimpedance(z) -> Bool

Whether `z` can be the reference impedance of a port: finite, with a
positive real part. The solvers normalize a port's waves by it as power
waves, `(V +- z I)/(2 sqrt(real(z)))` up to the conjugate on the
reflected wave (see [`calcoutputwaves!`](@ref)), which `I - S S'` holds
passive; at a real reference these are the pseudo waves of
[`ZtoS`](@ref) and the other network conversions.
"""
isreferenceimpedance(z::Number) = isfinite(z) && real(z) > 0
