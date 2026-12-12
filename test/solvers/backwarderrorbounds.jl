# Outward bounds on the componentwise backward error of a solve, which the
# structured factorization's tests take as an independent check of the
# solutions it returns, in single precision as in double.
using SparseArrays

# Each operation encloses its exact real result by neighboring Float64 values.
# Exact zero terms are skipped to retain a zero denominator for a zero row.
@inline function boundadd(a, b)
    a == (0., 0.) && return b
    b == (0., 0.) && return a
    return (prevfloat(a[1] + b[1]), nextfloat(a[2] + b[2]))
end
@inline boundneg(a) = (-a[2], -a[1])
@inline boundabs(a) = (max(0., a[1], -a[2]), max(abs(a[1]), abs(a[2])))
@inline function boundproduct(a::Float64, b::Float64)
    (iszero(a) || iszero(b)) && return (0., 0.)
    v = a*b
    return (prevfloat(v), nextfloat(v))
end
@inline boundmagnitude(z) = boundadd((abs(Float64(real(z))), abs(Float64(real(z)))),
    (abs(Float64(imag(z))), abs(Float64(imag(z)))))
@inline function boundscale(a, b)
    (iszero(a[2]) || iszero(b[2])) && return (0., 0.)
    return (max(0., prevfloat(a[1]*b[1])), nextfloat(a[2]*b[2]))
end

#     backwarderrorbounds(A, X, B; operation = :N)
#
# Enclose the componentwise scaled residual of the stored solution `X` of
# `A * X = B`. `A` is a sparse CSC matrix, and `X` and `B` are vectors or
# matrices with matching right-hand sides. `operation = :T` or `:C` checks
# `transpose(A)` or `adjoint(A)`. Input elements must be `Float32`, `Float64`,
# `ComplexF32` or `ComplexF64`.
#
# Return `(lower, upper)` enclosing the exact value
# `maximum(abs1(B - A*X) ./ (abs1(A)*abs1(X) + abs1(B)))`, where
# `abs1(z) = abs(real(z)) + abs(imag(z))` and `0/0` is zero. This is the
# componentwise backward error for real data, allowing perturbations to both
# `A` and `B`; for complex data it is the
# package's componentwise residual measure using `abs1`. The enclosure
# applies to each right-hand side separately; it does not assert a common
# matrix perturbation, forward accuracy, or physical stability.
#
# The calculation uses outward bounds in Float64, including cancellation
# and subnormal rounding. It requires IEEE round-to-nearest arithmetic with
# gradual underflow; flush-to-zero mode is rejected. Nonfinite input or
# indeterminate arithmetic returns `(0.0, Inf)`. Overflow or a denominator
# whose lower bound is zero can make the upper bound infinite. An upper
# bound above the requested tolerance is inconclusive unless the lower
# bound also exceeds it.
#
# This diagnostic applies to any solver's output and encloses the same measure
# as `componentwisebackward!`. It allocates residual and denominator
# bounds and checks the returned values, including lower precision rounding.
# It does not change the solution or trigger refinement or recovery.
function backwarderrorbounds(A::SparseMatrixCSC, X::AbstractVecOrMat, B::AbstractVecOrMat;
        operation = :N)
    operation in (:N, :T, :C) || throw(ArgumentError("operation must be :N, :T or :C"))
    types = (eltype(A), eltype(X), eltype(B))
    all(T -> T<:Union{Float32,Float64,ComplexF32,ComplexF64}, types) ||
        throw(ArgumentError("residual bounds require Float32 or Float64 real or complex inputs"))
    Base.require_one_based_indexing(A, X, B)
    transposed = operation !== :N
    ni, nj = transposed ? reverse(size(A)) : size(A)
    size(X, 1) == nj && size(B, 1) == ni && size(X, 2) == size(B, 2) ||
        throw(DimensionMismatch("incompatible matrix, solution or right-hand side"))
    get_zero_subnormals() && throw(ArgumentError("residual bounds require gradual underflow"))
    all(isfinite, nonzeros(A)) && all(isfinite, X) && all(isfinite,
        B) || return (lower = 0., upper = Inf)
    X = X isa AbstractVector ? reshape(X, :, 1) : X
    B = B isa AbstractVector ? reshape(B, :, 1) : B
    complexdata = any(T -> T<:Complex, types)
    rlo = Float64.(real.(B))
    rhi = copy(rlo)
    ilo = complexdata ? Float64.(imag.(B)) : zeros(0, 0)
    ihi = copy(ilo)
    dlo = Matrix{Float64}(undef, size(B))
    dhi = similar(dlo)
    @inbounds for k in eachindex(B)
        dlo[k], dhi[k] = boundmagnitude(B[k])
    end
    @inbounds for col in axes(A, 2), p in nzrange(A, col)
        row = rowvals(A)[p]
        i, j = transposed ? (col, row) : (row, col)
        a = operation === :C ? conj(nonzeros(A)[p]) : nonzeros(A)[p]
        ar = Float64(real(a))
        ai = Float64(imag(a))
        am = boundmagnitude(a)
        for k in axes(X, 2)
            x = X[j, k]
            xr = Float64(real(x))
            xi = Float64(imag(x))
            pr = boundproduct(ar, xr)
            if complexdata
                pr = boundadd(pr, boundneg(boundproduct(ai, xi)))
                pi = boundadd(boundproduct(ar, xi), boundproduct(ai, xr))
                ilo[i, k], ihi[i, k] = boundadd((ilo[i, k], ihi[i, k]), boundneg(pi))
            end
            rlo[i, k], rhi[i, k] = boundadd((rlo[i, k], rhi[i, k]), boundneg(pr))
            dl, dh = boundadd((dlo[i, k], dhi[i, k]), boundscale(am, boundmagnitude(x)))
            dlo[i, k] = max(0., dl)
            dhi[i, k] = dh
        end
    end
    lower = 0.
    upper = 0.
    @inbounds for k in eachindex(rlo)
        rl, rh = boundabs((rlo[k], rhi[k]))
        complexdata && ((rl, rh) = boundadd((rl, rh), boundabs((ilo[k], ihi[k]))))
        any(isnan, (rl, rh, dlo[k], dhi[k])) && return (lower = 0., upper = Inf)
        if rl > 0 && dhi[k] > 0
            lower = max(lower, max(0., prevfloat(rl/dhi[k])))
        end
        if !iszero(rh)
            upper = dlo[k] > 0 ? max(upper, nextfloat(rh/dlo[k])) : Inf
        end
    end
    return (; lower, upper)
end
