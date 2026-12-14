using Test, SparseArrays, LinearAlgebra, Random
import JosephsonCircuits as JC
isdefined(Main, :backwarderrorbounds) || include("backwarderrorbounds.jl")
isdefined(Main, :referencesolve) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))

function exactscaledresidual(A, X, B, operation)
    Q = Rational{BigInt}
    C = Complex{Q}
    exact(z) = C(Q(real(z)), Q(imag(z)))
    mag(z) = abs(real(z)) + abs(imag(z))
    M = exact.(Matrix(A))
    Y = exact.(reshape(X, size(X, 1), :))
    R = exact.(reshape(B, size(B, 1), :))
    M = operation === :N ? M : operation === :T ? transpose(M) : adjoint(M)
    D = mag.(M)*mag.(Y) + mag.(R)
    R -= M*Y
    maximum((iszero(d) ? zero(Q) : mag(r)/d for (r, d) in zip(R, D)); init = zero(Q))
end
function encloses(A, X, B; operation = :N)
    bounds = backwarderrorbounds(A, X, B; operation)
    exact = exactscaledresidual(A, X, B, operation)
    @test Rational{BigInt}(bounds.lower) <= exact
    @test isinf(bounds.upper) || exact <= Rational{BigInt}(bounds.upper)
    @test bounds.lower >= 0
    return bounds
end

@testset "outward residual bounds" begin
    rng = MersenneTwister(581)
    for T in (Float32, Float64, ComplexF64), op in (:N, :T, :C), nrhs in (1, 3)
        for _ in 1:8
            A = sparse(randn(rng, T, 5, 4))
            ni, nj = op === :N ? size(A) : reverse(size(A))
            X = randn(rng, T, nj, nrhs)
            B = randn(rng, T, ni, nrhs)
            encloses(A, X, B; operation = op)
        end
    end
    for T in (Float32, Float64, ComplexF64), op in (:N, :T, :C)
        A = sparse(T[4 1 0; 0 3 1; 1 0 4])
        B = ones(T, 3, 2)
        M = op === :N ? Matrix(A) : op === :T ? transpose(Matrix(A)) : adjoint(Matrix(A))
        X = T.(referencesolve(M, B))
        q = encloses(A, X, B; operation = op)
        @test q.upper < 1024eps(real(T))
    end
    A = sparse(ComplexF64[4 1im; 1 3])
    B = ones(ComplexF64, 2)
    X = referencesolve(A, B)
    q = encloses(A, view([X; 0im], 1:2), B)
    @test q.upper < 1024eps()
    for complexdata in (false, true), _ in 1:24
        extreme() = ldexp(rand(rng)/2 + .5, rand(rng, -1074:1023))*rand(rng, (-1, 1))
        value() = complexdata ? complex(extreme(), extreme()) : extreme()
        A = sparse([value() for _ in 1:3, _ in 1:3])
        X = [value() for _ in 1:3]
        B = [value() for _ in 1:3]
        encloses(A, X, B)
    end
    for T in (Float32, Float64), tiny in (nextfloat(zero(T)), floatmin(T)), large in (T(1),
            floatmax(T))
        A = sparse(T[tiny large; large -tiny])
        x = T[tiny, large]
        b = T[large, tiny]
        encloses(A, x, b)
        A, x, b = Float64.(A), Float64.(x), Float64.(b)
        encloses(complex.(A, A), complex.(x, -x), complex.(b, b))
    end
    A = sparse([1. .03 .02 .03; .09 1 .02 .08; .07 .08 1 .06; .02 .01 0 1])
    b = Vector(A[:, 3])
    x = [-3.2568366986391866e-21, -8.41450171479024e-21, 1., 1.085612232879729e-19]
    @test norm(A*x - b)/norm(b) < 1e-14
    # Normwise accuracy need not imply a small relative residual in zero rows.
    # Use fixed stored values rather than requiring particular solver roundoff.
    q = encloses(A, x, b)
    @test q.lower > .9
    # Certify the values actually returned, including low-precision rounding.
    A = sparse(Float32[1 1; 0 1])
    b = Float32[nextfloat(0f0), nextfloat(0f0)]
    encloses(A, Float32[0, nextfloat(0f0)], b)
    @test backwarderrorbounds(spzeros(3, 3), zeros(3), zeros(3)) == (lower = 0., upper = 0.)
    @test backwarderrorbounds(spzeros(0, 0), zeros(0), zeros(0)) == (lower = 0., upper = 0.)
    @test backwarderrorbounds(spzeros(3, 3), zeros(3, 0), zeros(3, 0)) == (lower = 0.,
        upper = 0.)
    for z in (NaN, Inf, -Inf)
        @test backwarderrorbounds(sparse(reshape([z], 1, 1)), [1.], [1.]) == (lower = 0.,
            upper = Inf)
        @test backwarderrorbounds(sparse(ones(1, 1)), [z], [1.]) == (lower = 0.,
            upper = Inf)
    end
    @test_throws ArgumentError backwarderrorbounds(sparse(ones(1, 1)), [1.],
        [1.]; operation = :X)
    @test_throws ArgumentError backwarderrorbounds(sparse(ones(Int, 1, 1)), [1.], [1.])
    @test_throws DimensionMismatch backwarderrorbounds(sparse(ones(2, 3)), ones(2), ones(2))
    @test_throws DimensionMismatch backwarderrorbounds(sparse(ones(2, 3)), ones(3, 2),
        ones(2))
    old = get_zero_subnormals()
    try
        set_zero_subnormals(true)
        get_zero_subnormals() && @test_throws ArgumentError backwarderrorbounds(sparse(ones(1, 1)), [1.], [1.])
    finally
        set_zero_subnormals(old)
    end
end

@testset "the check of a solve judges every row and right-hand side" begin
    rng = MersenneTwister(582)
    # 31 right-hand sides take a tile of every width, and 17 rows the
    # work's `CHECKROWS` twice and once in part
    n, W = 17, 31
    for T in (Float64, ComplexF64), transposed in (false, true)
        # a full diagonal, so that the rows hold unequal numbers of entries
        A = sprandn(rng, T, n, n, 0.4) + 4I
        M = transposed ? transpose(Matrix(A)) : Matrix(A)
        B = zeros(T, n, W)
        for k in 1:W
            B[mod1(k, n - 2), k] = randn(rng, T)
        end
        X = referencesolve(M, B)
        work, rows = JC.checkplanes(T, W, n), JC.RowEntries(A)
        within(X, B) = JC.checkwithin!(work, A, rows, X, B, transposed, 1e-12)
        @test within(X, B)
        for i in (1, 9, n), k in (1, 16, 17, 24, 25, 28, 29, 30, 31)
            # an error in one right-hand side alone, in a row which has no
            # source and in one which has
            b = copy(B)
            b[i, k] += 1e-6
            @test !within(X, b)
            # the residual kept for the correction, with its scale
            @test JC.planeresidual!(similar(b), work) ≈ b - M*X atol = 1e-13
            @test transpose(work.scale) ≈
                JC.magnitude.(M)*JC.magnitude.(X) + JC.magnitude.(b)
            for z in (NaN, Inf)
                x = copy(X)
                x[i, k] = z
                @test !within(x, B)
            end
        end
    end
end
