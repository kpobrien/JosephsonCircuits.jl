using Test, LinearAlgebra, SparseArrays, Random
import JosephsonCircuits as JC
isdefined(Main, :backwarderrorbounds) || include("backwarderrorbounds.jl")
const SB = JC.StructuredLU
isdefined(Main, :structurestatistics) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))

# The structured factorization is checked against dense LU of the same
# matrix, against exact solutions and against outward bounds on the
# residual (`backwarderrorbounds`). Its kernels specialize on the element
# type and on the node block width below nine (`Factors{T,S}`), so the
# tests keep to node blocks of one, two and nine rows and to the precisions
# a path needs.
structured(m; kwargs...) = SB.structuredfactorization(m; kwargs...)
const OPS = (identity, transpose, adjoint)
# the mode widths of a node block of nine rows: those of a real Jacobian, a
# real mode and four complex ones, and single rows in a complex solve
realwidths(::Type{<:Real}) = [1, 2, 2, 2, 2]
realwidths(::Type{<:Complex}) = nothing
function solved(F, op, B)
    X = similar(B)
    JC.myldiv!(X, op(F), B)
    return X
end
# the solution of `op(A) X = B` through `F` with `X` and `B` one array
function aliassolved(F, op, B)
    X = copy(B)
    JC.myldiv!(X, op(F), X)
    return X
end
# the bytes a refactorization of `F` allocates, once compiled
refactorbytes(F, A) = (SB.refactor!(F, A); @allocated SB.refactor!(F, A))
residualbound(A, X, B, op) = backwarderrorbounds(A, X, B;
    operation = op === identity ? :N : op === transpose ? :T : :C).upper

# node blocks of `m` rows on a graph of `N` nodes, a path and a few random
# edges, each block dense or diagonal in its modes, diagonally dominant
function blockmatrix(rng, ::Type{T}, m, N; dense = true) where T
    A = zeros(T, m*N, m*N)
    for i in 1:N, j in 1:N
        i == j || abs(i - j) == 1 || rand(rng) < 0.1 || continue
        B = dense && rand(rng) < 0.4 ? randn(rng, T, m, m)/m :
            Matrix(Diagonal(randn(rng, T, m)))
        A[(i - 1)*m + 1:i*m, (j - 1)*m + 1:j*m] = B
    end
    for i in axes(A, 1)
        A[i, i] += sum(abs, A[i, :]) + 1
    end
    return sparse(A)
end

@testset "the option and its precision" begin
    @test isnothing(JC.factorizationprecision(JC.StructuredFactorization()))
    @test isnothing(JC.StructuredFactorization().check) && JC.StructuredFactorization(check = true).check
    for precision in (Float16, BigFloat, :single, 32)
        @test_throws ArgumentError JC.StructuredFactorization(; precision)
    end
    layout = JC.ModeLayout([true, false], 4)
    f = SB.structuredfactorization(layout; nscalar = 2, order = :linearfirst,
        dense = true, matching = false, check = true, precision = Float32)
    @test f.modewidths == [1, 2] && f.blocksizes == [3, 3, 1, 1]
    g = JC.withprecision(f, Float64)
    @test (g.m, g.order, g.dense, g.matching, g.check, g.modewidths, g.blocksizes) ==
        (f.m, f.order, f.dense, f.matching, f.check, f.modewidths, f.blocksizes)
    @test JC.factorizationprecision(g) === Float64
    configured = JC.factorizationlayout(JC.StructuredFactorization(precision = Float32,
        check = true), layout; nscalar = 2)
    @test configured.precision === Float32 && configured.check &&
        configured.blocksizes == [3, 3, 1, 1]
    @test JC.factorizationlayout(JC.StructuredFactorization(precision = Float32), 3).precision ===
        Float32
    @test_throws DimensionMismatch JC.factorizationlayout(structured(7), layout)
    @test_throws DimensionMismatch JC.factorizationlayout(structured(3; modewidths = [1, 1, 1]),
        layout)
    @test_throws DimensionMismatch JC.factorizationlayout(structured(3; blocksizes = [3]),
        layout)
    @test_throws ArgumentError SB.structuredfactorization(layout; nscalar = -1)
    # a matrix factorized directly is in the precision asked for
    A32 = sparse(Float32[4 1; 2 3])
    A64 = Float64.(A32)
    f32 = structured(1; precision = Float32)
    F = JC.factorize(f32, A32)
    @test F isa SB.Factors{Float32}
    @test solved(F, identity, [1.0, 2.0]) ≈ Matrix(A64)\[1.0, 2.0] rtol = 10eps(Float32)
    @test_throws ArgumentError JC.factorize(f32, A64)
    @test_throws ArgumentError JC.factorizationplan(f32, A64)
    @test_throws ArgumentError JC.refactorize!(f32, F, A64)
    @test_throws ArgumentError JC.refactorize!(JC.withprecision(f32, Float64), F, A64)
    @test_throws ArgumentError JC.factorize(JC.StructuredFactorization(), A64)
    # the sweep factorizes in double precision
    for precision in (nothing, Float64)
        @test isnothing(JC.checksweepprecision(JC.StructuredFactorization(; precision)))
    end
    @test_throws ArgumentError JC.checksweepprecision(f32)
end

@testset "complex node blocks against dense LU" begin
    # rows on scales from 1e-12 to 1e12, which the equilibration takes out,
    # against dense LU of the unscaled matrix; the three operations, several
    # right-hand sides, one array for the solution and the right-hand side,
    # and the factors of new values on the same analysis
    rng = MersenneTwister(276)
    for m in (1, 9), dense in (false, true), order in (:klu, :linearfirst)
        unscaled = blockmatrix(rng, ComplexF64, m, 5; dense)
        scales = 10.0 .^ range(-12, 12; length = size(unscaled, 1))
        A = spdiagm(scales)*unscaled
        f = structured(m; order, dense)
        F = JC.factorize(f, A)
        for nrhs in (0, 1, 3), op in OPS
            B = randn(rng, ComplexF64, size(A, 1), nrhs)
            reference = op === identity ? Matrix(unscaled)\(B./scales) :
                (op(Matrix(unscaled))\B)./(op === adjoint ? conj.(scales) : scales)
            X = solved(F, op, B)
            @test isapprox(X, reference; rtol = 1e-11, atol = 1e-11)
            @test aliassolved(F, op, B) ≈ X
        end
        @test isnothing(F.fallback)
        C = copy(A)
        nonzeros(C) .*= 1 .+ 0.1*randn(rng, ComplexF64, nnz(C))
        JC.refactorize!(f, F, C)
        B = randn(rng, ComplexF64, size(C, 1))
        @test solved(F, transpose, B) ≈ transpose(Matrix(C))\B
    end
    # no diagonal dominance: pivots within the node blocks, the elimination
    # promoting diagonal blocks to dense, and a stored zero coupling nodes
    for m in (1, 9)
        A = sparse(randn(rng, ComplexF64, 3m, 3m))
        F = JC.factorize(structured(m; order = [3, 1, 2]), A)
        B = randn(rng, ComplexF64, 3m, 4)
        for op in OPS
            @test residualbound(A, solved(F, op, B), B, op) < 1e-12
        end
    end
    E = Matrix{ComplexF64}(I, 9, 9)
    A = sparse([4E + ones(9, 9) E E; E 4E E; E E 4E])
    F = JC.factorize(structured(9; order = [1, 2, 3]), A)
    @test structurestatistics(F).promoted > 0 && structurestatistics(F).denseupdates > 0
    @test solved(F, identity, ones(ComplexF64, 27, 2)) ≈ Matrix(A)\ones(27, 2)
    Z = sparse([1:9; 1], [1:9; 2], ComplexF64[2:10; 0], 9, 9)
    G = SB.analyze(Z, structured(9))
    @test structurestatistics(G).inputdense == 1
    Z[1, 2] = 0.3im
    SB.refactor!(G, Z)
    @test solved(G, identity, ones(ComplexF64, 9)) ≈ Matrix(Z)\ones(9)
    # a vector and strided views which overlap
    A = blockmatrix(rng, ComplexF64, 9, 2)
    F = JC.factorize(structured(9), A)
    B = randn(rng, ComplexF64, 18, 2)
    V = zeros(ComplexF64, 37, 2)
    vb = view(V, 1:2:36, :)
    vx = view(V, 3:2:37, :)
    vb .= B
    JC.myldiv!(vx, transpose(F), vb)
    @test vx ≈ transpose(Matrix(A))\B
    @test solved(F, adjoint, B[:, 1]) ≈ adjoint(Matrix(A))\B[:, 1]
    # the factors of a sweep's batch and of a real Jacobian, whose dense
    # blocks the small dense kernels factorize and solve, by their solves as
    # they are, unchecked: pivots within the blocks and promoted blocks,
    # both operations
    for A in (blockmatrix(rng, ComplexF64, 9, 5), sparse(randn(rng, ComplexF64, 27, 27)),
            blockmatrix(rng, Float64, 9, 5))
        f = structured(9; modewidths = realwidths(eltype(A)))
        F = JC.factorizationworkspace(JC.factorizationplan(f, A), A)
        @test SB.smallkernels(only(F.small))
        SB.refactor!(F, A)
        @test isnothing(F.fallback)
        for nrhs in (1, 3), transposed in (false, true)
            B = randn(rng, eltype(A), size(A, 1), nrhs)
            X = SB.rawsolve!(similar(B), F, B; transposed)
            @test residualbound(A, X, B, transposed ? transpose : identity) < 1e-12
        end
    end
end

@testset "real modes as 2x2 and 1x1 tiles against dense LU" begin
    # the real Jacobian's node blocks: each complex mode a 2x2 tile, a real
    # mode a 1x1 tile, rows on scales from 1e-12 to 1e12 against dense LU of
    # the equilibrated matrix; tiles whose first pivot is zero; a singular
    # node block, which the recovery solves; a changed pattern, refused
    rng = MersenneTwister(162)
    for widths in ([1, 2, 2, 2, 2],), dense in (false, true), order in (:klu, :linearfirst)
        m = sum(widths)
        N = 5
        A = zeros(m*N, m*N)
        starts = cumsum(vcat(1, widths[1:end - 1]))
        for a in 1:N, b in 1:N
            a == b || abs(a - b) == 1 || continue
            B = zeros(m, m)
            if rand(rng) < 0.4
                randn!(rng, B)
            else
                for (s, w) in zip(starts, widths)
                    B[s:s + w - 1, s:s + w - 1] = randn(rng, w, w)
                end
            end
            A[(a - 1)*m + 1:a*m, (b - 1)*m + 1:b*m] = B
        end
        A += Diagonal(vec(sum(abs, A; dims = 2)) .+ 1)
        A = sparse(Diagonal(10.0 .^ range(-12, 12; length = N*m))*A)
        F = JC.factorize(structured(m; modewidths = widths, dense, order), A)
        scale = vec(maximum(abs, A; dims = 2))
        reference = Matrix(A)./scale
        B = randn(rng, size(A, 1), 3)
        @test solved(F, identity, B) ≈ reference\(B./scale)
        @test solved(F, transpose, B) ≈ (transpose(reference)\B)./scale
        @test aliassolved(F, adjoint, B) ≈ (transpose(reference)\B)./scale
        # tiles pivoting on their second row
        P = zeros(m, m)
        s = 1
        for w in widths
            w == 1 ? (P[s, s] = 3) : (P[s:s + 1, s:s + 1] = [0.0 2.0; 1.0 3.0])
            s += w
        end
        A = sparse([P P/3; P/5 2P])
        F = JC.factorize(structured(m; modewidths = widths, dense), A)
        @test aliassolved(F, transpose, B[1:2m, :]) ≈ transpose(Matrix(A))\B[1:2m, :]
        @test isnothing(F.fallback)
    end
    E = Matrix(1.0I, 9, 9)
    A = sparse([zeros(9, 9) E; E 0.2E])
    F = JC.factorize(structured(9; modewidths = [1, 2, 2, 2, 2], order = [1, 2],
        matching = false), A)
    @test F.refinement.recovered == 1
    @test solved(F, identity, ones(18)) ≈ Matrix(A)\ones(18)
    @test_throws ArgumentError SB.analyze(A, structured(9; modewidths = [3, 2, 2, 2]))
    A.rowval[2] = 3
    @test_throws ArgumentError SB.refactor!(F, A)
end

@testset "scalar blocks beside harmonic ones" begin
    # the explicit direct current unknowns of a Newton solve: scalar nodes
    # among harmonic ones with rectangular panels between them, in either
    # order and dense; refactorized, against dense LU;
    # an unchecked solve allocates nothing
    solveallocations(F, X, B) = @allocated JC.myldiv!(X, F, B)
    rng = MersenneTwister(973)
    m = 9
    widths = [1, 2, 2, 2, 2]
    for sizes in ([m, m, 1, 1], [1, m, 1, m]), order in (:klu, :reverse), dense in (false, true)
        starts = cumsum(vcat(1, sizes))
        n = starts[end] - 1
        M = zeros(n, n)
        for j in eachindex(sizes), i in eachindex(sizes)
            (i != j && rand(rng) < 0.3) && continue
            M[starts[i]:starts[i + 1] - 1, starts[j]:starts[j + 1] - 1] =
                randn(rng, sizes[i], sizes[j])
        end
        A = sparse(M + 10n*I)
        f = structured(m; modewidths = widths, blocksizes = sizes, dense, check = false,
            order = order === :reverse ? collect(length(sizes):-1:1) : order)
        F = JC.factorize(f, A)
        nonzeros(A) .*= 0.9 .+ 0.2*rand(rng, nnz(A))
        JC.refactorize!(f, F, A)
        B = randn(rng, n, 3)
        for op in (identity, transpose)
            X = solved(F, op, B)
            @test X ≈ op(Matrix(A))\B rtol = 1e-12
            @test aliassolved(F, op, B) ≈ X
        end
        X = similar(B)
        solveallocations(F, X, B)
        @test solveallocations(F, X, B) == 0
    end
    # a singular harmonic block, solved by the recovery; sizes which do not
    # partition the matrix
    A = sparse([0.0 0 0 1; 0 2 0.2 0; 0 0.3 3 0; 1 0 0 0])
    F = JC.factorize(structured(3; modewidths = [1, 2], blocksizes = [3, 1], order = [1, 2]),
        A)
    @test F.refinement.recovered == 1
    @test solved(F, transpose, ones(4)) ≈ referencesolve(transpose(A), ones(4))
    @test_throws DimensionMismatch SB.analyze(A, structured(3; blocksizes = [3, 2]))
    @test_throws DimensionMismatch SB.analyze(A, structured(3; blocksizes = [2, 2]))
end

@testset "pivots the node blocks cannot take" begin
    # singular node blocks of a well conditioned matrix, solved by the
    # recovery; a small pivot across nodes, above the rounding of its row,
    # whose solve the check refines;
    # nearly singular tiles on rows from 1e-150 to 1e150, against outward
    # bounds on the residual
    D = diagm(ComplexF64[1, 0])
    E = diagm(ComplexF64[0, 1])
    A = sparse([D E; E D])
    F = JC.factorize(structured(1; order = [1, 2, 3, 4], matching = false), A)
    @test F.refinement.recovered == 1
    @test solved(F, identity, ones(ComplexF64, 4)) ≈ Matrix(A)\ones(4)
    A = sparse(ComplexF64[1e-10 1; 1 1])
    F = JC.factorize(structured(1; order = [1, 2], matching = false), A)
    B = ComplexF64[1, 2]
    X = solved(F, identity, B)
    @test F.refinement.checked == 1
    @test X ≈ Matrix(A)\B
    # unchecked, the same factors leave the solution to their growth
    G = JC.factorize(structured(1; order = [1, 2], matching = false, check = false), A)
    @test !(solved(G, identity, B) ≈ Matrix(A)\B) && G.refinement.checked == 0
    for epsilon in (0.0, 1e-12), scaled in (false, true)
        D = Matrix(1.0I, 9, 9)
        D[2:3, 2:3] = [1.0 1.0; 1.0 1 + epsilon]
        A = [D I; I 0.2I]
        scaled && (A = Diagonal(10.0 .^ range(-150, 150; length = 18))*A)
        A = SparseMatrixCSC{Float64,Int32}(sparse(A))
        F = JC.factorize(structured(9; modewidths = [1, 2, 2, 2, 2], order = [1, 2],
            matching = false), A)
        b = ones(18)
        for op in (identity, transpose)
            @test residualbound(A, solved(F, op, b), b, op) < 1024eps()
        end
        epsilon == 0 && @test F.refinement.recovered == 1
    end
    # the cached reciprocals of scalar pivots, at the ends of the exponent range
    for d in ComplexF64[1e-310 + 1e-310im, 1e-150 + 1e-150im, 1e200 + 1e200im,
            1e308 - 1e308im], z in ComplexF64[d, 2d, 1 + im, 1e300 + 1e300im]
        actual = SB.divide(z, d, SB.reciprocal(d))
        @test isequal(actual, z/d) || isapprox(actual, z/d; rtol = 8eps(), atol = nextfloat(0.0))
    end
end

@testset "recovery and its checks" begin
    rng = MersenneTwister(1573)
    for T in (Float32, ComplexF64), tiny in (zero(real(T)), eps(real(T))^2)
        # a zero or tiny first pivot: recovered or checked
        A = sparse([1, 2, 1, 2], [1, 1, 2, 2], T[tiny, 1, 1, 1])
        f = structured(1; order = [1, 2])
        F = JC.factorize(f, A)
        B = randn(rng, T, 2, 3)
        for op in OPS
            @test residualbound(A, aliassolved(F, op, B), B, op) < 100eps(real(T))
        end
        @test F.refinement.recovered > 0 || F.refinement.checked > 0
        @test_throws DimensionMismatch JC.myldiv!(zeros(T, 1, 4), F, ones(T, 2, 2))
        C = sparse(T[2 1; 1 1])
        JC.refactorize!(f, F, C)
        @test isnothing(F.fallback) && solved(F, identity, ones(T, 2)) ≈ referencesolve(C, ones(T, 2))
    end
    @test_throws SingularException JC.factorize(structured(1), sparse([1.0 1; 1 1]))
    # a recovery whose solve overflows is rejected, at every solve
    A = sparse(ComplexF64[1 1; 1 -1])
    B = ComplexF64[1.5e308, -1.5e308]
    for op in OPS
        F = JC.factorize(structured(1), A)
        @test_throws JC.BlockSolveError solved(F, op, B)
        @test F.refinement.checked == 1 && F.refinement.recovered == 1
        @test_throws JC.BlockSolveError solved(F, op, B)
        @test F.refinement.checked == 2
    end
    # every KLU recovery factorizes its values afresh, in the ordering kept
    # for the pattern, and solves as the recovery of new factors of those
    # values does; the recovery is dropped when the factors need none. With
    # every diagonal entry zero no order of the blocks has a pivot, and the
    # recovery is KLU's
    for T in (Float64,)
        A = spdiagm(-1 => fill(T(0.1), 7), 0 => ones(T, 8), 1 => fill(T(0.1), 7))
        setdiagonal!(A, d) = foreach(i -> A[i, i] = d, 1:8)
        setdiagonal!(A, 0)
        f = structured(1; order = collect(1:8), matching = false)
        F = JC.factorize(f, A)
        ordering = F.recoverycache.ordering
        @test !isnothing(F.fallback) && !(F.fallback isa SB.Factors)
        nonzeros(A) .*= T(1.2)
        JC.refactorize!(f, F, A)
        @test F.recoverycache.ordering === ordering
        B = randn(rng, T, 8, 2)
        @test solved(F, adjoint, B) == solved(JC.factorize(f, copy(A)), adjoint, B)
        setdiagonal!(A, 2)
        JC.refactorize!(f, F, A)
        @test isnothing(F.fallback)
        setdiagonal!(A, 0)
        JC.refactorize!(f, F, A)
        @test !isnothing(F.fallback)
        @test solved(F, adjoint, B) ≈ adjoint(Matrix(A))\B
    end
    # single precision output of the double precision recovery: exactly the
    # rounded solution, a finite wrong recovery rejected, an overflow of the
    # output precision rejected
    for T in (Float32,), op in OPS
        A = sparse(T[0 2; 1 1])
        F = JC.factorize(structured(1; matching = false, order = [1, 2]), A)
        @test !isnothing(F.fallback)
        s = nextfloat(0.0f0)
        B = repeat(T[3s, 0], 1, 2)
        T <: Complex && (B .*= T(1 + im))
        expected = T.(Matrix(ComplexF64.(op(A)))\ComplexF64.(B))
        @test solved(F, op, B) == expected && aliassolved(F, op, B) == expected
        F.fallback = JC.factorize(JC.KLUFactorization(), sparse(T[1 0; 0 1]))
        @test_throws JC.BlockSolveError solved(F, op, B)
    end
    A = sparse(Float32[0 0.25; 1 1])
    F = JC.factorize(structured(1; matching = false, order = [1, 2]), A)
    @test_throws JC.BlockSolveError solved(F, identity, Float32[floatmax(Float32), 0])
    # a matrix whose columns span ten decades and whose diagonal pivots
    # KLU's threshold keeps: its transposed solve, whose rows are the
    # unscaled columns, misses the bound by row on the first solve and is
    # refined within it. In every direction the residual, in BigFloat, is
    # within the bound by row, and the error against the exact solution
    # within ten times the condition number by row scaling, `‖|M⁻¹||M|‖∞`,
    # in epsilons (3.4 for the transposed matrix, 3e7 for the matrix)
    A = sparse([4, 1, 2, 4, 6, 1, 2, 3, 1, 2, 3, 4, 6, 3, 5, 2, 4, 5, 6],
        [1, 2, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4, 4, 5, 5, 6, 6, 6, 6],
        [-17.917841491527007, -4.934612529772712e6, 3.6519439495485458e6,
            2.0694441133754343e8, -4.3932772534887135e8, -4.8507400084634817e8,
            5.156963138183197e8, 5.075042425065259e6, 2.9664566443342515e6,
            5.0116568390462315e6, 273582.08619066875, 31560.935469480708,
            -2.6680470543714603e6, 363.9228553452741, 2.6807248242040305,
            6.1251094308657935e6, -683186.1477424222, -3.642018671422849e7,
            4.702125534929346e6])
    B = reshape([-0.2637578713118518, -0.3862205616368711, 0.8128612239770515,
        1.950073916087175, 0.1412818558288713, 0.1314972193625329], :, 1)
    F = JC.factorize(structured(1; matching = false, order = collect(1:6)), A)
    @test !isnothing(F.fallback)
    for op in OPS
        M = Matrix(op(A))
        exact = lu(BigFloat.(M))\BigFloat.(B)
        X = solved(F, op, B)
        R = BigFloat.(B) - BigFloat.(M)*BigFloat.(X)
        @test maximum(abs.(R) ./ (sum(abs, M; dims = 2) .* maximum(abs, X) .+ abs.(B))) <=
            JC.LINEARACCEPTEPS*eps()
        @test maximum(abs.(X - exact)) <=
            10*opnorm(abs.(inv(M))*abs.(M), Inf)*eps()*maximum(abs.(exact))
    end
end

@testset "checked solves and their work" begin
    rng = MersenneTwister(1181)
    for T in (Float32, ComplexF64)
        # the check's work, allocated at the first check and kept
        A = sparse(T[4 1 0; 1 5 2; 0 1 3])
        f = structured(1)
        F = JC.factorize(structured(1; check = false), A)
        B = randn(rng, T, 3, 4)
        solved(F, identity, B)
        @test isnothing(F.check) && isnothing(F.recoverycache)
        JC.refactorize!(f, F, A)
        solved(F, identity, B)
        work = F.check
        for scale in (0.7, 2.0)
            nonzeros(A) .*= T(scale)
            JC.refactorize!(f, F, A)
            for op in OPS
                @test solved(F, op, B) ≈ op(Matrix(A))\B
                @test F.check === work
            end
        end
        # check = true checks every solve, on factors sharing one analysis
        f = structured(1; check = true)
        plan = JC.factorizationplan(f, A)
        F = JC.factorizationworkspace(plan, JC.factorizationmatrix(plan, A))
        G = JC.factorizationworkspace(plan, JC.factorizationmatrix(plan, A))
        @test F.symbolic === G.symbolic && F.checkall && F.work !== G.work
        JC.refactorize!(f, F, A)
        for op in OPS
            checked = F.refinement.checked
            @test aliassolved(F, op, B) ≈ op(Matrix(A))\B rtol = 64eps(real(T))
            @test F.refinement.checked == checked + 1
        end
        JC.refactorize!(structured(1; check = false), F, A)
        checked = F.refinement.checked
        solved(F, identity, B)
        @test !F.checkall && F.refinement.checked == checked
        # a matching which moved a row is checked whatever `check` says
        H = JC.factorize(structured(1; check = false), sparse(T[0 2; 1 1]))
        solved(H, identity, ones(T, 2))
        @test H.refinement.checked == 1
    end
end

@testset "single precision refinement and subnormals" begin
    original = get_zero_subnormals()
    set_zero_subnormals(false)
    try
        # x[k+1] = c x[k] spans the normal and subnormal single precision
        # range; the first two rows exchanged, so that the matching moves a
        # row and every solve is checked, against the double precision
        # residual a single precision one cannot resolve: the solution is
        # the correctly rounded exact one, in each column of its own scale
        n = 10
        c = 1.0f-6
        exact = Float64(c).^(0:n - 1)
        for T in (Float32,)
            A = sparse(T.(Matrix(I, n, n)))
            for k in 1:n - 1
                A[k + 1, k] = -c
            end
            A = A[[2; 1; 3:n], :]
            b = zeros(T, n)
            b[2] = 1
            F = JC.factorize(structured(1), A)
            @test F.symbolic.rowperm != F.symbolic.perm
            @test solved(F, identity, b) == T.(exact)
            @test F.refinement.checked == 1 && F.refinement.recovered == 0
            @test eltype(F.check.R) == (T <: Real ? Float64 : ComplexF64)
            B = hcat(b, 1.0f30.*b, zero(b))
            @test solved(F, identity, B) ≈ hcat(exact, 1e30.*exact, zero(exact)) rtol = 1024eps(Float32)
        end
        # equilibrated corrections of a chain of node blocks on rows of
        # 1e-40: a single precision solve, and a double precision one, which
        # keeps the refined digits
        for T in (Float32,), m in (1, 9)
            c = T <: Real ? T(1e-3) : T(1e-3 + 2e-4im)
            chain = spdiagm(0 => ones(T, 16), -1 => fill(-c, 15))
            A = kron(chain, sparse(Matrix{T}(I, m, m) .+ T(0.1)))
            A = A[[m + 1:2m; 1:m; 2m + 1:16m], :]
            A .*= real(T)(1e-40)
            b = zeros(T, 16m)
            b[m + 1:2m] = A[m + 1:2m, 1:m]*ones(T, m)
            B = hcat(b, 1.0f30.*b, zero(b))
            C = T <: Real ? Float64 : ComplexF64
            widths = T <: Real ? [1; fill(2, (m - 1)÷2)] : nothing
            expected = Matrix(C.(A))\C.(B)
            # factors of op(A), solved through op(F), the transposed paths
            # of the refinement
            for op in OPS
                F = JC.factorize(structured(m; order = collect(1:16), modewidths = widths),
                    sparse(op(A)))
                @test solved(F, op, B) ≈ T.(expected) rtol = 1024eps(Float32)
                Y = similar(B, C)
                JC.myldiv!(Y, op(F), C.(B))
                @test Y ≈ expected rtol = 1e-12
                @test F.refinement.recovered == 0
            end
        end
        # transposed corrections across a range a single precision factor
        # cannot hold, from a double precision right-hand side
        for T in (Float32,), op in (transpose, adjoint)
            A = sparse(T.(1.0f20 .* Float32[1.0f-30 1; 0 1]))
            F = JC.factorize(structured(1; order = [1, 2], matching = false), A)
            W = T === Float32 ? Float64 : ComplexF64
            B = W[1e-300, 0]
            # an upper triangle, solved exactly enough in double precision
            expected = Matrix{W}(op(A))\B
            @test solved(F, op, B) ≈ expected rtol = 1e-12 atol = 0
        end
        # a subnormal Schur term: the factorization flushes it only where a
        # check follows, the checked solve repairs it, and the caller's mode
        # is restored
        d = 1.0f-20
        A = sparse(Float32[1 d 0; 0 d d; d 0 1])
        B = Float32[0, 1.0f10, 0]
        F = JC.factorize(structured(1; order = [1, 2, 3], check = false), A)
        @test residualbound(A, solved(F, identity, B), B, identity) <= 1024eps(Float32)
        @test F.refinement.checked == 0
        A = blockdiag(sparse(Float32[1 d 0; 0 d 0; d 0 1]), sparse(Float32[0 1; 1 0]))
        B = reshape(Float32[0, 1.0f10, 0, 2, 3], :, 1)
        F = JC.factorize(structured(1; order = collect(1:5), check = false), A)
        @test SB.alwayschecked(F) && isnothing(F.fallback)
        X = similar(B)
        SB.rawsolve!(X, F, B)
        @test residualbound(A, X, B, identity) > 1024eps(Float32)
        @test residualbound(A, solved(F, identity, B), B, identity) <= 1024eps(Float32)
        @test F.refinement.checked == 1 && F.refinement.recovered == 0
        @test !get_zero_subnormals()
        set_zero_subnormals(true)
        JC.factorize(structured(1; matching = false), sparse([0.0 1; 1 0]))
        @test get_zero_subnormals()
        set_zero_subnormals(false)
        @test_throws ErrorException SB.flushsubnormals(() -> error("numeric failure"))
        @test !get_zero_subnormals()
        # The flushing is the mode of a thread, not of a task: a
        # refactorization which waited for its workers with it set would
        # hand it to whichever task the calling thread runs meanwhile. A
        # task queued on that thread runs while the workers factorize, and
        # halves the smallest normal number to the subnormal one
        if Threads.nthreads() > 1
            A = blockdiag((sparse(randn(MersenneTwister(k), Float32, 9, 9) + 9I)
                for k in 1:256)...)
            F = SB.analyze(A, structured(9; modewidths = realwidths(Float32), check = true,
                matching = false, order = :klu); workers = 2)
            waiting = Ref(false)
            tiny = Ref(floatmin(Float32))
            observer = @async (waiting[], tiny[]/2)
            waiting[] = true
            SB.refactor!(F, A)
            waiting[] = false
            @test fetch(observer) === (true, floatmin(Float32)/2)
            @test !get_zero_subnormals()
        end
        # candidates of the matching on subnormal rows are normalized first
        for T in (Float32, ComplexF64)
            s = real(T) === Float32 ? real(T)(1e-40) : real(T)(1e-310)
            D = T.(s.*(Matrix(I, 9, 9) .+ 1))
            A = sparse([zeros(T, 9, 9) D; D zeros(T, 9, 9)])
            F = JC.factorize(structured(9; modewidths = realwidths(T), order = [1, 2]), A)
            @test solved(F, identity, A*ones(T, 18)) ≈ ones(T, 18) rtol = 1024eps(real(T))
            @test F.refinement.recovered == 0
        end
    finally
        set_zero_subnormals(original)
    end
end

@testset "a Newton solve of direct current alone" begin
    # the layout without harmonic modes, every unknown a scalar block: the
    # node voltage of a capacitor driven by a direct current through a port
    # is the current times the port's resistance
    circuit = JC.Circuit([(:p, 1, 0, JC.Port(1)), (:c, 1, 0, JC.Capacitor(1e-12))])
    method = JC.Newton(factorization = SB.structuredfactorization(; order = :linearfirst))
    r = JC.hbnlsolve((2pi*5e9,), (0,), [(mode = (0,), port = 1, current = 1e-6)], circuit;
        dc = true, keyedarrays = false, method)
    @test r.solverinfo.converged
    @test only(r.dcnodevoltage) ≈ 50e-6 rtol = 1e-10
end

@testset "the host's node order and its threaded elimination" begin
    # a chain of 32 nodes: KLU's order walks it, a level a node, which one
    # worker eliminates as fast as several, where the nested dissection
    # halves it level by level. Handing a level to the workers costs more
    # than these small levels' work, so the host takes KLU's order for four
    # workers as for one, and would take the dissection were handing them
    # over free; the factors of either solve the chain against dense LU, on
    # the session's threads, their dense blocks by the small dense kernels,
    # each worker with its own work
    rng = MersenneTwister(32)
    N = 32
    A = blockmatrix(rng, ComplexF64, 9, N)
    A = A .* sparse([abs(i - j) <= 1 for i in 1:9N, j in 1:9N] .|
        [abs((i - 1)÷9 - (j - 1)÷9) <= 1 for i in 1:9N, j in 1:9N])
    dropzeros!(A)
    chain = [[b for b in (a - 1, a + 1) if 1 <= b <= N] for a in 1:N]
    one = SB.analyze(A, structured(9; order = :host); workers = 1)
    host = SB.analyze(A, structured(9; order = :host); workers = 4)
    four = SB.analyze(A, structured(9; order = JC.nodedissection(chain)); workers = 4)
    @test one.symbolic.nodeorder == host.symbolic.nodeorder == JC.klunodeorder(chain)
    @test length(one.symbolic.levels) >= N÷2 && length(four.symbolic.levels) <= 8
    @test length(four.small) == 4 && all(SB.smallkernels, four.small)
    @test SB.eliminationtime(four.symbolic, 4; spawn = 0) <
        SB.eliminationtime(one.symbolic, 4) < SB.eliminationtime(four.symbolic, 4)
    B = randn(rng, ComplexF64, 9N, 2)
    for F in (one, four)
        SB.refactor!(F, A)
        @test solved(F, transpose, B) ≈ transpose(Matrix(A))\B rtol = 1e-11
    end
    # the workers make the factors one worker makes in the same order, bit
    # for bit, with every phase of a level handed to them (no cost of
    # handing it over): its pivots in runs of steps, its updates in runs of
    # the blocks they land in
    serial = SB.refactor!(SB.analyze(A, structured(9; order = four.symbolic.nodeorder);
        workers = 1), A)
    SB.clearblocks!(four, four.source.mapping.clear)
    SB.refill!(four, four.source)
    SB.factor!(four; spawn = 0)
    @test four.blocks == serial.blocks && four.pivots == serial.pivots
    # KLU's order on four workers, too little to hand to them, runs on the
    # calling task, allocating no more than one worker does
    @test refactorbytes(host, A) == refactorbytes(one, A)
end

@testset "standalone factors retain the last factorized values" begin
    for check in (false, true), forced in (false, true)
        A = sparse(forced ? [0.0 2.0; 4.0 0.0] : [2.0 0.0; 0.0 4.0])
        x = [1.0, 2.0]
        b = A*x
        f = structured(1; order = [1, 2], matching = false, check)
        F = JC.factorize(f, A)
        @test solved(F, identity, b) == x
        before = F.refinement.recovered
        nonzeros(A) .*= 2
        @test solved(F, identity, b) == x
        @test F.refinement.recovered == before
        JC.refactorize!(f, F, A)
        @test solved(F, identity, b) == x/2
    end
end

@testset "complex right-hand sides with real factors" begin
    for T in (Float32, Float64), check in (false, true), forced in (false, true)
        A = sparse(forced ? T[0 2; 4 0] : T[2 1; -1 4])
        F = JC.factorize(structured(1; order = [1, 2], matching = false, check), A)
        X = Complex{T}[1+2im -2+im; 3-im 1-4im]
        for op in OPS
            B = op(A)*X
            @test solved(F, op, B) ≈ X
            @test aliassolved(F, op, B[:, 1]) ≈ X[:, 1]
        end
    end
end

# the bytes the first workspace of a sweep's plan and its factorization of
# the matrix `W` allocate, and the factors
function firstfactors(f, p, W)
    F = Ref{Any}()
    bytes = @allocated (F[] = JC.refactorize!(f, JC.factorizationworkspace(p, W), W))
    return bytes, F[]
end

@testset "a sweep's first factorization takes over its plan's search" begin
    # the plan's search eliminates the first frequency's matrix; the first
    # workspace of the sweep takes those factors over, allocating none of
    # its own, and they are those of the workspace's own factorization of
    # the matrix, which a perturbing factorization makes again in it
    rng = MersenneTwister(2318)
    A = blockmatrix(rng, ComplexF64, 2, 60)
    for perturb in (false, true)
        f = structured(2; perturb)
        firstfactors(f, JC.factorizationplan(f, A), JC.factorizationmatrix(
            JC.factorizationplan(f, A), A))
        p = JC.factorizationplan(f, A)
        W = JC.factorizationmatrix(p, A)
        bytes, F = firstfactors(f, p, W)
        G = JC.refactorize!(f, SB.workspace(p, W; ownvalues = false), W)
        @test bytes < sum(sizeof, G.blocks)
        @test F.source.A === W && isequal(F.blocks, G.blocks) && F.pivots == G.pivots &&
            F.rowmax == G.rowmax && F.unsuited == G.unsuited
    end
end
