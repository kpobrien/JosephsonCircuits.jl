using Test, LinearAlgebra, SparseArrays, Random
import JosephsonCircuits as JC
const SB = JC.StructuredLU
isdefined(Main, :structurestatistics) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))

@testset "bounded elimination metadata" begin
    for N in (32, 64, 128)
        A = sparse(ones(N, N) + N*I)
        p = SB.matrixplan(A,
            SB.structuredfactorization(1; matching = false, order = collect(1:N))).symbolic
        @test length(p.shapes) == N^2
        @test sizeof(p.updates) <= 128length(p.shapes)
        F = SB.workspace(SB.matrixplan(A, SB.structuredfactorization(1; matching = false)),
            A)
        stats = structurestatistics(F)
        @test stats.dd + stats.mixed + stats.denseupdates == N*(N - 1)*(2N - 1)÷6
    end
    # End-to-end elimination of a path has no fill, one update per edge,
    # and the minimum possible factor-pattern storage for this ordering.
    for N in (4, 16, 64)
        A = spdiagm(-1 => ones(N - 1), 0 => fill(3., N), 1 => ones(N - 1))
        p = SB.matrixplan(A,
            SB.structuredfactorization(1; matching = false, order = collect(1:N))).symbolic
        @test length(p.shapes) == 3N - 2
        @test length(p.updates) == N - 1
    end
end

@testset "high-fill scalar, harmonic and rectangular blocks" begin
    rng = MersenneTwister(5491)
    # the blocks a solve factorizes from a sparse matrix, in double
    # precision: a complex one's modes are single rows, and scalar blocks
    # stand beside harmonic ones in the Jacobian of a direct Newton solve
    for (T, m) in ((Float64, 1), (Float64, 3), (Float64, 9), (ComplexF64, 1))
        N = 36
        sizes = m == 1 ? fill(m, N) : [fill(m, N - 2); 1; 1]
        widths = m == 1 ? [1] : [1; fill(2, (m - 1)÷2)]
        n = sum(sizes)
        starts = cumsum([1; sizes])
        M = zeros(T, n, n)
        for j in 1:N, i in 1:N
            rr = starts[i]:starts[i + 1] - 1
            cc = starts[j]:starts[j + 1] - 1
            if sizes[i] == sizes[j] == m && (i + j)%3 != 0
                pos = 0
                for w in widths
                    M[first(rr) + pos:first(rr) + pos + w - 1,
                        first(cc) + pos:first(cc) + pos + w - 1] = randn(rng, T, w, w)
                    pos += w
                end
            else
                M[rr, cc] = randn(rng, T, length(rr), length(cc))
            end
        end
        M += T(2n)*I
        A = sparse(M)
        F = SB.analyze(A,
            SB.structuredfactorization(m; blocksizes = sizes, modewidths = widths,
            matching = false, order = collect(1:N)))
        # Also exercise the default matching and graph ordering.
        G = SB.analyze(A,
            SB.structuredfactorization(m; blocksizes = sizes, modewidths = widths,
            matching = true))
        for H in (F, G), iteration in 1:2
            iteration == 2 && (nonzeros(A) .*= T(1.01))
            SB.refactor!(H, A)
            for op in (identity, transpose, adjoint), nrhs in (1, 3)
                B = randn(rng, T, n, nrhs)
                X = similar(B)
                JC.myldiv!(X, op(H), B)
                @test X≈referencesolve(op(A), B) rtol=100eps(real(T))
                @test H.refinement.recovered == 0
            end
        end
    end
end

@testset "generated updates on irregular directed patterns" begin
    rng = MersenneTwister(714)
    for (T, m) in ((Float64, 1), (ComplexF64, 3)), order in (:klu, collect(1:64))
        n = 64m
        A = sprand(rng, T, n, n, .12) + n*I
        F = SB.analyze(A, SB.structuredfactorization(m; matching = false, order))
        SB.refactor!(F, A)
        stats = structurestatistics(F)
        @test length(F.symbolic.updates) < stats.dd + stats.mixed + stats.denseupdates
        for op in (identity, transpose, adjoint)
            B = randn(rng, T, n, 3)
            X = similar(B)
            JC.myldiv!(X, op(F), B)
            @test X≈referencesolve(op(A), B) rtol=1e-12
        end
    end
end

@testset "single-pivot levels" begin
    A = spdiagm(-1 => ones(15), 0 => fill(4.0, 16), 1 => ones(15))
    f = SB.structuredfactorization(1; matching = false, order = collect(1:16))
    one, four = (SB.matrixplan(A, f; workers = w).symbolic for w in (1, 4))
    @test isempty(four.targetupdates)
    @test four.largesttarget == one.largesttarget
    @test SB.eliminationtime(four, 4) == SB.eliminationtime(one, 4)
    for n in (8,36)
        rng = MersenneTwister(n)
        # A star eliminated from its centre creates a dense trailing front.
        A = spdiagm(0=>fill(2.0n,n))
        A[2:n,1] = randn(rng,n-1)
        A[1,2:n] = randn(rng,n-1)
        f = SB.structuredfactorization(1; matching=false, order=collect(1:n))
        one = SB.refactor!(SB.analyze(A,f;workers=1),A)
        four = SB.refactor!(SB.analyze(A,f;workers=4),A)
        p = four.symbolic
        @test all(l -> length(l) == 1,p.levels)
        @test all(l -> length(p.steps[only(p.levels[l])].updates) > 1 ||
            isempty(p.levelblocks[l]), eachindex(p.levels))
        @test any(SB.generated,p.steps) == (n == 36)
        SB.clearblocks!(four,four.source.mapping.clear); SB.refill!(four,four.source)
        SB.factor!(four;spawn=0)
        @test four.scalars == one.scalars
        b = randn(rng,n)
        x = similar(b); JC.myldiv!(x,four,b)
        @test x ≈ Matrix(A)\b
    end
end

@testset "a delayed block is eliminated once" begin
    # a block which failed moves to the end of the order under
    # `:linearfirst` as under KLU's order, every block eliminated once
    pattern = Dict((i, j) => true for i in 1:3, j in 1:3)
    for order in (:klu, :linearfirst), delayed in ([1], [2], [2, 1])
        f = SB.structuredfactorization(1; order, matching = false)
        p = SB.symbolic(pattern, SB.UniformPartition(1, 3), SB.ScalarModes(), 1, f; delayed)
        @test sort(p.nodeorder) == 1:3
        @test p.nodeorder[end - length(delayed) + 1:end] == delayed
        @test p.delayedfrom == 4 - length(delayed)
    end
end
