using Test, LinearAlgebra, SparseArrays, Random
isdefined(Main, :referencesolve) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))
import JosephsonCircuits as JC
const SB = JC.StructuredLU

# The matching of row blocks to column blocks before the first
# factorization, checked against dense LU, against the sparse real Jacobian
# a KLU preconditioner assembles, and against the scalar access of the
# matrix it scores.
structured(m; kwargs...) = SB.structuredfactorization(m; kwargs...)
const OPS = (identity, transpose, adjoint)
function solved(F, op, B)
    X = similar(B)
    JC.myldiv!(X, op(F), B)
    return X
end

@testset "row blocks matched to their columns" begin
    # the first node's diagonal block zero: the matching moves its row
    # block, the factors need no recovery, and the matching stays fixed
    # across new values
    for T in (ComplexF64,), m in (1, 9), order in (:klu, :linearfirst)
        rng = MersenneTwister(19)
        D = Matrix{T}(I, m, m) + T(0.02)*randn(rng, T, m, m)
        A = sparse([zeros(T, m, m) D; 2D 3D])
        f = structured(m; order)
        F = JC.factorize(f, A)
        @test isnothing(F.fallback) && F.symbolic.rowperm != F.symbolic.perm
        for op in OPS, B in (randn(rng, T, 2m), randn(rng, T, 2m, 3))
            @test solved(F, op, B) ≈ op(Matrix(A))\B rtol = 100eps(real(T))
        end
        plan = F.symbolic
        nonzeros(A) .*= T(1.2)
        JC.refactorize!(f, F, A)
        @test F.symbolic === plan && isnothing(F.fallback)
    end
    # explicit direct current scalars beside harmonic nodes with a real mode
    for T in (Float64,)
        D = T[2 0 0; 0 0 -3; 0 4 0]
        A = spzeros(T, 8, 8)
        A[1:3, 5:7] = D
        A[5:7, 1:3] = 2D
        A[4, 8] = 2
        A[8, 4] = 3
        A[5:7, 5:7] = D
        A[8, 8] = 1
        A[1, 4] = 0.1
        A[6, 8] = 0.2
        F = JC.factorize(structured(3; blocksizes = [3, 1, 3, 1], modewidths = [1, 2]), A)
        @test isnothing(F.fallback)
        B = randn(MersenneTwister(21), T, 8, 3)
        for op in OPS
            @test solved(F, op, B) ≈ op(Matrix(A))\B rtol = 100eps(T)
        end
    end
    # a matching the new values invalidate is recovered by structured
    # factors of a matching of its own, not by KLU; without matching the
    # row order stays, and the zero pivot is recovered by factors which
    # eliminate its block last
    A = sparse([1, 2, 1, 2], [1, 1, 2, 2], [0.0, 3.0, 2.0, 4.0])
    f = structured(1; order = [1, 2])
    F = JC.factorize(f, A)
    @test isnothing(F.fallback) && f.matching
    A[1, 1] = 2
    A[2, 1] = 0
    A[1, 2] = 3
    JC.refactorize!(f, F, A)
    @test F.fallback isa SB.Factors && F.refinement.recovered == 1
    @test F.fallback.symbolic.rowperm != F.symbolic.rowperm
    for op in OPS
        @test solved(F, op, [1.0, 2.0]) ≈ op(Matrix(A))\[1.0, 2.0] rtol = 10eps()
    end
    A = sparse([0.0 2.0; 3.0 4.0])
    G = JC.factorize(structured(1; matching = false, order = [1, 2]), A)
    @test G.symbolic.rowperm === G.symbolic.perm && G.fallback isa SB.Factors
    @test G.fallback.symbolic.rowperm == G.fallback.symbolic.perm == [2, 1]
    @test solved(G, identity, [1.0, 2.0]) ≈ referencesolve(A, [1.0, 2.0])
end

@testset "the matching's weaker retry" begin
    # an incomplete conservative match retries with pivots down to
    # roundoff, which a refactorization keeps; candidates below roundoff do
    # not move rows, and a complete conservative match is kept
    for T in (ComplexF64,), m in (1, 9)
        q = eps(real(T))^0.75
        D = Matrix{T}(I, m, m)
        A = sparse([zero(D) D; T(q)*D D])
        f = structured(m)
        F = JC.factorize(f, A)
        @test isnothing(F.fallback) && F.symbolic.rowperm != F.symbolic.perm
        plan = F.symbolic
        B = randn(MersenneTwister(357), T, 2m, 3)
        for scale in (0.5, 2.0)
            C = copy(A)
            nonzeros(C) .*= T(scale)
            JC.refactorize!(f, F, C)
            @test F.symbolic === plan && isnothing(F.fallback)
            @test solved(F, transpose, B) ≈ transpose(Matrix(C))\B rtol = 100eps(real(T))
        end
        G = JC.factorize(f, sparse([zero(D) D; T(eps(real(T))^2)*D D]))
        @test G.symbolic.rowperm === G.symbolic.perm && !isnothing(G.fallback)
        G = JC.factorize(f, sparse([D D; T(q)*D D]))
        @test G.symbolic.rowperm === G.symbolic.perm
    end
end

@testset "a matched analysis shared by workers" begin
    A = sparse(ComplexF64[0 2im; 3 4])
    f = structured(1)
    p = JC.factorizationplan(f, A)
    jobs = map(1:4) do k
        Threads.@spawn begin
            a = JC.factorizationmatrix(p, A)
            nonzeros(a) .*= k
            F = JC.factorizationworkspace(p, a)
            JC.refactorize!(f, F, a)
            (F, a)
        end
    end
    results = fetch.(jobs)
    B = ones(ComplexF64, 2, 3)
    for (F, a) in results, op in OPS
        @test solved(F, op, B) ≈ op(Matrix(a))\B
    end
    @test all(F.symbolic === p.symbolic for (F, _) in results)
    @test allunique(objectid(F.work) for (F, _) in results)
end

@testset "the candidates' scores read the sparse matrix" begin
    # a candidate block filled from the columns of a sparse matrix, with
    # zero, infinite and unknown row scales, and its score, against the
    # same read entry by entry
    for T in (ComplexF64,), m in (1, 3), density in (0.0, 0.3, 1.0)
        rng = MersenneTwister(351)
        A = sprand(rng, T, 3m, 3m, density)
        A[1, 1] = zero(T)
        for offset in (0, m), special in (0.0, Inf, NaN)
            rowmax = ones(3m)
            rowmax[offset + 1] = special
            D = fill(T(91), m, m)
            SB.fillcandidate!(D, SB.SparseBlockEntries(A, offset, m), rowmax, offset + 1)
            @test isequal(D, [iszero(rowmax[offset + r]) ? zero(T) :
                T(A[offset + r, m + c]/rowmax[offset + r]) for r in 1:m, c in 1:m])
        end
        rowmax = [maximum(SB.component, Array(A[r, :]); init = 0.0) for r in 1:3m]
        input = SB.partition(3m, m, nothing)
        layout = SB.modeblocks(m, nothing)
        entries = (a, b) -> SB.SparseBlockEntries(A, (a - 1)*m, (b - 1)*m)
        scalar = (a, b) -> ((r, c) -> A[(a - 1)*m + r, (b - 1)*m + c])
        for a in 1:3, b in 1:3, diagonal in (true, false)
            @test isequal(SB.blockquality(entries, a, b, input, layout, rowmax, diagonal, T,
                    Dict{Int,Matrix{T}}()),
                SB.blockquality(scalar, a, b, input, layout, rowmax, diagonal, T,
                    Dict{Int,Matrix{T}}()))
        end
    end
end

# a junction and a coupled pair of inductors under a direct current bias,
# the inductors' coupling making a node block whose diagonal is singular,
# which the matching moves
function coupledinductordata(h; scale = 1.0)
    c = JC.Circuit([(:p, 1, 0, JC.Port(1; Z0 = :R)), (:l1, 1, 0, JC.Inductor(:L)),
        (:k, :l1, :l2, JC.MutualInductor(:K)), (:c, 1, 2, JC.Capacitor(:C)),
        (:l2, 2, 3, JC.Inductor(:L)), (:j3, 3, 0, JC.JosephsonJunction(:Lj)),
        (:j2, 2, 0, JC.JosephsonJunction(:Lj)), (:cj, 2, 0, JC.Capacitor(:Cj))])
    defs = Dict(:R => 50.0, :L => scale*10e-12, :K => 0.9, :C => 200e-15,
        :Lj => scale*2000e-12, :Cj => 900e-15)
    src = [(mode = (0,), port = 1, current = 50e-5)]
    h > 0 && push!(src, (mode = (1,), port = 1, current = 1e-10))
    JC.hbnlsolve((2pi*5e9,), (h,), src, c, defs; dc = true, debugJacobian = true,
        keyedarrays = false)
end
coupledinductorpreconditioner(d, spec, T) = JC.ModeCouplingPreconditioner(d.sys,
    d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq,
    d.modelayout; spec, precision = T, Amatrixmodes = d.Amatrixmodes)
backwarderror(J, X, B) = maximum(abs.(J*X - B)./(abs.(J)*abs.(X) + abs.(B)))

@testset "matched preconditioner blocks across rebindings and Newton points" begin
    # the preconditioner's blocks assembled directly, and its matching,
    # against the sparse real Jacobian of a KLU preconditioner, without and
    # with a tone, in either precision and with every solve checked: the
    # analysis of the first point kept across rebound component values and
    # new points, no recovery, no sparse matrix built, each solve within the
    # componentwise backward error of the check where every solve is
    # checked, and otherwise unchecked and within a normwise residual,
    # although the matching moves rows; the original blocks the
    # matching scores share the factors' storage where their layout is the
    # factors'
    for (h, T, check) in ((0, Float64, false), (2, Float32, true), (2, Float64, false))
        d = coupledinductordata(h)
        pc = coupledinductorpreconditioner(d,
            JC.FullJacobian(JC.StructuredFactorization(; check)), T)
        reference = coupledinductorpreconditioner(d, JC.FullJacobian(JC.KLUFactorization()), T)
        plan = nothing
        for scale in (1.0, 1.2)
            rebound = coupledinductordata(h; scale)
            JC.rebind!(pc, rebound.sys)
            JC.rebind!(reference, rebound.sys)
            for amplitude in (0.0, 0.08)
                x = amplitude*randn(MersenneTwister(87), length(d.xr))
                JC.updatepreconditioner!(reference, x)
                J = copy(reference.P)
                JC.updatepreconditioner!(pc, x)
                F = pc.cache.factorization
                isnothing(plan) && (plan = F.symbolic)
                @test F.symbolic === plan && isnothing(F.fallback) && F.checkall == check
                @test isnothing(F.source.matrix)
                @test SB.originalmatrix(F) ≈ J rtol = 16eps(T) atol = 16eps(T)*maximum(abs, J)
                B = randn(MersenneTwister(91), T, length(x), 3)
                for op in OPS
                    X = solved(F, op, B)
                    if check
                        @test backwarderror(op(J), X, B) <= 1024eps(T)
                    else
                        @test norm(op(J)*X - B, Inf) <=
                            1e3*eps(T)*(opnorm(op(J), Inf)*norm(X, Inf) + norm(B, Inf))
                    end
                end
                # a preconditioner's solves are checked only with `check`,
                # whatever the matching moved
                @test (F.refinement.checked > 0) == check
            end
        end
        @test plan.rowperm != plan.perm
        @test pc.factorization.modewidths == [r ? 1 : 2 for r in d.modelayout.isreal]
        S = pc.P
        W = SB.assembleinputs!(S, JC.cosphimatrix(pc.sys))
        F = SB.inputworkspace(S)
        if plan.m != 1
            for (k, b) in enumerate(plan.input)
                slot = Int(b.slot)
                @test (F.blocks[slot] === W.blocks[k]) == (b.diagonal == plan.diagonal[slot])
            end
        end
        @test allunique(objectid.(F.blocks))
    end
end

@testset "a single precision preconditioner's escalation" begin
    # the block diagonal in single precision escalated to the full coupling
    # in single precision, then refused at a budget of zero and escalated to
    # double precision, each against the residual of its own matrix; a
    # candidate is sized in the precision it would be built in
    d = coupledinductordata(2)
    x = 0.08*randn(MersenneTwister(87), length(d.xr))
    b = randn(MersenneTwister(184), length(x))
    relres(A, y, b) = norm(A*y - b, Inf)/(opnorm(A, Inf)*norm(y, Inf) + norm(b, Inf))
    f = JC.StructuredFactorization(precision = Float32, check = true)
    pc = coupledinductorpreconditioner(d, JC.BlockDiagonal(f), Float64)
    JC.updatepreconditioner!(pc, x)
    @test JC.escalatepreconditioner!(pc) && JC.isfullcoupling(pc)
    @test JC.factorprecision(pc) === Float32
    JC.updatepreconditioner!(pc, x)
    y = similar(b)
    JC.applypreconditioner!(y, pc, b)
    A = SB.originalmatrix(pc.cache.factorization)
    @test eltype(A) === Float32 && relres(A, y, b) < 100eps(Float32)
    promoted = JC.withprecision(pc.factorization, Float64)
    full = JC.FullJacobian(promoted)
    @test first(JC.couplingsize(pc.plan, full, pc.sys, promoted)) ==
        first(JC.couplingsize(JC.withprecision(pc.plan, Float64), full, pc.sys, promoted))
    saved = (pc.P, pc.plan, pc.cache.factorization)
    pc.budget = 0
    @test !JC.escalatepreconditioner!(pc)
    @test (pc.P, pc.plan, pc.cache.factorization) === saved
    pc.budget = nothing
    @test JC.escalatepreconditioner!(pc)
    JC.updatepreconditioner!(pc, x)
    JC.applypreconditioner!(y, pc, b)
    A = SB.originalmatrix(pc.cache.factorization)
    @test pc.factorization.precision === Float64 && eltype(A) === Float64
    @test pc.cache.factorization.checkall
    @test !JC.escalatepreconditioner!(pc)
    @test relres(A, y, b) < 100eps()
end

# A line of `n` cells of coupled pairs at the coupling `k`, as the blocks
# of a plan in its order: the node block of each cell and the current
# blocks of its pair, between the node and the next, with the inductance
# matrix of the pair
function coupledline(n, k)
    L = Dict{Tuple{Int,Int},Float64}()
    l1, l2 = 0.6, 0.31
    for i in 1:n
        v, a, b = 3i - 2, 3i - 1, 3i
        L[(v, v)] = 0.4
        for c in (a, b)
            L[(v, c)] = L[(c, v)] = 1.0
            i < n && (L[(v + 3, c)] = L[(c, v + 3)] = -1.0)
        end
        L[(a, a)], L[(b, b)] = -l1, -l2
        L[(a, b)] = L[(b, a)] = -k*sqrt(l1*l2)
    end
    return (a, b) -> get(L, (a, b), 0.0), Dict(c => true for c in keys(L))
end
# the pivots of a group by the elimination of its dense matrix, which
# updates each entry the group stores as its sparse elimination does
function densepivots(entry, members, original)
    M = [haskey(original, (a, b)) ? complex(float(entry(a, b))) : 0.0im
        for a in members, b in members]
    R = abs.(M)
    rounding = length(members)*eps(real(eltype(M)))
    pivots = Dict{Int,Float64}()
    failed = false
    for k in eachindex(members)
        d, scale = M[k, k], abs(entry(members[k], members[k]))
        singular = !(isfinite(d) && scale > 0) || abs(d) <= rounding*R[k, k]
        ratio = failed || singular ? 0.0 : Float64(abs(d)/scale)
        pivots[members[k]] = isfinite(ratio) ? ratio : 0.0
        failed |= iszero(pivots[members[k]])
        failed && continue
        for j in k + 1:length(members), i in k + 1:length(members)
            M[i, j] -= M[i, k]*M[k, j]/d
            R[i, j] += R[i, k]*R[k, j]/abs(d)
        end
    end
    return pivots
end
pivotbytes(entry, members, original) = @allocated SB.groupedpivots(entry, members, original)

@testset "the pivots of a coupled group cost what their elimination fills" begin
    # the pivots of a line of coupled pairs, short of perfect coupling and
    # at it, in the plan's order and shuffled, which fills more, are the
    # dense elimination's to the bit
    for k in (1 - 1e-9, 1.0), shuffled in (false, true)
        entry, original = coupledline(6, k)
        members = shuffled ? shuffle(MersenneTwister(5), 1:18) : collect(1:18)
        @test SB.groupedpivots(entry, members, original) ==
            densepivots(entry, members, original)
    end
    # an infinite entry of the first pair's current to the next node: that
    # node's pivot is not finite, so it and every pivot after it are zero
    entry, original = coupledline(4, 1 - 1e-9)
    infinite(a, b) = (a, b) == (2, 4) ? Inf : entry(a, b)
    pivots = SB.groupedpivots(infinite, 1:12, original)
    reference = densepivots(entry, 1:12, original)
    @test all(c -> pivots[c] == reference[c] > 0, 1:3) && all(c -> iszero(pivots[c]), 4:12)
    # finite entries whose fill (2, 3) overflows: the elimination never
    # multiplies it by the zero entry (3, 2), as the dense one does, and
    # every pivot is the exact 1
    v = 1e200
    M = [1.0 0 v; v 1 0; 0 0 1]
    pivots = SB.groupedpivots((a, b) -> M[a, b], 1:3,
        Dict((a, b) => true for a in 1:3, b in 1:3 if !iszero(M[a, b])))
    @test [pivots[c] for c in 1:3] == [1.0, 1.0, 1.0]
    # the elimination of the line in the plan's order allocates in
    # proportion to its length, where the dense matrix grows as its square
    bytes = map((40, 160)) do n
        entry, original = coupledline(n, 1 - 1e-9)
        pivotbytes(entry, 1:3n, original)
        pivotbytes(entry, 1:3n, original)
    end
    @test bytes[2] < 8*bytes[1]
end
