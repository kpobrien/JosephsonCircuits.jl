using Test, LinearAlgebra, SparseArrays, Random
import JosephsonCircuits as JC
const SB = JC.StructuredLU
isdefined(Main, :structurestatistics) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))
function budgetdata(N, h; scale = 1.)
    parts = Any[]
    for k in 1:N
        a = 3k - 2
        b = 3k - 1
        c = 3k
        l1 = Symbol(:l1_, k)
        l2 = Symbol(:l2_, k)
        append!(parts, [(l1, a, 0, JC.Inductor(scale*10e-12)),
            (l2, b, c, JC.Inductor(scale*10e-12)),
            (Symbol(:k, k), l1, l2, JC.MutualInductor(.9)),
            (Symbol(:c, k), a, b, JC.Capacitor(200e-15)),
            (Symbol(:j2, k), b, 0, JC.JosephsonJunction(scale*2000e-12)),
            (Symbol(:j3, k), c, 0, JC.JosephsonJunction(scale*2000e-12)),
            (Symbol(:cj, k), b, 0, JC.Capacitor(900e-15)),
            (Symbol(:r, k), a, 0, JC.Resistor(50.))])
        k < N && push!(parts, (Symbol(:link, k), a, a + 3, JC.Capacitor(100e-15)))
    end
    push!(parts, (:port, 1, 0, JC.Port(1; Z0 = 50., termination = nothing)))
    circ = JC.Circuit(parts)
    sources = [(mode = (0,), port = 1, current = 50e-5),
        (mode = (1,), port = 1, current = 1e-10)]
    JC.hbnlsolve((2pi*5e9,), (h,), sources, circ; dc = true, returnsystem = true,
        assemblejacobian = false, keyedarrays = false)
end

function budgetpc(d, spec)
    JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm,
        d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout; spec, precision = Float64,
        Amatrixmodes = d.Amatrixmodes)
end
BLAS.set_num_threads(1)
@testset "matched factor budgets" begin
    d = budgetdata(4, 84)
    x = .03randn(MersenneTwister(83), length(d.xr))
    f = JC.StructuredFactorization()
    pc = budgetpc(d, JC.BlockDiagonal(f))
    JC.updatepreconditioner!(pc, x)
    full = budgetpc(d, JC.FullJacobian(f))
    JC.updatepreconditioner!(full, x)
    F = full.cache.factorization
    held = Base.summarysize(F)
    S = JC.FullJacobian(pc.factorization)
    bytes, _, prepared = JC.preparecoupling(pc, S, pc.factorization,
        pc.plan; budget = typemax(Int))
    @test bytes >= held
    candidate = prepared[1]
    @test candidate.symbolic.rowperm != candidate.symbolic.perm
    @test candidate.inputs !== nothing
    @test sum(sizeof, candidate.inputs.blocks; init = 0) < structurestatistics(F).factorbytes
    oldP = pc.P
    oldF = pc.cache.factorization
    for budget in (0, held - 1, bytes - 1)
        pc.budget = budget
        @test !JC.growcoupling!(pc, S)
        @test pc.P === oldP
        @test pc.cache.factorization === oldF
    end
    # Accepted analysis is installed before any numeric factor workspace.
    pc.budget = bytes
    @test JC.growcoupling!(pc, S)
    chosen = pc.P.symbolic
    raw = pc.P.inputs
    @test chosen !== nothing && raw !== nothing
    @test pc.cache.factorization === nothing
    @test pc.factorization.modewidths == [r ? 1 : 2 for r in d.modelayout.isreal]
    JC.updatepreconditioner!(pc, x)
    @test pc.cache.factorization.symbolic === chosen
    @test pc.P.inputs === nothing
    @test bytes >= Base.summarysize(pc.cache.factorization)
    B = randn(MersenneTwister(89), length(x), 3)
    X = similar(B)
    A = SB.originalmatrix(F)
    for op in (identity, transpose, adjoint)
        JC.myldiv!(X, op(pc.cache.factorization), B)
        @test maximum(abs.(op(A)*X - B)./(abs.(op(A))*abs.(X) + abs.(B))) <= 1024eps()
    end
    # A new point or rebound coefficients invalidate pending values, while the
    # accepted schedule and its memory requirement stay fixed across refactors.
    for rebound in (false, true)
        pc.budget = typemax(Int)
        @test JC.growcoupling!(pc, S)
        chosen = pc.P.symbolic
        other = rebound ? budgetdata(4, 84; scale = .7) : d
        rebound && JC.rebind!(pc, other.sys)
        y = .05randn(MersenneTwister(91), length(x))
        JC.updatepreconditioner!(pc, y)
        reference = budgetpc(other, JC.FullJacobian(JC.KLUFactorization()))
        JC.updatepreconditioner!(reference, y)
        @test pc.cache.factorization.symbolic === chosen
        @test pc.P.inputs === nothing
        @test SB.originalmatrix(pc.cache.factorization) ≈ reference.P rtol=16eps() atol=16eps()*maximum(abs, reference.P)
    end
end

@testset "numerical sizing at new values" begin
    d = budgetdata(4, 12)
    x = .03randn(MersenneTwister(83), length(d.xr))
    JC.setpoint!(d.sys, x)
    pc = budgetpc(d, JC.BlockDiagonal(JC.StructuredFactorization()))
    S = JC.FullJacobian(pc.factorization)
    before = first(JC.couplingsize!(pc, S, pc.factorization, pc.plan; budget = typemax(Int)))
    pattern = (copy(d.sys.invLnm.colptr), copy(d.sys.invLnm.rowval))
    # Keep the stored pattern but remove a matching edge numerically. Sizing
    # must still work when the resulting candidate graph has no full matching.
    fill!(nonzeros(d.sys.invLnm), 0)
    after = first(JC.couplingsize!(pc, S, pc.factorization, pc.plan; budget = typemax(Int)))
    @test pattern == (d.sys.invLnm.colptr, d.sys.invLnm.rowval)
    @test before != after
    @test isempty(pc.sizes)

    for matching in (false, true)
        q = budgetpc(d, JC.Clusters(JC.StructuredLU.structuredfactorization(; matching)))
        q.clusterprobe.refusedbytes = typemax(Int)
        q.budget = 0
        JC.setpoint!(q.sys, .07randn(MersenneTwister(93), length(x)))
        @test JC.stalled!(q) == matching
    end
end

@testset "growth uses the coupling set's solver" begin
    d = budgetdata(1, 2)
    x = .03randn(MersenneTwister(87), length(d.xr))
    pc = budgetpc(d, JC.BlockDiagonal(JC.KLUFactorization()))
    JC.updatepreconditioner!(pc, x)
    pc.budget = typemax(Int)
    @test JC.growcoupling!(pc, JC.FullJacobian(JC.StructuredFactorization()))
    @test pc.P isa SB.DirectSource
    @test pc.factorization.modewidths == [r ? 1 : 2 for r in d.modelayout.isreal]
    JC.updatepreconditioner!(pc, x)
    @test pc.cache.factorization isa SB.Factors
    @test JC.growcoupling!(pc, JC.FullJacobian(JC.KLUFactorization()))
    @test pc.P isa SparseMatrixCSC
    @test pc.factorization isa JC.KLUFactorization
end

@testset "structural refusal cache" begin
    d = budgetdata(4, 12)
    JC.setpoint!(d.sys, .03randn(MersenneTwister(83), length(d.xr)))
    pc = budgetpc(d, JC.BlockDiagonal(JC.StructuredLU.structuredfactorization(matching = false)))
    S = JC.FullJacobian()
    bytes = first(JC.couplingsize(pc.plan, S, pc.sys, pc.factorization; budget = typemax(Int)))
    pc.budget = bytes - 1
    @test !JC.growcoupling!(pc, S)
    saved = pc.sizings
    @test first(JC.couplingsize!(pc, S, pc.factorization, pc.plan; budget = 0)) == bytes
    @test pc.sizings == saved
end
