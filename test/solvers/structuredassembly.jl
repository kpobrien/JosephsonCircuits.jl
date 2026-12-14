using Test, LinearAlgebra, SparseArrays, Random
using JosephsonCircuits
import JosephsonCircuits as JC
isdefined(Main, :testchaincircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))
isdefined(Main, :sparse_complex_to_real) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))
const SB = JC.StructuredLU
BLAS.set_num_threads(1)
@testset "direct structured assembly" begin
    c, defs = testchaincircuit()
    wp = (2pi*7.12e9, 2pi*6.4e9)
    sources = [(mode = (1, 0), port = 1, current = 2e-7),
        (mode = (0, 1), port = 1, current = 1.5e-7)]
    d = JC.hbnlsolve(wp, (2, 2), sources, c, defs; method = JC.Newton(), debugJacobian = true)
    function mk(spec, T)
        JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased, d.Amatrixconjindices,
            d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout; spec, precision = T,
            Amatrixmodes = d.Amatrixmodes)
    end
    for T in (Float32,), kind in (:full, :diagonal, :band, :dense)
        f = JC.StructuredLU.structuredfactorization(; dense = kind == :dense)
        spec = kind in (:full, :dense) ? JC.FullJacobian(f) : kind == :diagonal ? JC.BlockDiagonal(f) :
            JC.CouplingMask(map(o -> all(<=(1), abs.(o)), d.Amatrixmodes), f)
        pc = mk(spec, T)
        reference = mk(JC.setfactorization(spec, JC.KLUFactorization()), T)
        @test pc.P isa SB.DirectSource
        for q in (0., .03, .09, 0.)
            x = q*randn(MersenneTwister(182), length(d.xr))
            JC.updatepreconditioner!(reference, x)
            J = copy(reference.P)
            JC.updatepreconditioner!(pc, x)
            if kind == :diagonal && iszero(q)
                ctx = SB.piececontext(pc.P)
                @test ctx.compact
                @test length(ctx.sel1) <= 2pc.P.plan.m
                @test length(first(SB.piecework(pc.P,ctx))) == length(ctx.sel1)
            end
            F = pc.cache.factorization
            @test F.source.matrix === nothing
            @test SB.originalmatrix(F) ≈ J rtol=16eps(T) atol=16eps(T)*maximum(abs, J)
            B = randn(MersenneTwister(183), T, length(x), 3)
            X = similar(B)
            for op in (identity, transpose, adjoint)
                JC.myldiv!(X, op(F), B)
                @test norm(op(J)*X - B,
                    Inf)/(opnorm(op(J), Inf)*norm(X, Inf) + norm(B, Inf)) < 100eps(T)
            end
            @test SB.storagebound(pc.P, d.sys) >= Base.summarysize(F)
        end
    end
    # the bound from the patterns alone, before any block is assembled,
    # holds the input blocks the assembly allocates and stays below what
    # the assembled candidate is sized at, so a candidate which fits is
    # chosen as before and one whose inputs exceed the budget is refused
    # without assembling them (the reproduction of review A, finding 7)
    plan = JC.PreconditionerPlan{typeof(d.Amatrixmodes),Nothing}(
        d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
        d.Nbranches, d.Nfreq, d.modelayout, d.Amatrixmodes, nothing, d.paired)
    JC.setpoint!(d.sys, d.xr)
    f = JC.factorizationlayout(JC.StructuredFactorization(precision = Float32),
        d.modelayout)
    bound = SB.inputstoragebound(plan, JC.FullJacobian(f), d.sys, f)
    bytes, prepared = JC.sizedcoupling(plan, JC.FullJacobian(f), d.sys, f;
        budget = typemax(Int))
    inputs = first(prepared).inputs
    @test sum(sizeof, inputs.blocks; init = 0) + sizeof(inputs.scalars) < bound <= bytes
    @test JC.sizedcoupling(plan, JC.FullJacobian(f), d.sys, f;
        budget = bound - 1) == (bound, nothing)
    # A deferred refresh must retain the coefficients of the factorized point.
    pc = mk(JC.FullJacobian(JC.StructuredFactorization()), Float64)
    x = .03randn(MersenneTwister(7), length(d.xr))
    JC.updatepreconditioner!(pc, x)
    F = pc.cache.factorization
    @test F.source.matrix === nothing
    d.fjreal(nothing, d.Jr, x)
    J = copy(d.Jr)
    d.fjreal(nothing, d.Jr, 2x)
    @test SB.originalmatrix(F) ≈ J
    # Building the preconditioner reads no phase: those of a fresh system
    # are not set (here not finite), and the first refresh sets them.
    d.sys.phitd .= Inf
    d.sys.coscurrent[] = false
    d.sys.cosfdcurrent[] = false
    pc = mk(JC.FullJacobian(JC.StructuredFactorization()), Float64)
    JC.updatepreconditioner!(pc, x)
    d.fjreal(nothing, d.Jr, x)
    @test SB.originalmatrix(pc.cache.factorization) ≈ d.Jr
end
@testset "structured residual blocks" begin
    c, defs = testchaincircuit()
    sources = [(mode = (1, 0), port = 1, current = 2e-7),
        (mode = (0, 1), port = 1, current = 1.5e-7)]
    d = JC.hbnlsolve((2pi*7.12e9, 2pi*6.4e9), (2, 2), sources, c, defs;
        method = JC.Newton(), debugJacobian = true)
    rng = MersenneTwister(458)
    for T in (Float32,), spec in (
            JC.FullJacobian(JC.StructuredLU.structuredfactorization(check = true)),
            JC.BlockDiagonal(JC.StructuredLU.structuredfactorization(check = true)))
        pc = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased,
            d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout;
            spec, precision = T, Amatrixmodes = d.Amatrixmodes)
        x = .02randn(rng, length(d.xr))
        B = randn(rng, length(x), 3)
        X = similar(B)
        prior = nothing
        for point in (x, 2x)
            JC.updatepreconditioner!(pc, point)
            F = pc.cache.factorization
            for op in (identity, transpose, adjoint)
                JC.myldiv!(X, op(F), B)
                @test isnothing(F.source.matrix)
                @test F.check.Am isa SB.InputBlocks
                @test all(b -> all(a -> a !== b, F.blocks), F.check.Am.blocks)
                isnothing(prior) || @test F.check.Am === prior
                prior = F.check.Am
            end
            # The independent CSC traversal uses the same original coefficients.
            A = SB.originalmatrix(F)
            for transposed in (false, true)
                candidate = randn(rng, size(X)...)
                work = JC.checkplanes(Float64, size(B, 2), size(B, 1))
                expected = JC.componentwisebackward!(work, A, nothing, candidate, B, transposed)
                actual = SB.solutionerror!(F, candidate, B, transposed)
                @test actual≈expected rtol=1e-13
                @test JC.planeresidual!(similar(B), F.check.planes)≈
                    JC.planeresidual!(similar(B), work) rtol=1e-13 atol=1e-13
            end
            F.source.matrix = nothing
            for op in (identity, transpose, adjoint)
                JC.myldiv!(X, op(F), B)
                # Factor the reference in Float64 as well as storing its answer there.
                @test X≈op(Matrix{Float64}(A))\B rtol=1e-10 atol=1e-12
                work = JC.checkplanes(Float64, size(B, 2), size(B, 1))
                err = JC.componentwisebackward!(work, A, nothing, X, B, op !== identity)
                @test err <= JC.LINEARACCEPTEPS*eps(Float64)
            end
        end
        F = pc.cache.factorization
        SB.recover!(F)
        @test !isnothing(F.source.matrix)
        JC.myldiv!(X, F, B)
        @test X≈Matrix{Float64}(F.source.matrix)\B rtol=1e-10 atol=1e-12
    end
end

@testset "scalar direct residual blocks" begin
    c = JC.Circuit([(:p, 1, 0, JC.Port(1)), (:j, 1, 0, JC.JosephsonJunction(1e-9))])
    d = JC.hbnlsolve((2pi*7e9,), (0,), [(mode = (0,), port = 1, current = 1e-8)], c;
        dc = true, method = JC.Newton(), debugJacobian = true, keyedarrays = false)
    @test JC.noderows(d.modelayout) == 1
    for T in (Float32, Float64)
        pc = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased,
            d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout;
            spec = JC.FullJacobian(JC.StructuredLU.structuredfactorization(check = true)),
            precision = T, Amatrixmodes = d.Amatrixmodes)
        JC.updatepreconditioner!(pc, zeros(length(d.xr)))
        F = pc.cache.factorization
        B = ones(length(d.xr), 2)
        X = similar(B)
        JC.myldiv!(X, F, B)
        @test isnothing(F.source.matrix)
        @test isempty(F.check.Am.blocks)
        @test !isempty(F.check.Am.scalars)
        @test X≈Matrix{Float64}(SB.originalmatrix(F))\B
    end
end

@testset "shared plan private factors" begin
    A = sparse(ComplexF64[4 1im .2 0; 1 5 0 .3; .1 0 3 1; 0 .4 1 4])
    B = ones(ComplexF64, 4, 4)
    f = JC.StructuredLU.structuredfactorization(2)
    plan = JC.factorizationplan(f, A)
    matrices = [JC.factorizationmatrix(plan, A) for _ in 1:4]
    factors = [JC.factorizationworkspace(plan, M) for M in matrices]
    for k in 1:4
        nonzeros(matrices[k]) .*= k
        JC.refactorize!(f, factors[k], matrices[k])
    end
    @test all(F.symbolic === factors[1].symbolic for F in factors)
    @test all(F.source.mapping === factors[1].source.mapping for F in factors)
    @test matrices[1].rowval === matrices[2].rowval
    @test matrices[1].nzval !== matrices[2].nzval
    for i in 1:4, j in i + 1:4
        @test factors[i].blocks[1] !== factors[j].blocks[1]
    end
    tasks = map(1:4) do k
        Threads.@spawn begin
            F = factors[k]
            X = similar(B)
            for op in (identity, transpose, adjoint)
                JC.myldiv!(X, op(F), B)
                @test X≈op(Matrix(A*k))\B
            end
        end
    end
    foreach(fetch, tasks)
end
@testset "direct source pivot recovery" begin
    c = JC.Circuit([(:p, 2, 0, JC.Port(1; Z0 = 1.)), (:l, 1, 2, JC.Inductor(1.)),
        (:c, 1, 0, JC.Capacitor(1.)), (:j, 2, 0, JC.JosephsonJunction(1.))])
    d = JC.hbnlsolve((1.,), (1,), [(mode = (1,), port = 1, current = 0.)],
        c; debugJacobian = true, keyedarrays = false, method = JC.Newton())
    # a singular pivot of the structured preconditioner in the iteration's
    # precision makes its factors delay the block, which the elimination of
    # the other makes regular; with `check`, its factors recover by KLU
    # themselves
    recovered = 0
    for order in ([1, 2], [2, 1]), T in (Float64,), check in (false, true)
        pc = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased, d.Amatrixconjindices,
            d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq,
            d.modelayout; spec = JC.FullJacobian(JC.StructuredLU.structuredfactorization(; order,
            matching = false, check)), precision = T, Amatrixmodes = d.Amatrixmodes)
        JC.updatepreconditioner!(pc, zeros(length(d.xr)))
        F = pc.cache.factorization
        @test F isa SB.Factors
        b = ones(T, length(d.xr))
        x = similar(b)
        JC.applypreconditioner!(x, pc, b)
        A = Matrix(SB.originalmatrix(F))
        @test pc.perturbations == 0
        recovered += F.refinement.recovered
        @test x≈A\b rtol=100eps(T)
    end
    @test recovered >= 1
end

@testset "a single precision pivot's recovery in double precision" begin
    # two nearly resonant shunts joined by a junction and driven
    # differentially: rounded to single precision, the Jacobian has rank two
    # of four, so the default's single precision structured factors meet a
    # singular pivot, and are factorized again in double precision, from a
    # matrix assembled in it (the reproduction of review A, finding 13);
    # against KLU requested in double precision
    w = (2pi*5e9,)
    L = 1e-9
    C = (1 - 1e-9)/(w[1]^2*L)
    c = JC.Circuit([(:port, 1, 2, JC.Port(1; termination = nothing)),
        (:link, 1, 2, JC.JosephsonJunction(L)),
        (:l1, 1, 0, JC.Inductor(L)), (:l2, 2, 0, JC.Inductor(L)),
        (:c1, 1, 0, JC.Capacitor(C)), (:c2, 2, 0, JC.Capacitor(C))])
    src = [(mode = (1,), port = 1, current = 1e-9)]
    sol = JC.hbnlsolve(w, (1,), src, c; keyedarrays = false)
    ref = JC.hbnlsolve(w, (1,), src, c; keyedarrays = false,
        method = JC.NewtonKrylov(preconditioner = JC.FullJacobian(JC.KLUFactorization())))
    @test sol.solverinfo.converged && ref.solverinfo.converged
    @test sol.solverinfo.stages[end].promoted
    @test sol.solverinfo.stages[end].perturbedpivots == 0
    @test only(diff(sol.nodeflux)) ≈ only(diff(ref.nodeflux)) rtol = 1e-12
    # the pair hung off a two by two junction mesh under two pumps: its
    # single precision block, delayed, keeps a pivot within a few roundings
    # of zero, below the delayed blocks' threshold, and is promoted
    Lm = 2.067833848e-15/(2pi*3.4e-6)
    wm = (2pi*7.12e9, 2pi*6.4e9)
    Cm = (1 - 1e-9)/((2wm[1] - wm[2])^2*L)
    mesh = JC.Circuit([(:p1, 1, 0, JC.Port(1; Z0 = 50.0)), (:p2, 4, 0, JC.Port(2; Z0 = 50.0)),
        [(Symbol(:cg, k), k, 0, JC.Capacitor(45e-15)) for k in 1:4]...,
        [(Symbol(:j, a, b), a, b, JC.JosephsonJunction(Lm)) for (a, b) in
            ((1, 2), (3, 4), (1, 3), (2, 4))]...,
        (:cc, 1, 5, JC.Capacitor(1e-15)), (:l1, 5, 0, JC.Inductor(L)),
        (:c1, 5, 0, JC.Capacitor(Cm - 1e-15)), (:l2, 6, 0, JC.Inductor(L)),
        (:c2, 6, 0, JC.Capacitor(Cm)), (:link, 5, 6, JC.JosephsonJunction(L))])
    solvemesh(; k...) = JC.hbnlsolve(wm, (8, 4), [(mode = (1, 0), port = 1, current = 1.1e-6),
        (mode = (0, 1), port = 1, current = 1.1e-6)], mesh; dc = true, odd = true,
        even = true, keyedarrays = false, k...)
    sm = solvemesh()
    @test sm.solverinfo.converged && sm.solverinfo.stages[end].promoted
    @test sm.nodeflux ≈ solvemesh(method = JC.Newton()).nodeflux rtol = 1e-12
    # a pivot which vanishes at a later Newton point, past the matching of
    # the first: its block is delayed there, in single precision
    squids, ssrc, ws = testsquidpaircircuit()
    solvesquids(; k...) = JC.hbnlsolve((ws,), (4,), ssrc, squids; dc = true, odd = true,
        even = true, keyedarrays = false, rtol = 1e-13, k...)
    sq = solvesquids()
    sqref = solvesquids(method = JC.NewtonKrylov(preconditioner = JC.FullJacobian(JC.KLUFactorization())))
    @test sq.solverinfo.converged && !sq.solverinfo.stages[end].promoted
    @test sq.solverinfo.stages[end].perturbedpivots == 0
    @test sq.nodeflux ≈ sqref.nodeflux rtol = 1e-12
    # a memory budget which refuses the double precision factors ends the
    # solve with its reason, rather than perturbing the single precision
    # ones, which carry no correct digit along the direction which vanished
    JC.hostfreememory[] = 1
    refused = try
        @test_logs (:warn,) match_mode = :any JC.hbnlsolve(w, (1,), src, c;
            keyedarrays = false)
    finally
        JC.hostfreememory[] = 0
    end
    @test !refused.solverinfo.converged
    @test refused.solverinfo.stages[end].reason === :memory
end

@testset "a structural singular pivot is delayed in double precision" begin
    # a flux pumped SQUID whose loop inductor couples to the flux line: the
    # promoted current of the coupled inductor leaves a node block with a
    # zero diagonal at a mode frequency, in every precision, which the
    # matching at the analysis removes; without it the double precision
    # structured factors delay that block, and factors which perturb their
    # pivots perturb it, which the Krylov iteration makes up, against KLU
    Lj = 2.067833848e-15/(2pi*3.17e-6)
    c = JC.Circuit([(:p1, 1, 0, JC.Port(1; Z0 = 50.0)),
        (:cc, 1, 2, JC.Capacitor(16e-15)),
        (:tl, 2, 3, JC.TransmissionLine(50.0, 2.6e-3*sqrt(5.54))),
        (:jj1, 3, 0, JC.JosephsonJunction(Lj)), (:cj1, 3, 0, JC.Capacitor(10e-15)),
        (:ll, 3, 4, JC.Inductor(34e-12)),
        (:jj2, 4, 0, JC.JosephsonJunction(Lj)), (:cj2, 4, 0, JC.Capacitor(10e-15)),
        (:ldc, 5, 0, JC.Inductor(0.74e-12)), (:k1, :ll, :ldc, JC.MutualInductor(0.999)),
        (:p2, 5, 0, JC.Port(2; Z0 = 50.0))])
    src = [(mode = (0,), port = 2, current = 140.3e-6),
        (mode = (1,), port = 2, current = 5.0e-6)]
    solve(f) = JC.hbnlsolve((2pi*21.622e9,), (4,), src, c; dc = true, odd = true,
        even = true, keyedarrays = false,
        method = JC.NewtonKrylov(preconditioner = JC.FullJacobian(f)))
    ref = solve(JC.KLUFactorization())
    @test ref.solverinfo.converged
    for perturb in (false, true)
        sol = solve(SB.structuredfactorization(; matching = false, precision = Float64,
            perturb))
        @test sol.solverinfo.converged
        st = sol.solverinfo.stages[end]
        @test !st.promoted && (st.perturbedpivots > 0) == perturb
        @test all(k -> k.role === :accept || k.iterations == 1, st.krylov)
        @test sol.nodeflux ≈ ref.nodeflux rtol = 1e-12
    end
    # an exactly resonant shunt has a zero Jacobian, whose rows are empty:
    # no pivot of them is perturbed, and the solve throws
    resonant = JC.Circuit([(:port, 1, 0, JC.Port(1; termination = nothing)),
        (:cap, 1, 0, JC.Capacitor(1.0)), (:ind, 1, 0, JC.Inductor(1.0))])
    @test_throws SingularException JC.hbnlsolve((1.0,), (1,),
        [(mode = (1,), port = 1, current = 1e-6)], resonant; keyedarrays = false)
end

@testset "a group only coupled inductors tie is paired with their currents" begin
    # with direct current, a nonlinear inductor to a node with only a
    # capacitor to ground, and coupled inductors the only path from it to
    # the port and to a node they alone reach: the node blocks of the
    # nonlinear inductor are singular at zero frequency until the currents
    # are eliminated, whatever the order of the nodes. With a node's row
    # exchanged with that of the current which ties the group, the default
    # and the structured factors in KLU's order and in the nested dissection
    # solve it without a perturbed pivot, against exact Newton on KLU
    c = JC.Circuit([(:c6, 6, 0, JC.Capacitor(8.41e-13)),
        (:l7, 1, 2, JC.Inductor(1.8e-10)), (:l9, 2, 4, JC.Inductor(3.0e-9)),
        (:k11, 2, 6, JC.NonlinearInductor(2.2e-10, JC.PolynomialCPR([1.0, 0.0, -0.1886]))),
        (:m12, :l7, :l9, JC.MutualInductor(0.467)), (:p, 1, 0, JC.Port(1; Z0 = 50.0))])
    src = [(mode = (1, 0), port = 1, current = 1.08e-7),
        (mode = (0, 1), port = 1, current = 1.06e-8)]
    solve(c, method) = JC.hbnlsolve((2pi*2.957e9, 2pi*1.921e9), (6, 3), src, c;
        dc = true, odd = true, even = true, keyedarrays = false, method)
    ref = solve(c, JC.Newton())
    @test ref.solverinfo.converged
    for order in (nothing, :klu, :dissection)
        method = isnothing(order) ? JC.NewtonKrylov() : JC.NewtonKrylov(preconditioner =
            JC.FullJacobian(SB.structuredfactorization(; order, precision = Float32)))
        sol = solve(c, method)
        @test sol.solverinfo.converged
        @test sol.solverinfo.stages[end].perturbedpivots == 0
        @test sol.nodeflux ≈ ref.nodeflux rtol = 1e-9
    end
end

@testset "junctions between tightly coupled inductors keep the factors accurate" begin
    # a flux pumped line whose junctions are in series with inductors tightly
    # coupled to the flux line: each island between two of them is tied by
    # coupled inductors alone, and the single precision factors, which pair
    # it with one of their currents, solve the Newton steps in a Krylov
    # iteration or two each, against exact Newton on KLU
    n, L, Lf = 40, 1e-10, 1e-10
    els = Any[(:p1, 1, 0, JC.Port(1; Z0 = 50.0)), (:p2, 2n + 1, 0, JC.Port(2; Z0 = 50.0)),
        (:p3, 2n + 2, 0, JC.Port(3; Z0 = 50.0)), (:lg, 3n + 2, 0, JC.Inductor(Lf))]
    for i in 1:n
        a, m, b, f = 2i - 1, 2i, 2i + 1, 2n + 1 + i
        push!(els, (Symbol(:c, i), b, 0, JC.Capacitor(40e-15)),
            (Symbol(:j, i), a, m, JC.JosephsonJunction(L)),
            (Symbol(:ls, i), m, b, JC.Inductor(0.1L)),
            (Symbol(:lf, i), f, f + 1, JC.Inductor(Lf)),
            (Symbol(:cf, i), f, 0, JC.Capacitor(40e-15)),
            (Symbol(:k, i), Symbol(:ls, i), Symbol(:lf, i), JC.MutualInductor(0.999)))
    end
    solve(method) = JC.hbnlsolve((2pi*8e9,), (4,), [(mode = (0,), port = 3, current = 1e-6),
        (mode = (1,), port = 3, current = 1e-7)], JC.Circuit(els);
        dc = true, odd = true, even = true, keyedarrays = false, method)
    sol, ref = solve(JC.NewtonKrylov()), solve(JC.Newton())
    @test sol.solverinfo.converged && ref.solverinfo.converged
    @test sum(k.iterations for k in sol.solverinfo.stages[end].krylov) <= 6
    @test sol.nodeflux ≈ ref.nodeflux rtol = 1e-9
end

@testset "a shorted turn leaves the inductor it couples to its leakage" begin
    # an inductor with both ends on one node ties no group to another: its
    # current takes out the part k^2 of the inductance it couples to
    k, L = 0.9, 1e-10
    solve(els) = JC.hbnlsolve((2pi*6e9,), (4,), [(mode = (0,), port = 1, current = 1e-6),
        (mode = (1,), port = 1, current = 1e-6)], JC.Circuit(Any[
            (:p, 1, 0, JC.Port(1; Z0 = 50.0)), (:j, 1, 2, JC.JosephsonJunction(L)),
            (:c, 2, 0, JC.Capacitor(1e-13)), els...]);
        dc = true, odd = true, even = true, keyedarrays = false).nodeflux
    @test solve([(:la, 2, 0, JC.Inductor(L)), (:lx, 2, 2, JC.Inductor(L)),
        (:k, :la, :lx, JC.MutualInductor(k))]) ≈
        solve([(:la, 2, 0, JC.Inductor(L*(1 - k^2)))]) rtol = 1e-10
end

@testset "inductors inside a floating line are paired with no node" begin
    # a flux pumped line of SQUIDs, which floats at zero frequency, with the
    # inductor of each loop tightly coupled to the flux line: both ends of
    # those inductors are in the line, which they tie to nothing, and the
    # single precision factors take one Arnoldi step and reach the fluxes
    # of Newton's method, in the wells a strong bias sets
    n, L, Lp = 10, 173e-12, 190e-12
    els = Any[(:p1, 1, 0, JC.Port(1; Z0 = 50.0)), (:p2, 3n + 1, 0, JC.Port(2; Z0 = 50.0)),
        (:p3, 2, 0, JC.Port(3; Z0 = 50.0)), (:lg, 3n + 2, 0, JC.Inductor(20e-9))]
    for i in 1:n
        a, b, c, f = 3i - 2, 3i, 3i + 1, 3i - 1
        push!(els, (Symbol(:c, i), a, 0, JC.Capacitor(69e-15)),
            (Symbol(:ja, i), a, c, JC.JosephsonJunction(L)),
            (Symbol(:ls, i), a, b, JC.Inductor(7e-14)),
            (Symbol(:jb, i), b, c, JC.JosephsonJunction(L)),
            (Symbol(:lp, i), f, f + 3, JC.Inductor(Lp)),
            (Symbol(:cp, i), f, 0, JC.Capacitor(76e-15)),
            (Symbol(:k, i), Symbol(:ls, i), Symbol(:lp, i), JC.MutualInductor(0.999)))
    end
    bias = 2.067833848e-15/3/(0.999*sqrt(7e-14*Lp))
    solve(method) = JC.hbnlsolve((2pi*20e9,), (4,), [(mode = (0,), port = 3, current = bias),
        (mode = (1,), port = 3, current = 0.02bias)], JC.Circuit(els);
        dc = true, odd = true, even = true, keyedarrays = false, method)
    sol, ref = solve(JC.NewtonKrylov()), solve(JC.Newton())
    @test sol.solverinfo.converged && ref.solverinfo.converged
    @test first(sol.solverinfo.stages[end].krylov).iterations == 1
    @test sol.nodeflux ≈ ref.nodeflux rtol = 1e-9
end

@testset "a failed pivot block is delayed to the end of the order" begin
    # perfectly coupled inductors, the only path of a node's direct current
    # to the port: without a matching of the rows, the elimination of the
    # node before their currents meets a zero pivot. The factors delay the
    # node and converge without a promotion or a perturbed pivot, at k = 1
    # and short of it, as the default does with the node paired with a
    # current, against exact Newton on KLU
    for k in (1.0, 1 - 1e-12)
        c = JC.Circuit([(:c6, 6, 0, JC.Capacitor(8.41e-13)),
            (:l7, 1, 2, JC.Inductor(1.8e-10)), (:l9, 2, 4, JC.Inductor(3.0e-9)),
            (:k11, 2, 6, JC.NonlinearInductor(2.2e-10, JC.PolynomialCPR([1.0, 0.0, -0.1886]))),
            (:m12, :l7, :l9, JC.MutualInductor(k)), (:p, 1, 0, JC.Port(1; Z0 = 50.0))])
        solve(method) = JC.hbnlsolve((2pi*2.957e9,), (4,),
            [(mode = (1,), port = 1, current = 1.08e-7)], c; dc = true, odd = true,
            even = true, keyedarrays = false, method)
        ref = solve(JC.Newton())
        @test ref.solverinfo.converged
        for matching in (false, true)
            sol = solve(JC.NewtonKrylov(preconditioner = JC.FullJacobian(
                SB.structuredfactorization(; matching, precision = Float32))))
            @test sol.solverinfo.converged
            st = sol.solverinfo.stages[end]
            @test !st.promoted && st.perturbedpivots == 0
            @test !matching || all(k -> k.role === :accept || k.iterations == 1, st.krylov)
            @test sol.nodeflux ≈ ref.nodeflux rtol = 1e-8
        end
    end
end

@testset "a delay is held to the budget the factors were admitted in" begin
    # four nodes whose direct current only perfectly coupled inductors tie
    # to the port: their blocks fail and are delayed behind the port's
    # node, which they join, more fill than the order without the delays,
    # in factors which pair no node with a current.
    # Unbounded, the delayed factors solve the matrix; admitted at the
    # bound of the plan without the delays, the delay is refused and the
    # failure left to the recovery, with the analysis kept
    nl = JC.NonlinearInductor(2.2e-10, JC.PolynomialCPR([1.0, 0.0, -0.1886]))
    els = Any[(:p, 1, 0, JC.Port(1; Z0 = 50.0))]
    for i in 1:4
        push!(els, (Symbol(:cg, i), Symbol(:c, i), 0, JC.Capacitor(8.41e-13)),
            (Symbol(:la, i), 1, Symbol(:a, i), JC.Inductor(1.8e-10)),
            (Symbol(:lb, i), Symbol(:a, i), Symbol(:b, i), JC.Inductor(3.0e-9)),
            (Symbol(:k, i), Symbol(:a, i), Symbol(:c, i), nl),
            (Symbol(:m, i), Symbol(:la, i), Symbol(:lb, i), JC.MutualInductor(1.0)))
    end
    d = JC.hbnlsolve((1.858e10,), (4,), [(mode = (1,), port = 1, current = 2.7e-8)],
        JC.Circuit(els); dc = true, odd = true, even = true, keyedarrays = false,
        method = JC.Newton(), debugJacobian = true)
    plan = JC.PreconditionerPlan{typeof(d.Amatrixmodes),Nothing}(
        d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
        d.Nbranches, d.Nfreq, d.modelayout, d.Amatrixmodes, nothing, d.paired)
    JC.setpoint!(d.sys, d.xr)
    f = JC.factorizationlayout(JC.StructuredFactorization(precision = Float32),
        d.modelayout; preconditioner = true)
    bytes, prepared = JC.sizedcoupling(plan, JC.FullJacobian(f), d.sys, f;
        budget = typemax(Int))
    S = first(prepared)
    F = JC.factorize(f, JC.BlockJacobian(S, JC.cosphimatrix(d.sys)))
    @test length(S.delayed) == 4 && SB.storagebound(S, d.sys) > bytes
    A = Matrix(SB.originalmatrix(F))
    b = ones(Float32, size(A, 1))
    x = similar(b)
    JC.myldiv!(x, F, b)
    @test norm(A*x - b, Inf) <= 100eps(Float32)*opnorm(A, Inf)*norm(x, Inf)
    bytes, prepared = JC.sizedcoupling(plan, JC.FullJacobian(f), d.sys, f; budget = bytes)
    S = first(prepared)
    analysis = S.symbolic
    @test_throws SingularException JC.factorize(f,
        JC.BlockJacobian(S, JC.cosphimatrix(d.sys)))
    @test isempty(S.delayed) && S.symbolic === analysis
end

@testset "a factorization names its failed pivot blocks and goes on" begin
    # sixteen nodes whose direct current only perfectly coupled inductors tie
    # to the port, none paired with a current: the elimination which a delay follows marks every failed
    # step, skips its updates and goes on, on one worker and on several, and
    # throws for the first at its end; the factorization delays them all in
    # one round, from that elimination
    nl = JC.NonlinearInductor(2.2e-10, JC.PolynomialCPR([1.0, 0.0, -0.1886]))
    els = Any[(:p, 1, 0, JC.Port(1; Z0 = 50.0))]
    for i in 1:16
        push!(els, (Symbol(:cg, i), Symbol(:c, i), 0, JC.Capacitor(8.41e-13)),
            (Symbol(:la, i), 1, Symbol(:a, i), JC.Inductor(1.8e-10)),
            (Symbol(:lb, i), Symbol(:a, i), Symbol(:b, i), JC.Inductor(3.0e-9)),
            (Symbol(:k, i), Symbol(:a, i), Symbol(:c, i), nl),
            (Symbol(:m, i), Symbol(:la, i), Symbol(:lb, i), JC.MutualInductor(1.0)))
    end
    d = JC.hbnlsolve((1.858e10,), (4,), [(mode = (1,), port = 1, current = 2.7e-8)],
        JC.Circuit(els); dc = true, odd = true, even = true, keyedarrays = false,
        method = JC.Newton(), debugJacobian = true)
    plan = JC.PreconditionerPlan{typeof(d.Amatrixmodes),Nothing}(
        d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
        d.Nbranches, d.Nfreq, d.modelayout, d.Amatrixmodes, nothing, d.paired)
    JC.setpoint!(d.sys, d.xr)
    f = JC.factorizationlayout(JC.StructuredFactorization(precision = Float32),
        d.modelayout; preconditioner = true)
    source() = first(last(JC.sizedcoupling(plan, JC.FullJacobian(f), d.sys, f;
        budget = typemax(Int))))
    phimatrix = JC.cosphimatrix(d.sys)
    marked = map((1, max(2, Threads.nthreads()))) do workers
        S = source()
        p = S.plan
        S.symbolic = SB.symbolic(SB.inputoriginal(S), SB.UniformPartition(p.m, p.n÷p.m),
            p.modeblocks, p.m, S.factorization; roworder = S.roworder, workers)
        SB.assembleinputs!(S, phimatrix)
        F = SB.inputworkspace(S; check = false)
        failed = zeros(Bool, length(S.symbolic.steps))
        e = try
            SB.factor!(SB.equilibrate!(F); failed)
            nothing
        catch err
            err
        end
        @test e isa SingularException && e.info == findfirst(failed)
        S.symbolic.nodeorder[findall(failed)]
    end
    @test length(first(marked)) == 16 && sort(first(marked)) == sort(last(marked))
    S = source()
    JC.factorize(f, JC.BlockJacobian(S, phimatrix))
    @test sort(S.delayed) == sort(first(marked))
end

@testset "factors which perturb their pivots escalate to KLU" begin
    # the circuit above at k = 1, under unmatched structured factors which perturb
    # their pivots, as the last recovery from a singular pivot leaves them:
    # they are not exact, and the linear solve they fail escalates them to
    # KLU's factors of the full Jacobian, which converge, against Newton
    c = JC.Circuit([(:c6, 6, 0, JC.Capacitor(8.41e-13)),
        (:l7, 1, 2, JC.Inductor(1.8e-10)), (:l9, 2, 4, JC.Inductor(3.0e-9)),
        (:k11, 2, 6, JC.NonlinearInductor(2.2e-10, JC.PolynomialCPR([1.0, 0.0, -0.1886]))),
        (:m12, :l7, :l9, JC.MutualInductor(1.0)), (:p, 1, 0, JC.Port(1; Z0 = 50.0))])
    solve(method) = JC.hbnlsolve((2pi*2.957e9,), (4,),
        [(mode = (1,), port = 1, current = 1.08e-7)], c; dc = true, odd = true,
        even = true, keyedarrays = false, method)
    ref = solve(JC.Newton())
    sol = solve(JC.NewtonKrylov(preconditioner =
        JC.FullJacobian(SB.structuredfactorization(; matching = false, perturb = true))))
    @test sol.solverinfo.converged
    st = sol.solverinfo.stages[end]
    @test st.perturbedpivots > 0 && any(k -> k.escalated, st.krylov)
    @test sol.nodeflux ≈ ref.nodeflux rtol = 1e-8
end

@testset "the structured Newton's KLU recovery is judged by its error by row" begin
    # an isolated cell joined by a perfectly coupled pair: the KLU recovery
    # of the structured factors solves each step to a few rounding units by
    # row, while rows whose exact solution reads only unexcited modes have a
    # componentwise error near one; the solve converges, against Newton on KLU
    c = JC.Circuit([(:la, 1, 2, JC.Inductor(2.28e-10)), (:lb, 2, 3, JC.Inductor(1.10e-9)),
        (:k, 2, 4, JC.NonlinearInductor(4.34e-10, JC.PolynomialCPR([1.0, 0.0, -0.2527]))),
        (:m, :la, :lb, JC.MutualInductor(1.0)), (:p, 1, 0, JC.Port(1; Z0 = 50.0))])
    solve(method) = JC.hbnlsolve((3.755e10,), (4,), [(mode = (1,), port = 1, current = 1.93e-8)], c;
        dc = true, odd = true, even = true, keyedarrays = false, method)
    ref = solve(JC.Newton())
    sol = solve(JC.Newton(factorization = JC.StructuredFactorization()))
    @test ref.solverinfo.converged && sol.solverinfo.converged
    @test sol.nodeflux ≈ ref.nodeflux rtol = 1e-12
end

@testset "direct assembly with real modes and rebound parameters" begin
    c = JC.Circuit([(:p, 1, 0, JC.Port(1; Z0 = :R)), (:l1, 1, 0, JC.Inductor(:L)),
        (:k, :l1, :l2, JC.MutualInductor(:K)), (:c, 1, 2, JC.Capacitor(:C)),
        (:l2, 2, 3, JC.Inductor(:L)), (:j3, 3, 0, JC.JosephsonJunction(:Lj)),
        (:j2, 2, 0, JC.JosephsonJunction(:Lj)), (:cj, 2, 0, JC.Capacitor(:Cj))])
    defs = (; R = 50., L = 10e-12, K = .9, C = 200e-15, Lj = 2000e-12, Cj = 900e-15)
    wp = (2pi*5e9,)
    src = [(mode = (0,), port = 1, current = 50e-5), (mode = (1,), port = 1, current = 1e-10)]
    function data(defs)
        JC.hbnlsolve(wp, (2,), src, c, Dict(pairs(defs)); dc = true, debugJacobian = true,
            keyedarrays = false)
    end
    d = data(defs)
    d2 = data(merge(defs, (; Lj = 1700e-12, Cj = 1000e-15, C = 210e-15, R = 55.)))
    @test any(d.modelayout.isreal)
    function mk(spec, T)
        JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased, d.Amatrixconjindices,
            d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout; spec, precision = T,
            Amatrixmodes = d.Amatrixmodes)
    end
    x = .05randn(MersenneTwister(87), length(d.xr))
    b = randn(MersenneTwister(88), length(x))
    z = similar(b)
    for T in (Float32,), spec in (JC.FullJacobian(JC.StructuredFactorization()),
            JC.CouplingMask(map(o -> all(<=(1), abs.(o)), d.Amatrixmodes),
                JC.StructuredFactorization()))
        pc = mk(spec, T)
        ref = mk(JC.setfactorization(spec, JC.KLUFactorization()), T)
        JC.updatepreconditioner!(pc, x)
        JC.updatepreconditioner!(ref, x)
        J = copy(ref.P)
        F = pc.cache.factorization
        plan = F.symbolic
        @test SB.originalmatrix(F) ≈ J rtol=16eps(T) atol=16eps(T)*maximum(abs, J)
        JC.rebind!(pc, d2.sys)
        JC.rebind!(ref, d2.sys)
        # Rebinding defers the update: existing factors still represent the old system.
        @test SB.originalmatrix(F) ≈ J rtol=16eps(T) atol=16eps(T)*maximum(abs, J)
        JC.updatepreconditioner!(pc, x)
        JC.updatepreconditioner!(ref, x)
        @test pc.cache.factorization === F
        @test F.symbolic === plan
        @test isnothing(F.source.matrix) == isnothing(F.fallback)
        J2 = copy(ref.P)
        @test norm(J2 - J) > 1e-4norm(J)
        @test SB.originalmatrix(F) ≈ J2 rtol=16eps(T) atol=16eps(T)*maximum(abs, J2)
        JC.applypreconditioner!(z, pc, b)
        # the residual in the original coordinates after rebinding
        @test norm(J2*z - b, Inf) <= 1e3*eps(T)*(opnorm(J2, Inf)*norm(z, Inf) + norm(b, Inf))
    end
end

@testset "recovery ordering for changing direct patterns" begin
    c = JC.Circuit([(:p, 1, 0, JC.Port(1)), (:cc, 1, 2, JC.Capacitor(100e-15)),
        (:jj, 2, 0, JC.JosephsonJunction(1e-9)), (:cj, 2, 0, JC.Capacitor(1e-12))])
    sources = [(mode = (1, 0), port = 1, current = 4e-9),
        (mode = (0, 1), port = 1, current = 3e-9)]
    d = JC.hbnlsolve((2pi*4.7e9, 2pi*4.8e9), (2, 2), sources, c;
        keyedarrays = false, method = JC.Newton(), debugJacobian = true)
    pc = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased,
        d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout;
        spec = JC.FullJacobian(JC.StructuredFactorization()), precision = Float64, Amatrixmodes = d.Amatrixmodes)
    previous = nothing
    pattern = nothing
    changed = 0
    reused = 0
    B = ones(length(d.xr), 2)
    X = similar(B)
    for q in (0., .03, .06, 0.)
        JC.updatepreconditioner!(pc, q*randn(MersenneTwister(73), length(d.xr)))
        F = pc.cache.factorization
        A = SB.originalmatrix(F)
        SB.recover!(F)
        ordering = F.recoverycache.ordering
        if previous !== nothing
            if pattern == (A.colptr, A.rowval)
                @test ordering === previous
                reused += 1
            else
                @test ordering !== previous
                changed += 1
            end
        end
        for op in (identity, transpose, adjoint)
            JC.myldiv!(X, op(F), B)
            @test X≈op(Matrix(A))\B
        end
        previous = ordering
        pattern = (copy(A.colptr), copy(A.rowval))
    end
    @test changed == 2
    @test reused == 1
end

@testset "structured mixed precision cache" begin
    circuit = JC.Circuit([(:p, 1, 0, JC.Port(1)),
        (:cc, 1, 2, JC.Capacitor(100e-15)),
        (:jj, 2, 0, JC.JosephsonJunction(:Lj)),
        (:cj, 2, 0, JC.Capacitor(1e-12))])
    wp = (2pi*4.7e9, 2pi*4.8e9)
    sources = [(mode = (1, 0), port = 1, current = 4e-9),
        (mode = (0, 1), port = 1, current = 3e-9),
        (mode = (0, 0), port = 1, current = 1e-8)]
    options = (; dc = true, even = true, keyedarrays = false, rtol = 1e-12)
    for check in (false,)
        f = JC.StructuredLU.structuredfactorization(precision = Float32, check = check)
        method = JC.NewtonKrylov(preconditioner = JC.FullJacobian(f))
        cache = JC.hbcache(wp, (2, 2), sources, circuit, Dict(:Lj => 1e-9); method,
            options...)
        oldpc, oldfactor = nothing, nothing
        for Lj in (1e-9, 1.1e-9, 0.9e-9)
            result = JC.hbsolve!(cache, (; Lj); warmstart = false)
            reference = JC.hbnlsolve(wp, (2, 2), sources, circuit, Dict(:Lj => Lj);
                method = JC.Newton(), options...)
            @test result.solverinfo.converged && reference.solverinfo.converged
            @test result.nodeflux ≈ reference.nodeflux rtol=1e-8 atol=1e-12
            @test result.dcnodevoltage ≈ reference.dcnodevoltage rtol=1e-8 atol=1e-14
            @test eltype(result.nodeflux) === ComplexF64
            pc = cache.reuse.preconditioner
            F = pc.cache.factorization
            @test JC.iterationprecision(pc.sys) === Float64
            @test JC.factorprecision(pc) === Float32
            @test eltype(pc.P) === Float32
            @test F isa SB.Factors{Float32}
            @test F.checkall == check
            @test 1 in pc.factorization.modewidths
            @test 2 in pc.factorization.modewidths
            @test isnothing(F.source.matrix)
            if !isnothing(oldpc)
                @test pc === oldpc
                @test F === oldfactor
            end
            oldpc, oldfactor = pc, F
        end
        # Precision promotion persists across calls until the cache is reset.
        pc = cache.reuse.preconditioner
        @test JC.escalatepreconditioner!(pc)
        result = JC.hbsolve!(cache, (Lj = 1e-9,); warmstart = false)
        @test result.solverinfo.converged
        @test cache.reuse.preconditioner === pc
        @test pc.cache.factorization isa SB.Factors{Float64}
        @test pc.factorization.check == check
        JC.reset!(cache)
        result = JC.hbsolve!(cache, (Lj = 1e-9,); warmstart = false)
        @test result.solverinfo.converged
        @test cache.reuse.preconditioner.cache.factorization isa SB.Factors{Float32}
        @test_throws ArgumentError JC.hbcache(wp, (2, 2), sources, circuit,
            Dict(:Lj => 1e-9);
            method = JC.Newton(factorization = f), options...)
    end
end

@testset "the structured blocks are the sparse Jacobian's entries" begin
    # the ring of the block factorization's test (test/solvers/modecoupling.jl,
    # "the node blocks are the sparse Jacobian's entries"): every linear term
    # couples nodes, two tones with direct current mix real and complex
    # modes, and a coupled pair of inductors and a junction across the ring
    # make dense blocks beside compact ones. Each stored entry of the
    # stamped original blocks, on three workers, is the sparse real
    # Jacobian's at a random point, to the rounding of its precision on the
    # scale of the entry's row, every entry the blocks do not store is zero
    # in the Jacobian, and the rows' maxima are those of the blocks
    ring = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
        (:j1, 1, 2, JosephsonJunction(:Lj)), (:j2, 2, 3, JosephsonJunction(:Lj)),
        (:j3, 3, 4, JosephsonJunction(:Lj)), (:j4, 4, 1, JosephsonJunction(:Lj)),
        (:j5, 2, 4, JosephsonJunction(:Lj)), (:cc, 1, 3, Capacitor(:Cc)),
        (:r, 2, 5, Resistor(:R)), (:l1, 3, 5, Inductor(:L)),
        (:l2, 5, 0, Inductor(:L)), (:k, :l1, :l2, MutualInductor(0.5)),
        (:c1, 1, 0, Capacitor(:Cg)), (:c2, 2, 0, Capacitor(:Cg)),
        (:c3, 3, 0, Capacitor(:Cg)), (:c4, 4, 0, Capacitor(:Cg)),
        (:c5, 5, 0, Capacitor(:Cg)), (:p2, 4, 0, Port(2; Z0 = 50.0))])
    ringdefs = Dict{Symbol,Complex{Float64}}(:Lj => 100e-12,
        :Cc => 20e-15, :R => 500.0, :L => 300e-12, :Cg => 40e-15)
    sources = [(mode = (1, 0), port = 1, current = 0.3e-6),
        (mode = (0, 1), port = 1, current = 0.3e-6)]
    d = JC.hbnlsolve((2*pi*4.75e9, 2*pi*5.0e9), (2, 1), sources, ring, ringdefs;
        debugJacobian = true, dc = true, odd = true, even = true, keyedarrays = false)
    x = 0.3*randn(Random.MersenneTwister(5), length(d.xr))
    d.fjreal(nothing, d.Jr, x)
    J = Matrix(d.Jr)
    rowscale = vec(maximum(abs, J; dims = 2))
    for T in (Float64, Float32)
        pc = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased,
            d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout;
            spec = JC.FullJacobian(StructuredFactorization(precision = T)),
            Amatrixmodes = d.Amatrixmodes)
        S = pc.P
        JC.setpoint!(d.sys, x)
        SB.snapshot!(S, JC.cosphimatrix(d.sys))
        W = SB.stamp!(SB.inputblocks(S), S, Val(0); workers = 3)
        p = S.plan
        m = p.m
        @test any(st -> !st.block.diagonal, p.stencils) &&
            any(st -> st.block.diagonal, p.stencils)
        M = zeros(T, size(J))
        for (k, st) in enumerate(p.stencils)
            ro = (Int(st.block.row) - 1)*m
            co = (Int(st.block.col) - 1)*m
            SB.inputentries(p.modeblocks, m, st.block.diagonal) do r, c
                M[ro + r, co + c] = W.blocks[k][SB.storedposition(p.modeblocks, r, c, m,
                    st.block.diagonal)]
            end
        end
        @test all(abs.(M .- J) .<= 4*eps(T)*(abs.(J) .+ rowscale))
        @test W.rowmax == vec(maximum(z -> abs(z), M; dims = 2))
    end
end

@testset "the growth recovery's shifted factors solve the shifted Jacobian" begin
    # the double precision structured factors shifted to K(jw + sigma)
    # solve the sparse Jacobian plus sigma (G + 2jwC) + sigma^2 C, and undo
    # the shift at the start of the next solve
    c, defs = testchaincircuit()
    wp = (2pi*7.12e9, 2pi*6.4e9)
    sources = [(mode = (1, 0), port = 1, current = 2e-7),
        (mode = (0, 1), port = 1, current = 1.5e-7)]
    d = JC.hbnlsolve(wp, (2, 2), sources, c, defs; method = JC.Newton(), debugJacobian = true)
    mk(f) = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased, d.Amatrixconjindices,
        d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout; spec = JC.FullJacobian(f),
        Amatrixmodes = d.Amatrixmodes)
    pc = mk(JC.StructuredFactorization(precision = Float64))
    reference = mk(JC.KLUFactorization())
    x = 0.05*randn(MersenneTwister(184), length(d.xr))
    r = randn(MersenneTwister(185), length(x))
    JC.updatepreconditioner!(reference, x)
    JC.updatepreconditioner!(pc, x)
    z0 = similar(r); JC.applypreconditioner!(z0, pc, r)
    σ = JC.RECOVERYSHIFT*wp[1]
    @test JC.shiftfactors!(pc.cache.factorization, σ, d.sys)
    JC.updatepreconditioner!(pc, x)
    z = similar(r); JC.applypreconditioner!(z, pc, r)
    G, C = d.sys.Gnm, d.sys.Cnm
    S = sparse_complex_to_real(SparseMatrixCSC{ComplexF64,Int}(σ*(G + 2im*C*Diagonal(d.sys.wmodesm.diag)) +
        σ^2*C), d.modelayout, d.modelayout)
    @test z ≈ referencesolve(reference.P + S, r) rtol = 1e-9
    @test norm(z - z0)/norm(z0) > 1e-4
    JC.shiftfactors!(pc.cache.factorization, 0.0, d.sys)
    JC.updatepreconditioner!(pc, x)
    JC.applypreconditioner!(z, pc, r)
    @test z ≈ z0 rtol = 1e-12
    # the rule: factors of either precision above the growth bound, once
    # a solve, undone at the next
    @test JC.growthrecovery!(pc; growth = 0.0, shift = σ)
    @test JC.factorshift(pc.cache.factorization) == σ
    JC.resetrecovery!(pc)
    @test iszero(JC.factorshift(pc.cache.factorization))
    p32 = mk(JC.StructuredFactorization(precision = Float32))
    JC.updatepreconditioner!(p32, x)
    F = p32.cache.factorization
    @test !JC.growthrecovery!(p32; growth = F.peak*eps(Float32), shift = σ)
    @test JC.growthrecovery!(p32; growth = 0.0, shift = σ)
    @test JC.factorshift(F) == σ
    @test !JC.growthrecovery!(p32; growth = 0.0, shift = σ)
    JC.resetrecovery!(p32)
    @test iszero(JC.factorshift(F))
    @test JC.growthrecovery!(p32; growth = 0.0, shift = σ)
end
