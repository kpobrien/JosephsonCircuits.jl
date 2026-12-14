using JosephsonCircuits
using JosephsonCircuits: BlockDiagonal, Clusters, CouplingMask, FullJacobian
using LinearAlgebra
using SparseArrays
using Random

isdefined(Main, :testchaincircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))
isdefined(Main, :sparse_complex_to_real) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))
using Test

@testset verbose=true "the mode coupling preconditioner" begin

    circuit = Any[]
    push!(circuit,("P1", "1", "0", Port(1; Z0 = :Rleft)))
    push!(circuit,("C1", "1", "2", Capacitor(:Cc)))
    push!(circuit,("Lj1", "2", "0", JosephsonJunction(:Lj)))
    push!(circuit,("C2", "2", "0", Capacitor(:Cj)))
    circuit = Circuit(circuit)
    circuitdefs = Dict{Symbol,Complex{Float64}}(
        :Lj => 1000e-12, :Cc => 100.0e-15, :Cj => 1000e-15, :Rleft => 50.0)
    wp = 2*pi*5e9
    sources = [(mode=(1,),port=1,current=1.0e-6)]

    modeslot(layout) = Int[(Int(layout.inv[j]) - 1) % layout.nmodes + 1
        for j in 1:layout.rdim]
    # the coupling mask which keeps every coupling into the modes `cols`
    columnmask(N, cols) = [m2 in cols || m1 == m2 for m1 in 1:N, m2 in 1:N]
    # `@allocated` has Julia compile the whole top-level expression it is
    # written in, here this testset, so the allocation checks measure
    # inside functions
    applyallocations(z, p, r) =
        @allocated JosephsonCircuits.applypreconditioner!(z, p, r)
    solveallocations(z, f, r) = @allocated JosephsonCircuits.trysolve!(z, f, r)
    # the bytes the factors of a coupling set would take, as the
    # preconditioner sizes them for its escalations
    factorbytes(pc, S, f = pc.factorization) = first(
        JosephsonCircuits.couplingsize!(pc, S, f, pc.plan; budget = typemax(Int)))

    @testset "restrictmodecoupling" begin
        A = [1 -3 5; 3 1 -3; 5 3 1]
        @test JosephsonCircuits.restrictmodecoupling(A,
            columnmask(3, [1])) == [1 0 0; 3 1 0; 5 0 1]
        @test JosephsonCircuits.restrictmodecoupling(A,
            columnmask(3, 1:3)) == A
        @test_throws DimensionMismatch JosephsonCircuits.restrictmodecoupling(
            A, trues(2, 2))
    end

    @testset "the restricted assembly equals the masked full Jacobian" begin
        d = JosephsonCircuits.hbnlsolve((wp,), (8,), sources, circuit,
            circuitdefs; debugJacobian = true)
        Nmodes = d.Nmodes
        layout = d.modelayout
        ms = modeslot(layout)

        for S in (Int[], [1], [1, 3], collect(1:Nmodes))
            keep = columnmask(Nmodes, S)
            P, plan = structurejacobian(d,
                JosephsonCircuits.restrictmodecoupling(
                    d.Amatrixindicesaliased, keep),
                JosephsonCircuits.restrictmodecoupling(
                    d.Amatrixconjindices, keep),
                d.Ljb, d.Lscale, d.Rbnm, Nmodes, d.Nbranches, d.Nfreq,
                d.invLnm, d.Gnm, d.Cnm, layout)

            x = 0.3*randn(length(d.xr))
            d.fjreal(nothing, d.Jr, x)
            JosephsonCircuits.setpoint!(d.sys, x)
            JosephsonCircuits.jacobian!(P, plan, d.sys)

            Jref = copy(d.Jr)
            rows = rowvals(Jref)
            vals = nonzeros(Jref)
            for j in axes(Jref, 2), k in nzrange(Jref, j)
                keep[ms[rows[k]], ms[j]] || (vals[k] = 0.0)
            end
            @test Matrix(P) == Matrix(Jref)
            @test nnz(P) <= nnz(d.Jr)
        end
    end

    @testset "the selections of the coupling sets assemble the masked full Jacobian" begin
        # the mode diagonal held by column, a mask held as a dense matrix
        # and every pair, each read on its retained pairs alone, against
        # the full Jacobian with the other pairs zeroed
        JC = JosephsonCircuits
        d = JC.hbnlsolve((wp,), (64,), sources, circuit, circuitdefs;
            debugJacobian = true)
        Nmodes = d.Nmodes
        layout = d.modelayout
        ms = modeslot(layout)
        x = 0.3*randn(length(d.xr))
        d.fjreal(nothing, d.Jr, x)
        JC.setpoint!(d.sys, x)
        near = CouplingMask([abs(i - j) <= 8 for i in 1:Nmodes, j in 1:Nmodes])
        for (S, storage) in ((BlockDiagonal(), SparseMatrixCSC),
                (near, Matrix{Bool}), (FullJacobian(), JC.AllModePairs))
            keep = JC.couplingmask(S, Nmodes, d.Amatrixmodes)
            @test keep isa storage
            P, plan = structurejacobian(d,
                JC.restrictmodecoupling(d.Amatrixindicesaliased, keep),
                JC.restrictmodecoupling(d.Amatrixconjindices, keep),
                d.Ljb, d.Lscale, d.Rbnm, Nmodes, d.Nbranches, d.Nfreq,
                d.invLnm, d.Gnm, d.Cnm, layout)
            JC.jacobian!(P, plan, d.sys)
            Jref = copy(d.Jr)
            rows = rowvals(Jref)
            vals = nonzeros(Jref)
            for j in axes(Jref, 2), k in nzrange(Jref, j)
                keep[ms[rows[k]], ms[j]] || (vals[k] = 0.0)
            end
            @test Matrix(P) == Matrix(Jref)
        end
    end

    @testset "the index matrices restricted to a selection" begin
        JC = JosephsonCircuits
        # the index matrices restricted to a selection and read entry by
        # entry as an assembly reads them, against the explicit mode list;
        # only an assembly of every pair builds their matrix, once
        f = JC.calcfreqsrdft((7, 4))
        sums = JC.FourierPairMap(f, true)
        differences = JC.FourierPairMap(f, false)
        D = JC.ModeDifferences(f.modes)
        n = size(D, 1)
        ref = JC.hbmatindices(f, collect(D); alias = true)
        for S in (BlockDiagonal(),)
            keep = JC.couplingmask(S, n, D)
            a = JC.restrictmodecoupling(differences, keep)
            b = JC.restrictmodecoupling(sums, keep)
            @test a isa SparseMatrixCSC
            @test JC.activemoderows(n, a, b) ==
                JC.activemoderows(n, Matrix(a), Matrix(b))
            held = JC.backendindices(JC.CPU(), a)
            @test [JC.pairindex(held, i, j) for i in 1:n, j in 1:n] ==
                ifelse.(Matrix(keep), ref, 0)
            @test Matrix(b) == ifelse.(Matrix(keep), hbconjmatind(f, f), 0)
            @test isnothing(differences.dense) && isnothing(sums.dense)
        end
        full = JC.couplingmask(FullJacobian(), n, D)
        a = JC.restrictmodecoupling(differences, full)
        @test a == ref
        @test JC.restrictmodecoupling(differences, full) === a
    end

    @testset "clusters of a circuit with no nonlinear element" begin
        # no junction couples the modes: the clusters measured are the
        # single modes, and the solve is the direct method's
        linear = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0)),
            ("C1", "1", "0", Capacitor(1e-12)), ("L1", "1", "0", Inductor(1e-9))])
        solve(method) = hbnlsolve((wp,), (6,),
            [(mode=(1,),port=1,current=1e-7)], linear; method = method)
        measured = solve(NewtonKrylov(preconditioner = Clusters()))
        @test measured.solverinfo.converged
        @test measured.nodeflux ≈ solve(Newton()).nodeflux
    end

    @testset "block lower triangular structure and escalation" begin
        d = JosephsonCircuits.hbnlsolve((wp,), (8,), sources, circuit,
            circuitdefs; debugJacobian = true)
        Nmodes = d.Nmodes
        pc = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout;
            spec = CouplingMask(columnmask(Nmodes, [1, 2])))
        @test pc.coupling.mask == columnmask(Nmodes, [1, 2])

        JosephsonCircuits.updatepreconditioner!(pc, 0.3*randn(length(d.xr)))
        ms = modeslot(d.modelayout)
        retained = [m in (1, 2) for m in 1:Nmodes]
        rows = rowvals(pc.P)
        vals = nonzeros(pc.P)
        # no stored nonzero couples a shell column into a retained row
        for j in axes(pc.P, 2), k in nzrange(pc.P, j)
            if !retained[ms[j]] && ms[rows[k]] != ms[j]
                @test iszero(vals[k])
            end
        end

        # the block diagonal really is block diagonal
        pc0 = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout)
        @test pc0.coupling isa JosephsonCircuits.BlockDiagonal
        JosephsonCircuits.updatepreconditioner!(pc0, 0.3*randn(length(d.xr)))
        rows0 = rowvals(pc0.P)
        for j in axes(pc0.P, 2), k in nzrange(pc0.P, j)
            @test ms[rows0[k]] == ms[j]
        end
        @test nnz(pc0.P) < nnz(pc.P)

        # escalation goes straight to the full Jacobian, once
        @test JosephsonCircuits.escalatepreconditioner!(pc0)
        @test pc0.coupling isa JosephsonCircuits.FullJacobian
        @test pc0.escalations == 1
        @test !JosephsonCircuits.escalatepreconditioner!(pc0)

        # and the escalated preconditioner is the exact Jacobian
        x = 0.3*randn(length(d.xr))
        JosephsonCircuits.updatepreconditioner!(pc0, x)
        d.fjreal(nothing, d.Jr, x)
        @test Matrix(pc0.P) == Matrix(d.Jr)
        r = randn(length(d.xr))
        z = similar(r)
        JosephsonCircuits.applypreconditioner!(z, pc0, r)
        @test d.Jr*z ≈ r rtol=1e-8
    end

    @testset "hbnlsolve newtonkrylov agrees with newton" begin
        on = JosephsonCircuits.hbnlsolve((wp,), (8,), sources, circuit,
            circuitdefs; method = Newton(), keyedarrays = false)
        @test on.solverinfo.converged
        @test isempty(on.solverinfo.stages[1].krylov)

        for m in (NewtonKrylov(), NewtonKrylov(preconditioner = FullJacobian()),
                NewtonKrylov(preconditioner = CouplingMask(columnmask(on.Nmodes, [1, 3]))))
            ok = JosephsonCircuits.hbnlsolve((wp,), (8,), sources, circuit,
                circuitdefs; method = m, keyedarrays = false)
            @test ok.solverinfo.converged
            @test isapprox(ok.nodeflux, on.nodeflux;
                rtol = 1e-6, atol = 1e-12*maximum(abs, on.nodeflux))
            st = ok.solverinfo.stages[1]
            @test length(st.krylov) >= st.iterations
        end
    end

    @testset "a circuit with a dc mode (real self-conjugate modes)" begin
        # the real representation collapses self-conjugate modes to a single
        # slot, which the layout handling and the restricted assembly must
        # both survive
        dccircuit = Any[]
        push!(dccircuit,("P1", "1", "0", Port(1; Z0 = :Rleft)))
        push!(dccircuit,("L1", "1", "0", Inductor(:Lm)))
        push!(dccircuit,("K1", "L1", "L2", MutualInductor(:K1)))
        push!(dccircuit,("C1", "1", "2", Capacitor(:Cc)))
        push!(dccircuit,("L2", "2", "3", Inductor(:Lm)))
        push!(dccircuit,("Lj3", "3", "0", JosephsonJunction(:Lj)))
        push!(dccircuit,("Lj4", "2", "0", JosephsonJunction(:Lj)))
        push!(dccircuit,("C2", "2", "0", Capacitor(:Cj)))
        dccircuit = Circuit(dccircuit)
        dcdefs = Dict{Symbol,Complex{Float64}}(
            :Lj => 2000e-12, :Lm => 10e-12, :Cc => 200.0e-15,
            :Cj => 900e-15, :Rleft => 50.0, :Rright => 50.0, :K1 => 0.9)
        dcsources = [(mode=(0,),port=1,current=50e-5),
                     (mode=(1,),port=1,current=0.0001e-6)]
        dcw = 2*pi*5e9

        on = JosephsonCircuits.hbnlsolve((dcw,), (2,), dcsources, dccircuit,
            dcdefs; dc = true, method = Newton(), keyedarrays = false)
        @test on.solverinfo.converged

        d = JosephsonCircuits.hbnlsolve((dcw,), (2,), dcsources, dccircuit,
            dcdefs; dc = true, debugJacobian = true)
        @test any(d.modelayout.isreal)
        Nmodes = d.Nmodes
        ms = modeslot(d.modelayout)
        for S in (Int[], [1], collect(1:Nmodes))
            keep = columnmask(Nmodes, S)
            P, plan = structurejacobian(d,
                JosephsonCircuits.restrictmodecoupling(
                    d.Amatrixindicesaliased, keep),
                JosephsonCircuits.restrictmodecoupling(
                    d.Amatrixconjindices, keep),
                d.Ljb, d.Lscale, d.Rbnm, Nmodes, d.Nbranches, d.Nfreq,
                d.invLnm, d.Gnm, d.Cnm, d.modelayout)
            x = 0.3*randn(length(d.xr))
            d.fjreal(nothing, d.Jr, x)
            JosephsonCircuits.setpoint!(d.sys, x)
            JosephsonCircuits.jacobian!(P, plan, d.sys)
            Jref = copy(d.Jr)
            rows = rowvals(Jref)
            vals = nonzeros(Jref)
            for j in axes(Jref, 2), k in nzrange(Jref, j)
                keep[ms[rows[k]], ms[j]] || (vals[k] = 0.0)
            end
            @test Matrix(P) == Matrix(Jref)
        end

        ok = JosephsonCircuits.hbnlsolve((dcw,), (2,), dcsources,
            dccircuit, dcdefs; dc = true, method = NewtonKrylov(),
            keyedarrays = false)
        @test ok.solverinfo.converged
        @test isapprox(ok.nodeflux, on.nodeflux;
            rtol = 1e-6, atol = 1e-9*maximum(abs, on.nodeflux))
    end

    @testset "KrylovSolveInfo diagnostics" begin
        o = JosephsonCircuits.hbnlsolve((wp,), (8,), sources, circuit,
            circuitdefs; method = NewtonKrylov(), keyedarrays = false)
        st = o.solverinfo.stages[1]
        @test st.converged
        @test !isempty(st.krylov)
        @test all(k -> k isa JosephsonCircuits.KrylovSolveInfo, st.krylov)
        # one record per linear solve, at least one per Newton step, the
        # repeats are exactly the retries and rescues, but for the solve
        # the root's verdict was taken from, the last
        @test length(st.krylov) >= st.iterations
        @test issorted([k.iteration for k in st.krylov])
        @test all(k -> k.role in (:step, :retry, :rescue), st.krylov[1:end-1])
        @test st.krylov[end].role in (:step, :accept)
        for i in 2:length(st.krylov)
            if st.krylov[i].iteration == st.krylov[i-1].iteration
                @test st.krylov[i].role != :step
            end
        end
        for k in st.krylov
            @test k.iterations >= 0
            @test k.cycles >= 1
            @test k.reason in (:converged, :breakdown, :stagnation,
                :iterationlimit)
            @test isfinite(k.normF) && k.normF >= 0
            @test 0 < k.forcing <= 1
            @test k.time >= 0
        end
        stepped = filter(k -> isfinite(k.slope), st.krylov)
        @test !isempty(stepped)
        @test all(k -> k.slope < 0, stepped)
        @test all(k -> 0 < k.alpha <= 1, stepped)
        @test issorted([k.time for k in st.krylov])

        on = JosephsonCircuits.hbnlsolve((wp,), (8,), sources, circuit,
            circuitdefs; method = Newton(), keyedarrays = false)
        @test isempty(on.solverinfo.stages[1].krylov)

        str = sprint(show, MIME("text/plain"), st.krylov[1])
        @test occursin("KrylovSolveInfo", str)
        @test occursin("eta=", str)
    end

    # the two tone chain with a direct current mode, debugged once for the
    # three testsets which build preconditioners on it
    circuit2, defs2 = testchaincircuit()
    wpb = 2*pi*4.75e9; wsb = 2*pi*5.0e9
    srcb = [(mode=(1,0), port=1, current=0.3e-6),
            (mode=(0,1), port=1, current=0.1e-6)]
    chain2 = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb, circuit2,
        defs2; debugJacobian = true, dc = true, odd = true, even = true,
        keyedarrays = false)

    @testset "node blocks over the circuit graph" begin
        d = chain2
        Nmodes = d.Nmodes
        n = length(d.xr)
        mk(spec; kw...) = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout;
            spec = spec, Amatrixmodes = d.Amatrixmodes, kw...)
        x = 0.3*randn(Random.default_rng(), n)
        d.fjreal(nothing, d.Jr, x)
        r = randn(Random.default_rng(), n)
        z = similar(r)
        # the structured factors pivot within node blocks only, so their
        # residual is held to the conditioning of the Jacobian, against
        # KLU's solve of the same coupling set
        exact = mk(FullJacobian(JosephsonCircuits.KLUFactorization()))
        JosephsonCircuits.updatepreconditioner!(exact, x)
        zk = similar(r)
        JosephsonCircuits.applypreconditioner!(zk, exact, r)
        residualbound(zz) = 1e3*eps()*norm(d.Jr)*norm(zz)

        # KLU's order of a small chain is a permutation
        adj = [[2], [1, 3], [2, 4], [3, 5], [4]]
        @test sort(JosephsonCircuits.klunodeorder(adj)) == 1:5
        # a mask's clusters
        mask = Matrix{Bool}(I, Nmodes, Nmodes)
        for (a, b) in ((1, 2), (2, 3), (1, 3), (4, 5))
            mask[a, b] = mask[b, a] = true
        end
        @test JosephsonCircuits.modeclusters(mask) == [[1, 2, 3], [4, 5]]

        # the full coupling set is an exact solve of the Jacobian
        sf = StructuredFactorization()
        pb = mk(FullJacobian(factorization = sf))
        JosephsonCircuits.updatepreconditioner!(pb, x)
        JosephsonCircuits.applypreconditioner!(z, pb, r)
        @test norm(d.Jr*z - r) <= residualbound(z)
        @test isapprox(z, zk; rtol = 1e-8)
        @test JosephsonCircuits.isexactpreconditioner(pb)
        # in single precision it is a preconditioner, which leaves a fixed
        # fraction of the right hand side
        p32 = mk(FullJacobian(factorization = StructuredFactorization(;
            precision = Float32)))
        JosephsonCircuits.updatepreconditioner!(p32, x)
        JosephsonCircuits.applypreconditioner!(z, p32, r)
        @test norm(d.Jr*z - r) <= 5e-2*norm(r)

        # a mask made of clusters: the structured solve equals KLU's of the
        # same mask
        pm = mk(CouplingMask(mask))
        JosephsonCircuits.updatepreconditioner!(pm, x)
        zm = similar(r)
        JosephsonCircuits.applypreconditioner!(zm, pm, r)
        pc = mk(CouplingMask(mask; factorization = sf))
        JosephsonCircuits.updatepreconditioner!(pc, x)
        JosephsonCircuits.applypreconditioner!(z, pc, r)
        @test isapprox(z, zm; rtol = 1e-8)
        # escalation from a mask rebuilds the structure on the full set
        @test JosephsonCircuits.escalatepreconditioner!(pc)
        @test JosephsonCircuits.isfullcoupling(pc)
        JosephsonCircuits.updatepreconditioner!(pc, x)
        JosephsonCircuits.applypreconditioner!(z, pc, r)
        @test norm(d.Jr*z - r) <= residualbound(z)
        # rebound to a system of other component values, the sparse and the
        # structured factorizations of the full set invert that system's
        # Jacobian: the constant values the rebind leaves to the
        # refactorization are refreshed there
        d2 = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb, circuit2,
            merge(defs2, Dict(:Lj => 120e-12 + 0im, :Cg => 45e-15 + 0im));
            debugJacobian = true, dc = true, odd = true, even = true,
            keyedarrays = false)
        # KLU's refactorization keeps its pivot sequence while the growth
        # stays below 1/pivottol, and loses as many digits as it grows
        d2.fjreal(nothing, d2.Jr, x)
        for pr in (mk(FullJacobian()), pb)
            JosephsonCircuits.updatepreconditioner!(pr, x)
            JosephsonCircuits.rebind!(pr, d2.sys)
            JosephsonCircuits.updatepreconditioner!(pr, x)
            JosephsonCircuits.applypreconditioner!(z, pr, r)
            @test norm(d2.Jr*z - r) <=
                eps()/JosephsonCircuits.KLUFactorization().pivottol*norm(d2.Jr)*norm(z)
        end

        # end to end, against Newton, with the rebuild decided by the count
        # rule and by the budget of a kept preconditioner
        on = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb, circuit2,
            defs2; method = Newton(), dc = true, odd = true, even = true,
            keyedarrays = false)
        rebuilds = Int[]
        for m in (NewtonKrylov(preconditioner = FullJacobian(factorization = sf)),
                NewtonKrylov(preconditioner = FullJacobian(factorization = StructuredFactorization(; precision = Float32))),
                NewtonKrylov(preconditioner = FullJacobian(factorization = StructuredFactorization(; precision = Float32)), refresh = StaleBudget(rebuildsolves = 0)),
                NewtonKrylov(preconditioner = FullJacobian(factorization = StructuredFactorization(; precision = Float32)), refresh = StaleBudget(rebuildsolves = Inf)),
                NewtonKrylov(preconditioner = CouplingMask(mask; factorization = sf)),
                NewtonKrylov(preconditioner = Clusters(factorization = sf), refresh = StaleBudget()))
            ok = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb,
                circuit2, defs2; method = m, dc = true, odd = true,
                even = true, keyedarrays = false)
            @test ok.solverinfo.converged
            @test isapprox(ok.nodeflux, on.nodeflux; rtol = 1e-6,
                atol = 1e-12*maximum(abs, on.nodeflux))
            st = ok.solverinfo.stages[1]
            # every step records whether the preconditioner was rebuilt
            @test count(k -> k.refreshed, st.krylov) >= 1
            push!(rebuilds, count(k -> k.refreshed, st.krylov))
        end
        # the kept single precision factors (the third method) are rebuilt
        # less often than at every step (the second), and factors whose
        # rebuild counts fewer solves than the floor (the fourth) at every
        # step
        @test rebuilds[3] < rebuilds[2]
        @test rebuilds[4] == rebuilds[2]
        @test_throws TypeError NewtonKrylov(refresh = :bogus)
        @test_throws ArgumentError StaleBudget(steps = 0)
        @test_throws ArgumentError StaleBudget(rebuildsolves = -1)
    end


    @testset "the small dense kernels agree with BLAS and LAPACK" begin
        # The kernels small node blocks take in place of BLAS: complex and
        # real blocks of 3, 9 and 17 rows (within, at and past a vector's
        # padding and the updates eight columns at a time), random and of
        # condition 1e6 (1e3 in single precision), each slice of a batch a
        # view of a strided array. The LU is LAPACK's own on the random
        # blocks, pivots and all, and as backward stable on the ill
        # conditioned ones; the panel solves, the solve through the LU and,
        # for complex blocks, the products are BLAS's and LAPACK's to
        # rounding
        JC = JosephsonCircuits
        rng = MersenneTwister(5)
        # measured on a second call, through the module's own name
        lualloc(D, p, w) = (JosephsonCircuits.smalllu!(D, p, w);
            @allocated JosephsonCircuits.smalllu!(D, p, w))
        mulalloc(C, A, B, w) = (JosephsonCircuits.smallmul!(C, A, B, true, w);
            @allocated JosephsonCircuits.smallmul!(C, A, B, true, w))
        for T in (ComplexF64, Float64, Float32), n in (3, 9, 17),
                ill in (false, true)
            ϵ = eps(real(T))
            cond = ill ? (T == ComplexF64 ? 1e6 : 1e3) : 1.0
            Q1 = qr(randn(rng, T, n, n)).Q; Q2 = qr(randn(rng, T, n, n)).Q
            A0 = ill ? T.(Q1*Diagonal(exp10.(range(0, -log10(cond); length = n)))*Q2') :
                randn(rng, T, n, n)
            m, W = 11, 5
            # the work the kernels are promised, and entries past it which
            # they leave alone
            need = JC.smallkernelwork(T, m, n)
            w = fill(T(NaN), need + 64)
            # LU: the factors and pivots against LAPACK's
            D3 = zeros(T, n, n, 2); D3[:, :, 2] = A0; D = view(D3, :, :, 2)
            p = zeros(JC.BlasInt, n)
            @test JC.smalllu!(D, p, w) == 0
            G = copy(A0); q = LAPACK.getrf!(G, zeros(JC.BlasInt, n))[2]
            ill || @test p == q
            P = collect(1:n)
            for i in 1:n
                P[i], P[p[i]] = P[p[i]], P[i]
            end
            @test opnorm(A0[P, :] - UnitLowerTriangular(D)*UpperTriangular(D), 1) <=
                4n*ϵ*opnorm(A0, 1)
            ill || @test D ≈ G rtol = 100n*ϵ
            # the panel solved against the upper factor, then the unit
            # lower one
            L0 = randn(rng, T, m, n)
            Lb = copy(L0); BLAS.trsm!('R', 'U', 'N', 'N', one(T), D, Lb)
            Lk = zeros(T, m + 2, n, 2); Lk[3:end, :, 1] = L0
            Lv = view(Lk, 3:m+2, :, 1)
            JC.smallpanelsolve!(Lv, D, w; upper = true)
            @test Lv ≈ Lb rtol = 100n*ϵ*cond
            BLAS.trsm!('R', 'L', 'N', 'U', one(T), D, Lb)
            JC.smallpanelsolve!(Lv, D, w; upper = false)
            @test Lv ≈ Lb rtol = 100n*ϵ*cond
            # the solve through the LU of a few columns, its row
            # interchanges applied around it, against LAPACK's
            for transposed in (false, true)
                X0 = randn(rng, T, n, 2)
                Xb = LAPACK.getrs!(transposed ? 'T' : 'N', D, p, copy(X0))
                X = copy(X0)
                transposed || for i in 1:n
                    X[[i, p[i]], :] = X[[p[i], i], :]
                end
                JC.smalltrisolve!(X, D, transposed)
                transposed && for i in n:-1:1
                    X[[i, p[i]], :] = X[[p[i], i], :]
                end
                @test X ≈ Xb rtol = 100n*ϵ*cond
            end
            # the LU allocates nothing
            @test lualloc(D, p, w) == 0
            if T <: Real
                @test all(isnan, view(w, need+1:need+64))
                continue
            end
            # the products of the substitutions, plain and transposed
            for transposed in (false, true)
                Am = transposed ? randn(rng, T, n, m) : randn(rng, T, m, n)
                B = randn(rng, T, n, W); C0 = randn(rng, T, m, W)
                Cb = copy(C0)
                mul!(Cb, transposed ? transpose(Am) : Am, B, -1, 1)
                C = copy(C0)
                JC.smallmul!(C, Am, B, transposed, w)
                @test C ≈ Cb rtol = 10n*ϵ
            end
            # nor do the products allocate
            Ck = randn(rng, T, 20, 20, 2)
            @test mulalloc(view(Ck, 1:m, 1:W, 2), view(Ck, 1:n, 1:m, 1),
                randn(rng, T, n, W), w) == 0
            @test all(isnan, view(w, need+1:need+64))
        end
        # the split solve divides by a pivot whose reciprocal overflows, of
        # eight right-hand sides, the fewest it takes
        let D = Matrix{ComplexF64}(I, 9, 9)
            D[1, 1] = 128*nextfloat(0.0)*(1 + im)
            B = zeros(ComplexF64, 9, 8); B[1, :] .= D[1, 1]
            for transposed in (false, true)
                X = similar(B)
                JC.splitlusolve!(X, B, D, transposed,
                    zeros(JC.SPLITSOLVECHUNK, 9, 2))
                @test all(==(1), view(X, 1, :))
            end
        end
        # a zero pivot is LAPACK's info, the column it is found in
        for T in (ComplexF64, Float64)
            Z = T[1 2 3; 2 4 6; 1 1 1]
            @test JC.smalllu!(copy(Z), zeros(JC.BlasInt, 3),
                zeros(T, JC.smallkernelwork(T, 3, 3))) ==
                LAPACK.getrf!(copy(Z), zeros(JC.BlasInt, 3))[3]
        end
        # a pivot whose reciprocal overflows divides its column and the
        # panel's: two rows with the same subnormal entry make a multiplier
        # of one, as LAPACK's do
        for T in (ComplexF64, Float64)
            t = 128*nextfloat(zero(real(T)))
            Z = Matrix{T}(I, 9, 9)
            Z[1, 1] = t; Z[1, 2] = 1; Z[2, 1] = t; Z[2, 2] = 0; Z[2, 3] = 1
            w = zeros(T, JC.smallkernelwork(T, 9, 9))
            @test JC.smalllu!(Z, zeros(JC.BlasInt, 9), w) == 0
            @test all(isfinite, Z) && Z[2, 1] == 1
            Lt = fill(T(t), 3, 9); Dt = Matrix{T}(I, 9, 9); Dt[1, 1] = t
            JC.smallpanelsolve!(Lt, Dt, w; upper = true)
            @test all(==(1), view(Lt, :, 1))
        end
    end

    @testset "clusters measured from the operator" begin
        # the rule on a toy strength matrix: two strong pairs and weak
        # couplings elsewhere give two clusters and a contractive remainder
        W = fill(0.01, 6, 6)
        for i in 1:6; W[i, i] = 0; end
        W[1, 2] = W[2, 1] = 5.0
        W[3, 4] = W[4, 3] = 4.0
        cids, r0, r1, taken = JosephsonCircuits.spectralclusters(W)
        @test r0 > 1
        @test r1 < 1
        @test cids[1] == cids[2] && cids[3] == cids[4]
        @test cids[1] != cids[3] && cids[5] != cids[6]
        @test Set(taken) == Set([(1, 2), (3, 4)])
        m = [cids[i] == cids[j] for i in eachindex(cids), j in eachindex(cids)]
        @test m == m'
        @test JosephsonCircuits.modeclusters(m) == [[1, 2], [3, 4]]
        # nothing to merge when the couplings are already contractive
        cids0, _, _, taken0 = JosephsonCircuits.spectralclusters(0.01*ones(4, 4))
        @test length(unique(cids0)) == 4
        @test isempty(taken0)
        # a coupling strong one way and weak the other, whose power
        # iteration alternates: the radius is the one the eigenvalues give,
        # and the rule takes the coupling
        _, r0p, _, takenp = JosephsonCircuits.spectralclusters([0.0 4.0; 0.5 0.0])
        @test r0p ≈ sqrt(2) rtol = 1e-4
        @test takenp == [(1, 2)]
        # a mode no coupling reaches beside a chain whose power iteration is
        # slow: the couplings above one are taken, as without that mode
        chain = [0.0 2.0 0.0; 100.0 0.0 100.0; 0.0 100.0 0.0]
        _, r0c, _, takenc = JosephsonCircuits.spectralclusters(chain)
        _, r0i, r1i, takeni = JosephsonCircuits.spectralclusters([chain zeros(3); zeros(1, 4)])
        @test r0i == r0c >= maximum(abs, eigvals(chain))
        @test r1i < 1
        @test takeni == takenc
        # twenty strong pairs in a weak background: the rule stops at the
        # first merge whose remainder contracts, as the eigenvalues of the
        # remainder with those twenty merges and with one fewer show
        Nq = 200
        Wq = (0.2/Nq) .* rand(MersenneTwister(11), Nq, Nq)
        for p in 1:20
            Wq[2p-1, 2p] = Wq[2p, 2p-1] = 1.2
        end
        for i in 1:Nq; Wq[i, i] = 0; end
        cq, _, r1q, takenq = JosephsonCircuits.spectralclusters(Wq)
        between(ids) = [ids[i] == ids[j] ? 0.0 : Wq[i, j] for i in 1:Nq, j in 1:Nq]
        @test length(takenq) == 20
        @test r1q < 1
        @test maximum(abs, eigvals(between(cq))) < 1
        ids19 = collect(1:Nq)
        for (i, j) in takenq[1:19]
            ids19[j] = ids19[i]
        end
        @test maximum(abs, eigvals(between(ids19))) >= 1

        # the probe on a system: strengths are nonnegative with a zero
        # diagonal, and `stalled!` makes the next update remeasure when a
        # probe can add to the clusters
        d = chain2
        clusters() = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout;
            spec = Clusters(factorization = StructuredFactorization()),
            Amatrixmodes = d.Amatrixmodes)
        pc = clusters()
        pr = pc.clusterprobe
        @test pr.probes == 0
        x = 0.3*randn(MersenneTwister(7), length(d.xr))
        JosephsonCircuits.updatepreconditioner!(pc, x)
        @test pr.probes == 1
        @test all(>=(0), pr.W)
        @test all(iszero, pr.W[i, i] for i in 1:d.Nmodes)
        @test pc.coupling isa JosephsonCircuits.CouplingMask
        JosephsonCircuits.updatepreconditioner!(pc, x)
        @test pr.probes == 1
        # this strong a point couples every mode to every other, so a probe
        # can take nothing more: the slow solve changes nothing a rebuild
        # builds, and the next update takes no probe
        @test all(pr.mask)
        @test !JosephsonCircuits.stalled!(pc)
        JosephsonCircuits.updatepreconditioner!(pc, x)
        @test pr.probes == 1
        # a weaker point leaves couplings to take, and the notification,
        # which the wrappers forward, has the next update remeasure
        pw = clusters()
        xw = 0.1*randn(MersenneTwister(7), length(d.xr))
        JosephsonCircuits.updatepreconditioner!(pw, xw)
        @test !all(pw.clusterprobe.mask)
        pcw = JosephsonCircuits.SizedPreconditioner(pw, length(d.xr), Ref(0))
        @test JosephsonCircuits.stalled!(pcw)
        @test pw.clusterprobe.reprobe
        JosephsonCircuits.updatepreconditioner!(pw, xw)
        @test pw.clusterprobe.probes == 2
        # the probe vector is SplitMix64's on the slots' indices, the same
        # on every Julia version: the generator's first output from the
        # seed zero, and the vector's first entries
        @test JosephsonCircuits.splitmix64(UInt64(0)) == 0xe220a8397b1dcdaf
        @test JosephsonCircuits.splitmix64(0x9e3779b97f4a7c15) == 0x6e789e6aa1b965f4
        @test JosephsonCircuits.tohost(pr.r)[1:4] == [0.4910555268334196,
            -0.359443921668235, 0.39818380544858356, -0.8256105231684305]
        @test_throws DimensionMismatch JosephsonCircuits.ModeCouplingPreconditioner(
            d.sys, d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm,
            d.Nmodes, d.Nbranches, d.Nfreq, d.modelayout;
            spec = CouplingMask(falses(2, 2)))

        # end to end, with a sparse and with the structured factorization
        on = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb, circuit2,
            defs2; method = Newton(), dc = true, odd = true, even = true,
            keyedarrays = false)
        for f in (JosephsonCircuits.KLUFactorization(),
                StructuredFactorization(),
                StructuredFactorization(; precision = Float32))
            ok = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb,
                circuit2, defs2; dc = true, odd = true, even = true,
                keyedarrays = false, method = NewtonKrylov(preconditioner =
                    Clusters(factorization = f)))
            @test ok.solverinfo.converged
            @test isapprox(ok.nodeflux, on.nodeflux; rtol = 1e-6,
                atol = 1e-12*maximum(abs, on.nodeflux))
            # the probe's products are among those the records count, one
            # per mode at every probe
            @test ok.solverinfo.stages[1].krylov[end].preconditionerproducts >= d.Nmodes
        end
    end


    @testset "Automatic picks by the tones and the memory" begin
        d = chain2
        sys = d.sys; Nmodes = d.Nmodes; layout = d.modelayout
        @test JosephsonCircuits.freememory(JosephsonCircuits.CPU()) > 0
        @test_throws ArgumentError JosephsonCircuits.freememory(nothing)
        # the pump solve's budget: the free memory less the Krylov basis
        # not yet built, its 16 columns and their preconditioned images of
        # a thousand doubles as it is born, and a margin of 1 GiB; never
        # below zero
        JosephsonCircuits.freememory(::Val{:tenGB}) = 10^10
        basis = JosephsonCircuits.krylovbasisbytes(1000, 16, Float64)
        @test basis == 2*16*1000*8
        @test JosephsonCircuits.pumpbudget(Val(:tenGB), basis) ==
            10^10 - 256_000 - 2^30
        @test JosephsonCircuits.pumpbudget(Val(:tenGB), 10^10) == 0
        # the sweeps' budget: the free memory less the same margin, which
        # takes no more than half of what a small host reports free
        @test JosephsonCircuits.memorybudget(Val(:tenGB)) == 10^10 - 2^30
        JosephsonCircuits.freememory(::Val{:halfGB}) = 5*10^8
        @test JosephsonCircuits.memorybudget(Val(:halfGB)) == 25*10^7
        # on the host, the full Jacobian in single precision structured
        # factors: for one tone whatever the memory margin, for two tones
        # when they fit, and the clusters measured from the operator when
        # they do not (the device's choice is tested in test/gpu)
        plan(modes) = JosephsonCircuits.PreconditionerPlan{typeof(modes),Nothing}(
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, layout, modes, nothing, d.paired)
        res(modes; kw...) = first(JosephsonCircuits.resolveautomatic(sys,
            plan(modes), JosephsonCircuits.CPU(); kw...))
        for (modes, budget) in ((nothing, typemax(Int)), (nothing, 0),
                (d.Amatrixmodes, typemax(Int)))
            S = res(modes; budget)
            @test S isa FullJacobian &&
                S.factorization isa StructuredFactorization
            @test S.factorization.precision === Float32
        end
        f32 = JosephsonCircuits.factorizationlayout(
            StructuredFactorization(precision = Float32), layout)
        structuredbytes = first(JosephsonCircuits.sizedcoupling(
            plan(d.Amatrixmodes), FullJacobian(f32), sys, f32;
            budget = typemax(Int)))
        @test res(d.Amatrixmodes; budget = structuredbytes) isa FullJacobian
        @test res(d.Amatrixmodes; budget = structuredbytes - 1) isa Clusters
        # the solve reserves the Krylov basis at the width it is born with,
        # 16 columns, not at its restart length: on a host whose margin
        # leaves the factors and that basis, but not the 401 columns of a
        # restart of 400, the full Jacobian is taken, whose solves never
        # probe as the clusters do. The basis grows within the same memory
        n = length(d.xr)
        @test 2*structuredbytes + 2*JosephsonCircuits.krylovbasisbytes(n,
            16, Float64) < 800_000 < 2*structuredbytes +
            2*JosephsonCircuits.krylovbasisbytes(n, 401, Float64)
        JosephsonCircuits.hostfreememory[] = 800_000
        try
            ok = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb,
                circuit2, defs2; dc = true, odd = true, even = true,
                keyedarrays = false)
            @test ok.solverinfo.converged
            @test all(k -> k.preconditionerproducts == 0,
                ok.solverinfo.stages[1].krylov)
        finally
            JosephsonCircuits.hostfreememory[] = 0
        end
        # a cluster mask grows within the memory at the time, which the
        # basis the solve holds is out of already: built with that basis
        # as its reserve, a probe whose mask fits the budget takes it
        x = 0.3*randn(MersenneTwister(7), n)
        mk() = JosephsonCircuits.ModeCouplingPreconditioner(sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, layout; spec = Clusters(),
            Amatrixmodes = d.Amatrixmodes,
            reserve = JosephsonCircuits.krylovbasisbytes(n, 401, Float64))
        pc = mk()
        grown = first(JosephsonCircuits.couplingsize(pc.plan,
            CouplingMask(trues(Nmodes, Nmodes), pc.factorization), sys,
            pc.factorization))
        JosephsonCircuits.hostfreememory[] = 2*grown
        try
            JosephsonCircuits.updatepreconditioner!(pc, x)
            @test all(pc.clusterprobe.mask)
        finally
            JosephsonCircuits.hostfreememory[] = 0
        end
        # the factors may be held in another precision than the
        # iteration: not by KLU and UMFPACK, which are compiled for double
        # and would promote
        @test JosephsonCircuits.factorizationprecision(JosephsonCircuits.KLUFactorization()) === nothing
        @test JosephsonCircuits.factorizationprecision(JosephsonCircuits.LUFactorization()) === nothing
        @test CUDSSFactorization().precision === nothing
        @test CUDSSFactorization(precision = Float32).precision === Float32
        @test JosephsonCircuits.factorizationprecision(
            CUDSSFactorization(precision = Float32)) === Float32
        # and a preconditioner whose factors are single precision still
        # inverts a double precision residual, through the conversion in
        # `applypreconditioner!`
        pc32 = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, layout;
            spec = FullJacobian(), precision = Float32,
            Amatrixmodes = d.Amatrixmodes)
        x32 = 0.3*randn(length(d.xr))
        JosephsonCircuits.updatepreconditioner!(pc32, x32)
        d.fjreal(nothing, d.Jr, x32)
        @test eltype(pc32.P) === Float32
        r32 = randn(length(d.xr))
        z32 = similar(r32)
        JosephsonCircuits.applypreconditioner!(z32, pc32, r32)
        @test eltype(z32) === Float64          # the iteration keeps its own
        @test d.Jr*z32 ≈ r32 rtol=1e-4         # single precision accuracy

        # a solve through an Automatic agrees with the assembled Newton solve
        on = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb, circuit2,
            defs2; dc = true, odd = true, even = true, method = Newton())
        ok = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb, circuit2,
            defs2; dc = true, odd = true, even = true,
            method = NewtonKrylov(preconditioner = Automatic()))
        @test ok.solverinfo.converged
        @test flatapprox(on.S, ok.S; rtol = 1e-6)
        pc = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, layout;
            spec = Automatic(), Amatrixmodes = d.Amatrixmodes)
        @test pc.coupling isa FullJacobian
        # the coupling the choice built while sizing it preconditions as
        # the same factors built from an explicit request do
        pcx = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, layout; Amatrixmodes = d.Amatrixmodes,
            spec = FullJacobian(StructuredFactorization(precision = Float32)))
        xa = 0.3*randn(MersenneTwister(3), length(d.xr))
        ra = randn(MersenneTwister(4), length(d.xr))
        za, zx = similar(ra), similar(ra)
        for (p, z) in ((pc, za), (pcx, zx))
            JosephsonCircuits.updatepreconditioner!(p, xa)
            JosephsonCircuits.applypreconditioner!(z, p, ra)
        end
        @test za == zx
        # the full set in single precision is full but not exact: its
        # escalation is the double precision factorization
        @test JosephsonCircuits.isfullcoupling(pc)
        @test !JosephsonCircuits.isexactpreconditioner(pc)
        one = JosephsonCircuits.hbnlsolve((wpb,), (8,),
            [(mode=(1,), port=1, current=0.3e-6)], circuit2, defs2;
            method = NewtonKrylov(preconditioner = Automatic()))
        @test one.solverinfo.converged
        # the memory prediction of any coupling set, from the structure
        # alone, and the escalation budget it is held to
        @test factorbytes(pc, FullJacobian()) > factorbytes(pc, BlockDiagonal()) > 0
        pcb = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
            d.Nbranches, d.Nfreq, layout;
            spec = BlockDiagonal(), Amatrixmodes = d.Amatrixmodes)
        @test pcb.budget === nothing
        pcb.budget = 0
        @test !JosephsonCircuits.escalatepreconditioner!(pcb)
        @test pcb.coupling isa BlockDiagonal
        @test pcb.escalations == 0
        pcb.budget = factorbytes(pcb, FullJacobian())
        @test JosephsonCircuits.escalatepreconditioner!(pcb)
        @test pcb.coupling isa FullJacobian
        @test pcb.escalations == 1
        # the sparse factors of a set are bounded from below by its mask
        # before any pattern is built
        near = CouplingMask([abs(i - j) <= 1 for i in 1:Nmodes, j in 1:Nmodes])
        for S in (BlockDiagonal(), near, FullJacobian())
            keep = JosephsonCircuits.couplingmask(S, Nmodes, d.Amatrixmodes)
            @test JosephsonCircuits.sparsefactorbound(Float64, keep, pcb.plan,
                pcb.sys) <= factorbytes(pcb, S)
        end
        # a cluster mask grows at an update only within the same budget:
        # with room for the set it starts from and no more, a strongly
        # driven point leaves it as it is, where it grows it without the
        # budget; the set refused is sized once, however many updates
        # refuse it
        xg = randn(MersenneTwister(5), length(d.xr))
        for spec in (Clusters(),)
            pg = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
                d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, Nmodes,
                d.Nbranches, d.Nfreq, layout;
                spec = spec, Amatrixmodes = d.Amatrixmodes)
            start = pg.coupling
            pg.budget = factorbytes(pg, start)
            JosephsonCircuits.updatepreconditioner!(pg, xg)
            @test pg.coupling === start
            sized = pg.sizings
            for _ in 1:3
                spec isa Clusters && JosephsonCircuits.stalled!(pg)
                JosephsonCircuits.updatepreconditioner!(pg, xg)
            end
            @test pg.coupling === start
            @test pg.sizings == sized
            # and a probe whose mask the budget refused is not taken again
            # while the budget refuses it, the masks of later probes
            # containing it, until a larger budget admits it
            spec isa Clusters && @test pg.clusterprobe.probes == 1
            zg = similar(xg)
            JosephsonCircuits.applypreconditioner!(zg, pg, xg)
            @test all(isfinite, zg)
            pg.budget = nothing
            spec isa Clusters && @test JosephsonCircuits.stalled!(pg)
            JosephsonCircuits.updatepreconditioner!(pg, xg)
            @test pg.coupling !== start
        end

        # the sparse factors are sized under the ordering the factorization
        # takes: on the couplings of neighbouring harmonics of a two tone
        # chain that is nested dissection,
        # whose factors AMD's analysis overestimated twofold
        chain40 = Any[("P1", "1", "0", Port(1; Z0 = :R))]
        for i in 1:40
            push!(chain40, ("Lj$(i)", "$(i)", "$(i+1)", JosephsonJunction(:Lj)),
                ("C$(i)", "$(i)", "0", Capacitor(:Cg)))
        end
        push!(chain40, ("C41", "41", "0", Capacitor(:Cg)), ("R2", "41", "0", Resistor(:R)))
        d40 = JosephsonCircuits.hbnlsolve((2*pi*7e9, 2*pi*7.3e9), (6, 6),
            [(mode = (1, 0), port = 1, current = 1.0e-6),
             (mode = (0, 1), port = 1, current = 1.0e-6)], Circuit(chain40), defs2;
            method = Newton(), iterations = 0, debugJacobian = true,
            keyedarrays = false)
        pband = JosephsonCircuits.ModeCouplingPreconditioner(d40.sys,
            d40.Amatrixindicesaliased, d40.Amatrixconjindices, d40.Rbnm,
            d40.Nmodes, d40.Nbranches, d40.Nfreq, d40.modelayout;
            spec = CouplingMask(map(o -> all(<=(1), abs.(o)), d40.Amatrixmodes)),
            Amatrixmodes = d40.Amatrixmodes)
        predicted = factorbytes(pband, pband.coupling)
        JosephsonCircuits.updatepreconditioner!(pband, 0.3*randn(length(d40.xr)))
        built = nnz(pband.cache.factorization)*(sizeof(Float64) + sizeof(Int))
        @test 0.8 < predicted/built < 1.25
    end

    @testset "the fill ordering is handed the rows a node holds" begin
        # a self conjugate mode, the direct current one, holds one row of a
        # node where any other holds two, and the block the fill ordering
        # is handed must be what a node holds for it to order the graph of
        # the nodes: in the preconditioner's factorization cache and in the
        # direct method's
        d = chain2
        rows = JosephsonCircuits.noderows(d.modelayout)
        @test rows == 2d.Nmodes - 1
        pf = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout; spec = FullJacobian(),
            Amatrixmodes = d.Amatrixmodes)
        @test pf.cache.blocksize == rows
        psc = compile(circuit2)
        freq, idx = JosephsonCircuits.pumpmodeset((wpb, wsb), (4, 2), (8, 4);
            dc = true, odd = true, even = true)
        reuse = JosephsonCircuits.HBReuse()
        direct = hbnlsolve((wpb, wsb), srcb, freq, idx, psc,
            numericmatrices(psc, defs2; Nmodes = length(freq.modes));
            reuse = reuse, method = Newton(), keyedarrays = false)
        @test direct.solverinfo.converged
        @test reuse.factorization.blocksize == rows
    end

    @testset "factors held in less precision than the iteration" begin
        # a factorization holding single precision factors of a double
        # precision iteration is a preconditioner, not an exact solve,
        # whether it is the block factorization or cuDSS: the
        # classification is by the precision of the factors against the
        # iteration's, and the escalation is the same coupling set in the
        # iteration's precision, with the factorization's settings kept.
        # The cuDSS factorization itself needs a device; the
        # classification, the sizing and the rebuild of the matrix do not.
        d = chain2
        mk(spec; kw...) = JosephsonCircuits.ModeCouplingPreconditioner(d.sys,
            d.Amatrixindicesaliased, d.Amatrixconjindices, d.Rbnm, d.Nmodes,
            d.Nbranches, d.Nfreq, d.modelayout;
            spec = spec, Amatrixmodes = d.Amatrixmodes, kw...)
        @test JosephsonCircuits.iterationprecision(d.sys) === Float64
        f32 = CUDSSFactorization(precision = Float32, ir_n_steps = 0)
        pc = mk(FullJacobian(f32))
        @test JosephsonCircuits.factorprecision(pc) === Float32
        @test eltype(pc.P) === Float32
        @test JosephsonCircuits.isfullcoupling(pc)
        @test JosephsonCircuits.reducedprecision(pc)
        @test !JosephsonCircuits.isexactpreconditioner(pc)
        # the promotion is held to the budget like any escalation
        pc.budget = 0
        @test !JosephsonCircuits.escalatepreconditioner!(pc)
        @test pc.factorization === f32
        pc.budget = nothing
        # on a host reporting 300 MB free, below the 1 GiB margin, as a
        # platform counting only the pages nothing holds can, the margin
        # takes half and the small factors still escalate
        JosephsonCircuits.hostfreememory[] = 300*2^20
        try
            @test JosephsonCircuits.escalatepreconditioner!(pc)
        finally
            JosephsonCircuits.hostfreememory[] = 0
        end
        @test pc.escalations == 1
        @test pc.factorization isa CUDSSFactorization
        @test pc.factorization.precision === Float64
        @test pc.factorization.kwargs == (; ir_n_steps = 0)
        @test pc.coupling.factorization === pc.factorization
        @test pc.plan.precision === Float64
        @test JosephsonCircuits.factorprecision(pc) === Float64
        @test eltype(pc.P) === Float64
        @test JosephsonCircuits.isexactpreconditioner(pc)
        @test !JosephsonCircuits.escalatepreconditioner!(pc)
        # the preconditioner's own precision keyword is the same case for
        # a factorization which has none of its own
        pk = mk(FullJacobian(); precision = Float32)
        @test eltype(pk.P) === Float32
        @test !JosephsonCircuits.isexactpreconditioner(pk)
        # KLU factorizes the single precision matrix in double precision,
        # and solves a double precision residual in it without converting
        xk = 0.3*randn(length(d.xr))
        JosephsonCircuits.updatepreconditioner!(pk, xk)
        rk = randn(length(d.xr)); zk = similar(rk)
        JosephsonCircuits.applypreconditioner!(zk, pk, rk)
        Pk = Matrix{Float64}(pk.P)
        @test norm(Pk*zk - rk) <= eps()/JosephsonCircuits.KLUFactorization().pivottol*norm(Pk)*norm(zk)
        # the application allocates nothing beyond the solve of its
        # factorization: no conversion and no scratch vector. The solve is
        # the reference rather than zero because KLU.jl's allocates the
        # reference it passes its settings in on some Julia releases.
        fk = pk.cache.factorization
        JosephsonCircuits.trysolve!(zk, fk, rk)
        @test applyallocations(zk, pk, rk) == solveallocations(zk, fk, rk)
        # and its factors are sized as KLU holds them, in double precision
        built = nnz(fk)*(sizeof(eltype(fk)) + sizeof(Int))
        @test 0.8 < factorbytes(pk, FullJacobian())/built < 1.25
        @test JosephsonCircuits.escalatepreconditioner!(pk)
        @test pk.factorization isa JosephsonCircuits.KLUFactorization
        @test eltype(pk.P) === Float64
        @test JosephsonCircuits.isexactpreconditioner(pk)
        # single precision structured factors of the full set promote to
        # double, and the promotion is sized as the double precision
        # factors it builds
        pb = mk(FullJacobian(StructuredFactorization(precision = Float32)))
        @test !JosephsonCircuits.isexactpreconditioner(pb)
        pb.budget = factorbytes(pb, FullJacobian(JosephsonCircuits.withprecision(
            pb.factorization, Float64))) - 1
        @test !JosephsonCircuits.escalatepreconditioner!(pb)
        pb.budget += 1
        @test JosephsonCircuits.escalatepreconditioner!(pb)
        @test pb.factorization.precision === Float64
        @test pb.coupling.factorization.precision === Float64
        @test JosephsonCircuits.isexactpreconditioner(pb)
        # a direct solve factorizes in the precision of its iteration and
        # refuses a factorization asking for another
        @test_throws ArgumentError Newton(factorization = f32)
        @test_throws "precision" JosephsonCircuits.factorize(f32,
            sparse(1.0I, 2, 2))
        @test JosephsonCircuits.withprecision(JosephsonCircuits.KLUFactorization(), Float64) isa
            JosephsonCircuits.KLUFactorization
        # and factors in the iteration's own precision are exact, whatever
        # it is
        s = JosephsonCircuits.hbnlsolve((wpb, wsb), (4, 2), srcb, circuit2,
            defs2; debugJacobian = true, dc = true, odd = true, even = true,
            keyedarrays = false, method = NewtonKrylov(precision = Float32))
        @test JosephsonCircuits.iterationprecision(s.sys) === Float32
        for spec in (FullJacobian(CUDSSFactorization(precision = Float32)),
                     FullJacobian(StructuredFactorization(precision = Float32)))
            p = JosephsonCircuits.ModeCouplingPreconditioner(s.sys,
                s.Amatrixindicesaliased, s.Amatrixconjindices, s.Rbnm, s.Nmodes,
                s.Nbranches, s.Nfreq, s.modelayout;
                spec = spec, Amatrixmodes = s.Amatrixmodes)
            @test JosephsonCircuits.factorprecision(p) === Float32
            @test !JosephsonCircuits.reducedprecision(p)
            @test JosephsonCircuits.isexactpreconditioner(p)
            @test !JosephsonCircuits.escalatepreconditioner!(p)
        end
    end

end

@testset "promoted factors keep the growth recovery's shift" begin
    # single precision structured factors shifted by the recovery and then
    # promoted to double precision solve the shifted Jacobian, sigma (G +
    # 2jwC) + sigma^2 C added, as an assembled factorization of it does
    JC = JosephsonCircuits
    c, defs = testchaincircuit()
    wp = (2pi*7.12e9, 2pi*6.4e9)
    sources = [(mode = (1, 0), port = 1, current = 2e-7),
        (mode = (0, 1), port = 1, current = 1.5e-7)]
    d = hbnlsolve(wp, (2, 2), sources, c, defs; method = JC.Newton(),
        debugJacobian = true)
    mk(f) = JC.ModeCouplingPreconditioner(d.sys, d.Amatrixindicesaliased,
        d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq,
        d.modelayout; spec = FullJacobian(f), Amatrixmodes = d.Amatrixmodes)
    pc = mk(JC.StructuredFactorization(precision = Float32))
    reference = mk(JC.KLUFactorization())
    x = 0.05*randn(MersenneTwister(184), length(d.xr))
    r = randn(MersenneTwister(185), length(x))
    JC.updatepreconditioner!(reference, x)
    JC.updatepreconditioner!(pc, x)
    σ = JC.RECOVERYSHIFT*wp[1]
    @test JC.growthrecovery!(pc; growth = 0.0, shift = σ)
    @test JC.escalatepreconditioner!(pc)
    JC.updatepreconditioner!(pc, x)
    @test JC.factorprecision(pc) == Float64
    @test JC.factorshift(pc.cache.factorization) == σ
    # the growth screen's peak of the structured factors, which the
    # recovery reads, is inferred from their type
    @test only(Base.return_types(JC.growthpeak,
        (typeof(pc.cache.factorization),))) === Float64
    z = similar(r)
    JC.applypreconditioner!(z, pc, r)
    G, C = d.sys.Gnm, d.sys.Cnm
    S = sparse_complex_to_real(SparseMatrixCSC{ComplexF64,Int}(σ*(G +
        2im*C*Diagonal(d.sys.wmodesm.diag)) + σ^2*C), d.modelayout, d.modelayout)
    @test z ≈ referencesolve(reference.P + S, r) rtol = 1e-9
    # and the next solve takes it off
    JC.resetrecovery!(pc)
    @test iszero(JC.factorshift(pc.cache.factorization))
end
