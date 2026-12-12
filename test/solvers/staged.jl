isdefined(Main, :testjpacircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))
using JosephsonCircuits, Test, LinearAlgebra
isdefined(Main, :recovery_solver) || include("recoveryfixture.jl")

# factors whose release throws, and factors which count their releases
struct FailingRelease end
JosephsonCircuits.releasefactors!(::FailingRelease) = error("the release failed")
mutable struct CountedRelease
    count::Int
end
JosephsonCircuits.releasefactors!(r::CountedRelease) = (r.count += 1; r)

@testset "the grids' factors are each given back, and no release masks the walk's error" begin
    # a release which throws skips no other: after a walk which finished
    # its error is thrown, after one which threw the walk's own is
    counted = CountedRelease(0)
    walk(fail) = try
        fail && error("the walk failed")
        true
    finally
        JosephsonCircuits.releaseeach!([FailingRelease(), counted], !fail)
    end
    @test_throws "the walk failed" walk(true)
    @test counted.count == 1
    @test_throws "the release failed" walk(false)
    @test counted.count == 2
    @test JosephsonCircuits.releaseeach!([counted], true) === nothing && counted.count == 3
end

@testset "a grid the walk has grown past gives up what its solves built" begin
    # a discarded reuse holds nothing, so that its memory is the next
    # grid's, and a solve which takes it again, as a retreat does, builds
    # afresh and reaches the point of a solve without one
    c, d = testjpacircuitnumeric()
    w = (2*pi*4.75001e9,)
    drive = [(mode = (1,), port = 1, current = 2e-9)]
    psc = compile(c)
    freq, idx = JosephsonCircuits.pumpmodeset(w, (4,), (8,))
    nm = numericmatrices(psc, d; Nmodes = length(freq.modes))
    r = JosephsonCircuits.HBReuse()
    solve() = hbnlsolve(w, drive, freq, idx, psc, nm; reuse = r,
        keyedarrays = false, rtol = 1e-12)
    solve()
    held(r) = [f for f in fieldnames(JosephsonCircuits.HBReuse)
        if !isnothing((v = getfield(r, f); v isa Base.RefValue ? v[] : v))]
    @test :preconditioner in held(r) && :sys in held(r) && :krylov in held(r)
    JosephsonCircuits.discard!(r, JosephsonCircuits.CPU())
    @test isempty(held(r))
    @test solve().nodeflux ≈ hbnlsolve(w, (4,), drive, c, d;
        keyedarrays = false, rtol = 1e-12).nodeflux rtol = 1e-9
end

@testset "method = Staged()" begin
    circuit, defs = testchaincircuit()
    w1 = 2*pi*5.0e9; w2 = 2*pi*1.19e9
    src = [(mode=(1,0), port=1, current=1.0e-6),
           (mode=(0,1), port=1, current=0.5e-6)]

    @testset "grid ladder" begin
        @test JosephsonCircuits.defaultgridladder((8,4)) ==
            [(2,2), (4,2), (8,4)]
        @test JosephsonCircuits.defaultgridladder((2,2)) == [(2,2)]
        @test JosephsonCircuits.defaultgridladder((20,)) ==
            [(2,), (3,), (5,), (10,), (20,)]
        # a tone with fewer than two harmonics keeps its own
        @test JosephsonCircuits.defaultgridladder((8,1)) ==
            [(2,1), (4,1), (8,1)]
        # no grid below the harmonics the sources are applied at
        @test JosephsonCircuits.defaultgridladder((5,); floor = (3,)) ==
            [(3,), (5,)]
        @test JosephsonCircuits.defaultgridladder((8,4); floor = (5,1)) ==
            [(5,2), (8,4)]
    end

    @testset "the default ladder retains a source on a higher harmonic" begin
        # a drive at the third harmonic on a five harmonic grid: the staged
        # schedule reaches the direct solve's root
        lin = JosephsonCircuits.Circuit([(:p, 1, 0, JosephsonCircuits.Port(1; Z0 = 50.0)),
            (:l, 1, 0, JosephsonCircuits.Inductor(1e-9))])
        third = [(mode = (3,), port = 1, current = 1e-8)]
        kw = (; rtol = 1e-10, keyedarrays = false)
        direct = hbnlsolve((2pi*5e9,), (5,), third, lin; method = Newton(), kw...)
        staged = hbnlsolve((2pi*5e9,), (5,), third, lin; method = Staged(), kw...)
        @test staged.solverinfo.converged
        @test isapprox(vec(staged.nodeflux), vec(direct.nodeflux); rtol = 1e-8)
    end

    @testset "hbsolve integration" begin
        # offset from the 5 GHz pump so no signal + pump mode lands at
        # zero total frequency
        ws = 2*pi*(4.55:0.3:5.5)*1e9
        ra = hbsolve(ws, (w1,w2), src, (2,2), (8,4), circuit, defs;
            dc = true, threewavemixing = true, fourwavemixing = true)
        rb = hbsolve(ws, (w1,w2), src, (2,2), (8,4), circuit, defs;
            dc = true, threewavemixing = true, fourwavemixing = true,
            method = Staged())
        a = vec(Array(ra.linearized.S)); b = vec(Array(rb.linearized.S))
        @test norm(a - b)/norm(a) < 1e-6
    end

    @testset "stage records in solverinfo" begin
        r = hbnlsolve((w1,w2), (8,4), src, circuit, defs;
            dc = true, odd = true, even = true, method = Staged())
        st = r.solverinfo.stages
        @test !isempty(st)
        @test all(x -> x isa JosephsonCircuits.StagedStageInfo, st)
        # every attempt appears; the last is the accepted full-drive solve
        # on the finest grid
        @test st[end].action === :final
        @test st[end].accepted && st[end].converged
        @test st[end].grid == (8, 4)
        @test st[end].starget == 1.0
        # the walk starts on the coarsest grid of the default ladder
        @test st[1].grid == JosephsonCircuits.defaultgridladder((8, 4))[1]
        # accepted advances carry the drive monotonically upward
        adv = filter(x -> x.accepted && x.action === :advance, st)
        @test all(x -> x.starget > x.sfrom, adv)
        # each record carries its inner solver stages
        @test all(x -> !isempty(x.inner), st)
        @test all(x -> x.inner[end] isa JosephsonCircuits.IterationInfo, st)
        @test r.solverinfo.converged
        @test r.solverinfo.finalresidual == st[end].finalresidual
    end

    @testset "rejected steps and failed grid growth recover" begin
        c, d = testjpacircuitnumeric()
        pump = (2*pi*4.75001e9,)
        drive = [(mode = (1,), port = 1, current = 2e-9)]
        # half the drive converges, the whole drive fails, three quarters
        # and then the whole drive converge, and the first attempt at the
        # whole drive on the larger grid fails: the schedule retreats to the
        # coarse grid's solution at half the drive, solved on the larger grid
        # at that drive, and climbs back to the whole drive there
        controlled = recovery_solver(failat = [2, 5])
        r = hbnlsolve(pump, (4,), drive, c, d; keyedarrays = false,
            method = Staged(inner = controlled.method, grids = [(2,), (4,)],
                s0 = 0.5, smin = 0.1))
        stages = r.solverinfo.stages
        @test r.solverinfo.converged
        @test findall(s -> !s.accepted, stages) == [2, 5]
        @test controlled.starts[2] ≈ controlled.solutions[1]
        @test controlled.starts[3] ≈ controlled.solutions[1]
        # the retreat starts from the solution at half the drive, carried
        # up with zeros at the modes it does not hold, and not from the
        # point which failed
        @test norm(controlled.starts[6]) ≈ norm(controlled.solutions[1])
        @test controlled.starts[6] != controlled.starts[5]
        @test stages[6].action == :grow && stages[6].starget == 0.5
        @test stages[end].grid == (4,) && stages[end].starget == 1
        @test stages[end].accepted && stages[end].action == :final
        @test length(controlled.starts[5]) > length(controlled.starts[4])
        @test isnan(r.solverinfo.sourcefold)
        fresh = hbnlsolve(pump, (4,), drive, c, d; method = Newton(),
            keyedarrays = false, rtol = 1e-12)
        @test r.nodeflux ≈ fresh.nodeflux rtol = 1e-8
    end

    @testset "a carried point retreats on the grid it failed on" begin
        # the whole drive converges on the coarsest grid at once, and the
        # point carried to the middle grid fails there: with no point of
        # the walk at half the drive, the coarsest grid steps down to it,
        # its solution is solved on the middle grid at that drive, and the
        # schedule climbs back on the middle grid before growing past it,
        # and reaches the direct solve's point
        c, d = testjpacircuitnumeric()
        pump = (2*pi*4.75001e9,)
        drive = [(mode = (1,), port = 1, current = 2e-9)]
        controlled = recovery_solver(failat = [2])
        r = hbnlsolve(pump, (8,), drive, c, d; keyedarrays = false,
            method = Staged(inner = controlled.method,
                grids = [(2,), (4,), (8,)], s0 = 1.0, smin = 0.1))
        @test [st.grid for st in r.solverinfo.stages] ==
            [(2,), (4,), (2,), (4,), (4,), (8,), (8,)]
        @test [st.starget for st in r.solverinfo.stages] ==
            [1.0, 1.0, 0.5, 0.5, 1.0, 1.0, 1.0]
        # the growth to the finest grid at full drive is a probe, and the
        # final solve polishes the point it converged at
        @test [st.action for st in r.solverinfo.stages][end-1:end] ==
            [:grow, :final]
        @test r.solverinfo.converged
        fresh = hbnlsolve(pump, (8,), drive, c, d; method = Newton(),
            keyedarrays = false, rtol = 1e-12)
        @test r.nodeflux ≈ fresh.nodeflux rtol = 1e-8
        # every solve counts against `maxattempts`, the retreat and the
        # evaluation of the point returned included: four are the coarse
        # solve, the failed growth, the coarse solve at half the drive and
        # that evaluation, which holds the point to the tolerance without
        # calling the external solver, and the walk stops before climbing
        # back
        budget = recovery_solver(failat = [2])
        rb = @test_logs (:warn,) match_mode = :any hbnlsolve(pump, (8,),
            drive, c, d; keyedarrays = false, method = Staged(
                inner = budget.method, grids = [(2,), (4,), (8,)], s0 = 1.0,
                smin = 0.1, maxattempts = 4))
        @test length(budget.starts) == 3
        @test length(rb.solverinfo.stages) == 4
        @test !rb.solverinfo.converged
        @test rb.solverinfo.stages[end].action === :evaluate
        # a first grid which converges at no drive is reported as that, and
        # not as a fold at zero drive
        stuck = recovery_solver(failat = collect(1:20))
        q = @test_logs (:warn,) hbnlsolve(pump, (4,), drive, c, d;
            keyedarrays = false, method = Staged(inner = stuck.method,
                grids = [(4,)], s0 = 0.5, smin = 0.1))
        @test !q.solverinfo.converged
        @test isnan(q.solverinfo.sourcefold)
    end

    @testset "a retreat below every coarse point steps down from the nearest" begin
        # the middle grid climbs from half the drive to three quarters and
        # stalls above it, and its point carried to the finest grid fails
        # there: no point of the walk lies at or below half that drive, so
        # the middle grid steps down to it from its point at half the drive,
        # the nearest, and not from its latest at three quarters, and the
        # walk climbs on the finest grid to the direct solve's point
        c, d = testjpacircuitnumeric()
        pump = (2*pi*4.75001e9,)
        drive = [(mode = (1,), port = 1, current = 2e-9)]
        controlled = recovery_solver(failat = [3, 6, 7, 8])
        r = hbnlsolve(pump, (8,), drive, c, d; keyedarrays = false,
            method = Staged(inner = controlled.method,
                grids = [(2,), (4,), (8,)], s0 = 0.5, smin = 0.2))
        st = r.solverinfo.stages
        @test [s.grid for s in st[8:10]] == [(8,), (4,), (8,)]
        @test [s.starget for s in st[8:10]] == [0.75, 0.375, 0.375]
        @test st[4].grid == (4,) && st[4].starget == 0.5 && st[4].accepted
        @test controlled.starts[9] ≈ controlled.solutions[4] rtol = 1e-10
        @test r.solverinfo.converged
        fresh = hbnlsolve(pump, (8,), drive, c, d; method = Newton(),
            keyedarrays = false, rtol = 1e-12)
        @test r.nodeflux ≈ fresh.nodeflux rtol = 1e-8
    end

    @testset "the interior stages' line searches take few backtracks" begin
        @test Staged().interiorbacktracks == 4
        @test_throws ArgumentError Staged(interiorbacktracks = -1)
        wb = JosephsonCircuits.withbacktracks
        @test wb(NewtonKrylov(), 4).linesearch ==
            Backtracking(maxbacktracks = 4, rescale = false)
        @test wb(Newton(), 4).linesearch ==
            Backtracking(maxbacktracks = 4, rescale = false)
        @test wb(NewtonKrylov(linesearch = Backtracking(maxbacktracks = 2)), 4).linesearch ==
            Backtracking(maxbacktracks = 2, rescale = false)
        @test wb(NewtonKrylov(linesearch = Backtracking(interpolate = false, c1 = 1e-3)), 4).linesearch ==
            Backtracking(interpolate = false, c1 = 1e-3, maxbacktracks = 4, rescale = false)
        ls = Backtracking(model = :merit, maxfailures = 3)
        @test wb(Newton(linesearch = ls), 4).linesearch ==
            Backtracking(model = :merit, maxfailures = 3, maxbacktracks = 4, rescale = false)
        # the walk's probes are held to the budget without the rescale
        # trial, and its final solve, which keeps it, is not
        c, d = testchaincircuit(12)
        r = hbnlsolve((2*pi*7e9,), (16,), [(mode = (1,), port = 1, current = 3.4e-6)], c, d;
            keyedarrays = false, method = Staged(), warnnotconverged = false)
        @test r.solverinfo.converged
        @test all(s -> all(i -> all(<=(4), i.backtracks), s.inner), r.solverinfo.stages[1:end-1])
    end

    @testset "a failed growth retreats to a coarse solution at a lower drive" begin
        # twelve junctions driven past their critical current, sixteen
        # harmonics: the growth to the finest grid at the whole drive fails,
        # and so does every start the full-drive point gives at a lower
        # drive; the coarsest grid's solution at half the drive reconverges
        # on the finest grid, and the walk climbs from there to the point a
        # continuation of the direct method on the finest grid reaches, with
        # the merit's search as its fallback at full drive
        c, d = testchaincircuit(12)
        w = (2*pi*7e9,)
        chainsrc(s) = [(mode = (1,), port = 1, current = s*3.4e-6)]
        r = hbnlsolve(w, (16,), chainsrc(1.0), c, d; keyedarrays = false,
            method = Staged(), warnnotconverged = false)
        @test r.solverinfo.converged
        x = nothing
        for s in (0.25, 0.5, 0.75, 1.0)
            q = hbnlsolve(w, (16,), chainsrc(s), c, d; keyedarrays = false,
                method = Fallback(Newton(),
                    Newton(linesearch = Backtracking(model = :merit))),
                rtol = 1e-12, x0 = x)
            x = vec(Array(q.nodeflux))
        end
        @test vec(Array(r.nodeflux)) ≈ x rtol = 1e-8
        # every attempt at full drive from below, the failed growth to the
        # finest grid among them, is a probe within the interior budget, and
        # only the final solve, from a point converged at full drive on the
        # finest grid, takes the caller's budget
        q = hbnlsolve(w, (16,), chainsrc(1.0), c, d; keyedarrays = false,
            method = Staged(interioriterations = 10), warnnotconverged = false)
        st = q.solverinfo.stages
        @test q.solverinfo.converged
        @test all(s -> s.iterations <= 10, st[1:end-1])
        @test st[end].action === :final
        @test st[end-1].accepted && st[end-1].grid == (16,) &&
            st[end-1].starget == 1.0
        @test vec(Array(q.nodeflux)) ≈ x rtol = 1e-8
        # `iterations` bounds the whole walk: the failed growth to the
        # finest grid takes what the coarse grids left, and the walk, which
        # needs some seventy, ends within forty, not converged, with the
        # attempt the budget cut short recorded
        b = @test_logs (:warn,) match_mode = :any hbnlsolve(w, (16,),
            chainsrc(1.0), c, d; keyedarrays = false, method = Staged(),
            iterations = 40)
        st = b.solverinfo.stages
        @test !b.solverinfo.converged
        @test sum(s -> s.iterations, st) == 40
        @test st[end].action === :evaluate
        @test st[end-1].inner[end].reason === :iterations
    end

    @testset "a netlist source is scaled with the drive and checked once" begin
        # a junction biased near its critical current by a current source
        # of the netlist, and pumped weakly: the continuation scales the
        # bias with the pump, as `setdrive!` scales a problem's drive, so a
        # stage at a fraction of the drive is the direct solve at that
        # fraction of both; and
        # the warning of a junction near its critical current comes once,
        # from the outcome, and not from every stage
        Lj = 1000e-12
        Ic = LjtoIc(Lj)
        biased(Ib) = Circuit([:p1 => Port(1; Z0 = 50.0), :l => Inductor(1e-9),
            :jj => JosephsonJunction(Lj), :c2 => Capacitor(1000e-15),
            :ib => CurrentSource(Ib)],
            [((:p1, 1), (:l, 1)), ((:l, 2), (:jj, 1), (:c2, 1), (:ib, 2)),
             ((:jj, 2), (:c2, 2), (:p1, 2), (:ib, 1), Ground)])
        wb = (2*pi*4.0e9,)
        pump(I) = [(mode = (1,), port = 1, current = I)]
        kw = (; dc = true, odd = true, even = true, keyedarrays = false)
        r = @test_logs (:warn,) hbnlsolve(wb, (8,), pump(1e-9),
            biased(0.995*Ic); method = Staged(s0 = 0.25), kw...)
        @test r.solverinfo.converged
        # one stage at a quarter of the drive, after which two solves leave
        # none short of full drive beside the evaluation of its point, which
        # the schedule returns
        quarter = @test_logs (:warn,) hbnlsolve(wb, (8,), pump(1e-9),
            biased(0.995*Ic); method = Staged(grids = [(8,)], s0 = 0.25,
                interiorrtol = 1e-12, maxattempts = 2), kw...)
        ref = hbnlsolve(wb, (8,), pump(0.25e-9), biased(0.25*0.995*Ic);
            method = Newton(), rtol = 1e-12, kw...)
        @test quarter.nodeflux ≈ ref.nodeflux rtol = 1e-8
    end

    @testset "guards" begin
        @test_throws ArgumentError hbnlsolve((w1,w2), (8,4), src, circuit,
            defs; dc = true, odd = true, even = true, method = Staged(grids = [(2,2), (4,2)]))
        @test_throws ArgumentError hbnlsolve((w1,w2), (8,4), src, circuit,
            defs; dc = true, odd = true, even = true, method = Staged(inner = Staged()))
        @test_throws ArgumentError hbnlsolve((w1,w2), (8,4), src, circuit,
            defs; dc = true, odd = true, even = true, method = Staged(s0 = 0.0))
        # the continuation warm starts its own stages and solves a system of
        # its own at each, so a start, and the system of one solve handed
        # back, are refused
        for kw in ((; x0 = zeros(ComplexF64, 4)), (; returnsystem = true),
                (; debugJacobian = true))
            @test_throws ArgumentError hbnlsolve((w1,w2), (8,4), src,
                circuit, defs; dc = true, odd = true, even = true,
                method = Staged(), kw...)
        end
        # and a start, by a `Staged` primary of a `Fallback` as well
        @test_throws ArgumentError hbnlsolve((w1,w2), (8,4), src, circuit,
            defs; dc = true, odd = true, even = true,
            method = Fallback(Staged(), NewtonKrylov()),
            x0 = zeros(ComplexF64, 4))
    end

    @testset "a spent schedule returns not converged" begin
        # two solves are one stage on the coarsest grid and the evaluation
        # of its point, which the stage keeps in reserve
        r = @test_logs (:warn,) match_mode=:any hbnlsolve(
            (w1,w2), (8,4), src, circuit, defs; dc = true, odd = true,
            even = true, method = Staged(maxattempts = 2))
        @test !r.solverinfo.converged
        st = r.solverinfo.stages
        @test length(st) == 2
        @test isnan(r.solverinfo.sourcefold)
        # what it returns is at the modes asked for, not at the coarse grid
        # of its last stage, with the operating point which a sensitivity
        # through it reads
        full = JosephsonCircuits.pumpmodeset((w1,w2), (8,4), (16,8);
            dc = true, odd = true, even = true)[1].modes
        @test r.modes == full
        @test st[1].grid != (8,4)
        @test st[end].action === :evaluate && st[end].grid == (8,4)
        o = hbnlsolve((w1,w2), (8,4), src, circuit, defs; dc = true,
            odd = true, even = true, method = Staged(maxattempts = 2),
            returnoperatingpoint = true, warnnotconverged = false)
        @test !o.solverinfo.converged
        @test o.modes == full
        @test o.operatingpoint.Nmodes == length(full)
        # the flag which silences a solve silences the schedule too; with
        # one solve no stage fits beside the evaluation, which takes the
        # cold start
        q = @test_logs min_level=Base.CoreLogging.Warn hbnlsolve(
            (w1,w2), (8,4), src, circuit, defs; dc = true, odd = true,
            even = true, method = Staged(maxattempts = 1), warnnotconverged = false)
        @test !q.solverinfo.converged
        @test only(q.solverinfo.stages).action === :evaluate
    end

    @testset "an evaluation is no root, whatever its residual" begin
        # the one Newton step of the budget takes a linear circuit to its
        # root at full drive, and the evaluation, which takes no step from
        # it, does not show it one; with no step, the cold start at no
        # drive is the root, its residual zero
        c = JosephsonCircuits.Circuit([(:p, 1, 0, JosephsonCircuits.Port(1; Z0 = 50.0)),
            (:l, 1, 0, JosephsonCircuits.Inductor(1e-9))])
        weak(I) = [(mode = (1,), port = 1, current = I)]
        m = Staged(s0 = 1.0, grids = [(1,)])
        r = @test_logs (:warn,) match_mode = :any hbnlsolve((2pi*5e9,),
            (1,), weak(1e-8), c; method = m, iterations = 1, rtol = 1e-6,
            keyedarrays = false)
        @test !r.solverinfo.converged
        @test [s.action for s in r.solverinfo.stages] == [:advance, :evaluate]
        @test !r.solverinfo.stages[end].accepted
        ref = hbnlsolve((2pi*5e9,), (1,), weak(1e-8), c; rtol = 1e-8,
            keyedarrays = false)
        @test isapprox(vec(r.nodeflux), vec(ref.nodeflux); rtol = 1e-6)
        z = hbnlsolve((2pi*5e9,), (1,), weak(0.0), c; method = m,
            iterations = 0, keyedarrays = false)
        @test z.solverinfo.converged
    end

end
