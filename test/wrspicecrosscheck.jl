using JosephsonCircuits
using Test
using XicTools_jll

# The transient against WRSPICE, where its executable is available: the
# same problem stepped by the package and run through the simulator, and
# the traces, the phases and the demodulation compared. Each solver's
# error is estimated by step refinement, WRSPICE's from a run at half its
# dphimax on half the grid, which also halves the step of the piecewise
# linear drive it is given, and the package's from a solve at half its
# step. Each converges at first order or faster (WRSPICE at first order,
# the package at fourth), so the error of a coarse run is at most twice
# its difference from the fine one; a comparison is held to twice the
# sum of the two estimates, which leaves room for the subgap loss of the
# jj model, which no refinement moves and is far smaller.
maxdiff(a, b) = maximum(abs, a .- b)
# the bound on the difference of the two solvers in the quantity `read`
# takes from a solution
function crossbound(read, native, finer, spice, spicefiner)
    return 2*2*(maxdiff(read(spice), read(spicefiner)) + maxdiff(read(native), read(finer)))
end
# the junction phases of a solve of the package on its grid, from the
# recorded node fluxes, as WRSPICE reports them
gridphases(sol) = Matrix(JosephsonCircuits.transientsystem(sol.problem, sol.dt, LobattoIIIA(),
    JosephsonCircuits.CPU(), JosephsonCircuits.KLUFactorization()).RJ)*sol.flux
@testset "the transient against WRSPICE" begin
    JC = JosephsonCircuits
    if !XicTools_jll.is_available()
        @info "skipping the WRSPICE cross check; XicTools_jll provides no wrspice for this platform"
    else
        w = 2pi*5e9
        drive = t -> 1e-7*sin(w*t)*(1 - exp(-t/1e-9))
        ts = (0.0, 5e-9)

        @testset "a driven JPA" begin
            circuit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
                (:cc, 1, 2, Capacitor(100e-15)),
                (:jj, 2, 0, JosephsonJunction(1000e-12)),
                (:cj, 2, 0, Capacitor(1000e-15))])
            p = transientproblem(circuit; sources = [TransientSource(1, drive)])
            native = transientsolve(p, ts; dt = 1e-12, record = :states)
            finer = transientsolve(p, ts; dt = 0.5e-12, record = :states)
            spice = transientsolve(p, ts; dt = 1e-12, record = :phases,
                method = WRspice())
            spicefiner = transientsolve(p, ts; dt = 0.5e-12, record = :phases,
                method = WRspice(dphimax = 0.005))
            fine(a) = a[:, 1:2:end]
            @test spice.times == native.times
            @test isnothing(spice.flux)
            @test all(isnan, spice.finalflux)
            # so a WRSPICE solution is no state to continue from
            @test_throws ArgumentError transientstate(spice)
            # the port voltage trace and the outgoing wave, the package's
            # finer solve read on the coarse grid
            vb = crossbound(s -> s === finer || s === spicefiner ? fine(s.voltage) : s.voltage, native, finer, spice, spicefiner)
            @test maxdiff(native.voltage, spice.voltage) < vb
            ob = crossbound(s -> s === finer || s === spicefiner ? fine(s.outgoing) : s.outgoing, native, finer, spice, spicefiner)
            @test maxdiff(native.outgoing, spice.outgoing) < ob
            # the incident wave of a matched port is set by the drive
            # alone, so the two solvers agree to roundoff
            @test maximum(abs, native.incident .- spice.incident) <
                1e-12*maximum(abs, native.incident)
            # the junction phase from the phase node, in the package's
            # orientation: close to the package's and far from its
            # negation
            nphases = gridphases(native)
            @test size(spice.phases) == size(nphases)
            pb = crossbound(s -> s === native ? nphases : s === finer ? fine(gridphases(s)) : s === spicefiner ? fine(s.phases) : s.phases,
                native, finer, spice, spicefiner)
            @test maxdiff(nphases, spice.phases) < pb
            @test maximum(abs, nphases .+ spice.phases) > maximum(abs, nphases)
            # the demodulated reflection agrees
            dn = transientdemodulate(native, 1, w)
            ds = transientdemodulate(spice, 1, w)
            @test abs(dn - ds) < crossbound(s -> transientdemodulate(s, 1, w), native, finer, spice, spicefiner)
            # the I/Q measurement reads the WRSPICE traces unchanged
            plan = transientiqplan(spice, spice.times, [w]; duration = 1e-9)
            zn = transientiq(plan, native.outgoing)
            zs = transientiq(plan, spice.outgoing)
            @test maxdiff(zn, zs) < crossbound(s -> transientiq(plan, s === finer || s === spicefiner ? fine(s.outgoing) : s.outgoing),
                native, finer, spice, spicefiner)
            # without a record of the phases none are kept
            @test isnothing(transientsolve(p, ts; dt = 1e-12,
                method = WRspice()).phases)
            # a decimated save is the same run printed less often
            sd = transientsolve(p, ts; dt = 1e-12, saveevery = 5,
                method = WRspice())
            @test sd.times == spice.times[1:5:end]
            # and counts the steps of its grid, as the package's rule does
            @test sd.stats.steps == spice.stats.steps == native.stats.steps
            @test maximum(abs, sd.voltage .- spice.voltage[:, 1:5:end]) <
                1e-4*maximum(abs, spice.voltage)
        end

        @testset "a shunt capacitor listed first and a net past the node count" begin
            # the same JPA with the junction's capacitor listed before it and
            # its node named 3 of three nets: the netlist takes the
            # capacitance wherever it is listed, and numbers the phase node
            # past the nets rather than onto one
            circuit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
                (:cc, 1, 3, Capacitor(100e-15)),
                (:cj, 3, 0, Capacitor(1000e-15)),
                (:jj, 3, 0, JosephsonJunction(1000e-12))])
            p = transientproblem(circuit; sources = [TransientSource(1, drive)])
            native = transientsolve(p, ts; dt = 1e-12, record = :states)
            finer = transientsolve(p, ts; dt = 0.5e-12, record = :states)
            spice = transientsolve(p, ts; dt = 1e-12, record = :phases,
                method = WRspice())
            spicefiner = transientsolve(p, ts; dt = 0.5e-12, record = :phases,
                method = WRspice(dphimax = 0.005))
            fine(a) = a[:, 1:2:end]
            @test maxdiff(native.voltage, spice.voltage) <
                crossbound(s -> s === finer || s === spicefiner ? fine(s.voltage) : s.voltage, native, finer, spice, spicefiner)
            nphases = gridphases(native)
            @test maxdiff(nphases, spice.phases) <
                crossbound(s -> s === native ? nphases : s === finer ? fine(gridphases(s)) : s === spicefiner ? fine(s.phases) : s.phases,
                    native, finer, spice, spicefiner)
        end

        @testset "a mismatched transmission line in front of a junction" begin
            # reflections bounce on the 100 ps line at 30 ohms between
            # the 50 ohm port and the junction; the package steps the
            # line by the method of characteristics and WRSPICE by its
            # lossless line element
            circuit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
                (:line, 1, 2, TransmissionLine(30.0, 0.1e-9*3e8; vp = 3e8)),
                (:cc, 2, 3, Capacitor(100e-15)),
                (:jj, 3, 0, JosephsonJunction(1000e-12)),
                (:cj, 3, 0, Capacitor(1000e-15))])
            p = transientproblem(circuit; sources = [TransientSource(1, drive)])
            native = transientsolve(p, ts; dt = 1e-12)
            finer = transientsolve(p, ts; dt = 0.5e-12)
            spice = transientsolve(p, ts; dt = 1e-12, method = WRspice())
            spicefiner = transientsolve(p, ts; dt = 0.5e-12, method = WRspice(dphimax = 0.005))
            fine(a) = a[:, 1:2:end]
            for q in (:voltage, :outgoing)
                @test maxdiff(getproperty(native, q), getproperty(spice, q)) <
                    crossbound(s -> s === finer || s === spicefiner ? fine(getproperty(s, q)) : getproperty(s, q), native, finer, spice, spicefiner)
            end
            dn = transientdemodulate(native, 1, w)
            ds = transientdemodulate(spice, 1, w)
            @test abs(dn - ds) < crossbound(s -> transientdemodulate(s, 1, w), native, finer, spice, spicefiner)
        end

        @testset "junction orientations, a bias and a named source" begin
            # one junction written against the branch orientation, one
            # junction between two unearthed nodes, and a ramped current
            # through a named source
            circuit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)),
                (:cc, 1, 2, Capacitor(100e-15)),
                (:jj1, 2, 3, JosephsonJunction(500e-12)),
                (:cj1, 2, 3, Capacitor(300e-15)),
                (:jj2, 3, 0, JosephsonJunction(500e-12)),
                (:cj2, 3, 0, Capacitor(1000e-15)),
                (:ib, 2, 0, CurrentSource(0.0))])
            p = transientproblem(circuit; sources = [TransientSource(1, drive),
                TransientSource(:ib, t -> 2e-8*(1 - exp(-t/1e-9)))])
            native = transientsolve(p, ts; dt = 1e-12, record = :states)
            finer = transientsolve(p, ts; dt = 0.5e-12, record = :states)
            spice = transientsolve(p, ts; dt = 1e-12, record = :phases,
                method = WRspice())
            spicefiner = transientsolve(p, ts; dt = 0.5e-12, record = :phases,
                method = WRspice(dphimax = 0.005))
            fine(a) = a[:, 1:2:end]
            @test size(spice.phases, 1) == 2
            nphases = gridphases(native)
            @test maxdiff(nphases, spice.phases) <
                crossbound(s -> s === native ? nphases : s === finer ? fine(gridphases(s)) : s === spicefiner ? fine(s.phases) : s.phases,
                    native, finer, spice, spicefiner)
            for r in axes(nphases, 1)
                @test maximum(abs, nphases[r, :] .+ spice.phases[r, :]) >
                    maximum(abs, nphases[r, :])
            end
            @test maxdiff(native.voltage, spice.voltage) <
                crossbound(s -> s === finer || s === spicefiner ? fine(s.voltage) : s.voltage, native, finer, spice, spicefiner)
        end
    end
end
