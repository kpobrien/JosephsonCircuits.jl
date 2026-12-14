using JosephsonCircuits
using LinearAlgebra
using Test

# each equation of a solve is held to its own currents, so an answer does
# not depend on the drive's size nor on what else the circuit holds
@testset verbose=true "residual scale" begin
    kw = (; keyedarrays = false, warnnotconverged = false)
    w = (2pi*4.75001e9,)
    jpa = Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(100e-15)),
        (:jj, 2, 0, JosephsonJunction(1000e-12)), (:c, 2, 0, Capacitor(1000e-15))]
    drive(I) = [(mode = (1,), port = 1, current = I)]
    pump(c, I; options...) = hbnlsolve(w, (4,), drive(I), Circuit(c); kw...,
        options...)
    flux(sol) = vec(sol.nodeflux)[1:4]
    reference = pump(jpa, 5.65e-9; rtol = 1e-13)
    @test reference.solverinfo.converged

    @testset "a weak drive is solved, not accepted at rest" begin
        # the response per ampere of a drive far below any fixed residual
        # level, against that of a drive in the linear regime
        linear = flux(pump(jpa, 1e-12; rtol = 1e-13))./1e-12
        for I in (1e-18, 1e-15), method in (Newton(), NewtonKrylov())
            sol = pump(jpa, I; method)
            @test sol.solverinfo.converged
            @test isapprox(flux(sol)./I, linear; rtol = 1e-6)
        end
    end

    @testset "an undriven low impedance port leaves the rest as it was" begin
        # a port of a nano-ohm on a node of its own, which carries no
        # current: the amplifier beside it is solved as it is alone
        for Z in (1e-9, 1e9)
            sol = pump(vcat(jpa, Any[(:p2, 3, 0, Port(2; Z0 = Z)),
                (:c3, 3, 0, Capacitor(1e-12))]), 5.65e-9)
            @test sol.solverinfo.converged
            @test isapprox(flux(sol), flux(reference); rtol = 1e-6)
        end
    end

    @testset "a strongly driven spectator excuses no other equation" begin
        # a junction biased just past its critical current has no static
        # solution, alone or beside a port driven with an ampere
        Lj = 1000e-12
        elements = [:p1 => Port(1; Z0 = 50.0), :l => Inductor(1e-9),
            :jj => JosephsonJunction(Lj), :c2 => Capacitor(1000e-15),
            :ib => CurrentSource((1 + 1e-10)*LjtoIc(Lj)),
            :p2 => Port(2; Z0 = 50.0), :l2 => Inductor(1e-9)]
        c = Circuit(elements, [((:p1, 1), (:l, 1)),
            ((:l, 2), (:jj, 1), (:c2, 1), (:ib, 2)), ((:p2, 1), (:l2, 1)),
            ((:jj, 2), (:c2, 2), (:p1, 2), (:ib, 1), (:p2, 2), (:l2, 2),
                Ground)])
        for I2 in (1e-12, 1.0)
            sol = hbnlsolve((2pi*4e9,), (2,), [(mode = (1,), port = 1,
                current = 1e-12), (mode = (1,), port = 2, current = I2)], c;
                dc = true, odd = true, even = true, kw...)
            @test !sol.solverinfo.converged
        end
    end

    @testset "a small resistor at a large voltage" begin
        # a microampere through an ohm into a megaohm port: the resistor's
        # two currents cancel to the source's, and the rows are judged
        # against them
        I, R, Z = 1e-6, 1.0, 1e6
        c = Circuit([(:p1, 2, 0, Port(1; Z0 = Z)), (:r, 1, 2, Resistor(R)),
            (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)),
            (:i, 0, 1, CurrentSource(I))])
        for method in (Newton(), NewtonKrylov())
            sol = hbnlsolve((2pi*5e9,), (1,), NamedTuple[], c; kw...,
                dc = true, odd = true, method)
            @test sol.solverinfo.converged
            @test isapprox(sol.dcnodevoltage, [I*(Z + R), I*Z]; rtol = 1e-8)
        end
    end

    @testset "a link whose rounding swamps the currents is refused" begin
        # a resonator whose capacitor and junction are joined by an element:
        # a small one leaves the resonator as it is, and one whose
        # admittance rounds the resonator's currents away is refused,
        # whatever the residual
        wp, src = (2pi*4.75001e9,), [(mode = (1,), port = 1, current = 0.00565e-6)]
        resonator(link...) = Circuit([(:p1, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(100e-15)),
            (:cj, 2, 0, Capacitor(1000e-15)), link...])
        ref = hbnlsolve(wp, (4,), src, resonator((:jj, 2, 0, JosephsonJunction(1e-9))); kw...)
        linked(e, method; k...) = hbnlsolve(wp, (4,), src,
            resonator((:jj, 3, 0, JosephsonJunction(1e-9)), (:link, 2, 3, e)); kw..., method, k...)
        for method in (Newton(), NewtonKrylov())
            for e in (Resistor(1e-6), Inductor(1e-18))
                sol = linked(e, method)
                @test sol.solverinfo.converged
                @test isapprox(sol.nodeflux[3:4], ref.nodeflux[3:4]; rtol = 1e-3)
            end
            for e in (Resistor(1e-12), Inductor(1e-21))
                sol = @test_logs (:warn,) match_mode = :any linked(e, method; warnnotconverged = true)
                @test !sol.solverinfo.converged
                @test sol.solverinfo.stages[end].reason === :precision
            end
        end
    end

    @testset "a floating inductor beside resistors" begin
        # an inductor between two nodes, beside resistors, the pair grounded
        # through a resistor: the gauge unknown of the pair takes up the
        # residual the other node is allowed
        I, Rg = 7.9e-7, 4.8e7
        c = Circuit([(:p, 1, 0, Port(1; termination = nothing)), (:c1, 1, 0, Capacitor(1e-12)),
            (:c2, 2, 0, Capacitor(1e-12)), (:r3, 2, 1, Resistor(1.5e7)), (:r4, 1, 2, Resistor(4.8e11)),
            (:l, 1, 2, Inductor(1e-9)), (:rg, 2, 0, Resistor(Rg)), (:i, 0, 2, CurrentSource(I))])
        sol = hbnlsolve((2pi*5e9,), (1,), NamedTuple[], c; kw..., dc = true, odd = true,
            method = NewtonKrylov())
        @test sol.solverinfo.converged
        @test isapprox(sol.dcnodevoltage, [I*Rg, I*Rg]; rtol = 1e-8)
    end

    @testset "a part at rest beside a biased network" begin
        # a two port block joins a biased resistor network to nodes without
        # current, whose own terms vanish: they end at the rounding of the
        # currents beside them, with the closed form's voltages
        I, R3, R4 = 1e-9, 47.0, 330.0
        V3 = I/(1/50 + 1/(R3 + R4))
        V4 = V3*R4/(R3 + R4)
        for S in ([0.11 -0.23; 0.07 0.19], [-0.13 0.21; 0.28 -0.05], [0.2 0.1; -0.15 0.25]),
                R12 in (22.0, 150.0, 810.0), method in (Newton(), NewtonKrylov())
            c = Circuit([(:b, 4, 5, 2, 0, ScatteringParameters(S; zref = 50.0, grounded = false)),
                (:r12, 2, 1, Resistor(R12)), (:r4, 4, 0, Resistor(R4)), (:r5, 1, 0, Resistor(75.0)),
                (:p1, 3, 0, Port(1; Z0 = 50.0)), (:r3, 3, 4, Resistor(R3)), (:i, 0, 3, CurrentSource(I)),
                [(Symbol(:c, k), k, 0, Capacitor(1e-13)) for k in 1:5]...])
            sol = hbnlsolve((2pi*5e9,), (1,), NamedTuple[], c; kw..., dc = true, odd = true, method)
            @test sol.solverinfo.converged
            @test isapprox(sol.dcnodevoltage, [0, 0, V3, V4, V4]; rtol = 1e-8)
        end
    end

    @testset "a junction past its critical current beside a biased part" begin
        # a junction between two capacitors, whose source exceeds its
        # critical current, has no periodic state, whatever voltage stands
        # at a port nothing joins to it; below it the phase is the arcsine
        Ic = 1e-6
        biased(x, I) = Circuit([(:p, 3, 0, Port(1)), (:is, 0, 3, CurrentSource(I)),
            (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)),
            (:j, 1, 2, JosephsonJunction(IctoLj(Ic))), (:ib, 1, 2, CurrentSource(x*Ic))])
        for method in (Newton(), NewtonKrylov())
            solve(x, I) = hbnlsolve((2pi*5e9,), (1,), NamedTuple[], biased(x, I); kw..., dc = true, odd = true, method)
            for (x, I) in ((1.001, 0.0), (1.001, 1e-4), (1.01, 1e-3))
                @test !solve(x, I).solverinfo.converged
            end
            sol = solve(0.9, 1e-3)
            @test sol.solverinfo.converged
            @test isapprox(abs(sol.nodeflux[1] - sol.nodeflux[3]), asin(0.9); rtol = 1e-7)
        end
    end

    @testset "the ratio of a vector to an idle equation's tolerance" begin
        # a floating resistor carries no direct current, so its equation
        # has no tolerance: no residual there is within it
        c = Circuit([(:p, 1, 0, Port(1)), (:i, 0, 1, CurrentSource(1e-6)), (:r, 2, 0, Resistor(50.0))])
        h = hbnlsolve((2pi*5e9,), (1,), NamedTuple[], c; kw..., dc = true, odd = true,
            method = NewtonKrylov(), returnsystem = true)
        u = zeros(JosephsonCircuits.canonicaldim(h.canonicalwork.layout))
        JosephsonCircuits.rowverdict(h.scale, u, u)
        @test iszero(JosephsonCircuits.rowratio(h.scale, u))
    end

    @testset "a start of no residual is held to its resolution" begin
        # an inductor too small to resolve dangles from a grounded one: the
        # rounded equations hold exactly at a flux of one, where the
        # circuit's is the source's times the grounded inductance, 0.8
        L, link = 2.0^-30, 2.0^-82
        wl, I = 50/L, JosephsonCircuits.phi0/(exp(log(50.0))/exp(log(50/L)))
        c = Circuit([(:p, 1, 0, Port(1; Z0 = 50.0, termination = nothing)),
            (:l, 1, 0, Inductor(L/1.25)), (:link, 1, 2, Inductor(link))])
        for method in (Newton(), NewtonKrylov()), x0 in (nothing, ComplexF64[1, 1])
            sol = hbnlsolve((wl,), (1,), [(mode = (1,), port = 1, current = I)], c; kw..., method, x0)
            @test !sol.solverinfo.converged
            @test sol.solverinfo.stages[end].reason === :precision
        end
    end

    @testset "a part the pump cancels in ends at its rounding" begin
        # a SQUID of two arms biased through couplings of opposite sign
        # leaves its signal node, and the matching network behind it,
        # with the rounding of the arms' currents: the iteration ends
        # where no step decreases the residual further, as the direct
        # method does
        Lj, L1, L2, L3, Lb, K = IctoLj(16e-6), 2.6e-12, 8.0e-12, 5e-12, 60e-12, 5/12
        snake() = Circuit([(:rung0, 1, 2, Inductor(L1)), (:j, 1, 3, JosephsonJunction(Lj)),
            (:l, 2, 4, Inductor(L2)), (:rung, 3, 4, Inductor(L1))];
            pins = [1 => (:j, 1), 2 => (:l, 2)])
        squid = Circuit(Any[(:a1, 1, 2, snake()), (:l3a, 2, 3, Inductor(L3)),
            (:a2, 3, 4, snake()), (:lba, 4, 0, Inductor(Lb)),
            (:b1, 1, 5, snake()), (:l3b, 5, 6, Inductor(L3)),
            (:b2, 6, 7, snake()), (:lbb, 7, 0, Inductor(Lb)),
            (:p2, 8, 0, Port(2; Z0 = 50.0)), (:lb1, 8, 9, Inductor(Lb)),
            (:lb2, 9, 0, Inductor(Lb)), (:kb1, :lba, :lb1, MutualInductor(K)),
            (:kb2, :lbb, :lb2, MutualInductor(-K))]; pins = [1 => (:a1, 1)])
        c = Circuit([(:x1, 1, squid), (:c1, 1, 0, Capacitor(6.607e-12)),
            (:c6, 1, 2, Capacitor(0.743e-12)), (:plcc, 2, 0, Capacitor(0.654e-12)),
            (:plcl, 2, 0, Inductor(0.650e-9)), (:c7, 2, 3, Capacitor(0.265e-12)),
            (:l22, 3, 0, Inductor(1.320e-9)), (:p1, 3, 0, Port(1; Z0 = 50.0))])
        sources = [(mode = (0,), port = 2, current = 0.5375e-3),
            (mode = (1,), port = 2, current = 0.103e-3)]
        sols = [hbnlsolve((2pi*9.85e9,), (8,), sources, c; dc = true, odd = true,
            even = true, method, kw...) for method in (NewtonKrylov(), Newton())]
        @test all(sol -> sol.solverinfo.converged, sols)
        @test isapprox(sols[1].nodeflux, sols[2].nodeflux; rtol = 1e-6)
    end
end
