using JosephsonCircuits
using LinearAlgebra
using SparseArrays
using Test

@testset verbose=true "hbsolve" begin


    @testset "hbsolve-hbnlsolve comparison" begin

        rtol = 5e-17

        circuit, jpadefs = testjpacircuit()

        for tandelta in [0,1e-3]

            ws = 2*pi*4.74*1e9
            wp = 2*pi*4.75001*1e9
            Ip = 0.00565e-6
            Is = 1e-14
            circuitdefs = merge(jpadefs,
                Dict(:Cj => 1000.0e-15/(1+im*tandelta), :Ip => Ip))

            # linearized simulation, its pump current written as a
            # parameter, which the definitions resolve
            sources = [(mode=(1,),port=1,current=:Ip)]
            Npumpharmonics = (6,)
            Nmodulationharmonics = (6,)
            sol1 = hbsolve(ws, (wp,), sources, Nmodulationharmonics,
                Npumpharmonics, circuit, circuitdefs, rtol = rtol)
            S1ss = sol1.linearized.S((0,),1,(0,),1,1)
            S1is = sol1.linearized.S((-2,),1,(0,),1,1)

            # nonlinear simulation with (pump,signal) order
            w = (wp,ws)
            Nharmonics = (6,6)
            sources = [(mode=(1,0),port=1,current=Ip),(mode=(0,1),port=1,current=Is)]
            sol2 = hbnlsolve(w, Nharmonics, sources, circuit, circuitdefs, rtol = rtol)
            S2ss = sol2.S((0,1),1,(0,1),1)
            S2is = sol2.S((2,-1),1,(0,1),1)

            # nonlinear simulation with (signal,pump) order
            w = (ws,wp)
            Nharmonics = (6,6)
            sources = [(mode=(0,1),port=1,current=Ip),(mode=(1,0),port=1,current=Is)]
            sol3 = hbnlsolve(w, Nharmonics, sources, circuit, circuitdefs, rtol = rtol)
            S3ss = sol3.S((1,0),1,(1,0),1)
            S3is = sol3.S((1,-2),1,(1,0),1)

            @test(isapprox(S1ss,S2ss))
            # conjugate the idler from this simulation since it has a positive
            # frequency  wi = 2wp - ws where wp > ws. it has a negative
            # frequency in the linearized simulation wi = ws - 2wp.
            @test(isapprox(S1is,conj(S2is)))
            @test(isapprox(S1ss,S3ss))
            # no need to conjugate the idler here since both have negative
            # frequencies.
            @test(isapprox(S1is,S3is))
        end

    end

    # the default pump solve, whose preconditioner factorizes in single
    # precision, against Newton's method with exact KLU steps: within the
    # `1e-5` the documentation of `Automatic` states for scattering
    # parameters near the pump limit, at the operating point of the
    # documentation's JPA (13 dB) and at a stronger pump near its limit
    # (27 dB)
    @testset "the default pump solve within its documented accuracy" begin
        circuit, jpadefs = testjpacircuit()
        ws = 2pi .* (4.7:0.05:4.8) .* 1e9
        for Ip in (0.00565e-6, 1.02*0.00565e-6)
            src = [(mode = (1,), port = 1, current = Ip)]
            d = hbsolve(ws, (2pi*4.75001e9,), src, (8,), (16,), circuit, jpadefs;
                keyedarrays = false)
            e = hbsolve(ws, (2pi*4.75001e9,), src, (8,), (16,), circuit, jpadefs;
                keyedarrays = false, method = Newton())
            @test d.nonlinear.solverinfo.converged && e.nonlinear.solverinfo.converged
            S, Se = d.linearized.S, e.linearized.S
            @test maximum(abs.(S .- Se)) <= 1e-5*maximum(abs.(Se))
        end
    end

    @testset "uncommon options give the same numbers" begin

        circuit, circuitdefs = testjpacircuit()
        ws = 2*pi*(4.5:0.05:5.0)*1e9
        wp = (2*pi*4.75001*1e9,)
        sources = [(mode=(1,),port=1,current=0.00565e-6)]

        base = hbsolve(ws, wp, sources, (8,), (16,), circuit, circuitdefs;
            rtol = 1e-12, returnnodeflux = true, returnvoltage = true,
            keyedarrays = false)
        # four batches and every output flag the other way round must give
        # the same numbers where both computed them, and nothing where they
        # were not asked for
        other = hbsolve(ws, wp, sources, (8,), (16,), circuit, circuitdefs;
            rtol = 1e-12, returnS = false,
            returnSnoise = true, returnQE = false, returnnodeflux = true,
            returnnodefluxadjoint = true, returnCM = false,
            returnvoltage = true, returnvoltageadjoint = true,
            returnSsensitivity = true, sensitivitynames = ["C1"],
            nbatches = 4, keyedarrays = false)
        @test isempty(other.linearized.QE)
        @test isempty(other.linearized.S)
        @test isempty(other.linearized.CM)
        @test isempty(other.linearized.Snoise)      # a lossless circuit
        @test isapprox(other.nonlinear.nodeflux, base.nonlinear.nodeflux;
            rtol = 1e-10)
        @test isapprox(other.linearized.nodeflux, base.linearized.nodeflux;
            rtol = 1e-10)
        @test isapprox(other.linearized.voltage, base.linearized.voltage;
            rtol = 1e-10)
        @test size(other.linearized.Ssensitivity, 3) == 1
        @test all(isfinite, other.linearized.nodefluxadjoint)
    end

    @testset "hbsolve initial nodeflux" begin

        circuit = Any[]
        push!(circuit,("P1", "1", "0", Port(1; Z0 = :Rleft)))
        push!(circuit,("I1", "1", "0", CurrentSource(:Ipump)))
        push!(circuit,("L1", "1", "0", Inductor(:Lm)))
        push!(circuit,("K1", "L1", "L2", MutualInductor(:K1)))
        push!(circuit,("C1", "1", "2", Capacitor(:Cc)))
        push!(circuit,("L2", "2", "3", Inductor(:Lm)))
        push!(circuit,("Lj3", "3", "0", JosephsonJunction(:Lj)))
        push!(circuit,("Lj4", "2", "0", JosephsonJunction(:Lj)))
        push!(circuit,("C2", "2", "0", Capacitor(:Cj)))
        circuit = Circuit(circuit)
        circuitdefs = Dict{Symbol,Complex{Float64}}(
            :Lj =>2000e-12,
            :Lm =>10e-12,
            :Cc => 200.0e-15,
            :Cj => 900e-15,
            :Rleft => 50.0,
            :Rright => 50.0,
            :Ipump => 1.0e-8,
            :K1 => 0.9,
        )

        Idc = 50e-5
        Ip=0.0001e-6
        wp=2*pi*5e9
        Npumpmodes = 2
        out1=hbnlsolve(
            (wp,),
            (Npumpmodes,),
            [
                (mode=(0,),port=1,current=Idc),
                (mode=(1,),port=1,current=Ip),
            ],
            circuit,circuitdefs;dc=true,odd=true,even=false)
        out2=hbnlsolve(
            (wp,),
            (Npumpmodes,),
            [
                (mode=(0,),port=1,current=Idc),
                (mode=(1,),port=1,current=Ip),
            ],
            circuit,circuitdefs;dc=true,odd=true,even=false,
            x0 = out1.nodeflux[:]);
        @test isapprox(out1.nodeflux[:],out2.nodeflux[:])
        # it starts at the point it was handed, which meets the tolerance,
        # and the one step from it shows it a root
        @test out2.solverinfo.initialresidual < 1e-8
        @test out2.solverinfo.stages[end].iterations == 1
    end


    @testset verbose=true "hbsolve return flags" begin

        circuit, jpadefs = testjpacircuit()
        circuitdefs = merge(jpadefs, Dict(:Cj => 1000.0e-15/(1+1e-3im)))

        ws = 2*pi*(4.5:0.5:5.0)*1e9
        wp = (2*pi*4.75001*1e9,)
        Ip = 0.00565e-6
        sources = [(mode=(1,),port=1,current=Ip)]
        Npumpharmonics = (16,)
        Nmodulationharmonics = (8,)

        # these are all of the returns we will examine
        flags = ["S","Snoise","QE","CM","nodeflux","voltage","nodefluxadjoint","voltageadjoint",
            "Ssensitivity"]

        # set all of the flags to be true
        returnflags = NamedTuple([(Symbol("return"*flags[i])=>true) for i in 1:length(flags)])
        solalltrue = hbsolve(ws, wp, sources, Nmodulationharmonics,
            Npumpharmonics, circuit, circuitdefs;returnflags...);

        # every flag false leaves every output empty
        returnflags = NamedTuple([(Symbol("return"*flags[i])=>false) for i in 1:length(flags)])
        solallfalse = hbsolve(ws, wp, sources, Nmodulationharmonics,
            Npumpharmonics, circuit, circuitdefs;returnflags...);
        for k in 1:length(flags)
            @test isempty(getfield(solallfalse.linearized, Symbol(flags[k])))
        end

        # one flag true at a time, for the two outputs which need more than
        # the forward solve (the noise channels and the adjoint solve, and
        # the sensitivity contraction): the same numbers as with every flag
        # true, and nothing else
        for j in (findfirst(==("Snoise"), flags), findfirst(==("Ssensitivity"), flags))
            # set one of the flags to be true and the rest false
            returnflags = NamedTuple([(Symbol("return"*flags[i])=>ifelse(i==j,true,false)) for i in 1:length(flags)])
            sol = hbsolve(ws, wp, sources, Nmodulationharmonics,
                Npumpharmonics, circuit, circuitdefs;returnflags...);

            # loop over all of the flags and check if the returned value when all of the flags
            # are true is the same as when only the selected flag is true. check that the returned
            # values for the false flags are empty.
            for k in 1:length(flags)
                # compare whether the all flags true return value is the same as when only
                # one flag is true
                if k == j
                    result = @test(isapprox(
                        getfield(solalltrue.linearized, Symbol(flags[k])),
                        getfield(sol.linearized, Symbol(flags[k])),
                        )
                    )
                    if result isa Test.Fail
                        println("",flags[k]," is not correct when ","return"*flags[j]," = true")
                    end
                # check that the rest of the return values are empty.
                else
                    result = @test(isempty(getfield(sol.linearized, Symbol(flags[k]))))
                    if result isa Test.Fail
                        println("",flags[k]," is not empty when ","return"*flags[j]," = true")
                    end
                end
            end
        end
    end

    @testset verbose=true "hbnlsolve stops at its iteration budget" begin

        circuit, circuitdefs = testjpacircuit()
        wp = 2*pi*4.75001*1e9
        Ip = 0.00565e-6
        Nsignalmodes = 8
        Npumpmodes = 8

        w = (wp,)
        Nharmonics = (2*Npumpmodes,)
        sources = ((mode=(1,),port=1,current=Ip),)

        r = @test_logs (:warn,) match_mode=:any hbnlsolve(w, Nharmonics,
            sources, circuit, circuitdefs, iterations = 1)
        @test !r.solverinfo.converged
        @test r.solverinfo.stages[end].reason == :iterations
    end

    @testset "hbnlsolve simple testcase" begin

        circuit = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0))])
        circuitdefs = Dict()
        Idc = 50e-5
        Ip = 1.0e-6
        wp=2*pi*5.0*1e9
        Npumpmodes = 1
        out=hbnlsolve(
            (wp,),
            (Npumpmodes,),
            [
        #         (mode=(0,),port=1,current=Idc),
                (mode=(1,),port=1,current=Ip),
            ],
            circuit,circuitdefs;dc=false,odd=true,even=false)
        @test isapprox(im*out.nodeflux[1]*wp*JosephsonCircuits.phi0/(50),Ip)

    end

    @testset "hbnlsolve simple testcase dc" begin

        # a port and resistor with no inductive path to ground: a nodal
        # system matrix with a DC mode would be structurally singular, but
        # with the modified nodal analysis formulation the DC node flux is
        # gauge fixed and the circuit solves exactly.
        circuit = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0))])
        circuitdefs = Dict()
        Idc = 50e-5
        Ip = 1.0e-6
        wp=2*pi*5.0*1e9
        Npumpmodes = 1

        out = JosephsonCircuits.hbnlsolve(
            (wp,),
            (Npumpmodes,),
            [
                (mode=(1,),port=1,current=Ip),
            ],
            circuit,circuitdefs;dc=true,odd=true,even=false)
        @test out.solverinfo.converged
        @test isapprox(out.nodeflux[1], 0.0, atol = 1e-15)
        @test isapprox(im*out.nodeflux[2]*wp*JosephsonCircuits.phi0/(50),Ip)
    end

    @testset "a relative tolerance with and without gauge rows" begin
        # a solve which meets `rtol` is converged whether or not a zero
        # frequency mode adds gauge rows
        circuit, defs = testjpacircuit()
        src = [(mode = (1,), port = 1, current = 1e-8)]
        for dc in (false, true)
            r = @test_logs min_level=Base.CoreLogging.Warn hbnlsolve(
                (2*pi*4.75e9,), (8,), src, circuit, defs; dc, even = true,
                rtol = 0.5, keyedarrays = false)
            @test r.solverinfo.converged
        end
    end

    @testset "undefined component values" begin

        # a name the circuit definitions do not give fails immediately
        # with an ArgumentError naming the component and the name, rather
        # than downstream.
        Rv, Ccv, Ljv, Cjv = :Rv, :Ccv, :Ljv, :Cjv
        circuit = Circuit([("P1", "1", "0", Port(1; Z0 = Rv)),("C1", "1", "2", Capacitor(Ccv)),
            ("Lj1", "2", "0", JosephsonJunction(Ljv)),("C2", "2", "0", Capacitor(Cjv))])
        circuitdefs = Dict(Ljv=>1000.0e-12, Cjv=>1000.0e-15, Rv=>50.0)
        wp = (2*pi*4.75001*1e9,)
        sources = [(mode=(1,),port=1,current=0.00565e-6)]
        err = try
            JosephsonCircuits.hbsolve(2*pi*(4.5:0.1:5.0)*1e9, wp, sources,
                (2,), (2,), circuit, circuitdefs)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("C1", sprint(showerror, err))
        @test occursin("Ccv", sprint(showerror, err))
        @test occursin("circuitdefs", sprint(showerror, err))

        # the same check protects hblinsolve directly
        err2 = try
            JosephsonCircuits.hblinsolve(2*pi*(4.5:0.1:5.0)*1e9, circuit,
                circuitdefs)
            nothing
        catch e
            e
        end
        @test err2 isa ArgumentError
        @test occursin("Ccv", sprint(showerror, err2))

    end

    @testset "a value written as a closure of the frequency" begin
        # a port whose reference impedance is a closure of the frequency:
        # without a pump each signal frequency is its only mode, so the
        # sweep must be the circuit with the impedance fixed at each
        # frequency in turn
        wp = (2*pi*4.75001*1e9,)
        ws = 2*pi*(4.5:0.1:5.0)*1e9
        sources = [(mode=(1,),port=1,current=0.00565e-6)]
        law(w) = 50.0*(1 + (w/1e11)^2)
        port(z) = Circuit([("P1", "1", "0", Port(1; Z0 = z)),
            ("C1", "1", "2", Capacitor(100.0e-15)),
            ("L1", "2", "0", Inductor(1000.0e-12)),
            ("C2", "2", "0", Capacitor(1000.0e-15))])
        Sfun = hblinsolve(ws, port(FrequencyDependent(law));
            keyedarrays = false).S
        for (i, w) in enumerate(ws)
            @test hblinsolve([w], port(law(w)); keyedarrays = false).S[:, :, 1] ≈
                Sfun[:, :, i] rtol = 1e-12
        end

        # a lossy capacitor is a noise channel however its value is
        # written: as a plain complex number, or as a frequency dependent
        # closure. The imaginary part is only visible once the value is
        # resolved at a frequency, so both must resolve before the
        # channels are chosen.
        lossy(v) = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0)),
            ("C1", "1", "2", Capacitor(v)),
            ("Lj1", "2", "0", JosephsonJunction(1000.0e-12)),
            ("C2", "2", "0", Capacitor(500.0e-15))])
        C0, tand = 100.0e-15, 1e-3
        outs = (hbsolve(ws, wp, sources, (2,), (8,), lossy(C0*(1 - im*tand)),
                    Dict(); keyedarrays = false),
            hbsolve(ws, wp, sources, (2,), (8,),
                lossy(FrequencyDependent(w -> C0*(1 - im*tand))), Dict();
                keyedarrays = false))
        for o in outs
            @test [o.linearized.componentnames[i]
                for i in o.linearized.noiseportimpedanceindices] == ["C1"]
            @test isapprox(o.linearized.QE, first(outs).linearized.QE,
                rtol = 1e-12)
            @test o.linearized.QE[1,1,1] < o.linearized.QEideal[1,1,1]
        end

        # the pump solve evaluates each function once at each of its two
        # modes, w and 3w, for the capacitances, conductances and inverse
        # inductances together
        counted(f) = (n = Ref(0); (FrequencyDependent(w -> (n[] += 1; f(w))), n))
        (cf, nc), (rf, nr), (lf, nl) = counted(w -> 100e-15), counted(w -> 2e4), counted(w -> 2e-9)
        threekinds = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:cc, 1, 2, Capacitor(cf)),
            (:jj, 2, 0, JosephsonJunction(1000e-12)), (:r, 2, 0, Resistor(rf)),
            (:l, 2, 3, Inductor(lf)), (:c3, 3, 0, Capacitor(200e-15))])
        hbnlsolve(wp, (4,), sources, threekinds, Dict(); keyedarrays = false)
        @test (nc[], nr[], nl[]) == (2, 2, 2)
    end

    @testset "calcsources errors" begin

        modes = [(0,), (1,)]
        portindices = [1]
        portnumbers = [1]
        nodeindices = [2 2 2 2 0 2 3 4 3 3; 1 1 1 1 0 3 4 1 1 1]
        edge2indexdict = Dict((1, 2) => 1, (3, 1) => 2, (1, 3) => 2, (4, 1) => 3, (2, 1) => 1, (1, 4) => 3, (3, 4) => 4, (4, 3) => 4)
        Lscale = 1.005e-9 + 0.0im
        Nnodes = 4
        Nbranches = 4
        Nmodes = 2

        # current source for non-existent port
        sources = [(mode = (0,), port = 1, current = 0.0005), (mode = (1,), port = 2, current = 1.0e-10)]
        @test_throws(
            ArgumentError("Source port 2 not found."),
            JosephsonCircuits.calcsources(modes, sources, portindices, portnumbers,
                nodeindices, edge2indexdict, Lscale, Nnodes, Nbranches, Nmodes))

        # current source for non-existent mode
        sources = [(mode = (0,), port = 1, current = 0.0005), (mode = (2,), port = 1, current = 1.0e-10)]
        @test_throws(
            ArgumentError("Source mode (2,) is not among the retained modes; the truncation (`Nharmonics`, `maxintermodorder`, `dc`, `odd`, `even`, `frequencywindow`) removed it."),
            JosephsonCircuits.calcsources(modes, sources, portindices, portnumbers,
                nodeindices, edge2indexdict, Lscale, Nnodes, Nbranches, Nmodes))

        # a direct current with a phase is refused rather than stamped
        # without its imaginary part
        sources = [(mode = (0,), port = 1, current = 0.0005im), (mode = (1,), port = 1, current = 1.0e-10)]
        @test_throws ArgumentError JosephsonCircuits.calcsources(modes,
            sources, portindices, portnumbers, nodeindices, edge2indexdict,
            Lscale, Nnodes, Nbranches, Nmodes)
        sources = [(mode = (0,), port = 1, current = 0.0005 + 0.0im), (mode = (1,), port = 1, current = 1.0e-10im)]
        @test JosephsonCircuits.calcsources(modes, sources, portindices,
            portnumbers, nodeindices, edge2indexdict, Lscale, Nnodes,
            Nbranches, Nmodes) isa AbstractVector

    end

    @testset "a port source drives the port's first terminal" begin
        # a direct current into a floating port between the junction's node
        # and an inductor to ground, beside a current source of the same
        # current into the junction's node: the junction carries both or
        # neither as the port is written, and the inductor returns the
        # port's current, whether the other node sorts after the junction's
        # or before it
        phi0 = JosephsonCircuits.phi0
        Lj, L, I = 1e-9, 1e-9, 100e-9
        for other in (:z, Symbol("0b")), terminals in ((:a, other), (other, :a))
            c = Circuit([(:p, terminals..., Port(1)),
                (:ib, 0, :a, CurrentSource(I)),
                (:j, :a, 0, JosephsonJunction(Lj)),
                (:l, other, 0, Inductor(L)), (:c, :a, 0, Capacitor(1e-12))])
            nl = hbnlsolve((2pi*5e9,), (1,), [(mode = (0,), port = 1, current = I)],
                c; dc = true, rtol = 1e-12, keyedarrays = false)
            names = compile(c).nodenames
            flux = reshape(real.(nl.nodeflux), length(nl.modes), :)
            phase(n) = flux[findfirst(==((0,)), nl.modes), findfirst(==(String(n)), names) - 1]
            into = terminals[1] == :a ? 1 : -1
            @test phase(:a) ≈ (into == 1 ? asin(2I*Lj/phi0) : 0.0) atol = 1e-10
            @test phase(other) ≈ -into*I*L/phi0 atol = 1e-10
        end
    end

    # The adjoint solutions the noise, quantum efficiency and commutation
    # relation calculations require are the solutions of the linearized
    # system with the complex conjugate of the pump modulation matrix. That
    # system is a diagonal similarity transformation of the transposed
    # forward system, so hblinsolve obtains the adjoint solutions with a
    # transposed solve on the factorization of the forward system instead of
    # assembling and factorizing the conjugated pump matrix at every signal
    # frequency. These tests check the similarity relation and the
    # equivalence of the two solve strategies.
    @testset verbose=true "hblinsolve adjoint solve" begin

        Rleft, Rright, Cc, Lj, Cj, Lla, Llb, Kab = :Rleft, :Rright, :Cc, :Lj, :Cj, :Lla, :Llb, :Kab

        # a JPA: one port
        circuitjpa, circuitdefsjpa = testjpacircuit()

        # a lossy JPA: the complex capacitance adds a noise port, which is the
        # consumer of the adjoint solution we most care about here
        circuitdefsjpalossy = merge(circuitdefsjpa,
            Dict(:Cj => 1000.0e-15/(1+1e-3im)))

        # two ports and a mutually coupled inductor pair, which is promoted to
        # auxiliary branch currents as well. exercises both auxiliary blocks at
        # once, with the coupling coefficient close to one.
        circuitmutual = Any[]
        push!(circuitmutual,("P1", "1", "0", Port(1; Z0 = Rleft)))
        push!(circuitmutual,("C1", "1", "2", Capacitor(Cc)))
        push!(circuitmutual,("Lj1", "2", "0", JosephsonJunction(Lj)))
        push!(circuitmutual,("C2", "2", "0", Capacitor(Cj)))
        push!(circuitmutual,("L1", "2", "0", Inductor(Lla)))
        push!(circuitmutual,("L2", "3", "0", Inductor(Llb)))
        push!(circuitmutual,("P2", "3", "0", Port(2; Z0 = Rright)))
        push!(circuitmutual,("K1", "L1", "L2", MutualInductor(Kab)))
        circuitmutual = Circuit(circuitmutual)
        circuitdefsmutual = Dict(Lj=>500.0e-12, Cc=>100.0e-15, Cj=>1000.0e-15,
            Lla=>300.0e-12, Llb=>300.0e-12, Rleft=>50.0, Rright=>50.0,
            Kab=>0.99)

        testcases = (
            ("single-tone JPA", (2*pi*4.75001e9,),
                [(mode=(1,),port=1,current=0.00565e-6)], (4,), (2,),
                circuitjpa, circuitdefsjpa),
            ("single-tone lossy JPA", (2*pi*4.75001e9,),
                [(mode=(1,),port=1,current=0.00565e-6)], (4,), (2,),
                circuitjpa, circuitdefsjpalossy),
            ("two-tone JPA", (2*pi*4.65001e9, 2*pi*4.85001e9),
                [(mode=(1,0),port=1,current=0.00565e-6*1.7),
                 (mode=(0,1),port=1,current=0.00565e-6*1.7)], (4,4), (2,2),
                circuitjpa, circuitdefsjpa),
            ("mutual inductor", (2*pi*4.75001e9,),
                [(mode=(1,),port=1,current=1.0e-6)], (4,), (2,),
                circuitmutual, circuitdefsmutual),
            )

        for (name, wp, sources, Npumpharmonics, Nmodulationharmonics, circuit,
                circuitdefs) in testcases
            @testset "$name" begin

                ws = 2*pi*[4.5e9, 4.75e9]

                # the pump operating point and the linearized system it defines
                nonlinear = hbnlsolve(wp, Npumpharmonics, sources, circuit,
                    circuitdefs; keyedarrays=false)
                psc = JosephsonCircuits.compile(circuit)
                signalfreq = JosephsonCircuits.truncfreqs(
                    JosephsonCircuits.calcfreqsdft(Nmodulationharmonics);
                    dc=true, odd=false, even=true, maxintermodorder=Inf)
                d = JosephsonCircuits.hblinsolve(ws, psc, circuitdefs,
                    signalfreq; nonlinear=nonlinear, debuglsys=true)
                lsys = d.lsys

                # the system with the pump modulation conjugated, assembled
                # as the forward one is
                conjugatedpump(lsys) = (c = deepcopy(lsys);
                    c.AoLjnmnzval .= conj.(c.AoLjnmnzval); c)
                # the diagonal of the similarity transformation is the
                # identity: resistors are node conductances rather than
                # promoted currents, and the rows of the promoted coupled
                # inductors are real and frequency independent, so the
                # conjugated pump system is the transpose of the forward one
                for wsi in ws
                    A = copy(lsys.Asparse)
                    Aconj = copy(lsys.Asparse)
                    wmodes = wsi .+ lsys.wpumpmodes
                    JosephsonCircuits.assemblesystemmatrix!(A, lsys, wmodes)
                    JosephsonCircuits.assemblesystemmatrix!(Aconj,
                        conjugatedpump(lsys), wmodes)
                    @test isapprox(Matrix(Aconj), Matrix(transpose(A)),
                        rtol = 1e-10, norm = v->maximum(abs,v))

                    # so the adjoint solutions are transposed solves on the
                    # forward system, in every row
                    xconj = Matrix(Aconj)\Matrix(d.bnm)
                    xtrans = Matrix(transpose(A))\Matrix(d.bnm)
                    @test isapprox(xconj, xtrans, rtol = 1e-8,
                        norm = v->maximum(abs,v))
                end

                # end to end: the transposed solve used by hblinsolve gives the
                # same adjoint node fluxes as an independent solve of the
                # conjugated pump system.
                sol = JosephsonCircuits.hblinsolve(ws, psc, circuitdefs,
                    signalfreq; nonlinear=nonlinear, keyedarrays=false,
                    returnnodefluxadjoint=true, returnSnoise=true, returnQE=true)
                for (i, wsi) in enumerate(ws)
                    Aconj = copy(lsys.Asparse)
                    JosephsonCircuits.assemblesystemmatrix!(Aconj,
                        conjugatedpump(lsys), wsi .+ lsys.wpumpmodes)
                    xconj = Matrix(Aconj)\Matrix(d.bnm)
                    @test isapprox(sol.nodefluxadjoint[:,:,i],
                        xconj[1:size(sol.nodefluxadjoint,1),:], rtol = 1e-8,
                        norm = v->maximum(abs,v))
                end
            end
        end
    end


    @testset verbose=true "scattering parameter sensitivities" begin
        @testset "integer component values" begin
            # a value written as an integer assembles in the floating point
            # storage its group takes, in the sensitivity stamps as in the
            # matrices, so a reciprocal never asks an integer to hold a
            # fraction
            mk(L, R) = Circuit([(:p, 1, 0, Port(1)), (:l, 1, 0, Inductor(L)),
                (:r, 1, 0, Resistor(R)), (:c, 1, 0, Capacitor(1e-12))])
            wsi = [2pi*5e9]
            si = hblinsolve(wsi, mk(2, 75); keyedarrays = false,
                sensitivitynames = ["l", "r"], returnSsensitivity = true)
            sf = hblinsolve(wsi, mk(2.0, 75.0); keyedarrays = false,
                sensitivitynames = ["l", "r"], returnSsensitivity = true)
            @test si.S == sf.S
            @test si.Ssensitivity == sf.Ssensitivity
            # and through the operating point of a pumped circuit
            jj(L) = Circuit([(:p, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(100e-15)),
                (:jj, 2, 0, JosephsonJunction(1e-9)), (:l, 2, 0, Inductor(L)),
                (:c, 2, 0, Capacitor(1e-12))])
            wpi = (2pi*4.75e9,); srci = [(mode = (1,), port = 1, current = 1e-8)]
            hi = hbsolve(wsi, wpi, srci, (1,), (2,), jj(1); keyedarrays = false,
                sensitivitynames = ["l"], returnSsensitivity = true)
            hf = hbsolve(wsi, wpi, srci, (1,), (2,), jj(1.0); keyedarrays = false,
                sensitivitynames = ["l"], returnSsensitivity = true)
            @test hi.linearized.Ssensitivity == hf.linearized.Ssensitivity
        end

        @testset "components are named as the frontend names them" begin
            # the typed frontend names a component with a symbol, so the
            # sensitivity names take one as readily as a string
            c = Circuit([(:p, 1, 0, Port(1; termination = nothing)),
                (:l, 1, 0, Inductor(2.0)), (:r, 1, 0, Resistor(50.0)),
                (:c, 1, 0, Capacitor(1e-12))])
            ws1 = [2pi*5e9]
            bystring = hblinsolve(ws1, c; keyedarrays = false,
                sensitivitynames = ["l", "r"], returnSsensitivity = true)
            bysymbol = hblinsolve(ws1, c; keyedarrays = false,
                sensitivitynames = [:l, :r], returnSsensitivity = true)
            @test bystring.Ssensitivity == bysymbol.Ssensitivity
            @test bystring.sensitivitynames == bysymbol.sensitivitynames
            # a name the circuit does not have is refused the same way by
            # every entry point, naming it
            wp1 = (2pi*4.75e9,); src1 = [(mode = (1,), port = 1, current = 1e-8)]
            for f in (() -> hblinsolve(ws1, c; sensitivitynames = [:nope],
                          returnSsensitivity = true),
                      () -> hbsolve(ws1, wp1, src1, (1,), (2,), c;
                          sensitivitynames = [:nope], returnSsensitivity = true),
                      () -> JosephsonCircuits.hbnlsolve(wp1, (2,), src1, c;
                          sensitivitynames = ["nope"]))
                e = try f(); nothing catch e; e end
                @test e isa ArgumentError
                @test occursin("nope", sprint(showerror, e))
            end
        end


        # dS/dr, the derivative of the scattering matrix with respect to a
        # relative perturbation of a component value at a fixed pump
        # operating point, against central finite differences. The pump
        # operating point is held fixed in the finite differences to match
        # the definition, by reusing one nonlinear solution while perturbing
        # the component values of the linearized solve.

        @testset "linear network" begin
            R1v, R2v, R3v, C1v, L1v, C2v = :R1v, :R2v, :R3v, :C1v, :L1v, :C2v
            circuit = Any[]
            push!(circuit,("P1", "1", "0", Port(1; Z0 = R1v)))
            push!(circuit,("C1", "1", "2", Capacitor(C1v))); push!(circuit,("L1", "2", "0", Inductor(L1v)))
            push!(circuit,("C2", "2", "0", Capacitor(C2v))); push!(circuit,("P2", "2", "0", Port(2; Z0 = R2v)))
            push!(circuit,("R3", "1", "2", Resistor(R3v)))
            circuit = Circuit(circuit)
            defs = Dict(R1v=>50.0, R2v=>50.0, R3v=>300.0, C1v=>100e-15,
                L1v=>1e-9, C2v=>200e-15)
            ws = 2*pi*[5.0e9, 7.0e9]
            names = ["C1","L1","C2","R3","P1/termination","P2/termination"]
            syms = Dict("C1"=>C1v,"L1"=>L1v,"C2"=>C2v,"R3"=>R3v,
                "P1/termination"=>R1v,"P2/termination"=>R2v)
            sol = hblinsolve(ws, circuit, defs; keyedarrays=false,
                sensitivitynames=names, returnSsensitivity=true)
            @test size(sol.Ssensitivity) ==
                (size(sol.S,1), size(sol.S,2), length(names), length(ws))
            h = 1e-6
            for (k, name) in enumerate(names)
                dp = copy(defs); dp[syms[name]] *= (1+h)
                dm = copy(defs); dm[syms[name]] *= (1-h)
                Sp = hblinsolve(ws, circuit, dp; keyedarrays=false).S
                Sm = hblinsolve(ws, circuit, dm; keyedarrays=false).S
                fd = (Sp .- Sm)./(2*h)
                for wi in eachindex(ws)
                    @test isapprox(sol.Ssensitivity[:,:,k,wi], fd[:,:,wi],
                        rtol = 1e-6, norm = v->maximum(abs,v))
                end
            end
        end

        @testset "pumped junction" begin
            circuit, defs = testjpacircuit()
            wp = (2*pi*4.75001e9,)
            sources = [(mode=(1,),port=1,current=0.00565e-6)]
            ws = 2*pi*[4.5e9, 4.75e9]
            names = ["C1","C2","Lj1","P1/termination"]
            syms = Dict("C1"=>:Cc,"C2"=>:Cj,"Lj1"=>:Lj,"P1/termination"=>:Rleft)

            sol = hbsolve(ws, wp, sources, (4,), (8,), circuit, defs;
                keyedarrays=false, sensitivitynames=names,
                returnSsensitivity=true,sensitivityoperatingpoint=false)

            # one nonlinear solution, reused so the operating point is fixed
            nonlinear = hbnlsolve(wp, (8,), sources, circuit, defs;
                keyedarrays=false)
            psc = JosephsonCircuits.compile(circuit)
            signalfreq = JosephsonCircuits.truncfreqs(
                JosephsonCircuits.calcfreqsdft((4,)); dc=true, odd=false,
                even=true, maxintermodorder=Inf)
            frozen(d) = JosephsonCircuits.hblinsolve(ws, psc, d,
                signalfreq; nonlinear=nonlinear, keyedarrays=false).S

            h = 1e-6
            for (k, name) in enumerate(names)
                dp = copy(defs); dp[syms[name]] *= (1+h)
                dm = copy(defs); dm[syms[name]] *= (1-h)
                fd = (frozen(dp) .- frozen(dm))./(2*h)
                for wi in eachindex(ws)
                    @test isapprox(sol.linearized.Ssensitivity[:,:,k,wi],
                        fd[:,:,wi], rtol = 1e-5, norm = v->maximum(abs,v))
                end
            end

            # keyed array output round trip
            solk = hbsolve(ws, wp, sources, (4,), (8,), circuit, defs;
                sensitivitynames=names, returnSsensitivity=true,
                sensitivityoperatingpoint=false)
            modes = collect(sol.linearized.modes)
            s0 = findfirst(==((0,)), modes)
            @test isapprox(
                solk.linearized.Ssensitivity(outputmode=(0,), outputport=1,
                    inputmode=(0,), inputport=1, component="Lj1",
                    freqindex=2),
                sol.linearized.Ssensitivity[s0,s0,3,2])
        end


        @testset "operating point shift" begin
            # the total derivative, including the shift of the pump operating
            # point, against central finite differences of the full solve, in
            # which the pump is re-solved. At this operating point the
            # operating point contribution is comparable to or larger than the
            # frozen pump term, so the two must differ substantially.
            circuit, defs = testjpacircuit()
            wp = (2*pi*4.75001e9,)
            sources = [(mode=(1,),port=1,current=0.00565e-6)]
            ws = 2*pi*[4.5e9, 4.75e9]
            names = ["C1","C2","Lj1","P1/termination"]
            syms = Dict("C1"=>:Cc,"C2"=>:Cj,"Lj1"=>:Lj,"P1/termination"=>:Rleft)
            solve(d; op=false) = hbsolve(ws, wp, sources, (4,), (8,),
                circuit, d; keyedarrays=false, rtol=1e-13,
                sensitivitynames=names, returnSsensitivity=true,
                sensitivityoperatingpoint=op)

            total = solve(defs; op=true)
            frozen = solve(defs; op=false)
            h = 1e-6
            for (k, name) in enumerate(names)
                dp = copy(defs); dp[syms[name]] *= (1+h)
                dm = copy(defs); dm[syms[name]] *= (1-h)
                fd = (solve(dp).linearized.S .- solve(dm).linearized.S)./(2*h)
                for wi in eachindex(ws)
                    @test isapprox(total.linearized.Ssensitivity[:,:,k,wi],
                        fd[:,:,wi], rtol = 1e-4, norm = v->maximum(abs,v))
                    # the frozen pump derivative is not the total derivative
                    @test !isapprox(frozen.linearized.Ssensitivity[:,:,k,wi],
                        fd[:,:,wi], rtol = 0.05, norm = v->maximum(abs,v))
                end
            end

            # the operating point is only retained when it is requested
            @test isnothing(hbnlsolve(wp, (16,), sources, circuit, defs;
                keyedarrays=false).operatingpoint)
            op = hbnlsolve(wp, (16,), sources, circuit, defs;
                keyedarrays=false, returnoperatingpoint=true).operatingpoint
            @test !isnothing(op.jacobian)
            @test size(op.jacobian,1) == size(op.jacobian,2)
            # the Jacobian is the exact real Jacobian, so it matches the
            # matrix free Jacobian-vector product at the converged solution
            JosephsonCircuits.setpoint!(op.sys, op.x)
            vr = randn(size(op.jacobian,1))
            Jvr = zeros(size(op.jacobian,1))
            JosephsonCircuits.jacobianvectorproduct!(Jvr, op.sys, vr)
            @test isapprox(Jvr, op.jacobian*vr, atol = 1e-8,
                norm = v->maximum(abs,v))

            # requesting the operating point shift without an operating point
            @test_throws ArgumentError JosephsonCircuits.hblinsolve(ws,
                circuit, defs; keyedarrays=false, sensitivitynames=["C1"],
                returnSsensitivity=true,
                sensitivityresidual=zeros(1,1))
        end


        @testset "reverse mode contraction" begin
            # The contribution of the operating point shift can be contracted
            # in either order. The reverse order pushes the output functional
            # through the transposed pump Jacobian once per output port mode
            # pair instead of contracting each component against the full
            # sparsity structure of the linearized system, so its cost is
            # independent of the number of components. The two must agree.
            Rl, Ljx, Cg, Cjx, Cg1v = :Rl, :Ljx, :Cg, :Cjx, :Cg1v
            Ncells = 3
            circuit = Any[]
            push!(circuit,("P1", "1", "0", Port(1; Z0 = Rl)))
            for i in 1:Ncells
                push!(circuit,("Lj$(i)", "$(i)", "$(i+1)", JosephsonJunction(Ljx)))
                push!(circuit,("Cj$(i)", "$(i)", "$(i+1)", Capacitor(Cjx)))
                push!(circuit,("Cg$(i)", "$(i+1)", "0", Capacitor(i == 1 ? Cg1v : Cg)))
            end
            push!(circuit,("P2", "$(Ncells+1)", "0", Port(2; Z0 = Rl)))
            circuit = Circuit(circuit)
            defs = Dict(Rl=>50.0, Ljx=>JosephsonCircuits.IctoLj(3.4e-6),
                Cg=>45e-15, Cg1v=>45e-15, Cjx=>55e-15)
            ws = 2*pi*[5.5e9, 6.4e9]
            names = ["Cg1","Cg2","Lj2","P1/termination"]

            # The transform of the pump harmonic grid is applied one
            # dimension at a time, so both orders work for any number of
            # pump tones. The two tone grid exercises a second dimension,
            # which holds the full range of harmonics rather than only the
            # non negative ones of the first.
            pumps = (
                ("one tone", (2*pi*6.0e9,),
                    [(mode=(1,),port=1,current=1.0e-6)], (4,), (8,)),
                ("two tone", (2*pi*5.9e9, 2*pi*6.1e9),
                    [(mode=(1,0),port=1,current=0.7e-6),
                     (mode=(0,1),port=1,current=0.7e-6)], (2,2), (3,3)),
                )

            for (label, wp, sources, Nsig, Npump) in pumps
                @testset "$label" begin
                    solve(d, m) = hbsolve(ws, wp, sources, Nsig, Npump,
                        circuit, d; keyedarrays=false, rtol=1e-13,
                        sensitivitynames=names, returnSsensitivity=true,
                        sensitivityoperatingpoint=true, sensitivitymode=m)

                    fwd = solve(defs, :forward)
                    rev = solve(defs, :reverse)
                    @test isapprox(fwd.linearized.Ssensitivity,
                        rev.linearized.Ssensitivity, rtol = 1e-10,
                        norm = v->maximum(abs,v))

                    # both orders against central finite differences of the
                    # full solve, in which the pump is re-solved
                    h = 1e-6
                    dp = copy(defs); dp[Cg1v] *= (1+h)
                    dm = copy(defs); dm[Cg1v] *= (1-h)
                    Sp = hbsolve(ws, wp, sources, Nsig, Npump, circuit, dp;
                        keyedarrays=false, rtol=1e-13).linearized.S
                    Sm = hbsolve(ws, wp, sources, Nsig, Npump, circuit, dm;
                        keyedarrays=false, rtol=1e-13).linearized.S
                    fd = (Sp .- Sm)./(2*h)
                    for wi in eachindex(ws)
                        for sol in (fwd, rev)
                            @test isapprox(
                                sol.linearized.Ssensitivity[:,:,1,wi],
                                fd[:,:,wi], rtol = 1e-4,
                                norm = v->maximum(abs,v))
                        end
                    end

                    # :auto agrees with whichever order it selects
                    @test isapprox(solve(defs, :auto).linearized.Ssensitivity,
                        fwd.linearized.Ssensitivity, rtol = 1e-10,
                        norm = v->maximum(abs,v))

                    # an unknown mode is rejected
                    @test_throws ArgumentError solve(defs, :sideways)
                end
            end
        end

        @testset "a single precision pump in either order" begin
            # the operating point is differentiated in double precision
            # whatever precision the pump was solved in, so the two orders
            # agree with each other to roundoff, and with a double precision
            # pump to what single precision holds of the point, amplified
            # near the gain peak
            circuit, defs = testjpacircuit()
            wp = (2*pi*4.75001e9,)
            sources = [(mode=(1,),port=1,current=0.00565e-6)]
            ws = 2*pi*[4.5e9, 4.75e9]
            whole(m; kw...) = hbsolve(ws, wp, sources, (2,), (8,), circuit,
                defs; keyedarrays=false, sensitivitynames=["C1", "Lj1"],
                returnSsensitivity=true, sensitivitymode=m, kw...)
            solve(m; kw...) = whole(m; kw...).linearized.Ssensitivity
            single(m) = whole(m; method = NewtonKrylov(precision = Float32))
            pumped = single(:forward)
            forward = pumped.linearized.Ssensitivity
            @test isapprox(single(:reverse).linearized.Ssensitivity, forward;
                rtol = 1e-10)
            @test isapprox(forward, solve(:forward); rtol = 1e-2)
            # the single precision pump is a root to the rounding of its
            # arithmetic, which its record says
            info = pumped.nonlinear.solverinfo
            @test info.converged && info.stages[end].reason === :floor
        end

        @testset "the reverse order allocates little per frequency" begin
            # the reverse order's innermost loops touch every time sample
            # of every junction for every pair of output modes at each
            # signal frequency, and a buffer whose type is not concrete
            # there boxes each element they touch, 16 bytes or more; the
            # solves of a frequency allocate a byte or two per element
            n = 8
            circuit, defs = testchaincircuit(n)
            # one batch whatever the session's threads: each batch builds
            # its own workspaces, and two frequencies make fewer batches
            # than four on more than two threads
            solve(nf) = hbsolve(2*pi*collect(range(4.8e9, 5.2e9; length = nf)),
                (2*pi*7e9,), [(mode=(1,),port=1,current=1e-8)], (4,), (8,),
                circuit, defs; keyedarrays=false,
                sensitivitynames=["Lj1", "C1"], returnSsensitivity=true,
                sensitivitymode=:reverse, nbatches=1)
            sol = solve(2); solve(4)
            # one port, so the pairs of output modes are those of the modes
            touched = length(sol.linearized.modes)^2*
                prod(sol.nonlinear.frequencies.Nt)*n
            # measured in a function: `@allocated` compiles the whole
            # expression it stands in, which here would be this testset; the
            # least of three differences, since a one-time allocation in
            # either call, outside the frequency loop, is no per frequency
            # cost and boxing shows in every one
            allocations(nf) = @allocated solve(nf)
            perfrequency = minimum(allocations(4) - allocations(2) for _ in 1:3) ÷ 2
            @test perfrequency < 8*touched
        end

        @testset "the reverse order within a byte budget" begin
            # buffers for one input and one output pair at a time, which
            # take the inputs in groups and the pairs in chunks of one,
            # against the forward order's contraction of the operating point
            # stamps, on random solutions of the port modes
            circuit, defs = testchaincircuit(4)
            ws = [2*pi*5.0e9]
            nl = hbnlsolve((2*pi*7e9,), (8,), [(mode=(1,),port=1,current=1e-8)],
                circuit, defs; returnoperatingpoint = true)
            op = nl.operatingpoint
            psc = compile(circuit)
            lsys = hblinsolve(ws, circuit, defs; Nmodulationharmonics = (2,),
                nonlinear = nl, debuglsys = true).lsys
            dFr = JosephsonCircuits.calcresidualsensitivity(op, psc,
                JosephsonCircuits.numericmatrices(psc, defs; Nmodes = op.Nmodes),
                [psc.componentnamedict[n] for n in ("Lj2", "C3")])
            # one port, so the port modes are the signal modes
            NPM = lsys.Nmodes
            n = size(lsys.Asparse, 1)
            phin, lam = randn(ComplexF64, n, NPM), randn(ComplexF64, n, NPM)
            gamma, beta = randn(ComplexF64, NPM), randn(ComplexF64, NPM)
            rev = JosephsonCircuits.ReverseSensitivity(op, lsys, dFr, [1, 2])
            cache = JosephsonCircuits.FactorizationCache()
            JosephsonCircuits.tryfactorize!(cache,
                JosephsonCircuits.KLUFactorization(),
                JosephsonCircuits.sensitivityjacobian(op))
            bufs = JosephsonCircuits.ReverseSensitivityBuffers(rev, NPM; bytes = 1)
            @test size(bufs.phib, 1) == 1 && length(bufs.pairs) == 1 && NPM > 1
            # a worker's arrays take at most its budget wherever the budget
            # holds those of one input and one pair
            held(b) = sum(f -> sizeof(getfield(b, f)), fieldnames(typeof(b)))
            least = held(bufs)
            for bytes in (least, 3*least, 30*least)
                @test held(JosephsonCircuits.ReverseSensitivityBuffers(rev,
                    NPM; bytes)) <= bytes
            end
            reverse = zeros(ComplexF64, NPM, NPM, 2)
            JosephsonCircuits.calcSsensitivityreverse!(reverse, rev, phin, lam,
                gamma, beta, cache, bufs)
            stamps = JosephsonCircuits.calcoperatingpointstamps(op, lsys,
                JosephsonCircuits.calcnodefluxsensitivity(op, dFr))
            dA = copy(lsys.Asparse)
            forward = similar(reverse)
            for k in 1:2
                copyto!(nonzeros(dA), stamps[k])
                forward[:, :, k] = -(gamma .* (transpose(lam)*dA*phin)) .*
                    transpose(beta)
            end
            @test isapprox(reverse, forward; rtol = 1e-10)
        end

        @testset "a sweep's batch bytes bound a reverse order worker" begin
            # the reproduction of review A, finding 4, and of review B's
            # second pass, finding A: a worker of a host sweep which
            # contracts the reverse sensitivities holds its buffers, a copy
            # of the forward solution and a KLU factorization of the pump
            # Jacobian beside its factors. The bytes its batch is sized by
            # bound the arrays it holds once it has solved, beside those it
            # shares, with KLU's own count of its memory.
            function arraybytes(x, seen)
                x isa Union{Task,Module} && return 0
                if !isbits(x)
                    haskey(seen, x) && return 0
                    seen[x] = nothing
                end
                x isa Array && isbitstype(eltype(x)) && return sizeof(x)
                x isa Array && return sum(i -> isassigned(x, i) ?
                    arraybytes(x[i], seen) : 0, eachindex(x); init = 0)
                return sum(f -> isdefined(x, f) ? arraybytes(getfield(x, f), seen) : 0,
                    fieldnames(typeof(x)); init = 0)
            end
            circuit, defs = testchaincircuit(24)
            nl = hbnlsolve((2*pi*7e9,), (8,), [(mode=(1,),port=1,current=1e-7)],
                circuit, defs; returnoperatingpoint = true)
            op = nl.operatingpoint
            psc = compile(circuit)
            lsys = hblinsolve([2*pi*5.0e9], circuit, defs; Nmodulationharmonics = (2,),
                nonlinear = nl, debuglsys = true).lsys
            dFr = JosephsonCircuits.calcresidualsensitivity(op, psc,
                JosephsonCircuits.numericmatrices(psc, defs; Nmodes = op.Nmodes),
                [psc.componentnamedict[n] for n in ("Lj2", "C3")])
            rev = JosephsonCircuits.ReverseSensitivity(op, lsys, dFr, [1, 2])
            ordering = JosephsonCircuits.fillordering(JosephsonCircuits.KLUFactorization(),
                JosephsonCircuits.sensitivityjacobian(op))
            Nm = lsys.Nmodes
            A = lsys.Asparse
            f = JosephsonCircuits.factorizationlayout(StructuredFactorization(), Nm)
            symbolic = JosephsonCircuits.factorizationplan(f, A)
            requests = JosephsonCircuits.LinearizedRequests(S = true,
                Snoise = false, Cnoise = false, Vout = false, Ssensitivity = true,
                QE = false, CM = false, nbar = false, nodeflux = false,
                nodefluxadjoint = false, voltage = false, voltageadjoint = false)
            arrays = JosephsonCircuits.LinearizedArrays(requests; Nports = 1,
                Nmodes = Nm, Nnoisechannels = 0, Ncomponents = 2,
                Nnodes = psc.Nnodes, Nfrequencies = 1)
            sensitivity = (stamps = JosephsonCircuits.SensitivityStamp[],
                dAop = Vector{ComplexF64}[], reverse = rev, blockentries = [])
            ws = JosephsonCircuits.LinearizedWorkspace(arrays, sensitivity, lsys,
                1, Nm, 0, length(nl.frequencies.modes), f;
                pumpordering = ordering, symbolic)
            JosephsonCircuits.refactorize!(f, ws.cache.factorization, ws.Asparsecopy)
            B = randn(ComplexF64, size(A, 1), Nm)
            X = similar(B)
            JosephsonCircuits.myldiv!(X, ws.cache.factorization, B)
            @test norm(A*X - B)/norm(B) < 1e-12
            shared = IdDict{Any,Nothing}()
            arraybytes((lsys, symbolic, rev, ordering, arrays, X, B), shared)
            held = arraybytes(ws, shared) +
                Int(ws.sensitivitycache.factorization.common.memusage)
            bytes = JosephsonCircuits.sweepbatchbytes(f, symbolic, A, Nm, Nm, 0,
                JosephsonCircuits.sensitivityworkerbytes(sensitivity.stamps, rev,
                    true, false, A, Nm, ordering), 0)
            @test held <= bytes
        end

        @testset "a sweep's batch bytes bound a worker which recovered" begin
            # a structured worker whose solve failed its check holds the KLU
            # factorization of its recovery to the end of its batch, beside
            # its factors, its check work and its copy of the matrix; the
            # bytes they are sized by bound what it holds, with KLU's own
            # count of its memory, on a mesh of two modes a node
            function arraybytes(x, seen)
                x isa Union{Task,Module} && return 0
                if !isbits(x)
                    haskey(seen, x) && return 0
                    seen[x] = nothing
                end
                x isa Array && isbitstype(eltype(x)) && return sizeof(x)
                x isa Array && return sum(i -> isassigned(x, i) ?
                    arraybytes(x[i], seen) : 0, eachindex(x); init = 0)
                return sum(f -> isdefined(x, f) ? arraybytes(getfield(x, f), seen) : 0,
                    fieldnames(typeof(x)); init = 0)
            end
            side, Nm = 12, 2
            grid = spdiagm(0 => fill(5.0, side^2))
            for i in 1:side^2
                i % side != 0 && (grid[i, i+1] = grid[i+1, i] = -1.0)
                i + side <= side^2 && (grid[i, i+side] = grid[i+side, i] = -1.0)
            end
            A = kron(complex.(grid), sparse(ComplexF64[2 1; 1 2]))
            f = JosephsonCircuits.factorizationlayout(
                StructuredFactorization(check = true), Nm)
            p = JosephsonCircuits.factorizationplan(f, A)
            W = JosephsonCircuits.factorizationmatrix(p, A)
            F = JosephsonCircuits.factorizationworkspace(p, W)
            JosephsonCircuits.refactorize!(f, F, W)
            B = ones(ComplexF64, size(A, 1), 2Nm)
            X = similar(B)
            JosephsonCircuits.myldiv!(X, F, B)
            JosephsonCircuits.StructuredLU.recover!(F)
            JosephsonCircuits.myldiv!(X, F, B)
            @test norm(A*X - B)/norm(B) < 1e-12
            shared = IdDict{Any,Nothing}()
            arraybytes((p, A, X, B), shared)
            K = F.fallback
            held = arraybytes((F, W), shared) + Int(K.common.memusage)
            @test held <= JosephsonCircuits.sweepfactorbytes(f, p, A, Nm, 2Nm) +
                JosephsonCircuits.sweeprecoverybytes(f, p, A, 2Nm)
            # a recovery which does not pivot across nodes holds as many
            # entries as the structured blocks store, and the diagonal again
            @test K.common.noffdiag == 0
            @test K.lnz + K.unz + K.nzoff ==
                sum(prod, p.symbolic.shapes) + size(A, 1)
        end

        @testset "operating point input validation" begin
            # malformed low level inputs must be rejected at the boundary,
            # not discovered as out of bounds indexing inside the
            # contractions (the contraction loops are @inbounds).
            circuit, jpadefs = testjpacircuit()
            defs = merge(jpadefs, Dict(:Cj => 200e-15))
            wp = (2*pi*5e9,)
            sources = [(mode=(1,),port=1,current=1e-7)]
            ws = 2*pi*[4.5e9]
            psc = compile(circuit)
            nl = hbnlsolve(wp, (4,), sources, circuit, defs;
                returnoperatingpoint=true)
            op = nl.operatingpoint
            signalfreq = JosephsonCircuits.truncfreqs(
                JosephsonCircuits.calcfreqsdft((2,)); dc=true, odd=false,
                even=true)
            names = ["C2"]
            good = JosephsonCircuits.calcresidualsensitivity(op, psc, JosephsonCircuits.numericmatrices(psc, defs,
                    Nmodes=length(nl.modes)),
                [psc.componentnamedict[n] for n in names])
            lin(; kwargs...) = hblinsolve(ws, psc, defs, signalfreq;
                nonlinear=nl, keyedarrays=false, sensitivitynames=names,
                returnSsensitivity=true, kwargs...)
            # the residual derivatives are sparse from construction and
            # scale with the touched entries, not with Nstate*Ncomponents
            @test good isa JosephsonCircuits.SparseArrays.SparseMatrixCSC
            @test JosephsonCircuits.SparseArrays.nnz(good) < length(good)
            # the correctly sized input works in both orders
            for mode in (:forward, :reverse)
                @test all(isfinite, lin(sensitivityresidual=good,
                    sensitivitymode=mode).Ssensitivity)
            end
            # wrong column counts (too many and too few), wrong row count
            @test_throws DimensionMismatch lin(
                sensitivityresidual=hcat(good, good))
            @test_throws DimensionMismatch lin(
                sensitivityresidual=good[:, 1:0])
            @test_throws DimensionMismatch lin(
                sensitivityresidual=vcat(good, good))
        end

        @testset "no junction operating point sensitivity" begin
            # a purely linear circuit: the linearized matrix does not depend
            # on the operating point, so the total sensitivity equals the
            # fixed operating point sensitivity, in every contraction mode,
            # and the operating point machinery must not be constructed at
            # all.
            Rl, Ll, Cs = :Rl, :Ll, :Cs
            circuit = Any[]
            push!(circuit,("P1", "1", "0", Port(1; Z0 = Rl)))
            push!(circuit,("L1", "1", "2", Inductor(Ll))); push!(circuit,("C1", "2", "0", Capacitor(Cs)))
            push!(circuit,("P2", "2", "0", Port(2; Z0 = Rl)))
            circuit = Circuit(circuit)
            defs = Dict(Rl=>50.0, Ll=>300e-12, Cs=>300e-15)
            wp = (2*pi*6e9,)
            sources = [(mode=(1,),port=1,current=1e-7)]
            ws = 2*pi*[5e9]
            names = ["C1","L1"]
            syms = Dict("C1"=>Cs,"L1"=>Ll)
            solve(d; kwargs...) = hbsolve(ws, wp, sources, (2,), (2,),
                circuit, d; keyedarrays=false, sensitivitynames=names,
                returnSsensitivity=true, kwargs...)
            frozen = solve(defs; sensitivityoperatingpoint=false)
            for mode in (:forward, :reverse, :auto)
                sol = solve(defs; sensitivityoperatingpoint=true,
                    sensitivitymode=mode)
                @test sol.linearized.Ssensitivity ==
                    frozen.linearized.Ssensitivity
            end
            h = 1e-6
            for (k, name) in enumerate(names)
                dp = copy(defs); dp[syms[name]] *= (1+h)
                dm = copy(defs); dm[syms[name]] *= (1-h)
                Sp = solve(dp; sensitivityoperatingpoint=true).linearized.S
                Sm = solve(dm; sensitivityoperatingpoint=true).linearized.S
                fd = (Sp .- Sm)./(2*h)
                @test isapprox(frozen.linearized.Ssensitivity[:,:,k,1],
                    fd[:,:,1], rtol = 1e-6, norm = v->maximum(abs,v))
            end
        end

        @testset "dc pumped reverse contraction" begin
            # a dc bias current plus a pump, so the pump grid contains the
            # self-conjugate (0,) mode, which exercises the real
            # representation branch of the reverse contraction and the
            # transposed transform on a grid with a dc harmonic. the bias is
            # well below the junction critical current so the finite
            # difference re-solves stay on the same solution branch.
            Rl, Ll, Lj, Cj = :Rl, :Ll, :Lj, :Cj
            circuit = Any[]
            push!(circuit,("P1", "1", "0", Port(1; Z0 = Rl)))
            push!(circuit,("L1", "1", "2", Inductor(Ll))); push!(circuit,("Lj1", "2", "0", JosephsonJunction(Lj)))
            push!(circuit,("C2", "2", "0", Capacitor(Cj)))
            circuit = Circuit(circuit)
            defs = Dict(Rl=>50.0, Ll=>300e-12, Lj=>800e-12, Cj=>1200e-15)
            wp = (2*pi*5.2e9,)
            sources = [(mode=(0,),port=1,current=0.1e-6),
                (mode=(1,),port=1,current=0.5e-6)]
            ws = 2*pi*[4.9e9]
            names = ["C2","Lj1"]
            syms = Dict("C2"=>Cj,"Lj1"=>Lj)
            solve(d, m) = hbsolve(ws, wp, sources, (4,), (8,), circuit, d;
                dc=true, keyedarrays=false, rtol=1e-13,
                sensitivitynames=names, returnSsensitivity=true,
                sensitivityoperatingpoint=true, sensitivitymode=m)
            fwd = solve(defs, :forward)
            # the pump grid really does contain the self-conjugate dc mode
            @test (0,) in fwd.nonlinear.modes
            rev = solve(defs, :reverse)
            @test isapprox(fwd.linearized.Ssensitivity,
                rev.linearized.Ssensitivity, rtol = 1e-10,
                norm = v->maximum(abs,v))
            h = 1e-6
            for (k, name) in enumerate(names)
                dp = copy(defs); dp[syms[name]] *= (1+h)
                dm = copy(defs); dm[syms[name]] *= (1-h)
                Sp = hbsolve(ws, wp, sources, (4,), (8,), circuit, dp;
                    dc=true, keyedarrays=false, rtol=1e-13).linearized.S
                Sm = hbsolve(ws, wp, sources, (4,), (8,), circuit, dm;
                    dc=true, keyedarrays=false, rtol=1e-13).linearized.S
                fd = (Sp .- Sm)./(2*h)
                for sol in (fwd, rev)
                    @test isapprox(sol.linearized.Ssensitivity[:,:,k,1],
                        fd[:,:,1], rtol = 1e-6, norm = v->maximum(abs,v))
                end
            end
        end

        @testset "output combination invariance" begin
            # The sensitivity scaling reads the input waves of the scattering
            # parameter calculation, which later output calculations may
            # refill or overwrite, so the sensitivities must be computed
            # directly after those waves are formed and be independent of
            # which other outputs are requested, including when S itself is
            # not returned.
            circuit, defs = testjpacircuit()
            wp = (2*pi*4.75001e9,)
            sources = [(mode=(1,),port=1,current=0.00565e-6)]
            ws = 2*pi*[4.5e9, 4.75e9]
            names = ["C1","Lj1"]
            solve(; kwargs...) = hbsolve(ws, wp, sources, (4,), (8,),
                circuit, defs; keyedarrays=false, sensitivitynames=names,
                returnSsensitivity=true, kwargs...).linearized.Ssensitivity
            base = solve()
            @test base == solve(returnSnoise=true)
            @test base == solve(returnnodefluxadjoint=true,
                returnvoltageadjoint=true)
            @test base == solve(returnQE=false, returnCM=false)
            @test base == solve(returnS=false, returnQE=false,
                returnCM=false, returnSnoise=false)
        end

        @testset "sensitivity mode validation" begin
            # an unknown contraction order is rejected even when no operating
            # point derivatives are in play
            circuit, defs = testjpacircuit()
            @test_throws ArgumentError hblinsolve(2*pi*[4.5e9], circuit,
                defs; keyedarrays=false, sensitivitynames=["C1"],
                returnSsensitivity=true, sensitivitymode=:sideways)
        end

        @testset "unsupported components" begin
            Rl, Cc, Lj, Cj, Lla, Llb, Kab = :Rl, :Cc, :Lj, :Cj, :Lla, :Llb, :Kab
            circuit = Any[]
            push!(circuit,("P1", "1", "0", Port(1; Z0 = Rl)))
            push!(circuit,("C1", "1", "2", Capacitor(Cc))); push!(circuit,("Lj1", "2", "0", JosephsonJunction(Lj)))
            push!(circuit,("C2", "2", "0", Capacitor(Cj)))
            push!(circuit,("L1", "2", "0", Inductor(Lla))); push!(circuit,("L2", "3", "0", Inductor(Llb)))
            push!(circuit,("P2", "3", "0", Port(2; Z0 = Rl)))
            push!(circuit,("K1", "L1", "L2", MutualInductor(Kab)))
            circuit = Circuit(circuit)
            defs = Dict(Rl=>50.0, Cc=>100e-15, Lj=>500e-12, Cj=>1000e-15,
                Lla=>300e-12, Llb=>300e-12, Kab=>0.5)
            ws = 2*pi*[5.0e9]
            # a mutually coupled inductor is promoted to an auxiliary branch
            # current and is not supported
            @test_throws ArgumentError hblinsolve(ws, circuit, defs;
                keyedarrays=false, sensitivitynames=["L1"],
                returnSsensitivity=true)
            # neither is a port
            @test_throws ArgumentError hblinsolve(ws, circuit, defs;
                keyedarrays=false, sensitivitynames=["P1"],
                returnSsensitivity=true)
        end
    end

    @testset verbose=true "structured factorization of the linearized solve" begin
        # the node-block direct solve against KLU: every output of
        # the linearized sweep, on a chain with two tones and a direct
        # current mode (the modulation harmonics coupling every mode), with
        # one host batch and across three
        circuit, defs = testchaincircuit()
        w1 = 2*pi*5.0e9; w2 = 2*pi*1.19e9
        src = [(mode=(1,0), port=1, current=1.0e-6),
               (mode=(0,1), port=1, current=0.5e-6)]
        ws = 2*pi*collect(range(4.41e9, 5.57e9, length = 4))
        kw = (; dc = true, threewavemixing = true, fourwavemixing = true,
            returnSnoise = true, returnnodeflux = true, keyedarrays = false)
        ra = hbsolve(ws, (w1,w2), src, (2,2), (8,4), circuit, defs;
            factorization = JosephsonCircuits.KLUFactorization(), kw...)
        for nb in (1, 3)
            rb = hbsolve(ws, (w1,w2), src, (2,2), (8,4), circuit, defs;
                factorization = StructuredFactorization(), nbatches = nb, kw...)
            for name in (:S, :Snoise, :QE, :CM, :nodeflux)
                a = getfield(ra.linearized, name); b = getfield(rb.linearized, name)
                @test isapprox(a, b; rtol = 1e-10)
            end
            # the double precision factors solve every frequency, each solve
            # checked, without a recovery
            @test rb.linearized.solverinfo.recovered == 0
        end
        # on a meshed circuit too: a 10x10 junction lattice, driven at one
        # corner and loaded at the other, near 11.5599 GHz, where a
        # separator of the mesh eliminated as one merged block is ill
        # conditioned and loses digits that node by node elimination keeps.
        # The argument types are the chain's above, whose compiled sweep
        # this reuses
        let n = 10
            id(i, j) = string((j - 1)*n + i)
            netlist = Any[("P1", id(1, 1), "0", Port(1; Z0 = :R)),
                ("R2", id(n, n), "0", Resistor(:R))]
            k = 0
            for i in 1:n, j in 1:n
                push!(netlist, ("C$(i)_$(j)", id(i, j), "0", Capacitor(:Cg)))
                i < n && (k += 1; push!(netlist, ("Lx$(k)", id(i, j), id(i + 1, j), JosephsonJunction(:Lj))))
                j < n && (k += 1; push!(netlist, ("Ly$(k)", id(i, j), id(i, j + 1), JosephsonJunction(:Lj))))
            end
            lattice = Circuit(netlist)
            latticesrc = [(mode=(1,0), port=1, current=0.3e-6),
                (mode=(0,1), port=1, current=0.3e-6)]
            latticesweep(f) = hbsolve(2*pi*[11.55984e9, 11.55986e9, 11.55988e9],
                (2*pi*7.0e9, 2*pi*7.3e9), latticesrc, (2,2), (4,4), lattice,
                defs; factorization = f, keyedarrays = false).linearized
            @test isapprox(latticesweep(StructuredFactorization()).S,
                latticesweep(JosephsonCircuits.KLUFactorization()).S; rtol = 1e-10)
        end
        # A node block can be singular in a nonsingular matrix: in the
        # resonator, node 1's own elements resonate at w = 1 with node 2 held
        # at zero. The default structured factorization solves the
        # frequency
        let (resonator, rdefs) = testresonatorcircuit()
            resonatorsweep(f) = hbsolve([1.0], (2.3, 3.7), src, (1,1), (1,1),
                resonator, rdefs; factorization = f,
                keyedarrays = false).linearized
            reference = resonatorsweep(JosephsonCircuits.KLUFactorization()).S
            @test isapprox(resonatorsweep(nothing).S, reference; rtol = 1e-12)
        end
        # A small pivot which needs a row interchange across nodes, in an
        # active network whose nodal admittance with the terminations is
        # well conditioned: the default factorization pivots within each
        # node. Two nodes, Y = [2^-48 1; 1 1.3] (condition 3.4, a negative
        # resistance between them); three, node 1 coupled to 2 and 3 by 2
        # ohms, its diagonal 2^-52, the exact sum of dyadic conductances,
        # Y = [2^-52 -1/2 -1/2; -1/2 0.05 0; -1/2 0 0.13] (condition 8.4),
        # each in both labellings. S against the dense nodal solve
        # `2 G Y^-1 G - I`, G the inverse square roots of the ports'
        # impedances; the transposed system, solved for the adjoint node
        # fluxes, is the system itself in a reciprocal circuit
        let
            pair(swapped) = (n = swapped ? ("2", "1") : ("1", "2");
                Circuit([(:r12, n[1], n[2], Resistor(-1.0)),
                    (:r1, n[1], "0", Resistor(1/(0.5 + 2.0^-48))),
                    (:r2, n[2], "0", Resistor(1/1.3)),
                    (:p1, n[1], "0", Port(1; Z0 = 2.0)),
                    (:p2, n[2], "0", Port(2; Z0 = 1.0))]))
            star(swapped) = (n = swapped ? ("3", "1") : ("1", "3");
                Circuit([(:r12, n[1], "2", Resistor(2.0)),
                    (:r13, n[1], n[2], Resistor(2.0)),
                    (:p1, n[1], "0", Port(1; Z0 = 4.0)),
                    (:n1, n[1], "0", Resistor(-1.0)),
                    (:n2, n[1], "0", Resistor(-4.0)),
                    (:rs, n[1], "0", Resistor(2.0^52)),
                    (:p2, "2", "0", Port(2; Z0 = 4.0)),
                    (:g2, "2", "0", Resistor(1/(0.05 - 0.75))),
                    (:g3, n[2], "0", Resistor(1/(0.13 - 0.5)))]))
            nodal(Y, Z0) = (G = Diagonal(1 ./ sqrt.(Z0));
                2G*inv(Y)[1:2, 1:2]*G - I)
            pairsweep(c) = hblinsolve([1.0], c; keyedarrays = false,
                returnQE = false, returnCM = false, returnnodeflux = true,
                returnnodefluxadjoint = true, nonlinear = hbnlsolve((2.0, 3.0),
                    (1, 1), [], c; keyedarrays = false),
                Nmodulationharmonics = (0, 0))
            for (network, reference) in (
                    (pair, nodal([2.0^-48 1; 1 1.3], [2.0, 1.0])),
                    (star, nodal([2.0^-52 -0.5 -0.5; -0.5 0.05 0; -0.5 0 0.13],
                        [4.0, 4.0]))),
                    swapped in (false, true)
                sweep = pairsweep(network(swapped))
                @test isapprox(sweep.S[:, :, 1], reference; rtol = 1e-12)
                @test isapprox(sweep.nodefluxadjoint, sweep.nodeflux;
                    rtol = 1e-12)
            end
        end
        # A frequency's result does not depend on the frequencies its worker
        # solved before it: a well conditioned linear circuit, a mutual
        # inductor and an active block, swept on one worker in either order,
        # against KLU
        let
            S = ComplexF64[0.003611170174581946-0.011483529931879753im -0.034731067741184084+0.001606736261092872im;
                1.9598081795566762+3.6351740022699808im -0.039271935770431365+0.030594964034043288im]
            V = ComplexF64[0.5196908875841538 -0.004406588056186765-0.009448812056159646im;
                -0.004406588056186765+0.009448812056159646im 8.041974249456844]
            c = Circuit([(:p1, 4, 0, Port(1; Z0 = 30.233204092718076)),
                (:p2, 5, 0, Port(2; Z0 = 50.0)),
                (:p3, 1, 4, Port(3; Z0 = 9.605510379954659)),
                (:r1, 0, 1, Resistor(0.09089062787370215)),
                (:l3, 1, 3, Inductor(0.000202604829386972)),
                (:c6, 3, 6, Capacitor(5.589749662228562e-10)),
                (:l7, 1, 5, Inductor(8.464466923770088e-13)),
                (:a9, 5, 3, ScatteringParameters(S; zref = 50.0,
                    noise = NoiseCovariance(V))),
                (:k10, :l3, :l7, MutualInductor(-0.030416732952397062))])
            wa = [5.357652550167308e6, 6.44743405528596e9]
            reference = hblinsolve(wa, c; keyedarrays = false, returnVout = true,
                factorization = JosephsonCircuits.KLUFactorization())
            for order in ([1, 2], [2, 1])
                sweep = hblinsolve(wa[order], c; keyedarrays = false,
                    returnVout = true, nbatches = 1)
                for name in (:S, :Vout, :QE, :CM)
                    a = getfield(reference, name); b = getfield(sweep, name)
                    @test isapprox(selectdim(b, ndims(b), invperm(order)), a; rtol = 1e-12)
                end
            end
        end
        # a tank whose node's diagonal cancels exactly at the middle frequency:
        # the plan made at another frequency fails there and the recovery
        # solves it, in either order, against KLU. The node numbering forces
        # the failure; a record of (0,0,0) here is lost coverage, not a fix
        let
            c = Circuit([(:p1, 2, 0, Port(1; Z0 = 50.0)),
                (:lc, 2, 1, Inductor(2.0^-29)),
                (:c2, 1, 0, Capacitor(2.0^-30)),
                (:l2, 1, 0, Inductor(2.0^-29))])
            wa = [2.0^29, 2.0^30, 3*2.0^28]
            reference = hblinsolve(wa, c; keyedarrays = false, returnVout = true,
                factorization = JosephsonCircuits.KLUFactorization())
            for order in ([1, 2, 3], [3, 2, 1])
                sweep = hblinsolve(wa[order], c; keyedarrays = false,
                    returnVout = true, nbatches = 1)
                @test sweep.solverinfo == JosephsonCircuits.RefinementInfo(
                    recovered = 1, checked = length(wa), unresolved = 0)
                for name in (:S, :Vout, :QE, :CM)
                    a = getfield(reference, name); b = getfield(sweep, name)
                    @test isapprox(selectdim(b, ndims(b), invperm(order)), a; rtol = 1e-12)
                end
            end
        end
        # batches of a structured factorization run with one BLAS thread, which
        # is a setting of the whole process: two sweeps at once leave it
        # as they found it
        let threads = BLAS.get_num_threads()
            jpa, jpadefs = testjpacircuit()
            BLAS.set_num_threads(2)
            try
                both = [Threads.@spawn hbsolve(2*pi*[4.5e9, 4.7e9, 4.9e9],
                    (2*pi*4.75001e9,), [(mode = (1,), port = 1,
                    current = 0.00565e-6)], (2,), (8,), jpa, jpadefs;
                    nbatches = 3, keyedarrays = false) for _ in 1:2]
                foreach(fetch, both)
                @test BLAS.get_num_threads() == 2
            finally
                BLAS.set_num_threads(threads)
            end
        end
        # a promoted port resistor and a mutual inductor: the modified nodal
        # analysis rows join the node blocks, and the sensitivity path takes
        # its own factorization of the pump Jacobian
        Rl, Rr, Cc, Lj, Cj, Lla, Llb, Kab = :Rl, :Rr, :Cc, :Lj, :Cj, :Lla, :Llb, :Kab
        circuitm = Any[]
        push!(circuitm,("P1", "1", "0", Port(1; Z0 = Rl)))
        push!(circuitm,("C1", "1", "2", Capacitor(Cc))); push!(circuitm,("Lj1", "2", "0", JosephsonJunction(Lj)))
        push!(circuitm,("C2", "2", "0", Capacitor(Cj)))
        push!(circuitm,("L1", "2", "0", Inductor(Lla))); push!(circuitm,("L2", "3", "0", Inductor(Llb)))
        push!(circuitm,("P2", "3", "0", Port(2; Z0 = Rr)))
        push!(circuitm,("K1", "L1", "L2", MutualInductor(Kab)))
        circuitm = Circuit(circuitm)
        defsm = Dict(Rl=>50.0, Rr=>50.0, Cc=>100e-15, Lj=>500e-12,
            Cj=>1000e-15, Lla=>300e-12, Llb=>300e-12, Kab=>0.5)
        wp = (2*pi*4.75001e9,)
        sources = [(mode=(1,),port=1,current=1.0e-6)]
        wsm = 2*pi*[4.5e9, 4.7e9]
        sa = hbsolve(wsm, wp, sources, (4,), (8,), circuitm, defsm;
            keyedarrays = false, sensitivitynames = ["P1/termination"],
            returnSsensitivity = true, returnSnoise = true)
        sb = hbsolve(wsm, wp, sources, (4,), (8,), circuitm, defsm;
            keyedarrays = false, sensitivitynames = ["P1/termination"],
            returnSsensitivity = true, returnSnoise = true,
            factorization = JosephsonCircuits.KLUFactorization())
        for name in (:S, :Snoise, :QE, :CM, :Ssensitivity)
            @test isapprox(getfield(sa.linearized, name),
                getfield(sb.linearized, name); rtol = 1e-9)
        end
        # the sweep takes no precision of its own
        @test_throws MethodError hbsolve(ws, (w1,w2), src, (2,2), (8,4),
            circuit, defs; precision = Float32, kw...)
        # the choice on the host, through the sweep: the structured
        # factorization at every tone count (the device's is tested in
        # test/gpu)
        function resolved(wp, Npump, Nmod, sources)
            freq = JosephsonCircuits.removeconjfreqs(JosephsonCircuits.truncfreqs(
                JosephsonCircuits.calcfreqsrdft(map(i -> 2i, Npump)); dc = true,
                odd = true, even = true, maxharmonics = Npump, w = wp))
            indices = JosephsonCircuits.fourierindices(freq)
            psc = JosephsonCircuits.compile(circuit; sorting = :number)
            nm = JosephsonCircuits.numericmatrices(psc, defs;
                Nmodes = length(freq.modes))
            nl = JosephsonCircuits.hbnlsolve(wp, sources, freq, indices, psc, nm;
                keyedarrays = false)
            sf = JosephsonCircuits.truncfreqs(JosephsonCircuits.calcfreqsdft(Nmod);
                dc = true, odd = true, even = true, maxharmonics = Nmod)
            return JosephsonCircuits.hblinsolve(ws[1:1], psc, nm.vvn, sf;
                nonlinear = nl, debuglsys = true).factorization
        end
        @test resolved((w1,w2), (8,4), (2,2), src) isa StructuredFactorization
        @test resolved((w1,), (8,), (4,), [(mode=(1,), port=1, current=1.0e-6)]) isa StructuredFactorization
        # the host batches which run at once: as many as the budget holds,
        # never fewer than one, and a refusal when one exceeds the memory
        cb = JosephsonCircuits.concurrentbatches
        @test cb(nothing, 8; budget = 0) == 8
        @test cb(10^6, 8; budget = 3*10^6) == 3
        @test cb(10^6, 2; budget = 3*10^6) == 2
        @test cb(10^6, 8; budget = 10^6 - 1, capacity = 10^6) == 1
        @test cb(10^6, 1; capacity = 10^6) == 1
        @test_throws ArgumentError cb(10^6, 8; budget = 0, capacity = 10^6 - 1)
        @test_throws ArgumentError cb(10^6, 1; capacity = 10^6 - 1)
    end

    @testset "the structured factorization's sweep bytes" begin
        # a random complex matrix with dense node blocks on a random node
        # graph
        rng = Random.default_rng()
        Nm = 7; Nn = 30
        pairs = [(i, i+1) for i in 1:Nn-1]
        append!(pairs, [(rand(rng, 1:Nn), rand(rng, 1:Nn)) for _ in 1:12])
        I_ = Int[]; J_ = Int[]; V_ = ComplexF64[]
        function addblock!(a, b)
            for r in 1:Nm, c in 1:Nm
                push!(I_, (a-1)*Nm+r); push!(J_, (b-1)*Nm+c)
                push!(V_, randn(rng, ComplexF64))
            end
        end
        for a in 1:Nn; addblock!(a, a); end
        for (a, b) in pairs; a == b && continue; addblock!(a, b); addblock!(b, a); end
        As = sparse(I_, J_, V_, Nn*Nm, Nn*Nm) + 10I
        Bs = randn(rng, ComplexF64, Nn*Nm, 5); Xs = similar(Bs)
        # the bytes a sweep's worker holds, as its memory budget counts them
        # from the analysis, against those of the arrays its factors hold
        # once solved and checked, beside those `shared` with the other
        # workers
        function arraybytes(x, seen = IdDict{Any,Nothing}())
            x isa Union{Task,Module} && return 0
            if !isbits(x)
                haskey(seen, x) && return 0
                seen[x] = nothing
            end
            x isa Array && isbitstype(eltype(x)) && return sizeof(x)
            x isa Array && return sum(i -> isassigned(x, i) ?
                arraybytes(x[i], seen) : 0, eachindex(x); init = 0)
            return sum(f -> isdefined(x, f) ? arraybytes(getfield(x, f), seen) : 0,
                fieldnames(typeof(x)); init = 0)
        end
        fs = JosephsonCircuits.factorizationlayout(
            StructuredFactorization(check = true), Nm)
        ps = JosephsonCircuits.factorizationplan(fs, As)
        Aw = JosephsonCircuits.factorizationmatrix(ps, As)
        Fs = JosephsonCircuits.factorizationworkspace(ps, Aw)
        JosephsonCircuits.refactorize!(fs, Fs, Aw)
        JosephsonCircuits.myldiv!(Xs, Fs, Bs)
        @test norm(As*Xs - Bs)/norm(Bs) < 1e-12
        @test Fs.check !== nothing
        # the count holds a refinement's buffers, allocated at its first step
        JosephsonCircuits.StructuredLU.refinementbuffers!(Fs.check)
        shared = IdDict{Any,Nothing}()
        arraybytes(ps, shared)
        @test isapprox(JosephsonCircuits.sweepfactorbytes(fs, ps, As, Nm,
            size(Bs, 2)), arraybytes(Fs, shared); rtol = 0.1)
    end

    @testset "outputs do not depend on whether S is retained" begin
        # every output consumes the per frequency view of S, so whether the
        # scattering cube is retained changes none of them
        R1v, R2v, C1v, L1v, C2v, Ljv = :R1v, :R2v, :C1v, :L1v, :C2v, :Ljv
        circuit = Any[]
        push!(circuit,("P1", "1", "0", Port(1; Z0 = R1v)))
        push!(circuit,("C1", "1", "2", Capacitor(C1v))); push!(circuit,("Lj1", "2", "0", JosephsonJunction(Ljv)))
        push!(circuit,("C2", "2", "0", Capacitor(C2v))); push!(circuit,("P2", "2", "0", Port(2; Z0 = R2v)))
        circuit = Circuit(circuit)
        defs = Dict(R1v=>50.0, R2v=>50.0, C1v=>100e-15, Ljv=>1000e-12,
            C2v=>200e-15)
        ws = 2*pi*[4.5e9, 5.0e9]
        wp = (2*pi*4.75001*1e9,)
        sources = [(mode=(1,),port=1,current=0.00565e-6)]

        withS = hbsolve(ws, wp, sources, (4,), (4,), circuit, defs;
            keyedarrays=false, returnS=true, returnQE=true, returnCM=true)
        withoutS = hbsolve(ws, wp, sources, (4,), (4,), circuit, defs;
            keyedarrays=false, returnS=false, returnQE=true, returnCM=true)

        @test isempty(withoutS.linearized.S)
        @test !isempty(withoutS.linearized.QE)
        @test withoutS.linearized.QE == withS.linearized.QE
        @test withoutS.linearized.QEideal == withS.linearized.QEideal
        @test withoutS.linearized.CM == withS.linearized.CM

        # the sensitivity scaling reads the per frequency scattering matrix,
        # so it must still be computed when only the sensitivities are asked
        # for and S itself is not returned
        names = ["C1","C2","P1/termination"]
        sensS = hblinsolve(ws, circuit, defs; keyedarrays=false,
            sensitivitynames=names, returnSsensitivity=true, returnS=true)
        sensnoS = hblinsolve(ws, circuit, defs; keyedarrays=false,
            sensitivitynames=names, returnSsensitivity=true, returnS=false)
        @test isempty(sensnoS.S)
        @test !isempty(sensnoS.Ssensitivity)
        @test sensnoS.Ssensitivity == sensS.Ssensitivity
    end

end

@testset "inputs refused by name" begin
    circuit, circuitdefs = testjpacircuit()
    ws = 2*pi*[4.5e9, 5.0e9]
    wp = (2*pi*4.75001e9,)
    sources = [(mode = (1,), port = 1, current = 0.00565e-6)]
    # a modulation harmonic count per pump tone, checked before the pump
    # is solved
    @test_throws ArgumentError hbsolve(ws, wp, sources, (2, 2), (4,), circuit,
        circuitdefs)
    # a temperature below zero
    @test_throws ArgumentError hblinsolve(ws, circuit, circuitdefs;
        temperature = -0.05)
    # a factorization without a transposed solve, refused with advice that
    # runs as written after `using JosephsonCircuits`
    refusal = try
        hblinsolve(ws, circuit, circuitdefs; factorization = JosephsonCircuits.QRFactorization())
    catch e
        e
    end
    @test refusal isa ArgumentError
    advice = [m.match for m in eachmatch(r"[\w.]*Factorization\(\)", refusal.msg)]
    user = Module()
    Core.eval(user, :(using JosephsonCircuits))
    @test length(advice) == 3 && all(a -> Core.eval(user, Meta.parse(a)) isa
        JosephsonCircuits.AbstractFactorization, advice)
    # an operating point of another circuit, with fewer junctions
    nl = hbnlsolve(wp, (4,), sources, circuit, circuitdefs)
    other = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)), (:C1, 1, 2, Capacitor(100e-15)),
        (:Lj1, 2, 0, JosephsonJunction(1000e-12)), (:Lj2, 2, 3, JosephsonJunction(1000e-12)),
        (:C2, 3, 0, Capacitor(1000e-15))])
    @test_throws ArgumentError hblinsolve(ws, other; nonlinear = nl,
        Nmodulationharmonics = (2,))
    # a modulation harmonic count per pump tone, against an operating point
    @test_throws ArgumentError hblinsolve(ws, circuit, circuitdefs;
        nonlinear = nl, Nmodulationharmonics = (2, 2))
    # a complex junction inductance, under every method
    lossyjunction = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)), (:C1, 1, 2, Capacitor(100e-15)),
        (:Lj1, 2, 0, JosephsonJunction(1000e-12 + 1e-12im)), (:C2, 2, 0, Capacitor(1000e-15))])
    for method in (NewtonKrylov(), Newton())
        @test_throws ArgumentError hbnlsolve(wp, (4,), sources, lossyjunction;
            method = method)
    end
    # a negative residual tolerance, which no residual meets, under a
    # plain and a staged solve, through hbsolve, and where a cache is made
    @test_throws ArgumentError hbnlsolve(wp, (4,), sources, circuit,
        circuitdefs; rtol = -1e-8)
    @test_throws ArgumentError hbnlsolve(wp, (4,), sources, circuit,
        circuitdefs; rtol = -1e-8, method = Staged())
    @test_throws ArgumentError hbsolve(ws, wp, sources, (2,), (4,), circuit,
        circuitdefs; rtol = -1e-8)
    @test_throws ArgumentError hbcache(wp, (4,), sources, circuit,
        circuitdefs; rtol = -1e-8)
    # a truncation which retains no pump mode, however it is reached
    @test_throws ArgumentError hbnlsolve(wp, (4,), sources, circuit,
        circuitdefs; odd = false, even = false)
    @test_throws ArgumentError hbnlsolve(wp, (4,), sources, circuit,
        circuitdefs; frequencywindow = (1e20, Inf))
    @test_throws ArgumentError hbsolve(ws, wp, sources, (2,), (4,), circuit,
        circuitdefs; fourwavemixing = false)
    @test_throws ArgumentError hbcache(wp, (4,), sources, circuit,
        circuitdefs; odd = false)
    # the options of the sweep, and a start for a staged solve, which warm
    # starts its own stages, refused before the pump is solved, which given
    # one iteration would warn that it did not converge
    for bad in ((temperature = -1.0,), (temperature = NaN,),
            (factorization = CUDSSFactorization(),),
            (factorization = JosephsonCircuits.QRFactorization(),),
            (sensitivitymode = :sideways,),
            (sensitivitynames = ["P1"], returnSsensitivity = true),
            (sensitivitypairs = [("C1", 1, 1.0)], returnSsensitivity = true),
            (sensitivitypairs = [("C1", 1, 1.0)], sensitivitynames = ["C1"],
                nsensitivityparameters = 1, returnSsensitivity = true),
            (method = Staged(), x0 = zeros(ComplexF64, 4)))
        @test_logs min_level=Base.CoreLogging.Warn @test_throws(
            ArgumentError, hbsolve(ws, wp, sources, (2,), (4,), circuit,
                circuitdefs; iterations = 1, bad...))
    end
end

@testset "hbsolve hands the pump solve its tolerance and its warnings" begin
    circuit, circuitdefs = testjpacircuit()
    ws = 2*pi*[4.5e9]
    wp = (2*pi*4.75001e9,)
    sources = [(mode = (1,), port = 1, current = 0.00565e-6)]
    loose = hbnlsolve(wp, (4,), sources, circuit, circuitdefs; rtol = 0.5,
        keyedarrays = false)
    @test hbsolve(ws, wp, sources, (2,), (4,), circuit, circuitdefs;
        rtol = 0.5, keyedarrays = false).nonlinear.nodeflux == loose.nodeflux
    quiet = @test_logs min_level=Base.CoreLogging.Warn hbsolve(ws, wp,
        sources, (2,), (4,), circuit, circuitdefs; iterations = 1,
        warnnotconverged = false)
    @test !quiet.nonlinear.solverinfo.converged
end

@testset "the frequency window of the pump modes" begin
    JC = JosephsonCircuits
    circuit, defs = testchaincircuit(6)
    w = (2*pi*5.0e9, 2*pi*1.19e9)
    src = [(mode=(1,0),port=1,current=0.6e-6), (mode=(0,1),port=1,current=0.6e-6)]
    full = JC.hbnlsolve(w, (8,4), src, circuit, defs; dc = true, odd = true, even = true,
        method = Newton(), keyedarrays = false)
    @test full.solverinfo.converged
    # a floor below every retained frequency changes nothing
    same = JC.hbnlsolve(w, (8,4), src, circuit, defs; dc = true, odd = true, even = true,
        method = Newton(), keyedarrays = false, frequencywindow = (2*pi*0.1e9, Inf))
    @test same.modes == full.modes
    @test same.nodeflux == full.nodeflux
    # a box removes modes and leaves the strong ones within the size of what it dropped
    box = JC.hbnlsolve(w, (8,4), src, circuit, defs; dc = true, odd = true, even = true,
        method = Newton(), keyedarrays = false, frequencywindow = (2*pi*0.5e9, 2*pi*30e9))
    @test box.solverinfo.converged
    @test length(box.modes) < length(full.modes)
    @test all(m -> all(==(0), m) || 2*pi*0.5e9 <= abs(sum(w .* m)) <= 2*pi*30e9, box.modes)
    # a window that drops a source mode is refused with a message naming it
    @test_throws ArgumentError JC.hbnlsolve(w, (8,4), src, circuit, defs; dc = true, odd = true,
        even = true, method = Newton(), keyedarrays = false, frequencywindow = (2*pi*2e9, Inf))
    fullflux = reshape(full.nodeflux, length(full.modes), :)
    boxflux = reshape(box.nodeflux, length(box.modes), :)
    dropped = maximum(norm(fullflux[k, :]) for k in eachindex(full.modes) if !(full.modes[k] in box.modes))
    strong = maximum(norm(fullflux[k, :]) for k in eachindex(full.modes))
    for (kb, m) in enumerate(box.modes)
        kf = findfirst(==(m), full.modes)
        @test norm(boxflux[kb, :] - fullflux[kf, :]) <= 10*dropped + 1e-9*strong
    end
    # the window travels through hbsolve, hbcache and the staged solver
    hs = JC.hbsolve(2*pi*5.1e9, w, src, (1,1), (8,4), circuit, defs; dc = true,
        threewavemixing = true, fourwavemixing = true, keyedarrays = false,
        frequencywindow = (2*pi*0.5e9, 2*pi*30e9))
    @test hs.nonlinear.modes == box.modes
    cache = JC.hbcache(w, (8,4), src, circuit, defs; dc = true, odd = true, even = true,
        frequencywindow = (2*pi*0.5e9, 2*pi*30e9), method = Newton())
    @test length(cache.frequencies.modes) == length(box.modes)
    st = JC.hbnlsolve(w, (8,4), src, circuit, defs; dc = true, odd = true, even = true,
        method = Staged(), keyedarrays = false, frequencywindow = (2*pi*0.5e9, 2*pi*30e9))
    @test st.solverinfo.converged
    @test st.modes == box.modes
end

@testset "the evaluation grid of the pump modes" begin
    JC = JosephsonCircuits
    circuit, defs = testchaincircuit(6)
    w = (2*pi*5.0e9, 2*pi*1.19e9)
    src = [(mode=(1,0),port=1,current=0.6e-6), (mode=(0,1),port=1,current=0.6e-6)]
    kw = (; dc = true, odd = true, even = true, method = Newton(), keyedarrays = false)
    # the default grid is twice the retained set, which is Nharmonics
    sol = JC.hbnlsolve(w, (8,4), src, circuit, defs; kw...)
    @test sol.solverinfo.converged
    @test sol.frequencies.Nharmonics == (16,8)
    @test all(m -> all(abs.(m) .<= (8,4)), sol.modes)
    # the retained set does not depend on the grid
    native = JC.hbnlsolve(w, (8,4), src, circuit, defs; kw..., Nevaluationharmonics = (8,4))
    wide = JC.hbnlsolve(w, (8,4), src, circuit, defs; kw..., Nevaluationharmonics = (24,12))
    @test native.frequencies.Nharmonics == (8,4)
    @test wide.frequencies.Nharmonics == (24,12)
    @test native.modes == sol.modes == wide.modes
    # the dealiased default is closer to the wide grid than the native grid is
    @test norm(sol.nodeflux - wide.nodeflux) < norm(native.nodeflux - wide.nodeflux)
    @test norm(sol.nodeflux - wide.nodeflux) < 1e-3*norm(wide.nodeflux)
    # a grid smaller than the retained set is refused everywhere
    @test_throws ArgumentError JC.hbnlsolve(w, (8,4), src, circuit, defs; kw..., Nevaluationharmonics = (8,3))
    @test_throws ArgumentError JC.hbnlsolve(w, (8,4), src, circuit, defs; kw..., method = Staged(), Nevaluationharmonics = (8,3))
    @test_throws ArgumentError JC.hbsolve(2*pi*5.1e9, w, src, (1,1), (8,4), circuit, defs; dc = true,
        threewavemixing = true, fourwavemixing = true, keyedarrays = false, Nevaluationharmonics = (7,4))
    @test_throws ArgumentError JC.hbcache(w, (8,4), src, circuit, defs;
        dc = true, odd = true, even = true, Nevaluationharmonics = (8,3))
    # the grid travels through hbsolve, hbcache and the staged solver
    hs = JC.hbsolve(2*pi*5.1e9, w, src, (1,1), (8,4), circuit, defs; dc = true,
        threewavemixing = true, fourwavemixing = true, keyedarrays = false, Nevaluationharmonics = (24,12))
    @test hs.nonlinear.frequencies.Nharmonics == (24,12)
    @test hs.nonlinear.modes == wide.modes
    @test isapprox(hs.nonlinear.nodeflux, wide.nodeflux; rtol = 1e-6)
    hsd = JC.hbsolve(2*pi*5.1e9, w, src, (1,1), (8,4), circuit, defs; dc = true,
        threewavemixing = true, fourwavemixing = true, keyedarrays = false)
    @test hsd.nonlinear.frequencies.Nharmonics == (16,8)
    st = JC.hbnlsolve(w, (8,4), src, circuit, defs; kw..., method = Staged(), Nevaluationharmonics = (24,12))
    @test st.frequencies.Nharmonics == (24,12)
    @test isapprox(st.nodeflux, wide.nodeflux; rtol = 1e-6)
    cache = JC.hbcache(w, (8,4), src, circuit, defs;
        dc = true, odd = true, even = true, Nevaluationharmonics = (24,12), keyedarrays = false)
    @test cache.frequencies.Nharmonics == (24,12)
    cached = JC.hbsolve!(cache, (Lj = 100e-12, Cg = 40e-15, R = 50.0))
    @test isapprox(cached.nodeflux, wide.nodeflux; rtol = 1e-6)
end
