using JosephsonCircuits, LinearAlgebra
using Test
isdefined(Main, :flatapprox) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

# The linearized sweep: what it assembles at each signal frequency and what
# it accepts.
@testset verbose=true "the linearized sweep" begin

    @testset "a lossy coupled inductor at the negative frequency modes" begin
        # a JPA whose series inductor is lossy and coupled by K to a
        # spectator inductor: as K -> 0 the coupled circuit, where the
        # inductor is an auxiliary current of the modified nodal analysis,
        # must approach the uncoupled one, where it is a node term
        function jpa(L1; K = nothing)
            c = Any[(:P1, 1, 0, Port(1; Z0 = 50.0)), (:L1, 1, 3, Inductor(L1)),
                (:C1, 3, 2, Capacitor(100e-15)),
                (:Lj1, 2, 0, JosephsonJunction(1000e-12)),
                (:C2, 2, 0, Capacitor(1000e-15)),
                (:L2, 4, 0, Inductor(1e-9)), (:C4, 4, 0, Capacitor(100e-15))]
            isnothing(K) || push!(c, (:K1, :L1, :L2, MutualInductor(K)))
            return Circuit(c)
        end
        L1 = 1e-9*(1 - 0.05im)
        ws = 2*pi*(4.5:0.25:5.0)*1e9
        close(a, b; rtol) = size(a) == size(b) && norm(flat(a) - flat(b)) <= rtol*norm(a)

        # the sweep about a pump, whose idlers are at negative frequencies
        wp = (2*pi*4.75001e9,)
        src = [(mode = (1,), port = 1, current = 0.00565e-6)]
        # the noise of a lossy coupled inductance is not modeled, so the
        # scattering parameters are asked for alone
        sonly = (; keyedarrays = false, returnQE = false, returnCM = false,
            returnnbar = false)
        sweep(c) = hbsolve(ws, wp, src, (2,), (8,), c; rtol = 1e-12,
            sonly...).linearized
        uncoupled = sweep(jpa(L1))
        coupled = sweep(jpa(L1; K = 1e-6))
        @test close(uncoupled.S, coupled.S; rtol = 1e-9)

        # without a pump, a signal at -w is the conjugate of one at +w
        for c in (jpa(L1), jpa(L1; K = 0.3))
            p = hblinsolve(collect(ws), c; sonly...)
            n = hblinsolve(-collect(ws), c; sonly...)
            @test close(p.S, conj(n.S); rtol = 1e-13)
        end
        # and its noise outputs are refused, the default ones included
        @test_throws ArgumentError hblinsolve(collect(ws), jpa(L1; K = 0.3))
        @test_throws ArgumentError hblinsolve(collect(ws), jpa(1e-9; K = 0.3 - 0.01im);
            returnQE = false, returnCM = false, returnSnoise = true)

        # two pumps, whose mode (1,-2) is at a negative frequency, in the
        # pump solve itself
        wp2 = (2*pi*4.75e9, 2*pi*5.1e9)
        src2 = [(mode = (1, 0), port = 1, current = 0.004e-6),
            (mode = (0, 1), port = 1, current = 0.004e-6)]
        pump(c) = hbnlsolve(wp2, (2, 2), src2, c; keyedarrays = false)
        u = pump(jpa(L1))
        k = pump(jpa(L1; K = 1e-6))
        @test any(m -> 4.75*m[1] + 5.1*m[2] < 0, u.modes)
        @test u.solverinfo.converged && k.solverinfo.converged
        # the fluxes of the nodes of the JPA; the spectator's are first
        # order in K
        jpanodes = 1:3*length(u.modes)
        @test close(u.nodeflux[jpanodes], k.nodeflux[jpanodes]; rtol = 1e-8)
    end

    @testset "the port responses of a noise sweep from its adjoint solutions" begin
        # A sweep whose outputs read the forward solutions only at the ports
        # solves the transposed system alone and reads the port responses
        # from its port rows; asked for the node fluxes as well, it solves
        # both directions. A lossy pumped circuit with a port to ground and
        # a port between two nodes, under four wave mixing and under three
        # wave mixing with a direct current: every output alike.
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cc, 1, 2, Capacitor(100e-15)),
            (:jj, 2, 0, JosephsonJunction(1000e-12)),
            (:cj, 2, 0, Capacitor(1000e-15)),
            (:p2, 2, 3, Port(2; Z0 = 50.0)),
            (:r, 3, 0, Resistor(1.0e3)), (:c3, 3, 0, Capacitor(50e-15))])
        ws = 2pi*[4.6, 5.3]*1e9
        four = (src = [(mode = (1,), port = 1, current = 0.8e-6)], kw = (;))
        three = (src = [(mode = (0,), port = 2, current = 0.1e-6),
                (mode = (1,), port = 1, current = 0.8e-6)],
            kw = (; dc = true, threewavemixing = true, fourwavemixing = true))
        for case in (four, three)
            sweep(; k...) = hbsolve(ws, (2pi*5e9,), case.src, (4,), (6,), circuit;
                keyedarrays = false, returnSnoise = true, case.kw..., k...).linearized
            adjoint = sweep()
            both = sweep(returnnodeflux = true)
            for q in (:S, :Snoise, :QE, :QEideal, :CM, :nbar)
                @test flatapprox(getproperty(adjoint, q), getproperty(both, q); rtol = 1e-10)
            end
        end
    end

    @testset "a loss at the frequency of an idler" begin
        # a capacitor lossy between 4.8 and 5 GHz only is a noise channel
        # of a pumped sweep whose signal is below that band and whose idler
        # 2wp - ws is inside it, and of no sweep with no mode inside it; the
        # pump modes are outside the band, so the pump is the one of the
        # lossless capacitor
        band(w) = 2pi*4.8e9 <= w <= 2pi*5.0e9
        jpa(C2) = Circuit([(:P1, 1, 0, Port(1; Z0 = 50.0)),
            (:C1, 1, 2, Capacitor(100e-15)),
            (:Lj1, 2, 0, JosephsonJunction(1000e-12)), (:C2, 2, 0, C2)])
        circuit = jpa(Capacitor(FrequencyDependent(w ->
            band(w) ? 1000e-15*(1 - 0.01im) : 1000e-15 + 0im)))
        nl = hbnlsolve((2pi*4.75e9,), (4,),
            [(mode = (1,), port = 1, current = 0.00565e-6)],
            jpa(Capacitor(1000e-15)))
        channels(fs) = (s = hblinsolve(2pi*fs, circuit; nonlinear = nl,
            Nmodulationharmonics = (2,), keyedarrays = false);
            s.componentnames[s.noiseportimpedanceindices])
        # the modes of 4.6 GHz are at -4.9, 4.6 and 14.1 GHz, those of 4.72
        # GHz at -4.78, 4.72 and 14.22 GHz
        @test channels([4.6e9]) == ["C2"]
        @test isempty(channels([4.72e9]))
    end

    @testset "modes without a pump scatter alone" begin
        # the junction at rest is its inductance, so every retained mode of
        # any number of tones scatters into itself as a single mode does
        circuit = Circuit([("p", "1", "0", Port(1; Z0 = 50.0)),
            ("c", "1", "2", Capacitor(1e-13)), ("cj", "2", "0", Capacitor(1e-12)),
            ("j", "2", "0", JosephsonJunction(1e-9))])
        ws = 2pi .* [5e9, 6e9]
        one = hblinsolve(ws, circuit; keyedarrays = false).S
        for N in ((2,), (2, 2), (2, 0))
            S = hblinsolve(ws, circuit; Nmodulationharmonics = N,
                keyedarrays = false).S
            @test size(S, 1) > 1
            for k in eachindex(ws)
                @test S[:, :, k] ≈ only(one[:, :, k])*I(size(S, 1)) rtol = 1e-12
            end
        end
    end

    @testset "a reference impedance shared by the ports" begin
        # one function of the frequency for the reference impedance of
        # every port is evaluated as often whatever the number of ports:
        # once a mode, and once more at the first frequency's modes, where
        # the matrix the factorization analyzes is assembled; a resistance
        # R between two ports of the reference impedance Z0 reflects
        # R/(R + 2 Z0) and transmits 2 Z0/(R + 2 Z0)
        R, ws = 30.0, [2.0, 3.0]
        Z0(w) = 50.0 + w
        function counts(nports)
            calls = Dict{Float64,Int}()
            Z = FrequencyDependent(w -> (calls[w] = get(calls, w, 0) + 1; Z0(w)))
            c = Any[(Symbol(:p, k), k, 0, Port(k; Z0 = Z)) for k in 1:nports]
            nports == 2 && push!(c, (:r, 1, 2, Resistor(R)))
            s = hblinsolve(ws, Circuit(c); keyedarrays = false, nbatches = 1,
                returnCM = false, returnQE = false, returnnbar = false)
            return calls, s
        end
        one, _ = counts(1)
        two, s = counts(2)
        @test one == two == Dict(2.0 => 2, 3.0 => 1)
        for (k, w) in enumerate(ws)
            @test isapprox(s.S[:, :, k], [R 2*Z0(w); 2*Z0(w) R]/(R + 2*Z0(w));
                rtol = 1e-12)
        end
    end

    @testset "a reference impedance without a positive real part" begin
        # B3: a function of the frequency is held where the waves read it,
        # at every mode, to what a number is held to when the port is
        # made; with a positive real part a complex one is the power wave
        # reference of the number, and of the constant function
        refuses(f) = try f(); false catch e; e isa ArgumentError end
        load(Z0) = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:r, 1, 0, Resistor(100.0))])
        sweep(c) = hblinsolve([2pi*5e9], c; keyedarrays = false).S
        @test refuses(() -> load(-50.0))
        @test refuses(() -> load(50.0im))
        for z in (-50.0, 50.0im, Inf)
            @test refuses(() -> sweep(load(FrequencyDependent(w -> z))))
        end
        z = 50.0 + 20.0im
        @test flatapprox(sweep(load(FrequencyDependent(w -> z))), sweep(load(z)); rtol = 1e-12)
        @test only(sweep(load(z))) ≈ (100 - conj(z))/(100 + z) rtol = 1e-12
    end

    @testset "an operating point of other equations is refused" begin
        # a circuit is linearized about an operating point of its own
        # equations, compiled again or not, its components in the same
        # order: one which differs in a current-phase relation, a
        # component's kind, a coupling, a port, or a block's data,
        # terminals, reference impedances or zero frequency model, whose
        # block was changed in place since, or whose components are listed
        # in another order, is refused by hblinsolve and hbstability, while
        # a temperature is the circuit's own, of a resistor, a port's
        # termination or a block's noise
        blk(S = [0.0 0.9; 0.9 0.0]; T = 0.0, kw...) =
            ScatteringParameters(S; noise = ThermalEquilibrium(T), kw...)
        jpa(; jj = JosephsonJunction(1e-9), cc = Capacitor(100e-15),
                coupled = :l2, T = 0.0, block = blk(; T), blocknodes = (3, 4),
                p1 = Port(1), p1nodes = (1, 0), order = identity) = Circuit(order([
            (:p1, p1nodes..., p1), (:cc, 1, 2, cc), (:jj, 2, 0, jj),
            (:c2, 2, 0, Capacitor(1e-12)), (:l1, 2, 3, Inductor(1e-9)),
            (:l2, 3, 0, Inductor(1e-9)), (:l3, 4, 0, Inductor(2e-9)),
            (:k, :l1, coupled, MutualInductor(0.1)),
            (:r, 3, 0, Resistor(1e3; temperature = T)), (:b, blocknodes..., block),
            (:c4, 4, 0, Capacitor(1e-13)), (:p2, 4, 0, Port(2))]))
        pump(c) = hbnlsolve((2pi*4.75e9,), (4,),
            [(mode = (1,), port = 1, current = 0.005e-6)], c; keyedarrays = false)
        op = pump(jpa())
        lin(c, op = op) = hblinsolve([2pi*4.7e9], c; nonlinear = op,
            Nmodulationharmonics = (2,), keyedarrays = false)
        for other in (jpa(jj = NonlinearInductor(1e-9, PolynomialCPR([1.0, 0.0, -1/6]))),
                jpa(cc = Inductor(1e-9)), jpa(coupled = :l3),
                jpa(p1nodes = (0, 1)), jpa(block = blk([0.0 0.8; 0.8 0.0])),
                jpa(blocknodes = (4, 3)), jpa(block = blk(; zref = 60.0)),
                jpa(block = blk(; dcmodel = OpenDC())))
            @test_throws ArgumentError lin(other)
        end
        @test_throws ArgumentError hbstability(jpa(coupled = :l3);
            nonlinear = op, method = DenseSpectrum())
        # the circuit built again in the same order, cold and warm
        warm(T) = jpa(; T, p1 = Port(1; termination = MatchedTermination(temperature = T)))
        cold, hot = lin(warm(0.0)), lin(warm(0.2))
        @test cold.S == lin(op.circuit).S
        @test hot.S == cold.S
        @test hot.porttemperatures == [0.2, 0.0]
        @test all(hot.nbar .> cold.nbar .+ 1e-3)
        # but not with its components listed in reverse
        @test_throws ArgumentError lin(jpa(order = reverse))
        # a block's data changed in place since the solve, in the circuit
        # given or in the compiled circuit the operating point holds
        b = blk()
        c = jpa(block = b)
        opb = pump(c)
        b.provider.A[2, 1] = 0.4
        @test_throws ArgumentError lin(c, opb)
        @test_throws ArgumentError lin(opb.circuit, opb)
        # an operating point holds hashes of its blocks' data, not a copy,
        # which see a change in place of one entry amid a table of 2001
        # frequencies
        wt = 2pi .* collect(range(1e9, 20e9; length = 2001))
        table = zeros(ComplexF64, 2, 2, length(wt))
        table[1, 2, :] .= table[2, 1, :] .= 0.9 .* cis.(-wt .* 1e-10)
        b = ScatteringParameters((wt, table); nports = 2)
        psc = compile(jpa(block = b))
        hashes = JosephsonCircuits.equationhashes(psc)
        @test Base.summarysize(hashes) < 200
        @test isnothing(JosephsonCircuits.equationsdifference(psc, hashes, psc))
        b.provider.values[1, 2, 1000] *= -1
        @test !isnothing(JosephsonCircuits.equationsdifference(psc, hashes, psc))
        # a callable block is the same only as the same object over the same
        # bindings of the variables it captures
        let S = [0.0 0.9; 0.9 0.0]
            c = jpa(block = ScatteringParameters(w -> S; nports = 2))
            opc = pump(c)
            @test lin(c, opc).S == lin(opc.circuit, opc).S
            S = [0.0 0.8; 0.8 0.0]
            @test_throws ArgumentError lin(c, opc)
        end
    end

    @testset "an error in the sweep is thrown as it was met" begin
        # a block whose data ends inside the sweep throws when the sweep
        # evaluates it there, from however many batches
        data(w) = abs(w) > 2pi*5.2e9 ?
            throw(DomainError(w, "the data ends at 5.2 GHz")) :
            fill(0.1 + 0.0im, 1, 1)
        c = Circuit([("p1", "1", "0", Port(1; Z0 = 50.0)),
            ("c", "1", "2", Capacitor(100e-15)),
            ("b", "2", ScatteringParameters(data; nports = 1)),
            ("L", "2", "0", Inductor(1e-9))])
        for nbatches in (1, 2)
            @test_throws DomainError hblinsolve(2pi*[4.0e9, 6.0e9], c;
                nbatches = nbatches)
        end
    end

    @testset "ports at a temperature" begin
        # each port's termination sends in the thermal field of a matched
        # load at its temperature, nbar + 1/2 at every mode; the outputs
        # are the occupation of the waves leaving the ports and the
        # quantum efficiency with every input in its state
        w = 2pi*3e9
        warm(n, T) = Port(n; termination = MatchedTermination(temperature = T))
        # equilibrium: a lossy passive two port with its terminations and
        # its loss at one temperature emits the thermal state (Bosma)
        twoport(p1, p2, loss) = Circuit([:p1 => p1, :p2 => p2,
                :c1 => Capacitor(0.3e-12), :c2 => Capacitor(0.5e-12), :loss => loss],
            [((:p1, 1), (:c1, 1), (:loss, 1)), ((:p2, 1), (:c2, 1), (:loss, 2)),
                ((:p1, 2), (:p2, 2), (:c1, 2), (:c2, 2), Ground)])
        T = 0.3
        n = thermaloccupation(w, T)
        eq = hblinsolve([w], twoport(warm(1, T), warm(2, T), Resistor(30.0; temperature = T));
            keyedarrays = false, returnVout = true)
        @test eq.porttemperatures == [T, T]
        @test eq.Vout[:, :, 1] ≈ (n + 1/2)*I atol = 1e-12
        @test eq.nbar[:, 1] ≈ [n, n] rtol = 1e-12
        @test eq.QE[:, :, 1] ≈ abs2.(eq.S[:, :, 1])/(2n + 1) rtol = 1e-12
        # a matched attenuator of transmission tau whose loss is at Tl,
        # between ports at T1 and T2: what leaves each port is what the
        # other port sends in, attenuated, and the loss, and never its own
        # termination, which the matched attenuator does not reflect; the
        # ports listed out of their order, which is their numbers'
        tau, Tl, T1, T2 = 0.4, 0.1, 0.05, 4.0
        att = ScatteringParameters([0.0 sqrt(tau); sqrt(tau) 0.0]; zref = 50.0,
            noise = ThermalEquilibrium(Tl))
        pad = Circuit([(:p2, 2, 0, warm(2, T2)), (:att, 1, 2, att), (:p1, 1, 0, warm(1, T1))])
        a = hblinsolve([w], pad; keyedarrays = false)
        @test a.porttemperatures == [T1, T2]
        n1, n2, nl = thermaloccupation(w, T1), thermaloccupation(w, T2), thermaloccupation(w, Tl)
        @test a.nbar[2, 1] ≈ tau*n1 + (1 - tau)*nl rtol = 1e-10
        @test a.nbar[1, 1] ≈ tau*n2 + (1 - tau)*nl rtol = 1e-10
        @test a.QE[2, 1, 1] ≈ tau/(2(tau*(n1 + 1/2) + (1 - tau)*(nl + 1/2))) rtol = 1e-10
        # the output covariance, requested alone, is the inputs' noise
        # scattered and the noise the circuit adds, and its diagonal the
        # occupation plus the vacuum
        v = hblinsolve([w], pad; keyedarrays = false, returnVout = true,
            returnCnoise = true, returnQE = false, returnCM = false,
            returnnbar = false)
        sigma = Diagonal([n1 + 1/2, n2 + 1/2])
        @test v.Vout[:, :, 1] ≈ v.S[:, :, 1]*sigma*v.S[:, :, 1]' + v.Cnoise[:, :, 1] rtol = 1e-12
        @test real(diag(v.Vout[:, :, 1])) .- 1/2 ≈ a.nbar[:, 1] rtol = 1e-12
        # a pumped block built from part of a warm device takes the ports it
        # leaves out into itself: the device's port 2 dropped gives the
        # device with that port's termination as a resistor at its
        # temperature
        wp = 2pi*1e9
        ws = 2pi .* collect(range(2.9e9, 3.1e9; length = 5))
        device = hbsolve(ws, (wp,), [], (1,), (2,),
            twoport(Port(1), warm(2, T2), Resistor(30.0; temperature = Tl));
            threewavemixing = true, returnCnoise = true).linearized
        blk = LinearizedScattering(device, wp; ports = [1],
            noise = NoiseCovariance(device.Cnoise))
        viablock = hbsolve([ws[3]], (wp,), [], (1,), (2,),
            Circuit([(:p1, 1, 0, Port(1)), (:b, 1, blk)]);
            threewavemixing = true, keyedarrays = false).linearized
        lumped = hbsolve([ws[3]], (wp,), [], (1,), (2,),
            twoport(Port(1), Resistor(50.0; temperature = T2), Resistor(30.0; temperature = Tl));
            threewavemixing = true, keyedarrays = false).linearized
        @test viablock.nbar[:, 1] ≈ lumped.nbar[:, 1] rtol = 1e-8
        @test viablock.QE[:, :, 1] ≈ lumped.QE[:, :, 1] rtol = 1e-8
        # the port left out written without a termination, the circuit
        # holding its resistor: no termination comes into the block, whose
        # noise is the resistor's alone
        open2 = Circuit([:p1 => Port(1), :p2 => Port(2; termination = nothing),
                :rt => Resistor(50.0; temperature = T2), :c1 => Capacitor(0.3e-12),
                :c2 => Capacitor(0.5e-12), :loss => Resistor(30.0; temperature = Tl)],
            [((:p1, 1), (:c1, 1), (:loss, 1)), ((:p2, 1), (:rt, 1), (:c2, 1), (:loss, 2)),
                ((:p1, 2), (:p2, 2), (:rt, 2), (:c1, 2), (:c2, 2), Ground)])
        device2 = hbsolve(ws, (wp,), [], (1,), (2,), open2;
            threewavemixing = true, returnCnoise = true).linearized
        blk2 = LinearizedScattering(device2, wp; ports = [1],
            noise = NoiseCovariance(device2.Cnoise))
        viablock2 = hbsolve([ws[3]], (wp,), [], (1,), (2,),
            Circuit([(:p1, 1, 0, Port(1)), (:b, 1, blk2)]);
            threewavemixing = true, keyedarrays = false).linearized
        @test viablock2.nbar[:, 1] ≈ lumped.nbar[:, 1] rtol = 1e-8
        @test viablock2.QE[:, :, 1] ≈ lumped.QE[:, :, 1] rtol = 1e-8
        @test_throws ArgumentError MatchedTermination(temperature = -1.0)
    end

    @testset "the recovery of a sweep's transposed solve passes its check" begin
        # a lossy network of coupled inductors (kappa about 640 at the second
        # frequency), swept from the plan made at the first: the sweep is
        # KLU's. The plan its unscaled values match moves a row block, and
        # its factors at the second frequency recover by structured factors
        # of a plan of their own values, whose solves, the transposed one
        # included, agree with a dense solve
        c = Circuit(Any[(:p1, 2, 0, Port(1; Z0 = 35.09012941243595,
                termination = MatchedTermination(temperature = 0.12138622402295927))),
            (:p2, 3, 0, Port(2; Z0 = 6.051314286455148,
                termination = MatchedTermination(temperature = 0.00014365119134594463))),
            (:l1, 0, 1, Inductor(1.0334498396728075e-10; temperature = 0.3317831744477879)),
            (:r2, 1, 2, Resistor(219.53528978177386; temperature = 0.175379497988691)),
            (:r3, 2, 3, Resistor(2588.662921005946; temperature = 0.007854359261802864)),
            (:l4, 3, 4, Inductor(4.114959541684339e-11; temperature = 0.0009310664849706286)),
            (:l5, 3, 5, Inductor(1.3758414060821484e-7; temperature = 0.0036765650953714396)),
            (:r6, 1, 6, Resistor(296.49037242734954; temperature = 0.3224960011180995)),
            (:c7, 6, 2, Capacitor(2.6202955220788514e-13; temperature = 0.3810028787978858)),
            (:c8, 4, 5, Capacitor(1.0889805762479679e-10)),
            (:c9, 4, 5, Capacitor(2.0088501649005885e-13; temperature = 0.11536590192900507)),
            (:l10, 1, 5, Inductor(2.3047672019380532e-7; temperature = 2.4615313745983154e-6)),
            (:k11, :l5, :l10, MutualInductor(-0.7008777383599958)),
            (:k12, :l4, :l1, MutualInductor(-0.6487925333414079))])
        ws = [6.978572037323344e9, 2.350585984009833e10]
        sweep(; k...) = hblinsolve(ws, c; keyedarrays = false, returnVout = true, k...)
        sol = sweep()
        ref = sweep(factorization = JosephsonCircuits.KLUFactorization())
        @test flatapprox(sol.S, ref.S; rtol = 1e-12)
        @test flatapprox(sol.Vout, ref.Vout; rtol = 1e-12)
        SL = JosephsonCircuits.StructuredLU
        d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
        f = JosephsonCircuits.factorizationlayout(JosephsonCircuits.linearizedfactorization(),
            Int(d.lsys.Nmodes); backend = JosephsonCircuits.CPU())
        A1 = d.lsys.Asparse
        input, layout = SL.matrixpartition(A1, f)
        frozen = SL.blockplan(A1, input, layout, f)
        @test frozen.rowperm != frozen.perm
        # the sweep's plan is matched by the equilibrated values, which keep
        # every node block on its own rows
        swept = JosephsonCircuits.factorizationplan(f, A1).symbolic
        @test swept.rowperm == swept.perm
        p = SL.matrixplan(A1, input, layout, frozen, f)
        A2 = JosephsonCircuits.factorizationmatrix(p, A1)
        JosephsonCircuits.assemblesystemmatrix!(A2, d.lsys, [ws[2]])
        cache = JosephsonCircuits.FactorizationCache()
        cache.factorization = JosephsonCircuits.factorizationworkspace(p, A2)
        JosephsonCircuits.tryfactorize!(cache, f, A2)
        B = Matrix{ComplexF64}(d.bnm)
        for transposed in (false, true)
            X = similar(B)
            JosephsonCircuits.sweepsolve!(X, JosephsonCircuits.SweepCheck(), cache, f, A2, B,
                transposed, ws[2])
            @test X ≈ (transposed ? transpose(Matrix(A2)) : Matrix(A2))\B rtol = 1e-12
        end
        @test cache.factorization.fallback isa SL.Factors
        @test JosephsonCircuits.refinementrecord(cache.factorization).recovered == 1
        # a floating port across a capacitor, with a coupled inductor to a
        # node nothing else touches: the checked solves have a componentwise
        # backward error near one on rows which read only the rounding of
        # zero, and are accepted by their error by row there; against the
        # closed form, the capacitor alone between the port's nodes
        C2 = 2.4723894059008312e-12
        dangling = Circuit([(:p1, 2, 1, Port(1; Z0 = 50.0)),
            (:l1, 0, 1, Inductor(1.5225973974179985e-11)), (:c2, 1, 2, Capacitor(C2)),
            (:l3, 2, 3, Inductor(4.4333596465074274e-10)),
            (:k4, :l1, :l3, MutualInductor(0.059822822843714867))])
        wd = [1.6774785915912163e10, 7.524303951107166e10]
        sd = hblinsolve(wd, dangling; keyedarrays = false)
        @test sd.solverinfo == JosephsonCircuits.RefinementInfo(checked = 2)
        @test sd.S[1, 1, :] ≈ [(1/(im*w*C2) - 50)/(1/(im*w*C2) + 50) for w in wd] rtol = 1e-12
    end

    @testset "a recovery which needs pivoting across nodes reaches KLU" begin
        # coupled inductors of 0.9 and 2.2 pH, the second closed by a lossy
        # capacitor onto a node nothing else touches: at the three lowest
        # frequencies no plan of the node blocks factorizes the sweep's
        # matrix, and the recovery is KLU's; at the highest a plan of its
        # own values does, without KLU. Against the closed form of the
        # ports' impedances in BigFloat
        L1, C2, L3 = 9.031411149285898e-13, 1.42669091657027e-16, 2.150141288915564e-12
        C4, k = 1.5583324239514394e-16 - 8.047199014986807e-19im, 0.10037509792288841
        Z0 = [21.69502683824584, 71.08613458672777]
        c = Circuit(Any[(:p1, 2, 0, Port(1; Z0 = Z0[1])), (:p2, 1, 0, Port(2; Z0 = Z0[2])),
            (:l1, 0, 1, Inductor(L1)), (:c2, 0, 2, Capacitor(C2)), (:l3, 2, 3, Inductor(L3)),
            (:c4, 3, 2, Capacitor(C4)), (:k5, :l3, :l1, MutualInductor(k))])
        ws = [1.743035222426079e8, 2.2310887097217937e9, 6.061676063257957e9,
            7.760296632254213e10]
        function closedform(w)
            T = Complex{BigFloat}
            s = im*BigFloat(w)
            M = T[L1 k*sqrt(BigFloat(L1)*L3); k*sqrt(BigFloat(L1)*L3) L3]
            inc = T[1 0; 0 1; 0 -1] # l1 from node 1 to ground, l3 from node 2 to 3
            Y = inc*inv(s*M)*transpose(inc)
            Y[2, 2] += s*C2
            y = s*T(C4)
            Y[2, 2] += y; Y[3, 3] += y; Y[2, 3] -= y; Y[3, 2] -= y
            Z = inv(Y)[[2, 1], [2, 1]]
            R = Diagonal(sqrt.(T.(Z0)))
            return ComplexF64.(inv(R)*(Z - Diagonal(T.(Z0)))*inv(Z + Diagonal(T.(Z0)))*R)
        end
        sol = hblinsolve(ws, c; keyedarrays = false)
        @test sol.solverinfo.recovered == 4
        @test maximum(i -> opnorm(sol.S[:, :, i] - closedform(ws[i])), eachindex(ws)) <= 1e-14
        SL = JosephsonCircuits.StructuredLU
        d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
        f = JosephsonCircuits.factorizationlayout(JosephsonCircuits.linearizedfactorization(),
            Int(d.lsys.Nmodes); backend = JosephsonCircuits.CPU())
        p = JosephsonCircuits.factorizationplan(f, d.lsys.Asparse)
        A = JosephsonCircuits.factorizationmatrix(p, d.lsys.Asparse)
        B = Matrix{ComplexF64}(d.bnm)
        for (w, structured) in ((ws[1], false), (ws[4], true))
            JosephsonCircuits.assemblesystemmatrix!(A, d.lsys, [w])
            cache = JosephsonCircuits.FactorizationCache()
            cache.factorization = JosephsonCircuits.factorizationworkspace(p, A)
            JosephsonCircuits.tryfactorize!(cache, f, A)
            K = cache.factorization.fallback
            @test !isnothing(K) && (K isa SL.Factors) == structured
            X = similar(B)
            JosephsonCircuits.sweepsolve!(X, JosephsonCircuits.SweepCheck(), cache, f, A, B,
                false, w)
            @test X ≈ Matrix(A)\B rtol = 1e-12
        end
    end

    @testset "a sweep searches for its recovery's plan once" begin
        # a one-port of inductors, capacitors and resistors, `(name, node,
        # node, kind, value)`, with the first two inductors of `k` coupled
        SL = JosephsonCircuits.StructuredLU
        element(kind, v) = kind == :L ? Inductor(v) : kind == :C ? Capacitor(v) : Resistor(v)
        oneport(comps, k, p, q, Z0) = Circuit(Any[(:p1, p, q, Port(1; Z0));
            [(name, a, b, element(kind, v)) for (name, a, b, kind, v) in comps];
            (:k, k[1], k[2], MutualInductor(k[3]))])
        # its S in BigFloat, from the nodal admittance with the inductors'
        # inverse inductance matrix
        function reference(comps, k, p, q, Z0, w)
            setprecision(BigFloat, 256) do
                T = Complex{BigFloat}
                s = im*BigFloat(w)
                n = maximum(max(a, b) for (_, a, b, _, _) in comps)
                Y = zeros(T, n, n)
                stamp(a, b, y) = (a > 0 && (Y[a, a] += y); b > 0 && (Y[b, b] += y);
                    a > 0 && b > 0 && (Y[a, b] -= y; Y[b, a] -= y))
                L = [i for i in eachindex(comps) if comps[i][4] == :L]
                M = diagm(BigFloat[comps[i][5] for i in L])
                i1 = findfirst(i -> comps[i][1] == k[1], L)
                i2 = findfirst(i -> comps[i][1] == k[2], L)
                M[i1, i2] = M[i2, i1] = BigFloat(k[3])*sqrt(M[i1, i1]*M[i2, i2])
                inc = zeros(T, n, length(L))
                for (j, i) in enumerate(L)
                    a, b = comps[i][2], comps[i][3]
                    a > 0 && (inc[a, j] = 1)
                    b > 0 && (inc[b, j] = -1)
                end
                Y .+= inc*inv(s*T.(M))*transpose(inc)
                for (_, a, b, kind, v) in comps
                    kind == :C && stamp(a, b, s*BigFloat(v))
                    kind == :R && stamp(a, b, 1/BigFloat(v))
                end
                rhs = zeros(T, n)
                p > 0 && (rhs[p] = 1)
                q > 0 && (rhs[q] = -1)
                v = lu(Y)\rhs
                Z = (p > 0 ? v[p] : 0) - (q > 0 ? v[q] : 0)
                return ComplexF64((Z - Z0)/(Z + Z0))
            end
        end
        # each frequency solved in turn on one worker's factors, which keep
        # the search of each recovery for the next: the factors and each
        # frequency's recovery (its factors or KLU's); and the sweep's S, its
        # frequencies in one batch, against the reference, within ten times
        # KLU's sweep's error or 1e-12: the circuits are conditioned so that
        # KLU's own error reaches 3e-9, and its routes, a sweep's or a
        # recovery's refined solve, differ in their rounding
        function sweep(comps, k, p, q, Z0, ws)
            c = oneport(comps, k, p, q, Z0)
            d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
            f = JosephsonCircuits.factorizationlayout(JosephsonCircuits.linearizedfactorization(),
                Int(d.lsys.Nmodes); backend = JosephsonCircuits.CPU())
            plan = JosephsonCircuits.factorizationplan(f, d.lsys.Asparse)
            A = JosephsonCircuits.factorizationmatrix(plan, d.lsys.Asparse)
            cache = JosephsonCircuits.FactorizationCache()
            cache.factorization = JosephsonCircuits.factorizationworkspace(plan, A)
            B = Matrix{ComplexF64}(d.bnm)
            fallbacks = Any[]
            for w in ws
                JosephsonCircuits.assemblesystemmatrix!(A, d.lsys, [w])
                JosephsonCircuits.tryfactorize!(cache, f, A)
                X = similar(B)
                JosephsonCircuits.sweepsolve!(X, JosephsonCircuits.SweepCheck(), cache, f, A,
                    B, false, w)
                push!(fallbacks, cache.factorization.fallback)
            end
            ref = [reference(comps, k, p, q, Z0, w) for w in ws]
            S = hblinsolve(ws, c; keyedarrays = false, nbatches = 1).S[1, 1, :]
            logs, Sklu = Test.collect_test_logs(min_level = Base.CoreLogging.Warn) do
                hblinsolve(ws, c; keyedarrays = false,
                    factorization = JosephsonCircuits.KLUFactorization()).S[1, 1, :]
            end
            # a frequency KLU's sweep refused is warned of and bounds nothing
            @test length(logs) == any(isnan, Sklu)
            bound = [isnan(s) ? 1e-12 : max(1e-12, 10*abs(s - r)) for (s, r) in zip(Sklu, ref)]
            accurate = all(abs.(S .- ref) .<= bound)
            return cache.factorization, fallbacks, accurate
        end
        # a coupled pair among capacitors, inductors and resistors: several
        # frequencies recover by a plan of their own, which one search
        # makes for all of them
        comps = [(:e1, 1, 0, :L, 5.0354906076806235e-11),
            (:e2, 2, 1, :L, 4.3822604985291055e-12),
            (:e3, 3, 1, :L, 3.007598980852292e-7), (:e4, 4, 2, :R, 1.0098388844455637),
            (:e5, 5, 2, :R, 39.29273168523506), (:e6, 6, 0, :R, 133.02619855601475),
            (:e7, 6, 1, :C, 3.1550090629772785e-12), (:e8, 1, 0, :R, 76.06465314140176)]
        ws = [9.77997715488914e8, 3.316406649890928e8, 1.386452519775719e8,
            2.114722021621458e8, 2.8734505066995472e10, 3.8049794314290136e8,
            2.0749587048956357e11, 1.0201761799253944e9]
        F, fallbacks, accurate = sweep(comps, (:e2, :e1, 0.9999999951852759), 6, 0, 50.0, ws)
        searched = filter(G -> G isa SL.Factors, fallbacks)
        @test length(searched) >= 2 && all(G -> G === F.rematched, searched)
        @test accurate
        # a 1.2 pH inductor coupled at k = 1 - 2e-9 to one of 9.1 uH: the
        # componentwise error of every frequency's solve stalls on rows
        # which read only the rounding of zero, and is accepted by row
        # there, without a recovery
        comps = [(:e1, 1, 0, :L, 0.00017316222225378), (:e2, 2, 1, :L, 9.078558101759028e-6),
            (:e3, 3, 2, :C, 3.1877277171713086e-14), (:e4, 4, 1, :C, 3.725621090165618e-8),
            (:e5, 5, 0, :L, 1.2312650036956475e-12), (:e6, 6, 1, :C, 1.5827114008736253e-13),
            (:e7, 7, 5, :L, 9.268048141836996e-10)]
        ws = [1.184961663254823e10, 6.612116895301714e12, 1.8987986058318372e11,
            1.055459212632591e11, 1.126054807957723e9, 7.153770570962039e10]
        F, fallbacks, accurate = sweep(comps, (:e5, :e2, 0.9999999980426861), 1, 0,
            29.800740074564587, ws)
        @test all(isnothing, fallbacks) && F.refinement.checked == length(ws)
        @test accurate
        # a 0.4 mH inductor coupled at k = 0.78 to one of 4.4 pH, among
        # capacitors and two resistors: at 1.8e12 rad/s, where the nodal
        # matrix's condition is 2e13, how the frequencies are split changes
        # the recovery's factorization, and the results of one batch and of
        # six differ by 3e-8; each is within the bound of the reference
        comps = [(:e1, 1, 0, :C, 1.4770249518952456e-16), (:e2, 2, 0, :L, 1.0726348701574426e-10),
            (:e3, 3, 1, :C, 3.2167536588532347e-14), (:e4, 4, 1, :L, 0.0003966939564960577),
            (:e5, 5, 0, :R, 0.1254691697562227), (:e6, 6, 0, :C, 1.3286821292915762e-11),
            (:e7, 7, 1, :C, 9.183527884135216e-14), (:e8, 8, 5, :L, 1.310776976256077e-8),
            (:e9, 9, 7, :L, 2.4497628719901525e-9), (:e10, 3, 1, :L, 4.409598342885556e-12),
            (:e11, 7, 1, :C, 5.929786227946737e-16), (:e12, 8, 7, :R, 0.26034412963091896),
            (:e13, 7, 8, :C, 4.948016047392606e-9)]
        k, Z0 = (:e10, :e4, 0.7757963005385609), 2.43753291223529
        ws = [4.133993640731845e7, 1.352458024285686e11, 5.172912798779322e9,
            3.387544263550298e8, 1.82105119458857e12, 6.105965539019434e9]
        c = oneport(comps, k, 9, 0, Z0)
        ref = [reference(comps, k, 9, 0, Z0, w) for w in ws]
        Sklu = hblinsolve(ws, c; keyedarrays = false,
            factorization = JosephsonCircuits.KLUFactorization()).S[1, 1, :]
        for nbatches in (1, 6)
            S = hblinsolve(ws, c; keyedarrays = false, nbatches).S[1, 1, :]
            @test all(abs.(S .- ref) .<= max.(1e-12, 10 .* abs.(Sklu .- ref)))
        end
    end

    @testset "a sweep through any factorization is accurate at a small pivot" begin
        # T6-3: a port on a coupled pair in series (1.3 and 2.7 nH, k =
        # 1/2) with 1 aF at the midpoint, where `w^2 L2 C` is 2.7e-7: the
        # elimination's pivot on the midpoint's rows loses that term, and an
        # unchecked solve S by 1e-10. Each factorization's checked solve,
        # against the closed form of the impedance
        L1, L2, C, w = 1.3e-9, 2.7e-9, 1e-18, 1e10
        M = 0.5*sqrt(L1*L2)
        c = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:l1, 1, 2, Inductor(L1)),
            (:l2, 2, 0, Inductor(L2)), (:k, :l1, :l2, MutualInductor(0.5)),
            (:c, 2, 0, Capacitor(C))])
        Z = im*w*(L1 + M) + (1 + w^2*M*C)*im*w*(M + L2)/(1 - w^2*L2*C)
        for factorization in (JosephsonCircuits.linearizedfactorization(),
                JosephsonCircuits.KLUFactorization(), JosephsonCircuits.LUFactorization())
            sol = hblinsolve([w], c; keyedarrays = false, factorization)
            @test sol.solverinfo.checked == 1 && sol.solverinfo.unresolved == 0
            @test abs(sol.S[1, 1, 1] - (Z - 50)/(Z + 50)) <= 1e-14
        end
    end

    @testset "a solve above the acceptance is refused in one form" begin
        # a floating port across a 9 mOhm resistor and a lossy inductor, with
        # coupled inductors of 325 and 180 uH (a condition of 7e13 at the
        # two higher frequencies): through the structured factors and
        # through KLU the componentwise error of those solves stalls
        # between 1e-11 and 1e-10 on rows which read small entries above the
        # rounding, after the refinement and the recovery; the frequencies
        # are refused, their outputs `NaN`, counted and named in one
        # warning, and the third is solved. UMFPACK's solves meet the
        # acceptance. Against the closed form of the port's impedance in
        # BigFloat
        L1, C2, L3 = 3.2493461945965347e-4, 2.3506290241336536e-16, 1.7965212597395805e-4
        R4, L5, k = 0.009055059188034901, 1.6751870026178285e-9 - 3.1484224006494123e-11im,
            -0.27755086995272277
        c = Circuit(Any[(:p1, 4, 2, Port(1; Z0 = 50.0)), (:l1, 0, 1, Inductor(L1)),
            (:c2, 1, 2, Capacitor(C2)), (:l3, 2, 3, Inductor(L3)), (:r4, 1, 4, Resistor(R4)),
            (:l5, 2, 4, Inductor(L5)), (:k6, :l1, :l3, MutualInductor(k))])
        ws = [1.603941939197172e11, 1.1362350215042924e11, 3.77344819431898e8]
        function closedform(w)
            T = Complex{BigFloat}
            s = im*BigFloat(w)
            # the branch admittances of the coupled pair, then the nodal matrix
            Yb = inv(s*T[L1 k*sqrt(L1*L3); k*sqrt(L1*L3) L3])
            inc = T[1 0; 0 1; 0 -1; 0 0] # l1 from node 1 to ground, l3 from 2 to 3
            Y = inc*Yb*transpose(inc)
            stamp(a, b, y) = (Y[a, a] += y; Y[b, b] += y; Y[a, b] -= y; Y[b, a] -= y)
            stamp(1, 2, s*C2); stamp(1, 4, 1/T(R4)); stamp(2, 4, 1/(s*T(L5)))
            v = lu(Y)\T[0, -1, 0, 1]
            Z = v[4] - v[2]
            return ComplexF64((Z - 50)/(Z + 50))
        end
        for factorization in (JosephsonCircuits.linearizedfactorization(),
                JosephsonCircuits.KLUFactorization())
            sol = @test_logs (:warn,) match_mode = :any hblinsolve(ws, c;
                keyedarrays = false, factorization)
            info = sol.solverinfo
            @test info.checked == 3 && info.recovered >= 2 && info.unresolved == 2
            @test all(isnan, sol.S[:, :, 1:2])
            @test abs(sol.S[1, 1, 3] - closedform(ws[3])) <= 1e-15
        end
        sol = hblinsolve(ws, c; keyedarrays = false,
            factorization = JosephsonCircuits.LUFactorization())
        @test sol.solverinfo == JosephsonCircuits.RefinementInfo(checked = 3)
        @test maximum(abs.(sol.S[1, 1, :] .- closedform.(ws))) <= 1e-15
    end

    @testset "a structured solve is accepted by its componentwise error only" begin
        # a nearly perfectly coupled pair of 60 and 92 uH among small
        # capacitors, swept from the plan of 76 Mrad/s: at 1.6 Trad/s the
        # checked solve's refinement stalls at a componentwise error of 2e-3,
        # 1e-5 on a row which reads entries of the solution's own size, while
        # its error by row is 3e-17; that solve is wrong in S by 3e-3 and is
        # recovered. Against KLU's sweep
        c = Circuit(Any[(:p1, 1, 2, Port(1; Z0 = 18.0)), (:l1, 1, 0, Inductor(6.0e-5)),
            (:c2, 2, 0, Capacitor(8.0e-9)), (:l3, 4, 3, Inductor(9.2e-5)),
            (:l4, 5, 2, Inductor(2.3e-12)), (:c5, 6, 4, Capacitor(6.0e-15)),
            (:c6, 2, 4, Capacitor(7.1e-16)), (:c7, 5, 3, Capacitor(9.6e-8)),
            (:c8, 4, 3, Capacitor(1.3e-11)), (:c9, 1, 5, Capacitor(6.8e-8)),
            (:k10, :l3, :l1, MutualInductor(-0.999999999974))])
        ws = [7.6e7, 1.6e12]
        sol = hblinsolve(ws, c; keyedarrays = false)
        ref = hblinsolve(ws, c; keyedarrays = false,
            factorization = JosephsonCircuits.KLUFactorization())
        @test maximum(abs, flat(sol.S) .- flat(ref.S)) <= 1e-7
    end

    @testset "a refinement which stalls on rows of rounding goes on by row" begin
        # an inductor to a node nothing else touches beside a nearly
        # perfectly coupled pair of 0.8 and 130 uH: the transposed solve's
        # componentwise error stays at one on the dangling inductor's rows,
        # which read entries of 1e-11 of the solution's largest; judged by
        # row there, a step of refinement takes those entries to the
        # rounding and the error from 1e-11 to 1e-16, and the solve is
        # accepted. Against KLU's sweep, which the 0.8e9 condition bounds
        c = Circuit(Any[(:p1, 7, 0, Port(1; Z0 = 23.814567172786333)),
            (:c1, 1, 0, Capacitor(1.1313057363250002e-12)),
            (:c2, 2, 1, Capacitor(1.8920703946594286e-15)),
            (:c3, 3, 2, Capacitor(3.698843025415603e-12)), (:l4, 4, 3, Inductor(8.0e-7)),
            (:l5, 5, 4, Inductor(1.3e-4)), (:c6, 6, 2, Capacitor(3.794265005739215e-12)),
            (:r7, 7, 6, Resistor(0.0026676904062110417)), (:l8, 8, 7, Inductor(2.0e-5)),
            (:c9, 9, 5, Capacitor(2.2e-14)), (:k10, :l5, :l4, MutualInductor(-0.9999985784208647))])
        ws = [5.439078586294864e9]
        sol = hblinsolve(ws, c; keyedarrays = false)
        ref = hblinsolve(ws, c; keyedarrays = false,
            factorization = JosephsonCircuits.KLUFactorization())
        @test sol.solverinfo == JosephsonCircuits.RefinementInfo(checked = 1)
        @test maximum(abs, flat(sol.S) .- flat(ref.S)) <= 1e-9
    end

    @testset "a row joined to the solution by the rounding of a coefficient" begin
        # four junctions on two ports, pumped at the second tone, which
        # excites no harmonic of even order: grounded behind the capacitor,
        # the couplings by those harmonics are stored as the rounding of
        # zero, 1e-34 of their row's largest, and the modes they join to an
        # excited one hold 1e-32 of it. A step of refinement takes every
        # other row within the acceptance, and the solve is accepted.
        # Against the same circuit grounded at the ports' common node, whose
        # solve meets the componentwise acceptance
        function scattering(ground, factorization)
            n(i) = i == ground ? 0 : i == 0 ? ground : i
            c = Circuit(Any[(:p1, n(2), n(5), Port(1; Z0 = 490.85)),
                (:j1, n(5), n(1), JosephsonJunction(1.203e-9)),
                (:j2, n(3), n(5), JosephsonJunction(1.597e-10)),
                (:c1, n(0), n(2), Capacitor(6.096e-13)),
                (:p2, n(1), n(5), Port(2; Z0 = 50.0)),
                (:j3, n(2), n(5), JosephsonJunction(2.375e-10)),
                (:j4, n(3), n(2), JosephsonJunction(1.047e-10))])
            sol = hbsolve([4.191e10], (3.438e10, 3.8594e10),
                [(mode = (0, 1), port = 1, current = 5.8e-7)], (2, 2), (4, 4), c;
                rtol = 1e-12, keyedarrays = false, factorization).linearized
            return sol.S, sol.solverinfo
        end
        for factorization in (JosephsonCircuits.linearizedfactorization(),
                JosephsonCircuits.KLUFactorization())
            S, info = scattering(0, factorization)
            Sref, _ = scattering(5, factorization)
            @test info == JosephsonCircuits.RefinementInfo(checked = 1)
            @test maximum(abs, flat(S) .- flat(Sref)) <= 1e-10
        end
    end

    @testset "a frequency whose values the frozen matching does not suit is checked" begin
        # two coupled pairs of inductors from 64 fH to 614 uH, swept over
        # four decades: the plan made at the highest frequency keeps every
        # row block on its own rows, which at the three lowest frequencies
        # leaves a pivot below the matching's threshold of its rows; their
        # factors grow little, and unchecked their solves
        # miss S by up to 5e-9 in this order and by 1e-16 in the other.
        # Against the closed form of the port's impedance in BigFloat
        L = Dict(:l2 => (1, 2, 5.092235445070225e-9), :l4 => (2, 4, 0.000614472756515411),
            :l5 => (4, 3, 6.410283668567524e-13), :l7 => (0, 2, 5.171007437582862e-9),
            :l9 => (4, 2, 7.049811148135618e-11))
        K = [(:l4, :l5, -0.3529975072408444), (:l9, :l2, 0.9710576940877376)]
        R1, C3, C6, C8 = 13770.689631668196, 5.004037709748603e-8, 8.164685048724641e-8,
            7.632645532881116e-17
        net = Any[(:p1, 3, 0, Port(1; Z0 = 50.0)), (:r1, 0, 1, Resistor(R1)),
            (:c3, 1, 3, Capacitor(C3)), (:c6, 0, 2, Capacitor(C6)), (:c8, 4, 0, Capacitor(C8))]
        append!(net, [(n, a, b, Inductor(l)) for (n, (a, b, l)) in L])
        append!(net, [(Symbol(:k, i), a, b, MutualInductor(k)) for (i, (a, b, k)) in enumerate(K)])
        c = Circuit(net)
        ws = [1.0001080292801067e7, 1.953471251512033e7, 3.416711389179196e8, 5.557026469078289e11]
        function closedform(w)
            T = Complex{BigFloat}
            s = im*BigFloat(w)
            names = collect(keys(L))
            M = T[i == j ? L[a][3] : 0 for (i, a) in enumerate(names), (j, b) in enumerate(names)]
            for (a, b, k) in K
                i, j = findfirst(==(a), names), findfirst(==(b), names)
                M[i, j] = M[j, i] = k*sqrt(BigFloat(L[a][3])*L[b][3])
            end
            inc = zeros(T, 4, length(names))
            for (j, n) in enumerate(names)
                a, b = L[n]
                a > 0 && (inc[a, j] = 1)
                b > 0 && (inc[b, j] = -1)
            end
            Y = inc*inv(s*M)*transpose(inc)
            stamp(a, b, y) = (a > 0 && (Y[a, a] += y); b > 0 && (Y[b, b] += y);
                a > 0 && b > 0 && (Y[a, b] -= y; Y[b, a] -= y))
            stamp(0, 1, 1/T(R1)); stamp(1, 3, s*C3); stamp(0, 2, s*C6); stamp(4, 0, s*C8)
            Z = (lu(Y)\T[0, 0, 1, 0])[3]
            return ComplexF64((Z - 50)/(Z + 50))
        end
        ref = closedform.(ws)
        for order in (identity, reverse)
            sol = hblinsolve(order(ws), c; keyedarrays = false)
            @test maximum(abs.(sol.S[1, 1, :] .- order(ref))) <= 1e-12
        end
    end

    @testset "a sweep's plan delays the blocks its order makes singular" begin
        # perfectly coupled inductors: in the nested dissection order the
        # device takes, in the identity matching, a node block is singular
        # at every frequency until the blocks after it are eliminated; the
        # plan delays it and the structured factors solve every frequency
        # without KLU (the matching of the pair's inductance matrix moves
        # their rows instead)
        c, wp, src, ws = testk1sweepcircuit()
        nl = hbnlsolve(wp, (6, 3), src, c; keyedarrays = false, dc = true, odd = true, even = true)
        sweep(f) = hblinsolve(ws, c; nonlinear = nl, Nmodulationharmonics = (2, 2), keyedarrays = false,
            returnSnoise = true, factorization = f)
        sol = sweep(JosephsonCircuits.StructuredLU.structuredfactorization(order = :dissection,
            matching = false))
        ref = sweep(JosephsonCircuits.KLUFactorization())
        @test sol.solverinfo.recovered == 0
        for f in (:S, :Snoise, :QE)
            @test maximum(abs, flat(getfield(sol, f)) .- flat(getfield(ref, f))) < 1e-12*maximum(abs, getfield(ref, f))
        end
    end

    @testset "a near perfectly coupled pair keeps its rows where the plan lifts its cancellation" begin
        # inductors coupled at k = ±(1 - 1e-13) under two pumps: the pair's
        # inductance matrix pivots at 2e-13, but the plan eliminates the
        # node block they join before them, which lifts the cancellation;
        # the matching keeps their rows, and the sweep is as accurate as KLU's
        JC = JosephsonCircuits
        wp = (2.611272384815755e10, 4.089837845515174e10)
        src = [(mode = (1, 0), port = 1, current = 6.293038153682287e-8),
            (mode = (0, 1), port = 1, current = 2.7111228714991182e-8)]
        ws = [2.9915933762909187e10, 8.202444970972882e10]
        for k in (1 - 1e-13, -(1 - 1e-13))
            c = Circuit(Any[("Cg1", "1", "0", Capacitor(2.434823529858911e-13)),
                ("Cg2", "2", "0", Capacitor(1.8697636779084156e-14)),
                ("L3", "1", "2", Inductor(7.934151022949312e-11)),
                ("K4", "1", "2", NonlinearInductor(1.4701622462725477e-10,
                    PolynomialCPR([1.0, 0.0, -0.004128788187602384]))),
                ("L5", "1", "2", Inductor(1.6492904778805193e-9)),
                ("M6", "L3", "L5", MutualInductor(k)),
                ("P7", "1", "0", Port(1; Z0 = 50.0))])
            nl = hbnlsolve(wp, (6, 3), src, c; keyedarrays = false, dc = true, odd = true, even = true)
            sweep(; kw...) = hblinsolve(ws, c; nonlinear = nl, Nmodulationharmonics = (2, 2),
                keyedarrays = false, kw...)
            sol = sweep()
            ref = sweep(factorization = JC.KLUFactorization())
            @test maximum(abs, flat(sol.S) .- flat(ref.S)) < 1e-11*maximum(abs, ref.S)
            d = sweep(debuglsys = true)
            f = JC.factorizationlayout(d.factorization, Int(d.Nmodes); backend = JC.CPU(),
                currents = (d.Nnodes - 1) .+ eachindex(d.coupledbranches))
            p = JC.factorizationplan(f, d.lsys.Asparse).symbolic
            @test p.rowperm == p.perm
            # the device sweep's matching, on the CPU backend, of the first
            # frequency's scaled values, the recovery's too
            ds = JC.devicesolutions(d.lsys, Matrix{ComplexF64}(d.bnm), ws, JC.CPU(),
                (full = true, rows = nothing); factorization = f)
            bt, st = ds.batch, ds.batch.structured
            JC.loadfrequencies!(ds, 1)
            JC.assemblesweep!(bt.nzval, bt.plan, ds.wsdev)
            JC.equilibrate!(bt.nzval, bt.equil, JC.CPU())
            @test JC.devicematching(bt, st, bt.nzval) == eachindex(st.roworder)
            JC.releasesweep!(ds)
        end
    end

    @testset "a row block the coupled pivots move leaves the solves to the growth screen" begin
        # pairs of parallel inductors coupled at k = 1 - 1e-9 along a line:
        # the matching judges each pair's second current by its pivot of
        # cancellation and moves its row block, which the matching by the
        # blocks' own pivots does not; the factors grow little, every solve
        # is checked and none recovered, and with `check = false` the screen
        # passes every solve unchecked
        n = 4
        net = Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:p2, n, 0, Port(2; Z0 = 50.0))]
        for i in 1:n
            push!(net, (Symbol(:cg, i), i, 0, Capacitor(4e-13)))
            i < n && push!(net, (Symbol(:la, i), i, i + 1, Inductor(6.0e-10)),
                (Symbol(:lb, i), i + 1, i, Inductor(3.1e-10)),
                (Symbol(:k, i), Symbol(:la, i), Symbol(:lb, i), MutualInductor(1 - 1e-9)))
        end
        c = Circuit(net)
        ws = 2pi .* collect(range(5e9, 9e9, length = 5))
        sol = hblinsolve(ws, c; keyedarrays = false)
        ref = hblinsolve(ws, c; keyedarrays = false, factorization = JosephsonCircuits.KLUFactorization())
        @test sol.solverinfo == JosephsonCircuits.RefinementInfo(checked = length(ws))
        @test maximum(abs, flat(sol.S) .- flat(ref.S)) < 1e-12*maximum(abs, ref.S)
        unchecked = hblinsolve(ws, c; keyedarrays = false,
            factorization = StructuredFactorization(check = false))
        @test unchecked.solverinfo == JosephsonCircuits.RefinementInfo()
        @test maximum(abs, flat(unchecked.S) .- flat(ref.S)) < 1e-12*maximum(abs, ref.S)
        d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
        f = JosephsonCircuits.factorizationlayout(d.factorization, Int(d.Nmodes);
            backend = JosephsonCircuits.CPU(), currents = (d.Nnodes - 1) .+ eachindex(d.coupledbranches))
        p = JosephsonCircuits.factorizationplan(f, d.lsys.Asparse).symbolic
        @test p.rowperm != p.perm
        @test !p.checkmoved
    end

    @testset "a sweep's solves are as accurate as KLU's of the same frequency" begin
        # T6-2: a near perfectly coupled pair (k = 1 - 7e-9) among losses and
        # a warm resistor. The transposed solve of the fourth frequency, which
        # the noise outputs read S from, has a componentwise backward error of
        # 764 epsilons through the sweep's factors, and an S 2.6e-7 from the
        # reference, 25 times the backward stable bound (10 eps times the
        # condition, 1.1e-8); the refinement to the acceptance brings it
        # within an epsilon, and S to KLU's
        ws = [7.509489646815081e7, 7.57174078640341e7, 1.8032060148660213e10,
            2.107901463854852e10, 2.3600877168595465e11, 3.525149642164327e12]
        c = Circuit([
            ("E1", 1, 0, Inductor(3.6207422323208648e-6 - 2.271731739303891e-16im)),
            ("E2", 2, 1, Inductor(0.00021391687304795026)),
            ("E3", 3, 2, Resistor(0.04456617581647667)),
            ("E4", 4, 2, Resistor(0.0012749716092457853; temperature = 0.13025950203548356)),
            ("E5", 5, 0, Capacitor(3.403664321902745e-9)),
            ("E6", 6, 3, NonlinearInductor(1.0078559584976e-9, PolynomialCPR([1.0, 0.0, -0.1]))),
            ("E7", 7, 4, Capacitor(1.5101388053193906e-10)),
            ("E8", 8, 5, Resistor(22.201665991034513; temperature = 2.151084751703857)),
            ("E9", 2, 7, Inductor(7.187091376723376e-6)),
            ("E10", 4, 1, JosephsonJunction(3.735190742819896e-10)),
            ("E11", 7, 0, Resistor(76.4880619257977)),
            ("E12", 7, 5, NonlinearInductor(3.968571818062548e-10, PolynomialCPR([1.0, 0.0, -0.1]))),
            ("K3", "E2", "E9", MutualInductor(-0.9999999933561748)),
            ("P2", 7, 0, Port(2; Z0 = 4.206277642333224,
                termination = MatchedTermination(temperature = 0.0035056985918277797))),
            ("P1", 1, 5, Port(1; Z0 = 51.42369506920896)),
            ("P3", 6, 0, Port(3; Z0 = 234.85817155029477,
                termination = MatchedTermination(temperature = 0.001048315323549288))),
            ("P4", 8, 0, Port(4; Z0 = 879.7554247153431))])
        sweep(; kw...) = hblinsolve(ws, c; keyedarrays = false, temperature = 0.026147193143495694,
            returnCnoise = true, kw...)
        sol = sweep()
        ref = sweep(factorization = JosephsonCircuits.KLUFactorization())
        @test maximum(abs, sol.S[:, :, 4] .- ref.S[:, :, 4]) <= 1e-8
    end

    @testset "an unterminated port with its resistor against a matched port" begin
        # two ports joined by a series resistor; port 2 matched at T, and the
        # same port written as termination = nothing with the resistor Z0 at
        # T across it, the form the Port docstring gives for a circuit that
        # holds its own termination. S is the same. The waves leaving port 1
        # carry its own vacuum reflected, the termination's noise transmitted
        # and the series resistor's: (S11^2 + (1 - S11^2 - S21^2))/2 +
        # S21^2 (nbar + 1/2) in closed form. The unterminated port has no
        # environment and brings no noise of its own: the resistor's is
        # counted once, as the circuit's
        w = 2*pi*5e9; Z0 = 50.0; Rs = 30.0; T = 0.05
        port2(term) = Port(2; Z0 = Z0, termination = term)
        matched = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)), (:rs, 1, 2, Resistor(Rs)),
            (:p2, 2, 0, port2(MatchedTermination(temperature = T)))])
        explicit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)), (:rs, 1, 2, Resistor(Rs)),
            (:p2, 2, 0, port2(nothing)), (:rt, 2, 0, Resistor(Z0; temperature = T))])
        a, b = map((matched, explicit)) do c
            hblinsolve([w], c; keyedarrays = false, returnVout = true)
        end
        S11 = Rs/(Rs + 2*Z0); S21 = 2*Z0/(Rs + 2*Z0)
        sigma = thermaloccupation(w, T) + 1/2
        v11 = (S11^2 + 1 - S11^2 - S21^2)/2 + S21^2*sigma
        @test a.portterminated == [true, true]
        @test b.portterminated == [true, false]
        @test flatapprox(b.S, a.S; rtol = 1e-14)
        @test real(a.Vout[1, 1, 1]) ≈ v11 rtol = 1e-12
        @test real(b.Vout[1, 1, 1]) ≈ v11 rtol = 1e-12
        @test b.nbar[1, 1] ≈ a.nbar[1, 1] rtol = 1e-10
        @test b.QE[1, :, 1] ≈ a.QE[1, :, 1] rtol = 1e-12
        # the commutation relation of port 1 sums the resistor's channel,
        # not the column of the unterminated port as well
        @test a.CM[1, 1] ≈ 1 rtol = 1e-12
        @test b.CM[1, 1] ≈ 1 rtol = 1e-12
        # the wave an unterminated port reports is the voltage across it,
        # sqrt(Z0) (a2 + b2) of the matched port: its variance there is
        # that of the outgoing wave, of the termination's field and of
        # their correlation S22 sigma, twice
        @test real(b.Vout[2, 2, 1]) ≈ real(a.Vout[2, 2, 1]) + (1 + 2*S11)*sigma rtol = 1e-12
        @test b.Vout[1, 2, 1] ≈ a.Vout[1, 2, 1] + S21*sigma rtol = 1e-12
    end

    @testset "the commutation relations over every kind of input" begin
        # an output's commutation relation sums each input once: a port
        # matched warm, a series resistor, an unterminated port's own
        # resistor (the port itself no input), and both ports of a block
        # which states its noise, the one facing port 1 in the vacuum and
        # the other at 1e16 quanta. CM at port 1 is one whatever stands
        # beside it (the block's quiet channel was dropped beside the hot
        # one, B1)
        T = 0.05
        c = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0,
                termination = MatchedTermination(temperature = T))),
            (:rs, 1, 2, Resistor(30.0)),
            (:p2, 2, 0, Port(2; Z0 = 50.0, termination = nothing)),
            (:rt, 2, 0, Resistor(50.0; temperature = T)),
            (:x, 2, 3, ScatteringParameters(zeros(2, 2); zref = 50.0,
                noise = NoiseCovariance([0.5 0.0; 0.0 1e16]))),
            (:p3, 3, 0, Port(3; Z0 = 50.0))])
        s = hblinsolve([2pi*5e9], c; keyedarrays = false)
        @test s.portterminated == [true, false, true]
        @test s.CM[1, 1] ≈ 1 rtol = 1e-12
    end
end
