using JosephsonCircuits
using JosephsonCircuits: ComponentNotSupportedError, elaborate
using LinearAlgebra
using Test
isdefined(Main, :flatapprox) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

@testset verbose=true "component models" begin

    @testset "matrix providers and evaluation" begin
        # constant provider with conjugate symmetry
        S = [0.0 0.8im; 0.8im 0.0]
        blk = ScatteringParameters(S)
        ws = [-2*pi*5e9, 2*pi*5e9]
        dest = zeros(Complex{Float64}, 2, 2, 2)
        JosephsonCircuits.evaluatescattering!(dest, blk, ws)
        @test dest[:,:,2] == S
        @test dest[:,:,1] == conj.(S)

        # tabulated provider: interpolation and extrapolation policies
        freqs = [1.0, 2.0, 3.0]
        vals = zeros(Complex{Float64}, 1, 1, 3)
        vals[1,1,:] .= [0.1, 0.3, 0.5]
        tblk = ScatteringParameters((freqs, vals))
        d = zeros(Complex{Float64}, 1, 1, 1)
        JosephsonCircuits.evaluatescattering!(d, tblk, [1.5])
        @test d[1,1,1] ≈ 0.2
        @test_throws ArgumentError JosephsonCircuits.evaluatescattering!(
            d, tblk, [4.0])
        tconst = ScatteringParameters((freqs, vals); extrapolation = :constant)
        JosephsonCircuits.evaluatescattering!(d, tconst, [4.0])
        @test d[1,1,1] ≈ 0.5
        tlin = ScatteringParameters((freqs, vals); extrapolation = :linear)
        JosephsonCircuits.evaluatescattering!(d, tlin, [4.0])
        @test d[1,1,1] ≈ 0.7
        # unitary knots do not prove a lossless interpolant: S = 1 and
        # S = -1 interpolate to a perfect absorber between them, and a
        # linearly extrapolated table is unbounded
        JC = JosephsonCircuits
        @test !JC.provablylossless(ScatteringParameters(([1.0, 3.0],
            reshape(ComplexF64[1, -1], 1, 1, 2))))
        @test JC.provablylossless(ScatteringParameters(([1.0, 3.0],
            reshape(ComplexF64[1, 1], 1, 1, 2))))
        @test JC.provablylossless(ScatteringParameters(([1.0, 3.0],
            reshape(ComplexF64[1, 1], 1, 1, 2)); extrapolation = :constant))
        @test !JC.provablylossless(ScatteringParameters(([1.0, 3.0],
            reshape(ComplexF64[1, 1], 1, 1, 2)); extrapolation = :linear))
        @test_throws ArgumentError ScatteringParameters(([1.0, 3.0],
            reshape(ComplexF64[1, -1], 1, 1, 2)); noise = Lossless())
        # and a table declared lossless is held to a bound on its
        # interpolant which is rigorous and close: a delay line sampled a
        # hundred times a radian of its phase, whose spline departs from
        # unitary by about 1e-9, is bounded within a small factor of what
        # a dense sampling of the spline finds, and may be declared so
        wl = collect(range(2pi*0.5e9, 2pi*1.5e9; length = 629))
        Sl = zeros(ComplexF64, 2, 2, length(wl))
        for (k, w) in enumerate(wl)
            Sl[:, :, k] .= [0 cis(-w*1e-9); cis(-w*1e-9) 0]
        end
        line = ScatteringParameters((wl, Sl); noise = Lossless())
        dense = collect(range(wl[1], wl[end]; length = 20*length(wl)))
        Sd = zeros(ComplexF64, 2, 2, length(dense))
        JC.evaluateprovider!(Sd, line.provider, dense)
        actual = maximum(k -> JC.unitaritydeviation(view(Sd, :, :, k)), axes(Sd, 3))
        @test actual <= JC.unitaritybound(line.provider) <= 3*actual
        # strictly increasing frequencies required, so a repeated knot,
        # which would put a zero interval under the interpolation, is out
        @test_throws ArgumentError ScatteringParameters(([2.0, 1.0],
            vals[:,:,1:2]))
        @test_throws ArgumentError ScatteringParameters(([1.0, 1.0],
            vals[:,:,1:2]))
        @test_throws ArgumentError ScatteringParameters((freqs, vals);
            interpolation = :quartic)

        # cubic interpolation: exact at the knots, and it follows a
        # rotating phase where the chords cut across it
        fdense = collect(range(1.0, 10.0, 50))
        Sphase = zeros(Complex{Float64}, 1, 1, 50)
        for (k, w) in enumerate(fdense)
            Sphase[1,1,k] = 0.9*cis(-2*w)
        end
        pcub = ScatteringParameters((fdense, Sphase))
        plin = ScatteringParameters((fdense, Sphase); interpolation = :linear)
        JosephsonCircuits.evaluatescattering!(d, pcub, [fdense[7]])
        @test d[1,1,1] ≈ Sphase[1,1,7] atol = 1e-14
        errc = errl = 0.0
        for k in 1:49
            w = (fdense[k] + fdense[k+1])/2
            JosephsonCircuits.evaluatescattering!(d, pcub, [w])
            errc = max(errc, abs(d[1,1,1] - 0.9*cis(-2*w)))
            JosephsonCircuits.evaluatescattering!(d, plin, [w])
            errl = max(errl, abs(d[1,1,1] - 0.9*cis(-2*w)))
        end
        @test errc < errl/10
        # `:linear` extrapolation continues with the interpolant's end
        # slope; `:constant` holds the end value
        pext = ScatteringParameters((fdense, Sphase); extrapolation = :linear)
        JosephsonCircuits.evaluatescattering!(d, pext, [10.0 + 1e-3])
        endslope = pext.provider.endslopes[1,1,2]
        @test d[1,1,1] ≈ Sphase[1,1,end] + endslope*1e-3 atol = 1e-14
        @test abs(endslope - (-2*im)*0.9*cis(-20.0)) < 0.05
        pconst = ScatteringParameters((fdense, Sphase);
            extrapolation = :constant)
        JosephsonCircuits.evaluatescattering!(d, pconst, [11.0])
        @test d[1,1,1] == Sphase[1,1,end]

        # a table too short for a cubic takes the highest order it
        # determines: three samples their parabola, two their line
        f3 = [1.0, 2.0, 4.0]
        v3 = zeros(Complex{Float64}, 1, 1, 3)
        par(w) = 0.3 + 0.1*w - 0.02*w^2 + im*0.01*w^2
        for (k, w) in enumerate(f3)
            v3[1,1,k] = par(w)
        end
        p3 = ScatteringParameters((f3, v3))
        JosephsonCircuits.evaluatescattering!(d, p3, [3.1])
        @test d[1,1,1] ≈ par(3.1) atol = 1e-14
        p2 = ScatteringParameters(([1.0, 3.0],
            reshape(Complex{Float64}[0.2, 0.6], 1, 1, 2)))
        JosephsonCircuits.evaluatescattering!(d, p2, [2.0])
        @test d[1,1,1] ≈ 0.4 atol = 1e-14

        # callable provider requires nports
        f(w) = [0.0 exp(-im*w*1e-12); exp(-im*w*1e-12) 0.0]
        @test_throws ArgumentError ScatteringParameters(f)
        cblk = ScatteringParameters(f; nports = 2)
        d2 = zeros(Complex{Float64}, 2, 2, 1)
        JosephsonCircuits.evaluatescattering!(d2, cblk, [2*pi*5e9])
        @test d2[2,1,1] ≈ exp(-im*2*pi*5e9*1e-12)

        # passivity validation; an active block declares its noise, which
        # is held to the minimum the commutation relations require, here
        # |I - S S'|/2 = 3I/2
        @test_throws ArgumentError ScatteringParameters([0.0 2.0; 2.0 0.0])
        active = ScatteringParameters([0.0 2.0; 2.0 0.0];
            noise = NoiseCovariance([1.5 0.0; 0.0 1.5]))
        @test active.nports == 2
        @test active.noise.provider isa JosephsonCircuits.ConstantMatrixProvider
        @test_throws ArgumentError ScatteringParameters([0.0 2.0; 2.0 0.0];
            noise = NoiseCovariance([1.0 0.0; 0.0 1.0]))
        @test_throws ArgumentError NoiseCovariance([3.0 0.0; 0.0 3.0]; atol = -1.0)
        # noise covariance must be Hermitian
        @test_throws ArgumentError ScatteringParameters([0.0 2.0; 2.0 0.0];
            noise = NoiseCovariance([1.5 1.0; 0.0 1.5]))
        # thermal equilibrium noise model carries the temperature
        blkT = ScatteringParameters(S; noise = ThermalEquilibrium(20e-3))
        @test blkT.noise.temperature == 20e-3
        # a noise model or a negative frequency rule the solvers do not
        # read is refused where the block is built
        for kw in ((noise = :lossless,), (noise = 4.0,), (negative_frequency = :native,))
            @test_throws ArgumentError ScatteringParameters(S; kw...)
        end
        # a temperature is finite and nonnegative, and so is a table's
        # frequency, which a sorted check alone lets through
        @test_throws ArgumentError ThermalEquilibrium(-1.0)
        @test_throws ArgumentError Resistor(50.0; temperature = NaN)
        @test_throws ArgumentError Capacitor(1e-12; temperature = -2.0)
        @test Inductor(1e-9; temperature = 0).temperature === 0.0
        @test_throws ArgumentError ScatteringParameters(([1.0, NaN, 3.0], vals))
        @test_throws ArgumentError ScatteringParameters(([1.0, 2.0, Inf], vals))

        # reference impedance handling
        @test ScatteringParameters(S; zref = 30.0).zref == [30.0, 30.0]
        @test ScatteringParameters(S; zref = [50.0, 75.0]).zref == [50.0, 75.0]
        @test_throws DimensionMismatch ScatteringParameters(S; zref = [50.0])
        @test_throws ArgumentError ScatteringParameters(S; zref = -50.0)
    end

    @testset "transmission line" begin
        Z0, len = 50.0, 1e-3
        tl = TransmissionLine(Z0, len)
        @test tl isa ScatteringParameters
        @test tl.zref == [Z0, Z0]
        @test tl.negative_frequency isa Native
        w = 2*pi*5e9
        d = zeros(Complex{Float64}, 2, 2, 2)
        JosephsonCircuits.evaluatescattering!(d, tl, [w, -w])
        delay = len/JosephsonCircuits.speed_of_light
        @test d[2,1,1] ≈ exp(-im*w*delay)
        @test d[1,1,1] == 0
        # native evaluation satisfies the conjugation identity by construction
        @test d[:,:,2] ≈ conj.(d[:,:,1])
    end

    @testset "nonlinear inductors and current phase relations" begin
        jj = JosephsonJunction(100e-12)
        @test jj isa NonlinearInductor
        @test JosephsonCircuits.issinusoidal(jj)
        @test JosephsonJunction(Ic = JosephsonCircuits.phi0/100e-12).L0 ≈ 100e-12

        p = PolynomialCPR([1.0, 0.0, -1/6])
        @test p(0.1) ≈ 0.1 - 0.1^3/6
        # inductors written from equal expansions are equal, as a set of
        # them sees, and ones from different expansions are not
        twice = Set([NonlinearInductor(1e-9, p), NonlinearInductor(1e-9, PolynomialCPR([1.0, 0.0, -1/6]))])
        @test length(twice) == 1
        @test NonlinearInductor(1e-9, p) != NonlinearInductor(1e-9, PolynomialCPR([1.0, 0.0, -1/5]))
        dp = JosephsonCircuits.cprderivative(p)
        @test dp(0.0) ≈ 1.0
        @test dp(0.2) ≈ 1.0 - 0.2^2/2
        # the linear coefficient must be one
        @test_throws ArgumentError PolynomialCPR([2.0, 0.0])
        @test_throws ArgumentError PolynomialCPR(Float64[])
        # a relation which is neither the Josephson one nor a polynomial
        mycpr(x) = x - x^3/6
        nl = NonlinearInductor(1e-9, mycpr)
        @test !JosephsonCircuits.issinusoidal(nl)
        # a snail written as its expansion compiles as a junction, with
        # the relation kept beside the table; see test/nonlinearinductor.jl
        c = Circuit([:snail => NonlinearInductor(1e-9, p),
                     :r => Resistor(50.0), :p1 => Port(1; termination = nothing)],
            [((:p1, 1), (:r, 1), (:snail, 1)),
             ((:p1, 2), (:r, 2), (:snail, 2), Ground)])
        @test JosephsonCircuits.ninstances(elaborate(c)) == 3
        psc = compile(c)
        i = findfirst(==("snail"), psc.componentnames)
        @test psc.componenttypes[i] == :Lj
        @test psc.junctioncprs[i].a == [0.0, 1.0, 0.0, -1/6]
        # a relation which is neither the Josephson one nor a polynomial
        # is refused, since no solver can write it down
        cn = Circuit([:nl => nl, :r => Resistor(50.0),
                      :p1 => Port(1; termination = nothing)],
            [((:p1, 1), (:r, 1), (:nl, 1)),
             ((:p1, 2), (:r, 2), (:nl, 2), Ground)])
        @test_throws ComponentNotSupportedError compile(cn)
        # a table of mixed relations evaluates each over its own
        # junctions, on the layout of harmonic balance, the junction
        # last, and of the transient, the junction first, and a subset
        # of the junctions in another order reads its own rows
        JC = JosephsonCircuits
        cprs = [nothing, PolynomialCPR([1.0, 0.2, -1/6]), nothing,
            PolynomialCPR([1.0, 0.0, -0.1, 0.0, 0.01])]
        r = JC.junctionrelations(cprs)
        f(j, x) = isnothing(cprs[j]) ? sin(x) : cprs[j](x)
        df(j, x) = isnothing(cprs[j]) ? cos(x) : JC.cprderivative(cprs[j])(x)
        phases = [0.3*t - 0.2*j for t in 1:5, j in 1:4]
        @test JC.applyrelationlast!(similar(phases), phases, r.value, r, sin) ≈
            [f(j, phases[t, j]) for t in 1:5, j in 1:4] atol = 1e-15
        @test JC.derivativeat(r, permutedims(phases)) ≈
            [df(j, phases[t, j]) for j in 1:4, t in 1:5] atol = 1e-15
        @test JC.relationat(JC.hostrelations(r, [4, 1]), phases[2, [4, 1]]) ≈
            [f(4, phases[2, 4]), f(1, phases[2, 1])] atol = 1e-15
        @test JC.sinusoidalmask(r) == [true, false, true, false]
        # a sinusoidal junction lowers to the legacy Lj component
        c2 = Circuit([:jj => JosephsonJunction(100e-12), :p1 => Port(1; termination = nothing),
                      :r => Resistor(50.0)],
            [((:p1, 1), (:r, 1), (:jj, 1)),
             ((:p1, 2), (:r, 2), (:jj, 2), Ground)])
        psc = compile(c2)
        @test psc.componenttypes[findfirst(==("jj"),
            psc.componentnames)] == :Lj
    end

    @testset "touchstone loading" begin
        path = joinpath(mktempdir(), "attenuator.s2p")
        open(path, "w") do io
            write(io, "# GHz S MA R 50\n")
            write(io, "1.0 0.0 0.0 0.5 0.0 0.5 0.0 0.0 0.0\n")
            write(io, "2.0 0.0 0.0 0.5 0.0 0.5 0.0 0.0 0.0\n")
        end
        @test_throws ArgumentError ScatteringParameters(path; noise = Lossless())
        # a line is lossless at every frequency, so it may say so
        @test TransmissionLine(50.0, 1e-3; noise = Lossless()).noise isa Lossless
        blk = ScatteringParameters(path)
        @test blk.nports == 2
        @test blk.zref == [50.0, 50.0]
        d = zeros(Complex{Float64}, 2, 2, 1)
        JosephsonCircuits.evaluatescattering!(d, blk, [2*pi*1.5e9])
        @test d[2,1,1] ≈ 0.5
        # a conflicting explicit zref is an error
        @test_throws ArgumentError ScatteringParameters(path; zref = 30.0)
        # the file is tabulated data: its derivatives are read as a
        # table's, and a form, which only a callable has, is refused
        dfile = ScatteringParameters(path; derivatives = (L = fill(0.1 + 0im, 2, 2),))
        JosephsonCircuits.evaluateprovider!(d, Dict(dfile.derivatives)[:L], [2*pi*1.5e9])
        @test d[:, :, 1] == fill(0.1 + 0im, 2, 2)
        @test_throws ArgumentError ScatteringParameters(path; form = :inplace)
        # an explicit 50 Ohms is a statement like any other, not an
        # omission: against a 75 Ohm file it conflicts, and omitted the
        # file's value is taken
        path75 = joinpath(mktempdir(), "attenuator75.s2p")
        open(path75, "w") do io
            write(io, "# GHz S MA R 75\n")
            write(io, "1.0 0.0 0.0 0.5 0.0 0.5 0.0 0.0 0.0\n")
            write(io, "2.0 0.0 0.0 0.5 0.0 0.5 0.0 0.0 0.0\n")
        end
        @test ScatteringParameters(path75).zref == [75.0, 75.0]
        @test ScatteringParameters(path75; zref = 75.0).zref == [75.0, 75.0]
        @test_throws ArgumentError ScatteringParameters(path75; zref = 50.0)
        # Y and Z parameters are converted to S at the file's reference
        # impedances: a 100 ohm load, normalized to 50 ohms in a version 1
        # file and in ohms and siemens at 25 ohms in a version 2 one, and
        # a series 100 ohm resistor as the admittances of a two port, each
        # reproduce the resistor in a circuit
        dir = mktempdir()
        file(name, text) = (p = joinpath(dir, name); write(p, text); p)
        v2(param, ref, rows) = "[Version] 2.0\n# GHz $(param) RI R $(ref)\n" *
            "[Number of Ports] $(isqrt(length(split(rows[1])) ÷ 2))\n" *
            (length(split(rows[1])) == 8 ? "[Two-Port Data Order] 12_21\n" : "") *
            "[Number of Frequencies] 2\n[Network Data]\n1.0 $(rows[1])\n2.0 $(rows[1])\n[End]\n"
        wt = 2pi*1.5e9
        loaded(entry) = hblinsolve([wt], Circuit([(:p1, 1, 0, Port(1)), entry]); keyedarrays = false).S
        for path in (file("z1.s1p", "# GHz Z RI R 50\n1.0 2.0 0.0\n2.0 2.0 0.0\n"),
                file("y1.s1p", "# GHz Y RI R 50\n1.0 0.5 0.0\n2.0 0.5 0.0\n"),
                file("z2.s1p", v2("Z", 25, ["100.0 0.0"])),
                file("y2.s1p", v2("Y", 25, ["0.01 0.0"])),
                file("z2db.s1p", replace(v2("Z", 25, ["40.0 0.0"]), "RI" => "DB")))
            @test flatapprox(loaded((:x, 1, ScatteringParameters(path))),
                loaded((:x, 1, 0, Resistor(100.0))); atol = 1e-12)
        end
        series(x) = hblinsolve([wt], Circuit([(:p1, 1, 0, Port(1)), (:x, 1, 2, x),
            (:p2, 2, 0, Port(2))]); keyedarrays = false).S
        yseries = file("y2.s2p", v2("Y", 50, ["0.01 0.0 -0.01 0.0 -0.01 0.0 0.01 0.0"]))
        @test flatapprox(series(ScatteringParameters(yseries)),
            series(Resistor(100.0)); atol = 1e-12)
        # an open circuit written as an admittance reflects everything
        dopen = zeros(ComplexF64, 1, 1, 1)
        JosephsonCircuits.evaluatescattering!(dopen, ScatteringParameters(
            file("open.s1p", "# GHz Y RI R 50\n1.0 0.0 0.0\n2.0 0.0 0.0\n")), [wt])
        @test dopen[1, 1, 1] ≈ 1
        # data whose conversion is singular at a frequency, an impedance or
        # admittance of minus the reference, or such a hybrid two port, are
        # refused naming the file and the frequency
        for (name, text) in (("zpole.s1p", "# GHz Z RI R 1\n1 3 0\n2 -1 0\n"),
                ("ypole.s1p", "# GHz Y RI R 1\n1 3 0\n2 -1 0\n"),
                ("hpole.s2p", "# GHz H RI R 1\n1 3 0 0 0 0 0 1 0\n2 -1 0 0 0 0 0 1 0\n"))
            path = file(name, text)
            err = try
                ScatteringParameters(path)
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin(path, sprint(showerror, err)) &&
                occursin("frequency 2", sprint(showerror, err))
        end
        # the hybrid parameters of a two port reproduce their circuits: H
        # = [R1 1; -1 1/R2] of a series R1 = 30 then a shunt R2 = 120, and
        # G = [1/R1 -1; 1 R2] of a shunt R1 then a series R2, stated in
        # version 2 and normalized to R 50 in version 1 (h11 = R1/50, h22 =
        # 50/R2, g11 = 50/R1, g22 = R2/50, the ratios as they are, in the
        # order 21_12), and version 1 Y and Z data in dB (z = 2 is 6.02
        # dB), read as the specification states them.
        circuit(entries...) = hblinsolve([wt], Circuit(Any[entries...]); keyedarrays = false).S
        ports(n) = ((Symbol(:p, i), i, 0, Port(i)) for i in 1:n)
        hseries = circuit(ports(2)..., (:r1, 1, 2, Resistor(30.0)), (:r2, 2, 0, Resistor(120.0)))
        gseries = circuit(ports(2)..., (:r1, 1, 0, Resistor(30.0)), (:r2, 1, 2, Resistor(120.0)))
        version2(p, v) = "[Version] 2.0\n# GHz $(p) RI R 50\n[Number of Ports] 2\n[Two-Port Data Order] 12_21\n" *
            "[Number of Frequencies] 2\n[Network Data]\n" * join("$(f) " * join(("$(x) 0" for x in v), " ") * "\n" for f in (1.0, 2.0)) *
            "[End]\n"
        version1(p, v) = "# GHz $(p) RI R 50\n" * join("$(f) " * join(("$(x) 0" for x in v), " ") * "\n" for f in (1.0, 2.0))
        twoport(text) = circuit(ports(2)..., (:x, 1, 2, ScatteringParameters(file("hybrid.ts", text))))
        @test flatapprox(twoport(version2("H", [30, 1, -1, 1/120])), hseries; atol = 1e-12)
        @test flatapprox(twoport(version2("G", [1/30, -1, 1, 120])), gseries; atol = 1e-12)
        h1 = version1("H", [30/50, -1, 1, 50/120])
        g1 = version1("G", [50/30, 1, -1, 120/50])
        @test flatapprox(twoport(h1), hseries; atol = 1e-12)
        @test flatapprox(twoport(g1), gseries; atol = 1e-12)
        zdb = "# GHz Z DB R 50\n" * join("$(f) $(20log10(2)) 0.0\n" for f in (1.0, 2.0))
        ydb = "# GHz Y DB R 50\n" * join("$(f) $(20log10(0.5)) 0.0\n" for f in (1.0, 2.0))
        for text in (zdb, ydb)
            @test flatapprox(loaded((:x, 1, ScatteringParameters(file("db.s1p", text)))),
                loaded((:x, 1, 0, Resistor(100.0))); atol = 1e-12)
        end
        # mixed-mode data are converted to single-ended data (Touchstone
        # 2.0, Appendix A), and each file reproduces its circuit: a series
        # 150 ohm resistor as mixed-mode S (Sdd = (R - 2r0)/(R + 2r0), Scc =
        # 1); the same with a 75 ohm shunt at a single-ended port between
        # the modes, as mixed-mode Y (Ydd = 1/R, Y33 = 1/75, Ycc = 0); and
        # shunts of 30 and 120 ohms as mixed-mode Z with port 1 the
        # reference (Zdd = 150, Zcc = 37.5, Zdc = Zcd = (120 - 30)/2)
        mixed(param, order, ref, values) = "[Version] 2.0\n# GHz $(param) RI R 50\n" *
            "[Number of Ports] $(length(order))\n" *
            (length(order) == 2 ? "[Two-Port Data Order] 12_21\n" : "") *
            "[Number of Frequencies] 2\n[Reference] $(ref)\n" *
            "[Mixed-Mode Order] $(join(order, " "))\n[Network Data]\n" *
            join("$(f) " * join(("$(x) 0" for x in values), " ") * "\n" for f in (1.0, 2.0)) * "[End]\n"
        smixed = file("smixed.ts", mixed("S", ["D1,2", "C1,2"], "50 50", [0.2, 0, 0, 1]))
        @test flatapprox(circuit(ports(2)..., (:x, 1, 2, ScatteringParameters(smixed))),
            circuit(ports(2)..., (:x, 1, 2, Resistor(150.0))); atol = 1e-12)
        ymixed = file("ymixed.ts", mixed("Y", ["D1,2", "S3", "C1,2"], "50 50 50",
            [1/150, 0, 0, 0, 1/75, 0, 0, 0, 0]))
        @test flatapprox(circuit(ports(3)..., (:x, 1, 2, 3, ScatteringParameters(ymixed))),
            circuit(ports(3)..., (:x, 1, 2, Resistor(150.0)), (:y, 3, 0, Resistor(75.0))); atol = 1e-12)
        zmixed = file("zmixed.ts", mixed("Z", ["D2,1", "C2,1"], "50 50", [150, 45, 45, 37.5]))
        @test flatapprox(circuit(ports(2)..., (:x, 1, 2, ScatteringParameters(zmixed))),
            circuit(ports(2)..., (:x, 1, 0, Resistor(30.0)), (:y, 2, 0, Resistor(120.0))); atol = 1e-12)
        # values at the edge of double precision: a frequency whose angular
        # frequency overflows, and mixed-mode data whose single-ended
        # conversion overflows, are errors which name the file
        refusal(p) = try
                ScatteringParameters(p); nothing
            catch err
                err
            end
        for p in (file("wide.s1p", "# Hz S RI R 50\n1 0.5 0\n1e308 0.5 0\n"),
                file("huge.ts", mixed("S", ["D1,2", "C1,2"], "50 50", fill(1.5e308, 4))))
            err = refusal(p)
            @test err isa ArgumentError && occursin(p, sprint(showerror, err))
        end
        # a pair of unequal reference impedances, and an order that does
        # not name each port once, are refused: by the conversion, and in a
        # file by the reader or by the conversion, either way as an
        # argument error which names the file
        for (order, ref, parsed) in [(["D1,2", "C1,2"], "50 75", [('D', [1, 2]), ('C', [1, 2])]),
                (["D1,2", "S2"], "50 50", [('D', [1, 2]), ('S', [2])])]
            p = file("refused.ts", mixed("S", order, ref, [0.2, 0, 0, 1]))
            err = refusal(p)
            @test err isa ArgumentError && occursin(p, sprint(showerror, err))
            @test_throws ArgumentError JosephsonCircuits.mixedmodetosingleended!(
                reshape(ComplexF64[0.2, 0, 0, 1], 2, 2, 1), "s", parsed,
                parse.(Float64, split(ref)), "data")
        end
        # a count the reader cannot parse, or which overflows, is refused
        # naming the file as well
        for count in ("x", "99999999999999999999")
            p = file("count.s1p", "[Version] 2.0\n# GHz S RI R 50\n[Number of Ports] $(count)\n")
            err = refusal(p)
            @test err isa ArgumentError && occursin(p, sprint(showerror, err))
        end
        # nonsymmetric data of five ports, two pairs in reverse order about
        # a single-ended port, from mixed modes formed by their definitions:
        # voltages `Tv V`, currents `inv(Tv') I` and waves `Tw a`, whose D
        # and C rows have unit norm
        order = [('D', [4, 3]), ('S', [5]), ('C', [2, 1]), ('D', [2, 1]), ('C', [4, 3])]
        Tv = [0 0 -1 1 0; 0 0 0 0 1; 0.5 0.5 0 0 0; -1 1 0 0 0; 0 0 0.5 0.5 0]
        Ti = inv(transpose(Tv))
        Tw = Diagonal([1/sqrt(2), 1, sqrt(2), 1/sqrt(2), sqrt(2)]) * Tv
        single = [complex(i + 2.0j, i*j - 3.0) for i in 1:5, j in 1:5]
        for (p, mm) in (("s", Tw * single / Tw), ("y", Ti * single / Tv), ("z", Tv * single / Ti))
            N = reshape(mm, 5, 5, 1)
            JosephsonCircuits.mixedmodetosingleended!(N, p, order, [50.0, 50, 75, 75, 60], "data")
            @test N[:, :, 1] ≈ single rtol = 1e-14
        end
    end

    @testset "one contract for a block's data" begin
        JC = JosephsonCircuits
        # the same data gets the same verdict stored, where the block is
        # checked when it is built, and as a callable, which the solve
        # checks at its frequency: a 40 dB amplifier's covariance which is
        # Hermitian to a part in 1e9 of its size, and one which is not
        w0 = 2pi*5e9
        amp = ComplexF64[0 0; 100 0]
        V = ComplexF64[2e5 1e5; 1e5+2e-4 2e5]
        two(b) = Circuit([(:p1, 1, 0, Port(1)), (:b, 1, 2, b), (:p2, 2, 0, Port(2))])
        verdict(f) = try
            f(); true
        catch e
            e isa ArgumentError || rethrow()
            false
        end
        for (Vk, accepted) in ((V, true), (V .+ ComplexF64[0 0; 1 0], false))
            stored = verdict(() -> ScatteringParameters(amp; noise = NoiseCovariance(Vk)))
            called = verdict(() -> hblinsolve([w0], two(ScatteringParameters(amp;
                noise = NoiseCovariance(w -> Vk))); keyedarrays = false, returnCnoise = true))
            @test stored == called == accepted
        end
        # a nearly lossless two port declared lossless is held to the
        # block's atol, as a constant and as a table
        g = sqrt(1 - 1e-7)
        nearly = ComplexF64[0 g; g 0]
        @test_throws ArgumentError ScatteringParameters(nearly; noise = Lossless())
        @test ScatteringParameters(nearly; noise = Lossless(), atol = 1e-6).atol == 1e-6
        @test ScatteringParameters(([1.0, 2.0], repeat(nearly, 1, 1, 2)); noise = Lossless(),
            extrapolation = :constant, atol = 1e-6) isa ScatteringParameters
        # and with the default Passive model the same tolerance says
        # whether it needs the channels of its loss
        @test JC.provablylossless(ScatteringParameters(nearly; atol = 1e-6))
        @test !JC.provablylossless(ScatteringParameters(nearly))
        # every kind of stored data is held to the contract: a piecewise
        # table as scattering data and as a covariance
        fs = collect(range(1.0, 5.0; length = 5))
        bands(A) = JC.piecewisetable(vcat(fs, fs .+ 100), cat(A, A; dims = 3); step = 1.0)
        @test_throws ArgumentError ScatteringParameters(bands(repeat(ComplexF64[0 2; 2 0], 1, 1, 5)))
        @test_throws ArgumentError ScatteringParameters(bands(repeat(ComplexF64[0 1; 1 0], 1, 1, 5));
            noise = Lossless())
        skew = repeat(ComplexF64[2 0.5; 0.5 2], 1, 1, 5)
        skew[1, 2, 3] += 1e-3
        @test_throws ArgumentError ScatteringParameters(ComplexF64[0 0.5; 0.5 0];
            noise = NoiseCovariance(bands(skew)))
        # A rotation of a constant covariance against a constant scattering
        # matrix meets the commutation relations at some frequencies and
        # not at others, so the construction leaves them to the solve,
        # which checks every frequency it evaluates the block at: this
        # one is the least covariance the block can emit at wq, where the
        # delay turns a quarter, and less than it must emit at zero and at
        # 2 wq
        S = ComplexF64[0.3 0.5; 0.5 0.3]
        K = I - S*S'
        taus = [0.4e-9, 0.0]
        wq = pi/2/taus[1]
        turn(w) = [cis(w*(taus[p] - taus[q])) for p in 1:2, q in 1:2]
        rotated = ScatteringParameters(S; noise = NoiseCovariance(
            JC.RotatedMatrixProvider(JC.ConstantMatrixProvider(K/2 .* conj.(turn(wq))), taus)))
        Vq = K/2 .* conj.(turn(wq))
        @test JC.commutationmargin(Vq, K, JC.commutationscales!(zeros(2), Vq, S)) < -0.1
        @test abs(hblinsolve([wq], two(rotated); keyedarrays = false, returnCM = true).CM[1, 1]) ≈ 1 atol = 1e-8
        @test_throws ArgumentError hblinsolve([2wq], two(rotated); keyedarrays = false, returnCnoise = true)
        # a stated zero frequency matrix is held square, finite and real
        # whatever its element type, `Float64`, the type it is stored as,
        # among them
        @test_throws DimensionMismatch ScatteringDC([1.0 0 0; 0 1.0 0])
        @test_throws ArgumentError ScatteringDC([NaN 0; 0 1.0])
    end

    @testset "a derivative is read as the block's data is" begin
        JC = JosephsonCircuits
        # tabulated, it is interpolated and extrapolated as the block's
        # data: beyond the table the block holds its end value, and so
        # does its derivative
        fs = collect(range(1.0, 5.0; length = 9))
        S = reshape(ComplexF64.(0.1 .+ 0.01 .* fs), 1, 1, :)
        dS = reshape(fill(0.01 + 0im, 9), 1, 1, :)
        blk = ScatteringParameters((fs, S); extrapolation = :constant, interpolation = :linear,
            derivatives = (x = (fs, dS),))
        at(p, w) = JC.evaluateprovider!(zeros(ComplexF64, 1, 1, 1), p, [w])[1]
        x = Dict(blk.derivatives)[:x]
        @test at(x, 6.0) == at(x, 5.0)
        @test x.interpolation == :linear
        # and a block which writes into a destination may state its
        # derivative as data, which is not called at all
        inplace = ScatteringParameters((d, w) -> fill!(d, 0.1 + 0.01w); nports = 1, form = :inplace,
            derivatives = (x = (fs, dS), y = (d, w) -> fill!(d, 0.01 + 0im)))
        @test first.(inplace.derivatives) == [:x, :y]
        @test at(Dict(inplace.derivatives)[:x], 2.0) ≈ 0.01
        @test at(Dict(inplace.derivatives)[:y], 2.0) ≈ 0.01
    end

    @testset "a block's derivatives are no part of its type" begin
        # blocks which differ in the names of their derivatives alone are one
        # type, so what is compiled for a block is compiled once for them
        fs = collect(range(1.0, 5.0; length = 9))
        S = reshape(ComplexF64.(0.1 .+ 0.01 .* fs), 1, 1, :)
        dS = reshape(fill(0.01 + 0im, 9), 1, 1, :)
        @test typeof(ScatteringParameters((fs, S); derivatives = (a = (fs, dS),))) ===
            typeof(ScatteringParameters((fs, S); derivatives = (b = (fs, dS),)))
    end

    @testset "a rotation moves the reference planes of a covariance" begin
        JC = JosephsonCircuits
        # its two sides carry opposite phases, as a correlation's do, so it
        # is refused as the scattering data of a block, ordinary or pumped,
        # and its phase turns and does not scale
        through = JC.TabulatedMatrixProvider([1.0, 2.0], repeat(ComplexF64[0 1; 1 0], 1, 1, 2))
        turned = JC.RotatedMatrixProvider(through, [1e-10, 0.0])
        @test_throws ArgumentError ScatteringParameters(turned)
        @test_throws ArgumentError LinearizedScattering([turned], 2pi*1e9; harmonics = [0], nports = 2)
        @test_throws ArgumentError JC.RotatedMatrixProvider(through, [0.0, 0.0]; phase = 2.0)
        @test JC.RotatedMatrixProvider(through, [0.0, 0.0]; phase = cis(0.7)).phase ≈ cis(0.7)
    end
end

@testset "shared signed provider evaluation and rational workspace" begin
    JC = JosephsonCircuits
    # the response of a realization by a dense solve, the reference the
    # Schur factors are held to
    response(A, B, C, D, w) = D + C*((im*w*I - A) \ B)
    S = [0.1 0.2im; -0.2im 0.1]
    V = Matrix(1.0I,2,2)
    for rule in (ConjugateSymmetry(),Native())
        block = ScatteringParameters(S;noise=NoiseCovariance(V),negative_frequency=rule)
        frequencies = [-1.,0.,2.]
        scattering = zeros(ComplexF64,2,2,3)
        covariance = similar(scattering)
        buffer = Float64[]
        JC.evaluatescattering!(scattering,block,frequencies,buffer)
        JC.evaluatecovariance!(covariance,block,frequencies,buffer)
        for (i,w) in enumerate(frequencies)
            @test scattering[:,:,i] == (rule isa ConjugateSymmetry && w<0 ? conj.(S) : S)
            @test covariance[:,:,i] == V
        end
    end
    # a defective realization, which has no usable eigenvectors, goes
    # through the Schur factors; two workspaces on one set of factors are
    # independent
    A = [-2. 1.;0. -2.]; B = [1. 0.;0. 1.]; C = [0.2 0.1;0. 0.3]; D=zeros(2,2)
    rf = JC.resolventfactors(A,B,C)
    work1 = JC.ResolventWorkspace(rf); work2 = JC.ResolventWorkspace(rf)
    out1 = zeros(ComplexF64,2,2); out2=similar(out1)
    for w in (-3.,0.,1.,4.)
        JC.rationaltransfer!(out1,rf,D,w,work1)
        saved = copy(out1)
        JC.rationaltransfer!(out2,rf,D,w+1,work2)
        @test out1 == saved
        @test out1 ≈ response(A,B,C,D,w)
        @test out2 ≈ response(A,B,C,D,w+1)
    end
    provider = JC.RationalScatteringProvider(A,B,C,D)
    ws = collect(range(-4.,4.;length=21))
    out = zeros(ComplexF64,2,2,length(ws))
    JC.evaluateprovider!(out,provider,ws)
    @test all(out[:,:,k] ≈ response(A,B,C,D,w) for (k,w) in enumerate(ws))
    # the provider holds a copy of its realization and the factors of it
    # it takes when it is built, so it evaluates the realization it was
    # given whatever becomes of the caller's matrices; another
    # realization is another provider
    held = copy(out)
    A[1,1] = -3.
    JC.evaluateprovider!(out,provider,ws)
    @test out == held
    JC.evaluateprovider!(out,JC.RationalScatteringProvider(A,B,C,D),ws)
    @test all(out[:,:,k] ≈ response(A,B,C,D,w) for (k,w) in enumerate(ws))
    # complex pairs are 2 by 2 blocks of the real Schur form: a
    # realization of three damped resonances under a similarity which is
    # not orthogonal, against a dense solve at each frequency, at the
    # resonances and away from them, one frequency at a time and many
    blocks = zeros(6,6)
    for (k,(a,w0)) in enumerate(((0.1,1.0),(1e-4,2.5),(0.3,4.0)))
        blocks[2k-1:2k,2k-1:2k] = [-a w0; -w0 -a]
    end
    similarity = Matrix(1.0I,6,6) + 0.4*triu(ones(6,6),1)
    A2 = similarity\blocks*similarity
    B2 = [1. 0.; 0. 1.; 1. 1.; 0.5 -1.; 2. 0.; 0. 1.]
    C2 = [0.2 0.1 0. 0.3 -0.1 0.2; 0.1 0. 0.4 0.1 0.2 -0.3]
    D2 = [0.1 0.; 0. -0.2]
    p2 = JC.RationalScatteringProvider(A2,B2,C2,D2)
    wr = vcat(collect(range(-5.,5.;length=41)), [1.0,2.5,-2.5,4.0,2.5+1e-4])
    dense(w) = response(A2,B2,C2,D2,w)
    out2 = zeros(ComplexF64,2,2,length(wr))
    JC.evaluateprovider!(out2,p2,wr)
    @test all(isapprox(out2[:,:,k],dense(w);rtol=1e-10) for (k,w) in enumerate(wr))
    # the same transfer function at a physical frequency scale, the state
    # matrix and the frequencies scaled together
    sc = 2pi*1e10
    outsc = similar(out2)
    JC.evaluateprovider!(outsc,JC.RationalScatteringProvider(sc*A2,sc*B2,C2,D2),sc .* wr)
    @test all(isapprox(outsc[:,:,k],dense(w);rtol=1e-10) for (k,w) in enumerate(wr))
    one2 = zeros(ComplexF64,2,2,1)
    @test all(isapprox(JC.evaluateprovider!(one2,p2,[w])[:,:,1],dense(w);rtol=1e-10) for w in wr)
    @test sort(JC.schureigenvalues(p2.states.T);by=x->(imag(x),real(x))) ≈
        sort(eigvals(A2);by=x->(imag(x),real(x))) rtol=1e-10
    # a state matrix which is not quasi triangular is brought to its
    # Schur form: the same realization under a rotation of its states
    Q = Matrix(qr(reshape(sin.(1:36),6,6)).Q)
    p3 = JC.RationalScatteringProvider(Q*A2*Q',Q*B2,C2*Q',D2)
    @test !JC.isquasitriangular(Q*A2*Q')
    JC.evaluateprovider!(out2,p3,wr)
    @test all(isapprox(out2[:,:,k],dense(w);rtol=1e-10) for (k,w) in enumerate(wr))
    # and so is one whose 2 by 2 block is not in the standard form, `b c < 0`
    # on an equal diagonal: `[-a a; 1 -c]` holds two real eigenvalues, the
    # small one given by its entries only through a difference which
    # cancels, against the closed form `0.2 a/(s^2 + (a + c) s + a (c - 1))`
    for a in (1e12,1e16)
        c = 1.23456789
        pn = JC.RationalScatteringProvider([-a a; 1. -c],[0.; 1.;;],[0.2 0.],zeros(1,1))
        wn = [0.,c-1,1.]
        Fn = JC.evaluateprovider!(zeros(ComplexF64,1,1,3),pn,wn)
        @test all(isapprox(Fn[1,1,k],0.2/((im*w)^2/a+(1+c/a)*im*w+(c-1));rtol=1e-14)
            for (k,w) in enumerate(wn))
    end
    # a standard block's pair, `α ± i sqrt(-b c)`, however unequal `b` and `c`
    @test JC.schureigenvalues([-1. -1e300; 1e-300 -1.]) ≈ [complex(-1.,1.),complex(-1.,-1.)] rtol=4eps()
    # and one which is not a rotation keeps a frequency its entries give
    # exactly: `[-a -3; 12 -a]` resonates at 6, with a width of 1e-12 of it,
    # where `C (sI - A)^-1 B = a (s + a)/((s + a)^2 + 36)` is exactly
    # `(a + 6i)/(a + 12i)`
    let a = 1e-12, A = [-a -3.; 12. -a], B = [1.; 0.;;], C = [a 0.]
        pr = JC.RationalScatteringProvider(A,B,C,zeros(1,1))
        @test only(JC.evaluateprovider!(zeros(ComplexF64,1,1,1),pr,[6.])) ≈ (a + 6im)/(a + 12im) rtol=1e-13
    end
    # a state matrix block diagonal in runs of equal blocks, each pole a
    # run as a fit's is, is evaluated pole by pole: two runs of rotations,
    # of either sign of frequency, and a run of real blocks grouped, and a
    # rotation alone, a residue of rank one, through its states, against a
    # dense solve
    Ab = zeros(12,12)
    for (k,blk) in enumerate(([-0.1 -1.5; 1.5 -0.1], [-0.1 -1.5; 1.5 -0.1], [-0.2 3.0; -3.0 -0.2],
            [-0.2 3.0; -3.0 -0.2], [-0.05 -1.0; 1.0 -0.05]))
        Ab[2k-1:2k,2k-1:2k] = blk
    end
    Ab[11,11] = Ab[12,12] = -0.7
    Bb, Cb = sin.((1:12) .+ 2 .* (1:2)'), cos.(3 .* (1:2) .+ (1:12)')
    pb = JC.RationalScatteringProvider(Ab,Bb,Cb,D2)
    @test size(pb.groups.columns,2) == 5 && size(pb.states.T,1) == 2
    JC.evaluateprovider!(out2,pb,wr)
    @test all(isapprox(out2[:,:,k],response(Ab,Bb,Cb,D2,w);rtol=1e-10) for (k,w) in enumerate(wr))
    # a resonance of quality factor 1e8 at 5 GHz on two pairs of ports,
    # against its closed form, grouped and through the Schur factors: the
    # grouped evaluation's factors `1/(s - a)` are exact however narrow the
    # resonance, and so is the Schur path's 2 by 2 solve, which divides by
    # the block's two poles a factor at a time
    let w0 = 2pi*5e9, g = w0/2e8
        Ao, Bo, Co = kron(Matrix(1.0I,2,2),[-g -w0; w0 -g]), Matrix(1.0I,4,4), g .* Matrix(1.0I,4,4)
        po = JC.RationalScatteringProvider(Ao,Bo,Co,zeros(4,4))
        wo = w0 .+ g .* [-2,-1,-0.3,0,0.3,1,2]
        Fo = JC.evaluateprovider!(zeros(ComplexF64,4,4,length(wo)),po,wo)
        function closed(w)
            zp, zm = 1/complex(g,w-w0), 1/complex(g,w+w0)
            return g .* kron(Matrix(1.0I,2,2),[(zp+zm)/2 -(zp-zm)/2im; (zp-zm)/2im (zp+zm)/2])
        end
        @test size(po.groups.columns,2) == 2 && isempty(po.states.poles)
        @test all(opnorm(Fo[:,:,k]-closed(w)) < 1e-13 for (k,w) in enumerate(wo))
        rf = JC.resolventfactors(Ao,Bo,Co)
        Fs, work = zeros(ComplexF64,4,4), JC.ResolventWorkspace(rf)
        @test all(opnorm(JC.rationaltransfer!(Fs,rf,zeros(4,4),w,work)-closed(w)) < 1e-13 for w in wo)
    end
    # residues of rank one on 20 ports, one pole repeated: the repeated
    # pole is grouped, and the others, which grouped would each hold the
    # ports squared for the work of their one state, are evaluated through
    # their states
    let n = 20
        Ar = Diagonal([-(1:n) ./ 4; -n/4])
        Br, Cr = sin.((1:n+1) .+ 3 .* (1:n)'), cos.(2 .* (1:n) .+ (1:n+1)')
        Dr = zeros(n,n)
        pr = JC.RationalScatteringProvider(Matrix(Ar),Br,Cr,Dr)
        @test size(pr.groups.columns,2) == 1 && size(pr.states.T,1) == n-1
        wq = [0.0, 0.3, 2.0]
        Fr = JC.evaluateprovider!(zeros(ComplexF64,n,n,length(wq)),pr,wq)
        @test all(isapprox(Fr[:,:,k],response(Matrix(Ar),Br,Cr,Dr,w);rtol=1e-10) for (k,w) in enumerate(wq))
    end
end

@testset "a pumped block given by its data" begin
    JC = JosephsonCircuits
    wp = 2pi*10e9
    # given by its harmonic transfer functions, the covariance tables are
    # interpolated and extrapolated as their NoiseCovariance states: along
    # the chord between knots, and held beyond the table, where a table
    # of the default kind refuses
    nus = collect(range(-2pi*8e9, 2pi*8e9; length = 9))
    x = nus ./ (2pi*8e9)
    table(v) = (nus, reshape(complex.(v), 1, 1, :))
    blk = LinearizedScattering([table(fill(0.5, 9)), table(zeros(9))], wp; harmonics = [0, 1], nports = 1,
        noise = NoiseCovariance([table(0.75 .+ x.^2), table(zeros(9))]; interpolation = :linear,
            extrapolation = :constant))
    V = zeros(ComplexF64, 1, 1, 2)
    JC.evaluateprovider!(V, blk.noise.provider[1], [(nus[6] + nus[7])/2, 2pi*9e9])
    @test V[1] ≈ 0.75 + (x[6]^2 + x[7]^2)/2 rtol = 1e-12
    @test V[2] ≈ 0.75 + x[9]^2 rtol = 1e-12
    # built from a solve, they take the interpolation its NoiseCovariance
    # states, and are zero beyond their bands as the transfer functions
    # are, which no other extrapolation can change
    ws = collect(range(2pi*4e9, 2pi*6e9; length = 5))
    y = (ws .- 2pi*5e9) ./ (2pi*1e9)
    keyed(A) = JC.AxisKeys.KeyedArray(reshape(A, 1, 1, 1, 1, :), ([(0,)], [1], [(0,)], [1], ws))
    solved = (S = keyed(fill(0.5 + 0im, 5)), w = ws)
    C = keyed(complex.(1 .+ y.^2))
    fromsolve = LinearizedScattering(solved, wp; noise = NoiseCovariance(C; interpolation = :linear))
    JC.evaluateprovider!(V, fromsolve.noise.provider[1], [(ws[1] + ws[2])/2, 2pi*7e9])
    @test V[1] ≈ 1 + (y[1]^2 + y[2]^2)/2 rtol = 1e-12
    @test V[2] == 0
    @test_throws ArgumentError LinearizedScattering(solved, wp;
        noise = NoiseCovariance(C; extrapolation = :constant))
    # its unconverted response is that of a real system, H_0(-nu) =
    # conj(H_0(nu)), which a constant meets only if it is real and a
    # table of both signs only if it is conjugate at the pairs of its
    # knots; the ordinary block of a complex constant conjugates it at
    # negative frequencies, which a pumped block would not
    pumped(H0) = LinearizedScattering([H0], wp; harmonics = [0], nports = 1)
    @test_throws ArgumentError pumped(fill(cis(0.7), 1, 1))
    @test pumped(fill(-1.0 + 0im, 1, 1)) isa LinearizedScattering
    signed = collect(range(-2pi*8e9, 2pi*8e9; length = 9))
    @test pumped((signed, reshape(cis.(-signed .* 1e-11), 1, 1, :))) isa LinearizedScattering
    @test_throws ArgumentError pumped((signed, reshape(cis.(-abs.(signed) .* 1e-11), 1, 1, :)))
end
