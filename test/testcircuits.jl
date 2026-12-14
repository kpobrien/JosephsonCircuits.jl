# Circuits, and a helper, shared across test files, so a change to a
# canonical test device is made in one place. Files include this defensively
# (`isdefined(Main, ...) || include(...)`) so each test file still runs
# standalone.

# a JPA: one port, one junction, a coupling capacitor -- symbolic values
# with a definitions dictionary, the standard user-facing form
function testjpacircuit()
    circuit = Any[]
    push!(circuit,("P1", "1", "0", Port(1; Z0 = :Rleft)))
    push!(circuit,("C1", "1", "2", Capacitor(:Cc)))
    push!(circuit,("Lj1", "2", "0", JosephsonJunction(:Lj)))
    push!(circuit,("C2", "2", "0", Capacitor(:Cj)))
    circuit = Circuit(circuit)
    circuitdefs = Dict(
        :Lj => 1000.0e-12,
        :Cc => 100.0e-15,
        :Cj => 1000.0e-15,
        :Rleft => 50.0,
    )
    return circuit, circuitdefs
end

# the same JPA with numeric literal values and an empty definitions
# dictionary, which exercises the numeric-value parsing path
function testjpacircuitnumeric()
    circuit = Circuit([("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(100e-15)),
               ("Lj1", "2", "0", JosephsonJunction(1000e-12)), ("C2", "2", "0", Capacitor(1000e-15))])
    return circuit, Dict{Any,Any}()
end

# a transmission line chain of `n` junctions, four by default, with a port
# at one end and a resistor at the other
function testchaincircuit(n::Integer = 4)
    circuit = Any[]
    push!(circuit, ("P1", "1", "0", Port(1; Z0 = :R)))
    for i in 1:n
        push!(circuit, ("Lj$(i)", "$(i)", "$(i+1)", JosephsonJunction(:Lj)))
        push!(circuit, ("C$(i)", "$(i)", "0", Capacitor(:Cg)))
    end
    push!(circuit, ("C$(n+1)", "$(n+1)", "0", Capacitor(:Cg)))
    push!(circuit, ("R2", "$(n+1)", "0", Resistor(:R)))
    circuit = Circuit(circuit)
    circuitdefs = Dict{Symbol,Complex{Float64}}(
        :Lj => 100e-12, :Cg => 40e-15, :R => 50.0)
    return circuit, circuitdefs
end

# a linear resonator of two nodes, an inductor and a capacitor at node 1
# coupled through a capacitor to a port at node 2, values of order one: no
# junction, and at w = 1 node 1's own elements resonate with node 2 held at
# zero, a singular node block in a nonsingular matrix
function testresonatorcircuit()
    circuit = Circuit(Any[(:l, 1, 0, Inductor(:Lr)), (:c, 1, 0, Capacitor(:Cr)),
        (:cc, 1, 2, Capacitor(:Cr)), (:p, 2, 0, Port(1; Z0 = :Zr))])
    circuitdefs = Dict{Symbol,Complex{Float64}}(:Lr => 1.0, :Cr => 0.5, :Zr => 1.0)
    return circuit, circuitdefs
end

# two identical SQUIDs biased at 0.4 flux quantum by one flux line, each
# shunted on one side and joined there by a stiff link, unterminated and
# unpumped: a loaded resonance of the pair sits on the pump frequency at
# the bias, not at zero flux, so the single precision structured factors of
# the default are regular at the first Newton point and meet a singular
# pivot, a Schur complement no matching of the first point avoids, at a
# later one. Its sources and the angular pump frequency are returned with
# the circuit; the window of the singular pivot is a few parts in a million
# of the flux current.
function testsquidpaircircuit()
    Lj = 2.067833848e-15/(2pi*3e-6)
    C = 1.012494453152611e-12
    circuit = Circuit([(:p1, 1, 0, Port(1; termination = nothing)),
        (:j1a, 1, 0, JosephsonJunction(Lj)), (:c1, 1, 0, Capacitor(C)), (:l1, 1, 3, Inductor(34e-12)),
        (:j1b, 3, 0, JosephsonJunction(Lj)),
        (:j2a, 2, 0, JosephsonJunction(Lj)), (:c2, 2, 0, Capacitor(C)), (:l2, 2, 4, Inductor(34e-12)),
        (:j2b, 4, 0, JosephsonJunction(Lj)),
        (:link, 1, 2, Inductor(1e-12)),
        (:f1, 5, 6, Inductor(0.74e-12)), (:f2, 6, 0, Inductor(0.74e-12)),
        (:k1, :l1, :f1, MutualInductor(0.999)), (:k2, :l2, :f2, MutualInductor(0.999)),
        (:p2, 5, 0, Port(2; termination = nothing))])
    sources = [(mode = (0,), port = 2, current = 165e-6), (mode = (1,), port = 1, current = 0.0)]
    return circuit, sources, 2pi*5e9
end

# A linear circuit with a perfectly coupled pair of inductors, the drive of
# a two tone operating point and two signal frequencies: in the linearized
# sweep at its mixing frequencies, the second frequency's matrix, ordered
# by the matching the device's structured factors make at the first, has a
# zero pivot within a node block whose row is in another node, which a
# matching of its own values leaves there too.
function testk1sweepcircuit()
    circuit = Circuit([(:l7, 1, 2, Inductor(9.607846334907016e-10)), (:l8, 1, 3, Inductor(9.424753052927099e-11)),
        (:l9, 3, 4, Inductor(9.979189803838298e-10)), (:l10, 3, 5, Inductor(2.0043782098186888e-9)),
        (:r13, 2, 4, Resistor(14655.634150624264)), (:cc15, 1, 5, Capacitor(8.941641013473688e-15)),
        (:cc17, 5, 6, Capacitor(6.301881897658988e-16)), (:m18, :l7, :l8, MutualInductor(1.0)),
        (:p19, 1, 0, Port(1; Z0 = 50.0)), (:p20, 2, 0, Port(2; Z0 = 50.0))])
    wp = (8.743163131146886e10, 2.1453828068009758e10)
    sources = [(mode = (1, 0), port = 1, current = 6.356858203905874e-8),
        (mode = (0, 1), port = 1, current = 3.268587067231662e-7)]
    return circuit, wp, sources, [1.249215614829645e10, 1.7637730836724186e10]
end

# A junction resonator coupled through a capacitor to a 50 ohm port, driven
# below its resonance: with the fundamental retained alone and a fine
# transform grid the harmonic balance equation is the junction's describing
# function, a current Ic 2 J1(a)/a times the phase phasor of amplitude a,
# and the drive along the branch is closed form (`besselj1` is
# SpecialFunctions', which the caller loads). Its local maximum and
# minimum in a are the folds of the hysteresis loop.
function testcontinuationresonator(; Ic = 1e-6, C = 3.0e-12, Cc = 50e-15, R = 50.0,
        detuning = 8)
    Phi0 = 2.067833848e-15
    LJ = Phi0/(2pi*Ic)
    w0 = 1/sqrt(LJ*(C + Cc))
    w = w0*(1 - detuning*w0*Cc^2*R/(C + Cc))
    circuit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = R)),
        (:cc, 1, 2, Capacitor(Cc)), (:c, 2, 0, Capacitor(C)),
        (:j, 2, 0, JosephsonJunction(LJ))])
    k = Phi0/(2pi)
    # the source amplitude which holds the phase amplitude `a` at the
    # junction: node 2 gives the port node's phase, node 1 the current
    function drive(a)
        p1 = a*(w^2*k*(Cc + C) - Ic*2*besselj1(a)/a)/(w^2*k*Cc)
        return abs((im*w*k/R)*p1 - w^2*k*Cc*(p1 - a))
    end
    return circuit, w, drive
end

# --- the cross check matrix -------------------------------------------------
#
# The circuits the systematic comparisons of test/crosscheck.jl run over: one
# of each class the package handles, each small enough that the whole matrix
# costs about as much as one large test file. A case records the
# circuit, its pump and sources, the signal frequencies, the harmonic counts
# and the solver options it needs, and what is true of it (whether it has a
# pump solve, whether it is lossless, whether it is linear), so that the
# comparisons can skip what does not apply. The weak signal `Is` of the two
# tone comparison is 1e-7 of the largest source, so that the nonlinear
# response to it is linear to that order.
function crosscheckcases()
    GHz = 2*pi*1e9
    Z0 = 50.0
    cases = Any[]

    # a lossless linear two port: a resonator between two coupling
    # capacitors. No pump solve; the linearized sweep alone.
    push!(cases, (name = "linear lossless resonator",
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:cc1, 1, 2, Capacitor(100e-15)), (:l1, 2, 0, Inductor(1e-9)),
            (:c1, 2, 0, Capacitor(1e-12)), (:cc2, 2, 3, Capacitor(100e-15)),
            (:p2, 3, 0, Port(2; Z0 = Z0))]),
        defs = Dict{Any,Any}(), ws = GHz .* [4.0, 5.0, 6.0], wp = (GHz*5.0,),
        sources = [], signalport = 1, Is = 0.0,
        Npump = (1,), Nmod = (1,), kw = (;),
        pumped = false, lossless = true, linear = true))

    # the same with a resistor inside: a passive lossy two port, whose noise
    # covariance Bosma's theorem gives in closed form
    push!(cases, (name = "linear lossy resonator",
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:cc1, 1, 2, Capacitor(100e-15)), (:l1, 2, 0, Inductor(1e-9)),
            (:c1, 2, 0, Capacitor(1e-12)), (:r1, 2, 0, Resistor(2000.0)),
            (:cc2, 2, 3, Capacitor(100e-15)), (:p2, 3, 0, Port(2; Z0 = Z0))]),
        defs = Dict{Any,Any}(), ws = GHz .* [4.0, 5.0, 6.0], wp = (GHz*5.0,),
        sources = [], signalport = 1, Is = 0.0,
        Npump = (1,), Nmod = (1,), kw = (;),
        pumped = false, lossless = false, linear = true))

    # the four wave mixing JPA: one port, one junction, a coupling capacitor
    jpa(extra...) = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
        (:cc, 1, 2, Capacitor(100e-15)), (:jj, 2, 0, JosephsonJunction(1000e-12)),
        (:cj, 2, 0, Capacitor(1000e-15)), extra...])
    Ip = 0.00565e-6
    push!(cases, (name = "4WM JPA",
        circuit = jpa(), defs = Dict{Any,Any}(),
        ws = GHz .* [4.6, 4.75, 4.9], wp = (GHz*4.75001,),
        sources = [(mode = (1,), port = 1, current = Ip)], signalport = 1,
        Is = 1e-7*Ip, Npump = (4,), Nmod = (4,), kw = (;),
        pumped = true, lossless = true, linear = false))
    push!(cases, (name = "4WM JPA with loss",
        circuit = jpa((:rl, 2, 0, Resistor(2.0e5))), defs = Dict{Any,Any}(),
        ws = GHz .* [4.6, 4.75, 4.9], wp = (GHz*4.75001,),
        sources = [(mode = (1,), port = 1, current = Ip)], signalport = 1,
        Is = 1e-7*Ip, Npump = (4,), Nmod = (4,), kw = (;),
        pumped = true, lossless = false, linear = false))

    # the four cell junction chain with a port at one end and a resistive
    # termination, a noise channel, at the other
    chain, chaindefs = testchaincircuit()
    push!(cases, (name = "4WM junction chain",
        circuit = chain, defs = chaindefs,
        ws = GHz .* [4.03, 5.47, 7.11], wp = (GHz*6.0,),
        sources = [(mode = (1,), port = 1, current = 0.6e-6)], signalport = 1,
        Is = 1e-7*0.6e-6, Npump = (4,), Nmod = (4,), kw = (;),
        pumped = true, lossless = false, linear = false))

    # three wave mixing through a direct current bias: a junction resonator
    # fed through an inductor, so that the direct current of the port bias
    # reaches the junction (a coupling capacitor would block it) and sets
    # the odd order nonlinearity; pumped through the port at twice the
    # resonance
    # the junction's critical current is 0.66 uA, so the bias of 0.3 uA
    # is at 0.45 of it and the pump well below
    Lj = 500e-12; Lb = 300e-12; Cr = 1.0e-12
    wr = 1/sqrt((Lb + Lj)*Cr)
    push!(cases, (name = "3WM with a DC bias",
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:lb, 1, 2, Inductor(Lb)), (:jj, 2, 0, JosephsonJunction(Lj)),
            (:cr, 2, 0, Capacitor(Cr))]),
        defs = Dict{Any,Any}(),
        ws = wr .* [0.9713, 1.0000, 1.0291], wp = (2*wr*1.0017,),
        sources = [(mode = (0,), port = 1, current = 0.3e-6),
            (mode = (1,), port = 1, current = 0.1e-6)], signalport = 1,
        Is = 1e-7*0.3e-6, Npump = (4,), Nmod = (4,),
        kw = (dc = true, threewavemixing = true, fourwavemixing = true),
        pumped = true, lossless = true, linear = false))

    # a flux biased SQUID: two junctions in a loop closed by an inductor,
    # the loop inductor coupled to a flux line which a high impedance port
    # drives with a direct current; the signal port pumps at twice the
    # resonance (biased), or the flux line does (flux pumped)
    squid(pumpport) = (
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:cc, 1, 2, Capacitor(60e-15)),
            (:jj1, 2, 0, JosephsonJunction(400e-12)), (:cj1, 2, 0, Capacitor(0.6e-12)),
            (:ll, 2, 3, Inductor(40e-12)),
            (:jj2, 3, 0, JosephsonJunction(400e-12)), (:cj2, 3, 0, Capacitor(0.6e-12)),
            (:ldc, 4, 0, Inductor(200e-12)), (:k1, :ll, :ldc, MutualInductor(0.9)),
            (:p2, 4, 0, Port(2; Z0 = 1000.0))]),
        pumpport = pumpport)
    wsq = 1/sqrt(200e-12*1.2e-12)
    # the mutual inductance is 0.9*sqrt(40*200) pH = 80 pH, so 8 uA on
    # the flux line threads 0.3 flux quanta: a single stable state
    for (name, pumpport, Ip) in (("flux biased SQUID", 1, 0.3e-6),
            ("flux pumped SQUID", 2, 4.0e-6))
        s = squid(pumpport)
        push!(cases, (name = name, circuit = s.circuit, defs = Dict{Any,Any}(),
            ws = wsq .* [0.9713, 1.0000, 1.0291], wp = (2*wsq*1.0017,),
            sources = [(mode = (0,), port = 2, current = 8.0e-6),
                (mode = (1,), port = pumpport, current = Ip)], signalport = 1,
            Is = 1e-7*8.0e-6, Npump = (4,), Nmod = (4,),
            kw = (dc = true, threewavemixing = true, fourwavemixing = true),
            pumped = true, lossless = true, linear = false))
    end

    # a JPA whose junction is fed through a transformer: mutual inductors
    # promote coupled branches to auxiliary unknowns
    push!(cases, (name = "mutual inductor JPA",
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:cc, 1, 2, Capacitor(100e-15)), (:l1, 2, 0, Inductor(300e-12)),
            (:l2, 3, 0, Inductor(300e-12)), (:k1, :l1, :l2, MutualInductor(0.9)),
            (:jj, 3, 0, JosephsonJunction(500e-12)), (:cj, 3, 0, Capacitor(1000e-15))]),
        defs = Dict{Any,Any}(),
        ws = GHz .* [4.5, 5.0, 5.5], wp = (GHz*5.0001,),
        sources = [(mode = (1,), port = 1, current = 1.5e-6)], signalport = 1,
        Is = 1e-7*1.5e-6, Npump = (4,), Nmod = (4,), kw = (;),
        pumped = true, lossless = true, linear = false))

    # the JPA behind a dissipative scattering block, a 3 dB attenuator
    att = ScatteringParameters(JosephsonCircuits.ABCDtoS(
        JosephsonCircuits.ABCD_attenuator_T(Z0, 3.0)); nports = 2, zref = Z0)
    push!(cases, (name = "scattering block JPA",
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)), (:att, 1, 2, att),
            (:cc, 2, 3, Capacitor(100e-15)), (:jj, 3, 0, JosephsonJunction(1000e-12)),
            (:cj, 3, 0, Capacitor(1000e-15))]),
        defs = Dict{Any,Any}(),
        ws = GHz .* [4.6, 4.75, 4.9], wp = (GHz*4.75001,),
        sources = [(mode = (1,), port = 1, current = 1.4*Ip)], signalport = 1,
        Is = 1e-7*Ip, Npump = (4,), Nmod = (4,), kw = (;),
        pumped = true, lossless = false, linear = false))

    # the JPA fed through a lossless transmission line
    push!(cases, (name = "transmission line JPA",
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:tl, 1, 2, TransmissionLine(Z0, 5e-3; noise = Lossless())),
            (:cc, 2, 3, Capacitor(100e-15)), (:jj, 3, 0, JosephsonJunction(1000e-12)),
            (:cj, 3, 0, Capacitor(1000e-15))]),
        defs = Dict{Any,Any}(),
        ws = GHz .* [4.6, 4.75, 4.9], wp = (GHz*4.75001,),
        sources = [(mode = (1,), port = 1, current = Ip)], signalport = 1,
        Is = 1e-7*Ip, Npump = (4,), Nmod = (4,), kw = (;),
        pumped = true, lossless = true, linear = false))

    return cases
end

# the keyword names of `hbnlsolve` for the mode selection `hbsolve` spells
# as `dc`, `threewavemixing` and `fourwavemixing`
function nonlinearkw(kw::NamedTuple)
    return (dc = get(kw, :dc, false), even = get(kw, :threewavemixing, false),
        odd = get(kw, :fourwavemixing, true))
end

# --- comparisons of arrays ---------------------------------------------------

# An array as a vector of its entries, for a comparison or a difference: a
# broadcast over three or more dimensions takes Julia 1.11 seconds to compile
# under checked bounds, for every number of dimensions anew.
flat(x::AbstractArray) = vec(convert(Array, x))

# `isapprox` of two arrays of the same size, and of the same keys where both
# are keyed, through `flat`
function flatapprox(a::AbstractArray, b::AbstractArray; kw...)
    return size(a) == size(b) && isapprox(flat(a), flat(b); kw...)
end
function flatapprox(a::JosephsonCircuits.AxisKeys.KeyedArray, b::JosephsonCircuits.AxisKeys.KeyedArray; kw...)
    return JosephsonCircuits.AxisKeys.axiskeys(a) == JosephsonCircuits.AxisKeys.axiskeys(b) &&
        flatapprox(convert(Array, a), convert(Array, b); kw...)
end

# the difference of two arrays over `2h`
centraldifference(up, down, h) = reshape((flat(up) .- flat(down))./(2h), size(up))

# --- the structure of the real Jacobian -------------------------------------

# The sparsity structure of the real Jacobian restricted to the mode
# coupling described by `Amatrixindices` and `Amatrixconjindices`, with
# the `StructureRealJacobianPlan` which assembles it, taking the linear
# term matrices from `d.sys` so that the assembly is the one the solver
# performs; `d` is the named tuple `hbnlsolve(...; debugJacobian = true)`
# returns. The assembly and the mode coupling tests share it.
function structurejacobian(d, Amatrixindices, Amatrixconjindices, Ljb, Lscale, Rbnm,
        Nmodes, Nbranches, Nfreq, invLnm, Gnm, Cnm, layout)
    JC = JosephsonCircuits
    P = JC.realjacobianstructure(Amatrixindices, Amatrixconjindices, Ljb, Rbnm, Nmodes, Nbranches,
        invLnm, Gnm, Cnm, layout)
    junctions = JC.junctionstructure(eltype(P), Amatrixindices, Amatrixconjindices, Ljb, Lscale, Rbnm,
        Nmodes, Nbranches, Nfreq, JC.CPU())
    plan = JC.planstructurerealjacobian(P, eltype(P), junctions, d.sys.invLnm, d.sys.Gnm, d.sys.Cnm,
        d.sys.wmodesm, d.sys.wmodes2m, layout, JC.CPU(); transposed = false)
    return P, plan
end
