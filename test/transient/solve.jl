using JosephsonCircuits
using JosephsonCircuits: TransientBatchSolution, TransientStepError
using LinearAlgebra
using SparseArrays
using Random
using Test
isdefined(Main, :flatapprox) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

# a backend which is not the host, to check that a device batch keeps the
# one chunk its uniform batch already is, without needing a device
struct NotTheHost <: JosephsonCircuits.KernelAbstractions.Backend end

# an adjoint with a sink which captures a buffer, and a weak reference to
# the buffer, for the check that a workspace kept by a reuse holds
# nothing of the call once it returns
@noinline function capturingsink(batch, weights, reuse)
    buffer = zeros(1000)
    sink = (k, c) -> (buffer[1] += sum(c); nothing)
    transientadjoint(batch, weights; sink, reuse)
    return WeakRef(buffer)
end

# the bytes a state extracted from a solution allocates, measured in a
# function of its own: `@allocated` compiles the expression it sits in,
# which at the top level of a file is the whole testset around it
stateallocations(sol) = @allocated transientstate(sol)
# the objects the static plan of a chain of `n` rows allocates, its
# structure and its symbolic factorization in the chain's order. The
# count is the process's: a collection inside the call runs the pending
# finalizers of earlier tests' objects there, and counts what they
# allocate, unless finalizers wait until the count is taken.
function staticplanallocations(n)
    brow, bcol = vcat(1:n, 1:n - 1, 2:n), vcat(1:n, 2:n, 1:n - 1)
    T = JC.staticstructure(n, brow, bcol)
    JC.staticsymbolic(n, brow, bcol, collect(1:n), collect(1:n), false, 1, T)
    GC.enable_finalizers(false)
    try
        return @allocations JC.staticsymbolic(n, brow, bcol, collect(1:n),
            collect(1:n), false, 1, JC.staticstructure(n, brow, bcol))
    finally
        GC.enable_finalizers(true)
    end
end

# the same component at a value scaled by `r`, for finite differences
rescale(c::Capacitor, r) = Capacitor(r*c.C)
rescale(c::Inductor, r) = Inductor(r*c.L)
rescale(c::Resistor, r) = Resistor(r*c.R)
rescale(c::NonlinearInductor, r) = JosephsonJunction(r*c.L0)
scaledentries(netlist, name, r) =
    Any[c[1] == name ? (c[1], c[2], c[3], rescale(c[4], r)) : c for c in netlist]

# the fixtures every testset reads, constant so that each testset,
# compiled on its own, reads them without a global lookup
const JC = JosephsonCircuits
const rc = Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12))]

@testset "the RC response, the rule, the ports and the sources" begin
    prob = transientproblem(Circuit(rc); sources = [TransientSource(1, 1e-6)])
    # the port voltage relaxes as `1 + z/RC` per step under its rule's
    # stability function, the (2, 2) Pade approximant of the exponential
    # for Lobatto IIIA, `z = -dt/RC`
    pade(z) = (1 + z/2 + z^2/12)/(1 - z/2 + z^2/12)
    for dt in (5e-12, 20e-12)
        @test transientsolve(prob, (0.0, 200e-12); dt).voltage[1, end] ≈
            50e-6*(1 - pade(-dt/50e-12)^round(Int, 200e-12/dt)) rtol=1e-10
    end
    coarse = transientsolve(prob, (0.0, 200e-12); dt = 5e-12)
    @test coarse.stats.factorizations == 1
    @test coarse.incident ≈ fill(1e-6*sqrt(50)/2, size(coarse.incident))
    @test coarse.voltage ≈ sqrt(50)*(coarse.incident + coarse.outgoing)
    @test isnothing(coarse.flux)
    decimated = transientsolve(prob, (0.0, 200e-12); dt = 5e-12, saveevery = 7)
    @test decimated.times[[1, end]] == [0.0, 200e-12]
    @test decimated.finalflux == coarse.finalflux
    @test length(decimated.times) == 7
    # a named current source draws its current from the node at its
    # first terminal and delivers it to the node at its second, the
    # opposite sense of a port source, which injects into the port's
    # positive terminal; a named drive replaces the constant value, an
    # unnamed constant source stays
    net = vcat(rc, Any[("I1", "1", "0", CurrentSource(2e-6))])
    named = transientsolve(transientproblem(Circuit(net); sources = [TransientSource(:I1, 1e-6)]),
        (0.0, 200e-12); dt = 5e-12)
    @test named.voltage ≈ -coarse.voltage
    static = transientsolve(transientproblem(Circuit(net)), (0.0, 200e-12); dt = 5e-12)
    @test static.voltage ≈ -2coarse.voltage
    typed = Circuit(Any[("p", "1", "0", Port(1)), ("c", "1", "0", Capacitor(1e-12))])
    ts = transientsolve(transientproblem(typed; sources = [TransientSource(1, 1e-6)]),
        (0.0, 200e-12); dt = 5e-12)
    @test ts.voltage ≈ coarse.voltage
    # the port axis is in the order of the port numbers, harmonic
    # balance's, whatever order the ports are declared in: a two port
    # declared port 2 first, driven at port 1, reflects and transmits
    # what the linearized solver says S11 and S21 are
    swapped = Circuit(Any[("p2", "2", "0", Port(2; Z0 = 50.0)), ("p1", "1", "0", Port(1; Z0 = 50.0)),
        ("c12", "1", "2", Capacitor(1e-12)), ("c2", "2", "0", Capacitor(2e-12)), ("r1", "1", "0", Resistor(100.0))])
    S = hblinsolve([2pi*1e9], swapped; keyedarrays = false).S
    drive = transientsolve(transientproblem(swapped; sources = [TransientSource(1, t -> 1e-6*sinpi(2e9*t))]),
        (0.0, 40e-9); dt = 1e-12)
    @test maximum(abs, drive.incident[2, :]) <= 1e-12*maximum(abs, drive.incident[1, :])
    window = t -> t < 20e-9 ? 0.0 : sinpi((t - 20e-9)/20e-9)^2
    wave = (q, k) -> transientdemodulate(drive, q, 2pi*1e9; quantity = k, window)
    @test wave(1, :outgoing)/wave(1, :incident) ≈ S[1, 1, 1] rtol=1e-6
    @test wave(2, :outgoing)/wave(1, :incident) ≈ S[2, 1, 1] rtol=1e-6
end

@testset "a grid far from the time origin resolves its stage times or is refused" begin
    # a ramp from a shifted origin whose times resolve a step follows the
    # same ramp from zero; at 8192 s a step is less than one representable
    # increment, its steps and stage times would merge, and the grid is
    # refused
    ramp(t0) = transientproblem(Circuit(rc); sources = [TransientSource(1, t -> 1e-6*(t - t0)/50e-12)])
    unshifted = transientsolve(ramp(0.0), (0.0, 50e-12); dt = 5e-12)
    shifted = transientsolve(ramp(1e-6), (1e-6, 1e-6 + 50e-12); dt = 5e-12)
    @test shifted.voltage ≈ unshifted.voltage rtol=1e-8
    origin = 8192.0
    @test_throws ArgumentError transientsolve(ramp(origin), (origin, origin + 5eps(origin)); dt = 0.75eps(origin))
end

@testset "a weak drive is converged relative to itself" begin
    # a linear circuit's response scales with its drive, so with the
    # absolute tolerance below the drive a picoampere is solved to
    # `rtol` of itself as a microampere is
    lc = Circuit(Any[(:p, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(50e-15)),
        (:l, 2, 0, Inductor(1e-9)), (:c, 2, 0, Capacitor(1e-12))])
    tone(a) = t -> a*sinpi(2e9*t)*(t <= 0 ? 0.0 : t >= 1e-9 ? 1.0 : sinpi(t/2e-9)^2)
    strong = transientproblem(lc; sources = [TransientSource(1, tone(1e-6))])
    weak = transientproblem(strong; sources = [TransientSource(1, tone(1e-12))])
    s = transientsolve(strong, (0.0, 2e-9); dt = 2e-12, atol = 1e-20)
    w = transientsolve(weak, (0.0, 2e-9); dt = 2e-12, atol = 1e-20)
    @test maximum(abs, 1e6 .* w.outgoing .- s.outgoing) < 1e-8*maximum(abs, s.outgoing)
    # without lines or blocks the record starts from no waves and no
    # states
    @test isempty(s.initialwaves) && isempty(s.initialstates)
    # each row is converged relative to its own terms: beside a node
    # held at a milliampere, which no element joins to the tone's, the
    # picoampere is solved as it is alone, and a
    # resistive node whose inductor current the state misstates by a
    # tenth of a picoampere is refused at the start
    held = vcat(Any[(:p, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(50e-15)), (:l, 2, 0, Inductor(1e-9)),
        (:c, 2, 0, Capacitor(1e-12))], Any[(:lb, 3, 0, Inductor(1e-9)), (:cb, 3, 0, Capacitor(1e-12)),
        (:ib, 0, 3, CurrentSource(1e-3))])
    biased = transientproblem(Circuit(held); sources = [TransientSource(1, tone(1e-12))])
    rest = transientstate(biased; flux = [0.0, 0.0, 1e-12])
    b = transientsolve(biased, (0.0, 2e-9); dt = 2e-12, atol = 1e-20, initialstate = rest)
    @test maximum(abs, b.outgoing .- w.outgoing) < 1e-8*maximum(abs, w.outgoing)
    island = transientproblem(Circuit(vcat(held, Any[(:ld, 4, 0, Inductor(1e-9)), (:rd, 4, 0, Resistor(50.0))])))
    @test_throws ArgumentError transientsolve(island, (0.0, 1e-11); dt = 1e-12, atol = 1e-20,
        initialstate = transientstate(island; flux = [0.0, 0.0, 1e-12, 1e-22]))
    # and the start is checked against the same tolerances: a resistor
    # driven from the first sample by a current far below the scaled
    # unit is refused from rest
    faint = transientproblem(Circuit(rc[1:1]); sources = [TransientSource(1, 1e-18)])
    @test_throws ArgumentError transientsolve(faint, (0.0, 1e-11); dt = 1e-12, atol = 1e-20)
end

@testset "a row is converged to its own elements' currents" begin
    # the flux a subnetwork only capacitors tie to ground sits at enters
    # no equation: an inductor between two such nodes, a milliradian
    # across it, rings into the port as it does a million radians up
    pairparts = Any[(:p, 3, 0, Port(1; Z0 = 50.0)), (:c3, 3, 0, Capacitor(1e-12)), (:cc, 3, 1, Capacitor(0.1e-12)),
        (:c1, 1, 0, Capacitor(1e-12)), (:c2, 2, 0, Capacitor(1e-12)), (:l, 1, 2, Inductor(1e-9))]
    floating = transientproblem(Circuit(pairparts))
    ring(X) = transientsolve(floating, (0.0, 0.2e-9); dt = 1e-12,
        initialstate = transientstate(floating; flux = [(X + 1e-3)*JC.phi0, X*JC.phi0, 0.0])).outgoing
    @test maximum(abs, ring(1e6) .- ring(0.0)) < 1e-5*maximum(abs, ring(0.0))
    # and a predictor within the rounding of its terms still takes its
    # correction: with a resistor across the inductor the flux across it
    # decays to the rounding of the flux the pair sits at
    damped = transientproblem(Circuit(vcat(pairparts, Any[(:r, 1, 2, Resistor(1e3))])))
    function left(X)
        s = transientsolve(damped, (0.0, 20e-9); dt = 1e-12,
            initialstate = transientstate(damped; flux = [(X + 0.1)*JC.phi0, X*JC.phi0, 0.0]))
        return abs(s.finalflux[1] - s.finalflux[2])
    end
    @test left(1e6) < 8*eps(1e6)
    @test left(1e8) < 8*eps(1e8)
end

@testset "a step's predictor does not converge by itself" begin
    # a capacitor discharging 0.1 uV through 10 MOhm carries 1e-14 A,
    # below the absolute tolerance where an idle 1 pH tank beside it sets
    # the inductance scale: every step's predictor is within the
    # tolerance, and its one correction solves the linear step, which
    # the closed form holds as it does without the tank
    R, C, V = 1e7, 1e-15, 1e-7
    function discharge(parts, voltage)
        p = transientproblem(Circuit(parts))
        s = transientsolve(p, (0.0, R*C); dt = R*C/100, initialstate = transientstate(p; voltage))
        return maximum(abs, s.voltage[1, :] .- V .* exp.(-s.times ./ (R*C)))/V, s.stats.newtoncorrections
    end
    rc = Any[(:p, 1, 0, Port(1; Z0 = R)), (:c, 1, 0, Capacitor(C))]
    alone, _ = discharge(rc, [V])
    beside, corrections = discharge(vcat(rc, Any[(:l, 2, 0, Inductor(1e-12)), (:c2, 2, 0, Capacitor(1e-12))]), [V, 0.0])
    @test alone < 1e-10
    @test beside < 1e-10
    @test corrections == 100
    # a circuit at rest under no drive has a residual of zero, which
    # takes no correction
    idle = transientsolve(transientproblem(Circuit(rc)), (0.0, R*C); dt = R*C/100)
    @test idle.stats.newtoncorrections == 0
    # a junction at rest beside a negative resistor, a mode growing at
    # 62 a period: its residual is the rounding of its bias, which no
    # correction replaces by its own, so the state stays at rest
    unstable = transientproblem(Circuit(Any[(:p, 1, 0, Port(1; Z0 = 20.0)), (:c, 1, 0, Capacitor(1.0)),
        (:j, 1, 0, JosephsonJunction(1.0)), (:dc, 0, 1, CurrentSource(0.3*JC.LjtoIc(1.0))),
        (:rn, 2, 0, Resistor(-1.0)), (:cn, 2, 0, Capacitor(0.1)), (:rl, 1, 2, Resistor(100.0))]))
    held = transientsolve(unstable, (0.0, 2pi); dt = 2pi/512, record = :states,
        initialstate = transientstate(unstable; flux = [asin(0.3)*JC.phi0, 0.0]))
    @test held.stats.newtoncorrections == 0 && iszero(held.voltage)
end

@testset "a running junction's phase does not loosen its step" begin
    # a junction biased past its critical current winds its phase
    # without bound, and nothing in the circuit sees a whole turn of
    # it: started a thousand turns up it is the same circuit, whose
    # steps converge as closely as from zero
    running = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)),
        ("Lj1", "1", "0", JosephsonJunction(1e-9)), ("C1", "1", "0", Capacitor(0.2e-12))]);
        sources = [TransientSource(1, t -> 0.6e-6*(t <= 0 ? 0.0 : t >= 0.5e-9 ? 1.0 : (1 - cospi(t/0.5e-9))/2))])
    turned = transientstate(running; flux = [2000pi*JC.phi0])
    s0 = transientsolve(running, (0.0, 2e-9); dt = 1e-12)
    s1 = transientsolve(running, (0.0, 2e-9); dt = 1e-12, initialstate = turned)
    @test maximum(abs, s1.voltage .- s0.voltage) < 1e-9*maximum(abs, s0.voltage)
end

@testset "a lossless LC keeps its energy, and coupled inductors their modes" begin
    L, C, V = 1e-9, 1e-12, 1e-6
    circuit = Circuit(Any[("p", "1", "0", Port(1; termination = nothing)),
        ("c", "1", "0", Capacitor(C)), ("l", "1", "0", Inductor(L))])
    prob = transientproblem(circuit)
    period = 2pi*sqrt(L*C)
    # the Lobatto IIIA rule, free of numerical damping, keeps it, and
    # warps its frequency by (2 pi dt/period)^4/720
    sol = transientsolve(prob, (0.0, 3period); dt = period/500,
        initialstate = transientstate(prob; voltage = [V]), record = :states)
    v = sol.rate[1, :] .* JC.phi0
    flux = sol.flux[1, :] .* JC.phi0
    energy = C .* v .^ 2 ./ 2 .+ flux .^ 2 ./ (2L)
    @test maximum(abs.(energy ./ energy[1] .- 1)) < 2e-10
    @test maximum(abs.(v .- V .* cos.(sol.times ./ sqrt(L*C)))) < 3e-4V
    # mutually coupled inductors go through the augmentation of the
    # modified nodal analysis: two auxiliary currents, and the normal
    # modes of the coupled tanks
    coupled = Circuit(Any[("C1", "1", "0", Capacitor(C)), ("C2", "2", "0", Capacitor(C)),
        ("L1", "1", "0", Inductor(L)), ("L2", "2", "0", Inductor(L)), ("K1", "L1", "L2", MutualInductor(0.3))])
    p2 = transientproblem(coupled)
    @test p2.Naux == 2 && length(p2) == 4 && isempty(p2.gaugeindices)
    s2 = transientsolve(p2, (0.0, 2period); dt = period/800,
        initialstate = transientstate(p2; voltage = [V, 0]), record = :states)
    wp, wm = 1/sqrt(L*C*1.3), 1/sqrt(L*C*0.7)
    e1 = V/2 .* (cos.(wp .* s2.times) .+ cos.(wm .* s2.times))
    e2 = V/2 .* (cos.(wp .* s2.times) .- cos.(wm .* s2.times))
    @test maximum(abs.(s2.rate[1, :] .* JC.phi0 .- e1)) < 2e-4V
    @test maximum(abs.(s2.rate[2, :] .* JC.phi0 .- e2)) < 2e-4V
    # a nonzero initial flux on a coupled tank: the auxiliary currents
    # of the state are in the problem's fixed units, so the state is
    # consistent at any step, and the fluxes follow the normal modes
    F = 0.1*JC.phi0
    s3 = transientsolve(p2, (0.0, 2period); dt = period/800,
        initialstate = transientstate(p2; flux = [F, 0]), record = :states)
    f1 = F/2 .* (cos.(wp .* s3.times) .+ cos.(wm .* s3.times))
    f2 = F/2 .* (cos.(wp .* s3.times) .- cos.(wm .* s3.times))
    @test maximum(abs.(s3.flux[1, :] .* JC.phi0 .- f1)) < 2e-4F
    @test maximum(abs.(s3.flux[2, :] .* JC.phi0 .- f2)) < 2e-4F
    # the auxiliary rates follow the node rates by the same constitutive
    # equations, and a restart at another step continues the solve
    state = transientstate(p2; flux = [F, 0], voltage = [V, 0])
    @test state.flux[3:4] ≈ (p2.Lscale/JC.phi0) .* ([L 0.3L; 0.3L L] \ [F, 0])
    @test state.rate[3:4] ≈ (p2.Lscale/JC.phi0) .* ([L 0.3L; 0.3L L] \ [V, 0])
    half = transientsolve(p2, (0.0, period); dt = period/800, initialstate = state)
    # the end of one solve starts the next, as a state and not as a
    # pair of arrays, whose units the solver could not tell
    continued = transientstate(half)
    @test continued isa TransientState && continued.flux == half.finalflux && continued.rate == half.finalrate
    @test_throws TypeError transientsolve(p2, (period, 2period); dt = period/800, initialstate = (half.finalflux, half.finalrate))
    @test_throws ArgumentError transientsolve([p2, p2], (period, 2period); dt = period/800, initialstate = (half.finalflux, half.finalrate))
    rest = transientsolve(p2, (period, 2period); dt = period/800, initialstate = continued)
    whole = transientsolve(p2, (0.0, 2period); dt = period/800, initialstate = state)
    @test rest.finalflux ≈ whole.finalflux rtol=1e-9
    @test rest.finalrate ≈ whole.finalrate rtol=1e-9
    # the rate along the inductor constraint is read from it wherever
    # the state is reported, so the end of a long solve satisfies the
    # constraint and restarts
    long = transientsolve(p2, (0.0, 16period); dt = period/800, initialstate = state, record = :states)
    sysm = JC.transientsystem(p2, period/800, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    @test JC.transientconsistency(sysm, long.finalflux, long.finalrate, 16period).violation < 1e-12
    @test JC.transientconsistency(sysm, long.flux[:, end], long.rate[:, end], 16period).violation < 1e-12
    @test transientsolve(p2, (16period, 17period); dt = period/800,
        initialstate = transientstate(long)).stats.steps == 800
    coarse = transientsolve(p2, (period, 2period); dt = period/400,
        initialstate = continued)
    # across a transmission line the state carries the waves over the
    # delay window, so a split solve is the uninterrupted one at the
    # same step, and follows it at another step through the
    # interpolation of the history, on a reactive load and past the
    # delay
    cabled = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(10e-12)),
        (:line, 1, 2, TransmissionLine(60.0, 0.09)), (:c2, 2, 0, Capacitor(20e-12)), (:p2, 2, 0, Port(2))]);
        sources = [TransientSource(1, t -> 1e-6*sinpi(2e9*t))])
    gl = (; rtol = 1e-12, atol = 1e-13)
    uninterrupted = transientsolve(cabled, (0.0, 2.4e-9); dt = 2e-12, record = :phases, gl...)
    first = transientsolve(cabled, (0.0, 0.8e-9); dt = 2e-12, gl...)
    restart = transientstate(first)
    @test size(restart.waves, 2) == JC.lineprehistory(cabled, 2e-12) && restart.wavesdt == 2e-12
    second = transientsolve(cabled, (0.8e-9, 2.4e-9); dt = 2e-12, initialstate = restart, gl...)
    after = length(first.times):length(uninterrupted.times)
    @test second.voltage ≈ uninterrupted.voltage[:, after] rtol=1e-8
    @test second.finalrate ≈ uninterrupted.finalrate rtol=1e-8
    finer = transientsolve(cabled, (0.8e-9, 2.4e-9); dt = 1e-12, initialstate = restart, gl...)
    @test finer.voltage[:, 1:2:end] ≈ uninterrupted.voltage[:, after] rtol=1e-4
    # a constant prehistory is not a continuation: it is wrong past
    # the delay too
    constant = TransientState(restart.flux, restart.rate, restart.waves[:, end:end], 0.0, restart.blockstates)
    wrong = transientsolve(cabled, (0.8e-9, 2.4e-9); dt = 2e-12, initialstate = constant, gl...)
    late = 4*150:length(after)
    @test !isapprox(wrong.voltage[:, late], uninterrupted.voltage[:, after][:, late]; rtol = 1e-2)
    # a solve keeps the history it started from, so a segment shorter
    # than the delay still hands the next one a complete window; the
    # segment's span is a whole number of steps, so the grid is the same
    rng = Random.default_rng()
    tmid = first.times[end] + 50*(first.times[2] - first.times[1])
    short = transientsolve(cabled, (first.times[end], tmid); dt = 2e-12, initialstate = restart, gl...)
    @test length(short.times) == 51
    @test size(short.history) == size(restart.waves)
    @test short.history ≈ restart.waves rtol=1e-12
    third = transientsolve(cabled, (tmid, 2.4e-9); dt = 2e-12, initialstate = transientstate(short), gl...)
    @test third.voltage ≈ uninterrupted.voltage[:, length(first.times) + length(short.times) - 1:end] rtol=1e-8
    @test third.finalrate ≈ uninterrupted.finalrate rtol=1e-8
    # a checkpointed solve started from that history replays its first
    # window from it, so its sensitivities are those of the full record
    rstates = transientsolve(cabled, (0.8e-9, 1.8e-9); dt = 2e-12, initialstate = restart, record = :states, gl...)
    rcps = transientsolve(cabled, (0.8e-9, 1.8e-9); dt = 2e-12, initialstate = restart, record = :checkpoints, checkpointevery = 50, gl...)
    @test flatapprox(transientsensitivity(rcps, ["c1"]).outgoing,
        transientsensitivity(rstates, ["c1"]).outgoing; rtol = 1e-7)
    rweights = randn(rng, 2, length(rstates.times))
    @test transientadjoint(rcps, rweights; components = ["c1"]).sensitivity ≈
        transientadjoint(rstates, rweights; components = ["c1"]).sensitivity rtol=1e-7
    # a line between algebraic terminals, no capacitor at either end:
    # the check of the initial state reads the arriving waves from the
    # history as the steps do, so the restart is accepted and exact
    bare = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:line, 1, 2, TransmissionLine(60.0, 0.09)), (:p2, 2, 0, Port(2))]);
        sources = [TransientSource(1, t -> 1e-6*sinpi(2e9*t))])
    bwhole = transientsolve(bare, (0.0, 1.6e-9); dt = 2e-12, gl...)
    bfirst = transientsolve(bare, (0.0, 0.8e-9); dt = 2e-12, gl...)
    bsecond = transientsolve(bare, (0.8e-9, 1.6e-9); dt = 2e-12, initialstate = transientstate(bfirst), gl...)
    @test bsecond.voltage ≈ bwhole.voltage[:, length(bfirst.times):end] rtol=1e-8
    # a line reaching a node without capacitance, its delay a third over
    # a step, which the endpoint of a step reads at lower order than a
    # wider history allows: the restart reads its start as the steps read
    # their end, so it is accepted and continues the solve exactly
    hd = 2.5e-11
    reached = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(0.1e-12)),
        (:line, 1, 2, TransmissionLine(88.0, 4hd/3; vp = 1.0)), (:l2, 2, 0, Inductor(2.4e-9))]);
        sources = [TransientSource(1, t -> 1e-6*min(t/(40hd), 1.0)*sinpi(3.2e9*t))])
    rwhole = transientsolve(reached, (0.0, 120hd); dt = hd, gl...)
    rfirst = transientsolve(reached, (0.0, 60hd); dt = hd, gl...)
    rsecond = transientsolve(reached, (60hd, 120hd); dt = hd, initialstate = transientstate(rfirst), gl...)
    @test rsecond.outgoing ≈ rwhole.outgoing[:, 61:end] rtol=1e-12
    # the check reads those waves at the state's own step, so a restart
    # at a coarser one is accepted: the interpolation which resamples
    # the history is an error of the continuation and not an
    # inconsistency of the state
    fast = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:line, 1, 2, TransmissionLine(60.0, 0.09)), (:p2, 2, 0, Port(2))]);
        sources = [TransientSource(1, t -> 1e-6*sinpi(20e9*t))])
    ffirst = transientsolve(fast, (0.0, 0.8e-9); dt = 2e-12, gl...)
    fstate = transientstate(ffirst)
    fwhole = transientsolve(fast, (0.0, 1.6e-9); dt = 4e-12, gl...)
    fcoarse = transientsolve(fast, (0.8e-9, 1.6e-9); dt = 4e-12, initialstate = fstate, gl...)
    @test fcoarse.voltage[:, end] ≈ fwhole.voltage[:, end] rtol=1e-4
    @test transientsolve(fast, (0.8e-9, 1.6e-9); dt = 1e-11, initialstate = fstate, gl...) isa JC.TransientSolution
    # extracting a state reads the delay window alone, so it costs what
    # the window does for a record of any length
    brief = transientsolve(cabled, (0.0, 0.4e-9); dt = 2e-12, record = :phases, gl...)
    stateallocations(brief), stateallocations(uninterrupted)
    @test size(uninterrupted.linewaves, 2) > 5*size(brief.linewaves, 2)
    @test stateallocations(uninterrupted) < 2*stateallocations(brief)
    # the end of a solve continues whatever it recorded: a rational
    # block's states under a record of the ports or of checkpoints,
    # and the waves of a line short enough that checkpoints keep its
    # history at each of them rather than the record of its waves
    a = 2*50.0/2e-9
    u = [1.0, -1.0]
    ind = RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
    blocked = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(0.3e-12)), (:b, 1, 2, ind),
        (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2))]); sources = [TransientSource(1, t -> 1e-6*sinpi(2e9*t))])
    shortline = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(10e-12)),
        (:line, 1, 2, TransmissionLine(60.0, 0.009)), (:c2, 2, 0, Capacitor(20e-12)), (:p2, 2, 0, Port(2))]);
        sources = [TransientSource(1, t -> 1e-6*sinpi(2e9*t))])
    for (prob, record) in ((blocked, :ports), (blocked, :checkpoints), (shortline, :checkpoints))
        onego = transientsolve(prob, (0.0, 1e-9); dt = 2e-12, gl...)
        part = transientsolve(prob, (0.0, 0.5e-9); dt = 2e-12, record, checkpointevery = 50, gl...)
        restof = transientsolve(prob, (0.5e-9, 1e-9); dt = 2e-12, initialstate = transientstate(part), gl...)
        @test restof.voltage ≈ onego.voltage[:, length(part.times):end] rtol=1e-8
    end
    @test coarse.finalflux ≈ whole.finalflux rtol=1e-3
end

@testset "perfectly coupled inductors" begin
    # a transformer of two inductors to ground at |k| = 1 with a port on
    # each side and no capacitance: the current along the null vector of
    # the inductance matrix is the multiplier of the flux constraint, of
    # index two, read at the endpoint with the constraint's rate, so the
    # scattering converges at fourth order to the closed form
    # (Z - 50)/(Z + 50) of Z = i w [L1 M; M L2]
    L1, L2, Lj, f = 1e-9, 4e-9, 2e-9, 3e9
    transformer(k, parts...) = Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("P2", "2", "0", Port(2; Z0 = 50.0)),
        ("L1", "1", "0", Inductor(L1)), ("L2", "2", "0", Inductor(L2)), ("K1", "L1", "L2", MutualInductor(k)), parts...]
    rise(t) = t <= 0 ? 0.0 : t >= 1e-9 ? 1.0 : sinpi(t/2e-9)^2
    window(t) = t < 2e-9 ? 0.0 : sinpi((t - 2e-9)/4e-9)^2
    for k in (1.0, -1.0)
        M = k*sqrt(L1*L2)
        Z = 2im*pi*f*[L1 M; M L2]
        S = (Z - 50I)/(Z + 50I)
        p = transientproblem(Circuit(transformer(k)); sources = [TransientSource(1, t -> 1e-11*rise(t)*sinpi(2f*t))])
        err = map((2e-12, 1e-12)) do dt
            sol = transientsolve(p, (0.0, 6e-9); dt)
            incident = transientdemodulate(sol, 1, 2pi*f; quantity = :incident, window)
            maximum(abs(transientdemodulate(sol, q, 2pi*f; quantity = :outgoing, window)/incident - S[q, 1]) for q in 1:2)
        end
        @test err[1] < 1e-8
        @test err[2] < err[1]/12
    end
    # with a junction on each node the multiplier is read with the
    # junctions' currents: the sensitivity to a junction against a
    # central difference, and the adjoint against it
    netlist = transformer(1.0, ("J1", "1", "0", JosephsonJunction(Lj)), ("J2", "2", "0", JosephsonJunction(1.5Lj)))
    sources = [TransientSource(1, t -> 0.2e-6*rise(t)*sinpi(2f*t))]
    tol = (; rtol = 1e-12, atol = 1e-13)
    sol = transientsolve(transientproblem(Circuit(netlist); sources), (0.0, 0.5e-9); dt = 2e-12, record = :states, tol...)
    sens = transientsensitivity(sol, ["J1"]).outgoing[:, :, 1]
    eps = 1e-4
    plus, minus = (transientsolve(transientproblem(Circuit(scaledentries(netlist, "J1", 1 + s*eps)); sources), (0.0, 0.5e-9);
        dt = 2e-12, tol...) for s in (1, -1))
    fd = (plus.outgoing .- minus.outgoing) ./ (2eps)
    @test sens ≈ fd rtol=1e-5
    weights = randn(Random.default_rng(), size(sens)...)
    @test only(transientadjoint(sol, weights; components = ["J1"]).sensitivity) ≈ sum(weights .* sens) rtol=1e-9
    # with a capacitor on each node and nothing else, a flux on the
    # constraint phi2 = 2 phi1 starts the one mode, of the primary's
    # inductance and the capacitance C1 + 4 C2 it sees; the multiplier is
    # of index three, and the winding currents are the capacitors'
    # currents, i1 = C1 w^2 phi1 and i2 = 2 C2 w^2 phi1, read from the
    # accelerations at the start and at every step, converging at fourth
    # order (the currents of the minimum norm, phi1/(5 L1) and twice
    # that, hold only for C2 = C1)
    C1, C2 = 50e-15, 200e-15
    tank = transientproblem(Circuit(Any[("L1", "1", "0", Inductor(L1)), ("L2", "2", "0", Inductor(L2)),
        ("K1", "L1", "L2", MutualInductor(1.0)), ("C1", "1", "0", Capacitor(C1)), ("C2", "2", "0", Capacitor(C2))]))
    F, w = 0.01*JC.phi0, 1/sqrt(L1*(C1 + 4C2))
    errs = map((50, 100)) do steps
        tsol = transientsolve(tank, (0.0, 4pi/w); dt = 2pi/w/steps, initialstate = transientstate(tank; flux = [F, 2F]),
            record = :states)
        @test maximum(abs.(tsol.flux[1, :] .* JC.phi0 .- F .* cos.(w .* tsol.times))) < 2e-4F
        @test tsol.flux[2, :] ≈ 2tsol.flux[1, :] rtol=1e-12
        phi1 = F .* cos.(w .* tsol.times)
        i = abs.(tsol.flux[3:4, :] .* (JC.phi0/tank.Lscale))
        maximum(abs, i .- abs.(transpose(phi1)) .* (w^2 .* [C1, 2C2]))/(2C2*w^2*F)
    end
    @test errs[1] < 1e-4
    @test errs[2] < errs[1]/12
    # a 1:1 ideal transformer loaded by C and 9C, a port on the primary
    # driven by a constant current, starting from equal fluxes at rest:
    # the start reads the windings' split of the current from the
    # capacitances and the drive, so the derivative of the winding
    # currents after one step with respect to the secondary's capacitance,
    # and their tangent along the initial state, which the state scales,
    # take the derivative of that reading; against central differences of
    # full solves
    dt1 = 0.1*sqrt(10e-21)
    function xsolve(r, s)
        q = transientproblem(Circuit(Any[(:lp, 1, 0, Inductor(1e-9)), (:ls, 2, 0, Inductor(1e-9)),
            (:k, :lp, :ls, MutualInductor(1.0)), (:cp, 1, 0, Capacitor(1e-12)), (:cs, 2, 0, Capacitor(9r*1e-12)),
            (:p, 1, 0, Port(1; Z0 = 1e4))]); sources = [TransientSource(1, t -> 2e-8)])
        return transientsolve(q, (0.0, dt1); dt = dt1, initialstate = transientstate(q; flux = fill(s*0.01*JC.phi0, 2)),
            record = :states, rtol = 1e-11, atol = 1e-13)
    end
    xsol = xsolve(1.0, 1.0)
    fd = (xsolve(1 + 1e-5, 1.0).finalflux .- xsolve(1 - 1e-5, 1.0).finalflux) ./ 2e-5
    @test vec(transientsensitivity(xsol, ["cs"]).finalflux) ≈ fd rtol=1e-6
    fd = (xsolve(1.0, 1 + 1e-5).finalflux .- xsolve(1.0, 1 - 1e-5).finalflux) ./ 2e-5
    px = reshape(transientstate(xsol.problem; flux = fill(0.01*JC.phi0, 2)).flux, :, 1)
    tangent = transienttangent(xsol, zeros(1, length(xsol.times), 1); initialstate = (px, zero(px)))
    @test vec(tangent.finalflux) ≈ fd rtol=1e-6
    # the transformer with a driven line on the secondary, continued for
    # one step of 2.4 ps from the state four steps of 1 ps left: the start
    # reads the multipliers with the lines' arrivals from the state's own
    # history, which the record holds only resampled at the new step, and
    # the sensitivity takes the drive the start read them with
    function rsolve(r, tspan, dt, state)
        q = transientproblem(Circuit(Any[(:lp, 1, 0, Inductor(1e-9)), (:ls, 2, 0, Inductor(1e-9)),
            (:k, :lp, :ls, MutualInductor(1.0)), (:cp, 1, 0, Capacitor(1e-12)), (:cs, 2, 0, Capacitor(9r*1e-12)),
            (:p, 3, 0, Port(1; Z0 = 50.0)), (:line, 2, 3, TransmissionLine(60.0, 3.41e-12; vp = 1.0)),
            (:c3, 3, 0, Capacitor(0.02e-12))]); sources = [TransientSource(1, t -> 2e-8*sin(2pi*t/9e-12))])
        return transientsolve(q, tspan; dt, initialstate = isnothing(state) ? transientstate(q) : state,
            record = :states, rtol = 1e-10, atol = 1e-13)
    end
    rstate = transientstate(rsolve(1.0, (0.0, 4e-12), 1e-12, nothing))
    rsol = rsolve(1.0, (4e-12, 6.4e-12), 2.4e-12, rstate)
    @test length(rsol.times) == 2
    fd = (rsolve(1 + 1e-5, (4e-12, 6.4e-12), 2.4e-12, rstate).finalflux .-
        rsolve(1 - 1e-5, (4e-12, 6.4e-12), 2.4e-12, rstate).finalflux) ./ 2e-5
    @test vec(transientsensitivity(rsol, ["cs"]).finalflux) ≈ fd rtol=1e-6
    # the tangent along the waves of a state eight steps of 1 ps left,
    # continued for one step of 2.4 ps: the waveform it carries, and the
    # directions of its history the resampling at the new step erases
    # which the start's read of the arrival at each line port sees most,
    # against central differences of full solves (the windings respond to
    # one of them), and the adjoint's cotangent of the waves against the
    # tangent's ports
    wstate = transientstate(rsolve(1.0, (0.0, 8e-12), 1e-12, nothing))
    wsol = rsolve(1.0, (8e-12, 10.4e-12), 2.4e-12, wstate)
    wp, wn = wsol.problem, length(wstate.flux)
    wshift(dw) = JC.TransientState(wstate.flux, wstate.rate, wstate.waves .+ dw, wstate.wavesdt, wstate.blockstates)
    wunit(k) = reshape(Float64.(1:length(wstate.waves) .== k), size(wstate.waves))
    R = reduce(hcat, [vec(JC.initialwaves(wunit(k), wstate.wavesdt, wp, wsol.dt, JC.lineprehistory(wp, wsol.dt)))
        for k in eachindex(wstate.waves)])
    F = reduce(hcat, [JC.startlineforcing(wunit(k), wstate.wavesdt, wp) for k in eachindex(wstate.waves)])
    V = nullspace(R)
    erased = [reshape(V*(V'*F[row, :]), size(wstate.waves)) for row in axes(F, 1)]
    wweights = reshape([1.0, -0.5], 1, 2)
    wadjoint = transientadjoint(wsol, wweights)
    windings = map(vcat([wstate.waves], [e .* (norm(wstate.waves)/norm(e)) for e in erased])) do dw
        tw = transienttangent(wsol, zeros(1, 2); initialstate = (zeros(wn), zeros(wn), dw))
        fd = (rsolve(1.0, (8e-12, 10.4e-12), 2.4e-12, wshift(1e-3dw)).finalflux .-
            rsolve(1.0, (8e-12, 10.4e-12), 2.4e-12, wshift(-1e-3dw)).finalflux) ./ 2e-3
        @test vec(tw.finalflux) ≈ fd rtol=1e-6 atol=1e-12
        @test sum(wweights .* tw.outgoing) ≈ sum(wadjoint.initialwaves .* dw) rtol=1e-9 atol=1e-20
        return norm(fd[end-1:end])
    end
    @test maximum(windings[2:end]) > 1e-3
    # the port on the secondary's node, which no capacitor touches, the
    # line beyond it to a loaded node: the start's reading of the
    # multipliers moves the current the windings inject there, which the
    # port reads, so every cotangent of the start passes through the
    # transpose of the reading. The state of eight steps of 1 ps continued
    # one step at its own step, where the reading reads the history at the
    # solve's step, and at 2.4 ps, where it reads the state's own: the
    # adjoint against the tangent along a random direction of the currents
    # and of every member of the initial state, and against central
    # differences along the carried waves
    function psolve(tspan, dt, state)
        q = transientproblem(Circuit(Any[(:lp, 1, 0, Inductor(1e-9)), (:ls, 2, 0, Inductor(1e-9)),
            (:k, :lp, :ls, MutualInductor(1.0)), (:cp, 1, 0, Capacitor(1e-12)), (:p, 2, 0, Port(1; Z0 = 50.0)),
            (:line, 2, 3, TransmissionLine(60.0, 3.41e-12; vp = 1.0)), (:c3, 3, 0, Capacitor(0.02e-12)),
            (:r3, 3, 0, Resistor(60.0))]); sources = [TransientSource(1, t -> 2e-8*sin(2pi*t/9e-12))])
        return transientsolve(q, tspan; dt, initialstate = isnothing(state) ? transientstate(q) : state,
            record = :states, rtol = 1e-10, atol = 1e-13)
    end
    pstate = transientstate(psolve((0.0, 8e-12), 1e-12, nothing))
    pshift(dw) = JC.TransientState(pstate.flux, pstate.rate, pstate.waves .+ dw, pstate.wavesdt, pstate.blockstates)
    rng = Random.default_rng()
    for dt in (1e-12, 2.4e-12)
        psol = psolve((8e-12, 8e-12 + dt), dt, pstate)
        padjoint = transientadjoint(psol, wweights)
        dI, dw = randn(rng, 1, 2), randn(rng, size(pstate.waves)...)
        dx, dv = randn(rng, length(pstate.flux)), randn(rng, length(pstate.flux))
        tp = transienttangent(psol, dI; initialstate = (dx, dv, dw))
        @test sum(wweights .* tp.outgoing) ≈ sum(padjoint.currents .* dI) + dot(padjoint.initialflux, dx) +
            dot(padjoint.initialrate, dv) + sum(padjoint.initialwaves .* dw) rtol=1e-9
        fd = (sum(wweights .* psolve((8e-12, 8e-12 + dt), dt, pshift(1e-3*pstate.waves)).outgoing) -
            sum(wweights .* psolve((8e-12, 8e-12 + dt), dt, pshift(-1e-3*pstate.waves)).outgoing))/2e-3
        @test sum(padjoint.initialwaves .* pstate.waves) ≈ fd rtol=1e-6
    end
    # two ideal 1:1 transformers whose primaries are in parallel on a node
    # without capacitance, each secondary on its own capacitor, a current
    # into the first: the node fixes the sum of the two multipliers and
    # the accelerations their difference. The circuit is L/2 beside 2C,
    # phi = L I0 (1 - cos w t)/2 at w = 1/sqrt(L C), the primaries carry
    # -I0/2 and I0/2 and the secondaries phi/L + I0/2 and phi/L - I0/2
    L, C, I0 = 1e-9, 1e-12, 1e-7
    w = 1/sqrt(L*C)
    shared = transientproblem(Circuit(Any[(:Lp1, 1, 0, Inductor(L)), (:Ls1, 2, 0, Inductor(L)), (:K1, :Lp1, :Ls1, MutualInductor(1.0)),
        (:Lp2, 1, 0, Inductor(L)), (:Ls2, 3, 0, Inductor(L)), (:K2, :Lp2, :Ls2, MutualInductor(1.0)),
        (:C1, 2, 0, Capacitor(C)), (:C2, 3, 0, Capacitor(C)), (:I1, 0, 2, CurrentSource(I0))]))
    ssol = transientsolve(shared, (0.0, 2pi/w); dt = 2pi/w/100, record = :states)
    phi = L*I0/2 .* (1 .- cos.(w .* ssol.times))
    @test maximum(abs, ssol.flux[1:3, :] .* JC.phi0 .- transpose(phi)) < 1e-6*L*I0
    exact = vcat(fill(-I0/2, 1, length(phi)), fill(I0/2, 1, length(phi)), transpose(phi ./ L .+ I0/2), transpose(phi ./ L .- I0/2))
    @test maximum(abs, ssol.flux[4:7, :] .* (JC.phi0/shared.Lscale) .- exact) < 1e-6*I0
    # a winding at k = 1 on a node nothing else touches carries no
    # current, so the coupling cannot matter: the multiplier is read with
    # the rates of the port's node and of the open one, which share one
    # scale in the reading, and the response and its sensitivity are
    # those at k = 0 at any step, and the sensitivity to the other
    # inductor that of the recorded steps, against a central difference
    opened(k) = Circuit(Any[(:p1, 2, 0, Port(1; Z0 = 26.5)), (:l1, 0, 1, Inductor(0.57e-9)), (:l2, 0, 2, Inductor(1.18e-9)),
        (:l3, 0, 2, Inductor(:L3)), (:k1, :l1, :l2, MutualInductor(k))])
    wo = 2pi*5e9
    ramp(t) = t <= 0 ? 0.0 : t >= 2pi/wo ? 1.0 : (1 - cos(wo*t))/2
    osolve(k, L3; kw...) = transientsolve(transientproblem(opened(k), Dict(:L3 => L3);
        sources = [TransientSource(1, t -> 1e-6*ramp(t)*cos(wo*t))]), (0.0, 6pi/wo); dt = 2pi/wo/20, kw...)
    osol = osolve(1.0, 0.62e-9; record = :states)
    @test osol.outgoing ≈ osolve(0.0, 0.62e-9).outgoing rtol=1e-12
    ofd = (osolve(1.0, 0.62e-9*(1 + 1e-4)).outgoing .- osolve(1.0, 0.62e-9*(1 - 1e-4)).outgoing) ./ 2e-4
    @test transientsensitivity(osol, ["l3"]).outgoing[:, :, 1] ≈ ofd rtol=1e-6
    # two unequal windings in parallel at k = 1 short their node, whose
    # flux the constraint holds at zero: the drive's current flows in the
    # windings alone, and once it stops the node stays at rest at any
    # step, the residual of the constraint read away at every endpoint
    # rather than carried and grown by the rounding of each step
    shorted = transientproblem(Circuit(Any[(:P1, 1, 0, Port(1; Z0 = 50.0)), (:C1, 1, 0, Capacitor(1e-12)),
        (:L1, 1, 0, Inductor(2e-9)), (:L2, 1, 0, Inductor(5e-9)), (:K, :L1, :L2, MutualInductor(1.0))]);
        sources = [TransientSource(1, t -> 1e-6*sinpi(1e10*t)*(t < 2e-9 ? 1.0 : 0.0))])
    for dt in (1e-12, 0.5e-12)
        rest = transientsolve(shorted, (0.0, 10e-9); dt)
        @test maximum(abs, rest.voltage[:, round(Int, 5e-9/dt):end]) < 1e-20
    end
end

@testset "the initial state, the gauge and the unsupported cases" begin
    # a resistor driven from the first sample needs its voltage supplied
    resistor = transientproblem(Circuit(rc[1:1]); sources = [TransientSource(1, 1e-6)])
    @test_throws ArgumentError transientsolve(resistor, (0.0, 1e-9); dt = 1e-12)
    rs = transientsolve(resistor, (0.0, 1e-9); dt = 1e-12,
        initialstate = transientstate(resistor; voltage = [50e-6]))
    @test rs.voltage ≈ fill(50e-6, size(rs.voltage))
    # a singular capacitance matrix without a zero row: two terminated
    # nodes joined by one capacitor constrain the sum of their voltages
    # to the drive, so the zero state is rejected, and the consistent
    # one relaxes without ringing to the resistive division
    pair = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("P2", "2", "0", Port(2; Z0 = 50.0)),
        ("C1", "1", "2", Capacitor(1e-12))]); sources = [TransientSource(1, 1e-6)])
    @test pair.inertialess == [[1, 2]] && isempty(pair.algebraic)
    @test_throws ArgumentError transientsolve(pair, (0.0, 1e-9); dt = 1e-12)
    ps = transientsolve(pair, (0.0, 1e-9); dt = 1e-12,
        initialstate = transientstate(pair; voltage = [25e-6, 25e-6]))
    decay = exp.(-ps.times ./ 100e-12)
    @test ps.voltage[1, :] ≈ 50e-6 .- 25e-6 .* decay rtol=2e-4
    @test ps.voltage[2, :] ≈ 25e-6 .* decay rtol=2e-4 atol=1e-9
    @test maximum(abs.(ps.voltage[1, :] .+ ps.voltage[2, :] .- 50e-6)) < 1e-12
    # a capacitive island reached through an inductor, and a node no
    # capacitor touches between resistors: the same check
    island2 = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(1e-12)),
        ("L2", "2", "0", Inductor(1e-9))]); sources = [TransientSource(1, 1e-6)])
    @test island2.inertialess == [[1, 2]] && isempty(island2.algebraic)
    @test_throws ArgumentError transientsolve(island2, (0.0, 1e-9); dt = 1e-12)
    i2 = transientsolve(island2, (0.0, 1e-9); dt = 1e-12,
        initialstate = transientstate(island2; voltage = [50e-6, 50e-6]))
    @test i2.voltage[1, 1] ≈ 50e-6
    divider = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)),
        ("R2", "1", "2", Resistor(50.0)), ("R3", "2", "0", Resistor(50.0))]); sources = [TransientSource(1, 1e-6)])
    @test divider.inertialess == [[2]] && isempty(divider.algebraic)
    @test_throws ArgumentError transientsolve(divider, (0.0, 1e-9); dt = 1e-12,
        initialstate = transientstate(divider; voltage = [50e-6, 0.0]))
    d2 = transientsolve(divider, (0.0, 1e-9); dt = 1e-12,
        initialstate = transientstate(divider; voltage = [100e-6/3, 50e-6/3]))
    @test d2.voltage[1, :] ≈ fill(100e-6/3, size(d2.voltage, 2)) rtol=1e-8
    # a drive starting with the record, `t <= 0 ? 0.0 : ...`, into a node
    # without capacitance or resistance: the zero state is consistent,
    # since the integration reads no drive before its start, and the
    # record is the one started earlier from rest
    ramped = Circuit(Any[(:p, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(1e-12)), (:l12, 1, 2, Inductor(1e-9)),
        (:l2, 2, 0, Inductor(2e-9)), (:jj, 2, 0, JosephsonJunction(1e-9)), (:ib, 0, 2, CurrentSource(0.0))])
    rise(t) = t <= 0 ? 0.0 : t >= 0.5e-9 ? 1.0 : sinpi(t/1e-9)^2
    rp = transientproblem(ramped; sources = [TransientSource(:ib, t -> 0.1e-6*rise(t))])
    @test rp.algebraic == [[2]]
    early = transientsolve(rp, (-0.1e-9, 1e-9); dt = 2e-12)
    @test transientsolve(rp, (0.0, 1e-9); dt = 2e-12).voltage ≈ early.voltage[:, 51:end] rtol=1e-8
    # a resistor inside a capacitive island carries no current along
    # the island's direction, so the direction is algebraic and its rate
    # enters no step: equal voltages on the two nodes start nothing,
    # opposite ones are the loop's own mode
    loop = transientproblem(Circuit(Any[("C1", "1", "2", Capacitor(1e-12)), ("R1", "1", "2", Resistor(50.0)),
        ("L1", "1", "0", Inductor(1e-9)), ("L2", "2", "0", Inductor(1e-9))]))
    @test loop.inertialess == [[1, 2]] && loop.algebraic == [[1, 2]]
    @test transientsolve(loop, (0.0, 10e-12); dt = 1e-12,
        initialstate = transientstate(loop; voltage = [1e-6, 1e-6])).finalflux ≈ zeros(2) atol=1e-12
    ls = transientsolve(loop, (0.0, 100e-12); dt = 1e-12, record = :states,
        initialstate = transientstate(loop; voltage = [1e-6, -1e-6]))
    @test maximum(abs.(ls.rate[1, :] .+ ls.rate[2, :])) < 1e-6*maximum(abs.(ls.rate[1, :]))
    @test abs(ls.rate[1, 2] - ls.rate[1, 1]) < 0.05*abs(ls.rate[1, 1])
    # two islands joined by a resistor are one algebraic direction, and
    # none once a resistor reaches ground
    twin = Any[("C1", "1", "2", Capacitor(1e-12)), ("C2", "3", "4", Capacitor(1e-12)), ("R1", "2", "3", Resistor(50.0)),
        ("L1", "1", "0", Inductor(1e-9)), ("L2", "2", "0", Inductor(1e-9)), ("L3", "3", "0", Inductor(1e-9)), ("L4", "4", "0", Inductor(1e-9))]
    twins = transientproblem(Circuit(twin))
    @test twins.inertialess == [[1, 2], [3, 4]] && twins.algebraic == [[1, 2, 3, 4]]
    @test transientsolve(twins, (0.0, 10e-12); dt = 1e-12,
        initialstate = transientstate(twins; voltage = [1e-6, 1e-6, 1e-6, 1e-6])).finalflux ≈ zeros(4) atol=1e-12
    grounded = transientproblem(Circuit(vcat(twin, Any[("R2", "4", "0", Resistor(50.0))])))
    @test grounded.inertialess == [[1, 2], [3, 4]] && isempty(grounded.algebraic)
    @test transientsolve(grounded, (0.0, 10e-12); dt = 1e-12,
        initialstate = transientstate(grounded; voltage = [1e-6, 1e-6, 1e-6, 0.0])) isa JC.TransientSolution
    # a node no element connects to ground has a free flux offset, and
    # only such a node gets a gauge row
    island = transientproblem(Circuit(Any[("C1", "1", "0", Capacitor(1e-12)), ("L2", "2", "3", Inductor(1e-9)), ("C3", "2", "3", Capacitor(1e-12))]))
    @test island.gaugeindices == [2]
    @test isempty(transientproblem(Circuit(rc)).gaugeindices)
    # and a circuit with such a node, which harmonic balance refuses,
    # solves
    islanded = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)),
        ("C2", "2", "3", Capacitor(1e-12)), ("L2", "2", "3", Inductor(1e-9))])
    @test all(isfinite, transientsolve(transientproblem(islanded), (0.0, 1e-10); dt = 1e-12).outgoing)
    # but a net current of the sources into the subnetwork leaves it no
    # path back, and is refused as harmonic balance refuses the
    # subnetwork: a constant source's when the problem is built, a
    # drive's when the drives are evaluated; a source within it drives no
    # net current and stays
    fed = Any[("P1", "3", "0", Port(1; Z0 = 50.0)), ("C3", "3", "0", Capacitor(1e-12)), ("I1", "3", "1", CurrentSource(0.0)),
        ("C12", "1", "2", Capacitor(1e-12)), ("L12", "1", "2", Inductor(1e-9))]
    quiet = transientproblem(Circuit(fed))
    @test_throws ArgumentError transientsolve(transientproblem(quiet;
        sources = [TransientSource(:I1, t -> 1e-6*sinpi(1e9*t))]), (0.0, 10e-12); dt = 1e-12)
    @test_throws ArgumentError transientproblem(Circuit(vcat(fed[1:2], Any[("I1", "3", "1", CurrentSource(1e-6))], fed[4:5])))
    # Sources whose net currents into the subnetwork cancel give it the
    # forcing of one source across it, and solve as that source does: two
    # drives of one waveform, into the floating branch and out of it,
    # against a differential drive.
    # Unequal waveforms do not cancel, and are refused when evaluated
    pair = Circuit(Any[("R1", "1", "2", Resistor(50.0)), ("C1", "1", "2", Capacitor(1e-12)),
        ("I1", "0", "1", CurrentSource(0.0)), ("I2", "2", "0", CurrentSource(0.0)),
        ("I3", "2", "1", CurrentSource(0.0))])
    wave(a) = t -> a*sinpi(2e9*t)
    branch(sources) = (sol = transientsolve(transientproblem(pair; sources), (0.0, 1e-9); dt = 1e-12,
        record = :states); sol.rate[1, :] .- sol.rate[2, :])
    @test isapprox(branch([TransientSource(:I1, wave(1e-6)), TransientSource(:I2, wave(1e-6))]),
        branch([TransientSource(:I3, wave(1e-6))]); rtol = 1e-12)
    @test_throws ArgumentError branch([TransientSource(:I1, wave(1e-6)), TransientSource(:I2, wave(1.1e-6))])
    # The balance holds each drive's net into the subnetworks it feeds,
    # two at most, and judges a subnetwork by those alone: along a chain
    # of floating branches joined by
    # sources from ground back to ground it grows with the chain, not with
    # its square, and passes balanced drives and refuses one more current
    # out of the last branch
    joined(m) = transientproblem(Circuit(vcat(Any[("C$(r)", "a$(r)", "b$(r)", Capacitor(1e-12)) for r in 1:m],
            Any[("I$(r)", r == 0 ? "0" : "b$(r)", r == m ? "0" : "a$(r + 1)", CurrentSource(0.0)) for r in 0:m]));
        sources = [TransientSource(Symbol("I$(r)"), t -> 1e-6) for r in 0:m])
    long = joined(128)
    @test Base.summarysize(long.balance) < 3*Base.summarysize(joined(64).balance)
    @test isnothing(JC.checkbalance(long, ones(129), 0.0))
    @test_throws ArgumentError JC.checkbalance(long, [ones(128); 2.0], 0.0)
    # A tangent's currents into the floating branch are judged as the
    # sources are, and an adjoint's targets by whether their currents can
    # cancel there: along the pair
    # together the tangent and the adjoint are those of one source across
    # the branch; along I1 alone, whose
    # solve is refused, the tangent is refused, and I1 is refused as an
    # adjoint's target without I2, its derivative alone set by which node
    # of the branch the gauge row sits on
    across = Circuit(Any[("C1", "1", "2", Capacitor(1e-12)), ("P1", "1", "2", Port(1; Z0 = 50.0)),
        ("I1", "0", "1", CurrentSource(0.0)), ("I2", "2", "0", CurrentSource(0.0)),
        ("I3", "2", "1", CurrentSource(0.0))])
    driven = transientproblem(across; sources = [TransientSource(:I1, wave(1e-6)), TransientSource(:I2, wave(1e-6))])
    sol = transientsolve(driven, (0.0, 0.2e-9); dt = 1e-12, record = :phases)
    d = 1e-7 .* cospi.(3e9 .* sol.times)
    @test isapprox(transienttangent(sol, permutedims([d d]); targets = ["I1", "I2"]).voltage,
        transienttangent(sol, permutedims(d); targets = ["I3"]).voltage; rtol = 1e-12)
    @test_throws ArgumentError transienttangent(sol, permutedims([d zero(d)]); targets = ["I1", "I2"])
    # the staged form in two directions is judged where the rule reads
    # it: the stages at the last time begin no step, so a net current
    # there perturbs nothing and passes; one at a stage the rule reads,
    # or on the grid in the second direction, is refused
    staged = [j*d[k] for _ in 1:2, s in 1:3, k in eachindex(d), j in 1:2]
    unread = copy(staged)
    unread[1, 2:3, end, :] .= 0
    @test flatapprox(transienttangent(sol, unread; targets = ["I1", "I2"]).voltage,
        transienttangent(sol, staged[1:1, :, :, :]; targets = ["I3"]).voltage; rtol = 1e-12)
    for at in ((2, 3, 2), (1, 3, 2))
        unbalanced = copy(staged)
        unbalanced[1, at...] = 0
        @test_throws ArgumentError transienttangent(sol, unbalanced; targets = ["I1", "I2"])
    end
    w = ones(1, length(sol.times))
    pairsum = sum(transientadjoint(sol, w; quantity = :voltage, targets = ["I1", "I2"]).currents; dims = 1)
    @test isapprox(pairsum, transientadjoint(sol, w; quantity = :voltage, targets = ["I3"]).currents; rtol = 1e-12)
    @test_throws ArgumentError transientadjoint(sol, w; quantity = :voltage, targets = ["I1", 1])
    # The adjoint's targets are the edges of a graph on the floating
    # subnetworks and the grounded rest of the circuit, and a target is
    # refused exactly when its edge is a bridge: two
    # floating branches on a path of sources from ground to ground, one
    # source between them. The three return one another's currents, and
    # without the last the first's current has no way back; the source
    # between the branches is refused alone, and taken twice the two are a
    # loop of their own
    path = transientproblem(Circuit(Any[("C1", "1", "2", Capacitor(1e-12)), ("P1", "1", "2", Port(1; Z0 = 50.0)),
        ("C2", "3", "4", Capacitor(1e-12)), ("P2", "3", "4", Port(2; Z0 = 50.0)),
        ("I1", "0", "1", CurrentSource(0.0)), ("I2", "2", "3", CurrentSource(0.0)), ("I3", "4", "0", CurrentSource(0.0))]))
    judge(p, targets) = JC.checkadjointtargets(p, first(JC.targetinjection(p, targets)), targets)
    @test isnothing(judge(path, ["I1", "I2", "I3"]))
    @test_throws ArgumentError judge(path, ["I1", "I2"])
    @test_throws ArgumentError judge(path, ["I2"])
    @test isnothing(judge(path, ["I2", "I2"]))
    # its memory, and the tangent's check's, is a few words per node and
    # target, whatever the number of subnetworks and of the targets that
    # drive no net current: a ring of a hundred floating branches joined by
    # sources through ground, and a thousand ports
    ring = transientproblem(Circuit(vcat(Any[("C$(r)", "a$(r)", "b$(r)", Capacitor(1e-12)) for r in 1:100],
        Any[("P1", "a1", "b1", Port(1; Z0 = 50.0))],
        Any[("I$(r)", r == 0 ? "0" : "b$(r)", r == 100 ? "0" : "a$(r + 1)", CurrentSource(0.0)) for r in 0:100])))
    many = vcat(["I$(r)" for r in 0:100], fill(1, 1000))
    injection, _ = JC.targetinjection(ring, many)
    judged(p, injection, targets) = @allocated JC.checkadjointtargets(p, injection, targets)
    judged(ring, injection, many)
    @test judged(ring, injection, many) <= 64*(size(injection, 1) + length(many))
    balanced(p, injection, currents) = @allocated JC.checktangentbalance(p, injection, currents)
    ringcurrents = JC.tangentcurrents(ones(length(many), 2), length(many), 2, 1, 2)
    balanced(ring, injection, ringcurrents)
    @test balanced(ring, injection, ringcurrents) <= 64*(size(injection, 1) + length(many))
    # the search runs without recursion, along a path and around a cycle
    # longer than a call stack holds
    @test all(>(0), JC.multigraphbridges(permutedims([1:99_999 2:100_000]), 100_000))
    @test all(iszero, JC.multigraphbridges(permutedims([1:100_000 [2:100_000; 1]]), 100_000))
    within = transientproblem(Circuit(vcat(fed, Any[("I2", "1", "2", CurrentSource(0.0))])))
    @test transientproblem(within; sources = [TransientSource(:I2, t -> 1e-6*sinpi(1e9*t))]) isa JC.TransientProblem
    @test_throws ArgumentError transientproblem(Circuit(Any[("C1", "1", "0", Capacitor(1e-12 + 1e-15im))]))
    @test_throws ArgumentError transientproblem(Circuit(Any[("R1", "1", "0", Resistor(FrequencyDependent(w -> 50.0)))]))
    @test_throws ArgumentError transientproblem(Circuit(Any[("L1", "1", "0", Inductor(0.0))]))
    # a negative capacitance between two nodes whose totals are
    # positive makes the capacitance matrix indefinite, and is refused;
    # a capacitor of no capacitance is none
    @test_throws ArgumentError transientproblem(Circuit(Any[("P1", "1", "0", Port(1)), ("C1", "1", "0", Capacitor(1e-12)),
        ("C2", "2", "0", Capacitor(1e-12)), ("C12", "1", "2", Capacitor(-0.8e-12)), ("L2", "2", "0", Inductor(1e-9))]))
    @test transientproblem(Circuit(vcat(rc, Any[("C0", "1", "0", Capacitor(0.0))]))) isa JC.TransientProblem
    @test_throws ArgumentError transientproblem(Circuit(rc); sources = [TransientSource(9, 0.0)])
    @test_throws ArgumentError transientproblem(Circuit(rc); sources = [TransientSource("P1/termination", 0.0)])
    @test_throws ArgumentError transientsolve(transientproblem(Circuit(rc)), (0.0, 1e-9); dt = 0.0)
    @test_throws ArgumentError transientsolve(transientproblem(Circuit(rc)), (0.0, 1e-9); dt = 1e-12, record = :phases, saveevery = 2)
    @test_throws ArgumentError transientsolve(transientproblem(Circuit(rc)), (0.0, 1e-9); dt = 1e-12, maxsteps = 5)
end

@testset "the rate along a capacitive island" begin
    # a port node joined to a second node by a capacitor alone, a junction
    # from each to ground: each endpoint, a step's last stage, meets the
    # island's equation to the step's tolerance, so a solve's final state
    # starts the next segment, which then follows the uninterrupted solve
    # to that tolerance; a rate along the island, which no capacitance
    # stores, the rule carries from step to step, damped by the port's
    # conductance, and the adjoint finds its contribution to every output;
    # a junction's value moves the island's equation, and the tangent with
    # it
    netlist = Any[("p1", "1", "0", Port(1)), ("c12", "1", "2", Capacitor(1e-12)), ("j1", "1", "0", JosephsonJunction(1e-9)),
        ("j2", "2", "0", JosephsonJunction(1e-9))]
    sources = [TransientSource(1, t -> 1e-6*sinpi(1e10*t))]
    p = transientproblem(Circuit(netlist); sources)
    @test p.inertialess == [[1, 2]] && isempty(p.algebraic)
    tol = (; rtol = 1e-12, atol = 1e-13)
    full = transientsolve(p, (0.0, 200e-12); dt = 1e-12, record = :states, tol...)
    half = transientsolve(p, (0.0, 100e-12); dt = 1e-12, tol...)
    rest = transientsolve(p, (100e-12, 200e-12); dt = 1e-12, initialstate = transientstate(half), tol...)
    @test rest.voltage ≈ full.voltage[:, 101:end] rtol=1e-6
    nt = length(full.times)
    along = reshape([1.0, 1.0], 2, 1)
    t = transienttangent(full, zeros(1, nt); initialstate = (zeros(2, 1), along))
    # the port's conductance damps the rate along the island step by step
    # until the junctions' slopes have passed it to the circuit's modes
    @test all(abs.(t.voltage[1, 3:12]) .< abs.(t.voltage[1, 2:11]))
    weights = reshape(collect(1.0:nt), 1, nt)
    a = transientadjoint(full, weights; quantity = :voltage)
    @test dot(vec(a.initialrate), vec(along)) ≈ sum(weights .* t.voltage[1:1, :]) atol=1e-9*sum(abs, weights .* t.voltage[1:1, :])
    sol = transientsolve(p, (0.0, 200e-12); dt = 1e-12, record = :states, tol...)
    sens = transientsensitivity(sol, ["j1"])
    scaled = r -> transientsolve(transientproblem(Circuit(scaledentries(netlist, "j1", r)); sources), (0.0, 200e-12);
        dt = 1e-12, tol...)
    fd = (scaled(1 + 1e-4).outgoing .- scaled(1 - 1e-4).outgoing) ./ 2e-4
    @test sens.outgoing[:, :, 1] ≈ fd rtol=1e-5 atol=1e-7*maximum(abs, fd)
    @test transientadjoint(sol, weights; components = ["j1"]).sensitivity ≈ [sum(weights .* sens.outgoing)] rtol=1e-9
end

@testset "a device's first correction reads both residuals at once" begin
    # the Newton engine on two columns of `x + 10 sin(x) - b` with a kept
    # Jacobian, through the general path and through `pending`, whose
    # evaluations stay unread until `fetch!` reads both: the same iterates
    # and counts with one read fewer, and the base point evaluated again
    # where `fetch!` asks for it or the predictor has converged
    b, jac = [1.0, 2.0], [11.0, 11.0]
    res(norms, r, y) = (r .= y .+ 10 .* sin.(y) .- b; norms .= abs.(r); nothing)
    reads = Ref(0)
    counted(f) = (norms, r, y) -> (reads[] += 1; f(norms, r, y))
    solve = (c, r) -> (c .= r ./ jac; nothing)
    function newton(x0, pending)
        x, work = copy(x0), JC.NewtonWork(JC.CPU(), 2)
        reads[] = 0
        converged = JC.newtonsolve!(x, zeros(2), zeros(2), zeros(2), zeros(2), counted(res), counted(res), _ -> nothing,
            solve, [1e-12, 1e-12], 15, [false, false], true, work; pending)
        return (x, converged, copy(work.corrections), copy(work.factorizations)), reads[]
    end
    function deferred(complete)
        held = (zeros(2), zeros(2))
        return (base! = (r, y) -> res(held[1], r, y), trial! = (r, y) -> res(held[2], r, y),
            fetch! = (norms, trialnorms) -> (reads[] += 1; norms .= held[1]; trialnorms .= held[2]; complete))
    end
    for x0 in ([0.0, 0.3], [0.1, 0.2])
        general, reads0 = newton(x0, nothing)
        @test general[2]
        early, reads1 = newton(x0, deferred(true))
        @test early == general && reads1 == reads0 - 1
        @test first(newton(x0, deferred(false))) == general
    end
    root = first(first(newton([0.0, 0.3], nothing)))
    @test first(newton(root, deferred(true))) == first(newton(root, nothing))
end

@testset "a rejected correction is retried from its base point" begin
    # the Newton engine of the step on a scalar junction residual
    # `x + 10 sin(x) - 1` with a kept Jacobian of 1 from a phase of
    # pi/2: the first correction, to 1, is rejected, and the retry
    # must build the fresh Jacobian 11 and the correction at the base
    # point 0, not at the rejected trial, so that one retry converges
    jac = Ref(1.0)
    base = Ref(0.0)
    res(norms, r, y) = (r[1] = y[1] + 10sin(y[1]) - 1; norms[1] = abs(r[1]); nothing)
    refresh = mask -> (jac[] = 1 + 10cos(base[]); nothing)
    x = [0.0]
    baseres = (norms, r, y) -> (base[] = y[1]; res(norms, r, y))
    solve = (c, r) -> (c[1] = r[1]/jac[]; nothing)
    work = JC.NewtonWork(JC.CPU(), 1)
    converged = JC.newtonsolve!(x, [0.0], [0.0], [0.0], [0.0], baseres, res, refresh, solve,
        [1e-12], 15, [false], true, work)
    @test converged && work.fresh[1] && work.retries[1] == 1 && work.factorizations[1] == 1
    @test x[1] + 10sin(x[1]) ≈ 1 atol=1e-12
    @test work.corrections[1] <= 6
    # a column marked stale is refreshed at its predictor, 0.8, whose
    # Jacobian 7.97 is far from the root's 11; that refresh leaves the
    # step its own, which its drifting corrections then take
    x = [0.8]
    work = JC.NewtonWork(JC.CPU(), 1)
    converged = JC.newtonsolve!(x, [0.0], [0.0], [0.0], [0.0], baseres, res, refresh, solve,
        [1e-12], 15, [true], true, work)
    @test converged && work.factorizations[1] == 2
    @test x[1] + 10sin(x[1]) ≈ 1 atol=1e-12
    # marked at 1.25, the predictor's first correction is rejected: a retry
    # there would refactorize the same matrix, so the column halves and
    # keeps its second refresh for the point the corrections reach
    x = [1.25]
    work = JC.NewtonWork(JC.CPU(), 1)
    converged = JC.newtonsolve!(x, [0.0], [0.0], [0.0], [0.0], baseres, res, refresh, solve,
        [1e-12], 15, [true], true, work)
    @test converged && work.factorizations[1] == 2
    @test x[1] + 10sin(x[1]) ≈ 1 atol=1e-12
    # the stepping rule reaches the same discrete solution whatever
    # the path of its factorizations
    circuit = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-15)),
        ("Lj1", "1", "0", JosephsonJunction(1e-10)), ("L1", "1", "0", Inductor(1e-9))])
    prob = transientproblem(circuit; sources = [TransientSource(1, t -> 2e-6*sinpi(2*5e9*t))])
    sol = transientsolve(prob, (0.0, 1e-9); dt = 2e-12)
    tight = transientsolve(prob, (0.0, 1e-9); dt = 2e-12, rtol = 1e-12, atol = 1e-13, iterations = 40)
    @test sol.finalflux ≈ tight.finalflux rtol=1e-6
    @test sol.voltage ≈ tight.voltage rtol=1e-6 atol=1e-12
end

@testset "the tangent and the adjoint" begin
    rng = Random.default_rng()
    circuit = Circuit(vcat(rc, Any[("Lj1", "1", "0", JosephsonJunction(1e-9))]))
    drive(t) = 0.12e-6*sinpi(2*3e9*t) + 0.01e-6*sinpi(2*1.3e9*t)
    perturb(t) = 0.02e-6*sinpi(2*1.7e9*t)
    prob = transientproblem(circuit; sources = [TransientSource(1, drive)])
    sol = transientsolve(prob, (0.0, 1e-9); dt = 2e-12, record = :phases, rtol = 1e-12)
    currents = reshape(perturb.(sol.times), 1, :)
    tangent = transienttangent(sol, currents)
    weights = randn(rng, 1, length(sol.times))
    for quantity in (:voltage, :incident, :outgoing)
        adj = transientadjoint(sol, weights; quantity)
        @test sum(weights .* getproperty(tangent, quantity)) ≈ sum(adj.currents .* currents) rtol=1e-10 atol=1e-15
    end
    eps = 1e-3
    plus = transientsolve(transientproblem(circuit; sources = [TransientSource(1, t -> drive(t) + eps*perturb(t))]),
        (0.0, 1e-9); dt = 2e-12, rtol = 1e-12)
    minus = transientsolve(transientproblem(circuit; sources = [TransientSource(1, t -> drive(t) - eps*perturb(t))]),
        (0.0, 1e-9); dt = 2e-12, rtol = 1e-12)
    @test tangent.voltage ≈ (plus.voltage - minus.voltage)/(2eps) rtol=2e-6
    # the initial state enters too; the RC junction node has a
    # capacitance so any initial state is consistent
    dx0, dv0 = [0.1], [0.05]
    initial = transienttangent(sol, zero(currents); initialstate = (dx0, dv0))
    adj = transientadjoint(sol, weights; quantity = :voltage)
    # the sums cancel by an amount the draw of the weights decides;
    # the tolerance is measured from their terms
    cancellation = sum(abs, weights .* initial.voltage) + abs(adj.initialflux[1]*dx0[1]) + abs(adj.initialrate[1]*dv0[1])
    @test sum(weights .* initial.voltage) ≈ dot(adj.initialflux, dx0) + dot(adj.initialrate, dv0) rtol=1e-10 atol=1e-10*cancellation
    # the factorizations go through the package's machinery: QR, which has
    # no in place refactorization nor an in place solve, agrees with KLU on
    # a junction in series with another on a node without capacitance,
    # whose stiffness refreshes the step's factorization, in the solve,
    # the tangent and the adjoint
    series = Circuit(Any[("p1", "1", "0", Port(1)), ("c1", "1", "2", Capacitor(100e-15)),
        ("jj", "2", "3", JosephsonJunction(1e-9)), ("lj", "3", "0", JosephsonJunction(2e-9)),
        ("c2", "2", "0", Capacitor(1e-12))])
    qprob = transientproblem(series; sources = [TransientSource(1,
        t -> 2e-6*sinpi(2*3e9*t)*(t <= 0 ? 0.0 : t >= 0.3e-9 ? 1.0 : sinpi(t/0.6e-9)^2))])
    klu = transientsolve(qprob, (0.0, 0.5e-9); dt = 2e-12, record = :phases)
    qr = transientsolve(qprob, (0.0, 0.5e-9); dt = 2e-12, record = :phases, factorization = JosephsonCircuits.QRFactorization())
    @test qr.stats.factorizations > 100
    @test qr.voltage ≈ klu.voltage rtol=1e-8
    currents = reshape([1e-8*sinpi(2*1.1e9*t) for t in klu.times], 1, :)
    weights = reshape([cospi(2*1.7e9*t) for t in klu.times], 1, :)
    @test transienttangent(qr, currents; factorization = JosephsonCircuits.QRFactorization()).outgoing ≈
        transienttangent(klu, currents).outgoing rtol=1e-8
    @test transientadjoint(qr, weights; factorization = JosephsonCircuits.QRFactorization()).currents ≈
        transientadjoint(klu, weights).currents rtol=1e-8
    # a transformer feeding a line, solved on the dense LU with
    # checkpoints: the replay steps on the LU, as the solve did, and
    # retraces it, so the responses are those of the phases the same solve
    # records; a response steps on the solve's factorization by default
    # and on KLU where asked
    xline = Circuit(Any[(:lp, 1, 0, Inductor(1e-9)), (:ls, 2, 0, Inductor(1e-9)),
        (:k, :lp, :ls, MutualInductor(1.0)), (:cp, 1, 0, Capacitor(1e-12)), (:cs, 2, 0, Capacitor(9e-12)),
        (:p, 3, 0, Port(1; Z0 = 50.0)), (:line, 2, 3, TransmissionLine(60.0, 3.41e-12; vp = 1.0)),
        (:c3, 3, 0, Capacitor(0.02e-12))])
    xprob = transientproblem(xline; sources = [TransientSource(1, t -> 2e-8*sin(2pi*t/9e-12))])
    xsolve(record) = transientsolve(xprob, (0.0, 6e-12); dt = 1e-12, record, checkpointevery = 2,
        factorization = JosephsonCircuits.LUFactorization(), rtol = 1e-11, atol = 1e-14)
    xkept, xphases = xsolve(:checkpoints), xsolve(:phases)
    xweights = zeros(1, length(xkept.times))
    xweights[1, end] = 1.0
    @test transienttangent(xkept, xweights).outgoing ≈ transienttangent(xphases, xweights).outgoing rtol=1e-12
    @test transientadjoint(xkept, xweights).currents ≈ transientadjoint(xphases, xweights).currents rtol=1e-12
    @test xphases.stats.factorization == JosephsonCircuits.LUFactorization()
    @test transienttangent(xphases, xweights).outgoing ==
        transienttangent(xphases, xweights; factorization = JosephsonCircuits.LUFactorization()).outgoing
    @test transientadjoint(xkept, xweights; factorization = JosephsonCircuits.KLUFactorization()).currents ≈
        transientadjoint(xphases, xweights).currents rtol=1e-12
end

@testset "the sensitivity to the component values" begin
    rng = Random.default_rng()
    # one component of each kind the linearized solve differentiates:
    # a series capacitor, a junction, a capacitor and a resistor to
    # ground, and an inductor to a second port
    netlist = Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(100e-15)),
        ("Lj1", "2", "0", JosephsonJunction(1e-9)), ("C2", "2", "0", Capacitor(500e-15)), ("R2", "2", "0", Resistor(2000.0)),
        ("L1", "2", "3", Inductor(2e-9)), ("C3", "3", "0", Capacitor(300e-15)), ("P2", "3", "0", Port(2; Z0 = 50.0))]
    circuit = Circuit(netlist)
    names = ["C1", "Lj1", "C2", "R2", "L1"]
    drive(t) = 0.15e-6*sinpi(2*3e9*t) + 0.01e-6*sinpi(2*1.3e9*t)
    sources = [TransientSource(1, drive)]
    prob = transientproblem(circuit; sources)
    scaled(name, r) = transientproblem(Circuit(scaledentries(netlist, name, r)); sources)
    tspan, dt = (0.0, 1e-9), 2e-12
    tol = (; rtol = 1e-12, atol = 1e-13)
    weights = randn(rng, 2, 501)
    sol = transientsolve(prob, tspan; dt, record = :states, tol...)
    sens = transientsensitivity(sol, names)
    @test size(sens.outgoing) == (2, length(sol.times), length(names))
    # against a central difference of the solve in each value
    eps = 1e-4
    for (c, name) in enumerate(names)
        plus = transientsolve(scaled(name, 1 + eps), tspan; dt, tol...)
        minus = transientsolve(scaled(name, 1 - eps), tspan; dt, tol...)
        fd = (plus.outgoing .- minus.outgoing) ./ (2eps)
        @test sens.outgoing[:, :, c] ≈ fd rtol=1e-5 atol=1e-7*maximum(abs, fd)
    end
    # the adjoint's derivative of an objective is the weighted tangent
    adj = transientadjoint(sol, weights; components = names)
    @test adj.sensitivity ≈ [sum(weights .* sens.outgoing[:, :, c]) for c in eachindex(names)] rtol=1e-9
    # the junction alone reads the phases
    phases = transientsolve(prob, tspan; dt, record = :phases, tol...)
    @test transientsensitivity(phases, ["Lj1"]).outgoing ≈ sens.outgoing[:, :, 2] rtol=1e-9
    @test_throws ArgumentError transientsensitivity(phases, ["C1"])
    # the rule from its checkpoints, replaying the states
    cps = transientsolve(prob, tspan; dt, record = :checkpoints, tol...)
    full = transientsolve(prob, tspan; dt, record = :states, tol...)
    @test flatapprox(transientsensitivity(cps, names).outgoing,
        transientsensitivity(full, names).outgoing; rtol = 1e-7)
    @test transientadjoint(cps, weights; components = names).sensitivity ≈
        transientadjoint(full, weights; components = names).sensitivity rtol=1e-7
    # a batch, every condition on one pass
    batch = transientsolve([prob, transientproblem(prob; sources = [TransientSource(1, t -> drive(t)/2)])], tspan;
        dt, record = :states, tol...)
    sb = transientsensitivity(batch, names)
    ab = transientadjoint(batch, weights; components = names)
    for j in 1:2
        @test flatapprox(sb.outgoing[:, :, :, j],
            transientsensitivity(batch[j], names).outgoing; rtol = 1e-10)
        @test ab.sensitivity[:, j] ≈ transientadjoint(batch[j], weights; components = names).sensitivity rtol=1e-9
    end
    @test_throws ArgumentError transientsensitivity(full, ["nothere"])
    @test_throws ArgumentError transientsensitivity(full, ["P1"])

    # a port's own termination moves the port's reference impedance
    # and conductance with it, which the port waves read directly
    let name = "p1/termination",
            portcircuit = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:c1, 1, 0, Capacitor(1e-12))])
        psources = [TransientSource(1, t -> 1e-6*sinpi(2e9*t))]
        pprob = transientproblem(portcircuit; sources = psources)
        scaledport(r) = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = r*50.0)), (:c1, 1, 0, Capacitor(1e-12))]); sources = psources)
        psol = transientsolve(pprob, (0.0, 1e-9); dt = 2e-12, record = :states, tol...)
        ps = transientsensitivity(psol, [name])
        eps = 1e-5
        plus = transientsolve(scaledport(1 + eps), (0.0, 1e-9); dt = 2e-12, tol...)
        minus = transientsolve(scaledport(1 - eps), (0.0, 1e-9); dt = 2e-12, tol...)
        for q in (:voltage, :incident, :outgoing)
            fd = (getproperty(plus, q) .- getproperty(minus, q)) ./ (2eps)
            @test getproperty(ps, q)[:, :, 1] ≈ fd rtol=1e-5 atol=1e-7*maximum(abs, fd)
        end
        pweights = randn(rng, 1, length(psol.times))
        for q in (:voltage, :incident, :outgoing)
            padj = transientadjoint(psol, pweights; quantity = q, components = [name])
            @test padj.sensitivity ≈ [sum(pweights .* getproperty(ps, q)[:, :, 1])] rtol=1e-9
        end
    end
    # two ports declared out of numerical order with different
    # impedances, each with its own branch and drive: the environments
    # and the traces are listed by port number, and each termination's
    # derivative lands on its own port's row
    twoport(z1, z2) = transientproblem(Circuit(Any[(:p2, 1, 0, Port(2; Z0 = z2)), (:c2, 1, 0, Capacitor(1e-12)),
        (:p1, 2, 0, Port(1; Z0 = z1)), (:c1, 2, 0, Capacitor(2e-12))]);
        sources = [TransientSource(1, t -> 1e-6*sinpi(2e9*t)), TransientSource(2, t -> 0.5e-6*cospi(3e9*t))])
    tp = twoport(50.0, 75.0)
    @test tp.portimpedances == [50.0, 75.0]
    tnames = ["p2/termination", "p1/termination"]
    @test JC.componentperturbation(tp, tnames, JC.CPU(); forcing = true).ports == [2, 1]
    tsol = transientsolve(tp, (0.0, 1e-9); dt = 2e-12, record = :states, tol...)
    ts = transientsensitivity(tsol, tnames)
    eps = 1e-5
    for (c, scaled) in enumerate((r -> twoport(50.0, r*75.0), r -> twoport(r*50.0, 75.0)))
        plus = transientsolve(scaled(1 + eps), (0.0, 1e-9); dt = 2e-12, tol...)
        minus = transientsolve(scaled(1 - eps), (0.0, 1e-9); dt = 2e-12, tol...)
        for q in (:voltage, :incident, :outgoing)
            fd = (getproperty(plus, q) .- getproperty(minus, q)) ./ (2eps)
            @test getproperty(ts, q)[:, :, c] ≈ fd rtol=1e-5 atol=1e-7*maximum(abs, fd)
        end
    end
    # an adjoint holds the entries of the components' derivatives and
    # never the stacked derivatives, whose rows are the state times the
    # components
    adjcp = JC.componentperturbation(tp, tnames, JC.CPU(); forcing = false)
    @test isnothing(adjcp.forcing)
    @test adjcp.entries.G.count <= 4*length(tnames) && adjcp.entries.C.count == 0
    @test size(JC.componentperturbation(tp, tnames, JC.CPU(); forcing = true).forcing.dG) == (2*length(tp), length(tp))
    # a junction's entries are read from its column of the incidence, so
    # an adjoint's perturbation of every junction of a chain allocates in
    # proportion to the chain: linear growth allocates four times as much
    # at four times the junctions, quadratic sixteen
    function perturbationbytes(m)
        chain = transientproblem(Circuit(vcat(Any[("P1", "1", "0", Port(1; Z0 = 50.0))],
            Any[("J$(i)", "$(i)", "$(i + 1)", JosephsonJunction(100e-12)) for i in 1:m],
            Any[("C$(i)", "$(i)", "0", Capacitor(30e-15)) for i in 1:m])))
        junctions = ["J$(i)" for i in 1:m]
        run() = JC.componentperturbation(chain, junctions, JC.CPU(); forcing = false)
        run()
        return @allocated run()
    end
    @test perturbationbytes(512) < 6*perturbationbytes(128)

    # a junction on a node without capacitor or resistor to ground, whose
    # endpoint the rule carries along the constraint: the perturbation
    # follows it there too
    L = 1e-9
    floating(r) = Circuit(Any[("p", "1", "0", Port(1; termination = nothing)),
        ("jj", "1", "0", JosephsonJunction(r[1]*L)), ("l", "1", "2", Inductor(r[2]*2e-9)),
        ("c", "2", "0", Capacitor(r[3]*300e-15)), ("r", "2", "0", Resistor(r[4]*200.0)), ("p2", "2", "0", Port(2))])
    w = 2pi*1e9
    fsources = [TransientSource(1, t -> JC.phi0/L*0.2*(1 - cos(w*t)))]
    fprob = transientproblem(floating(ones(4)); sources = fsources)
    @test !isempty(fprob.algebraic)
    fnames = ["jj", "l", "c", "r"]
    fsol = transientsolve(fprob, (0.0, 1e-9); dt = 1e-9/80, record = :states, tol...)
    fsens = transientsensitivity(fsol, fnames)
    eps = 1e-5
    for (c, name) in enumerate(fnames)
        rp, rm = ones(4), ones(4)
        rp[c] += eps; rm[c] -= eps
        plus = transientsolve(transientproblem(floating(rp); sources = fsources), (0.0, 1e-9); dt = 1e-9/80, tol...)
        minus = transientsolve(transientproblem(floating(rm); sources = fsources), (0.0, 1e-9); dt = 1e-9/80, tol...)
        fd = (plus.voltage .- minus.voltage) ./ (2eps)
        @test fsens.voltage[:, :, c] ≈ fd rtol=1e-5 atol=1e-7*maximum(abs, fd)
    end
    fweights = randn(rng, 2, length(fsol.times))
    fadj = transientadjoint(fsol, fweights; quantity = :voltage, components = fnames)
    @test fadj.sensitivity ≈ [sum(fweights .* fsens.voltage[:, :, c]) for c in eachindex(fnames)] rtol=1e-9
    fcps = transientsolve(fprob, (0.0, 1e-9); dt = 1e-9/80, record = :checkpoints, tol...)
    @test flatapprox(transientsensitivity(fcps, fnames).voltage, fsens.voltage; rtol = 1e-7)
    @test transientadjoint(fcps, fweights; quantity = :voltage, components = fnames).sensitivity ≈ fadj.sensitivity rtol=1e-7
    # the junction alone, from the phases, through the projection
    fph = transientsolve(fprob, (0.0, 1e-9); dt = 1e-9/80, record = :phases, tol...)
    @test transientsensitivity(fph, ["jj"]).voltage ≈ fsens.voltage[:, :, 1] rtol=1e-10
end

@testset "many tones, and their demodulation" begin
    # a linear RC has an analytic transfer function per tone; the
    # transient carries all the tones in one state
    frequencies = [1e9, 2.3e9, 3.7e9, 4.2e9, 5.1e9]
    amplitudes = [1.0, 0.08, 0.06, 0.04, 0.02]*1e-6
    current(t) = sum(a*cospi(2f*t) for (a, f) in zip(amplitudes, frequencies))
    prob = transientproblem(Circuit(rc); sources = [TransientSource(1, current)])
    sol = transientsolve(prob, (0.0, 12e-9); dt = 1e-12)
    # a Hann window after the start's transient, whose leakage from the
    # other tones is below the rule's error
    hann = t -> 2e-9 <= t <= 12e-9 ? sinpi((t - 2e-9)/10e-9)^2 : 0.0
    for (f, a) in zip(frequencies, amplitudes)
        measured = transientdemodulate(sol, 1, 2pi*f; quantity = :voltage, window = hann)
        @test measured ≈ 50a/(1 + 2pi*im*f*50e-12) rtol=1e-6
    end
    @test length(prob) == 1
end

@testset "the rule: fourth order, the responses, the reuse" begin
    # the driven RC against a fine reference: the error falls sixteen
    # fold per halving
    smooth(t) = 1e-6*sinpi(t/1e-9)^2*sinpi(2*4e9*t)
    prob = transientproblem(Circuit(rc); sources = [TransientSource(1, smooth)])
    ref = transientsolve(prob, (0.0, 1e-9); dt = 1e-9/8192)
    errors = [maximum(abs.(transientsolve(prob, (0.0, 1e-9); dt = 1e-9/n).voltage[1, :] .-
        ref.voltage[1, 1:8192÷n:end])) for n in (64, 128)]
    @test 14 < errors[1]/errors[2] < 18
    # the lossless LC at twenty samples per period keeps its energy, the
    # rule's stability function being the (2, 2) Pade approximant of the
    # exponential
    L, C, V = 1e-9, 1e-12, 1e-6
    lc = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)),
        ("c", "1", "0", Capacitor(C)), ("l", "1", "0", Inductor(L))]))
    period = 2pi*sqrt(L*C)
    sol = transientsolve(lc, (0.0, 3period); dt = period/20, rtol = 1e-13,
        initialstate = transientstate(lc; voltage = [V]), record = :states)
    v = sol.rate[1, :] .* JC.phi0
    energy = C .* v .^ 2 ./ 2 .+ (sol.flux[1, :] .* JC.phi0) .^ 2 ./ (2L)
    @test maximum(abs.(energy ./ energy[1] .- 1)) < 1e-12
    @test maximum(abs.(v .- V .* cos.(sol.times ./ sqrt(L*C)))) < 3e-4V
    @test sol.stats.factorizations == 1
    # the coupled tanks through their auxiliary rows
    coupled = transientproblem(Circuit(Any[("C1", "1", "0", Capacitor(C)), ("C2", "2", "0", Capacitor(C)),
        ("L1", "1", "0", Inductor(L)), ("L2", "2", "0", Inductor(L)), ("K1", "L1", "L2", MutualInductor(0.3))]))
    s2 = transientsolve(coupled, (0.0, 2period); dt = period/40,
        initialstate = transientstate(coupled; voltage = [V, 0]), record = :states)
    wp, wm = 1/sqrt(L*C*1.3), 1/sqrt(L*C*0.7)
    @test maximum(abs.(s2.rate[1, :] .* JC.phi0 .- V/2 .* (cos.(wp .* s2.times) .+ cos.(wm .* s2.times)))) < 2e-5V
    # the pumped junction against harmonic balance at twenty samples per
    # period; one complex factorization serves the whole solve
    circuit = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(100e-15)),
        ("Lj1", "2", "0", JosephsonJunction(1e-9)), ("C2", "2", "0", Capacitor(1e-12))])
    fp, ip = 4.75e9, 0.00565e-6
    ramp(t) = t <= 0 ? 0.0 : t >= 2e-9 ? 1.0 : (1 - cospi(t/2e-9))/2
    pump(t) = 2ip*ramp(t)*cospi(2fp*t)
    pa = transientproblem(circuit; sources = [TransientSource(1, pump)])
    hb = hbnlsolve((2pi*fp,), (10,), [(mode = (1,), port = 1, current = ip)], circuit,
        Dict{Symbol,Float64}(); keyedarrays = false)
    expected = 2im*2pi*fp*JC.phi0*hb.nodeflux[1]
    window(t) = 200e-9 <= t <= 300e-9 ? sinpi((t - 200e-9)/100e-9)^2 : 0.0
    pumped = transientsolve(pa, (0.0, 300e-9); dt = 10e-12)
    @test transientdemodulate(pumped, 1, 2pi*fp; quantity = :voltage, window) ≈ expected rtol=2e-2
    @test pumped.stats.factorizations == 1
    # a coupled inductor with another inductor across it: the junction's
    # tank drives the second port through the coupling, in time as in
    # harmonic balance, which the coupling moves by a few percent at the
    # first port and by everything at the second
    shared = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(100e-15)),
        ("Lj1", "2", "0", JosephsonJunction(1e-9)), ("C2", "2", "0", Capacitor(1e-12)),
        ("La", "2", "0", Inductor(4e-9)), ("Lr", "2", "0", Inductor(6e-9)),
        ("Lb", "3", "0", Inductor(3e-9)), ("K1", "La", "Lb", MutualInductor(0.5)),
        ("P2", "3", "0", Port(2; Z0 = 50.0))])
    fs, is = 6.2e9, 0.02e-6
    hbs = hbnlsolve((2pi*fs,), (10,), [(mode = (1,), port = 1, current = is)], shared;
        keyedarrays = false)
    late(t) = 20e-9 <= t <= 40e-9 ? sinpi((t - 20e-9)/20e-9)^2 : 0.0
    ts = transientsolve(transientproblem(shared;
        sources = [TransientSource(1, t -> 2is*ramp(t)*cospi(2fs*t))]), (0.0, 40e-9);
        dt = 10e-12)
    for (port, node) in ((1, 1), (2, 3))
        @test transientdemodulate(ts, port, 2pi*fs; quantity = :voltage, window = late) ≈
            2im*2pi*fs*JC.phi0*hbs.nodeflux[(node - 1)*hbs.Nmodes + 1] rtol = 2e-3
    end
    # the tangent against finite differences and the adjoint against the
    # tangent, on the full stage equations with their two stiffnesses
    loaded = Circuit(Any[("p1", "1", "0", Port(1)), ("p2", "2", "1", Port(2; Z0 = 75.0)),
        ("c1", "1", "0", Capacitor(1e-12)), ("c2", "2", "0", Capacitor(1e-12)),
        ("jj", "2", "1", JosephsonJunction(1e-9)), ("l", "2", "0", Inductor(2e-9))])
    drive(t) = t <= 0 ? 0.0 : 0.3e-6*sinpi(2*3e9*t)
    probe(t, p) = 1e-8*sinpi(2*1.1e9*t + p)
    lp = transientproblem(loaded; sources = [TransientSource(1, drive), TransientSource(2, 2e-8)])
    dt, T = 4e-12, 0.5e-9
    rec = transientsolve(lp, (0.0, T); dt, record = :phases, rtol = 1e-12)
    @test size(rec.phases) == (1, 2, length(rec.times))
    currents = [probe(t, p) for p in 1:2, t in rec.times]
    tg = transienttangent(rec, currents)
    eps = 1e-4
    plus = transientproblem(loaded; sources = [TransientSource(1, t -> drive(t) + eps*probe(t, 1)),
        TransientSource(2, t -> 2e-8 + eps*probe(t, 2))])
    minus = transientproblem(loaded; sources = [TransientSource(1, t -> drive(t) - eps*probe(t, 1)),
        TransientSource(2, t -> 2e-8 - eps*probe(t, 2))])
    sp = transientsolve(plus, (0.0, T); dt, rtol = 1e-12)
    sm = transientsolve(minus, (0.0, T); dt, rtol = 1e-12)
    @test tg.outgoing ≈ (sp.outgoing .- sm.outgoing) ./ (2eps) rtol=1e-6
    weights = [cospi(2*1.7e9*t + p) for p in 1:2, t in rec.times]
    ad = transientadjoint(rec, weights)
    @test sum(weights .* tg.outgoing) ≈ sum(ad.currents .* currents) rtol=1e-10
    dx0, dv0 = [0.3, -0.2], [1e9, 2e9]
    tg0 = transienttangent(rec, zeros(2, length(rec.times)); initialstate = (dx0, dv0))
    @test sum(weights .* tg0.outgoing) ≈ dot(ad.initialflux, dx0) + dot(ad.initialrate, dv0) rtol=1e-9
    # the tangent takes each stage at its own stiffness: a junction on a
    # node without capacitance, pulsed hard at a coarse step, whose solve
    # refreshes at nearly every step, and its tangent matches the solve's
    # differences
    pulsed = Circuit(Any[(:p, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(1e-12)), (:l, 1, 2, Inductor(0.5e-9)),
        (:lj, 2, 0, JosephsonJunction(1e-9))])
    hard(e) = [TransientSource(1, t -> 4e-6*sinpi(8e9*t)*(t <= 0 || t >= 1e-9 ? 0.0 : sinpi(t/1e-9)^2) + e*1e-9*sinpi(t/2e-9)^2)]
    hs = transientsolve(transientproblem(pulsed; sources = hard(0.0)), (0.0, 2e-9); dt = 2e-12, record = :phases)
    @test hs.stats.factorizations > hs.stats.steps/2
    htg = transienttangent(hs, reshape(1e-9 .* sinpi.(hs.times ./ 2e-9) .^ 2, 1, :))
    hfd = (transientsolve(transientproblem(pulsed; sources = hard(1e-3)), (0.0, 2e-9); dt = 2e-12, rtol = 1e-12, iterations = 60).voltage .-
        transientsolve(transientproblem(pulsed; sources = hard(-1e-3)), (0.0, 2e-9); dt = 2e-12, rtol = 1e-12, iterations = 60).voltage) ./ 2e-3
    @test htg.voltage ≈ hfd rtol=1e-5
    # a sink receives every column of the currents once it is final,
    # and the adjoint then stores none
    received = zeros(size(ad.currents))
    seen = Int[]
    streamed = transientadjoint(rec, weights; sink = (k, values) -> (push!(seen, k); received[:, k] .= values[:, 1]; nothing))
    @test isnothing(streamed.currents)
    @test seen == collect(length(rec.times):-1:1)
    @test received ≈ ad.currents rtol=1e-12
    @test streamed.initialflux ≈ ad.initialflux
    # the responses need the stage phases, and the reuse carries the
    # complex factorization across the solve and the responses
    bare = transientsolve(lp, (0.0, T); dt)
    @test_throws ArgumentError transienttangent(bare, currents)
    @test_throws ArgumentError transientadjoint(bare, weights)
    reuse = TransientReuse()
    r1 = transientsolve(lp, (0.0, T); dt, record = :phases, rtol = 1e-12, reuse)
    @test reuse.system.method isa LobattoIIIA
    @test transienttangent(r1, currents; reuse).outgoing ≈ tg.outgoing rtol=1e-10
end

@testset "the algebraic directions of the steps" begin
    # a junction alone across an unterminated port: the flux is the
    # constraint's own solution, which every stage holds to the Newton
    # tolerance, and the voltage its derivative, which the stages'
    # collocation polynomial gives at the rule's stage order, three
    L, w, a = 1e-9, 2pi*1e9, 0.2
    jj = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)),
        ("jj", "1", "0", JosephsonJunction(L))]); sources = [TransientSource(1, t -> JC.phi0/L*a*(1 - cos(w*t)))])
    @test jj.inertialess == [[1]] && jj.algebraic == [[1]]
    errors = map((20, 40, 80)) do n
        s = transientsolve(jj, (0.0, 1e-9); dt = 1e-9/n, record = :states, rtol = 1e-12, atol = 1e-13)
        phase = asin.(a .* (1 .- cos.(w .* s.times)))
        voltage = JC.phi0 .* (a*w .* sin.(w .* s.times)) ./ sqrt.(1 .- (a .* (1 .- cos.(w .* s.times))) .^ 2)
        (maximum(abs.(s.flux[1, :] .- phase)), maximum(abs.(s.voltage[1, :] .- voltage))/(JC.phi0*w))
    end
    @test all(e -> e[1] < 1e-10, errors)
    @test 7 < errors[1][2]/errors[2][2] < 9 && 7 < errors[2][2]/errors[3][2] < 9
    # The classification reads the rate system of the equations, not a
    # graph of the ports. An open block on the junction's node adds no
    # conductance: the node stays algebraic and the solution and its
    # order are unchanged (a port taken for a resistor lost the
    # constraint and left a 0.42 error at every step). A short block
    # grounds the node: no direction, and no voltage. A through to a
    # second node with an inductor joins the two into one algebraic
    # direction, the junction and the inductor in parallel; and a
    # rational inductor block on the bare junction's node equals the
    # explicit inductor there.
    jjo = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)), ("jj", "1", "0", JosephsonJunction(L)),
        ("open", "1", ScatteringParameters(ones(1, 1)))]); sources = [TransientSource(1, t -> JC.phi0/L*a*(1 - cos(w*t)))])
    @test jjo.algebraic == [[1]] && jjo.inertialess == [[1], [2]]
    @test size(jjo.constraints) == (1, 2) && abs(jjo.constraints[1, 1]) > 0.1 && abs(jjo.constraints[1, 2]) > 0.01
    oerrors = map((20, 40, 80)) do n
        s = transientsolve(jjo, (0.0, 1e-9); dt = 1e-9/n, record = :states, rtol = 1e-12, atol = 1e-13)
        voltage = JC.phi0 .* (a*w .* sin.(w .* s.times)) ./ sqrt.(1 .- (a .* (1 .- cos.(w .* s.times))) .^ 2)
        maximum(abs.(s.voltage[1, :] .- voltage))/(JC.phi0*w)
    end
    @test collect(oerrors) ≈ collect(last.(errors)) rtol=1e-6
    jjs = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)), ("jj", "1", "0", JosephsonJunction(L)),
        ("short", "1", ScatteringParameters(-ones(1, 1)))]); sources = [TransientSource(1, t -> JC.phi0/L*a*(1 - cos(w*t)))])
    @test isempty(jjs.algebraic) && jjs.inertialess == [[1], [2]]
    ss = transientsolve(jjs, (0.0, 1e-9); dt = 1e-9/40, rtol = 1e-12, atol = 1e-13)
    @test maximum(abs, ss.voltage) < 1e-20
    jjt = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)), ("jj", "1", "0", JosephsonJunction(L)),
        ("through", "1", "2", ScatteringParameters([0.0 1.0; 1.0 0.0])), ("l", "2", "0", Inductor(L))]);
        sources = [TransientSource(1, t -> JC.phi0/L*a*(1 - cos(w*t)))])
    jjp = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)), ("jj", "1", "0", JosephsonJunction(L)),
        ("l", "1", "0", Inductor(L))]); sources = [TransientSource(1, t -> JC.phi0/L*a*(1 - cos(w*t)))])
    @test jjt.algebraic == [[1, 2]] && jjp.algebraic == [[1]]
    st = transientsolve(jjt, (0.0, 1e-9); dt = 1e-9/40, record = :states, rtol = 1e-12, atol = 1e-13)
    sp = transientsolve(jjp, (0.0, 1e-9); dt = 1e-9/40, record = :states, rtol = 1e-12, atol = 1e-13)
    @test st.voltage ≈ sp.voltage rtol=1e-8
    @test st.flux[1, :] ≈ sp.flux[1, :] rtol=1e-8
    @test st.flux[2, :] ≈ sp.flux[1, :] rtol=1e-8
    ra = 2*50.0/L
    rind = RationalScattering(fill(-ra, 1, 1), reshape([1.0, -1.0], 1, 2), reshape(-ra .* [1.0, -1.0], 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
    jjr = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)), ("jj", "1", "0", JosephsonJunction(L)),
        ("lb", "1", "2", rind), ("l2", "2", "0", Inductor(L))]); sources = [TransientSource(1, t -> JC.phi0/L*a*(1 - cos(w*t)))])
    jjp2 = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)), ("jj", "1", "0", JosephsonJunction(L)),
        ("l", "1", "0", Inductor(2L))]); sources = [TransientSource(1, t -> JC.phi0/L*a*(1 - cos(w*t)))])
    # the block's ports are open at infinite frequency, so both nodes
    # are algebraic, their constraints carrying the block's resting
    # waves; the block's states are stepped at the stages as the
    # inductor's current is, so the two agree to the rounding of the rates
    @test jjr.algebraic == [[1], [2]]
    rdiffs = map((20, 40, 80)) do n
        sr = transientsolve(jjr, (0.0, 1e-9); dt = 1e-9/n, record = :states, rtol = 1e-12, atol = 1e-13)
        sp2 = transientsolve(jjp2, (0.0, 1e-9); dt = 1e-9/n, record = :states, rtol = 1e-12, atol = 1e-13)
        maximum(abs, sr.voltage .- sp2.voltage)/maximum(abs, sp2.voltage)
    end
    @test all(<(1e-8), rdiffs)
    # a driven inductor without capacitance: a linear constraint, met by
    # one correction, and the voltage, the rate along the direction taken
    # from the cubic through the fluxes, at third order
    ind = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)), ("l", "1", "0", Inductor(L))]);
        sources = [TransientSource(1, t -> 1e-6*(1 - cos(w*t)))])
    @test ind.algebraic == [[1]]
    verrors = map((20, 40)) do n
        s = transientsolve(ind, (0.0, 1e-9); dt = 1e-9/n, rtol = 1e-12, atol = 1e-13)
        maximum(abs.(s.voltage[1, :] .- L*1e-6*w .* sin.(w .* s.times)))/(L*1e-6*w)
    end
    @test 7 < verrors[1]/verrors[2] < 9
    # the index one unknowns of the endpoint are those of the last
    # stage: a terminated port on an inductor, whose node has no
    # capacitance, keeps fourth order in its voltage, and so does a
    # block's port current; the tangent and the adjoint follow the
    # stages
    indport = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:l, 1, 2, Inductor(1e-9)), (:c, 2, 0, Capacitor(1e-12)),
        (:jj, 2, 0, JosephsonJunction(1e-9))])
    blockport = Circuit(Any[(:p1, 1, 0, Port(1; Z0 = 50.0)), (:att, 1, 2, ScatteringParameters([0.0 0.5; 0.5 0.0]; zref = 50.0)),
        (:l, 2, 3, Inductor(1e-9)), (:c, 3, 0, Capacitor(1e-12)), (:jj, 3, 0, JosephsonJunction(1e-9))])
    pulse(t) = t <= 0 ? 0.0 : 1e-6*sinpi(t/1e-9)^2*sinpi(2*4e9*t)
    for (c, resistive, aux) in ((indport, [[1]], Int[]), (blockport, [[1], [2]], [4, 5]))
        p = transientproblem(c; sources = [TransientSource(1, pulse)])
        pr = JC.transientsystem(p, 1e-12, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization()).projection
        @test pr.readrows == resistive && pr.auxrows == aux && isempty(pr.directions)
        ref = transientsolve(p, (0.0, 1e-9); dt = 1e-9/4096, rtol = 1e-13, atol = 1e-15)
        errs = [maximum(abs.(transientsolve(p, (0.0, 1e-9); dt = 1e-9/n, rtol = 1e-13, atol = 1e-15).voltage[1, :] .-
            ref.voltage[1, 1:4096÷n:end])) for n in (64, 128)]
        @test 12 < errs[1]/errs[2] < 20
    end
    ip = transientproblem(indport; sources = [TransientSource(1, pulse)])
    irec = transientsolve(ip, (0.0, 0.5e-9); dt = 2e-12, record = :phases, rtol = 1e-12)
    iprobe(t) = 1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + 1)
    ieps = 1e-4
    icurrents = [iprobe(t) for _ in 1:1, t in irec.times]
    itg = transienttangent(irec, icurrents)
    ishift(s) = transientproblem(indport; sources = [TransientSource(1, t -> pulse(t) + s*ieps*iprobe(t))])
    isp = transientsolve(ishift(1), (0.0, 0.5e-9); dt = 2e-12, rtol = 1e-12)
    ism = transientsolve(ishift(-1), (0.0, 0.5e-9); dt = 2e-12, rtol = 1e-12)
    @test itg.voltage ≈ (isp.voltage .- ism.voltage) ./ (2ieps) rtol=1e-5
    iweights = [cospi(2*1.7e9*t) for _ in 1:1, t in irec.times]
    iad = transientadjoint(irec, iweights; quantity = :voltage)
    @test sum(iweights .* itg.voltage) ≈ sum(iad.currents .* icurrents) rtol=1e-9
    icps = transientsolve(ip, (0.0, 0.5e-9); dt = 2e-12, record = :checkpoints, checkpointevery = 16, rtol = 1e-12)
    @test transientadjoint(icps, iweights; quantity = :voltage).currents ≈ iad.currents rtol=1e-7
    # the coupled tanks and the lossless LC project nothing
    @test isnothing(JC.transientsystem(transientproblem(Circuit(Any[("C1", "1", "0", Capacitor(1e-12)), ("C2", "2", "0", Capacitor(1e-12)),
        ("L1", "1", "0", Inductor(L)), ("L2", "2", "0", Inductor(L)), ("K1", "L1", "L2", MutualInductor(0.3))])), 1e-12, LobattoIIIA(), JC.CPU(),
        JosephsonCircuits.KLUFactorization()).projection)
    # the tangent against finite differences and the adjoint against
    # the tangent through the projection, on the record, on the
    # checkpoints and on a batch: a junction from a driven capacitive
    # node to a node with only an inductor
    c = Circuit(Any[("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12)), ("jj", "1", "2", JosephsonJunction(1e-9)),
        ("l2", "2", "0", Inductor(2e-9)), ("p2", "2", "0", Port(2; termination = nothing))])
    drive(t) = t <= 0 ? 0.0 : 0.3e-6*sinpi(2*3e9*t)
    probe(t, k) = 1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k)
    lp = transientproblem(c; sources = [TransientSource(1, drive), TransientSource(2, t -> 0.0)])
    sys = JC.transientsystem(lp, 2e-12, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    @test sys.projection.directions == [[2]] && sys.projection.pj == [1]
    dt, T = 2e-12, 0.5e-9
    rec = transientsolve(lp, (0.0, T); dt, record = :phases, rtol = 1e-12)
    currents = [probe(t, k) for k in 1:2, t in rec.times]
    tg = transienttangent(rec, currents)
    eps = 1e-4
    shifted(s) = transientproblem(c; sources = [TransientSource(1, t -> drive(t) + s*eps*probe(t, 1)),
        TransientSource(2, t -> s*eps*probe(t, 2))])
    sp = transientsolve(shifted(1), (0.0, T); dt, rtol = 1e-12)
    sm = transientsolve(shifted(-1), (0.0, T); dt, rtol = 1e-12)
    @test tg.outgoing ≈ (sp.outgoing .- sm.outgoing) ./ (2eps) rtol=1e-5
    @test tg.voltage ≈ (sp.voltage .- sm.voltage) ./ (2eps) rtol=3e-5
    weights = [cospi(2*1.7e9*t + k) for k in 1:2, t in rec.times]
    ad = transientadjoint(rec, weights)
    @test sum(weights .* tg.outgoing) ≈ sum(ad.currents .* currents) rtol=1e-9
    # every direction converges against its own right hand side: a
    # direction sixteen orders weaker than its companion propagates as
    # it does alone
    dirs = zeros(2, length(rec.times), 2)
    dirs[1, :, 1] .= currents[1, :]
    dirs[2, :, 2] .= 1e-16 .* currents[2, :]
    both = transienttangent(rec, dirs)
    @test both.outgoing[:, :, 2] ≈ transienttangent(rec, dirs[:, :, 2]).outgoing rtol=1e-8
    # a current given at the grid and the stage times is read as it
    # is, and agrees with the stencil's reading of the smooth grid
    # current to the stencil's interpolation
    cs = JC.lobattocoefficients().c
    staged = [probe(t + (s == 1 ? 0.0 : cs[s - 1]*dt), k) for k in 1:2, s in 1:3, t in rec.times, _ in 1:1]
    @test transienttangent(rec, staged).outgoing ≈ tg.outgoing rtol=1e-5
    @test transienttangent(rec, staged).outgoing ≈ (sp.outgoing .- sm.outgoing) ./ (2eps) rtol=1e-5
    cps = transientsolve(lp, (0.0, T); dt, record = :checkpoints, checkpointevery = 16, rtol = 1e-12)
    @test transienttangent(cps, currents).outgoing ≈ tg.outgoing rtol=1e-7
    @test transientadjoint(cps, weights).currents ≈ ad.currents rtol=1e-7
    # a reuse keeps the stepper the checkpoints are replayed on, with
    # its factorizations, across the responses of one shape
    reuse = TransientReuse()
    tc1, ac1 = transienttangent(cps, currents; reuse), transientadjoint(cps, weights; reuse)
    kept = (only(reuse.tangent).replay, only(reuse.adjoint).replay)
    @test kept[1] isa JC.BatchStepper && kept[2] isa JC.BatchStepper
    tc2, ac2 = transienttangent(cps, currents; reuse), transientadjoint(cps, weights; reuse)
    @test only(reuse.tangent).replay === kept[1] && only(reuse.adjoint).replay === kept[2]
    @test tc2.outgoing == tc1.outgoing && ac2.currents == ac1.currents
    @test isnothing(JC.replaystepper!(only(reuse.tangent), JC.batchof(rec), reuse.system))
    half = transientproblem(lp; sources = [TransientSource(1, t -> drive(t)/2), TransientSource(2, t -> 0.0)])
    b = transientsolve([lp, half], (0.0, T); dt, record = :phases, rtol = 1e-12)
    @test b.voltage[:, :, 1] == rec.voltage
    tb = transienttangent(b, currents)
    @test tb.outgoing[:, :, 1] == tg.outgoing
    @test tb.outgoing[:, :, 2] ≈ transienttangent(b[2], currents).outgoing rtol=1e-9
    @test transientadjoint(b, weights).currents[:, :, 1] == ad.currents
end

# Many subnetworks without capacitance to ground: the classification and
# the projection hold them block by block of their couplings, the build
# and a step growing with the circuit rather than with its square or cube.
# A chain of floating capacitors, each driven through by the same current
# from the sources joining it to its neighbours, has a projected direction
# for every branch, and charges each capacitor to the integral of the
# current, `I0 (1 - cos wt)/(w C)`. The build and a short solve of the
# floating chain, of a junction chain with a lossy block at every node, a
# port current at every node, and of a junction chain without capacitance,
# a projected direction at every inner node, allocate in proportion to the
# chain.
@testset "many inertialess subnetworks" begin
    I0, w, C = 1e-6, 2pi*5e9, 1e-12
    function floatingchain(m)
        c = vcat([("C$(r)", "$(2r - 1)", "$(2r)", Capacitor(C)) for r in 1:m],
            [("I$(r)", r == 0 ? "0" : "$(2r)", r == m ? "0" : "$(2r + 1)", CurrentSource(0.0)) for r in 0:m])
        return Circuit(c), [TransientSource(Symbol("I$(r)"), t -> I0*sin(w*t)) for r in 0:m]
    end
    c, s = floatingchain(16)
    p = transientproblem(c; sources = s)
    @test length(p.algebraic) == 16
    sol = transientsolve(p, (0.0, 200e-12); dt = 1e-12, record = :states)
    charge = I0 .* (1 .- cos.(w .* sol.times)) ./ (w*C)
    # a node's state is its index among the circuit's node names less the ground's
    node = name -> findfirst(==(name), p.circuit.nodenames) - 1
    a, b = [node("$(2r - 1)") for r in 1:16], [node("$(2r)") for r in 1:16]
    voltage = JC.phi0 .* (sol.rate[a, :] .- sol.rate[b, :])
    @test maximum(abs.(voltage .- transpose(charge))) < 1e-6*maximum(charge)
    function blockchain(m)
        c = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
        for i in 1:m
            push!(c, ("J$(i)", "$(i)", "$(i + 1)", JosephsonJunction(100e-12)), ("C$(i)", "$(i)", "0", Capacitor(30e-15)),
                ("B$(i)", "$(i)", ScatteringParameters(fill(0.5, 1, 1); zref = 50.0)))
        end
        push!(c, ("Cend", "$(m + 1)", "0", Capacitor(30e-15)))
        return Circuit(c), [TransientSource(1, t -> 1e-7*sinpi(1e10*t))]
    end
    function bytes(make, m)
        c, s = make(m)
        run() = transientsolve(transientproblem(c; sources = s), (0.0, 2e-12); dt = 1e-12)
        run()
        return @allocated run()
    end
    for make in (floatingchain, blockchain)
        @test bytes(make, 512) < 3*bytes(make, 256)
    end
    function junctionchain(m)
        c = vcat(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("P2", "$(m + 1)", "0", Port(2; Z0 = 50.0))],
            [("J$(i)", "$(i)", "$(i + 1)", JosephsonJunction(100e-12)) for i in 1:m])
        return Circuit(c), [TransientSource(1, t -> 1e-7*sinpi(1e10*t))]
    end
    # growth beyond linear is small beside the linear part at these sizes,
    # so a fourfold step tells them apart: linear growth allocates four
    # times as much, quadratic sixteen
    @test bytes(junctionchain, 2048) < 6*bytes(junctionchain, 512)
    # A lattice of junctions without capacitance replayed from
    # checkpoints: each window ends exactly on the checkpoint after it.
    function junctionlattice(m)
        site(i, j) = "n$(i)_$(j)"
        elements = Any[("P1", site(1, 1), "0", Port(1; Z0 = 50.0)), ("P2", site(m, m), "0", Port(2; Z0 = 50.0))]
        for i in 1:m, j in 1:m
            i < m && push!(elements, ("Jv$(i)_$(j)", site(i, j), site(i + 1, j), JosephsonJunction(100e-12)))
            j < m && push!(elements, ("Jh$(i)_$(j)", site(i, j), site(i, j + 1), JosephsonJunction(100e-12)))
        end
        return Circuit(elements)
    end
    lp = transientproblem(junctionlattice(4); sources = [TransientSource(1, t -> 2e-6*sinpi(1e10*t))])
    lsys = JC.transientsystem(lp, 1e-12, LobattoIIIA(), JC.CPU(), JC.KLUFactorization())
    cps = transientsolve([lp], (0.0, 120e-12); dt = 1e-12, record = :checkpoints, checkpointevery = 20)
    rst = JC.replaystepper(lsys, cps)
    windows = JC.responsewindows(cps, lsys, true; stepper = rst)
    @test all(reverse(1:length(windows) - 1)) do k
        windows[k].replay()
        rst.x == view(cps.checkpoints.flux, :, k + 1, :)
    end
end

# A cascade of blocks through nodes without capacitance is one block of
# the rate system, too large to decompose densely, and is factorized
# sparse. A cascade of lossy throughs transmits the product of their
# transmissions, as one through of that transmission does; the build and
# a short solve of the cascade allocate in proportion to it. On a chain
# with a dependent row and a dependent column, the factorization's null
# spaces and minimum norm solutions are those of the dense decomposition
# of the same block, plain and transposed.
@testset "a cascade of blocks" begin
    through(t) = ScatteringParameters([0.0 t; t 0.0]; zref = 50.0)
    function cascade(ts)
        c = Any[("P1", "1", "0", Port(1; Z0 = 50.0))]
        for (i, t) in enumerate(ts)
            push!(c, ("T$(i)", "$(i)", "$(i + 1)", through(t)))
        end
        k = length(ts) + 1
        push!(c, ("C", "$(k)", "0", Capacitor(1e-12)), ("P2", "$(k)", "0", Port(2; Z0 = 50.0)))
        return transientproblem(Circuit(c); sources = [TransientSource(1, t -> 1e-7*sinpi(1e10*t))])
    end
    waves(p) = transientsolve(p, (0.0, 100e-12); dt = 1e-12).outgoing
    @test isapprox(waves(cascade(fill(0.99, 40))), waves(cascade([0.99^40])); rtol = 1e-10)
    function bytes(m)
        run() = waves(cascade(fill(0.99, m)))
        run()
        return @allocated run()
    end
    @test bytes(512) < 3*bytes(256)
    # the planted chain: the islands are its first 60 unknowns and the
    # block rows the rest, so the rate system is the chain itself
    n, k0 = 120, 60
    rng = Random.Xoshiro(3)
    K = spdiagm(0 => 1 .+ rand(rng, n), 1 => rand(rng, n - 1), -1 => rand(rng, n - 1))
    K[:, 31] = K[:, 30]
    K[90, :] = K[91, :]
    dropzeros!(K)
    G, L = hcat(K[:, 1:k0], spzeros(n, n - k0)), hcat(spzeros(n, k0), K[:, k0 + 1:n])
    Z0 = sparse(1:k0, 1:k0, ones(k0), n, k0)
    Ea = sparse(k0 + 1:n, 1:n - k0, ones(n - k0), n, n - k0)
    dense = JC.ratesystem(G, L, Z0, Ea; maxdense = n)
    factored = JC.ratesystem(G, L, Z0, Ea; maxdense = 16)
    @test isempty(dense.pinv.factors) && length(factored.pinv.factors) == 1
    # the null vectors of every block as columns over the whole system,
    # compared by the projections onto their spans
    function nullspan(rs, right)
        vs = [(v = zeros(n); v[right ? b.cols : b.rows] = (right ? b.rightnull : b.leftnull)[:, j]; v)
            for b in rs.blocks for j in axes(right ? b.rightnull : b.leftnull, 2)]
        B = stack(vs; dims = 2)
        return B*pinv(B)
    end
    for right in (true, false)
        @test nullspan(dense, right) ≈ nullspan(factored, right) atol = 1e-8
    end
    g = randn(rng, n, 3)
    for transposed in (false, true)
        a = JC.ratesolve!(zeros(n, 3), dense.pinv, g, JC.ratework(dense.pinv, 3); transposed)
        b = JC.ratesolve!(zeros(n, 3), factored.pinv, g, JC.ratework(factored.pinv, 3); transposed)
        @test a ≈ b rtol = 1e-8
    end
end

@testset "a batch of drive conditions" begin
    # the amplifier under three pump amplitudes as one solve: each
    # member equals its own solve, the responses run on a member, and
    # the problems must share the circuit and the targets
    circuit = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "2", Capacitor(100e-15)),
        ("Lj1", "2", "0", JosephsonJunction(1e-9)), ("C2", "2", "0", Capacitor(1e-12))])
    fp = 4.75e9
    ramp(t) = t <= 0 ? 0.0 : t >= 2e-9 ? 1.0 : (1 - cospi(t/2e-9))/2
    base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
    make(ip) = transientproblem(base; sources = [TransientSource(1, let ip = ip; t -> 2ip*ramp(t)*cospi(2fp*t); end)])
    problems = make.([0.002e-6, 0.004e-6, 0.00565e-6])
    @test problems[2].circuit === base.circuit && problems[2].matrices === base.matrices
    batch = transientsolve(problems, (0.0, 5e-9); dt = 5e-12, record = :states)
    @test batch isa TransientBatchSolution && length(batch) == 3
    @test size(batch.voltage) == (1, 1001, 3) && size(batch.phases) == (1, 2, 1001, 3)
    weights = [cospi(2*4.74e9*t) for p in 1:1, t in batch.times]
    alone = Vector{NamedTuple}(undef, 3)
    for j in 1:3
        single = transientsolve(problems[j], (0.0, 5e-9); dt = 5e-12, record = :states)
        alone[j] = single.stats
        member = batch[j]
        @test member.stats == single.stats
        @test member.voltage ≈ single.voltage rtol=1e-12
        @test member.flux ≈ single.flux rtol=1e-12
        @test flatapprox(member.phases, single.phases; rtol = 1e-12)
        @test member.finalrate ≈ single.finalrate rtol=1e-12
        @test transientadjoint(member, weights).currents ≈ transientadjoint(single, weights).currents rtol=1e-10
        # a condition taken as a batch of one is a view of the batch's
        # arrays, of the type a range of conditions is
        @test typeof(JosephsonCircuits.batchof(member).phases) === typeof(batch[j:j].phases)
        @test JosephsonCircuits.batchof(member).phases == batch[j:j].phases
    end
    @test batch.stats.factorizations == 1
    # A host batch splits its conditions across the threads of the
    # session and steps the chunks at once. The split is exact: the
    # conditions are independent, so any layout of chunks fills the
    # batch's arrays with the same bits, and each condition counts the
    # corrections it takes alone, whatever the conditions it shares a
    # chunk with, so the batch counts those of the condition which
    # needed the most, however it is split.
    let sys = JosephsonCircuits.transientsystem(base, 5e-12, LobattoIIIA(),
            JosephsonCircuits.CPU(), JosephsonCircuits.transientfactorization(JosephsonCircuits.CPU())),
        states = [transientstate(q) for q in problems],
        run = chunks -> JosephsonCircuits.batchintegrate(sys, problems, 0.0, 5e-9, 1000,
            states, 1, :states, 0, 1e-9, 1e-10, 15, nothing; chunks = chunks)
        whole, split = run([1:3]), run([1:1, 2:3])
        for f in (:voltage, :incident, :outgoing, :phases, :flux, :rate, :finalflux, :initialflux)
            @test getfield(whole, f) == getfield(split, f)
        end
        @test whole.stats.factorizations == split.stats.factorizations == 1
        @test whole.stats.newtoncorrections == split.stats.newtoncorrections == batch.stats.newtoncorrections ==
            maximum(s -> s.newtoncorrections, alone)
        for j in 1:3
            @test whole[j].stats == split[j].stats == alone[j]
        end
        @test JosephsonCircuits.batchchunks(JosephsonCircuits.CPU(), 1) == [1:1]
        # a device keeps the one chunk its uniform batch already is
        @test JosephsonCircuits.batchchunks(NotTheHost(), 8) == [1:8]
        @test JosephsonCircuits.conditionchunks(NotTheHost(), 8, 1.0) == [1:8]
        # A host steps as many conditions together as fit a worker's
        # cache, one each once a condition alone fills it, and gives every
        # worker a chunk; the chunks are the batch in order. A small
        # circuit's batch is one chunk per worker.
        let N = 8, cache = 2^20, nw = JosephsonCircuits.queueworkers(JosephsonCircuits.CPU(), 8),
                chunks = bytes -> JosephsonCircuits.conditionchunks(JosephsonCircuits.CPU(), N, bytes; cache)
            for bytes in (2^10, 2^17, 3*2^17, 2^20, 2^22)
                @test reduce(vcat, collect.(chunks(bytes))) == 1:N
                @test length(chunks(bytes)) >= nw
                @test all(ch -> length(ch) == 1 || length(ch)*bytes <= cache, chunks(bytes))
            end
            @test length(chunks(2^10)) == nw && length(chunks(2^20)) == N
        end
    end
    # A condition refreshes its own factorization: a junction biased
    # hard enough that its frozen operator drifts beside one that
    # never does, stepped as one chunk, as two and each alone, has the
    # same bits every way, forward, in the tangent and in the adjoint,
    # and the weak one factorizes once.
    let circuit = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("Lj1", "1", "0", JosephsonJunction(1e-9)),
            ("C1", "1", "0", Capacitor(0.2e-12))]),
        ramp = t -> t <= 0 ? 0.0 : t >= 0.5e-9 ? 1.0 : (1 - cospi(t/0.5e-9))/2,
        base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)]),
        pair = [transientproblem(base; sources = [TransientSource(1, t -> ib*ramp(t) + 1e-9*sinpi(2*3e9*t))])
            for ib in (0.2e-6, 0.6e-6)],
        sys = JC.transientsystem(base, 15e-12, LobattoIIIA(), JC.CPU(), JC.transientfactorization(JC.CPU())),
        run = (js, chunks) -> JC.batchintegrate(sys, pair[js], 0.0, 333*15e-12, 333,
            [transientstate(q) for q in pair[js]], 1, :states, 0, 1e-9, 1e-10, 15, nothing; chunks)
        whole, split = run(1:2, [1:2]), run(1:2, [1:1, 2:2])
        alone = [run(j:j, [1:1]) for j in 1:2]
        @test alone[1].stats.factorizations == 1 && alone[2].stats.factorizations > 10
        @test whole.stats.factorizations == split.stats.factorizations == alone[2].stats.factorizations
        for j in 1:2
            @test whole[j].stats == split[j].stats == alone[j].stats
        end
        member = (a, j) -> selectdim(a, ndims(a), j)
        for j in 1:2, f in (:voltage, :flux, :phases)
            @test member(getfield(whole, f), j) == member(getfield(split, f), j) == member(getfield(alone[j], f), 1)
        end
        nt = length(whole.times)
        (injh, tp) = JC.targetinjection(base, JC.porttargets(base))
        tc = JC.tangentcurrents([1e-9*sinpi(2*2.9e9*t) for _ in 1:1, t in whole.times], 1, nt, 1, 2)
        init = JC.tangentinitial(nothing, length(base), 1, 2, 0, 1, 0)
        wh = JC.adjointweights([cospi(2*3.1e9*t) for _ in 1:1, t in whole.times], 1, nt)
        tangent = chunks -> JC.batchtangent(whole, tc, injh, tp, init, sys, nothing, nothing, nothing; chunks)
        adjoint = chunks -> JC.batchadjoint(whole, wh, true, :outgoing, injh, tp, sys, nothing, nothing, nothing,
            nothing; chunks)
        @test tangent([1:2]).outgoing == tangent([1:1, 2:2]).outgoing
        @test adjoint([1:2]).currents == adjoint([1:1, 2:2]).currents
    end
    # so does a node without capacitance: two unequal junctions in series
    # around it, one pair driven into the voltage state beside one which
    # is not
    let Ic = JC.phi0/1e-9,
        ramp = t -> t <= 0 ? 0.0 : t >= 0.2e-9 ? 1.0 : (1 - cospi(t/0.2e-9))/2,
        base = transientproblem(Circuit(Any[("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12)),
            ("J1", "1", "2", JosephsonJunction(1e-9)), ("J2", "2", "0", JosephsonJunction(1.3e-9))]);
            sources = [TransientSource(1, t -> 0.0)]),
        pair = [transientproblem(base; sources = [TransientSource(1, t -> a*Ic*ramp(t) + 0.05Ic*sinpi(2*7e9*t))])
            for a in (0.3, 1.2)],
        sys = JC.transientsystem(base, 1e-12, LobattoIIIA(), JC.CPU(), JC.transientfactorization(JC.CPU())),
        run = (js, chunks) -> JC.batchintegrate(sys, pair[js], 0.0, 1e-9, 1000,
            [transientstate(q) for q in pair[js]], 1, :states, 0, 1e-9, 1e-10, 15, nothing; chunks)
        whole = run(1:2, [1:2])
        @test !isempty(sys.projection.directions)
        @test all(j -> whole.flux[:, :, j] == run(j:j, [1:1]).flux[:, :, 1], 1:2)
    end
    # a step which fails throws the typed error naming the conditions
    # which failed it, the others having converged there: a pump the
    # step cannot follow beside a weak drive, which converges alone
    let base = transientproblem(JC.warmupcircuit(50.0, 100.0e-15, 1000.0e-12, 1000.0e-15);
            sources = [TransientSource(1, t -> 0.0)]),
        h = 1/(2*4.75e9),
        weak = transientproblem(base; sources = [TransientSource(1, t -> 1e-9*cospi(2*4.75e9*t))]),
        strong = transientproblem(base; sources = [TransientSource(1, t -> 1e-6*cospi(2*4.75e9*t))])
        err = try
            transientsolve([weak, strong], (0.0, 40h); dt = h)
        catch e
            e
        end
        @test err isa TransientStepError && err.conditions == [2] && err.cause == :newton
        @test err.step == 3 && err.time ≈ 3h
        @test transientsolve(weak, (0.0, 40h); dt = h).stats.steps == 40
        # stepped as chunks in either order, which a threaded session
        # does, the batch meets the same error
        sys = JC.transientsystem(base, h, LobattoIIIA(), JC.CPU(), JC.transientfactorization(JC.CPU()))
        for order in ([weak, strong], [strong, weak])
            cerr = try
                JC.batchintegrate(sys, order, 0.0, 40h, 40, [transientstate(q) for q in order], 1, :ports, 0,
                    1e-9, 1e-10, 15, nothing; chunks = [1:1, 2:2])
            catch e
                e
            end
            @test cerr isa TransientStepError && cerr.step == 3 && cerr.conditions == [findfirst(==(strong), order)]
        end
    end
    # a state which grows out of the floating-point range, a negative
    # resistor across a resonator: an endpoint out of the range fails the
    # Newton solve of the step after it, and the last step's, which no
    # step follows, fails the last step, alone and for the condition of
    # a batch it is in, rather than returning a nonfinite state
    let p = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(1e-12)),
                (:l1, 1, 0, Inductor(1e-9)), (:r1, 1, 0, Resistor(-5.0))]); sources = [TransientSource(1, t -> 0.0)]),
            h = 2e-12, grown = transientstate(p; flux = [0.0], voltage = [1e-3]),
            failure = f -> try f(); nothing catch e; e end
        k = failure(() -> transientsolve(p, (0.0, 20000h); dt = h, initialstate = grown)).step
        last = failure(() -> transientsolve(p, (0.0, (k - 1)*h); dt = h, initialstate = grown))
        @test last isa TransientStepError && last.step == k - 1 && last.cause == :newton
        rest = transientproblem(p; sources = [TransientSource(1, t -> 0.0)])
        both = failure(() -> transientsolve([rest, p], (0.0, (k - 1)*h); dt = h,
            initialstate = [transientstate(rest), grown]))
        @test both isa TransientStepError && both.step == k - 1 && both.conditions == [2]
    end
    # the chunks step no further than the first step one of them failed
    # at, where a failure of theirs would still be the first: the error
    # is the earliest failure whatever order the chunks run in, and on
    # one thread, where they run in turn, a chunk after a failure stops
    # at its step
    let ran = zeros(Int, 3),
        stepper = (k, ch) -> for step in 1:100
            JC.checkchunks(step)
            ran[k] = step
            k == 1 && step == 30 && throw(TransientStepError(30, 30.0, [1], :newton))
            k == 3 && step == 20 && throw(TransientStepError(20, 20.0, [3], :newton))
        end
        err = try
            JC.runchunks(stepper, [1:1, 2:2, 3:3])
        catch e
            e
        end
        @test err isa TransientStepError && err.step == 20 && err.conditions == [3]
        @test Threads.nthreads() > 1 || ran == [30, 30, 20]
    end
    # the responses of the whole batch on one pass equal the members'
    currents = [1e-8*sinpi(2*4.7e9*t) for p in 1:1, t in batch.times]
    tb = transienttangent(batch, currents)
    ab = transientadjoint(batch, weights)
    @test size(tb.outgoing) == (1, 1001, 3) && size(ab.currents) == (1, 1001, 3)
    for j in 1:3
        @test tb.outgoing[:, :, j] ≈ transienttangent(batch[j], currents).outgoing rtol=1e-10
        @test ab.currents[:, :, j] ≈ transientadjoint(batch[j], weights).currents rtol=1e-9
        @test ab.initialflux[:, j] ≈ transientadjoint(batch[j], weights).initialflux rtol=1e-9
    end
    # a tangent measured by a sink stores no history
    measured = zeros(1, 3)
    sink = (k, v, i, o) -> (measured .+= o; nothing)
    ts = transienttangent(batch, currents; outputsink = sink)
    @test isnothing(ts.outgoing) && isnothing(ts.voltage)
    # the stored tangent runs in chunks across the threads of the
    # session and the one with a sink on one task, each condition
    # refreshing its own stage operator
    @test measured ≈ sum(tb.outgoing; dims = 2)[:, 1, :] rtol=1e-10
    # a reuse keeps the workspaces of the tangent and the adjoint for a
    # response of the same shape, which gives the same results on them;
    # another shape builds its own
    reuse = TransientReuse()
    t1 = transienttangent(batch, currents; reuse)
    a1 = transientadjoint(batch, weights; reuse)
    kept = (reuse.tangent, reuse.adjoint)
    t2 = transienttangent(batch, 2 .* currents; reuse)
    a2 = transientadjoint(batch, 2 .* weights; reuse)
    @test reuse.tangent === kept[1] && reuse.adjoint === kept[2]
    @test flatapprox(t1.outgoing, tb.outgoing; rtol = 1e-12)
    @test flatapprox(t2.outgoing, 2 .* t1.outgoing; rtol = 1e-12)
    @test flatapprox(a1.currents, ab.currents; rtol = 1e-12)
    @test flatapprox(a2.currents, 2 .* a1.currents; rtol = 1e-12)
    transienttangent(batch, cat(currents, currents; dims = 3); reuse)
    @test reuse.tangent !== kept[1]
    # a sensitivity keys its workspace on the components, in order,
    # which every call resolves anew from the names: the same list
    # takes the kept workspace, and another list or order builds its
    # own, on both paths to the components
    s1 = transientsensitivity(batch, ["C1", "Lj1"]; reuse)
    c1 = transientadjoint(batch, weights; components = ["C1", "Lj1"], reuse)
    kept = (reuse.tangent, reuse.adjoint)
    s2 = transientsensitivity(batch, [:C1, :Lj1]; reuse)
    c2 = transientadjoint(batch, weights; components = [:C1, :Lj1], reuse)
    @test reuse.tangent === kept[1] && reuse.adjoint === kept[2]
    @test flatapprox(s2.outgoing, s1.outgoing; rtol = 1e-12)
    @test c2.sensitivity ≈ c1.sensitivity rtol=1e-12
    s3 = transientsensitivity(batch, ["Lj1", "C1"]; reuse)
    c3 = transientadjoint(batch, weights; components = ["Lj1", "C1"], reuse)
    @test reuse.tangent !== kept[1] && reuse.adjoint !== kept[2]
    @test flatapprox(s3.outgoing[:, :, [2, 1], :], s1.outgoing; rtol = 1e-12)
    @test c3.sensitivity[[2, 1], :] ≈ c1.sensitivity rtol=1e-12
    kept = (reuse.tangent, reuse.adjoint)
    transientsensitivity(batch, ["C1"]; reuse)
    transientadjoint(batch, weights; components = ["C1"], reuse)
    @test reuse.tangent !== kept[1] && reuse.adjoint !== kept[2]
    # On the host a batch's stored responses are split into chunks of
    # conditions, which the threads of the session take one after
    # another, and joined; the conditions are independent, so any split
    # gives the same responses. A reuse keeps one workspace per chunk
    # for chunks of unequal sizes, and one per worker for chunks of one
    # size, as the host's of one condition each are.
    let sys = reuse.system, p = first(batch.problems), nt = length(batch.times),
        (injh, tp) = JC.targetinjection(p, JC.porttargets(p)),
        tc = JC.tangentcurrents(currents, 1, nt, 1, 2), init = JC.tangentinitial(nothing, length(p), 1, 3, 0, 1, 0),
        wh = JC.adjointweights(weights, 1, nt), cp = JC.componentperturbation(p, ["C1"], JC.CPU(); forcing = false)
        split = TransientReuse()
        whole = JC.batchtangent(batch, tc, injh, tp, init, sys, nothing, nothing, nothing; chunks = [1:3])
        parts = JC.batchtangent(batch, tc, injh, tp, init, sys, nothing, nothing, split; chunks = [1:1, 2:3])
        @test length(split.tangent) == 2 && split.tangent[1].N == 1 && split.tangent[2].N == 2
        @test flatapprox(parts.outgoing, whole.outgoing; rtol = 1e-10)
        @test parts.finalflux ≈ whole.finalflux rtol=1e-10
        kept = split.tangent
        JC.batchtangent(batch, tc, injh, tp, init, sys, nothing, nothing, split; chunks = [1:1, 2:3])
        @test split.tangent === kept
        aw = JC.batchadjoint(batch, wh, true, :outgoing, injh, tp, sys, nothing, nothing, cp, nothing; chunks = [1:3])
        ap = JC.batchadjoint(batch, wh, true, :outgoing, injh, tp, sys, nothing, nothing, cp, split; chunks = [1:2, 3:3])
        @test length(split.adjoint) == 2
        @test flatapprox(ap.currents, aw.currents; rtol = 1e-10)
        @test ap.sensitivity ≈ aw.sensitivity rtol=1e-10
        @test ap.initialflux ≈ aw.initialflux rtol=1e-10
        # the outputs of a chunked response are the call's result, each
        # chunk writing its own columns, a later call leaves the result
        # of an earlier one as it was, and the workspaces keep no view of
        # either once the call returns
        again = JC.batchtangent(batch, tc, injh, tp, init, sys, nothing, nothing, split; chunks = [1:1, 2:3])
        @test again.outgoing == parts.outgoing && again.outgoing !== parts.outgoing
        @test all(w -> isempty(parent(w.voltage)) && isempty(parent(w.incident)) && isempty(parent(w.outgoing)), split.tangent)
        @test all(w -> isempty(parent(w.currents)), split.adjoint)
        # the schedule of the noise: the memory's tiles one after another,
        # whole on a device and split across the threads on the host, so
        # that the accumulators live at once are one tile's
        @test JC.conditionschedule(NotTheHost(), 5, 2) == [(1:2, [1:2]), (3:4, [3:4]), (5:5, [5:5])]
        schedule = JC.conditionschedule(JC.CPU(), 5, 2)
        @test [t[1] for t in schedule] == [1:2, 3:4, 5:5]
        @test all(t -> vcat(t[2]...) == t[1] && length(t[2]) <= Threads.nthreads(), schedule)
        # a workspace kept by a reuse holds nothing of a call once the
        # call returns: the adjoint's sink and what it captured are
        # collectible, and the tangent's host currents are dropped,
        # after a return and after an error alike
        # (in a function of its own, so that the frame which held the
        # sink is gone when the collector looks)
        captured = capturingsink(batch, weights, split)
        GC.gc(); GC.gc()
        @test isnothing(captured.value)
        @test all(w -> isnothing(w.ring.sink) && isnothing(w.ring.feedthrough!), split.adjoint)
        @test all(w -> size(w.currents.grid, 2) == 0, split.tangent)
        @test_throws ErrorException transientadjoint(batch, weights; sink = (k, c) -> error("the sink failed"), reuse = split)
        @test all(w -> isnothing(w.ring.sink), split.adjoint)
        # a call which fails in the reset itself releases as one which
        # fails in a step: an initial perturbation of two conditions
        # handed to the workspace of three
        bad = JC.TangentInitial(zeros(length(p), 1, 2), zeros(length(p), 1, 2), zeros(0, 1, 1, 0), zeros(0, 1, 0), zeros(0, 1, 0), true)
        @test_throws BoundsError JC.batchtangent(batch, tc, injh, tp, bad, sys, sink, nothing, split; chunks = [1:3])
        @test all(w -> size(w.currents.grid, 2) == 0, split.tangent)
        # the entry refuses a line history or a block state given for
        # other than one or every condition before any workspace sees it
        x0, v0 = zeros(length(p), 1), zeros(length(p), 1)
        @test_throws DimensionMismatch JC.tangentinitial((x0, v0, zeros(2, 4, 1, 2)), length(p), 1, 3, 2, 4, 0)
        @test_throws DimensionMismatch JC.tangentinitial((x0, v0, zeros(2, 4, 1, 3), zeros(5, 1, 2)), length(p), 1, 3, 2, 4, 5)
        @test JC.tangentinitial((x0, v0, zeros(2, 4, 1, 3), zeros(5, 1, 3)), length(p), 1, 3, 2, 4, 5).given
        @test flatapprox(transientadjoint(batch, weights; reuse = split).currents,
            aw.currents; rtol = 1e-10)
        # the workers' reuses are the caller's children on its system,
        # kept across calls and dropped with the system
        rs = JC.workerreuses(split, sys, 3)
        @test rs[1] === split && length(split.children) == 2 && all(c -> c.system === sys, split.children)
        @test JC.workerreuses(split, sys, 3)[2:3] == rs[2:3] && JC.workerreuses(split, sys, 2)[2] === rs[2]
        @test isnothing(JC.workerreuses(nothing, sys, 2)[1].children[1].children)
    end
    # a reuse serves every problem of one compiled circuit driving the
    # same targets: a solve of another drive of the base keeps the system and steps under its own drives, and a
    # problem of another compiled circuit replaces it
    reuse = TransientReuse()
    transientsolve(problems[1], (0.0, 1e-9); dt = 5e-12, reuse)
    kept = reuse.system
    shared = transientsolve(problems[2], (0.0, 1e-9); dt = 5e-12, reuse)
    @test reuse.system === kept
    @test shared.outgoing == transientsolve(problems[2], (0.0, 1e-9); dt = 5e-12).outgoing
    @test shared.outgoing != transientsolve(problems[1], (0.0, 1e-9); dt = 5e-12).outgoing
    transientsolve(transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)]), (0.0, 1e-9); dt = 5e-12, reuse)
    @test reuse.system !== kept
    @test ts.finalflux ≈ tb.finalflux
    # a record of checkpoints: the phases of every window are replayed
    # from its checkpoint, so the responses equal the full record's to
    # the Newton tolerance and nothing per time is stored
    cps = transientsolve(problems, (0.0, 5e-9); dt = 5e-12, record = :checkpoints, checkpointevery = 128)
    @test isnothing(cps.phases) && isnothing(cps.flux)
    @test cps.checkpoints.every == 128 && size(cps.checkpoints.flux) == (2, 8, 3) && size(cps.checkpoints.increment) == (2, 2, 8, 3)
    tc = transienttangent(cps, currents)
    ac = transientadjoint(cps, weights)
    @test flatapprox(tc.outgoing, tb.outgoing; rtol = 1e-7)
    @test flatapprox(ac.currents, ab.currents; rtol = 1e-7)
    @test ac.initialflux ≈ ab.initialflux rtol=1e-7
    @test transientadjoint(cps[2], weights).currents ≈ ab.currents[:, :, 2] rtol=1e-7
    auto = transientsolve(problems[1], (0.0, 5e-9); dt = 5e-12, record = :checkpoints)
    @test auto.checkpoints.every == 32 && size(auto.checkpoints.flux) == (2, 32)
    @test transientadjoint(auto, weights).currents ≈ ab.currents[:, :, 1] rtol=1e-7
    # by default only the ports are recorded
    ports = transientsolve(problems, (0.0, 1e-9); dt = 5e-12)
    @test isnothing(ports.phases) && isnothing(ports.flux) && size(ports.voltage, 3) == 3
    @test_throws ArgumentError transientadjoint(ports, weights[:, 1:201])
    # a common initial state, a state per member, and the reuse
    state = transientstate(base; voltage = [1e-6, 0.0])
    b1 = transientsolve(problems, (0.0, 1e-9); dt = 5e-12, initialstate = state)
    b2 = transientsolve(problems, (0.0, 1e-9); dt = 5e-12, initialstate = fill(state, 3))
    @test b1.finalflux == b2.finalflux
    reuse = TransientReuse()
    b3 = transientsolve(problems, (0.0, 1e-9); dt = 5e-12, reuse)
    # the kept factorizations are one per chunk of conditions, as many
    # each on the host as fit a worker's cache, and the chunks together
    # are the batch
    @test reuse.factor isa Vector && all(f -> f isa JC.SparseBatchFactor, reuse.factor)
    @test sum(f -> f.ncolumns, reuse.factor) == 3
    @test length(reuse.factor) == length(JC.conditionchunks(JC.CPU(), 3, JC.conditionbytes(reuse.system)))
    @test transientsolve(problems, (0.0, 1e-9); dt = 5e-12, reuse).finalflux ≈ b3.finalflux rtol=1e-12
    # each condition's state is checked under its own drive, and the
    # sources a batch leaves constant must agree
    r1 = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0))]); sources = [TransientSource(1, 1e-6)])
    r2 = transientproblem(r1; sources = [TransientSource(1, 2e-6)])
    rstates = [transientstate(r1; voltage = [50e-6]), transientstate(r2; voltage = [100e-6])]
    rb = transientsolve([r1, r2], (0.0, 10e-12); dt = 1e-12, initialstate = rstates)
    @test rb.voltage[1, :, 1] ≈ fill(50e-6, 11) rtol=1e-9
    @test rb.voltage[1, :, 2] ≈ fill(100e-6, 11) rtol=1e-9
    @test_throws ArgumentError transientsolve([r1, r2], (0.0, 10e-12); dt = 1e-12, initialstate = rstates[1])
    @test_throws ArgumentError transientsolve([r1, r2], (0.0, 10e-12); dt = 1e-12, initialstate = reverse(rstates))
    # the chunks of a threaded batch: the states are checked before any
    # chunk steps, and an error inside a chunk's steps is thrown as it
    # is rather than as the failure of the task which met it
    sys = JC.transientsystem(r1, 1e-12, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    chunked(ps, states) = JC.batchintegrate(sys, ps, 0.0, 10e-12, 10, states, 1, :ports, 0,
        1e-9, 1e-10, 15, nothing; chunks = [1:1, 2:2])
    @test flatapprox(chunked([r1, r2], rstates).voltage, rb.voltage)
    @test_throws ArgumentError chunked([r1, r2], reverse(rstates))
    blowup = transientproblem(r1; sources = [TransientSource(1, t -> t > 5e-12 ? NaN : 1e-6)])
    @test_throws ArgumentError chunked([r1, blowup], rstates)
    two = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)),
        ("I1", "1", "0", CurrentSource(1e-6)), ("I2", "1", "0", CurrentSource(2e-6))]); sources = [TransientSource(:I1, 0.0)])
    @test_throws ArgumentError transientsolve([two, transientproblem(two; sources = [TransientSource(:I2, 0.0)])],
        (0.0, 10e-12); dt = 1e-12)
    same = transientsolve([two, transientproblem(two; sources = [TransientSource(:I1, 1e-6)])], (0.0, 1e-9); dt = 5e-12)
    @test same.voltage[1, end, 1] ≈ -100e-6 rtol=1e-6
    @test same.voltage[1, end, 2] ≈ -150e-6 rtol=1e-6
    # the contracts
    other = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
    @test_throws ArgumentError transientsolve([problems[1], other], (0.0, 1e-9); dt = 5e-12)
    twodrives = transientproblem(base; sources = [TransientSource(1, t -> 0.0), TransientSource(1, t -> 0.0)])
    @test_throws ArgumentError transientsolve([problems[1], twodrives], (0.0, 1e-9); dt = 5e-12)
    @test_throws ArgumentError transientproblem(base; sources = [TransientSource(3, 1e-6)])
    @test_throws BoundsError batch[4]
end

@testset "the rate along the algebraic constraints and its tangent" begin
    # an inductive divider: node 2 has neither capacitance nor a
    # source, so the rate along it is the stages' collocation rate,
    # whose constraint a perturbed inductor moves; the whole final rate
    # against a central difference, from a record of the states, from
    # checkpoints and in a batch
    dividernet = Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)),
        ("L1", "1", "2", Inductor(1e-9)), ("L2", "2", "0", Inductor(1e-9))]
    divider = Circuit(dividernet)
    sources = [TransientSource(1, t -> 1e-6*sinpi(2*2e9*t))]
    prob = transientproblem(divider; sources)
    scaled(r) = transientproblem(Circuit(scaledentries(dividernet, "L1", r)); sources)
    tspan, dt = (0.0, 153e-12), 1e-12
    eps = 1e-4
    fd = (transientsolve(scaled(1 + eps), tspan; dt).finalrate .-
        transientsolve(scaled(1 - eps), tspan; dt).finalrate) ./ (2eps)
    sens = transientsensitivity(transientsolve(prob, tspan; dt, record = :states), ["L1"])
    @test sens.finalrate[:, 1] ≈ fd rtol=1e-6
    sens = transientsensitivity(transientsolve(prob, tspan; dt, record = :checkpoints), ["L1"])
    @test sens.finalrate[:, 1] ≈ fd rtol=1e-6
    sb = transientsensitivity(transientsolve([prob, prob], tspan; dt, record = :states), ["L1"])
    @test sb.finalrate[:, 1, 1] ≈ fd rtol=1e-6
    @test sb.finalrate[:, 1, 2] ≈ fd rtol=1e-6
    # a tangent current into a direction the solve leaves undriven: an
    # unterminated port on an inductor, at rest, with a quadratic
    # current, whose rate the stages' collocation polynomial holds
    # exactly, against a central difference and the analytic rate
    L, T, Iprobe = 1e-9, 100e-12, 1e-8
    rest = Circuit(Any[(:p, 1, 0, Port(1; termination = nothing)), (:l, 1, 0, Inductor(L))])
    probe(t) = Iprobe*(t/T)^2
    shifted(a) = transientproblem(rest; sources = [TransientSource(1, t -> a*probe(t))])
    for record in (:states, :checkpoints)
        s = transientsolve(transientproblem(rest), (0.0, T); dt = 1e-12, record)
        tg = transienttangent(s, reshape(probe.(s.times), 1, :))
        fd = (transientsolve(shifted(1e-3), (0.0, T); dt = 1e-12, rtol = 1e-13, atol = 1e-20).finalrate .-
            transientsolve(shifted(-1e-3), (0.0, T); dt = 1e-12, rtol = 1e-13, atol = 1e-20).finalrate) ./ 2e-3
        @test tg.finalrate ≈ fd rtol=1e-9
        @test tg.finalrate[1] ≈ 2L*Iprobe/(T*JC.phi0) rtol=1e-9
    end
    # the tangent on a constraint a junction and a source touch, from
    # rest so that the start stays consistent whatever the inductances:
    # along the inductances, with the junction's stiffness and its
    # curvature in the constraint's row, and along the source's own
    # current.
    Lc, C = 1e-9, 1e-12
    bothnet = Any[("C1", "1", "2", Capacitor(C)), ("L1", "1", "0", Inductor(Lc)), ("L2", "2", "0", Inductor(Lc)), ("Lj1", "1", "0", JosephsonJunction(Lc)), ("I1", "1", "0", CurrentSource(0.0))]
    both = Circuit(bothnet)
    wb = 0.37*sqrt(3/(Lc*C))
    bdrive = t -> 1e-7*(1 - cos(wb*t))
    bspan, bdt = (0.0, 8pi/wb), 2pi/wb/800
    bdI = t -> 1e-8*(1 - cos(2wb*t))
    bsol = transientsolve(transientproblem(both; sources = [TransientSource(:I1, bdrive)]), bspan; dt = bdt,
        record = :states)
    bsens = transientsensitivity(bsol, ["Lj1", "L1"])
    for (k, name) in enumerate(["Lj1", "L1"])
        fd = (transientsolve(transientproblem(Circuit(scaledentries(bothnet, name, 1 + 1e-4));
                sources = [TransientSource(:I1, bdrive)]), bspan; dt = bdt).finalrate .-
            transientsolve(transientproblem(Circuit(scaledentries(bothnet, name, 1 - 1e-4));
                sources = [TransientSource(:I1, bdrive)]), bspan; dt = bdt).finalrate) ./ 2e-4
        @test bsens.finalrate[:, k] ≈ fd rtol=1e-5
    end
    btg = transienttangent(bsol, reshape(bdI.(bsol.times), 1, :); targets = [:I1])
    bfd = (transientsolve(transientproblem(both; sources = [TransientSource(:I1, t -> bdrive(t) + 1e-3*bdI(t))]), bspan;
            dt = bdt).finalrate .-
        transientsolve(transientproblem(both; sources = [TransientSource(:I1, t -> bdrive(t) - 1e-3*bdI(t))]), bspan;
            dt = bdt).finalrate) ./ 2e-3
    @test btg.finalrate ≈ bfd rtol=1e-4
    # every recorded state, each a step's last stage, passes the start's
    # check at the solve's tolerances, so a restart from the end is
    # accepted
    consistent(sys, s) = all(k -> JC.consistentstate(JC.transientconsistency(sys, s.flux[:, k], s.rate[:, k], s.times[k]),
        s.stats.atol, s.stats.rtol), eachindex(s.times))
    bsys = JC.transientsystem(bsol.problem, bdt, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    @test consistent(bsys, bsol)
    @test transientsolve(bsol.problem, (bspan[2], bspan[2] + 8bdt); dt = bdt,
        initialstate = transientstate(bsol)).stats.steps == 8
    # two junctions in series on a capacitor free node balance their
    # currents in the constraint, so the residual's floor comes from
    # the sizes of the terms and not from their sum
    series = Circuit(Any[("p1", "1", "0", Port(1)), ("c1", "1", "2", Capacitor(100e-15)),
        ("jj", "2", "3", JosephsonJunction(1e-9)), ("lj", "3", "0", NonlinearInductor(1e-9, PolynomialCPR([1.0, 0.25, -1/6]))),
        ("c2", "2", "0", Capacitor(1e-12))])
    sprob = transientproblem(series; sources = [TransientSource(1, t -> 0.3e-6*sinpi(2*3e9*t))])
    ssol = transientsolve(sprob, (0.0, 0.1e-9); dt = 2e-12, record = :states)
    ssys = JC.transientsystem(sprob, 2e-12, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    @test consistent(ssys, ssol)
    # a junction's phase is a difference of node fluxes which may be
    # far larger than it, whose rounding the floor allows for: a
    # series array of identical junctions without capacitance on its
    # inner nodes, which divide the flux evenly, and a pair of unequal
    # junctions driven into the voltage state, whose node fluxes wind
    # up while their currents stay balanced at the node between them
    M = 24
    array = transientproblem(Circuit(vcat(Any[("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12))],
            Any[("J$j", string(j), j == M ? "0" : string(j + 1), JosephsonJunction(1e-9/M)) for j in 1:M]));
        sources = [TransientSource(1, t -> 0.3e-6*sinpi(2*3e9*t))])
    order = [findfirst(==(string(j)), array.circuit.nodenames) - 1 for j in 1:M]
    Ic = JC.phi0/1e-9
    pair = transientproblem(Circuit(Any[("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12)),
            ("J1", "1", "2", JosephsonJunction(1e-9)), ("J2", "2", "0", JosephsonJunction(1.3e-9))]);
        sources = [TransientSource(1, t -> 2.5Ic*(t <= 0 ? 0.0 : t >= 0.2e-9 ? 1.0 : (1 - cospi(t/0.2e-9))/2))])
    asol = transientsolve(array, (0.0, 0.2e-9); dt = 1e-12)
    @test asol.finalflux[order] ≈ asol.finalflux[order[1]] .* (M:-1:1) ./ M rtol=1e-10
    psol = transientsolve(pair, (0.0, 0.5e-9); dt = 1e-12)
    x1, x2 = psol.finalflux[1], psol.finalflux[2]
    @test x2 > 10
    @test sin(x1 - x2) ≈ sin(x2)/1.3 rtol=1e-8
    # a tangent current on a record of two or three samples: its rate
    # at each time from the line or the quadratic through them, against
    # the exact voltage `L dI/dt` of a ramp across
    # an unterminated port on an inductor, and the adjoint's
    # contraction against the same reference
    ramp = Circuit(Any[(:p, 1, 0, Port(1; termination = nothing)), (:l, 1, 0, Inductor(1e-9))])
    rprob = transientproblem(ramp)
    T, Iprobe = 100e-12, 1e-8
    for steps in 1:3
        rsol = transientsolve(rprob, (0.0, T); dt = T/steps, record = :states)
        di = reshape(Iprobe .* rsol.times ./ T, 1, :)
        initial = ([0.0], [1e-9*Iprobe/(T*JC.phi0)])
        rtg = transienttangent(rsol, di; initialstate = initial)
        @test rtg.voltage ≈ fill(1e-9*Iprobe/T, 1, steps + 1) rtol=1e-8
        @test JC.phi0 .* rtg.finalrate ≈ [1e-9*Iprobe/T] rtol=1e-8
        rw = reshape([1.0 + k for k in 0:steps], 1, :)
        rad = transientadjoint(rsol, rw; quantity = :voltage)
        @test dot(vec(rad.currents), vec(di)) + dot(rad.initialflux, initial[1]) + dot(rad.initialrate, initial[2]) ≈
            sum(rw)*1e-9*Iprobe/T rtol=1e-8
    end
    # the bases of the directions and of the constraints are chosen
    # apart, so a coupling's sign can differ from its transpose's: a
    # resistor dangling from the junction's node changes the bases and
    # nothing else, and the partition, the port voltage under every
    # rule and the constraints at every state are those of the
    # circuit without it; nor does the partition depend on the sign of
    # any constraint's row
    hanging(dangling) = Circuit(vcat(Any[(:jj, 1, 0, JosephsonJunction(1e-9)), (:l1, 1, 0, Inductor(1e-9)),
        (:l3, 3, 0, Inductor(1e-9)), (:k, :l1, :l3, MutualInductor(0.3)), (:c3, 3, 0, Capacitor(1e-12)),
        (:p, 1, 0, Port(1; termination = nothing))], dangling ? Any[(:r12, 1, 2, Resistor(50.0))] : []))
    hsources = [TransientSource(1, t -> 0.2e-6*(1 - cos(2pi*1e9*t)))]
    hprob = transientproblem(hanging(true); sources = hsources)
    hsys = JC.transientsystem(hprob, 50e-12, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    @test length(hsys.projection.directions) == 3
    with = transientsolve(hprob, (0.0, 1e-9); dt = 50e-12, rtol = 1e-12, record = :states)
    without = transientsolve(transientproblem(hanging(false); sources = hsources), (0.0, 1e-9);
        dt = 50e-12, rtol = 1e-12)
    @test with.voltage ≈ without.voltage rtol=1e-8
    msys = JC.transientsystem(hprob, 50e-12, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    @test consistent(msys, with)
    hmats = (JC.hostsparse(hsys.L), JC.hostsparse(hsys.RJ), JC.hostsparse(hsys.injection),
        JC.hostsparse(hsys.lineinjection), JC.hostsparse(hsys.blockscatter))
    hZ, hZt = droptol!(sparse(hprob.directions), 1e-14), droptol!(sparse(hprob.constraints), 1e-14)
    htouched = JC.touchedalgebraic(hZ, hZt, hmats...)
    @test length(htouched) == 3
    for i in axes(hZt, 1)
        flipped = copy(hZt)
        flipped[i, :] .*= -1
        @test JC.touchedalgebraic(hZ, flipped, hmats...) == htouched
    end
    # a port on an algebraic direction reads the rate at every time, so
    # its voltage's sensitivity to the junction and the inductor on the
    # direction goes through the reading at every time, from the record
    # and from checkpoints, and the adjoint
    # through the reading's transpose
    island(rj, rl) = Circuit(Any[("p1", "1", "0", Port(1)), ("c1", "1", "0", Capacitor(1e-12)),
        ("jj", "1", "2", JosephsonJunction(rj*1e-9)), ("l2", "2", "0", Inductor(rl*2e-9)),
        ("p2", "2", "0", Port(2; termination = nothing))])
    isources = [TransientSource(1, t -> 0.3e-6*sinpi(2*3e9*t)), TransientSource(2, t -> 0.0)]
    ispan, idt = (0.0, 0.5e-9), 2e-12
    iweights = [cospi(2*1.7e9*t + q) for q in 1:2, t in 0:idt:ispan[2]]
    isol = transientsolve(transientproblem(island(1.0, 1.0); sources = isources), ispan; dt = idt,
        record = :states, rtol = 1e-12)
    isens = transientsensitivity(isol, ["jj", "l2"])
    for (k, scaled) in enumerate((r -> island(r, 1.0), r -> island(1.0, r)))
        fd = (transientsolve(transientproblem(scaled(1 + 1e-4); sources = isources), ispan; dt = idt, rtol = 1e-12).voltage .-
            transientsolve(transientproblem(scaled(1 - 1e-4); sources = isources), ispan; dt = idt, rtol = 1e-12).voltage) ./ 2e-4
        @test isens.voltage[:, :, k] ≈ fd rtol=1e-5 atol=1e-7*maximum(abs, fd)
    end
    iad = transientadjoint(isol, iweights; quantity = :voltage, components = ["jj", "l2"])
    @test iad.sensitivity ≈ [sum(iweights .* isens.voltage[:, :, k]) for k in 1:2] rtol=1e-8
    icps = transientsolve(transientproblem(island(1.0, 1.0); sources = isources), ispan; dt = idt,
        record = :checkpoints, checkpointevery = 16, rtol = 1e-12)
    @test flatapprox(transientsensitivity(icps, ["jj", "l2"]).voltage, isens.voltage; rtol = 1e-7)
    @test transientadjoint(icps, iweights; quantity = :voltage, components = ["jj", "l2"]).sensitivity ≈ iad.sensitivity rtol=1e-7
end

@testset "the stationary limit agrees with harmonic balance" begin
    circuit = Circuit(vcat(rc, Any[("Lj1", "1", "0", JosephsonJunction(1e-9))]))
    f, ip = 3e9, 0.12e-6
    prob = transientproblem(circuit; sources = [TransientSource(1, t -> ip*cospi(2f*t))])
    sol = transientsolve(prob, (0.0, 12e-9); dt = 1e-12)
    # a factorization is kept while its corrections contract the
    # residual
    @test sol.stats.factorizations < 10
    # a reuse object carries the system and its factorization to the next
    # solve, tangent and adjoint of the problem
    reuse = TransientReuse()
    a = transientsolve(prob, (0.0, 2e-9); dt = 2e-12, record = :phases, reuse)
    b = transientsolve(prob, (0.0, 2e-9); dt = 2e-12, record = :phases, reuse)
    @test a.voltage == b.voltage
    @test reuse.system === JC.transientsystem(reuse, prob, 2e-12, LobattoIIIA(), JC.CPU(), JosephsonCircuits.KLUFactorization())
    # the solves leave the plan of the stages' matrix unbuilt; the first
    # response builds it, and the kept system keeps it for the next
    @test isnothing(reuse.system.collocation.stages[])
    currents = [1e-8*sinpi(2*1.7e9*t) for _ in 1:1, t in a.times]
    weights = ones(1, length(a.times))
    @test transienttangent(a, currents; reuse).voltage ≈ transienttangent(a, currents).voltage
    plan = reuse.system.collocation.stages[]
    @test !isnothing(plan)
    @test transientadjoint(a, weights; reuse).currents ≈ transientadjoint(a, weights).currents
    @test reuse.system.collocation.stages[] === plan
    # a different step replaces the kept system
    transientsolve(prob, (0.0, 2e-9); dt = 1e-12, reuse)
    @test reuse.system.h == 1e-12
    @test_throws ArgumentError transientsolve(prob, (0.0, 1e-9); dt = 1e-12, reuse = 3)
    # harmonic balance stores the conjugacy representatives: a physical
    # cosine of peak Ip has the positive frequency coefficient Ip/2
    hb = hbnlsolve((2pi*f,), (9,), [(mode = (1,), port = 1, current = ip/2)],
        circuit, Dict{Symbol,Float64}(); method = Newton(), keyedarrays = false)
    window(t) = 2e-9 <= t <= 12e-9 ? sinpi((t - 2e-9)/10e-9)^2 : 0.0
    for (k, m) in enumerate(hb.frequencies.modes)
        m[1] > 5 && continue
        measured = transientdemodulate(sol, 1, 2pi*m[1]*f; quantity = :voltage, window)
        expected = 2im*2pi*f*m[1]*JC.phi0*hb.nodeflux[k]
        @test measured ≈ expected rtol=0.003 atol=1e-13
    end
end

@testset "the batched LU on a static pivot sequence" begin
    # the stage matrix of a junction mesh, whose nested dissection has
    # separators that are dense blocks: the static factors and their
    # solve on the host against a dense solve
    site(i, j) = "n$(i)_$(j)"
    netlist = Any[("P1", site(1, 1), "0", Port(1)), ("P2", site(6, 6), "0", Port(2))]
    for i in 1:6, j in 1:6
        push!(netlist, ("C$(i)_$(j)", site(i, j), "0", Capacitor(50e-15)))
        i < 6 && push!(netlist, ("Jv$(i)_$(j)", site(i, j), site(i + 1, j), JosephsonJunction(100e-12)))
        j < 6 && push!(netlist, ("Jh$(i)_$(j)", site(i, j), site(i, j + 1), JosephsonJunction(100e-12)))
    end
    drive(t) = t <= 0 ? 0.0 : 2e-6*sinpi(2*5e9*t)
    prob = transientproblem(Circuit(netlist); sources = [TransientSource(1, drive)])
    sys = JC.transientsystem(prob, 1e-12, LobattoIIIA(), JC.CPU(), BatchedLUFactorization())
    plan = JC.staticplan!(sys)
    @test plan.dissected && plan.nblocks > 0
    A = sys.collocation.cjacobian
    arow, acol = JC.stagepositions(A)
    nj = length(sys.lmolj)
    vals = zeros(ComplexF64, nnz(A), 1)
    JC.stagevalues!(vals, sys, nothing, reshape(collect(range(-0.5, 1.0; length = nj)), :, 1), zeros(nj, 0), [true])
    n = size(A, 1)
    lu, dinv = zeros(ComplexF64, plan.nslots), zeros(ComplexF64, n)
    @test JC.staticfactor!(lu, dinv, plan, vec(vals)) == 0
    b = ComplexF64[sinpi(k/7) + im*cospi(k/5) for k in 1:n]
    z = JC.staticsolve!(similar(b), similar(b), plan, lu, dinv, b)
    dense = Matrix(sparse(arow, acol, vec(vals), n, n))
    @test z ≈ dense \ b rtol=1e-12
    # the substitutions split into parts below a top, as a device takes
    # them: a top row's entries in each part's columns summed apart
    parted = JC.staticluplan(n, arow, acol, vec(vals); most = 4)
    @test parted.parts >= 2 && !isempty(parted.pseg)
    lu, dinv = zeros(ComplexF64, parted.nslots), zeros(ComplexF64, n)
    @test JC.staticfactor!(lu, dinv, parted, vec(vals)) == 0
    @test JC.staticsolve!(similar(b), similar(b), parted, lu, dinv, b) ≈ dense \ b rtol=1e-12
    # the same machinery on a real matrix, as a response's stage pair
    # takes it: the real parts
    rvals, rb = real.(vec(vals)), real.(b)
    rplan = JC.staticluplan(n, arow, acol, rvals; most = 4)
    lu, dinv = zeros(rplan.nslots), zeros(n)
    @test JC.staticfactor!(lu, dinv, rplan, rvals) == 0
    @test JC.staticsolve!(similar(rb), similar(rb), rplan, lu, dinv, rb) ≈ Matrix(sparse(arow, acol, rvals, n, n)) \ rb rtol=1e-12
    # a nonsingular matrix whose static first pivot is zero is reported,
    # not factorized: the sequence of a diagonally dominant matrix, then
    # values which empty its diagonal
    small = JC.staticluplan(2, [1, 2, 1, 2], [1, 1, 2, 2], ComplexF64[2, 1, 1, 2])
    @test JC.staticfactor!(zeros(ComplexF64, small.nslots), zeros(ComplexF64, 2), small, ComplexF64[0, 1, 1, 0]) == 1
    # a pivot grown past KLU's refactorization bound is reported: the
    # tangent's stage pair of an rf SQUID at forty steps of its plasma
    # period, whose first stage's stiffness cancels at a junction phase,
    # refused where KLU's growth on the same pivots exceeds 1/pivottol
    Lj, Ls = 330e-12, 500e-12
    squid = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(20e-15)),
        (:j, 2, 0, JosephsonJunction(Lj)), (:l, 2, 0, Inductor(Ls)), (:c, 2, 0, Capacitor(200e-15))]);
        sources = [TransientSource(1, 0.0)])
    ssys = JC.transientsystem(squid, 2pi*sqrt(220e-15/(1/Lj + 1/Ls))/40, LobattoIIIA(), JC.CPU(), JC.KLUFactorization())
    sf = JC.stagefactor(ssys, 1, 1; adjoint = false)
    sphi = zeros(1, 1, 2)
    JC.stagefactor!(sf, ssys, sphi, nothing)
    A0 = copy(sf.matrices[1])
    splan = JC.staticluplan(size(A0, 1), JC.stagepositions(A0)..., copy(nonzeros(A0)))
    for (d, refused) in ((1e-3, false), (1e-6, true))
        sphi .= acos(-Lj/Ls) + d
        JC.stagefactor!(sf, ssys, sphi, nothing)
        A = sf.matrices[1]
        F = JC.KLU.klu(A0[splan.rowperm, splan.colperm])
        JC.KLU.klu!(F, nonzeros(A[splan.rowperm, splan.colperm]))
        @test (JC.klupivotgrowth(F) > 1/JC.REUSEDPIVOTTOL) == refused
        bf = JC.staticbatchfactor(splan, JC.CPU(), Float64, nnz(A), 1; values = reshape(copy(nonzeros(A)), :, 1))
        if refused
            @test_throws JC.StaticPivotError JC.staticfactorize!(bf, JC.CPU(), [1])
        else
            JC.staticfactorize!(bf, JC.CPU(), [1])
            @test JC.batchsolve!(zeros(splan.n, 1), bf, reshape(A*ones(splan.n), :, 1)) ≈ ones(splan.n, 1) rtol=1e-9
        end
    end
    # the plan holds each row's and column's lists of L in one vector: the
    # objects it allocates do not grow with the rows of a chain
    @test staticplanallocations(1600) < 2staticplanallocations(100)
    # the host reference of the device's batched LU steps a batch as KLU
    # does, to the Newton tolerance, condition by condition
    batch = [transientproblem(prob; sources = [TransientSource(1, let a = a; t -> a*drive(t); end)]) for a in (0.5, 1.0)]
    klu = transientsolve(batch, (0.0, 100e-12); dt = 1e-12, record = :phases)
    static = transientsolve(batch, (0.0, 100e-12); dt = 1e-12, record = :phases, factorization = BatchedLUFactorization())
    @test flatapprox(static.outgoing, klu.outgoing; rtol = 1e-9, atol = 1e-14)
    @test flatapprox(static.phases, klu.phases; rtol = 1e-9, atol = 1e-12)
    # a kept system steps the next batch on the plan of the first
    reuse = TransientReuse()
    for _ in 1:2
        kept = transientsolve(batch, (0.0, 20e-12); dt = 1e-12, factorization = BatchedLUFactorization(), reuse)
        @test flatapprox(kept.outgoing, klu.outgoing[:, 1:21, :]; rtol = 1e-9, atol = 1e-14)
    end
end

@testset "the Lobatto IIIA rule: fourth order, and no damping" begin
    # a lossless LC from a charged capacitor, V cos(w t): the error falls
    # at fourth order and the energy is kept, the stability function being
    # the (2, 2) Pade approximant
    L, C, V = 1e-9, 1e-12, 1e-6
    prob = transientproblem(Circuit(Any[("p", "1", "0", Port(1; termination = nothing)),
        ("c", "1", "0", Capacitor(C)), ("l", "1", "0", Inductor(L))]))
    w = 1/sqrt(L*C)
    err = map((20, 40)) do n
        sol = transientsolve(prob, (0.0, 3*2pi/w); dt = 2pi/w/n,
            initialstate = transientstate(prob; voltage = [V]), record = :states, rtol = 1e-13, atol = 1e-16)
        v, flux = sol.rate[1, :] .* JC.phi0, sol.flux[1, :] .* JC.phi0
        @test abs(1 - (C*v[end]^2/2 + flux[end]^2/(2L))/(C*V^2/2)) < 1e-12
        maximum(abs.(v .- V .* cos.(w .* sol.times)))/V
    end
    @test 14 < err[1]/err[2] < 18
end

@testset "the Lobatto IIIA coefficients from the collocation conditions" begin
    # the tableau of the collocation at (0, 1/2, 1), `A_ij` the integral
    # to `c_i` of the Lagrange polynomial of node `j`, which Simpson's rule
    # integrates exactly, and what a step reads of it, in exact arithmetic,
    # its 2 by 2 matrices as column major tuples
    nodes = (0//1, 1//2, 1//1)
    lagrange(j, t) = prod((t - nodes[m])//(nodes[j] - nodes[m]) for m in 1:3 if m != j)
    A(i, j) = nodes[i]//6*(lagrange(j, 0//1) + 4lagrange(j, nodes[i]//2) + lagrange(j, nodes[i]))
    mul(X, Y) = (X[1]*Y[1] + X[3]*Y[2], X[2]*Y[1] + X[4]*Y[2], X[1]*Y[3] + X[3]*Y[4], X[2]*Y[3] + X[4]*Y[4])
    apply(X, v) = (X[1]*v[1] + X[3]*v[2], X[2]*v[1] + X[4]*v[2])
    inv2(X) = (X[4], -X[2], -X[3], X[1]) .// (X[1]*X[4] - X[2]*X[3])
    c = nodes[2:3]
    Ai, alpha = (A(2, 2), A(3, 2), A(2, 3), A(3, 3)), (A(2, 1), A(3, 1))
    Ainv = inv2(Ai)
    # the predictor: the polynomial `sum_k p_k t^k` through the stage
    # increments at `c`, at the next stages `1 + c`, less the new state
    M = (c[1], c[2], c[1]^2, c[2]^2)
    P = mul((c[1], c[2], (1 + c[1])^2 - 1, (1 + c[2])^2 - 1), inv2(M))
    tab = JC.lobattocoefficients()
    exact = (c = c, b = (A(3, 2), A(3, 3)), a = Ai, ainv = Ainv, ainv2 = mul(Ainv, Ainv),
        ainvone = apply(Ainv, apply(Ainv, alpha)) .+ apply(Ainv, (1, 1)), predict = P,
        force = apply(Ainv, alpha), previous = (inv2(P)[2], inv2(P)[4]))
    for (name, value) in pairs(exact)
        @test getfield(tab, name) === Float64.(value)
    end
    # the eigenvalue and the transform, to rounding
    @test tab.mu ≈ 3 + sqrt(3)im rtol=4eps()
    T = [tab.t11 conj(tab.t11); tab.t21 conj(tab.t21)]
    @test T[:, 1] ≈ [(1 - sqrt(3)im)/8, 1] rtol=4eps()
    @test [tab.tinv11, tab.tinv12] ≈ inv(T)[1, :] rtol=4eps()
    @test [Ainv[1] Ainv[3]; Ainv[2] Ainv[4]]*T ≈ T*Diagonal([tab.mu, conj(tab.mu)]) rtol=4eps()
end

@testset "the Lobatto IIIA rule on algebraic directions and perfect couplings" begin
    rise(t) = t <= 0 ? 0.0 : t >= 1e-9 ? 1.0 : sinpi(t/2e-9)^2
    # two windings in parallel at k = 1 short their node: the port sees
    # no voltage at any time, over a record long enough for a rate the
    # rule carried along the constraint to grow out of its rounding
    shorted = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)),
        ("L1", "1", "0", Inductor(2e-9)), ("L2", "1", "0", Inductor(5e-9)), ("K", "L1", "L2", MutualInductor(1.0))]);
        sources = [TransientSource(1, t -> 1e-6*sin(2pi*5e9*t)*(t < 2e-9 ? 1.0 : 0.0))])
    @test maximum(abs, transientsolve(shorted, (0.0, 60e-9); dt = 0.5e-12).voltage) < 1e-15
    # a winding open at its far end changes nothing at k = 1 or k = 0
    winding(k) = transientproblem(Circuit(Any[("p1", "2", "0", Port(1; Z0 = 26.5)), ("l1", "0", "1", Inductor(0.57e-9)),
        ("l2", "0", "2", Inductor(1.18e-9)), ("l3", "0", "2", Inductor(0.62e-9)), ("k1", "l1", "l2", MutualInductor(k))]);
        sources = [TransientSource(1, t -> 1e-6*rise(t)*cospi(1e10*t))])
    v0, v1 = (transientsolve(winding(k), (0.0, 3e-9); dt = 1e-11).voltage for k in (0.0, 1.0))
    @test maximum(abs, v1 .- v0) < 1e-12*maximum(abs, v0)
    # a capacitive multiplier, 1 pF and 9 pF on the windings of a 1:1
    # transformer, from equal fluxes at rest: the winding currents of the
    # one mode, F/(L (1 + r)) cos(w t) and r times that
    Lw, Cw, r, F = 1e-9, 1e-12, 9.0, 0.01*JC.phi0
    tank = transientproblem(Circuit(Any[("Lp", "1", "0", Inductor(Lw)), ("Ls", "2", "0", Inductor(Lw)),
        ("K", "Lp", "Ls", MutualInductor(1.0)), ("Cp", "1", "0", Capacitor(Cw)), ("Cs", "2", "0", Capacitor(r*Cw))]))
    wm = 1/sqrt(Lw*Cw*(1 + r))
    tsol = transientsolve(tank, (0.0, 2pi/wm); dt = 2pi/wm/100,
        initialstate = transientstate(tank; flux = [F, F]), record = :states, rtol = 1e-12, atol = 1e-14)
    i1 = F/(Lw*(1 + r)) .* cos.(wm .* tsol.times[2:end])
    currents = tsol.flux[3:4, 2:end] .* (JC.phi0/tank.Lscale)
    @test maximum(abs.(abs.(currents[1, :]) .- abs.(i1)))/maximum(abs, i1) < 3e-7
    @test maximum(abs.(abs.(currents[2, :]) .- r .* abs.(i1)))/(r*maximum(abs, i1)) < 3e-7
    # two ideal transformers with parallel primaries, a constant current
    # into one secondary: at half the period of the tanks the winding
    # currents are (-1/2, 1/2, 3/2, 1/2) times the source's
    I0, T = 1e-7, 2pi*sqrt(Lw*Cw)
    pair = transientproblem(Circuit(Any[("Lp1", "1", "0", Inductor(Lw)), ("Ls1", "2", "0", Inductor(Lw)),
        ("K1", "Lp1", "Ls1", MutualInductor(1.0)), ("Lp2", "1", "0", Inductor(Lw)), ("Ls2", "3", "0", Inductor(Lw)),
        ("K2", "Lp2", "Ls2", MutualInductor(1.0)), ("C1", "2", "0", Capacitor(Cw)), ("C2", "3", "0", Capacitor(Cw)),
        ("I1", "0", "2", CurrentSource(I0))]))
    psol = transientsolve(pair, (0.0, T/2); dt = T/50)
    @test psol.finalflux[pair.Nnodal + 1:end] .* (JC.phi0/pair.Lscale) ≈ [-0.5, 0.5, 1.5, 0.5] .* I0 rtol=1e-6
    # a port node without capacitance coupled at k = 0.999 to a resonator,
    # driven: its voltage against the phasor solve of the same equations
    f = 21.6e9
    wp = 2pi*f
    p = transientproblem(Circuit(Any[("p1", "1", "0", Port(1; Z0 = 50.0)), ("cc", "1", "3", Capacitor(60e-15)),
        ("cr", "3", "0", Capacitor(2e-12)), ("lr", "3", "4", Inductor(0.2e-9)), ("ll", "4", "0", Inductor(34e-12)),
        ("ldc", "5", "0", Inductor(0.74e-12)), ("k1", "ll", "ldc", MutualInductor(0.999)), ("p2", "5", "0", Port(2; Z0 = 50.0))]);
        sources = [TransientSource(2, t -> I0*sin(wp*t)*min(t*f/5, 1))])
    X = (-wp^2 .* Matrix(p.C) .+ im*wp .* Matrix(p.G) .+ Matrix(p.L)) \ (-im*I0*p.Lscale/JC.phi0 .* Vector(p.injection[:, 1]))
    exact = JC.phi0*im*wp*X[p.portpositive[2]]
    sol = transientsolve(p, (0.0, 30/f); dt = 1/(40f))
    window(t) = t < 10/f ? 0.0 : sinpi((t - 10/f)*f/20)^2
    @test abs(transientdemodulate(sol, 2, wp; quantity = :voltage, window) - exact) < 1e-3*abs(exact)
    # a port across a floating capacitor with an R || C branch hanging off
    # one of its nodes: the port sees the capacitor alone
    Ci, fi = 10.8e-12, 7.7e8
    wi = 2pi*fi
    island = transientproblem(Circuit(Any[("P1", "1", "2", Port(1; Z0 = 50.0)), ("P2", "4", "0", Port(2; Z0 = 50.0)),
        ("C", "1", "2", Capacitor(Ci)), ("Cd", "2", "3", Capacitor(2.7e-12)), ("Rd", "2", "3", Resistor(5000.0)),
        ("Cg", "4", "0", Capacitor(1e-12))]); sources = [TransientSource(1, t -> 1e-6*sin(wi*t)*min(t*fi/4, 1))])
    isol = transientsolve(island, (0.0, 12/fi); dt = 1/(100fi))
    iwindow(t) = t < 6/fi ? 0.0 : sinpi((t - 6/fi)*fi/6)^2
    S11 = transientdemodulate(isol, 1, wi; quantity = :outgoing, window = iwindow)/
        transientdemodulate(isol, 1, wi; quantity = :incident, window = iwindow)
    Zc = 1/(im*wi*Ci)
    @test S11 ≈ (Zc - 50)/(Zc + 50) atol=1e-4
    # a transformer at k = 1 beside a capacitive island of a picofarad
    # tenth, whose capacitance is far below the islands' indicators: the
    # reflection against the phasor solve's
    wt = 2pi*3e9
    tc = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)), ("C2", "2", "0", Capacitor(0.3e-12)),
        ("R2", "2", "0", Resistor(200.0)), ("L1", "1", "0", Inductor(2e-9)), ("L2", "2", "0", Inductor(8e-9)),
        ("K", "L1", "L2", MutualInductor(1.0)), ("C3", "3", "4", Capacitor(1e-13)), ("R3", "1", "3", Resistor(100.0)),
        ("R4", "4", "0", Resistor(100.0))])
    tsol = transientsolve(transientproblem(tc; sources = [TransientSource(1, t -> 1e-6*sin(wt*t)*min(t*wt/6pi, 1))]),
        (0.0, 24pi/wt); dt = 2pi/(40wt))
    twindow(t) = t < 12pi/wt ? 0.0 : sinpi((t - 12pi/wt)*wt/12pi)^2
    S11t = transientdemodulate(tsol, 1, wt; quantity = :outgoing, window = twindow)/
        transientdemodulate(tsol, 1, wt; quantity = :incident, window = twindow)
    @test S11t ≈ hblinsolve([wt], tc; keyedarrays = false).S[1, 1, 1] atol=1e-5
    # a start whose voltages break a perfect coupling's constraint, on a
    # resistive node without capacitance whose row its multiplier would
    # absorb, is refused
    tr = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(0.5e-12)),
        ("L1", "1", "0", Inductor(1e-9)), ("L2", "2", "0", Inductor(2e-9)), ("K", "L1", "L2", MutualInductor(1.0)),
        ("R2", "2", "0", Resistor(30.0))]); sources = [TransientSource(1, t -> 0.0)])
    @test_throws ArgumentError transientsolve(tr, (0.0, 1e-11); dt = 1e-12, initialstate = transientstate(tr; voltage = [0.0, 1e-6]))
    # an inductor coupled at k = 1 - 1e-6 to one on a node with neither
    # capacitance nor conductance: a start with that node's flux in the
    # coupling's ratio to 1e-12, within the tolerance, which the coupling
    # amplifies in the node's current, is accepted, and one off by 1e-3
    # is refused
    L1, L2, kn = 1e-9, 2e-9, 1 - 1e-6
    tk = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(0.5e-12)),
        ("L1", "1", "0", Inductor(L1)), ("L2", "2", "0", Inductor(L2)), ("K", "L1", "L2", MutualInductor(kn))]);
        sources = [TransientSource(1, t -> 0.0)])
    near(e) = transientstate(tk; flux = [0.37e-15, (1 + e)*kn*sqrt(L2/L1)*0.37e-15], voltage = [1e-6, kn*sqrt(L2/L1)*1e-6])
    @test transientsolve(tk, (0.0, 1e-11); dt = 1e-12, initialstate = near(1e-12)) isa JC.TransientSolution
    @test_throws ArgumentError transientsolve(tk, (0.0, 1e-11); dt = 1e-12, initialstate = near(1e-3))
    # two inductors across one node pair at k = 1: equal, a loop whose
    # circulating current meets no node, refused by both solvers; unequal,
    # the constraint shorts the node, S11 = -1 in both
    wq = 2pi*5e9
    pair(L2) = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(1e-12)),
        ("L1", "1", "0", Inductor(2e-9)), ("L2", "1", "0", Inductor(L2)), ("K", "L1", "L2", MutualInductor(1.0))])
    qdrive = [TransientSource(1, t -> 1e-6*sin(wq*t)*min(t*wq/6pi, 1))]
    @test_throws ArgumentError hblinsolve([wq], pair(2e-9); keyedarrays = false)
    @test_throws ArgumentError transientsolve(transientproblem(pair(2e-9); sources = qdrive), (0.0, 1e-10); dt = 1e-12)
    @test hblinsolve([wq], pair(5e-9); keyedarrays = false).S[1, 1, 1] ≈ -1 atol=1e-10
    qsol = transientsolve(transientproblem(pair(5e-9); sources = qdrive), (0.0, 24pi/wq); dt = 2pi/(40wq))
    qwindow(t) = t < 12pi/wq ? 0.0 : sinpi((t - 12pi/wq)*wq/12pi)^2
    @test transientdemodulate(qsol, 1, wq; quantity = :outgoing, window = qwindow)/
        transientdemodulate(qsol, 1, wq; quantity = :incident, window = qwindow) ≈ -1 atol=1e-6
    # fourth order at k = ±1 where the constraint reaches a node without
    # capacitance, beside the capacitive node it ties (L2 > L1), and the
    # common mode of a capacitive island: the port wave's error falls
    # sixteenfold as the steps double
    ws = 2pi*6e9
    for (k, tail) in ((1.0, Any[("J2", "2", "0", JosephsonJunction(1e-9))]),
            (-1.0, Any[("Cab", "2", "3", Capacitor(0.3e-12)), ("J3", "3", "0", JosephsonJunction(1e-9))]))
        tp = transientproblem(Circuit(vcat(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(0.5e-12)),
            ("L1", "1", "0", Inductor(1e-9)), ("L2", "2", "0", Inductor(2e-9)), ("K", "L1", "L2", MutualInductor(k))], tail));
            sources = [TransientSource(1, t -> 0.05e-6*sin(ws*t))])
        wave(spp) = transientsolve(tp, (0.0, 24pi/ws); dt = 2pi/(spp*ws), rtol = 1e-13, atol = 1e-15).outgoing
        fine = wave(192)
        e24, e48 = (maximum(abs, wave(spp) .- fine[:, 1:192 ÷ spp:end]) for spp in (24, 48))
        @test e24/e48 > 12
    end
    # the constraint reaching a node without capacitance with a resistor
    # and one with neither, whose rate the correction takes: fourth order,
    # and a continuation from the middle is accepted and retraces the
    # uninterrupted solve
    tq = transientproblem(Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("C1", "1", "0", Capacitor(0.5e-12)),
        ("L1", "1", "0", Inductor(1e-9)), ("L2", "2", "3", Inductor(2e-9)), ("K", "L1", "L2", MutualInductor(1.0)),
        ("R2", "2", "0", Resistor(30.0)), ("J2", "2", "0", JosephsonJunction(1e-9)), ("J3", "3", "0", JosephsonJunction(1.3e-9))]);
        sources = [TransientSource(1, t -> 0.05e-6*sin(ws*t))])
    waveq(spp) = transientsolve(tq, (0.0, 24pi/ws); dt = 2pi/(spp*ws), rtol = 1e-13, atol = 1e-15).outgoing
    fineq = waveq(192)
    q24, q48 = (maximum(abs, waveq(spp) .- fineq[:, 1:192 ÷ spp:end]) for spp in (24, 48))
    @test q24/q48 > 12
    h = 2pi/(48ws)
    whole = transientsolve(tq, (0.0, 96h); dt = h, rtol = 1e-12, atol = 1e-14)
    half = transientsolve(tq, (0.0, 48h); dt = h, rtol = 1e-12, atol = 1e-14)
    rest = transientsolve(tq, (48h, 96h); dt = h, rtol = 1e-12, atol = 1e-14, initialstate = transientstate(half))
    @test maximum(abs, rest.outgoing .- whole.outgoing[:, 49:end]) <= 1e-11*maximum(abs, whole.outgoing)
end

@testset "nodes a capacitor ties, against their capacitance to ground" begin
    # two nodes tied by a nanofarad, a femtofarad to ground on each and a
    # megaohm port on one: started together they discharge together
    # through the port against the two femtofarads, `exp(-t/(2 Cg Z0))`
    # to the ratio of the capacitances
    pair(Cg) = Any[("P1", "1", "0", Port(1; Z0 = 1e6)), ("C", "1", "2", Capacitor(1e-9)), ("C1", "1", "0", Capacitor(Cg)),
        ("C2", "2", "0", Capacitor(Cg))]
    tau = 2e-15*1e6
    held = transientproblem(Circuit(pair(1e-15)))
    sol = transientsolve(held, (0.0, 2tau); dt = tau/100, record = :states,
        initialstate = transientstate(held; voltage = [1e-6, 1e-6]))
    @test sol.rate[:, end] ./ sol.rate[:, 1] ≈ fill(exp(-2), 2) rtol=1e-5
    # a capacitance to ground the step's matrix does not resolve beside
    # the tie is refused, to ground and to a grounded node alike, where
    # nothing else holds the group over the step
    steps(c, dt) = transientsolve(transientproblem(c), (0.0, 4dt); dt)
    @test_throws "keeps only the part" steps(Circuit(pair(1e-19)), 1e-12)
    @test_throws "keeps only the part" steps(Circuit([pair(1e-15)[1:2]; ("Ct", "2", "3", Capacitor(1e-19));
        ("C3", "3", "0", Capacitor(1e-9))]), 1e-12)
    # an ideal open at one of the nodes holds nothing and leaves the
    # verdict; an inductor as a block, open at infinite frequency alone,
    # holds its node over the step as the element does
    @test_throws "keeps only the part" steps(Circuit([pair(1e-19); ("open", "2", ScatteringParameters(ones(1, 1)))]), 1e-12)
    # nor does the open port of a block whose other port has the states,
    # with a state it reads and nothing drives
    halfopen = RationalScattering([-5e10 0.0; 0.0 -1e11], [0.0 5e10; 0.0 0.0], [0.0 1.0; -2.0 0.0], [1.0 0.0; 0.0 1.0])
    @test_throws "keeps only the part" steps(Circuit([pair(1e-19); ("load", "3", "0", Resistor(50.0)); ("open", "2", "3", halfopen)]), 1e-12)
    behind(x...) = transientsolve(transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; termination = nothing)),
        (:tie, 1, 2, Capacitor(1e-9)), (:cg, 1, 0, Capacitor(1e-18)), (:x, 2, x...)]);
        sources = [TransientSource(1, t -> 1e-6*sinpi(2e10*t))]), (0.0, 2e-10); dt = 1e-12).voltage
    inductor = RationalScattering(fill(-50/1e-9, 1, 1), fill(50/1e-9, 1, 1), fill(-2.0, 1, 1), ones(1, 1))
    @test behind(inductor) ≈ behind(0, Inductor(1e-9)) rtol=1e-4
    # in a floating group alike, whatever the names of its nodes: a
    # group a nanofarad ties, held by a megaohm over a step of a
    # picosecond, is refused, and over one of a tenth of a nanosecond
    # accepted
    triple(c, (a, b, d)) = Circuit(Any[(:p, a, 0, Port(1; Z0 = 1e6)), (:cw, a, b, Capacitor(c)), (:ct, b, d, Capacitor(1e-9)),
        (:r, d, 0, Resistor(1e6))])
    for names in ((1, 2, 3), (3, 2, 1), (2, 1, 3), (1, 3, 2), (2, 3, 1), (3, 1, 2))
        @test_throws "keeps only the part" steps(triple(1e-19, names), 1e-12)
        @test steps(triple(1e-15, names), 1e-10) isa JC.TransientSolution
    end
    # a DC block of a microfarad with a femtofarad behind it, between two
    # 50 ohm ports: the ports hold the femtofarad's node over a step of a
    # picosecond, and the solve follows the closed form of the two node
    # network to the error of its step; over a tenth of a picosecond the
    # capacitances dominate and the step's matrix does not resolve it
    Cb, Cn, Z, I0, w = 1e-6, 1e-15, 50.0, 1e-6, 2pi*5e9
    block = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1; Z0 = Z)), (:cb, 1, 2, Capacitor(Cb)), (:cn, 2, 0, Capacitor(Cn)),
        (:p2, 2, 0, Port(2; Z0 = Z))]); sources = [TransientSource(1, t -> I0*sin(w*t))])
    sol = transientsolve(block, (0.0, 2e-10); dt = 1e-12, record = :states)
    Cm, Gm = [Cb -Cb; -Cb Cb + Cn], Diagonal([1/Z, 1/Z])
    forced = (im*w*Cm + Gm) \ [I0, 0]
    rates = eigen(-(Cm \ Gm))
    # the forced response and the decay of the start at rest
    exact(t) = imag.(forced .* cis(w*t)) .- rates.vectors*(exp.(rates.values .* t) .* (rates.vectors \ imag.(forced)))
    err = maximum(j -> maximum(abs, sol.rate[1:2, j] .* JC.phi0 .- exact(sol.times[j])), axes(sol.rate, 2))
    @test err <= 2e-3*maximum(abs, forced)
    @test_throws "keeps only the part" transientsolve(block, (0.0, 4e-13); dt = 1e-13)
    # two nodes a microfarad ties and nothing holds to ground but a
    # gigaohm on one: the step's matrix keeps 5e-15 of what holds the
    # pair, and the solve would follow its rounding, so it is refused
    leak = transientproblem(Circuit(Any[(:t, 1, 2, Capacitor(1e-6)), (:r, 1, 0, Resistor(1e9)),
        (:p, 1, 0, Port(1; Z0 = 1e12))]))
    @test_throws "keeps only the part" transientsolve(leak, (0.0, 1e-9); dt = 1e-11,
        initialstate = transientstate(leak; voltage = [0.0, 1e-6]))
    # without one the pair floats: the sum of its equations holds no
    # rate, and the common start, which the port's current violates, is
    # refused however large the tie
    floating = transientproblem(Circuit(pair(1e-15)[1:2]))
    @test_throws ArgumentError transientsolve(floating, (0.0, 1e-10); dt = 1e-12,
        initialstate = transientstate(floating; voltage = [1e-6, 1e-6]))
end

@testset "the Lobatto IIIA rule on junctions, lines, blocks and batches, and its responses" begin
    ramp(t) = t <= 0 ? 0.0 : t >= 1e-9 ? 1.0 : sinpi(t/2e-9)^2
    jpa = Circuit(Any[("P1", "1", "0", Port(1; Z0 = 50.0)), ("Cc", "1", "2", Capacitor(100e-15)),
        ("Lj", "2", "0", JosephsonJunction(1000e-12)), ("Cj", "2", "0", Capacitor(1000e-15))])
    p = transientproblem(jpa; sources = [TransientSource(1, t -> ramp(t)*(5e-9*cospi(9.5e9*t) + 1e-10*cospi(9.6e9*t)))])
    h = 1/(4.75e9*80)
    lobatto = transientsolve(p, (0.0, 800h); dt = h)
    quarter = transientsolve(p, (0.0, 800h); dt = h/4, saveevery = 4)
    @test lobatto.voltage ≈ quarter.voltage rtol=1e-6
    q = transientproblem(p; sources = [TransientSource(1, t -> ramp(t)*3e-9*cospi(9.5e9*t))])
    batch = transientsolve([p, q], (0.0, 100h); dt = h)
    alone = transientsolve(q, (0.0, 100h); dt = h)
    @test batch[1].voltage == lobatto.voltage[:, 1:101]
    @test batch[2].voltage == alone.voltage
    # a line between two capacitors, a junction at its far end, against
    # the rule at a quarter of the step; its tangent along port
    # currents against central differences of the solve
    drive(t) = 1e-6*sinpi(2e9*t)
    probe(t, k) = 1e-8*sinpi(2*1.1e9*t)^2*cospi(2*0.7e9*t + k)
    cabled(s) = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(10e-12)),
        (:line, 1, 2, TransmissionLine(60.0, 0.09)), (:c2, 2, 0, Capacitor(20e-12)), (:j, 2, 0, JosephsonJunction(1e-9)),
        (:p2, 2, 0, Port(2))]); sources = [TransientSource(k, let k = k; t -> (k == 1 ? drive(t) : 0.0) + s*probe(t, k); end)
            for k in 1:2])
    kw = (; dt = 2e-12, rtol = 1e-12, atol = 1e-14)
    rec = transientsolve(cabled(0), (0.0, 0.6e-9); record = :phases, kw...)
    quarter = transientsolve(cabled(0), (0.0, 0.6e-9); dt = 0.5e-12, saveevery = 4, rtol = 1e-12, atol = 1e-14)
    @test maximum(abs, rec.voltage .- quarter.voltage) < 1e-6*maximum(abs, quarter.voltage)
    currents = [probe(t, k) for k in 1:2, t in rec.times]
    tg = transienttangent(rec, currents)
    eps = 1e-4
    fd = (transientsolve(cabled(eps), (0.0, 0.6e-9); kw...).outgoing .- transientsolve(cabled(-eps), (0.0, 0.6e-9); kw...).outgoing) ./ 2eps
    @test tg.outgoing ≈ fd rtol=1e-6
    # a record of checkpoints replays the capacitive current it carries,
    # and the adjoint and the components' sensitivities transpose the
    # tangent's steps, the start's capacitive current included
    checked = transientsolve(cabled(0), (0.0, 0.6e-9); record = :checkpoints, kw...)
    @test transienttangent(checked, currents).outgoing ≈ tg.outgoing rtol=1e-8
    weights = [cospi(2*0.9e9*t + k) for k in 1:2, t in rec.times]
    dx0, dv0 = 1e-3 .* cos.(1:length(rec.problem)), 1e2 .* sin.(1:length(rec.problem))
    along = transienttangent(checked, currents; initialstate = (dx0, dv0))
    back = transientadjoint(checked, weights; components = ["c1", "j"])
    @test sum(weights .* along.outgoing) ≈ sum(back.currents .* currents) + dot(back.initialflux, dx0) +
        dot(back.initialrate, dv0) rtol=1e-10
    sens = transientsensitivity(checked, ["c1", "j"])
    @test [sum(weights .* sens.outgoing[:, :, c]) for c in 1:2] ≈ vec(back.sensitivity) rtol=1e-10
    # a rational block between two capacitors, its states stepped from
    # the incident waves at the start as well, against the rule at a
    # quarter of the step, and its adjoint against its tangent
    a = 2*50.0/2e-9
    u = [1.0, -1.0]
    ind = RationalScattering(fill(-a, 1, 1), reshape(u, 1, 2), reshape(-a .* u, 2, 1), Matrix(1.0I, 2, 2); zref = 50.0)
    blocked = transientproblem(Circuit(Any[(:p1, 1, 0, Port(1)), (:c1, 1, 0, Capacitor(0.3e-12)), (:b, 1, 2, ind),
        (:c2, 2, 0, Capacitor(0.5e-12)), (:p2, 2, 0, Port(2))]); sources = [TransientSource(1, drive)])
    brec = transientsolve(blocked, (0.0, 0.3e-9); record = :phases, kw...)
    bquarter = transientsolve(blocked, (0.0, 0.3e-9); dt = 0.5e-12, saveevery = 4, rtol = 1e-12, atol = 1e-14)
    @test maximum(abs, brec.voltage .- bquarter.voltage) < 1e-6*maximum(abs, bquarter.voltage)
    bcurrents = [probe(t, k) for k in 1:2, t in brec.times]
    bweights = [cospi(2*0.9e9*t + k) for k in 1:2, t in brec.times]
    @test sum(bweights .* transienttangent(brec, bcurrents).outgoing) ≈ sum(transientadjoint(brec, bweights).currents .* bcurrents) rtol=1e-10
end
