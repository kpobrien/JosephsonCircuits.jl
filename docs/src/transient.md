# Transient simulation

[`transientsolve`](@ref) integrates the circuit equations under prescribed
current waveforms. Use it for pump turn-on, pulses, depletion, and drives
whose many independent tones make a harmonic grid impractical. The tangent
and adjoint calculate incremental responses about the recorded trajectory.

## Example

This one-port junction circuit is driven by a smooth pump and a smaller
signal. The source returns instantaneous current in amperes; the pump and
signal frequencies `wp` and `ws` are angular, in rad/s, as every frequency
the package takes.

```@example transient
using JosephsonCircuits
circuit = Circuit([
    (:P1, 1, 0, Port(1; Z0 = 50.0)),
    (:C1, 1, 0, Capacitor(1e-12)),
    (:Lj1, 1, 0, JosephsonJunction(1e-9)),
])
wp, ws = 2pi*3e9, 2pi*1.1e9
rise(t) = t <= 0 ? 0.0 : t >= 2e-9 ? 1.0 : sinpi(t/4e-9)^2
drive(wp, ws) = t -> 0.12e-6*rise(t)*cos(wp*t) + 2e-9*rise(t - 2e-9)*cos(ws*t)
problem = transientproblem(circuit; sources = [TransientSource(1, drive(wp, ws))])
solution = transientsolve(problem, (0.0, 8e-9); dt = 2e-12)
@assert all(isfinite, solution.voltage) # hide
(size(solution.voltage), last(solution.times))
```

Rows are the ports in the order of their numbers, `problem.ports`,
whatever order the circuit lists them in; columns are saved times in
seconds.
The main outputs are:

| Field | Meaning |
|---|---|
| `voltage` | Port voltage, V |
| `incident`, `outgoing` | Instantaneous real power waves, `sqrt(W)` |
| `times` | Saved sample times, s |
| `stats` | Solver work and convergence statistics |
| `finalflux`, `finalrate` | Scaled final state arrays; use `transientstate(solution)` to continue |

For a matched termination `R`, a sinusoidal Norton current of peak
amplitude `Ipeak` launches available power `Ipeak^2*R/8`. The same pump's
HB coefficient is half its peak amplitude; see [conventions](conventions.md).

`TransientSource("I1", waveform)` replaces the constant value of a named
`CurrentSource`. Multiple waveforms on the same target sum. Sources into
a subnetwork that no element connects to ground must balance: the solve
refuses a net current into it, which would have no path back, and
accepts sources whose currents cancel, such as two of one waveform, one
into the subnetwork and one out of it. Source
functions must return finite real values and be deterministic: response
calculations and checkpoint replay evaluate them again. The solver calls
them on the host at every step of every condition, so build them as
closures over their values, as `drive(wp, ws)` does above: a drive that
reads untyped, non-constant global variables can allocate at every call.

## Choosing the rule, the step and the record

### Stepping rule

| Method | Nominal differential order | Practical use |
|---|---:|---|
| `LobattoIIIA()` | 4 | Default; stiffly accurate without damping; blocks, lines, batched conditions and the device |
| `WRspice()` | — | Independent cross check through WRSPICE |

Lobatto IIIA does not damp: a resolved lossless oscillation keeps its
amplitude, and a step's multiplier grows exactly where the mode does.
Its error is a phase error, a resonance at angular frequency `ω` shifted
by about `ω (ω Δt)^4/720`, `2e-6` of `ω` at 31 steps per period
(`ω Δt = 0.2`) and `9e-5` at 13 (`ω Δt = 0.5`); near a gain threshold a
small shift can still change an amplifier's gain strongly. Choose `dt`
so that the shift stays well inside the narrowest linewidth the record
resolves, `ω Δt <= (7.2/Q)^(1/4)` keeping it within a hundredth of a
linewidth for a mode of quality factor `Q`. The rule does not damp a
mode the step does not resolve either: a drive that switches on
abruptly excites every fast mode of the circuit, the leakage mode of a
tightly coupled transformer among them, and they ring for the rest of
the record. Ramp the drive over several steps or choose a step that
resolves the edge; a transformer coupled to the precision of the design
is exact with `k = ±1`.

A node direction with neither capacitance nor conductance, such as a
junction or an inductor driven by a current source with no shunt
capacitor, has its flux fixed by an algebraic equation at every stage,
but its rate, the voltage reported there, enters no equation: it is
taken from the fluxes, the derivative of the cubic through the flux at
the last two grid points and at the step's two stages, third order. Its
error falls eight times when `dt` halves, where the fluxes and every
other voltage approach sixteen. The problem's `algebraic` field lists
these directions; check the convergence of a voltage read on one by
halving `dt`, or add the capacitance or the termination the device has.
Where a transmission line's port reaches such a direction, its waves
read the rate, and the rate stays the rule's endpoint rate, carried from
step to step with a multiplier of one: it carries the Newton tolerance
of every step, so a voltage read there moves with `rtol` and `atol` as
well as with `dt`. Tighten them when that voltage matters.

`method = WRspice()` writes the problem as a WRSPICE netlist, runs it,
and reads the port traces back as a solution, for demodulation and I/Q.
It takes circuits without scattering blocks, with sinusoidal junctions
only, from the zero state, on the host, with `record = :ports` or
`:phases`. Its solution carries no final state, and the tangent, the
adjoint and the noise need a solution of the package's own rule.

### Time step and output sampling

For the native integrators, `dt` is the maximum step. The grid takes the
fewest equal steps no longer than `dt` that end on the final time, and
`solution.dt` is that step. There is no adaptive temporal-error control.
`rtol` and `atol` control the nonlinear residual at each step, not the
discretization error. Each row, the current balance of a node, converges
to `atol` plus `rtol` times the magnitudes of the currents it sums, a
capacitor's on the difference of the rates of the nodes it joins and an
inductor's on the difference of their fluxes, so a weak signal converges
relative to itself, two nodes a large capacitor ties are held to
their own capacitance to ground, and the flux a floating part of the
circuit sits at loosens nothing; on a node that also carries a bias, the
bias sets the row's scale, and `rtol` must be lowered by the ratio of the
bias to the signal. `atol` is in scaled units, a current of
`atol*phi0/Lscale`; lower it for a weaker drive. Every step takes at
least one Newton correction, so a signal below `atol` is still solved to
the first order of the linearized step rather than extrapolated.

With `WRspice()`, the same grid, of step `solution.dt`, is the one the
sources are sampled on and the output is printed on. WRSPICE integrates
with adaptive internal steps, and `rtol` and `atol` do not apply;
`WRspice(dphimax = ...)` sets the largest junction phase change of an
internal step. Check the quantities
of interest against both the sampling interval and that bound.

Repeat with `dt/2` and compare the quantities you need: amplitudes, phases,
weak products, and pulse energy. Resolve generated harmonics and circuit
resonances, not only the applied drives. Align discontinuities with the
grid where possible; a smooth turn-on generally requires fewer high
frequencies to resolve.

Under the native integrators, `saveevery` decimates saved samples without
changing the integration grid and always preserves the endpoints. It
applies no anti-alias filter. The saved times are uniform when the number
of steps is a multiple of `saveevery`; otherwise the last interval is
shorter, and the I/Q and quantum measurement plans, which require uniform
times, refuse the record. With `WRspice()`, WRSPICE prints every
`saveevery` steps of the grid, `saveevery*solution.dt` apart, and the
number of steps must be divisible by `saveevery`. Either way the saved
rate must still resolve anything you demodulate later.

### Recording level

| `record` | Use | Stored trajectory |
|---|---|---|
| `:ports` | Port waveforms and continuation | Default; port traces and endpoint states |
| `:phases` | Tangent, adjoint, and noise about a nonlinear trajectory | Junction phases at every integration step |
| `:states` | State inspection and state-dependent component derivatives | Full flux/rate history as well as phases |
| `:checkpoints` | Response calculations on long records | States at checkpoints, with intermediate steps replayed |

The last three require `saveevery=1`. `checkpointevery` chooses the
spacing of the checkpoints. They reduce
stored state history, while port traces and some input/output arrays still
grow with the record length. See [memory and replay](performance.md#Transient-records-and-reuse).

## Supported circuits and the initial state

The [support table](circuits.md#Supported-analyses) distinguishes component
representations. Real constant lumped elements work directly. Constant
real scattering blocks, rational blocks, fitted pumped blocks, and ideal
transmission lines step in time. General complex or
frequency-dependent component values need a causal time-domain model.

The default initial state is zero. Use [`transientstate`](@ref) to supply
node fluxes in webers and node voltages in volts, in compiled node order.
It constructs the scaled state and the associated auxiliary coordinates.
The solver checks the initial algebraic constraints; it does not search
for an operating point or project an inconsistent initial state.

A perfectly coupled pair of inductors, `MutualInductor(1.0)` or
`MutualInductor(-1.0)`, constrains its fluxes, `φ₂ = ±√(L₂/L₁) φ₁` for a
pair, and a nonzero initial state must meet that constraint. The current
along the null vector of the inductance matrix is not set by any flux:
the solver reads it from the node equations at the start and at every
recorded state, through a node without capacitance where one determines
it, else through the accelerations the capacitors give.

For example, a resistor driven by nonzero current at the first sample
needs its initial voltage supplied. A shunt capacitor can instead begin
charging from zero. The [amplitude example](conventions.md#Check-the-convention-on-a-resistor)
shows an explicitly initialized resistor.

To continue a solve, keep the full state:

```@example transient
continued = transientsolve(problem, (8e-9, 9e-9); dt = 2e-12,
    initialstate = transientstate(solution))
@assert all(isfinite, continued.voltage) # hide
nothing # hide
```

With transmission lines this includes the required prehistory; with
rational blocks it includes the internal states. At a different time step,
line history is read through the line interpolation. No public function
converts a harmonic balance operating point to a transient state; start
from rest and ramp the drive.

## Demodulate a port trace

[`transientdemodulate`](@ref) returns a complex peak amplitude at an
angular frequency in rad/s, here the signal's `ws`. Continuing the example
above:

```@example transient
window(t) = 4e-9 <= t <= 8e-9 ? sinpi((t - 4e-9)/4e-9)^2 : 0.0
amplitude = transientdemodulate(solution, 1, ws;
    quantity = :outgoing, window)
@assert isfinite(amplitude) # hide
nothing # hide
```

A smooth window reduces leakage from a strong pump. It does not separate
arbitrarily close tones: their separation also sets the required
observation time. The result above includes the response to both applied
drives; use a tangent calculation to isolate an incremental probe.

[`transientiqplan`](@ref) plans causal sliding I/Q measurements of port
traces: carriers in rad/s, a Hann or rectangular window of `duration`,
and a `stride`. `transientiq(plan, solution.outgoing)` returns one complex
peak phasor per carrier and complete window, reported at `plan.times`,
the windows' right edges, or at `plan.centertimes`, corrected for the
delay; `transientiq!` writes into an array. [`transientiqvjp!`](@ref) is
its exact transpose: placed on the outgoing rows, its result is the
`weights` of an I/Q objective for `transientadjoint`.

## Tangent and adjoint of the recorded steps

The tangent propagates a small change to the drive about the entire
trajectory, including the pump, signal, and depletion. The adjoint gives
the derivative of a selected output objective with respect to the drives.
This example checks their transpose identity:

```@example transient
recorded = transientsolve(problem, (0.0, 2e-9); dt = 2e-12, record = :phases)
deltacurrent = zeros(size(recorded.voltage))
deltacurrent[1, :] .= 1e-9 .* sin.(2pi*1.8e9 .* recorded.times)
response = transienttangent(recorded, deltacurrent)

weights = zeros(size(recorded.outgoing))
weights[1, end] = 1.0   # final outgoing wave at port 1
adj = transientadjoint(recorded, weights; quantity = :outgoing)
forward = sum(weights .* response.outgoing)
reverse = sum(adj.currents .* deltacurrent)
@assert isapprox(forward, reverse; rtol = 1e-8, atol = 1e-15)
(forward, reverse)
```

For an integral objective, include quadrature weights in `weights`.
Use separate real and imaginary objectives for a complex demodulation.
`adj.initialflux` and `adj.initialrate` describe sensitivity to the initial
scaled state; blocks and lines have additional state contributions.

Port numbers or component names select drive targets. A trailing array
dimension carries several tangent directions or adjoint objectives through
the same step factorization. The derivatives are exact for the discretized
equations to the response-solve tolerances; refine `dt` to check physical
accuracy.

A tangent's currents into a subnetwork that no element connects to
ground must cancel, as the sources' must, and are refused otherwise. An
adjoint's derivative along one source into such a subnetwork depends on
which node the solver takes as the subnetwork's flux reference: only
combinations of the targets whose currents cancel there mean anything,
such as the sum along two sources of one waveform, one into the
subnetwork and one out of it. A target that no such combination includes
is refused.

### Component sensitivities

[`transientsensitivity`](@ref) differentiates port responses with respect
to relative changes of named `C`, `L`, `R`, and `Lj` values, junctions and
nonlinear inductors among them, with numeric values and no mutual
coupling. A port's termination is named after its port, as
`"P1/termination"`. For `p -> r*p`,
it returns the derivative at `r=1`. `transientadjoint(...; components=...)`
contracts the same derivatives against the objective.

```@example transient
states = transientsolve(problem, (0.0, 2e-9); dt = 2e-12, record = :states)
sensitivity = transientsensitivity(states, ["Lj1", "C1"])
adj_components = transientadjoint(states, weights; quantity = :outgoing,
    components = ["Lj1", "C1"])
@assert isapprox(sum(weights .* sensitivity.outgoing[:, :, 1]),
    adj_components.sensitivity[1]; rtol = 1e-8, atol = 1e-15)
nothing # hide
```

Capacitor, inductor, and resistor derivatives require states or checkpoint
replay; junction derivatives can use the phase record. Changing a port
termination also changes its wave normalization, which is included in the
derivative.

## Many drive conditions as one solve

Rebind the waveforms of a compiled problem to simulate several drive
conditions. The topology, driven targets, and
sources left constant must be the same; only the waveforms differ.

```@example transient
base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
pump(Ipeak, wp) = t -> Ipeak*rise(t)*cos(wp*t)
problems = [transientproblem(base; sources = [TransientSource(1, pump(a, wp))])
    for a in (0.04e-6, 0.08e-6, 0.12e-6)]
batch = transientsolve(problems, (0.0, 2e-9); dt = 5e-12, record = :phases)
member = batch[2]
size(batch.voltage)   # port, time, condition
```

A member is an ordinary solution for demodulation, responses, or noise,
and `batch[js]` a batch of views. Batched responses put the condition
dimension last. Each condition retains its own stiffness, factorization,
convergence check, and initial state. On the host the conditions are split
across Julia's threads, and the split changes no result.

Pass `reuse = TransientReuse()` to successive solves, tangents, adjoints,
sensitivities and noise calculations of one compiled circuit at one step,
rule and backend: it keeps the scaled system, the step factorization and
the responses' workspaces, and another circuit, step, rule or backend
replaces what it holds. A reuse serves one solve at a time. See
[performance](performance.md) for CPU/GPU tradeoffs.

## Diagnose a failed solve

The [biased-junction example](recipes/dc.md#Initialize-a-biased-junction-in-time)
constructs a consistent state and demonstrates the error from an
inconsistent zero initialization. An initial-state `ArgumentError` occurs
before time integration; it is different from a failed timestep.

Under each factorization,
[`JosephsonCircuits.TransientStepError`](@ref)
identifies the failed step, its time in seconds, the original batch
condition indices, and the cause:

| Cause | Meaning | What to check |
|---|---|---|
| `:newton` | The implicit solve of the step did not converge | Reduce `dt`, smooth sharp drives, inspect the operating regime, and increase `iterations` if residuals are making progress |
| `:pivot` | A pivot of the static sequence of `BatchedLUFactorization()`, passed explicitly, was zero, not finite, or grown past KLU's refactorization bound (step zero at the initial state) | Factorize with `CUDSSFactorization()`, which pivots, or leave `factorization` to its default, which moves the condition to cuDSS |

Do not relax tolerances merely to suppress a failure: inspect the result
under timestep and tolerance refinement.

This diagnostic pattern keeps the failing conditions visible while
propagating the error to the caller:

```julia
try
    transientsolve(problems, (0.0, 2e-9); dt = 5e-12)
catch err
    if err isa JosephsonCircuits.TransientStepError
        @error "Transient integration failed" step = err.step time = err.time conditions = err.conditions cause = err.cause
        # Rerun a reported member independently with a smaller timestep:
        # transientsolve(problems[first(err.conditions)], (0.0, 2e-9); dt = 2.5e-12)
    end
    rethrow()
end
```

A thrown batch solve does not return a partial solution. `conditions`
reports failures at that step; it does not certify that the other members
would complete the whole record. Preserve each member's initial state and
source waveform when reproducing its failure independently.

## Scattering blocks, transmission lines and fitted data

See [scattering blocks](scattering.md) for complete fitting examples,
reference-plane delays, and pumped-block restrictions. In an initial state,
`linecurrents` sets line DC currents; `waves` and `blockstates` hold the
line and rational-block state. A noise calculation additionally requires
an equilibrium prehistory.

## GPU execution

See [GPU execution](performance.md#GPU-execution). The solution arrays stay
on the backend. `transientdemodulate` downloads the selected port trace;
`Array(solution.outgoing)` explicitly downloads all outgoing traces.

On a device the stage matrices factorize with
`BatchedLUFactorization()` by default: every condition of a batch
together, with batched kernels on a pivot sequence chosen once for the
circuit. A condition at which a pivot of that sequence vanishes or
grows past KLU's refactorization bound later moves to cuDSS, which pivots, and continues there, the other conditions
unaffected; its `stats.recoveries` is one and `stats.recoverystep` the
step it moved in. With `factorization = BatchedLUFactorization()` passed
explicitly the solve stops with cause `:pivot` instead.
`factorization = CUDSSFactorization()` pivots throughout, in uniform
batches of up to 32 conditions. The
tangent, the adjoint and the noise factorize their stage pairs with the
solve's default too, a run of steps together,
which the record fixes ahead of the solves, and with cuDSS where
`factorization = CUDSSFactorization()` is passed to them. Build
measurement plans on the solution's backend,
`transientquantumplan(...; backend = CUDABackend())`, and likewise
`transientiqplan`; the noise's stationary solves run on the host.

## A Josephson transmission line with ten pulsed signals

The [ten-tone line recipe](recipes/transient-line.md) constructs a small
junction line and measures transmitted tones, an idler, and a third
harmonic in a smooth time window.

## A JPA against WRspice at the signal frequency

The [JPA comparison](recipes/transient-wrspice.md) evaluates the
small-signal reflection by tangent propagation and compares it with HB and
WRspice, both after settling and during pump turn-on.
