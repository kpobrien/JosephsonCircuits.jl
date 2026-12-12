# Defining a circuit

A [`Circuit`](@ref) contains named component instances and their
connections. Use a netlist for a circuit with named nodes, or connection
groups to connect terminals directly. Both forms produce the same circuit
model and can be mixed across a hierarchy.

## The netlist form

Each entry is `(name, nodes..., component)`. The node arguments follow the
component's terminal order. Instance names can be symbols or strings;
node names can also be integers. Node `0`, `"0"`, or `Ground` is ground.
Entries naming the same node are connected.

```@example circuit
using JosephsonCircuits
R, Cc, Lj, Cj = 50.0, 100e-15, 1000e-12, 1000e-15
circuit = Circuit([
    (:p1, 1, 0, Port(1; Z0 = R)),
    (:cc, 1, 2, Capacitor(Cc)),
    (:jj, 2, 0, JosephsonJunction(Lj)),
    (:cj, 2, 0, Capacitor(Cj)),
])
nothing # hide
```

The example is a JPA: a port couples through `cc` to a junction shunted by
`cj`. Component values use SI units. `JosephsonJunction(Lj)` takes its
small-signal inductance; [`IctoLj`](@ref) converts a critical current to
that inductance.

## Ports and sources

`Port(1; Z0=50.0)` identifies port 1 and supplies a matched 50 Ω external
termination across its two terminals. It does not connect either terminal
to ground unless the circuit does so. An extra resistor across the port is
an additional load, with its own internal noise; one of the port's own
`Z0` warns, since it is usually a termination written twice.

Use `termination=nothing` when the port should add no physical loading.
This is a current-source and impedance-probe boundary, with a different
reflection interpretation; see [`Port`](@ref). Transient noise baths
require matched port terminations.

Drive amplitudes belong to the analysis. HB uses Fourier coefficients;
`TransientSource` uses instantaneous current. A port source injects its
current into the port's first (positive) terminal. A
[`CurrentSource`](@ref) component drives its constant current through
itself from its first terminal to its second: it draws the current from
the node at its first terminal and delivers it to the node at its second,
the opposite sense of a port source. A port and a `CurrentSource` written
on the same nodes in the same order therefore drive in opposite senses.
See [current conventions](conventions.md#Current-amplitudes). Harmonic
balance solves a circuit holding a nonzero `CurrentSource` only with
`dc = true`, whose zero frequency mode it drives.

## The connection-group form

A connection group lists terminals that share a net. `(instance, number)`
selects a terminal; `Ground` can occur directly in a group or as a named
component. Continuing the setup above:

```@example circuit
connected = Circuit(
    [:p1 => Port(1; Z0 = R), :cc => Capacitor(Cc),
     :jj => JosephsonJunction(Lj), :cj => Capacitor(Cj), :gnd => Ground()],
    [[(:p1, 1), (:cc, 1)],
     [(:cc, 2), (:jj, 1), (:cj, 1)],
     [(:p1, 2), (:jj, 2), (:cj, 2), (:gnd, 1)]])
# Both descriptions give the same reflection coefficient.
a = hblinsolve([2pi*4e9], circuit; keyedarrays = false)
b = hblinsolve([2pi*4e9], connected; keyedarrays = false)
@assert isapprox(a.S, b.S; rtol = 1e-12)
nothing # hide
```

Use this form when connections are easier to express through component
interfaces than through node names. [`Net`](@ref)`(name, endpoints)` is a
group with a name, which diagnostics and outputs carry.

## Mutual inductors

A mutual-inductor entry names two inductor instances rather than nodes:

```@example mutual
using JosephsonCircuits
coupled = Circuit([
    (:p1, 1, 0, Port(1)),
    (:l1, 1, 0, Inductor(1e-9)),
    (:l2, 2, 0, Inductor(2e-9)),
    (:p2, 2, 0, Port(2)),
    (:k1, :l1, :l2, MutualInductor(0.9)),
])
nothing # hide
```

For positive coupling, currents entering the first terminal of each
inductor add flux to both. Reversing one inductor's terminals, or changing
the sign of the coefficient, reverses the coupling orientation.

## Subcircuits

Give a circuit a `pins` interface to use it as a component. Each interface
pin maps to a terminal of an internal instance. A netlist instance lists
the external nodes in the declared pin order.

```@example subcircuit
using JosephsonCircuits
cell(Lj, Cj, Cg) = Circuit([
    (:jj, 1, 2, JosephsonJunction(Lj)),
    (:cj, 1, 2, Capacitor(Cj)),
    (:cg, 1, 0, Capacitor(Cg)),
]; pins = [1 => (:jj, 1), 2 => (:jj, 2)])

line = Circuit([
    (:p1, 1, 0, Port(1)),
    (:cell1, 1, 2, cell(1e-9, 50e-15, 40e-15)),
    (:cell2, 2, 3, cell(1e-9, 50e-15, 40e-15)),
    (:cell3, 3, 4, cell(1e-9, 50e-15, 40e-15)),
    (:p2, 4, 0, Port(2)),
])
compiled = compile(line)
nothing # hide
```

A subcircuit can also group its pins into two-terminal wave ports,
`ports = [:in => (1, 3), :out => (2, 3)]`, whose negative pin may be
`Ground`. Among the connections of the circuit that uses it, a pair
`(:a, :out) => (:b, :in)` joins two such ports, signal to signal and
reference to reference; between components without ports a pair is a
two-element group. Where a key names both a pin and a port, write
[`PortRef`](@ref)`(:a, 1)` or [`PinRef`](@ref)`(:a, 1)`.
[`Interface`](@ref)`(; pins, ports)` is the positional form of the `pins`
and `ports` keywords.

Repeated instances can share one subcircuit definition. Elaboration
flattens the hierarchy and qualifies internal names by their instance
paths. The [JTWPA](recipes/traveling-wave.md) and
[snake amplifier](recipes/lesa.md) examples use this pattern at larger
scales.

## Component values and design parameters

A component value can be a number or a name such as `:Lj`. Supply a
dictionary of the names' values when solving. A value derived from others
is computed in Julia, by a function of the design parameters which returns
the values, and the [design sensitivities](recipes/sensitivities.md)
differentiate that function. With Symbolics loaded,
[`symbolicmatrices`](@ref) gives the circuit's matrices with the names
left as variables:

```julia
julia> using JosephsonCircuits, Symbolics

julia> jpa = Circuit([
           (:p1, 1, 0, Port(1; Z0 = :R)),
           (:cc, 1, 2, Capacitor(:Cc)),
           (:jj, 2, 0, JosephsonJunction(:Lj)),
           (:cj, 2, 0, Capacitor(:Cj)),
       ]);

julia> m = symbolicmatrices(jpa);

julia> Matrix(m.Cnm)
2×2 Matrix{Num}:
  Cc      -Cc
 -Cc  Cc + Cj

julia> m.Gnm[1, 1], m.Ljb[2]
(1 / R, Lj)
```

Frequency-domain analyses also accept complex values and
[`FrequencyDependent`](@ref) closures. The callable receives nonnegative
angular frequency in rad/s; negative-frequency modes use conjugate
symmetry. For example, a simple frequency-dependent impedance is:

```@example values
using JosephsonCircuits
wc = 2pi*10e9
load = Resistor(FrequencyDependent(w -> 50.0*(1 + im*w/wc)))
nothing # hide
```

Such a value is not automatically a causal time-domain realization. Use
explicit circuit elements or a [rational scattering model](scattering.md)
for transient simulation. A value written as
`FrequencyDependent(LaplaceResponse(s -> ...))` also gives
[`hbstability`](@ref) its Laplace-domain continuation, which a function of
real frequency alone does not have.

## Nonlinear elements and their current-phase relations

A [`JosephsonJunction`](@ref) uses `I(φ) = (phi0/Lj)*sin(φ)`, where `φ`
is reduced branch flux and `phi0` is the reduced flux quantum.
[`NonlinearInductor`](@ref) takes a [`PolynomialCPR`](@ref) in place of
the Josephson `sin`; another callable is refused when the circuit is
compiled. The inductance sets the current scale; the relation has unit
slope at zero.

```@example cpr
using JosephsonCircuits
# An effective asymmetric relation with quadratic and cubic terms.
element = NonlinearInductor(1e-9, PolynomialCPR([1.0, 0.3, -1/6]))
nothing # hide
```

[`PolynomialCPR`](@ref) represents `f(φ) = c[1]*φ + c[2]*φ^2 + ...`,
with `c[1]=1`. The current runs through the element from its first
terminal to its second and `φ` is the phase of the first against the
second, so a relation with terms of even degree is oriented: writing the
terminals the other way round gives `-f(-φ)`. It can approximate a biased
SNAIL, a SQUID, a kinetic inductor, or a junction array over a specified
phase range. For example,
`N` identical series junctions have normalized relation `N*sin(φ/N)`;
expand that relation to obtain a local polynomial approximation.

For a kinetic inductor with differential inductance
`L(I)=L0*(1+I^2/Istar^2)`, the expansion through fifth order is
`[1, 0, -(IL/Istar)^2/3, 0, (IL/Istar)^4/3]`, where `IL=phi0/L0`.

Check two approximations independently:

1. Keep the simulated phase within the range where the fitted relation is
   physically meaningful. Polynomial extrapolation can predict unphysical currents.
2. Refine the Fourier grids or time step. A degree-`d` polynomial can
   expand the Fourier support of its input phase by a factor of `d`;
   a sine also generates higher harmonics. The drive frequency alone does
   not determine the required grid.

Both solvers use the chosen relation and its derivatives for the
nonlinear response, linearization, and sensitivities.

## Supported analyses

| Representation | Harmonic balance | Transient simulation |
|---|---|---|
| Real constant R, C, L, mutual inductors, junctions, polynomial CPRs | Supported | Supported; initial algebraic constraints must hold |
| Constant `CurrentSource`, ports | Supported; `dc = true` for a nonzero source | Supported; a `TransientSource` naming the source replaces its constant |
| Complex or frequency-dependent lumped values | Supported; an inductance must be real at zero frequency with `dc = true` | Use a causal circuit or block realization instead |
| Constant real scattering matrix | Supported | Supported |
| Tabulated, Touchstone, or callable scattering data | Supported within the provider's domain | Fit a rational model first |
| Rational scattering realization | Supported | Supported |
| Pumped `LinearizedScattering` | Supported subject to its excitation restrictions | Fit with `RationalScattering` |
| Ideal `TransmissionLine` | Supported | Delay at least one step |

Noise calculations have additional restrictions. In particular, noise
outputs for lossy mutually coupled inductors are rejected; an S-only
frequency-domain calculation does not supply a noise model for that loss.
Transient noise requires a passive equilibrium prehistory and supported
baths. See [quantum noise in time](transientnoise.md).

## Storage and compilation

For a generated circuit, use vectors of entries or connection groups.
Component types may differ, so a heterogeneous description is normal.
Compilation gathers values into concrete numerical arrays for the solver;
the entire topology need not be encoded in a Julia tuple type.

The connection-group constructor retains the supplied collections.
Subsequent elaboration observes edits to them. A compiled circuit or solver
cache represents a compiled structure: rebuild it after changing topology.
For repeated value changes, use the [cache interface](performance.md).

The [implementation notes](implementation.md#Circuit-compilation) describe
parsing, hierarchy reuse, and storage. Custom interface keys must obey
Julia's `isequal`/`hash` contract.

### Interface changes

See [migration](migration.md) for code written for v0.5.4: tuple
netlists, symbolic values, node order, and frequency-dependent
expressions.

## Scattering blocks, transmission lines and fitted data

The [scattering-block guide](scattering.md) covers construction, fitting,
delays, pumped devices, and noise contracts with separate examples.

## Noise models and temperatures

Ports, internal losses and scattering blocks take the temperatures and
noise models of the
[temperature table](conventions.md#Noise-normalization-and-temperature);
[noise at the ports](portnoise.md) works through warm ports and a readout
chain.
