# Migrating from v0.5.4

This page lists what changes for code written for v0.5.4, the last
registered release, and what to write instead. A deprecated form still
runs and prints a warning naming its replacement. A removed function
fails; a removed keyword of the solvers warns and is ignored.

## At a glance

| v0.5.4 | This release | What to change |
|---|---|---|
| Julia 1.10 or later | Julia 1.11 or later; device kernels written with KernelAbstractions 0.9 or 0.10 | Update Julia; on 1.10, Pkg keeps v0.5.4. For CUDA.jl, see [KernelAbstractions versions](performance.md#KernelAbstractions-versions) |
| `@variables`, `@syms`, `@register_symbolic`, `Num` and `Symbolics` exported | Symbolics is an optional extension | Add Symbolics to the environment and load it, or name values by symbols; see [symbolic values](#Symbolic-values) |
| Netlists of `(name, node1, node2, value)` tuples, a resistor across each port | [`Circuit`](@ref) of typed components; a [`Port`](@ref) owns its termination | Deprecated; see [netlists](#Tuple-netlists-and-port-terminations) |
| A `K` entry couples with the sign of each inductor's orientation in the circuit graph | With the sign of the order each inductor's nodes are written, the dot convention of [`MutualInductor`](@ref) | Write each coupled inductor's earlier node first for v0.5.4's couplings; see [netlists](#Tuple-netlists-and-port-terminations) |
| An `I` entry has no effect | A [`CurrentSource`](@ref), which drives the zero frequency mode | Remove it for v0.5.4's result; see [netlists](#Tuple-netlists-and-port-terminations) |
| `parsecircuit`, `parsesortcircuit` | Removed | [`compile`](@ref) |
| `calccircuitgraph` | Removed | `compile(circuit).topology` |
| `calcqe`, `calcqe_S_Cnoise`, `calccm`, `calcCnoise(S, Snoise)` | Removed | The `QE` of a solution for the first two, its `CM` and its `Cnoise` (`returnQE`, `returnCM`, `returnCnoise`); see [outputs](#Outputs) |
| Nodes ordered as numbers | A typed circuit orders node names as strings | `compile(circuit; sorting = :number)`; see [node order](#Node-order) |
| `symfreqvar` | [`FrequencyDependent`](@ref) | Deprecated |
| `ftol`, `switchofflinesearchtol`, `alphamin`, `maxharmonics`, `maxpumpharmonics` | `rtol`; the others are ignored | Deprecated; see [keywords](#Solver-keywords) |
| `returnZ` and its three relatives, the `Z` outputs | Removed | Convert `S` with `StoZ` |
| Newton's method with a KLU factorization | [`NewtonKrylov`](@ref) | `method = Newton()` for the direct method |
| `KLUfactorization`, `LUfactorization`, `QRfactorization` | [`KLUFactorization`](@ref JosephsonCircuits.KLUFactorization), [`LUFactorization`](@ref JosephsonCircuits.LUFactorization), [`QRFactorization`](@ref JosephsonCircuits.QRFactorization) | Renamed, public and not exported (LinearSolve.jl exports the same names): write them qualified, `JosephsonCircuits.KLUFactorization()`; the old names are deprecated |
| Noise covariances with the vacuum at one | Symmetrized, the vacuum at one half | Halve covariances written for v0.5.4; see [noise](#Noise-in-quanta) |
| `Snoise` | Its entries between modes of opposite frequency sign negated | See [noise](#Noise-in-quanta) |
| Harmonic balance drives a port's source into the terminal whose node sorts later | Into the port's first terminal, as the transient does | A port written ground first, or a floating one whose first node sorted first in v0.5.4's node order: negate the source for v0.5.4's operating point; see [solvers](#Solvers) |
| `hblinsolve` linearizes the circuit given about any operating point | It refuses one solved for other equations, or for the same circuit with its components in another order | Solve the circuit's own operating point; see [solvers](#Solvers) |
| `wrspice_input_transient` and `wrspice_input_ac` in Hz; `wrspice_input_ac` drives the first of `portnodes`, its phase in radians | rad/s; `wrspice_input_ac` drives the second of `portnodes`, its phase in degrees | Multiply by `2pi`; swap `portnodes` for v0.5.4's sign; see [SPICE](#SPICE-inputs) |
| `phi0` of CODATA 2014, `Phi0` rounded to ten digits | Both from the exact SI `h` and `e` | Results move by about 1e-8 of themselves; see [constants](#Physical-constants) |
| `autonne_takagi` of a real matrix returns `(Λ, M)`, `Λ` increasing | `(Λ, W)`, `Λ` decreasing | See [decompositions](#Quantum-optics-decompositions) |

## Symbolic values

v0.5.4 exported `@variables`, `@syms`, `@register_symbolic`, `Num` and
the module `Symbolics`, and its examples began with
`@variables R Cc Lj Cj`. The package no longer depends on Symbolics, so
after `using JosephsonCircuits` alone `@variables` is undefined, and
`using Symbolics` fails in an environment which held it only as the
package's dependency. Add Symbolics to the environment and load it beside
the package, which supports it as an extension:

```julia
import Pkg; Pkg.add("Symbolics")
using JosephsonCircuits, Symbolics
@variables Lj Cc Cj
```

or write the values without it. A symbol names a value, which the
definitions passed to the analysis give; a value derived from others is
computed in Julia and given as the number it comes to:

```@example migration
using JosephsonCircuits
circuit = Circuit([
    (:p1, 1, 0, Port(1; Z0 = 50.0)),
    (:cc, 1, 2, Capacitor(:Cc)),
    (:jj, 2, 0, JosephsonJunction(:Lj)),
    (:cj, 2, 0, Capacitor(:Cj)),
])
defs = Dict(:Lj => 1000e-12, :Cc => 100e-15, :Cj => 1000e-15)
ws = 2pi .* [4.6e9, 4.7e9, 4.8e9]
sol = hblinsolve(ws, circuit, defs)
nothing # hide
```

[`symbolicmatrices`](@ref), the expressions of a netlist file read by
`import_netlist` and the symbolic frequency variable `symfreqvar` compute
with Symbolics, which is loaded for them, as v0.5.4 had it loaded;
`symbolicmatrices` writes a value given as a symbol as the Symbolics
variable of that name.

## Tuple netlists and port terminations

A v0.5.4 netlist, such as the JPA of its README,

```julia
@variables R Cc Lj Cj
circuit = [
    ("P1","1","0",1),
    ("R1","1","0",R),
    ("C1","1","2",Cc),
    ("Lj1","2","0",Lj),
    ("C2","2","0",Cj)]
circuitdefs = Dict(Lj => 1000.0e-12, Cc => 100.0e-15, Cj => 1000.0e-15, R => 50.0)
```

still runs, with a deprecation warning, in `hbsolve`, `hbnlsolve`,
`hblinsolve`, `numericmatrices`, `symbolicmatrices` and `exportnetlist`,
and `Circuit(circuit, circuitdefs)` converts it. Its component types
follow the name prefixes, and a port's reference impedance is the
resistor across it, which the port adopts as its termination. The same
circuit in typed components is the circuit of the
[previous section](#Symbolic-values), or with numbers:

```@example migration
jpa = Circuit([
    (:p1, 1, 0, Port(1; Z0 = 50.0)),
    (:cc, 1, 2, Capacitor(100e-15)),
    (:jj, 2, 0, JosephsonJunction(1000e-12)),
    (:cj, 2, 0, Capacitor(1000e-15)),
])
nothing # hide
```

`Port(1; Z0 = 50.0)` owns a matched 50 Ω termination, so the resistor
goes: kept, it would be a second load across the port, with noise of its
own. Keep the resistors that model dissipation in the device. A tuple
netlist file, read and written by `import_netlist` and `export_netlist`,
is deprecated with the format.

A `K` entry couples the two inductors it names with the sign of the dot
convention of [`MutualInductor`](@ref): with a positive value, currents
entering the node written first in each inductor's entry aid. v0.5.4
took the sign from the orientation its circuit graph gave each inductor,
from the earlier of its nodes in the node order (ground first, then by
number unless `sorting` said otherwise) to the later, whatever order the
entry wrote them in, so the coupling did not follow the netlist as
written. A netlist which writes one of two coupled inductors with its
earlier node first and the other with its later node first now couples
them with the opposite sign, without a warning: series inductors which
aided may oppose, and a flux bias through the coupling reverses. Write
each coupled inductor with its earlier node first, or each with its later
node first, to reproduce v0.5.4's result. The flux bias example of
v0.5.4's `hbnlsolve` docstring is such a netlist:

```julia
("L1","1","0",:Lm), ("K1","L1","L2",:K1), ("L2","2","3",:Lm)
```

couples `L1` and `L2` with the opposite sign to v0.5.4's, and its static
fluxes at nodes 2 and 3 change sign; written `("L2","3","2",:Lm)`, it
gives v0.5.4's result. The impedance-engineered JPA of v0.5.4's README is
another: its bias inductor `Lb1` is written with its earlier node first
and the snake inductor it couples to, `L$(j)_0`, with its later node
first, so the flux bias of one of its two arms reverses and the
amplifier has no gain. Write `Lb1` as
`push!(circuit,("Lb1","$(j+1)","$(j)",Lb))` for v0.5.4's result.

In typed components a coupling is a [`MutualInductor`](@ref) between the
names of two inductors, and a netlist built element by element is a
vector given to [`Circuit`](@ref) at the end:

```@example migration
coupled = Any[(:p1, 1, 0, Port(1; Z0 = 50.0))]
push!(coupled, (:l1, 1, 0, Inductor(1e-9)))
push!(coupled, (:l2, 2, 0, Inductor(1e-9)))
push!(coupled, (:k1, :l1, :l2, MutualInductor(0.5)))
push!(coupled, (:p2, 2, 0, Port(2; Z0 = 50.0)))
transformer = Circuit(coupled)
nothing # hide
```

An `I` entry is a [`CurrentSource`](@ref), a constant current which it
drives through itself from its first node to its second, and which
drives the zero frequency mode of the pump solve. v0.5.4 read such an
entry and applied no current, so a netlist with a nonzero `I` entry
solves another operating point with `dc = true`, and is refused with an
`ArgumentError` with `dc = false`. Remove the entry for v0.5.4's result.

These entries, which v0.5.4 took, are refused with an `ArgumentError`:
an `NL` entry, for which v0.5.4 applied nothing (write a
[`NonlinearInductor`](@ref)); a complex resistor across a port, since a
port's reference impedance is real (put the reactance in a component of
the circuit); a complex `Lj`, since a junction's inductance is real
(model its loss by a resistor across it); a complex `L` in a solve with
`dc = true`, since an inductance is real at zero frequency (model its loss
by a resistor across it or in series); and an `L` or `R` of zero, for which
v0.5.4 returned `NaN`.

A node with no inductive path to ground needs no large inductor to fix
its static flux, as v0.5.4's flux-pumped example had: a gauge fixes it,
and a resistor carries direct current; see
[direct current](recipes/dc.md). Such an inductor is part of the circuit
where it is kept, and removing it changes the result by its load.

## Compiling a circuit

`parsecircuit` and `parsesortcircuit` are removed. [`compile`](@ref)
returns a [`CompiledCircuit`](@ref JosephsonCircuits.CompiledCircuit) with the tables
`parsesortcircuit` returned, `nodenames`, `nodeindices`,
`componentnames`, `componenttypes`, `componentvalues` and
`componentnamedict`. The solvers, [`numericmatrices`](@ref) and
[`symbolicmatrices`](@ref) take the circuit or its compiled form. A
compiled circuit carries its topology, the branches and their oriented
incidence matrix, as `compile(circuit).topology`, so no solver takes a
separate circuit graph, and `calccircuitgraph`, with the spanning tree
and the loops it added, is removed.

## Node order

A tuple netlist ordered its nodes as numbers, and still does. `compile`
orders a typed circuit's node names as strings by default,
`sorting = :name`, so integer node names past 9 come in the order `1`,
`10`, `11`, `2`, ..., and code that reads `nodeflux` or `voltage` by
position reads other nodes. Read them by node name through the keyed
arrays, or compile with the numeric order and pass the compiled circuit
to the solver:

```@example migration
chain = Circuit(vcat([(:p1, 1, 0, Port(1))],
    [(Symbol(:c, i), i, i + 1, Capacitor(1e-12)) for i in 1:10],
    [(:p2, 11, 0, Port(2))]))
compiled = compile(chain; sorting = :number)
@assert compiled.nodenames == string.(0:11)
sol = hblinsolve(ws, compiled)
nothing # hide
```

The solvers take `sorting` only for a tuple netlist.

## Frequency-dependent values

The `symfreqvar` keyword, which named a symbolic variable as the
frequency in the component values, is deprecated. Write the value as a
[`FrequencyDependent`](@ref) closure of the angular frequency in rad/s:

```@example migration
wc = 2pi*10e9
resistor = Resistor(FrequencyDependent(w -> 50.0*(1 + im*w/wc)))
nothing # hide
```

A closure is evaluated at the magnitude of a mode's frequency, and a
negative frequency takes the complex conjugate. The closure is the whole
value: a value derived from others is computed inside it.

## Solvers

The pump is solved by [`NewtonKrylov`](@ref) by default: Newton's method
whose steps GMRES solves with a preconditioner that `Automatic()` chooses.
v0.5.4 solved it by Newton's method with a KLU factorization of the
Jacobian, which `method = Newton()` selects. `Newton()` runs the default
method's two attempts: the cubic residual model's search and, when it
stalls after a damped step, the merit's from the start point,
`Fallback(Newton(), Newton(linesearch = Backtracking(model = :merit)))`.
The merit's quadratic fit is the step v0.5.4 took, which v0.5.4 took
without a sufficient decrease test. In v0.5.4 the `factorization`
keyword of `hbsolve` set the factorization of the pump solve as well as
the linearized sweep's; the nonlinear solve's is now an option of its
method, `Newton(factorization = JosephsonCircuits.KLUFactorization())`. The `factorization`
keyword of `hbnlsolve` is deprecated and has no effect: it warns, and
the solve runs with the method given, or the default; give the
factorization to the method, `Newton(factorization = ...)`. That of
`hbsolve` and `hblinsolve` sets the sweep's alone. They refuse
`JosephsonCircuits.QRFactorization()` with an `ArgumentError`: the sweep solves the
transposed system on the factors at each signal frequency for the noise,
quantum efficiency, commutation relations, sensitivities and adjoint
outputs, which the sparse QR factorization does not provide. Leave the
default, or use `JosephsonCircuits.KLUFactorization()` or `JosephsonCircuits.LUFactorization()`. Check
`sol.nonlinear.solverinfo.converged` before using a result: a solve that
does not converge returns its last iterate and warns.

A script whose solve v0.5.4 accepted can report here that it did not
converge, since v0.5.4's test of convergence was the looser (below). The
flux-driven traveling wave amplifier of v0.5.4's README is such a script:
at its pump, 6 % of the bias, the solution followed from zero drive has
ended, and v0.5.4 stopped at a point which does not solve its equations.
See [recovering from a failed solve](harmonicbalance.md#Recovering-from-a-failed-solve)
for what the record of the solve says and the methods to try, and follow
the drive up from zero with `method = Continuation()` to find where the
solution ends.

`ftol` and `rtol` bound different residuals. v0.5.4 stopped when the
largest entry of its residual, the currents scaled by the circuit's mean
inductance, fell below `ftol`, or when the norm of the residual over the
norm of the node fluxes did. That second test loosens as the fluxes
grow, and at the default `ftol = 1e-8` v0.5.4 stopped short of the
solution on the examples of its README, by about `1e-3` in `S` on the
JPA and more on the weak idlers of the traveling wave amplifiers. `rtol`
holds the residual of each equation to that fraction of the currents of
the elements at its node (see [`hbnlsolve`](@ref)), so on such circuits
results at the default `rtol` differ from v0.5.4's by about v0.5.4's own
error. The default preconditioner
factorizes in single precision, the full Jacobian with
[`StructuredFactorization`](@ref) where its factors fit and otherwise
clusters of modes (see [`Automatic`](@ref)), while the iteration stays
in double precision, and the
Newton iteration stops near `rtol` rather than at rounding. A finite
difference of `hbsolve` with a small step, or a comparison of two solves
to many digits, wants a lower `rtol` or exact factors:
`NewtonKrylov(preconditioner =
JosephsonCircuits.FullJacobian(StructuredFactorization(precision =
Float64)))` on either backend, or `method = Newton()`; a comparison with
v0.5.4 also wants v0.5.4 run with a lower `ftol`, `1e-14` say.

The host sweep sizes its factors before it starts and runs as many
batches at once as fit in the free memory less a margin, fewer than
`nbatches` when they do not all fit, each then taking more frequencies.
It refuses a sweep with an `ArgumentError` naming the bytes only when one
batch exceeds the host's total memory; `factorization =
JosephsonCircuits.KLUFactorization()`, whose factors are not sized ahead, runs it. A solve
on a host which reports little free memory, such as a Mac, which reports
only its free pages, runs fewer batches at once.

v0.5.4 sampled the nonlinearity on the grid of the retained harmonics.
The grid is set separately by `Nevaluationharmonics`, twice the retained
harmonics by default, so that the leading cubic products do not alias
into the retained modes; results differ from v0.5.4's by that aliasing,
0.017 dB at the 23 dB peak of the README's impedance-engineered JPA.
`Nevaluationharmonics = Npumpharmonics` samples on v0.5.4's grid.

A source drives its current into the first terminal of its
[`Port`](@ref), as written, and draws it from the second, in harmonic
balance as in the transient. v0.5.4's harmonic balance drove it into
the terminal whose node sorted later in the circuit's node order, which
its `sorting` set (numbers by default; see [node order](#Node-order)),
so a source at a port written ground first, `(0, 1)`, or at a floating
port whose first node sorted first in that order now drives the other
way, and the pump solution changes with it: negate the source of such a
port for v0.5.4's operating point. Ports written `(n, 0)`, and floating
ports whose first node sorted later, drive as before. The linearized
solve, whose waves follow each port's orientation, changes only through
the pump solution.

[`hblinsolve`](@ref) given an operating point, `nonlinear`, refuses it
with an `ArgumentError` unless it was solved for the equations of the
circuit it is given, and so does [`hbstability`](@ref), which is new.
v0.5.4 linearized the circuit given about any operating point, so code
that linearized one circuit about another's pump now throws where the
two differ in:

- their components: one added or removed, its kind changed (a capacitor
  made an inductor, a junction a `NonlinearInductor`), or its nodes
  changed or written the other way round, a port's and a current
  source's included;
- their component order: the same components listed in another order,
  since the operating point is compared with the circuit record by
  record in the circuit's order;
- their node order: nodes renamed so that they sort otherwise, since
  the operating point's fluxes are by node;
- their mutual couplings: another pair of inductors coupled;
- their ports: a port's number or nodes, or whether it owns its
  termination;
- their current-phase relations: a coefficient of a
  [`PolynomialCPR`](@ref), changed in place after the solve too;
- their scattering blocks: a block's data, reference impedances, zero
  frequency model or terminals, changed in place after the solve too,
  or, for a block given by a function, another function object.

The same circuit built again, its components listed in the same order,
is accepted, and so are other temperatures, which an analysis takes from
the circuit it is given. `hblinsolve` also accepts other component
values and definitions, which hold the pump fixed while they move;
`hbstability` refuses other inductances, linear or junction. Solve the
circuit's own operating point with [`hbnlsolve`](@ref), as
[`hbsolve`](@ref) does.

### Solver keywords

| v0.5.4 keyword | Now |
|---|---|
| `ftol` | `rtol`, the tolerance of each equation relative to its currents; `ftol` warns and is read as `rtol`, which bounds another residual (see [solvers](#Solvers)) |
| `switchofflinesearchtol`, `alphamin` | Ignored with a warning; the line search is an option of the method, `Backtracking` |
| `maxharmonics` of `hbnlsolve`, `maxpumpharmonics` of `hbsolve` | Ignored with a warning; `Nharmonics` and `Npumpharmonics` are the retained harmonics and `Nevaluationharmonics` the grid |
| `symfreqvar` | Deprecated; [`FrequencyDependent`](@ref) |
| `sorting` | A keyword of [`compile`](@ref); the solvers take it only for a tuple netlist |
| `returnZ`, `returnZadjoint`, `returnZsensitivity`, `returnZsensitivityadjoint` | Removed with a warning; convert `S` with `JosephsonCircuits.StoZ` |
| `factorization` of `hbnlsolve` | Ignored with a warning; the factorization is an option of the method, `Newton(factorization = ...)` |
| `factorization` of `hbsolve` and `hblinsolve` | The linearized sweep's alone: `StructuredFactorization()` in double precision at every tone count, on the host and on a device; `JosephsonCircuits.KLUFactorization()` and `JosephsonCircuits.LUFactorization()` can be given on the host, and `CUDSSFactorization()` on a device with CUDSS.jl loaded; `JosephsonCircuits.QRFactorization()` is refused |

### Outputs

[`LinearizedHB`](@ref JosephsonCircuits.LinearizedHB) no longer has the
fields `Z`, `Zadjoint`, `Zsensitivity` and `Zsensitivityadjoint`, and
`portimpedanceindices` is `portimpedances`, the port impedances
themselves. It adds `Cnoise`, `Vout`, `nbar`, `porttemperatures` and
`channeltemperatures`, the physical temperatures of the port
terminations and of the noise channels, `portterminated`, whether each
port owns a termination, and `solverinfo`, a
`JosephsonCircuits.RefinementInfo`: the solves the sweep checked against the
assembled matrix, `checked`, the frequencies it factorized again, each
alone with a matching and a plan of its own values and on the host by
KLU where those factors fail too, `recovered`, and those whose returned solutions still exceed the
acceptance, `unresolved`, whose outputs a sweep sets to `NaN` and
names in a warning; `nbar` is returned by
default, like `QE` and `CM`, so a sweep which skipped the noise
calculation with `returnQE = false, returnCM = false` adds
`returnnbar = false`. Its `w` is a `Vector` of the signal frequencies
whatever `ws` was given as, a vector of one for a single frequency.
`Ssensitivity`, all zeros in v0.5.4, holds the derivatives of `S` with
respect to the logarithm of each value `sensitivitynames` names, on the
axes `(outputmode, outputport, inputmode, inputport, component,
freqindex)`, where v0.5.4's zeros had the axes `(inputmode, component,
outputmode, outputport, freqindex)`.
[`NonlinearHB`](@ref JosephsonCircuits.NonlinearHB) adds `solverinfo`,
`dcnodevoltage`, `sources`, `blockcurrents`, the port currents of the
scattering blocks, `operatingpoint`, the operating point with its exact
Jacobian when `returnoperatingpoint = true`, `circuit`, the compiled
circuit it was solved for, and `equationhashes`, the content hashes of
that circuit's relations and blocks as the solve found them.
The matrices [`numericmatrices`](@ref) and [`symbolicmatrices`](@ref)
return no longer hold `Lbm`, the branch inductances repeated per mode, or
`noiseportimpedanceindices`; the noise channels of a circuit at its
values are `JosephsonCircuits.noiseindices(compile(circuit), matrices.vvn)`.
They hold `Lc` and `coupledbranches` in place of `Mb`, the mutual
inductance matrix between branches: `Lc` is the inductance matrix of the
mutually coupled inductors, a row for each inductor a
[`MutualInductor`](@ref) names, with its inductance on the diagonal and
its mutual inductances off it, and `coupledbranches` is the branch of
each row. An inductor between the nodes of a coupled one is solved, at
any coupling, so a branch no longer stands for one coupled inductor.
Where each coupled inductor has a branch to itself, the `Mb` of v0.5.4
is rebuilt by

```julia
using SparseArrays
I, J, V = findnz(matrices.Lc)
mutual = I .!= J
b = matrices.coupledbranches
Nbranches = length(matrices.Lb)
Mb = sparse(b[I[mutual]], b[J[mutual]], V[mutual], Nbranches, Nbranches)
```

`invLnm` holds the inverse inductances of every inductor but the
mutually coupled ones, which the solvers carry as currents of their own;
v0.5.4's held these too. Where each coupled inductor has a branch to
itself, v0.5.4's `invLnm` at one mode is
`invLnm + R' * inv(Matrix(matrices.Lc)) * R` with
`R = Matrix(matrices.Rbnm)[matrices.coupledbranches, :]`, for a netlist
whose couplings keep their v0.5.4 sign (see
[netlists](#Tuple-netlists-and-port-terminations)). `vvn` holds a port's
reference impedance at the port's entry, where v0.5.4 held its number;
the numbers are `portnumbers`. In place of `portimpedanceindices` they
hold `portimpedances`, the reference impedances themselves, and
`portenvironmentindices`, the index of the component each port owns as
its termination, for a tuple netlist the resistor across it, which
`portimpedanceindices` held.

The functions which computed these outputs from arrays are removed: the
`QE` of a solution (`returnQE`, true by default) replaces `calcqe(S)`,
`calcqe(S, Snoise)` and `calcqe_S_Cnoise(S, Cnoise)`, its `CM`
(`returnCM`, true by default) replaces `calccm(S, w)` and
`calccm(S, Snoise, w)`, and its `Cnoise` (`returnCnoise = true`)
replaces `calcCnoise(S, Snoise)`. `calcCnoise(S)` of a passive network
remains, in the convention of [noise](#Noise-in-quanta).

## Noise in quanta

Noise covariances are symmetrized and counted in quanta, the vacuum being
half a photon, in harmonic balance, the transient and the network
cascade. For the same physics, `Cnoise`, the data of a
[`NoiseCovariance`](@ref), `calcCnoise`, which was `I - S*S'` in v0.5.4,
and the noise covariances `connectS` and `solveS` return are half their
previous values. Halve a covariance written for v0.5.4 before passing it
to `NoiseCovariance`, or to `connectS` and `solveS` as the covariance of a
network, `(name, S, C)`: unhalved, it would count that network's noise
twice against the `(I - S*S')/2` the cascade computes for a network given
without one. `S`, `CM` and, with the ports at zero temperature, their
default, `QE` are unchanged. [`thermaloccupation`](@ref), which is new,
gives a mode's thermal occupation `nbar`, whose covariance is
`nbar + 1/2`.

The entries of `Snoise` between an input mode and an output mode of
opposite frequency sign, a signal and one of its idlers at negative
frequency, have the opposite sign to v0.5.4's; the entries between modes
of equal sign, and every magnitude, are unchanged. A noise channel's
entries of `Snoise` are those of `S` from a port of the channel's
impedance in its place, at every pair of modes; v0.5.4's had the
opposite sign at the pairs of opposite sign. A correlation between such
modes formed from v0.5.4's `Snoise` changes sign with it; `Cnoise`
(`returnCnoise = true`) holds the output noise covariance.

The quadrature functions of the quantum optics module take `hbar`, one by
default, with the vacuum's covariance `(hbar/2)I`; `hbar = 2` gives their
v0.5.4 values. The ladder functions take no `hbar` and count the vacuum
as `I/2`: halve a noise matrix `Y` written for v0.5.4 before passing it
to `is_cptp_ladder_pair`, `is_cptp_ladder_block`,
`X_Y_to_bogoliubov_pair` or `X_Y_to_bogoliubov_block`.

## Physical constants

`phi0` and `Phi0` follow from the exact SI values of the Planck constant
and the elementary charge, `elementary_charge`. `phi0` is larger than its
v0.5.4 value by 7.5e-9 of itself, and `Phi0` by 2.2e-10. Results that
convert between a junction's inductance and its critical current, or
count a flux in flux quanta, move by about the same amount; a strongly
nonlinear operating point can amplify the change.

## Quantum optics decompositions

`autonne_takagi` returns the named tuple `(Λ, W)` for a real and a complex
matrix alike, with `Λ` in decreasing order. For a real matrix it returned
`(Λ, M)`, the unitary under the name `M`, with `Λ` in increasing order;
read the unitary as `W`, and reverse any code that relied on the order.

## SPICE inputs

The frequencies `wrspice_input_transient` and `wrspice_input_ac` take,
the sources' frequencies of the first and the sweep of the second
(`ws`, or `wstart` and `wstop`), are angular frequencies in rad/s, like
every frequency the package takes; in v0.5.4 they were in Hz. Multiply a
v0.5.4 argument by `2pi`. `wrspice_input_ac` refuses a vector of
frequencies that is not uniformly spaced, which v0.5.4 replaced by its
first and last frequencies and its length, and a vector of two
frequencies, which WRspice cannot sweep. `wrspice_input_paramp` and
`wrspice_calcS_paramp` took angular frequencies already.

`wrspice_input_ac` writes its current source into the second of its
`portnodes`, as the transient writers do: for the same `portnodes` the
source is the reverse of v0.5.4's, which drove the first, so every node
voltage of the AC analysis changes sign. Swap `portnodes` for v0.5.4's
drive. The phase of a complex `portcurrent` is written in degrees, as
WRspice reads it; v0.5.4 wrote its angle in radians.
`wrspice_calcS_paramp` finds the traces `v(1)` and `v(Nnodes - 1)` by
name in the `variables` of each output, as `spice_run` returns them,
where v0.5.4 took the first and last rows of `values["V"]`; an output
built by hand needs the `variables`.
`spice_hb_load`, a reader of Xyce harmonic balance output, is deprecated:
the package neither writes nor runs Xyce. It still reads the file, with a
warning.
`exportnetlist` refuses, naming the two, components or nets whose names
SPICE reads as one, those equal up to case, which v0.5.4 wrote as they
were, and closes the `.model` line of a junction with its parenthesis,
which v0.5.4 left out.
The rows of `values` and `variables` which `spice_raw_load` returns come
in another order for a rawfile with nodes named by a word which holds
digits, `v(out2)` say: such a node follows the numbered nodes in its file
order, where v0.5.4 sorted it among them by its digits. Look a trace up by
its name.

## Network and quantum-optics functions

- `halmos_dilation` treats a singular value above one by up to the
  square root of the machine epsilon as one by default, as `isapprox`
  does, where v0.5.4's tolerance was below the rounding of a lossless
  cascade.
- `is_unitary` and `is_orthogonal` return `false` for a matrix which is
  not square.
- `connectS` and `solveS` throw the exception of the failed frequency
  batch itself, whatever the number of batches, where several batches
  wrapped it in a `CompositeException`.
- `A_coupled_tlines` given a vector of frequencies returns an array with a
  frequency axis whatever the vector's length.
- `connectS` takes the arrays `solveS` takes, `KeyedArray`s included, and
  a covariance of an array type other than the networks'.
- `connectS_initialize` returns the plan of the merges and the networks'
  arrays, `(plan, scattering parameters, noise covariances)`, which
  `connectS!` takes, where v0.5.4 returned the connection graph with its
  lists of connections, weights and ports, and the arrays;
  `connectS!(connectS_initialize(networks, connections)...)` is called as
  before.
- `connectS` and `solveS` refuse a network given with other than one port
  name per port, which v0.5.4 took, naming the wrong ports.
- `connectS` merges first the two networks whose merge leaves the fewest
  ports, so the ports of a network it returns may come in another order
  than in v0.5.4, and its results differ at rounding; find a port by its
  name in `ports`.
- `connectS` and `solveS` with `noise = true` refuse a network with gain
  which is given without its noise covariances, naming it, where v0.5.4
  gave it `(I - S*S')/2`, which is no covariance for such a network.
  Give an amplifier as `(name, S, C)`.
- `connectS` and `solveS` take the scattering parameters of a network
  held in an array of an abstract element type, a `Matrix{Real}` say, as
  an array of the type its entries promote to, and with `noise = true`
  those of integers as floating point numbers, which hold the half
  quantum of the vacuum; they return their results in that type.
  `connectS!` and `solveS!` take the arrays given to them so at every
  call, those of a plan and those replacing them.
- `A_coupled_tlines` and `ZC_basis_coupled_tlines` are correct for lines
  whose modes share a velocity, those in a homogeneous dielectric, for
  which v0.5.4 returned a wrong chain matrix. The eigenvectors `U` and
  `S` of the basis of real matrices are orthonormal, and their signs and
  order may differ from v0.5.4's.
- `is_cptp_ladder_pair` and `is_cptp_ladder_block` return `false`, and
  `X_Y_to_bogoliubov_pair` and `X_Y_to_bogoliubov_block` throw an
  `ArgumentError`, for an `X` and `Y` without the structure of the ladder
  basis, whose quadrature images are not real.
- `is_cptp`, `is_cptp_quadrature_pair` and `is_cptp_quadrature_block`
  return `false` for an `X` or `Y` with a nonzero imaginary part, which no
  map of the quadratures has.
- `is_cptp` and its forms, and the dilations built on its condition, judge
  each eigenvalue of the condition against the scale of the terms in its
  own eigenvector, and every eigenvalue to the rounding of its
  computation, so the verdict does not depend on the quadrature basis and
  a large noise in one direction does not hide a violation in another.
  v0.5.4 judged the smallest eigenvalue against the scale of the whole
  map.
- The conversions between the scattering, ladder and quadrature forms
  refuse a matrix with an axis longer than the mode frequencies `w` which
  is not a whole number of ports of `length(w)` modes, and a form which
  holds a `NaN`.
- `ABCD_attenuator_T` and `ABCD_attenuator_Pi` between two impedances,
  and their in-place forms, throw an `ArgumentError` for an impedance
  which is not positive and real.
- `S_hybrid_coupler_symmetric`, `S_hybrid_coupler_antisymmetric` and
  their in-place forms split equally, with amplitudes `1/sqrt(2)`, where
  v0.5.4 used a 3 dB coupler, 0.70627 and 0.70795, which
  `S_directional_coupler_symmetric(3)` still gives.
- `interpolate_scattering` interpolates each entry as a fitted delay times
  quadratic real and imaginary parts, so it returns the samples at their
  frequencies and follows a phase which winds across the band; v0.5.4
  interpolated the wrapped phase, which jumped at each turn. Its values
  differ from v0.5.4's, and it refuses fewer than three samples, and
  frequencies outside them unless `extrap = true`.
- `optimum_eigenvalue_angle` finds the widest gap between the
  eigenvalues' angles, the one which wraps past pi included, which
  v0.5.4 could miss; its angle and rotation differ from v0.5.4's for such
  eigenvalues.
- `unwrap` refuses complex values: unwrap `angle.(z)`. The package's own
  `blockdiag` of dense matrices is removed, and the name is SparseArrays':
  for dense matrices write `cat(A, B; dims = (1, 2))`.

## Touchstone files

A [`ScatteringParameters`](@ref) block reads a Touchstone file with
Touchstone.jl 0.2, which reads the normalized G, H, Y and Z data of a
version 1 file as the specification states them, so the block also reads
version 1 files of Y or Z parameters in dB and the H or G parameters of a
two port. Touchstone.jl 0.1, which multiplies every normalized entry by
R, is no longer supported.

## Other deprecations and removals

| v0.5.4 | Now |
|---|---|
| `hbsolve(ws, wp, Ip, Nsignalmodes, Npumpmodes, circuit, circuitdefs; pumpports)`, deprecated in v0.5.4 | Removed; `hbsolve(ws, (wp,), sources, (Nsignalmodes,), (2*Npumpmodes,), circuit, circuitdefs)`, where `sources` holds `(mode = (1,), port = p, current = I)` for each pump port `p` and its current `I`. `(2*Npumpmodes,)` retains the `Npumpmodes` odd harmonics of the pump the removed form retained. `(Nsignalmodes,)` retains the signal and its idlers at `w ± 2k wp`: for an odd `Nsignalmodes` the `Nsignalmodes` modes of the removed form, and for an even one these and the idler at `w + Nsignalmodes wp`, which the removed form dropped |
| `connectS(Sa, k, l)`, `connectS(Sa, Sb, k, l)` and their in-place forms, deprecated in v0.5.4 | Removed; `intraconnectS` and `interconnectS`, and their in-place forms |
| `solveS!` without the fill reducing ordering | Deprecated; call it with the whole tuple `solveS_initialize` returns |
| `export_netlist`, `import_netlist` | Deprecated with the tuple netlist |
| `connectS_initialize(...; noise)` | Deprecated and without effect; give `noise = true` to `connectS!` or `connectS` |
| `X_Y_to_sympletic_pair`, `X_Y_to_sympletic_block` | Deprecated; `X_Y_to_symplectic_pair`, `X_Y_to_symplectic_block` |
| `KLUfactorization`, `LUfactorization`, `QRfactorization` | Deprecated; `JosephsonCircuits.KLUFactorization`, `JosephsonCircuits.LUFactorization`, `JosephsonCircuits.QRFactorization` |
| `printsymmetries`, `visualizefreqs`, `sprandsubset`, `hbmatind` | Removed, with unexported internal functions documented in v0.5.4's reference: those of its parser, circuit graph and matrix builders, of its Fourier, matrix and quantum efficiency utilities, of its network connection graph and of its quantum optics module |

The index matrix that `hbmatind(frequencies, truncfrequencies)[2]`
returned is
`JosephsonCircuits.hbmatindices(frequencies, JosephsonCircuits.ModeDifferences(truncfrequencies.modes))`.
OrderedCollections, which `printsymmetries` used, is no longer a direct
dependency of the package.
