# Changelog

The user-visible changes of each release. Code written for an earlier
release is ported with the [migration guide](docs/src/migration.md),
which gives every changed name, default and convention with what to
write instead.

## v0.6.0

Changes relative to v0.5.4. Julia 1.11 or later is required; on Julia
1.10, Pkg keeps v0.5.4.

### Breaking

- Symbolics is an optional extension. `@variables`, `@syms`,
  `@register_symbolic`, `Num` and `Symbolics` are no longer exported: add
  Symbolics to the environment and load it, or name values by symbols.
- Frequencies are angular, in rad/s, everywhere, including
  `wrspice_input_transient` and `wrspice_input_ac`. Laplace-domain
  quantities are in s⁻¹.
- Noise covariances follow the half-photon convention: symmetrized, the
  vacuum at one half. `Cnoise`, `NoiseCovariance` data and the cascade's
  covariances are half their v0.5.4 values. `S`, `CM`, and `QE` with cold
  ports are unchanged.
- A port's temperature is stated on its termination,
  `Port(n; termination = MatchedTermination(temperature = T))`, zero by
  default.
- A typed `Circuit` orders its nodes by name; `compile(circuit; sorting =
  :number)` keeps v0.5.4's numeric order.
- Harmonic balance drives a port's source into the port's first terminal.
- A `K` entry couples by the order each inductor's nodes are written (the
  dot convention), and an `I` entry is a current source.
- `hblinsolve` and `hbstability` refuse an operating point solved for other
  equations.
- `KLUfactorization`, `LUfactorization` and `QRfactorization` are renamed
  `JosephsonCircuits.KLUFactorization`, `JosephsonCircuits.LUFactorization`
  and `JosephsonCircuits.QRFactorization`, public and not exported; the old
  names are deprecated. The linearized sweep refuses
  `JosephsonCircuits.QRFactorization()`.
- `phi0` and `Phi0` come from the exact SI `h` and `e`.
- `autonne_takagi` returns its values decreasing.

### Removed

- `parsecircuit`, `parsesortcircuit` and `calccircuitgraph`: use
  `compile(circuit)`.
- `calcqe`, `calcqe_S_Cnoise`, `calccm` and `calcCnoise(S, Snoise)`: use a
  solution's `QE`, `CM` and `Cnoise`.
- `returnZ` and its three relatives, which warn and are ignored, and the
  `Z` outputs: convert `S` with `JosephsonCircuits.StoZ`.
- The single-pump `hbsolve(ws, wp, Ip, Nsignalmodes, Npumpmodes, ...)` and
  the index forms of `connectS`, deprecated in v0.5.4.
- `printsymmetries`, `visualizefreqs`, `sprandsubset`, `hbmatind`, and
  v0.5.4's parser and matrix-builder internals.
- Touchstone.jl 0.1; Touchstone.jl 0.2 is required.

### Deprecated

- The tuple netlist, with `import_netlist` and `export_netlist`: build a
  `Circuit`.
- `symfreqvar`: use `FrequencyDependent`.
- `ftol`, read as `rtol`; `switchofflinesearchtol`, `alphamin`,
  `maxharmonics` and `maxpumpharmonics`, ignored.
- The `factorization` keyword of `hbnlsolve`, ignored: give the
  factorization to the method, `Newton(factorization = ...)`.
- `connectS_initialize(...; noise)`, `solveS!` without its fill-reducing
  ordering, `X_Y_to_sympletic_pair`, `X_Y_to_sympletic_block` and
  `spice_hb_load`.

### Changed defaults

- The pump is solved by `NewtonKrylov` with a single-precision structured
  LU preconditioner, inside a `Fallback`; `method = Newton()` is v0.5.4's
  direct method.
- The linearized sweep factorizes with `StructuredFactorization()` in
  double precision, on the host and on a device.
- The nonlinearity is evaluated on twice the retained pump harmonics
  (`Nevaluationharmonics`).

### Added

- A typed circuit format: `Circuit` of typed components, subcircuits with
  pins and wave ports, connection groups, and `FrequencyDependent` and
  `LaplaceResponse` values.
- Scattering blocks: Touchstone data, tabulated and callable blocks,
  rational fits with passivity enforcement (`RationalScattering`),
  transmission lines and pumped blocks (`LinearizedScattering`), each with
  a noise model.
- Solver methods as objects: `NewtonKrylov`, `Newton`, `Staged`,
  `Continuation`, `Fallback` and `ExternalSolver`, with work budgets, stall
  detection and a reason for every unconverged solve in `solverinfo`.
- `hbcache` and `hbsolve!` for sweeps of component values, sources and
  tone frequencies on one compiled setup.
- Direct current through resistive paths, by node-flux MNA.
- `hbstability`, the temporal poles of a pumped or biased operating
  point.
- A transient solver on the same circuit description: Lobatto IIIA
  steps, fourth order, stiffly accurate and free of numerical damping,
  batches of drive conditions, tangent, adjoint and sensitivities, I/Q
  measurement, quantum noise in temporal modes, and a WRSPICE
  cross-check.
- GPU execution with CUDA.jl of the pump solve, the linearized sweep, the
  transient and the stability analysis's period map; CUDSS.jl is optional.
- New outputs: `Cnoise`, `Vout`, `nbar` (returned by default), port and
  channel temperatures, and noise helpers (`thermaloccupation`,
  `effectivetemperature`, `noisetemperature`, `noisequanta`).
- `Ssensitivity`, all zeros in v0.5.4, holds the derivatives of `S` with
  respect to the logarithm of each value `sensitivitynames` names,
  including the shift of the pump operating point.
- `designsensitivities` and `designjacobian`, and extensions for
  ForwardDiff, Krylov.jl and SciMLBase.

### Performance

Timings on one Julia thread and one BLAS thread, warm calls. v0.6.0 runs at its
defaults (`rtol = 1e-8`); v0.5.4 at its default `ftol = 1e-8` and at `ftol =
1e-12`. At its default v0.5.4 stops short of the solution (see the [migration
guide](docs/src/migration.md)): on the 1024-junction line its scattering
parameters differ from those at `ftol = 1e-12` by up to 7e-4, while v0.6.0's agree
with them to 5e-8, so the `ftol = 1e-12` column compares the two at equal
accuracy. GPU timings are on an NVIDIA L40S, in double precision except the
factors of the pump solve's default preconditioner, which are single precision
(A100, H100 and H200 cards have several times the L40S's FP64 rate).

| circuit and analysis | v0.5.4 | v0.5.4, `ftol = 1e-12` | v0.6.0 CPU | v0.6.0 GPU |
|---|---|---|---|---|
| RPM line, 512 junctions: `hbsolve`, 101 signal points | 0.47 s | 0.49 s | 0.35 s | 0.081 s |
| the same, pump solve alone | 0.048 s | 0.065 s | 0.037 s | 0.029 s |
| RPM line, 1024 junctions: `hbsolve` | 1.11 s | 1.18 s | 1.04 s | 0.16 s |
| the same, pump solve alone | 0.17 s | 0.29 s | 0.12 s | 0.055 s |
| strong pump (1024 junctions, 2.5 µA) | 0.67 s | 0.90 s | 0.19 s | 0.069 s |
| two pumps of equal strength, 512 junctions, (8, 4) harmonics | 2.31 s | 3.58 s | 0.85 s | 0.094 s |
| its linearized sweep, 41 points | 0.48 s | 0.48 s | 0.36 s | 0.066 s |
| flux-pumped JPA (README example), 1001 points | 0.13 s | not converged | 0.11 s | 0.072 s |

On the flux-pumped JPA v0.5.4 converges at its default and agrees with v0.6.0 to
6e-9; at `ftol = 1e-12` it stops at its limit of 1000 iterations, at a residual
of 1.4e-10.

For one pump, scattering parameters agree with v0.5.4 at `ftol = 1e-12` to 5e-8,
with |S| up to 4. For two pumps they differ by up to 1.1e-3 at either tolerance,
which is aliasing on v0.5.4's evaluation grid: solved on that grid
(`Nevaluationharmonics` equal to the pump harmonics) with `rtol = 1e-12`, v0.6.0
agrees with v0.5.4 at `ftol = 1e-12` to 4e-10.

From a v0.5.4 tuple netlist, loading the package and the first solve of a
512-junction line take 3.3 s in a new session (3.1 s with v0.5.4): loading takes
1.9 s (1.1 s), the netlist's conversion to a `Circuit` 0.8 s, most of
it compilation, and the first solve 0.46 s (2.0 s). Build the `Circuit` directly
to avoid the conversion.

Costs:
- A linearized sweep checks every solve against the matrix, on the CPU through
  any factorization and on a GPU: a solve is accepted at 10 epsilons of
  componentwise backward error, a backward stable solve, and refined while
  each step at least halves the error, at the cost of a residual a solve. A
  frequency whose solve misses the acceptance takes one recovery (the
  structured factors a matching of its own values, searched for once by each
  worker and kept for its later failures where it suits their values, then
  KLU; KLU pivots of its own values), and a frequency above it still has `NaN`
  outputs and is named in a warning. How the frequencies are split among the
  threads can therefore change a recovered frequency's factorization: every
  solve passes the same acceptance, and the difference of the results grows
  with the condition of the frequency's system.
  `StructuredFactorization(check = false)` skips the check, faster but
  without the guarantee: its solves can be inaccurate far beyond the system's
  condition. The sweep times above include the check; without it the `hbsolve`
  of the 512 and the 1024-junction line takes 0.27 s and 0.70 s on the CPU.
- The device batched LU of the transient solver tests the growth of every pivot and
  hands a condition that fails the test to cuDSS. This costs about 1 % of a tangent
  or adjoint solve over 256 conditions.
- On a device, `transientnoise`'s check that the record starts from a stable
  equilibrium counts the infinite eigenvalues and their Jordan chains as the host
  check does: 0.31 s for 408 modes beside a 200-cell ladder, against 0.28 s on
  the CPU.
- The package image is about 329 MB on Julia 1.13, against 51 MB for v0.5.4;
  precompiling it takes about 151 s (28 s) and loading it 1.9 s (1.1 s).
