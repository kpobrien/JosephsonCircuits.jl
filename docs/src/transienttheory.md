# Theory and implementation of the time domain solver

The transient solver integrates the same circuit equations used by
harmonic balance. Its tangent and adjoint differentiate the recorded
discrete trajectory. The [usage guide](transient.md) covers simulation
choices; the [noise guide](transientnoise.md) explains temporal modes and
physical baths. The problem is compiled by the harmonic balance compiler at
one mode, and each step's Jacobian is filled by harmonic balance's
real-Jacobian plan with the step's linear term and factorized by the same
KLU or cuDSS interfaces.

## The equations

For physical node flux `Φ` in webers, the lumped circuit equation is

```math
C\ddot\Phi+G\dot\Phi+\Lambda\Phi+
R_J^T\left[I_c\odot\sin(R_J\Phi/\varphi_0)\right]=I_{\mathrm{src}}(t).
```

`C`, `G`, and `Λ` are the physical capacitance, conductance, and inductive
stiffness matrices. `R_J` maps node flux to junction branch flux;
`φ₀=ħ/(2e)` and `Ic=φ₀/Lj`. Other current-phase relations replace the sine.
This is the same notation as the [HB derivation](harmonicbalancetheory.md#The-equations).

The implementation uses reduced flux `φ=Φ/φ₀`, auxiliary branch currents,
and scaled rows. Let `x` denote that augmented state and write its scaled
lumped equations as

```math
\widetilde C\ddot x+\widetilde G\dot x+\widetilde Kx+j(x)=b(t).
```

The tildes distinguish these matrices from physical nodal matrices.
The row scaling is equivalent to multiplying physical current balance by
`Lscale/φ₀`. `Lscale` is a problem-specific inductance scale derived from
the circuit and kept fixed across steps and continuations. Auxiliary
currents use scale `Lscale*i/φ₀`.

Mutually coupled inductors retain their currents, avoiding inversion of a
nearly singular inductance matrix. Gauge rows fix undetermined static flux
offsets. Scattering port currents and rational-block or line states extend
the equations as described below.

### Differential and algebraic directions

The capacitance matrix can be singular. The solver does not invert it or
add artificial shunts to make it invertible. Instead, it identifies the
directions constrained by the algebraic equations.

| Direction | Local equation | Example |
|---|---|---|
| Nonzero capacitance | Differential flux and voltage dynamics | A shunt LC resonator |
| No capacitance, with conductance | The equation determines a rate | A resistively terminated node without shunt capacitance |
| Neither capacitance nor conductance | The equation constrains flux | An inductive or junction direction driven by current |

Capacitor-free islands and auxiliary rows must be considered together.
A block's port-current equations can constrain voltages even when a graph
of its terminals alone would suggest otherwise. The solver derives the
constraint directions from the rate equations, rather than guessing their
rank from connectivity.

The initial state must satisfy these constraints. The rate along a flux
constraint enters no equation and is not checked. Full nominal order
applies to differential variables; such a rate is of lower order and
needs its own convergence check where it is reported.

## The stepping rule

The solver steps by three-stage Lobatto IIIA collocation, of order four
on the differential variables. Its first stage is the state at the start
of the step and its last the end, so two stages are solved per step, and
the endpoint, flux and rate, is the last stage: every equation of the
circuit, the algebraic ones included, holds at every reported time. Its
stability function is the (2,2) Padé approximant of the exponential, so
the rule is A-stable without numerical damping: a resolved lossless
oscillation keeps its amplitude, its frequency is warped by
`(ω h)^4/720`, and a step's multiplier has a modulus above one exactly
where the mode grows. It is not L-stable: a mode the step does not
resolve is carried rather than damped.

### Solve for increments

A step solves for the stage increments `d_i=X_i-x_n` rather than the
stage states. Formulating the step in increments avoids a large term
proportional to `C*x_n` when flux accumulates without contributing to
capacitor current. The residual tolerance then scales with the currents
being balanced.

Newton reuses a factorization while corrections reduce the residual
sufficiently. It refreshes when the contraction deteriorates. A linear
circuit can reuse one factorization; nonlinear circuits refresh according
to their trajectory. A rejected correction is retried once on a fresh
factorization at its base point, then halved by an Armijo line search,
per condition. A failed step throws rather than silently continuing.

### Lobatto IIIA stages

The nodes are `c = (0, 1/2, 1)`. With `A` the block of the tableau of
the two implicit stages and `α` their column on the first,

```math
A=\begin{pmatrix}1/3&-1/24\\2/3&1/6\end{pmatrix},\qquad
\alpha=\begin{pmatrix}5/24\\1/6\end{pmatrix},
```

the stage rates and accelerations are `V = A^{-1}d/h - r v_n` and
`a = A^{-2}d/h^2 - w v_n/h - r a_n`, with `r = A^{-1}α = (1/2, -1)` and
`w = A^{-2}α + A^{-1}\mathbf 1`. With step size `h` and stage increments
`d_i`, the scaled lumped stage equations are

```math
\sum_l\frac{(A^{-2})_{il}}{h^2}\widetilde C d_l+
\sum_l\frac{(A^{-1})_{il}}{h}\widetilde G d_l+
\widetilde K(x_n+d_i)+j(x_n+d_i)
=b(t_n+c_i h)+\frac{w_i}{h}\widetilde C v_n
+r_i\left(\widetilde C a_n+\widetilde G v_n\right).
```

The capacitive current at the start, `C a_n`, is carried from the last
stage of the previous step, a product with the capacitance and so in its
range: a row without capacitance carries nothing from one step to the
next. At the first step it is formed from the equations at the start.

A group of nodes which capacitors tie to each other and none ties to
ground is in the null space of the capacitance too: the sum of its
equations holds no rate, the start must satisfy it, and its capacitive
current carries no mean. Whether a group is such a one is read from the
circuit's capacitors, not from the size of the matrix' entries: a
capacitor to ground, however small, gives the group inertia, and its
rate then follows that capacitance. A step's matrix, `α C + β G + K`
with `α` of order `1/h²` and `β` of order `1/h`, holds what moves such a
group as a whole, its capacitance, conductance and stiffness to ground
and to the rest of the circuit over the step, as the difference of the
entries of the elements among its nodes, so [`transientsolve`](@ref)
refuses a step whose matrix keeps less than the square root of the
rounding of those entries for a group, where less than half the digits
of that difference remain. The verdict depends on the step: a group
whose weak capacitance a conductance holds over a long step can be
refused at a short one, where the capacitances dominate. Above the
refusal a step's residual still stops on the rounding of the entries
among the nodes, which for a group held by the part `r` is of the order
of `eps/r` at each step.

`A^{-1}` has eigenvalues `μ=3±i√3`. Freezing the junction stiffness at
the mean of the two stages decouples the approximate Newton operator
into a complex system and its conjugate:

```math
(\mu/h)^2\widetilde C+(\mu/h)\widetilde G+
\widetilde K+J_*.
```

Only one complex factorization is required. The iteration still evaluates
the true stage residual, so the frozen stiffness is an iteration device,
not a replacement for the nonlinear equations. It is refreshed when
corrections no longer contract adequately.

The endpoint is the last stage: `x_{n+1} = x_n + d_2` and
`v_{n+1} = (A^{-1}d)_2/h - r_2 v_n`. The next step extrapolates the
collocation polynomial for its predictor. Tolerances are checked per
equation and per condition, including a roundoff floor based on the
magnitudes of the balanced terms. A small row is not judged solely
against the largest drive elsewhere.

### Source values at stages

A callable drive is evaluated at the stage times. A tangent current given
only on the recorded grid is interpolated with a cubic Lagrange stencil
when enough points exist, or a line on very short records. Inputs supplied
at both grid and stage times use those values directly. Pulsed gain and
noise use this form to preserve probe support and sinusoidal phase.

### Algebraic variables

The stage equations contain every equation of the circuit, so the
algebraic variables are unknowns of the step as the fluxes are: a flux
along a direction without capacitance or conductance satisfies its
constraint at every stage, a rate along a resistive direction and a
block's port current satisfy their equations there, and the endpoint,
the last stage, inherits all of them. Nothing is projected after the
step. The rate along a direction with neither capacitance nor
conductance enters no equation, and the rule's own endpoint rate would
carry it from step to step with a multiplier of one, and with it an
inconsistent start, the Newton tolerance and the rounding of every step.
The endpoint takes it from the fluxes instead, the derivative at the end
of the step of the cubic through the flux at the start of the last
step, at this step's start and at its two stages,

```math
v_{n+1}=\frac{1}{h}\left(\tfrac16 d^{(n-1)}_2-\tfrac{16}{3}d_1+\tfrac72 d_2\right),
```

with `d^{(n-1)}_2 = x_n - x_{n-1}` recovered from the predictor the step
carries; the first step takes the quadratic, `(3d_2-4d_1)/h`. It is
third order, and nothing along these directions passes from one step to
the next. The tangent and the adjoint differentiate it. A direction a
transmission line's port reaches is the exception: the line's waves read
its rate, which stays the rule's carried endpoint rate, with the Newton
tolerance of every step in it.

A perfect coupling, `|k| = 1`, makes the inductance matrix `L_c` of its
group singular, with null vectors `w`: the fluxes obey
`w^T R_c φ = 0`, and the current along `w` is the constraint's
multiplier, an unknown of the stage equations like the other currents.
Every stage holds the constraint on the fluxes; the rate and the
acceleration of one node per constraint, which the step would carry
with a multiplier of one, are read from the others', the constraint
differentiated, so that nothing along the constraint grows out of its
rounding. A group is judged singular on its unit diagonal scale at
sixteen roundings of its largest row sum, the rounding a perfect
coupling's entries carry.

The start is the first stage, so an initial state must meet the
algebraic equations itself. The flux is projected onto the constraints
that a junction or a source touches where a harmonic balance orbit
supplies the start; otherwise an inconsistent start is refused.

### Fast modes and abrupt drives

Without damping, a mode the step does not resolve, of a leakage
inductance or of a capacitance small beside the circuit's, keeps
whatever amplitude it is given. A drive that switches on abruptly
excites every fast mode of the circuit: ramp the drive over several
steps, or choose a step that resolves the edge. A transformer coupled
to the precision of the design is exact with `k = ±1`, which removes
its leakage mode.

## Scattering blocks

A constant real scattering block uses the hybrid relation

```math
(I-S)R^{-1/2}v-(I+S)R^{1/2}i=0.
```

Its port currents are auxiliary unknowns in the nodal balances. This
avoids converting an open, short, or through into a singular admittance.
The block is evaluated at its own reference impedances; shared nodes
supply the loading from the surrounding circuit. The resulting operator
can be unsymmetric, so adjoints use transposed solves.

### Rational internal states

For `S(s)=D+C_b*(sI-A_b)^(-1)*B_b`, denote internal states by `z` and the
incident waves at the two implicit stages by `U` and at the start by
`u_n`. Their stage values satisfy

```math
Z=Z_z z_n+Z_u U+Z_0 u_n,\qquad
M=I-hA\otimes A_b,
```

```math
Z_z=M^{-1}(\mathbf1\otimes I+h\alpha\otimes A_b),\qquad
Z_u=M^{-1}(hA\otimes B_b),\qquad
Z_0=M^{-1}(h\alpha\otimes B_b).
```

The outgoing stages are `(I₂⊗D)U+(I₂⊗C_b)Z`. The state at the end is
the last stage's, `z_{n+1}=E_z z_n+E_u U+E_0 u_n`, the last block row of
the stage algebra.

These are algebraic eliminations of the discrete block stages, not a
separate time integrator. In the complex stage basis the frozen operator
contains the block evaluated at `s=μ/h`. The block state is retained in
continuations, tangent responses, and adjoint initial-state derivatives.

For a fitted pumped block, harmonic filters are followed by periodic
modulation. The within-step modulation is handled as a correction to the
unconverted stage operator. Its algebra and transpose are included in the
responses. See [pumped blocks](scattering.md#Pumped-devices).

## Transmission lines

An ideal line uses traveling waves and an explicit delay. At a port, with
voltage `v`, line impedance `Z`, and incoming wave `q`,

```math
i=v/Z-2q/\sqrt Z,\qquad p=v/\sqrt Z-q.
```

The outgoing wave `p` becomes the incoming wave at the opposite port after
the propagation delay. This method of characteristics avoids a nodal
admittance singularity at a half-wave resonance: resonant round trips
emerge through repeated delayed propagation.

### History interpolation and accuracy

A delay must be at least one step so all history read by a step has
already been accepted. The implementation uses centered Lagrange
interpolation with as many neighboring samples as are available, up to
three on each side: linear, cubic, or quintic.

The chosen centered stencils do not amplify a Fourier component on a
round trip. A one-sided high-order stencil does not share that property
and can destabilize a mismatched lossless line. At least four steps per
delay allow the stencil needed to retain fourth-order accuracy. Shorter
delays use lower-order interpolation.

Interpolation spreads an edge over its stencil, so a small numerical
precursor can occur before the physical arrival. Refine the step when
arrival timing or weak precursors matter. The physical line is lossless;
the finite-step interpolation still has numerical dispersion and error.

### State and responses

The history is stored in a ring sized by the longest delay and stencil
reach. Checkpoints retain the history needed to replay each interval.
`transientstate` can initialize DC line currents and corresponding waves;
continuing a solution preserves the full recent history.

The tangent reads perturbed waves with the same interpolation. The adjoint
scatters through the transpose of those reads and returns sensitivity to
the prehistory. Thus line memory is part of both the state and the noise
initialization, not just a delay applied to the final port trace.

## Fitting measured data

The fitter uses common poles across scattering entries. Relaxed vector
fitting relocates them through a shared least-squares problem, then fits
residues and the direct term. The relocation runs on the singular
components of the samples, found by a randomized range finder, or on the
entries when the samples are weighted. A QR of each column eliminates its
own residues before the shared solve, so nothing spanning every entry and
sample is formed. See [Gustavsen and Semlyen, Gustavsen, and Deschrijver et al.](numerical-references.md#Rational-fitting).

Pole pruning and merging are accepted only when the refitted response
stays within the allowed error. A state-space realization uses the ranks
of the residue matrices. Explicit delay removal can reduce the rational
order needed for a long cable or traveling-wave device.

The search for the fewest poles meeting a tolerance starts where the
samples allow: a fit of `N` poles and a constant combines `N + 1` real
functions of frequency, so its error is at least what the samples leave
beyond their best approximation of that rank. An order is made passive
only where its poles could meet the tolerance: the passivity enforcement
keeps the poles, and a least squares at them, reweighted toward the
samples it misses most as in Lawson's algorithm, bounds the error of
every fit with them from below. The scan stops on measured progress,
once the order has doubled since the fit's own error last fell by a set
fraction of itself, which bounds the work on data of a high degree. It
also stops at a fit with too many states for memory to hold the dense
matrices of its realization and its passivity enforcement. See
[Eckart and Young, and Rice and Usow](numerical-references.md#Rational-fitting).

### Passivity and fit accuracy

For a passive model, the largest singular value of `S(iw)` must not exceed
one. Enforcement perturbs residues and the direct term at violation
points, found on a frequency grid and by a sweep of the whole frequency
axis which bounds the fit's dissipation `I-S'S` from below over each
interval, from its value and derivative at the interval's centre and the
distances of the poles, so that no band passes between samples. The
sweep establishes a fit passive to its tolerance, and tests a fit which
is not enforced as well.

A realization supplied directly has no residues to bound, and is tested
by a search for the peaks of its largest singular value and by the
crossings of the level `sqrt(1 + atol)`, at which its dissipation `I-S'S`
reaches `-atol`, found through the Hamiltonian matrix where the direct
term stands well under the level, and otherwise through a matrix pencil,
which needs no inverse of `I-D'D`. A peak within the roundoff of the
level can leave the test undecided, and the block is then accepted; see
[`passivityassessment`](@ref JosephsonCircuits.passivityassessment) for its verdicts and
[`PassivityEnforcement`](@ref) for margins. A declared lossless model is
checked using both the model and its inverse; small apparent loss is not
a reason to discard noise channels.

Active blocks with an explicit noise covariance follow that noise
contract rather than passive enforcement. In all cases, stable poles and
physical noise do not establish accuracy outside the fitted band. Validate
scattering, small loss, and relevant time responses against the data or an
independent circuit model.

## The tangent and the adjoint

The tangent differentiates the stage equations about the recorded
junction phases, including block states, line interpolation, and output
feedthrough. Each step's differentiated stage equations, the real matrix
of both stages, each at its own recorded junction stiffness, are
factorized at the step and solved directly: the derivative of the steps
the solve took, exact to roundoff.

The adjoint applies the transposes of the same operations in reverse time.
Its initial-state derivatives include flux, rate, block states, and line
prehistory. On an unsymmetric block circuit, using the original rather
than transposed operator would be incorrect.

Checkpoint replay reconstructs each interval from its saved state,
predictor, block states, and line history. Factorizations restart at the
same boundaries in the original and replayed solve. A replay that fails
to reach the next checkpoint to roundoff is an error. This controls state
history storage; it does not eliminate every array proportional to the
record length.

## Quantum noise

Bath kernels are adjoint derivatives of measured quadratures with respect
to physical noise sources. Contracting them with sinusoidal bath
quadratures gives covariance and commutator contributions. A stationary
initial term includes fluctuations already stored at the start.

The stationary operator uses the continuous stationary response. At
resolved frequencies its mismatch with the rule's own response is fourth
order, but near Nyquist the
continuous and discrete responses can differ substantially. This is why
cutoff, grid spacing, and time step require separate convergence checks.

Rational and line states participate in the stationary solve. Correlated
block noise is contracted as a covariance, including complex off-diagonal
terms with the measurement's phasor convention. Pumped blocks require
joint frequency ladders; see [implementation notes](implementation.md#Pumped-block-noise).

## Execution on a device

See [performance](performance.md#GPU-execution) for the user-facing
choices and [implementation notes](implementation.md#Device-execution)
for kernels and synchronization.

## Validation

The suites compare analytic RC/LC/junction limits, time-step orders,
stationary scattering and noise against HB, explicit networks against
blocks, finite-difference and tangent derivatives, and tangent/adjoint dot
products. WRspice comparisons are documented in the
[JPA recipe](recipes/transient-wrspice.md). GPU tests compare the device
paths with their CPU counterparts.

See [numerical references](numerical-references.md) for Lobatto collocation,
vector fitting, norm calculations, and traveling-wave formulations.
