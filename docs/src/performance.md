# Performance and reuse

Measure the analysis you intend to run: a cold solve, a sweep of values,
a signal-frequency sweep, and a batch of transient drives have different
costs. Check numerical convergence before comparing their timings.

## Reuse across a sweep of values

A parameterized circuit lets a cache retain topology, transform plans,
and symbolic factorization while component values, source currents and
tone frequencies change. Write a pump current, a direct current bias or a
pump frequency as a name, and a sweep of it reuses the cache as a sweep of
a component value does. A point sets only the names it gives; the others
take the cache's definitions, not the previous point's values. A tone
frequency written as a name takes the default `frequencywindow`, and no
mode frequency may change sign along the sweep.

```@example cache
using JosephsonCircuits, LinearAlgebra
circuit = Circuit([
    (:P1, 1, 0, Port(1)), (:C1, 1, 2, Capacitor(:Cc)),
    (:Lj1, 2, 0, JosephsonJunction(:Lj)), (:C2, 2, 0, Capacitor(1e-12)),
])
cache = hbcache((2pi*4.75001e9,), (8,),
    [(mode = (1,), port = 1, current = 0.002e-6)],
    circuit, Dict(:Lj => 1e-9, :Cc => 100e-15))
inductances = (0.95e-9, 1.0e-9, 1.05e-9)
function solve_sweep(cache, inductances)
    map(inductances) do Lj
        result = hbsolve!(cache, (Lj = Lj,))
        @assert result.solverinfo.converged
        result
    end
end
operatingpoints = solve_sweep(cache, inductances)
nothing # hide
```

`hbsolve!` returns a nonlinear operating point. For a signal sweep, pass
that result to `hblinsolve` with the **same component values**:

```@example cache
defs = Dict(:Lj => last(inductances), :Cc => 100e-15)
response = hblinsolve(2pi .* [4.6e9, 4.7e9, 4.8e9], circuit, defs;
    nonlinear = last(operatingpoints), Nmodulationharmonics = (8,))
@assert all(isfinite, response.S)
nothing # hide
```

On a device, a [`LinearizedReuse`](@ref) passed to each point's
`hblinsolve` as `reuse` keeps the sweep's batches and the plan of their
structured factors (or cuDSS's analysis, with `CUDSSFactorization()`) of
the system's pattern from one point to the next, so that a point of a gain
map rewrites the values and factorizes rather than preparing the sweep
again; `JosephsonCircuits.reset!(reuse)` gives back the device memory it
holds. A later sweep takes it over when it has the same pattern, modes,
number of signal frequencies and outputs; otherwise it builds its own.

A cache is mutable workspace: use one per simultaneous solve and rebuild
after changing topology or the retained grid. It reuses the nonlinear
setup and starts from the last converged operating point. If a warm solve
fails, `hbsolve!` retries once from a cold start. Its result contains the
warm attempt's stages followed by the cold attempt's stages. A successful
retry can land on a different branch; convergence alone does not establish
continuity of a sweep. If both attempts fail, the cache retains its last
successful starting point for the next call.

Compare cold and warm answers at a suspect parameter value, and repeat a
sweep in reverse. This weakly driven example reaches the same state:

```@example cache
warm = hbsolve!(cache, (Lj = last(inductances),))
cold = hbsolve!(cache, (Lj = last(inductances),); warmstart = false)
@assert warm.solverinfo.converged && cold.solverinfo.converged
@assert isapprox(warm.nodeflux, cold.nodeflux; rtol = 1e-6, atol = 1e-9)
[(stage.converged, stage.iterations) for stage in cold.solverinfo.stages]
```

`warmstart=false` makes one cold attempt, without a retry, and keeps the
stored operating point if it fails. `JosephsonCircuits.reset!(cache)`
discards that point and the preconditioner's grown coupling, so the next
point starts cold. Neither operation guarantees selection of a particular
physical branch.
For a jump, record the state, response, and stage history, reduce the
parameter spacing, and check [stability](stability.md).

## Harmonic-balance solvers

The default `Automatic()` preconditioner chooses by the backend and the
number of tones, not of pumps: commensurate pumps written as harmonics of
one tone are one tone. On the host it factorizes the full Jacobian with
`StructuredFactorization(precision = Float32)`, node blocks which stay
diagonal in the modes where only linear components fill them, held in
single precision under a double precision iteration: for one tone without
sizing the factors first, and for two or more when they fit the pump
solve's budget, and otherwise clusters of modes measured from the operator
(`JosephsonCircuits.Clusters()`) with KLU, which start as the mode block
diagonal and grow where the coupling asks, within the same budget. A
one-tone problem too large for the full Jacobian takes
`NewtonKrylov(preconditioner = JosephsonCircuits.BlockDiagonal())`, which
escalation grows when a linear solve fails. On a device it takes the
full Jacobian with `StructuredFactorization(precision = Float32)` at every
tone count when its factors and the Krylov basis as it is born fit the
free device memory, and otherwise the clusters with cuDSS; the full factors are an attempt, which falls back
once to the clusters, without a warning, when the device runs out of
memory while they are built or first factorized, and the solve's record
says so (`memoryfallback` in its stage record). The clusters need
CUDSS.jl; without it either fallback stops the solve with an error which
names the choices left (CUDSS.jl, a smaller problem or a device with more
free memory, the host). The pump
solve's budget is the free memory less the Krylov basis at the width it
is born with (two vectors of the system's length for each of its 16
columns, or `restart + 1` when that is fewer) and a margin of 1 GiB, or
of half the free memory when that is less. Nothing is set aside for a
growth which has not happened: the clusters, an escalation and the
Krylov basis grow when they need to, each against the free memory at the
time. A basis whose widening, by doubling, would not fit the budget keeps
the width it has and restarts there, and a linear solve which runs out of
cycles so reports `:memory` in its record. The choice reads the backend, the tones
and the memory alone, not the kind of circuit. With single precision
factors the Newton iteration stops once the default `rtol` is met
(double precision factors go on to rounding), so near
the pump limit the scattering parameters can differ from a double
precision preconditioner's by up to about `1e-5`;
`NewtonKrylov(preconditioner =
JosephsonCircuits.FullJacobian(StructuredFactorization(precision =
Float64)))` gives them more digits there.
The host's threads eliminate the node blocks level by level, the blocks
of a level together, in KLU's order of the circuit graph or in its nested
dissection, whichever a model of the host's elimination says is faster;
on one host thread there is no level to share and the host takes KLU's
order, the least fill. A device eliminates the nested dissection, whose
levels are few. The dissection closes off lossless pieces of a line
between its separators, and near a resonance of one of the modes such a
piece is nearly singular and the factors grow. At the first rebuild
after a damped Newton step the factors, of either precision, have their
linear part shifted to `K(jw + sigma)`, sigma `3e-3` of the first tone's
frequency, until a point meets the tolerance, which damps the resonances while
GMRES solves the unshifted Jacobian and so regularizes the damped
iteration of a nearly singular Jacobian; no growth of the factors
separates the solves the shift saves from those it leaves alone, so it
acts on any (`JosephsonCircuits.growthrecovery!`).
KLU's order avoids that growth at a cost in parallelism
(`JosephsonCircuits.StructuredLU.structuredfactorization(order = :klu)`).
A linear solve which fails can grow the coupling or raise the factors'
precision within the memory budget, and replaces structured factors which
perturb their pivots by KLU's of the same Jacobian.

The length of each Newton step is chosen by the method's `Backtracking`
line search. Its first backtrack follows a cubic model of the residual
along the step, built from the linear solve's residual, rather than a
quadratic fit of the merit `|F|²/2`: where the full step raises the
residual many times over, the merit's fit proposes steps far shorter than
the residual's minimizer and the solve takes many short steps. A search
none of whose trials decreases the merit, as beside a fold, where the
residual's decrease lies below every trial, makes one more trial at the
minimizer of a quadratic residual model fitted at its shortest
(`Backtracking(rescale = true)`, the default). The default
method, `Fallback(NewtonKrylov(), NewtonKrylov(linesearch =
Backtracking(model = :merit)))`, solves once more from the start point
with the merit's fit when the first search stalls after a damped step; a
stall with full steps only, which the merit's search would retrace, is
not repeated. `NewtonKrylov()` alone is the
first search without the second, and halving
(`Backtracking(interpolate = false)`) suits an inexact preconditioner such
as `BlockDiagonal()`.

For a large multi-tone grid, reducing retained coupling lowers factor
storage but can increase Krylov work. Compare total solve time, convergence,
and memory. A cheap preconditioner that needs many iterations can be slower
than a larger factorization.

The linearized sweep factorizes each signal frequency with the
`factorization` of `hbsolve` and `hblinsolve`; the nonlinear solve's is
an option of its `method`, such as `Newton(factorization =
JosephsonCircuits.LUFactorization())`. On the host every tone count takes
`StructuredFactorization()` in double precision, node blocks eliminated
with dense kernels where the pump couples the modes. Each host batch holds
factors, solutions and check workspace of its own, and the work of the
sensitivities it contracts (with the reverse order, its buffers and a KLU
factorization of the pump Jacobian), sized from the analysis before the
sweep, and as many batches run at once as fit in the
free memory less a margin of 1 GiB, or of half the free memory when that is less: fewer than
`nbatches` when they do not all fit, each then taking more frequencies, never fewer than one,
and an `ArgumentError` naming the bytes when one batch exceeds the host's memory.
`JosephsonCircuits.KLUFactorization()` can be given explicitly.
Complex blocks of at most
`SMALLKERNELORDER` (96) rows and real blocks of at most `REALKERNELORDER`
(191) take small dense kernels in plain Julia, about as fast as BLAS alone
at these orders and free of its lock, which serializes small calls made at
once: the LU, the panel solves and, for complex blocks, the products and
solves; real blocks keep BLAS's products, which do not serialize, and
solve through their LU with a kernel of their own. Larger blocks take
BLAS. The sweep factorizes in double precision and refuses a
`StructuredFactorization` of another `precision`. `JosephsonCircuits.QRFactorization()` is
refused, since the noise and the sensitivities solve the transposed
system on each frequency's factors. On a device the sweep also takes
`StructuredFactorization()` in double precision at every tone count, and
`CUDSSFactorization()`, with CUDSS.jl loaded, can be given instead (see
[GPU execution](#GPU-execution)).

[`StructuredFactorization`](@ref), node blocks which stay diagonal in the
modes where only linear components fill them and become dense where the
elimination couples modes, is in single precision the default
preconditioner's factorization and in double precision the linearized
sweep's, on the host and on a device. On the host it can also factorize
the exact pump Jacobian, `Newton(factorization =
StructuredFactorization())`. On a device the preconditioner's factors are
eliminated level by level with the same matching and recovery as the
host's, and the sweep's as described under [GPU execution](#GPU-execution). The solve supplies the layout of the modes
and of the direct current unknowns.
`StructuredFactorization(precision = Float32)` holds the preconditioner's
blocks and factors in single precision under a double precision
iteration, and an escalation rebuilds it in the iteration's precision
when the memory budget admits it; the direct Newton solve refuses a
`precision` and the sweep refuses `Float32`. Its rows are equilibrated
and its row blocks matched to column blocks by their values at the first
factorization; the matching then stays fixed. A pivot at or below the
rounding of its row, `eps` (`PIVOTDELAY`), fails its block, and a
preconditioner's factors find every block which fails in one
elimination that skips the failed blocks' updates, delay them to the
end of the order and factorize again, a delayed pivot of multifrontal
solvers at the level of node blocks; the later factorizations keep the
order, the delays take at most two rounds of analysis
(`DELAYROUNDS`), a delayed block's pivots are held to the
perturbation threshold, `sqrt(eps)`, so that a block singular in the
precision rather than in the order fails again and goes to the
recovery, and factors whose pivots all pass are unchanged. A delay
changes the fill, and factors admitted in a memory budget, an automatic
choice's and a grown coupling set's, size the delayed analysis before
allocating it and refuse a delay past that budget, which leaves the
failure to the recovery.
This is what makes a node whose direct current only perfectly coupled
inductors tie to the circuit regular. A preconditioner's
factors are solved as they are, without a check. A
singular pivot left of single precision factors has them factorized again in
double precision when the memory budget admits it, and the solve ends
with the reason `:memory` when it does not; double precision factors
perturb a pivot at or below `sqrt(eps)` of its row to that threshold,
which the Krylov iteration makes up, and a row with no nonzero stays
singular (`PIVOTPERTURBATION`). The solve's record says what was taken
(`promoted`, `perturbedpivots`), without a warning. A
later pivot which needs a row interchange across nodes can make a direct
solve inaccurate. Every solve of a matrix's factors, a sweep's or a direct
solve's, is checked against the matrix: accepted at a componentwise
backward error of ten epsilons and refined while each step at least
halves the error, a residual a solve, about a solve's work.
`StructuredFactorization(check = false)` takes no residual and checks
only the solves of factors whose matching moved a row block, so its
solves are not guaranteed accurate. A frequency or a step which misses
the acceptance is factorized
again, with a matching and a plan of its own values, and by KLU where
those factors miss it too; the plan is searched for once and kept for the
factors' later recoveries where its matching suits their values, and
once the search finds the factors' own plan, their later recoveries are
KLU's. `StructuredFactorization(check = true)` checks every solve,
Newton's and a preconditioner's too. A pump solve
eliminates level by level on the Julia threads, each with one BLAS
thread except on levels of a few large blocks, in KLU's node order or
the nested dissection, by the model of the host's elimination. A level's
pivots or updates go to the threads only where the work the order's
model counts outweighs the cost of waking the threads for it, and the
rest, such as KLU's order of a line, a level a node, run on the calling
thread; the model counts that cost too when it chooses the order. A sweep
eliminates in KLU's order on one thread per batch. The factors take
their dense blocks within `SMALLKERNELORDER` (complex) or
`REALKERNELORDER` (real) by the small dense kernels. Storage and work
grow linearly with the number of nodes for a bounded block width and
elimination width. The sweep's workers share one symbolic analysis and hold their own
values and factors, and an [`hbcache`](@ref) keeps the analysis and the
factors from point to point.

Explicit choices can be faster than the default where they apply; the
default stays because they do not apply everywhere.

- `method = Staged()` for a large multi-tone pump solve from a cold start.
  It climbs the drive on coarse retained grids before the full one, so
  most Newton steps are cheap. It takes no `x0`, holds its final
  solves to `rtol` and `atol`, and is not available through
  [`hbcache`](@ref), whose points warm start on their full grid. The
  `iterations` keyword bounds the Newton steps of the whole walk, every
  stage solve together; `Staged(interioriterations = ...,
  interiorbacktracks = ..., maxattempts = ...)` bounds the steps of each
  interior solve within it, the backtracks of its line searches, and the
  solves of the walk. A small problem usually gains little from it.
- `method = Continuation(path = Ramp())` for a pump solve which stalls at
  full drive, past a fold or a nearly singular Jacobian between zero drive
  and the root. It is opt-in: the default's recovery of a stalled solve is
  the second attempt with the merit's search of its [`Fallback`](@ref).
  The most robust composition measured runs the default's two attempts,
  then the ramp, each from the start point:

  ```julia
  method = Fallback(NewtonKrylov(),
      Fallback(NewtonKrylov(linesearch = Backtracking(model = :merit)),
          Continuation(path = Ramp())))
  ```

  On the stalls of the default's first attempt over a set of strongly
  pumped lines (64 at a budget of 1000 Newton steps, 60 at 20000), it
  rescued 24 and 22, against 8 and 7 for the merit's search alone,
  including every one whose root a slow ramp of the pump was known to
  reach. A rescue cost a median 7.6 (6.0) and at most 32 (26) times the
  first attempt's Newton steps; a failure a median 19 (10) and at most 38
  (41) times, within the `iterations` budget, which bounds the whole
  walk. On the device the merit's search rescues most of these
  drives first, at a few times the first attempt. `Natural()` and
  `Arclength()` walks rescue fewer of them, since the long lines' branches
  hold cascades of narrow fold pairs which a damped ramp jumps; an
  `Arclength()` walk follows a hysteresis loop to its other branch, at a
  higher cost.

Retaining only the odd harmonics, the default without `dc` and
`threewavemixing` (`even` in [`hbnlsolve`](@ref)), halves the pump modes,
and describes the circuit only when nothing in it rectifies. A direct current
or flux bias, pumps at `w` and `2w`, or any even order nonlinearity needs
`dc = true` and the even harmonics.

The default refresh, `Always()`, rebuilds the preconditioner before every
Newton step. `NewtonKrylov(refresh = StaleBudget())` keeps it while the
solves of the kept preconditioner take at most `steps` (4) Arnoldi steps
beyond the solve right after its rebuild, in all, and a reuse which does
not pay costs at most that much a rebuild. After a damped step those
solves are asked for the reduction the solve after the rebuild reached,
where that is below the forcing term, so on a damped path a kept
preconditioner gives steps as accurate as a rebuilt one, and an exact one
is rebuilt as under `Always()` once its solves no longer reach the Newton
step within the budget. Where the first such solve after a rebuild is
cut, a later damped step which would ask a kept solve for more than the
reduction that solve reached rebuilds before its solve instead of paying
the cut again, until a kept solve converges. It keeps only a
preconditioner whose rebuild takes the arithmetic of at least
`rebuildsolves` (250) solves with it, as the structured factors of two or
more tones do: a kept preconditioner's steps leave the iteration on
another path, which on a line whose steps the line search damps runs
damped longer, and the Newton steps that adds cost more than the rebuilds
saved where a rebuild is cheap, as for the factors of one tone. Its decisions are
counts, so two runs take the same path.
`NewtonKrylov(precision=Float32)` changes iteration precision; it is
separate from the precision chosen for an approximate factorization.
Near a circuit's largest pump, solve in double precision: single precision
may report a solution slightly past the limit.

The linearized sweep can parallelize independent frequencies. Start Julia
with a deliberate thread budget, for example `julia --threads=4`, and
check `Threads.nthreads()`. The best count depends on circuit size, memory
bandwidth, and other concurrent work. See the solver's `nbatches` option
when tuning the frequency batches.

## Transient records and reuse

The default `record=:ports` keeps the port waveforms and the final state.
Use phases or states for response calculations, or checkpoints for long
records. Checkpoint replay trades additional
integration for lower stored state history. Port traces, objective weights,
and some drive-direction arrays can still grow with time.

A [`TransientReuse`](@ref) passed through the `reuse` keyword retains the
scaled system, factorization workspace, and Krylov buffers between
compatible calls. The problem, step, rule, and backend must remain
compatible; see its reference entry for the contract.

For many drive conditions on one topology, use a vector of rebound
problems. Batched steps evaluate the conditions together
while retaining separate factorizations and convergence checks. This
amortizes kernel launches on a GPU and can matter more than accelerating
one small trajectory. On the host the conditions are split across the
session's threads in chunks: a small circuit's conditions are stepped
together, as many as fit a thread's cache, and a large circuit's one at
a time. On a device the default, `BatchedLUFactorization()`,
processes the conditions together, with batched factorization and
substitution kernels on a static pivot sequence, where cuDSS's uniform
batches grow in chunks of 32; factorization and substitution are
separate launches, and a step can take several Newton corrections. If a
static pivot of a condition fails, that condition moves to cuDSS, which
pivots, and continues there; the others keep the batched LU, and the
condition's `stats.recoveries` records the move. With
`factorization = BatchedLUFactorization()` passed explicitly, the solve
throws a `TransientStepError` with cause `:pivot` instead.

## Noise calculation cost

In harmonic balance, the quantum efficiency, `nbar`, `CM` and `Cnoise` need
the noise of every channel at each frequency: a transposed solve per
frequency and a reduction over the channels. `nbar` and warm port
terminations reuse the output noise the quantum efficiency computes. `Vout`
also needs `Cnoise`, a product over every channel, and adds a product the
size of the scattering matrix. A sweep which needs only `S` skips the noise
with `returnQE = false, returnCM = false, returnnbar = false`.

In a transient, the default adjoint method scales with the measured
quadratures rather than propagating every bath direction through the
trajectory. It still
needs a stationary solve at each bath frequency and contractions over the
frequency grid.

For `nb` baths, `m` measured quadratures, `nf` frequencies, and `N`
conditions, its complex response accumulator takes approximately
`16*nb*m*nf*N` bytes. Ordinary independent baths can tile conditions and
frequencies to fit a fraction of available backend memory, at the cost of
additional adjoint passes; `transientnoise(...; memorybudget)` sets that
memory in bytes. The budget covers the contraction's own arrays over the
baths and frequencies, not the recorded solution or the stepping's
factorizations, and a budget below one condition at one frequency is
refused.

Pumped-block noise couples frequency partners. Those correlated
frequencies must be contracted together, so frequency tiling cannot remove
that memory requirement. Choose the bath grid by convergence of the
measured modes, including relevant conversion bands and resonances;
reducing it merely to fit memory can change the answer.

## GPU execution

Load CUDA before selecting the CUDA backend, and CUDSS for cuDSS's
sparse factorizations: the direct method, the clusters the pump
preconditioner falls back to
when its structured factors do not fit, and a linearized sweep given
`factorization = CUDSSFactorization()`. A device pump solve with the
default preconditioner or `JosephsonCircuits.BlockDiagonal()`, both of
single precision structured factors, and the default linearized sweep, of
double precision structured factors, need CUDA alone; a path which needs cuDSS without CUDSS loaded is
refused with an error before it is built. This fragment continues a
circuit/problem setup from the HB or transient guide:

```julia
using JosephsonCircuits, CUDA, CUDSS
CUDA.allowscalar(false)
sol = hbsolve(ws, wp, sources, (8,), (16,), circuit; backend = CUDABackend())
solution = transientsolve(problem, (0.0, 8e-9); dt = 2e-12,
    backend = CUDABackend())
outgoing = Array(solution.outgoing)  # download for host analysis
```

HB transforms, products and factorizations run on the device. The pump
solve's default preconditioner takes single precision structured factors
of the full Jacobian at every tone count when they fit the free device
memory less the Krylov basis at the width it is born with, and the
clusters otherwise, or when the device runs out of memory building or
first factorizing them. A failed linear solve escalates the factors to
double precision. The matching of row blocks removes the singular pivot
of a flux line's coupled inductor, whose promoted current has a zero
diagonal at some mode frequency; a failed pivot block is delayed to the
end of the order, and a singular pivot left promotes single
precision factors to double precision, and perturbs a double precision
pivot, as on the host. `FullJacobian(factorization =
StructuredFactorization(precision = Float64))` asks for double precision
structured factors, as on the host, and `FullJacobian(factorization =
CUDSSFactorization(precision = Float64))` for cuDSS's.
The linearized
sweep assembles each batch of signal frequencies in one kernel, scales
every row and then every column of each system by its largest entry, and
factorizes the batch together in double precision structured factors:
node blocks in the nested dissection order of the node graph, eliminated
level by level, with the row blocks matched once a sweep to the scaled
values of the first frequency, by qualities of the candidate blocks the
device computes, and pivots within a node block only. The node
blocks whose pivots the first batch's elimination replaces, as it does
the node block of a perfectly coupled inductor in that order, are delayed
to the end of the order: the plan is made again, symbolically, from the
statuses the device's elimination records, and the batch factorized
again. A pivot no
larger than the rounding error, or not finite, is replaced by
`StructuredLU.SWEEPPIVOTEPS` (1e-8) of its row. The batches are equal and
hold at most 32 frequencies, as many as fit the free device memory less a
margin of 1 GiB (half the free memory when that is less), at the bytes
their factors' schedule gives ahead of the sweep beside the arrays the
sweep holds; `nbatches` does not size them. One factorization a frequency
serves both directions, each solve followed by one step of iterative
refinement (`DEVICEREFINESTEPS`), and the backward error of the batch's
solves is then measured once and accepted at ten epsilons, componentwise,
and by row on a row which reads only
entries of rounding size, whose exact solution reads only zeros, as a
perfectly coupled pair's current does, and no row more closely than the
rounding of its coefficients; a frequency whose solve misses
the acceptance is factorized again on its own with a matching made from its own
values, its solves refined while each step at least halves the error, as
the host refines: the frozen
matching may no longer suit its values, or a pivot can vanish within its
block at that frequency alone. A right-hand side the structured factors with
matching leave above the tolerance, whose pivot needs a row of another
node block, is solved by cuDSS's factorization of that frequency with
matching when CUDSS.jl is loaded. Each right-hand side of a direction
which missed the tolerance keeps the batch's solve when it met it, and
otherwise the solve with the smallest backward error; `solverinfo` counts
these frequencies as `checked` and `recovered`. A right-hand side still
above the tolerance has `NaN` outputs, its frequency is counted as
`unresolved` and named in a warning, and no host factorization is taken.
With `factorization = CUDSSFactorization()` and CUDSS.jl loaded, the
sweep factorizes the same batches as uniform cuDSS batches, sized by
cuDSS's estimate from its analysis of a batch, with the same refinement
and check, and factorizes a frequency which misses the tolerance again
with cuDSS's matching (`SWEEPMATCHING`) in the same order, which a
uniform batch does not support. The host evaluates frequency-dependent values per batch, and at
each frequency the data of a block a kernel cannot evaluate (a callable
or a pumped block) or which states its noise with a `NoiseCovariance`:
the covariance completed to the commutation relations where its model
is, and the factors of a pumped block's channels, small dense matrices
of the block's ports and modes, sent a batch at a time. The noise
channels of every block are formed and contracted against the adjoint
solutions on the device, which never leave it, by kernels which run once
a batch over its frequencies, the reductions coming back in one transfer
a batch. The design sensitivities are contracted on the device in either
`sensitivitymode`: a scattering block's derivative is evaluated like its
data, and the shift of the operating point is one cuDSS solve of the
pump Jacobian a sweep, refused without CUDSS.jl with an error naming
`backend = CPU()`, then contracted per frequency on the device. Where
the contraction of the shift does not fit the sensitivity workspace
(`DEVICESENSITIVITYWORKSPACE`), `sensitivitymode = :auto` takes the
forward order, whose contraction always fits, and `:reverse` is refused
before the sweep starts with an error naming `backend = CPU()`. An `ExternalSolver` and the polynomial methods of
`hbstability` run on the host; `Monodromy(backend = CUDABackend())`
propagates and eigensolves on the device. A transient
keeps state, assembly, block operators, and line histories on the device,
while source callables and the Newton control remain on the host.

Each transient step synchronizes for convergence decisions. A single small
circuit may be slower on a GPU. Batched conditions provide more parallel work per launch.
Measure transfers and setup as part of the workload you actually use.

## Precompiling the device paths

When the CUDA and CUDSS extensions precompile on a machine with a
functional CUDA device, on Julia 1.12 or later, they run the default device
paths once: the CUDA extension a two tone pump solve with direct current,
its linearized sweep and a transient, the CUDSS extension a one tone pump
solve and its linearized sweep with cuDSS loaded. Their host code and
kernels are then stored with the extensions, and a session's first device
solve needs little compilation. A sweep factorized by cuDSS
(`factorization = CUDSSFactorization()`) is not the default and compiles
at its first call.
Without a device at precompile nothing runs, and the device paths compile
at their first call, which takes tens of seconds. The package images do not
record whether a device was present, so the extensions are not precompiled
again when one appears. Julia 1.11, where device code compiled during
precompilation fails to load, always compiles the device paths at their
first call.

The stored kernels are compiled for the device the extensions precompiled
on. On a device of another compute capability the kernels compile again at
their first call, and the extension says so when it loads; the host code
is kept.

On a cluster whose log-in nodes have no GPU, precompile inside a job on a
GPU node, of the kind the work will run on:

```julia
using JosephsonCircuits, CUDA, CUDSS   # precompiles here, on the GPU node
```

and set the package's `device_precompile` preference in the
`LocalPreferences.toml` beside the project's `Project.toml`:

```toml
[JosephsonCircuits]
device_precompile = true
```

(or `Preferences.set_preferences!(JosephsonCircuits, "device_precompile" => true)`
in an environment with Preferences.jl). Setting it has the extensions
precompile again the next time they load, so load them next inside the GPU
job; while it is set, an extension which precompiles without a functional
device, after a package update on a log-in node, says so. The images an
extension precompiled without a device stay in use until they are rebuilt:
delete them (`compiled/v1.12/JosephsonCircuitsCUDAExt` and
`JosephsonCircuitsCUDSSExt` in the depot) and load the package inside a GPU
job. The package images built on the GPU node load and run on any node of
the depot, with or without a device. The device workload follows the
package's `precompile_workload` preference, which disables it with the host
workload.

## KernelAbstractions versions

The package's device kernels are written with KernelAbstractions, and
it admits versions 0.9 and 0.10. CUDA.jl 6.5 and later require
KernelAbstractions 0.10, so an environment with CUDA.jl resolves to the
newest pair it can, and holding KernelAbstractions at 0.9
(`Pkg.add(name = "KernelAbstractions", version = "0.9")`) holds CUDA.jl
at 6.4.

The host never launches a kernel of KernelAbstractions' CPU backend: the
same work runs there as plain loops, split over the session's threads
when a loop has more than 2^16 items, so host solves keep their
precompiled code under either version.

## Measuring performance

Report Julia and package versions (KernelAbstractions among them),
hardware, threads, circuit size, harmonic limits or time step, requested
outputs, and whether setup and compilation are included. Distinguish
first-call time from repeated calls with the same argument types and from
cache reuse.

The scripts under `benchmark/` provide reproducible workloads; include
their parameters when reporting a new measurement.

### A reproducible CPU measurement

Run the following in a fresh Julia process to include first-use
compilation in `first_call`. In the documentation build, earlier examples
may already have compiled these paths. Use the same Julia version,
thread counts, circuit, tolerances, output flags, and harmonic limits for
comparisons. These are measurements on your machine, not published speed
claims.

```@example timing
using JosephsonCircuits, LinearAlgebra
BLAS.set_num_threads(1)
benchmark_circuit = Circuit([
    (:p1, 1, 0, Port(1)), (:cc, 1, 2, Capacitor(100e-15)),
    (:jj, 2, 0, JosephsonJunction(1e-9)), (:cj, 2, 0, Capacitor(1e-12)),
])
function benchmark_solve(; backend = JosephsonCircuits.CPU())
    result = hbsolve(2pi .* [4.6e9, 4.7e9, 4.8e9], (2pi*4.75001e9,),
        [(mode = (1,), port = 1, current = 0.002e-6)],
        (4,), (8,), benchmark_circuit; backend)
    @assert result.nonlinear.solverinfo.converged
    return result
end
first_call = @timed benchmark_solve()
warm_calls = [@timed(benchmark_solve()) for _ in 1:3]
(; julia = VERSION, julia_threads = Threads.nthreads(),
    blas_threads = BLAS.get_num_threads(), first_seconds = first_call.time,
    warm_seconds = [r.time for r in warm_calls],
    warm_allocated_bytes = [r.bytes for r in warm_calls])
```

“Warm” here means compiled code; each call still constructs a fresh solve.
To measure cache reuse, time the complete same-parameter-path sweep with
`hbcache`/`hbsolve!`, including the same cold or warm initialization policy
in every trial. Repeating an already-converged parameter value can do
almost no nonlinear work and is not representative of a design sweep.
Julia threads parallelize independent work; BLAS threads parallelize
supported dense kernels. Start with one BLAS thread when using many Julia
threads, then measure alternatives in separate processes to avoid
oversubscribing the CPU. OpenBLAS's threads keep spinning for a while after
a multithreaded call and hold the cores the Julia threads need next, so the
host Newton-Krylov iteration of all but small systems runs with one BLAS
thread, and its preconditioner's factorizations give the session's BLAS
threads only to dense blocks large enough to use them; a pump solve with
several BLAS threads needs no setting of OpenBLAS's. Where code of your own
calls BLAS on several threads just before threaded work, starting Julia
with `OPENBLAS_THREAD_TIMEOUT=4` in the environment (it is read when
OpenBLAS loads) makes them yield sooner.
`@timed.bytes` is allocated host memory over the
call, not peak resident memory or device memory.

The following continues the cache example at the top of this page. Reset
before each timed trial so that each sweep begins cold and then warm-starts
between the same three values. Cache construction is excluded; state and
preconditioner setup within the first solve are included.

```@example cache
cache_trials = map(1:3) do _
    JosephsonCircuits.reset!(cache)
    @timed solve_sweep(cache, inductances)
end
[(seconds = trial.time, allocated_bytes = trial.bytes) for trial in cache_trials]
```

### Compare with a GPU

In the same setup, with compatible CUDA/CUDSS installations and a supported
GPU, load the extensions before warming the device path:

```julia
using CUDA, CUDSS
CUDA.allowscalar(false)
backend = CUDABackend()
gpu_warmup = benchmark_solve(; backend)
CUDA.synchronize()
gpu_seconds = [@elapsed(begin
    CUDA.synchronize()
    result = benchmark_solve(; backend)
    CUDA.synchronize()
end) for _ in 1:3]

# Report download cost separately if downstream work needs host arrays.
download_seconds = @elapsed begin
    host_S = Array(gpu_warmup.linearized.S)
    CUDA.synchronize()
end
@assert isapprox(host_S, Array(first_call.value.linearized.S); rtol = 1e-6, atol = 1e-8)
(; gpu_seconds, download_seconds)
```

The timed device calls include setup and any transfers inside `hbsolve`;
they exclude the final explicit download. Report an end-to-end time too
when the application downloads every result. Synchronization is necessary
because launches may otherwise return before work completes. This tiny
circuit checks the workflow; it is unlikely to demonstrate GPU throughput.
For a useful comparison use a representative circuit/batch that fits both
backends, and check numerical agreement at the same accuracy.

### Estimate storage before scaling up

For retained caps `H` in `d` tone dimensions, the full rectangular lattice
has `prod(2 .* H .+ 1)` points. Parity, conjugate redundancy, and order or
frequency cuts reduce the unknown count; use `length(nonlinear.modes)` for
the actual count. Evaluation caps `E` require a real transform grid with
`prod(2 .* E .+ 1)` samples per evaluated nonlinear waveform. For example,
`H=(4,4,4)` with default `E=(8,8,8)` has 729 lattice points and 4913
evaluation samples. One real double-precision evaluation buffer for 1000
junctions alone is about 39 MB; transforms need several buffers, and
factorizations and Krylov vectors are additional.

For a transient with `nt` saved times, one real trace of `n` variables takes
`8*n*nt` bytes. `record=:ports` retains several port traces;
`record=:states` additionally stores internal histories. At 1000 variables
and 100,000 times, one history is 800 MB. Account separately for final
states, line histories, rational states, tangent/adjoint work, and the
[noise accumulator](#Noise-calculation-cost). `Base.summarysize(result)`
can check a host result's retained storage; it does not capture temporary
peak usage or reliably account for device allocations.
