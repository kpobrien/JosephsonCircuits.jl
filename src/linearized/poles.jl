# Temporal Floquet exponents of a periodic operating point. The nonlinear
# solve supplies only the orbit; the polynomial below is the physical
# variational equation, without its Newton gauge pins or port-wave scales.

# The fraction of a mode's states below which its node voltages and
# junction fluxes are the roundoff an eigensolve leaves in coordinates
# the mode does not reach, which makes it internal to its blocks, or to
# its lines under the period map, whose waves count with the states.
const INTERNALFRACTION = sqrt(eps(Float64))

# The factor by which the smallest solve on a contour must exceed its
# rank cut for the cut to decide the rank (see ContourIntegral).
const MASKMARGIN = 10.0

"""
    HBStabilityResult

The finite poles [`hbstability`](@ref) found, with time dependence
`exp(s*t)`, in decreasing order of their real parts, every array in that
order:

- `poles`: the growth rates `s` in inverse seconds, growing where the
  real part is positive.
- `residuals`: each pole's relative backward error in the scaled
  polynomial, which meets the method's `tol`, or under
  [`Monodromy`](@ref) with a pump the first-order bound of the
  multiplier's error relative to it, from the measured error of the map
  as formed and the eigensolve's. It excludes timestep error,
  which `rateerrors` estimates separately.
- `rateerrors`: for pumped [`Monodromy`](@ref), an estimate of each real
  part's timestep error. The selected modes are propagated through a
  period in twice the steps, their line histories resampled and read
  back in the coarse coordinates, and the refined map projected onto
  their right and left vectors, `G = (VL' VR) \\ VL' M2 VR`, which follows
  their mixing among themselves. Each mode continues into the
  eigenvector of `G` that carries most of it, of multiplier `μ2`; the
  estimate is `(16/15*abs(log(abs(μ2/μ))) + 8residuals[k])/T`, the coarse
  map's error where it falls as the fourth power of the step, and eight
  times the multiplier's first-order error for the rounding. `Inf`
  means no refined mode continues the mode (see `frequencyerrors`), or
  the refined map is past the floating point range. Mixing with modes beyond
  `nev` is not followed, and a map too coarse for its error to fall so
  can have more error than its estimate. `abs(real(poles[k])) >
  rateerrors[k]` is evidence of a resolved sign, growth where
  `real(poles[k]) > rateerrors[k]` and decay where
  `real(poles[k]) < -rateerrors[k]`, not a certificate: confirm it by
  doubling `steps`, which cuts the estimate about sixteenfold once the
  steps resolve the mode, and where modes crowd by a larger `nev`.
  For [`DenseSpectrum`](@ref), and [`Monodromy`](@ref) without a pump, a
  bound of each pole's error in double precision: the radius of a disc
  about it which holds a pole of the circuit's matrices as assembled, by
  the Newton-Kantorovich theorem on the pole and its vector together,
  from the residual with the rounding of its evaluation and of the
  terms summed into each coefficient, a floating component's
  capacitances among them, the inverse of the derivative there, taken
  as computed, and the second derivative, entry by entry. A pole's sign
  is resolved where `abs(real(poles[k])) > rateerrors[k]`. `Inf` where
  the theorem's condition does not hold: at a multiple pole, at one too
  near another to be told from it, and at one decided by entries which
  cancel far below their rows, whose sign double precision does not
  show.
  `nothing` for
  [`ShiftInvert`](@ref) and [`ContourIntegral`](@ref). For every method
  the result derives no verdict from it: a pole whose real part is within
  its estimate is returned as found, and the sign is for the caller to
  judge.
- `frequencyerrors`: for pumped [`Monodromy`](@ref), the same estimate
  of each imaginary part's timestep error, from the change of the
  multiplier's phase, `(16/15*abs(angle(μ2/μ)) + 8residuals[k])/T`. A
  mode is continued where one refined mode alone carries it and its
  phase moves by less than the phase itself and its bound: a mode above
  the step's resolution, placed by the rule at an alias that moves with
  the step, is not, its errors are `Inf`, and the result is not
  converged; `searches` counts such modes as `uncontinued`. `nothing`
  for the other methods.
- `edgeweights`: the fraction of each mode's squared amplitude, node
  voltage over `frequencyscale` and junction flux together, in the
  outermost harmonics, zero without a pump: the lowest and the highest
  of each set of harmonics the pump's modulation couples, the two
  outermost retained where it couples them all, and those of each
  parity where it couples every second one, as a pump which modulates
  at its even harmonics alone does. A large one says to retain
  more harmonics in a polynomial method, and a wider profile under the
  period map; a small one bounds no truncation error. The sets are the
  whole circuit's: where parts which nothing connects are modulated at
  different harmonics, solve each part by itself to read its own.
- `nodevoltage`, `junctionflux`: each mode's coefficients, `(mode, node,
  pole)` in volts and `(mode, junction, pole)` in webers, normalized
  together, along `modes`, `nodes` (ground excluded) and
  `junctionbranches` (the junctions' branches in the compiled circuit,
  whose orientation sets the sign). For a nonzero profile,
  `sum(abs2, nodevoltage[:,:,k]/frequencyscale) + sum(abs2, junctionflux[:,:,k])`
  is one. The mode's amplitude and global phase are arbitrary; these
  coefficients do not predict a driven oscillation amplitude. Harmonic
  `n` has angular frequency `imag(s) + n*pumpfrequency`.
- `stateedgeweights`: the same fraction for the states of rational
  blocks, which depends on their realization, and under
  [`Monodromy`](@ref) the waves leaving the lines' ports with them, in
  the voltage they carry over `frequencyscale`.
- `internalonly`: modes whose node/junction content is negligible beside
  their balanced rational-state content or, under pumped Monodromy, the
  waves leaving their lines' ports; their exported profiles are zero and
  their dominant harmonic is selected from those states and waves. Zero
  profiles do not imply that a mode is absent or stable.
- `harmonics`: each mode's dominant harmonic, the `n` whose coefficients
  carry most of its squared amplitude, by the norm of `edgeweights` (by
  its states' and waves' for a mode internal to blocks and lines): the
  mode lives mostly at
  the angular frequency `imag(s) + n*pumpfrequency`, which tells a pole's
  Floquet aliases apart by their content, and one whose dominant harmonic
  is an outermost retained one is shaped by the truncation. Under
  [`Monodromy`](@ref) a flux held constant in a loop of inductors, whose
  node voltages and junction fluxes vanish, is placed by its node fluxes,
  at zero frequency, and its profile is zero.
- `shiftindices`: the shift of [`ShiftInvert`](@ref) each pole was found
  near, zero for the other methods.
- `searches`: diagnostics for each search. A shift records requested and
  converged counts, the products of the shifted and inverted operator
  taken by the search and by the check for a nearer pole together, and
  whether that check found the search `complete` (see
  [`ShiftInvert`](@ref)). A
  contour records quadrature, rank and capacity, saturation, changes in
  poles and moments, the
  nearest pole's distance to the circle, and whether its rank cut is
  `masked` (see [`ContourIntegral`](@ref)). Pumped Monodromy records steps,
  period, the multipliers not classified as unresolved (`multipliers`),
  how many of the largest were tested against their own error
  bounds (`tested`), gauge directions removed, line-history columns, and
  the largest magnitude an unresolved multiplier can reach within its
  bound (`unresolvedreach`), the selected modes the map at twice the
  steps does not continue (`uncontinued`, see `frequencyerrors`), and how the chosen modes' vectors were
  formed (`eigenvectors`: `:schur` on the host, `:inverse` or
  `:transpose` on a device, see [`Monodromy`](@ref)).
  Multipliers within `eps()*opnorm(M,1)` of zero after balancing are
  classified as unresolved without an individual test and do not count
  in `tested`; their reach is the radius of a circle about zero which
  holds them in every map within the period map's error, infinite where
  none is found (see [`Monodromy`](@ref)). With `nev = :all` every
  multiplier above that threshold is tested against its own bound;
  with a smaller `nev` the untested ones are taken against the threshold
  alone, as well conditioned, so the counts can depend on `nev`.
  DenseSpectrum and the unpumped Monodromy fallback record the finite
  `degree` and the number of singular values of the leading coefficients
  `undecided`, between the rounding of their stored entries and the
  worst case of their decomposition and roundings, kept in the degree
  unless one cannot be resolved from a null one (see
  [`DenseSpectrum`](@ref)).
- `converged`: whether the finite eigensolve/search met its acceptance
  checks. Polynomial/contour candidates must meet `tol`; `rejected`
  counts failed candidates. A shift's search must also find no pole
  nearer it than those it holds (see [`ShiftInvert`](@ref)). Pumped
  Monodromy is converged where no multiplier it leaves unresolved can
  reach the unit circle within its bound, or where its `nev` modes all
  lie above every one which can (see [`Monodromy`](@ref)), and every
  selected mode is continued by the map at twice the steps. The dense
  spectrum is not converged where a singular value of the leading
  coefficients is undecided, kept or, where it cannot be resolved from a
  null one, dropped, or where a pole is decided by the rounding of the
  sums its coefficients are stored as (see [`DenseSpectrum`](@ref)).
  This field does not establish discretization
  accuracy, search completeness for the physical circuit, or stability.
- `infinite`: the infinite eigenvalues of the companion pencil, for
  [`DenseSpectrum`](@ref) twice the unknowns less the degree of the
  polynomial's determinant (see there),
  those [`ShiftInvert`](@ref)'s searches came upon (see there), or the
  multipliers of the period map within the eigensolve's error of zero,
  eps times the norm of the balanced map, and those of the largest whose
  own error bound is not under `multipliertol` of them (see
  [`Monodromy`](@ref)): its algebraic directions, the modes damped
  beyond a period's precision and the zeros its roundoff moved, or, where
  `converged` is false for them, modes it does not resolve. The map tests
  its largest multipliers against their own bounds until `nev` pass, and
  the others against the bound of a well conditioned one alone, so that
  the count is the eigensolve's for every multiplier with `nev = :all` and
  can be smaller with fewer; `nothing` for [`ContourIntegral`](@ref).
- `pumpfrequency`, `frequencyscale`: angular frequencies in rad/s.
- `method`: the method which found the poles.

A physical mode has Floquet aliases `s + im*k*pumpfrequency`. Harmonic
truncation can perturb these copies differently; polynomial methods
return the candidates they find. A pole found near two shifts is returned
twice. The period map returns one representative per selected mode, up to `nev`.
`converged` concerns the eigensolve:
neither it nor a dense spectrum establishes that the circuit has no
unstable mode the truncation in harmonics or in steps misses.
"""
struct HBStabilityResult
    poles::Vector{ComplexF64}
    residuals::Vector{Float64}
    rateerrors::Union{Nothing,Vector{Float64}}
    frequencyerrors::Union{Nothing,Vector{Float64}}
    edgeweights::Vector{Float64}
    nodevoltage::Array{ComplexF64,3}
    junctionflux::Array{ComplexF64,3}
    modes::Vector{Tuple{Int}}
    nodes::Vector{String}
    junctionbranches::Vector{Int}
    shiftindices::Vector{Int}
    searches::Vector{NamedTuple}
    converged::Bool
    infinite::Union{Nothing,Int}
    rejected::Int
    pumpfrequency::Float64
    frequencyscale::Float64
    stateedgeweights::Vector{Float64}
    internalonly::BitVector
    harmonics::Vector{Int}
    method::Any
end

"""
    ShiftInvert(shifts; nev = 6, krylovdim = max(30, 3nev), restarts = 200,
        tol = 1e-9)

The method of [`hbstability`](@ref) which finds the `nev` poles nearest
each of the complex `shifts`, in inverse seconds; `imag(shift) = 2pi*f`
searches near the frequency `f` in Hz. Each shift takes one
factorization of the polynomial there, and ArnoldiMethod's restarted
Schur iteration on the companion pencil shifted and inverted through it,
which never forms the pencil, with at most `krylovdim` basis vectors and
`restarts` restarts, to the tolerance `tol`, which bounds the residual a
pole is accepted with as well. The iteration starts from a fixed vector,
and where its Krylov space closes before it holds the poles asked for, as
it does at a repeated pole, continues from vectors drawn from a generator
seeded alike at every search, so a search gives the same poles at every
call and leaves the caller's random stream alone. A shift exactly at a
pole makes the polynomial singular there; move it off by a little.

A search for more poles than lie near its shift comes upon the pencil's
infinite eigenvalues, which the inversion maps to zero. Of its
candidates which fail the polynomial, those which outnumber the finite
poles it can still have are `infinite`: the degree of the polynomial's
determinant, which the sums of its rows' and of its columns' degrees
bound, less the poles the search accepted. The others are `rejected`, a
remote finite pole the search did not resolve among them, and the
search has not converged.

A search can converge on poles which are not the nearest, as where its
Krylov space reaches a repeated pole late, so each one is checked for a
pole it passed over: the vectors of its converged Schur form span an
invariant subspace, and the pencil's other eigenvalues are those of the
operator deflated by it, a further copy of a repeated pole it holds
among them. An Arnoldi iteration on the deflated operator, from
another fixed start vector, looks for a pole nearer the shift than the
farthest held, its shifted and inverted eigenvalue larger than theirs
by more than `tol` relative to them, within which the two are a tie.
Where the search holds candidates the polynomial refuses, infinite
eigenvalues the rounding moves off zero, the one found must be accepted
by the polynomial as a pole is, and one it does not accept is iterated
to rounding before it is taken for none. The iteration ends without
one only where its largest eigenvalue is
converged and none of the others it holds, with its residual times its
condition, reaches the held ones, so that eigenvalues which crowd do
not hide one another.
Where it finds a pole, or does not end within the search's own
`restarts`, the shift's search records `complete = false` and the
result is not converged; a larger `nev` takes in the pole passed over.
It is no certificate either, as an iteration from a start vector
without a part along a pole cannot find it, and a residual bounds an
eigenvalue's distance to first order only.
"""
struct ShiftInvert
    shifts::Vector{ComplexF64}
    nev::Int
    krylovdim::Int
    restarts::Int
    tol::Float64
end
function ShiftInvert(shifts; nev::Integer = 6, krylovdim::Integer = max(30, 3nev),
        restarts::Integer = 200, tol::Real = 1e-9)
    s = shifts isa Number ? ComplexF64[shifts] : ComplexF64.(collect(shifts))
    (!isempty(s) && all(isfinite, s)) || throw(ArgumentError("shifts must be nonempty and finite."))
    (1 <= nev < krylovdim && restarts >= 0) || throw(ArgumentError(
        "require 1 <= nev < krylovdim, a basis with room to grow, and restarts >= 0."))
    (isfinite(tol) && tol > 0) || throw(ArgumentError("tol must be finite and positive."))
    return ShiftInvert(s, Int(nev), Int(krylovdim), Int(restarts), Float64(tol))
end

"""
    DenseSpectrum(; tol = 1e-9, maxunknowns = 1000)

The method of [`hbstability`](@ref) which finds every finite pole of the
truncated problem, its Floquet aliases included, by the QZ algorithm on
its companion pencil formed densely, twice the unknowns square: the
reference for a small circuit. Its time grows as the cube of the
unknowns, every node's harmonics counted, so a problem of more than
`maxunknowns` is refused before its pencil is formed; [`Monodromy`](@ref)
finds the selected least damped modes of a pumped circuit, and
[`ShiftInvert`](@ref) the poles near given frequencies. A pole is
accepted with a residual under `tol`, and a simple one with a row-wise
backward error under `tol` as well, the residual of each equation
relative to that equation's coefficients, which neither the frequency
scale nor the units decide; where the eigensolve leaves it above, it is
refined by Newton's iteration on the polynomial, and a pole the iteration
does not bring under `tol`, or moves toward another, is rejected and the
result not converged. The eigensolve holds a pole to roundoff relative to
the frequency scale, which a small backward error does not improve where
the pole is decided by entries small beside their rows, so a simple pole
more than `tol/eps()` above or below the frequency scale is refined until
Newton's step is at roundoff of it, unless the iteration leaves the pole's
basin. The number of finite poles is the
degree of the polynomial's determinant: the sum of its column degrees
(two for a node with a capacitor, one for a node with only conductance
or for a rational block's state, zero for an inductive node, a coupled
inductor's current or a port current, a common voltage one less) once
unimodular column operations have made the matrix of their leading
coefficients nonsingular, as at a floating capacitor or a perfect
coupling it is not. That matrix's rank is decided on its own scale, its
rows and columns scaled so that the entries of its transversal of
largest product are one and no other exceeds them, a transversal the
frequency scale and the units do not change: a singular value within
the rounding of the matrix's
stored entries, half an `eps()` of each, is zero, and its direction
infinite, since a singular matrix rounded on storage reaches it, where
a vector also cancels the coefficients row by row within the rounding of
the terms it sums, a test no scaling of the rows or columns changes; a
small singular value alone, which a scaling can make of a matrix far
from singular, takes no pole, and without such a vector the direction
is kept, undecided. One
above that but within the worst case, `eps()` times the size of the
block of rows and columns the matrix's entries join times its largest
singular value, the decomposition's error, plus four times that rounding,
for an entry rounded in its assembly, scaling and equilibration, cannot
be told from zero in double precision; it is kept, so that its pole,
finite in the circuit as given, is not lost, the search records it as
`undecided`, and the result is not converged; where its direction
cannot be resolved from that of a zero one beside it, it is infinite
instead, still undecided. The band between the two
is at least six times its lower edge for every block, so that the
degree does not change between two converged results with a rounding of
the coefficients, such as a change of the frequency scale. A capacitance
within a rounding of the sum it enters is lost on storage, and the
result is that of the circuit without it; a pole which has a bound in
`rateerrors` for the stored polynomial and none with the terms of its
sums is decided by their rounding, and the result is not converged. The pencil of the reduced polynomial has exactly that many finite
eigenvalues and an infinite one of index one for each algebraic unknown,
set aside as those nearest infinity, an order no frequency scale
changes; the other eigenvalues of the `2n`-square companion pencil are
counted in `infinite`. No eigenvalue is judged against infinity by a
tolerance, however fast a pole is beside the others.
"""
struct DenseSpectrum
    tol::Float64
    maxunknowns::Int
end
function DenseSpectrum(; tol::Real = 1e-9, maxunknowns::Integer = 1000)
    (isfinite(tol) && tol > 0) || throw(ArgumentError("tol must be finite and positive."))
    maxunknowns >= 1 || throw(ArgumentError("maxunknowns must be positive."))
    return DenseSpectrum(Float64(tol), Int(maxunknowns))
end

"""
    ContourIntegral(center, radius; quadrature = 64, moments = 4,
        probes = 12, ranktol = 1e-10, changetol = 1e-6, refinements = 3,
        tol = 1e-9, maskmargin = 10)

The method of [`hbstability`](@ref) which finds the poles inside the
circle of `center` and `radius`, in inverse seconds, by the block moment
integral of Beyn (Linear Algebra Appl. 436, 2012, 3839), the method for
[`LaplaceResponse`](@ref) models and exact [`TransmissionLine`](@ref)
delays, whose operator is not a polynomial; [`Monodromy`](@ref) takes
the lines of a pumped circuit as well. It factors the operator at
`quadrature` points of the circle, refactoring its fixed pattern, and
doubles the points, keeping those it has, up to `refinements` times,
until the poles move by less than `changetol` of the radius and the
moments by less than `changetol` of the mean norm of the solves sampled
on the circle. `probes` right hand sides and `moments` moments bound how
many poles it holds, `ranktol` cuts the moments' rank relative to the
larger of their largest singular value and that mean norm, so that an
empty circle converges, and a pole is accepted with a residual under
`tol`. The moments hold a pole to the roundoff of the largest solve on
the circle, which a delay raises where the circle reaches far to the
left of the poles, so a pole of the agreed rules which misses `tol` is
refined on the operator by Newton's iteration, and taken where it stays
within `changetol` of the radius and inside the circle, with a smaller
residual. The cut is the scale of the moments' roundoff, set by the
solves where they are largest, and a pole's moment below it is left out;
the operator is equilibrated by rows and columns first, so that the
units of the unknowns, among them the fluxes of nodes no capacitance
touches, do not set the solves' scale apart from the poles'.
While the cut stays under the smallest solve on the circle no pole whose
moment reaches that solve is cut; where a delay's growth to the left
raises the mean of the solves so far over the least that the cut exceeds
the smallest solve over `maskmargin`, poles of the size of the solves on
the quiet side can be left out, and the search records `masked = true`
and is not converged: a smaller circle, or one further to the right,
resolves it. A larger `maskmargin` masks sooner, and with it too a pole
whose moment is under `ranktol` of the mean norm is not seen. The cut is
masked as well where a singular value of the moments under it exceeds
`maskmargin` times their measured error, the change between the last two
rules: a pole whose residue is small beside a part of the solves that is
analytic inside the circle, the residue of a pole outside it, can be
resolved by the moments and still be cut; a smaller `ranktol` returns it. A saturated
rank, a masked cut or a failed check sets
`converged = false`, and so does a pole found `probes` times, of fewer
probes than unknowns, whose copies beyond the probes' span the moments
cannot show (`multiplicity` and `unresolved` in the search's record):
more probes resolve it. The checks are numerical, not a certified count
of the poles. Keep the poles away from the circle, and the branch cuts of an
analytic response outside it.
"""
struct ContourIntegral
    center::ComplexF64
    radius::Float64
    quadrature::Int
    moments::Int
    probes::Int
    ranktol::Float64
    changetol::Float64
    refinements::Int
    tol::Float64
    maskmargin::Float64
end
function ContourIntegral(center::Number, radius::Real; quadrature::Integer = 64,
        moments::Integer = 4, probes::Integer = 12, ranktol::Real = 1e-10,
        changetol::Real = 1e-6, refinements::Integer = 3, tol::Real = 1e-9,
        maskmargin::Real = MASKMARGIN)
    (isfinite(center) && isfinite(radius) && radius > 0) || throw(ArgumentError(
        "the contour's center must be finite and its radius finite and positive, in inverse seconds."))
    (quadrature >= 8 && moments >= 1 && probes >= 1 && refinements >= 1) || throw(ArgumentError(
        "require quadrature >= 8, moments >= 1, probes >= 1 and refinements >= 1."))
    all(t -> isfinite(t) && 0 < t < 1, (ranktol, changetol)) || throw(ArgumentError(
        "ranktol and changetol must lie strictly between zero and one."))
    (isfinite(tol) && tol > 0) || throw(ArgumentError("tol must be finite and positive."))
    (isfinite(maskmargin) && maskmargin >= 1) || throw(ArgumentError("maskmargin must be finite and at least one."))
    return ContourIntegral(ComplexF64(center), Float64(radius), Int(quadrature), Int(moments),
        Int(probes), Float64(ranktol), Float64(changetol), Int(refinements), Float64(tol),
        Float64(maskmargin))
end

"""
    hbstability(circuit, circuitdefs = Dict(); nonlinear = nothing,
        Nmodulationharmonics = (8,), method = Monodromy(),
        pumpfrequency = nothing, frequencyscale = nothing,
        factorization = JosephsonCircuits.KLUFactorization())

The local stability of the periodic operating point `nonlinear`, a
converged [`hbnlsolve`](@ref) solution with one pump frequency, or of
zero junction phase without one, where no current source drives a
circuit with junctions: the temporal poles of the circuit
linearized about it, as an [`HBStabilityResult`](@ref), whose real parts
tell whether a small perturbation of the orbit grows. They say nothing of
what larger perturbations do, and settle the orbit's stability only as
far as the truncation, in harmonics or steps, is converged. The circuit
and its definitions must be those of the operating point: a circuit of
other equations (see [`checkoperatingpoint`](@ref)) or other inductances
is refused, and so is one at other component values of which the
operating point is not a solution, its harmonic balance residual on the
circuit given, from its whole state (node fluxes, the port currents of
scattering blocks and the average voltages of a direct current block),
above three times the tolerance it was solved to. Commensurate drives are
harmonics of its one pump.

The perturbation is expanded in every harmonic `-H:H` of
`Nmodulationharmonics = (H,)`, whatever the pump's symmetry, over the
junction modulation [`hblinsolve`](@ref) samples from the same operating
point; without an operating point or `pumpfrequency` it has the one
harmonic `0`. `pumpfrequency` gives the fundamental of pumped blocks
without an operating point, and must agree with one. The polynomial
methods truncate the perturbation at these harmonics: converge their
poles in the pump's harmonics and in these, which `edgeweights` and a
solve at a larger `H` tell. The period map, [`Monodromy`](@ref), takes
them as the width of its profiles alone, requiring `2H + 1 <= steps`.
Converge its poles in the pump's harmonics and in its `steps`. Its
`rateerrors` is an estimate from the map at twice the steps, not a
bound; near zero growth, compare full solves at increasing `steps`.

Choose a method for the desired spectral coverage:

- [`Monodromy`](@ref)`()` returns up to 10 least damped resolved modes of
  a pumped circuit, one representative each, including line delays.
  Set `nev` to change that count. It is not converged where a multiplier
  it does not resolve may be a growing mode. Without a pump it uses
  `DenseSpectrum()` with the default 1000-unknown limit.
- [`DenseSpectrum`](@ref) returns accepted finite poles of a small
  harmonic truncation, including aliases. It is not converged where it
  cannot tell in double precision whether a pole is finite, as at a
  capacitance whose ratio to the largest beside it is between half an
  `eps()` and a few `eps()`, up to `eps()` times the number of unknowns
  they couple; it keeps such a pole.
- [`ShiftInvert`](@ref) searches near specified complex frequencies.
- [`ContourIntegral`](@ref) searches inside a circle. It is required for
  [`LaplaceResponse`](@ref) models and exact delays without a pump.

A shift or contour search can miss instabilities outside its region.
`factorization` factors the polynomial on the host,
[`KLUFactorization`](@ref) or [`LUFactorization`](@ref), refactoring
its fixed pattern, and the transient's steps for the period map on the
host. `frequencyscale`, an angular frequency, scales the polynomial: the
pump frequency by default, or a natural frequency of the unpumped
circuit; it changes no pole.

The variational equation is `Q(s) = K + G (s + D) + C (s + D)^2`, with
`D = diag(im*n*pumpfrequency)` and the junction stiffness along the orbit
in `K`. Floating flux references are replaced by voltages to retain
physical zero poles and RC decay. Ports keep their terminations, and
independent sources are held fixed.

Supported models include real constant lumped elements, mutual inductors,
junctions, nonlinear inductors, constant and [`RationalScattering`](@ref)
blocks with internal states, and [`LinearizedScattering`](@ref) blocks.
Use a polynomial method for constant/rational conversion harmonics, or
[`ContourIntegral`](@ref) for analytic Laplace harmonics. Pumped
[`Monodromy`](@ref) requires a supported time-domain realization.
Tabulated data or a callable of real frequency needs a causal rational
fit or [`LaplaceResponse`](@ref); complex constant lumped values are
refused. Refine a positive pole in harmonics or steps before interpreting
it as an instability of the physical circuit.

# Examples
```jldoctest
julia> c = Circuit([(:r, 1, 0, Resistor(2.0)),
                   (:c, 1, 0, Capacitor(0.5)),
                   (:l, 1, 0, Inductor(2.0))]);

julia> p = hbstability(c);

julia> sort(imag.(p.poles)) ≈ [-sqrt(3)/2, sqrt(3)/2]
true

julia> all(isapprox.(real.(p.poles), -0.5)) && p.converged
true
```
"""
function hbstability(circuit::CompilableCircuit,
        circuitdefs::AbstractDict = Dict{Symbol,Any}(); nonlinear = nothing,
        Nmodulationharmonics = (8,), method = Monodromy(),
        pumpfrequency = nothing, frequencyscale = nothing,
        factorization = KLUFactorization())
    method isa Union{Monodromy,ShiftInvert,DenseSpectrum,ContourIntegral} || throw(ArgumentError(
        "method is Monodromy(), DenseSpectrum(), ShiftInvert(shifts) or ContourIntegral(center, radius)."))
    factorization isa Union{KLUFactorization,LUFactorization} || throw(ArgumentError(
        "hbstability factors on the host: give JosephsonCircuits.KLUFactorization() or JosephsonCircuits.LUFactorization()."))
    psc = compile(circuit)
    if method isa Monodromy
        Nmodulationharmonics isa Tuple{Int} && Nmodulationharmonics[1] >= 0 ||
            throw(ArgumentError("Nmodulationharmonics must be a tuple (H,) with H >= 0."))
        sys = hbpolesystem(psc, circuitdefs, nonlinear, (0,), frequencyscale; pumpfrequency)
        # the transient carries a line's history, and no Laplace model
        laplacemodels(psc, circuitdefs) && throw(ArgumentError(
            "LaplaceResponse models need method = ContourIntegral(center, radius)."))
        # Without a pump the map of a period is the exponential of the
        # polynomial, whose roots are found directly, and a delay's are
        # not. Each path is reached dynamically, so that a call compiles
        # the one it takes and not the other with it.
        if iszero(sys.pumpfrequency)
            isempty(sys.terms) || throw(ArgumentError(
                "without a pump, exact delays need method = ContourIntegral(center, radius)."))
            return Base.invokelatest(densepoles, sys, DenseSpectrum(), method)::HBStabilityResult
        end
        # the transient of the operating point, its pumped blocks converting
        # as harmonic balance and the polynomial take them, always on
        p = alwayson(Base.invokelatest(transientproblem, psc, circuitdefs;
            sources = isnothing(nonlinear) ? TransientSource[] : orbitsources(nonlinear))::TransientProblem)
        return Base.invokelatest(polemonodromy, method, psc, p, nonlinear, sys,
            only(Nmodulationharmonics), factorization)::HBStabilityResult
    end
    sys = hbpolesystem(psc, circuitdefs, nonlinear, Nmodulationharmonics,
        frequencyscale; pumpfrequency)
    method isa ContourIntegral || isempty(sys.terms) || throw(ArgumentError(
        "exact delays and LaplaceResponse models need method = ContourIntegral(center, radius), and the lines of a pumped circuit take Monodromy() too."))
    return polesolve(method, sys, factorization)
end

# The stiffness of the mutually coupled inductors in the node basis,
# `Kc = transpose(Rc)*inv(L)*Rc`, `L` the inductance matrix of the coupled
# inductors, and `Rc` the rows of the incidence `Rbn` of their branches
# `coupled`: the largest 1-norm of the stiffness
# of a coupled group, the inductors joined by couplings, each group with its
# own rows of `L` and of `Rc` on the nodes it touches. That is the 1-norm
# of `Kc` where no two groups share a node, and at least that norm over
# the most groups meeting at a node otherwise. A group of at most
# `exactorder` branches takes its exact norm from a dense LU
# ([`densestiffness`](@ref)), which no numbering of the nodes or branches
# changes beyond rounding; a larger one takes an estimate from one sparse
# factorization of its `L` and a few products with it
# ([`sparsestiffness`](@ref), with `columns`, `iterations` and `seed` of
# [`onenormestimate`](@ref)), so that the cost grows with the groups as
# their factorizations' do, and which is the norm itself wherever the
# estimate reaches it. A group whose `L` is singular to working precision,
# a perfect coupling, whose inverse would be rounding (one which does not
# factorize, or whose reciprocal 1-norm condition number is below its
# order times `rtol`, the tolerance of `pinv`), adds nothing; the other
# groups count whatever such a group holds. With `singular`, the result is
# instead the largest stiffness of the singular groups' inductors each
# alone, the 1-norm of `transpose(Rn)*inv(Diagonal(L))*Rn`
# (`ownstiffness`), which no coupling cancels: the unit of a circuit with
# no other stiffness and no damping. Each group's matrices are gathered
# from the columns of `L` and of the transposed incidence, so that the
# cost grows with the groups' entries, not with the circuit's width.
function coupledstiffness(L::SparseMatrixCSC, coupled,
        Rbn::AbstractMatrix; rtol::Real = eps(), exactorder::Integer = 32,
        columns::Integer = 4, iterations::Integer = 5, seed::Integer = 1,
        singular::Bool = false)
    isempty(coupled) && return 0.0
    # each coupled inductor's nodes, a column of the transposed incidence
    Rt = SparseMatrixCSC{Float64,Int}(sparse(transpose(Rbn[coupled, :])))
    branchat, nodeat = zeros(Int, size(L, 1)), zeros(Int, size(Rt, 1))
    stiffness = 0.0
    for group in coupledgroups(L)
        Lg, Rn = groupmatrices(L, Rt, group, branchat, nodeat, length(group) <= exactorder)
        term = Lg isa Matrix ? densestiffness(Lg, Rn, rtol) :
            sparsestiffness(Lg, Rn, rtol; columns, iterations, seed)
        singular && (term = iszero(term) ? ownstiffness(Lg, Rn) : 0.0)
        stiffness = max(stiffness, term)
    end
    return stiffness
end

# The rows and columns of `L` of a coupled `group` of branches, dense
# where `dense`, and their incidence `Rn` on the nodes they touch with a
# nonzero entry, by increasing node, from the columns of `L` and of the
# transposed incidence `Rt`: `L[group, group]` and the columns `nodes` of
# `transpose(Rt)[group, :]`, each entry stored as there. `branchat` and
# `nodeat`, zero on entry, number the group's branches and nodes in turn
# and are left zero.
function groupmatrices(L::SparseMatrixCSC, Rt::SparseMatrixCSC{Float64,Int}, group,
        branchat::Vector{Int}, nodeat::Vector{Int}, dense::Bool)
    g = length(group)
    for (k, b) in enumerate(group)
        branchat[b] = k
    end
    nodes = Int[]
    for b in group, p in nzrange(Rt, b)
        i = rowvals(Rt)[p]
        if !iszero(nonzeros(Rt)[p]) && iszero(nodeat[i])
            nodeat[i] = 1
            push!(nodes, i)
        end
    end
    sort!(nodes)
    for (k, i) in enumerate(nodes)
        nodeat[i] = k
    end
    rows, cols, vals = Int[], Int[], Float64[]
    for (k, b) in enumerate(group), p in nzrange(Rt, b)
        i = rowvals(Rt)[p]
        iszero(nodeat[i]) && continue
        push!(rows, k); push!(cols, nodeat[i]); push!(vals, nonzeros(Rt)[p])
    end
    Rn = sparse(rows, cols, vals, g, length(nodes))
    # a coupled group's columns of L hold no row outside it but stored zeros
    Lrows, Lcols, Lvals = Int[], Int[], eltype(L)[]
    for (k, b) in enumerate(group), p in nzrange(L, b)
        i = branchat[rowvals(L)[p]]
        iszero(i) && continue
        push!(Lrows, i); push!(Lcols, k); push!(Lvals, nonzeros(L)[p])
    end
    Lg = dense ? Matrix(sparse(Lrows, Lcols, Lvals, g, g)) : sparse(Lrows, Lcols, Lvals, g, g)
    branchat[group] .= 0
    nodeat[nodes] .= 0
    return Lg, Rn
end

# The coupled groups of a symmetric `L`: the connected components of the
# graph of its nonzero entries, each its rows increasing, listed by their
# first row.
function coupledgroups(L::SparseMatrixCSC)
    n = size(L, 1)
    label = zeros(Int, n)
    groups = Vector{Int}[]
    for first in 1:n
        iszero(label[first]) || continue
        members = [first]
        label[first] = length(groups) + 1
        k = 1
        while k <= length(members)
            j = members[k]
            for p in nzrange(L, j)
                i = rowvals(L)[p]
                if iszero(label[i]) && !iszero(nonzeros(L)[p])
                    label[i] = length(groups) + 1
                    push!(members, i)
                end
            end
            k += 1
        end
        push!(groups, sort!(members))
    end
    return groups
end

# The largest column sum of magnitudes of `A`, each summed down its rows
# in order, those of a sparse `A` over its stored entries.
function maxcolumnsum(A::AbstractMatrix)
    norm = 0.0
    for j in axes(A, 2)
        total = 0.0
        for i in axes(A, 1)
            total += abs(A[i, j])
        end
        norm = max(norm, total)
    end
    return norm
end
function maxcolumnsum(A::SparseMatrixCSC)
    norm = 0.0
    for j in axes(A, 2)
        total = 0.0
        for p in nzrange(A, j)
            total += abs(nonzeros(A)[p])
        end
        norm = max(norm, total)
    end
    return norm
end

# The products of an incidence `R`, its entries -1, 0 or 1, with the
# columns of `X`: `R*X`, each row's entries added by increasing column,
# and `transpose(R)*X`, each column's by increasing row, an order which
# no library chooses.
function incidenceproduct(R::SparseMatrixCSC, X::AbstractMatrix)
    Y = zeros(eltype(X), size(R, 1), size(X, 2))
    for c in axes(X, 2), j in axes(R, 2), p in nzrange(R, j)
        Y[rowvals(R)[p], c] += nonzeros(R)[p]*X[j, c]
    end
    return Y
end
function incidencetransposeproduct(R::SparseMatrixCSC, X::AbstractMatrix)
    Y = zeros(eltype(X), size(R, 2), size(X, 2))
    for c in axes(X, 2), j in axes(R, 2), p in nzrange(R, j)
        Y[j, c] += nonzeros(R)[p]*X[rowvals(R)[p], c]
    end
    return Y
end

# The 1-norm of `transpose(Rn)*inv(Diagonal(L))*Rn`, the stiffness of the
# inductors of a coupled group each without its couplings, for a group
# whose `L` is singular, where its own stiffness would be rounding.
function ownstiffness(L::AbstractMatrix, Rn::SparseMatrixCSC{Float64,Int})
    d = [inv(abs(L[b, b])) for b in axes(L, 1)]
    return maxcolumnsum(transpose(Rn)*Diagonal(d)*Rn)
end

# The exact 1-norm of `transpose(Rn)*inv(L)*Rn` for a small dense `L`, or
# zero where `L` is singular to working precision: an exactly zero pivot,
# or a reciprocal 1-norm condition number `1/(opnorm(L, 1)*opnorm(inv(L),
# 1))` below its order times `rtol`. The LU with partial pivoting (the
# first largest magnitude down the column), the inverse column by column
# and the products are written out, so that their rounding depends on
# neither the BLAS nor the platform.
function densestiffness(L::Matrix{T}, Rn::SparseMatrixCSC{Float64,Int},
        rtol::Real) where {T}
    g = size(L, 1)
    A = copy(L)
    perm = collect(1:g)
    for k in 1:g
        p = k
        for i in k+1:g
            abs(A[i, k]) > abs(A[p, k]) && (p = i)
        end
        iszero(A[p, k]) && return 0.0
        if p != k
            for j in 1:g
                A[k, j], A[p, j] = A[p, j], A[k, j]
            end
            perm[k], perm[p] = perm[p], perm[k]
        end
        for i in k+1:g
            A[i, k] /= A[k, k]
        end
        for j in k+1:g, i in k+1:g
            A[i, j] -= A[i, k]*A[k, j]
        end
    end
    # the rows of the permuted identity solved by the unit lower and the
    # upper factors
    X = zeros(T, g, g)
    for j in 1:g
        for i in 1:g
            perm[i] == j && (X[i, j] = one(T))
        end
        for k in 1:g, i in k+1:g
            X[i, j] -= A[i, k]*X[k, j]
        end
        for k in g:-1:1
            X[k, j] /= A[k, k]
            for i in 1:k-1
                X[i, j] -= A[i, k]*X[k, j]
            end
        end
    end
    1/(maxcolumnsum(L)*maxcolumnsum(X)) >= g*rtol || return 0.0
    # inv(L)*Rn, each column's branches added by increasing branch
    W = zeros(T, g, size(Rn, 2))
    for c in axes(Rn, 2), p in nzrange(Rn, c), i in 1:g
        W[i, c] += nonzeros(Rn)[p]*X[i, rowvals(Rn)[p]]
    end
    return Base.invokelatest(maxcolumnsum, incidencetransposeproduct(Rn, W))
end

# An estimate of the 1-norm of `transpose(Rn)*inv(L)*Rn` for a large sparse
# `L`, or zero where `L` is singular to working precision: one KLU does
# not factorize, or whose reciprocal 1-norm condition number, from
# `opnorm(L, 1)` and an estimate of `opnorm(inv(L), 1)`, is below its
# order times `rtol`. Both estimates are [`onenormestimate`](@ref)'s, with
# `columns`, `iterations` and `seed`; an estimate is a lower bound of the
# norm, so the condition number from it is an upper bound, which misses a
# singular `L` where the estimate misses its stiff direction. `L` is
# symmetric, so the adjoint of `inv(L)` is its conjugate.
function sparsestiffness(L::SparseMatrixCSC, Rn::SparseMatrixCSC, rtol::Real;
        columns::Integer, iterations::Integer, seed::Integer)
    F = try
        KLU.klu(L)
    catch err
        err isa SingularException && return 0.0
        rethrow()
    end
    solve(X) = F\X
    solveadjoint(X) = conj.(F\conj.(X))
    inverse = onenormestimate(solve, solveadjoint, size(L, 1); t = columns,
        iterations, seed)
    1/(maxcolumnsum(L)*inverse) >= size(L, 1)*rtol || return 0.0
    stiffness(X) = incidencetransposeproduct(Rn, F\incidenceproduct(Rn, X))
    stiffnessadjoint(X) = incidencetransposeproduct(Rn,
        conj.(F\conj.(incidenceproduct(Rn, X))))
    return onenormestimate(stiffness, stiffnessadjoint, size(Rn, 2); t = columns,
        iterations, seed)
end

# SplitMix64 (Steele, Lea and Flood, OOPSLA 2014), a small generator kept
# by its caller, whose draws are the same on every platform: the next 64
# bits of `state`, a uniform value in [-1, 1) from their upper 53, and a
# sign from their highest.
function splitmix!(state::Base.RefValue{UInt64})
    state[] += 0x9e3779b97f4a7c15
    z = state[]
    z = (z ⊻ (z >> 30))*0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27))*0x94d049bb133111eb
    return z ⊻ (z >> 31)
end
uniformdraw!(state) = 2*(Float64(splitmix!(state) >> 11)*2.0^-53) - 1
signdraw!(state) = splitmix!(state) >> 63 == 0 ? 1.0 : -1.0

# whether columns `i` of `S` and `j` of `T`, of signs, are parallel
parallelcolumns(S, i, T, j) = all(k -> S[k, i] == T[k, j], axes(S, 1)) ||
    all(k -> S[k, i] == -T[k, j], axes(S, 1))

"""
    onenormestimate(apply, applyadjoint, n; t = 2, iterations = 5, seed = 1,
        resamples = 8)

An estimate of the 1-norm, the largest column sum of magnitudes, of an `n`
by `n` operator known through its products, `apply(X)` its product with
the `n` by `t` matrix `X` and `applyadjoint(X)` that of its conjugate
transpose: the block algorithm of Higham and Tisseur (SIAM J. Matrix
Anal. Appl. 21, 1185 (2000), algorithm 2.4) with `t` columns, from at
most `iterations` products with the operator and as many with its
adjoint. Its random draws come from a generator of its own, SplitMix64
started at `seed`, so that the estimate is a reproducible function of
the operator and leaves the caller's random stream alone. It is a lower
bound, usually the 1-norm itself. A fixed start misses a direction
orthogonal to every start column, as the all-ones column is to an
antisymmetric one, however large the operator along it; a column of
random draws is orthogonal to a given direction with probability zero,
though the estimate can still stop short when its component there is
small. Step by step:

1. `X` starts with the column of `1/n`, and each further column holds
   draws uniform in [-1, 1), down the column and then across, divided by
   their sum of magnitudes. No row is visited.
2. Each iteration forms `Y = apply(X)`, and the estimate is the largest
   column sum `sum(abs, Y[:, j])`, summed down the rows, the first such
   column on a tie. From the second iteration on, an estimate which does
   not exceed the last ends the algorithm with the last.
3. After the last iteration the estimate is returned. Otherwise `S =
   sgn.(Y)`, `sgn(z) = z/abs(z)` and `sgn(0) = 1`. For a real operator,
   from the second iteration on, every column of `S` parallel (equal or
   opposite) to a column of the last iteration's ends the algorithm; then
   each column of `S` parallel to an earlier one or to one of the last
   iteration's is drawn again, a sign per row, at most `resamples` times.
   `Z = applyadjoint(S)`, and `h[i]` the largest `abs(Z[i, :])`. From the
   second iteration on, a largest `h` at the row whose unit vector gave
   the estimate ends the algorithm.
4. The rows ordered by decreasing `h`, ties by increasing row: when the
   first `t` are all visited the algorithm ends; otherwise `X` becomes the
   unit vectors of the first `t` rows not yet visited, in that order, and
   they are visited.
"""
function onenormestimate(apply, applyadjoint, n::Integer; t::Integer = 2,
        iterations::Integer = 5, seed::Integer = 1, resamples::Integer = 8)
    t = min(t, n)
    state = Ref(UInt64(seed))
    X = zeros(n, t)
    for i in 1:n
        X[i, 1] = 1.0/n
    end
    for j in 2:t
        total = 0.0
        for i in 1:n
            X[i, j] = uniformdraw!(state)
            total += abs(X[i, j])
        end
        for i in 1:n
            X[i, j] = total > 0 ? X[i, j]/total : 1.0/n
        end
    end
    visited = falses(n)
    rows = zeros(Int, t)
    estimate, best = 0.0, 0
    last = nothing
    for k in 1:iterations
        Y = apply(X)
        j, top = 1, -1.0
        for c in axes(Y, 2)
            total = 0.0
            for i in 1:n
                total += abs(Y[i, c])
            end
            total > top && ((j, top) = (c, total))
        end
        k >= 2 && top <= estimate && break
        estimate = top
        k >= 2 && (best = rows[j])
        k == iterations && break
        S = map(z -> iszero(z) ? one(z) : z/abs(z), Y)
        if eltype(S) <: Real
            k >= 2 && allparallel(S, last) && break
            for c in axes(S, 2)
                for attempt in 1:resamples
                    any(d -> parallelcolumns(S, c, S, d), 1:c-1) ||
                        (k >= 2 && anyparallel(S, c, last)) ||
                        break
                    for i in 1:n
                        S[i, c] = signdraw!(state)
                    end
                end
            end
        end
        Z = applyadjoint(S)
        h = [maximum(abs, view(Z, i, :)) for i in 1:n]
        k >= 2 && maximum(h) == h[best] && break
        order = sortperm(h; rev = true, alg = Base.Sort.DEFAULT_STABLE)
        all(i -> visited[i], view(order, 1:t)) && break
        chosen = 0
        X = zeros(n, t)
        for i in order
            visited[i] && continue
            chosen += 1
            rows[chosen] = i
            X[i, chosen] = 1.0
            visited[i] = true
            chosen == t && break
        end
        chosen == t || (X = X[:, 1:chosen]; rows[chosen + 1:end] .= 0)
        last = S
    end
    return estimate
end

# whether the column `c` of `S` is parallel to a column of `T`, and whether
# every column of `S` is, read by functions of their own so that the
# estimate's closures capture no variable it assigns again
anyparallel(S, c, T) = any(d -> parallelcolumns(S, c, T, d), axes(T, 2))
allparallel(S, T) = all(c -> anyparallel(S, c, T), axes(S, 2))

# whether a circuit holds a LaplaceResponse model, as a lumped value or a
# block's response, which the transient does not realize; the pole
# system has refused any other callable already
function laplacemodels(psc::CompiledCircuit, circuitdefs)
    _, dynamic = polelumpedvalues(psc, resolvedvalues(psc, circuitdefs))
    isempty(dynamic) || return true
    return any(psc.scatteringblocks) do cb
        d = cb.definition
        any(p -> p isa CallableMatrixProvider, d isa LinearizedScattering ? d.providers : (d.provider,))
    end
end

# every finite pole, from the dense pencil of the column reduced polynomial
polesolve(method::DenseSpectrum, sys, factorization) = densepoles(sys, method, method)

# The dense spectrum's poles, reported as found by `reported`, which is
# only stored and does not specialize the search. The number of finite
# poles is the degree of the polynomial's determinant, which is the sum of
# its column degrees where the matrix of their leading coefficients is
# nonsingular ([`columnreduce!`](@ref) brings it there by unimodular
# column operations). The pencil of the reduced polynomial built on those
# degrees has exactly that many finite eigenvalues besides an infinite one
# of index one for each algebraic unknown ([`reducedpencil`](@ref)), so no
# eigenvalue is judged against infinity by a tolerance, and the others,
# `2n` less that number, are `infinite`.
Base.@nospecializeinfer function densepoles(sys, method::DenseSpectrum, @nospecialize(reported);
        basin::Real = 1/2, cluster::Real = 1e-2)
    n = size(sys.Q0, 1)
    n <= method.maxunknowns || throw(ArgumentError(reported isa Monodromy ?
        lazy"without a pump the poles are those of the dense spectrum, and its $(n) unknowns exceed the $(method.maxunknowns) it takes by default, its time growing as their cube; give method = DenseSpectrum(maxunknowns = $(n)) for every pole, or ShiftInvert(shifts) for the poles near given frequencies." :
        lazy"the dense spectrum of $(n) unknowns exceeds maxunknowns = $(method.maxunknowns), its time growing as their cube; find selected least damped modes of a pumped circuit with Monodromy(), or the poles near given frequencies with ShiftInvert(shifts)."))
    P = (Matrix(sys.Q0), Matrix(sys.Q1), Matrix(sys.Q2))
    degrees, reductions, undecided = columnreduce!(P)
    values, vectors = reducedpencil(P, degrees)
    found = copy(values)
    norms = map(Q -> vec(sum(abs, Q; dims = 2)), (sys.Q0, sys.Q1, sys.Q2))
    terms = vec(sum(Q -> sum(!iszero, Q; dims = 2), (sys.Q0, sys.Q1, sys.Q2)))
    matrix = PoleMatrixWorkspace(sys)
    work = (; matrix, bordered = borderedpattern(matrix.matrix), column = zeros(ComplexF64, n),
        cache = FactorizationCache(), identity = zeros(ComplexF64, n + 1, n + 1),
        product = zeros(ComplexF64, n + 1, n + 1), inverse = zeros(n + 1, n + 1))
    errors = fill(Inf, length(values))
    for k in eachindex(values)
        unreduce!(view(vectors, :, k), reductions, values[k])
        # A simple pole is accepted on its row-wise backward error, refined
        # where the eigensolve's error, normwise, leaves it above `tol`, and
        # only where the refinement moved it by less than `basin` of its
        # distance to the nearest other finite eigenvalue, so that it is
        # not taken for another pole. A zero pole, within `n*eps()` of
        # zero, and the copies of a multiple one, within `cluster` of each
        # other, whose vectors the eigensolve does not resolve, keep the
        # normwise acceptance of `poleresult`.
        if abs(found[k]) <= n*eps()
            errors[k] = polebound(sys, work, terms, values[k], vectors[:, k])
            continue
        end
        nearest = minimum(j -> j == k || !isfinite(found[j]) ? Inf : abs(found[j] - found[k]), eachindex(found); init = Inf)
        if nearest <= cluster*abs(found[k])
            errors[k] = polebound(sys, work, terms, values[k], vectors[:, k])
            continue
        end
        inbasin(z) = z == found[k] || abs(z - found[k]) < basin*nearest
        z, q, error = refinepole(sys, norms, found[k], vectors[:, k]; tol = method.tol)
        ok = error <= method.tol && inbasin(z)
        # QZ holds an eigenvalue to roundoff in the chordal metric, about
        # `eps()*max(abs(z), 1/abs(z))` relative to `z`, which a small
        # backward error does not reduce where the pole is decided by
        # entries small beside their rows; an accepted pole beyond
        # `tol/eps()` of the frequency scale, above or below, is refined
        # on to roundoff, unless that leaves its basin.
        if ok && !(eps()/method.tol <= abs(z) <= method.tol/eps())
            zc, qc, errorc = refinepole(sys, norms, z, q; tol = method.tol, converge = true)
            errorc <= method.tol && inbasin(zc) && ((z, q) = (zc, qc))
        end
        # the pole's error bound (see `polebound`)
        errors[k] = polebound(sys, work, terms, z, q)
        values[k], vectors[:, k] = ok ? (z, q) : (complex(NaN), q)
    end
    # a pole which the stored polynomial bounds and the terms of its sums
    # do not is decided by their rounding
    stored = map(Q -> abs.(Q), (sys.Q0, sys.Q1, sys.Q2))
    decided = all(eachindex(values)) do k
        isfinite(errors[k]) || !isfinite(values[k]) ||
            !isfinite(polebound(sys, work, terms, values[k], vectors[:, k]; magnitudes = stored))
    end
    # a degree with an undecided rank is kept, its pole reported, and the
    # result not converged
    return poleresult(sys, values, vectors, zeros(Int, length(values)),
        NamedTuple[(degree = sum(degrees), undecided = undecided)],
        iszero(undecided) && decided,
        2n - sum(degrees), method.tol, reported;
        rateerrors = sys.scale .* errors)
end

# The row-wise backward error of the eigenpair `(z, q)` of the polynomial
# of `sys`, the largest over its rows of
# `abs(r[i])/((norms[1][i] + abs(z)*norms[2][i] + abs2(z)*norms[3][i])*norm(q, Inf))`
# with `r = Q(z)*q` and `norms` each coefficient's row 1-norms: the
# smallest relative change of each row of the coefficients which makes
# the pair exact, so that neither the frequency scale, which weighs the
# coefficients alike in every row, nor a row's units decide it, as they
# decide an error relative to the coefficients' whole norms. A row whose
# entries all vanish counts where its residual does not.
function rowwiseerror(sys, norms, z, q)
    r = sys.Q0*q + z*(sys.Q1*q) + z^2*(sys.Q2*q)
    scale = norm(q, Inf)
    return maximum(eachindex(r); init = 0.0) do i
        d = (norms[1][i] + abs(z)*norms[2][i] + abs2(z)*norms[3][i])*scale
        iszero(d) ? (iszero(r[i]) ? 0.0 : Inf) : abs(r[i])/d
    end
end

# A bound of the error of the eigenvalue `z` of the polynomial of `sys`
# with the vector `q`: the radius of a disc about `z` which holds a pole
# of the polynomial as stored, by the Newton-Kantorovich theorem in its
# affine covariant form (Deuflhard and Heindl, SIAM J. Numer. Anal. 16,
# 1979, 1) on the eigenpair's equations `F(q, z) = [Q(z)*q; q[k] - 1]`,
# `k` the largest entry of `q`. With `X` the magnitudes of the inverse of
# the derivative `[Q(z) Q'(z)*q; e' 0]`, the first Newton step is at most
# `w = X[1:n, 1:n]*rho` in `q`, entry by entry, and `alphaz = X[n+1,
# 1:n]'*rho` in `z`, `rho` the residual's magnitude row by row with the
# rounding of its evaluation: `rounding` times the number of the row's
# `terms` and four more, for the products with `z` and its square, times
# the sum of the magnitudes of the row's terms. The norm is `max(abs(dz)/
# alphaz, maximum(abs.(dq) ./ w))`, the first step one, with `w` at least
# the rounding of the entries of `q`; an entry of `q` whose `w` is zero
# stays as it is. The second derivative of `F`, `Q'(z)*(dq*dz' + dq'*dz)
# + 2*Q2*q*dz*dz'`, bounded entry by entry over the ball of twice the
# first step, gives the Lipschitz constant `h` of the derivative relative
# to its inverse in that norm. Where `h` is at most one half the
# equations have a solution within `2*alphaz/(1 + sqrt(1 - 2h))` of `z`,
# between one and two first steps, and no other in a ball about `1/h`
# first steps wide: the bound, and a pole's sign is resolved where its
# real part exceeds it. `Inf` where `h` is larger, at a multiple pole or
# one too near another to be told from it, or where the derivative is
# singular. The magnitudes are those of the terms of the three
# coefficients' entries (`sys.magnitudes`), so that the bound holds for
# the polynomial of the circuit's matrices as assembled, whose sums the
# stored one rounds and, where they cancel within their rounding, sets
# to zero. The inverse is taken as computed, column by column from the
# sparse factors of the derivative, refactored for each pole on one
# pattern in `work`, which holds the polynomial's matrix, the bordered
# one, the factorization's cache and the inverse's buffers, and held
# to the identity within `inversetol`, entry by entry of its product
# with the derivative; `Inf` where it is not. With the magnitudes of the
# stored coefficients for `magnitudes` the bound is that of the stored
# polynomial alone.
function polebound(sys, work, terms, z, q; rounding::Real = eps(Float64), inversetol::Real = sqrt(eps(Float64)),
        magnitudes = sys.magnitudes)
    n = length(q)
    k = argmax(abs.(q))
    isfinite(z) && all(isfinite, q) && !iszero(q[k]) || return Inf
    q = q ./ q[k]
    X = work.inverse
    # the bordered derivative, sparse, on the one pattern every pole's
    # is refactored on
    mul!(work.column, sys.Q1, q)
    mul!(work.column, sys.Q2, q, 2z, 1)
    M = bordered!(work.bordered, polematrix!(work.matrix, sys, z), work.column, k)
    # a refactorization keeps the pivots of the pole before: where its
    # inverse leaves the identity by more than `inversetol`, once more
    # with pivots of its own
    for attempt in 1:2
        try
            tryfactorize!(work.cache, KLUFactorization(), M)
            fill!(work.identity, 0)
            work.identity[diagind(work.identity)] .= 1
            ldiv!(work.cache.factorization, work.identity)
        catch e
            e isa SingularException || rethrow()
            return Inf
        end
        mul!(work.product, M, work.identity)
        work.product[diagind(work.product)] .-= 1
        all(x -> abs2(x) <= inversetol^2, work.product) && break
        attempt == 2 && return Inf
        work.cache.factorization = nothing
    end
    X .= entrymagnitude.(work.identity)
    a = abs.(q)
    r = sys.Q0*q + z*(sys.Q1*q) + z^2*(sys.Q2*q)
    rho = abs.(r) .+ rounding .* (terms .+ 4) .*
        (magnitudes[1]*a + abs(z)*(magnitudes[2]*a) + abs2(z)*(magnitudes[3]*a))
    # a residual without a term is exact, and the pair with it
    all(iszero, rho) && return 0.0
    Xq, xz = view(X, 1:n, 1:n), view(X, n + 1, 1:n)
    w, alphaz = max.(Xq*rho, rounding .* a), dot(xz, rho)
    all(isfinite, w) && isfinite(alphaz) && alphaz > 0 || return Inf
    g = 2alphaz .* (magnitudes[2]*w + 2(abs(z) + 2alphaz) .* (magnitudes[3]*w)) .+
        2alphaz^2 .* (magnitudes[3]*(a .+ 2 .* w))
    v = Xq*g
    h = max(dot(xz, g)/alphaz, maximum(i -> iszero(v[i]) ? 0.0 : v[i]/w[i], 1:n))
    h <= 1/2 || return Inf
    return 2alphaz/(1 + sqrt(1 - 2h))
end

# The pattern of the square matrix `P` bordered by a column and a row,
# both stored whole, and a corner, for [`bordered!`](@ref).
function borderedpattern(P::SparseMatrixCSC{ComplexF64,Int})
    n = size(P, 1)
    column = SparseMatrixCSC(n, 1, [1, n + 1], collect(1:n), zeros(ComplexF64, n))
    row = SparseMatrixCSC(1, n, collect(1:n+1), ones(Int, n), zeros(ComplexF64, n))
    return [P column; row SparseMatrixCSC(1, 1, [1, 2], [1], [complex(0.0)])]
end

# `[P column; e' 0]` in `M`, of [`borderedpattern`](@ref) of `P`, `e` the
# unit vector of entry `k`: column by column the entries of `P` and the
# border row's under them, then the border column and the corner.
function bordered!(M::SparseMatrixCSC{ComplexF64,Int}, P::SparseMatrixCSC{ComplexF64,Int}, column, k::Integer)
    values, entries, t = nonzeros(M), nonzeros(P), 0
    for j in axes(P, 2)
        for i in nzrange(P, j)
            values[t += 1] = entries[i]
        end
        values[t += 1] = j == k
    end
    copyto!(values, t + 1, column, 1, length(column))
    values[end] = 0
    return M
end

# `abs(x)` within rounding, without `hypot`'s branches: the larger part
# times the root of one and the squared ratio of the parts, which neither
# overflows nor underflows, in a form a loop over an array vectorizes
function entrymagnitude(x::ComplexF64)
    a, b = abs(real(x)), abs(imag(x))
    large, small = max(a, b), min(a, b)
    return ifelse(iszero(large), large, large*sqrt(1 + (small/large)^2))
end

# Newton's iteration on the eigenpair `(z, q)` of the polynomial of `sys`
# (`norms` its coefficients' row norms),
# the bordered system `[Q(z) Q'(z)*q; e' 0]*[dq; dz] = -[Q(z)*q; 0]`, `e`
# the unit vector at the largest entry of `q`, at most `iterations` steps,
# while the row-wise backward error exceeds `tol`, or with `converge` until
# the step in `z` is within `eps()` of it while that error stays under
# `tol`. Returns the pair and its error.
function refinepole(sys, norms, z, q; tol, converge::Bool = false, iterations::Integer = 8)
    error = rowwiseerror(sys, norms, z, q)
    n = length(q)
    for _ in 1:iterations
        error <= tol && !converge && break
        k = argmax(abs.(q))
        q = q ./ q[k]
        Qz = Matrix(sys.Q0 + z*sys.Q1 + z^2*sys.Q2)
        dQ = (sys.Q1 + 2z*sys.Q2)*q
        M = zeros(ComplexF64, n + 1, n + 1)
        M[1:n, 1:n] = Qz
        M[1:n, n+1] = dQ
        M[n+1, k] = 1
        F = lu(M; check = false)
        issuccess(F) || break
        step = F\[-(Qz*q); 0]
        all(isfinite, step) || break
        znew, qnew = z + step[n+1], q + step[1:n]
        enew = rowwiseerror(sys, norms, znew, qnew)
        enew < error || (converge && enew <= tol) || break
        z, q, error = znew, qnew, enew
        converge && abs(step[n+1]) <= eps()*abs(z) && break
    end
    return z, q, error
end

# The degree of each column of the polynomial `P[1] + z*P[2] + z^2*P[3]`,
# the highest power with a nonzero entry there; a column without one makes
# its determinant vanish identically.
function columndegrees(P)
    degrees = [findlast(Q -> any(!iszero, view(Q, :, j)), P) for j in axes(P[1], 2)]
    all(!isnothing, degrees) || throw(ArgumentError(
        "the pole pencil is singular; the circuit has undetermined variables."))
    return degrees .- 1
end

# The diagonal scalings `r` and `c` which make every row and column of
# `r .* abs.(H) .* transpose(c)` have a largest entry of one to within
# `rtol`, by Ruiz's iteration (Ruiz, RAL-TR-2001-034), at most `sweeps`
# times; rows or columns of zeros keep a unit scale. Such a scaling is
# not unique, and the one reached depends on a diagonal scaling of `H`;
# [`matchedscaling`](@ref) gives the square blocks one which does not.
function equilibration(H::AbstractMatrix; sweeps::Integer = 50, rtol::Real = 1/2)
    A = abs.(H)
    r, c = ones(size(H, 1)), ones(size(H, 2))
    for _ in 1:sweeps
        rows, cols = vec(maximum(A; dims = 2, init = 0.0)), vec(maximum(A; dims = 1, init = 0.0))
        all(x -> iszero(x) || abs(x - 1) <= rtol, rows) &&
            all(x -> iszero(x) || abs(x - 1) <= rtol, cols) && break
        rs = [iszero(x) ? 1.0 : 1/sqrt(x) for x in rows]
        cs = [iszero(x) ? 1.0 : 1/sqrt(x) for x in cols]
        A .= rs .* A .* transpose(cs)
        r .*= rs
        c .*= cs
    end
    return r, c
end

# Reduce the columns of the polynomial `P` in place, by unimodular column
# operations, until the matrix `H` of its columns' leading coefficients,
# each column's of its degree, is nonsingular: there the degree of its
# determinant is the sum of the column degrees (Wolovich, Linear
# Multivariable Systems, 1974). `H` is judged singular on
# its own scale, equilibrated by rows and columns
# ([`equilibration`](@ref)), block by block of the rows and columns its
# entries join, each square block by its matched scaling
# ([`matchedscaling`](@ref)), and a direction is null only with a vector
# which shows it ([`nullwithinrounding`](@ref)), so that neither the
# frequency scale, which scales each
# column by a power of it, nor the units of the unknowns and equations,
# nor the blocks beside it decide it: a singular value of a block within
# the rounding of its stored entries is zero, and one between that and
# the decomposition's worst case, with a `margin`, is undecided, kept
# unless it cannot be resolved from the null ones (see
# [`leadingnull`](@ref)). Each null
# vector `u` of `H` takes a column `p` of
# the highest degree in its support, chosen by complete pivoting among
# the entries beyond `margin` times the null basis's error
# ([`degreepivots!`](@ref)); a null vector within `snaptol` of a sum of
# columns with signs is that sum, where it cancels the leading
# coefficients within their rounding; the column is replaced by `sum(u[k]/u[p]*z^(d[p] -
# d[k])*P[:, k])`, whose leading coefficient `H*u/u[p]` is zero and set so;
# its other coefficients drop their sums which cancel to within their
# rounding. Returns the reduced column degrees, the operations, which
# [`unreduce!`](@ref) applies to a vector of the reduced polynomial, and
# the number of undecided singular values: those the reduced leading
# coefficients keep, those taken null on the way, and the null ones no
# vector cancels within the rounding of the coefficients, which stay.
function columnreduce!(P; ranktol::Real = eps(Float64), margin::Real = 4,
        snaptol::Real = sqrt(eps(Float64)))
    n = size(P[1], 2)
    degrees = columndegrees(P)
    reductions = Tuple{Vector{Int},Vector{Int},Matrix{ComplexF64}}[]
    undecided = 0
    for _ in 1:2n+1
        H = [P[degrees[j]+1][i, j] for i in axes(P[1], 1), j in 1:n]
        r, c = equilibration(H)
        W, pivots, kept, nulled = leadingnull(r .* H .* transpose(c), degrees, ranktol, margin)
        # the values of the band taken null on the way, and those the
        # reduced coefficients keep
        undecided += nulled
        isempty(pivots) && return degrees, reductions, undecided + kept
        # the null vectors of H, each a unit at its own pivot
        U = c .* W ./ transpose(c[pivots])
        for (l, p) in enumerate(pivots), k in 1:n
            degrees[k] > degrees[p] && (U[k, l] = 0)
        end
        # a null vector within `snaptol` of a sum of columns with signs, as
        # a floating group's is, is that sum exactly where its leading
        # coefficients cancel within their rounding, so that its lower
        # coefficients cancel as the structure makes them
        certified = trues(size(U, 2))
        for l in axes(U, 2)
            computed = view(U, :, l)
            signs = round.(real.(computed))
            if all(k -> abs(computed[k] - signs[k]) <= snaptol && abs(signs[k]) <= 1, 1:n) && nullwithinrounding(H, signs)
                U[:, l] = signs
                continue
            end
            # A vector is taken for a null one only where a matrix within
            # the rounding of the leading coefficients has it, as computed
            # or fitted on its support; a small singular value alone, which
            # a scaling can make of a value far from zero, does not show it.
            nullwithinrounding(H, computed) && continue
            polished = polishednull(H, r, c, computed, pivots[l])
            nullwithinrounding(H, polished) && (U[:, l] = polished; continue)
            # without the entries within `snaptol` of zero beside the
            # pivot's, columns scaled alike, which a null vector's error
            # leaves where it has none
            p = pivots[l]
            trimmed = [abs(computed[k])*c[p] > snaptol*c[k] ? computed[k] : zero(ComplexF64) for k in 1:n]
            fitted = polishednull(H, r, c, trimmed, p)
            nullwithinrounding(H, fitted) ? (U[:, l] = fitted) : (certified[l] = false)
        end
        # the directions which are not shown null stay, undecided
        uncertified = count(!, certified)
        shown, N = pivots[certified], U[:, certified]
        isempty(shown) && return degrees, reductions, undecided + kept + uncertified
        columns = [reducedcolumn(P, degrees, view(N, :, l), degrees[p]) for (l, p) in enumerate(shown)]
        push!(reductions, (shown, copy(degrees), N))
        for (l, p) in enumerate(shown), q in 1:3
            P[q][:, p] = columns[l][q]
        end
        degrees .= columndegrees(P)
    end
    throw(ArgumentError("the pole pencil's column reduction did not end; the circuit has undetermined variables."))
end

# The null vectors of the equilibrated leading coefficients `H` of the
# columns of degrees `degrees`, each a unit at its pivot (see
# [`degreepivots!`](@ref)), their pivots, and the numbers of undecided
# singular values kept and taken null, block by block of the rows and columns its
# entries join. A block `B` of `m` rows and `k` columns has an undecided
# band of singular values. Its lower edge is the rounding every stored
# entry carries, half of `ranktol` of itself, whose 2-norm is at most
# `ranktol/2*sqrt(opnorm(abs.(B), 1)*opnorm(abs.(B), Inf))`, a bound
# which does not grow with the size of a sparse block: a singular block
# rounded once on storage reaches it, so no rule on the stored entries
# tells a value at or under it from zero, and its direction is null. The
# upper edge is the worst case: the decomposition's error
# `ranktol*max(m, k)*S[1]` and that rounding taken `margin` times, as an
# entry is rounded in its assembly, its scaling and its equilibration.
# The band is at least `margin + 2` times as wide as its lower edge for
# every block. A singular value in it is kept, so that no finite pole is
# lost, and counted as undecided; where the null vectors of the values
# under it cannot be pivoted within their error, it is not resolved from
# them, and the smallest kept value of the band is taken null as well,
# still undecided; where the smallest kept value is above the band, the
# null directions are kept, undecided, and none is returned. An entry of the null vectors within their error, the
# rounding of the entries and of the decomposition over the smallest kept
# singular value, with a `margin`, is not a pivot. Rows without an entry
# belong to no block.
function leadingnull(H::AbstractMatrix, degrees::Vector{Int}, ranktol::Real, margin::Real)
    m, n = size(H)
    graph = Graphs.SimpleGraph(m + n)
    for j in 1:n, i in 1:m
        iszero(H[i, j]) || Graphs.add_edge!(graph, i, m + j)
    end
    W, pivots = zeros(ComplexF64, n, 0), Int[]
    kept, nulled = 0, 0
    for block in Graphs.connected_components(graph)
        rows, cols = filter(<=(m), block), filter(>(m), block) .- m
        isempty(cols) && continue
        B = H[rows, cols]
        scaling = matchedscaling(B)
        cb = isnothing(scaling) ? ones(length(cols)) : scaling[2]
        isnothing(scaling) || (B = scaling[1] .* B .* transpose(cb))
        F = svd(B; full = true)
        S = vcat(F.S, zeros(length(cols) - length(F.S)))
        A = abs.(B)
        magnitude = sqrt(opnorm(A, 1)*opnorm(A, Inf))
        lower = ranktol/2*magnitude
        upper = ranktol*max(length(rows), length(cols))*S[1] + margin*lower
        rank = count(>(lower), S)
        kept += count(s -> lower < s <= upper, S)
        rank == length(cols) && continue
        noise = ranktol*(magnitude + S[1])
        while true
            Wb = F.V[:, rank+1:end]
            blockpivots = degreepivots!(Wb, degrees[cols], margin*noise/S[rank])
            if blockpivots !== nothing
                Wfull = zeros(ComplexF64, n, size(Wb, 2))
                Wfull[cols, :] .= cb .* Wb ./ transpose(cb[blockpivots])
                W = hcat(W, Wfull)
                append!(pivots, cols[blockpivots])
                break
            end
            if S[rank] > upper
                kept += length(cols) - rank
                break
            end
            rank -= 1
            kept -= 1
            nulled += 1
        end
    end
    return W, pivots, kept, nulled
end

# The diagonal scalings of the rows and of the columns of a square block
# `B`, powers of two, which put the entries of its transversal of largest
# product within a factor of two of one and leave none above two
# (Olschowka and Neumaier, Linear Algebra Appl. 240, 1996, 131), from the
# potentials of the assignment of least `-log(abs(B[i, j]))`: the
# transversal is the same under any diagonal scaling of `B`, and the
# scaled block is one whatever that scaling where no permutation makes
# `B` block triangular; where one does, the entries off its diagonal
# blocks depend on the potentials found, which is why a null direction
# is held to a test no scaling changes ([`nullwithinrounding`](@ref)). A
# scaling by powers of two rounds no entry. `nothing` for a block which
# is not square or has no transversal without a zero.
function matchedscaling(B::AbstractMatrix)
    size(B, 1) == size(B, 2) || return nothing
    found = assignmentpotentials([iszero(x) ? Inf : -log(abs(x)) for x in B])
    isnothing(found) && return nothing
    _, u, v = found
    return exp2.(round.(u ./ log(2))), exp2.(round.(v ./ log(2)))
end

# Whether `u` is a null vector of a matrix within the rounding of the
# entries of `H`: each row's sum `H[i, :]*u` within the rounding of its
# terms ([`isnumericallyzero`](@ref)), a test no diagonal scaling of `H`
# changes.
function nullwithinrounding(H::AbstractMatrix, u::AbstractVector)
    sums, magnitudes = H*u, abs.(H)*abs.(u)
    terms = count(!iszero, u)
    return all(isfinite, sums) && all(i -> isnumericallyzero(sums[i], magnitudes[i], terms), eachindex(sums))
end

# The vector on the support of `u` with a unit at `p` which `H` takes
# nearest zero, its rows scaled by `r` and its columns by `c`, by least
# squares, then `refinements` times corrected from its product with `H`
# summed in extended precision: the null vector `u` approximates, to
# rounding where `H` has one, whatever the conditioning of its other
# columns.
function polishednull(H::AbstractMatrix, r, c, u::AbstractVector, p::Integer; refinements::Integer = 2)
    rest = findall(k -> k != p && !iszero(u[k]), eachindex(u))
    v = zeros(ComplexF64, length(u))
    v[p] = 1
    isempty(rest) && return v
    F = qr(r .* view(H, :, rest) .* transpose(c[rest]), ColumnNorm())
    v[rest] = c[rest] .* (F \ (-(r .* view(H, :, p))))
    exact = Complex{BigFloat}.(H)
    for _ in 1:refinements
        all(isfinite, v) || break
        v[rest] .-= c[rest] .* (F \ (r .* ComplexF64.(exact*v)))
    end
    return v
end

# Gauss-Jordan elimination of the columns of the null basis `W` with
# complete pivoting, taking pivots from rows of degree two, then one, then
# zero, while an entry there exceeds `tol`, so that each column has a
# unit at its pivot, zeros at the others' and none above its pivot's
# degree beyond `tol`. Returns each column's pivot row, or `nothing` where
# a column has no entry beyond `tol`.
function degreepivots!(W, degrees, tol)
    k = size(W, 2)
    pivots = zeros(Int, k)
    for degree in 2:-1:0
        rows = findall(==(degree), degrees)
        while true
            best, bi, bl = 0.0, 0, 0
            for l in 1:k, i in rows
                pivots[l] == 0 || continue
                a = abs(W[i, l])
                a > best && ((best, bi, bl) = (a, i, l))
            end
            best > tol || break
            W[:, bl] ./= W[bi, bl]
            for l in 1:k
                l == bl && continue
                W[:, l] .-= W[bi, l] .* view(W, :, bl)
            end
            pivots[bl] = bi
        end
    end
    return all(>(0), pivots) ? pivots : nothing
end

# The coefficients of `sum(u[k]*z^(d - degrees[k])*P[:, k])`, a column of
# degree below `d`: its coefficient of `z^d` is zero by the choice of `u`,
# and an entry of the others within the rounding of the terms summed into
# it ([`isnumericallyzero`](@ref)) is zero.
function reducedcolumn(P, degrees, u, d)
    n = size(P[1], 1)
    support = findall(!iszero, u)
    return ntuple(3) do q
        value, magnitude = zeros(ComplexF64, n), zeros(n)
        q - 1 < d || return value
        terms = 0
        for k in support
            source = q - 1 - (d - degrees[k])
            source >= 0 || continue
            column = view(P[source+1], :, k)
            value .+= u[k] .* column
            magnitude .+= abs(u[k]) .* abs.(column)
            terms += 1
        end
        for i in 1:n
            isnumericallyzero(value[i], magnitude[i], max(terms, 1)) && (value[i] = 0)
        end
        value
    end
end

# The vector `x = U(z)*y` of the polynomial before the column operations of
# `reductions`, from the vector `y` of the reduced one at its eigenvalue
# `z`, in place, the last operations first.
function unreduce!(y, reductions, z)
    for (pivots, degrees, U) in Iterators.reverse(reductions)
        values = y[pivots]
        for (l, p) in enumerate(pivots), k in eachindex(y)
            k == p || iszero(U[k, l]) || (y[k] += U[k, l]*z^(degrees[p] - degrees[k])*values[l])
        end
    end
    return y
end

# The right vectors of every eigenvalue of the upper triangular pencil
# `(S, T)` by back substitution (LAPACK's ztgevc), back-transformed by the
# unitary matrix given in `V`, in `V`.
function triangularvectors!(S::Matrix{ComplexF64}, T::Matrix{ComplexF64}, V::Matrix{ComplexF64})
    N = size(S, 1)
    m, info = Ref{BlasInt}(0), Ref{BlasInt}(0)
    work, rwork = zeros(ComplexF64, 2N), zeros(Float64, 2N)
    ccall((LinearAlgebra.BLAS.@blasfunc(ztgevc_), LinearAlgebra.LAPACK.liblapack), Cvoid,
        (Ref{UInt8}, Ref{UInt8}, Ptr{BlasInt}, Ref{BlasInt}, Ptr{ComplexF64}, Ref{BlasInt},
         Ptr{ComplexF64}, Ref{BlasInt}, Ptr{ComplexF64}, Ref{BlasInt}, Ptr{ComplexF64},
         Ref{BlasInt}, Ref{BlasInt}, Ref{BlasInt}, Ptr{ComplexF64}, Ptr{Float64}, Ref{BlasInt},
         Clong, Clong),
        'R', 'B', C_NULL, N, S, max(1, N), T, max(1, N), C_NULL, 1,
        V, max(1, N), N, m, work, rwork, info, 1, 1)
    LinearAlgebra.LAPACK.chklapackerror(info[])
    return V
end

# The finite eigenvalues and right vectors of the column reduced
# polynomial `P` of column degrees `degrees`, `n` columns, from its pencil
# in the unknowns `x` and `v = z*x[j]` of the columns `j` of degree two,
# `A*w = z*E*w` with
#     A = [P0 P1[:, D2]; 0 I],  E = -[P1[:, D1] 0 P2[:, D2]; 0 -I 0]
# (columns of `E` in `x[D1]`, `x[D2]`, `v`). The columns of `E` of the
# algebraic unknowns `x[D0]` are zero and the others have full rank where
# the leading coefficients do, so the pencil has exactly `length(D0)`
# infinite eigenvalues, all of index one, and `sum(degrees)` finite ones:
# the QZ algorithm's eigenvalues less the `length(D0)` of them nearest
# infinity, whose order no frequency scale changes. Returns the finite
# eigenvalues and their vectors `x`.
function reducedpencil(P, degrees)
    n = size(P[1], 1)
    D0, D1, D2 = (findall(==(d), degrees) for d in 0:2)
    n2 = length(D2)
    N = n + n2
    A, E = zeros(ComplexF64, N, N), zeros(ComplexF64, N, N)
    A[1:n, 1:n] = P[1]
    A[1:n, n+1:N] = P[2][:, D2]
    E[1:n, D1] = -P[2][:, D1]
    E[1:n, n+1:N] = -P[3][:, D2]
    for (i, j) in enumerate(D2)
        A[n+i, n+i] = 1
        E[n+i, j] = 1
    end
    dynamic = setdiff(1:N, D0)
    nd = length(dynamic)
    vectors = zeros(ComplexF64, n, nd)
    nd == 0 && return ComplexF64[], vectors
    # the generalized Schur form with its right Schur vectors, and the
    # right vectors back-transformed by them
    S, T, alpha, beta, _, V = LAPACK.gges!('N', 'V', A, E)
    w = triangularvectors!(S, T, V)
    # the eigenvalues farthest from infinity in the chordal metric,
    # |beta|/hypot(|alpha|, |beta|)
    chordal = [abs(beta[k])/max(hypot(abs(alpha[k]), abs(beta[k])), floatmin(Float64)) for k in 1:N]
    keep = sort!(partialsortperm(chordal, 1:nd; rev = true))
    vectors .= view(w, 1:n, keep)
    return alpha[keep] ./ beta[keep], vectors
end

# the poles nearest each shift, by the shifted and inverted companion
# pencil, each shift's polynomial refactored on the pattern of the first
function polesolve(method::ShiftInvert, sys, factorization)
    n = size(sys.Q0, 1)
    work = PoleMatrixWorkspace(sys)
    cache = FactorizationCache()
    # the poles, and shift by shift their vectors
    values, blocks = ComplexF64[], Matrix{ComplexF64}[]
    shiftindices, searches = Int[], NamedTuple[]
    converged = true
    infinite = 0
    start = vec(probevectors(2n, 1))
    for (k, shift) in enumerate(method.shifts)
        z = shift/sys.scale
        tryfactorize!(cache, factorization, polematrix!(work, sys, z))
        op = PoleShiftInvert(cache.factorization, sys.Q1, sys.Q2, z, zeros(ComplexF64, n), zeros(ComplexF64, n))
        count = min(method.nev, 2n)
        maxdim = min(method.krylovdim, 2n)
        # a restart keeps half the basis, the requested poles at least;
        # the iteration starts from the contour's fixed probe sequence and
        # draws any vector it continues from from a seeded generator
        decomp, history = seededdraws() do
            ArnoldiMethod.partialschur(op; v1 = start, nev = count,
                which = :LM, tol = method.tol, mindim = clamp(maxdim ÷ 2, count, maxdim),
                maxdim, restarts = method.restarts)
        end
        mu, V = ArnoldiMethod.partialeigen(decomp)
        checked, checkproducts = searchcomplete(op, decomp, mu, sys, z, method, count, maxdim, (method.restarts + 1)*maxdim)
        complete = history.converged && checked
        # the companion's infinite eigenvalues map to zero: one there
        # exactly is infinite, and the others are candidates, checked
        # against the polynomial (see poleresult)
        finite = findall(x -> isfinite(x) && !iszero(x), mu)
        infinite += sum(x -> isfinite(x) && iszero(x), mu; init = 0)
        append!(values, z .+ inv.(mu[finite]))
        push!(blocks, V[1:n, finite])
        append!(shiftindices, fill(k, length(finite)))
        push!(searches, (requested = count, converged = history.nconverged,
            products = history.mvproducts + checkproducts, complete))
        converged &= history.converged && complete
    end
    # the shifts' vectors joined once, after the last
    vectors = reduce(hcat, blocks)
    return poleresult(sys, values, vectors, shiftindices, searches, converged,
        infinite, method.tol, method; finite = finitebound(sys))
end

# Whether the eigenvalues `mu` of the shifted and inverted pencil `op`
# which a search holds, with the orthonormal vectors `Q` of its partial
# Schur form `decomp`, are the `count` of largest magnitude, the poles
# nearest the shift `z`. The form's vectors span an invariant subspace,
# so the pencil's eigenvalues are those the form holds and those of the
# operator deflated by them, `(I - QQ')op(I - QQ')`, each as many times
# as it is an eigenvalue: a further copy of a pole the form holds is an
# eigenvalue of the deflated operator as any other pole is. The search
# passed over a nearer pole where the deflated operator has an
# eigenvalue above the smallest held by more than the method's `tol`,
# within which two are a tie no search orders
# ([`eigenvaluebeyond`](@ref), from the second of the probe vectors, in
# at most the `budget` of products the search's own restarts allow).
# Where the polynomial accepts every eigenvalue the form holds as it
# accepts a pole, one beyond them is a pole as they are, whatever the
# accuracy of its vector; where the form holds one the polynomial
# refuses, an infinite one the rounding moves off zero, others like it
# lie beyond it, and one counts only where the polynomial accepts it.
# The eigenvalue's vector of the operator itself is the deflated one
# `w` with a part `Q c` along the held ones, where `op w = nu w + Q g`
# and `op Q = Q R` give
# `(nu I - R) c = g`: solved in the least squares sense without the
# singular values within `tol` of zero beside the largest, those of the
# copies of `nu` the form holds, whose vectors the passed-over copy does
# not need. A check which does not converge leaves the search
# unverified. Returns the verdict and the products of the operator the
# check took.
function searchcomplete(op, decomp, mu::AbstractVector, sys, z,
        method::ShiftInvert, count::Int, maxdim::Int, budget::Int)
    m = size(op, 1)
    count < m || return true, 0
    basis = Matrix{ComplexF64}(decomp.Q)
    R = Matrix{ComplexF64}(decomp.R)
    deflated = PoleShiftInvert(op, basis)
    start = deflate!(probevectors(m, 2)[:, 2], basis, deflated.coefficients)
    norms = (opnorm(sys.Q0, Inf), opnorm(sys.Q1, Inf), opnorm(sys.Q2, Inf))
    threshold = (1 + method.tol)*minimum(abs, mu; init = Inf)
    n = length(op.work)
    held = eigen(R)
    allpoles = all(eachindex(held.values)) do k
        nu, q = held.values[k], view(basis, 1:n, :)*view(held.vectors, :, k)
        isfinite(nu) && !iszero(nu) && poleresidual(sys, norms, z + inv(nu), q ./ norm(q)) <= method.tol
    end
    image = similar(start)
    tested = Ref(0)
    function ispole(nu, w)
        allpoles && return true
        mul!(image, op, w)
        tested[] += 1
        F = svd!(nu*I - R)
        weights = [s > method.tol*first(F.S) ? inv(s) : 0.0 for s in F.S]
        x = w + basis*(F.V*(weights .* (F.U'*(basis'*image))))
        q = x[1:n]
        return poleresidual(sys, norms, z + inv(nu), q ./ norm(q)) <= method.tol
    end
    found, converged, products = eigenvaluebeyond(ispole, deflated, start, threshold, method.tol, maxdim, budget)
    return converged && !found, products + tested[]
end

# Whether `op` has an eigenvalue of magnitude above `threshold` which
# `accept(value, vector)` takes, among those the vector `start` has a
# part of, by Arnoldi's iteration with a basis of at most `maxdim`
# vectors, orthogonalized twice. A Ritz pair's residual is the
# subdiagonal entry times the last entry of its vector, and to first
# order an eigenvalue lies within the residual times the Ritz value's
# condition in the Hessenberg matrix of it, the residual alone where
# the operator is normal. The iteration ends without one where the
# largest Ritz value is converged to `tol` and no Ritz value reaches
# so from it above the threshold: a Ritz value yet to converge beside
# a converged one, as among eigenvalues of nearly one magnitude, keeps
# it going, the more the less its vector is told from the others'. A
# Ritz value above the threshold is put to `accept` once its residual
# is within `tol` of it, one at each step, and one which `accept`
# refuses stays open until its residual is within the rounding of the
# Hessenberg matrix, as every one's is where the Krylov space closes,
# an invariant subspace whose Ritz values are eigenvalues: an
# eigenvalue converged to `tol` can fail by its own error alone. Where
# the basis is full the iteration goes on from the Schur vectors of the
# open Ritz values, half the basis at most, and the next vector, a
# Krylov decomposition as the basis was (Stewart, SIAM J. Matrix Anal.
# Appl. 23, 2002, 601). Returns whether one was accepted, whether the
# iteration ended within `budget` products of the operator, and the
# products taken.
function eigenvaluebeyond(accept, op, start::Vector{ComplexF64}, threshold::Real, tol::Real,
        maxdim::Int, budget::Int)
    m = length(start)
    V, H = zeros(ComplexF64, m, maxdim + 1), zeros(ComplexF64, maxdim + 1, maxdim)
    h = zeros(ComplexF64, maxdim)
    products = 0
    # the eigenvalues above the threshold which `accept` refused
    refused = ComplexF64[]
    pending = Int[]
    scale = norm(start)
    # nothing outside the deflated subspace
    iszero(scale) && return false, true, products
    isfinite(scale) || return false, false, products
    V[:, 1] .= start ./ scale
    # the leading columns a restart kept
    kept = 0
    while true
        for j in kept+1:maxdim
            w, basis, coefficients = view(V, :, j + 1), view(V, :, 1:j), view(h, 1:j)
            mul!(w, op, view(V, :, j))
            products += 1
            for _ in 1:2
                mul!(coefficients, basis', w)
                mul!(w, basis, coefficients, -1, 1)
                view(H, 1:j, j) .+= coefficients
            end
            H[j+1, j] = norm(w)
            all(isfinite, view(H, 1:j+1, j)) || return false, false, products
            ritz = eigen!(H[1:j, 1:j])
            rounding = eps(Float64)*norm(view(H, 1:j, 1:j))
            # each Ritz value's condition, the norms of its vector and of
            # its left one where their product is one
            F = lu(ritz.vectors; check = false)
            conditions = fill(Inf, j)
            if issuccess(F)
                left = inv(F)
                conditions .= (norm(view(left, k, :))*norm(view(ritz.vectors, :, k)) for k in 1:j)
            end
            empty!(pending)
            tried = false
            for (place, k) in enumerate(sortperm(abs.(ritz.values); rev = true))
                theta = ritz.values[k]
                residual = abs(H[j+1, j])*abs(ritz.vectors[j, k])
                exact = residual <= rounding
                if abs(theta) > threshold
                    if exact
                        if !any(nu -> abs(nu - theta) <= tol*abs(theta), refused)
                            accept(theta, basis*view(ritz.vectors, :, k)) && return true, true, products
                            push!(refused, theta)
                        end
                    elseif residual <= tol*abs(theta) && !tried
                        tried = true
                        accept(theta, basis*view(ritz.vectors, :, k)) && return true, true, products
                    end
                end
                exact && continue
                (abs(theta) + conditions[k]*residual > threshold || (place == 1 && residual > tol*abs(theta))) &&
                    push!(pending, k)
            end
            isempty(pending) && return false, true, products
            products >= budget && return false, false, products
            w ./= H[j+1, j]
            j == maxdim || continue
            # the Schur vectors of the open Ritz values, the largest of
            # them where they exceed half the basis, lead the next one,
            # the row of their residuals under their triangle
            S = schur!(H[1:j, 1:j])
            select = falses(j)
            for k in view(pending, 1:min(length(pending), max(maxdim ÷ 2, 1)))
                select[argmin(i -> select[i] ? Inf : abs(S.values[i] - ritz.values[k]), 1:j)] = true
            end
            ordschur!(S, select)
            kept = min(count(select), maxdim - 1)
            row = H[j+1, j] .* S.Z[j, 1:kept]
            V[:, 1:kept] = basis*view(S.Z, :, 1:kept)
            V[:, kept+1] .= w
            fill!(H, 0)
            H[1:kept, 1:kept] .= view(S.T, 1:kept, 1:kept)
            H[kept+1, 1:kept] .= row
        end
    end
end

# `f` with the task's default random generator seeded with `seed`, and the
# caller's state of it put back after. ArnoldiMethod continues its basis
# from a vector drawn from that generator where the Krylov space closes
# before it holds the eigenvalues asked for, as it does at a repeated
# eigenvalue, so a search run through this draws the same vectors at every
# call and leaves the caller's random stream where it was.
function seededdraws(f; seed::Integer = 1)
    rng = Random.default_rng()
    state = copy(rng)
    Random.seed!(rng, seed)
    try
        return f()
    finally
        copy!(rng, state)
    end
end

# An upper bound on the number of finite poles, the degree of the
# polynomial's determinant: the smaller of the sums of its rows' and of
# its columns' degrees, each the highest power whose coefficient has an
# entry there, which leaves out the infinite eigenvalues of every row or
# column without the polynomial's leading terms.
function finitebound(sys)
    n = size(sys.Q0, 1)
    rows, cols = zeros(Int, n), zeros(Int, n)
    for (degree, Q) in ((1, sys.Q1), (2, sys.Q2)), j in 1:n, p in nzrange(Q, j)
        iszero(nonzeros(Q)[p]) && continue
        i = rowvals(Q)[p]
        rows[i] = max(rows[i], degree)
        cols[j] = max(cols[j], degree)
    end
    return min(sum(rows), sum(cols))
end

# Scaled polynomial and maps back to physical perturbations. A common
# coordinate is voltage / scale; the other node coordinates are flux
# relative to that component's reference. Auxiliary currents are Lscale*i.
# `magnitudes` holds, for each coefficient, the magnitude of the terms
# summed into each entry, the entry's own where it is no sum: the
# rounding of an entry is that of its terms, which a sum that cancels
# leaves far above the rounding of its value, an entry such a sum left
# zero included.
struct HBPoleSystem
    Q0::SparseMatrixCSC{ComplexF64,Int}
    Q1::SparseMatrixCSC{ComplexF64,Int}
    Q2::SparseMatrixCSC{ComplexF64,Int}
    fluxmap::SparseMatrixCSC{Float64,Int}
    commonmap::SparseMatrixCSC{Float64,Int}
    junctionmap::SparseMatrixCSC{Float64,Int}
    offsets::Vector{Float64}
    modes::Vector{Tuple{Int}}
    nodes::Vector{String}
    junctionbranches::Vector{Int}
    scale::Float64
    pumpfrequency::Float64
    terms::Vector{PoleResponseTerm}
    stateindices::Vector{Int}
    magnitudes::NTuple{3,SparseMatrixCSC{Float64,Int}}
end
# a system whose entries are no sums
HBPoleSystem(Q0, Q1, Q2, fluxmap, commonmap, junctionmap, offsets, modes, nodes, junctionbranches,
    scale, pumpfrequency, terms, stateindices) = HBPoleSystem(Q0, Q1, Q2, fluxmap, commonmap, junctionmap,
    offsets, modes, nodes, junctionbranches, scale, pumpfrequency, terms, stateindices,
    map(Q -> abs.(Q), (Q0, Q1, Q2)))

# Refuse the operating point `nonlinear` as an orbit of the circuit `psc`
# at the resolved values `values` unless it satisfies that circuit's
# harmonic balance equations, each of them: its residual there at most
# `allowance` times what the solve held it to, the tolerance or the
# rounding of its own terms in the precision of the solve, or that of its
# part of the circuit (see `rowverdict` and `rowsatrounding`), so that no
# strong part of a circuit hides a weak one which is at another point. The
# allowance covers the evaluations: an equation's residual in the
# precision of the solve misses its residual by at most that precision's
# rounding, and the replay here adds that of double precision. The currents of coupled inductors, which the point
# does not hold, are those which meet the equations best with the rest of
# its state. The drive is the operating point's own,
# so the residual tells another capacitance, conductance, inductance or
# bias from the solved one. The state is the point's whole one: its node
# fluxes and the port currents of its scattering blocks, which the fluxes
# leave undetermined where a block is a short. With an explicit direct
# current block the
# system is the canonical one, the harmonic state with the block's average
# voltages, which the solution holds apart (`dcnodevoltage`) and which are
# restored from it here, so that a changed bias is seen in the block's
# rows as any other value is in the harmonic ones. The stability of an
# orbit is that of a periodic solution of the circuit analyzed, whatever
# structure a point solved with other values shares with it.
function checkorbit(nonlinear::NonlinearHB, psc::CompiledCircuit, values; allowance::Real = 3)
    freq = nonlinear.frequencies
    nm = numericmatrices(psc, values; Nmodes = length(freq.modes))
    d = Base.invokelatest(solvemethod, nonlinear.w, nonlinear.sources, freq, fourierindices(freq), psc, nm;
        x0 = initialguess(nonlinear.nodeflux), method = Newton(), returnsystem = true,
        assemblejacobian = !isempty(psc.couplings), keyedarrays = false, warnnotconverged = false)
    return Base.invokelatest(checkorbit, nonlinear, psc, values, d; allowance)
end

# the same of the equations `d` describes, apart so that it compiles for
# their types
function checkorbit(nonlinear::NonlinearHB, psc::CompiledCircuit, values, d; allowance::Real)
    freq, info = nonlinear.frequencies, nonlinear.solverinfo
    layout = d.modelayout
    blockports = countscatteringports(psc)*length(freq.modes)
    # the port currents of the scattering blocks as the solution holds
    # them, which the node fluxes do not determine where a block is a
    # short, the last unknowns of the state, port by port with the mode
    # fastest
    if !isempty(nonlinear.blockcurrents)
        k = layout.dim - blockports
        for currents in nonlinear.blockcurrents, z in currents
            k += 1
            value = z*d.Lscale/phi0
            slot = layout.ptr[k]
            d.xr[slot] = real(value)
            layout.ptr[k + 1] - slot > 1 && (d.xr[slot + 1] = imag(value))
        end
    end
    # The currents of the coupled inductors, the unknowns between the node
    # fluxes and the blocks' port currents, as they hold the residual least
    # with the rest of the state: they enter the equations linearly, in the
    # inductors' relations and in Kirchhoff's law at their nodes, and the
    # fluxes do not determine them along a null vector of a perfect
    # coupling's inductance matrix, nor near one beyond its condition. The
    # solve's own currents met the equations, the currents the average
    # voltages drive among them, so these meet them as well.
    coupled = Int[]
    for k in d.Nnodal + 1:layout.dim - blockports
        append!(coupled, layout.ptr[k]:layout.ptr[k + 1] - 1)
    end
    F, point = orbitresidual(nonlinear, d)
    if !isempty(coupled)
        jacobian!(d.Jr, d.sys)
        d.xr[coupled] .-= qr(d.Jr[:, coupled]) \ F[1:length(d.xr)]
        F, point = orbitresidual(nonlinear, d)
    end
    scale = HBResidualScale(d.sys, d.Nnodal, length(freq.modes), subnetworks(psc, values);
        rtol = allowance*info.rtol, atol = allowance*info.atol*currentscale(d.Lscale),
        roundoff = allowance*ROUNDOFFUNITS*eps(info.precision))
    d.dcexplicit && (scale = CanonicalResidualScale(scale, d.canonicalwork))
    ratio, met, _ = rowverdict(scale, F, point)
    met || rowsatrounding(scale, F) || throw(ArgumentError(lazy"the operating point `nonlinear` is not a solution of this circuit's harmonic balance equations: an equation's residual here is $(allowance*ratio) times the tolerance it was solved to. Solve the operating point of this circuit, at these component values, with `hbnlsolve`."))
    return nothing
end

# The residual of the equations `d` describes at its state `d.xr`, with the
# average voltages of the solution `nonlinear` where the direct current
# block is explicit, and the point it is taken at.
function orbitresidual(nonlinear::NonlinearHB, d)
    if !d.dcexplicit
        setpoint!(d.sys, d.xr)
        return residual!(similar(d.xr), d.sys), d.xr
    end
    work = d.canonicalwork
    L = work.layout
    u = zeros(Float64, canonicaldim(L))
    gathercanonical!(u, d.xr, L)
    # each floating component's average voltage, that of any of its
    # nodes, in the units of the canonical state
    voltages = real.(initialguess(nonlinear.dcnodevoltage))
    for (k, nodes) in enumerate(d.dcplan.components)
        node = findfirst(>(1), nodes)
        isnothing(node) || (u[voltagerange(L)[k]] = voltages[nodes[node] - 1]/phi0)
    end
    problem = HBNonlinearProblem(d.sys, d.modelayout, u, nothing, d;
        augmentation = DCAugmentation(work, nothing), atol = d.atol)
    return hbresidual!(similar(u), problem, u), u
end

function hbpolesystem(psc::CompiledCircuit, circuitdefs, nonlinear,
        Nmodulationharmonics, frequencyscale; pumpfrequency = nothing)
    Nmodulationharmonics isa Tuple{Int} && Nmodulationharmonics[1] >= 0 ||
        throw(ArgumentError("Nmodulationharmonics must be a tuple (H,) with H >= 0."))
    values = resolvedvalues(psc, circuitdefs)
    vvn, dynamic = polelumpedvalues(psc, values)
    sn = subnetworks(psc, values)
    checkisolatedsubnetworks(psc, sn)
    omega = isnothing(pumpfrequency) ? 0.0 : Float64(pumpfrequency)
    (isfinite(omega) && (isnothing(pumpfrequency) || omega > 0)) ||
        throw(ArgumentError("pumpfrequency must be finite and positive."))
    # without an operating point the linearization is about zero junction
    # phase, which is the rest of a circuit with junctions only where no
    # current source's direct current reaches a junction; a linear
    # circuit's poles are the source's whatever it drives
    if isnothing(nonlinear) && any(==(:Lj), psc.componenttypes)
        for (i, type) in enumerate(psc.componenttypes)
            type === :I && !iszero(values[i]) && sourcereachesjunction(psc, values, i) && throw(ArgumentError(lazy"without an operating point the poles are those about zero junction phase, and the direct current of the current source $(psc.componentnames[i]) can reach a junction and move the circuit from it: give the operating point `nonlinear` that hbnlsolve finds."))
        end
    end
    if !isnothing(nonlinear)
        checkoperatingpoint(nonlinear, psc)
        nonlinear.solverinfo.converged || throw(ArgumentError("the nonlinear operating point has not converged."))
        length(nonlinear.w) == 1 || throw(ArgumentError(
            "hbstability requires a periodic solution with one fundamental frequency; express commensurate drives as harmonics."))
        isnothing(pumpfrequency) || samefrequency(omega, only(nonlinear.w), only(nonlinear.w)) ||
            throw(ArgumentError("pumpfrequency differs from the nonlinear operating point."))
        omega = Float64(only(nonlinear.w))
        isfinite(omega) && omega > 0 || throw(ArgumentError("the pump frequency must be finite and positive."))
    end
    freq = calcfreqsdft(iszero(omega) ? (0,) : Nmodulationharmonics)
    m = length(freq.modes)
    nm = numericmatrices(psc, vvn; Nmodes = m)
    if !isnothing(nonlinear)
        originalnm = isempty(dynamic) ? nm : numericmatrices(psc, values; Nmodes = m)
        (nonlinear.nodes == psc.nodenames && nonlinear.Ljb == originalnm.Ljb &&
            nonlinear.Lb == originalnm.Lb) || throw(ArgumentError(
            "the circuit nodes or inductances differ from the operating point."))
        checkorbit(nonlinear, psc, values)
    end
    modulation = linearizedmodulation(psc, nm, freq, nonlinear)
    offsets = omega .* only.(freq.modes)
    # For a static circuit a characteristic frequency from both damping
    # and stiffness avoids baking an arbitrary GHz unit into small examples.
    # The stiffness counts the inductors, the junctions and the mutually
    # coupled inductors, which the modified nodal analysis holds apart, and
    # the damping the scattering blocks' ports, a conductance of the inverse
    # of their reference impedance.
    coupled = nm.coupledbranches
    scale = if !isnothing(frequencyscale)
        Float64(frequencyscale)
    elseif omega > 0
        omega
    else
        Cnorm = norm(nm.Cnm, Inf)
        Gnorm = norm(nm.Gnm, Inf) + maximum(b -> maximum(z -> inv(abs(z)), b.definition.zref; init = 0.0),
            psc.scatteringblocks; init = 0.0)
        Knorm = norm(nm.invLnm, Inf) + sum(Float64[abs(inv(l)) for l in nonzeros(nm.Ljb)]) +
            Base.invokelatest(coupledstiffness, nm.Lc, coupled, psc.topology.Rbn)::Float64
        # with no other stiffness and no damping to set the unit, that of
        # perfectly coupled inductors each alone
        iszero(Knorm) && iszero(Gnorm) && (Knorm = Base.invokelatest(coupledstiffness,
            nm.Lc, coupled, psc.topology.Rbn; singular = true)::Float64)
        natural = Cnorm > 0 ? max(Gnorm/Cnorm, sqrt(Knorm/Cnorm)) :
            Gnorm > 0 ? Knorm/Gnorm : 1.0
        natural = max(natural, maximum(b -> polefrequency(b.definition),
            psc.scatteringblocks; init = 0.0))
        isfinite(natural) && natural > 0 ? natural : 1.0
    end
    isfinite(scale) && scale > 0 || throw(ArgumentError("frequencyscale must be finite and positive."))
    nnodal = (psc.Nnodes - 1)*m
    blocks, n = poleblocks(psc, omega, m, nnodal + length(coupled)*m)
    naux = n - nnodal
    n > 0 || throw(ArgumentError("the pole system has no unknowns."))
    # Scale currents into flux units before any row equilibration. This
    # matters particularly for coupled inductors with algebraic rows.
    Lscale = abs(real(calcsolverscale([scale], psc.componenttypes,
        nm.vvn, nm.portimpedances, nm.Lmean)))
    isfinite(Lscale) && Lscale > 0 || (Lscale = 1.0)
    C = mnapad(ComplexF64.(nm.Cnm)*Lscale, naux)
    G = mnapad(ComplexF64.(nm.Gnm)*Lscale, naux)
    K = mnapad(ComplexF64.(nm.invLnm)*Lscale, naux)
    M = calcAmnaind(coupled, nm.Lc, psc.topology.Rbn,
        m, nnodal, n, Lscale)
    R = hcat(nm.Rbnm, spzeros(eltype(nm.Rbnm), size(nm.Rbnm, 1), naux))
    # The shared constructor stamps the junction derivative. Its Lscale
    # argument is one, so multiply the modulation after construction.
    lsys = HBLinearizedSystem(modulation.Amatrixindices, nm.Ljb, R,
        m, psc.topology.Nbranches, modulation.phimatrix, K, G, C,
        nothing, M, modulation.wpumpmodes)
    K = copy(lsys.Asparse)
    K.nzval .*= Lscale
    K += lsys.invLnm + M
    # the elements which leave a component of the L/Lj graph: a voltage
    # common to it drives no other
    leaving = numericmatrices(psc, leavingvalues(psc, nm.vvn, sn.inductive); Nmodes = m)
    _, Gleaving = stampoleblocks(K, mnapad(ComplexF64.(leaving.Gnm)*Lscale, naux),
        blocks, freq.modes, m, Lscale, scale)
    Cleaving = mnapad(ComplexF64.(leaving.Cnm)*Lscale, naux)
    K, G = stampoleblocks(K, G, blocks, freq.modes, m, Lscale, scale)

    # K*Tcommon is identically zero: a uniform flux shift inside any
    # component of the L/Lj graph changes no constitutive branch flux.
    # Dividing those columns by (lambda + i*n*omega/scale) replaces the
    # reference flux with its voltage, without a root cancellation test.
    floating = sn.inductive.groups
    rows, cols, vals = collect(1:n), collect(1:n), ones(Float64, n)
    common = falses(n)
    for component in floating
        ref = first(component) - 1
        for mode in 1:m
            col = (ref-1)*m + mode
            common[col] = true
            for node in component[2:end]
                push!(rows, (node-2)*m + mode)
                push!(cols, col)
                push!(vals, 1.0)
            end
        end
    end
    T = sparse(rows, cols, vals, n, n)
    keep = Float64.(.!common)
    fluxmap = T[1:nnodal, :]*spdiagm(0 => keep)
    commonmap = T[1:nnodal, :]*spdiagm(0 => Float64.(common))
    # a common column sums its component's columns over the elements which
    # leave the component, so that those inside it, which cancel in the
    # sum, leave no rounding beside a small one which does not
    Ct, Cm = summedcolumns(C, Cleaving, T, keep) .* scale^2
    Gt, Gm = summedcolumns(G, Gleaving, T, keep) .* scale
    Kt = K*T
    # Enforce the analytic zeros of common flux columns instead of leaving
    # cancellation roundoff from a large junction network in the pencil.
    Kt = Kt*spdiagm(0 => keep)
    d = im .* repeat(offsets ./ scale, n÷m)
    Q0 = Kt + Gt*spdiagm(0 => ifelse.(common, 1.0+0.0im, d)) +
        Ct*spdiagm(0 => ifelse.(common, d, d.^2))
    Q1 = Gt*spdiagm(0 => keep) + Ct*spdiagm(0 => ifelse.(common, 1.0+0.0im, 2 .* d))
    Q2 = Ct*spdiagm(0 => keep)
    # the magnitudes of the terms of each entry, summed as the entries are
    dm = abs.(d)
    magnitudes = (abs.(Kt) + Gm*spdiagm(0 => ifelse.(common, 1.0, dm)) + Cm*spdiagm(0 => ifelse.(common, dm, dm.^2)),
        Gm*spdiagm(0 => keep) + Cm*spdiagm(0 => ifelse.(common, 1.0, 2 .* dm)), Cm*spdiagm(0 => keep))
    fluxrows, commonrows = sparse(transpose(fluxmap)), sparse(transpose(commonmap))
    terms = poleblockterms(blocks, freq.modes, offsets, fluxrows, commonrows, scale, Lscale)
    append!(terms, polelumpedterms(psc, values, dynamic, m, offsets, fluxrows, commonrows, scale, Lscale))
    # Row equilibration does not change the roots or the physical vectors.
    weights = vec(sum(abs, Q0; dims = 2) + sum(abs, Q1; dims = 2) + sum(abs, Q2; dims = 2))
    for term in terms
        localweights = vec(sum(abs, poleterm(term, 1.0+0.0im, scale); dims = 2))
        for (i, row) in enumerate(term.rows)
            weights[row] += localweights[i]
        end
    end
    all(x -> isfinite(x) && x > 0, weights) || throw(ArgumentError(
        "the pole system has a zero or nonfinite equation; check the circuit constraints."))
    E = spdiagm(0 => inv.(weights))
    Q0, Q1, Q2 = E*Q0, E*Q1, E*Q2
    dropzeros!(Q0); dropzeros!(Q1); dropzeros!(Q2)
    magnitudes = map(M -> dropzeros!(spdiagm(0 => inv.(weights))*M), magnitudes)
    for term in terms
        term.left ./= weights[term.rows]
    end
    stateindices = Int[]
    for block in blocks, filter in block.filters
        append!(stateindices, filter.statebase .+ (1:polenstates(filter.provider)*m))
    end
    jb = nm.Ljb.nzind
    jrows = [(b-1)*m + mode for b in jb for mode in 1:m]
    junctionmap = real.(nm.Rbnm[jrows, :])*fluxmap
    return HBPoleSystem(Q0, Q1, Q2, fluxmap, commonmap, junctionmap,
        offsets, freq.modes, String.(psc.nodenames[2:end]),
        copy(jb), scale, omega, terms, stateindices, magnitudes)
end

# Whether the direct current of the current source `i` of `psc` can flow
# through a junction, at the resolved values `values`: where the source's
# nodes have no path through resistors, inductors and junctions, the
# capacitors open, its current charges capacitors without bound; where they
# have one, a branch carries part of it for some values exactly where it
# lies on such a path, in the same biconnected component as the source's
# edge of that graph with the source added. An inductor which carries it
# drives every inductor it is coupled to, and those in turn: the coupling
# is a flux in series with the driven inductor, whose static current flows
# around the loops of inductors and junctions through it, in its
# biconnected component of that graph, a resistor carrying none at zero
# voltage. A circuit with scattering blocks, whose direct currents this
# does not follow, counts as reached.
function sourcereachesjunction(psc::CompiledCircuit, values, i)
    isempty(psc.scatteringblocks) || return true
    # the branches which conduct at direct current, and those of them
    # which are inductive
    graph = Graphs.SimpleGraph(psc.Nnodes)
    inductive = Graphs.SimpleGraph(psc.Nnodes)
    edge(k) = Graphs.Edge(minmax(psc.nodeindices[1, k], psc.nodeindices[2, k])...)
    junctions = Graphs.Edge{Int}[]
    # the branches in the graph, the others open at direct current
    present = falses(length(psc.componenttypes))
    for (k, type) in enumerate(psc.componenttypes)
        type in (:R, :L, :Lj) || continue
        v = values[k]
        v isa Number && isinf(abs(v)) && continue
        psc.nodeindices[1, k] == psc.nodeindices[2, k] && continue
        present[k] = true
        Graphs.add_edge!(graph, edge(k))
        type === :R || Graphs.add_edge!(inductive, edge(k))
        type === :Lj && push!(junctions, edge(k))
    end
    # the coupled inductors of each inductor, by a coupling which is not zero
    partners = Dict{Int,Vector{Int}}()
    for (k, a, b) in psc.couplings
        v = values[k]
        v isa Number && iszero(v) && continue
        push!(get!(partners, a, Int[]), b)
        push!(get!(partners, b, Int[]), a)
    end
    # the sources, the current source's and those of the inductors its
    # current reaches; an inductor open at direct current drives nothing
    sources, driven = [i], Set(i)
    while !isempty(sources)
        k = pop!(sources)
        a, b = psc.nodeindices[1, k], psc.nodeindices[2, k]
        a == b && continue
        # the source's current flows through resistors, an inductor's
        # coupled flux around its own loops; the inductor's own branch
        # closes those
        k == i && !Graphs.has_path(graph, a, b) && return true
        g = copy(k == i ? graph : inductive)
        Graphs.add_edge!(g, a, b)
        source = Graphs.Edge(minmax(a, b)...)
        edges = Set{Graphs.Edge{Int}}()
        for component in Graphs.biconnected_components(g)
            set = Set(Graphs.Edge(minmax(Graphs.src(e), Graphs.dst(e))...) for e in component)
            source in set && (edges = set; break)
        end
        any(in(edges), junctions) && return true
        for (l, others) in partners
            present[l] && edge(l) in edges || continue
            for m in others
                (m in driven || !present[m]) && continue
                push!(driven, m)
                push!(sources, m)
            end
        end
    end
    return false
end

# The component values `values` with every resistor and capacitor between
# two nodes of one of `groups`, or between two joined to ground, open.
function leavingvalues(psc::CompiledCircuit, values, groups::NodeGroups)
    out = Any[values...]
    for (k, kind) in enumerate(psc.componenttypes)
        kind in (:R, :C) || continue
        a, b = groups.groupof[psc.nodeindices[1, k]], groups.groupof[psc.nodeindices[2, k]]
        a == b && (out[k] = kind === :R ? Inf : 0.0)
    end
    return out
end

# The product `X*T` with the 0/1 matrix `T` whose columns marked by `keep`
# are unit columns and whose others are summed over the elements of
# `Xleaving`, with the magnitudes of the terms of each entry
function summedcolumns(X::SparseMatrixCSC, Xleaving::SparseMatrixCSC, T::SparseMatrixCSC, keep)
    Y = X*(T*spdiagm(0 => keep))
    S, M = summedcolumns(Xleaving, T*spdiagm(0 => 1 .- keep))
    return Y + S, abs.(Y) + M
end

# The product `X*T` with the 0/1 matrix `T`, sums of columns of `X`, its
# entries which cancel to within the rounding of their terms
# ([`isnumericallyzero`](@ref) with its `margin`) zero, as they are
# where every term of the sum belongs to it, and beside it the magnitude
# of the terms of each entry, which bounds its rounding as `eps()` of
# it: the sum of theirs times their number for an entry it keeps, and
# the bound of the test for one it sets to zero from a sum which did not
# cancel exactly, which a term small beside the others can leave as well
# as their rounding.
function summedcolumns(X::SparseMatrixCSC, T::SparseMatrixCSC; margin::Real = 4)
    Y = X*T
    magnitude = abs.(X)*T
    terms = Int[count(!iszero, view(nonzeros(T), nzrange(T, j))) for j in axes(T, 2)]
    M = SparseMatrixCSC(size(Y)..., copy(Y.colptr), copy(rowvals(Y)), zeros(Float64, nnz(Y)))
    for j in axes(Y, 2), p in nzrange(Y, j)
        m = magnitude[rowvals(Y)[p], j]
        if isnumericallyzero(nonzeros(Y)[p], m, terms[j]; margin)
            iszero(nonzeros(Y)[p]) || (nonzeros(M)[p] = margin*(2terms[j] - 1)*m)
            nonzeros(Y)[p] = 0
        else
            nonzeros(M)[p] = terms[j]*m
        end
    end
    return dropzeros!(Y), dropzeros!(M)
end

# The companion pencil shifted and inverted, `(A - shift*B)^-1 B`, and
# deflated by the orthonormal columns of `basis`, `P op P` with
# `P = I - basis*basis'`, where it has any: one type for both and for
# every factorization, so that the search and its check compile once. A
# product makes one dynamic call, the solve with `factor`.
struct PoleShiftInvert
    factor::Any
    Q1::SparseMatrixCSC{ComplexF64,Int}
    Q2::SparseMatrixCSC{ComplexF64,Int}
    shift::ComplexF64
    work::Vector{ComplexF64}
    rhs::Vector{ComplexF64}
    basis::Matrix{ComplexF64}
    projected::Vector{ComplexF64}
    coefficients::Vector{ComplexF64}
end
PoleShiftInvert(factor, Q1, Q2, shift, work, rhs) = PoleShiftInvert(factor, Q1, Q2, shift, work, rhs,
    zeros(ComplexF64, 2length(work), 0), ComplexF64[], ComplexF64[])
# the operator `op` deflated by `basis`
PoleShiftInvert(op::PoleShiftInvert, basis::Matrix{ComplexF64}) = PoleShiftInvert(op.factor, op.Q1, op.Q2,
    op.shift, op.work, op.rhs, basis, zeros(ComplexF64, size(basis, 1)), zeros(ComplexF64, size(basis, 2)))

Base.size(op::PoleShiftInvert) = (2length(op.work), 2length(op.work))
Base.size(op::PoleShiftInvert, i::Integer) = size(op)[i]
Base.eltype(::PoleShiftInvert) = ComplexF64

# `x - basis*(basis'*x)` in place
function deflate!(x::AbstractVector, basis::Matrix{ComplexF64}, coefficients::Vector{ComplexF64})
    mul!(coefficients, basis', x)
    mul!(x, basis, coefficients, -1, 1)
    return x
end

function LinearAlgebra.mul!(y::AbstractVector, op::PoleShiftInvert, x::AbstractVector)
    n = length(op.work)
    deflated = size(op.basis, 2) > 0
    if deflated
        x = deflate!(copyto!(op.projected, x), op.basis, op.coefficients)
    end
    u, v = view(x, 1:n), view(x, n+1:2n)
    a, b = view(y, 1:n), view(y, n+1:2n)
    # (A-shift*B)^-1 B [u;v], eliminating b = u + shift*a.
    @. op.work = v + op.shift*u
    mul!(op.rhs, op.Q2, op.work)
    mul!(op.rhs, op.Q1, u, 1, 1)
    ldiv!(op.factor, op.rhs)
    @. a = -op.rhs
    @. b = u + op.shift*a
    deflated && deflate!(y, op.basis, op.coefficients)
    return y
end

# the order of poles by decreasing real part, then increasing imaginary
# part, as a result lists them
poleorder(poles) = sortperm([(-real(z), imag(z)) for z in poles])

# The residual of the operator at the candidate pole `z` with the vector
# `q`, relative to the magnitudes of its terms, `norms` the infinity norms
# of the polynomial's coefficients.
function poleresidual(sys, norms, z, q)
    r = sys.Q0*q + z*(sys.Q1*q) + z^2*(sys.Q2*q)
    # Allow absolute roundoff in Q0 at a physical zero pole, even if
    # Q0 is identically zero (a capacitor with no discharge path).
    # Keep the degree-one and degree-two weights coefficient-specific:
    # a vanishing leading coefficient must not make enormous spurious
    # finite approximations of algebraic infinity pass this check.
    qmax = norm(q, Inf)
    denom = (maximum(norms) + abs(z)*norms[2] + abs2(z)*norms[3])*qmax
    for term in sys.terms
        T = poleterm(term, z, sys.scale)
        for (j, col) in enumerate(term.cols), (i, row) in enumerate(term.rows)
            r[row] += T[i,j]*q[col]
        end
        denom += opnorm(T, Inf)*qmax
    end
    return norm(r, Inf)/max(denom, floatmin(Float64))
end

# The harmonics at the edge of the truncation, as indices of `sys.modes`:
# the lowest and the highest of each set of harmonics the operator's
# entries couple, a set of more than one. A pump whose modulation skips
# harmonics splits the perturbation's into such sets, each cut at its own
# outermost harmonics, and a harmonic nothing couples is cut nowhere. An
# entry couples two harmonics where it is beyond the rounding of the
# largest which does ([`isnumericallyzero`](@ref), over the harmonics a
# transform sums): a modulation which a symmetry of the pump makes zero is
# sampled as rounding. The unknowns are numbered with the harmonic
# fastest.
function edgeharmonics(sys)
    m = length(sys.modes)
    set = collect(1:m)
    root(i) = (while set[i] != i; i = set[i]; end; i)
    join(i, j) = ((a, b) = minmax(root(mod1(i, m)), root(mod1(j, m))); set[b] = a)
    crossing(i, j) = mod1(i, m) != mod1(j, m)
    largest = 0.0
    for Q in (sys.Q0, sys.Q1, sys.Q2), j in axes(Q, 2), p in nzrange(Q, j)
        crossing(rowvals(Q)[p], j) && (largest = max(largest, abs(nonzeros(Q)[p])))
    end
    for Q in (sys.Q0, sys.Q1, sys.Q2), j in axes(Q, 2), p in nzrange(Q, j)
        crossing(rowvals(Q)[p], j) && !isnumericallyzero(nonzeros(Q)[p], largest, m) && join(rowvals(Q)[p], j)
    end
    for term in sys.terms, j in term.cols, i in term.rows
        join(i, j)
    end
    edge = Int[]
    for r in unique(root.(1:m))
        members = findall(i -> root(i) == r, 1:m)
        length(members) > 1 || continue
        push!(edge, members[argmin([only(sys.modes[i]) for i in members])],
            members[argmax([only(sys.modes[i]) for i in members])])
    end
    return sort!(edge)
end

# The result of a search. The method, only stored, and the counts
# `infinite` and `finite`, a number or `nothing` by method, do not
# specialize it, so every method shares one instance.
Base.@nospecializeinfer function poleresult(sys, values, vectors, shiftindices,
        searches, converged, @nospecialize(infinite), tol, @nospecialize(method);
        @nospecialize(finite = nothing), @nospecialize(rateerrors = nothing))
    infinite = infinite::Union{Nothing,Int}
    finite = finite::Union{Nothing,Int}
    m, nn, nj = length(sys.modes), length(sys.nodes), length(sys.junctionbranches)
    count = length(values)
    voltage = zeros(ComplexF64, m, nn, count)
    flux = zeros(ComplexF64, m, nj, count)
    errors, edges, stateedges = zeros(count), zeros(count), zeros(count)
    internal = falses(count)
    dominant = zeros(Int, count)
    norms = (opnorm(sys.Q0, Inf), opnorm(sys.Q1, Inf), opnorm(sys.Q2, Inf))
    edge = edgeharmonics(sys)
    for k in eachindex(values)
        z = values[k]
        q = view(vectors, :, k)
        nq = norm(q)
        if !(isfinite(z) && isfinite(nq) && nq > 0)
            errors[k] = Inf
            continue
        end
        q ./= nq
        errors[k] = poleresidual(sys, norms, z, q)
        isfinite(errors[k]) && errors[k] <= tol || continue
        f = reshape(sys.fluxmap*q, m, nn)
        v = reshape(sys.commonmap*q, m, nn)
        v .+= (z .+ im .* sys.offsets ./ sys.scale) .* f
        j = reshape(sys.junctionmap*q, m, nj)
        # Normalize the physical mode, with voltage/scale and flux in the
        # same units; retain their relative amplitudes and phases.
        amplitude = sqrt(sum(abs2, v) + sum(abs2, j))
        states = isempty(sys.stateindices) ? zeros(ComplexF64, m, 0) : reshape(q[sys.stateindices], m, :)
        internal[k] = amplitude <= INTERNALFRACTION*norm(states)
        if !isempty(sys.stateindices) && !isempty(edge)
            total = sum(abs2, states)
            total > 0 && (stateedges[k] = sum(abs2, states[edge, :])/total)
        end
        # the harmonic which carries most of the mode, by the same norm, or
        # by its states' for a mode internal to its blocks, whose profile is
        # zero
        content = internal[k] ? vec(sum(abs2, states; dims = 2)) : vec(sum(abs2, v; dims = 2)) .+ vec(sum(abs2, j; dims = 2))
        dominant[k] = only(sys.modes[argmax(content)])
        internal[k] && continue
        v ./= amplitude
        j ./= amplitude
        voltage[:, :, k] = sys.scale .* v
        flux[:, :, k] = j
        if !isempty(edge)
            edges[k] = sum(abs2, view(v, edge, :)) + sum(abs2, view(j, edge, :))
        end
    end
    accepted = findall(e -> isfinite(e) && e <= tol, errors)
    # A search's eigenvalues are the polynomial's poles, finite or not:
    # of the candidates which fail the polynomial, as many as outnumber
    # the finite poles it can have besides those the search accepted,
    # `finite` at most, are infinite, and the others rejected.
    atinfinity = 0
    if !isnothing(finite)
        for k in unique(shiftindices)
            members = sum(==(k), shiftindices; init = 0)
            found = sum(i -> shiftindices[i] == k, accepted; init = 0)
            atinfinity += max(0, members - found - max(0, finite - found))
        end
    end
    rejected = count - length(accepted) - atinfinity
    isnothing(infinite) || (infinite += atinfinity)
    converged &= iszero(rejected)
    order = accepted[poleorder(view(values, accepted))]
    rates = isnothing(rateerrors) ? nothing : (rateerrors::Vector{Float64})[order]
    return HBStabilityResult(sys.scale .* values[order], errors[order], rates, nothing, edges[order],
        voltage[:, :, order], flux[:, :, order], sys.modes, sys.nodes,
        sys.junctionbranches, shiftindices[order], searches, converged,
        infinite, rejected, sys.pumpfrequency, sys.scale, stateedges[order], internal[order],
        dominant[order], method)
end
