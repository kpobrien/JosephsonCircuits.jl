# The period map of a pumped circuit: every mode once, from the map of its
# linearized dynamics over one pump period, which the transient's tangent
# carries along one recorded period of the orbit.

# The largest first-order error bound, relative to it, with which a
# multiplier of the period map is resolved (see Monodromy).
const MULTIPLIERTOL = 0.03

"""
    Monodromy(; steps = 64, nev = 10, backend = CPU(), multipliertol = 0.03)

Find the least damped modes of a periodic operating point with
[`hbstability`](@ref). The method forms a dense period map, computes all
of its multipliers, and returns up to `nev` numerically resolved modes
(**10 by default**). `nev = :all` requests all resolved modes. Each
selected mode has one frequency representative rather than the aliases
returned by a harmonic polynomial search.

The HB orbit initializes [`transientsolve`](@ref), which records one pump
period `T` in `steps` steps of [`LobattoIIIA`](@ref), and the record's junction
phases are then replaced by the orbit's own at the same stage times, so
that the linearization is about the orbit even where a free transient
would leave it, as it does an unstable one. [`transienttangent`](@ref)
then propagates the constrained circuit perturbations: node fluxes and
rates, rational-block states, and outgoing-wave histories of transmission
lines. The map satisfies `δx(T) = M*δx(0)`; its eigenvalues are multipliers
`μ = exp(s*T)`. Algebraic auxiliary currents are constrained, the
starting perturbations meet the circuit's algebraic constraints, among
them the voltages an ideal block (whose `I + S` is singular) ties between
nodes with capacitance, or ties to the states of a rational or pumped
block whose direct term is such a block, and uniform flux gauge
directions are removed. This is a circuit state/history map, not a
scattering matrix. Pumped blocks convert fully on, independent of their
startup `envelope`, as they do in harmonic balance.

A multiplier is resolved where its error is a small part of it. The
error of the map as formed is measured, entry by entry, by forming it a
second time from rescaled directions, whose roundings differ, which
doubles the propagation; with the eigensolve's own, eps times the norm
of the balanced map, it gives each multiplier `μ` with right and left
vectors `x` and `y` the first-order bound
`(|y|' E |x| + eps*norm(M, 1)*norm(y)*norm(x))/|y' x|`, and the
multiplier is resolved where the bound is under `multipliertol` of
`|μ|`, 0.03 by default. The bound is of first order, and the perturbed
zeros of a defective block, as the history of a line whose waves die
within a few periods makes, have bounds of their own size, as have
multipliers which are the map's roundoff: both are counted in
`infinite`, not returned. A smaller `multipliertol` asks more of a
multiplier; one is the bound itself.

The unresolved multipliers are modes damped beyond the period's
precision only where none can reach the unit circle within its bound:
its magnitude and its bound together for one tested. Those within the
eigensolve's error of zero have no bound of their own, a cluster of them
in a map far from normal moving by far more than that error: they are
held by a circle about zero on which no map within the errors of the
eigensolve and of the map as formed, by norm, has a multiplier, found on
the smallest singular values of the shifted map along it (its
pseudospectrum), and where no such circle is found below the unit circle,
or below the smallest of `nev` chosen modes, their reach is infinite.
Beside a multiplier above `1/eps`, whose roundoff hides every multiplier
below `eps` times it, one can reach the unit circle: it may be a growing
mode, and the result is converged only where it holds `nev` modes, each
above every unresolved one, as `nev = 1` holds the dominant mode. The
largest such reach is recorded in `searches` as `unresolvedreach`. The
map does not resolve those modes; a polynomial method finds them in a
circuit without exact delays or [`LaplaceResponse`](@ref) models,
`DenseSpectrum()` all of them or `ShiftInvert(shifts)` those nearest each
shift, and in one with them `ContourIntegral(center, radius)` finds those
inside its circle alone.

For each selected eigenvector, propagation and Fourier analysis of its
periodic part choose a dominant-frequency representative of `log(μ)/T`
and supply a mode profile. `Nmodulationharmonics = (H,)` sets the width
of that profile only; it does not truncate the map eigenproblem. Require
`2H + 1 <= steps`. Frequencies outside the temporal sampling bandwidth
can be placed at aliases; increase `steps` to resolve them. A line adds
about `2*delay/(T/steps)` history coordinates, and its delay must be at
least one step. A mode with no node or junction content, internal to
rational blocks or to lines, takes its representative from its block
states and the waves leaving its lines' ports.

Refine both the HB orbit's harmonics and `steps`. `rateerrors` estimates
each rate's timestep error from the selected modes propagated through a
period of twice the steps: the refined map projected onto them, which
follows their mixing among themselves, gives each mode's change of rate,
scaled to the coarse map's error at the rule's fourth order, by 16/15,
and `frequencyerrors` the same of each frequency, from the change of
its multiplier's phase. A mode whose phase moves by more than the phase
itself, as an alias of a frequency the steps do not resolve moves with
them, or which no one refined mode continues, is not resolved: its
errors are `Inf` and the result is not converged. The estimate
is not a certified bound: mixing with modes beyond `nev` is not followed,
and a map too coarse for its error to fall with the rule's order can
have more error than its estimate. Compare solves at increasing
`steps`, and at a larger `nev` where modes crowd, before deciding the
sign of a small rate. The Lobatto IIIA rule is not L-stable: decay much
faster than a step can appear as slow discrete decay, and growth as slow
growth, since the rule's multiplier of a step `h` at a rate `s` is its
multiplier at `12/(h^2*s)`. Resolve
the circuit's fast decays and growths as well as its high frequencies. Delay-history interpolation
also adds error. A map past the floating point range, as a mode growing
by more than `floatmax()` over the period makes it, holds no multipliers
and is refused; a refined map past it leaves the rate errors `Inf`.

The map is propagated on the circuit's [`transientproblem`](@ref), which
refuses a group of nodes whose capacitors the equations do not resolve
in time, as a DC block far larger than the capacitance behind it makes;
a smaller block or more capacitance at the node is accepted.

`backend` selects propagation and the dense eigensolve:

- `CPU()` computes all multipliers through a real Schur decomposition,
  then forms only the selected left/right vectors on the session's BLAS
  threads.
- `CUDABackend()` requires CUDA.jl and CUDSS.jl, and a CUDA runtime
  with cuSOLVER 11.7.1 or newer for its `geev`, which CUDA.jl's wrapper
  checks at the eigensolve. The record and the tangents run on the
  device. The map is assembled on the host from the tangents' final
  states, copied there a chunk of directions at a time, and its gauge
  shares, rate constraints and balancing are taken there, always: that
  work is a small part of a call beside the tangents and the
  eigensolve, and the eigensolve's selection and the profiles read the
  map there. The device computes every multiplier and right vector with
  `geev`, and the chosen modes' left vectors from the inverse of the
  right ones. Where those fail their backward error, as they do where a
  defective block, as a line's history makes, leaves the right vectors
  singular together, a second `geev`, of the
  transposed map, gives them, each paired with its right vector by
  their cosine among the multipliers within the eigensolve's error of
  it. Where those fail too, the map is refused with an error that names
  `backend = CPU()`. `searches` records which rung gave the vectors
  (`eigenvectors`, `:inverse` or `:transpose`; `:schur` on the host).
  The certificate of the multipliers near zero runs on the host, on the
  Hessenberg form of the balanced map, whenever it runs: its points are
  many small solves in sequence, which the host takes faster than a
  device's factorization of the shifted map at each point. Orbit
  initialization and constraint setup stay on the host.

For map dimension `d`, storage is `O(d^2)` and the dense eigensolve is
`O(d^3)` even for small `nev`. Reducing `nev` saves selected-vector and
profile work. More steps also enlarge the map when it contains delays.

Without a pump this method uses [`DenseSpectrum`](@ref)`()` instead,
with its default 1000-unknown limit. Exact unpumped delays and any
[`LaplaceResponse`](@ref) model require [`ContourIntegral`](@ref).
A frequency-domain block without a supported transient realization
requires an appropriate polynomial or contour method.
"""
struct Monodromy{B<:Backend}
    steps::Int
    nev::Int
    backend::B
    multipliertol::Float64
end
function Monodromy(; steps::Integer = 64, nev::Union{Integer,Symbol} = 10, backend::Backend = CPU(),
        multipliertol::Real = MULTIPLIERTOL)
    steps >= 1 || throw(ArgumentError("steps must be positive."))
    count = nev === :all ? typemax(Int) : nev isa Integer ? Int(nev) : 0
    count >= 1 || throw(ArgumentError("nev is a positive integer or :all."))
    0 < multipliertol <= 1 || throw(ArgumentError("multipliertol lies above zero and at most at one."))
    return Monodromy(Int(steps), count, backend, Float64(multipliertol))
end

# The junction phases a record `sol` of one period holds at its steps'
# stages, overwritten by those of the harmonic balance orbit `nonlinear` at the same times, so that a tangent
# along the record is linearized about the orbit: the junctions'
# relations are all the tangent reads of the trajectory. The orbit's node
# fluxes are its Fourier series, with the direct voltage the solution
# holds apart, as `orbitstate` takes them at time zero.
function orbitphases!(sol::TransientSolution, nonlinear::NonlinearHB)
    p = sol.problem
    isnothing(sol.phases) && return sol
    modes = nonlinear.modes
    F = reshape(initialguess(nonlinear.nodeflux), length(modes), :)
    w = collect(Float64, nonlinear.w)
    f = [sum(mode .* w) for mode in modes]
    weight = [all(iszero, mode) ? 1.0 : 2.0 for mode in modes]
    dc = isnothing(nonlinear.dcnodevoltage) ? zeros(p.Nnodal) : real.(initialguess(nonlinear.dcnodevoltage)) ./ phi0
    RJ = p.RJ[:, 1:p.Nnodal]
    # each junction's phase in every mode, and its direct rate
    G = weight .* (F*transpose(RJ))
    gdc = RJ*dc
    phase(t) = vec(sum(real.(G .* cis.(f .* t)); dims = 1)) .+ gdc .* t
    c = rulecoefficients(sol.method).c
    h = sol.dt
    phases = Array(sol.phases)
    for k in 1:length(sol.times) - 1, i in eachindex(c)
        phases[:, i, k + 1] .= phase(sol.times[k] + c[i]*h)
    end
    copyto!(sol.phases, phases)
    return sol
end

# The completion of a direction of the period map along the left null
# space of the capacitance at the record's start: the step carries the
# capacitive current of its start, which the tangent forms from the
# residual of the start's equations (see `tangentstart!`), so a direction
# whose auxiliary fluxes and rates do not meet the equations without
# capacitance would start a current the record never carries. Those
# equations are the rows the capacitance leaves empty and the sums over
# its islands (see `capacitiverange`), a row or an island a line reaches
# left to the step, and with them the perfect couplings' constraints
# differentiated, `H v = 0`, along the combinations the rates of that
# null space reach, as the step's pivots read them (see `CoupledPivots`).
# The auxiliary fluxes and the rates along the null space are solved for,
# the rates' other part kept, in the least squares of the smallest norm,
# from the node fluxes, the rates' other part and the blocks' states, the
# junctions linearized at the record's initial state. The returned function completes the
# columns of `W`, `(d + history, ncol)`, in place.
function algebraiccompletion(sys::TransientSystem, sol, n::Int, nn::Int, nz::Int)
    p = sys.problem
    C, G, L = hostsparse(sys.C), hostsparse(sys.G), hostsparse(sys.L)
    cr = capacitiverange(p)
    lined = isempty(p.lines) ? falses(n) : vec(sum(abs, hostsparse(sys.lineinjection); dims = 2)) .> 0
    # the left null space of the capacitance, orthonormal columns
    zero = filter(i -> !lined[i], cr.zero)
    islands = filter(island -> !any(lined[island]), cr.islands)
    isempty(zero) && isempty(islands) && return W -> W
    N = hcat(sparse(zero, eachindex(zero), ones(length(zero)), n, length(zero)),
        sparse([i for island in islands for i in island], [k for (k, island) in enumerate(islands) for _ in island],
            [1/sqrt(length(island)) for island in islands for _ in island], n, length(islands)))
    x0 = vec(Array(sol.initialflux))[1:n]
    RJ = hostsparse(sys.RJ)
    K = L + transpose(RJ)*Diagonal(Array(sys.lmolj) .* derivativeat(hostrelations(sys.relations), RJ*x0))*RJ
    blocks = zeros(n, nz)
    cp = sys.collocation.coupling
    if nz > 0 && !isnothing(cp)
        w = modulationweights!(ones(length(cp.terms)), p, cp, first(sol.times))
        blocks = Matrix(hostsparse(sys.blockscatter)*sum(w[j] .* cp.Cblk[j] for j in eachindex(cp.terms)))
    end
    Nt = sparse(transpose(N))
    A = hcat(Matrix(Nt*K), Matrix(Nt*G), -(Nt*blocks))
    # the constraints differentiated, along the range of `H N`: those
    # whose combination the null space does not reach hold the rates
    # with capacitance, which the map's rate constraints deflate
    H = Matrix(couplingconstraints(p, L))
    if size(H, 1) > 0
        F = svd(H*N; full = true)
        H = transpose(F.U[:, 1:count(>(sqrt(eps())*maximum(F.S; init = 0.0)), F.S)])*H
    end
    A = vcat(A, hcat(zeros(size(H, 1), n), H, zeros(size(H, 1), nz)))
    aux = nn + 1:n
    rates = n .+ (1:n)
    Fu = qr(hcat(A[:, aux], A[:, rates]*N), ColumnNorm())
    known = vcat(1:nn, rates, 2n .+ (1:nz))
    Aknown = A[:, known]
    na = length(aux)
    return function (W)
        V = view(W, rates, :)
        V .-= N*(Nt*V)
        u = -(Fu \ (Aknown*view(W, known, :)))
        W[aux, :] .= view(u, 1:na, :)
        V .+= N*view(u, na + 1:size(u, 1), :)
        return W
    end
end

# The poles of a pumped circuit from its period map (see Monodromy). `sys`
# is the one-harmonic pole system, which checks the circuit and the
# operating point and gives the pump and frequency scale and the junction
# branches; `H` is the half width of the profiles in harmonics; `chunk` is
# how many directions one tangent carries on the host, a few dozen at
# most, whose work stays near the processor's cache, which every direction
# at once overflows with many times the map's memory, and `devicechunk`
# how many on a device, whose kernels take many columns to fill it;
# `tracking` is the share of a mode which the finer map's mode continuing
# it carries, more than half, where the refinement leaves it the mode it
# was; `ruleorder` is the rule's order, by which the error of a rate
# the steps resolve falls as the steps double; `points` is how many samples
# of a line's history resample it at the finer step: the resampling's
# error biases the estimate where it nears the step's own error in a
# rate, which in a weakly damped mode is far below the step's error in
# its frequency, and twice the six of the lines' own read keep it below
# that in a mode the steps resolve; `rescale` is the factor of the
# directions the map is formed from a second time, no power of two, so
# that its roundings are others than the first's.
function polemonodromy(method::Monodromy, psc::CompiledCircuit, circuitdefs, nonlinear,
        sys::HBPoleSystem, H::Int, factorization; chunk::Int = 16, devicechunk::Int = 1024,
        tracking::Float64 = 0.5, ruleorder::Int = orderof(LobattoIIIA()), points::Int = 12, rescale::Float64 = 3.0)
    omega, scale = sys.pumpfrequency, sys.scale
    T = 2pi/omega
    N = method.steps
    # the profiles' harmonics are read from the samples of the period, of
    # which each needs its own
    2H + 1 <= N || throw(ArgumentError(
        lazy"the profiles' $(2H + 1) harmonics, Nmodulationharmonics = ($(H),), need as many samples of the period, and Monodromy(steps = $(N)) takes $(N); give steps >= $(2H + 1) or fewer harmonics."))
    # the transient of the operating point, its pumped blocks converting
    # as harmonic balance and the polynomial take them, always on
    p = alwayson(transientproblem(psc, circuitdefs; sources = isnothing(nonlinear) ? TransientSource[] : orbitsources(nonlinear)))
    # a step reads a line's accepted history only
    for line in p.lines
        line.delay >= T/N || throw(ArgumentError(
            lazy"the transmission line at $(line.path) has a delay of $(line.delay) s, shorter than the step of a period of Monodromy(steps = $(N)); give steps >= $(ceil(Int, T/line.delay))."))
    end
    backend = method.backend
    host = backend isa CPU
    width = host ? chunk : devicechunk
    # The record of the period in `steps` steps from the orbit's state at
    # its start, its lines' history sampled at the step, made consistent
    # on the host's system of those steps, which reads the constraints;
    # with the system its solve and every tangent along it share, and
    # their factorization: the host's, or on a device the device's.
    function record(steps)
        shared = TransientReuse()
        stepped = transientsystem(shared, p, T/steps, LobattoIIIA(), CPU(), factorization)
        state = isnothing(nonlinear) ? transientstate(p) :
            projectedstate(orbitstate(p, nonlinear; dt = T/steps), stepped, 0.0)
        fact = host ? factorization : transientfactorization(backend)
        recorded = host ? shared : TransientReuse()
        solved = transientsolve(p, (0.0, T); dt = T/steps, method = LobattoIIIA(), record = :phases,
            initialstate = state, factorization = fact, backend, reuse = recorded)
        # the tangent is taken about the orbit itself, which a free
        # transient leaves along an unstable direction within the period
        isnothing(nonlinear) || orbitphases!(solved, nonlinear)
        return (; constraints = stepped, system = host ? stepped : transientsystem(recorded, p, T/steps, LobattoIIIA(), backend, fact),
            sol = solved, factorization = fact)
    end
    rec = record(N)
    n, nz = length(p), blockstates(p)
    nn, d = p.Nnodal, 2n + nz
    # the history the map holds, and its maps to the tangent's at the
    # step over `refinement`: none without lines, whose maps a circuit
    # without them then does not compile
    nl2 = 2length(p.lines)
    hrows, hcols = isempty(p.lines) ? (Int[], Int[]) : historycolumns(p, T/N, points)
    nw = length(hrows)
    D = d + nw
    maps(refinement) = nw == 0 ? nothing : Base.invokelatest(historymaps, p, hrows, hcols, T/N, refinement, points)
    history = maps(1)
    # The map acts on the dynamic coordinates: the node fluxes and rates,
    # the blocks' states and the lines' history. The auxiliary currents of
    # coupled inductors and of blocks, with their rates, are algebraic,
    # fixed by the others, and nothing reads their initial value. The
    # uniform flux of each inductively floating subnetwork, which no
    # equation reads either, is a direction the map keeps, of multiplier
    # one; the map on the quotient by those directions sets them aside:
    # each subnetwork's first node is not propagated, and its share is
    # taken out of every image.
    floating = stategroups(p.subnetworks.inductive)
    dynamic = vcat(setdiff(1:nn, first.(floating)), n .+ (1:nn), 2n .+ (1:nz), d .+ (1:nw))
    nq = length(p.portimpedances)
    # The rule keeps, or nearly, the residual of a constraint on the
    # rates of nodes with capacitance and the blocks' states, which an
    # ideal block, or a rational or a pumped block whose direct term is
    # one, ties (see `rateconstraints`): its multiplier is deflated from
    # the map once it is formed, by reading one coordinate of each, a
    # pivot, from the others, whose directions then map to zero, and every
    # direction carried after that, a mode's, has its pivots read so first
    # (see `deflaterates!`).
    # The perfect couplings' constraints on the node fluxes, `h phi = 0`
    # (see `couplingconstraints`), the rule keeps as it keeps an algebraic
    # direction's, and a starting flux off them would come back as
    # multipliers near one: the starting fluxes are projected onto them
    # first, before the algebraic directions are read from them, and
    # those directions map to zero; their rates are deflated with the
    # other rate constraints.
    pivots = Ref((; piv = Int[], X = zeros(0, 0)))
    coupled = orthonormalcolumns(Matrix(transpose(couplingconstraints(p, p.L)[:, 1:nn])))
    complete! = algebraiccompletion(rec.constraints, rec.sol, n, nn, nz)
    function constrained!(W, rec)
        if size(coupled, 2) > 0
            X = view(W, 1:nn, :)
            X .-= coupled*(transpose(coupled)*X)
        end
        return complete!(readpivots!(W, dynamic, pivots[]))
    end
    # the tangent of the directions `W` along the record `rec`, its final
    # states stacked on the host, on the record's system, which each
    # thread's reuse shares, the history taken from the coordinates and
    # returned to them through `history` (see `historymaps`), its states
    # handed to `statesink` if one is given; the port responses, which
    # nothing reads, go to a sink which drops them rather than into stored
    # histories
    discard(k, voltage, incident, outgoing) = nothing
    function carried(W, rec, reuse, history, statesink)
        ncol = size(W, 2)
        waves = nw == 0 ? nothing : reshape(history.into*W[d+1:D, :], nl2, history.npre, ncol)
        t = transienttangent(rec.sol, zeros(nq, length(rec.sol.times), ncol);
            initialstate = (W[1:n, :], W[n+1:2n, :], waves, W[2n+1:d, :]), factorization = rec.factorization,
            reuse, outputsink = discard, statesink, stephistory = true)
        return vcat(Array(t.finalflux), Array(t.finalrate),
            isnothing(t.finalstates) ? zeros(0, ncol) : Array(t.finalstates),
            nw == 0 ? zeros(0, ncol) : history.from*reshape(Array(t.finalwaves), :, ncol))
    end
    # The images of directions in the dynamic coordinates, `columns(ch)`
    # those of the columns `ch` of `out`, carried along the record `rec`
    # into them with their gauge shares taken out: the directions are
    # independent, and are carried in chunks of `width`, the same whatever
    # the threads, which share them out, each thread on a workspace of its
    # own from chunk to chunk.
    function images!(out, columns, rec, history)
        slices = chunkranges(size(out, 2), width)
        runchunks(batchchunks(backend, length(slices))) do _, range
            reuse = TransientReuse(rec.system, nothing, nothing, nothing, nothing)
            for ch in view(slices, range)
                E = zeros(D, length(ch))
                E[dynamic, :] .= columns(ch)
                Y = carried(constrained!(E, rec), rec, reuse, history, nothing)
                for component in floating
                    share = Y[first(component), :]
                    for node in component
                        Y[node, :] .-= share
                    end
                end
                out[:, ch] .= view(Y, dynamic, :)
            end
            return nothing
        end
        return out
    end
    # the map, written column by column into the one matrix the eigensolve
    # overwrites
    nd = length(dynamic)
    function unit(ch)
        E = zeros(nd, length(ch))
        for (k, i) in enumerate(ch)
            E[i, k] = 1.0
        end
        return E
    end
    M = images!(zeros(nd, nd), unit, rec, history)
    # The error of the map as formed, entry by entry: its difference from
    # the map of the same directions rescaled, which is the same map but
    # for the rounding of every step. In coordinates of very different
    # scales, as the lines' history beside the fluxes, it is many orders
    # above the eigensolve's own error, which the multipliers' bounds
    # count with it (see `mapchoose`).
    formed = abs.(images!(zeros(nd, nd), ch -> rescale .* unit(ch), rec, history) ./ rescale .- M)
    # A map past the floating point range, as a mode growing by more than
    # floatmax() over the period carries a unit direction, holds no
    # multipliers to find.
    all(isfinite, M) && all(isfinite, formed) || throw(ArgumentError(
        lazy"the period map of Monodromy(steps = $(N)) overflows: a perturbation grows past floatmax() within the period of $(T) s, as a mode growing at more than log(floatmax())/T = $(log(floatmax(Float64))/T) s⁻¹ makes it. Find the poles with DenseSpectrum() or ShiftInvert(shifts), or, with exact delays or LaplaceResponse models, those inside a circle with ContourIntegral(center, radius)."))
    place = zeros(Int, D)
    place[dynamic] .= 1:nd
    # The rate of a node without capacitance, whose column of the
    # capacitance the step reads holds nothing, is read by the step from
    # the others, so its direction maps to zero, which the formed map holds
    # but for roundoff on its own coordinate, a subnormal. It is set to that
    # zero, by the equations' structure rather than by its value: the
    # balancing, which counts a column's diagonal, would scale such a
    # column toward the end of the floating point range and carry the
    # roundoff of a vector's component there into the whole vector.
    for i in 1:nn
        all(iszero, view(nonzeros(p.C), nzrange(p.C, i))) || continue
        M[:, place[n + i]] .= 0.0
        formed[:, place[n + i]] .= 0.0
    end
    # the constraints on the rates and the states at the record's start,
    # over their places among the dynamic coordinates
    deflation = deflaterates!(M, rateconstraints(p, first(rec.sol.times)), place[vcat(n .+ (1:nn), 2n .+ (1:nz))])
    pivots[] = deflation.pivots
    # the deflated map's error: each pivot's column spread as the
    # deflation spreads the column itself
    isempty(deflation.pivots.piv) || (formed .+= formed[:, deflation.pivots.piv]*abs.(deflation.pivots.X))
    # Every multiplier, and the right and left vectors of the `nev`
    # largest the eigensolve resolves, with their conditions, on the
    # backend (see `mapeigen!`): a multiplier is resolved where its error
    # bound is a small part of it, and the others are the algebraic node
    # rates, the modes damped beyond a period's precision and the zeros
    # of the map which its error has moved.
    eig = mapeigen!(M, method.nev, backend, formed, method.multipliertol)
    values, selected, VR, VL, column = eig.values, eig.selected, eig.right, eig.left, eig.column
    wi = imag.(values)
    count = length(selected)
    lambda = log.(values[selected]) ./ T
    vector(X, k, c) = eigenvector(X, k, c, wi)
    W = zeros(ComplexF64, D, count)
    for (j, k) in enumerate(selected)
        W[dynamic, j] .= vector(VR, k, column)
    end
    # each multiplier's error bound relative to it, which bounds the error
    # of the pole's real part by itself over the period
    residuals = eig.bounds
    # the error of the steps in each selected rate, from the selected modes
    # carried through the period in twice the steps (see `rateerrors`):
    # the real and imaginary parts are carried, the columns of `VR`, a
    # complex pair's once, a line's history resampled at the finer step and
    # read back at the coarser one's columns
    refinement = count == 0 ? (; rates = zeros(0), frequencies = zeros(0), continued = falses(0)) :
        rateerrors(values, selected, VR, VL, column, eig.scale,
            projectrates!(images!(zeros(nd, size(VR, 2)), ch -> VR[:, ch], record(2N), maps(2)), deflation.projector),
            residuals, T; tracking, order = ruleorder)
    errors = refinement.rates
    # Each mode over the period, the modes in chunks of at most `chunk`
    # directions, their real and imaginary parts, whose samples hold no
    # more than the map does, the same whatever the threads, which share
    # them out: the Fourier coefficients over the steps of a mode's
    # periodic part exp(-lambda t) x(t) place its pole at the harmonic
    # which carries most of it, and give its profile in the harmonics
    # about that one.
    jb = sys.junctionbranches
    Rj = p.matrices.Rbnm[jb, :]
    nj = length(jb)
    modechunk = max(1, min(count, width ÷ 2, D^2 ÷ max(1, 2N*(2nn + nj + nz + nl2))))
    groups = chunkranges(count, modechunk)
    # the profiles' harmonics, in the order the other methods give them
    modes = calcfreqsdft((H,)).modes
    m = length(modes)
    voltage, flux = zeros(ComplexF64, m, nn, count), zeros(ComplexF64, m, nj, count)
    poles, edges, stateedges = zeros(ComplexF64, count), zeros(count), zeros(count)
    # The block states in the units the polynomial gives them, balanced
    # as `polebalanced` balances each one's terms, every output of a
    # pumped block counted, and scaled by `Lscale`, and the waves leaving
    # the line ports in the voltage they carry, `sqrt(Z) a`, over the
    # frequency scale: a mode's states and waves then compare with its
    # node voltages and junction fluxes as in the polynomial, whatever the
    # scale of a block's realization, and a mode is internal to its blocks
    # and lines where those are the eigensolve's roundoff beside its states
    # and waves over the period (see `INTERNALFRACTION`).
    statescale = ones(nz)
    for b in p.blocks
        isempty(b.A) && continue
        outputs = vcat(b.C, (m.C for m in b.modulations)...)
        statescale[b.zbase .+ (1:size(b.A, 1))] .= p.Lscale ./ statebalance(b.A, b.B, outputs, scale)
    end
    wavescale = [sqrt(line.Z) for line in p.lines for _ in 1:2]
    internal = zeros(Bool, count)
    realmode = [iszero(wi[k]) for k in selected]
    # a device's samples, copied to the host
    onhost(a) = host ? a : Array(a)
    runchunks(batchchunks(backend, length(groups))) do _, range
        reuse = TransientReuse(rec.system, nothing, nothing, nothing, nothing)
        for js in view(groups, range)
            nc = length(js)
            # the real and imaginary parts of each mode, side by side
            Wc = zeros(D, 2nc)
            Wc[:, 1:2:end] .= real.(W[:, js])
            Wc[:, 2:2:end] .= imag.(W[:, js])
            rates, fluxes, states, waves = zeros(nn, 2nc, N), zeros(nj, 2nc, N), zeros(nz, 2nc, N), zeros(nl2, 2nc, N)
            nodefluxes = zeros(nn, 2nc, N)
            function sink(k, x, v, z, a)
                k <= N || return nothing
                rates[:, :, k] .= onhost(view(v, 1:nn, :))
                nodefluxes[:, :, k] .= onhost(view(x, 1:nn, :))
                fluxes[:, :, k] .= Rj*view(nodefluxes, :, :, k)
                isnothing(z) || (states[:, :, k] .= onhost(z))
                isnothing(a) || (waves[:, :, k] .= wavescale .* onhost(a))
                return nothing
            end
            carried(constrained!(Wc, rec), rec, reuse, history, sink)
            for (c, j) in enumerate(js)
                periodic = cis.(-imag(lambda[j]) .* (0:N-1) .* (T/N)) .* exp.(-real(lambda[j]) .* (0:N-1) .* (T/N))
                coefficients(a) = size(a, 1) == 0 ? zeros(ComplexF64, 0, N) :
                    FFTW.fft((view(a, :, 2c - 1, :) .+ im .* view(a, :, 2c, :)) .* transpose(periodic), 2) ./ N
                V, J, Z = phi0 .* coefficients(rates), phi0 .* coefficients(fluxes), coefficients(states)
                # the node voltages over the frequency scale and the junction
                # fluxes, as the polynomial weighs them, or the blocks' states
                # in its units and the lines' waves for a mode internal to
                # them, whose profile is zero
                content = vec(sum(abs2, V ./ scale; dims = 1)) .+ vec(sum(abs2, J; dims = 1))
                statecontent = vec(sum(abs2, Z .* statescale; dims = 1)) .+ vec(sum(abs2, coefficients(waves) ./ scale; dims = 1))
                internal[j] = sqrt(sum(content)) <= INTERNALFRACTION*sqrt(sum(statecontent))
                # a flux held in a loop of inductors, constant, whose node
                # voltages and junction fluxes are the eigensolve's roundoff
                # beside its node fluxes: placed by those, at zero frequency,
                # its profile zero
                nodecontent = vec(sum(abs2, phi0 .* coefficients(nodefluxes); dims = 1))
                held = !internal[j] && sqrt(sum(content)) <= INTERNALFRACTION*sqrt(sum(nodecontent))
                # a real multiplier's mode is real, its content the same at
                # a harmonic and at that harmonic's mirror across zero
                # frequency, and its pole is placed at the nonnegative
                # frequency of the two, whatever the roundoff between them
                weight = internal[j] ? statecontent : held ? nodecontent : content
                harmonic(i) = i - 1 <= N ÷ 2 ? i - 1 : i - 1 - N
                candidates = filter(i -> !realmode[j] || imag(lambda[j]) + harmonic(i)*omega >= 0, 1:N)
                nstar = harmonic(candidates[argmax(view(weight, candidates))])
                poles[j] = lambda[j] + im*nstar*omega
                window = [mod(nstar + only(mode), N) + 1 for mode in modes]
                edge = [abs(only(mode)) == H for mode in modes]
                total = sum(content[window])
                if !internal[j] && !held && total > 0
                    voltage[:, :, j] .= transpose(V[:, window]) ./ sqrt(total)
                    flux[:, :, j] .= transpose(J[:, window]) ./ sqrt(total)
                    edges[j] = H > 0 ? sum(content[window[edge]])/total : 0.0
                end
                statetotal = sum(statecontent[window])
                H > 0 && statetotal > 0 && (stateedges[j] = sum(statecontent[window[edge]])/statetotal)
            end
        end
        return nothing
    end
    order = poleorder(poles)
    # The unresolved multipliers are modes damped beyond the period's
    # precision where none can reach the unit circle within its bound.
    # Where one can, it may be a growing mode, as beside a multiplier
    # above 1/eps, whose roundoff hides every one below eps times it: the
    # result is converged only where it holds `nev` modes, every one above
    # the unresolved. A selected mode the finer map does not continue (see
    # `rateerrors`) is not resolved either.
    least = minimum(k -> abs(values[k]), selected; init = Inf)
    uncontinued = sum(!, refinement.continued; init = 0)
    converged = (eig.reach < 1 || (count == method.nev && eig.reach < least)) && uncontinued == 0
    searches = NamedTuple[(; steps = N, period = T, multipliers = nd - eig.unresolved, tested = eig.tested,
        gauge = length(floating), history = nw, unresolvedreach = eig.reach, eigenvectors = eig.rung, uncontinued)]
    return HBStabilityResult(poles[order], residuals[order], errors[order], refinement.frequencies[order], edges[order],
        voltage[:, :, order], flux[:, :, order],
        modes, String.(psc.nodenames[2:end]), copy(jb), zeros(Int, count), searches, converged,
        eig.unresolved, 0, omega, scale, stateedges[order], BitVector(internal[order]), zeros(Int, count), method)
end

# The period map `M` with the multipliers of the rate constraints (see
# `rateconstraints`) deflated, `coords` the places of the rates and the
# states among its coordinates: their pivots `piv` and `X`, with which a
# perturbation `u` meets the constraints, `u[piv] -= X u`, and the
# projector `(; R, Y)` of the constraints which turn with a pump, which
# takes their multipliers' directions out of an image of the map in finer
# steps, `u - R Y u`. Each constraint's functional is near a left
# eigenvector of the map whose multiplier is near one, the residual the
# rule keeps: one which does not turn is exactly that vector, and the
# others, within the steps' error of theirs, are taken to them by inverse
# iteration with the map shifted by `shift` off one, `iterations` times.
# With one coordinate of each, a pivot, `X = inv(L[piv, :]') L'` for those
# vectors `L`, and `M - M[:, piv] X` has the pivots' columns at zero and
# every other eigenvalue of `M`, whose right vectors have no part along
# `L`; a mode's left vector gains a part along `L` in proportion to its
# own at the pivots, so the pivots are node rates, chosen by a pivoted QR
# on the rates' part where it has the rank, `rtol` against its largest, as
# an ideal block's constraints have: a block's own modes, whose left
# vectors weigh its states, then keep their conditions. Else they are
# chosen among the rates and states at their `scales`. The
# turning ones' right vectors `R` are taken from their pivots' unit
# vectors by the same iteration, and `Y = inv(L' R) L'` for their `L`: an
# image in finer steps holds a part along `R` of the steps' error, which a
# left vector of the deflated map would weigh.
function deflaterates!(M::Matrix{Float64}, (; Q, scales, turning, rates), coords::Vector{Int};
        shift::Real = sqrt(eps()), iterations::Integer = 2, rtol::Real = 1e-8)
    k, nd = size(Q, 2), size(M, 1)
    L = zeros(nd, k)
    L[coords, :] .= scales .* Q
    turn = k - turning + 1:k
    F = turning == 0 ? nothing : lu!(M - (1 + shift)*I)
    if !isnothing(F)
        Lt = L[:, turn]
        for _ in 1:iterations
            ldiv!(transpose(F), Lt)
            Lt ./= maximum(abs, Lt; dims = 1)
        end
        L[:, turn] .= Lt
    end
    onrates = k == 0 || k > rates ? nothing : qr(Matrix(transpose(L[coords[1:rates], :])), ColumnNorm())
    order = k == 0 ? Int[] : !isnothing(onrates) && abs(onrates.R[k, k]) > rtol*abs(onrates.R[1, 1]) ?
        onrates.p[1:k] : qr(Matrix(transpose(L[coords, :] ./ scales)), ColumnNorm()).p[1:k]
    piv = coords[order]
    X = k == 0 ? zeros(0, nd) : transpose(L[piv, :]) \ transpose(L)
    k == 0 || (M .-= M[:, piv]*X)
    R = zeros(nd, turning)
    for (j, i) in enumerate(piv[turn])
        R[i, j] = 1.0
    end
    if !isnothing(F)
        for _ in 1:iterations
            ldiv!(F, R)
            R ./= maximum(abs, R; dims = 1)
        end
    end
    Y = turning == 0 ? zeros(0, nd) : (transpose(L[:, turn])*R) \ transpose(L[:, turn])
    return (; pivots = (; piv, X), projector = (; R, Y))
end

# the directions `W` with the pivots of `deflaterates!` read from the
# other coordinates, the coordinates being the rows `rows` of `W`
function readpivots!(W::Matrix{Float64}, rows::Vector{Int}, (; piv, X))
    isempty(piv) && return W
    W[rows[piv], :] .-= X*W[rows, :]
    return W
end

# the images `W` of the map in finer steps with the directions of the
# turning constraints' multipliers taken out (see `deflaterates!`)
function projectrates!(W::Matrix{Float64}, (; R, Y))
    size(R, 2) == 0 && return W
    W .-= R*(Y*W)
    return W
end

# The error of the steps in each of the period map's selected rates (see
# `polemonodromy`): the selected modes `selected` of the multipliers
# `values`, their right and left vectors `VR` and `VL` as `mapeigen!` holds
# them at `column`, both of a complex pair's, with the balancing's
# `scale`, and the images `Y2` of `VR`'s columns through the period in
# twice the steps give the finer map projected onto those columns along
# the left ones, `G = (VL' VR) \ VL' Y2`, real, whose eigenvalues are the
# multipliers there of the modes the columns hold, with their mixing among
# them followed. A mode continues into the eigenvector of `G` which
# carries more than `tracking` of it, by the norms of its components along
# the modes, a complex pair's two from its real and imaginary columns, in
# the balanced coordinates the conditions are taken in, and the change of
# its rate, scaled to the coarser map's error at the rule's `order`, with
# the multiplier's first-order error, `residuals`, each rounding in it
# taken as `ROUNDOFFUNITS`, over the period `T`, estimates its error, and
# the change of its multiplier's phase so scaled, with the same
# allowance, its frequency's. A mode is continued where one eigenvector
# alone carries it so, and where the phase moves by less than the phase
# itself and the bound: a phase which more than doubles, as that of a
# mode above the step's resolution, which the rule places at an alias
# that moves with the step, does, is no approximation of the finer one.
# Returns the rate and frequency errors, `Inf` for a mode not continued,
# and whether each is.
function rateerrors(values::Vector{ComplexF64}, selected::Vector{Int}, VR::Matrix{Float64}, VL::Matrix{Float64},
        column::Vector{Int}, scale::Vector{Float64}, Y2::Matrix{Float64}, residuals::Vector{Float64}, T::Float64;
        tracking::Float64, order::Int)
    # a refined map past the floating point range continues no mode
    all(isfinite, Y2) || return (; rates = fill(Inf, length(selected)), frequencies = fill(Inf, length(selected)),
        continued = falses(length(selected)))
    wi = imag.(values)
    refined = eigen((VL'*VR) \ (VL'*Y2))
    # the modes the columns hold, a pair's two, and their lengths
    held = sort!(unique!([q for k in selected for q in (wi[k] > 0 ? (k, k + 1) : wi[k] < 0 ? (k - 1, k) : (k,))]))
    lengths = [norm(eigenvector(VR, k, column, wi) ./ scale) for k in held]
    # the component along the mode `k` of a vector `w` over the columns
    along(w, k) = wi[k] == 0 ? abs(w[column[k]]) : wi[k] > 0 ? abs(w[column[k]] - im*w[column[k + 1]])/2 :
        abs(w[column[k - 1]] + im*w[column[k]])/2
    position = zeros(Int, length(values))
    position[selected] .= eachindex(selected)
    errors, claims = fill(Inf, length(selected)), zeros(Int, length(selected))
    frequencies, continued = fill(Inf, length(selected)), falses(length(selected))
    richardson = 2.0^order/(2.0^order - 1)
    for c in eachindex(refined.values)
        w = view(refined.vectors, :, c)
        shares = [along(w, k)*l for (k, l) in zip(held, lengths)]
        i = argmax(shares)
        j = position[held[i]]
        j > 0 && shares[i] > tracking*sum(shares) || continue
        claims[j] += 1
        mu, mu2 = values[selected[j]], refined.values[c]
        errors[j] = (richardson*abs(log(abs(mu2)/abs(mu))) + ROUNDOFFUNITS*residuals[j])/T
        frequencies[j] = (richardson*abs(angle(mu2/mu)) + ROUNDOFFUNITS*residuals[j])/T
        continued[j] = abs(angle(mu2/mu)) <= abs(angle(mu)) + residuals[j]
    end
    continued .&= claims .== 1
    errors[.!continued] .= Inf
    frequencies[.!continued] .= Inf
    return (; rates = errors, frequencies, continued)
end

# The history the period map holds, as the line port and the column at
# the step `h` of each coordinate: of the wave leaving each port, the
# columns from the first which a read of its far port at or after the
# start reaches, at the step or at half of it, and at least `points` of
# them, which `historymaps` resamples a mode's history from at half the
# step, on to the start. A column which no read at the step reaches is
# the mode's own history all the same, of the map's image as of its
# eigenvectors, and adds a zero multiplier alone.
function historycolumns(p::TransientProblem, h::Float64, points::Int)
    npre, npre2 = lineprehistory(p, h), lineprehistory(p, h/2)
    stencil = zeros(6)
    rows, cols = Int[], Int[]
    for (l, line) in enumerate(p.lines)
        before, _ = linestencil!(stencil, -line.delay, linestart(0.0, npre, h), h, npre)
        before2, _ = linestencil!(stencil, -line.delay, linestart(0.0, npre2, h/2), h/2, npre2)
        # the finer step's first column read, at or after this column
        start = max(1, min(before + 1, npre - cld(npre2 - before2 - 1, 2), npre - points + 1))
        for e in 1:2, c in start:npre
            push!(rows, 2(l - 1) + e)
            push!(cols, c)
        end
    end
    return rows, cols
end

# The maps between the period map's history coordinates and the history
# a tangent at the step `h/refinement` takes and returns. The
# coordinates are the columns `cols` of the line ports `rows` at the step
# `h`, each port's contiguous and in order, in the units of the rates,
# `sqrt(Z) a/phi0`, the voltage the wave carries. `into` gives the
# `npre` columns of the history before the start at the finer step,
# `(port, column)` flattened: a coordinate at its own column, and the
# Lagrange interpolation of `points` coordinates between them (see
# `lagrangestencil`). `from` reads the coordinates back from a history at
# the end, at their columns, but for a column the finer step's history
# no longer holds, which no read at either step reaches.
function historymaps(p::TransientProblem, rows::Vector{Int}, cols::Vector{Int}, h::Float64, refinement::Int,
        points::Int)
    nl2 = 2length(p.lines)
    npre, npres = lineprehistory(p, h), lineprehistory(p, h/refinement)
    unit = [phi0/sqrt(p.lines[(r + 1) ÷ 2].Z) for r in rows]
    ii, jj, vv = Int[], Int[], Float64[]
    fi, fj, fv = Int[], Int[], Float64[]
    k1 = 0
    while k1 < length(rows)
        # the port's coordinates, the run of its rows
        k0 = k1 + 1
        r = rows[k0]
        k1 = k0
        while k1 < length(rows) && rows[k1 + 1] == r
            k1 += 1
        end
        ks = k0:k1
        # the finer step's column of the port's first coordinate
        c1 = npres - refinement*(npre - cols[first(ks)])
        for c in max(c1, 1):npres
            j0, weights = lagrangestencil((c - c1)/refinement, length(ks), points)
            for (i, w) in enumerate(weights)
                iszero(w) && continue
                push!(ii, r + (c - 1)*nl2); push!(jj, ks[j0 + i]); push!(vv, w*unit[ks[j0 + i]])
            end
        end
        for k in ks
            c = npres - refinement*(npre - cols[k])
            c >= 1 || continue
            push!(fi, k); push!(fj, r + (c - 1)*nl2); push!(fv, 1/unit[k])
        end
    end
    return (; npre = npres, into = sparse(ii, jj, vv, nl2*npres, length(rows)),
        from = sparse(fi, fj, fv, length(rows), nl2*npres))
end

# The Lagrange weights at `x` of `points` consecutive samples of the `n`
# at `0:n-1`, of all where there are fewer: centered on `x` where the
# samples allow, and shifted at the ends rather than narrowed, since a
# resampling, unlike a line's read at every step, need not be a
# contraction. Returns the sample before the first, and the weights.
function lagrangestencil(x, n::Int, points::Int)
    k = min(points, n)
    j0 = clamp(floor(Int, x) - (k ÷ 2 - 1), 0, n - k)
    return j0, [prod((x - j0 - m)/(i - m) for m in 0:k - 1 if m != i; init = 1.0) for i in 0:k - 1]
end

# The multipliers of the period map `M`, which it overwrites, every one,
# and the right and left vectors of the `nev` largest the eigensolve
# resolves, with their conditions, on `backend` (see `mapspectrum!`),
# which refuses the map where a device's vectors fail their backward
# error; `rung` records how the vectors were formed. `M` is
# balanced as LAPACK's geevx balances it, by a diagonal scaling, and a
# multiplier is resolved where its first-order error bound is under `tol`
# of it: the eigensolve's error, eps times the balanced map's 1-norm
# `norm1`, over the multiplier's condition, the cosine of the angle
# between its left and right vectors, and with `formed`, the error of the
# map's entries as it was formed, that error between the vectors' sizes
# over their product (see `mapchoose`). The largest are tested so in
# turn, and the others, whose vectors are not formed, as a well
# conditioned multiplier of an exact map is, against eps times `norm1`.
# `unresolved` counts the multipliers which fail, `reach` is the largest
# magnitude one of them can have: one tested, within its bound; those
# within eps times `norm1` of zero, which no bound of their own places,
# where every map within the error of the eigensolve and of `formed`, by
# norm, keeps them, which `certifiedradius` finds on the circles it can
# take up to the largest the convergence test reads, `max(1, least)` for
# the smallest chosen `least` where `nev` are chosen and one otherwise,
# and infinite where it finds none. `tested` counts those tested against
# their own bound, and `bounds` holds the bounds of the chosen, relative
# to them. The vectors are held as LAPACK holds
# them (see `eigenvector`), in the map's coordinates: `right` and `left`
# hold the columns of the chosen ones, both of a complex pair's, at
# `column[k]` for the multiplier `k`; `scale` is the balancing's.
function mapeigen!(M::Matrix{Float64}, nev::Int, backend::Backend,
        formed::Union{Nothing,Matrix{Float64}}, tol::Float64)
    ilo, ihi, scale = LAPACK.gebal!('S', M)
    norm1 = opnorm(M, 1)
    # the formed map's error in the balanced coordinates
    balanced = isnothing(formed) ? nothing : formed .* transpose(scale) ./ scale
    values, vectors, form, rung = mapspectrum!(M, ilo, ihi, backend)
    chosen = mapchoose(values, vectors, norm1, nev, balanced, tol)
    # a device's left vectors short of their backward error are refused
    isnothing(chosen) && throw(ArgumentError(
        lazy"the device's eigensolve of the period map gives left vectors short of their backward error, $(size(M, 1)) eps; find the poles with Monodromy(backend = CPU()), whose Schur form gives every vector."))
    selected, column, right, left = chosen.selected, chosen.column, chosen.right, chosen.left
    wi = imag.(values)
    # the multipliers within the eigensolve's error of zero, and the circle
    # which holds them in every map within the errors of the eigensolve and
    # of the map as formed, on the host's Hessenberg form of the balanced
    # map, formed here where a device's eigensolve gives none, on either
    # backend: the certificate takes O(d^2) Hessenberg solves at each of up
    # to `points` points in sequence (see `certifiedradius`), which the
    # host takes faster than a device's O(d^3) factorization of the
    # shifted map at each
    zerobound = eps()*norm1
    small = -1.0
    for z in values
        abs(z) <= zerobound && (small = max(small, abs(z)))
    end
    reach = chosen.reach
    if small >= 0
        isnothing(form) && (form = hessenbergform!(M, ilo, ihi))
        error = zerobound + (isnothing(balanced) ? 0.0 : sqrt(opnorm(balanced, 1)*opnorm(balanced, Inf)))
        least = Inf
        for k in selected
            least = min(least, abs(values[k]))
        end
        stop = length(selected) == nev ? max(1.0, least) : 1.0
        reach = max(reach, certifiedradius(form, abs.(values), small, error, stop))
    end
    # the chosen ones' columns alone, in the map's coordinates
    keep = sort!(unique!(Int[c for k in selected for c in (wi[k] > 0 ? (column[k], column[k] + 1) :
        wi[k] < 0 ? (column[k] - 1, column[k]) : (column[k],))]))
    at = zeros(Int, size(right, 2))
    at[keep] .= eachindex(keep)
    column .= [c == 0 ? 0 : at[c] for c in column]
    return (; values, norm1, scale, selected, conditions = chosen.conditions, bounds = chosen.bounds,
        unresolved = chosen.unresolved, reach, tested = chosen.tested, column, rung = rung[],
        right = right[:, keep] .* scale, left = left[:, keep] ./ scale)
end

# The upper Hessenberg form of the balanced map `M`, which it overwrites,
# a unitary similarity of it, as the host's eigensolve reduces it first.
function hessenbergform!(M::Matrix{Float64}, ilo::Int, ihi::Int)
    LAPACK.gehrd!(ilo, ihi, M)
    return triu!(M, -1)
end

# The radius of a circle about zero which holds every multiplier of the
# map `H`, an upper Hessenberg form of it, of magnitude at most `small`,
# in every map within `error` of it by the 2-norm, from those with the
# magnitudes `magnitudes`, or infinity where no circle below `stop` is
# found to. The eigenvalues of a matrix move continuously with it, and
# one of `H + E`, `norm(E) <= error`, on the circle at `r` would make the
# smallest singular value of `z*I - H` at most `error` there, so a circle
# on which every such value exceeds `error` holds as many of every such
# map as of `H` within it (the pseudospectra of Trefethen and Embree,
# Spectra and Pseudospectra, 2005): the error of a non-normal map's
# multipliers is held by this, where a first-order bound, of the norm of
# the error over a multiplier's condition, does not hold a defective one,
# or a cluster of them. The singular value on the circle at `r` is at
# most `r - small`, its distance from a multiplier of magnitude `small`,
# so no circle within `small + safety*error` can be taken: the radii
# tried, in increasing order, are those doubling from twice that, on
# whose circle the margin below is positive for a normal map, and the
# geometric means of successive magnitudes above `small`, each farther
# than `safety*error` from every magnitude, at whose circle the singular
# value is at most that distance. The smallest singular value at a point is
# estimated by `iterations` steps of inverse iteration on `z*I - H`,
# continued from the previous point's vector, an estimate from above,
# which is taken over `safety` and less `error`: the singular value
# changes by at most the distance between points, so that the circle is
# held by points that far apart, its upper half alone, a real map's
# singular values being the same at conjugate points. A circle with a
# point whose value does not exceed `error` is not taken, nor one which
# needs more than `points` points, and the search goes on to the next.
function certifiedradius(H::Matrix{Float64}, magnitudes::Vector{Float64}, small::Float64, error::Float64,
        stop::Float64; safety::Real = 2, iterations::Integer = 2, points::Integer = 512)
    n = size(H, 1)
    iszero(error) && return small
    lower = 2*(small + safety*error)
    above = sort!(unique!(filter(>(small), magnitudes)))
    radii = Float64[]
    r = lower
    while r < stop
        push!(radii, r)
        r *= 2
    end
    for (a, b) in zip(vcat(small, above), above)
        r = a > 0 ? sqrt(a*b) : b/2
        lower <= r < stop && push!(radii, r)
    end
    filter!(r -> all(m -> abs(m - r) > safety*error, magnitudes), sort!(unique!(radii)))
    F = UpperHessenberg(H)
    x = fill(complex(1/sqrt(n)), n)
    row = zeros(ComplexF64, 1, n)
    for r in radii
        theta, held, taken = 0.0, true, 0
        while theta <= pi
            taken += 1
            if taken > points
                held = false
                break
            end
            z = r*cis(theta)
            # inverse iteration on inv(z I - H) inv(z I - H)': the norm of
            # its image of a unit vector is at most the inverse square of
            # the smallest singular value
            growth = 0.0
            for _ in 1:iterations
                row .= transpose(conj.(x))
                rdiv!(row, F; shift = -z)
                x .= conj.(vec(row))
                ldiv!(F, x; shift = -z)
                growth = norm(x)
                x ./= growth
            end
            # (H - z I) has the singular values of z I - H
            margin = 1/(safety*sqrt(growth)) - error
            if !(margin > 0)
                held = false
                break
            end
            theta += margin >= 2r ? 2pi : 2*asin(margin/(2r))
        end
        held && return r
    end
    return Inf
end

# The choice of `mapeigen!` from the multipliers `values` of the balanced
# map and the function `vectors` giving the vectors of some (see
# `mapspectrum!`), in the balanced coordinates; nothing where `vectors`
# gives none. A multiplier with right and left vectors `v` and `u` has the
# first-order error `u' E v/(u' v)` under an error `E` of the map: the
# eigensolve's is bounded by its norm, `eps*norm1`, over the condition,
# and the formed map's, `formed`, known entry by entry, by
# `|u|' formed |v|/|u' v|`, which weighs each entry by the vectors'
# parts there, so that an error in coordinates a mode does not reach
# does not count against it. The multiplier is resolved where the two
# together are under `tol` of it.
function mapchoose(values::Vector{ComplexF64}, vectors, norm1::Float64, nev::Int,
        formed::Union{Nothing,Matrix{Float64}}, tol::Float64)
    n = length(values)
    wi = imag.(values)
    zerobound = eps()*norm1
    order = sortperm(abs.(values); rev = true)
    unresolved = sum(z -> abs(z) <= zerobound, values; init = 0)
    # the largest magnitude a tested unresolved multiplier can have within
    # its bound (those within the eigensolve's error of zero are held by
    # `mapeigen!`)
    reach = 0.0
    right, left, column = zeros(n, 0), zeros(n, 0), zeros(Int, n)
    selected, conditions, bounds = Int[], Float64[], Float64[]
    next, tested, chunk = 1, 0, 0
    while length(selected) < nev && next <= n && abs(values[order[next]]) > zerobound
        # The vectors of the next multipliers, as many as are still
        # wanted, and twice the last chunk's where that held too few: a
        # map most of whose multipliers fail forms them in a few calls,
        # and one whose largest pass forms no more than it returns.
        chunk = max(min(nev - length(selected), n), 2chunk)
        stop = next
        while stop < min(n, next + chunk - 1) && abs(values[order[stop + 1]]) > zerobound
            stop += 1
        end
        batch = order[next:stop]
        # the vectors not yet formed: a pair's two share theirs
        new = filter(k -> column[k] == 0, batch)
        if !isempty(new)
            formedvectors = vectors(new)
            isnothing(formedvectors) && return nothing
            R, L, at = formedvectors
            for (k, c) in at
                column[k] = size(right, 2) + c
            end
            right, left = hcat(right, R), hcat(left, L)
        end
        # the chunk's inner products, conditions and the formed map's
        # part of their bounds, `|u|' formed |v|` of each, at once
        m = length(batch)
        inner, condition = zeros(m), zeros(m)
        sizesright, sizesleft = zeros(n, m), zeros(n, m)
        for (i, k) in enumerate(batch)
            v, u = eigenvector(right, k, column, wi), eigenvector(left, k, column, wi)
            inner[i] = abs(innerproduct(u, v))
            condition[i] = inner[i]/(norm(u)*norm(v))
            sizesright[:, i] .= abs.(v)
            sizesleft[:, i] .= abs.(u)
        end
        entries = isnothing(formed) ? zeros(m) : vec(sum(sizesleft .* (formed*sizesright); dims = 1))
        # tested in turn, until as many as are wanted pass
        for (i, k) in enumerate(batch)
            length(selected) < nev || break
            next += 1
            tested += 1
            bound = (zerobound/condition[i] + entries[i]/inner[i])/abs(values[k])
            if bound < tol
                push!(selected, k); push!(conditions, condition[i]); push!(bounds, bound)
            else
                unresolved += 1
                reach = max(reach, abs(values[k])*(1 + bound))
            end
        end
    end
    return (; values, selected, conditions, bounds, unresolved, reach, tested, column, right, left)
end

# The multipliers of the balanced map `M`, which it overwrites, a
# function giving the right and left vectors of chosen ones, as `vectors`
# below does, and an upper Hessenberg form of the map, on the host: the
# Schur form, as geevx forms it, and the vectors of the chosen ones alone,
# of the Schur form by back substitution and carried back through its
# vectors, where geevx forms every one, and `Ref(:schur)`, the rung. A
# device's (CUDA extension) takes every right vector, the left ones from
# their inverse or from the transposed map's, gives nothing where those
# fail, and no form.
function mapspectrum!(M::Matrix{Float64}, ilo::Int, ihi::Int, ::Backend)
    n = size(M, 1)
    _, tau = LAPACK.gehrd!(ilo, ihi, M)
    T = triu(M, -1)
    LAPACK.orghr!(ilo, ihi, M, tau)
    _, Z, values = LAPACK.hseqr!('S', 'V', ilo, ihi, T, M)
    wi = imag.(values)
    # The right and left vectors of the multipliers `ks` and of their
    # pairs' partners, as LAPACK holds them, and the column of each one
    # formed, `k => c`.
    function vectors(ks)
        select = zeros(BlasInt, n)
        select[ks] .= 1
        yl, yr = schurvectors!(select, T, wi)
        at, c = Pair{Int,Int}[], 1
        for k in 1:n
            select[k] == 0 && continue
            push!(at, k => c)
            wi[k] == 0 || push!(at, k + 1 => c + 1)
            c += wi[k] == 0 ? 1 : 2
        end
        return Z*yr, Z*yl, at
    end
    return values, vectors, T, Ref(:schur)
end

# the vector of the eigenvalue `k` from the columns of `X` at `c[k]`, as
# LAPACK holds them: those of a complex pair are the columns of its real
# and imaginary parts, the second's conjugate the first's
eigenvector(X, k, c, wi) = wi[k] > 0 ? complex.(view(X, :, c[k]), view(X, :, c[k + 1])) :
    wi[k] < 0 ? complex.(view(X, :, c[k - 1]), .-view(X, :, c[k])) : complex.(view(X, :, c[k]))

# The left and right vectors of the eigenvalues `select` marks of the
# quasi-triangular Schur form `T`, by back substitution (LAPACK's dtrevc),
# as LAPACK holds them; `select` is left marking a pair's first.
function schurvectors!(select::Vector{BlasInt}, T::Matrix{Float64}, wi::Vector{Float64})
    n = size(T, 1)
    mm = sum(k -> select[k] == 0 ? 0 : wi[k] == 0 ? 1 : 2, 1:n; init = 0)
    VL, VR = zeros(n, mm), zeros(n, mm)
    m, info, work = Ref{BlasInt}(0), Ref{BlasInt}(0), zeros(3n)
    ccall((LinearAlgebra.BLAS.@blasfunc(dtrevc_), LinearAlgebra.LAPACK.liblapack), Cvoid,
        (Ref{UInt8}, Ref{UInt8}, Ptr{BlasInt}, Ref{BlasInt}, Ptr{Float64}, Ref{BlasInt}, Ptr{Float64},
         Ref{BlasInt}, Ptr{Float64}, Ref{BlasInt}, Ref{BlasInt}, Ref{BlasInt}, Ptr{Float64}, Ref{BlasInt},
         Clong, Clong),
        'B', 'S', select, n, T, max(1, n), VL, max(1, n), VR, max(1, n), mm, m, work, info, 1, 1)
    LinearAlgebra.LAPACK.chklapackerror(info[])
    return VL[:, 1:m[]], VR[:, 1:m[]]
end

# the ranges of `1:n` in chunks of `width`, the last one shorter
chunkranges(n::Int, width::Int) = [j0:min(j0 + width - 1, n) for j0 in 1:width:n]

# `u' v`, a loop the first call of the map infers at once where `dot`
# infers its BLAS call
function innerproduct(u, v)
    s = zero(promote_type(eltype(u), eltype(v)))
    for i in eachindex(u, v)
        s += conj(u[i])*v[i]
    end
    return s
end
