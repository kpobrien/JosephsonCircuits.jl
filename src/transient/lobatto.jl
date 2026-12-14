# The three stage Lobatto IIIA collocation on the second order system. Its
# first stage is the state at the start of the step, so two stages are
# implicit, at the middle and at the end of the step, and the endpoint is
# the last stage, flux and rate: the rule is stiffly accurate. With `A`
# the implicit stages' block of the tableau and `alpha` their column on
# the first stage, the stage rates and accelerations from the stage
# increments `delta` of the flux are
#   V = A^{-1} delta/h - r v,
#   a = A^{-2} delta/h^2 - w v/h - r a_n,
# with `r = A^{-1} alpha` and `w = A^{-2} alpha + A^{-1} 1`, so that the
# stage equations are those of a two stage implicit rule of tableau `A`,
# with the right hand side `b_i + w_i C v/h + r_i (C a_n + G v)`.
# The capacitive current at the start, `C a_n`, is carried from the last
# step's end, `C a` of its last stage, a product with the capacitance and
# so in its range: a row without capacitance carries nothing from one
# step to the next. `A^{-1}` has the eigenvalues `mu = 3 ± i sqrt 3`, so
# with one frozen junction stiffness the two stages decouple into the
# complex system `(mu/h)^2 C + (mu/h) G + L + J*` and its conjugate, of
# which one is solved; that is a simplified Newton, converging linearly
# on the true residual. The complex matrix is the harmonic balance real
# Jacobian plan's assembly of the real part on its pattern, plus a
# constant imaginary part on the same pattern.

"""
    LobattoIIIA()

The stepping rule of [`transientsolve`](@ref) and of the period map of
[`Monodromy`](@ref): the three stage Lobatto IIIA collocation on the
flux and its rate, fourth order, A-stable, stiffly accurate and free of
numerical damping. Its stability function is the (2,2) Padé
approximant, so a resolved lossless oscillation keeps its amplitude, a
resonance at the angular frequency `w` is warped by `(w dt)^4/720`,
where a second order rule's would be `(w dt)^2/12`, and the multiplier
of a step has a modulus above one exactly where the mode grows: a period
map stepped on it keeps the sign of every rate. Its first stage is the
state at the start of the step and its last the end, so two stages are
solved per step, together, by Newton on one complex factorization of the
stage matrix at a frozen junction stiffness, refreshed where the Newton
iteration drifts, and every equation of the circuit, the algebraic ones
included, holds at every reported time. The capacitive current `C a` of
the last stage is carried to the next step. A rate along a direction
with neither capacitance nor conductance, which no equation reads, is
taken from the fluxes, the derivative of the cubic through the last
step's start, this step's start and its stages, third order, and at the
first step after a start or a continuation, which has no last step, of
the quadratic through its start and stages, second order, so that the
step carries nothing along it from one step to the next; where a line's
port reaches such a direction its waves read the rate, which stays the
carried one, with the Newton tolerance of every step in it. A perfect
coupling, `|k| = 1`, constrains the fluxes of its nodes, which
every stage holds; the endpoint's rate and acceleration are corrected to
the constraint differentiated, first along the directions with neither
capacitance nor conductance it reaches, whose rate no equation reads,
so that every equation the stages met still holds; then along other
directions without capacitance, a node without capacitance or the
common mode of a capacitive island, so that the capacitive current the
step carries is untouched; and along node coordinates where it reaches
none. Nothing along the constraint grows out of its rounding.

The rule is not L-stable: a mode the step does not resolve, of a
leakage inductance or of a capacitance small beside the circuit's, is
not damped. A drive that switches on abruptly excites every fast mode
of the circuit, the leakage mode of a tightly coupled transformer among
them: ramp the drive over several steps or choose a step that resolves
the edge. A transformer coupled to the precision of the design is exact
with `k = ±1`.

It steps every element the transient takes, scattering and pumped blocks
and lines among them, batches of conditions, on the host and on a
device, by KLU, cuDSS or the batched LU, and records checkpoints, whose
replay carries the capacitive current. The tangent, the adjoint, the
sensitivities and the noise differentiate the steps exactly, the start's
capacitive current included: each step's linearized stage equations, the
real matrix of both stages at the step's recorded phases, are factorized
at the step and solved once for every direction, the adjoint's by the
transpose of the same matrix.
"""
struct LobattoIIIA <: AbstractTransientIntegrator end

# The coefficients of the Lobatto IIIA rule a step reads, for its two
# implicit stages, as column major tuples (see `entry`): the abscissae
# `c = (1/2, 1)`, the weights `b`, the block `A` of the tableau
# `[0 0 0; 5/24 1/3 -1/24; 1/6 2/3 1/6]` on those stages with its inverse
# and the square of that, which give the stage rates `(A^{-1} delta)/h`
# and accelerations from the stage increments `delta` of the flux;
# `ainvone` the weights `w` of the capacitive rate term `C v/h` of the
# right hand side; `force`, the weights `r` of the start's force
# `C a_n + G v` on the right hand side, the stage rates taking `-r v`;
# `predict`, the start of the next step's stages: the collocation
# polynomial of the step just taken, through the state and the stage
# increments, extrapolated to the new stage times and taken relative to
# the new state, as fixed coefficients on the increments; `previous`,
# the weights of the predictor's stages that give back the last stage
# increment of the step that formed it (see `AlgebraicRates`); and the
# eigenvalue `mu` of `A^{-1}` in the upper half plane with the entries
# of its transform `A^{-1} = T diag(mu, conj(mu)) T^{-1}`, `T`'s columns
# the eigenvector of `mu`, its last entry one, and its conjugate.
struct LobattoCoefficients
    c::NTuple{2,Float64}
    b::NTuple{2,Float64}
    a::NTuple{4,Float64}
    ainv::NTuple{4,Float64}
    ainv2::NTuple{4,Float64}
    ainvone::NTuple{2,Float64}
    predict::NTuple{4,Float64}
    force::NTuple{2,Float64}
    previous::NTuple{2,Float64}
    mu::ComplexF64
    t11::ComplexF64
    t21::ComplexF64
    tinv11::ComplexF64
    tinv12::ComplexF64
end

# the coefficients are exact but for those of the eigenvalue and the
# transform, which are the floating point eigen decomposition's, within a
# few rounding errors of `mu = 3 + i sqrt 3`, `T[1, 1] = (1 - i sqrt 3)/8`,
# `T^{-1}[1, 1] = 4i/sqrt 3` and `T^{-1}[1, 2] = 1/2 - i/(2 sqrt 3)`
lobattocoefficients() = LobattoCoefficients((1/2, 1.0), (2/3, 1/6), (1/3, 2/3, -1/24, 1/6), (2.0, -8.0, 0.5, 4.0),
    (0.0, -48.0, 3.0, 12.0), (3.0, -12.0), (-3.0, -8.0, 2.0, 5.0), (0.5, -1.0), (8.0, -3.0),
    ComplexF64(3.0, 1.732050807568877), ComplexF64(0.12500000000000003, -0.2165063509461097), ComplexF64(1.0, -0.0),
    ComplexF64(-0.0, 2.3094010767585025), ComplexF64(0.5, -0.28867513459481287))
stagecount(::LobattoCoefficients) = 2
complexeigenvalue(tab::LobattoCoefficients) = tab.mu
endpointweights(tab::LobattoCoefficients) = (0.0, 1.0), (entry(tab.ainv, 2, 1), entry(tab.ainv, 2, 2))
startcolumn(tab::LobattoCoefficients) = ntuple(i -> sum(entry(tab.a, i, j)*tab.force[j] for j in 1:2), 2)
startweight(tab::LobattoCoefficients) = startcolumn(tab)[2]
startrateweights(tab::LobattoCoefficients) = tab.force

rulecoefficients(::LobattoIIIA) = lobattocoefficients()
orderof(::LobattoIIIA) = 4

# the endpoint of a Lobatto IIIA step, the last stage: its flux, and its
# rate `(A^{-1} delta)_2/h - r_2 v`, which the rate at the start enters
function stependpoint!(xend, x, v, delta, tab::LobattoCoefficients, h)
    d1, d2 = stage(delta, 1), stage(delta, 2)
    xend .= x .+ d2
    a1, a2, r = entry(tab.ainv, 2, 1)/h, entry(tab.ainv, 2, 2)/h, tab.force[2]
    v .= a1 .* d1 .+ a2 .* d2 .- r .* v
    return nothing
end

# The algebraic directions of the circuit, along which neither
# capacitance nor conductance acts and no equation reads the rate (the
# problem's `directions`, of disjoint supports, but for those a line's
# port reaches, whose waves read the rate), on a backend: their unit
# vectors as the columns of `Z`, its transpose, and the work of their
# coordinates, `(ncolumns, size(Z, 2))`. The rule would carry the rate
# along them from step to step with a multiplier of one, and with it an
# inconsistent start, the Newton tolerance and the rounding of every
# step; the endpoint instead takes the rate there from the fluxes, the
# derivative at the end of the step of the cubic through the flux of the
# last step's start, this step's start and its two stages,
#   (d_{n-1}/6 - 16 d_1/3 + 7 d_2/2)/h,
# `d_{n-1}` the last step's last stage increment, third order and carrying
# nothing of the rates before; the first step, which has no last step,
# takes the quadratic through the start and the stages, `(3 d_2 - 4
# d_1)/h`.
struct AlgebraicRates{S, W}
    Z::S
    Zt::S
    work::W
end

# whether each row of `A` holds an entry other than zero
function occupiedrows(A::SparseMatrixCSC)
    occupied = falses(size(A, 1))
    for (r, v) in zip(rowvals(A), nonzeros(A))
        iszero(v) || (occupied[r] = true)
    end
    return occupied
end

function algebraicrates(p::TransientProblem, lineinjection::SparseMatrixCSC, ncolumns::Int, backend)
    lined = occupiedrows(lineinjection)
    D = p.directions[:, [!any(lined[rowvals(p.directions)[nzrange(p.directions, k)]]) for k in axes(p.directions, 2)]]
    scale = [1/norm(view(nonzeros(D), nzrange(D, k))) for k in axes(D, 2)]
    Z = D*Diagonal(scale)
    return AlgebraicRates(devicesparse(Z, backend), devicesparse(sparse(transpose(Z)), backend),
        backendzeros(backend, Float64, size(Z, 2), size(Z, 2) == 0 ? 0 : ncolumns))
end

# the step's weights of its stages and of the last step's last stage
# increment in the rate along the algebraic directions (see
# `AlgebraicRates`), the first step's without the last
nullweights(first::Bool, h) = first ? (-4/h, 3/h, 0.0) : (-16/(3h), 7/(2h), 1/(6h))

# the last stage increment of the step that left the predictor
# `lastdelta`, into `prev` (see `hostendpoint!`), where the circuit has
# algebraic directions
function previousincrement!(prev, lastdelta, tab::LobattoCoefficients, ar::AlgebraicRates)
    size(ar.Z, 2) == 0 && return prev
    prev .= tab.previous[1] .* stage(lastdelta, 1) .+ tab.previous[2] .* stage(lastdelta, 2)
    return prev
end

# The endpoint's rate `v` along the algebraic directions replaced by the
# cubic's (see `AlgebraicRates`), from the stage increments `delta` and
# the last step's last stage increment `prev`, read unless `first`.
# `work` is of the size of `v`.
function nullrate!(v, delta, prev, first::Bool, h, ar::AlgebraicRates, work)
    size(ar.Z, 2) == 0 && return v
    w1, w2, w0 = nullweights(first, h)
    if first
        work .= w1 .* stage(delta, 1) .+ w2 .* stage(delta, 2) .- v
    else
        work .= w0 .* prev .+ w1 .* stage(delta, 1) .+ w2 .* stage(delta, 2) .- v
    end
    c = view(ar.work, :, 1:size(v, 2))
    stepmul!(c, ar.Zt, work)
    stepmul!(work, ar.Z, c)
    v .+= work
    return v
end

# the transpose of `nullrate!` on the cotangent `vbar` of the rate after
# it: its part along the algebraic directions into `null`, which the
# stages take, and the rest left in `vbar`
function nullratetranspose!(vbar, null, ar::AlgebraicRates)
    size(ar.Z, 2) == 0 && return null
    c = view(ar.work, :, 1:size(vbar, 2))
    stepmul!(c, ar.Zt, vbar)
    stepmul!(null, ar.Z, c)
    vbar .-= null
    return null
end

# The capacitive current at the end of a Lobatto IIIA step into `ca`,
# from the stage increments `delta`, the rate `v` and the capacitive
# current `ca` at its start: `C a` of the last stage, `C (A^{-2} delta)_2
# /h^2 - w_2 C v/h - r_2 C a_n`, with `accel` the work for the bracket.
# The bracket is corrected to the perfect couplings' constraints (see
# `CoupledPivots`). Taken before the endpoint replaces
# the rate. `work`, of the size of `ca`, holds the product on a device.
function carriedforce!(ca, accel, C, v, delta, tab::LobattoCoefficients, h, pivots, work)
    d1, d2 = stage(delta, 1), stage(delta, 2)
    b1, b2, w = entry(tab.ainv2, 2, 1)/h^2, entry(tab.ainv2, 2, 2)/h^2, tab.ainvone[2]/h
    accel .= b1 .* d1 .+ b2 .* d2 .- w .* v
    pivotsread!(accel, pivots)
    r = tab.force[2]
    ca .*= -r
    stepmuladd!(ca, C, accel, 1.0, work)
    return ca
end
function carriedforce!(ca, accel, C::DeviceValuedSparseMatrix, v, delta, tab::LobattoCoefficients, h, pivots, work)
    d1, d2 = stage(delta, 1), stage(delta, 2)
    b1, b2, w = entry(tab.ainv2, 2, 1)/h^2, entry(tab.ainv2, 2, 2)/h^2, tab.ainvone[2]/h
    accel .= b1 .* d1 .+ b2 .* d2 .- w .* v
    pivotsread!(accel, pivots)
    return stepmulshift!(ca, C, accel, ca, -tab.force[2])
end

# The range of a problem's capacitance matrix, as what its orthogonal
# projection removes: the rows without capacitance, which it zeroes, and
# the capacitive islands, the groups of nodes capacitors tie to each
# other and none ties to ground, from which it removes the mean. A
# symmetric capacitance matrix, a weighted Laplacian plus the
# capacitances to ground, has no other null vectors. The rows and the
# islands are the problem's inertialess subnetworks, of one unknown and
# of several, so that the capacitive current a step carries and the
# equations the classification holds without a rate are told apart by
# one reading of the circuit, its capacitors' (see
# `transientclassification`); a capacitance to ground however small
# grounds its group, and a step whose matrix does not resolve a group is
# refused (`checkstage`).
struct CapacitiveRange
    zero::Vector{Int}
    islands::Vector{Vector{Int}}
end

capacitiverange(p::TransientProblem) =
    CapacitiveRange([only(z) for z in p.inertialess if length(z) == 1], [z for z in p.inertialess if length(z) > 1])

# the columns of `y` projected onto the range of the capacitance, on
# the host: a start's, once a solve
function rangeproject!(y::AbstractMatrix, cr::CapacitiveRange)
    y isa Array && return hostrangeproject!(y, cr)
    copyto!(y, hostrangeproject!(Array(y), cr))
    return y
end

function hostrangeproject!(y::Matrix, cr::CapacitiveRange)
    y[cr.zero, :] .= 0
    for island in cr.islands, j in axes(y, 2)
        m = sum(y[i, j] for i in island)/length(island)
        for i in island
            y[i, j] -= m
        end
    end
    return y
end

# The capacitive current at the start of a Lobatto IIIA record, `C a`
# of the start's equations: their residual `b - G v - L x - J(x)` at
# the state `x`, `v` of every condition, the drives `b` at `t`, projected
# onto the range of the capacitance. The check of the start holds the
# residual off that range to the step's tolerances; the projection keeps
# it from being carried.
function startforce!(st, t)
    sys = st.sys
    pivotsread!(st.v, st.pivots)
    # the lines read through the column before the start, as the stepper
    # reads the endpoint of a step, so that a solve continued from a state
    # reads its start as the solve which left it read its end
    accepted = st.accepted
    st.accepted = accepted - 1
    batchdrivecurrent!(st.ca, st, t)
    st.accepted = accepted
    nj = length(sys.lmolj)
    if nj > 0
        phi = similar(st.x, nj, size(st.x, 2))
        stepmul!(phi, sys.RJ, st.x)
        current = relationinto!(similar(phi), sys.relations, phi)
        current .*= sys.lmolj
        stepmuladd!(st.ca, sys.RJt, current, -1.0, st.b1)
    end
    stepmuladd!(st.ca, sys.G, st.v, -1.0, st.b1)
    stepmuladd!(st.ca, sys.L, st.x, -1.0, st.b1)
    rangeproject!(st.ca, st.range)
    return st
end

# the recorded initial flux and rate on the backend of `like`, and the
# junction phases of the flux
function startstate(sys, sol, like)
    N = size(sol.initialflux, 2)
    x0, v0 = similar(like, size(like, 1), N), similar(like, size(like, 1), N)
    copyto!(x0, sol.initialflux)
    copyto!(v0, sol.initialrate)
    phi0 = similar(like, length(sys.lmolj), N)
    stepmul!(phi0, sys.RJ, x0)
    return x0, v0, phi0
end

# The capacitive current at the start of a Lobatto IIIA tangent, the
# start's linearized: the residual of the start's equations along the
# initial perturbation, `db - G dv - (L + J'(x)) dx` with the junctions'
# slopes at the recorded initial state and the direction's current and
# the lines' forced currents at the start, read from the history at the
# solve's step as the solve's start force is, and the components'
# forcing `-(dG v + dL x + dJ f)` at the recorded initial state,
# projected onto the range of the capacitance as the solve's is. The
# perfect couplings' multipliers are read with the lines' currents the
# initial perturbation forces at the start (see `TangentInitial`).
function tangentstart!(w, sol, initial)
    sys = w.sys
    n, N, ndir = size(w.dx, 1), w.N, w.ndir
    fill!(w.stagecurrent, 0)
    addtargetcurrents!(w.stagecurrent, w.selector, view(w.dI, :, 1, :), 1.0)
    stepmul!(w.stageinjection, w.injection, w.stagecurrent)
    reshape(w.dca, n, ndir, N) .= reshape(w.stageinjection, n, ndir, 1)
    if size(w.dwaves, 1) > 0
        tangentlineread!(w, first(sol.times), lineprehistory(sys.problem, sys.h) - 1)
        stepmuladd!(w.dca, sys.lineinjection, w.ddlinevalues, 1.0, w.work)
    end
    readforced = readingforced(w, initial)
    pivotsread!(w.dv, w.pivots)
    x0, v0, phi0 = startstate(sys, sol, w.dx)
    batchjunctionproduct!(w.work, sys, phi0, w.dx, w.jwork, w.dwork)
    w.dca .-= w.work
    stepmuladd!(w.dca, sys.G, w.dv, -1.0, w.work)
    stepmuladd!(w.dca, sys.L, w.dx, -1.0, w.work)
    isnothing(w.perturbation) || startforcing!(w.dca, w.perturbation, w.pwork, sys, x0, v0)
    startreadingtangent!(w, sol, readforced)
    rangeproject!(w.dca, w.range)
    return w
end

# The lines' currents the start's reading of the perfect couplings'
# multipliers reads beyond those the start force reads, `(port, column)`
# on the host: the currents the initial perturbation forces at the start
# less those read from the history at the solve's step, which
# `ddlinevalues` holds; nothing where the two are one, the forced
# currents not given, or without such a coupling.
function readingforced(w, initial)
    pr = w.sys.projection
    (isnothing(pr) || size(pr.start.map, 2) == 0 || size(initial.forced, 3) == 0) && return nothing
    nl2, ndir, N = size(initial.forced, 1), w.ndir, w.N
    forced = zeros(nl2, ndir*N)
    for j in 1:N
        view(forced, :, (j - 1)*ndir + 1:j*ndir) .= conditionslice(initial.forced, j)
    end
    return forced .- Array(w.ddlinevalues)
end

# The tangent of the start's reading of the perfect couplings'
# multipliers (see `startmultipliers!`), on the host: the reading holds
# `rows*r = 0` with `r = G v + L x + J(x) - b`, whose index three rows,
# `g' H C^+`, move with the capacitance, `d(rows)*r = rows*dC*a0` with
# `a0 = -C^+ r` the acceleration at the start, from the bordered
# capacitance the rows were formed with and the drive the start read the
# multipliers with, which the solution keeps (`initialdrive`); the
# islands' rows the capacitance does not reach. So the
# multipliers move by `-map*rows*(dr + dC a0)`, `dr` the perturbation of
# the residual, `-dca` before the range projection with the lines'
# currents `readforced` the reading reads beyond the start force's
# (see `readingforced`), and the capacitive current by `-L` times that.
# Nothing without such a coupling.
function startreadingtangent!(w, sol, readforced)
    sys = w.sys
    p = sys.problem
    pr = sys.projection
    (isnothing(pr) || size(pr.start.map, 2) == 0) && return w
    n, N, ndir = size(w.dx, 1), w.N, w.ndir
    dca = Array(w.dca)
    g = -dca
    isnothing(readforced) || (g .-= hostsparse(sys.lineinjection)*readforced)
    cp = w.perturbation
    if !isnothing(cp) && cp.states && !isnothing(pr.bordered)
        g .+= hostmatrix(cp.forcing.hdC*readingacceleration(sys, sol, N), n, ndir*N)
    end
    delta = pr.start.map*(pr.start.rows*g)
    dx = Array(w.dx)
    dx .-= delta
    copyto!(w.dx, dx)
    dca .+= p.L*delta
    copyto!(w.dca, dca)
    return w
end

# The acceleration at the start of every condition the reading of the
# perfect couplings' multipliers was formed with, `-C^+ r` from the
# bordered capacitance and the residual `r` of the start's equations at
# the recorded initial state under the drive the reading read
# (`initialdrive`), over the nodes, `(state, condition)` on the host.
function readingacceleration(sys, sol, N::Int)
    p, F = sys.problem, sys.projection.bordered
    n, nn = length(p), p.Nnodal
    ni = size(F, 1) - nn
    x0, v0 = hostmatrix(sol.initialflux, n, N), hostmatrix(sol.initialrate, n, N)
    b0 = hostmatrix(sol.initialdrive, n, N)
    hr = isnothing(p.relations) ? emptyrelations(zeros(0)) : hostrelations(p.relations)
    a0 = zeros(n, N)
    for j in 1:N
        x, v = view(x0, :, j), view(v0, :, j)
        r = p.G*v .+ p.L*x .+ transpose(p.RJ)*(p.lmolj .* relationat(hr, p.RJ*x)) .- view(b0, :, j)
        a0[1:nn, j] .= .-(F \ vcat(r[1:nn], zeros(ni)))[1:nn]
    end
    return a0
end

# the components' forcing of the start's equations at the recorded
# initial state added to `dca`, `(n, ncomponents N)`
function startforcing!(dca, cp, pw, sys, x0, v0)
    st = cp.forcing
    fill!(pw.F, 0)
    if cp.states
        stepmul!(pw.work, st.dG, v0); pw.F .-= pw.work
        stepmul!(pw.work, st.dL, x0); pw.F .-= pw.work
    end
    stepmul!(pw.f, sys.RJ, x0)
    relationinto!(pw.f, sys.relations, copy(pw.f))
    stepmul!(pw.work, st.dJ, pw.f); pw.F .-= pw.work
    dca .+= reshape(pw.F, size(dca)...)
    return dca
end

# The components' forcing of the capacitive current a Lobatto IIIA step
# carries, `dC` times the acceleration bracket of the last stage the
# capacitance multiplies (see `carriedforce!`), at the recorded state,
# corrected to the perfect couplings' constraints, added to `dca`; `pw.a`
# holds the last stage's bracket.
function carriedforcing!(dca, cp, pw, pivots)
    cp.states || return dca
    copyto!(pw.X, pw.a)
    pivotsread!(pw.X, pivots)
    stepmul!(pw.work, cp.forcing.dC, pw.X)
    dca .+= reshape(pw.work, size(dca)...)
    return dca
end

# The perfect couplings' constraints on the node fluxes, `H x = 0` (see
# `couplingconstraints`), imposed on a rate or an acceleration `y` by the
# correction `y - B (H B)^-1 H y`: the rows `P` it changes, the support of
# `B`, and the map `D = (I - B (H B)^-1 H)[P, :]` from all the node
# rates, `(length(P), n)`, which reads its own rows too. The stage
# equations hold the constraint on the fluxes at every stage, so the
# correction only moves the error the endpoint leaves in `H y`, of the
# cubic along an algebraic direction (see `AlgebraicRates`) and of the
# rounding, which the step would otherwise carry with a multiplier of
# one. The columns of `B` are taken first among the algebraic directions
# over the nodes the constraints reach (see `AlgebraicRates`), whose
# rates enter no equation, so that the correction leaves every row the
# stages met, a node with a conductance and no capacitance among them,
# as it was, and the error it moves is the cubic's own; then in the rest
# of the null space of the capacitance, the unit vectors of its empty
# rows and the indicators of its islands (see `capacitiverange`), so
# that the capacitive current `C y` the step carries is untouched, where
# the constraints reach only a node whose rate the equations determine,
# whose `H y` then holds the rounding alone; the rest of the
# constraints' rank, of combinations whose nodes all have capacitance,
# takes node coordinates. Each set is chosen by a pivoted QR of `H`
# along it with the range of `H B` taken out, at one tolerance against
# `H`'s largest pivot.
struct CoupledPivots{V, S, W}
    P::V
    D::S
    Dt::S
    work::W
    product::W
end

# the pivots on a backend: their rows, the map and its transpose, and
# the work of the products, the reads' `(length(P), ncolumns)`, the
# transpose's `(n, ncolumns)` on a device
function CoupledPivots(P::Vector{Int}, D::SparseMatrixCSC, ncolumns::Int, backend)
    r, n = size(D)
    host = backend isa CPU
    return CoupledPivots(tobackend(backend, P), devicesparse(D, backend), devicesparse(sparse(transpose(D)), backend),
        backendzeros(backend, Float64, r, ncolumns), backendzeros(backend, Float64, host ? 0 : n, host ? 0 : ncolumns))
end
CoupledPivots(n::Int, backend) = CoupledPivots(Int[], spzeros(0, n), 0, backend)

function coupledpivots(p::TransientProblem, ncolumns::Int, backend; rtol::Float64 = 1e-12)
    n, nn = length(p), p.Nnodal
    size(p.couplednull, 2) == 0 && return CoupledPivots(n, backend)
    H = Matrix(couplingconstraints(p, p.L)[:, 1:nn])
    # the algebraic directions over the nodes, whose rates enter no
    # equation; the null space of the capacitance over the nodes, the unit
    # vectors of its empty rows and the indicators of its islands; and the
    # node coordinates
    A = p.directions[1:nn, [k for k in axes(p.directions, 2) if all(<=(nn), rowvals(p.directions)[nzrange(p.directions, k)])]]
    A = Matrix(A)*Diagonal([1/norm(c) for c in eachcol(A)])
    cr = capacitiverange(p)
    columns = vcat([[i] for i in cr.zero if i <= nn], [island for island in cr.islands if all(<=(nn), island)])
    N = zeros(nn, length(columns))
    for (k, c) in enumerate(columns)
        N[c, k] .= 1/sqrt(length(c))
    end
    # the columns of the correction, of each set in turn for the rank the
    # last left, by a pivoted QR of `H` along the set with the range of
    # `H B` taken out
    d = abs.(diag(qr(H, ColumnNorm()).R))
    tol = rtol*maximum(d; init = 0.0)
    r = count(>(tol), d)
    B = zeros(nn, 0)
    for S in (A, N, Matrix(1.0I, nn, nn))
        (size(B, 2) < r && size(S, 2) > 0) || continue
        Q = size(B, 2) == 0 ? zeros(size(H, 1), 0) : Matrix(qr(H*B).Q)[:, 1:size(B, 2)]
        HS = H*S
        F = qr(HS - Q*(transpose(Q)*HS), ColumnNorm())
        k = min(count(>(tol), abs.(diag(F.R))), r - size(B, 2))
        B = hcat(B, S[:, F.p[1:k]])
    end
    P = findall(vec(any(!iszero, B; dims = 2)))
    D = (I - B*((H*B) \ H))[P, :]
    D[abs.(D) .< rtol*maximum(abs, D; init = 0.0)] .= 0
    Dn = spzeros(length(P), n)
    Dn[:, 1:nn] .= sparse(D)
    dropzeros!(Dn)
    return CoupledPivots(P, Dn, ncolumns, backend)
end

# the columns of `y` corrected to the perfect couplings' constraints (see
# `CoupledPivots`), `y` of at most as many columns as the work
function pivotsread!(y::AbstractMatrix, cp::CoupledPivots)
    isempty(cp.P) && return y
    work = view(cp.work, :, 1:size(y, 2))
    stepmul!(work, cp.D, y)
    view(y, cp.P, :) .= work
    return y
end

# the transpose of `pivotsread!` on the columns of `y`: the pivots' rows
# cleared and carried through `D'` to the rows `D` reads, theirs among
# them
function pivotstranspose!(y::AbstractMatrix, cp::CoupledPivots)
    isempty(cp.P) && return y
    work = view(cp.work, :, 1:size(y, 2))
    work .= view(y, cp.P, :)
    view(y, cp.P, :) .= 0
    stepmuladd!(y, cp.Dt, work, 1.0, size(cp.product, 1) == 0 ? nothing : view(cp.product, :, 1:size(y, 2)))
    return y
end

# The transpose of `tangentstart!` at the end of a Lobatto IIIA adjoint:
# the cotangent of the start's capacitive current, projected onto the
# range of the capacitance, and of the initial flux through the start's
# reading of the perfect couplings' multipliers (see
# `adjointreading!`), reaches the current at the first time, the lines'
# forced currents there, the initial flux through the stiffness and the
# junctions' slopes, the initial rate through the conductance, and the
# components' forcing of the start; then the pivots' correction of the
# initial rate, transposed. With `forcedreading` the reading reads the
# currents the lines force from the initial states' own histories, not
# from the history at the solve's step (see `readingforced`): the
# cotangent of those currents is returned, `(port, column)` on the host,
# and the lines' history at the solve's step keeps only the start force's
# read; else nothing.
function adjointstart!(w, sol, forcedreading::Bool)
    sys = w.sys
    q = rangeproject!(w.cabar, w.range)
    gbar = adjointreading!(w, sol, q)
    # the cotangent of the start's residual, less the reading's pull on it
    r = isnothing(gbar) ? q : q .- tobackend(sys.backend, gbar)
    stepmul!(w.targetwork, w.injectiont, r)
    ringadd!(w.ring, 1, w.targetwork, 1.0)
    forced = nothing
    if size(w.forcedbar, 1) > 0
        reads = !isnothing(gbar) && forcedreading
        adjointforced!(w, reads ? q : r)
        adjointlinescatter!(w, first(sol.times), lineprehistory(sys.problem, sys.h) - 1, 1.0)
        reads && (forced = .-(transpose(hostsparse(sys.lineinjection))*gbar))
    end
    q = r
    x0, v0, phi0 = startstate(sys, sol, w.xbar)
    batchjunctionproduct!(w.work, sys, phi0, q, w.jwork, w.dwork)
    w.xbar .-= w.work
    stepmuladd!(w.xbar, sys.Lt, q, -1.0, w.lmu)
    stepmuladd!(w.vbar, sys.Gt, q, -1.0, w.cmu)
    if !isnothing(w.perturbation)
        cp, pw = w.perturbation, w.pwork
        entries = cp.entries
        if cp.states
            contractentries!(w.sensd, entries.G, w.pcwork.G, v0, q, 1.0)
            contractentries!(w.sensd, entries.L, w.pcwork.L, x0, q, 1.0)
        end
        stepmul!(pw.f, sys.RJ, x0)
        relationinto!(pw.f, sys.relations, copy(pw.f))
        contractentries!(w.sensd, entries.J, w.pcwork.J, pw.f, q, 1.0)
    end
    pivotstranspose!(w.vbar, w.pivots)
    return forced
end

# The transpose of `startreadingtangent!`, on the host: the reading moves
# the initial flux by `-delta` and the start's capacitive current by
# `L delta`, `delta = map*rows*g`, `g` the negated residual of the
# start's equations before the range projection, with the lines'
# currents the reading reads and, along the components, `dC a0`. From
# the cotangents of the capacitive current after the reading, `q`
# projected, and of the flux the first step starts from, `xbar`, the
# cotangent of `g`, `rows'*map'*(L' q - xbar)`, returned, contracted
# with the components' `dC a0` into the sensitivities; nothing without
# such a coupling.
function adjointreading!(w, sol, q)
    sys = w.sys
    p = sys.problem
    pr = sys.projection
    (isnothing(pr) || size(pr.start.map, 2) == 0) && return nothing
    n, N = length(p), w.N
    deltabar = transpose(p.L)*Array(q) .- Array(w.xbar)
    gbar = Matrix(transpose(pr.start.rows)*(transpose(pr.start.map)*deltabar))
    cp = w.perturbation
    if !isnothing(cp) && cp.states && !isnothing(pr.bordered)
        contractentries!(w.sensd, cp.entries.C, w.pcwork.C, tobackend(sys.backend, readingacceleration(sys, sol, N)),
            tobackend(sys.backend, gbar), 1.0)
    end
    return gbar
end

# The contraction of the components' forcing of the carried capacitive
# current (see `carriedforcing!`) against its cotangent `cabar`, `pw.a`
# holding the last stage's bracket.
function carriedcontract!(S, cp, pw, cw, cabar, pivots)
    cp.states || return S
    copyto!(pw.X, pw.a)
    pivotsread!(pw.X, pivots)
    contractentries!(S, cp.entries.C, cw.C, pw.X, cabar, -1.0)
    return S
end
