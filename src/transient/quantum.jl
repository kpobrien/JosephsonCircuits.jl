# Photon normalized temporal modes of a real power wave trace: the
# measurement weights of a set of modes over the positive frequency bins of
# a record, built with FFTW once, then applied and pulled back as matrix
# products on the backend.

"""
    TransientQuantumPlan

A finite-record, positive-frequency temporal-mode measurement. Rows of its
output are `(X1,P1,X2,P2,...)`, with `[X,P]=im` and vacuum variance `1/2`.
`coefficients[:,j]` specifies mode j in the positive-frequency Fourier basis,
whose bins are at the angular `frequencies`, `2pi*k/(N*dt)` in rad/s;
`gram` accounts for overlapping modes on the same port. `vacuum` and
`commutator` are the corresponding real covariance and commutator matrices.
`ports` are the port numbers of the modes and `rows` the row of each
port's trace, the ports in the order of their numbers. Numeric measurement weights live on
`backend`; metadata remain on the host. Storage is O(samples*modes).
Batch selected windows for long sliding records.
"""
struct TransientQuantumPlan{B,W}
    backend::B
    times::Vector{Float64}
    frequencies::Vector{Float64}
    ports::Vector{Int}
    rows::Vector{Int}
    coefficients::Matrix{ComplexF64}
    weights::W
    gram::Matrix{ComplexF64}
    vacuum::Matrix{Float64}
    commutator::Matrix{Float64}
    dt::Float64
end

function transientquantumgrid(times)
    ts, dt = uniformtimes(times)
    return ts, dt, 2pi .* collect(1:fld(length(ts)-1, 2)) ./ (length(ts)*dt)
end

"""
    transientquantumplan(problem, times, coefficients::AbstractMatrix;
        ports = the first port, backend = CPU())
    transientquantumplan(problem, times, frequencies::AbstractVector;
        ports = the first port, envelopes = nothing, backend = CPU(),
        supportrtol = sqrt(eps()))

Define photon-normalized temporal modes on a uniformly sampled half-open record
`[times[1], times[1]+length(times)*dt)`. Do not include the repeated right endpoint.
Each of `times` must lie on the uniform grid of their endpoints to `1e-6` of
its spacing; a solve saved with `saveevery` keeps its last time, so its record
is uniform when its step count is a multiple of `saveevery`.
For N samples the coefficient rows are Fourier bins `k=1:fld(N-1,2)` at
the angular frequencies `w=2pi*k/(N*dt)`; DC and a self-conjugate Nyquist
bin are excluded. Each coefficient column must have unit Euclidean norm.
Different columns may overlap.
`problem` is the [`TransientProblem`](@ref) whose traces the plan measures,
or a solution of it, and `ports` the port number each mode reads, which
the plan resolves to the row of the trace.

The frequency convenience form takes the angular frequencies `w` of the
modes in rad/s and creates bin-aligned monochromatic modes when
`envelopes=nothing`. Otherwise each column of `envelopes[sample,mode]` defines
`g(t)=envelope(t)*exp(-im*w*(t-times[1]))`; project it onto positive Fourier
bins and normalize the resulting coefficients. A mode whose projection holds
no more than `supportrtol` of its waveform's norm, as a pure DC envelope's
rounding does, is refused rather than normalized; the default keeps half
the digits of the mode. Supply enough RF bandwidth to
resolve the carrier and envelope. Frequencies must lie strictly below the
Nyquist frequency `pi/dt`.

A canonical bin has real physical power wave
`a(t)=sqrt(hbar*w/(N*dt))*(X*cos(w*(t-times[1]))+P*sin(w*(t-times[1])))`,
its phase taken from the first of `times`.
The readout includes the frequency-dependent `1/sqrt(hbar*w)` weighting before
combining bins. A resolved cosine of peak amplitude A in one full-record bin
has X=A*sqrt(N*dt/(hbar*w)), P=0 and mean photon number X^2/2.
The P convention is the negative of `imag(transientiq(...))` for that cosine's
classical phasor; `transientiq` and `transientdemodulate` return peak amplitudes.

Windows are finite-record mode definitions, not independent white-noise samples.
Use `gram`, `vacuum` and `commutator` when modes/windows overlap. The plan is
read-only after construction and has no mutable shared FFT workspace.
"""
Base.@nospecializeinfer function transientquantumplan(@nospecialize(problem), times,
        @nospecialize(coefficients::AbstractMatrix);
        ports = fill(porttargets(transientproblemof(problem))[1], size(coefficients, 2)),
        backend::Backend = CPU())
    # compiled once for a problem, a solution or a batch, and for any
    # coefficients, which are read as complex numbers on the host
    p = transientproblemof(problem)::TransientProblem
    ts, dt, ws = transientquantumgrid(times)
    c = ComplexF64.(Array(coefficients))::Matrix{ComplexF64}
    m = size(c, 2)
    size(c, 1) == length(ws) && m > 0 ||
        throw(DimensionMismatch("Incorrect positive-frequency coefficient shape."))
    length(ports) == m || throw(ArgumentError("Supply one port number per mode."))
    rows = portrows(p, ports)
    all(isfinite, c) && all(j->isapprox(sum(abs2, view(c, :, j)), 1; rtol = 1e-10), 1:m) ||
        throw(ArgumentError("Each temporal-mode column must be finite and have unit norm."))
    n = length(ts)
    weights = zeros(n, 2m)
    spectrum = zeros(ComplexF64, n)
    for j in 1:m
        fill!(spectrum, 0)
        spectrum[2:(length(ws)+1)] .= conj.(c[:, j]) ./ sqrt.(reduced_planck_constant .* ws)
        # Unnormalized inverse FFT has the positive exponent extracting a_k.
        w = FFTW.bfft(spectrum) .* (2dt/sqrt(n*dt))
        weights[:, 2j-1] .= real.(w)
        weights[:, 2j] .= imag.(w)
    end
    gram = c'c
    vacuum, comm = zeros(2m, 2m), zeros(2m, 2m)
    for j in 1:m, k in 1:m

        ports[j] == ports[k] || (gram[j, k] = 0)
        r, s = real(gram[j, k]), imag(gram[j, k])
        vacuum[2j-1, 2k-1] = vacuum[2j, 2k] = r/2
        vacuum[2j-1, 2k] = -s/2
        vacuum[2j, 2k-1] = s/2
        comm[2j-1, 2k-1] = comm[2j, 2k] = s
        comm[2j-1, 2k] = r
        comm[2j, 2k-1] = -r
    end
    return TransientQuantumPlan(backend, ts, ws, Int.(collect(ports)), rows, c,
        tobackend(backend, weights), gram, vacuum, comm, dt)
end

Base.@nospecializeinfer function transientquantumplan(@nospecialize(problem), times, frequencies::AbstractVector;
        ports = fill(porttargets(transientproblemof(problem))[1], length(frequencies)),
        envelopes = nothing, backend::Backend = CPU(), supportrtol = sqrt(eps()))
    ts, dt, ws = transientquantumgrid(times)
    w = Float64.(frequencies)
    all(x->isfinite(x) && 0<x<pi/dt, w) ||
        throw(ArgumentError("Mode frequencies must be positive and below the Nyquist frequency pi/dt, in rad/s."))
    n, m = length(ts), length(w)
    c = zeros(ComplexF64, length(ws), m)
    if isnothing(envelopes)
        for j in 1:m
            # a bin is known to the resolution of the record's times
            k = round(Int, w[j]*n*dt/(2pi))
            1 <= k <= length(ws) && isapprox(w[j], ws[k]; rtol = TIMERESOLUTION) ||
                throw(ArgumentError("Full-record tones must lie on Fourier bins; supply envelopes for other temporal modes."))
            c[k, j] = 1
        end
    else
        size(envelopes) == (n, m) && all(isfinite, envelopes) ||
            throw(DimensionMismatch("Envelopes must be a finite samples-by-modes matrix."))
        for j in 1:m
            g = envelopes[:, j] .* cis.(-w[j] .* (ts .- first(ts)))
            c[:, j] .= FFTW.bfft(g)[2:(length(ws)+1)]
            # the projection against the whole transform, `sqrt(n)` times
            # the waveform's norm: below `supportrtol` of it, the bins hold
            # the waveform's rounding rather than a mode
            norm(view(c, :, j)) > supportrtol*sqrt(n)*norm(g) ||
                throw(ArgumentError(lazy"Temporal mode $(j) has no positive-frequency support resolved above $(supportrtol) of its waveform."))
            c[:, j] ./= norm(view(c, :, j))
        end
    end
    return transientquantumplan(problem, ts, c; ports, backend)
end

# The plan with the rows of its ports in the problem `p`, which may be
# another than the one it was built on, so that a plan measures the same
# physical ports on every circuit it is applied to; a port `p` lacks is
# refused (see `portindex`).
function planrows(plan::TransientQuantumPlan, p::TransientProblem)
    rows = portrows(p, plan.ports)
    rows == plan.rows && return plan
    return TransientQuantumPlan(plan.backend, plan.times, plan.frequencies, plan.ports, rows, plan.coefficients,
        plan.weights, plan.gram, plan.vacuum, plan.commutator, plan.dt)
end

function transientquantumcheck(plan, traces, out)
    traces isa AbstractMatrix{<:Real} && out isa AbstractVector{<:Real} ||
        throw(ArgumentError("Quantum readouts require real RF traces and real quadrature vectors."))
    size(traces, 2) == length(plan.times) && size(traces, 1) >= maximum(plan.rows) &&
    length(out) == 2length(plan.ports) ||
        throw(DimensionMismatch("Quantum measurement dimensions do not match the plan."))
    b = KernelAbstractions.get_backend(plan.weights)
    KernelAbstractions.get_backend(traces) == b &&
    KernelAbstractions.get_backend(out) == b ||
        throw(ArgumentError("Measurement weights, RF traces and quadratures must share a backend."))
    return nothing
end

"""
    transientquantum!(out, plan, traces)

The photon normalized quadratures `(X1, P1, X2, P2, ...)` of the temporal
modes of `plan` measured on the real power wave traces `traces` in
sqrt(W), a `(port, time)` matrix on the plan's backend covering the
plan's record, written into the real vector `out`: one product of the
plan's weights with each mode's port trace, so a mode's quadratures
are exact linear functionals of the trace. The traces, the weights and
the output must share a backend.
"""
function transientquantum!(out, plan::TransientQuantumPlan, traces)
    transientquantumcheck(plan, traces, out)
    for j in eachindex(plan.ports)
        q = (2j-1):2j
        mul!(view(out, q), transpose(view(plan.weights, :, q)), view(traces, plan.rows[j], :))
    end
    return out
end
"""
    transientquantum(plan, traces)

The quadratures of the temporal modes of `plan` measured on `traces`,
allocated on the plan's backend; see [`transientquantum!`](@ref).
"""
function transientquantum(plan::TransientQuantumPlan, traces)
    out = backendzeros(plan.backend, Float64, 2length(plan.ports))
    return transientquantum!(out, plan, traces)
end

"""
    transientquantumvjp!(out, plan, weights)

The exact transpose of [`transientquantum!`](@ref): the real trace
weights, a `(port, time)` matrix on the plan's backend, of the
functional `dot(weights, transientquantum(plan, traces))` for the
quadrature `weights` given, written into `out`. Placed on the port rows
of the outgoing waves over the plan's window, these are the `weights` of
[`transientadjoint`](@ref), which propagates a measured quadrature back
to the currents and the initial state; the noise builds its objectives
this way.
"""
function transientquantumvjp!(out, plan::TransientQuantumPlan, weights)
    transientquantumcheck(plan, out, weights)
    fill!(out, 0)
    for j in eachindex(plan.ports)
        q = (2j-1):2j
        mul!(view(out, plan.rows[j], :),
            view(plan.weights, :, q), view(weights, q), 1.0, 1.0)
    end
    return out
end

"""
    transientquantumdiagnostics(covariance, commutator, expected; rtol=1e-3)

Check commutator closure and the Gaussian uncertainty inequality
`covariance + im*expected/2 >= 0`. Small output matrices are inspected on the
host. Closure is judged entry by entry, each scaled by the geometric mean
of the commutators of its two quadratures, the largest of each row of
`expected`, so that every mode is held to `rtol` of its own commutator at
any scale and redundant resolved modes do not dilute another's error; an
entry that matches exactly has no error, and one that differs from a
quadrature without a commutator an infinite one. `modecommutationerror` is
the largest such entry and `commutationerror` the relative norm of the
whole difference, reported for monitoring. The inequality is judged on the matrix scaled to each quadrature's
own size, the larger of its variance and half its commutators, so that a
mode is held to `rtol` of its own scale and not of a louder one's;
`minimumuncertaintyeigenvalue` is the least eigenvalue of the unscaled
matrix. Passing is necessary, not sufficient: refine RF sampling, bath
cutoff, frequency quadrature and solver tolerances independently.
"""
function transientquantumdiagnostics(covariance, commutator, expected; rtol = 1e-3)
    v, k, e = Matrix{Float64}(Array(covariance)), Matrix{Float64}(Array(commutator)),
    Matrix{Float64}(Array(expected))
    size(v) == size(k) == size(e) && size(v, 1) == size(v, 2) && !isempty(v) ||
        throw(DimensionMismatch("Quantum covariance/commutator shapes must agree."))
    isfinite(rtol) && rtol > 0 && all(isfinite, v) && all(isfinite, k) &&
    all(isfinite, e) ||
        throw(ArgumentError("Invalid quantum diagnostics data or tolerance."))
    isapprox(v, v'; rtol = 1e-10, atol = 1e-12) &&
    isapprox(e, -e'; rtol = 1e-10, atol = 1e-12) ||
        throw(ArgumentError("Expected a symmetric covariance and antisymmetric target commutator."))
    # an exact difference is no error at any scale, a difference from a
    # zero target an infinite one
    relative(d, s) = iszero(d) ? 0.0 : d/s
    error = relative(norm(k-e), norm(e))
    # each pair of quadratures at the scale of their own commutators, the
    # geometric mean of the two taken as a product of square roots, which
    # neither overflows nor underflows
    roots = [sqrt(norm(view(e, i, :), Inf)) for i in axes(e, 1)]
    moderror = maximum(relative(abs(k[i, j] - e[i, j]), roots[i]*roots[j]) for i in axes(e, 1), j in axes(e, 2))
    M = Hermitian((v+v')/2+im*e/2)
    uncertainty = eigmin(M)
    # each quadrature at its own scale, its variance or the vacuum its
    # commutators give, whichever is larger, the uncertainty relation held
    # to `rtol` of it (see `psdcholesky!`)
    scale = [max(v[i, i], norm(view(e, i, :), Inf)/2, floatmin(Float64)) for i in axes(v, 1)]
    n = size(v, 1)
    L = Vector{ComplexF64}(undef, n*n)
    for c in 1:n, r in c:n
        L[(c-1)*n + r] = M[r, c]
    end
    held = psdcholesky!(L, 0, n, c -> scale[c], rtol)
    return (; commutationerror = error, modecommutationerror = moderror, minimumuncertaintyeigenvalue = uncertainty,
        passed = moderror<=rtol && held)
end

"""
    transientquantumefficiency(gain, covariance; rtol=1e-3)

The photon gain and the quantum efficiency of one mode, from the real 2x2
quadrature `gain` of an input mode to it and its real 2x2 canonical output
`covariance` (vacuum `I/2`), as [`transientnoise`](@ref) returns them.
`gain` is the incremental response to a coherent displacement, not a ratio
of large loaded amplitudes: a scaled rotation, phase preserving, or a
scaled reflection, phase conjugating, as from a signal to its idler. The
covariance must be isotropic, `v*I`.

Returns `(; gain, QE, QEideal)`, the quantities of the same names of
[`hbsolve`](@ref) for the output and the input mode:
- `gain`: the photon gain `G`.
- `QE`: the quantum efficiency `G/(2v)`, the covariance holding every bath
  in its state, the input's own included.
- `QEideal`: the quantum efficiency `G/(2G - 1)` of an ideal phase
  preserving amplifier of the same gain with its inputs in the vacuum, one
  at or below unit gain. The distance from the quantum limit is
  `QE/QEideal`.

Phase-sensitive gain or anisotropic noise is refused, to `rtol` of the gain
and of the noise: retain the full gain and covariance for those cases.
The caller must also verify commutator closure and bath-basis convergence.
"""
function transientquantumefficiency(gain, covariance; rtol = 1e-3)
    a, v = Matrix{Float64}(Array(gain)), Matrix{Float64}(Array(covariance))
    size(a) == size(v) == (2, 2) ||
        throw(DimensionMismatch("Single-mode gain and covariance must be 2x2."))
    all(isfinite, a) && all(isfinite, v) && isfinite(rtol) && rtol>0 ||
        throw(ArgumentError("Invalid quantum efficiency data."))
    g, s = sum(abs2, a)/2, tr(v)/2
    g>0 && s>0 && isapprox(a*a', g*I; rtol) && isapprox(v, s*I; rtol) ||
        throw(ArgumentError("Scalar QE requires phase-preserving or phase-conjugating gain and isotropic noise."))
    ideal = only(calcqeideal(reshape([sqrt(g)], 1, 1)))
    return (; gain = g, QE = g/(2s), QEideal = ideal)
end
