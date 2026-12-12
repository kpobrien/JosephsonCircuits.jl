# A windowed I/Q measurement of a real port trace: a causal sliding window
# demodulated at each carrier by zero padded FFT convolution, on the
# package's FFTW and cuFFT plans and its backend convention, and the exact
# transpose of that measurement for an adjoint objective.

"""
    TransientIQPlan

Reusable causal I/Q measurement plan. `times` are the right edges of complete
windows; `centertimes` subtract the filter's `groupdelay`. The carrier
`frequencies`, `bandwidth3db` and `noisebandwidth` are angular, in rad/s,
and times in seconds. `noisebandwidth` is one-sided, `pi*sum(abs2, taps)/dt`,
for the unity-DC-gain low-pass filter.
`ports` are the port numbers of the carriers and `rows` the row of each
port's trace, the ports in the order of their numbers.

The FFT workspace is mutable. Use separate plans for concurrent measurements.
"""
struct TransientIQPlan{B,V,F,R}
    backend::B
    frequencies::Vector{Float64}
    ports::Vector{Int}
    rows::Vector{Int}
    times::Vector{Float64}
    centertimes::Vector{Float64}
    groupdelay::Float64
    bandwidth3db::Float64
    noisebandwidth::Float64
    dt::Float64
    start::Float64
    phasereference::Float64
    nsamples::Int
    ntaps::Int
    stride::Int
    taps::Vector{Float64}
    work::V
    spectrum::V
    forward::F
    backward::R
end

function transientiqfftplans(work, ::CPU)
    return FFTW.plan_fft!(work; flags = FFTW.ESTIMATE),
    FFTW.plan_bfft!(work; flags = FFTW.ESTIMATE)
end

transientiqfftplans(work, backend) = throw(ArgumentError(
    "I/Q FFT plans are not implemented for $(typeof(backend)). Load CUDA for the CUDA backend."))

function transientiqbandwidth(taps, dt)
    # Symmetric taps have a real centered frequency response. The first
    # half-power crossing is in this interval for both supported windows.
    center = (length(taps)-1)/2
    magnitude(w) = abs(sum(taps[k]*cos(w*dt*(k-1-center)) for k in eachindex(taps)))
    lo, hi = 0.0, min(pi/dt, 4pi/(length(taps)*dt))
    for _ in 1:60
        mid = (lo+hi)/2
        if magnitude(mid) > inv(sqrt(2))
            lo = mid
        else
            hi = mid
        end
    end
    return (lo+hi)/2
end

# The sample times of a record as a vector and their spacing, checked
# finite and uniform, at least four of them. The spacing is estimated
# over the whole record rather than from its first two times, whose
# difference loses precision late in a record, and the measurements mix
# on the affine grid `first(ts) + (k-1)*dt` it defines. The rounding of
# the largest time must be at most `resolution` of the spacing
# (`timesresolved`, the rule a solve lays out its grid by, so a record it
# saved passes), and each time must lie on that grid to `resolution` of
# the spacing beyond the rounding of the times, so that a phase read at a
# frequency below the Nyquist frequency is off by at most
# `3pi*resolution` anywhere in the record: the grid is checked as a
# whole, since steps each within the bound can drift by many times it
# across a record.
function uniformtimes(times; resolution::Real = TIMERESOLUTION)
    ts = Float64.(collect(times))
    length(ts) >= 4 && all(isfinite, ts) ||
        throw(ArgumentError("At least four finite sample times are required."))
    t0 = first(ts)
    dt = (last(ts) - t0)/(length(ts) - 1)
    tmax = maximum(abs, ts)
    dt > 0 && timesresolved(tmax, dt; resolution) || throw(ArgumentError(lazy"The sample times are $(tmax) s from their origin, where their rounding, $(eps(tmax)) s, is more than $(resolution) of their spacing $(dt) s; give the times from an origin near the record."))
    drift = maximum(k -> abs(ts[k] - (t0 + (k - 1)*dt)), eachindex(ts))
    drift <= resolution*dt + 2eps(tmax) || throw(ArgumentError(lazy"The sample times must be uniformly increasing: they depart from the uniform grid of their endpoints by up to $(drift/dt) of its spacing $(dt) s, more than $(resolution) of it. A solve saved with `saveevery` is uniform when its step count is a multiple of `saveevery`."))
    return ts, dt
end

"""
    transientiqplan(problem, times, frequencies; duration, window = :hann,
        ports = the first port, stride = 1, phasereference = first(times),
        backend = CPU())

Plan causal sliding I/Q measurements of uniformly sampled **real** port traces
with shape `(port, time)` of `problem`, a [`TransientProblem`](@ref) or a
solution of it. Each of `times` must lie on the uniform grid of their endpoints
to `1e-6` of its spacing; a solve saved with `saveevery` keeps its last time,
so its record is uniform when its step count is a multiple of `saveevery`.
`frequencies` are the angular carrier frequencies `w[c]` in rad/s and `ports`
the port number each carrier reads, which the plan resolves to the row of the
trace, `rows[c]`. For normalized window taps `h[k]`, the output is

`z[c,n] = 2 sum(h[k] x[rows[c],n-k] exp(-im*w[c]*(t[n-k]-phasereference)))`.

Thus a resolved cosine of peak amplitude `A` and phase `phi` gives
`A*exp(im*phi)` plus its image at twice the carrier, `A*exp(-im*phi)` mixed
down to `-2w[c]` and weighted by the window's response there. The units match
the input (volts or sqrt(watts)); these are peak, not RMS or photon
amplitudes. I is `real(z)` and Q is `imag(z)`.

`window` is `:hann` or `:rectangular`; `duration` is rounded to an integer
number `N` of sample intervals (at least three), and both windows are periodic
over it: the rectangular window holds `N` equal taps and the Hann window `N+1`,
zero at both ends. A carrier of `m` whole periods over the duration, below the
Nyquist frequency (`2m < N`), has its image at `N - 2m` periods. The
rectangular window's response vanishes at every whole number of periods that
is not a multiple of `N`, so it reads such a cosine exactly. The Hann window's
is also `-1/2` at one period either side of those multiples, so it reads such
a cosine exactly except for `2m = N - 1`, a carrier half a period below the
Nyquist frequency, where the image adds half the amplitude. Only complete
windows are kept, every `stride` samples, without assumed prehistory. Use
`plan.times` for causal availability or `plan.centertimes` for
delay-corrected plotting. The reported 3 dB bandwidth is the
positive-frequency half-width of the low-pass filter.
Neither window is a brick-wall filter: choose sampling, duration and stride
to control image leakage and aliasing. The input must already resolve the RF.

CPU uses FFTW and CUDA uses cuFFT with KernelAbstractions kernels. One FFT
workspace is reused across channels; this avoids a samples-by-window array.
"""
function transientiqplan(problem, times, frequencies; duration, window = :hann,
        ports = fill(porttargets(transientproblemof(problem))[1], length(frequencies)), stride = 1,
        phasereference = first(times), backend = CPU())
    p = transientproblemof(problem)
    ts, dt = uniformtimes(times)
    ws = Float64.(collect(frequencies))
    !isempty(ws) && all(w -> isfinite(w) && 0 < w < pi/dt, ws) ||
        throw(ArgumentError("Carrier frequencies must lie strictly between zero and the Nyquist frequency pi/dt, in rad/s."))
    length(ports) == length(ws) || throw(ArgumentError("Provide one port number per carrier."))
    rows = portrows(p, ports)
    stride isa Integer && stride >= 1 ||
        throw(ArgumentError("stride must be a positive integer."))
    isfinite(duration) && 3dt <= duration <= (length(ts)-1)*dt*(1 + TIMERESOLUTION) ||
        throw(ArgumentError("duration must span at least three intervals and fit in the trace."))
    isfinite(phasereference) || throw(ArgumentError("phasereference must be finite."))
    # the windows of `N` intervals, periodic over them: the rectangular one
    # `N` equal taps, one per interval, and the Hann one `N + 1`, zero at
    # both ends, so that their responses vanish at whole numbers of periods
    # over the duration, but at multiples of `N` and, for the Hann one, one
    # period either side of them
    intervals = round(Int, duration/dt)
    taps = if window === :hann
        [0.5-0.5cospi(2k/intervals) for k in 0:intervals]
    elseif window === :rectangular
        ones(intervals)
    else
        throw(ArgumentError("window must be :hann or :rectangular."))
    end
    ntaps = length(taps)
    3 <= intervals && ntaps <= length(ts) ||
        throw(ArgumentError("Rounded window does not fit in the trace."))
    taps ./= sum(taps)
    nfft = nextpow(2, length(ts)+ntaps-1)
    work = backendzeros(backend, ComplexF64, nfft)
    padded = zeros(ComplexF64, nfft)
    padded[1:ntaps] .= taps
    spectrum = tobackend(backend, padded)
    forward, backward = transientiqfftplans(work, backend)
    mul!(spectrum, forward, spectrum)
    KernelAbstractions.synchronize(backend)
    outputtimes = ts[ntaps:stride:end]
    delay = (ntaps-1)*dt/2
    return TransientIQPlan(
        backend, ws, Int.(collect(ports)), rows, outputtimes, outputtimes .- delay,
        delay, transientiqbandwidth(taps, dt), pi*sum(abs2, taps)/dt, dt, first(ts),
        Float64(phasereference), length(ts), ntaps, Int(stride), taps, work, spectrum, forward, backward)
end

# the work items of the measurement and of its transpose, each a loop on the
# host and a kernel on a device
@inline function iqmixitem!(work, traces, row, n, t0, dt, w, i)
    @inbounds work[i] = i <= n ? traces[row, i]*cis(-w*(t0+(i-1)*dt)) :
                        zero(eltype(work))
    return nothing
end
@kernel function iqmixkernel!(work, @Const(traces), row, n, t0, dt, w)
    iqmixitem!(work, traces, row, n, t0, dt, w, @index(Global))
end

@inline function iqextractitem!(out, work, row, ntaps, stride, scale, j)
    @inbounds out[row, j] = scale*work[ntaps+(j-1)*stride]
    return nothing
end
@kernel function iqextractkernel!(out, @Const(work), row, ntaps, stride, scale)
    iqextractitem!(out, work, row, ntaps, stride, scale, @index(Global))
end

@inline function iqseeditem!(work, weights, row, n, ntaps, stride, i)
    k = i-ntaps
    @inbounds work[i] = 0 <= k && i <= n && k % stride == 0 ?
                        weights[row, 1+k÷stride] : zero(eltype(work))
    return nothing
end
@kernel function iqseedkernel!(work, @Const(weights), row, n, ntaps, stride)
    iqseeditem!(work, weights, row, n, ntaps, stride, @index(Global))
end

@inline function iqpullbackitem!(out, work, row, t0, dt, w, scale, i)
    @inbounds out[row, i] += scale*real(work[i]*cis(w*(t0+(i-1)*dt)))
    return nothing
end
@kernel function iqpullbackkernel!(out, @Const(work), row, t0, dt, w, scale)
    iqpullbackitem!(out, work, row, t0, dt, w, scale, @index(Global))
end

function transientiqcheck(plan, rf, iq)
    rf isa AbstractMatrix{<:Real} && iq isa AbstractMatrix{<:Complex} ||
        throw(ArgumentError("RF traces must be a real matrix and I/Q a complex matrix."))
    size(rf, 2) == plan.nsamples && size(rf, 1) >= maximum(plan.rows) &&
    size(iq) == (length(plan.frequencies), length(plan.times)) ||
        throw(DimensionMismatch("Trace or I/Q dimensions do not match the measurement plan."))
    # Compare storage backends, not launch options such as CPU(static=true).
    storagebackend = KernelAbstractions.get_backend(plan.work)
    KernelAbstractions.get_backend(rf) == storagebackend &&
    KernelAbstractions.get_backend(iq) == storagebackend ||
        throw(ArgumentError("Trace, I/Q and plan must use the same backend."))
    return nothing
end

"""
    transientiq!(out, plan, traces)

The complex I/Q measurements of `plan` on the real port traces `traces`,
a `(port, time)` matrix on the plan's backend, written into `out`, a
complex `(channel, window)` matrix: one row per carrier of the plan and
one column per complete window, in the peak amplitude convention of
[`transientiqplan`](@ref). Each channel is one mixing kernel, one
forward and one backward FFT on the plan's workspace and one extraction
kernel, so no samples by windows array is formed.
"""
function transientiq!(out, plan::TransientIQPlan, traces)
    transientiqcheck(plan, traces, out)
    nfft = length(plan.work)
    for c in eachindex(plan.frequencies)
        foreachitem!(iqmixitem!, iqmixkernel!, plan.backend, nfft, plan.work,
            traces, plan.rows[c], plan.nsamples, plan.start-plan.phasereference,
            plan.dt, plan.frequencies[c]; groupsize = 256)
        mul!(plan.work, plan.forward, plan.work)
        plan.work .*= plan.spectrum
        mul!(plan.work, plan.backward, plan.work)
        foreachitem!(iqextractitem!, iqextractkernel!, plan.backend,
            length(plan.times), out, plan.work, c, plan.ntaps, plan.stride,
            2/nfft; groupsize = 256)
    end
    return out
end

"""
    transientiq(plan, traces)

The complex I/Q measurements of `plan` on the real port traces `traces`,
allocated on the plan's backend; see [`transientiq!`](@ref).
"""
function transientiq(plan::TransientIQPlan, traces)
    out = backendzeros(plan.backend, ComplexF64,
        length(plan.frequencies), length(plan.times))
    return transientiq!(out, plan, traces)
end

"""
    transientiqvjp!(rfweights, plan, iqweights)

Overwrite the real RF gradient of `real(dot(iqweights, transientiq(plan,rf)))`.
This is the exact transpose of the finite-window measurement, including
normalization, overlap, decimation and multiple channels reading the same port.
These RF weights, placed on the port rows of the outgoing waves, are the
`weights` of [`transientadjoint`](@ref), which propagates them to the
currents and the initial state. The routine does not itself integrate an
adjoint.
"""
function transientiqvjp!(out, plan::TransientIQPlan, weights)
    transientiqcheck(plan, out, weights)
    fill!(out, 0)
    nfft = length(plan.work)
    for c in eachindex(plan.frequencies)
        foreachitem!(iqseeditem!, iqseedkernel!, plan.backend, nfft,
            plan.work, weights, c, plan.nsamples, plan.ntaps, plan.stride;
            groupsize = 256)
        mul!(plan.work, plan.forward, plan.work)
        plan.work .*= conj.(plan.spectrum)
        mul!(plan.work, plan.backward, plan.work)
        foreachitem!(iqpullbackitem!, iqpullbackkernel!, plan.backend,
            plan.nsamples, out, plan.work, plan.rows[c],
            plan.start-plan.phasereference, plan.dt, plan.frequencies[c],
            2/nfft; groupsize = 256)
    end
    return out
end
