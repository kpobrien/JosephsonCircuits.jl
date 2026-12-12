# Flux-pumped Josephson parametric amplifier (JPA)

Bias a SQUID through a mutual inductor and apply a pump near twice its resonance. The DC and three-wave-mixing options retain the modes needed by the flux bias and pump. The final sweep maps the pump-off resonance against bias.

Requires `JosephsonCircuits` and `Plots`.

The device of [Yamamoto et al. (2008)](https://doi.org/10.1063/1.2964182): a
quarter-wave coplanar resonator, 2.6 mm long, coupled to port 1 by `cc` and
ended by a SQUID of the junctions `jj1` and `jj2` and the loop inductance
`ll`. Port 2, the pump line, drives `ldc`, coupled to `ll` by `k1`, with the
direct current and the pump.

From the paper: `Cc` = 16 fF, the 2.6 mm line, the 34 pH loop, the 5 pH
mutual inductance of the loop and the pump line (`K*sqrt(Ll*Ldc)`), and the
operating flux of 0.34 Φ0. Fitted: the junctions' critical current, 3.17 µA,
and the line's effective permittivity, 5.54, are those for which the pump-off
resonance follows the measured tuning curve (Fig. 2a, 11.16 GHz at zero
flux), to 10 MHz rms from 0.13 to 0.49 Φ0. The paper estimated 1.5 µA from
process data, which puts the resonance 0.55 GHz low at zero flux and 1 GHz
low at 0.34 Φ0. With the fit, the
resonance at 0.34 Φ0 is at 10.81 GHz, with an external Q of 267 against the
measured 250. Assumed: a 50 Ω line, a junction capacitance of 10 fF, the
split of the mutual inductance into `Ldc` and `K`, and the direct bias
through the pump line, where the paper used a solenoid.

The pump, at twice the resonance, gives about 19 dB of gain with 5 µA, an
available power of -62 dBm. The paper reports 14 dB of phase-sensitive gain
at -71 dBm at the sample box, calibrated to ±2 dB; this model needs about
7 dB more pump for that gain.

```text
 1          2                    3                 4
 o---[cc]---o--------[tl]--------o-------[ll]------o
 |                               |                 |
[p1]                       [jj1 || cj1]      [jj2 || cj2]
 |                               |                 |
 o-------------------------------o-----------------o
 0

 5
 o
 |
[p2 || ldc]      ldc coupled to ll by k1
 |
 o
 0
```

```@example fluxpump
using JosephsonCircuits
using Plots

R = 50.0
Cc = 16.0e-15
Cj = 10.0e-15
Lj = JosephsonCircuits.IctoLj(3.17e-6)
Z0 = 50.0
# the 2.6 mm line, as its electrical length in vacuum
len = 2.6e-3*sqrt(5.54)
Ll = 34e-12
Ldc = 0.74e-12
K = 0.999 # the coupling of the bias inductor ldc to the loop inductor ll

circuit = Circuit(
    [(:p1, 1, 0, Port(1; Z0 = R)),
     (:cc, 1, 2, Capacitor(Cc)),
     # a grounded two port block lists the signal node of each port
     (:tl, 2, 3, TransmissionLine(Z0, len)),
     (:jj1, 3, 0, JosephsonJunction(Lj)), (:cj1, 3, 0, Capacitor(Cj)),
     (:ll, 3, 4, Inductor(Ll)),
     (:jj2, 4, 0, JosephsonJunction(Lj)), (:cj2, 4, 0, Capacitor(Cj)),
     # the bias inductor, mutually coupled to the loop inductor ll
     (:ldc, 5, 0, Inductor(Ldc)),
     (:k1, :ll, :ldc, MutualInductor(K)),
     # the pump line, which carries the bias as well
     (:p2, 5, 0, Port(2; Z0 = R))])

ws = 2*pi*(10.79:0.0001:10.83)*1e9
wp = (2*pi*21.622*1e9,)
Ip = 5.0e-6
# 0.34 flux quanta through the mutual inductance K*sqrt(Ll*Ldc)
Idc = 140.3e-6
# add the DC bias and pump to port 2
sourcespumpon = [(mode=(0,),port=2,current=Idc),(mode=(1,),port=2,current=Ip)]
Npumpharmonics = (16,)
Nmodulationharmonics = (8,)
nothing # hide
```

The full sweep and plotting commands continue this setup:

```julia
jpapumpon = hbsolve(ws, wp, sourcespumpon, Nmodulationharmonics,
    Npumpharmonics, circuit, dc = true, threewavemixing=true,fourwavemixing=true) # enable dc and three wave mixing
@assert jpapumpon.nonlinear.solverinfo.converged

plot(
    jpapumpon.linearized.w/(2*pi*1e9),
    10*log10.(abs2.(
        jpapumpon.linearized.S(
            outputmode=(0,),
            outputport=1,
            inputmode=(0,),
            inputport=1,
            freqindex=:
        ),
    )),
    xlabel="Frequency (GHz)",
    ylabel="Gain (dB)",
    label="harmonic balance",
)
```

## A small executable check

The documentation build uses the same circuit and bias/pump sources at
three signal frequencies. The smaller harmonic limits give the gain to
0.05 dB here; check them against larger ones for another operating point.

```@example fluxpump
small = hbsolve(2pi .* [10.806e9, 10.811e9, 10.816e9], wp, sourcespumpon,
    (4,), (8,), circuit; dc = true, threewavemixing = true,
    fourwavemixing = true)
@assert small.nonlinear.solverinfo.converged
@assert all(isfinite, small.linearized.S)
@assert maximum(abs.(abs.(small.linearized.CM) .- 1)) < 1e-5
nothing # hide
```

With the pump and the bias off the circuit is linear: the junctions are
their inductances at zero phase, the bias loop, `ldc` and the 50 Ω port,
is reflected into `ll` through `M = K sqrt(Ll Ldc)`, and the line takes
the SQUID's impedance to `cc`:

```@example fluxpump
function reflection(w)
    M = K*sqrt(Ll*Ldc)
    Zll = im*w*Ll + (w*M)^2/(im*w*Ldc + R)
    ZJ = 1/(1/(im*w*Lj) + im*w*Cj)
    Zsquid = 1/(1/ZJ + 1/(Zll + ZJ))
    t = tan(w*len/JosephsonCircuits.speed_of_light)
    Z = 1/(im*w*Cc) + Z0*(Zsquid + im*Z0*t)/(Z0 + im*Zsquid*t)
    return (Z - R)/(Z + R)
end
wcheck = 2pi .* [10.806e9, 10.811e9, 10.816e9]
S11 = hblinsolve(wcheck, circuit).S((0,), 1, (0,), 1, :)
@assert isapprox(S11, reflection.(wcheck); atol = 1e-11)
(solver = S11, closed = reflection.(wcheck))
```

## Compare with the transient solver

The same gain from the full nonlinear response in time: the pump with a
small signal current into port 1 at each signal frequency, solved
together as one batch of drive conditions. Every source rises as
`1 - sech(t/10 ns)`. After 600 ns of settling, the batch is continued
from each condition's state for 2 µs, kept at eight samples per pump
period, and the incident and outgoing waves at port 1 are demodulated at
the signal frequency over that window. The signal, the idler at `fp - fs`
and the pump's harmonics are whole numbers of cycles apart over the
window, so a rectangular window separates them; `S11` is the ratio of the
outgoing to the incident wave. The signal frequencies are offset half a
megahertz from `fp/2`, where the idler would fall on the signal itself.

```julia
fs = (10.8015:0.001:10.8205)*1e9
fp = wp[1]/(2*pi)
Is = 1e-11
rise(t) = 1 - 2/(exp(t/10e-9) + exp(-t/10e-9))
pump = TransientSource(2, t -> rise(t)*(Idc + 2*Ip*cospi(2*fp*t)))
base = transientproblem(circuit; sources = [pump, TransientSource(1, t -> 0.0)])
problems = [transientproblem(base;
    sources = [pump, TransientSource(1, t -> Is*rise(t)*cospi(2*f*t))]) for f in fs]

# eighty steps per pump period: 600 ns to settle, then a 2 us window,
# kept every tenth step
steps, every = 80, 10
dt = 1/(steps*fp)
n1 = round(Int, 600e-9/(every*dt))*every
n2 = round(Int, 2e-6/(every*dt))*every
settle = transientsolve(problems, (0.0, n1*dt); dt, saveevery = n1)
window = transientsolve(problems, (n1*dt, (n1 + n2)*dt); dt, saveevery = every,
    initialstate = [transientstate(settle[j]) for j in eachindex(problems)])

# the waves at port 1 demodulated at each signal frequency over the
# window, whose rectangular taps are one per saved interval
t = window[1].times
plan = transientiqplan(base, t, 2*pi*fs; duration = t[end] - t[1],
    window = :rectangular)
iq(k, waves) = transientiq(plan, getfield(window[k], waves))[k, end]
S11 = [iq(k, :outgoing)/iq(k, :incident) for k in eachindex(fs)]

plot!(fs/1e9, 10*log10.(abs2.(S11)),
    label="transient",
    seriestype=:scatter)
```

The 20 conditions, about 4.5 million steps each, take about 40 s on
eight threads (start Julia with `-t`). The transient gain is within
0.01 dB of harmonic balance at every signal frequency, the peak included.

![Flux pumped JPA gain from harmonic balance and the transient solver](../assets/examples/jpa_flux_pumped_transient.png)

Simulate the JPA frequency as a function of DC bias current:

```julia
ws = 2*pi*(8.0:0.01:11.5)*1e9
currentvals = (-25:0.1:25)*1e-5
outvals = zeros(Complex{Float64},length(ws),length(currentvals))
Ip=0.0

Npumpharmonics = (1,)
Nmodulationharmonics = (1,)

for (k,Idc) in enumerate(currentvals)
    sources = [
          (mode=(0,),port=2,current=Idc),
          (mode=(1,),port=2,current=Ip),
      ]
    sol = hbsolve(ws,wp,sources,Nmodulationharmonics, Npumpharmonics,
        circuit;dc=true,threewavemixing=true,fourwavemixing=true)
    outvals[:,k]=sol.linearized.S((0,),1,(0,),1,:)
end

plot(
    currentvals/(1e-3),
    ws/(2*pi*1e9),
    10*log10.(abs2.(outvals)),
    seriestype=:heatmap,
    xlabel="bias current (mA)",
    ylabel="frequency (GHz)",
    title="S11 (dB), pump off",
)
```

![JPA frequency vs DC bias current](../assets/examples/jpa_vs_bias_current.png)
