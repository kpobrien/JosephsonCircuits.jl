
# JosephsonCircuits.jl

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23765395.svg)](https://doi.org/10.5281/zenodo.23765395)

[![Code coverage](https://codecov.io/gh/kpobrien/JosephsonCircuits.jl/branch/main/graphs/badge.svg)](https://codecov.io/gh/kpobrien/JosephsonCircuits.jl)
[![Build Status](https://github.com/kpobrien/JosephsonCircuits.jl/actions/workflows/CI.yml/badge.svg
)](https://github.com/kpobrien/JosephsonCircuits.jl/actions?query=workflow) [![PkgEval](https://perf.julialang.org/badges/pkgeval/JosephsonCircuits.svg)](https://perf.julialang.org/?tab=eco-pkgeval&pkg=JosephsonCircuits) [![Stable docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://josephsoncircuits.org/stable)
 [![Dev docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://josephsoncircuits.org/dev)

[JosephsonCircuits.jl](https://github.com/kpobrien/JosephsonCircuits.jl) simulates superconducting circuits containing Josephson junctions, in the frequency domain by harmonic balance and in the time domain. It is built for devices such as Josephson parametric amplifiers and traveling-wave parametric amplifiers with thousands of linear and nonlinear components. Circuits are formulated by modified nodal analysis in the node flux basis [1,2]; the harmonic balance method [3-5] uses an analytic Jacobian.

It calculates:
* **Driven operating points** by harmonic balance, with one or more strong pump tones, direct current and flux bias, on the CPU or on an NVIDIA GPU.
* **The small-signal response** about an operating point (or of a linear circuit): scattering parameters between every port and every frequency-converted mode, and the quantum noise, with the quantum efficiency, for ports and losses at any temperature [4-5].
* **Stability**: the temporal poles of the circuit linearized about a biased or pumped operating point.
* **Sensitivities** of the gain and the operating point to the circuit's parameters.
* **Transients**: pulses, pump turn-on and drives with many tones in time, their tangent and adjoint responses, and quantum noise measured in temporal modes.
* **Networks**: scattering blocks from measured, fitted or closed-form data (Touchstone files, vector fitting with passivity enforcement, transmission lines) inside a circuit, and cascades and conversions of network parameters.

Circuits are built from capacitors, inductors, mutual inductors, resistors, Josephson junctions, nonlinear inductors (such as kinetic inductance), current sources, ports with matched terminations, scattering blocks and nested subcircuits. Frequency dependent and lossy component values are supported. As detailed in [6], the frequency domain solver agrees with [Keysight ADS](https://www.keysight.com/us/en/products/software/pathwave-design-software/pathwave-advanced-design-system.html) and with Fourier analysis of time domain simulations by [WRSPICE](http://wrcad.com/wrspice.html).

The [documentation](https://josephsoncircuits.org/stable) has a [first calculation](https://josephsoncircuits.org/stable/quickstart), guides to each analysis, worked [examples](https://josephsoncircuits.org/stable/examples), the theory, and the API reference. Users of v0.5.4 should read the [migration guide](https://josephsoncircuits.org/stable/migration): the tuple netlist is deprecated in favor of the typed `Circuit` format used below, and Symbolics (`@variables`) is an optional extension.

# Installation

Install Julia 1.11 or later, for example with [Juliaup](https://github.com/JuliaLang/juliaup), start Julia, and enter:
```julia
using Pkg
Pkg.add("JosephsonCircuits")
```

The examples below also need Plots.jl:
```julia
Pkg.add("Plots")
```

Optional features load with their packages: CUDA.jl to run on an NVIDIA GPU and CUDSS.jl for its sparse factorizations (see [GPU execution](https://josephsoncircuits.org/stable/performance#GPU-execution)), Symbolics.jl for circuit matrices with symbolic component values, ForwardDiff.jl for sensitivities to a function of the design, Krylov.jl and SciMLBase.jl for other nonlinear solvers, and XicTools_jll for WRspice comparisons.

The linearized sweeps run in parallel over frequencies; start Julia with one thread per physical core (`julia --threads=N`, see the [Julia manual](https://docs.julialang.org/en/v1/manual/multi-threading)).

To install the development version instead:
```julia
Pkg.add(name = "JosephsonCircuits", rev = "main")
```
If an example does not run, check `Pkg.status()` and `VERSION`, and include them with a bug report. In the REPL, `?hbsolve` shows the documentation of a function.

# Examples

Frequencies are angular, in rad/s. A pump's `current` is a Fourier coefficient in amperes: a real value `I` is a cosine of peak current `2I`. See [units and conventions](https://josephsoncircuits.org/stable/conventions).

## Josephson parametric amplifier (JPA)

A 50 Ω port couples through a capacitor to a junction shunted by a capacitor. The pump, just below the resonance, drives the junction through the port; `hbsolve` finds the pumped operating point and sweeps the reflection gain of a weak signal.

```
 1                  2
 o------[cc]--------o--------+
 |                  |        |
[p1]              [jj]     [cj]
 |                  |        |
 o------------------o--------+
 0
```

```julia
using JosephsonCircuits
using Plots

R = 50.0
Cc = 100.0e-15
Lj = 1000.0e-12
Cj = 1000.0e-15

# each entry is the name, the nodes of the two terminals, and the
# component; node 0 is ground
circuit = Circuit(
    [(:p1, 1, 0, Port(1; Z0 = R)),
     (:cc, 1, 2, Capacitor(Cc)),
     (:jj, 2, 0, JosephsonJunction(Lj)),
     (:cj, 2, 0, Capacitor(Cj))])

ws = 2*pi*(4.5:0.001:5.0)*1e9
wp = (2*pi*4.75001*1e9,)
Ip = 0.00565e-6
sources = [(mode=(1,),port=1,current=Ip)]
Npumpharmonics = (16,)
Nmodulationharmonics = (8,)

jpa = hbsolve(ws, wp, sources, Nmodulationharmonics,
    Npumpharmonics, circuit)
@assert jpa.nonlinear.solverinfo.converged

plot(
    jpa.linearized.w/(2*pi*1e9),
    10*log10.(abs2.(
        jpa.linearized.S(
            outputmode=(0,),
            outputport=1,
            inputmode=(0,),
            inputport=1,
            freqindex=:
        ),
    )),
    label="JosephsonCircuits.jl",
    xlabel="Frequency (GHz)",
    ylabel="Gain (dB)",
)
```

![JPA simulation with JosephsonCircuits.jl](docs/src/assets/examples/jpa.png)

With the pump off the circuit is linear, and its reflection has a closed form, the junction its inductance at zero phase:

```julia
reflection(w) = (Z = 1/(im*w*Cc) + 1/(im*w*Cj + 1/(im*w*Lj)); (Z - R)/(Z + R))
S11 = hblinsolve(ws, circuit).S((0,), 1, (0,), 1, :)
@assert isapprox(S11, reflection.(ws); atol = 1e-12)
maximum(abs.(S11 .- reflection.(ws)))  # roundoff, below 1e-13
```

The [JPA example](https://josephsoncircuits.org/stable/recipes/jpa) compares the gain with WRspice, and the [stability guide](https://josephsoncircuits.org/stable/stability) finds the poles of this pumped circuit.

## Josephson traveling-wave parametric amplifier (JTWPA)

A line of 2047 junction cells between two 50 Ω ports, with a phase-matching resonator in every fourth cell (resonant phase matching, parameters from C. Macklin *et al.*, [Science 350, 307 (2015)](https://www.science.org/doi/10.1126/science.aaa8525)). Each cell is a subcircuit, instanced along the line. The solve returns the forward and reverse gain, the conversion to every idler, the quantum efficiency relative to an ideal phase-preserving amplifier at the same gain, and the error of the commutation relations.

```julia
using JosephsonCircuits
using Plots

Rleft = 50.0
Rright = 50.0
Cg = 45.0e-15
Lj = IctoLj(3.4e-6)
Cj = 55e-15
Cc = 30.0e-15
Cr = 2.8153e-12
Lr = 1.70e-10

# one unit cell of the line: a junction with its shunt capacitance and
# the capacitance to ground at its input, exposed through pins 1 and 2
jjcell(Lj, Cj, Cg) = Circuit(
    [(:jj, 1, 2, JosephsonJunction(Lj)),
     (:cj, 1, 2, Capacitor(Cj)),
     (:cg, 1, 0, Capacitor(Cg))];
    pins = [1 => (:jj, 1), 2 => (:jj, 2)])

# a cell whose capacitance to ground is split to couple a phase matching
# resonator
pmrcell(Lj, Cj, Cg, Cc, Cr, Lr) = Circuit(
    [(:jj, 1, 2, JosephsonJunction(Lj)),
     (:cj, 1, 2, Capacitor(Cj)),
     (:cg, 1, 0, Capacitor(Cg - Cc)),
     (:cc, 1, 3, Capacitor(Cc)),
     (:cr, 3, 0, Capacitor(Cr)),
     (:lr, 3, 0, Inductor(Lr))];
    pins = [1 => (:jj, 1), 2 => (:jj, 2)])

function rpmcircuit(; Nj = 2048, pmrpitch = 4)
    # instance the cells and chain them: cell i sits between nodes i and i+1
    netlist = Any[(:p1, 1, 0, Port(1; Z0 = Rleft))]
    for i in 1:Nj-1
        cell = if i == 1
            jjcell(Lj, Cj, Cg/2)             # half cap to ground at the input
        elseif mod(i, pmrpitch) == pmrpitch÷2
            pmrcell(Lj, Cj, Cg, Cc, Cr, Lr)
        else
            jjcell(Lj, Cj, Cg)
        end
        push!(netlist, (Symbol(:cell, i), i, i+1, cell))
    end
    push!(netlist, (:cend, Nj, 0, Capacitor(Cg/2)))
    push!(netlist, (:p2, Nj, 0, Port(2; Z0 = Rright)))
    return Circuit(netlist)
end

circuit = rpmcircuit()

ws=2*pi*(1.0:0.1:14)*1e9
wp=(2*pi*7.12*1e9,)
Ip=1.85e-6
sources = [(mode=(1,),port=1,current=Ip)]
Npumpharmonics = (20,)
Nmodulationharmonics = (10,)

rpm = hbsolve(ws, wp, sources, Nmodulationharmonics,
    Npumpharmonics, circuit)
@assert rpm.nonlinear.solverinfo.converged

p1=plot(ws/(2*pi*1e9),
    10*log10.(abs2.(rpm.linearized.S(
            outputmode=(0,),
            outputport=2,
            inputmode=(0,),
            inputport=1,
            freqindex=:),
    )),
    ylim=(-40,30),label="S21",
    xlabel="Signal Frequency (GHz)",
    legend=:bottomright,
    title="Scattering Parameters",
    ylabel="dB")

plot!(ws/(2*pi*1e9),
    10*log10.(abs2.(rpm.linearized.S((0,),1,(0,),2,:))),
    label="S12",
    )

plot!(ws/(2*pi*1e9),
    10*log10.(abs2.(rpm.linearized.S((0,),1,(0,),1,:))),
    label="S11",
    )

plot!(ws/(2*pi*1e9),
    10*log10.(abs2.(rpm.linearized.S((0,),2,(0,),2,:))),
    label="S22",
    )

p2=plot(ws/(2*pi*1e9),
    rpm.linearized.QE((0,),2,(0,),1,:)./rpm.linearized.QEideal((0,),2,(0,),1,:),
    ylim=(0,1.05),
    title="Quantum efficiency",legend=false,
    ylabel="QE/QE_ideal",xlabel="Signal Frequency (GHz)");

p3=plot(ws/(2*pi*1e9),
    10*log10.(abs2.(rpm.linearized.S(:,2,(0,),1,:)')),
    ylim=(-40,30),
    xlabel="Signal Frequency (GHz)",
    legend=false,
    title="All idlers",
    ylabel="dB")

p4=plot(ws/(2*pi*1e9),
    1 .- rpm.linearized.CM((0,),2,:),
    legend=false,title="Commutation \n relation error",
    ylabel="Commutation \n relation error",xlabel="Signal Frequency (GHz)");

plot(p1, p2, p3, p4, layout = (2, 2))
```

![JTWPA simulation with JosephsonCircuits.jl](docs/src/assets/examples/uniform.png)

The [traveling-wave example](https://josephsoncircuits.org/stable/recipes/traveling-wave) checks the pump-off line against the product of its cells' chain matrices.

## More examples

The documentation's [examples](https://josephsoncircuits.org/stable/examples) each draw the circuit, list their dependencies and compare with an independent result:

| Example | What it calculates |
|---|---|
| [Josephson parametric amplifier](https://josephsoncircuits.org/stable/recipes/jpa) | The reflection gain of a current-pumped JPA, against WRspice |
| [Double-pumped JPA](https://josephsoncircuits.org/stable/recipes/double-pump) | The gain between two pump tones, against WRspice |
| [Flux-pumped JPA](https://josephsoncircuits.org/stable/recipes/flux-pump) | Three-wave mixing in a flux-biased SQUID, against the transient solver, and the resonance against the bias |
| [SNAIL parametric amplifier](https://josephsoncircuits.org/stable/recipes/snail) | Pump-on and pump-off gain near a Kerr-free point, against a closed form and WRspice |
| [Traveling-wave amplifier](https://josephsoncircuits.org/stable/recipes/traveling-wave) | Gain, idlers, quantum efficiency and commutator of a resonantly phase-matched line |
| [Floquet JTWPA](https://josephsoncircuits.org/stable/recipes/floquet) | A tapered line, lossless and with dielectric loss |
| [Impedance-engineered JPA](https://josephsoncircuits.org/stable/recipes/lesa) | A snake amplifier built from nested subcircuits |
| [Design sensitivities](https://josephsoncircuits.org/stable/recipes/sensitivities) | Derivatives of the gain against finite differences |
| [Pulsed Josephson line](https://josephsoncircuits.org/stable/recipes/transient-line) | Pulsed signals through a Josephson line in time |
| [Noise at the ports](https://josephsoncircuits.org/stable/portnoise) | Warm terminations and the noise of a readout chain |

# Citing

If you use JosephsonCircuits.jl in your research, please cite it with its [Zenodo DOI, 10.5281/zenodo.23765395](https://doi.org/10.5281/zenodo.23765395); [CITATION.cff](CITATION.cff) holds the citation, and Zenodo gives the citation of each release.

# Contributing

We welcome contributions in the form of issues/bug reports or pull requests. This project uses the [MIT open source license](https://opensource.org/license/MIT). You retain the copyright to any code you contribute.

# References

1. Andrew J. Kerman "Efficient numerical simulation of complex Josephson quantum circuits" [arXiv:2010.14929 (2020)](https://doi.org/10.48550/arXiv.2010.14929)
2. Ji&#345;&#237; Vlach and Kishore Singhal "Computer Methods for Circuit Analysis and Design" 2nd edition, [Springer New York, NY (1993)](https://link.springer.com/book/9780442011949)
3. Stephen A. Maas "Nonlinear Microwave and RF Circuits" 2nd edition, [Artech House (1997)](https://us.artechhouse.com/Nonlinear-Microwave-and-RF-Circuits-Second-Edition-P1097.aspx)
4. Jos&#233; Carlos Pedro, David E. Root, Jianjun Xu, and Lu&#237;s C&#243;timos Nunes. "Nonlinear Circuit Simulation and Modeling: Fundamentals for Microwave Design" The Cambridge RF and Microwave Engineering Series, [Cambridge University Press (2018)](https://www.cambridge.org/core/books/nonlinear-circuit-simulation-and-modeling/1705F3B449B4313A2BE890599DAC0E38)
5. David E. Root, Jan Verspecht, Jason Horn, and Mihai Marcu. "X-Parameters: Characterization, Modeling, and Design of Nonlinear RF and Microwave Components" The Cambridge RF and microwave engineering series, [Cambridge University Press (2013)](https://www.cambridge.org/sb/academic/subjects/engineering/rf-and-microwave-engineering/x-parameters-characterization-modeling-and-design-nonlinear-rf-and-microwave-components)
6. Kaidong Peng, Rick Poore, Philip Krantz, David E. Root, and Kevin P. O'Brien "X-parameter based design and simulation of Josephson traveling-wave parametric amplifiers for quantum computing applications" [IEEE International Conference on Quantum Computing & Engineering (QCE22) (2022)](http://arxiv.org/abs/2211.05328)


# Philosophy

The motivation for developing this package is to simulate the gain and noise performance of ultra low noise amplifiers for quantum computing applications such as the [Josephson traveling-wave parametric amplifier](https://www.science.org/doi/10.1126/science.aaa8525), which have thousands of linear and nonlinear circuit elements.

We prioritize speed (including compile time and time to first use), simplicity, and scalability.

# Related packages and software
* [Xyce.jl](https://github.com/JuliaComputing/Xyce.jl) provides a wrapper for [Xyce](https://xyce.sandia.gov/), the open source parallel circuit simulator from Sandia National Laboratories which can perform time domain and harmonic balance method simulations.
* [NgSpice.jl](https://github.com/JuliaComputing/Ngspice.jl) and [LTspice.jl](https://github.com/cstook/LTspice.jl) provide wrappers for [NgSpice](http://ngspice.sourceforge.net/) and [LTspice](https://www.analog.com/en/design-center/design-tools-and-calculators/ltspice-simulator.html), respectively.
* [ModelingToolkit.jl](https://github.com/SciML/ModelingToolkit.jl) supports time domain circuit simulations from [scratch](https://mtk.sciml.ai/stable/tutorials/acausal_components) and using their [standard library](https://docs.sciml.ai/ModelingToolkitStandardLibrary/stable/tutorials/rc_circuit/)
* [ACME.jl](https://github.com/HSU-ANT/ACME.jl) simulates electrical circuits in the time domain with an emphasis on audio effect circuits.
* [Cedar EDA](https://cedar-eda.com) is a Julia-based commercial cloud service for circuit simulations.
* [Keysight ADS](https://www.keysight.com/us/en/products/software/pathwave-design-software/pathwave-advanced-design-system.html), [Cadence AWR](https://www.cadence.com/en_US/home/tools/system-analysis/rf-microwave-design/awr-microwave-office.html), [Cadence Spectre RF](https://www.cadence.com/en_US/home/tools/custom-ic-analog-rf-design/circuit-simulation/spectre-rf-option.html), and [Qucs](http://qucs.sourceforge.net/) are capable of time and frequency domain analysis of nonlinear circuits. [WRSPICE](http://wrcad.com/wrspice.html) performs time domain simulations of Josephson junction containing circuits and frequency domain simulations of linear circuits.

# Funding
We gratefully acknowledge funding from the [AWS Center for Quantum Computing](https://aws.amazon.com/blogs/quantum-computing/announcing-the-opening-of-the-aws-center-for-quantum-computing/) and the [MIT Center for Quantum Engineering (CQE)](https://cqe.mit.edu/).
