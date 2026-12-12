"""
    JosephsonCircuits

A simulator for superconducting circuits containing Josephson junctions,
capacitors, inductors, mutual inductors, resistors, and multiport
scattering parameter blocks, in the frequency domain and in time.

Circuits are solved by harmonic balance in a modified nodal analysis
formulation in the node flux basis. A strong periodic drive (the pump) is
solved with [`hbnlsolve`](@ref), the circuit is linearized about that
operating point and swept over weak signal frequencies with
[`hblinsolve`](@ref), and [`hbsolve`](@ref) runs the two in sequence. From
the linearized solution the package computes scattering parameters, noise
scattering parameters, quantum efficiency, commutation relations, and
adjoint-method sensitivities with respect to component values or, through
[`designsensitivities`](@ref), to the design parameters of a Julia
function which gives the circuit's values.

The same compiled circuit, on the same node flux unknowns, can also be
integrated directly in physical time with [`transientsolve`](@ref), for
pulsed drives and for drives with more tones than a harmonic grid can
hold, with the exact tangent and adjoint of the recorded time steps.

A circuit is written as a [`Circuit`](@ref) of typed component models;
the netlist of `(name, node1, node2, value)` tuples is deprecated and is
converted to one. The stages a circuit passes through, and the files that
implement them, are listed next to the `include` statements below.
"""
module JosephsonCircuits

import Graphs
import ArnoldiMethod
import FFTW
import KLU
# the orderings of `kluordered` come from the CHOLMOD library that ships
# with SparseArrays
import SparseArrays.CHOLMOD
import SparseArrays.LibSuiteSparse
import KernelAbstractions
import KernelAbstractions: @kernel, @index, @Const, @localmem, @synchronize, CPU, Backend
import Atomix
import UUIDs
import AxisKeys
import PrecompileTools
import Preferences
import Random
import StaticArrays
import FastInterpolations
import FunctionWrappers: FunctionWrapper

using LinearAlgebra
using LinearAlgebra: BlasInt
using Base.Cartesian: @nexprs
using SparseArrays
using Touchstone

# === physical constants ===
#
# The flux quanta follow from the Planck constant and the elementary
# charge, both exact in the SI.

"""
    const planck_constant

The Planck constant `h`, 6.62607015e-34 J*s, exact in the SI.
"""
const planck_constant = 6.62607015e-34

"""
    const reduced_planck_constant

The reduced Planck constant `hbar = h/(2*pi)` in J*s.
"""
const reduced_planck_constant = planck_constant/(2*pi)

"""
    const elementary_charge

The elementary charge `e`, 1.602176634e-19 C, exact in the SI.
"""
const elementary_charge = 1.602176634e-19

"""
    const phi0

The reduced magnetic flux quantum `hbar/(2e)` in Weber (equivalently
H*A). This is the flux scale that relates a Josephson junction's inductance
to its critical current, `Ic = phi0/Lj`, and the unit in which the branch
phases of the harmonic balance solution are measured.
"""
const phi0 = reduced_planck_constant/(2*elementary_charge)

"""
    const Phi0

The magnetic flux quantum `h/(2e)` in Weber (equivalently H*A), `2*pi*phi0`.
"""
const Phi0 = planck_constant/(2*elementary_charge)

"""
    const speed_of_light

The speed of light in vacuum, 2.99792458e8 m/s, the default phase velocity
of a [`TransmissionLine`](@ref).
"""
const speed_of_light = 2.99792458e8

"""
    const boltzmann_constant

The Boltzmann constant `k_B`, 1.380649e-23 J/K, used with
[`reduced_planck_constant`](@ref) to convert a physical temperature into
the thermal occupation of a mode (see [`thermaloccupation`](@ref)) and a
noise in quanta into a noise temperature (see [`noisetemperature`](@ref)).
"""
const boltzmann_constant = 1.380649e-23


# === source files, in the order a circuit passes through them ===
#
# The directories are the chapters of the analysis: a circuit is written,
# parsed and compiled to flat tables and matrices (circuit/); a harmonic
# balance system is assembled from them (harmonics/); it is solved for the
# pump (solvers/), then linearized and swept for the signals and their
# noise, quantum efficiency and sensitivities (linearized/); and the
# scattering parameters meet the network library (networks/) and the SPICE
# tools (spice/). Within a chapter the files are in reading order where
# the dependencies allow it; where a file is placed for a reason other
# than flow order, the reason is noted next to it.

# The threads of the session, which the sweeps, batches, connections and
# fits of every chapter run their chunks of work on, ahead of them all.
include("tasks.jl")

# --- circuit/: writing a circuit and turning it into matrices -----------
# How a component value is written (a number, a name, a frequency
# dependent closure, or with Symbolics a symbolic value) and how it
# becomes a number.
include("circuit/values.jl")
include("circuit/laplace.jl")
# one validator per physical contract, which every entry point calls
include("circuit/contracts.jl")
# The component models: lumped elements, ports, nonlinear inductors, and
# multiport scattering and Gaussian channel blocks with the matrix
# providers their frequency dependent data comes from.
include("circuit/components.jl")
include("circuit/vectorfit.jl")
# The typed `Circuit` the user writes, the parse of one hierarchy level
# and the node naming and sorting helpers `compile` uses.
include("circuit/parse.jl")
# Flattening the hierarchy (`elaborate`) and lowering it to the integer
# indexed tables the matrix builders read (`compile`).
include("circuit/compile.jl")
include("circuit/graph.jl")      # the branches and the components of the nodes
include("circuit/matrices.jl")   # capacitance and inverse inductance matrices
include("harmonics/sparse.jl")   # sparse matrix helpers shared by the solvers
include("circuit/bind.jl")       # binding values and pattern-fixed assembly
include("circuit/mna.jl")        # the modified nodal analysis augmentation

# Stamps of multiport scattering blocks into the harmonic balance system:
# a linearized/ concern, included before the harmonics chapter because its
# direct current treatment dispatches on the stamped block type.
include("linearized/scatteringblocks.jl")

# --- harmonics/: the pieces a harmonic balance system is assembled from -
include("harmonics/layout.jl")   # the equivalent real representation and the canonical state
include("harmonics/directcurrent.jl") # everything about direct current, gauge to block
include("harmonics/complexjacobian.jl") # the holomorphic (complex) Jacobian
include("harmonics/pattern.jl")  # sparsity patterns of device stamps
include("harmonics/assembly.jl") # assembly of the real Jacobian structure
include("harmonics/nonlinearterm.jl") # the Josephson nonlinearity, forward map
include("harmonics/nonlineartermtranspose.jl") # ...and its transpose for adjoints
include("harmonics/frequencies.jl") # frequency grids and transform plans
# The system itself: residual, products, assembled Jacobians.
include("harmonics/system.jl")
# The linearized system: the operating point assembled into one matrix per
# signal frequency.
include("linearized/system.jl")

# --- solvers/: the linear algebra the system is handed to ---------------
include("solvers/options.jl")    # the methods, preconditioners and factorizations a caller composes
include("solvers/residualscale.jl") # the scale of the residual, equation by equation
include("solvers/solverinfo.jl") # the per stage records and stall diagnostics
include("solvers/factorizations.jl") # sparse factorizations, their cache and solves
include("solvers/linesearch.jl") # the backtracking line search both loops share
include("solvers/newton.jl")     # Newton with an assembled Jacobian
include("solvers/preconditioners.jl") # the preconditioner interface and the solve record
include("solvers/gmres.jl")      # GMRES and the linear solver objects
include("solvers/newtonkrylov.jl") # the Newton-Krylov driver
include("solvers/cudss.jl")      # the cuDSS factorization type (host stubs)
include("solvers/modecoupling.jl") # the mode coupling preconditioner family
include("solvers/densekernels.jl") # the host's small dense kernels of the structured LU
include("solvers/blockclusters.jl") # node orders, node block entries, dense kernels, memory budgets
include("linearized/blockfactorization.jl") # the same blocks batched over a sweep
# The canonical operators and the preconditioner wrapper of the direct
# current block; it must follow the abstraction it implements in
# solvers/preconditioners.jl.
include("harmonics/canonical.jl")

# --- the harmonic balance solves ----------------------------------------
# The entry point `hbsolve`, the result types both solves return, and the
# docstring fragments shared between the three solver docstrings.
include("linearized/outputs.jl") # scattering parameters, noise and quantum efficiency, what the sweep computes at each frequency
include("linearized/hbsolve.jl")
include("solvers/hbnlsolve.jl")
include("linearized/hblinsolve.jl")
include("solvers/structuredfactorization.jl") # shared CPU pump and sweep block factors
include("linearized/polecomponents.jl")
include("linearized/poles.jl")
include("linearized/polecontour.jl")
include("linearized/polematching.jl")
# The device sweep dispatches on the linearized solve's own array types, so
# it follows hblinsolve.jl; its scattering block evaluation and noise
# reductions come first because the sweep drives them.
include("linearized/devicescattering.jl")
include("linearized/devicenoise.jl")
include("linearized/devicesweep.jl")
include("linearized/devicestructured.jl")
include("solvers/staged.jl")     # source continuation on a growing harmonic grid
include("solvers/continuation.jl") # natural and pseudo-arclength continuation in the drive scale
include("solvers/cache.jl")      # reusable workspace for repeated solves
include("solvers/problem.jl")    # the system exposed to external solvers

# --- linearized/: sensitivities and outputs -----------------------------
include("linearized/operatingpoint.jl") # the operating point and its implicit differentiation
include("linearized/sensitivities.jl") # the fixed point stamps and the contraction
include("linearized/devicesensitivities.jl") # the contraction on a device sweep
include("linearized/designsensitivities.jl")
include("linearized/keyed.jl")   # keyed array output helpers

# --- transient/: the circuit integrated in time -------------------------
# The same compiled circuit, on the same node flux state and matrices as
# harmonic balance at one mode, stepped in physical time for pulsed and
# many tone drives; the Jacobian of a step is the real Jacobian of
# harmonic balance with the step's linear term folded in.
include("transient/system.jl")
include("transient/constraints.jl")
include("transient/solve.jl")
include("transient/lobatto.jl") # the Lobatto IIIA rule
include("transient/collocation.jl")
include("transient/staticlu.jl") # the batched LU of the stage matrices on a static pivot sequence
include("transient/batch.jl")
include("transient/sensitivity.jl")
include("transient/iq.jl")       # windowed I/Q of a port trace and its transpose
include("transient/quantum.jl")  # photon normalized temporal modes of a port trace
include("transient/noise.jl")    # the physical baths, and the noise
# the period map of hbstability, a pump period of the transient carried by
# its tangent
include("linearized/polemonodromy.jl")

# --- networks/: the network library -------------------------------------
include("networks/parameters.jl") # S, Z, Y, ABCD, ... conversions
include("networks/networks.jl")  # closed form networks (lines, couplers, ...)
include("networks/connections.jl") # connecting scattering parameter networks
include("networks/quantumoptics.jl") # symplectic and Bogoliubov utilities
# Phase unwrapping, copied from DSP.jl (see the license header in the file).
include("networks/unwrap.jl")

# --- spice/: exporting SPICE netlists and running them ------------------
include("spice/export.jl")
include("spice/utils.jl")
include("spice/wrapper.jl")
include("spice/raw.jl")
include("spice/transient.jl") # the transient run through WRspice

# The deprecated tuple netlist: its conversion to a `Circuit`, the tuple
# forms of the entry points and the netlist file reader and writer, and the
# deprecated entry points, kept so that older scripts keep running with a
# warning.
include("circuit/legacy.jl")

# Helpers the test suite uses to print and compare solver output.
include("testutils.jl")


"""
    LjtoIc(Lj)

The critical current `Ic = phi0/Lj` in Amperes of a Josephson junction
with junction inductance `Lj` in Henries.

# Examples
```jldoctest
julia> LjtoIc(100e-12)
3.2910597847545335e-6
```
"""
function LjtoIc(Lj)
    return phi0./Lj
end

"""
    IctoLj(Ic)

The junction inductance `Lj = phi0/Ic` in Henries of a Josephson junction
with critical current `Ic` in Amperes.

# Examples
```jldoctest
julia> IctoLj(1e-6)
3.291059784754534e-10
```
"""
function IctoLj(Ic)
    # Lj = phi0/Ic has the same form as Ic = phi0/Lj
    return LjtoIc(Ic)
end

# === precompilation workloads ===
#
# The `warmup*` functions below exercise the main code paths so that
# PrecompileTools can compile them when the package is installed rather
# than on first use. The test suite also calls them and compares their
# output against stored reference values, so changing what they compute
# requires updating test/JosephsonCircuits.jl, which holds the fixtures
# of the same circuit that are not part of the workload.

# The circuit every warmup shares: a single junction parametric amplifier,
# capacitively coupled to a port which owns its own matched termination.
# It is written in the typed format, which is the input path.
function warmupcircuit(Rleft, Cc, Lj, Cj)
    return Circuit(
        ["P1" => Port(1; Z0 = Rleft), "C1" => Capacitor(Cc),
         "Lj1" => JosephsonJunction(Lj), "C2" => Capacitor(Cj)],
        [Net("1", [("P1",1), ("C1",1)]),
         Net("2", [("C1",2), ("Lj1",1), ("C2",1)]),
         Net("0", [("P1",2), ("Lj1",2), ("C2",2), Ground])])
end

# The component values the warmups solve at, keyed by the names
# `warmupcircuit` was given.
warmupdefs(Rleft, Cc, Lj, Cj) = Dict(
    Lj => 1000.0e-12,
    Cc => 100.0e-15,
    Cj => 1000.0e-15,
    Rleft => 50.0,
)

# The full pump plus signal solve with symbol valued components.
function warmup()

    circuit = warmupcircuit(:Rleft, :Cc, :Lj, :Cj)
    circuitdefs = Dict{Symbol,Complex{Float64}}(
        :Lj => 1000.0e-12,
        :Cc => 100.0e-15,
        :Cj => 1000.0e-15,
        :Rleft => 50.0,
    )

    ws = 2*pi*(4.5:0.5:5.0)*1e9
    wp = (2*pi*4.75001*1e9,)
    sources = [(mode=(1,),port=1,current=0.00565e-6)]
    Nmodulationharmonics = (2,)
    Npumpharmonics = (4,)

    return hbsolve(ws, wp, sources, Nmodulationharmonics,
        Npumpharmonics, circuit, circuitdefs;rtol=1e-12)
end


# The forms the documentation writes, which are what a session starts
# with: the netlist of tuples with symbol names and integer nodes of its
# first calculation, the pumped and the linear sweep of it, and a solve
# cache over the same netlist with values written as parameters, stepped
# through two points, the second of which rebinds the reused system.
function warmupdocumented()
    circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
        (:cc, 1, 2, Capacitor(100.0e-15)),
        (:jj, 2, 0, JosephsonJunction(1000.0e-12)),
        (:cj, 2, 0, Capacitor(1000.0e-15))])
    ws = 2*pi*(4.5:0.5:5.0)*1e9
    wp = (2*pi*4.75001*1e9,)
    sources = [(mode = (1,), port = 1, current = 0.00565e-6)]
    sol = hbsolve(ws, wp, sources, (2,), (4,), circuit)
    hblinsolve(ws, circuit)
    # the sweep's structured factors take node blocks of a few complex
    # modes by kernels of their width (`withkernels`): the five and seven
    # modes of one tone's sweeps of four and six harmonics, beside the
    # three of the solve above
    for Nmodulationharmonics in ((4,), (6,))
        hblinsolve(ws, circuit; nonlinear = sol.nonlinear, Nmodulationharmonics)
    end
    parameterized = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
        (:cc, 1, 2, Capacitor(:Cc)),
        (:jj, 2, 0, JosephsonJunction(:Lj)),
        (:cj, 2, 0, Capacitor(1000.0e-15))])
    cache = hbcache(wp, (4,), sources, parameterized,
        Dict(:Lj => 1000.0e-12, :Cc => 100.0e-15))
    hbsolve!(cache, (Lj = 1000.0e-12,))
    hbsolve!(cache, (Lj = 1010.0e-12,))
    return nothing
end

# The same amplifier pumped by two tones. The tone count is in the type of
# the system, so the pump solve, its preconditioner and the linearized
# sweep, whose structured factors take the modes' layout, compile again
# for it.
function warmuptwotone()
    circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
        (:cc, 1, 2, Capacitor(100.0e-15)),
        (:jj, 2, 0, JosephsonJunction(1000.0e-12)),
        (:cj, 2, 0, Capacitor(1000.0e-15))])
    ws = 2*pi*(4.5:0.5:5.0)*1e9
    wp = (2*pi*4.75001*1e9, 2*pi*4.85001*1e9)
    sources = [(mode = (1, 0), port = 1, current = 0.004e-6),
        (mode = (0, 1), port = 1, current = 0.004e-6)]
    return hbsolve(ws, wp, sources, (2, 2), (4, 4), circuit)
end

# Connecting scattering parameter networks, with symbol and string names,
# with single matrices and with frequency indexed arrays, through both the
# graph based `connectS` and the linear system based `solveS`.
function warmupconnect()
    # define an open
    Sopen = ones(Complex{Float64},1,1)

    # and a short
    Sshort = -ones(Complex{Float64},1,1)

    # and a match
    Smatch = zeros(Complex{Float64},1,1)

    # a splitter
    Ssplitter = Complex{Float64}[-1/3 2/3 2/3;2/3 -1/3 2/3;2/3 2/3 -1/3]

    S1 = rand(Complex{Float64},3,3)
    S2 = rand(Complex{Float64},2,2)

    # with symbols
    networks = [(:S1,S1),(:S2,S2),(:S3,Ssplitter),(:S4,Sopen)]
    connections = [(:S1,:S1,1,2),(:S1,:S2,3,1),(:S3,:S2,2,2),(:S3,:S4,3,1)]
    networkdata, ports = JosephsonCircuits.connectS(networks,connections)
    Sout1 = networkdata[1]

    S = JosephsonCircuits.interconnectS(Ssplitter,Sopen,3,1)
    S = JosephsonCircuits.interconnectS(S,S2,2,2)
    S = JosephsonCircuits.interconnectS(S1,S,3,2)
    S = JosephsonCircuits.intraconnectS(S,1,2)

    # many frequencies
    N = 100

    # define an open
    Sopen = ones(Complex{Float64},1,1,N)

    # and a short
    Sshort = -ones(Complex{Float64},1,1,N)

    # and a match
    Smatch = zeros(Complex{Float64},1,1,N)

    # a splitter
    Ssplitter = zeros(Complex{Float64},3,3,N)
    for i in 1:N
        Ssplitter[:,:,i] .= Complex{Float64}[-1/3 2/3 2/3;2/3 -1/3 2/3;2/3 2/3 -1/3]
    end

    S1 = rand(Complex{Float64},3,3,N)
    S2 = rand(Complex{Float64},2,2,N)

    networks = [("S1",S1),("S2",S2),("S3",Ssplitter),("S4",Sopen)]
    connections = [("S1","S1",1,2),("S1","S2",3,1),("S3","S2",2,2),("S3","S4",3,1)]
    JosephsonCircuits.connectS(networks,connections)
    JosephsonCircuits.solveS(networks,connections)

    networks = [("S1",S1),("S2",S2),("S4",Sopen)]
    connections = [[("S1",1),("S1",2)],[("S1",3),("S2",2),("S4",1)]]
    JosephsonCircuits.connectS(networks,connections)
    JosephsonCircuits.solveS(networks,connections)

    S = JosephsonCircuits.interconnectS(Ssplitter,Sopen,3,1)
    S = JosephsonCircuits.interconnectS(S,S2,2,2)
    S = JosephsonCircuits.interconnectS(S1,S,3,2)
    S = JosephsonCircuits.intraconnectS(S,1,2)

    return true
end

export hbsolve, hbnlsolve, hblinsolve, hbstability, ShiftInvert,
    DenseSpectrum, ContourIntegral, Monodromy, compile,
    symbolicmatrices, numericmatrices, LjtoIc, IctoLj,
    connectS, solveS
export thermaloccupation, effectivetemperature, noisetemperature,
    noisequanta

# `reset!(cache)` is not exported: packages as common as DataStructures
# export a `reset!` of their own, and a script using both would have to
# qualify it; the docstrings name it `JosephsonCircuits.reset!`.
export FrequencyDependent, LaplaceResponse, designsensitivities, designjacobian,
    hbcache, hbsolve!,
    hbnonlinearproblem, JacobianOperator, preconditioner, hbresidual!,
    hbjvp!, hbvjp!, hbjacobian!, hbd2F!, hbd3F!, hbdFdp!,
    setdrive!, drivenresidual!, NewtonKrylov, Newton,
    ExternalSolver, GMRES, Staged, Continuation, Natural, Arclength, Ramp,
    Fallback, Automatic,
    Always, StaleBudget, Backtracking,
    CUDSSFactorization, StructuredFactorization,
    LinearizedReuse, BatchedLUFactorization

# the typed circuit representation and its component models
export Circuit, Interface, Ground, Net, PortRef, PinRef,
    Inductor, Capacitor, Resistor, CurrentSource, Port, MatchedTermination,
    MutualInductor, JosephsonJunction, NonlinearInductor, PolynomialCPR,
    ScatteringParameters, TransmissionLine, RationalScattering, VectorFitting,
    PassivityEnforcement, LinearizedScattering, Passive, Lossless,
    ScatteringLimit, OpenDC, ShortDC, ThroughDC, ScatteringDC,
    ThermalEquilibrium, NoiseCovariance, ConjugateSymmetry, Native

# the circuit integrated in time
export TransientSource, TransientState, transientproblem, transientstate, transientsolve, transientsensitivity,
    transientdemodulate, transienttangent, transientadjoint,
    LobattoIIIA, WRspice, TransientReuse,
    transientiqplan, transientiq!, transientiq, transientiqvjp!,
    transientquantumplan, transientquantum, transientquantum!, transientquantumvjp!,
    transientnoisebaths, transientnoise, transientgain,
    transientquantumefficiency

# The public names which are not exported, written qualified with the
# module's name: `reset!`, the circuit and result types, the errors and
# the pole matching and passivity checks the manual documents with the
# analyses, `KrylovJL` and the host factorizations, the physical constants, and the network library:
# its parameters, closed form networks and connections.
public
    # the circuit and the analyses
    CompiledCircuit, NonlinearHB, LinearizedHB, HB,
    HBNonlinearProblem, matchpoles, passivityassessment, reset!,
    # the results and errors a script receives rather than writes, and
    # the Krylov.jl linear solver and the host factorizations, whose
    # names LinearSolve.jl exports too
    HBStabilityResult, HBCache, TransientSolution,
    TransientBatchSolution, ComponentNotSupportedError,
    TransientStepError, BlockSolveError, KrylovJL,
    KLUFactorization, LUFactorization, QRFactorization,
    # the physical constants
    phi0, Phi0, elementary_charge, speed_of_light, planck_constant,
    reduced_planck_constant, boltzmann_constant,
    # the network parameters and their conversions
    ABCDtoS, ABCDtoS!, AtoB, AtoB!, AtoS, AtoS!, AtoY, AtoY!,
    AtoZ, AtoZ!, BtoA, BtoA!, BtoS, BtoS!, BtoY, BtoY!, BtoZ,
    BtoZ!, StoA, StoA!, StoABCD, StoABCD!, StoB, StoB!, StoT,
    StoT!, StoY, StoY!, StoZ, StoZ!, TtoS, TtoS!, YtoA, YtoA!,
    YtoB, YtoB!, YtoS, YtoS!, YtoZ, YtoZ!, ZtoA, ZtoA!, ZtoB,
    ZtoB!, ZtoS, ZtoS!, ZtoY, ZtoY!,
    # the closed form networks
    ABCD_PiY, ABCD_PiY!, ABCD_TZ, ABCD_TZ!, ABCD_attenuator_Pi,
    ABCD_attenuator_Pi!, ABCD_attenuator_T, ABCD_attenuator_T!,
    ABCD_coupled_tline, ABCD_coupled_tline!, ABCD_seriesZ,
    ABCD_seriesZ!, ABCD_shuntY, ABCD_shuntY!, ABCD_tline, ABCD_tline!,
    A_coupled_tlines, A_coupled_tlines!, CoupledLinesBasis,
    S_circulator_clockwise, S_circulator_clockwise!,
    S_circulator_counterclockwise, S_circulator_counterclockwise!,
    S_directional_coupler, S_directional_coupler!,
    S_directional_coupler_antisymmetric,
    S_directional_coupler_antisymmetric!,
    S_directional_coupler_symmetric, S_directional_coupler_symmetric!,
    S_hybrid_coupler_antisymmetric, S_hybrid_coupler_antisymmetric!,
    S_hybrid_coupler_symmetric, S_hybrid_coupler_symmetric!, S_match!,
    S_open!, S_short!, S_splitter!, Y_C, Y_C!, Y_PiY, Y_PiY!,
    Y_invL, Y_invL!, Y_seriesY, Y_seriesY!, ZC_basis_coupled_tlines,
    Z_L, Z_L!, Z_TZ, Z_TZ!, Z_canonical_coupled_line_circuits,
    Z_coupled_tline, Z_coupled_tline!, Z_invC, Z_invC!, Z_shuntZ,
    Z_shuntZ!, Z_tline, Z_tline!, canonical_coupled_line_circuits,
    coupling_to_even_odd, even_odd_to_coupling, even_odd_to_maxwell,
    even_odd_to_mutual, maxwell_combine, maxwell_to_even_odd,
    maxwell_to_mutual, mutual_to_even_odd, mutual_to_maxwell,
    # the connection of networks
    cascadeS, cascadeS!, connectS!, connectS_initialize,
    interconnectS, interconnectS!, intraconnectS, intraconnectS!,
    solveS!, solveS_initialize

# The precompile workload runs the warmups when the package is installed so
# that type inference and compilation happen then rather than at load time
# or on first call. To see what still gets inferred at run time:
#
#   julia> using SnoopCompileCore, JosephsonCircuits
#   julia> tinf = @snoop_inference JosephsonCircuits.warmupconnect();
#   julia> using SnoopCompile, AbstractTrees
#   julia> print_tree(tinf, maxdepth=100)
#
# See the SnoopCompile.jl tutorials on inference and invalidations.

# The circuit in time on the same amplifier, in the default Lobatto IIIA
# steps: the records the responses read (the phases, the ports and the
# checkpoints), the tangent, the adjoint, the sensitivities and the noise
# of a short record, of a batch of two conditions and of a line with a
# rational block ahead of the junction, which are the paths a first
# transient pays for otherwise. The other integrators compile at their
# first call.
function warmuptransient()
    circuit = warmupcircuit(50.0, 100.0e-15, 1000.0e-12, 1000.0e-15)
    fp, ip = 4.75e9, 0.00565e-6
    pump(t) = t <= 0 ? 0.0 : 2ip*cospi(2fp*t)
    base = transientproblem(circuit; sources = [TransientSource(1, t -> 0.0)])
    problem = transientproblem(base; sources = [TransientSource(1, pump)])
    n, T = 64, 2e-9
    solution = transientsolve(problem, (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
    transientsolve(problem, (0.0, T*(n - 1)/n); dt = T/n)
    checkpointed = transientsolve(problem, (0.0, T*(n - 1)/n); dt = T/n, record = :checkpoints)
    currents = [1e-8*cospi(2*4.7e9*t) for _ in 1:1, t in solution.times]
    weights = [cospi(2*4.7e9*t) for _ in 1:1, t in solution.times]
    transienttangent(solution, currents)
    transientadjoint(solution, weights)
    transienttangent(checkpointed, currents)
    transientadjoint(checkpointed, weights)
    # the sensitivities: a junction alone reads the phases, a capacitor
    # the states, which the checkpoints replay
    transientsensitivity(solution, ["Lj1"])
    transientsensitivity(checkpointed, ["C1", "Lj1"])
    transientadjoint(solution, weights; components = ["Lj1"])
    transientadjoint(checkpointed, weights; components = ["C1", "Lj1"])
    # the measured tone on a bin of the record, and the bath on two bins
    plan = transientquantumplan(solution, solution.times, [2pi*9/T])
    transientnoise(solution, plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan)
    batch = transientsolve([problem, transientproblem(base; sources = [TransientSource(1, t -> pump(t)/2)])],
        (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
    transienttangent(batch, currents)
    transientadjoint(batch, weights)
    transientsensitivity(batch, ["Lj1"])
    # the batch's noise on both methods, of a member and of a range of
    # members, which are views of the batch, and of a checkpointed batch;
    # the pulsed gain of the solution and of the batch
    transientnoise(batch, plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan)
    transientnoise(batch, plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan, method = :forward)
    transientnoise(batch[1], plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan)
    transientnoise(batch[1:2], plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan)
    transientnoise(transientsolve([problem, problem], (0.0, T*(n - 1)/n); dt = T/n, record = :checkpoints),
        plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan)
    transientgain(solution, plan, plan)
    transientgain(batch, plan, plan)
    transienttangent(batch[1], currents)
    # several directions at once, and directions given at the stages
    transienttangent(solution, cat(currents, currents; dims = 3))
    transienttangent(solution, [currents[1, i] for _ in 1:1, _ in 1:3, i in 1:n, _ in 1:1])
    # a windowed measurement with an envelope
    half = solution.times[1:n÷2]
    windowed = transientquantumplan(solution, half, [2pi*9/T]; envelopes = reshape(sinpi.((half .- half[1]) ./ (T/2)) .^ 2, :, 1))
    transientnoise(solution, windowed; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T])
    transientgain(solution, windowed, windowed)
    # a line and a lossy rational block ahead of the junction: the line
    # history, the block states and their noise, on both noise methods
    a = 2pi*4e9
    block = RationalScattering(-a .* Matrix(1.0I, 2, 2), a .* Matrix(1.0I, 2, 2), 0.8 .* [0.0 1.0; 1.0 0.0],
        zeros(2, 2); zref = 50.0)
    front = Circuit([("p1", "1", "0", Port(1; Z0 = 50.0)), ("line", "1", "2", TransmissionLine(50.0, 0.02)),
        ("b", "2", "3", block), ("cc", "3", "4", Capacitor(100.0e-15)),
        ("jj", "4", "0", JosephsonJunction(1000.0e-12)), ("cj", "4", "0", Capacitor(1000.0e-15))])
    fronted = transientsolve(transientproblem(front; sources = [TransientSource(1, pump)]),
        (0.0, T*(n - 1)/n); dt = T/n, record = :phases)
    transienttangent(fronted, currents)
    transientadjoint(fronted, weights)
    transientnoise(fronted, plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan)
    transientnoise(fronted, plan; frequencies = 2pi .* [8/T, 9/T], weights = [2pi/T, 2pi/T], inputs = plan, method = :forward)
    # the sensitivity with a line and a block, whose endpoint the
    # components perturb
    transientsensitivity(fronted, ["jj"])
    transientadjoint(fronted, weights; components = ["jj"])
    return nothing
end

# The poles of the same amplifier: its period map about its pump, every
# mode with its profile and the error of its rate, and its poles without
# a pump, which a first call of hbstability pays for otherwise.
function warmuppoles()
    circuit = warmupcircuit(50.0, 100.0e-15, 1000.0e-12, 1000.0e-15)
    pump = hbnlsolve((2pi*4.75e9,), (4,), [(mode = (1,), port = 1, current = 0.00565e-6)], circuit)
    hbstability(circuit; nonlinear = pump, Nmodulationharmonics = (2,), method = Monodromy(steps = 16))
    hbstability(circuit)
    return nothing
end

# The fit of sampled scattering data to a rational block, through
# `RationalScattering`: a lossy two port with one real pole, sampled over
# the band, searched for its order; and the same scaled so that its fit
# stands above one below the band, which the enforcement corrects before
# its sweep certifies the fit and the realization is built.
function warmupfit()
    a = 2pi*4e9
    block = RationalScattering(-a .* Matrix(1.0I, 2, 2), a .* Matrix(1.0I, 2, 2), 0.8 .* [0.0 1.0; 1.0 0.0],
        zeros(2, 2); zref = 50.0)
    ws = 2pi .* collect(range(1e9, 8e9; length = 40))
    S = zeros(ComplexF64, 2, 2, length(ws))
    evaluateprovider!(S, block.provider, ws)
    RationalScattering(ScatteringParameters((ws, S); nports = 2, zref = 50.0); tol = 1e-6)
    RationalScattering(ScatteringParameters((ws, 1.26 .* S); nports = 2, zref = 50.0), 4)
    return nothing
end

# the `device_precompile` preference (`performance.md`), which the
# extensions read when they precompile, so that setting or deleting it
# precompiles them again, and with which they say when they precompile
# without running the device workload
deviceprecompilepreference() = Preferences.load_preference(@__MODULE__, "device_precompile", false)
# The device workload of an extension, called when the extension
# precompiles: `run()` with the package's workload enabled and
# `functional()` true, returning what it returns, else `nothing`. A failed
# workload warns, and the paths compile at their first call. Julia 1.11
# runs no device workload: there, device code compiled while a package
# precompiles fails to load its kernels. The workload is called through
# `invokelatest`, a barrier inference does not cross: a plain call is
# inferred, and its device paths compiled into the extension, whether or
# not the workload runs.
function precompiledevice(run, functional, extension::AbstractString)
    requested = deviceprecompilepreference()
    (ccall(:jl_generating_output, Cint, ()) == 1 && PrecompileTools.workload_enabled(@__MODULE__)) ||
        return nothing
    if VERSION < v"1.12"
        requested === false || @warn "device_precompile is set, but the $(extension) extension precompiles " *
            "its device paths on Julia 1.12 or later only: they compile at their first call."
        return nothing
    end
    if !functional()
        requested === false || @warn "device_precompile is set, but the $(extension) extension precompiles " *
            "without a functional device: its device paths compile at their first call. Precompile " *
            "inside a job on a GPU node."
        return nothing
    end
    try
        return Base.invokelatest(run)
    catch e
        @warn "The $(extension) extension's device workload failed; its device paths compile at their " *
            "first call" exception = (e, catch_backtrace())
        return nothing
    end
end

# the workload in a file of its own, included at precompilation only: a
# workload written here is expanded, inferred and compiled on Julia 1.11
# even when its preference disables it
PrecompileTools.@setup_workload begin
    include("precompile.jl")
end

end # module JosephsonCircuits
