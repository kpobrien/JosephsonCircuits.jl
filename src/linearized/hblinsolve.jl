# =========================================================================
# The linearized harmonic balance frequency sweep.
# =========================================================================

"""
    hblinsolve(w, circuit, circuitdefs; Nmodulationharmonics = (0,),
        nonlinear = nothing, threewavemixing = false,
        fourwavemixing = true, maxharmonics = Nmodulationharmonics,
        maxintermodorder = Inf, nbatches = Base.Threads.nthreads(),
        returnS = true, returnSnoise = false,
        returnCnoise = false, returnVout = false, returnQE = true,
        returnCM = true, returnnbar = true,
        returnnodeflux = false, returnnodefluxadjoint = false,
        returnvoltage = false, returnvoltageadjoint = false,
        keyedarrays = true, temperature = 0.0,
        sensitivitynames::AbstractVector = String[],
        sensitivityresidual = nothing, sensitivitymode = :auto,
        returnSsensitivity = false,
        factorization = nothing, backend = CPU(), reuse = nothing)

Sweep the weak signal frequencies `w` through the circuit linearized about
the operating point `nonlinear` found by [`hbnlsolve`](@ref), or through
the linear circuit when `nonlinear = nothing`. Any number of signal and
idler modes, ports and pumps is supported. The scattering parameters,
noise scattering parameters, quantum efficiency, commutation relations,
node fluxes and voltages, and sensitivities are computed on request.

$(_DOC_STABLELINEARIZATION)

The linearized system is solved in the same modified nodal analysis
formulation as the nonlinear one (see [`hbnlsolve`](@ref)), without gauge
fixing rows because a mode at (numerically) zero total frequency is
rejected with an `ArgumentError`; estimate a direct current limit from a
sequence of decreasing nonzero frequencies instead. Two modes which
commensurate pump tones put at one frequency are rejected the same way,
as [`hbnlsolve`](@ref) rejects them: write such tones as one. A signal
and its idler at one frequency, at the degenerate point of an amplifier,
are two modes of opposite sign and are kept; the noise outputs treat
them as independent inputs, the limit of the nondegenerate amplifier.

# Arguments
- `w`: the signal angular frequency or frequencies in radians per second,
    a real number or any iterable of them.
- `circuit`: a typed [`Circuit`](@ref) or a [`CompiledCircuit`](@ref). A
    `Circuit` is compiled with the default node ordering; for another one,
    pass `compile(circuit; sorting = ...)`.
- `circuitdefs`: a dictionary from the symbols or symbolic variables used
    as component values to their numerical values. Optional when every
    component value is numeric.

# Keywords
- `Nmodulationharmonics = (0,)`: how many harmonics of each pump to retain
    around the signal, which sets the signal and idler modes; `(0,)` is
    the signal alone.
- `nonlinear = nothing`: the [`NonlinearHB`](@ref) operating point to
    linearize about, or `nothing` for a linear circuit. The sweep reads
    the pump modulation, the Fourier coefficients of the derivative of
    each junction's current-phase relation, off the operating point, and
    every component value, the junction inductances included, from
    `circuitdefs`. An operating point solved at other values is therefore
    a pump held fixed while the values move, which is what the
    sensitivities at a fixed operating point differentiate; for the
    circuit's own operating point, solve it at the same values, as
    [`hbsolve`](@ref) does. One solved for a circuit of other equations,
    with other components, kinds of component, nodes, current-phase
    relations, couplings, ports or scattering blocks, or whose relations
    or blocks were changed in place since, is refused, and so is one of
    the same circuit with its components listed in another order (see
    [`checkoperatingpoint`](@ref)); the temperatures are this circuit's.
- `threewavemixing = false`: retain the odd pump harmonics around the
    signal, through which three wave mixing couples the modes.
- `fourwavemixing = true`: retain the even pump harmonics around the
    signal, through which four wave mixing couples the modes.
- `maxharmonics = Nmodulationharmonics`: an upper bound on the absolute
    harmonic index retained for each pump; see [`truncfreqs`](@ref).
- `maxintermodorder = Inf`: keep a mode which mixes two or more pumps
    only when its absolute harmonic indices sum to at most this order.
    Every harmonic of a single pump is kept up to its cap in
    `maxharmonics` whatever the order, so with one pump it removes
    nothing (see [`truncfreqs`](@ref)).
$(_DOC_NBATCHES)
$(_DOC_RETURNS)
$(_DOC_TEMPERATURE)
$(_DOC_SENSNAMES)
- `sensitivityresidual = nothing`: the derivatives of the harmonic balance
    residual with respect to each component value, the columns of
    [`calcresidualsensitivity`](@ref), to include the shift of the
    operating point in the sensitivities; [`hbsolve`](@ref) supplies
    these. Without them the pump operating point is held fixed.
$(_DOC_SENSMODE)
$(_DOC_SSENS)
- `factorization = nothing`: the factorization of the linearized system
    matrix at each frequency: [`StructuredFactorization`](@ref), node
    blocks of `Nmodes` unknowns per node which stay diagonal in the modes
    where only linear components fill them, on either backend,
    [`KLUFactorization`](@ref) or [`LUFactorization`](@ref) on the host,
    and [`CUDSSFactorization`](@ref) on a device with CUDSS.jl loaded,
    batched. `nothing` takes `StructuredFactorization()` on both, at every
    tone count ([`linearizedfactorization`](@ref)). Its plan, the matching
    of node blocks and their order, is made once a sweep from the matrix at
    the first frequency of `w`, matched by its equilibrated values on both
    backends ([`matchsweep!`](@ref)), the blocks whose pivots fail there, on a
    device those whose pivots the first batch of frequencies replaces,
    delayed to the end of the order ([`searchedplan`](@ref
    JosephsonCircuits.StructuredLU.searchedplan), [`delaysweep!`](@ref)),
    so reordering or splitting `w` changes the
    results at the level of rounding, within the solves' accuracy. The host's batches each
    hold factors of their own, and as many run at once as fit in the free
    memory less a margin ([`concurrentbatches`](@ref)): fewer than `nbatches` when
    they do not all fit, never fewer than one, and an `ArgumentError` naming
    the bytes when one exceeds the host's memory. The structured factorization pivots only within its node
    blocks, so a nonsingular matrix can have a singular one, and a small
    pivot which needs a row interchange across nodes can leave its factors
    inaccurate. Every solve of a sweep, on the host through any
    factorization and on a device, is therefore measured on its residual
    against the assembled matrix and accepted where its componentwise
    backward error is within ten epsilons, the error of a backward stable
    solve; above that it is refined while each step at least halves the
    error, and where the refinement stalls, the rows which read only
    entries of rounding size are judged by row, and no row more closely
    than the rounding of its coefficients. A solve still above the
    acceptance takes one recovery, and a frequency whose solve is above
    it after that is refused: its outputs are `NaN`, `solverinfo` counts
    it as `unresolved` and one warning names the frequencies; no other
    factorization is taken. `solverinfo` counts the host's solves
    checked as `checked`. The check costs a residual a solve, one pass
    over the matrix's stored entries for every right-hand side.
    `StructuredFactorization(check = false)` takes no residual, faster:
    only the solves of factors whose matching moved a row block or does
    not suit the frequency's values, or whose solution is not finite, are
    checked, so a solve can be inaccurate far beyond the system's
    condition. The recovery of the host's structured factors, at a
    frequency with a singular block or a solve above the acceptance, is
    a factorization of the frequency with a matching and a plan of its
    own values, its failed blocks delayed, as a device sweep does, and
    with KLU where those factors meet a singular block or their solve
    misses the acceptance; `solverinfo` counts the frequency as
    `recovered`. Each worker searches for such a plan at its first
    recovery and keeps it for its later ones, which factorize it again
    where its matching suits their values and search again where it does
    not; where the search finds the sweep's own plan, its later recoveries
    are KLU's. Which factorization a recovered frequency takes thus depends
    on how `nbatches` splits the frequencies among the workers; each split's
    solve passes the same acceptance, and the difference of
    their results grows with the condition of the frequency's system.
    [`KLUFactorization`](@ref)'s recovery is a factorization with pivots
    of the frequency's own values; the other host factorizations have
    none. On a device the systems of a batch of frequencies are
    factorized together in the nested dissection of the node graph, with
    the matching made once a sweep from the matrix at the first frequency,
    and a frequency whose solve misses the acceptance is factorized again
    on its own with a matching of its own values, `checked` and
    `recovered` in `solverinfo`, as cuDSS's sweep does, and by cuDSS's
    factorization with matching when CUDSS.jl is loaded and the
    structured factors with matching miss it still
    ([`resolvematched!`](@ref)). [`QRFactorization`](@ref) is refused: the noise, the    taken. [`QRFactorization`](@ref) is refused: the noise, the
    sensitivities and the adjoint node outputs solve the transposed system
    on the factors of each frequency, which the sparse QR does not provide.
    Where the transposed system is solved and the outputs read the
    forward solutions only at the ports (the noise outputs without the
    node fluxes, the voltages or the sensitivities), the port responses
    are read from the transposed solutions and the system itself is not
    solved, on the host as on a device.
    The sweep factorizes in double precision: a `CUDSSFactorization` or a
    `StructuredFactorization` with another `precision` is refused.
$(_DOC_LINBACKEND)
- `reuse = nothing`: a [`LinearizedReuse`](@ref), which keeps what a device
    sweep builds (its batches, their staging, and its factors' plan or
    cuDSS's analysis) for the
    next device sweep of a system with the same pattern, modes, frequency
    count and outputs, which rewrites the values rather than building them
    again, as a gain map's points do; a sweep on the host does not read
    it.
- `symfreqvar = nothing`: deprecated, the parameter a frequency dependent
    value was written as an expression in. Write the value as a
    [`FrequencyDependent`](@ref) closure of the frequency instead.
- `returnZ`, `returnZadjoint`, `returnZsensitivity`,
    `returnZsensitivityadjoint`: removed; passing any of them warns.
    Compute impedances from the scattering parameters instead.

# Returns
- `LinearizedHB`: the linearized solution; see [`LinearizedHB`](@ref).

# Examples
```jldoctest
circuit = Circuit(
    [:p1 => Port(1; Z0 = :Rleft),
     :l1 => Inductor(:Lm),
     :l2 => Inductor(:Lm),
     :k1 => MutualInductor(:K1, :l1, :l2),
     :cc => Capacitor(:Cc),
     :jj3 => JosephsonJunction(:Lj),
     :jj4 => JosephsonJunction(:Lj),
     :cj => Capacitor(:Cj),
     :gnd => Ground()],
    [[(:p1, 1), (:l1, 1), (:cc, 1)],
     [(:cc, 2), (:l2, 1), (:jj4, 1), (:cj, 1)],
     [(:l2, 2), (:jj3, 1)],
     [(:p1, 2), (:l1, 2), (:jj3, 2), (:jj4, 2), (:cj, 2), (:gnd, 1)]])
circuitdefs = Dict{Symbol,Complex{Float64}}(
    :Lj =>2000e-12,
    :Lm =>10e-12,
    :Cc => 200.0e-15,
    :Cj => 900e-15,
    :Rleft => 50.0,
    :Rright => 50.0,
    :K1 => 0.9,
)

Idc = 1e-6*0
Ip=5.0e-6
wp=2*pi*5e9
ws=2*pi*5.2e9
# modulation settings
Npumpharmonics = (16,)
Nmodulationharmonics = (2,)
threewavemixing=false
fourwavemixing=true

nonlinear=hbnlsolve(
    (wp,),
    Npumpharmonics,
    [
        (mode=(0,),port=1,current=Idc),
        (mode=(1,),port=1,current=Ip),
    ],
    circuit,circuitdefs;dc=true,odd=fourwavemixing,even=threewavemixing)

linearized = JosephsonCircuits.hblinsolve(ws,
    circuit, circuitdefs; Nmodulationharmonics = Nmodulationharmonics,
    nonlinear = nonlinear, threewavemixing=false,
    fourwavemixing=true, returnnodeflux=true, keyedarrays = false)
isapprox(linearized.nodeflux[:, :, 1],
    ComplexF64[9.9710247e-12 - 6.4969574e-14im 4.1038803e-15 - 5.4827649e-17im 1.8800941e-14 - 2.4486235e-16im;
     4.1012274e-15 - 1.5739758e-16im 1.0122555e-11 - 1.9579258e-13im -1.3339106e-15 + 5.1109092e-17im;
     1.8801186e-14 + 2.2521165e-16im -1.3347983e-15 - 1.5588056e-17im 9.9346965e-12 + 5.9535252e-14im;
     -7.5189204e-12 + 4.9043116e-14im 9.429854e-13 - 6.4338888e-15im 5.1933438e-12 - 3.3701835e-14im;
     7.5108044e-14 - 1.441184e-15im 1.5880415e-12 - 3.071641e-14im -3.0163552e-14 + 5.7628299e-16im;
     6.7046559e-12 + 3.9870563e-14im -4.9349771e-13 - 2.786924e-15im -2.2848852e-11 - 1.3700897e-13im;
     -1.6478932e-11 + 1.0742503e-13im 9.3800228e-13 - 6.3757553e-15im 5.1701213e-12 - 3.3440622e-14im;
     7.0277033e-14 - 1.2778916e-15im -7.5160529e-12 + 1.4537689e-13im -2.8570197e-14 + 5.2285147e-16im;
     6.6811977e-12 + 3.9629044e-14im -4.9182556e-13 - 2.7702393e-15im -3.1763778e-11 - 1.90433e-13im],
    rtol = 1e-6)

# output
true
```
"""
function hblinsolve(w, circuit::CompilableCircuit,
    circuitdefs::AbstractDict = Dict{Symbol,Any}(); Nmodulationharmonics = (0,),
    threewavemixing::Bool = false, fourwavemixing::Bool = true,
    maxharmonics = Nmodulationharmonics, maxintermodorder = Inf,
    symfreqvar = nothing, kwargs...)

    # compile the circuit; the matrices are assembled by the method below
    # at the signal mode count
    psc = compile(circuit)
    # the deprecated symbolic frequency variable, in circuit/legacy.jl
    isnothing(symfreqvar) || (psc = frequencydependentcircuit(psc,
        circuitdefs, symfreqvar, :hblinsolve))

    signalfreq = signalfrequencies(Nmodulationharmonics; threewavemixing,
        fourwavemixing, maxintermodorder, maxharmonics)

    # every other keyword is the sweep's, with its defaults there. They are
    # handed over through `invokelatest`, a barrier inference does not
    # cross: keywords of unknown type, as from a first call in a closure or
    # under `@time`, would otherwise have the sweep inferred for the
    # declared type of each of its keywords, the paths of every option the
    # call does not take included, rather than compiled for the ones it is
    # given
    return Base.invokelatest(hblinsolve, w, psc, circuitdefs, signalfreq;
        kwargs...)
end


"""
    hblinsolve(w, psc::CompiledCircuit, circuitdefs,
        signalfreq::Frequencies; nonlinear = nothing, kwargs...)

The linearized sweep on an already compiled circuit `psc`, at the signal
mode set `signalfreq`. `circuitdefs` is the usual
dictionary; in its place the vector of resolved component values `nm.vvn` of
a [`CircuitMatrices`](@ref) already built for the circuit is accepted, which
is what [`hbsolve`](@ref) passes so that the values are resolved once; the sweep
`w` is a real number or any iterable of them ([`sweepfrequencies`](@ref)).
This is what the other methods call after building those; it takes every keyword
of the general method except the ones which describe the mode set
(`Nmodulationharmonics`, `threewavemixing`, `fourwavemixing`,
`maxharmonics`, `maxintermodorder`). Among them are the design parameter
sensitivity keywords described under [`hbsolve`](@ref) (`sensitivitypairs`,
`sensitivityblockpairs`, `nsensitivityparameters`, `sensitivitylabels`),
which the general method passes on, and `debuglsys = false`, which returns
the [`HBLinearizedSystem`](@ref) and its ingredients instead of solving,
for building reference implementations in tests.

# Examples
```jldoctest
circuit = Circuit(
    [:p1 => Port(1; Z0 = :Rleft),
     :l1 => Inductor(:Lm),
     :l2 => Inductor(:Lm),
     :k1 => MutualInductor(:K1, :l1, :l2),
     :cc => Capacitor(:Cc),
     :jj3 => JosephsonJunction(:Lj),
     :jj4 => JosephsonJunction(:Lj),
     :cj => Capacitor(:Cj),
     :gnd => Ground()],
    [[(:p1, 1), (:l1, 1), (:cc, 1)],
     [(:cc, 2), (:l2, 1), (:jj4, 1), (:cj, 1)],
     [(:l2, 2), (:jj3, 1)],
     [(:p1, 2), (:l1, 2), (:jj3, 2), (:jj4, 2), (:cj, 2), (:gnd, 1)]])
circuitdefs = Dict{Symbol,Complex{Float64}}(
    :Lj =>2000e-12,
    :Lm =>10e-12,
    :Cc => 200.0e-15,
    :Cj => 900e-15,
    :Rleft => 50.0,
    :Rright => 50.0,
    :K1 => 0.9,
)

Idc = 1e-6*0
Ip = 5.0e-6
wp = 2*pi*5e9
ws = 2*pi*5.2e9
Npumpharmonics = (2,)
Nmodulationharmonics = (2,)
threewavemixing = false
fourwavemixing = true

frequencies = JosephsonCircuits.removeconjfreqs(
    JosephsonCircuits.truncfreqs(
        JosephsonCircuits.calcfreqsrdft(Npumpharmonics),
        dc = true, odd = true, even = false, maxintermodorder = Inf,
    )
)
fi = JosephsonCircuits.fourierindices(frequencies)
Nmodes = length(frequencies.modes)
psc = JosephsonCircuits.compile(circuit)
nm = JosephsonCircuits.numericmatrices(psc, circuitdefs, Nmodes = Nmodes)
nonlinear = hbnlsolve(
    (wp,),
    [
        (mode=(0,),port=1,current=Idc),
        (mode=(1,),port=1,current=Ip),
    ],
    frequencies, fi, psc, nm)
signalfreq =JosephsonCircuits.truncfreqs(
    JosephsonCircuits.calcfreqsdft(Nmodulationharmonics),
    dc = true, odd = threewavemixing, even = fourwavemixing,
    maxintermodorder = Inf,
)
linearized = JosephsonCircuits.hblinsolve(ws, psc, circuitdefs,
    signalfreq;nonlinear = nonlinear, returnnodeflux=true, keyedarrays = false)
isapprox(linearized.nodeflux[:, :, 1],
    ComplexF64[9.970981e-12 - 6.4969003e-14im 4.0916792e-15 - 5.4667846e-17im 1.8880731e-14 - 2.4587299e-16im;
     4.0890344e-15 - 1.5692383e-16im 1.0122555e-11 - 1.9579255e-13im -1.2213006e-15 + 4.6803527e-17im;
     1.8880977e-14 + 2.2613553e-16im -1.2221136e-15 - 1.4289686e-17im 9.9345856e-12 + 5.9533921e-14im;
     -7.5316458e-12 + 4.9127007e-14im 9.388239e-13 - 6.4061256e-15im 5.2169479e-12 - 3.3849327e-14im;
     7.4881532e-14 - 1.4367631e-15im 1.5880496e-12 - 3.0716563e-14im -2.8139989e-14 + 5.3766382e-16im;
     6.7342779e-12 + 4.0036396e-14im -4.5607882e-13 - 2.5817544e-15im -2.2890664e-11 - 1.3725915e-13im;
     -1.6491603e-11 + 1.0750831e-13im 9.3385621e-13 - 6.3481653e-15im 5.1936261e-12 - 3.3587035e-14im;
     7.0064897e-14 - 1.2739631e-15im -7.5160441e-12 + 1.4537671e-13im -2.6679133e-14 + 4.8869432e-16im;
     6.7107197e-12 + 3.9793888e-14im -4.5454621e-13 - 2.5664472e-15im -3.1805451e-11 - 1.9068175e-13im],
    rtol = 1e-6)

# output
true
```
"""
function hblinsolve(w, psc::CompiledCircuit,
        circuitdefs::Union{AbstractDict,AbstractVector}, signalfreq::Frequencies;
        sensitivitypairs = Tuple{String,Int,ComplexF64}[],
        sensitivityblockpairs = Tuple{String,Int,Any}[],
        symfreqvar = nothing, kwargs...)
    # the deprecated symbolic frequency variable, in circuit/legacy.jl
    if !isnothing(symfreqvar)
        circuitdefs isa AbstractDict || throw(ArgumentError(
            "symfreqvar needs the circuit definitions, not a resolved value table."))
        psc = frequencydependentcircuit(psc, circuitdefs, symfreqvar,
            :hblinsolve)
    end
    # the resolved value table, the sweep and the sensitivity pairs in their
    # canonical forms, so that the sweep below is compiled once for every
    # way of writing them
    return hblinsolve(sweepfrequencies(w), psc, resolvedvalues(psc, circuitdefs),
        signalfreq; sensitivitypairs = sensitivitypairtable(sensitivitypairs),
        sensitivityblockpairs = sensitivityblockpairtable(sensitivityblockpairs),
        kwargs...)
end

# the flat value table of a compiled circuit, resolved from the definitions
# or given already resolved
resolvedvalues(psc::CompiledCircuit, circuitdefs::AbstractDict) =
    componentvaluestonumber(psc.componentvalues, definitiontable(circuitdefs))
resolvedvalues(psc::CompiledCircuit, vvn::AbstractVector) = Vector{Any}(vvn)

function hblinsolve(w::Vector{Float64}, psc::CompiledCircuit,
    vvn::Vector{Any}, signalfreq::Frequencies;
    nonlinear = nothing,
    nbatches::Integer = Base.Threads.nthreads(),
    returnS::Bool = true, returnSnoise::Bool = false, returnQE::Bool = true,
    returnCM::Bool = true, returnnodeflux::Bool = false,
    returnnodefluxadjoint::Bool = false, returnvoltage::Bool = false,
    returnvoltageadjoint::Bool = false, keyedarrays::Bool = true,
    temperature = 0.0, returnCnoise::Bool = false,
    returnVout::Bool = false, returnnbar::Bool = true,
    sensitivitynames::AbstractVector = String[],
    sensitivitypairs::Vector{Tuple{String,Int,ComplexF64}} =
        Tuple{String,Int,ComplexF64}[],
    sensitivityblockpairs::Vector{Tuple{String,Int,Any}} =
        Tuple{String,Int,Any}[],
    nsensitivityparameters::Integer = 0,
    sensitivitylabels::Union{Nothing,Vector{String}} = nothing,
    sensitivityresidual = nothing, sensitivitymode::Symbol = :auto,
    returnSsensitivity::Bool = false, returnZ = nothing,
    returnZadjoint = nothing, returnZsensitivity = nothing,
    returnZsensitivityadjoint = nothing,
    factorization = nothing, backend = CPU(),
    reuse = nothing, debuglsys = false)

    # the inputs and options which do not need the pump, refused before
    # anything is built
    checksweepoptions(w, nbatches, psc, backend, factorization, temperature,
        sensitivitynames, sensitivitypairs, sensitivityblockpairs,
        nsensitivityparameters, sensitivitymode, returnSsensitivity)

    # the removed impedance outputs warn; in circuit/legacy.jl
    removedimpedancekeywords(:hblinsolve; returnZ, returnZadjoint,
        returnZsensitivity, returnZsensitivityadjoint)

    # the sweep in four stages, which read each other's fields by name:
    # the system and its noise channels, the sensitivity stamps, the sweep
    # over the frequencies, and the outputs. A stage is compiled again only
    # when what it depends on changes. The outputs asked for are one
    # record, which the sweep allocates the arrays of and the outputs key.
    requests = LinearizedRequests(; S = returnS, Snoise = returnSnoise,
        Cnoise = returnCnoise, Vout = returnVout,
        Ssensitivity = returnSsensitivity, QE = returnQE, CM = returnCM,
        nbar = returnnbar, nodeflux = returnnodeflux,
        nodefluxadjoint = returnnodefluxadjoint, voltage = returnvoltage,
        voltageadjoint = returnvoltageadjoint)
    wantsnoise = returnSnoise || returnQE || returnCM || returnCnoise ||
        returnnbar || returnVout
    s = linearizedsetup(w, psc, vvn, signalfreq, nonlinear,
        factorization, backend, temperature; nbatches = nbatches,
        wantsnoise = wantsnoise)
    (; Nsignalmodes, signalnm, phimatrix, wpumpmodes, Nnodes,
        nodeindices, componenttypes, Nbranches,
        coupledbranches, Nauxmna, Nnodalmna, ports, portnumbers, vvn,
        modes, bnm, channels, ssys, lsys, factorization,
        pumpfactorization) = s
    sensitivity, sensitivitynames, sensitivityindices =
        linearizedsensitivity(; psc, nonlinear, sensitivityresidual,
            sensitivitynames = String[String(n) for n in sensitivitynames],
            sensitivitypairs, sensitivityblockpairs, Nsignalmodes,
            signalnm, phimatrix, ssys, lsys,
            pumpfactorization, sensitivitymode, returnSsensitivity,
            Nfrequencies = length(w), backend)
    if debuglsys
        return (lsys=lsys, bnm=bnm, wpumpmodes=wpumpmodes,
            factorization=factorization,
            phimatrix=phimatrix, Ljb=signalnm.Ljb, Nnodes=Nnodes,
            Nmodes=Nsignalmodes, Nnodalmna=Nnodalmna, Nauxmna=Nauxmna,
            coupledbranches=coupledbranches, vvn=vvn,
            portindices=ports.indices, portimpedances=ports.impedances,
            noiseportimpedanceindices=channels.indices,
            noiseportimpedances=channels.impedances,
            nodeindices=nodeindices, componenttypes=componenttypes,
            )
    end


    # The output arrays. An output which was not requested is a zero size
    # array, which signals that it is not to be computed. The sensitivities
    # are scaled by the input waves and depend on S itself, so S is computed
    # whenever they are requested even if it is not returned. The sweep is
    # called through `invokelatest`, a barrier inference does not cross:
    # the factorization and the system it runs on are chosen at run time,
    # and a plain call reached with arguments of unknown type, as from a
    # first call in a closure or under `@time`, is also inferred for that
    # abstract signature (one method matches), every factorization's and
    # backend's path of an instance which never runs. The sensitivity axis
    # holds the design parameters with pairs of either kind, whose count the
    # pairs' slots may exceed the pair count, and the named components
    # otherwise.
    Ncomponents = isempty(sensitivitypairs) && isempty(sensitivityblockpairs) ?
        length(sensitivitynames) : nsensitivityparameters
    outputarrays, refinement = Base.invokelatest(linearizedsweep!; w,
        backend, nbatches, Ncomponents, Nsignalmodes, wpumpmodes, Nnodes,
        nodeindices, componenttypes, ports, bnm, channels, lsys, sensitivity,
        requests, reuse, factorization)

    return linearizedoutputs(; psc, outputarrays, w, keyedarrays,
        sensitivitylabels, Nsignalmodes, Nnodes, nodeindices,
        componenttypes, Nbranches, ports, portnumbers, modes,
        sensitivitynames, sensitivityindices, channels, ssys, requests,
        refinement)
end

# the signal modes: the signal and the idlers offset from it by pump
# harmonics
signalfrequencies(Nmodulationharmonics; threewavemixing, fourwavemixing,
        maxintermodorder, maxharmonics) =
    truncfreqs(calcfreqsdft(Nmodulationharmonics); dc = true,
        odd = threewavemixing, even = fourwavemixing,
        maxintermodorder = maxintermodorder, maxharmonics = maxharmonics)

# the factorization of the pump Jacobian of the operating point
# sensitivities: the linearized solve's when it is a host sparse
# factorization, and KLU otherwise: cuDSS factorizes on a device, while the
# Jacobian and every right hand side it is solved against are on the host.
pumpjacobianfactorization(factorization) =
    factorization isa CUDSSFactorization ? KLUFactorization() : factorization

# the node voltages from the node fluxes: the voltage is the time
# derivative of the flux, which in the frequency domain is multiplication by
# im*w, for the rows `vv` has
function fluxtovoltage!(vv, phin, wmodes, Nmodes)
    @inbounds for t in axes(vv, 1)
        wm = im*wmodes[(t-1) % Nmodes + 1]
        for kc in axes(vv, 2)
            vv[t, kc] = wm*phin[t, kc]
        end
    end
    return vv
end

"""
    checkcoupledloss(psc::CompiledCircuit, vvn)

Refuse the noise outputs of a circuit in which a mutual inductor, or an
inductor it couples, has a lossy (complex) value. The noise channel of a
lossy inductance is a source across its own terminals, normalized by its own
impedance. The loss of a coupled inductance sits in its branch of the
coupled group, and its noise would enter as correlated sources at the
terminals of every branch the group couples, which these channels do not
model. The scattering parameters of such a circuit are solved exactly.
"""
function checkcoupledloss(psc::CompiledCircuit, vvn)
    for (k, i1, i2) in psc.couplings, i in (k, i1, i2)
        v = vvn[i]
        kind = i == k ? "mutual inductor" : "coupled inductor"
        v isa Complex && !iszero(imag(v)) && throw(ArgumentError(lazy"the $kind $(psc.componentnames[i]) has the lossy value $(v), and the noise of a lossy coupled inductance is not modeled; ask for the scattering parameters alone, with `returnQE = false`, `returnCM = false` and `returnnbar = false` and without `returnSnoise`, `returnCnoise` or `returnVout`."))
    end
    return nothing
end

# The junction derivative on the pump grid and its unaliased coupling to
# the signal modes. Shared by scattering and pole analysis; no port-wave
# normalization or nonzero-signal-frequency assumption belongs here.
function linearizedmodulation(psc::CompiledCircuit, signalnm::CircuitMatrices,
        signalfreq::Frequencies, nonlinear)
    ntones = length(signalfreq.Nw)
    if isnothing(nonlinear)

        # no modulation, in as many tones as the signal modes have
        allpumpfreq = calcfreqsrdft(ntuple(zero, ntones))
        Amatrixindices = hbmatindices(allpumpfreq,
            ModeDifferences(signalfreq.modes))
        Nwtuple = NTuple{length(allpumpfreq.Nw)+1,Int}((allpumpfreq.Nw..., length(signalnm.Ljb.nzval)))
        phimatrix = ones(Complex{Float64}, Nwtuple)

    else

        pumpfreq = nonlinear.frequencies
        # the signal modes are modulation harmonics of each pump tone
        length(pumpfreq.Nw) == length(signalfreq.Nw) || throw(ArgumentError(
            lazy"The signal modes have $(length(signalfreq.Nw)) tones but the nonlinear solution has $(length(pumpfreq.Nw)) pump frequencies; `Nmodulationharmonics` takes one count per pump tone."))

        allpumpfreq = calcfreqsrdft(pumpfreq.Nharmonics)
        # the maps between the pump's flux vector and its transform array,
        # which is all of its Fourier indices this reads
        vectomatmap, conjsourceindices, conjtargetindices =
            calcphiindices(pumpfreq, conjsym(pumpfreq))
        Npumpmodes = length(pumpfreq.modes)

        Amatrixindices = hbmatindices(allpumpfreq,
            ModeDifferences(signalfreq.modes))

        # the frequency domain array of the Fourier transform, with one
        # column per junction
        Nwtuple = NTuple{length(pumpfreq.Nw)+1,Int}((pumpfreq.Nw..., length(nonlinear.Ljb.nzval)))

        phimatrix = zeros(Complex{Float64}, Nwtuple)

        # the time domain array and the transform plans
        phimatrixtd, irfftplan, rfftplan = plan_applynl(phimatrix, CPU())

        # arrange the pump branch fluxes for the inverse real transform,
        # conjugate modes included: those of the junctions' rows, read from
        # the product of the whole incidence, which costs less than
        # slicing its rows
        junctionflux = (nonlinear.Rbnm*nonlinear.nodeflux[:])[nonlinear.Ljbm.nzind]
        phivectortomatrix!(
            junctionflux, phimatrix,
            vectomatmap, conjsourceindices, conjtargetindices,
            length(nonlinear.Ljb.nzval)
        )

        # The Fourier coefficients of the derivative of the current-phase
        # relation at the pump, `cos(phi(t))` for the Josephson relation,
        # which is what modulates the linearized system. They and the values
        # of the system matrix they assemble are formed on the host whatever
        # the backend, once a sweep: the host holds the matrix whose pattern
        # the factorizations analyze, and the work grows with the junctions
        # and modes, not with the frequencies. A device transform would save
        # a negligible fraction of a device sweep and need the assembly there.
        relations = calcjunctionrelations(psc.componenttypes, psc.nodeindices,
            psc.junctioncprs, psc.topology.edge2indexdict, nonlinear.Ljb)
        if isnothing(relations)
            applynl!(
                phimatrix,
                phimatrixtd,
                cos,
                irfftplan,
                rfftplan,
            )
        else
            applyrelationnl!(phimatrix, phimatrixtd, similar(phimatrixtd),
                relations, relations.derivative, cos, irfftplan, rfftplan)
        end

    end

    # `wpumpmodes` is captured below; bind it to a concrete type
    wpumpmodes::Vector{Float64} = if isnothing(nonlinear)
        calcmodefreqs(ntuple(_ -> 0.0, ntones), signalfreq.modes)
    else
        calcmodefreqs(nonlinear.w,signalfreq.modes)
    end

    return (; Amatrixindices, phimatrix, wpumpmodes)
end

"""
    linearizedsetup(w, psc, vvn, signalfreq, nonlinear,
        factorization, backend, temperature; nbatches, wantsnoise)

The first stage of [`hblinsolve`](@ref): the circuit matrices at the signal
mode count, the pump's cosine transform from the nonlinear solution (or
unity without one), the mode frequencies and the checks on them, the
modified nodal analysis padding, the port sources, the noise channels with
their temperatures, the [`HBLinearizedSystem`](@ref) with its system matrix
assembled, and the factorization the sweep uses. Returned as a named
tuple whose fields the later stages read by name.
"""
function linearizedsetup(w::Vector{Float64}, psc::CompiledCircuit,
    vvn::Vector{Any}, signalfreq::Frequencies,
    nonlinear, factorization, backend, temperature;
    nbatches::Integer, wantsnoise::Bool)
    checkisolatedsubnetworks(psc, subnetworks(psc, vvn))
    # the operating point has to be one of this circuit's equations, which
    # are linearized about it
    isnothing(nonlinear) || checkoperatingpoint(nonlinear, psc)
    Nsignalmodes = length(signalfreq.modes)
    # the numeric matrices at the signal mode count, which differs from the
    # pump's
    topology = psc.topology
    signalnm = numericmatrices(psc, vvn; Nmodes = Nsignalmodes)

    (; Amatrixindices, phimatrix, wpumpmodes) =
        linearizedmodulation(psc, signalnm, signalfreq, nonlinear)

    # the fields of the nonlinear solution are untyped, so make the pump
    # frequencies a vector: everything below is per (frequency, mode) and
    # would box every value otherwise
    let wpump = isnothing(nonlinear) ? [0.0] :
            Float64[real(x) for x in nonlinear.w]
        # the magnitudes of the pump terms of each mode do not depend on the
        # signal frequency, so their sum is precomputed per mode and only
        # abs(wi) joins per frequency
        all(isfinite, wpump) || throw(ArgumentError("Every pump frequency must be finite."))
        modescales = Float64[sum(j -> abs(mode[j]*wpump[j]), eachindex(wpump))
            for mode in signalfreq.modes]
        nterms = 1 + length(wpump)
        # two modes of commensurate pump tones at one frequency are one
        # mode of the periodic state, and are refused as the pump solve
        # refuses them; a mode and one at the opposite frequency are a
        # signal and its idler at a degenerate point, which are two; without
        # a pump every mode is the signal's and none couples to another
        isnothing(nonlinear) ||
            Base.invokelatest(checkcoincidentmodes, signalfreq.modes, Tuple(wpump); conjugates = false)
        # the noise waves and the device stamps of the sweep are written for
        # nonzero mode frequencies, which this refusal guarantees them
        for wi in w
            for (mi, wm) in enumerate(wpumpmodes)
                mode = signalfreq.modes[mi]
                if isnumericallyzero(wi + wm,
                        abs(float(real(wi))) + modescales[mi], nterms)
                    throw(ArgumentError("hblinsolve cannot evaluate a mode at (numerically) zero total frequency (signal frequency plus pump mode frequency, here signal $(wi) rad/s with mode $(mode)) because the node flux basis represents voltages as v = im*w*phi. Zero-frequency small-signal analysis is not supported; to estimate a DC limit, evaluate a sequence of decreasing nonzero frequencies and verify that the requested network parameters converge. For frequency independent resistive networks the result at any nonzero frequency equals the DC limit."))
                end
            end
        end
    end

    # the first signal frequency, used for the setup below
    wmodes = w[1] .+ wpumpmodes

    # extract the elements we need
    Nnodes = psc.Nnodes
    nodeindices = psc.nodeindices
    componenttypes = psc.componenttypes
    Nbranches = topology.Nbranches
    edge2indexdict = topology.edge2indexdict
    Ljb = signalnm.Ljb
    Rbnm = signalnm.Rbnm
    Cnm = signalnm.Cnm
    Gnm = signalnm.Gnm
    invLnm = signalnm.invLnm

    # fail now if a component value still depends on a parameter which was
    # not defined (a frequency dependent value carries a closure and is fine)
    checkcomponentvaluesdefined(psc.componentnames, signalnm.vvn)

    # The modified nodal analysis augmentation: auxiliary branch current
    # variables for the mutually coupled inductor branches, whose inverse
    # inductance entries would otherwise diverge as the coupling coefficient
    # approaches one. No gauge fixing rows are needed, because a mode at
    # zero total frequency is not permitted.
    # the auxiliary unknowns: the currents of the mutually coupled
    # inductors and the port currents of the scattering blocks; resistors
    # are node conductances, as in hbnlsolve
    coupledbranches = signalnm.coupledbranches
    Nauxscattering = countscatteringports(psc)*Nsignalmodes
    Nauxmna = length(coupledbranches)*Nsignalmodes + Nauxscattering
    Nnodalmna = (psc.Nnodes-1)*Nsignalmodes
    # the frequency independent augmentation, filled below
    Amna0 = spzeros(Complex{Float64}, Nnodalmna + Nauxmna, Nnodalmna + Nauxmna)
    if !isempty(coupledbranches)
        # the coupled inductors, which `numericmatrices` leaves out of
        # the inverse inductance matrix: their constitutive equations
        # and Kirchhoff current law couplings, with unscaled currents
        # as the auxiliary variables (Lscale = 1) to match the unscaled
        # matrices of this solver
        AmnaL = calcAmnaind(coupledbranches, signalnm.Lc,
            topology.Rbn, Nsignalmodes, Nnodalmna, Nnodalmna + Nauxmna, 1)
        Amna0 = spaddkeepzeros(Amna0, AmnaL)
    end
    if Nauxmna > 0
        Cnm = mnapad(Cnm, Nauxmna)
        Gnm = mnapad(Gnm, Nauxmna)
        invLnm = mnapad(invLnm, Nauxmna)
    end
    # the incidence matrix used for the sparsity structure and the pump
    # modulation contribution gains empty columns for the auxiliary
    # variables; the nodal Rbnm is kept for the source assembly.
    Rbnmmna = hcat(Rbnm, spzeros(eltype(Rbnm), size(Rbnm,1), Nauxmna))
    portindices = signalnm.portindices
    portnumbers = signalnm.portnumbers
    portimpedances = impedancevector(signalnm.portimpedances)
    # the input each port's termination sends in, in the order of the port
    # axes
    portbaths = terminationbaths(psc, portnumbers)
    vvn = signalnm.vvn
    modes = signalfreq.modes

    # a unit current source at each port and mode, in the node basis
    bnm = portsources(Rbnm, [edge2indexdict[(nodeindices[1, val],
        nodeindices[2, val])] for val in portindices], Nsignalmodes, Nauxmna)
    # the noise channels of the sweep: a frequency dependent value can be
    # lossy at some modes of the sweep and not at others, so it is a
    # channel when it is lossy at any of them, and carries no noise where
    # it is not (see `noisewavescale`)
    noiseportimpedanceindices = noiseindices(psc, vvn;
        frequencies = (wi + wm for wi in w for wm in wpumpmodes))

    # The linearized system object: the sparsity structure of the system
    # matrix Asparse = AoLjnm + invLnm + Gnm + Cnm with stored zeros, a
    # plan scattering the pump modulation term AoLjnm = Rbnm'*AoLjbm*Rbnm
    # into it from the Fourier coefficients of cos(phi(t)), index maps for
    # the frequency dependent linear terms, and the pump modulation term
    # with its conjugate. This shares the machinery of the nonlinear
    # Jacobians (see `HBLinearizedSystem`); the per frequency matrices are
    # assembled from it by `assemblesystemmatrix!`. The scattering blocks
    # contribute constant Kirchhoff current law couplings of their auxiliary
    # port currents, folded into the augmentation, and frequency dependent
    # constitutive equations assembled per frequency.
    ssys = scatteringstampsystem(psc.scatteringblocks, Nsignalmodes;
        auxoffset = Nnodalmna + Nauxmna - Nauxscattering,
        Ntotal = Nnodalmna + Nauxmna, scale = 1.0,
        modeoffsets = wpumpmodes,
        iscale = auxcurrentscale(calcsolverscale(w, psc.componenttypes,
            signalnm.vvn, signalnm.portimpedances, signalnm.Lmean)))
    if !isnothing(ssys)
        Amna0 = spaddkeepzeros(Amna0, ssys.kcl)
    end
    lsys = HBLinearizedSystem(Amatrixindices, signalnm.Ljb, Rbnmmna,
        Nsignalmodes, topology.Nbranches, phimatrix, invLnm, Gnm, Cnm,
        signalnm.frequencydependent, Amna0, wpumpmodes; scattering = ssys)
    Asparse = lsys.Asparse

    # The sweep runs on the backend when it is a device, and on host
    # threads otherwise. The factorization when none was given is the same
    # wherever the sweep runs (see `linearizedfactorization`).
    ondevice = !(backend isa CPU)
    isnothing(factorization) && (factorization = linearizedfactorization())

    # the node blocks of the coupled inductors' currents, after the nodes'
    factorization = factorizationlayout(factorization, Nsignalmodes;
        backend = ondevice ? backend : CPU(),
        currents = (Nnodes - 1) .+ eachindex(coupledbranches))

    # the noise channels of the dissipative scattering blocks, which
    # follow the lumped noise channels in the rows of the noise scattering
    # matrix; a block declared lossless has none. What a block declares,
    # its passivity, its losslessness or its stated covariance, is checked
    # where its construction could not, over the modes of every solve
    # whatever outputs are asked for, so that the block is accepted or
    # refused on its declaration and not on the outputs
    checkblockdeclarations(ssys, w, wpumpmodes)
    checkpumpedblockmodels(ssys, w, wpumpmodes)
    # every output derived from the noise waves needs the channels planned,
    # the covariance included
    noiseplan = wantsnoise ? planscatteringnoise(ssys) : nothing
    wantsnoise && checkcoupledloss(psc, vvn)
    Nnoisechannels = length(noiseportimpedanceindices) +
        (isnothing(noiseplan) ? 0 : noiseplan.Nchannels)
    # the temperature of each noise channel: the analysis default, or the
    # one a component or block states for itself
    channeltemperatures = noisechanneltemperatures(psc,
        noiseportimpedanceindices, noiseplan, ssys, temperature)
    # the sign of each channel in the commutation relations, which only
    # the channels of the conjugate kind of a block which states its noise
    # reverse; a lumped channel's is decided at each mode, where the sweep
    # reads it (see `noiserowkinds!`)
    channelsigns = noisechannelsigns(noiseportimpedanceindices, noiseplan,
        ssys)

    noiseportimpedances = impedancevector([vvn[i] for i in noiseportimpedanceindices])
    # a frequency dependent value is the row of its function in the
    # system's table of their values, which a sweep fills once a mode
    fd = lsys.frequencydependent
    # the impedances of the ports as their waves read them, a frequency
    # dependent one, which its termination's stamp entered in the table, the
    # row of its function
    waveimpedances = portimpedances
    if !isnothing(fd)
        rows = IdDict{Any,Int}(f => k for (k, f) in enumerate(fd.providers))
        noiseportimpedances = Any[z isa FrequencyDependent ?
            TableRow(rows[z.f]) : z for z in noiseportimpedances]
        waveimpedances = Any[z isa FrequencyDependent && haskey(rows, z.f) ?
            TableRow(rows[z.f]) : z for z in portimpedances]
    end
    # the ports as the sweep, its workers and the outputs read them
    ports = (indices = portindices, impedances = portimpedances,
        waveimpedances = waveimpedances, baths = portbaths)
    # the channels as the sweep, its workers and the outputs read them
    channels = (indices = noiseportimpedanceindices,
        impedances = noiseportimpedances, plan = noiseplan,
        N = Nnoisechannels, temperatures = channeltemperatures,
        signs = channelsigns)

    # assemble the system matrix at the first frequency for the symbolic
    # analysis of the factorization
    assemblesystemmatrix!(Asparse, lsys, wmodes)

    pumpfactorization = pumpjacobianfactorization(factorization)
    return (; Nsignalmodes, signalnm, phimatrix, wpumpmodes, Nnodes, nodeindices, componenttypes, Nbranches, coupledbranches, Nauxmna, Nnodalmna, ports, portnumbers, vvn, modes, bnm, channels, ssys, lsys, factorization, pumpfactorization)
end

# The impedances `zs` of the ports or the noise channels as a vector of one
# of three types: real, the empty one of a lossless circuit included,
# complex, or any, for values which depend on the frequency or of several
# types. The sweep is compiled for the type of this vector, so a circuit
# then reuses what another compiled.
function impedancevector(zs::AbstractVector)
    all(z -> z isa Real, zs) && return Float64[z for z in zs]
    all(z -> z isa Complex{Float64}, zs) && return Complex{Float64}[z for z in zs]
    return Any[z for z in zs]
end

"""
    portsources(Rbnm::SparseMatrixCSC, portbranches, Nmodes::Integer,
        Nauxmna::Integer)

The right hand sides of the linearized sweep: a unit current source at
each port and mode, in the node basis, with `Nauxmna` empty rows for the
auxiliary unknowns below the nodal ones, as a sparse matrix, since each
column has an entry at the one or two nodes of its port. The source of the
port on branch `b` at mode `j` is the row `(b-1)*Nmodes + j` of the branch
incidence `Rbnm`, so each column is read off `Rbnm` in one pass over its
stored entries, the columns in the order of `portbranches`, the modes of
each port in turn.
"""
function portsources(Rbnm::SparseMatrixCSC, portbranches, Nmodes::Integer,
    Nauxmna::Integer)
    # the column each branch row feeds, zero for a row of no port
    column = zeros(Int, size(Rbnm, 1))
    for (i, b) in enumerate(portbranches), j in 1:Nmodes
        column[(b - 1)*Nmodes + j] = (i - 1)*Nmodes + j
    end
    I, J, V = Int[], Int[], Complex{Float64}[]
    rows, vals = rowvals(Rbnm), nonzeros(Rbnm)
    @inbounds for n in axes(Rbnm, 2), k in nzrange(Rbnm, n)
        c = column[rows[k]]
        iszero(c) || (push!(I, n); push!(J, c); push!(V, vals[k]))
    end
    return sparse(I, J, V, size(Rbnm, 2) + Nauxmna,
        length(portbranches)*Nmodes)
end

# the input the termination of each port of `portnumbers` sends in (see
# `portbath`): the temperature of its matched load, or `nothing` for a port
# written `termination = nothing`, whose field enters nowhere
function terminationbaths(psc::CompiledCircuit, portnumbers)
    byport = Dict(p.number => p.bath for p in psc.ports)
    return Union{Nothing,Float64}[byport[n] for n in portnumbers]
end

"""
    FORWARDSENSITIVITYSTAMPBYTES

The byte budget of the operating point stamps of the forward sensitivity
contraction, one complex value per stored entry of the linearized system
matrix per component, which the sweep holds throughout. With
`sensitivitymode = :auto` the reverse order, whose memory does not grow
with the number of components (see [`REVERSESENSITIVITYCHUNKBYTES`](@ref)),
is taken when the stamps would exceed it, whatever the operations of the
two orders ([`reverseorder`](@ref)).
"""
const FORWARDSENSITIVITYSTAMPBYTES = 256*2^20

"""
    ContractionSizes

The sizes the operations of the two orders of the operating point
contraction are counted by ([`contractionoperations`](@ref)): the residual
derivative columns `components`, the signal `frequencies`, the port modes
`NPM`, which are the outputs and the inputs, the `rows` and the stored
`entries` of the linearized system matrix, the `couplings` of its
Josephson map (the pairs of signal modes a junction's coupling index
keeps, over every junction), the entries of the two triangular `factors`
of the pump Jacobian as its fill reducing ordering predicts them, the
time samples of the pump grid of every junction (`spectrum`) and of one
(`grid`), the pump `modes`, and the stored entries of the residual
derivatives, `residual`.
"""
struct ContractionSizes
    components::Int
    frequencies::Int
    NPM::Int
    rows::Int
    entries::Int
    couplings::Int
    factors::Int
    spectrum::Int
    grid::Int
    modes::Int
    residual::Int
end

"""
    TRANSFORMOPERATIONS

The real multiplications and additions per time sample and per halving of
a fast Fourier transform of complex values, `5 n log2(n)` for `n` samples:
the cost the operations of the operating point contraction
([`contractionoperations`](@ref)) count for a transform of the pump grid.
"""
const TRANSFORMOPERATIONS = 5

"""
    contractionoperations(s::ContractionSizes)

The real multiplications and additions of the two orders of the operating
point contraction over a sweep of the sizes `s`, `(forward, reverse)`.

The forward order solves the pump Jacobian once per component, `2
factors`, takes the directional derivative of the pump coefficients, two
transforms of every junction's grid, `TRANSFORMOPERATIONS spectrum
log2(grid)` ([`TRANSFORMOPERATIONS`](@ref)), and assembles its stamp on
the stored entries, `8 entries`; at each frequency it multiplies each
component's stamp into the inputs, `8 entries NPM`, and contracts the
product with the outputs, `8 rows NPM^2`. The reverse order, at each
frequency, scatters the covectors of each output against every input over
the couplings, `8 NPM^2 couplings`, and for each output and input pair
transforms its covector, `TRANSFORMOPERATIONS spectrum log2(grid)`,
applies the transpose of the branch flux map, `8 modes spectrum`, solves
the transposed pump factors for two real columns, `4 factors`, and
contracts the solutions with the residual derivatives, `4 residual`.
"""
function contractionoperations(s::ContractionSizes)
    f = Float64
    transform = TRANSFORMOPERATIONS*f(s.spectrum)*log2(max(f(s.grid), 2.0))
    forward = f(s.components)*(2*f(s.factors) + transform +
        8*f(s.entries) + f(s.frequencies)*(8*f(s.entries)*s.NPM +
        8*f(s.rows)*f(s.NPM)^2))
    reverse = f(s.frequencies)*f(s.NPM)^2*(8*f(s.couplings) + transform +
        8*f(s.modes)*s.spectrum + 4*f(s.factors) + 4*f(s.residual))
    return forward, reverse
end

"""
    REVERSEOPERATIONCOST

The time of an operation the reverse order of the operating point
contraction counts ([`contractionoperations`](@ref)) in those of an
operation of the forward order. The forward order's operations are mostly
sparse products and dense contractions of many columns at once, the
reverse order's sparse triangular solves, scatters and transforms of one
pair at a time, which run about half as fast.
"""
const REVERSEOPERATIONCOST = 2

"""
    reverseorder(s::ContractionSizes)

Whether `sensitivitymode = :auto` takes the reverse order for a sweep of
the sizes `s`: where the forward order's stamps would exceed
[`FORWARDSENSITIVITYSTAMPBYTES`](@ref), and otherwise where the reverse
order's operations ([`contractionoperations`](@ref)), each costing
[`REVERSEOPERATIONCOST`](@ref) of the forward order's, take less time. A
sweep on a device takes the same choice where its contraction of the
shift fits the sensitivity workspace ([`deviceshiftorder`](@ref)): its forward order builds every
component's stamp on the host once a sweep and contracts it at each
frequency on the device, and in place of the reverse order it contracts
the directional derivatives of the pump's coefficients against the branch
fluxes of its solutions (see [`OperatingPointShift`](@ref)), a product per
component and frequency over the junctions' coefficients.
"""
function reverseorder(s::ContractionSizes)
    16*s.components*s.entries > FORWARDSENSITIVITYSTAMPBYTES && return true
    forward, reverse = contractionoperations(s)
    return REVERSEOPERATIONCOST*reverse < forward
end

"""
    deviceshiftorder(mode, op, lsys, dFr, NPM, Nfrequencies;
        workspace = DEVICESENSITIVITYWORKSPACE)

Whether a device sweep contracts the shift of its operating point in place
of the reverse order ([`OperatingPointShift`](@ref)) rather than by the
forward order's stamps: with `mode = :reverse`, and with `:auto` where the
host would take the reverse order ([`reverseorder`](@ref)) and the shift's
contraction fits the sensitivity `workspace`
([`DEVICESENSITIVITYWORKSPACE`](@ref)), which the forward order's
contraction, taken in groups of the workspace, always does. The sizes are
those of [`contractionsizes`](@ref).
"""
function deviceshiftorder(mode::Symbol, op, lsys, dFr, NPM::Integer,
        Nfrequencies::Integer; workspace::Integer = DEVICESENSITIVITYWORKSPACE)
    mode === :reverse && return true
    mode === :auto || return false
    NLj = size(op.sys.phimatrix)[end]
    rows = 2*lsys.complexjacobianplan.junctions.nfreq*NLj
    shiftbytes(rows, size(dFr, 2), NLj, NPM, length(lsys.wpumpmodes)) <=
        workspace || return false
    return reverseorder(contractionsizes(op, lsys, dFr, NPM, Nfrequencies,
        fillordering(KLUFactorization(), sensitivityjacobian(op))))
end

"""
    contractionsizes(op, lsys, dFr, NPM, Nfrequencies, ordering)

The [`ContractionSizes`](@ref) of a sweep of `Nfrequencies` signal
frequencies and `NPM` port modes of the linearized system `lsys` about the
[`HBOperatingPoint`](@ref) `op`, with the residual derivatives `dFr`, the pump
Jacobian's factors as the fill reducing `ordering` predicts them (its
nonzeros where there is none).
"""
function contractionsizes(op, lsys, dFr, NPM::Integer,
        Nfrequencies::Integer, ordering)
    sys = op.sys
    NLj = size(sys.phimatrix)[end]
    fill = isnothing(ordering) ? nnz(sensitivityjacobian(op)) : ordering.fill
    return ContractionSizes(size(dFr, 2), Nfrequencies, NPM,
        size(lsys.Asparse, 1), nnz(lsys.Asparse),
        NLj*count(!iszero, lsys.complexjacobianplan.junctions.ami),
        2*fill, length(sys.phitd), length(sys.phitd) ÷ NLj, op.Nmodes,
        dFr isa SparseMatrixCSC ? nnz(dFr) : count(!iszero, dFr))
end

"""
    linearizedsensitivity(; ...)

The second stage of [`hblinsolve`](@ref): the components and the
scattering block parameters the sensitivities are taken with respect to,
the sensitivity stamps of the requested ones, and the operating point
contribution in the contraction order chosen (`sensitivitymode`), either
as forward stamps or as a [`ReverseSensitivity`](@ref). Returns the
named tuple the workers of the sweep read (see
[`hblinsolve_inner!`](@ref)), whose arrays are empty when no sensitivity
was asked for, and the names and the indices of the sensitivity axis
which the outputs record. The keywords are the fields of
[`linearizedsetup`](@ref) this stage reads, the operating point and the
sensitivity arrays, and `Nfrequencies`, the number of signal frequencies of
the sweep, which with `sensitivitymode = :auto` the order's choice reads
([`reverseorder`](@ref)).
The named tuple holds `pumpordering` too, the fill reducing ordering of the
pump Jacobian chosen for the reverse order's factorizations, or `nothing`.
"""
function linearizedsensitivity(;
        psc, nonlinear, sensitivityresidual, sensitivitynames,
        sensitivitypairs, sensitivityblockpairs, Nsignalmodes, signalnm,
        phimatrix, ssys, lsys, pumpfactorization,
        sensitivitymode, returnSsensitivity, Nfrequencies::Integer = 1,
        backend = CPU())
    ondevice = !(backend isa CPU)
    # Design parameter sensitivities: the caller names physical parameters
    # rather than components, through pairs (componentname, parameterindex,
    # alpha) with alpha = (dv/dp)/v the direction of the component value
    # under the parameter. The stamps of one parameter merge into one
    # contraction.
    # A component is named by its identifier or given by its flat index; a
    # scattering block has no table entry and is named by its instance
    # path, so a block pair resolves to the block's ordinal instead, which
    # only the block stamps read. The names are kept beside the indices to
    # label the sensitivity axis.
    Nlumpedpairs = length(sensitivitypairs)
    sensitivityindices = Int[]
    if !isempty(sensitivitypairs) || !isempty(sensitivityblockpairs)
        for t in sensitivitypairs
            push!(sensitivityindices, sensitivitycomponentindex(psc, t[1]))
        end
        for (t, b) in zip(sensitivityblockpairs,
                blockpairordinals(psc, sensitivityblockpairs))
            iszero(b) && throw(ArgumentError(lazy"The block pair component $(t[1]) is not a scattering block of this circuit."))
            checkblockpair(psc.scatteringblocks[b].definition, t[3], t[1])
            push!(sensitivityindices, b)
        end
        sensitivitynames = vcat(
            String[psc.componentnames[i]
                for i in view(sensitivityindices, 1:Nlumpedpairs)],
            String[psc.scatteringblocks[i].path
                for i in view(sensitivityindices,
                    (Nlumpedpairs+1):length(sensitivityindices))])
    else
        for name in sensitivitynames
            push!(sensitivityindices, sensitivitycomponentindex(psc, name))
        end
    end

    # The grouping of the pairs into merged stamps and the design parameter
    # slot each group accumulates into, computed before the residual
    # derivative columns and the operating point solves because both merge
    # with the same grouping. A scattering block pair is its own group: its
    # stamp is rebuilt per frequency and cannot be concatenated.
    stampgrouping, stampslots = if isempty(sensitivitypairs) &&
            isempty(sensitivityblockpairs)
        Vector{Int}[], Int[]
    else
        g, sl = parametergrouping(sensitivitypairs,
            view(sensitivityindices, 1:Nlumpedpairs), psc.componenttypes,
            sensitivityportordinals(signalnm))
        # the block pairs of one parameter form one group: their stamps
        # reach the entries of different instances, so they concatenate
        blockgroup = Dict{Int,Int}()
        for (bi, bp) in enumerate(sensitivityblockpairs)
            parameter = Int(bp[2])
            k = get!(blockgroup, parameter) do
                push!(g, Int[]); push!(sl, parameter)
                length(g)
            end
            push!(g[k], Nlumpedpairs + bi)
        end
        g, sl
    end

    sensitivitystamps, sensitivityblockentries = if returnSsensitivity
        lumped = calcsensitivitystamps(
            sensitivityindices[1:(isempty(sensitivityblockpairs) ?
                end : Nlumpedpairs)],
            psc, signalnm, lsys, phimatrix, Nsignalmodes)
        st = isempty(sensitivitypairs) ? lumped :
            [reparameterize(lumped[k], sensitivitypairs[k][3],
                sensitivitypairs[k][2]) for k in eachindex(lumped)]
        entries = Tuple{Int,Any,Vector{Int}}[]
        if !isempty(sensitivityblockpairs)
            isnothing(ssys) && throw(ArgumentError(
                "the circuit has no scattering blocks to take a block sensitivity of"))
            contributions = blockcontributions(ssys)
            for (bi, bp) in enumerate(sensitivityblockpairs)
                # the block ordinal held by the block tail of
                # `sensitivityindices`
                b = sensitivityindices[Nlumpedpairs + bi]
                dsys, position, rows, cols = targetstampsystems(ssys, b,
                    contributions[b], bp[3])
                push!(st, blocksensitivitystamp(rows, cols, Int(bp[2])))
                push!(entries, (0, dsys, position))
            end
        end
        if !isempty(stampgrouping)
            lengths = [length(s.vals) for s in st]
            st = mergestamps(st, stampgrouping)
            # each block pair's place in the merged vector: its group's
            # stamp, from the offset of its own entries in the concatenation
            for (gi, g) in enumerate(stampgrouping)
                offset = 0
                for i in g
                    if i > Nlumpedpairs
                        bi = i - Nlumpedpairs
                        entries[bi] = (gi, entries[bi][2],
                            entries[bi][3] .+ offset)
                    end
                    offset += lengths[i]
                end
            end
        end
        st, entries
    else
        SensitivityStamp[], Tuple{Int,Any,Vector{Int}}[]
    end

    # The contribution of the shift of the pump operating point, when its
    # residual derivatives (`sensitivityresidual`) are supplied, from which
    # the derivatives of the operating point itself are computed only if
    # the forward contraction order needs them. The forward order costs one
    # product against the sparsity structure of the system matrix per
    # component and frequency; the reverse order costs transposed solves per
    # output port mode pair and a sparse inner product per component.
    # `:auto` takes the order of fewer operations (`reverseorder`).
    useoperatingpoint = returnSsensitivity && !isnothing(sensitivityresidual)
    if useoperatingpoint && (isnothing(nonlinear) ||
            isnothing(nonlinear.operatingpoint))
        throw(ArgumentError("Including the operating point shift in the sensitivities requires a nonlinear solution with an operating point. Call hbnlsolve with returnoperatingpoint = true."))
    end
    # Validate the residual derivatives here: the contractions index arrays
    # sized from them inside @inbounds loops, so malformed inputs must be
    # rejected rather than discovered as memory corruption. They are sized
    # by the system the implicit function theorem is applied to: the
    # canonical one when a direct current block is active, the harmonic one
    # otherwise.
    if useoperatingpoint
        op = nonlinear.operatingpoint
        size(sensitivityresidual) == (sensitivitydim(op), length(sensitivitynames)) ||
            throw(DimensionMismatch(lazy"sensitivityresidual must be (rows of the Jacobian the sensitivity is taken through) x (number of sensitivity components) = ($(sensitivitydim(op)), $(length(sensitivitynames))), got $(size(sensitivityresidual))."))
    end
    # The residual derivative columns are per pair and merge with the same
    # grouping as the stamps before anything is sized or solved from them;
    # summing is right because the residual is linear in each component's
    # contribution.
    if !isnothing(sensitivityresidual) && !isempty(stampgrouping) &&
            length(stampgrouping) != size(sensitivityresidual, 2)
        sensitivityresidual = mergecolumns(sensitivityresidual, stampgrouping)
    end
    # Without Josephson junctions the system matrix does not depend on the
    # operating point, so its contribution is zero: drop the operating point
    # inputs rather than build junction shaped contractions on an empty
    # junction set.
    if useoperatingpoint && isempty(nonlinear.operatingpoint.sys.Ljb.nzind)
        useoperatingpoint = false
    end
    # A device sweep solves the shifts of the operating point once, a
    # right-hand side a component, which grows with the circuit, so cuDSS
    # solves them on the device (`devicenodefluxsensitivity`), and takes
    # the order as the host does: the forward order's stamps, contracted on
    # the device as the components' own are, or the directional
    # derivatives of the pump's coefficients along the shifts, a transform
    # pair a stamp of the pump's size taken on the host once a sweep, which
    # the device contracts against the branch fluxes of its solutions at
    # every frequency (see `OperatingPointShift`).
    if useoperatingpoint && ondevice
        op = nonlinear.operatingpoint
        dx = devicenodefluxsensitivity(op, sensitivityresidual, backend)
        shifted = deviceshiftorder(sensitivitymode, op, lsys,
            sensitivityresidual, length(signalnm.portindices)*Nsignalmodes,
            Nfrequencies)
        return (stamps = sensitivitystamps,
                dAop = shifted ? Vector{Complex{Float64}}[] :
                    calcoperatingpointstamps(op, lsys, dx),
                reverse = nothing, blockentries = sensitivityblockentries,
                pumpordering = nothing,
                shift = shifted ? operatingpointshift(op, lsys, dx) : nothing),
            sensitivitynames, sensitivityindices
    end
    # The fill reducing ordering of the pump Jacobian the operating point
    # contraction factorizes, chosen once where the order may be the
    # reverse one, whose workers each factorize it: the automatic order
    # counts the factors' entries from it (KLU's, whatever factorization
    # orders itself), and the factorizations start from it.
    pumpordering = nothing
    usereverse = if !useoperatingpoint
        false
    elseif sensitivitymode == :forward
        false
    elseif sensitivitymode == :reverse
        pumpordering = fillordering(pumpfactorization,
            sensitivityjacobian(nonlinear.operatingpoint))
        true
    else # :auto
        # the order of fewer operations, unless the forward order's stamps
        # would exceed their budget. A scattering block parameter counts as
        # a component: its residual column is contracted as theirs are.
        estimate = fillordering(KLUFactorization(),
            sensitivityjacobian(nonlinear.operatingpoint))
        pumpfactorization isa KLUFactorization && (pumpordering = estimate)
        reverseorder(contractionsizes(nonlinear.operatingpoint, lsys,
            sensitivityresidual, length(signalnm.portindices)*Nsignalmodes,
            Nfrequencies, estimate))
    end

    sensitivitydAop = if useoperatingpoint && !usereverse
        # the forward order contracts against the operating point shift
        # itself, computed from the residual derivatives; the reverse order
        # works from the residual derivatives directly and skips these per
        # component solves
        dx = calcnodefluxsensitivity(nonlinear.operatingpoint,
            sensitivityresidual; factorization = pumpfactorization,
            ordering = pumpordering)
        calcoperatingpointstamps(nonlinear.operatingpoint, lsys, dx)
    else
        Vector{Complex{Float64}}[]
    end

    sensitivityreverse = if usereverse
        ReverseSensitivity(nonlinear.operatingpoint, lsys,
            sensitivityresidual,
            isempty(stampslots) ? collect(1:size(sensitivityresidual, 2)) :
                stampslots)
    else
        nothing
    end

    return (stamps = sensitivitystamps, dAop = sensitivitydAop,
            reverse = sensitivityreverse,
            blockentries = sensitivityblockentries,
            pumpordering = usereverse ? pumpordering : nothing,
            shift = nothing),
        sensitivitynames, sensitivityindices
end

"""
    linearizedsweep!(; ...)

The third stage of [`hblinsolve`](@ref): the sweep over the signal
frequencies, on the backend in batches when the system allows it and on
host threads otherwise, each frequency solved by [`hblinsolve_inner!`](@ref)
into the [`LinearizedArrays`](@ref) returned, with the
[`RefinementInfo`](@ref) of the sweep's checked and recovered solves. The
keywords are the fields of the two stages before which this one reads,
among them `sensitivity`, the named tuple of
[`linearizedsensitivity`](@ref), the length `Ncomponents` of the
sensitivity axis and the [`LinearizedRequests`](@ref) `requests`. On the
host the batches run as many at once as hold their factors and solutions
within the memory budget ([`concurrentbatches`](@ref)).
"""
function linearizedsweep!(;
        w, backend, nbatches, Ncomponents, Nsignalmodes, wpumpmodes,
        Nnodes, nodeindices, componenttypes, ports, bnm, channels, lsys,
        factorization, sensitivity, requests, reuse = nothing)
    Nports = length(ports.indices)
    outputarrays = LinearizedArrays(requests; Nports, Nmodes = Nsignalmodes,
        Nnoisechannels = channels.N, Ncomponents, Nnodes,
        Nfrequencies = length(w))

    # with the reverse sensitivities every worker factorizes the same pump
    # Jacobian, from the fill reducing ordering chosen once for every
    # worker's first factorization (`linearizedsensitivity`)
    pumpordering = sensitivity.pumpordering

    # Solve the linear system at each frequency. The frequencies are
    # independent, so they are split into `nbatches` batches solved by
    # tasks in parallel, each batch reusing one workspace and one symbolic
    # factorization (see `runchunks`: a single batch runs on the calling
    # task, and a failure is thrown as the error the batch met rather than
    # wrapped in the tasks' failure). On a device backend, unless a block
    # sensitivity is asked for, the solve of a batch is done there instead:
    # the matrices of a batch share one sparsity pattern, so they are
    # assembled by one kernel and factorized and solved as a uniform batch,
    # while the frequency loop and every output it computes stay the host
    # ones. The functions of the frequency dependent components are
    # evaluated on the host once a batch, at its mode frequencies, and the
    # device stamps their entries from that table (see
    # `stagefrequencydependent!`), which the host outputs read as well (see
    # `stagedtable!`).
    # The branch is on the type of the backend, so that the sweep of the
    # host is compiled without the device's.
    if !(backend isa CPU)
        # The scattering parameter sensitivities are contracted on the
        # device against both directions' solutions, the shift of the
        # operating point included, which then come back only where the
        # other outputs read them.
        contractsondevice = !isempty(outputarrays.Ssensitivity)
        # what the solutions are read for decides whether the whole solution
        # comes back from the device or only some rows: the scattering
        # parameters read the port rows of the forward solution and the
        # noise port rows of the adjoint one, while the node flux and voltage
        # outputs read all of both
        fullforward = !isempty(outputarrays.nodeflux) ||
            !isempty(outputarrays.voltage)
        fulladjoint = !isempty(outputarrays.nodefluxadjoint) ||
            !isempty(outputarrays.voltageadjoint)
        # The noise scattering parameters are computed where the adjoint
        # solution is, so when they are its only reader the adjoint solution
        # is never copied back. The noise channels of the scattering blocks
        # are formed and contracted on the device too: from the tables of
        # the blocks' data there when a kernel can evaluate every block and
        # none states its noise, and otherwise from the data the host
        # evaluates at each frequency's modes (see `DeviceStagedBlockNoise`).
        wantsnoise = readsnoise(outputarrays)
        # the sweep's arrays go back to the pool however it ends, from the
        # first one it allocates, so that a sweep run again after a failure
        # sizes its batch against them, unless a reuse keeps a sweep which
        # finished for the next. What it holds is named out here; the names
        # inside are the try block's own, each bound once, as the closures
        # which capture them need.
        heldnoiseplan = heldblocknoiseplan = heldsweep = nothing
        noisearrays = Any[]
        refinement = RefinementInfo()
        finished = false
        try
            devicenoiseplan = if wantsnoise &&
                    (!isempty(channels.indices) || !isnothing(channels.plan))
                plandevicenoise(nodeindices, componenttypes, channels.indices,
                    channels.impedances, Nsignalmodes, backend)
            else
                nothing
            end
            heldnoiseplan = devicenoiseplan
            deviceblocknoiseplan = if isnothing(devicenoiseplan) ||
                    isnothing(channels.plan)
                nothing
            elseif candeviceevaluate(lsys.scattering) &&
                    isnothing(channels.signs)
                plandeviceblocknoise(lsys.scattering, channels.plan,
                    Nsignalmodes, backend)
            else
                plandevicestagedblocknoise(lsys.scattering, channels.plan,
                    channels.signs, Nsignalmodes, backend)
            end
            heldblocknoiseplan = deviceblocknoiseplan
            portrows = portsolutionrows(nodeindices, ports.indices,
                Nsignalmodes)
            # When the adjoint direction is solved and the forward solutions are
            # read only at the ports, the port rows of the adjoint solutions
            # carry the port responses as well (see `AdjointPortResponses`), so
            # the forward direction is not solved: one factorization a
            # frequency serves the scattering parameters and the noise.
            adjointspec = if needsadjointsolve(outputarrays, channels.indices,
                    channels.plan)
                (full = fulladjoint,
                    rows = sort!(union(portrows, isnothing(devicenoiseplan) ?
                        portsolutionrows(nodeindices, channels.indices,
                            Nsignalmodes) : Int[])))
            else
                nothing
            end
            fromadjoint = !fullforward && !isnothing(adjointspec) &&
                !contractsondevice
            solutions = devicesolutions(lsys, bnm, w, backend,
                fromadjoint ? nothing : (full = fullforward, rows = portrows),
                adjointspec; factorization = factorization, reuse = reuse,
                sensitivity = contractsondevice ?
                    sensitivityentries(sensitivity.stamps, sensitivity.dAop,
                        lsys.Asparse, lsys.Nmodes;
                        blockentries = sensitivity.blockentries,
                        shift = sensitivity.shift) : nothing)
            heldsweep = solutions
            # The device solves a batch of frequencies, then the host computes
            # their outputs, which read port rows and the device's
            # contractions and are cheap: one worker.
            nworkers = 1
            # where neither direction is staged whole, the workers' solution
            # buffers hold the staged rows alone, read through node indices
            # renumbered to them (`compactsolutions`)
            layout = compactsolutions(solutions, nodeindices, ports.indices,
                Nsignalmodes, size(lsys.Asparse, 1))
            wss = linearizedworkspaces(nworkers, outputarrays, sensitivity,
                lsys, Nports, Nsignalmodes, channels.N, length(wpumpmodes),
                factorization; assembles = false,
                contracts = !contractsondevice, pumpordering = pumpordering,
                solutionrows = layout.nrows)
            # The callbacks below read the sweep through an untyped reference,
            # once a frequency, so that they, and the frequency loop which takes
            # them, have one type whichever directions the sweep solves and
            # compile once. Each is always given: the transposed solutions are
            # read only when the outputs need them (`needsadjointsolve`, which
            # also decides whether the sweep solves them), and the port
            # responses come from them when the forward direction is not
            # solved, else `presolvedports` returns `nothing`.
            sweep = Ref{Any}(solutions)
            # the noise scattering parameters are formed and reduced on the
            # device a batch at a time, after the batch is solved, against
            # scratch which is given back with the plans when the sweep ends
            devicenoisebatch = isnothing(devicenoiseplan) ? nothing :
                devicenoise(devicenoiseplan, deviceblocknoiseplan,
                    solutions.providers, solutions.nb, size(bnm, 2),
                    wpumpmodes, w, !isempty(outputarrays.Snoise),
                    !isempty(outputarrays.Cnoise) ||
                        !isempty(outputarrays.Vout),
                    channels.temperatures; workspace = noisearrays)
            noisecbs = isnothing(devicenoisebatch) ? nothing :
                fill(devicenoisebatch.noise, nworkers)
            # the table of the frequency dependent values of a frequency of
            # the batch, which the noise ports whose values depend on the
            # frequency read
            noisetable = isnothing(lsys.frequencydependent) ? nothing :
                Matrix{ComplexF64}(undef,
                    length(lsys.frequencydependent.providers), Nsignalmodes)
            # each worker's buffers of the port responses read from the
            # adjoint solutions, none when the forward direction is solved
            portresponses = fromadjoint ? adjointportbuffers(nworkers, bnm,
                ports.indices, nodeindices, Nsignalmodes, solutions.astage) :
                nothing
            nb = solutions.nb
            inner! = DeviceSweepOutputs(wss, outputarrays, sensitivity, lsys,
                bnm, ports, channels, nodeindices, componenttypes, w,
                wpumpmodes, Nsignalmodes, factorization, sweep, portresponses,
                noisecbs, contractsondevice, layout)
            for lo in 1:nb:length(w)
                hi = min(lo + nb - 1, length(w))
                # only this touches the device, serially; the outputs of the
                # batch it staged are host work on disjoint frequencies
                solvebatch!(solutions, lo)
                preparenoisebatch!(backend, devicenoisebatch, lo, hi,
                    solutions, noisetable)
                runchunks(inner!, collect(Base.Iterators.partition(lo:hi,
                    1 + (hi - lo) ÷ nworkers)))
            end
            # the systems solved again with matching, and a warning naming
            # those which still miss the backward error tolerance
            refinement = solutions.record[]
            warnunresolved(solutions.unresolved)
            finished = true
        finally
            isnothing(heldsweep) || keepsweep!(reuse, heldsweep, finished)
            releasearrays!(heldnoiseplan)
            releasearrays!(heldblocknoiseplan)
            foreach(releasearrays!, noisearrays)
        end
    else
        # every worker factorizes the same pattern, so its fill reducing
        # ordering is chosen once here for every worker's first
        # factorization, nested dissection on its nodes, the modes of each
        # a block of rows
        ordering = fillordering(factorization, lsys.Asparse;
            blocksize = lsys.Nmodes)
        symbolic = factorizationplan(factorization,lsys.Asparse)
        # the batches run at once, each with factors, solutions and
        # sensitivity work of its own: no more than the memory budget holds
        wantssensitivity = !isempty(outputarrays.Ssensitivity)
        sensitivitybytes = sensitivityworkerbytes(sensitivity.stamps,
            sensitivity.reverse, wantssensitivity,
            wantssensitivity && !isempty(sensitivity.dAop), lsys.Asparse,
            Nports*Nsignalmodes, pumpordering)
        # and one recovery of their factors
        nbatches = concurrentbatches(sweepbatchbytes(factorization, symbolic,
            lsys.Asparse, Nsignalmodes, size(bnm, 2), channels.N*Nsignalmodes,
            sensitivitybytes, sweeprecoverybytes(factorization, symbolic,
                lsys.Asparse, size(bnm, 2))), min(nbatches, length(w)))
        batches = collect(Base.Iterators.partition(1:length(w),
            1 + (length(w) - 1) ÷ nbatches))
        # When the adjoint direction is solved and the forward solutions are
        # read only at the ports, the port rows of the adjoint solutions
        # carry the port responses as well (see `AdjointPortResponses`), so
        # the forward direction is not solved, as on a device
        adjointonly = needsadjointsolve(outputarrays, channels.indices,
                channels.plan) && isempty(outputarrays.nodeflux) &&
            isempty(outputarrays.voltage) && isempty(outputarrays.Ssensitivity)
        # each batch returns the record of its factorization's checked and
        # recovered solves
        # the host's solves take the right-hand sides dense
        bdense = Matrix(bnm)
        runbatches() = runchunks(batches) do _, batch
            ws = LinearizedWorkspace(outputarrays, sensitivity, lsys,
                Nports, Nsignalmodes, channels.N,
                length(wpumpmodes), factorization;
                ordering = ordering, pumpordering = pumpordering, symbolic = symbolic)
            hblinsolve_inner!(ws, outputarrays, sensitivity, lsys, bdense, ports,
                channels, nodeindices, componenttypes, w, wpumpmodes,
                Nsignalmodes, batch, factorization;
                adjointports = adjointonly ? adjointportbuffer(bnm,
                    ports.indices, nodeindices, Nsignalmodes, (full = true,)) :
                    nothing)
            (workerrefinement(ws), ws.check.unresolved)
        end
        # a structured factorization's dense products would each spawn BLAS
        # threads; with several batches the batches are the parallelism, so
        # each task gets one BLAS thread while the sweep runs
        records = if factorization isa StructuredFactorization && length(batches) > 1
            withoneblasthread(runbatches)
        else
            runbatches()
        end
        refinement = reduce(mergerefinement, map(first, records);
            init = RefinementInfo())::RefinementInfo
        # a warning naming the frequencies whose solves were refused
        warnunresolved(sort!(reduce(vcat, map(last, records);
            init = Tuple{Float64,Float64}[])))
    end

    return outputarrays, refinement
end

"""
    linearizedoutputs(; ...)

The last stage of [`hblinsolve`](@ref): the [`LinearizedHB`](@ref) of the
sweep, its arrays keyed by mode, port, node and frequency when asked. It
takes the compiled circuit for the names it records, which no stage
before it reads.
"""
function linearizedoutputs(; psc,
        outputarrays, w, keyedarrays, sensitivitylabels, Nsignalmodes,
        Nnodes, nodeindices,
        componenttypes, Nbranches, ports, portnumbers, modes,
        sensitivitynames, sensitivityindices, channels, ssys, requests,
        refinement)
    # the names the result records are the compiled circuit's own
    nodenames = psc.nodenames
    componentnames = psc.componentnames
    componentnamedict = psc.componentnamedict
    mutualinductorbranchnames = coupledinductornames(psc)
    signalindex = 1
    # the quantum efficiency of an ideal two mode amplifier with the same
    # gain
    QEideal = outputarrays.QEideal

    # the requested outputs as keyed arrays when `keyedarrays = true`, and
    # as they are otherwise: `keyed(f, requested, a)` applies the keying `f`
    keyed(f, requested, a) = requested && keyedarrays ? f(a) : a
    byports(a) = Stokeyed(a, modes, portnumbers, modes, portnumbers, w)
    bynodes(a) = nodevariabletokeyed(a, modes, nodenames, modes, portnumbers,
        w)
    # S is computed whenever the sensitivities are, which scale by it, and
    # is returned only when asked for
    Sout = requests.S ? keyed(byports, true, outputarrays.S) :
        zeros(Complex{Float64}, 0, 0, 0)
    Snoiseout = keyed(requests.Snoise, outputarrays.Snoise) do a
        Snoisetokeyed(a, modes, noisechannelnames(componentnames,
            channels.indices, channels.plan, ssys), modes, portnumbers, w)
    end
    # the added noise covariance is indexed by output port mode on both
    # sides, the second conjugated
    Cnoiseout = keyed(a -> Cnoisetokeyed(a, modes, portnumbers, w),
        requests.Cnoise, outputarrays.Cnoise)
    # the output covariance has the axes of the added one, and the
    # occupation those of the commutation relations
    Voutout = keyed(a -> Cnoisetokeyed(a, modes, portnumbers, w),
        requests.Vout, outputarrays.Vout)
    Ssensitivityout = keyed(requests.Ssensitivity,
            outputarrays.Ssensitivity) do a
        Ssensitivitytokeyed(a, modes, portnumbers, modes, portnumbers,
            isnothing(sensitivitylabels) ? sensitivitynames :
                sensitivitylabels, w)
    end
    QEout = keyed(byports, requests.QE, outputarrays.QE)
    QEidealout = keyed(byports, requests.QE, QEideal)
    CMout = keyed(a -> CMtokeyed(a, modes, portnumbers, w), requests.CM,
        outputarrays.CM)
    nbarout = keyed(a -> CMtokeyed(a, modes, portnumbers, w), requests.nbar,
        outputarrays.nbar)
    nodefluxout = keyed(bynodes, requests.nodeflux, outputarrays.nodeflux)
    nodefluxadjointout = keyed(bynodes, requests.nodefluxadjoint,
        outputarrays.nodefluxadjoint)
    voltageout = keyed(bynodes, requests.voltage, outputarrays.voltage)
    voltageadjointout = keyed(bynodes, requests.voltageadjoint,
        outputarrays.voltageadjoint)

    return LinearizedHB(w, modes, Sout, Snoiseout, Cnoiseout, Voutout,
        Ssensitivityout, QEout,
        QEidealout, CMout, nbarout, nodefluxout, nodefluxadjointout,
        voltageout, voltageadjointout, nodenames, nodeindices, componentnames,
        componenttypes, componentnamedict, mutualinductorbranchnames,
        portnumbers, ports.indices, ports.impedances,
        Float64[something(b, 0.0) for b in ports.baths],
        Bool[!isnothing(b) for b in ports.baths], channels.indices, channels.temperatures,
        sensitivitynames, sensitivityindices,
        Nsignalmodes, Nnodes, Nbranches, length(ports.indices), signalindex,
        refinement)
end

"""
    LinearizedRequests(; S, Snoise, Cnoise, Vout, Ssensitivity, QE, CM,
        nbar, nodeflux, nodefluxadjoint, voltage, voltageadjoint)

The outputs asked of one [`hblinsolve`](@ref) run, each field `true` when
the keyword `return` followed by its name is (`S` for `returnS`): the
arrays [`LinearizedArrays`](@ref) allocates, and the outputs the last
stage of the sweep returns, keyed when asked. Made once from the keywords.
"""
Base.@kwdef struct LinearizedRequests
    S::Bool
    Snoise::Bool
    Cnoise::Bool
    Vout::Bool
    Ssensitivity::Bool
    QE::Bool
    CM::Bool
    nbar::Bool
    nodeflux::Bool
    nodefluxadjoint::Bool
    voltage::Bool
    voltageadjoint::Bool
end

"""
    LinearizedArrays(requests::LinearizedRequests; Nports, Nmodes,
        Nnoisechannels, Ncomponents, Nnodes, Nfrequencies)

The preallocated output arrays of one [`hblinsolve`](@ref) run, filled per
frequency by [`hblinsolve_inner!`](@ref). An output which was not requested
is a zero size array of the same dimensionality, which signals, through
`isempty`, that it is not to be computed. The output shapes and the request
conditions are defined here and nowhere else.
"""
struct LinearizedArrays
    S::Array{Complex{Float64},3}
    Snoise::Array{Complex{Float64},3}
    # the added noise covariance at the output ports, `Y` of the Gaussian
    # channel whose `X` is `S`, and the whole output covariance
    Cnoise::Array{Complex{Float64},3}
    Vout::Array{Complex{Float64},3}
    Ssensitivity::Array{Complex{Float64},4}
    QE::Array{Float64,3}
    QEideal::Array{Float64,3}
    CM::Array{Float64,2}
    # the occupation of each output port mode
    nbar::Array{Float64,2}
    nodeflux::Array{Complex{Float64},3}
    nodefluxadjoint::Array{Complex{Float64},3}
    voltage::Array{Complex{Float64},3}
    voltageadjoint::Array{Complex{Float64},3}
end

function LinearizedArrays(requests::LinearizedRequests; Nports::Integer,
    Nmodes::Integer, Nnoisechannels::Integer, Ncomponents::Integer,
    Nnodes::Integer, Nfrequencies::Integer)

    r = requests
    NPM = Nports*Nmodes
    Nnodal = Nmodes*(Nnodes-1)
    za(request, T, dims...) = request ? zeros(T, dims...) :
        zeros(T, ntuple(_ -> 0, length(dims))...)
    return LinearizedArrays(
        za(r.S, Complex{Float64}, NPM, NPM, Nfrequencies),
        za(r.Snoise, Complex{Float64}, Nnoisechannels*Nmodes, NPM,
            Nfrequencies),
        za(r.Cnoise, Complex{Float64}, NPM, NPM, Nfrequencies),
        za(r.Vout, Complex{Float64}, NPM, NPM, Nfrequencies),
        za(r.Ssensitivity, Complex{Float64}, NPM, NPM, Ncomponents,
            Nfrequencies),
        za(r.QE, Float64, NPM, NPM, Nfrequencies),
        za(r.QE, Float64, NPM, NPM, Nfrequencies),
        za(r.CM, Float64, NPM, Nfrequencies),
        za(r.nbar, Float64, NPM, Nfrequencies),
        za(r.nodeflux, Complex{Float64}, Nnodal, NPM, Nfrequencies),
        za(r.nodefluxadjoint, Complex{Float64}, Nnodal, NPM, Nfrequencies),
        za(r.voltage, Complex{Float64}, Nnodal, NPM, Nfrequencies),
        za(r.voltageadjoint, Complex{Float64}, Nnodal, NPM, Nfrequencies))
end

"""
    LinearizedWorkspace

The scratch of one worker's pass over a range of signal frequencies in
[`hblinsolve_inner!`](@ref).

The largest buffers are the size of the solution and of the system matrix,
so a worker is given one workspace once and reuses it across every range of
frequencies it is handed. This is what lets the device path hand out one
batch of frequencies at a time while keeping the host work parallel.
"""
struct LinearizedWorkspace{TA,TC,TR,TS}
    phin::Matrix{Complex{Float64}}
    inputwave::Vector{Complex{Float64}}
    outputwave::Matrix{Complex{Float64}}
    noiseoutputwave::Matrix{Complex{Float64}}
    phinforward::Matrix{Complex{Float64}}
    dAsparse::TA
    dAphin::Matrix{Complex{Float64}}
    sensitivitycontraction::TS
    sensitivitycache::TC
    sensitivityrevbufs::TR
    sensitivitygamma::Vector{Complex{Float64}}
    sensitivitybeta::Vector{Complex{Float64}}
    wmodes::Vector{Float64}
    Asparsecopy::SparseMatrixCSC{Complex{Float64},Int}
    cache::FactorizationCache
    # the scattering matrix and the noise scattering matrix of a frequency
    # when they are not stored, a single slice each, so that a frequency's
    # matrices are views of a 3-d array whether they are stored or not
    Sworking::Array{Complex{Float64},3}
    Snoiseworking::Array{Complex{Float64},3}
    # the scratch of the scattering block noise channels, and of
    # the block evaluation at each frequency of the assembly
    scatteringnoisework::ScatteringNoiseWorkspace
    scatteringwork::ScatteringWorkspace
    # the symmetrized noise nbar + 1/2 of each noise channel mode and of
    # each port mode, rebuilt per frequency
    channelnoise::Vector{Float64}
    portnoise::Vector{Float64}
    # the scattering matrix weighted by the noise of each input and the
    # added noise covariance when only the output covariance asks for it
    # (a single slice, as the working matrices above), both empty unless
    # the output covariance is asked for
    Sweighted::Matrix{Complex{Float64}}
    Cscratch::Array{Complex{Float64},3}
    # the noise scaled conjugate of the noise scattering matrix, the second
    # factor of the added noise covariance, when that is asked for
    noiseweighted::Matrix{Complex{Float64}}
    # the reduction of the noise scattering matrix the quantum efficiency
    # and the commutation relations read, formed per frequency, and the
    # scratch of their compensated row sums
    noise::NoiseReduction{Vector{Float64}}
    rowsum::Vector{Float64}
    rowcomp::Vector{Float64}
    # this worker's private scattering block sensitivity state, or nothing
    blocksens::Any
    # the record of this worker's checked solves
    check::SweepCheck
end

"""
    LinearizedWorkspace(arrays::LinearizedArrays, sensitivity, lsys, Nports,
        Nmodes, Nnoisechannels, Nwpumpmodes, factorization;
        assembles::Bool = true, contracts::Bool = true, ordering = nothing,
        pumpordering = nothing, symbolic = nothing,
        solutionrows = size(lsys.Asparse, 1))

Make the scratch of one worker. `assembles` is false when the solutions are
supplied from elsewhere and nothing writes into a copy of the system matrix,
which on a large problem is the biggest allocation here, and `contracts`
false when the sensitivity contractions are supplied from elsewhere too,
so that the worker holds neither a copy of the forward solution nor the
scratch of a contraction. `ordering` and
`pumpordering`, when given, are the fill reducing orderings of the system
matrix and of the pump Jacobian (see [`fillordering`](@ref)), which the
worker's first factorizations then take rather than choose. `symbolic`, when
supplied, is a shared structured factorization plan; each worker creates its
own numeric factors and solve workspace from it. `solutionrows` is the
number of rows of the worker's solution buffer: the system's size, or the
staged rows alone when the solutions come from a device sweep that stages
only those (`compactsolutions`).
"""
function LinearizedWorkspace(arrays::LinearizedArrays, sensitivity, lsys,
    Nports::Integer, Nmodes::Integer, Nnoisechannels::Integer,
    Nwpumpmodes::Integer, factorization; assembles::Bool = true,
    contracts::Bool = true, ordering = nothing, pumpordering = nothing, symbolic = nothing,
    solutionrows::Integer = size(lsys.Asparse, 1))

    n = size(lsys.Asparse, 1)
    np = Nports*Nmodes
    cplx(a, b) = zeros(Complex{Float64}, a, b)
    slice(a, b) = zeros(Complex{Float64}, a, b, 1)
    wantssensitivity = !isempty(arrays.Ssensitivity) && contracts
    # the forward solution, which the adjoint solve overwrites, the derivative
    # of the system matrix with respect to one component, and the contraction.
    # The operating point contribution is dense on the sparsity structure of
    # the system matrix, so it needs a matrix and a product; the stamps of the
    # individual components do not.
    wantsop = wantssensitivity && !isempty(sensitivity.dAop)
    phinforward = wantssensitivity ? cplx(n, np) : cplx(0, 0)
    # one factorization of the pump Jacobian per worker; a sparse
    # factorization cannot be solved against from several threads at once
    sensitivitycache = if isnothing(sensitivity.reverse)
        nothing
    else
        c = FactorizationCache()
        # the canonical Jacobian when a direct current block is active: the
        # adjoint has to be taken through the system which was solved
        J = sensitivityjacobian(sensitivity.reverse.op)
        isnothing(pumpordering) || seedordering!(c, J, pumpordering)
        tryfactorize!(c, pumpjacobianfactorization(factorization), J)
        c
    end
    # a copy of the system matrix, because it is modified per frequency,
    # potentially by several workers at once
    A = assembles ? factorizationmatrix(symbolic,lsys.Asparse) : lsys.Asparse
    cache = FactorizationCache()
    isnothing(symbolic) || (cache.factorization = factorizationworkspace(symbolic,A))
    isnothing(ordering) || seedordering!(cache, A, ordering)
    return LinearizedWorkspace(
        cplx(solutionrows, np), zeros(Complex{Float64}, np), cplx(np, np),
        cplx(Nnoisechannels*Nmodes, np),
        phinforward,
        wantsop ? copy(lsys.Asparse) : lsys.Asparse,
        wantsop ? cplx(size(phinforward)...) : cplx(0, 0),
        StampContraction(wantssensitivity ? sensitivity.stamps :
            SensitivityStamp[], np), sensitivitycache,
        isnothing(sensitivity.reverse) ? nothing :
            ReverseSensitivityBuffers(sensitivity.reverse, np),
        zeros(Complex{Float64}, np), zeros(Complex{Float64}, np),
        zeros(Float64, Nwpumpmodes),
        A, cache, slice(np, np), slice(Nnoisechannels*Nmodes, np),
        ScatteringNoiseWorkspace(), ScatteringWorkspace(),
        zeros(Float64, Nnoisechannels*Nmodes), zeros(Float64, np),
        isempty(arrays.Vout) ? cplx(0, 0) : cplx(np, np),
        (isempty(arrays.Vout) || !isempty(arrays.Cnoise)) ? slice(0, 0) :
            slice(np, np),
        (isempty(arrays.Cnoise) && isempty(arrays.Vout)) ? cplx(0, 0) :
            cplx(Nnoisechannels*Nmodes, np),
        NoiseReduction(zeros(Float64, np), zeros(Float64, np)),
        zeros(Float64, np), zeros(Float64, np),
        isempty(sensitivity.blockentries) ? nothing :
            WorkerBlockSensitivity(sensitivity.stamps,
                sensitivity.blockentries), SweepCheck())
end

"""
    sensitivityworkerbytes(stamps, reverse, wantssensitivity, wantsop, A,
        np, pumpordering)

The bytes one worker of a host sweep holds for the scattering parameter
sensitivities beside its factors and solutions
([`LinearizedWorkspace`](@ref)), what [`sweepbatchbytes`](@ref) adds for
them: with `wantssensitivity`, the copy of the forward solution of the
`np` port mode sources on the rows of `A` and the contraction of the
`stamps` ([`StampContraction`](@ref)), and with `wantsop` too the
operating point term's copy of `A` and its product; with the reverse
order's [`ReverseSensitivity`](@ref) `reverse`, its buffers
([`reversebufferbytes`](@ref)) and the worker's KLU factorization of the
pump Jacobian under the ordering the workers share, `pumpordering`
([`klufactorbytes`](@ref)).
"""
function sensitivityworkerbytes(stamps, reverse, wantssensitivity::Bool,
    wantsop::Bool, A::SparseMatrixCSC, np::Integer, pumpordering)
    n = size(A, 1)
    bytes = 0
    if wantssensitivity
        bytes += n*np*sizeof(Complex{Float64}) + stampcontractionbytes(stamps, np)
        wantsop && (bytes += nnz(A)*(sizeof(eltype(A)) + sizeof(Int)) +
            (n + 1)*sizeof(Int) + n*np*sizeof(Complex{Float64}))
    end
    if !isnothing(reverse)
        J = sensitivityjacobian(reverse.op)
        bytes += reversebufferbytes(reverse, np) + klufactorbytes(J, pumpordering)
    end
    return bytes
end

"""
    klufactorbytes(A::SparseMatrixCSC, ordering)

The bytes a KLU factorization of `A` holds with the entries of its
factors under `ordering` ([`sparsefactorbytes`](@ref)) beside the arrays
every KLU factorization of `A` holds ([`kluarraybytes`](@ref)).
"""
klufactorbytes(A::SparseMatrixCSC, ordering) =
    kluarraybytes(A, sparsefactorbytes(A, eltype(A), ordering))

"""
    kluarraybytes(A::SparseMatrixCSC, factorbytes)

The bytes a KLU factorization of `A` holds whose factors' entries, each
with its index, take `factorbytes`: KLU.jl's copy of the matrix, and for
each row the arrays KLU keeps beside the factors, `KLUROWINDICES` indices
and one entry, as KLU's own count of its memory (`memusage`) gives them.
"""
function kluarraybytes(A::SparseMatrixCSC, factorbytes::Integer)
    T = eltype(A)
    return nnz(A)*(sizeof(T) + sizeof(Int)) + (size(A, 2) + 1)*sizeof(Int) +
        factorbytes + size(A, 1)*(KLUROWINDICES*sizeof(Int) + sizeof(T))
end

# the indices of the arrays a KLU factorization keeps for each row beside
# its factors' entries and one entry of its own, symbolic and numeric (the
# permutations, the pointers and lengths of the columns, the scale factors
# and the work)
const KLUROWINDICES = 15

"""
    sweepsolve!(x, check::SweepCheck, cache, factorization, A, b, transposed, w)

The solve of the sweep's system `A`, or of its transpose, at the signal
frequency `w` through the factors `cache` holds, accepted as every solve
of a sweep is: at a backward error within `LINEARACCEPTEPS` epsilons,
after its refinement and one recovery. A
[`StructuredFactorization`](@ref)'s factors check their own solves and
recover by a plan of the frequency's values, then by KLU; the solve of
any other factorization is measured and refined here
(`StructuredLU.refinedsolve!`), and KLU's recovery is a factorization of
the frequency's values with pivots of their own, where the sweep's
refactorization kept an earlier frequency's (`sweeprecovery!`). A solve
which is refused sets `x` to `NaN` and records the frequency in `check`.
"""
function sweepsolve!(x, check::SweepCheck, cache, factorization, A, b,
    transposed::Bool, w::Real)
    err = try
        Float64(Base.invokelatest(checkedsweepsolve!, x, check, cache,
            cache.factorization, factorization, A, b, transposed))::Float64
    catch e
        e isa BlockSolveError || rethrow()
        Float64(e.backwarderror)::Float64
    end
    if !(err <= sweepacceptance())
        fill!(x, NaN)
        u = check.unresolved
        if !isempty(u) && first(last(u)) == w
            u[end] = (w, max(last(last(u)), err))
        else
            push!(u, (Float64(w), Float64(err)))
        end
    end
    return x
end
function checkedsweepsolve!(x, check, cache, F, factorization, A, b, transposed)
    work = check.work
    if isnothing(work)
        work = check.work = StructuredLU.CheckWorkspace(eltype(x), size(x), RowEntries(A))
    end
    check.refinement = mergerefinement(check.refinement, RefinementInfo(checked = 1))
    err = StructuredLU.refinedsolve!(x, F, A, b, work, transposed)
    err <= sweepacceptance() && return err
    sweeprecovery!(cache, factorization, A) || return err
    check.refinement = mergerefinement(check.refinement, RefinementInfo(recovered = 1))
    return StructuredLU.refinedsolve!(x, cache.factorization, A, b, work, transposed)
end

"""
    sweeprecovery!(cache, factorization, A)

The one recovery of a sweep's solve through `factorization` which missed
its acceptance: whether `cache` now holds other factors of `A`. KLU's
are factorized again with partial pivoting on these values, where the
refactorization may have kept the pivots of an earlier frequency
([`klurefactor!`](@ref)); a factorization which pivots on the values at
every frequency has none.
"""
sweeprecovery!(cache, factorization, A) = false
function sweeprecovery!(cache, factorization::KLUFactorization, A)
    KLU.klu_factor!(cache.factorization; factorization.kwargs...)
    return true
end

# the record of a worker's solves: its factors' own and those checked here
workerrefinement(ws::LinearizedWorkspace) =
    mergerefinement(mergerefinement(refinementrecord(ws.cache.factorization),
        ws.check.refinement), RefinementInfo(unresolved = length(ws.check.unresolved)))

# `n` workspaces of the linearized sweep, one a worker
function linearizedworkspaces(n, args...; kwargs...)
    wss = [LinearizedWorkspace(args...; kwargs...)]
    for _ in 2:n
        push!(wss, LinearizedWorkspace(args...; kwargs...))
    end
    return wss
end

# `n` workers' buffers of the port responses read from the adjoint
# solutions (`AdjointPortResponses`)
function adjointportbuffers(n, bnm, portindices, nodeindices, Nsignalmodes, astage)
    buffers = [adjointportbuffer(bnm, portindices, nodeindices, Nsignalmodes, astage)]
    for _ in 2:n
        push!(buffers, adjointportbuffer(bnm, portindices, nodeindices, Nsignalmodes, astage))
    end
    return buffers
end
function adjointportbuffer(bnm, portindices, nodeindices, Nsignalmodes, astage)
    ap = AdjointPortResponses(bnm, portindices, nodeindices, Nsignalmodes, astage)
    return (ap = ap, flux = zeros(ComplexF64, size(bnm, 2), size(bnm, 2)),
        z = zeros(ComplexF64, length(ap.rows), size(bnm, 2)))
end

# The outputs of the frequencies `batch` of a device sweep's staged batch
# on worker `t` (`runchunks`), which read the sweep through the untyped
# reference `sweep`: its forward and adjoint solutions, the port responses
# from the adjoint ones into the worker's `portresponses` where the
# forward direction is not solved, the noise of the worker's callback in
# `noisecbs`, the staged tables, and the sensitivities contracted on the
# device where `contractsondevice`; `layout` is the layout of the workers'
# solutions (`compactsolutions`)
struct DeviceSweepOutputs{WS, A, SE, L, B, P, C, NI, CT, W, WP, F, PR, NC} <: Function
    wss::WS
    outputarrays::A
    sensitivity::SE
    lsys::L
    bnm::B
    ports::P
    channels::C
    nodeindices::NI
    componenttypes::CT
    w::W
    wpumpmodes::WP
    Nsignalmodes::Int
    factorization::F
    sweep::Base.RefValue{Any}
    portresponses::PR
    noisecbs::NC
    contractsondevice::Bool
    layout::@NamedTuple{keys::Matrix{Int}, forward::Vector{Int},
        adjoint::Vector{Int}, nrows::Int}
end
function (s::DeviceSweepOutputs)(t, batch)
    sweep = s.sweep
    portresponses = s.portresponses
    c = s.layout
    return hblinsolve_inner!(s.wss[t], s.outputarrays, s.sensitivity, s.lsys,
        s.bnm, s.ports, s.channels, s.nodeindices, s.componenttypes, s.w,
        s.wpumpmodes, s.Nsignalmodes, batch, s.factorization;
        solutionkeys = c.keys,
        presolved = (i, phin) -> forwardsolution!(phin, sweep[], i, c.forward),
        presolvedports = i -> isnothing(portresponses) ? nothing :
            adjointportflux!(portresponses[t].flux, portresponses[t].z,
                sweep[], i, portresponses[t].ap),
        presolvedadjoint = (i, phin) -> adjointsolution!(phin, sweep[], i,
            c.adjoint),
        presolvednoise = isnothing(s.noisecbs) ? nothing : s.noisecbs[t],
        presolvedtable = (i, table) -> stagedtable!(table, sweep[], i),
        presolvedsensitivity = s.contractsondevice ?
            (i -> sensitivitycontractions(sweep[], i)) : nothing)
end

"""
    hblinsolve_inner!(ws::LinearizedWorkspace, arrays::LinearizedArrays,
        sensitivity, lsys, bnm, ports, channels, nodeindices,
        componenttypes, w, wpumpmodes, Nmodes, wi, factorization;
        presolved = nothing, presolvedports = nothing,
        presolvedadjoint = nothing, presolvednoise = nothing,
        presolvedtable = nothing, presolvedsensitivity = nothing,
        adjointports = nothing, solutionkeys = nodeindices)

Solve the linearized problem at the frequencies `w[wi]`, using the
workspace `ws`, assembling each system matrix from the
[`HBLinearizedSystem`](@ref) `lsys` with [`assemblesystemmatrix!`](@ref)
and writing the results into the [`LinearizedArrays`](@ref) `arrays`
through per frequency views. An empty output array means that output was
not requested; small working matrices stand in for outputs which are
computed but not stored (`S` when only the quantum efficiency needs it).

`sensitivity` is a named tuple with the fixed operating point `stamps`,
the operating point `dAop` stamps of the forward contraction order, the
[`ReverseSensitivity`](@ref) of the reverse order, or `nothing`, and the
`blockentries` of the scattering block parameters, one `(stamp index,
derivative system, positions)` per block pair, from which each worker
rebuilds the block stamps at every frequency (see
[`WorkerBlockSensitivity`](@ref)).
`channels` is a named tuple with the noise channels of the sweep: the
`indices` and `impedances` of the dissipative components, the `plan` of
the channels of the scattering blocks ([`ScatteringNoisePlan`](@ref), or
`nothing`), their number `N`, the `temperatures` of every channel and the
`signs` of each in the commutation relations (see
[`noisechannelsigns`](@ref)). `ports` is a named tuple with the ports'
component `indices`, their reference `impedances` and the `temperatures`
of their terminations, in the order of the port axes. `presolved`,
`presolvedadjoint` and `presolvednoise` are callbacks which replace the
assemble, factorize and solve of a frequency, the transposed solve, and
the noise scattering calculation with solutions computed elsewhere, which
is how the device sweep hands back its batches (see
[`devicesolutions`](@ref)); a caller which supplies the solution supplies
the transposed one too whenever an output reads it, since the transposed
solve here needs the factors of a solve here. `presolvedports` returns at a
frequency the port branch fluxes of the forward solutions and the node
indices to read them through, which the device sweep reads from the adjoint
solutions when the outputs read the forward ones only at the ports (see
[`AdjointPortResponses`](@ref)), or `nothing`, when `presolved` supplies the
forward solution; the transposed solution is then supplied as well. `presolvedtable` fills the
values of the frequency dependent functions at a frequency's modes from
where they were evaluated for its solve, in place of evaluating them again.
`presolvedsensitivity` returns at a frequency the contraction of each
sensitivity stamp with its operating point contribution against the forward
and adjoint solutions, which the device sweep forms where they are (see
[`contractsensitivities!`](@ref)), in place of the contraction here, which
reads the whole of both; it is not given with the reverse order.
`adjointports`, a buffer of `adjointportbuffer`'s with the whole
solution staged, has a sweep solved here solve only the transposed system,
the port responses read from its port rows (see
[`AdjointPortResponses`](@ref)), where the outputs read the forward
solutions only at the ports. `solutionkeys` are the node indices the
solutions in `ws` are read through for the port and noise waves: those of
the circuit, or, where the device sweep stages only some rows of either
direction, their renumbering to those rows (see `compactsolutions`).

A solve which misses its acceptance sets the outputs read from it to
`NaN` and is recorded in the worker's [`SweepCheck`](@ref).

Different frequency ranges may be computed in parallel: `lsys`,
`sensitivity` and `arrays` (through disjoint views) are shared, and each
task has its own `ws`.
"""
function hblinsolve_inner!(ws::LinearizedWorkspace, arrays::LinearizedArrays,
    sensitivity, lsys, bnm, ports, channels, nodeindices, componenttypes,
    w, wpumpmodes, Nmodes, wi, factorization; presolved = nothing,
    presolvedports = nothing, presolvedadjoint = nothing,
    presolvednoise = nothing,
    presolvedtable = nothing, presolvedsensitivity = nothing,
    adjointports = nothing, solutionkeys = nodeindices)

    Nports = length(ports.indices)
    Nnoiseports = length(channels.indices)
    phin = ws.phin
    inputwave = ws.inputwave
    outputwave = ws.outputwave
    noiseoutputwave = ws.noiseoutputwave
    phinforward = ws.phinforward
    dAsparse = ws.dAsparse
    dAphin = ws.dAphin
    sensitivitycontraction = ws.sensitivitycontraction
    sensitivitycache = ws.sensitivitycache
    sensitivityrevbufs = ws.sensitivityrevbufs
    sensitivitygamma = ws.sensitivitygamma
    sensitivitybeta = ws.sensitivitybeta
    wmodes = ws.wmodes
    Asparsecopy = ws.Asparsecopy
    cache = ws.cache
    Sworking = ws.Sworking
    Snoiseworking = ws.Snoiseworking
    scatteringnoisework = ws.scatteringnoisework
    scatteringwork = ws.scatteringwork
    channelnoise = ws.channelnoise
    portnoise = ws.portnoise
    rowsum = ws.rowsum
    rowcomp = ws.rowcomp

    # whether the transposed (adjoint) system must be solved: always for
    # the sensitivities, and otherwise when an output which reads the
    # adjoint solution (the noise scattering parameters, the quantum
    # efficiency, the commutation relations, the adjoint node outputs) was
    # requested
    needsadjoint = needsadjointsolve(arrays, channels.indices, channels.plan)

    # this worker's scattering block sensitivity state, bound before the
    # loop, where the signal frequency is `wsi`
    blocksens = ws.blocksens

    # the values of the providers of the frequency dependent entries and
    # noise ports at the mode frequencies, refilled at each frequency
    fd = lsys.frequencydependent
    table = isnothing(fd) ? nothing :
        Matrix{ComplexF64}(undef, length(fd.providers), Nmodes)

    # The source current of each port mode in its own drive column, the only
    # source current its waves are credited with: a port which shares a node
    # with the driven one carries none.
    portsources = portsourcecurrents(bnm, ports.indices, nodeindices, Nmodes)
    portdrives = Diagonal(portsources)
    wantsS = !isempty(arrays.S) || !isempty(arrays.QE) ||
        !isempty(arrays.QEideal) || !isempty(arrays.CM) ||
        !isempty(arrays.nbar) || !isempty(arrays.Vout) ||
        !isempty(arrays.Ssensitivity)
    # the scattering parameters and the noise scattering parameters both
    # divide by the incident waves of the port drives
    wantswaves = wantsS || !isempty(arrays.Snoise) || !isempty(arrays.Cnoise)
    # the noise outputs: the output's symmetrized noise, which the quantum
    # efficiency and the occupation read, the whole output covariance,
    # which needs the covariance the circuit adds whether or not that is
    # returned, and the reduction of the noise channels
    wantsoutputnoise = !isempty(arrays.QE) || !isempty(arrays.nbar)
    wantsVout = !isempty(arrays.Vout)
    wantscnoise = !isempty(arrays.Cnoise) || wantsVout
    wantsreduction = wantsoutputnoise || !isempty(arrays.CM)
    # the sign kind of each noise row in the commutation relations, read
    # at each frequency when a lumped channel can be active at some mode
    rowkinds = mayactive(channels.indices, channels.impedances,
        componenttypes) ? Vector{Float64}(undef, channels.N*Nmodes) : nothing

    for i in wi

        # this frequency's slice of each stored matrix, or the workspace's
        # single slice when it is not stored: the same type either way, so
        # that the stages below compile once whichever outputs are stored
        Sview = isempty(arrays.S) ? view(Sworking, :, :, 1) :
            view(arrays.S, :, :, i)
        Snoiseview = isempty(arrays.Snoise) ? view(Snoiseworking, :, :, 1) :
            view(arrays.Snoise, :, :, i)
        Cview = isempty(arrays.Cnoise) ? view(ws.Cscratch, :, :, 1) :
            view(arrays.Cnoise, :, :, i)
        # the reduction of the noise channels, zero when the circuit has
        # none: the workspace's, which only the channels write, so that the
        # outputs below see one type
        reduction = ws.noise

        # the signal plus pump mode frequencies
        wsi = w[i]
        wmodes .= wsi .+ wpumpmodes
        if !isnothing(table)
            isnothing(presolvedtable) ? providervalues!(table, fd.providers, wmodes) :
                presolvedtable(i, table)
        end

        # assemble the system matrix at this frequency,
        # Asparsecopy = AoLjnm + invLnm + im*Gnm*w - Cnm*w^2 with the per
        # column mode frequency, conjugating the negative frequency mode
        # entries and resolving the frequency dependent ones
        portflux = isnothing(presolvedports) ? nothing : presolvedports(i)
        if !isnothing(portflux)
            # the port responses come from the staged transposed solutions
        elseif isnothing(presolved)
            assemblesystemmatrix!(Asparsecopy, lsys, wmodes;
                scatteringwork = scatteringwork, table = table)

            # factorize the matrix, reusing the symbolic analysis
            tryfactorize!(cache, factorization, Asparsecopy)

            if isnothing(adjointports)
                sweepsolve!(phin, ws.check, cache, factorization, Asparsecopy, bnm, false, wsi)
            else
                # the transposed system alone, whose port rows give the
                # port responses
                sweepsolve!(phin, ws.check, cache, factorization, Asparsecopy, bnm, true, wsi)
                portflux = adjointportflux!(adjointports.flux, adjointports.z,
                    phin, adjointports.ap)
            end
        else
            presolved(i, phin)
        end

        isempty(arrays.voltage) ||
            fluxtovoltage!(view(arrays.voltage, :, :, i), phin, wmodes, Nmodes)

        # copy the node fluxes for output; the auxiliary variables are
        # internal
        if !isempty(arrays.nodeflux)
            copy!(view(arrays.nodeflux,:,:,i), view(phin, 1:size(arrays.nodeflux,1), :))
        end

        if wantswaves
            calcinputwaves!(inputwave, portsources, ports.indices,
                ports.waveimpedances, componenttypes, wmodes, table)
        end

        # the scattering parameters
        if wantsS
            if isnothing(portflux)
                calcoutputwaves!(outputwave, phin, portdrives, ports.indices,
                    ports.waveimpedances, solutionkeys, componenttypes, wmodes,
                    table)
            else
                flux, keys = portflux
                calcoutputwaves!(outputwave, flux, portdrives, ports.indices,
                    ports.waveimpedances, keys, componenttypes, wmodes, table)
            end
            calcscatteringmatrix!(Sview, inputwave, outputwave)

            # the scalars which convert the adjoint contraction into the
            # scattering parameter derivatives
            if !isempty(arrays.Ssensitivity)
                calcsensitivityscaling!(sensitivitygamma, sensitivitybeta,
                    inputwave, portsources, ports.indices,
                    ports.waveimpedances, componenttypes, wmodes, Nmodes, table)
            end
        end

        if needsadjoint

            # keep the forward solution, which the adjoint solve overwrites
            if !isempty(arrays.Ssensitivity) && isnothing(presolvedsensitivity)
                copy!(phinforward, phin)
            end

            # Solve the transposed system, reusing the factorization. By the
            # adjoint identity the response at an output port to a source
            # anywhere in the circuit is that source contracted against the
            # transposed solution driven at the port, which is what the
            # noise and quantum efficiency calculations need. Without
            # scattering blocks this is also the solution with the conjugate
            # pump modulation matrix, related by the diagonal similarity of
            # `assemblesystemmatrix!`; the scattering rows break that
            # similarity, so with blocks it is the transposed system, whose
            # auxiliary port current rows the block noise channels read.
            if !isnothing(presolvedadjoint)
                presolvedadjoint(i, phin)
            elseif isnothing(adjointports)
                sweepsolve!(phin, ws.check, cache, factorization, Asparsecopy, bnm, true, wsi)
            end

            # copy the adjoint node fluxes for output
            if !isempty(arrays.nodefluxadjoint)
                copy!(view(arrays.nodefluxadjoint,:,:,i), view(phin, 1:size(arrays.nodefluxadjoint,1), :))
            end

            isempty(arrays.voltageadjoint) ||
                fluxtovoltage!(view(arrays.voltageadjoint, :, :, i), phin,
                    wmodes, Nmodes)

            # the noise scattering parameters. `presolvednoise` computes
            # them where the adjoint solution was computed and returns only
            # what the quantum efficiency and the commutation relations read,
            # two numbers per port mode rather than a row per noise channel;
            # the host forms the same reduction from its matrix below
            noise = ws.noise
            if !isempty(arrays.Snoise) || wantscnoise || wantsreduction
                if isnothing(presolvednoise)
                    # the noise ports carry no source
                    calcoutputwaves!(noiseoutputwave, phin, nothing,
                        channels.indices, channels.impedances,
                        solutionkeys, componenttypes, wmodes, table)
                    # the channels of the dissipative scattering blocks
                    # follow the lumped ones
                    if !isnothing(channels.plan)
                        scatteringnoisewaves!(noiseoutputwave, channels.plan,
                            lsys.scattering, phin, wmodes,
                            Nnoiseports*Nmodes, scatteringnoisework)
                    end
                    calcscatteringmatrix!(Snoiseview, inputwave, noiseoutputwave)
                    adjointnoisesigns!(Snoiseview, wmodes, Nmodes)
                else
                    noise = presolvednoise(i, inputwave, Snoiseview,
                        wantscnoise ? Cview : nothing, table)
                end
            end

            # the scattering parameter sensitivities; `phin` now holds the
            # transposed solution the contraction needs
            if !isempty(arrays.Ssensitivity) && !isnothing(presolvedsensitivity)
                contractedSsensitivity!(view(arrays.Ssensitivity,:,:,:,i),
                    sensitivity.stamps, presolvedsensitivity(i), Sview,
                    sensitivitygamma, sensitivitybeta, Nmodes)
            elseif !isempty(arrays.Ssensitivity)
                # a scattering block stamp depends on the frequency through S
                # itself, so each worker rebuilds its own copy here
                stamps = if isnothing(blocksens)
                    sensitivity.stamps
                else
                    refreshblockstamps!(blocksens, wmodes)
                    blocksens.stamps
                end
                calcSsensitivity!(view(arrays.Ssensitivity,:,:,:,i),
                    stamps, sensitivity.dAop, dAsparse, dAphin,
                    phinforward, phin, Sview, sensitivitygamma,
                    sensitivitybeta, sensitivitycontraction, wmodes,
                    Nmodes)
                if !isnothing(sensitivity.reverse)
                    calcSsensitivityreverse!(view(arrays.Ssensitivity,:,:,:,i),
                        sensitivity.reverse, phinforward, phin,
                        sensitivitygamma, sensitivitybeta,
                        sensitivitycache, sensitivityrevbufs)
                end
            end

            # the state of each channel, its symmetrized noise, which is
            # where the temperature enters; the noise scattering parameters
            # carry none
            if wantsreduction || wantscnoise
                thermalnoise!(channelnoise, channels.temperatures, wmodes,
                    Nmodes)
            end
            if wantscnoise && isnothing(presolvednoise)
                calcnoisecovariance!(Cview, Snoiseview, channelnoise,
                    ws.noiseweighted)
            end
            if wantsreduction && isnothing(presolvednoise)
                kinds = isnothing(rowkinds) ? channels.signs :
                    noiserowkinds!(rowkinds, channels.indices,
                        channels.impedances, componenttypes, wmodes, table,
                        channels.signs)
                noisereduction!(noise, Snoiseview, wmodes, channelnoise,
                    kinds)
            end
            wantsreduction && (reduction = noise)
        elseif wantscnoise
            # no noise channels, so the circuit adds nothing
            fill!(Cview, zero(eltype(Cview)))
        end

        # the outputs the noise at the ports enters, a stage of its own so
        # that it compiles once rather than with every specialization of
        # this function
        sweepoutputs!(arrays.QE, arrays.nbar, arrays.Vout, arrays.CM,
            arrays.QEideal, i, Sview, Cview, reduction, portnoise,
            ports.baths, wmodes, Nmodes, rowsum,
            rowcomp, ws.Sweighted)
    end
    return nothing
end

"""
    sweepoutputs!(QE, nbar, Vout, CM, QEideal, i, S, Cnoise, reduction,
        portnoise, portbaths, wmodes, Nmodes, vout, comp, Sweighted)

Write the outputs of the sweep at its `i`-th frequency which the noise at
the ports enters, from the scattering matrix `S`, the noise the circuit
adds `Cnoise` and its [`NoiseReduction`](@ref) `reduction` (zero for a
circuit without noise channels): the quantum efficiency `QE`, the
occupations `nbar`, the output covariance `Vout`, the commutation
relations `CM` and the ideal amplifier's quantum efficiency `QEideal`,
each skipped when its array is empty. The ports' inputs are read from one
list, `portbaths`, the input each port's termination sends in (see
`portbath`): `portnoise` receives the symmetrized noise of every input
mode, at the temperature of its termination and the mode frequencies
`wmodes`, and zero at a port whose termination sends none (`nothing`): no
field enters there, and the noise of a resistor the circuit terminates
the port with is the circuit's own, in `Cnoise` and `reduction`, so `CM`
leaves that port's columns out too; `vout` the symmetrized noise at each
output and `comp` its compensation; and `Sweighted` the scattering matrix
weighted by the input noise.

[`hblinsolve_inner!`](@ref) calls it with the same argument types whatever
the circuit and whichever outputs are stored, so it is compiled once
rather than with every specialization of the sweep.
"""
function sweepoutputs!(QE, nbar, Vout, CM, QEideal, i, S, Cnoise, reduction,
    portnoise, portbaths::Vector{Union{Nothing,Float64}}, wmodes, Nmodes, vout, comp,
    Sweighted)

    # the noise the ports bring in: every input mode in the state its
    # port's termination sends, and none where it sends none
    if !isempty(QE) || !isempty(nbar) || !isempty(Vout)
        for p in eachindex(portbaths), m in 1:Nmodes
            b = portbaths[p]
            portnoise[(p-1)*Nmodes + m] = isnothing(b) ? 0.0 : thermalnoise(wmodes[m], b)
        end
    end
    # the quantum efficiency and the occupation of each output, from the
    # output's symmetrized noise, which `calcqe!` leaves in `vout`
    if !isempty(QE)
        calcqe!(view(QE, :, :, i), S, reduction; inputnoise = portnoise,
            vout = vout, comp = comp)
    elseif !isempty(nbar)
        outputnoise!(vout, comp, S, portnoise, reduction)
    end
    if !isempty(nbar)
        view(nbar, :, i) .= vout .- 1/2
    end
    # the output covariance, S*Diagonal(portnoise)*S' + Cnoise
    if !isempty(Vout)
        V = view(Vout, :, :, i)
        Sweighted .= S .* transpose(portnoise)
        mul!(V, Sweighted, S')
        V .+= Cnoise
    end
    # the commutation relations, over the inputs through which a field
    # enters
    if !isempty(CM)
        calccm!(view(CM, :, i), S, wmodes, reduction; comp = comp,
            inputs = portbaths)
    end
    # the quantum efficiency of an ideal amplifier with the same gain
    if !isempty(QEideal)
        calcqeideal!(view(QEideal, :, :, i), S)
    end
    return nothing
end
