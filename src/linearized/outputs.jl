
"""
    portsourcecurrents(bnm, portindices, nodeindices, Nmodes)

The source current of each port mode in its own column of the source terms
`bnm` of a sweep, whose column `(i-1)*Nmodes+j` is a unit current source at
the port `i` and the mode `j` and at no other port, even one which shares a
node with it: `±1`, the sign by which the orientation of the port branch in
the incidence matrix differs from the node order of the port component (see
[`calcsourcecurrent`](@ref)). These are all the source currents the waves of
a sweep need, and they do not depend on the frequency.

# Examples
```jldoctest
julia> bnm = ComplexF64[1 0; 0 1];  # port 1 from node 2 to ground, port 2 from ground to node 3

julia> JosephsonCircuits.portsourcecurrents(bnm, [1, 2], [2 1; 1 3], 1)
2-element Vector{ComplexF64}:
  1.0 + 0.0im
 -1.0 - 0.0im
```
"""
function portsourcecurrents(bnm, portindices, nodeindices, Nmodes)
    s = zeros(Complex{Float64}, length(portindices)*Nmodes)
    for i in eachindex(portindices), j in 1:Nmodes
        k = (i-1)*Nmodes + j
        s[k] = calcsourcecurrent(nodeindices[1,portindices[i]],
            nodeindices[2,portindices[i]], bnm, Nmodes, j, k)
    end
    return s
end

"""
    calcinputwaves!(inputwave, sourcecurrents, portindices, portimpedances,
        componenttypes, wmodes, table = nothing)

The incident power wave of each port mode `(i-1)*Nmodes+j`, driven by the
source current `sourcecurrents[(i-1)*Nmodes+j]`, as defined in (except in
units of sqrt(photons/second) instead of sqrt(power))
K. Kurokawa, "Power Waves and the Scattering Matrix", IEEE Trans.
Micr. Theory and Tech. 13, 194–202 (1965)
doi: 10.1109/TMTT.1965.1125964

A port is a source current `s` in parallel with its impedance `Z`, so the
current it drives into the circuit is `I = s - V/Z` and the incident wave
`kval*(V + Z*I)/2` is `kval*Z*s/2`, whatever the solution; `kval` is
[`portwavescale`](@ref). A port value which depends on the frequency is
read from `table` as [`calcoutputwaves!`](@ref) reads it, and is held to
the contract of a reference impedance at each mode frequency (see
[`isreferenceimpedance`](@ref)); an `ArgumentError` names the port and
the frequency where it is not.

# Examples
```jldoctest
julia> JosephsonCircuits.calcinputwaves!(zeros(ComplexF64, 1), ComplexF64[1],
           [1], [50.0], [:P], [1.0])
1-element Vector{ComplexF64}:
 3.5355339059327378 + 0.0im
```
"""
function calcinputwaves!(inputwave, sourcecurrents, portindices,
    portimpedances, componenttypes, wmodes, table = nothing)
    Nmodes = length(wmodes)
    for i in eachindex(portindices), j in 1:Nmodes
        r = (i-1)*Nmodes + j
        portimpedance = calcimpedance(portimpedances[i],
            componenttypes[portindices[i]], wmodes[j], table, j)
        # the contract of a reference impedance, at the mode frequency
        # where the waves read a frequency dependent one
        isreferenceimpedance(portimpedance) || throw(ArgumentError(lazy"The port at index $(portindices[i]) has the reference impedance $(portimpedance) at $(abs(wmodes[j])) rad/s, which must be finite with a positive real part."))
        kval = portwavescale(portimpedance, wmodes[j])
        inputwave[r] = 1/2*kval*portimpedance*sourcecurrents[r]
    end
    return inputwave
end

"""
    calcoutputwaves!(outputwave, phin, sourcecurrents, portindices,
        portimpedances, nodeindices, componenttypes, wmodes, table = nothing)

The outgoing power wave of each port mode (the rows) in each solution
column of the node fluxes `phin`, `kval*(V - conj(Z)*I)/2` in the units of
[`calcinputwaves!`](@ref), with the port voltage `V` of
[`calcportvoltage`](@ref) and the port current `I = s - V/Z`.

`sourcecurrents[r,k]` is the source current `s` of the port mode `r` in the
solution column `k`. A sweep drives one port mode per column, so its source
currents are the `Diagonal` of [`portsourcecurrents`](@ref): a port which
shares a node with the driven one carries no source current of its own.
`nothing` means that no port carries a source, which is how the noise ports
are read from the adjoint solutions. A port value which depends on the
frequency, given as its row of a linearized system's table of the values of
its frequency dependent functions, is read from `table` at each mode (see
`providertable`).

# Examples
A port of 50 ohms from node 2 to ground at the mode frequency 1, driven by a
unit source current. Across a short the wave is reflected with the opposite
sign; into an open circuit, `V = Z*s`, it is reflected whole; and the same
voltage with no source is the wave the port carries away.
```jldoctest
julia> phishort = ComplexF64[0;;]; phiopen = ComplexF64[50/im;;];

julia> args = ([1], [50.0], [2; 1;;], [:P], [1.0]);

julia> JosephsonCircuits.calcoutputwaves!(zeros(ComplexF64, 1, 1), phishort,
           ComplexF64[1;;], args...)
1×1 Matrix{ComplexF64}:
 -3.5355339059327378 + 0.0im

julia> JosephsonCircuits.calcoutputwaves!(zeros(ComplexF64, 1, 1), phiopen,
           ComplexF64[1;;], args...)
1×1 Matrix{ComplexF64}:
 3.5355339059327378 + 0.0im

julia> JosephsonCircuits.calcoutputwaves!(zeros(ComplexF64, 1, 1), phiopen,
           nothing, args...)
1×1 Matrix{ComplexF64}:
 7.0710678118654755 + 0.0im
```
"""
function calcoutputwaves!(outputwave, phin, sourcecurrents, portindices,
    portimpedances, nodeindices, componenttypes, wmodes, table = nothing)
    Nmodes = length(wmodes)
    for i in eachindex(portindices), j in 1:Nmodes
        r = (i-1)*Nmodes + j
        key1 = nodeindices[1,portindices[i]]
        key2 = nodeindices[2,portindices[i]]
        # the port impedance and the wave scale depend on the port and the
        # mode, not on the solution column; the impedance is a number of one
        # of two types, whatever the vector of values holds, so that the
        # loop over the columns is compiled for it, and a value written as
        # another number, a BigFloat say, is converted to the solve's
        if isnothing(sourcecurrents)
            scale = noisewavescale(portimpedances[i],
                impedancecode(componenttypes[portindices[i]]), wmodes[j],
                table, j)::ComplexF64
            for k in axes(phin, 2)
                outputwave[r,k] = scale*calcportvoltage(key1, key2, phin,
                    wmodes, Nmodes, j, k)
            end
        else
            z = calcimpedance(portimpedances[i],
                componenttypes[portindices[i]], wmodes[j], table, j)
            portimpedance = z isa Union{Float64,ComplexF64} ? z :
                ComplexF64(z)::ComplexF64
            kval = portwavescale(portimpedance, wmodes[j])
            for k in axes(phin, 2)
                portvoltage = calcportvoltage(key1, key2, phin, wmodes,
                    Nmodes, j, k)
                portcurrent = sourcecurrents[r,k] - portvoltage/portimpedance
                outputwave[r,k] = 1/2*kval*(portvoltage -
                    conj(portimpedance)*portcurrent)
            end
        end
    end
    return outputwave
end

"""
    pumpsourcecurrents(sources, modes, portnumbers)

The source current of each port mode `(i-1)*Nmodes+j` of a pump solve, in
units of the flux quantum: the sum of the currents the `sources` give at the
port `i` and the mode `j`, which the solve drives into the port's first
terminal (see [`calcsources`](@ref)), the node order the waves read the
port in. A port no source drives has none, even one which shares a node
with a driven port.
"""
function pumpsourcecurrents(sources, modes, portnumbers)
    Nmodes = length(modes)
    s = zeros(Complex{Float64}, length(portnumbers)*Nmodes)
    for source in sources
        # the solve has refused a source at a port or a mode it does not have
        i = findfirst(==(source[:port]), portnumbers)
        j = findfirst(==(source[:mode]), modes)
        s[(i-1)*Nmodes+j] += source[:current]/phi0
    end
    return s
end

"""
    adjointnoisesigns!(Snoise::AbstractMatrix, wmodes, Nmodes::Integer)

The sign the adjoint route owes the noise scattering matrix: multiply
`Snoise[c, i]` by the sign of the channel's mode frequency times the sign
of the port's.

`Snoise` is formed by the adjoint identity, from the transposed system
driven at the ports and read at the channels, because that costs one solve
per port rather than one per channel. The output wave read at a channel `c`
is `kval_c * i*w_c * phi_c`, with the signed mode frequency the voltage of
a flux carries, and it is divided by the input wave at the port `i`,
`kval_i * Z_i * I_i / 2`, which carries no frequency. The scattering matrix
the channel's own drive would give is the reverse, `kval_i * i*w_i * phi_i`
over `kval_c * Z_c * I_c / 2`, and by reciprocity of the transposed system
the two flux responses per unit current are the same. With
`kval^2 = 1/(|w| Z)` the ratio of the adjoint quantity to the true one is
`sign(w_c) * sign(w_i)`: the magnitudes agree, and the sign of every entry
between a positive and a negative frequency mode is reversed. This restores
it, so that `Snoise` is the scattering matrix from the channel's incoming
wave to the port's outgoing wave in the same signed frequency convention
as `S`; a resistor's channel is then exactly a port of its impedance in
vacuum, and the cross terms of the added noise covariance between positive
and negative frequency outputs compose with `S` as a Gaussian channel does.
The quantum efficiency and the commutation relations read only magnitudes
and do not see this.
"""
function adjointnoisesigns!(Snoise::AbstractMatrix, wmodes, Nmodes::Integer)
    @inbounds for i in axes(Snoise, 2)
        si = sign(real(wmodes[(i - 1) % Nmodes + 1]))
        for c in axes(Snoise, 1)
            sc = sign(real(wmodes[(c - 1) % Nmodes + 1]))
            Snoise[c, i] *= sc*si
        end
    end
    return Snoise
end

"""
    thermaloccupation(w, temperature)

The occupation `nbar = 1/(exp(hbar*abs(w)/(k*T)) - 1)` of a mode at angular
frequency `w` in thermal equilibrium at the physical `temperature` in
kelvin: its mean number of photons, zero at zero temperature. The noise the
mode carries is `nbar + 1/2`, the vacuum's half photon included.
[`effectivetemperature`](@ref) is the inverse.

The occupation diverges at zero frequency, where it is `Inf` for a
positive temperature. A negative or NaN temperature throws an
`ArgumentError`.

# Examples
```jldoctest
julia> thermaloccupation(2pi*5e9, 0.0)
0.0

julia> round(thermaloccupation(2pi*5e9, 0.05), sigdigits = 4)
0.008304

julia> round(thermaloccupation(2pi*5e9, 1.0), sigdigits = 4)
3.687
```
"""
function thermaloccupation(w, temperature)
    temperature >= 0 || throw(ArgumentError(lazy"the temperature is $(temperature) K; a temperature must be nonnegative."))
    iszero(temperature) && return zero(Float64)
    return 1/expm1(reduced_planck_constant*abs(w)/(boltzmann_constant*temperature))
end

# The symmetrized noise `nbar + 1/2` of a mode at the angular frequency `w`
# in equilibrium at `temperature`, in quanta: the weight of a noise channel
# in the covariances, `1/2` for the vacuum and at zero frequency, where the
# wave normalization vanishes. Formed as `coth/2` so that a cold channel
# weighs exactly one half.
function thermalnoise(w, temperature)
    (iszero(temperature) || iszero(w)) && return 0.5
    return coth(reduced_planck_constant*abs(w)/(2*boltzmann_constant*temperature))/2
end

"""
    effectivetemperature(w, nbar)

The thermal-equivalent temperature in kelvin of the occupation `nbar` at
the angular frequency `w`: the temperature at which a mode at that
frequency in thermal equilibrium has that occupation, the inverse of
[`thermaloccupation`](@ref), `hbar*abs(w)/(k*log(1 + 1/nbar))`, zero for
`nbar = 0`. This is the temperature of the bath a qubit or a resonator at
that frequency sees, and the temperature to give a port's termination for
an incident field of that occupation. It is not a noise temperature (see
[`noisetemperature`](@ref)). An occupation does not make a state thermal:
the output of a pumped circuit has correlations between its modes which
the temperature does not describe. A mode at zero frequency has no
temperature for a positive occupation, which throws an `ArgumentError`.

# Examples
```jldoctest
julia> effectivetemperature(2pi*5e9, 0.0)
0.0

julia> round(effectivetemperature(2pi*5e9, thermaloccupation(2pi*5e9, 0.05)), digits = 12)
0.05
```
"""
function effectivetemperature(w, nbar)
    nbar >= 0 || throw(ArgumentError(lazy"the occupation $(nbar) is negative; a thermal state has none below zero."))
    iszero(nbar) && return zero(Float64)
    iszero(w) && throw(ArgumentError(lazy"a mode at zero frequency has no temperature for the occupation $(nbar), which is zero at zero temperature and infinite at any other."))
    return reduced_planck_constant*abs(w)/(boltzmann_constant*log1p(1/nbar))
end

"""
    noisetemperature(w, N)

The noise temperature in kelvin of the noise `N` in quanta at angular
frequency `w`, `hbar*abs(w)*N/k`: a noise spectral density in units of
temperature, not the temperature of anything. What it includes is what `N`
includes:

- `nbar + 1/2`, the symmetrized noise of a mode, gives the symmetrized
  noise temperature, `hbar*abs(w)/(2k)` for the vacuum;
- `nbar` alone gives the Rayleigh-Jeans temperature, zero for the vacuum;
- `1/(2*QE)`, the noise at an output referred to the input the quantum
  efficiency is taken from, gives the system noise temperature, the
  vacuum at that input included.

[`noisequanta`](@ref) is the inverse.

# Examples
```jldoctest
julia> round(noisetemperature(2pi*5e9, 1/2), digits = 5)
0.11998

julia> round(noisetemperature(2pi*5e9, thermaloccupation(2pi*5e9, 0.05) + 1/2), digits = 5)
0.12197
```
"""
noisetemperature(w, N) = reduced_planck_constant*abs(w)*N/boltzmann_constant

"""
    noisequanta(w, T)

The noise in quanta at angular frequency `w` of the noise temperature `T`
in kelvin, `k*T/(hbar*abs(w))`, the inverse of
[`noisetemperature`](@ref). An amplifier with the input referred noise
temperature `T` adds `noisequanta(w, T)` photons referred to its input,
the `nadd` of its [`NoiseCovariance`](@ref).

# Examples
```jldoctest
julia> round(noisequanta(2pi*5e9, 2.0), digits = 3)
8.335
```
"""
noisequanta(w, T) = boltzmann_constant*T/(reduced_planck_constant*abs(w))

"""
    calcnoisecovariance!(Cnoise, Snoise, channelnoise,
        work = similar(Snoise))

The added noise covariance at the output ports,

    Cnoise[i,i'] = sum_c channelnoise[c] Snoise[c,i] conj(Snoise[c,i'])

which is the `Y` of the Gaussian channel whose `X` is the scattering matrix:
the map takes an input covariance to `X sigma X' + Y`. `Snoise` describes the
transformation and `channelnoise` the state of each channel, its symmetrized
noise `nbar + 1/2` in quanta, so this is where the two meet and where a
temperature shows up.

Formed as one matrix product, `transpose(Snoise)*work` with `work` the
noise scaled conjugate of `Snoise`, as the device sweep forms it; `work` is
scratch of the size of `Snoise`, which a sweep holds in its workspace.
"""
function calcnoisecovariance!(Cnoise::AbstractMatrix, Snoise::AbstractMatrix,
    channelnoise::AbstractVector, work::AbstractMatrix = similar(Snoise))
    np = size(Snoise, 2)
    if size(Cnoise) != (np, np)
        throw(DimensionMismatch(lazy"`Cnoise` has size $(size(Cnoise)) but the $(np) output port modes need ($(np), $(np))."))
    end
    if size(work) != size(Snoise)
        throw(DimensionMismatch(lazy"`work` has size $(size(work)) but `Snoise` has size $(size(Snoise))."))
    end
    work .= channelnoise .* conj.(Snoise)
    return mul!(Cnoise, transpose(Snoise), work)
end

"""
    thermalnoise!(channelnoise, temperatures::AbstractVector, wmodes, Nmodes)

Fill `channelnoise` with the symmetrized noise `nbar + 1/2` of each row of
the noise scattering matrix, whose rows run over the noise channels with
the modes innermost, or of each port mode's input, whose rows run over the
ports the same way.

This is the state of each channel. It weighs a channel's contribution where
the noise is asked for, by [`calcqe!`](@ref) and by the noise covariance,
and never enters `Snoise` itself, which is a scattering matrix and does not
depend on temperature. The commutation relations, which are a statement
about the transformation rather than about the state of anything, therefore
do not see it at all.

`temperatures` is one temperature per noise channel, in the order
[`noisechannelnames`](@ref) gives them, or one per port for the port
modes; every temperature being zero gives the vacuum, `1/2` everywhere.
"""
function thermalnoise!(channelnoise::AbstractVector,
    temperatures::AbstractVector, wmodes, Nmodes::Integer)
    if length(channelnoise) != length(temperatures)*Nmodes
        throw(DimensionMismatch(lazy"`channelnoise` has length $(length(channelnoise)) but $(length(temperatures)) channels of $(Nmodes) modes need $(length(temperatures)*Nmodes)."))
    end
    @inbounds for c in eachindex(temperatures)
        for m in 1:Nmodes
            channelnoise[(c-1)*Nmodes + m] =
                thermalnoise(wmodes[m], temperatures[c])
        end
    end
    return channelnoise
end

"""
    portwavescale(portimpedance, w)

The scale factor of the Kurokawa power waves at a port with impedance
`portimpedance` and (signed) mode frequency `w`, in units of
sqrt(photons/second) rather than sqrt(power):
`1/sqrt(real(Z))/sqrt(abs(w))`, and zero at zero frequency, where the wave
normalization is singular. This is the single definition used by the
waves ([`calcinputwaves!`](@ref), [`calcoutputwaves!`](@ref)) and by the
sensitivity scaling ([`calcsensitivityscaling!`](@ref)), so the two cannot
drift apart.

The zero is a convention and not an approximation, and it is what keeps the
direct current out of the waves. The voltage those functions reconstruct is
`im*w*phi`, which is zero at zero frequency whatever the average voltage
is; a circuit with an explicit direct current block has a physical zero
frequency voltage which that reconstruction cannot see. Returning it through
this scale would mix a voltage the extractor does not know about into a
normalization which does not exist there. The direct current operating point
is reported as a voltage instead.
"""
@inline function portwavescale(portimpedance, w)
    kval = 1/sqrt(Complex(real(portimpedance)))
    if w == 0
        return zero(kval)
    end
    return kval/sqrt(abs(w))
end

"""
    noisewavescale(portimpedance, w)

The outgoing wave per unit voltage of a port which carries no source, a
noise channel, whose current is the one the voltage drives through its own
impedance: `kval*(V + conj(Z)*V/Z)/2 = kval*real(Z)/Z*V` with `kval` the
[`portwavescale`](@ref), written as `sqrt(real(Z))/(Z*sqrt(abs(w)))` so
that an element with no loss at `w`, whose channel carries nothing there,
gives zero rather than an infinite scale times a zero voltage term. `w` is
nonzero: the sweep, which reads the noise channels, refuses a mode at zero
frequency.
"""
@inline function noisewavescale(portimpedance, w)
    return sqrt(Complex(real(portimpedance)))/(portimpedance*sqrt(abs(w)))
end

"""
    noisewavescale(portimpedance, w, open::Bool)

The [`noisewavescale`](@ref) of a noise channel, and zero when the channel's
branch is open at `w` (see [`openbranch`](@ref)). An open branch has zero
admittance, so its bath injects no current and the scale tends to zero
while the voltage across the branch stays finite; its impedance there is
infinite or, for a zero capacitance, undefined, and the formula of the
scale would give `NaN`. A value which depends on the frequency can be open
at some modes of a sweep and a channel at others.
"""
@inline function noisewavescale(portimpedance, w, open::Bool)
    scale = noisewavescale(portimpedance, w)
    return open ? zero(scale) : scale
end

# the scale of the channel of value `c` and impedance code `code` at the
# mode `m` of frequency `w`, the value read as `calcimpedance` reads it,
# and its impedance a number of the solve's type
function noisewavescale(c, code::Integer, w, table, m)
    value = componentvalue(c, w, table, m)
    z = impedance(value, code, w)
    portimpedance = z isa Union{Float64,ComplexF64} ? z :
        ComplexF64(z)::ComplexF64
    return noisewavescale(portimpedance, w, openbranch(value, code))
end

"""
    openbranch(c, code::Integer)

Whether a component of value `c` and [`impedance`](@ref) code `code` is an
open circuit, of zero admittance: an infinite resistance or inductance, or
a zero capacitance.
"""
@inline openbranch(c, code::Integer) =
    code == IMPEDANCE_C ? iszero(c) : isinf(c)

"""
    calcscatteringmatrix!(S, inputwave::AbstractVector, outputwave::AbstractMatrix)

The scattering matrix of a sweep, whose solution column `k` is driven at the
port mode `k` alone, so that `outputwave = S * Diagonal(inputwave)`: each
column of `outputwave` divided by its input wave.

# Examples
```jldoctest
julia> inputwave = [1.0, 2.0]; outputwave = [im/sqrt(2) sqrt(2); 1/sqrt(2) im*sqrt(2)];

julia> S = zeros(ComplexF64, 2, 2); JosephsonCircuits.calcscatteringmatrix!(S, inputwave, outputwave); S
2×2 Matrix{ComplexF64}:
      0.0+0.707107im  0.707107+0.0im
 0.707107+0.0im            0.0+0.707107im
```
"""
function calcscatteringmatrix!(S, inputwave::AbstractVector,
    outputwave::AbstractMatrix)
    if size(S) != size(outputwave) || size(outputwave, 2) != length(inputwave)
        throw(DimensionMismatch(lazy"The scattering matrix of size $(size(S)) does not match the output waves of size $(size(outputwave)) and the $(length(inputwave)) input waves."))
    end
    @inbounds for k in axes(outputwave, 2)
        scale = inv(inputwave[k])
        for r in axes(outputwave, 1)
            S[r, k] = outputwave[r, k]*scale
        end
    end
    return nothing
end

"""
    calcscatteringmatrix!(S, inputwave::Vector, outputwave::Vector)

The scattering matrix is defined as `outputwave = S * inputwave`.

# Examples
```jldoctest
julia> inputwave=[1.0,0.0];outputwave=[im/sqrt(2), 1/sqrt(2)];S = zeros(Complex{Float64},2,2);JosephsonCircuits.calcscatteringmatrix!(S,inputwave,outputwave);S
2×2 Matrix{ComplexF64}:
      0.0+0.707107im  0.0+0.0im
 0.707107+0.0im       0.0+0.0im
```
"""
function calcscatteringmatrix!(S, inputwave::Vector, outputwave::Vector)
    if size(S,1) != length(outputwave)
        throw(DimensionMismatch(lazy"First dimension of scattering matrix not consistent with first dimensions of outputwave."))
    end
    if size(S,2) != length(inputwave)
        throw(DimensionMismatch(lazy"Second dimension of scattering matrix not consistent with first dimension of input wave."))
    end

    fill!(S,0)
    for j in eachindex(inputwave)
        if !iszero(inputwave[j])
            for i in eachindex(outputwave)
                S[i,j] = outputwave[i]/inputwave[j]
            end
        end
    end
    return nothing
end

"""
    calcportvoltage(key1, key2, phin, wmodes, Nmodes, j, k)

The port voltage of mode `j` for the drive column `k` of the node flux
solution `phin`, at the port between the node indices `key1` and `key2`
(with `1` meaning ground): the node flux difference times `im*wmodes[j]`,
with the sign of the canonical orientation of the port branch when one
node is ground.
"""
function calcportvoltage(key1, key2, phin, wmodes, Nmodes, j, k)

    # calculate the branch fluxes at the ports from the node flux array phin
    if key1 == 1
        portvoltage = -phin[(key2-2)*Nmodes+j,k]
    elseif key2 == 1
        portvoltage =  phin[(key1-2)*Nmodes+j,k]
    else
        portvoltage =  phin[(key1-2)*Nmodes+j,k] 
        portvoltage -= phin[(key2-2)*Nmodes+j,k]
    end

    # scale the branch flux by frequency to get voltage
    portvoltage *= im*wmodes[j]

    return portvoltage
end

"""
    calcsourcecurrent(key1, key2, bnm, Nmodes, j, k)

The source current of mode `j` for the drive column `k` of the source
terms `bnm`, at the port between the node indices `key1` and `key2` (with
`1` meaning ground): the difference of the two nodes' currents, halved,
or the one node's current with the sign of the canonical orientation of
the port branch when the other is ground.
"""
function calcsourcecurrent(key1, key2, bnm, Nmodes, j, k)

    if key1 == 1
        sourcecurrent = -bnm[(key2-2)*Nmodes+j,k]
    elseif key2 == 1
        sourcecurrent =  bnm[(key1-2)*Nmodes+j,k]
    else
        sourcecurrent =  bnm[(key1-2)*Nmodes+j,k] 
        sourcecurrent -= bnm[(key2-2)*Nmodes+j,k]
        sourcecurrent /= 2
    end
    return sourcecurrent
end

# The component types `impedance` knows, as integers. A kernel cannot carry a
# `Symbol`, so the shared impedance is written against these and
# `impedancecode` maps a component type to one at the boundary. The three are
# declared separately because a docstring on a destructuring assignment is an
# error from Julia 1.13.
"""
    IMPEDANCE_R

The integer code [`impedance`](@ref) uses for a resistor; see [`impedancecode`](@ref).
"""
const IMPEDANCE_R = Int32(1)

"""
    IMPEDANCE_C

The integer code [`impedance`](@ref) uses for a capacitor; see [`impedancecode`](@ref).
"""
const IMPEDANCE_C = Int32(2)

"""
    IMPEDANCE_L

The integer code [`impedance`](@ref) uses for an inductor; see [`impedancecode`](@ref).
"""
const IMPEDANCE_L = Int32(3)

"""
    impedancecode(type)

The [`impedance`](@ref) code of a component type, or an error for a type which
has no impedance.
"""
function impedancecode(type)
    # a port's reference impedance is a constant impedance, so it takes the
    # resistance code; the ports are the one entry in the component table
    # whose impedance is its reference impedance rather than its value
    (type === :R || type === :P) && return IMPEDANCE_R
    type === :C && return IMPEDANCE_C
    type === :L && return IMPEDANCE_L
    error(lazy"Unknown component type")
end

"""
    impedance(c, code::Integer, w)

The impedance of a component of value `c` and type `code` at frequency `w`,
conjugating the stored value at a negative frequency.

The numeric implementation, called by [`calcimpedance`](@ref) on the host
and directly from the kernels which compute power waves on a backend.
"""
@inline function impedance(c, code::Integer, w)
    cc = real(w) >= 0 ? c : conj(c)
    code == IMPEDANCE_R && return cc + 0.0im
    code == IMPEDANCE_C && return 1/(im*w*cc)
    return im*w*cc
end

"""
    calcimpedance(c, type, w)

The impedance at the mode frequency `w` of a component of value `c` and
type `type`: `:R`, `:C`, `:L`, or `:P` for a port, whose impedance is its
reference impedance. The value is resolved at `w` by
[`substitutefreq`](@ref) and [`impedance`](@ref) conjugates it at a
negative frequency.

# Examples
```jldoctest
julia> JosephsonCircuits.calcimpedance(30.0,:C,1.0)
0.0 - 0.03333333333333333im

julia> JosephsonCircuits.calcimpedance(30.0,:L,1.0)
0.0 + 30.0im

julia> JosephsonCircuits.calcimpedance(30.0,:R,1.0)
30.0 + 0.0im

julia> JosephsonCircuits.calcimpedance(30.0,:C,-1.0)
-0.0 + 0.03333333333333333im

julia> JosephsonCircuits.calcimpedance(30.0,:L,-1.0)
-0.0 - 30.0im

julia> JosephsonCircuits.calcimpedance(30.0,:R,-1.0)
30.0 + 0.0im

julia> JosephsonCircuits.calcimpedance(JosephsonCircuits.FrequencyDependent(w->30*w),:L,2.0)
0.0 + 120.0im

julia> JosephsonCircuits.calcimpedance(JosephsonCircuits.FrequencyDependent(w->30*w),:L,-2.0)
-0.0 - 120.0im

julia> JosephsonCircuits.calcimpedance(JosephsonCircuits.FrequencyDependent(w->30*w),:R,-2.0)
60.0 + 0.0im
```
"""
calcimpedance(c, type, w) = impedance(substitutefreq(c, w), impedancecode(type), w)
calcimpedance(c, type, w, table, m) =
    impedance(componentvalue(c, w, table, m), impedancecode(type), w)

# the value of a component at the mode `m` of frequency `w`: a frequency
# dependent value as its row of the table of their values at the modes,
# read from the column `m` (see `providertable`)
componentvalue(c, w, table, m) = substitutefreq(c, w)
componentvalue(c::TableRow, w, table::Matrix{ComplexF64}, m) = table[c.k, m]

"""
    NoiseReduction

The noise scattering matrix reduced to what the quantum efficiency and the
commutation relations read of it: two numbers per output port mode.

Both consume `Snoise`, a row per noise channel mode `c` and a column per
output port mode `i`, only through a sum over the noise index. The quantum
efficiency reads `sum_c channelnoise[c]*abs2(Snoise[c,i])`, the symmetrized
noise the channels put at output `i`, each weighted by its own
`nbar + 1/2`; the commutation relations read
`sum_c sign(w_c)*abs2(Snoise[c,i])`, the same power weighted by the sign of
the channel's mode frequency and without the state of the channel, which is
why the commutation relations do not depend on temperature. A channel of
the conjugate kind, that of a lumped component at a mode where it is
active or one of a block which states its noise (see
[`noiserowkinds!`](@ref)), enters the second sum with its sign reversed.
The first is also the diagonal of the noise covariance matrix of
[`calcnoisecovariance!`](@ref).

On a circuit whose loss is spread along the line that is a reduction of
thousands of rows to one number per port mode, so when the noise scattering
parameters are not themselves an output there is no reason to bring the
matrix to the host at all: [`devicenoise`](@ref) returns the reduction, and
the host loop forms it from its matrix with [`noisereduction!`](@ref).
Passed to [`calcqe!`](@ref) and [`calccm!`](@ref).

# Fields
- `symmetrized`: `sum_c channelnoise[c]*abs2(Snoise[c, i])` per output
    mode `i`.
- `signed`: `sum_c sign(w_c)*abs2(Snoise[c, i])`, with no channel state.
"""
struct NoiseReduction{V}
    symmetrized::V
    signed::V
end

"""
    noisereduction!(noise::NoiseReduction, Snoise, w, channelnoise,
        channelsigns = nothing)

Reduce the noise scattering matrix `Snoise`, a row per noise channel mode
and a column per output port mode, to the two sums the quantum efficiency
and the commutation relations read, into `noise`; see
[`NoiseReduction`](@ref). `w` holds the mode frequencies, the mode of row
`c` being `(c-1) % length(w) + 1`, `channelnoise` the symmetrized noise
`nbar + 1/2` of each row, and `channelsigns` the sign kind of each
channel, the channel of row `c` being `(c-1) ÷ length(w) + 1`, or of each
row ([`noiserowkinds!`](@ref)), in the second sum, one everywhere when
`nothing`: `1` and `-1` multiply the sign of the row's mode frequency, `2`
and `-2` are the fixed signs `1` and `-1` (see
[`noisechannelsigns`](@ref)). Each sum is compensated
(Kahan-Babuska-Neumaier).

# Examples
```jldoctest
julia> Snoise = [1 2; 3 4; 5 6; 7 8]; vacuum = fill(0.5, 4);

julia> n = JosephsonCircuits.noisereduction!(JosephsonCircuits.NoiseReduction(zeros(2), zeros(2)), Snoise, [1, -1], vacuum); (n.symmetrized, n.signed)
([42.0, 60.0], [-32.0, -40.0])

julia> n = JosephsonCircuits.noisereduction!(JosephsonCircuits.NoiseReduction(zeros(2), zeros(2)), Snoise, [1, -1], vacuum, [1.0, -1.0]); (n.symmetrized, n.signed)
([42.0, 60.0], [16.0, 16.0])
```
"""
function noisereduction!(noise::NoiseReduction, Snoise::AbstractMatrix, w,
    channelnoise::AbstractVector, channelsigns = nothing)
    m = length(w)
    np = size(Snoise, 2)
    if mod(size(Snoise, 1), m) != 0
        throw(DimensionMismatch(lazy"Dimensions of noise scattering matrix must be integer multiples of the number of frequencies."))
    end
    if length(noise.symmetrized) != np || length(noise.signed) != np
        throw(DimensionMismatch(lazy"The noise reduction has $(length(noise.symmetrized)) entries but the noise scattering matrix has $(np) output port modes."))
    end
    if length(channelnoise) != size(Snoise, 1)
        throw(DimensionMismatch(lazy"The channel noise has $(length(channelnoise)) entries but the noise scattering matrix has $(size(Snoise, 1)) noise channel modes."))
    end
    # a kind per row, or per channel
    perrow = !isnothing(channelsigns) && length(channelsigns) == size(Snoise, 1)
    if !isnothing(channelsigns) && !perrow &&
            length(channelsigns)*m != size(Snoise, 1)
        throw(DimensionMismatch(lazy"The channel signs have $(length(channelsigns)) entries but the noise scattering matrix has $(size(Snoise, 1) ÷ m) noise channels."))
    end
    R = eltype(noise.symmetrized)
    # the sum over the noise index runs down each column, in memory order,
    # so each output mode's two sums are scalars compensated on their own
    @inbounds for i in 1:np
        d = zero(R); dc = zero(R); s = zero(R); sc = zero(R)
        for c in axes(Snoise, 1)
            a = abs2(Snoise[c, i])
            f = R(channelnoise[c]*a)
            t = d + f
            dc += ifelse(abs(d) >= abs(f), (d - t) + f, (f - t) + d)
            d = t
            # the row's sign: that of its mode frequency for a channel of
            # either mode signed kind, and fixed for a channel of a pumped
            # block, whose kinds are 2 and -2 (see `noisechannelsigns`)
            cs = isnothing(channelsigns) ? one(R) :
                R(channelsigns[perrow ? c : (c-1) ÷ m + 1])
            g = abs(cs) == 2 ? R(cs/2*a) : R(sign(real(w[(c-1) % m + 1]))*cs*a)
            t = s + g
            sc += ifelse(abs(s) >= abs(g), (s - t) + g, (g - t) + s)
            s = t
        end
        noise.symmetrized[i] = d + dc
        noise.signed[i] = s + sc
    end
    return noise
end

"""
    noiserowkinds!(kinds, indices, impedances, componenttypes, wmodes,
        table, channelsigns)

The sign kind of each row of the noise scattering matrix in the
commutation relations, into `kinds`, for [`noisereduction!`](@ref): the
row of a lumped channel at the mode frequency `wmodes[j]` is of the
conjugate kind, `-1`, where the real part of the channel's impedance there
is negative, an active element, whose channel emits the conjugate of a
mode, and of the first kind, `1`, otherwise; the rows of the channels of
the scattering blocks, which follow, take the kind `channelsigns` gives
their channel, one when it is `nothing` (see [`noisechannelsigns`](@ref)).
The lumped channels are the components `indices`, of the values
`impedances`, read as [`calcoutputwaves!`](@ref) reads them, a value which
depends on the frequency from `table`.
"""
function noiserowkinds!(kinds::AbstractVector, indices, impedances,
        componenttypes, wmodes, table, channelsigns)
    m = length(wmodes)
    nl = length(indices)
    for i in 1:nl, j in 1:m
        z = calcimpedance(impedances[i], componenttypes[indices[i]],
            wmodes[j], table, j)
        kinds[(i-1)*m + j] = real(z) < 0 ? -1.0 : 1.0
    end
    for r in nl*m+1:length(kinds)
        kinds[r] = isnothing(channelsigns) ? 1.0 :
            Float64(channelsigns[(r-1) ÷ m + 1])
    end
    return kinds
end

# whether a lumped channel can be active at some mode: one whose value
# depends on the frequency, or a number whose impedance has a negative
# real part, which it keeps at every mode frequency of either sign, the
# impedance at a negative frequency being that of the conjugate value
mayactive(indices, impedances, componenttypes) = any(eachindex(indices)) do i
    z = impedances[i]
    !(z isa Number) ||
        real(calcimpedance(z, componenttypes[indices[i]], 1.0)) < 0
end

"""
    weightedrowpower!(out, comp, A::AbstractMatrix, w, inputs = nothing)

Overwrite `out[i]` with `sum_j weight_j*abs2(A[i,j])`, the weight of
column `j` being the sign of the mode frequency `w[(j-1) % length(w) + 1]`
of the column, which is the sum of the commutation relations
([`calccm!`](@ref)). With `inputs`, one entry per block of `length(w)`
columns, the blocks whose entry is `nothing` are left out. The rows are accumulated column by column for cache
efficiency, with a Kahan-Babuska-Neumaier compensated sum whose
corrections live in `comp`, one per row: the row of a high gain amplifier
is a cancellation between large signal and idler terms.
"""
function weightedrowpower!(out::AbstractVector, comp::AbstractVector,
    A::AbstractMatrix, w, inputs = nothing)
    if length(out) != size(A, 1) || length(comp) != size(A, 1)
        throw(DimensionMismatch(lazy"The row sums and their compensation need one entry per row of the matrix, $(size(A, 1))."))
    end
    m = length(w)
    R = eltype(out)
    fill!(out, zero(R))
    fill!(comp, zero(R))
    @inbounds for j in axes(A, 2)
        isnothing(inputs) || !isnothing(inputs[(j-1) ÷ m + 1]) || continue
        f = R(sign(real(w[(j-1) % m + 1])))
        for i in axes(A, 1)
            v = f*abs2(A[i, j])
            t = out[i] + v
            comp[i] += ifelse(abs(out[i]) >= abs(v), (out[i] - t) + v,
                (v - t) + out[i])
            out[i] = t
        end
    end
    @inbounds for i in eachindex(out)
        out[i] += comp[i]
    end
    return out
end

"""
    calccm!(cm, S, w, noise::NoiseReduction; comp = similar(cm),
        inputs = nothing)

Overwrite `cm` with the bosonic commutation relations of a scattering
matrix `S` in the field ladder operator basis: the sum of `abs2` along
each row, each column weighted by the sign of its mode frequency
`w[(j-1) % length(w) + 1]`, plus the signed noise power `noise.signed` of
the [`NoiseReduction`](@ref) `noise` of the noise scattering matrix of the
dissipative elements at each output. Represents energy conservation. The
sum is compensated, and `comp` is its scratch, one entry per row.
`inputs`, one entry per port, the block of `length(w)` columns of its
modes, leaves out the ports whose entry is `nothing`: those whose
termination sends no field in (see `portbath`).

# Examples
```jldoctest
julia> nonoise = JosephsonCircuits.NoiseReduction(zeros(2), zeros(2));

julia> JosephsonCircuits.calccm!(zeros(2), Complex{Float64}[3/5 4/5;4/5 3/5], [1], nonoise)
2-element Vector{Float64}:
 1.0
 1.0

julia> JosephsonCircuits.calccm!(zeros(2), [1 1e-100 2e-100 1;1 0 0 1], [1, -1], nonoise)
2-element Vector{Float64}:
 3.0e-200
 0.0

julia> JosephsonCircuits.calccm!(zeros(2), [3/5 4/5;4/5 3/5], [-1, 1], nonoise)
2-element Vector{Float64}:
  0.28000000000000014
 -0.28000000000000014

julia> w = [1, -1]; n = JosephsonCircuits.noisereduction!(JosephsonCircuits.NoiseReduction(zeros(2), zeros(2)), [1 2; 3 4; 5 6; 7 8], w, fill(0.5, 4));

julia> JosephsonCircuits.calccm!(zeros(2), [1 2;3 4], w, n)
2-element Vector{Float64}:
 -35.0
 -47.0
```
"""
function calccm!(cm::AbstractVector, S::AbstractMatrix, w,
    noise::NoiseReduction; comp = similar(cm), inputs = nothing)

    m = length(w)

    for d in size(S)
        if mod(d, m) != 0
            throw(DimensionMismatch(lazy"Dimensions of scattering matrix must be integer multiples of the number of frequencies."))
        end
    end

    if size(S,1) != length(cm)
        throw(DimensionMismatch(lazy"First dimension of scattering matrix must equal the length of cm."))
    end

    if length(noise.signed) != length(cm)
        throw(DimensionMismatch(lazy"First dimension of the scattering parameter matrix must equal the length of the noise reduction."))
    end

    weightedrowpower!(cm, comp, S, w, inputs)

    @inbounds for i in eachindex(cm)
        cm[i] += noise.signed[i]
    end

    return cm
end

"""
    outputnoise!(vout, comp, S, inputnoise, noise::NoiseReduction)

The symmetrized noise at each output `i` of the scattering matrix `S`, the
diagonal of the output covariance `S*Diagonal(inputnoise)*S' + Cnoise`:
`sum_j inputnoise[j]*abs2(S[i,j])`, each input carrying its own
`nbar + 1/2`, the vacuum's `1/2` or more, plus what the noise channels of
the [`NoiseReduction`](@ref) `noise` put there. The sum is compensated
(Kahan-Babuska-Neumaier), its corrections in `comp`, one entry per row.
The occupation of output `i` is `vout[i] - 1/2` and the quantum
efficiency `abs2(S[i,j])/(2*vout[i])`.

# Examples
```jldoctest
julia> JosephsonCircuits.outputnoise!(zeros(2), zeros(2), [3/5 4/5; 4/5 3/5],
           [0.5, 0.5], JosephsonCircuits.NoiseReduction(zeros(2), zeros(2)))
2-element Vector{Float64}:
 0.5
 0.5
```
"""
function outputnoise!(vout::AbstractVector, comp::AbstractVector,
    S::AbstractMatrix, inputnoise::AbstractVector, noise::NoiseReduction)
    if length(vout) != size(S, 1) || length(comp) != size(S, 1)
        throw(DimensionMismatch(lazy"The output noise and its compensation need one entry per row of the scattering matrix, $(size(S, 1))."))
    end
    if length(inputnoise) != size(S, 2)
        throw(DimensionMismatch(lazy"The input noise has $(length(inputnoise)) entries but the scattering matrix has $(size(S, 2)) input modes."))
    end
    if length(noise.symmetrized) != size(S, 1)
        throw(DimensionMismatch(lazy"First dimension of the scattering parameter matrix must equal the length of the noise reduction."))
    end
    R = eltype(vout)
    fill!(vout, zero(R))
    fill!(comp, zero(R))
    @inbounds for j in axes(S, 2)
        d = R(inputnoise[j])
        for i in axes(S, 1)
            v = d*abs2(S[i, j])
            t = vout[i] + v
            comp[i] += ifelse(abs(vout[i]) >= abs(v), (vout[i] - t) + v,
                (v - t) + vout[i])
            vout[i] = t
        end
    end
    @inbounds for i in eachindex(vout)
        vout[i] += comp[i]
        vout[i] += noise.symmetrized[i]
    end
    return vout
end

"""
    calcqe!(qe, S, noise::NoiseReduction; inputnoise,
        vout = similar(qe, size(S, 1)), comp = similar(vout))

Overwrite `qe` with the quantum efficiency matrix of a scattering matrix
`S` in the field ladder operator basis: `abs2(S[i,j])` over twice the
symmetrized noise at output `i` (see [`outputnoise!`](@ref)), which every
input brings in its own state, `inputnoise[j]`, its `nbar + 1/2`, and the
noise channels of the [`NoiseReduction`](@ref) `noise` add. The input `j`
counts in its own state too, so a warm source lowers the efficiency of a
measurement of its signal even through a lossless circuit. `vout` and
`comp` are the scratch of that noise and its compensated sum, one entry per
row; `vout` holds the noise on return.

# Examples
```jldoctest
julia> nonoise = JosephsonCircuits.NoiseReduction(zeros(2), zeros(2)); vacuum = [0.5, 0.5];

julia> JosephsonCircuits.calcqe!(zeros(2, 2), [3/5 4/5;4/5 3/5], nonoise; inputnoise = vacuum)
2×2 Matrix{Float64}:
 0.36  0.64
 0.64  0.36

julia> JosephsonCircuits.calcqe!(zeros(2, 2), Complex{Float64}[3/5 4/5;4/5 3/5], nonoise; inputnoise = vacuum)
2×2 Matrix{Float64}:
 0.36  0.64
 0.64  0.36

julia> n = JosephsonCircuits.noisereduction!(JosephsonCircuits.NoiseReduction(zeros(2), zeros(2)), [1 4;2 5;3 6], [1], fill(0.5, 3));

julia> JosephsonCircuits.calcqe!(zeros(2, 2), [1 2;3 4], n; inputnoise = vacuum)
2×2 Matrix{Float64}:
 0.0526316  0.210526
 0.0882353  0.156863

julia> JosephsonCircuits.calcqe!(zeros(2, 2), [1.0 0.0; 0.0 1.0], nonoise; inputnoise = [1.5, 0.5])
2×2 Matrix{Float64}:
 0.333333  0.0
 0.0       1.0
```
"""
function calcqe!(qe::AbstractMatrix, S::AbstractMatrix, noise::NoiseReduction;
    inputnoise::AbstractVector, vout = similar(qe, size(S, 1)),
    comp = similar(vout))

    if size(qe) != size(S)
        throw(DimensionMismatch(lazy"Dimensions of quantum efficiency and scattering parameter matrices must be equal."))
    end

    outputnoise!(vout, comp, S, inputnoise, noise)

    @inbounds for j in axes(S, 2)
        for i in axes(S, 1)
            qe[i, j] = abs2(S[i, j]) / (2*vout[i])
        end
    end

    return qe
end


"""
    calcqeideal(S::AbstractArray)

Calculate the ideal (best possible) quantum efficiency for each element of a
scattering matrix. See also [`calcqeideal!`](@ref).

# Examples
```jldoctest
julia> JosephsonCircuits.calcqeideal([3/5 4/5;4/5 3/5])
2×2 Matrix{Float64}:
 1.0  1.0
 1.0  1.0

julia> JosephsonCircuits.calcqeideal(Complex{Float64}[3/5 4/5;4/5 3/5])
2×2 Matrix{Float64}:
 1.0  1.0
 1.0  1.0
```
"""
function calcqeideal(S::AbstractArray{T}) where {T}
    qeideal = zeros(T,size(S))
    return calcqeideal!(qeideal,S)
end

function calcqeideal(S::AbstractArray{Complex{T}}) where {T}
    # quantum efficiency is real so if the type of complex, use this
    # parametric method to define a real matrix.
    qeideal = zeros(T,size(S))
    return calcqeideal!(qeideal,S)
end


"""
    calcqeideal!(qeideal,S)

See [`calcqeideal`](@ref).

"""
function calcqeideal!(qeideal,S)
    if size(qeideal) != size(S)
        throw(DimensionMismatch(lazy"Sizes of QE and S matrices must be equal."))
    end
    for i in eachindex(S)
        abs2S = abs2(S[i])
        qeideal[i] = ifelse(abs2S <= 1,one(eltype(qeideal)),1 /(2 - 1 /abs2S))
    end
    return qeideal
end

"""
    calcCnoise(S::AbstractMatrix{T}) where {T}

Return the symmetrized noise covariance a passive linear network with the
scattering parameter matrix `S` emits in its vacuum, `(I - S S')/2` by
Bosma's theorem, in quanta: the half photon of the vacuum times the
commutator `I - S S'`. The network can be lossy and non-reciprocal; in
equilibrium at a temperature where a mode's occupation is `nbar` it emits
`(nbar + 1/2)(I - S S')`.

# Examples
```jldoctest
julia> JosephsonCircuits.calcCnoise(JosephsonCircuits.S_splitter!(zeros(Complex{Float64},2,2)))
2×2 Matrix{ComplexF64}:
 0.0+0.0im  0.0+0.0im
 0.0+0.0im  0.0+0.0im

julia> S = rand(Complex{Float64},3,3);isapprox(JosephsonCircuits.calcCnoise(S),([1.0 0 0;0 1 0;0 0 1].-S*S')./2)
true
```
"""
function calcCnoise(S::AbstractMatrix{T}) where {T}
    Cnoise = zeros(typeof(one(T)/2),size(S))
    return calcCnoise!(Cnoise,S)
end

# the type in which the entries of the covariance of element type `C` are
# accumulated from scattering parameters of element type `S`: one which
# holds both, so that a product of small integers does not overflow and a
# complex operand is not converted to a real covariance, where both are
# concrete number types, and otherwise `C`
noiseaccumulation(::Type{C}, ::Type{S}) where {C,S} =
    isconcretetype(C) && C <: Number && isconcretetype(S) && S <: Number ?
    promote_type(C, S) : C

# an entry of the scattering parameters in the accumulation type `T`, where
# that is a concrete number type
noiseoperand(::Type{T}, x) where {T} =
    isconcretetype(T) && T <: Number ? convert(T, x) : x

"""
    calcCnoise!(Cnoise, S)

Calculate the symmetrized noise covariance `(I - S S')/2` a passive network
emits in its vacuum, for a scattering matrix in the field ladder operator
basis. Overwrites `Cnoise` with output. The entries are computed in a
type which holds those of `S` and of `Cnoise`, and stored in `Cnoise`: a
real `Cnoise` takes complex scattering parameters whose covariance is
real.
"""
function calcCnoise!(Cnoise::AbstractMatrix, S)

    if size(Cnoise) != size(S)
        throw(DimensionMismatch(lazy"The dimensions of the noise wave covariance and scattering parameter matrices must be equal."))
    end

    if size(S,1) != size(S,2)
        throw(DimensionMismatch(lazy"The scattering parameter and noise wave covariance matrices must be square."))
    end

    # compute C = (I - S*S')/2 from Bosma's theorem, each entry accumulated
    # in a type holding the scattering parameters and the covariance, and
    # stored in the covariance
    T = noiseaccumulation(eltype(Cnoise), eltype(S))
    @inbounds for j in 1:size(S,2)
        for i in 1:size(S,1)
            c = zero(T)
            for k in 1:size(S,2)
                a, b = noiseoperand(T, S[i,k]), noiseoperand(T, S[j,k])
                # use abs2 as a cludge to make sure QE is identical for
                # symbolic math with real variables.
                c -= ifelse(i==j,abs2(a),a*conj(b))
            end
            if i == j
                c += one(T)
            end
            Cnoise[i,j] = c / 2
        end
    end

    return Cnoise
end
