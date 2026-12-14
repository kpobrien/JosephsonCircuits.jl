using JosephsonCircuits
using LinearAlgebra
using SparseArrays
using Test

# CPU() through the package, as the other device path tests do, so the test
# environment needs no KernelAbstractions dependency of its own
const CPU = JosephsonCircuits.CPU

# The machinery hblinsolve uses to solve a frequency sweep on a backend. The
# kernels run on CPU() unchanged, so the assembly and the gather are tested
# here against the host assembler; the device solve itself needs cuDSS and is
# exercised where a device is available.

# A host stand-in for the batched cuDSS solver, dispatched on host arrays,
# which no production path hands it: it keeps the options it was made with
# and solves each system of the batch, or its transpose, with the host
# factorization, so the sweep can be followed through `solvebatch!` on
# CPU() and its solutions compared with the host's.
struct HostSweep
    n::Int
    colptr::Vector{Int}
    rowval::Vector{Int}
    nzval::Matrix{ComplexF64}
    X::Array{ComplexF64,3}
    B::Array{ComplexF64,3}
    options::NamedTuple
end
function JosephsonCircuits._cudss_sweep(rowptr::Vector{<:Integer},
    colind::Vector{<:Integer}, nzval::Matrix{ComplexF64},
    X::Array{ComplexF64,3}, B::Array{ComplexF64,3}; kwargs...)
    return HostSweep(length(rowptr) - 1, Vector{Int}(rowptr),
        Vector{Int}(colind), nzval, X, B, NamedTuple(kwargs))
end
# and of cuDSS's estimate of a batch's device memory: the bytes of its
# stored values, so that the batch is held to the host's budget as on a
# device, unless asked to fail as a query which cannot be answered
const HOSTSWEEPBYTESFAILS = Ref(false)
JosephsonCircuits._cudss_sweepbytes(S::HostSweep) =
    HOSTSWEEPBYTESFAILS[] ? error("the stand-in cannot estimate") :
    sizeof(S.nzval)
# and of the memory it keeps after a factorization, less than its peak,
# each query counted, unless asked to fail as one which cannot be answered
const HOSTSWEEPHELDFAILS = Ref(false)
const HOSTSWEEPHELDQUERIES = Ref(0)
function JosephsonCircuits._cudss_sweepheldbytes(S::HostSweep)
    HOSTSWEEPHELDQUERIES[] += 1
    HOSTSWEEPHELDFAILS[] && error("the stand-in cannot count")
    return sizeof(S.nzval) ÷ 2
end
JosephsonCircuits._cudss_sweeprefactorize!(S::HostSweep) = S
# and of the check of cuDSS's device-side error information after a
# batch's solves, which fails with the value it is asked to report
const HOSTSWEEPINFO = Ref(0)
JosephsonCircuits._cudss_sweepcheck(S::HostSweep) = iszero(HOSTSWEEPINFO[]) ||
    error("the stand-in reports device-side error information $(HOSTSWEEPINFO[])")
function JosephsonCircuits._cudss_sweepapply!(S::HostSweep,
    X::Array{ComplexF64,3}, B::Array{ComplexF64,3}; transposed::Bool = false)
    for k in axes(S.nzval, 2)
        # the structure is compressed sparse row, so read as compressed
        # sparse column it is the transpose
        At = SparseMatrixCSC(S.n, S.n, S.colptr, S.rowval, S.nzval[:, k])
        X[:, :, k] .= (transposed ? At : sparse(transpose(At))) \ B[:, :, k]
    end
    # a batch whose solutions miss their backward error, made with matching
    # or not as asked, by right-hand side when asked
    matched = haskey(S.options, :matching_alg)
    error = HOSTSWEEPCOLUMNERROR[]
    for j in axes(X, 2)
        X[:, j, :] .*= 1 + (isnothing(error) ? (matched ?
            HOSTSWEEPMATCHEDERROR[] : HOSTSWEEPERROR[]) :
            error(matched, transposed, j))
    end
    return X
end
# the relative error the stand-in gives the solutions of a batch, and of a
# single system made with matching; or, when set, a function of whether the
# factorization has matching, whether the solve is of the transpose (the
# forward direction) and the right-hand side, giving the error of each
const HOSTSWEEPERROR = Ref(0.0)
const HOSTSWEEPMATCHEDERROR = Ref(0.0)
const HOSTSWEEPCOLUMNERROR = Ref{Any}(nothing)
# a kept sweep factorizes anew from its analysis, which the stand-in does
# at every solve, unless asked to fail as a sweep which cannot be made the
# next one's; and the stand-ins given back are recorded
const HOSTSWEEPRESTARTFAILS = Ref(false)
const HOSTSWEEPSRELEASED = Any[]
JosephsonCircuits._cudss_sweeprestart!(S::HostSweep) =
    HOSTSWEEPRESTARTFAILS[] ? error("the stand-in cannot restart") : S
JosephsonCircuits._cudss_release!(S::HostSweep) =
    (push!(HOSTSWEEPSRELEASED, S); nothing)
# the host arrays which stand in for device arrays given back, each with the
# number of times, while recording
const RELEASED = IdDict{Any,Int}()
const RECORDING = Ref(false)
JosephsonCircuits.releasearray!(x::Array) =
    (RECORDING[] && (RELEASED[x] = get(RELEASED, x, 0) + 1); nothing)
function recordreleases(f)
    empty!(RELEASED)
    RECORDING[] = true
    try
        f()
    finally
        RECORDING[] = false
    end
    return copy(RELEASED)
end
# every numeric array reachable from `x`, by identity
function reachablearrays(x, found = IdDict{Any,Nothing}(),
    seen = IdDict{Any,Nothing}())
    if x isa Array{<:Number}
        found[x] = nothing
    elseif !isbits(x) && !(x isa Union{Module,Function,DataType,String,Symbol})
        haskey(seen, x) && return found
        seen[x] = nothing
        if x isa Union{Tuple,NamedTuple,AbstractArray,AbstractDict}
            foreach(v -> reachablearrays(v, found, seen), values(x))
        else
            for i in 1:nfields(x)
                isdefined(x, i) && reachablearrays(getfield(x, i), found, seen)
            end
        end
    end
    return found
end

@testset verbose=true "the device sweep" begin

    # a chain with a Josephson junction per cell, two ports, and a resistor at
    # each end, so the linearized system has a pump modulation contribution,
    # a modified nodal analysis augmentation from the promoted port resistors,
    # and every linear term matrix populated.
    buildcasecache = Dict{Any,Any}()
    buildcase(Nmod, wp, Npump; dft = false) =
        get!(buildcasecache, (Nmod, wp, Npump, dft)) do
            buildcase_(Nmod, wp, Npump, dft)
        end
    function buildcase_(Nmod, wp, Npump, dft)
        circuit = Any[]
        push!(circuit,("P1_0", "1", "0", Port(1; Z0 = :Rleft)))
        push!(circuit,("C1_0", "1", "0", Capacitor(:Cghalf)))
        push!(circuit,("Lj1_2", "1", "2", JosephsonJunction(:Lj)))
        push!(circuit,("C1_2", "1", "2", Capacitor(:Cj)))
        for j in 2:8
            push!(circuit,("C$(j)_0", "$(j)", "0", Capacitor(:Cg)))
            push!(circuit,("Lj$(j)_$(j+1)", "$(j)", "$(j+1)", JosephsonJunction(:Lj)))
            push!(circuit,("C$(j)_$(j+1)", "$(j)", "$(j+1)", Capacitor(:Cj)))
        end
        push!(circuit,("C9_0", "9", "0", Capacitor(:Cghalf)))
        push!(circuit,("P9_0", "9", "0", Port(2; Z0 = :Rright)))
        circuit = Circuit(circuit)
        circuitdefs = Dict(:Lj => JosephsonCircuits.IctoLj(1e-6), :Cg => 45e-15,
            :Cghalf => 45e-15/2, :Cj => 55e-15, :Rleft => 50.0,
            :Rright => 50.0)
        nl = JosephsonCircuits.hbnlsolve(wp, Npump,
            [(mode=ntuple(i->i==1 ? 1 : 0, length(wp)), port=1, current=1e-6)],
            circuit, circuitdefs; keyedarrays=false)
        psc = JosephsonCircuits.compile(circuit)
        # the full grid keeps the modes below the signal, whose frequencies
        # are negative where the sidebands pass zero
        sf = dft ? JosephsonCircuits.truncfreqs(
            JosephsonCircuits.calcfreqsdft(Nmod); dc=true, odd=true,
            even=false, maxintermodorder=Inf) :
            JosephsonCircuits.removeconjfreqs(JosephsonCircuits.truncfreqs(
            JosephsonCircuits.calcfreqsrdft(Nmod); dc=true, odd=true,
            even=false, maxintermodorder=Inf))
        return psc, circuitdefs, sf, nl
    end

    @testset "the sweep assembly matches the host assembler" begin

        # the modes above the signal, and the full grid, whose modes below
        # the signal have negative frequencies, which exercise the
        # conjugation of the stored values
        wp = (2*pi*5e9,)
        for dft in (false, true)
            psc, circuitdefs, sf, nl = buildcase((4,), wp, (6,); dft = dft)
            # off the integer GHz grid, where a signal frequency plus a
            # mode frequency would land on zero
            ws = 2*pi*[0.43e9, 1.37e9, 3.11e9, 6.61e9, 9.29e9, 11.83e9]
            d = JosephsonCircuits.hblinsolve(ws, psc, circuitdefs, sf;
                nonlinear=nl, debuglsys=true)
            lsys = d.lsys
            # the full grid must actually reach negative mode frequencies,
            # or the conjugation of the stored values, which is the only
            # branch in the assembly kernel, goes untested
            if dft
                @test any(w -> any(<(0), w .+ d.wpumpmodes), ws)
            end

            A = copy(lsys.Asparse)
            host = Matrix{ComplexF64}(undef, nnz(A), length(ws))
            for (i,w) in enumerate(ws)
                JosephsonCircuits.assemblesystemmatrix!(A, lsys,
                    w .+ d.wpumpmodes)
                host[:,i] .= nonzeros(A)
            end

            plan, rowptr, colind = JosephsonCircuits.planfrequencysweep(lsys,
                CPU())
            got = Matrix{ComplexF64}(undef, nnz(A), length(ws))
            JosephsonCircuits.assemblesweep!(got, plan, ws)
            # the per-entry quadratic reproduces the host assembly exactly:
            # the terms it folds together are added, and addition of the
            # stored values is what the host assembler does too
            @test got == host

            # the structure the values are ordered for, compressed sparse
            # row of the transpose, compressed sparse column of the matrix
            @test SparseMatrixCSC(size(A)..., Array(rowptr), Array(colind),
                got[:, end]) == A
        end
    end

    @testset "the sweep assembly of frequency dependent values" begin
        # a capacitance, a resistance and an inductance which depend on the
        # frequency, in a pumped circuit whose modes reach negative
        # frequencies: the sweep's kernel assembles the other entries and
        # the stamps add these from the table of their functions' values,
        # which must come to the host assembler's matrix in its stored
        # order
        JC = JosephsonCircuits
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cc, 1, 2, Capacitor(FrequencyDependent(f -> 100e-15*(1 + 1e-12*f)))),
            (:jj, 2, 0, JosephsonJunction(1000e-12)),
            (:cj, 2, 0, Capacitor(1000e-15)),
            (:r, 2, 0, Resistor(FrequencyDependent(f -> 2.0e4*(1 + 1e-11*f)))),
            (:l, 2, 3, Inductor(FrequencyDependent(f -> 2.0e-9*(1 + 1e-12*f)))),
            (:c3, 3, 0, Capacitor(200e-15))])
        wp = (2*pi*4.75001e9,)
        nl = hbnlsolve(wp, (8,), [(mode = (1,), port = 1,
            current = 0.00565e-6)], circuit; keyedarrays = false)
        psc = JC.compile(circuit)
        sf = JC.truncfreqs(JC.calcfreqsdft((4,)); dc = true, odd = true,
            even = false, maxintermodorder = Inf)
        ws = 2*pi*[4.5e9, 4.8e9, 5.03e9]
        d = JC.hblinsolve(ws, psc, Dict{Any,Any}(), sf; nonlinear = nl,
            debuglsys = true)
        lsys = d.lsys
        fd = lsys.frequencydependent
        # every kind of term, at modes of both signs
        @test Set(fd.kind) == Set(Int8[1, 2, 3])
        @test any(w -> any(<(0), w .+ d.wpumpmodes), ws)
        A = copy(lsys.Asparse)
        host = Matrix{ComplexF64}(undef, nnz(A), length(ws))
        for (i, w) in enumerate(ws)
            JC.assemblesystemmatrix!(A, lsys, w .+ d.wpumpmodes)
            host[:, i] .= nonzeros(A)
        end
        plan, _, _ = JC.planfrequencysweep(lsys, CPU())
        got = Matrix{ComplexF64}(undef, nnz(A), length(ws))
        JC.assemblesweep!(got, plan, ws)
        st = JC.plandevicefrequencydependent(fd, fd.Aindex, nnz(A),
            length(ws), CPU(), d.Nmodes)
        JC.stagefrequencydependent!(st, ws, 1, length(ws), d.wpumpmodes)
        JC.applyfrequencydependent!(got, st, plan.wpump, ws)
        @test isapprox(got, host; rtol = 1e-14)
    end

    @testset "the factorization's options reach the batched solver" begin
        JC = JosephsonCircuits
        # every factorization answers, so a caller which does not know
        # which one it has can forward unconditionally
        @test JC.solverkwargs(nothing) == NamedTuple()
        @test JC.solverkwargs(JC.KLUFactorization()) == NamedTuple()
        @test JC.solverkwargs(JC.CUDSSFactorization()) == NamedTuple()
        @test JC.solverkwargs(JC.CUDSSFactorization(pivot_epsilon = 0.0,
            ir_n_steps = 0)) == (pivot_epsilon = 0.0, ir_n_steps = 0)

        # and the sweep holds them for the call which makes each
        # direction's solver, which is what lets a caller turn the sweep's
        # own defaults off
        wp = (2*pi*5e9,)
        psc, circuitdefs, sf, nl = buildcase((4,), wp, (6,))
        ws = 2*pi*[3.11e9, 6.61e9]
        d = JC.hblinsolve(ws, psc, circuitdefs, sf; nonlinear = nl,
            debuglsys = true)
        spec = (full = true, rows = Int[])
        f = JC.CUDSSFactorization(pivot_epsilon = 0.0, ir_n_steps = 0)
        @test JC.devicesolutions(d.lsys, d.bnm, ws, CPU(), spec;
            factorization = f).solverkwargs ==
            (pivot_epsilon = 0.0, ir_n_steps = 0)
        # both directions are made from the one record
        @test JC.devicesolutions(d.lsys, d.bnm, ws, CPU(), spec, spec;
            factorization = f).solverkwargs ==
            (pivot_epsilon = 0.0, ir_n_steps = 0)
        @test JC.devicesolutions(d.lsys, d.bnm, ws, CPU(), spec;
            factorization = JC.CUDSSFactorization()).solverkwargs ==
            NamedTuple()
        # the sweep factorizes in double precision, and refuses a request
        # for another rather than ignore it; double is accepted
        @test_throws ArgumentError JC.devicesolutions(d.lsys, d.bnm, ws,
            CPU(), spec; factorization = JC.CUDSSFactorization(
                precision = Float32))
        @test JC.devicesolutions(d.lsys, d.bnm, ws, CPU(), spec;
            factorization = JC.CUDSSFactorization(precision = Float64)).nb ==
            length(ws)
    end

    @testset "the sweep followed through solvebatch! on the host" begin
        JC = JosephsonCircuits
        # a circuit with a scattering block, whose auxiliary port current
        # rows the batch carries, and a capacitance which depends on the
        # frequency, so that the stamps of both reach both directions, and
        # more frequencies than one batch holds, so the last batch is short
        Z0 = 50.0
        circuit = Circuit([
            (:p1, 1, 0, Port(1; Z0 = Z0)),
            (:b, 1, 2, ScatteringParameters(ComplexF64[0 1; 1 0]; zref = Z0,
                noise = Lossless())),
            (:cc, 2, 3, Capacitor(FrequencyDependent(f -> 100e-15*(1 + 1e-12*f)))),
            (:jj, 3, 0, JosephsonJunction(1000e-12)),
            (:cj, 3, 0, Capacitor(1000e-15))])
        wp = (2*pi*5e9,)
        src = [(mode = (1,), port = 1, current = 0.8e-6)]
        nl = hbnlsolve(wp, (6,), src, circuit; keyedarrays = false)
        psc = JC.compile(circuit)
        sf = JC.removeconjfreqs(JC.truncfreqs(JC.calcfreqsrdft((4,));
            dc = true, odd = true, even = false, maxintermodorder = Inf))
        ws = 2*pi*collect(range(4.0e9, 6.0e9,
            length = JC.UNIFORMBATCHLIMIT + 2))
        d = JC.hblinsolve(ws, psc, Dict{Any,Any}(), sf; nonlinear = nl,
            debuglsys = true)
        lsys = d.lsys
        b = Matrix{ComplexF64}(d.bnm)
        spec = (full = true, rows = Int[])
        f = JC.CUDSSFactorization(pivot_epsilon = 1e-6, ir_n_steps = 3)
        ds = JC.devicesolutions(lsys, b, ws, CPU(), spec, spec;
            factorization = f)
        @test ds.nb < length(ws)
        # each direction's solution of each frequency is the host's solution
        # of the equations assembled at that frequency, the column scaling
        # of the batch undone
        A = copy(lsys.Asparse)
        X = similar(b)
        for lo in 1:ds.nb:length(ws)
            JC.solvebatch!(ds, lo)
            for i in lo:min(lo + ds.nb - 1, length(ws))
                JC.assemblesystemmatrix!(A, lsys, ws[i] .+ d.wpumpmodes)
                JC.forwardsolution!(X, ds, i)
                @test X ≈ A \ b rtol = 1e-10
                JC.adjointsolution!(X, ds, i)
                @test X ≈ sparse(transpose(A)) \ b rtol = 1e-10
            end
        end
        # the options were handed to the call which made the one solver of
        # both directions
        @test ds.factorization[].options ==
            (refinesteps = 1, pivot_epsilon = 1e-6, ir_n_steps = 3)
        # a budget which holds the values, the right hand side and the
        # solutions of both directions of four systems but not the estimate
        # beside them: the batch is made smaller and held to the budget, and
        # solves
        arrays = (nnz(A) + 3*size(b, 1)*size(b, 2))*sizeof(ComplexF64)
        small = JC.devicesolutions(lsys, b, ws, CPU(), spec, spec;
            factorization = f, budget = 4*arrays)
        @test small.nb < 4
        @test small.nb*(arrays + nnz(A)*sizeof(ComplexF64)) <= 4*arrays
        for lo in 1:small.nb:length(ws)
            JC.solvebatch!(small, lo)
            JC.assemblesystemmatrix!(A, lsys, ws[lo] .+ d.wpumpmodes)
            JC.forwardsolution!(X, small, lo)
            @test X ≈ A \ b rtol = 1e-10
            JC.adjointsolution!(X, small, lo)
            @test X ≈ sparse(transpose(A)) \ b rtol = 1e-10
        end
    end

    @testset "a kept sweep is held to the budget of the next" begin
        # a sweep with the contraction of the sensitivities, kept and taken
        # over under the budget it was sized by, a smaller budget, a larger
        # workspace of the contraction, another device and a refresh which
        # fails; each sweep which does not fit is given back and its
        # successor sized as a fresh sweep of that budget is
        JC = JosephsonCircuits
        circuit = Circuit([(:p, 1, 0, Port(1; Z0 = 50.0)),
            (:c, 1, 2, Capacitor(100e-15)),
            (:j, 2, 0, JosephsonJunction(1000e-12)),
            (:cj, 2, 0, Capacitor(1000e-15))])
        nl = hbnlsolve((2*pi*4.75001e9,), (4,), [(mode = (1,), port = 1,
            current = 0.00565e-6)], circuit; keyedarrays = false)
        sf = JC.removeconjfreqs(JC.truncfreqs(JC.calcfreqsrdft((2,));
            dc = true, odd = true, even = false, maxintermodorder = Inf))
        ws = 2*pi*collect(range(4.1e9, 5.1e9; length = 15))
        d = JC.hblinsolve(ws, JC.compile(circuit), Dict{Any,Any}(), sf;
            nonlinear = nl, debuglsys = true)
        lsys, b = d.lsys, Matrix{ComplexF64}(d.bnm)
        spec = (full = true, rows = Int[])
        # no stamps: the contraction takes only its workspace
        sens = JC.sensitivityentries(JC.SensitivityStamp[], [], lsys.Asparse,
            lsys.Nmodes)
        # the sweep's bytes, with the stand-in's estimate of a system's
        # factorization, the bytes of its values
        fixed, persystem = JC.sweepbytes(lsys, size(b, 2), spec, spec, 15,
            (fixed = 0, system = nnz(lsys.Asparse)*sizeof(ComplexF64)))
        sweep(reuse, budget; workspace = 0) = JC.devicesolutions(lsys, b, ws,
            CPU(), spec, spec; sensitivity = sens, budget = budget,
            sensitivityworkspace = workspace, reuse = reuse,
            factorization = JC.CUDSSFactorization())
        # whether the stand-ins a sweep made are given back, kept as a
        # Bool so that a failure does not print the sweep
        released(ds) = (isnothing(ds.factorization[]) ||
            any(r -> r === ds.factorization[], HOSTSWEEPSRELEASED))::Bool
        reuse = LinearizedReuse()
        big = sweep(reuse, fixed + 15*persystem)
        @test big.nb == 15
        JC.keepsweep!(reuse, big, true)
        # the same budget, and the default one, take the kept sweep over
        for budget in (fixed + 15*persystem, nothing)
            same = sweep(reuse, budget)
            @test same.factorization === big.factorization &&
                same.fwd === big.fwd
            JC.keepsweep!(reuse, same, true)
        end
        @test released(big) == false
        # a smaller budget
        small = sweep(reuse, fixed + 4*persystem)
        @test released(big) == true
        @test small.nb == sweep(nothing, fixed + 4*persystem).nb == 4
        JC.keepsweep!(reuse, small, true)
        # a larger workspace out of the same budget
        smaller = sweep(reuse, fixed + 4*persystem; workspace = 2*persystem)
        @test released(small) == true
        @test smaller.nb ==
            sweep(nothing, fixed + 4*persystem; workspace = 2*persystem).nb == 2
        JC.keepsweep!(reuse, smaller, true)
        # the solutions of the last sweep are the host's
        A = copy(lsys.Asparse)
        X = similar(b)
        JC.solvebatch!(smaller, 1)
        JC.assemblesystemmatrix!(A, lsys, ws[1] .+ d.wpumpmodes)
        JC.forwardsolution!(X, smaller, 1)
        @test X ≈ A \ b rtol = 1e-10
        # a refresh which fails gives the kept sweep back
        HOSTSWEEPRESTARTFAILS[] = true
        try
            @test_throws ErrorException sweep(reuse, fixed + 4*persystem;
                workspace = 2*persystem)
        finally
            HOSTSWEEPRESTARTFAILS[] = false
        end
        @test released(smaller) == true
        @test isnothing(reuse.sweep)
        # a sweep kept on one device is not taken over on another
        key(device) = JC.sweepkey(lsys, size(b, 2), length(ws), CPU(), spec,
            spec, NamedTuple(), 0; device = device)
        @test isnothing(JC.takesweep!(reuse, key(1)))
        ondevice1 = sweep(nothing, fixed + 4*persystem)
        JC.keepsweep!(reuse, ondevice1, true)
        @test JC.takesweep!(reuse, key(1)).factorization ===
            ondevice1.factorization
        JC.keepsweep!(reuse, ondevice1, true)
        @test isnothing(JC.takesweep!(reuse, key(2)))
        @test released(ondevice1) == true
    end

    @testset "a sweep gives back the device memory it owns" begin
        # sweeps of one pattern whose scattering table and frequency
        # dependent capacitance change from one to the next, through a
        # reuse: the stamps a refresh replaces are given back, each array
        # once, and a refresh which fails gives back what it built and the
        # kept sweep; a sweep given back returns every array it owns and
        # none of its caller's; and the tables of the stamps are held to
        # the budget before the batch is sized
        JC = JosephsonCircuits
        Z0 = 50.0
        fs(k) = 2*pi*collect(range(3e9, 7e9; length = 5 + 4k))
        table(k) = cat([ComplexF64[0.1 0.6-0.01k; 0.6-0.01k 0.1]
            for _ in fs(k)]...; dims = 3)
        circuit(k) = Circuit([(:p1, 1, 0, Port(1; Z0 = Z0)),
            (:b, 1, 2, ScatteringParameters((fs(k), table(k)); zref = Z0,
                extrapolation = :constant)),
            (:cc, 2, 3, Capacitor(FrequencyDependent(
                f -> (100 + k)*1e-15*(1 + 1e-12*f)))),
            (:jj, 3, 0, JosephsonJunction(1000e-12)),
            (:cj, 3, 0, Capacitor(1000e-15))])
        wp = (2*pi*5e9,)
        src = [(mode = (1,), port = 1, current = 0.8e-6)]
        sf = JC.removeconjfreqs(JC.truncfreqs(JC.calcfreqsrdft((4,));
            dc = true, odd = true, even = false, maxintermodorder = Inf))
        ws = 2*pi*collect(range(4.5e9, 5.5e9, length = 4))
        systems = map(0:2) do k
            c = circuit(k)
            nl = hbnlsolve(wp, (6,), src, c; keyedarrays = false)
            d = JC.hblinsolve(ws, JC.compile(c), Dict{Any,Any}(), sf;
                nonlinear = nl, debuglsys = true)
            (lsys = d.lsys, b = Matrix{ComplexF64}(d.bnm))
        end
        spec = (full = false, rows = [1, 2])
        nrhs = size(systems[1].b, 2)
        nostamps = JC.sensitivityentries(JC.SensitivityStamp[], [],
            systems[1].lsys.Asparse, systems[1].lsys.Nmodes)
        sweep(s, reuse; sensitivity = nostamps, budget = nothing) =
            JC.devicesolutions(s.lsys, s.b, ws, CPU(), spec, spec;
                factorization = JC.CUDSSFactorization(), sensitivity,
                sensitivityworkspace = 0, budget, reuse)
        # what the caller hands the sweep, which stays the caller's
        borrowed(s) = (s.b, spec.rows, s.lsys.wpumpmodes,
            JC.SparseArrays.getcolptr(s.lsys.Asparse),
            rowvals(s.lsys.Asparse), nonzeros(s.lsys.Asparse))
        once(r) = all(==(1), values(r))::Bool
        bytes(arrays) = sum(sizeof, arrays; init = 0)
        stampsize(ds) = ds.stampbytes[1] + ds.nb*ds.stampbytes[2]

        reuse = LinearizedReuse()
        first = sweep(systems[1], reuse)
        JC.keepsweep!(reuse, first, true)
        second = nothing
        r = recordreleases(() -> (second = sweep(systems[2], reuse)))
        @test second.fwd === first.fwd
        @test second.stampbytes != first.stampbytes
        # the kept stamps, each array once, and none of the new ones
        @test once(r)
        @test bytes(keys(r)) == stampsize(first)
        @test all(x -> haskey(r, x), (first.scatstamps.values,
            first.scatstamps.dest, first.providers.vals,
            first.fdstamps.table, first.fdstamps.dest))
        @test !any(x -> haskey(r, x), keys(reachablearrays(
            JC.sweepstamps(second))))
        JC.keepsweep!(reuse, second, true)
        # a refresh which fails once its stamps are built, at a contraction
        # which cannot be planned: the new stamps and the kept sweep are
        # given back, each array once
        failing = JC.SensitivityEntries(collect(1:nrhs), Int[], Int32[],
            Int32[], Int32[], Int32[], Int8[], ComplexF64[], Int32[], Int[],
            nothing, nothing)
        r = recordreleases(() -> @test_throws ArgumentError sweep(systems[3],
            reuse; sensitivity = failing))
        @test isnothing(reuse.sweep)
        @test once(r)
        kept = reachablearrays(second)
        @test all(x -> haskey(r, x), (second.wsdev, second.fwd.X,
            second.adj.X, second.batch.B0, second.astage.rowsd,
            second.scatstamps.values, second.providers.ws,
            second.fdstamps.dest))
        @test bytes(filter(x -> !haskey(kept, x), collect(keys(r)))) ==
            sum(JC.stampbytes(systems[3].lsys, second.nb) .* (1, second.nb))
        # a new sweep which fails after its analysis, at cuDSS's memory
        # estimate, or once its stamps and staging are built, at a
        # contraction which cannot be planned, gives back its factorization
        # and what it built, each array once, and none of its caller's
        for (estimate, sensitivity) in ((false, nostamps), (true, failing))
            empty!(HOSTSWEEPSRELEASED)
            HOSTSWEEPBYTESFAILS[] = !estimate
            r = try
                recordreleases(() -> @test_throws Exception sweep(systems[1],
                    nothing; sensitivity))
            finally
                HOSTSWEEPBYTESFAILS[] = false
            end
            @test length(HOSTSWEEPSRELEASED) == 1
            @test once(r) && haskey(r, only(HOSTSWEEPSRELEASED).nzval)
            @test !any(x -> haskey(r, x), borrowed(systems[1]))
        end
        # a kept sweep whose memory cannot be counted, at cuDSS's estimate
        # of the factors it keeps, is given back with its factorization,
        # each array once, and none of its caller's, and the next sweep is
        # made; an explicit budget does not ask, and takes the sweep over
        for budget in (nothing, typemax(Int) ÷ 2)
            held = LinearizedReuse()
            ds = sweep(systems[1], held)
            JC.keepsweep!(held, ds, true)
            empty!(HOSTSWEEPSRELEASED)
            HOSTSWEEPHELDQUERIES[] = 0
            HOSTSWEEPHELDFAILS[] = true
            next = nothing
            r = try
                recordreleases() do
                    if isnothing(budget)
                        @test_throws ErrorException sweep(systems[1], held)
                    else
                        next = sweep(systems[1], held; budget)
                    end
                end
            finally
                HOSTSWEEPHELDFAILS[] = false
            end
            @test HOSTSWEEPHELDQUERIES[] == (isnothing(budget) ? 1 : 0)
            if isnothing(budget)
                @test isnothing(held.sweep)
                @test HOSTSWEEPSRELEASED == [ds.factorization[]]
                @test once(r) && all(x -> haskey(r, x), (ds.wsdev, ds.fwd.X,
                    ds.adj.X, ds.batch.B0, ds.astage.rowsd,
                    ds.scatstamps.values, ds.providers.ws, ds.fdstamps.dest))
                @test !any(x -> haskey(r, x), borrowed(systems[1]))
                @test sweep(systems[1], held).nb == ds.nb
            else
                @test next.fwd === ds.fwd && isempty(HOSTSWEEPSRELEASED)
            end
        end
        # a batch whose cuDSS reports device-side error information after
        # its solves fails, and solves again once none is reported
        ds = sweep(systems[1], nothing)
        HOSTSWEEPINFO[] = 19
        try
            @test_throws ErrorException JC.solvebatch!(ds, 1)
        finally
            HOSTSWEEPINFO[] = 0
        end
        @test isnothing(JC.solvebatch!(ds, 1))
        JC.releasesweep!(ds)
        # the memory a kept sweep counts as free for the next is what giving
        # it back frees: its arrays and the factors cuDSS keeps, not the
        # peak of a factorization
        ds = sweep(systems[1], nothing)
        factors = JC._cudss_sweepheldbytes(ds.factorization[])
        held = JC.heldbytes(ds)
        r = recordreleases(() -> JC.releasesweep!(ds))
        @test held == bytes(keys(r)) + factors
        # a sweep given back: every array of its stamps, which the budget
        # counted, and none of its caller's
        for s in systems[1:2]
            ds = sweep(s, nothing)
            r = recordreleases(() -> JC.releasesweep!(ds))
            @test once(r)
            @test !any(x -> haskey(r, x), borrowed(s))
            stamps = reachablearrays(JC.sweepstamps(ds))
            @test bytes(filter(x -> haskey(stamps, x), collect(keys(r)))) ==
                stampsize(ds)
        end
        # a kept sweep gives back its contraction when it is kept and the
        # rest when it is given back, each array once
        held = LinearizedReuse()
        ds = sweep(systems[1], held)
        r = recordreleases(() -> (JC.keepsweep!(held, ds, true);
            JC.reset!(held)))
        @test once(r)
        @test haskey(r, ds.sensitivity.out) && haskey(r, ds.wsdev)
        # the budget holds what does not depend on the batch before it, and
        # the sweep's count is what it holds: after a batch whose every
        # system was solved again with matching, every array it gives back,
        # with the share of cuDSS's estimate of each system and of the one
        # with matching
        ds = sweep(systems[1], nothing; sensitivity = nothing)
        fixed, persystem = JC.sweepbytes(systems[1].lsys, nrhs, spec, spec,
            length(ws), ds.factorbytes)
        @test sweep(systems[1], nothing;
            budget = fixed + 2*persystem).nb == 2
        @test sweep(systems[1], nothing;
            budget = fixed + 2*persystem - 1).nb == 1
        HOSTSWEEPERROR[] = 1e-6
        try
            JC.solvebatch!(ds, 1)
        finally
            HOSTSWEEPERROR[] = 0.0
        end
        @test ds.record[].checked == ds.nb
        r = recordreleases(() -> JC.releasesweep!(ds))
        @test once(r)
        @test bytes(keys(r)) == fixed + ds.nb*persystem -
            (ds.nb + 1)*ds.factorbytes.system
    end

    @testset "the port responses read from the adjoint solutions" begin
        # A sweep which solves only the transposed system reads the port
        # responses of the forward solutions from the port rows of the
        # adjoint ones. Against the host sweep asked for the node fluxes,
        # which solves the system itself: a pumped circuit with a port to ground and a port between
        # two nodes, both staged forms of the adjoint solutions, and a
        # batch shorter than the sweep.
        JC = JosephsonCircuits
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)),
            (:cc, 1, 2, Capacitor(100e-15)),
            (:jj, 2, 0, JosephsonJunction(1000e-12)),
            (:cj, 2, 0, Capacitor(1000e-15)),
            (:p2, 2, 3, Port(2; Z0 = 50.0)),
            (:r, 3, 0, Resistor(1.0e3)), (:c3, 3, 0, Capacitor(50e-15))])
        wp = (2*pi*5e9,)
        nl = hbnlsolve(wp, (6,), [(mode = (1,), port = 1, current = 0.8e-6)],
            circuit; keyedarrays = false)
        psc = JC.compile(circuit)
        sf = JC.removeconjfreqs(JC.truncfreqs(JC.calcfreqsrdft((4,));
            dc = true, odd = true, even = false, maxintermodorder = Inf))
        ws = 2*pi*collect(range(4.0e9, 6.0e9, length = 5))
        host = JC.hblinsolve(ws, psc, Dict{Any,Any}(), sf; nonlinear = nl,
            keyedarrays = false, returnnodeflux = true)
        d = JC.hblinsolve(ws, psc, Dict{Any,Any}(), sf; nonlinear = nl,
            debuglsys = true)
        b = Matrix{ComplexF64}(d.bnm)
        rows = JC.portsolutionrows(d.nodeindices, d.portindices, d.Nmodes)
        nrhs = size(b, 2)
        sources = JC.portsourcecurrents(b, d.portindices, d.nodeindices,
            d.Nmodes)
        inputwave, outputwave = zeros(ComplexF64, nrhs), similar(b, nrhs, nrhs)
        S = similar(outputwave)
        # the values, the stand-in's estimate of the factors, the solutions
        # and right-hand sides of two systems
        budget = 2*(2*nnz(d.lsys.Asparse) + 2*size(b, 1)*nrhs)*
            sizeof(ComplexF64)
        for spec in ((full = false, rows = rows), (full = true, rows = Int[]))
            ds = JC.devicesolutions(d.lsys, b, ws, CPU(), nothing, spec;
                factorization = JC.CUDSSFactorization(), budget = budget)
            @test isnothing(ds.fwd) && isnothing(ds.fstage)
            @test ds.nb < length(ws)
            ap = JC.AdjointPortResponses(b, d.portindices, d.nodeindices,
                d.Nmodes, ds.astage)
            flux = similar(b, nrhs, nrhs)
            z = similar(b, length(ap.rows), nrhs)
            for lo in 1:ds.nb:length(ws)
                JC.solvebatch!(ds, lo)
                for i in lo:min(lo + ds.nb - 1, length(ws))
                    wmodes = ws[i] .+ d.wpumpmodes
                    f, keys = JC.adjointportflux!(flux, z, ds, i, ap)
                    JC.calcinputwaves!(inputwave, sources, d.portindices,
                        d.portimpedances, d.componenttypes, wmodes)
                    JC.calcoutputwaves!(outputwave, f, Diagonal(sources),
                        d.portindices, d.portimpedances, keys,
                        d.componenttypes, wmodes)
                    JC.calcscatteringmatrix!(S, inputwave, outputwave)
                    @test isapprox(S, host.S[:, :, i]; rtol = 1e-10)
                end
            end
        end
        # the staged rows must hold the port rows
        @test_throws ArgumentError JC.AdjointPortResponses(b, d.portindices,
            d.nodeindices, d.Nmodes, (full = false, rows = rows[2:end]))
    end

    @testset "the gathered rows are the ones the ports read" begin
        wp = (2*pi*5e9,)
        psc, circuitdefs, sf, nl = buildcase((4,), wp, (6,))
        ws = 2*pi*collect(range(2.13e9, 9.41e9, length=5))
        d = JosephsonCircuits.hblinsolve(ws, psc, circuitdefs, sf;
            nonlinear=nl, debuglsys=true)
        Nmodes = d.Nmodes
        rows = JosephsonCircuits.portsolutionrows(d.nodeindices,
            d.portindices, Nmodes)
        @test issorted(rows)
        @test allunique(rows)
        @test all(r -> 1 <= r <= size(d.lsys.Asparse,1), rows)

        # the scattering parameters read a solution only through these rows:
        # zeroing every other row leaves them unchanged
        n = size(d.lsys.Asparse,1)
        nrhs = size(d.bnm,2)
        phin = randn(ComplexF64, n, nrhs)
        masked = zeros(ComplexF64, n, nrhs)
        masked[rows,:] .= phin[rows,:]
        wmodes = ws[1] .+ d.wpumpmodes
        drives = Diagonal(JosephsonCircuits.portsourcecurrents(d.bnm,
            d.portindices, d.nodeindices, Nmodes))
        ow = zeros(ComplexF64, nrhs, nrhs); ow2 = similar(ow)
        for (o, p) in ((ow, phin), (ow2, masked))
            JosephsonCircuits.calcoutputwaves!(o, p, drives, d.portindices,
                d.portimpedances, d.nodeindices, d.componenttypes, wmodes)
        end
        @test ow == ow2

        # and the gather picks exactly those rows out of a batch
        nb = 3
        X = randn(ComplexF64, n, nrhs, nb)
        out = zeros(ComplexF64, length(rows), nrhs, nb)
        JosephsonCircuits.gatherportrows!(out, X, rows, CPU())
        @test out == X[rows,:,:]
    end

    @testset "csc to csr value permutation" begin
        # a device sparse matrix is CSR and a host one CSC, so their stored
        # values differ by a permutation. CSR of A is CSC of transpose(A),
        # which is what pins the permutation without needing a device.
        for (m, n, d) in ((40, 40, 0.1), (30, 50, 0.2), (7, 7, 0.5), (5, 5, 1.0))
            A = sprandn(m, n, d)
            p = JosephsonCircuits.cscvaluepermutation(A)
            @test length(p) == nnz(A)
            @test sort(p) == collect(1:nnz(A))          # it is a permutation
            @test nonzeros(A)[p] == nonzeros(sparse(transpose(A)))
        end
        # an empty pattern is still a valid, empty permutation
        @test isempty(JosephsonCircuits.cscvaluepermutation(spzeros(4, 4)))
    end

    @testset "tobackend adopts a host matrix instead of copying it" begin
        m = [1 2; 3 4]
        @test JosephsonCircuits.tobackend(JosephsonCircuits.CPU(), m) === m
        t = JosephsonCircuits.tobackend(JosephsonCircuits.CPU(), view(m, :, :))
        @test t isa Matrix{Int} && t == m
    end

    @testset "the noise outputs formed on the backend are the host's" begin
        # devicenoise forms the noise scattering matrix, its reductions and
        # the added noise covariance where the adjoint solutions are. Run on
        # CPU() against the host sweep, from the same adjoint solutions: the
        # noise ports of a resistor, of one whose value depends on the
        # frequency and of two negative ones, a number and a value which
        # depends on the frequency, whose channels are of the conjugate
        # kind, beside an infinite one, an open which is no noise port, and
        # the channels of two instances of a lossy non-reciprocal block,
        # which share their definition's factors, warm, in a pumped circuit
        # whose modes reach negative frequencies, which sign the columns
        JC = JosephsonCircuits
        wp = (2*pi*4.75001e9,)
        src = [(mode = (1,), port = 1, current = 0.00565e-6)]
        ws = 2*pi*[4.5e9, 4.8e9, 5.0e9]
        T = 0.1
        blk = ScatteringParameters(ComplexF64[0.1 0.2im; 0.8 0.1]; zref = 50.0)
        circuit = Circuit([(:p1, 1, 0, Port(1; Z0 = 50.0)), (:x, 1, 4, blk),
            (:y, 4, 2, blk),
            (:cc, 2, 3, Capacitor(100e-15)), (:jj, 3, 0, JosephsonJunction(1000e-12)),
            (:cj, 3, 0, Capacitor(1000e-15)), (:r, 3, 0, Resistor(2.0e4)),
            (:rf, 2, 0, Resistor(FrequencyDependent(f -> 5.0e4*(1 + 1e-11*f)))),
            (:rn, 2, 0, Resistor(-1.0e5)), (:ropen, 3, 0, Resistor(Inf)),
            (:rnf, 3, 0, Resistor(FrequencyDependent(f -> -2.0e5)))])
        nl = hbnlsolve(wp, (8,), src, circuit; keyedarrays = false)
        psc = JC.compile(circuit)
        sf = JC.truncfreqs(JC.calcfreqsdft((4,)); dc = true, odd = true,
            even = false, maxintermodorder = Inf)
        host = JC.hblinsolve(ws, psc, Dict{Any,Any}(), sf; nonlinear = nl,
            keyedarrays = false, returnSnoise = true, returnCnoise = true,
            temperature = T)
        d = JC.hblinsolve(ws, psc, Dict{Any,Any}(), sf; nonlinear = nl,
            debuglsys = true, temperature = T)
        @test any(w -> any(<(0), w .+ d.wpumpmodes), ws)
        ssys = d.lsys.scattering
        noiseplan = JC.planscatteringnoise(ssys)
        plan = JC.plandevicenoise(d.nodeindices, d.componenttypes,
            d.noiseportimpedanceindices, d.noiseportimpedances, d.Nmodes,
            CPU())
        @test !isempty(plan.tableports)
        blockplan = JC.plandeviceblocknoise(ssys, noiseplan, d.Nmodes, CPU())
        providers = JC.plandeviceproviders(ssys, length(ws), CPU(),
            d.wpumpmodes, ssys.scale)
        temperatures = JC.noisechanneltemperatures(psc,
            d.noiseportimpedanceindices, noiseplan, ssys, T)
        A = copy(d.lsys.Asparse)
        adjoint = map(ws) do w
            JC.assemblesystemmatrix!(A, d.lsys, w .+ d.wpumpmodes)
            Matrix(sparse(transpose(A)) \ Matrix(d.bnm))
        end
        nrhs = size(d.bnm, 2)
        # the blocks' channels from their tables, and from the data the
        # host evaluates, as for a callable or a pumped block
        stagedplan = JC.plandevicestagedblocknoise(ssys, noiseplan, nothing,
            d.Nmodes, CPU())
        for bp in (blockplan, stagedplan)
            # the three frequencies in one batch, as a device sweep forms
            # them
            noise = JC.devicenoise(plan, bp, providers, length(ws), nrhs,
                d.wpumpmodes, ws, true, true, temperatures)
            noise.prepare!(1, length(ws), cat(adjoint...; dims = 3),
                i -> JC.providertable(d.lsys, ws[i] .+ d.wpumpmodes))
            sources = JC.portsourcecurrents(d.bnm, d.portindices,
                d.nodeindices, d.Nmodes)
            inputwave = zeros(ComplexF64, nrhs)
            for i in eachindex(ws)
                wmodes = ws[i] .+ d.wpumpmodes
                JC.calcinputwaves!(inputwave, sources, d.portindices,
                    d.portimpedances, d.componenttypes, wmodes)
                Snoise = similar(host.Snoise[:, :, i])
                Cnoise = similar(host.Cnoise[:, :, i])
                reduction = noise.noise(i, inputwave, Snoise, Cnoise)
                @test isapprox(Snoise, host.Snoise[:, :, i]; rtol = 1e-12)
                @test isapprox(Cnoise, host.Cnoise[:, :, i]; rtol = 1e-12)
                # the port terminations are in the vacuum
                @test isapprox(JC.calcqe!(similar(host.QE[:, :, i]),
                    host.S[:, :, i], reduction;
                    inputnoise = fill(0.5, nrhs)), host.QE[:, :, i];
                    rtol = 1e-12)
                @test isapprox(JC.calccm!(similar(host.CM[:, i]),
                    host.S[:, :, i], wmodes, reduction), host.CM[:, i];
                    rtol = 1e-12)
                # the commutation relations of each port mode, the sign of
                # its frequency
                @test isapprox(host.CM[:, i], sign.(wmodes); atol = 1e-9)
            end
        end
    end

    @testset "the shared impedance" begin
        # the power wave kernels and the host both go through `impedance`,
        # so there is one implementation; these pin its behaviour
        @test JosephsonCircuits.impedancecode(:R) == 1
        @test JosephsonCircuits.impedancecode(:C) == 2
        @test JosephsonCircuits.impedancecode(:L) == 3
        @test_throws ErrorException JosephsonCircuits.impedancecode(:Lj)
        for c in (50.0, 1.0e-12, 3.0e-10, 50.0 - 2.0im)
            for w in (2*pi*5e9, -2*pi*3e9)
                # a negative frequency conjugates the stored value
                @test JosephsonCircuits.calcimpedance(c, :R, w) ==
                    (real(w) >= 0 ? c : conj(c)) + 0.0im
                @test JosephsonCircuits.calcimpedance(c, :C, w) ==
                    1/(im*w*(real(w) >= 0 ? c : conj(c)))
                @test JosephsonCircuits.calcimpedance(c, :L, w) ==
                    im*w*(real(w) >= 0 ? c : conj(c))
            end
        end
        # the wave scale is singular for a purely reactive impedance, which a
        # dissipative noise port never has, and zero at zero frequency
        @test JosephsonCircuits.portwavescale(complex(50.0), 0.0) == 0
        @test JosephsonCircuits.portwavescale(complex(50.0), 2*pi*5e9) ==
            1/sqrt(Complex(50.0))/sqrt(2*pi*5e9)
    end

    @testset "the column equilibration and the solutions it scales" begin
        # the grouping is the stored entries of each column of the structure
        # handed to the solver, which is compressed sparse row, so a column
        # index array with the entries of a column scattered through it
        for (m, dens) in ((40, 0.1), (17, 0.4), (6, 1.0))
            A = sprandn(m, m, dens) + I
            colind = rowvals(sparse(transpose(A)))
            order, segptr = JosephsonCircuits.groupstoredcolumns(colind, m)
            @test sort(order) == collect(1:length(colind))
            @test segptr[1] == 1 && segptr[end] == length(colind) + 1
            for j in 1:m
                @test all(colind[order[q]] == j
                    for q in segptr[j]:(segptr[j+1]-1))
            end
        end

        # a batch of systems whose rows and columns are orders of magnitude
        # apart: each comes out with a largest entry of one in every column
        # and none larger, and the solution of the scaled system, or of its
        # transpose, from the right-hand side scaled for it, unscales to one
        # of the original, or of its transpose
        n, nb, nrhs = 24, 3, 2
        A = sprandn(ComplexF64, n, n, 0.2) + I
        At = sparse(transpose(A))
        rowptr, colind = SparseArrays.getcolptr(At), rowvals(At)
        eq = JosephsonCircuits.planequilibration(rowptr, colind, n, nb, CPU())
        nzval = Matrix{ComplexF64}(undef, nnz(A), nb)
        Rs = [Diagonal(exp10.(range(6, -6, length = n))/k) for k in 1:nb]
        Ds = [Diagonal(exp10.(range(-6, 6, length = n))*k) for k in 1:nb]
        for k in 1:nb
            nzval[:,k] .= nonzeros(sparse(transpose(Rs[k]*A*Ds[k])))
        end
        B0 = randn(ComplexF64, n, nrhs)
        B = Array{ComplexF64}(undef, n, nrhs, nb)
        JosephsonCircuits.equilibrate!(nzval, eq, CPU())
        # the structure is compressed sparse row, so read as compressed
        # sparse column it is the transpose
        scaled(k) = sparse(transpose(SparseMatrixCSC(n, n, rowptr, colind,
            nzval[:,k])))
        for k in 1:nb
            M = scaled(k)
            @test all(j -> maximum(abs, M[:, j]) ≈ 1, 1:n)
            @test maximum(abs, M) <= 1 + 1e-12
        end
        X = Array{ComplexF64}(undef, n, nrhs, nb)
        for transposed in (false, true)
            op = transposed ? transpose : identity
            JosephsonCircuits.scalerighthandside!(B, B0, eq, CPU();
                transposed)
            for k in 1:nb
                X[:,:,k] .= sparse(op(scaled(k)))\B[:,:,k]
            end
            JosephsonCircuits.unscalesolution!(X, eq, CPU(); transposed)
            for k in 1:nb
                @test X[:,:,k] ≈ sparse(op(Rs[k]*A*Ds[k]))\B0
            end
        end

        # a row or a column of zeros is left alone rather than divided by
        # nothing
        Z = spzeros(ComplexF64, 3, 3)
        Z[1,1] = 2.0; Z[3,3] = 4.0
        Zt = sparse(transpose(Z))
        eqz = JosephsonCircuits.planequilibration(SparseArrays.getcolptr(Zt),
            rowvals(Zt), 3, 1, CPU())
        nz = reshape(collect(nonzeros(Zt)), :, 1)
        JosephsonCircuits.equilibrate!(nz, eqz, CPU())
        @test eqz.rowscale[:,1] == [2.0, 1.0, 4.0]
        @test eqz.scale[:,1] == [1.0, 1.0, 1.0]
    end

    @testset "a solve which misses its backward error is solved again" begin
        # the stand-in's batch gives every solution an error of 1e-6, which
        # the componentwise backward error measures as the host measures
        # it; each system is solved again on its own with matching, which
        # the stand-in solves exactly, and its solutions are the host's,
        # in both directions. When the matched solve misses too, the
        # frequencies are recorded with their backward errors and warned of
        JC = JosephsonCircuits
        psc, circuitdefs, sf, nl = buildcase((4,), (2*pi*5e9,), (6,))
        ws = 2*pi*collect(range(4.0e9, 6.0e9, length = 3))
        d = JC.hblinsolve(ws, psc, circuitdefs, sf; nonlinear = nl,
            debuglsys = true)
        lsys = d.lsys
        b = Matrix{ComplexF64}(d.bnm)
        spec = (full = true, rows = Int[])
        A = copy(lsys.Asparse)
        X = similar(b)
        m1(z) = abs(real(z)) + abs(imag(z))
        berr(M, x) = maximum(m1.(b - M*x)./(m1.(M)*m1.(x) .+ m1.(b)))
        try
            HOSTSWEEPERROR[] = 1e-6
            ds = JC.devicesolutions(lsys, b, ws, CPU(), spec, spec;
                factorization = JC.CUDSSFactorization())
            JC.solvebatch!(ds, 1)
            @test ds.record[] == JC.RefinementInfo(checked = 3,
                recovered = 3, unresolved = 0)
            @test isempty(ds.unresolved)
            @test ds.matched[].factorization.options.matching_alg ==
                JC.SWEEPMATCHING
            for i in eachindex(ws)
                JC.assemblesystemmatrix!(A, lsys, ws[i] .+ d.wpumpmodes)
                JC.forwardsolution!(X, ds, i)
                @test X ≈ A \ b rtol = 1e-12
                JC.adjointsolution!(X, ds, i)
                @test X ≈ sparse(transpose(A)) \ b rtol = 1e-12
            end
            JC.releasesweep!(ds)
            HOSTSWEEPMATCHEDERROR[] = 1e-6
            ds = JC.devicesolutions(lsys, b, ws, CPU(), spec, spec;
                factorization = JC.CUDSSFactorization())
            JC.solvebatch!(ds, 1)
            @test ds.record[] == JC.RefinementInfo(checked = 3,
                recovered = 3, unresolved = 3)
            @test first.(ds.unresolved) == ws
            # the solutions which miss are NaN, and the backward error
            # recorded is the larger of the two directions', each the
            # host's measure of the solution the stand-in made
            for (i, (_, e)) in enumerate(ds.unresolved)
                JC.assemblesystemmatrix!(A, lsys, ws[i] .+ d.wpumpmodes)
                At = sparse(transpose(A))
                JC.forwardsolution!(X, ds, i)
                @test all(isnan, X)
                JC.adjointsolution!(X, ds, i)
                @test all(isnan, X)
                ef, ea = berr(A, (1 + 1e-6)*(A \ b)), berr(At, (1 + 1e-6)*(At \ b))
                @test e ≈ max(ef, ea) rtol = 1e-6
                @test 1e-10 < e < 1e-5
            end
            @test_logs (:warn,) match_mode = :any JC.warnunresolved(
                ds.unresolved)
            JC.releasesweep!(ds)
            # the reproduction of review A, finding 1: errors by direction
            # and right-hand side. The adjoint direction passes in the
            # batch, and its matched solves, which miss, are not taken. The
            # forward one misses at the first right-hand side and the even
            # ones; the matched solves miss at the first by more and at the
            # odd ones: the batch's solve is kept at the odd ones after the
            # first, the matched at the even ones, and the first, which
            # neither brings within the tolerance, is NaN, the frequency
            # recorded with the error of the batch's solve there
            HOSTSWEEPCOLUMNERROR[] = (matched, transposed, j) ->
                !transposed ? (matched ? 1e-3 : 0.0) :
                j == 1 ? (matched ? 1e-3 : 1e-6) :
                matched == isodd(j) ? (matched ? 1e-4 : 1e-3) : 0.0
            ds = JC.devicesolutions(lsys, b, ws, CPU(), spec, spec;
                factorization = JC.CUDSSFactorization())
            JC.solvebatch!(ds, 1)
            @test ds.record[] == JC.RefinementInfo(checked = 3,
                recovered = 3, unresolved = 3)
            for (i, (w, e)) in enumerate(ds.unresolved)
                @test w == ws[i]
                JC.assemblesystemmatrix!(A, lsys, ws[i] .+ d.wpumpmodes)
                JC.forwardsolution!(X, ds, i)
                exact = A \ b
                @test all(isnan, X[:, 1])
                @test X[:, 2:end] ≈ exact[:, 2:end] rtol = 1e-12
                @test e ≈ berr(A, hcat((1 + 1e-6)*exact[:, 1], exact[:, 2:end])) rtol = 1e-6
                JC.adjointsolution!(X, ds, i)
                @test X ≈ sparse(transpose(A)) \ b rtol = 1e-12
            end
            JC.releasesweep!(ds)
        finally
            HOSTSWEEPERROR[] = 0.0
            HOSTSWEEPMATCHEDERROR[] = 0.0
            HOSTSWEEPCOLUMNERROR[] = nothing
        end
    end

    @testset "the backward error of a row whose sums overflow" begin
        # A = [1], x = 1e308 and b = 1.2e308, whose scale |A| |x| + |b|
        # passes the largest float, in both directions: the error of the
        # closed form |b - x|/(|x| + |b|) = 1/11, review A's finding 3; a
        # row with nothing stored and a zero right-hand side, whose
        # residual and scale are zero; and a = x = 1 + i, b = 0, where the
        # indicator is one half
        JC = JosephsonCircuits
        rowptr, colind = [1, 2], [1]
        eq = JC.planequilibration(rowptr, colind, 1, 1, CPU())
        error(a, x, b; transposed) = only(JC.backwarderrors!(zeros(1, 1),
            zeros(1), zeros(1), fill(ComplexF64(a), 1, 1), rowptr, colind, eq, colind,
            fill(ComplexF64(x), 1, 1, 1), fill(ComplexF64(b), 1, 1, 1), CPU();
            transposed))
        for transposed in (false, true)
            @test error(1, 1e308, 1.2e308; transposed) ≈ 1/11 rtol = 1e-14
            @test error(1 + im, 1 + im, 0; transposed) == 1/2
            @test only(JC.backwarderrors!(zeros(1, 1), zeros(1), zeros(1),
                zeros(ComplexF64, 0, 1), [1, 1], Int[], JC.planequilibration(
                [1, 1], Int[], 1, 1, CPU()), Int[], ones(ComplexF64, 1, 1, 1),
                zeros(ComplexF64, 1, 1, 1), CPU(); transposed)) == 0
        end
    end

    @testset "the backward error of a solution whose magnitude overflows" begin
        # x1 = 1e308(1 + i), whose |re| + |im| passes the largest float, and
        # a third row x2 - x3 = 1 which the solution x2 = x3 = 0 misses by
        # all of its right-hand side: its componentwise error is one, which
        # the infinite scale by row must not turn into zero
        JC = JosephsonCircuits
        rowptr, colind = [1, 2, 4, 6], [1, 2, 3, 2, 3]
        eq = JC.planequilibration(rowptr, colind, 3, 1, CPU())
        x1 = 1e308*(1 + im)
        X = reshape(ComplexF64[x1, 0, 0], 3, 1, 1)
        B = reshape(ComplexF64[x1, 0, 1], 3, 1, 1)
        nzval = reshape(ComplexF64[1, 1, 1, 1, -1], 5, 1)
        @test only(JC.backwarderrors!(zeros(3, 1), zeros(1), zeros(1), nzval,
            rowptr, colind, eq, colind, X, B, CPU())) == 1
    end

    @testset "the rows the backward error judges by row" begin
        # two systems of one pattern, x1 = 1 in the first row of each. In
        # the first, x2 + x3 = 0 and x2 - x3 = 0, whose exact x2 = x3 = 0
        # the solution reads as rounding, 1e-17 and -1e-17: the third row's
        # componentwise error is one, its error by row 1e-17, and it is
        # judged by row. In the second, x2 = 0 and x2 + 1e-12 x3 = 1e-16,
        # whose exact x3 = 1e-4 lies above the rounding and is read through
        # a coefficient whose product with it does not: the third row keeps
        # its componentwise error, 1/3 for x3 = 2e-4, and 0 for the exact x3
        JC = JosephsonCircuits
        rowptr, colind = [1, 2, 4, 6], [1, 2, 3, 2, 3]
        eq = JC.planequilibration(rowptr, colind, 3, 2, CPU())
        nzval = ComplexF64[1 1; 1 1; 1 0; 1 1; -1 1e-12]
        B = reshape(ComplexF64[1, 0, 0, 1, 0, 1e-16], 3, 1, 2)
        errors(x3) = JC.backwarderrors!(zeros(3, 2), zeros(2), zeros(2),
            nzval, rowptr, colind, eq, colind,
            reshape(ComplexF64[1, 1e-17, -1e-17, 1, 0, x3], 3, 1, 2), B, CPU())
        e = errors(2e-4)
        @test e[1] <= 1e-16
        @test e[2] ≈ 1/3 rtol = 1e-12
        @test errors(1e-4)[2] <= 1e-16
        # x1 = 1 and a x1 + x2 = 0, on the device's rows and the host's. With
        # a = 1e-17, below the rounding of the row's largest coefficient, the
        # residual is compared with that rounding, eps: an x2 off by 1e-14 of
        # itself is accepted, which its componentwise error, 5e-15, is not,
        # and one off by 1e-3 is not accepted. With a = 1e-12 the row keeps
        # its componentwise error
        function rowerrors(A, x, b)
            rowof, colind, values = findnz(sparse(transpose(A)))[[2, 1, 3]]
            n = length(x)
            rowptr = [searchsortedfirst(rowof, i) for i in 1:n+1]
            X, B = ComplexF64.(reshape(x, n, 1)), ComplexF64.(reshape(b, n, 1))
            device = only(JC.backwarderrors!(zeros(n, 1), zeros(1), zeros(1),
                reshape(ComplexF64.(values), :, 1), rowptr, colind,
                JC.planequilibration(rowptr, colind, n, 1, CPU()),
                rowof, reshape(X, n, 1, 1), reshape(B, n, 1, 1), CPU()))
            work = JC.checkplanes(ComplexF64, 1, n)
            C = SparseMatrixCSC{ComplexF64, Int}(A)
            JC.checkresidual!(work, C, nothing, X, B, false)
            return device, JC.floorerror(work, C, B, false)
        end
        for (a, d, expected) in ((1e-17, 1e-14, 1e-31/eps()), (1e-17, 1e-3, 1e-20/eps()),
                (1e-12, 1e-3, 1e-3/2.001))
            for e in rowerrors(sparse([1 0; a 1]), [1, -a*(1 + d)], [1, 0])
                @test e ≈ expected rtol = 0.05
            end
        end
        # on the host, whose system is not equilibrated, a flux x1 = 1 whose
        # equation has the coefficient 1e10, and the currents x2 and x3 of
        # a node between two inductors, which no other equation reads: at
        # 1e-9 they are within the rounding of the first equation, and
        # theirs are judged by row
        @test last(rowerrors(sparse([1e10 0 0; 0 1 1; 0 1 -1]), [1, 1e-9, -1e-9], [1e10, 0, 0])) <= 1e-18
    end

    @testset "the structured factors are held to the sweep's budget" begin
        # a network of eight nodes each coupled to every other, whose
        # factors' schedule is a large part of a sweep's memory: what a
        # sweep gives back, with the system it factorizes again with
        # matching made, is what its budget counts, the schedule once
        # for the batch and once for that system and the rest of the
        # factors for each; a budget of the arrays of three systems makes a
        # batch of three, one byte less a batch of two, each sized before
        # its first batch is made
        JC = JosephsonCircuits
        net = Any[(:p, 1, 0, Port(1; Z0 = 50.0))]
        for i in 1:8
            push!(net, (Symbol(:l, i), i, 0, Inductor(2e-9)))
            for j in i+1:8
                push!(net, (Symbol(:c, i, :_, j), i, j, Capacitor(1e-12)))
            end
        end
        ws = 2*pi*collect(range(1e9, 2e9; length = 8))
        d = hblinsolve(ws, Circuit(net); debuglsys = true, keyedarrays = false)
        lsys, b = d.lsys, Matrix{ComplexF64}(d.bnm)
        spec = (full = false, rows = [1])
        f = JC.StructuredLU.structuredfactorization(1; order = :dissection)
        sweep(budget) = JC.devicesolutions(lsys, b, ws, CPU(), spec;
            factorization = f, budget)
        bytes(arrays) = sum(sizeof, arrays; init = 0)
        ds = sweep(typemax(Int) ÷ 2)
        @test ds.nb == length(ws)
        # the system with matching, made from the values of the first
        # frequency in the batch's first slot
        A = copy(lsys.Asparse)
        JC.assemblesystemmatrix!(A, lsys, ws[1] .+ d.wpumpmodes)
        copyto!(view(ds.batch.nzval, :, 1), JC.SparseArrays.nonzeros(A))
        @test JC.matchedsystem!(ds, 1).factorization isa JC.StructuredSweep
        fixed, persystem = JC.sweepbytes(lsys, size(b, 2), spec, nothing,
            ds.nb, ds.factorbytes)
        @test ds.factorbytes.fixed > persystem
        # the pattern the structure reads is the caller's, on the host
        pattern = (JC.SparseArrays.getcolptr(lsys.Asparse), rowvals(lsys.Asparse))
        r = recordreleases(() -> JC.releasesweep!(ds))
        @test bytes(filter(x -> !any(p -> p === x, pattern), collect(keys(r)))) ==
            fixed + ds.nb*persystem
        for (budget, nb) in ((fixed + 3*persystem, 3),
                (fixed + 3*persystem - 1, 2))
            small = sweep(budget)
            @test small.nb == nb && !isnothing(small.factorization[])
            JC.releasesweep!(small)
        end
    end

    @testset "a sweep's matching is made on the backend from its scaled values" begin
        # the matching of the row blocks made on the backend from the qualities
        # of the candidate blocks of a system of the batch, assembled and scaled
        # as the factors take it and as the host sweep scales its first
        # frequency's, is the host's of the same values, for each
        # system of the batch of a coupled pair and of a lossy network; and
        # the system factorized again with its own matching takes it
        JC = JosephsonCircuits
        SL = JC.StructuredLU
        pair = Circuit(Any[(:c1, 1, 0, Capacitor(3.186070826668263e-14)),
            (:c2, 2, 0, Capacitor(2.0290902894841777e-13)),
            (:l3, 1, 2, Inductor(2.1372631965947095e-9)),
            (:l4, 2, 0, Inductor(4.387073380306363e-10)),
            (:k5, :l3, :l4, MutualInductor(-0.5)), (:p6, 1, 0, Port(1; Z0 = 50.0))])
        lossy = Circuit(Any[(:p1, 2, 0, Port(1; Z0 = 35.09012941243595)),
            (:p2, 3, 0, Port(2; Z0 = 6.051314286455148)),
            (:l1, 0, 1, Inductor(1.0334498396728075e-10)), (:r2, 1, 2, Resistor(219.53528978177386)),
            (:r3, 2, 3, Resistor(2588.662921005946)), (:l4, 3, 4, Inductor(4.114959541684339e-11)),
            (:l5, 3, 5, Inductor(1.3758414060821484e-7)), (:r6, 1, 6, Resistor(296.49037242734954)),
            (:c7, 6, 2, Capacitor(2.6202955220788514e-13)), (:c8, 4, 5, Capacitor(1.0889805762479679e-10)),
            (:c9, 4, 5, Capacitor(2.0088501649005885e-13)), (:l10, 1, 5, Inductor(2.3047672019380532e-7)),
            (:k11, :l5, :l10, MutualInductor(-0.7008777383599958)),
            (:k12, :l4, :l1, MutualInductor(-0.6487925333414079))])
        for (c, ws) in ((pair, [2.3184810021591496e10, 1.2768763116138579e11]),
                (lossy, [6.978572037323344e9, 2.350585984009833e10]))
            d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
            lsys, b = d.lsys, Matrix{ComplexF64}(d.bnm)
            f = JC.factorizationlayout(JC.linearizedfactorization(), Int(lsys.Nmodes); backend = CPU())
            ds = JC.devicesolutions(lsys, b, ws, CPU(), (full = true, rows = nothing); factorization = f)
            bt, st = ds.batch, ds.batch.structured
            JC.loadfrequencies!(ds, 1)
            JC.assemblesweep!(bt.nzval, bt.plan, ds.wsdev)
            p = st.pattern
            # the host sweep's matching reads the values scaled as the batch's
            first = SparseMatrixCSC(size(p)..., SparseArrays.getcolptr(p), rowvals(p), bt.nzval[:, 1])
            JC.equilibrate!(bt.nzval, bt.equil, CPU())
            E = SL.equilibratedmatrix(first)
            @test [SL.storedentry(E, q, j) for j in axes(first, 2) for q in nzrange(first, j)] ==
                bt.nzval[:, 1]
            matched(k) = SL.matchblocks(SparseMatrixCSC(size(p)..., SparseArrays.getcolptr(p),
                rowvals(p), bt.nzval[:, k]), st.original, st.input, st.layout;
                st.coupled)
            for k in eachindex(ws)
                @test JC.devicematching(bt, st, bt.nzval, k) == matched(k)
            end
            m = JC.matchedsystem!(ds, 2)
            plan = SL.symbolic(st.original, st.input, st.layout, f.m, f; roworder = matched(2),
                st.delayed)
            @test m.factorization.factors.schedule.rowperm ==
                SL.sweepschedule(p, st.input, st.layout, plan).rowperm
            # the first batch's matching: scaled, the diagonal blocks are
            # adequate and the plan keeps the identity; with the diagonal
            # entry of a node block removed it moves, and the plan and the
            # batch's factors are made again in it
            S = ds.factorization[]
            @test JC.matchsweep!(ds, S) === S && st.roworder == matched(1) == eachindex(st.roworder)
            if c === pair
                st.matched = false
                q = findfirst(i -> rowvals(p)[i] == 1, SparseArrays.nzrange(p, 1))
                bt.nzval[SparseArrays.nzrange(p, 1)[q], 1] = 0
                S = JC.matchsweep!(ds, S)
                @test st.roworder == matched(1) != eachindex(st.roworder)
                plan = SL.symbolic(st.original, st.input, st.layout, f.m, f; roworder = matched(1),
                    st.delayed)
                @test ds.factorization[] === S && S.factors.schedule.rowperm ==
                    SL.sweepschedule(p, st.input, st.layout, plan).rowperm
            end
            JC.releasesweep!(ds)
        end
    end

    @testset "each system a sweep factorizes again is matched by its own values" begin
        # two tanks whose node diagonals, 2/L - w^2 C with power-of-two
        # values, vanish at the second and at the third frequency: the
        # system factorized again for each is planned with the matching of
        # its own values, which moves the row of its own tank's node
        JC = JosephsonCircuits
        SL = JC.StructuredLU
        tank(i, s) = [("lc$i", "a", "t$i", Inductor(2.0^-29)),
            ("c$i", "t$i", "0", Capacitor(2.0^-30/s^2)), ("l$i", "t$i", "0", Inductor(2.0^-29))]
        c = Circuit(vcat(Any[("p1", "a", "0", Port(1; Z0 = 50.0))], tank(1, 2.0), tank(2, 4.0),
            Any[("co", "a", "o", Capacitor(2.0^-32)), ("p2", "o", "0", Port(2; Z0 = 50.0))]))
        ws = 2.0^30 .* [1.5, 2.0, 4.0]
        d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
        lsys, b = d.lsys, Matrix{ComplexF64}(d.bnm)
        f = JC.factorizationlayout(JC.linearizedfactorization(), Int(lsys.Nmodes); backend = CPU())
        ds = JC.devicesolutions(lsys, b, ws, CPU(), (full = true, rows = nothing); factorization = f)
        bt, st = ds.batch, ds.batch.structured
        JC.loadfrequencies!(ds, 1)
        JC.assemblesweep!(bt.nzval, bt.plan, ds.wsdev)
        JC.equilibrate!(bt.nzval, bt.equil, CPU())
        p = st.pattern
        matched(k) = SL.matchblocks(SparseMatrixCSC(size(p)..., SparseArrays.getcolptr(p),
            rowvals(p), bt.nzval[:, k]), st.original, st.input, st.layout;
            st.coupled)
        @test matched(2) != matched(3)
        for k in (2, 3)
            m = JC.matchedsystem!(ds, k)
            plan = SL.symbolic(st.original, st.input, st.layout, f.m, f; roworder = matched(k),
                st.delayed)
            @test m.factorization.factors.schedule.rowperm ==
                SL.sweepschedule(p, st.input, st.layout, plan).rowperm
        end
        JC.releasesweep!(ds)
    end

    @testset "a near singular coupled pair is matched by its inductance matrix" begin
        # two inductors coupled at k = 1 - 1e-12, whose current blocks, 5
        # and 6 after the four nodes, each pivot well on its own scale and
        # together eliminate to a pivot of cancellation, 1 - k^2 of the
        # second's diagonal: the matching judges the second by that pivot
        # and moves a row block to it, which the device's plan, in nested
        # dissection, needs, since it eliminates the pair before the node
        # block they join
        JC = JosephsonCircuits
        c = Circuit(Any[("Cg1", "1", "0", Capacitor(6.162606355297389e-15)),
            ("Cg2", "2", "0", Capacitor(1.6089615422595612e-14)),
            ("Cg3", "3", "0", Capacitor(6.749917958860556e-15)),
            ("Cg4", "4", "0", Capacitor(1.1279176646947363e-13)),
            ("L5", "1", "2", Inductor(6.028081055341102e-11)),
            ("L6", "2", "3", Inductor(6.02242672575288e-10)),
            ("L7", "2", "4", Inductor(8.811280363835277e-10)),
            ("L8", "1", "4", Inductor(1.0581805490144923e-10)),
            ("C9", "1", "4", Capacitor(1.2230784443959762e-13)),
            ("C10", "2", "0", Capacitor(2.6760842544701256e-15)),
            ("L11", "3", "2", Inductor(3.11080034067489e-10)),
            ("K12", "L6", "L11", MutualInductor(1 - 1e-12)),
            ("P13", "1", "0", Port(1; Z0 = 50.0))])
        ws = 2pi .* collect(range(5e9, 12e9, length = 33))
        d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
        f = JC.factorizationlayout(JC.StructuredLU.structuredfactorization(order = :dissection),
            Int(d.lsys.Nmodes); backend = CPU(), currents = [5, 6])
        ds = JC.devicesolutions(d.lsys, Matrix{ComplexF64}(d.bnm), ws, CPU(),
            (full = true, rows = nothing); factorization = f)
        bt, st = ds.batch, ds.batch.structured
        @test st.coupled[5] == 1 && st.coupled[6] < sqrt(eps())
        JC.loadfrequencies!(ds, 1)
        JC.assemblesweep!(bt.nzval, bt.plan, ds.wsdev)
        JC.equilibrate!(bt.nzval, bt.equil, CPU())
        @test JC.devicematching(bt, st, bt.nzval) != eachindex(st.roworder)
        JC.releasesweep!(ds)
    end

    @testset "a perfectly coupled pair keeps its rows" begin
        # inductors coupled at k = -1 and k = 1: their inductance matrices
        # are singular, the second current block's pivot zero in exact
        # arithmetic, and computed as zero or as rounding. The coupled rule
        # leaves such a block out, and the matching keeps its rows
        JC = JosephsonCircuits
        pairs = [Circuit(Any[("Cg1", "1", "0", Capacitor(2.844706761371376e-13)),
                ("Cg2", "2", "0", Capacitor(3.476214933868334e-13)),
                ("L3", "1", "2", Inductor(1.6256273065600769e-9)),
                ("L4", "1", "0", Inductor(1.9953699290539637e-9)),
                ("L5", "1", "0", Inductor(6.889659204993991e-10)),
                ("M6", "L4", "L5", MutualInductor(-1.0)),
                ("P7", "1", "0", Port(1; Z0 = 50.0))]),
            Circuit(Any[("Cg1", "1", "0", Capacitor(2.253212159824875e-13)),
                ("Cg2", "2", "0", Capacitor(2.8543519867206324e-14)),
                ("L3", "1", "2", Inductor(4.2326647226255427e-10)),
                ("L4", "2", "1", Inductor(7.79091016663325e-10)),
                ("M5", "L3", "L4", MutualInductor(1.0)),
                ("P6", "1", "0", Port(1; Z0 = 50.0)),
                ("P7", "2", "0", Port(2; Z0 = 50.0))])]
        ws = 2pi .* collect(range(2e9, 12e9, length = 9))
        for c in pairs
            d = hblinsolve(ws, c; debuglsys = true, keyedarrays = false)
            f = JC.factorizationlayout(JC.linearizedfactorization(), Int(d.lsys.Nmodes);
                backend = CPU(), currents = [3, 4])
            ds = JC.devicesolutions(d.lsys, Matrix{ComplexF64}(d.bnm), ws, CPU(),
                (full = true, rows = nothing); factorization = f)
            bt, st = ds.batch, ds.batch.structured
            @test !haskey(st.coupled, 4)
            JC.loadfrequencies!(ds, 1)
            JC.assemblesweep!(bt.nzval, bt.plan, ds.wsdev)
            JC.equilibrate!(bt.nzval, bt.equil, CPU())
            @test JC.devicematching(bt, st, bt.nzval) == eachindex(st.roworder)
            JC.releasesweep!(ds)
        end
    end

    @testset "the uniform batch cap and the batches of a sweep" begin
        # the batches of a sweep are as equal as they can be: the fewest of
        # at most the cap, never more systems than the sweep has
        @test JosephsonCircuits.evenbatch(101, 32) == 26
        @test JosephsonCircuits.evenbatch(41, 32) == 21
        @test JosephsonCircuits.evenbatch(16, 15) == 8
        @test JosephsonCircuits.evenbatch(64, 32) == 32
        @test JosephsonCircuits.evenbatch(5, 100) == 5
        @test JosephsonCircuits.evenbatch(7, 0) == 1
        # the chunks of a transient's conditions cover them in order, the
        # fewest of at most the cap, differing in size by at most one
        for n in (0, 1, 31, 32, 33, 40, 65, 100)
            chunks = JosephsonCircuits.uniformchunks(n)
            @test reduce(vcat, chunks; init = Int[]) == 1:n
            @test length(chunks) == cld(n, 32)
            @test isempty(chunks) || maximum(length, chunks) - minimum(length, chunks) <= 1
        end
        @test JosephsonCircuits.uniformchunks(40) == [1:20, 21:40]
    end
    @testset "the shift of the operating point contracted by the kernels" begin
        # the kernels of the device's contraction of the shift, on the host
        # backend, against the host's stamps of the shift assembled into the
        # system matrix, transpose(Z)*dA*X for each component
        JC = JosephsonCircuits
        circuit, defs = testchaincircuit()
        w = 2pi*5.0e9
        nl = hbnlsolve((w,), (8,), [(mode = (1,), port = 1, current = 2.0e-6)],
            circuit, defs; keyedarrays = false, returnoperatingpoint = true)
        op = nl.operatingpoint
        psc = JC.compile(circuit)
        nm = JC.numericmatrices(psc, defs; Nmodes = op.Nmodes)
        dF = JC.calcresidualsensitivity(op, psc, nm,
            [JC.componentindex(psc, n) for n in ("Lj1", "C2")])
        dx = JC.calcnodefluxsensitivity(op, dF)
        d = hblinsolve([2pi*4.6e9], circuit, defs; nonlinear = nl,
            Nmodulationharmonics = (2,), debuglsys = true)
        stamps = JC.calcoperatingpointstamps(op, d.lsys, dx)
        shift = JC.operatingpointshift(op, d.lsys, dx)
        n, nrhs = size(d.lsys.Asparse, 1), 2*d.Nmodes
        X = [sinpi(0.37*k + 0.11*r) + im*cospi(0.23*r - 0.05*k) for r in 1:n,
            k in 1:nrhs, b in 1:1]
        Z = [cospi(0.29*k + 0.07*r) - im*sinpi(0.13*r + 0.31*k) for r in 1:n,
            k in 1:nrhs, b in 1:1]
        out = zeros(ComplexF64, nrhs, nrhs, length(stamps), 1)
        JC.contractshift!(out, JC.DeviceOperatingPointShift(shift, nrhs,
            d.Nmodes, JC.CPU()), X, Z, JC.CPU())
        dA = copy(d.lsys.Asparse)
        for k in eachindex(stamps)
            nonzeros(dA) .= stamps[k]
            ref = transpose(Z[:, :, 1])*(dA*X[:, :, 1])
            @test norm(out[:, :, k, 1] - ref) <= 1e-12*norm(ref)
        end
    end
end
