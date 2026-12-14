# The same circuit under many drive conditions, stepped as one system:
# the states are matrices with the conditions as columns, every product
# and residual takes all columns in one call, the junction stiffness and
# the factorization are one per condition, by default KLU on the CPU and
# on a device the batched LU on a static pivot sequence, every condition
# in one launch, with the uniform cuDSS batch as the option and as the
# rescue of the conditions whose static pivots fail, and the Newton
# engine accepts and refreshes per column. The typical use of the transient is one circuit under many
# pumps or signals, so this is where a device earns its throughput: the
# launches of a step serve every condition. A single problem is a batch
# of one, on the same path.

"""
    transientproblem(problem::TransientProblem; sources)

The compiled circuit of `problem` under other `sources`, without
compiling again: the same matrices and augmentation, new bound drives.
The problems of one batch must drive the same targets in the same order,
which this gives when `sources` differ only in their waveforms.
"""
Base.@nospecializeinfer function transientproblem(p::TransientProblem; @nospecialize(sources))
    psc = p.circuit
    drives, injection, constantcurrent, balance = bindsources(psc, p.matrices.vvn, p.ports, p.portpositive, p.portnegative, length(p),
        p.subnetworks.connected.groups, sources)
    return TransientProblem(p; injection, drives, constantcurrent, balance)
end

# The problems of a batch share everything but their waveforms: the
# compiled circuit, the injection of the drives and the ports they drive,
# and the constant current of the sources no drive replaced, which is
# what the binding of the sources amounts to. A system depends on the
# problem through these alone, so a system built for one such problem
# serves the other, and a reuse keeps its system across them.
sharedcircuit(p::TransientProblem, q::TransientProblem) = q.circuit === p.circuit && q.matrices === p.matrices
function shareddrives(p::TransientProblem, q::TransientProblem)
    return q.injection == p.injection && length(q.drives) == length(p.drives) &&
        all(k -> q.drives[k].portindex == p.drives[k].portindex, eachindex(p.drives)) &&
        q.constantcurrent == p.constantcurrent
end
sharedsystem(p::TransientProblem, q::TransientProblem) = p === q || (sharedcircuit(p, q) && shareddrives(p, q))
function batchcompatible(problems)
    isempty(problems) && throw(ArgumentError("a batch needs at least one problem."))
    p = first(problems)
    for q in problems
        sharedcircuit(p, q) || throw(ArgumentError(
            "the problems of a batch must share one compiled circuit: build them with transientproblem(problem; sources)."))
        shareddrives(p, q) || throw(ArgumentError(
            "the problems of a batch must drive the same targets in the same order and leave the same sources constant; only the waveforms may differ."))
    end
    return p
end

"""
    TransientBatchSolution

Result of [`transientsolve`](@ref) on a vector of problems: the arrays of
a [`TransientSolution`](@ref) with the conditions as the trailing
dimension, `voltage[port, time, condition]`, `flux[state, time, condition]`,
`finalflux[state, condition]`, `phases[junction, stage, time, condition]`,
`stages[state, stage, time, condition]`; `problems` holds the batch. Indexing,
`solution[j]`, is the ordinary solution of condition `j`, a view of the
batch's arrays, on which the demodulation, the tangent, the adjoint and
the noise run as on any solution.

Each condition counts the Newton corrections, the factorizations and
the retries it takes on its own, since each converges and refreshes its
factorization on its own: `solution[j].stats` counts those of
condition `j` solved alone, whatever the batch it shares and however a
host batch is split across threads, and `stats` those of the condition
which needed the most. A condition the default batched LU of a device
moved to cuDSS has `recoveries` one and its `recoverystep` (see
[`BatchedLUFactorization`](@ref)), and `stats` counts the conditions
which moved, with the step of the first move.
"""
struct TransientBatchSolution
    problems::Vector{TransientProblem}
    method::AbstractTransientIntegrator
    dt::Float64
    times::Vector{Float64}
    # every array untyped, as in a `TransientSolution`, so that a batch is
    # one type whatever its backend and its record level, a range of its
    # conditions, a view of its arrays, is that type, and the responses
    # compile once
    voltage::Any
    incident::Any
    outgoing::Any
    phases::Any
    linewaves::Any
    history::Any
    flux::Any
    rate::Any
    stages::Any
    checkpoints::Any
    finalwaves::Any
    finalstates::Any
    initialflux::Any
    initialrate::Any
    finalflux::Any
    finalrate::Any
    blockstates::Any
    initialwaves::Any
    initialstates::Any
    initialdrive::Any
    initialgrid::Any
    # the counts of the condition which needed the most, and those of
    # every condition
    stats::NamedTuple
    conditionstats::Vector{NamedTuple}
end
Base.length(b::TransientBatchSolution) = length(b.problems)

# The arrays a solution and a batch hold alike, in the order of their
# fields, the checkpoints as their named tuple; a solution is built from a
# named tuple of them, so that no array lands in another's place.
const SOLUTIONARRAYS = (:voltage, :incident, :outgoing, :phases, :linewaves, :history, :flux,
    :rate, :stages, :checkpoints, :finalwaves, :finalstates, :initialflux, :initialrate, :finalflux, :finalrate,
    :blockstates, :initialwaves, :initialstates, :initialdrive, :initialgrid)
TransientSolution(problem, method, dt, times, arrays::NamedTuple, stats) =
    TransientSolution(problem, method, dt, times, values(arrays[SOLUTIONARRAYS])..., stats)
TransientBatchSolution(problems, method, dt, times, arrays::NamedTuple, conditionstats::AbstractVector) =
    TransientBatchSolution(problems, method, dt, times, values(arrays[SOLUTIONARRAYS])..., mergebatchstats(conditionstats),
        Vector{NamedTuple}(conditionstats))

# the arrays of a solution or a batch, each mapped by `f`, and the
# checkpoints' each (see `mapcheckpoints`), by name
solutionarrays(f, s) = NamedTuple{SOLUTIONARRAYS}(map(k -> k === :checkpoints ? mapcheckpoints(f, s.checkpoints) :
    f(getfield(s, k)), SOLUTIONARRAYS))

# a range of conditions is a batch of views, so that the noise can tile
# the conditions of a batch within its memory
function Base.getindex(b::TransientBatchSolution, js::AbstractVector{<:Integer})
    all(j -> 1 <= j <= length(b), js) || throw(BoundsError(b, js))
    slice = a -> isnothing(a) ? nothing : selectdim(a, ndims(a), js)
    return TransientBatchSolution(b.problems[js], b.method, b.dt, b.times, solutionarrays(slice, b), b.conditionstats[js])
end
# a condition is a solution of views, its first and last states vectors of
# their own, and its own counts
function Base.getindex(b::TransientBatchSolution, j::Integer)
    1 <= j <= length(b) || throw(BoundsError(b, j))
    slice = a -> isnothing(a) ? nothing : selectdim(a, ndims(a), j)
    states = (; initialflux = copy(view(b.initialflux, :, j)), initialrate = copy(view(b.initialrate, :, j)),
        finalflux = copy(view(b.finalflux, :, j)), finalrate = copy(view(b.finalrate, :, j)))
    return TransientSolution(b.problems[j], b.method, b.dt, b.times, merge(solutionarrays(slice, b), states),
        b.conditionstats[j])
end

# The factorizations of a batch of stage matrices, one per
# condition on one pattern: on the CPU a complex matrix and a sparse
# factorization (KLU by default) per condition, on a device one complex
# value matrix with a column per condition and the uniform cuDSS batch
# over it, in even chunks of at most `UNIFORMBATCHLIMIT` conditions
# (`uniformchunks`). The batched LU's batch is a `StaticBatchFactor`
# instead, on either backend, and on a device its moved conditions take a
# cuDSS batch of this kind.
# `batchsolve!` applies every factorization to its column of a right
# hand side matrix. A device chunk's sweep holds the solution and right
# hand side arrays of its conditions, a column each, allocated when it is
# built; the host has no chunks.
struct SparseBatchFactor{J, F, S, I} <: AbstractBatchFactor
    ncolumns::Int
    jacobians::J
    factors::F
    scratch::S
    chunks::Vector{UnitRange{Int}}
    rowptr::I
    colind::I
end

batchfactor(sys::TransientSystem, ncolumns::Int) = stagebatchfactor(sys, ncolumns, ComplexF64)

# the factorizations of a batch of the complex stage matrix at `mu`, of
# element type `T`
function stagebatchfactor(sys::TransientSystem, ncolumns::Int, ::Type{T}) where {T}
    sys.factorization isa BatchedLUFactorization && return staticbatchfactor(sys, ncolumns, T)
    sys.backend isa CPU || return cudssbatchfactor(sys, ncolumns, T)
    pattern = sys.collocation.cjacobian
    nnzj = nnz(sys.jacobian)
    jacobians = [SparseMatrixCSC(size(pattern)..., SparseArrays.getcolptr(pattern), rowvals(pattern),
        zeros(T, nnzj)) for _ in 1:ncolumns]
    # the assembly scratch belongs to the factor, not to the system,
    # so that several batches of one circuit may step at once
    return SparseBatchFactor(ncolumns, jacobians, Vector{Any}(nothing, ncolumns),
        zeros(Float64, nnzj), UnitRange{Int}[], nothing, nothing)
end

# the uniform cuDSS batches of `ncolumns` conditions on a device, with
# values of type `T`, which the batched LU's moved conditions take too
function cudssbatchfactor(sys::TransientSystem, ncolumns::Int, ::Type{T} = ComplexF64) where {T}
    backend = sys.backend
    chunks = uniformchunks(ncolumns)
    nzval = backendzeros(backend, T, nnz(sys.jacobian), ncolumns)
    A = sys.collocation.cjacobian
    rowptr = tobackend(backend, convert(Vector{Int32}, rowpointer(A)))
    colind = tobackend(backend, convert(Vector{Int32}, columnindices(A)))
    return SparseBatchFactor(ncolumns, nzval, Vector{Any}(nothing, length(chunks)), nothing, chunks, rowptr, colind)
end

# the solution and right hand side arrays of a device sweep over the
# conditions `chunk`, which it keeps
sweeparrays(bf::SparseBatchFactor, sys::TransientSystem, chunk) =
    ntuple(_ -> backendzeros(sys.backend, eltype(bf.jacobians), size(sys.jacobian, 1), 1, length(chunk)), 2)

# The stage matrices at the stage phases of the columns of `columns`, a
# host mask, or of every column with `nothing`, assembled per column by
# the plan from the mean cosine of the two stages, and factorized, or
# refactorized on the analyses of the first time, and factorized anew by a
# method without an in place refactorization (QR). On the host only the
# columns asked for are factorized. A device batch refactorizes a whole
# chunk of the uniform batch at once, so the other columns of a chunk
# with one asked for keep the values of their last assembly and are
# refactorized to the factors they had; a chunk with none is left alone.
# A column's factor therefore depends on its own refreshes alone. With
# `fresh` the factorizations are new ones, their pivots chosen at these
# values rather than kept from the first; on the host a new one takes the
# fill reducing ordering the system chose for the pattern.
function batchjacobian!(bf::SparseBatchFactor, sys::TransientSystem, phi, cosphi, dwork, columns = nothing;
        fresh::Bool = false)
    isnothing(columns) || any(columns) || return bf
    g = sys.collocation
    stagecosines!(cosphi, sys, phi, dwork)
    ncolumns = size(cosphi, 2)
    asked = j -> isnothing(columns) || columns[j]
    if sys.backend isa CPU
        for j in 1:ncolumns
            asked(j) || continue
            assemblerealjacobian!(bf.scratch, sys.plan, view(cosphi, :, j))
            columnfactorize!(bf, sys, j, bf.scratch; fresh)
        end
        return bf
    end
    askedcolumns = map(asked, 1:ncolumns)
    stagevalues!(bf.jacobians, sys, nothing, cosphi, dwork, askedcolumns)
    return factorvalues!(bf, sys, askedcolumns; fresh)
end

# the factorization of a device batch's values, which `stagevalues!`
# writes, in the columns `asked`
factorvalues!(bf::SparseBatchFactor, sys::TransientSystem, asked; fresh::Bool = false) =
    chunkfactorize!(bf, sys, asked, solverkwargs(sys.factorization); fresh)

# The stage matrix of the host column `j` from the plan's assembly
# `scratch` of its real Jacobian, and its factorization, refactorized on
# the analysis of the first unless `fresh`, and anew by a method without
# an in place refactorization.
function columnfactorize!(bf::SparseBatchFactor, sys::TransientSystem, j::Int, scratch; fresh::Bool = false)
    g = sys.collocation
    A = bf.jacobians[j]
    stagematrixvalues!(nonzeros(A), scratch, g)
    F = bf.factors[j]
    refreshed = (fresh || isnothing(F)) ? nothing : refactorize!(sys.factorization, F, A)
    bf.factors[j] = isnothing(refreshed) ? freshfactorization!(g.ordering, sys.factorization, A) : refreshed
    return bf
end
stagematrixvalues!(values::AbstractVecOrMat{<:Complex}, scratch, g::Collocation) =
    (values .= scratch .+ im .* g.imvals .+ g.rationalvals)

# The chunks of a device batch with a column of `asked` factorized from
# the batch's values with the cuDSS options `kwargs`: by a sweep made the
# first time, or anew with `fresh`, and refactorized otherwise.
function chunkfactorize!(bf::SparseBatchFactor, sys::TransientSystem, asked::AbstractVector{Bool}, kwargs; fresh::Bool = false)
    nzval = bf.jacobians
    for (c, chunk) in enumerate(bf.chunks)
        any(j -> asked[j], chunk) || continue
        if fresh || isnothing(bf.factors[c])
            bf.factors[c] = _cudss_sweep(bf.rowptr, bf.colind, nzval[:, chunk], sweeparrays(bf, sys, chunk)...; kwargs...)
        else
            copyto!(bf.factors[c].nzval, view(nzval, :, chunk))
        end
        _cudss_sweeprefactorize!(bf.factors[c]; check = false)
    end
    return bf
end

# the mean of the junctions' slopes at the stage phases `phi`, `(nj, N,
# s)`, of each condition into `cosphi`, `(nj, N)`, which the frozen stage
# matrix takes
function stagecosines!(cosphi, sys::TransientSystem, phi, dwork)
    r = sys.relations
    fill!(cosphi, 0)
    for i in axes(phi, 3)
        if allsinusoidal(r)
            cosphi .+= cos.(stage(phi, i))
        else
            derivativeinto!(dwork, r, stage(phi, i))
            cosphi .+= dwork
        end
    end
    cosphi ./= size(phi, 3)
    return cosphi
end

# The stage values of the conditions marked in the host mask `asked` on
# a device, a column each of `nzval` in the stored order of the device's
# pattern, from their mean slopes `cosphi`, or with `phi` first those of
# its stage phases: every asked condition's assembly launched, then one
# synchronization.
function stagevalues!(nzval, sys::TransientSystem, phi, cosphi, dwork, asked)
    isnothing(phi) || stagecosines!(cosphi, sys, phi, dwork)
    g = sys.collocation
    if sys.backend isa CPU
        scratch = zeros(Float64, nnz(sys.jacobian))
        for j in eachindex(asked)
            asked[j] || continue
            assemblerealjacobian!(scratch, sys.plan, view(cosphi, :, j))
            stagematrixvalues!(view(nzval, :, j), scratch, g)
        end
        return nzval
    end
    for j in eachindex(asked)
        asked[j] || continue
        assemblerealjacobian!(nonzeros(sys.jacobian), sys.plan, view(cosphi, :, j); synchronize = false)
        stagematrixvalues!(view(nzval, :, j), nonzeros(sys.jacobian), g)
    end
    KernelAbstractions.synchronize(sys.backend)
    return nzval
end

# the solve of the columns `first:first + nrhs - 1` of `R` into `Z` by a
# condition's factor, which the batch holds untyped: the views are taken
# past the dynamic call, where their types are known, so that the call
# boxes none of them
function solvecolumns!(Z, factor, R, first::Int, nrhs::Int)
    block = first:first + nrhs - 1
    matrixsolve!(view(Z, :, block), factor, view(R, :, block))
    return nothing
end

# the solve of every condition's block of right hand sides: the columns
# of `R` are `nrhs` per condition, condition after condition
function batchsolve!(Z::AbstractMatrix, bf::SparseBatchFactor, R::AbstractMatrix)
    n = size(R, 1)
    nrhs = size(R, 2) ÷ bf.ncolumns
    if isempty(bf.chunks)
        for j in 1:bf.ncolumns
            solvecolumns!(Z, bf.factors[j], R, (j - 1)*nrhs + 1, nrhs)
        end
        return Z
    end
    R3, Z3 = reshape(R, n, nrhs, :), reshape(Z, n, nrhs, :)
    for (c, chunk) in enumerate(bf.chunks)
        S = bf.factors[c]
        S.B .= view(R3, :, :, chunk)
        _cudss_sweepapply!(S, S.X, S.B)
        view(Z3, :, :, chunk) .= S.X
    end
    return Z
end

# The stage transform on a batch: the correction `[J*]^{-1} r` of a real
# stage pair `r` through the complex solve of every condition, `r̃ = Tinv r`,
# `z = S^{-1} r̃_1` and `d = T (z, conj z)`, which is real, on a device
# both stages of `d` in one kernel, and the batched LU's in its solve's
# launch (see `statictransform!`), the conditions it has moved to cuDSS
# solved by cuDSS after it (see `rescuetransform!`). The batched LU's
# launch skips the conditions whose entry of the device vector `skip`,
# where given, is nonzero.
function batchtransform!(d, r, bf::AbstractBatchFactor, tab::LobattoCoefficients, rc, zc; skip = nothing)
    if bf isa StaticBatchFactor && !(d isa Array)
        statictransform!(d, r, bf, tab, rc, zc; skip)
        isnothing(bf.rescue) || Base.invokelatest(rescuetransform!, bf.rescue, d, r, tab)
        return d
    end
    rc .= tab.tinv11 .* stage(r, 1) .+ tab.tinv12 .* stage(r, 2)
    batchsolve!(zc, bf, rc)
    if d isa Array
        stage(d, 1) .= 2 .* real.(tab.t11 .* zc)
        stage(d, 2) .= 2 .* real.(tab.t21 .* zc)
    else
        launch(stagerealkernel!(KernelAbstractions.get_backend(d), 64), d, zc, tab.t11, tab.t21; ndrange = size(zc))
    end
    return d
end

# the real stage pair `2 Re(t_i z)` of every row and column of `z`
@kernel function stagerealkernel!(d, @Const(z), t1, t2)
    i, j = @index(Global, NTuple)
    @inbounds begin
        zij = z[i, j]
        d[i, j, 1] = 2*real(t1*zij)
        d[i, j, 2] = 2*real(t2*zij)
    end
end

# the junction Jacobian of every condition applied to its block of
# directions: `d` has `ncolumns` columns per condition, `phi` the phases
# of one stage as `(nj, N)`, and `work` is `(nj, size(d, 2))`
function batchjunctionproduct!(y, sys::TransientSystem, phi, d, work, dwork)
    nj, N = size(phi)
    stepmul!(work, sys.RJ, d)
    # the columns per condition, written out rather than left to a colon:
    # a circuit with no junctions has none of the rows the colon divides
    # by, which Julia 1.11 will not reshape
    ncolumns = div(size(work, 2), N)
    r = sys.relations
    if allsinusoidal(r) && work isa Array
        # on the host a loop, without the reshaped arrays
        lmolj = sys.lmolj
        @inbounds for c in 1:N, col in 1:ncolumns, k in 1:nj
            work[k, (c - 1)*ncolumns + col] *= lmolj[k]*cos(phi[k, c])
        end
    elseif allsinusoidal(r)
        reshape(work, nj, ncolumns, N) .*= sys.lmolj .* cos.(reshape(phi, nj, 1, N))
    else
        derivativeinto!(dwork, r, phi)
        reshape(work, nj, ncolumns, N) .*= sys.lmolj .* reshape(dwork, nj, 1, N)
    end
    stepmul!(y, sys.RJt, work)
    return y
end

# the work of the rational blocks, declared ahead of the residual, which
# takes it or nothing unspecialized
abstract type AbstractRationalWork end

# The factorizations of a batch's stages' matrices (see `StagePlan`),
# which the tangent and the adjoint solve at each step, one per condition:
# on the host a matrix on the plan's pattern and its factorization per
# condition, on a device one value matrix with a column per condition and,
# where the response asks for the batched LU (`batched`), its batch over
# every condition of a run of steps (`steps`, see `stagefactorsteps!`),
# else the uniform cuDSS batch over it, in even chunks of at most
# `UNIFORMBATCHLIMIT` conditions (`uniformchunks`), of the matrix for the
# tangent and of its transpose for the adjoint;
# `gather` assembles the orientation the factorization reads, and a device
# chunk's sweep holds the solution and right hand side arrays of its
# `nrhs` columns per condition. A response's first step pivots afresh at
# its own values, on the analysis the factorization holds, and its later
# steps refactorize, so that a response depends on its record alone and
# not on what the workspace solved before; a device's refactorization
# reuses its analysis alone; the batched LU takes the system's static
# sequence and moves a condition whose pivot fails to cuDSS (see
# `stagefactorsteps!`). A constant matrix, without junctions or
# converted outputs, is factorized at the first step alone. `stiffness`
# holds the junctions' stiffness at every stage, `(s nj, N)`, `derivative`
# one stage's derivative of their relations, `(nj, N)`, `weights` the
# blocks' output terms' weights at every stage, and `X` and `Y` on the
# host a condition's stacked right hand sides and their solution, and on
# the batched LU every condition's, `rhs` and `sol`, `(s n, nrhs N)`, and
# a step's stage phases, `phi`, `(nj, N, s)`.
struct StageFactor{G, D, W, V}
    ncolumns::Int
    nrhs::Int
    adjoint::Bool
    batched::Bool
    gather::G
    matrices::Vector{SparseMatrixCSC{Float64, Int}}
    values::V
    factors::Vector{Any}
    chunks::Vector{UnitRange{Int}}
    stiffness::D
    derivative::D
    weights::W
    X::Matrix{Float64}
    Y::Matrix{Float64}
    rhs::V
    sol::V
    fresh::Base.RefValue{Bool}
    steps::Base.RefValue{UnitRange{Int}}
    phi::V
end

function stagefactor(sys::TransientSystem, ncolumns::Int, nrhs::Int; adjoint::Bool, batched::Bool = false)
    plan = stageplan!(sys)
    backend = sys.backend
    ns = plan.nstages
    n2, nnz2 = ns*plan.n, nnz(plan.pattern)
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    stiffness, derivative, weights = allocate(ns*plan.nj, ncolumns), allocate(plan.nj, ncolumns), allocate(ns*plan.nterms)
    if backend isa CPU
        colptr, rowval = SparseArrays.getcolptr(plan.pattern), rowvals(plan.pattern)
        matrices = [SparseMatrixCSC(n2, n2, colptr, rowval, zeros(nnz2)) for _ in 1:ncolumns]
        return StageFactor(ncolumns, nrhs, adjoint, false, plan.natural, matrices, zeros(0, 0), Vector{Any}(nothing, ncolumns),
            UnitRange{Int}[], stiffness, derivative, weights, zeros(n2, nrhs), zeros(n2, nrhs), zeros(0, 0), zeros(0, 0),
            Ref(true), Ref(1:0), zeros(0, 0))
    end
    gather = adjoint ? plan.natural : plan.transposed
    if batched
        return StageFactor(ncolumns, nrhs, adjoint, true, gather, SparseMatrixCSC{Float64, Int}[], allocate(nnz2, ncolumns),
            Any[nothing], UnitRange{Int}[], stiffness, derivative, weights, zeros(0, 0), zeros(0, 0),
            allocate(n2, nrhs*ncolumns), allocate(n2, nrhs*ncolumns), Ref(true), Ref(1:0), allocate(plan.nj*ncolumns, ns))
    end
    chunks = uniformchunks(ncolumns)
    return StageFactor(ncolumns, nrhs, adjoint, false, gather, SparseMatrixCSC{Float64, Int}[], allocate(nnz2, ncolumns),
        Vector{Any}(nothing, length(chunks)), chunks, stiffness, derivative, weights, zeros(0, 0), zeros(0, 0),
        allocate(0, 0), allocate(0, 0), Ref(true), Ref(1:0), allocate(0, 0))
end

# the solution and right hand side arrays of a device sweep over the
# conditions `chunk`, which it keeps
function stagesweeparrays(sf::StageFactor, sys::TransientSystem, chunk)
    plan = stageplan!(sys)
    return ntuple(_ -> backendzeros(sys.backend, Float64, plan.nstages*plan.n, sf.nrhs, length(chunk)), 2)
end

# the value of stored entry `e` of condition `j`'s matrix from a gather
# (see `StageGather`), the junctions' stiffness and the output terms'
# weights, summed in the gather's order, on the host and on a device alike
@inline function stagevalue(base, jptr, jrow, jcoef, stiffness, bptr, brow, bval, weights, e, j)
    @inbounds begin
        v = base[e]
        for c in Int(jptr[e]):Int(jptr[e + 1]) - 1
            v += jcoef[c]*stiffness[Int(jrow[c]), j]
        end
        for c in Int(bptr[e]):Int(bptr[e + 1]) - 1
            v += bval[c]*weights[Int(brow[c])]
        end
    end
    return v
end

# one work item per stored entry and condition
@kernel function stageassemblykernel!(values, @Const(base), @Const(jptr), @Const(jrow), @Const(jcoef), @Const(stiffness),
        @Const(bptr), @Const(brow), @Const(bval), @Const(weights))
    e, j = @index(Global, NTuple)
    @inbounds values[e, j] = stagevalue(base, jptr, jrow, jcoef, stiffness, bptr, brow, bval, weights, e, j)
end

# Every condition's matrix at its recorded stage phases `phi`, `(nj, N,
# 2)`, with the blocks' output terms at the step's weights `weights`, or
# nothing without blocks, factorized: pivoted afresh at a response's
# first step, refactorized at the steps after, and factorized anew where
# the method cannot do either in place. The batched LU factorizes runs of
# steps instead (see `stagefactorsteps!`).
function stagefactor!(sf::StageFactor, sys::TransientSystem, phi, weights)
    plan = stageplan!(sys)
    fresh = sf.fresh[]
    sf.fresh[] = false
    plan.constant && !fresh && return sf
    stagestiffness!(sf, sys, phi, weights)
    g = sf.gather
    if sys.backend isa CPU
        for j in 1:sf.ncolumns
            A = sf.matrices[j]
            vals = nonzeros(A)
            for e in eachindex(vals)
                vals[e] = stagevalue(g.base, g.jptr, g.jrow, g.jcoef, sf.stiffness, g.bptr, g.brow, g.bval, sf.weights, e, j)
            end
            F = sf.factors[j]
            fact = pivotingfactorization(sys)
            refreshed = isnothing(F) ? nothing : fresh ? pivotafresh!(F, fact, A) : refactorize!(fact, F, A)
            sf.factors[j] = isnothing(refreshed) ? freshfactorization!(plan.ordering, fact, A) : refreshed
        end
        return sf
    end
    stageassemble!(sf.values, sf, sys)
    for (c, chunk) in enumerate(sf.chunks)
        if isnothing(sf.factors[c])
            sf.factors[c] = _cudss_sweep(g.colptr, g.rowval, sf.values[:, chunk], stagesweeparrays(sf, sys, chunk)...;
                solverkwargs(pivotingfactorization(sys))...)
        else
            copyto!(sf.factors[c].nzval, view(sf.values, :, chunk))
        end
        _cudss_sweeprefactorize!(sf.factors[c]; check = false)
    end
    return sf
end

# each stage's stiffness at the stage phases `phi`, `(nj, N, s)`, the
# relation's derivative taken into a whole array, which a device's
# relation reads by index, and scaled into the stage's rows, and the
# blocks' output terms' weights `weights` where given
function stagestiffness!(sf::StageFactor, sys::TransientSystem, phi, weights)
    nj = stageplan!(sys).nj
    for i in axes(phi, 3)
        derivativeinto!(sf.derivative, sys.relations, view(phi, :, :, i))
        view(sf.stiffness, (i - 1)*nj + 1:i*nj, :) .= sys.lmolj .* sf.derivative
    end
    isnothing(weights) || copyto!(sf.weights, weights)
    return sf
end

# every condition's matrix on a device assembled into `values`, a column
# each, from the stiffness and the weights the factor holds
function stageassemble!(values, sf::StageFactor, sys::TransientSystem)
    sys.backend isa CPU && throw(ArgumentError("the stage assembly kernel runs on a device only"))
    g = sf.gather
    stageassemblykernel!(sys.backend, 64)(values, g.base, g.jptr, g.jrow, g.jcoef, sf.stiffness, g.bptr, g.brow, g.bval,
        sf.weights; ndrange = size(values))
    return values
end

# The batched LU of the matrices of a run of steps from `k`, forward for
# the tangent and backward for the adjoint, within the window's `steps`,
# the one the gather lays out by row (the tangent's, the adjoint's
# transpose): each step's matrices assembled from its recorded phases
# (`window.phases!`) and the blocks' output terms at its weights
# (`weights(s)`, or nothing without blocks) into consecutive blocks of
# the conditions' columns, and factorized together, unless the factors
# hold step `k` already, at time `t`. The runs are as long as the batch the plan was sized
# for (see `planstagefactor!`), so that the steps' factorizations fill the
# device though the solves go step by step. The static sequence is the
# system's (see `stagestaticplan!`). A
# condition whose pivot fails moves to cuDSS for the rest of the
# response, its later matrices factorized by cuDSS at each step's solve
# (see `stagerescue!`), so that a response depends on its record alone;
# without CUDSS.jl the failure is the step's error. A constant matrix is
# factorized at the first step alone. Whether a run was factorized is
# returned.
function stagefactorsteps!(sf::StageFactor, sys::TransientSystem, window, k::Int, weights, t::Float64)
    plan = stageplan!(sys)
    fresh = sf.fresh[]
    k in sf.steps[] && return false
    plan.constant && !fresh && return false
    sf.fresh[] = false
    N = sf.ncolumns
    phi = reshape(sf.phi, plan.nj, N, plan.nstages)
    isnothing(sf.factors[1]) && planstagefactor!(sf, sys)
    bf = sf.factors[1]::StaticBatchFactor
    fresh && (bf.moved = Int[]; bf.rescue = nothing)
    ahead = plan.constant ? 1 : bf.ncolumns ÷ N
    run::UnitRange{Int} = sf.adjoint ? (max(first(window.steps), k - ahead + 1):k) : (k:min(last(window.steps), k + ahead - 1))
    for (b, s) in enumerate(run)
        window.phases!(phi, s)
        stagestiffness!(sf, sys, phi, isnothing(weights) ? nothing : weights(s))
        stageassemble!(view(bf.values, :, (b - 1)*N + 1:b*N), sf, sys)
    end
    conds = Int[c for c in 1:length(run)*N if !insorted(mod1(c, N), bf.moved)]
    try
        staticfactorize!(bf, sys.backend, conds)
    catch e
        e isa StaticPivotError || rethrow()
        moved = sort!(union(bf.moved, mod1.(e.conditions, N)))
        cudssloaded() || throw(TransientStepError(k, t, moved, :pivot))
        stagerescue!(bf, sf, sys, moved)
        staticfactorize!(bf, sys.backend, filter(c -> !insorted(mod1(c, N), moved), conds))
    end
    sf.steps[] = run
    return true
end

# The batch of a response's stage pair on the system's static sequence
# for its orientation, kept as its factorization: `columns` matrices, by
# default every condition of as many steps as fill the device's
# multiprocessors, a block each (see `staticfactorlaunch!`), within
# `budget` bytes of factors, and at least one step.
function planstagefactor!(sf::StageFactor, sys::TransientSystem; budget::Integer = 2^30, columns = nothing)
    P = stagestaticplan!(sf, sys)
    processors = Int(levelprocessors(sys.backend))
    N = sf.ncolumns
    each = staticbatchbytes(P, sys.backend, Float64, size(sf.values, 1))
    steps = stageplan!(sys).constant ? 1 : max(min(cld(processors, N), budget ÷ (N*each)), 1)
    bf = staticbatchfactor(P, sys.backend, Float64, size(sf.values, 1), something(columns, steps*N))
    sf.factors[1] = bf
    return bf
end

# The static plan of the stages' matrix in the orientation of the
# response's gather, which lays it out by row, the tangent's matrix or
# the adjoint's transpose, chosen once for the system as the stepping
# plan is (see `staticluplan`): from the matrix with every junction at
# zero phase and the blocks' converted outputs at zero weight, assembled
# on the backend and read once, and kept for every response after, so
# that a response depends on its record alone. The choice reads values,
# a host KLU of one matrix at the system's first response: a static
# sequence from the pattern alone takes the stages of a node in the
# order of the pattern, whose diagonal pivots the stage coupling of the
# capacitance, `(A^-1)^2 C/h^2`, leaves small.
function stagestaticplan!(sf::StageFactor, sys::TransientSystem)
    plans = stageplan!(sys).staticplans
    k = sf.adjoint ? 2 : 1
    isnothing(plans[k]) || return plans[k]::StaticLUPlan{Vector{Int32}}
    st = stageplan!(sys)
    g = sf.gather
    stagestiffness!(sf, sys, fill!(similar(sf.phi, st.nj, sf.ncolumns, st.nstages), 0), fill!(similar(sf.weights), 0))
    vals0 = Array(view(stageassemble!(sf.values, sf, sys), :, 1))
    colptr, rowval = Array(g.colptr), Array(g.rowval)
    arow = Vector{Int}(undef, length(rowval))
    for i in 1:length(colptr) - 1
        arow[colptr[i]:colptr[i + 1] - 1] .= i
    end
    plans[k] = staticluplan(length(colptr) - 1, arow, Vector{Int}(rowval), vals0; most = Int(levelprocessors(sys.backend)))
    return plans[k]::StaticLUPlan{Vector{Int32}}
end

# The conditions `moved` of a response's batched LU moved to cuDSS, a
# uniform batch over them in even chunks of at most `UNIFORMBATCHLIMIT`
# conditions (`uniformchunks`), on the gather's
# pattern, made anew when they change: their matrices are gathered from
# the batch's values and factorized at each step's solve (see
# `stagerescuesolve!`), the batch they replace read first (`checkfactors`).
function stagerescue!(bf::StaticBatchFactor, sf::StageFactor, sys::TransientSystem, moved::Vector{Int})
    moved == bf.moved && return bf
    checkfactors(bf)
    g, m = sf.gather, length(moved)
    chunks = uniformchunks(m)
    values = backendzeros(sys.backend, Float64, size(bf.values, 1), m)
    bf.moved = moved
    bf.rescue = (; factor = SparseBatchFactor(m, values, Vector{Any}(nothing, length(chunks)), nothing, chunks, g.colptr,
        g.rowval), cols = tobackend(sys.backend, moved), conds = moved)
    return bf
end

# The moved conditions' solves of block `b` of the run the batch holds:
# their matrices gathered from the batch's values, factorized by their
# cuDSS batch (a sweep made the first time, refactorized after), and
# their right hand sides, the `nrhs` columns of each in `B`, `(s n, nrhs,
# N)`, solved into `X` alike.
function stagerescuesolve!(X, B, bf::StaticBatchFactor, sf::StageFactor, sys::TransientSystem, b::Int)
    R = bf.rescue
    F = R.factor
    N = sf.ncolumns
    gathercolumnskernel!(sys.backend, 64)(F.jacobians, view(bf.values, :, b*N + 1:(b + 1)*N), R.cols;
        ndrange = size(F.jacobians))
    kwargs = solverkwargs(pivotingfactorization(sys))
    for (c, chunk) in enumerate(F.chunks)
        if isnothing(F.factors[c])
            F.factors[c] = _cudss_sweep(F.rowptr, F.colind, F.jacobians[:, chunk],
                ntuple(_ -> backendzeros(sys.backend, Float64, size(B, 1), sf.nrhs, length(chunk)), 2)...; kwargs...)
        else
            copyto!(F.factors[c].nzval, view(F.jacobians, :, chunk))
        end
        S = F.factors[c]
        _cudss_sweeprefactorize!(S; check = false)
        S.B .= B[:, :, R.cols[chunk]]
        _cudss_sweepapply!(S, S.X, S.B)
        X[:, :, R.cols[chunk]] .= S.X
    end
    return X
end

# a factorization pivoted afresh at the values of `A`, on the pattern it
# was analyzed for: KLU's numeric factorization on the analysis it holds,
# or nothing for a method without one, which factorizes anew
function pivotafresh!(F::KLU.KLUFactorization, factorization::KLUFactorization, A::SparseMatrixCSC)
    F.nzval = nonzeros(A)
    return KLU.klu_factor!(F; factorization.kwargs...)
end
pivotafresh!(F, factorization, A) = nothing

# The device-side error information the cuDSS batches of a run's
# factorizations `f` left (`_cudss_sweepcheck`), read once the run's stream
# has finished, those of the batched LU's moved conditions included, of a
# response's stage pair as of the stepping; the host's factorizations and
# the batched LU have none.
checkfactors(f::AbstractBatchFactor) = nothing
checkfactors(f::SparseBatchFactor) =
    isempty(f.chunks) || foreach(S -> isnothing(S) || _cudss_sweepcheck(S), f.factors)
checkfactors(f::StageFactor) = f.batched ? foreach(checkfactors, f.factors) :
    isempty(f.chunks) || foreach(S -> isnothing(S) || _cudss_sweepcheck(S), f.factors)
checkfactors(::Nothing) = nothing
checkfactors(f::StaticBatchFactor) = isnothing(f.rescue) || Base.invokelatest(checkfactors, f.rescue.factor)

# Every condition's directions solved on its factorization, or for the
# adjoint on the transposed matrix: `r` and `d` are `(n, nrhs N, s)`, the
# directions of a condition contiguous, stacked by stage for the solve.
function stagesolve!(d, r, sf::StageFactor, sys::TransientSystem, k::Int = 0)
    n, nrhs, ns = size(r, 1), sf.nrhs, size(r, 3)
    rows = i -> (i - 1)*n + 1:i*n
    if sys.backend isa CPU
        X, Y = sf.X, sf.Y
        for j in 1:sf.ncolumns
            cols = (j - 1)*nrhs + 1:j*nrhs
            for i in 1:ns
                view(X, rows(i), :) .= view(r, :, cols, i)
            end
            stagesolvecolumns!(Y, sf.factors[j], X, sf.adjoint)
            for i in 1:ns
                view(d, :, cols, i) .= view(Y, rows(i), :)
            end
        end
        return d
    end
    r4, d4 = reshape(r, n, nrhs, sf.ncolumns, ns), reshape(d, n, nrhs, sf.ncolumns, ns)
    if sf.batched
        B, X = reshape(sf.rhs, ns*n, nrhs, sf.ncolumns), reshape(sf.sol, ns*n, nrhs, sf.ncolumns)
        for i in 1:ns
            view(B, rows(i), :, :) .= view(r4, :, :, :, i)
        end
        # step `k`'s block of the run the factors hold, the first for a
        # constant matrix, which they hold from its first step
        b = k in sf.steps[] ? k - first(sf.steps[]) : 0
        bf = sf.factors[1]::StaticBatchFactor
        batchsolve!(sf.sol, bf, sf.rhs; conds = b*sf.ncolumns + 1:(b + 1)*sf.ncolumns)
        isempty(bf.moved) || stagerescuesolve!(X, B, bf, sf, sys, b)
        for i in 1:ns
            view(d4, :, :, :, i) .= view(X, rows(i), :, :)
        end
        return d
    end
    for (c, chunk) in enumerate(sf.chunks)
        S = sf.factors[c]
        for i in 1:ns
            view(S.B, rows(i), :, :) .= view(r4, :, :, chunk, i)
        end
        _cudss_sweepapply!(S, S.X, S.B)
        for i in 1:ns
            view(d4, :, :, chunk, i) .= view(S.X, rows(i), :, :)
        end
    end
    return d
end

# a condition's stacked right hand sides `X` solved into `Y` on its
# factorization, which the batch holds untyped, or on its transpose,
# through the package's solves, which fall back to `\` for a method
# without an in place one (QR)
function stagesolvecolumns!(Y, factor, X, transposed::Bool)
    transposed ? trysolvetranspose!(Y, factor, X) : trysolve!(Y, factor, X)
    return nothing
end

# The rounding of the products a stage residual sums, row by row, per
# unit of roundoff, into `bound`, `(n, m, 2)` stage by stage: the
# capacitance and the conductance on the stages' increments `d` at the
# largest of the rule's weights, `a2` and `a1`, and the stiffness on the
# stage's own; `dsum` and `prod` are `(n, m)` work.
function stagerounding!(bound, sys::TransientSystem, a2, a1, d, dsum, prod)
    dsum .= abs.(stage(d, 1))
    for i in 2:size(d, 3)
        dsum .+= abs.(stage(d, i))
    end
    stepmul!(prod, sys.Cabs, dsum)
    stage(bound, 1) .= a2 .* prod
    stepmul!(prod, sys.Gabs, dsum)
    stage(bound, 1) .+= a1 .* prod
    for i in 2:size(d, 3)
        stage(bound, i) .= stage(bound, 1)
    end
    for i in axes(d, 3)
        dsum .= abs.(stage(d, i))
        stepmul!(prod, sys.Labs, dsum)
        stage(bound, i) .+= prod
    end
    return bound
end

# The rounding of the junction phases `RJ v` of each stage, carried to
# the rows by the junctions' stiffness at the stage phases `phi`,
# `(nj, N, 2)`: `|RJ'| (lmolj |relation'(phi)| (|RJ| |v|))`, added to
# `bound`, with `v` the stage values of the flux in a step, the columns of
# a condition contiguous; `vabs` and `prod` are `(n, m)` work, `jb`
# `(nj, m)` and `jd` the work of a polynomial relation's derivative.
function junctionrounding!(bound, sys::TransientSystem, phi, v, vabs, jb, jd, prod)
    nj, N = size(phi, 1), size(phi, 2)
    nj == 0 && return bound
    ncol = div(size(jb, 2), N)
    for i in axes(phi, 3)
        vabs .= abs.(stage(v, i))
        stepmul!(jb, sys.RJabs, vabs)
        if allsinusoidal(sys.relations)
            reshape(jb, nj, ncol, N) .*= sys.lmolj .* reshape(abs.(cos.(view(phi, :, :, i))), nj, 1, N)
        else
            derivativeinto!(jd, sys.relations, view(phi, :, :, i))
            reshape(jb, nj, ncol, N) .*= sys.lmolj .* reshape(abs.(jd), nj, 1, N)
        end
        stepmul!(prod, sys.RJtabs, jb)
        stage(bound, i) .+= prod
    end
    return bound
end

# the largest residual of each column of `res` over its row's tolerance
# `tol` in a row where it exceeds that row's rounding bound, zero where
# every row is within its bound, on the host
residualexcess(res, bound, tol) = vec(Array(maximum(ifelse.(abs.(res) .> bound, abs.(res) ./ tol, 0.0);
    dims = (1, 3), init = 0.0)))

# the steepest slope of the junctions' relations at the stage phases,
# `(nj, N, 2)`: one for the sinusoidal relation, and the largest
# derivative otherwise, `dwork` being `(nj, N)` work
function relationslope(sys::TransientSystem, phi, dwork)
    r = sys.relations
    allsinusoidal(r) && return 1.0
    slope = 0.0
    for i in axes(phi, 3)
        derivativeinto!(dwork, r, view(phi, :, :, i))
        slope = max(slope, maximum(abs, dwork; init = 0.0))
    end
    return slope
end

recordedsolution(b::TransientBatchSolution) = recordedsolution(b[1])

# The currents of a tangent in one form, whatever the caller gave, on the
# host: the grid values `(target, time, direction)`, or one zero column
# `(target, 1, direction)` read at every time along the components alone,
# and the stage values `(target, stage, time, direction)` of a current
# given at the grid and the stages, empty otherwise. Converted once at
# the entry, so that a response compiles for one form of its currents
# rather than for every rank a caller may give. Where each direction is
# one waveform at one target, as a bath's quadrature is, `targets` holds
# the target of every direction and the grid and stage values hold the
# waveforms alone, one row, so that they grow with the directions rather
# than with the targets times the directions; `targets` is empty where
# the values are every target's.
struct TangentCurrents
    grid::Array{Float64, 3}
    stages::Array{Float64, 4}
    staged::Bool
    constant::Bool
    # the caller gave a matrix, one direction, and the outputs carry no
    # direction dimension
    single::Bool
    targets::Vector{Int}
end
directions(c::TangentCurrents) = size(c.grid, 3)
function tangentcurrents(currents, nq::Int, nt::Int, ndir::Int, ns::Int)
    isnothing(currents) && return TangentCurrents(zeros(nq, 1, ndir), zeros(nq, ns, 0, ndir), false, true, false, Int[])
    staged = ndims(currents) == 4
    grid = reshape(hostvalues(staged ? selectdim(currents, 2, 1) : currents), nq, nt, ndir)
    stages = staged ? reshape(hostvalues(selectdim(currents, 2, 2:1 + ns)), nq, ns, nt, ndir) : zeros(nq, ns, 0, ndir)
    return TangentCurrents(grid, stages, staged, false, ndims(currents) == 2, Int[])
end
# currents already in this form, the noise's, which `currentshape` checked
tangentcurrents(currents::TangentCurrents, nq::Int, nt::Int, ndir::Int, ns::Int) = currents
# the currents of a call released, their arrays of no times
releasedcurrents(c::TangentCurrents) = TangentCurrents(zeros(size(c.grid, 1), 0, size(c.grid, 3)),
    zeros(size(c.stages, 1), size(c.stages, 2), 0, size(c.stages, 4)), c.staged, c.constant, c.single, c.targets)
# the selector of the targets of currents given one waveform per
# direction, one where a direction drives a target and zero elsewhere,
# `(targets, directions)`
function targetselector(targets::Vector{Int}, nq::Int)
    selector = zeros(nq, length(targets))
    for (d, q) in enumerate(targets)
        selector[q, d] = 1.0
    end
    return selector
end
# `out .=` the currents of every target from the values `v` a workspace
# holds at a time or a stage, and `out .+= weight .*` them, on the
# backend: the values themselves, or, through the selector of the
# targets, each direction's waveform at its target and zeros elsewhere
settargetcurrents!(out, ::Nothing, v) = (out .= v)
settargetcurrents!(out, selector, v) = (out .= ifelse.(selector .> 0, v, 0.0))
addtargetcurrents!(out, ::Nothing, v, weight) = (out .+= weight .* v)
addtargetcurrents!(out, selector, v, weight) = (out .+= weight .* ifelse.(selector .> 0, v, 0.0))

# The initial perturbation of a tangent in one form, on the host: the
# flux and the rate `(state, direction, condition)`, the line waves
# `(port, prehistory, direction, condition)` at the solve's step, the
# currents the lines force at the start `(port, direction, condition)`,
# which the start's reading of the perfect couplings' multipliers reads,
# and the block states `(state, direction, condition)`, with one
# condition where the perturbation is shared by the conditions, and none
# where a member was not given; without the forced currents the reading
# takes them from the waves at the solve's step, as the steps do.
struct TangentInitial
    flux::Array{Float64, 3}
    rate::Array{Float64, 3}
    waves::Array{Float64, 4}
    forced::Array{Float64, 3}
    states::Array{Float64, 3}
    given::Bool
end
# a member of the perturbation for condition `j`, the one condition where
# it is shared, as a host array without the condition dimension
conditionslice(a::Array{Float64, 3}, j::Int) = collect(selectdim(a, 3, size(a, 3) == 1 ? 1 : j))
conditionslice(a::Array{Float64, 4}, j::Int) = collect(selectdim(a, 4, size(a, 4) == 1 ? 1 : j))
# The initial perturbation of a tangent from the tuple a caller gives,
# checked, its waves on `columns` columns, the `npre` at the solve's
# step by default (see `stateinitial` for the waves of the initial
# states).
function tangentinitial(initialstate, n::Int, ndir::Int, N::Int, nl2::Int, npre::Int, nz::Int, columns::Int = npre)
    isnothing(initialstate) && return TangentInitial(zeros(n, ndir, 0), zeros(n, ndir, 0), zeros(nl2, npre, ndir, 0),
        zeros(nl2, ndir, 0), zeros(nz, ndir, 0), false)
    px, pv = initialstate
    (size(px, 1) == n && size(pv, 1) == n) || throw(DimensionMismatch(lazy"the state has $(n) entries."))
    percondition = ndims(px) == 3 && size(px, 3) > 1
    !percondition || (size(px, 3) == N && size(pv, 3) == N) || throw(DimensionMismatch(
        lazy"give one initial perturbation for every condition, or one per condition ($(N)) as the trailing dimension."))
    Nc = percondition ? N : 1
    (length(px) == n*ndir*Nc && length(pv) == n*ndir*Nc) || throw(DimensionMismatch(
        lazy"the initial perturbation has one column per direction ($(ndir))."))
    flux = reshape(hostvalues(px), n, ndir, Nc)
    rate = reshape(hostvalues(pv), n, ndir, Nc)
    waves = zeros(nl2, columns, ndir, 0)
    if length(initialstate) >= 3 && nl2 > 0 && !isnothing(initialstate[3])
        pw0 = initialstate[3]
        (size(pw0, 1) == nl2 && size(pw0, 2) == columns) || throw(DimensionMismatch(columns == npre ?
            lazy"the initial line waves need $(nl2) rows and $(npre) prehistory columns at this delay and step." :
            lazy"the initial line waves need $(nl2) rows and $(columns) columns, those of the history the initial state carried."))
        Nw = ndims(pw0) == 4 ? size(pw0, 4) : 1
        (Nw == 1 || Nw == N) && length(pw0) == nl2*columns*ndir*Nw || throw(DimensionMismatch(
            lazy"give one initial line history for every condition, or one per condition ($(N)) as the trailing dimension, with one column per direction ($(ndir))."))
        waves = reshape(hostvalues(pw0), nl2, columns, ndir, Nw)
    end
    states = zeros(nz, ndir, 0)
    if length(initialstate) >= 4 && nz > 0
        pz = initialstate[4]
        size(pz, 1) == nz || throw(DimensionMismatch(lazy"the initial block states need $(nz) rows."))
        Nz = ndims(pz) == 3 ? size(pz, 3) : 1
        (Nz == 1 || Nz == N) && length(pz) == nz*ndir*Nz || throw(DimensionMismatch(
            lazy"give one initial block state for every condition, or one per condition ($(N)) as the trailing dimension, with one column per direction ($(ndir))."))
        states = reshape(hostvalues(pz), nz, ndir, Nz)
    end
    return TangentInitial(flux, rate, waves, zeros(nl2, ndir, 0), states, true)
end

# whether every condition's initial state carried the history at the
# solve's step `h`, `npre` columns, on which the history the steps read
# is the state's own (see `initialgrid`); so for no record of the grid
ongrid(grid, npre::Int, h::Float64) = isnothing(grid) || all(j -> grid[1, j] == npre && grid[2, j] == h, axes(grid, 2))
# the columns the waves of the initial states are given on, the longest
# history's (see `initialgrid`)
gridcolumns(grid, npre::Int, h::Float64) = ongrid(grid, npre, h) ? npre : Int(maximum(view(grid, 1, :)))

# The initial perturbation with its waves those of the conditions'
# initial states, each the last of the columns of the longest history
# (`gridcolumns`), mapped through the reads the start takes of each
# state's history (see `batchinitial`): the history at the solve's step
# the steps read (`initialwaves`) and the currents the lines force at
# the start (`startlineforcing`). As it is where every state's history
# is the one at the solve's step.
function stateinitial(initial::TangentInitial, p::TransientProblem, h::Float64, grid)
    npre = lineprehistory(p, h)
    (ongrid(grid, npre, h) || size(initial.waves, 4) == 0) && return initial
    nl2, columns, ndir, Nw = size(initial.waves)
    N = size(grid, 2)
    Nm = Nw == 1 && allequal(eachcol(grid)) ? 1 : N
    waves, forced = zeros(nl2, npre, ndir, Nm), zeros(nl2, ndir, Nm)
    for j in 1:Nm, d in 1:ndir
        nh, wavesdt = Int(grid[1, j]), grid[2, j]
        w = view(initial.waves, :, columns - nh + 1:columns, d, Nw == 1 ? 1 : j)
        view(waves, :, :, d, j) .= initialwaves(w, wavesdt, p, h, npre)
        view(forced, :, d, j) .= startlineforcing(w, wavesdt, p)
    end
    return TangentInitial(initial.flux, initial.rate, waves, forced, initial.states, initial.given)
end

# The cotangent of the waves of the states a solve started from, from
# that of the history at its step `a`, `(port, column, objectives...,
# condition)` on its backend, and that of the currents the lines force
# at the start `forced`, `(port, objectives..., condition)` or nothing,
# through the transpose of the reads the start takes of each state's
# history (see `stateinitial`): the resampling at the solve's step the
# steps read (`initialwavescotangent`) and the read of the arrivals with
# which the start reads the perfect couplings' multipliers
# (`startlineforcingcotangent`), each condition's in the last of the
# columns of the longest history and zero before its own. `a` itself
# where every state's history is the one at the solve's step, on which
# the reading reads the history at the solve's step and its cotangent is
# in `a`.
function statewavescotangent(a, forced, p::TransientProblem, h::Float64, grid)
    (isnothing(a) || isnothing(grid)) && return a
    npre, N = lineprehistory(p, h), size(grid, 2)
    ongrid(grid, npre, h) && return a
    nl2, columns = size(a, 1), gridcolumns(grid, npre, h)
    abar = reshape(Array(a), nl2, npre, :, N)
    fbar = isnothing(forced) ? nothing : reshape(Array(forced), nl2, :, N)
    out = zeros(nl2, columns, size(abar, 3), N)
    for j in 1:N, o in axes(abar, 3)
        nh = Int(grid[1, j])
        cols = view(out, :, columns - nh + 1:columns, o, j)
        cols .= initialwavescotangent(view(abar, :, :, o, j), nh, grid[2, j], h, npre)
        isnothing(fbar) || (cols .+= startlineforcingcotangent(view(fbar, :, o, j), nh, grid[2, j], p))
    end
    return tobackend(KernelAbstractions.get_backend(a), reshape(out, nl2, columns, size(a)[3:end]...))
end

# the scaled injection of a unit current at each target, and the port
# each target is, zero for a component, converted once at the entry of a
# response for whatever names the targets
function targetinjection(p::TransientProblem, targets)
    return (p.Lscale/phi0) .* transientinjection(p, targets), Vector{Int}(targetports(p, targets))
end

# the weights of an adjoint as `(port, time, objective)` on the host,
# checked
function adjointweights(weights, np::Int, nt::Int)
    ndims(weights) in (2, 3) && size(weights, 1) == np && size(weights, 2) == nt || throw(DimensionMismatch(
        lazy"weights must have one row per port ($(np)), one column per recorded time ($(nt)) and optionally a third dimension of objectives."))
    all(isfinite, weights) || throw(ArgumentError("the weights must be finite."))
    return reshape(hostvalues(weights), np, nt, :)
end

# an array of a solution, untyped there, as a host matrix of a known type
# for the setup of a response
hostmatrix(a, n::Int, N::Int) = reshape(hostvalues(a), n, N)
hostvalues(a) = Float64.(collect(a))::Array{Float64}
# the columns and the spacing of the history of the waves each
# condition's state carried, `(2, condition)`, or nothing for a solution
# without them
initialgrid(b) = isnothing(b.initialgrid) ? nothing : hostmatrix(b.initialgrid, 2, length(b.problems))

"""
    StageCorrection

The exact stage solve of a circuit with a pumped block. The frozen
operator of a step carries every block's unconverted response alone, as
the system assembles it once; a pumped block's converted outputs, with
the weights of each stage's time, act on the block's port rows alone, so
the true stage operator is the frozen one plus a correction of rank
the stages times the block's ports, `J = J* + U V'`, with `U` the scatter onto the
block's rows at each stage and, at stage `i`, `V' = -sum_j delta_ij W_ij`:
the outputs `W_ij` of each converted term `j` on the stacked states from
the stage unknowns, weighted by the term's weight `delta_ij` at the
stage's time. It is taken exactly by the Woodbury identity: a solve
`c = J*^(-1) r` is corrected to `c - K M^(-1) V' c` with `K = J*^(-1) U`
and `M = I + V' K` per column of the batch. `K` and the products
`W_ij K` depend on the factorization alone and are built when it is
refreshed; `M` is combined from them at each step's weights. The
frozen operator never changes with the modulation, so a pumped block
refactorizes only when the junctions ask. The tangent and the adjoint
solve the true stage operator directly (see `StagePlan`).
"""
mutable struct StageCorrection{K, R, Y}
    # the scatter onto the modulated rows, `U`, as the columns of an
    # `(n, np)` array
    Ucols::Y
    # the solves at the last refresh, `K = J*^(-1) U`, `(n, m, s, r)`
    K::K
    # the products with the solves per column, `W_ij K` as `(np, r, m,
    # nw)`, on the host, and the small matrices `M` factorized per column
    Q::Array{Float64, 4}
    M::Vector{LU{Float64,Matrix{Float64},Vector{Int}}}
    # scratch: a right hand side and a solution of the stage transform,
    # a product on the block's rows, `(np, m)`, its host copy, the
    # products of every stage on the host, `(r, m)`, and the multipliers
    # of the columns, `(m, r)`, on both
    rhs::R
    sol::R
    y::Y
    ys::Matrix{Float64}
    yh::Matrix{Float64}
    z::Y
    zh::Matrix{Float64}
    Mh::Matrix{Float64}
end

mutable struct RationalWork{M, A} <: AbstractRationalWork
    z::M
    dstack::M
    xstack::M
    tstack::M
    zwork::M
    zwork2::M
    ystack::M
    ywork::M
    swork::M
    source::A
    # the entrywise bound of the blocks' contribution, `(n, N, s)`, and
    # the magnitudes of the stacked states it is built from
    sbound::A
    yabs::M
    weights::Matrix{Float64}
    endweights::Vector{Float64}
    # the exact stage solve of a pumped block, built at a refresh of the
    # factorization and combined at each step, or nothing
    correction::Union{Nothing,StageCorrection}
    # the stacked states and the update from the step's start, `P_v v + P_s x` and `E_v v + E_s x` (see
    # `rationalstart!`), and the first's terms in magnitude, `|P_v| |v| + |P_s| |x|`
    ystart::M
    zstart::M
    ystartabs::M
end

function rationalwork(p::TransientProblem, backend, n::Int, N::Int, s::Int)
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    nz = blockstates(p)
    nterms = 1 + sum(b -> length(b.modulations), p.blocks; init = 0)
    return RationalWork(allocate(nz, N), allocate(s*n, N), allocate(s*n, N), allocate(s*n, N),
        allocate(nz, N), allocate(nz, N), allocate(s*nz, N), allocate(s*nz, N), allocate(n, N), allocate(n, N, s),
        allocate(n, N, s), allocate(s*nz, N),
        ones(nterms, s), ones(nterms), nothing, allocate(s*nz, N), allocate(nz, N), allocate(s*nz, N))
end

# The rational blocks' work of a stepper, or nothing, in a cell typed by
# the union. A closure's type carries the types of the values it
# captures, so a closure capturing the work itself is one type for a
# circuit with blocks and another for one without, and the stepper
# holding it with them; capturing the cell, the closures and the stepper
# are one type for both, and the presence of the work is a branch.
struct RationalWorkCell{M, A}
    work::Union{Nothing, RationalWork{M, A}}
    # the only constructor, and it takes the parameters, which nothing
    # leaves unbound
    RationalWorkCell{M, A}(work) where {M, A} = new{M, A}(work)
end

# The work of a perturbation of the components, which the tangent and
# the adjoint workspaces hold within their own types; built here for
# the workspaces, filled and read in sensitivity.jl.
# The quantities a step's residual reads, over `N` conditions: the
# acceleration, the rate, the flux and the relation values, their
# derivative's forcing when a tangent asks for one, and the state and the
# stage increments of a step. Typed by the backend's
# matrix and stage array, so that a workspace holds it as a union with
# nothing within its own types.
struct PerturbationWork{M, A}
    F::Union{Nothing, M}
    work::Union{Nothing, M}
    a::M
    w::M
    X::M
    f::M
    fprev::M
    x::M
    v::M
    delta::A
end
function perturbationwork(cp, sys::TransientSystem, N::Int; forcing::Bool)
    allocate = (dims...) -> backendzeros(sys.backend, Float64, dims...)
    nc, n = length(cp.names), cp.n
    nj = length(sys.lmolj)
    return PerturbationWork(forcing ? allocate(nc*n, N) : nothing, forcing ? allocate(nc*n, N) : nothing,
        allocate(n, N), allocate(n, N), allocate(n, N), allocate(nj, N), allocate(nj, N),
        allocate(n, N), allocate(n, N), allocate(n, N, stagecount(sys.collocation.coefficients)))
end

# the work of the contraction of every kind of entries over `N`
# conditions and `nobj` objectives: the gathered state and multipliers,
# their product and the sum into the components
struct EntryContraction{M}
    GA::M
    GM::M
    prod::M
    out::M
end
struct ContractionWork{M}
    C::EntryContraction{M}
    G::EntryContraction{M}
    L::EntryContraction{M}
    J::EntryContraction{M}
end
function contractionwork(cp, entries, N::Int, nobj::Int, backend)
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    nc = length(cp.names)
    one = e -> EntryContraction(allocate(e.count, N), allocate(e.count, nobj*N), allocate(e.count, nobj), allocate(nc, nobj))
    return ContractionWork(one(entries.C), one(entries.G), one(entries.L), one(entries.J))
end

# The workspace of the tangent of a batch: every array the
# tangent steps with and every piece it reads, sized by the system, the
# conditions, the directions and the targets, built once by
# `tangentwork` and driven step by step by `batchtangent`, as
# the solve's stepper is. A `TransientReuse` keeps one, and a later
# tangent of the same shape takes it over with its factorizations and
# their analyses. The perturbation is untyped, dispatched on at the
# stages alone; its work and the rational blocks' work are unions within
# the backend's types, as in the stepper.
mutable struct TangentWork{S, J, M, A, A4, F, LT, CO, O, CP, AR}
    sys::S
    # the shape: the conditions, the directions, the targets with their
    # scaled injection and their ports, the recorded times, the form of
    # the currents, whether the outputs are stored, and the perturbation
    N::Int
    ndir::Int
    nq::Int
    nt::Int
    staged::Bool
    constant::Bool
    storing::Bool
    injh::SparseMatrixCSC{Float64, Int}
    tp::Vector{Int}
    perturbation::Any
    withstates::Bool
    injection::J
    # the currents on the backend, at the grid and at the stages, every
    # target's, or each direction's waveform alone with the selector of
    # the targets, nothing otherwise (see `TangentCurrents`); the call's
    # currents on the host, and the host work of every target's at a time
    # where each direction drives one
    dI::A
    dS::A4
    selector::Union{Nothing, M}
    currents::TangentCurrents
    hcurrents::Matrix{Float64}
    # the tangent's state, and the stage right hand sides and unknowns
    dx::M
    dv::M
    dxnew::M
    lx::M
    cdv::M
    work::M
    r::A
    d::A
    # the lines: the ring of the perturbation of the wave leaving each
    # port, the currents the arriving waves force and the rates across the
    # ports, the rate of the forced currents a reading takes, the
    # stencils and the tables, and the start of the prehistory
    dwaves::A
    ddlinevalues::M
    dlinerates::M
    dforcedrate::M
    linework::M
    stencil::Matrix{Float64}
    dstencil::M
    linetables::LT
    tpre::Float64
    # the rational blocks: the perturbation of their states and the stage
    # values their sources are read at
    rwt::Union{Nothing, RationalWork{M, A}}
    zerostages::Union{Nothing, A}
    fullstages::Union{Nothing, A}
    # the junctions at the stages
    jwork::M
    phi::A
    dwork::M
    # the currents at a stage, or at a time for the ports' direct term,
    # and their injection
    stagecurrent::M
    stageinjection::M
    injectionall::M
    # the port outputs: views of the call's result on the columns of this
    # workspace's conditions, handed over by the reset, of no times where
    # a sink receives them; the coefficients of the three quantities and
    # the work of a time
    voltage::O
    incident::O
    outgoing::O
    coefficients::CO
    portwork::M
    portmap::J
    directwork::M
    directall::M
    outwork::Vector{M}
    # the factorizations of every condition's stages' matrix
    stages::F
    # the perturbation's stage work, and the direct term of the port waves
    # along the components which are port terminations, read once per time
    pwork::Union{Nothing, PerturbationWork{M, A}}
    dterm::Any
    # the stepper a record of checkpoints is replayed on, with its
    # factorizations, or nothing until one asks
    replay::Any
    # the capacitive current at the step's start, the work of its
    # update, the range of the capacitance and the perfect couplings'
    # pivots; the algebraic directions, and the last step's last stage
    # increment their rate reads
    dca::M
    daccel::M
    range::CapacitiveRange
    pivots::CP
    algebraic::AR
    dprevious::M
end

function tangentwork(sys::TransientSystem, N::Int, ndir::Int, nq::Int, nt::Int, injh::SparseMatrixCSC{Float64, Int},
        tp::Vector{Int}, staged::Bool, constant::Bool, storing::Bool, perturbation, targeted::Bool; batched::Bool = false)
    p = sys.problem
    backend = sys.backend
    n, np = length(p), length(p.portimpedances)
    m = ndir*N
    h = sys.h
    ns = stagecount(sys.collocation.coefficients)
    # the components' forcing of the stages from the recorded or replayed
    # states, and the direct term of the port waves along a port's own
    # termination
    pwork = isnothing(perturbation) ? nothing : perturbationwork(perturbation, sys, N; forcing = true)
    dterm = isnothing(perturbation) ? nothing : directterm(perturbation, sys, N, ndir)
    withstates = !isnothing(perturbation) && perturbation.states
    injection = devicesparse(injh, backend)
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    rows = targeted ? 1 : nq
    dI = allocate(rows, constant ? 1 : nt, ndir)
    dS = allocate(rows, ns, staged ? nt : 0, ndir)
    selector = targeted ? allocate(nq, ndir) : nothing
    currents = TangentCurrents(zeros(rows, 0, ndir), zeros(rows, ns, 0, ndir), staged, constant, false, Int[])
    dx, dv, dxnew, lx, cdv, work = [allocate(n, m) for _ in 1:6]
    r, d = allocate(n, m, ns), allocate(n, m, ns)
    nl2 = 2length(p.lines)
    npre = lineprehistory(p, h)
    nring = linering(npre)
    dwaves = allocate(nl2, nring, m)
    ddlinevalues, dlinerates, dforcedrate, linework = allocate(nl2, m), allocate(nl2, m), allocate(nl2, m), allocate(n, m)
    stencil, dstencil = zeros(8, nl2), allocate(8, nl2)
    rwt = isnothing(sys.collocation.coupling) ? nothing : rationalwork(p, backend, n, m, stagecount(sys.collocation.coefficients))
    zerostages = isnothing(rwt) ? nothing : allocate(n, m, ns)
    fullstages = isnothing(rwt) ? nothing : allocate(n, m, ns)
    nj = length(sys.lmolj)
    jwork, phi = allocate(nj, m), allocate(nj, N, ns)
    # the derivative of the relation at one stage, for a circuit which has
    # a polynomial one; the Josephson relation is broadcast in place
    dwork = allsinusoidal(sys.relations) ? allocate(nj, 0) : allocate(nj, N)
    stagecurrent = allocate(nq, ndir)
    stageinjection, injectionall = allocate(n, ndir), allocate(n, m)
    # the outputs are the reset's, views of the result of a call
    voltage, incident, outgoing = [outputview(allocate(np, 0, m), 1:m) for _ in 1:3]
    coefficients = (outputcoefficients(sys, :voltage), outputcoefficients(sys, :incident), outputcoefficients(sys, :outgoing))
    portwork = allocate(np, m)
    portmap = devicesparse(targetportmap(tp, np), backend)
    directwork, directall = allocate(np, ndir), allocate(np, m)
    outwork = [allocate(np, m) for _ in 1:3]
    return TangentWork(sys, N, ndir, nq, nt, staged, constant, storing, injh, tp, perturbation, withstates, injection,
        dI, dS, selector, currents, zeros(targeted ? nq : 0, targeted ? ndir : 0), dx, dv, dxnew, lx, cdv, work, r, d,
        dwaves, ddlinevalues, dlinerates, dforcedrate, linework, stencil, dstencil, linetables(p, backend), 0.0,
        rwt, zerostages, fullstages, jwork, phi, dwork, stagecurrent, stageinjection, injectionall,
        voltage, incident, outgoing, coefficients, portwork, portmap, directwork, directall, outwork,
        stagefactor(sys, N, ndir; adjoint = false, batched), pwork, dterm, nothing, allocate(n, m), allocate(n, m),
        capacitiverange(sys.problem), coupledpivots(p, m, backend), algebraicrates(p, hostsparse(sys.lineinjection), m, backend), allocate(n, m))
end

# whether a kept tangent workspace has the shape asked for, the
# perturbation and the form of the currents
function sameshape(w::TangentWork, sys::TransientSystem, N::Int, ndir::Int, nq::Int, nt::Int, injh, tp, staged::Bool,
        constant::Bool, storing::Bool, perturbation, targeted::Bool, batched::Bool)
    return w.stages.batched == batched && w.sys === sys && w.N == N && w.ndir == ndir && w.nq == nq && w.nt == nt && w.staged == staged &&
        w.constant == constant && w.storing == storing && w.injh == injh && w.tp == tp &&
        sameperturbation(w.perturbation, perturbation) && isnothing(w.selector) == !targeted
end

# The workspaces of the chunks of a response, one per chunk: the reuse's
# kept ones when every chunk's has the shape asked for, or new ones for
# the chunks whose kept one has not, kept in a new vector. A reuse holds
# the workspaces of the tangent and of the adjoint each as a vector by
# chunk, one chunk being the whole batch on a device or on one thread.
# `shape(N)` tells whether a kept workspace fits a chunk of `N`
# conditions, and `build(N)` builds one.
function chunkworkspaces(@nospecialize(reuse), field::Symbol, chunks, @nospecialize(shape), @nospecialize(build))
    kept = isnothing(reuse) ? nothing : getfield(reuse, field)
    fits = kept isa Vector && length(kept) == length(chunks) ? [shape(kept[c], length(ch)) for (c, ch) in enumerate(chunks)] : fill(false, length(chunks))
    all(fits) && return kept
    ws = Vector{Any}(undef, length(chunks))
    for (c, ch) in enumerate(chunks)
        ws[c] = fits[c] ? kept[c] : build(length(ch))
    end
    isnothing(reuse) || setfield!(reuse, field, ws)
    return ws
end

# The workspaces of a queue of chunks on `nw` workers: one per worker when
# the chunks are all of one size, as the conditions of a host batch are,
# so that their number is the threads' whatever the batch, and otherwise
# one per chunk: the workspace chunk `k` uses on worker `w`.
function queueworkspaces(@nospecialize(reuse), field::Symbol, chunks, nw, @nospecialize(shape), @nospecialize(build))
    pooled = allequal(map(length, chunks))
    ws = chunkworkspaces(reuse, field, pooled ? chunks[1:nw] : chunks, shape, build)
    return (w, k) -> pooled ? ws[w] : ws[k]
end

# the workspace at the start of a tangent: the currents and the initial
# perturbation in, the state and the histories cleared, fresh output
# arrays where they are handed over, and the stage factorizations to
# pivot afresh at the first step
function tangentreset!(w::TangentWork, sol::TransientBatchSolution, currents::TangentCurrents, initial::TangentInitial,
        outputs)
    sys = w.sys
    p = sys.problem
    backend = sys.backend
    n, N, ndir = length(p), w.N, w.ndir
    copyto!(w.dI, currents.grid)
    copyto!(w.dS, currents.stages)
    isnothing(w.selector) || copyto!(w.selector, targetselector(currents.targets, w.nq))
    w.currents = currents
    fill!(w.dx, 0)
    fill!(w.dv, 0)
    fill!(w.dwaves, 0)
    isnothing(w.rwt) || fill!(w.rwt.z, 0)
    nl2 = 2length(p.lines)
    if initial.given
        if size(initial.states, 3) > 0 && !isnothing(w.rwt)
            for j in 1:N
                copyto!(view(w.rwt.z, :, (j - 1)*ndir + 1:j*ndir), conditionslice(initial.states, j))
            end
        end
        if size(initial.waves, 4) > 0 && nl2 > 0
            for j in 1:N
                fillhistory!(view(w.dwaves, :, :, (j - 1)*ndir + 1:j*ndir), tobackend(backend, conditionslice(initial.waves, j)), 1)
            end
        end
        for j in 1:N
            copyto!(view(w.dx, :, (j - 1)*ndir + 1:j*ndir), conditionslice(initial.flux, j))
            copyto!(view(w.dv, :, (j - 1)*ndir + 1:j*ndir), conditionslice(initial.rate, j))
        end
    end
    w.tpre = linestart(first(sol.times), lineprehistory(p, sys.h), sys.h)
    w.voltage, w.incident, w.outgoing = outputs
    w.stages.fresh[] = true
    w.stages.steps[] = 1:0
    return w
end

# the columns `cols` of a result array `(rows, times, columns)`, the form
# every workspace holds its outputs in, one chunk or many
outputview(a, cols::UnitRange{Int}) = view(a, :, :, cols)

# the currents the arriving waves force at time `t`, read from the
# history accepted through column `accepted`
function tangentlineread!(w::TangentWork, t, accepted)
    far, readscale, _ = w.linetables
    linestencil!(w.stencil, w.sys.problem.lines, t, w.tpre, w.sys.h, accepted)
    copyto!(w.dstencil, w.stencil)
    wavegather!(w.ddlinevalues, w.dwaves, w.dstencil, far, readscale, w.sys.backend)
    return nothing
end

# the port outputs of time `k`, stored, or handed to the sink as the three
# port by column matrices, and the state handed to the state sink, with
# the waves leaving the line ports at the time, the ring's newest
function tangentoutputs!(w::TangentWork, sol::TransientBatchSolution, k::Int, window, @nospecialize(outputsink),
        @nospecialize(statesink))
    sys = w.sys
    np, ndir, N = size(w.portwork, 1), w.ndir, w.N
    stepmul!(w.portwork, sys.ports, w.dv)
    w.portwork .*= phi0
    current = view(w.dI, :, w.constant ? 1 : k, :)
    if isnothing(w.selector)
        stepmul!(w.directwork, w.portmap, current)
    else
        settargetcurrents!(w.stagecurrent, w.selector, current)
        stepmul!(w.directwork, w.portmap, w.stagecurrent)
    end
    reshape(w.directall, np, ndir, N) .= reshape(w.directwork, np, ndir, 1)
    if w.storing
        tangentwrite!((view(w.voltage, :, k, :), view(w.incident, :, k, :), view(w.outgoing, :, k, :)), w, sol, k)
    else
        tangentwrite!((w.outwork[1], w.outwork[2], w.outwork[3]), w, sol, k)
        outputsink(k, w.outwork[1], w.outwork[2], w.outwork[3])
    end
    isnothing(statesink) || statesink(k, w.dx, w.dv, isnothing(w.rwt) ? nothing : w.rwt.z,
        size(w.dwaves, 1) == 0 ? nothing :
            view(w.dwaves, :, ringslot(lineprehistory(sys.problem, sys.h) + k - 1, size(w.dwaves, 2)), :))
    return nothing
end
# the three outputs of time `k` written into `outs`, the stored ones or the
# sink's, each form on its own specialization
function tangentwrite!(outs, w::TangentWork, sol::TransientBatchSolution, k::Int)
    for s in 1:3
        cv, cd = w.coefficients[s]
        outs[s] .= cv .* w.portwork .+ cd .* w.directall
    end
    isnothing(w.dterm) || adddirectterm!(outs, w.dterm, sol, sol.problems, k)
    return nothing
end

# the tangent's step from time `k` to `k + 1` on the recorded stage phases
# of the window: the linearized stages,
#   r_i = -(L + J_i') dx_n + (A^{-1} 1)_i C dv_n / h + db_i,
# with the current at the stage time read off the grid, the same for every
# condition, the components' forcing of the stage and the lines' and the
# blocks' terms, solved on the stages' matrix at the recorded phases
# and the step's weights, factorized at the step
function tangentstep!(w::TangentWork, sol::TransientBatchSolution, k::Int, window)
    sys, rwt, pwork = w.sys, w.rwt, w.pwork
    tab = sys.collocation.coefficients
    h = sys.h
    N, ndir, nt = w.N, w.ndir, w.nt
    n = size(w.dx, 1)
    m = ndir*N
    nl2 = size(w.ddlinevalues, 1)
    npre = lineprehistory(sys.problem, h)
    _, _, sqrtz = w.linetables
    window.phases!(w.phi, k)
    w.withstates && stagestates!(pwork, window, k)
    stepmul!(w.lx, sys.L, w.dx)
    stepmul!(w.cdv, sys.C, w.dv)
    stepmulshift!(w.daccel, sys.G, w.dv, w.dca, 1.0)
    for i in axes(w.r, 3)
        batchjunctionproduct!(w.work, sys, view(w.phi, :, :, i), w.dx, w.jwork, w.dwork)
        if w.staged
            settargetcurrents!(w.stagecurrent, w.selector, view(w.dS, :, i, k, :))
        else
            indices, weights = stagestencil(k, nt, tab.c[i])
            fill!(w.stagecurrent, 0)
            for (idx, wgt) in zip(indices, weights)
                addtargetcurrents!(w.stagecurrent, w.selector, view(w.dI, :, w.constant ? 1 : idx, :), wgt)
            end
        end
        stepmul!(w.stageinjection, w.injection, w.stagecurrent)
        ri = stage(w.r, i)
        reshape(w.injectionall, n, ndir, N) .= reshape(w.stageinjection, n, ndir, 1)
        ri .= w.injectionall .+ (tab.ainvone[i]/h) .* w.cdv .- w.lx .- w.work .+ tab.force[i] .* w.daccel
        if nl2 > 0
            tangentlineread!(w, sol.times[k] + tab.c[i]*h, npre + k - 1)
            stepmul!(w.linework, sys.lineinjection, w.ddlinevalues)
            ri .+= w.linework
        end
        if !isnothing(w.perturbation)
            stagequantities!(pwork, w.perturbation, sys, tab, view(w.phi, :, :, i), i)
            perturbationforcing!(pwork.F, w.perturbation, pwork, pwork.work)
            ri .+= reshape(pwork.F, n, m)
        end
    end
    if !isnothing(rwt)
        # the blocks' states and the state's part of the stage currents
        # carry part of the right hand side, at the step's weights
        stageweights!(rwt, sys, sol.times[k], h, tab)
        endweights!(rwt, sys, sol.times[k + 1])
        for i in axes(w.fullstages, 3)
            stage(w.fullstages, i) .= w.dx
        end
        rationalstart!(rwt, sys, w.dx, w.dv)
        rationalsources!(rwt, sys, w.zerostages, w.fullstages)
        w.r .+= rwt.source
    end
    if w.stages.batched
        # a run's steps' weights, the step's again after
        weights = isnothing(rwt) ? nothing : s -> stageweights!(rwt, sys, sol.times[s], h, tab).weights
        stagefactorsteps!(w.stages, sys, window, k, weights, sol.times[k]) && !isnothing(weights) && weights(k)
    else
        stagefactor!(w.stages, sys, w.phi, isnothing(rwt) ? nothing : rwt.weights)
    end
    stagesolve!(w.d, w.r, w.stages, sys, k)
    if !isnothing(rwt)
        for i in axes(w.fullstages, 3)
            stage(w.fullstages, i) .= w.dx .+ stage(w.d, i)
        end
        rationalstates!(rwt, sys, w.d, w.fullstages)
    end
    carriedforce!(w.dca, w.daccel, sys.C, w.dv, w.d, tab, h, w.pivots, w.work)
    isnothing(w.perturbation) || carriedforcing!(w.dca, w.perturbation, pwork, w.pivots)
    stependpoint!(w.dxnew, w.dx, w.dv, w.d, tab, h)
    nullrate!(w.dv, w.d, w.dprevious, k == 1, h, w.algebraic, w.work)
    size(w.algebraic.Z, 2) == 0 || copyto!(w.dprevious, stage(w.d, 2))
    pivotsread!(w.dv, w.pivots)
    nl2 > 0 && tangentlineread!(w, sol.times[k + 1], npre + k - 1)
    if nl2 > 0
        # the waves leaving the ports at the endpoint into the history
        stepmul!(w.dlinerates, sys.linegather, w.dv)
        view(w.dwaves, :, ringslot(npre + k, size(w.dwaves, 2)), :) .= phi0 .* w.dlinerates ./ sqrtz .- w.ddlinevalues .* sqrtz ./ 2
    end
    copyto!(w.dx, w.dxnew)
    return nothing
end

# The tangent of a solve or batch, over `ndir` directions
# for every condition, the currents shared by the conditions and the
# initial perturbation shared or one per condition as a trailing
# dimension; `transienttangent` checked the arguments. The stored
# outputs are allocated once per call, and on the host a batch is split
# into chunks of conditions across the threads of the session, each
# chunk on its own workspace writing its own columns of them, as the
# solve steps its chunks into views of its arrays; a sink receives the
# columns of every condition at each time, so a call with one runs on
# one task. The workspaces are the reuse's, which holds them untyped,
# or new ones, and the tangent is invoked dynamically on each (see
# transientsolve), so that its steps are compiled for the workspace's
# type alone.
function batchtangent(sol::TransientBatchSolution, currents::TangentCurrents, injh::SparseMatrixCSC{Float64, Int},
        tp::Vector{Int}, initial::TangentInitial, sys::TransientSystem, @nospecialize(outputsink), perturbation,
        @nospecialize(reuse); @nospecialize(statesink = nothing), stagebatched::Bool = false,
        chunks = isnothing(outputsink) && isnothing(statesink) ?
            conditionchunks(sys.backend, length(sol.problems), responsebytes(sys, directions(currents))) : [1:length(sol.problems)])
    N, ndir, nq, nt = length(sol.problems), directions(currents), size(injh, 2), length(sol.times)
    storing = isnothing(outputsink)
    targeted = !isempty(currents.targets)
    # the stage pair on the batched LU where the response asked for it, on a device
    batched = stagebatched && !(sys.backend isa CPU)
    shape = (w, Nc) -> w isa TangentWork && sameshape(w, sys, Nc, ndir, nq, nt, injh, tp, currents.staged, currents.constant,
        storing, perturbation, targeted, batched)
    build = Nc -> tangentwork(sys, Nc, ndir, nq, nt, injh, tp, currents.staged, currents.constant, storing, perturbation,
        targeted; batched)
    nw = queueworkers(sys.backend, length(chunks))
    workspace = queueworkspaces(reuse, :tangent, chunks, nw, shape, build)
    # the result of the call, fresh, so that the results of earlier calls
    # stay what they were
    np = length(sys.problem.portimpedances)
    voltage, incident, outgoing = [backendzeros(sys.backend, Float64, np, storing ? nt : 0, ndir*N) for _ in 1:3]
    columns = ch -> (first(ch) - 1)*ndir + 1:last(ch)*ndir
    outputs = ch -> (outputview(voltage, columns(ch)), outputview(incident, columns(ch)), outputview(outgoing, columns(ch)))
    parts = runqueue(chunks, nw) do w, k, ch
        work = workspace(w, k)
        length(chunks) == 1 ? Base.invokelatest(batchtangent, work, sol, currents, initial, outputsink, outputs(1:N), statesink) :
            Base.invokelatest(batchtangent, work, sol[ch], currents, conditionslice(initial, ch), outputsink, outputs(ch), statesink)
    end
    ends = joinconditions(parts)
    shape = a -> begin
        b = reshape(a, np, size(a, 2), ndir, N)
        currents.single ? reshape(b, np, size(a, 2), N) : b
    end
    return (; voltage = storing ? shape(voltage) : nothing, incident = storing ? shape(incident) : nothing,
        outgoing = storing ? shape(outgoing) : nothing, ends.finalflux, ends.finalrate, ends.finalwaves, ends.finalstates)
end

# the members of an initial perturbation for the conditions `ch`, the
# shared one and the absent one as they are
function conditionslice(initial::TangentInitial, ch)
    slice = a -> size(a, ndims(a)) <= 1 ? a : collect(selectdim(a, ndims(a), ch))
    return TangentInitial(slice(initial.flux), slice(initial.rate), slice(initial.waves), slice(initial.forced), slice(initial.states),
        initial.given)
end

# the endpoint results of the chunks of a response joined along the
# conditions, field by field, a field absent from every chunk absent
function joinconditions(parts)
    length(parts) == 1 && return only(parts)
    return NamedTuple(k => (isnothing(getfield(first(parts), k)) ? nothing :
        cat((getfield(part, k) for part in parts)...; dims = ndims(getfield(first(parts), k)))) for k in keys(first(parts)))
end

# the tangent on its workspace: the reset onto the outputs of its
# conditions, the outputs of the first time, the steps of every window
# with the outputs of their endpoints, and the endpoint results shaped
# by direction and condition
function batchtangent(w::TangentWork, sol::TransientBatchSolution, currents::TangentCurrents,
        initial::TangentInitial, @nospecialize(outputsink), outputs, @nospecialize(statesink))
    sys = w.sys
    N, ndir = w.N, w.ndir
    try
        tangentreset!(w, sol, currents, initial, outputs)
        tangentstart!(w, sol, initial)
        windows = responsewindows(sol, sys, true; withstates = w.withstates, stepper = replaystepper!(w, sol, sys))
        for (i, window) in enumerate(windows)
            isnothing(window.replay) || window.replay()
            i == 1 && tangentoutputs!(w, sol, 1, window, outputsink, statesink)
            for k in window.steps
                checkchunks(k)
                tangentstep!(w, sol, k, window)
                tangentoutputs!(w, sol, k + 1, window, outputsink, statesink)
            end
        end
        KernelAbstractions.synchronize(sys.backend)
        checkfactors(w.stages)
        single = currents.single
        shape = a -> begin
            b = reshape(a, size(a)[1:end-1]..., ndir, N)
            single ? reshape(b, size(b)[1:end-2]..., N) : b
        end
        finalrate = copy(w.dv)
        nl2 = size(w.dwaves, 1)
        # the waves leaving the line ports over the delay window before
        # the end, the history a tangent of the next record starts from
        finalwaves = nl2 == 0 ? nothing : shape(readhistory!(backendzeros(sys.backend, Float64, nl2,
            lineprehistory(sys.problem, sys.h), ndir*N), w.dwaves, w.nt))
        return (; finalflux = shape(copy(w.dx)), finalrate = shape(finalrate), finalwaves,
            finalstates = isnothing(w.rwt) ? nothing : shape(copy(w.rwt.z)))
    finally
        tangentrelease!(w)
    end
end

# A workspace kept by a reuse holds its own arrays and factorizations
# between calls, and of a call only, in its stepper, the grid and the
# problems of the solution it last replayed, which it reads and never
# writes: what a call hands over and a workspace only reads or writes
# while it runs, the host currents of a tangent, the views of the
# result it writes the outputs or the currents into, and the sink of an
# adjoint with whatever it captured, the noise's accumulator among them,
# is released when the call returns, on an error as well, in the reset
# as in the steps, so that its lifetime is the call's.
function tangentrelease!(w::TangentWork)
    w.currents = releasedcurrents(w.currents)
    w.voltage = w.incident = w.outgoing = emptyoutput(w.voltage)
    return w
end

# an empty output of the kind a workspace holds a view of the result as
emptyoutput(a) = outputview(similar(parent(a), size(a, 1), 0, size(a, 3)), 1:size(a, 3))

# The columns of an adjoint's currents at the recorded times are final a
# few steps after a step first touches them, the stencil of a step up to
# four grid points ahead, and the reading of a rate along an algebraic direction
# the four grid points behind a time: a ring of eight columns holds the
# pending ones, and a column is handed to the sink, with the direct
# feedthrough of a port's current into its own wave added, once no
# remaining step touches it, in decreasing time. A sink that stores every
# column is the default; the noise sinks each column into its bath
# contraction and stores none.
const RINGSLOTS = 8
# the sink and the feedthrough are held untyped, so that a ring is one
# type whatever sink a call gives; each is one dynamic call per emitted
# column
struct CurrentRing{A, M}
    slots::A
    column::M
    sink::Any
    feedthrough!::Any
end
function CurrentRing(backend, nq, nobj, sink, feedthrough!)
    slots = backendzeros(backend, Float64, nq, nobj, RINGSLOTS)
    column = backendzeros(backend, Float64, nq, nobj)
    return CurrentRing(slots, column, sink, feedthrough!)
end
ringadd!(ring::CurrentRing, j, values, weight) = (view(ring.slots, :, :, mod1(j, RINGSLOTS)) .+= weight .* values; nothing)

# the map of the targets' currents onto the ports they are, `(port,
# target)` on the host, `tp` holding each target's port, zero for a
# component
targetportmap(tp::Vector{Int}, np::Int) = sparse([q for q in tp if q > 0], [k for (k, q) in enumerate(tp) if q > 0],
    ones(count(>(0), tp)), np, length(tp))

# The pieces of an adjoint's currents: the targets'
# transposed injection and port map on the backend; the feedthrough of a
# target's current into its own port wave, `cd` of the weights `w` on the
# port, added to the column of time `k` of the currents of `N`
# conditions, with `directwork` and `objectivework` its work over the
# ports and the targets; and the sink storing every column into
# `currents`.
adjointmaps(injh::SparseMatrixCSC, tp::Vector{Int}, np::Int, backend) =
    (devicesparse(sparse(transpose(injh)), backend), devicesparse(sparse(transpose(targetportmap(tp, np))), backend))
function currentfeedthrough(w, cd, portmapt, directwork, objectivework, N::Int)
    nq, nobj = size(objectivework)
    return (column, k) -> begin
        directwork .= cd .* view(w, :, k, :)
        stepmul!(objectivework, portmapt, directwork)
        if N == 1
            column .+= objectivework
        else
            reshape(column, nq, nobj, N) .+= reshape(objectivework, nq, nobj, 1)
        end
        nothing
    end
end
storingsink(currents) = (k, values) -> (copyto!(view(currents, :, k, :), values); nothing)
function ringemit!(ring::CurrentRing, j)
    slot = view(ring.slots, :, :, mod1(j, RINGSLOTS))
    ring.column .= slot
    ring.feedthrough!(ring.column, j)
    ring.sink(j, ring.column)
    fill!(slot, 0)
    return nothing
end

# The workspace of the adjoint of a batch, the counterpart
# of `TangentWork`: every array the adjoint steps with and every
# piece it reads, sized by the system, the conditions, the objectives and
# the targets, built once by `adjointwork` and driven step by step by
# `batchadjoint`; a `TransientReuse` keeps one for a later adjoint
# of the same shape. The perturbation is untyped, dispatched on at the
# stages alone; its work is typed as the tangent's is.
mutable struct AdjointWork{S, J, M, A, F, LT, V, O, CP, AR}
    sys::S
    # the shape: the conditions, the objectives, the targets with their
    # scaled transposed injection and their ports, the recorded times, the
    # quantity, whether the currents are stored, and the perturbation
    N::Int
    nobj::Int
    nq::Int
    nt::Int
    quantity::Symbol
    storing::Bool
    injh::SparseMatrixCSC{Float64, Int}
    tp::Vector{Int}
    perturbation::Any
    withstates::Bool
    injectiont::J
    portmapt::J
    # the weights on the backend and the coefficients of the quantity
    w::A
    cv::V
    cd::V
    # the feedthrough of a target's current into its port wave, the
    # currents, a view of the call's result on the columns of this
    # workspace's conditions handed over by the reset, of no times where
    # a sink receives them, and the ring of the pending current columns,
    # rebuilt on the sink of a call
    directwork::M
    targetwork::M
    objectivework::M
    currents::O
    ring::CurrentRing{A, M}
    # the cotangents of the state, and the stages' cotangents and
    # multipliers
    xbar::M
    vbar::M
    work::M
    lmu::M
    cmu::M
    wst::A
    mu::A
    # the junctions at the stages
    jwork::M
    phi::A
    dwork::M
    # the objective's weights on the ports and their state
    portwork::M
    objectivestate::M
    # the final state of every condition, on the backend
    xf::M
    wf::M
    # the factorizations of every condition's stages' matrix, which
    # solve its transpose
    stages::F
    # the lines: the ring of the cotangent of the wave leaving each port,
    # the forced currents' and the rates' cotangents, the stencils and the
    # tables, and the start of the prehistory
    abar::A
    forcedbar::M
    ratebar::M
    linework::M
    stencil::Matrix{Float64}
    dstencil::M
    linetables::LT
    tpre::Float64
    # the rational blocks: the cotangent of their states, and the part of
    # the flux's cotangent the stage values carry
    rwa::Union{Nothing, RationalWork{M, A}}
    xextra::Union{Nothing, M}
    # the perturbation: the stage work, the contraction work and the
    # sensitivities on the backend and on the host
    pwork::Union{Nothing, PerturbationWork{M, A}}
    pcwork::Union{Nothing, ContractionWork{M}}
    sensd::Union{Nothing, A}
    sensh::Union{Nothing, Array{Float64, 3}}
    # the stepper a record of checkpoints is replayed on, with its
    # factorizations, or nothing until one asks
    replay::Any
    # the cotangent of the capacitive current carried into the step,
    # that of the acceleration bracket it was formed from, the stages'
    # pull on the start's force, the range of the capacitance and the
    # perfect couplings' pivots; the algebraic directions, and the pull of
    # the rate along them at the end of the next step on this step's last
    # stage
    cabar::M
    accbar::M
    daccelbar::M
    range::CapacitiveRange
    pivots::CP
    algebraic::AR
    nullnext::M
end

function adjointwork(sys::TransientSystem, N::Int, nobj::Int, nq::Int, nt::Int, quantity::Symbol,
        injh::SparseMatrixCSC{Float64, Int}, tp::Vector{Int}, storing::Bool, perturbation; batched::Bool = false)
    p = sys.problem
    backend = sys.backend
    n, np = length(p), length(p.portimpedances)
    m = nobj*N
    h = sys.h
    ns = stagecount(sys.collocation.coefficients)
    # the components' forcing of the stages against the multipliers, the
    # contraction on the backend
    nc = isnothing(perturbation) ? 0 : length(perturbation.names)
    pwork = isnothing(perturbation) ? nothing : perturbationwork(perturbation, sys, N; forcing = false)
    pcwork = isnothing(perturbation) ? nothing : contractionwork(perturbation, perturbation.entries, N, nobj, backend)
    withstates = !isnothing(perturbation) && perturbation.states
    sensd = isnothing(perturbation) ? nothing : backendzeros(backend, Float64, nc, nobj, N)
    cv, cd = outputcoefficients(sys, quantity)
    injectiont, portmapt = adjointmaps(injh, tp, np, backend)
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    w = allocate(np, nt, nobj)
    directwork, targetwork, objectivework = allocate(np, nobj), allocate(nq, m), allocate(nq, nobj)
    # the currents are the reset's, a view of the result of a call
    currents = outputview(allocate(nq, 0, m), 1:m)
    ringslots, ringcolumn = allocate(nq, m, RINGSLOTS), allocate(nq, m)
    xbar, vbar, work, lmu, cmu = [allocate(n, m) for _ in 1:5]
    wst, mu = allocate(n, m, ns), allocate(n, m, ns)
    nj = length(sys.lmolj)
    jwork, phi = allocate(nj, m), allocate(nj, N, ns)
    dwork = allsinusoidal(sys.relations) ? allocate(nj, 0) : allocate(nj, N)
    portwork = allocate(np, nobj)
    objectivestate = allocate(n, nobj)
    xf, wf = allocate(n, N), allocate(n, N)
    nl2 = 2length(p.lines)
    npre = lineprehistory(p, h)
    nring = linering(npre)
    abar = allocate(nl2, nring, m)
    forcedbar, ratebar, linework = allocate(nl2, m), allocate(nl2, m), allocate(n, m)
    stencil, dstencil = zeros(8, nl2), allocate(8, nl2)
    rwa = isnothing(sys.collocation.coupling) ? nothing : rationalwork(p, backend, n, m, stagecount(sys.collocation.coefficients))
    xextra = isnothing(rwa) ? nothing : allocate(n, m)
    return AdjointWork(sys, N, nobj, nq, nt, quantity, storing, injh, tp, perturbation, withstates, injectiont, portmapt,
        w, cv, cd, directwork, targetwork, objectivework, currents, CurrentRing(ringslots, ringcolumn, nothing, nothing),
        xbar, vbar, work, lmu, cmu, wst, mu, jwork, phi, dwork,
        portwork, objectivestate, xf, wf, stagefactor(sys, N, nobj; adjoint = true, batched),
        abar, forcedbar, ratebar, linework, stencil, dstencil, linetables(p, backend), 0.0, rwa, xextra,
        pwork, pcwork, sensd, nothing, nothing, [allocate(n, m) for _ in 1:3]...,
        capacitiverange(sys.problem), coupledpivots(p, m, backend), algebraicrates(p, hostsparse(sys.lineinjection), m, backend), allocate(n, m))
end

# whether a kept adjoint workspace has the shape asked for and the
# perturbation
function sameshape(w::AdjointWork, sys::TransientSystem, N::Int, nobj::Int, nq::Int, nt::Int, quantity::Symbol, injh, tp,
        storing::Bool, perturbation, batched::Bool)
    return w.stages.batched == batched && w.sys === sys && w.N == N && w.nobj == nobj && w.nq == nq && w.nt == nt && w.quantity == quantity &&
        w.storing == storing && w.injh == injh && w.tp == tp && sameperturbation(w.perturbation, perturbation)
end

# the workspace at the start of an adjoint: the weights and the final
# states of the conditions in, the cotangents and the histories cleared,
# the ring on the sink of the call with fresh current columns where they
# are handed over, the direct term of the objective along the port
# terminations, and the stage factorizations to pivot afresh at the first
# step
function adjointreset!(w::AdjointWork, sol::TransientBatchSolution, wh::Array{Float64, 3}, @nospecialize(sink), currents)
    sys = w.sys
    p = sys.problem
    n, N = length(p), w.N
    copyto!(w.w, wh)
    for a in (w.xbar, w.vbar, w.abar, w.ring.slots, w.cabar, w.nullnext)
        fill!(a, 0)
    end
    isnothing(w.rwa) || fill!(w.rwa.z, 0)
    isnothing(w.sensd) || fill!(w.sensd, 0)
    w.sensh = isnothing(w.perturbation) ? nothing :
        adddirectsensitivity!(zeros(length(w.perturbation.names), w.nobj, N), w.perturbation, sys, sol, sol.problems, wh, w.quantity)
    copyto!(w.xf, hostmatrix(sol.finalflux, n, N))
    copyto!(w.wf, hostmatrix(sol.finalrate, n, N))
    w.tpre = linestart(first(sol.times), lineprehistory(p, sys.h), sys.h)
    w.currents = currents
    w.ring = CurrentRing(w.ring.slots, w.ring.column, w.storing ? storingsink(currents) : sink,
        currentfeedthrough(w.w, w.cd, w.portmapt, w.directwork, w.objectivework, N))
    w.stages.fresh[] = true
    w.stages.steps[] = 1:0
    return w
end

# the ring's callbacks released when the call returns (see
# tangentrelease!): the sink of the call and what it captured go with it
function adjointrelease!(w::AdjointWork)
    w.ring = CurrentRing(w.ring.slots, w.ring.column, nothing, nothing)
    w.currents = emptyoutput(w.currents)
    return w
end

# the cotangent of a forced current at time `t` scattered onto the far
# port's samples it read, `dq = 2 forced / sqrt(Z)`, with `sign`
function adjointlinescatter!(w::AdjointWork, t, accepted, sign)
    far, readscale, _ = w.linetables
    linestencil!(w.stencil, w.sys.problem.lines, t, w.tpre, w.sys.h, accepted)
    copyto!(w.dstencil, w.stencil)
    wavescatter!(w.abar, w.forcedbar, w.dstencil, far, readscale, sign, w.sys.backend)
    return nothing
end

# the forced currents' cotangent from a multiplier on the equations
function adjointforced!(w::AdjointWork, mu)
    stepmul!(w.forcedbar, w.sys.linegather, mu)
    w.forcedbar .*= w.sys.Lscale/phi0
    return nothing
end

# The adjoint of an output at time `k`: the rate receives
# `phi0 P' (cv .* w)`.
function adjointoutput!(w::AdjointWork, sol::TransientBatchSolution, k::Int, window)
    sys = w.sys
    n, nobj, N = size(w.xbar, 1), w.nobj, w.N
    w.portwork .= w.cv .* view(w.w, :, k, :)
    stepmul!(w.objectivestate, sys.portst, w.portwork)
    reshape(w.vbar, n, nobj, N) .+= phi0 .* reshape(w.objectivestate, n, nobj, 1)
    return nothing
end

# the adjoint's step from time `k + 1` back to `k` on the recorded stage
# phases of the window: the cotangent of the wave that left each port at
# the endpoint, the stage multipliers on the transposed stages' matrix at the recorded phases and the step's
# weights, factorized at the step, and the multipliers' pull on the
# currents the stages read, the components, the lines and the state
function adjointstep!(w::AdjointWork, sol::TransientBatchSolution, k::Int, window, @nospecialize(stagesink))
    sys, rwa, pwork = w.sys, w.rwa, w.pwork
    tab = sys.collocation.coefficients
    h = sys.h
    nt = w.nt
    nl2 = size(w.forcedbar, 1)
    npre = lineprehistory(sys.problem, h)
    _, _, sqrtz = w.linetables
    window.phases!(w.phi, k)
    w.withstates && stagestates!(pwork, window, k)
    if !isnothing(rwa)
        stageweights!(rwa, sys, sol.times[k], h, tab)
        endweights!(rwa, sys, sol.times[k + 1])
    end
    if nl2 > 0
        # the wave that left each port at the endpoint: its cotangent goes
        # to the rate across the port and, with the opposite sign, to the
        # far port's samples the arriving wave read
        slot = ringslot(npre + k, size(w.abar, 2))
        w.ratebar .= phi0 .* view(w.abar, :, slot, :) ./ sqrtz
        w.forcedbar .= .- view(w.abar, :, slot, :) .* sqrtz ./ 2
        view(w.abar, :, slot, :) .= 0
        stepmul!(w.linework, sys.linescatter, w.ratebar)
        w.vbar .+= w.linework
        adjointlinescatter!(w, sol.times[k + 1], npre + k - 1, 1.0)
    end
    # the pivots' correction of the endpoint's rate, and the carried
    # capacitive current `-r_2 ca + C acc`, its bracket corrected at the
    # pivots, transposed
    pivotstranspose!(w.vbar, w.pivots)
    nullratetranspose!(w.vbar, w.work, w.algebraic)
    stepmul!(w.accbar, sys.C, w.cabar)
    pivotstranspose!(w.accbar, w.pivots)
    # the endpoint's weights on the stages, transposed: the rate at the
    # end of a step is its last stage's, whose rate and acceleration
    # bracket take the start's rate
    wx, wv = endpointweights(tab)
    for i in axes(w.wst, 3)
        stage(w.wst, i) .= wx[i] .* w.xbar .+ (wv[i]/h) .* w.vbar
        stage(w.wst, i) .+= (entry(tab.ainv2, 2, i)/h^2) .* w.accbar
    end
    if size(w.algebraic.Z, 2) > 0
        # the rate along the algebraic directions from the stages and the
        # last step's last stage, transposed, and that of the next step
        # from this one's last stage
        w1, w2, w0 = nullweights(k == 1, h)
        stage(w.wst, 1) .+= w1 .* w.work
        stage(w.wst, 2) .+= w2 .* w.work .+ w.nullnext
        w.nullnext .= w0 .* w.work
    end
    w.vbar .= (-tab.force[2]) .* w.vbar .- (tab.ainvone[2]/h) .* w.accbar
    if !isnothing(rwa)
        # the states after the step depend on the stage unknowns through
        # the update: their cotangent reaches the stages
        fill!(w.xextra, 0)
        statesbartostages!(rwa, sys, w.wst, w.xextra, w.vbar)
    end
    if w.stages.batched
        # a run's steps' weights, the step's again after
        weights = isnothing(rwa) ? nothing : s -> stageweights!(rwa, sys, sol.times[s], h, tab).weights
        stagefactorsteps!(w.stages, sys, window, k, weights, sol.times[k]) && !isnothing(weights) && weights(k)
    else
        stagefactor!(w.stages, sys, w.phi, isnothing(rwa) ? nothing : rwa.weights)
    end
    stagesolve!(w.mu, w.wst, w.stages, sys, k)
    # the states before the step: through the update, and through the
    # reflected waves the multipliers weigh, whose incident waves' value
    # part reaches the state's flux as well
    isnothing(rwa) || statesbarstep!(rwa, sys, w.mu, w.xextra, w.vbar)
    fill!(w.daccelbar, 0)
    for i in axes(w.mu, 3)
        mui = stage(w.mu, i)
        w.daccelbar .+= tab.force[i] .* mui
        if !isnothing(w.perturbation)
            stagequantities!(pwork, w.perturbation, sys, tab, view(w.phi, :, :, i), i)
            contractperturbation!(w.sensd, w.perturbation, w.perturbation.entries, w.pcwork, pwork, mui, 1.0)
        end
        stepmul!(w.targetwork, w.injectiont, mui)
        if isnothing(stagesink)
            indices, wgts = stagestencil(k, nt, tab.c[i])
            for (idx, wgt) in zip(indices, wgts)
                ringadd!(w.ring, idx, w.targetwork, wgt)
            end
        else
            stagesink(k, i, w.targetwork)
        end
        if nl2 > 0
            adjointforced!(w, mui)
            adjointlinescatter!(w, sol.times[k] + tab.c[i]*h, npre + k - 1, 1.0)
        end
        stepmul!(w.lmu, sys.Lt, mui)
        batchjunctionproduct!(w.work, sys, view(w.phi, :, :, i), mui, w.jwork, w.dwork)
        w.xbar .-= w.lmu .+ w.work
        stepmul!(w.cmu, sys.C, mui)
        w.vbar .+= (tab.ainvone[i]/h) .* w.cmu
    end
    # the start's force on the stages, `r_i (G v + ca)`, transposed,
    # after the components' forcing of the carry, read at the cotangent
    # of the carried current
    isnothing(w.perturbation) || carriedcontract!(w.sensd, w.perturbation, pwork, w.pcwork, w.cabar, w.pivots)
    stepmul!(w.cmu, sys.Gt, w.daccelbar)
    w.vbar .+= w.cmu
    w.cabar .= (-tab.force[2]) .* w.cabar .+ w.daccelbar
    isnothing(rwa) || (w.xbar .+= w.xextra)
    return nothing
end

# The adjoint of a solve or batch, the weights shared by
# the conditions, the objectives of a condition contiguous in the columns
# the sinks receive; with a stage sink the stage multipliers go to it as
# they are, and the grid columns hold what the grid reads, the
# feedthrough; `transientadjoint` checked the
# arguments. The stored currents are allocated once per call, and on
# the host a batch is split into chunks across the threads of the
# session writing their own columns of them, as the tangent is; a call
# with a sink runs on one task. The workspaces are the reuse's or new
# ones, and the adjoint is invoked dynamically on each, as the tangent
# is.
function batchadjoint(sol::TransientBatchSolution, wh::Array{Float64, 3}, single::Bool, quantity::Symbol,
        injh::SparseMatrixCSC{Float64, Int}, tp::Vector{Int}, sys::TransientSystem, @nospecialize(sink),
        @nospecialize(stagesink), perturbation, @nospecialize(reuse); stagebatched::Bool = false, forcedreading::Bool = false,
        chunks = (isnothing(sink) && isnothing(stagesink)) ?
            conditionchunks(sys.backend, length(sol.problems), responsebytes(sys, size(wh, 3))) : [1:length(sol.problems)])
    N, nobj, nq, nt = length(sol.problems), size(wh, 3), size(injh, 2), length(sol.times)
    storing = isnothing(sink)
    batched = stagebatched && !(sys.backend isa CPU)
    shape = (w, Nc) -> w isa AdjointWork && sameshape(w, sys, Nc, nobj, nq, nt, quantity, injh, tp, storing, perturbation,
        batched)
    build = Nc -> adjointwork(sys, Nc, nobj, nq, nt, quantity, injh, tp, storing, perturbation; batched)
    nw = queueworkers(sys.backend, length(chunks))
    workspace = queueworkspaces(reuse, :adjoint, chunks, nw, shape, build)
    # the result of the call, fresh, so that the results of earlier calls
    # stay what they were
    currents = backendzeros(sys.backend, Float64, nq, storing ? nt : 0, nobj*N)
    columns = ch -> (first(ch) - 1)*nobj + 1:last(ch)*nobj
    parts = runqueue(chunks, nw) do w, k, ch
        Base.invokelatest(batchadjoint, workspace(w, k), length(chunks) == 1 ? sol : sol[ch],
            wh, single, sink, stagesink, outputview(currents, columns(ch)), forcedreading)
    end
    ends = joinconditions(parts)
    shape = a -> (b = reshape(a, nq, size(a, 2), nobj, N); single ? reshape(b, nq, size(a, 2), N) : b)
    return (; currents = storing ? shape(currents) : nothing, ends.initialflux, ends.initialrate, ends.initialwaves,
        ends.initialstates, ends.sensitivity, ends.initialforced)
end

# the adjoint on its workspace: the reset onto the currents of its
# conditions, the objective at the final time, the steps of every window
# backwards with the objective at their start and the emission of the
# current columns no step touches, the columns of the first times, and
# the initial results shaped by objective and condition, with the
# cotangent of the currents the lines force from the initial states' own
# histories where the start's reading reads those (`forcedreading`, see
# `adjointstart!`), else nothing
function batchadjoint(w::AdjointWork, sol::TransientBatchSolution, wh::Array{Float64, 3}, single::Bool,
        @nospecialize(sink), @nospecialize(stagesink), currents, forcedreading::Bool)
    sys = w.sys
    N, nobj, nt = w.N, w.nobj, w.nt
    try
        adjointreset!(w, sol, wh, sink, currents)
        windows = responsewindows(sol, sys, false; withstates = w.withstates, stepper = replaystepper!(w, sol, sys))
        adjointoutput!(w, sol, nt, first(windows))
        for window in windows
            isnothing(window.replay) || window.replay()
            for k in reverse(window.steps)
                checkchunks(k)
                adjointstep!(w, sol, k, window, stagesink)
                adjointoutput!(w, sol, k, window)
                k + 3 <= nt && ringemit!(w.ring, k + 3)
            end
        end
        forced = adjointstart!(w, sol, forcedreading)
        for j in min(3, nt):-1:1
            ringemit!(w.ring, j)
        end
        KernelAbstractions.synchronize(sys.backend)
        checkfactors(w.stages)
        m = nobj*N
        shape = a -> begin
            isnothing(a) && return nothing
            b = reshape(a, size(a)[1:end-1]..., nobj, N)
            single ? reshape(b, size(b)[1:end-2]..., N) : b
        end
        nl2 = size(w.forcedbar, 1)
        npre = lineprehistory(sys.problem, sys.h)
        initialwaves = nl2 > 0 ? shape(readhistory!(backendzeros(sys.backend, Float64, nl2, npre, m), w.abar, 1)) : nothing
        initialstates = isnothing(w.rwa) ? nothing : shape(copy(w.rwa.z))
        sensitivity = isnothing(w.perturbation) ? nothing :
            shape(reshape(w.sensd .+ tobackend(sys.backend, w.sensh), length(w.perturbation.names), m))
        return (; initialflux = shape(copy(w.xbar)), initialrate = shape(copy(w.vbar)), initialwaves, initialstates, sensitivity,
            initialforced = isnothing(forced) ? nothing : shape(forced))
    finally
        adjointrelease!(w)
    end
end

"""
    transienttangent(batch::TransientBatchSolution, currents; targets, initialstate)

The tangent of every condition of a batch along the same currents, all
conditions on one pass: the arrays of the single tangent with the
conditions as the trailing dimension. The initial perturbation is one
tuple for every condition, or one per condition with the conditions as a
trailing dimension of its arrays; where the conditions' initial states
carried histories of different lengths, each condition's waves are the
last of the longest history's columns. On the host the conditions are
split across the threads of the session when the outputs are stored,
as the solve splits them; an `outputsink` or a `statesink` receives the
columns of every condition at each time, so a call with one runs on one
thread.
"""
Base.@nospecializeinfer function transienttangent(b::TransientBatchSolution,
        @nospecialize(currents::Union{Nothing,AbstractArray{<:Real},TangentCurrents});
        targets = porttargets(first(b.problems)), initialstate = nothing, factorization = nothing, reuse = nothing,
        outputsink = nothing, statesink = nothing, perturbation = nothing, stephistory::Bool = false)
    # compiled once whatever the arguments are: they are brought to the
    # forms the steps take here, the noise's baths' quadratures given in
    # that form already, and the steps are invoked dynamically; with
    # `stephistory` the initial waves are the history at the solve's step
    # itself, as the noise's stationary start and the monodromy give them
    @nospecialize targets initialstate factorization reuse outputsink statesink perturbation
    p = first(b.problems)
    sys = responsesystem(b, p, factorization, reuse)
    nq, nt, N = length(targets), length(b.times), length(b)
    ns = stagecount(sys.collocation.coefficients)
    ndir = tangentdirections(currents, perturbation, nq, nt, ns)
    injection, ports = targetinjection(p, targets)
    hostcurrents = tangentcurrents(currents, nq, nt, ndir, ns)
    checktangentbalance(p, injection, hostcurrents)
    grid = stephistory ? nothing : initialgrid(b)
    nl2, npre = 2length(p.lines), lineprehistory(p, b.dt)
    initial = stateinitial(tangentinitial(initialstate, length(p), ndir, N, nl2, npre, blockstates(p),
        gridcolumns(grid, npre, b.dt)), p, b.dt, grid)
    # invoked dynamically on the untyped kept system
    return Base.invokelatest(batchtangent, b, hostcurrents, injection, ports, initial, sys,
        outputsink, perturbation, reuse; statesink, stagebatched = sys.factorization isa BatchedLUFactorization)
end

"""
    transientadjoint(batch::TransientBatchSolution, weights; quantity, targets, sink)

The adjoint of every condition of a batch for the same weights, all
conditions on one pass: the arrays of the single adjoint with the
conditions as the trailing dimension, each condition's cotangent of its
initial waves in the last of the longest history's columns and zero
before its own, and a sink's columns holding the
objectives of a condition contiguously, condition after condition. On
the host the conditions are split across the threads of the session
when the currents are stored, as the solve splits them; a call with a
`sink` or a `stagesink` runs on one thread.
"""
Base.@nospecializeinfer function transientadjoint(b::TransientBatchSolution, @nospecialize(weights::AbstractArray{<:Real});
        quantity::Symbol = :outgoing, targets = porttargets(first(b.problems)), factorization = nothing,
        reuse = nothing, sink = nothing, stagesink = nothing, components = String[], stephistory::Bool = false)
    # compiled once whatever the arguments are (see transienttangent);
    # with `stephistory` the cotangent of the initial waves is that of the
    # history at the solve's step, as the noise's stationary start reads it
    @nospecialize targets factorization reuse sink stagesink components
    p = first(b.problems)
    sys = responsesystem(b, p, factorization, reuse)
    wh = adjointweights(weights, length(p.portimpedances), length(b.times))
    perturbation = isempty(components) ? nothing : componentperturbation(p, components, sys.backend; forcing = false)
    isnothing(perturbation) || recordedstates(b, perturbation)
    injection, ports = targetinjection(p, targets)
    checkadjointtargets(p, injection, targets)
    grid = stephistory ? nothing : initialgrid(b)
    # invoked dynamically on the untyped kept system
    result = Base.invokelatest(batchadjoint, b, wh, ndims(weights) == 2, quantity, injection, ports, sys, sink,
        stagesink, perturbation, reuse; stagebatched = sys.factorization isa BatchedLUFactorization,
        forcedreading = !ongrid(grid, lineprehistory(p, b.dt), b.dt))
    return (; result.currents, result.initialflux, result.initialrate,
        initialwaves = statewavescotangent(result.initialwaves, result.initialforced, p, b.dt, grid), result.initialstates,
        result.sensitivity)
end

# The tolerance of every row of a stage residual, `rows`, `(n, N, s)`,
# at the point its last evaluation took, with what an evaluation forms
# it from beside its own buffers: the `scale` of the row which the
# step's start sets, `(n, N, s)`, and the step's first evaluation
# completes, `first` until it has; the rates `v` at the step's start;
# the `limits`, the absolute tolerance, in the units of the scaled
# equations, and the relative one; the rows `point` of the inertialess
# directions; and, on the host, the incidence `junctions` of the
# junctions on the rows a step integrates, in magnitude, a column a row,
# and the rows `joined` it has entries of.
struct RowTolerance{A, M}
    rows::A
    scale::A
    v::M
    limits::Vector{Float64}
    point::Vector{Int}
    junctions::SparseMatrixCSC{Float64, Int}
    joined::Vector{Int}
    first::Base.RefValue{Bool}
end

# the second derivative of the flux of row `k` of column `j` at stage
# `st`, which a capacitor's current reads: the stage's row `a[st]` of the
# rule on the increments less its weight `w[st]` of the rate at the start
@inline function stagesecond(v, delta, k, j, a::NTuple{S, Any}, w, st) where {S}
    acc = -w[st]*@inbounds(v[k, j])
    for l in 1:S
        acc += a[st][l]*@inbounds(delta[k, j, l])
    end
    return acc
end

# Each row's tolerance, relative to the magnitudes of its own terms,
# with the absolute tolerance alone absolute: its right hand side, the
# currents of its capacitors and the flux terms of its inductors,
# element by element (see `pairterms!`), and the currents of its
# junctions, each summed in magnitude, so that a row whose terms cancel,
# a node coupled to a moving one, a coupled inductor's current or a node
# only junctions meet, is held to them rather than to their small net,
# two nodes a capacitor ties, moving together, to their capacitance to
# ground, and two an inductor ties to the flux across it, whatever flux
# a subnetwork nothing ties to ground sits at. A weak drive is then
# converged relative to itself, whatever a bias held on another row
# carries. A row the step integrates takes its capacitors' and its
# inductors' terms at the step's start, in `scale` with the right hand
# side (see `beginstep!`), and its junctions' currents at the end the
# step's first evaluation predicts (see `steptolerance!`), and its
# tolerance is the step's, which `beginstep!` sets but for the
# junctions; a row of an inertialess direction, an
# algebraic equation the point itself must meet, takes them at the
# stage increments `delta`, the stage values `X` and the junctions'
# currents `jwork` of the evaluation, so that the step's endpoint holds
# the equation relative to its terms there, as a start from it is
# checked (see `transientconsistency`). `work` and `work2` are `(n, N,
# s)` work; a device forms the same in its residual's kernel (see
# `stageresidualkernel!`).
function stagetolerance!(tol::RowTolerance, sys::TransientSystem, tab::LobattoCoefficients, delta, X, jwork, work, work2)
    isempty(tol.point) && return tol
    h = sys.h
    S = Val(stagecount(tab))
    a = ntuple(i -> ntuple(l -> entry(tab.ainv2, i, l)/h^2, S), S)
    w = ntuple(i -> tab.ainvone[i]/h, S)
    stagetolerance!(tol.rows, tol.scale, tol.v, tol.limits[1], tol.limits[2], tol.point, sys.Cpoint, sys.Lpoint, sys.RJtpoint,
        delta, X, jwork, a, w, work, work2)
    return tol
end
# the same behind a function barrier, of the rows `point`, on the first
# stage of the `(n, N, s)` work `q` and `terms`
function stagetolerance!(rows::Array{Float64, 3}, scale::Array{Float64, 3}, v::Matrix{Float64}, atol::Float64, rtol::Float64,
        point::Vector{Int}, Cpoint::SparseMatrixCSC, Lpoint::SparseMatrixCSC, Jpoint::SparseMatrixCSC, delta::Array{Float64, 3},
        X::Array{Float64, 3}, jwork::Array{Float64, 3}, a::NTuple{S, Any}, w, q::Array{Float64, 3},
        terms::Array{Float64, 3}) where {S}
    crows, cvals = rowvals(Cpoint), nonzeros(Cpoint)
    lrows, lvals = rowvals(Lpoint), nonzeros(Lpoint)
    jrows, jvals = rowvals(Jpoint), nonzeros(Jpoint)
    @inbounds for st in 1:S, col in axes(rows, 2)
        for i in point
            rows[i, col, st] = scale[i, col, st]
        end
        if !isempty(cvals)
            for k in axes(rows, 1)
                q[k, col, 1] = stagesecond(v, delta, k, col, a, w, st)
            end
            for i in point
                terms[i, col, 1] = 0.0
            end
            for j in axes(Cpoint, 2), e in nzrange(Cpoint, j)
                i = crows[e]
                terms[i, col, 1] += pairterm(cvals[e], i, j, q[i, col, 1], q[j, col, 1])
            end
            for i in point
                rows[i, col, st] = max(rows[i, col, st], terms[i, col, 1])
            end
        end
        if !isempty(lvals)
            for i in point
                terms[i, col, 1] = 0.0
            end
            for j in axes(Lpoint, 2), e in nzrange(Lpoint, j)
                i = lrows[e]
                terms[i, col, 1] += pairterm(lvals[e], i, j, X[i, col, st], X[j, col, st])
            end
            for i in point
                rows[i, col, st] = max(rows[i, col, st], terms[i, col, 1])
            end
        end
        if !isempty(jvals)
            for i in point
                terms[i, col, 1] = 0.0
            end
            for j in axes(Jpoint, 2), e in nzrange(Jpoint, j)
                terms[jrows[e], col, 1] += jvals[e]*abs(jwork[j, col, st])
            end
            for i in point
                rows[i, col, st] = max(rows[i, col, st], terms[i, col, 1])
            end
        end
        for i in point
            rows[i, col, st] = atol + rtol*rows[i, col, st]
        end
    end
    return rows
end

# The tolerance of the step from its first evaluation: that of the
# `rows` the step integrates which junctions meet, `joined`, raised to
# their junctions' currents at the last stage, the step's end as it is
# predicted, `jwork` in magnitude through `J`, the incidence of the
# junctions on those rows, a column a row; a device takes them into the
# rows' scale in its residual's kernel.
function steptolerance!(rows::Array{Float64, 3}, atol::Float64, rtol::Float64, J::SparseMatrixCSC, joined::Vector{Int},
        jwork::Array{Float64, 3})
    junctions, vals = rowvals(J), nonzeros(J)
    last = size(jwork, 3)
    @inbounds for col in axes(rows, 2), i in joined
        js = 0.0
        for e in nzrange(J, i)
            js += vals[e]*abs(jwork[junctions[e], col, last])
        end
        t = atol + rtol*js
        for st in axes(rows, 3)
            rows[i, col, st] = max(rows[i, col, st], t)
        end
    end
    return rows
end

# The stage residual of a batch before the blocks' sources: the
# products of the increments and the junction currents at the stage
# values `X`, kept in `cwork`, `gwork`, `phi`, `jwork` and `junction`,
# summed with the state's stiffness `lx` and the right hand side.
function stageresidual!(residual, sys::TransientSystem, tab::LobattoCoefficients, delta, lx, X, phi, junction, jwork,
        cwork, gwork, rhs)
    h = sys.h
    S = Val(stagecount(tab))
    for i in axes(delta, 3)
        stepmul!(stage(cwork, i), sys.C, stage(delta, i))
        stepmul!(stage(gwork, i), sys.G, stage(delta, i))
        stepmul!(stage(phi, i), sys.RJ, stage(X, i))
    end
    if allsinusoidal(sys.relations)
        jwork .= sys.lmolj .* sin.(phi)
    else
        relationinto!(jwork, sys.relations, phi)
        jwork .= sys.lmolj .* jwork
    end
    for i in axes(delta, 3)
        stepmul!(stage(junction, i), sys.RJt, stage(jwork, i))
        stepmul!(stage(residual, i), sys.L, stage(delta, i))
    end
    cs = ntuple(l -> stage(cwork, l), S)
    gs = ntuple(l -> stage(gwork, l), S)
    for i in axes(delta, 3)
        row = StageRow(ntuple(l -> entry(tab.ainv2, i, l)/h^2, S), ntuple(l -> entry(tab.ainv, i, l)/h, S))
        broadcast!(row, stage(residual, i), stage(residual, i), lx, stage(junction, i), stage(rhs, i), cs..., gs...)
    end
    return residual
end

# A row of a stage's residual from the stiffness's product `r` on the
# increment, the stiffness on the state `lx`, the junction current `j`,
# the right hand side `b` and the products of every stage's increment with
# the capacitance and the conductance, weighted by the stage's row of the
# inverse tableau's square and of the inverse: the terms summed in a fixed
# order, from the state's.
struct StageRow{S}
    wc::NTuple{S, Float64}
    wg::NTuple{S, Float64}
end
@inline function (row::StageRow{S})(r, lx, j, b, cg::Vararg{Any, M}) where {S, M}
    acc = lx + j - b
    for l in 1:S
        acc += row.wc[l]*cg[l]
    end
    for l in 1:S
        acc += row.wg[l]*cg[S + l]
    end
    return r + acc
end

# the arrays of a device matrix a fused kernel reads
devicerows(A::DeviceValuedSparseMatrix) = (; rowptr = rowpointer(A), colind = columnindices(A), nzval = A.nzval)

# The wait for the work a device has been given, before a step reads its
# residuals: the CUDA extension polls the stream, yielding to the
# session's other tasks, so that the read's own synchronization finds the
# work done rather than handing the wait to a thread that wakes later;
# nothing elsewhere.
awaitdevice(backend) = nothing

# A read of the device array `dev` into the host array `host` which the
# host awaits later (`awaitread`) on the handle `handle`: the CUDA
# extension copies into page-locked memory (`pinnedhost`) without waiting
# and marks the copy's place in the stream with the handle, an event
# (`readhandle`); elsewhere the copy is made at once.
readlater!(handle, host, dev) = (copyto!(host, dev); nothing)
awaitread(handle) = nothing
readhandle(backend) = nothing
pinnedhost(backend, a) = a

# The same on a device in two launches and one copy: the junctions'
# phases and currents, then every row's products, its sum, the stage
# values `X = x + delta` and the maxima of its block of rows, folded into
# the columns' maxima of the evaluation's `slot` on the device and, where
# `fetch`, copied into the host's `maxima` (see `columnmaxima!`); the
# blocks' maxima of the state and the right hand side are the step's, set
# once at its start (see `stepbeginkernel!`). Each product is summed in
# the order of the device's sparse product and the residual in that of the
# host's broadcast, so the values are those of the host's products and
# broadcasts. With `from = (y, steps, c)` the increments are the trial
# point `y - steps c`, in the order of `trialpoint!`'s broadcast, which
# the first launch forms where it reads it and writes into `delta`. A
# relation other than the Josephson one takes its currents from its own
# broadcast between the two, and the blocks' reflected waves `source`, or
# nothing, are subtracted from the sum. The conditions whose entry of the
# device vector `skip` is nonzero are not evaluated: their columns and
# their slot's maxima are left as they were.
function devicestageresidual!(residual, maxima, devicemaxima, slot::Int, fetch::Bool, sys::TransientSystem,
        tab::LobattoCoefficients, delta, x, lx, X, phi, jwork, rhs, rowtol, source; from = nothing, skip = devicemaxima.none)
    h = sys.h
    backend = sys.backend
    sinusoidal = allsinusoidal(sys.relations)
    totrial = !isnothing(from)
    y, steps, c = totrial ? from : (delta, sys.lmolj, delta)
    if size(phi, 1) > 0 || totrial
        RJ = devicerows(sys.RJ)
        stagephaseskernel!(backend, 64)(phi, jwork, delta, RJ.rowptr, RJ.colind, RJ.nzval, x, y, steps, c, totrial,
            sys.lmolj, sinusoidal, skip; ndrange = (max(size(phi, 1), totrial ? size(delta, 1) : 0), size(delta, 2), size(delta, 3)))
        if !sinusoidal && size(phi, 1) > 0
            relationinto!(jwork, sys.relations, phi)
            jwork .= sys.lmolj .* jwork
        end
    end
    S = Val(stagecount(tab))
    a = ntuple(i -> ntuple(l -> entry(tab.ainv2, i, l)/h^2, S), S)
    b = ntuple(i -> ntuple(l -> entry(tab.ainv, i, l)/h, S), S)
    partial, finals, gens = devicemaxima.partial, devicemaxima.finals, devicemaxima.gens
    # the generation of the slot's maxima this evaluation folds into, the
    # other cleared for its next
    gen = 3 - gens[slot]
    gens[slot] = gen
    w = ntuple(i -> tab.ainvone[i]/h, S)
    first = rowtol.first[]
    rowtol.first[] = false
    stageresidualkernel!(backend, (ROWGROUP, 1))(residual, X, rowtol.rows, delta, devicemaxima.bits, partial, slot, gen,
        devicerows(sys.C), devicerows(sys.G), devicerows(sys.L), devicerows(sys.RJt), devicerows(sys.Cpoint),
        devicerows(sys.Lpoint), devicerows(sys.RJtstart), devicerows(sys.RJtpoint), x, rowtol.v, jwork, lx, rhs, rowtol.scale, first,
        isnothing(source) ? delta : source, !isnothing(source), skip, a, b, w, rowtol.limits[1], rowtol.limits[2];
        ndrange = (ROWGROUP*size(partial, 2), size(residual, 2)))
    n = COLUMNMAXIMA*size(finals, 2)
    fetch && (awaitdevice(backend); copyto!(maxima, (slot - 1)*n + 1, finals, LinearIndices(finals)[1, 1, slot, gen], n))
    return residual
end

# the stage residual of a batch on `(n, N, 2)` stage
# increments with the states as the columns of `x`, and its norm per
# column weighted by the tolerance `rowtol` of each row, from the
# columns' maxima in the evaluation's `slot` of the host's `maxima`,
# reduced on a device from the blocks' maxima in `devicemaxima` (see
# `columnmaxima!`). Without `fetch` a device leaves the maxima in its
# slot, and the norms and the floor to `batchfinish!`; a device
# evaluates only the conditions whose entry of `skip`, where given, is
# zero (see `devicestageresidual!`).
function batchresidual!(norms, residual, sys::TransientSystem, tab::LobattoCoefficients, delta, x, lx, X,
        phi, junction, jwork, cwork, gwork, rhs, roundoff, maxima, devicemaxima, slot::Int, blockcol, rowtol, dwork,
        @nospecialize(rw::Union{Nothing, AbstractRationalWork}); fetch::Bool = true, from = nothing, skip = nothing)
    # the trial point `y - steps c` of `from = (y, steps, c)`, taken by a
    # device's evaluation in its own launch
    (isnothing(from) || !(sys.backend isa CPU || !isnothing(rw))) || trialpoint!(delta, from...)
    # the rational blocks' reflected waves at the stages, from their states
    # and the incident waves, as sources on their rows
    if sys.backend isa CPU || !isnothing(rw)
        X .= x .+ delta
        isnothing(rw) || rationalsources!(rw, sys, delta, X)
    end
    if sys.backend isa CPU
        stageresidual!(residual, sys, tab, delta, lx, X, phi, junction, jwork, cwork, gwork, rhs)
        if !isnothing(rw)
            for i in axes(residual, 3)
                stage(residual, i) .-= stage(rw.source, i)
            end
        end
        # the step's tolerance from its first evaluation and that of the
        # inertialess directions' rows at the point, on the products'
        # work, which the residual no longer needs, the weighted norm per
        # column over the stages, and the floor
        if rowtol.first[]
            steptolerance!(rowtol.rows, rowtol.limits[1], rowtol.limits[2], rowtol.junctions, rowtol.joined, jwork)
            rowtol.first[] = false
        end
        stagetolerance!(rowtol, sys, tab, delta, X, jwork, cwork, gwork)
        columnmaxima!(view(maxima, :, :, slot), residual, rowtol.rows, delta, x, X, jwork, rhs, Val(stagecount(tab)))
    else
        devicestageresidual!(residual, maxima, devicemaxima, slot, fetch, sys, tab, delta, x, lx, X, phi, jwork, rhs, rowtol,
            isnothing(rw) ? nothing : rw.source; from = isnothing(rw) ? from : nothing,
            skip = isnothing(skip) ? devicemaxima.none : skip)
        fetch || return nothing
    end
    batchfinish!(norms, roundoff, view(maxima, :, :, slot), sys, tab, residual, delta, x, X, phi, jwork, rhs, rowtol,
        cwork, gwork, blockcol, dwork, rw)
    return nothing
end

# The norms and the floor of an evaluation from its columns' maxima `m`
# on the host; false, the floor left unset, where it needs the
# evaluation's own buffers (see `residualroundoff!`) and `excess`
# does not allow it.
function batchfinish!(norms, roundoff, m, sys::TransientSystem, tab::LobattoCoefficients, residual, delta, x, X, phi,
        jwork, rhs, rowtol, cwork, gwork, blockcol, dwork, @nospecialize(rw::Union{Nothing, AbstractRationalWork});
        excess::Bool = true)
    for j in eachindex(norms)
        norms[j] = m[1, j]
    end
    # the floor, on the products' work, which the residual no longer needs
    return residualroundoff!(roundoff, norms, m, sys, tab, residual, delta, x, X, phi, jwork, rhs, rowtol, cwork, gwork,
        blockcol, dwork, rw; excess)
end

# an increment of the trial point `y - s c` where `totrial`, of `y`
# otherwise
@inline trialvalue(y, c, s, totrial::Bool, k, j, st) = @inbounds totrial ? y[k, j, st] - s*c[k, j, st] : y[k, j, st]

# The stage phases of the junctions of every condition, `RJ X` at both
# stages with the stage values `X = x + delta`, the increments `delta`
# those of `trialvalue`, and under the Josephson relation their currents
# `lmolj sin`, one work item per junction, condition and stage: each
# product summed in the order of the device's sparse product, so that
# the values are those of the products and broadcasts it fuses. Where
# `totrial`, a work item per row writes that row's increments of the
# trial point into `delta` too. A condition whose entry of `skip` is
# nonzero is skipped.
@kernel function stagephaseskernel!(phi, jwork, delta, @Const(rowptr), @Const(colind), @Const(nzval), @Const(x),
        @Const(y), @Const(steps), @Const(c), totrial::Bool, @Const(lmolj), sinusoidal::Bool, @Const(skip))
    k, j, st = @index(Global, NTuple)
    @inbounds if skip[j] == 0
        s = totrial ? steps[j] : 0.0
        if k <= size(phi, 1)
            acc = 0.0
            for e in Int(rowptr[k]):Int(rowptr[k + 1]) - 1
                q = Int(colind[e])
                acc += nzval[e]*(x[q, j] + trialvalue(y, c, s, totrial, q, j, st))
            end
            phi[k, j, st] = acc
            sinusoidal && (jwork[k, j, st] = lmolj[k]*sin(acc))
        end
        totrial && k <= size(delta, 1) && (delta[k, j, st] = trialvalue(y, c, s, totrial, k, j, st))
    end
end

# the product of row `i` of a device matrix with column `j` of stage
# `st` of `X`, in the order of the device's sparse product
@inline function stagerowproduct(rowptr, colind, nzval, X, i, j, st)
    acc = 0.0
    @inbounds for e in Int(rowptr[i]):Int(rowptr[i + 1]) - 1
        acc += nzval[e]*X[Int(colind[e]), j, st]
    end
    return acc
end

# the products of row `i` with column `j` of every stage, one per
# entry of the coefficients `a`, whose type fixes the stage count
@inline stagerowproducts(M, X, i, j, a::NTuple{S, Any}) where {S} =
    ntuple(l -> stagerowproduct(M.rowptr, M.colind, M.nzval, X, i, j, l), Val(S))

# `(r + (t + a_st1 c_1 + ... + a_sts c_s + b_st1 g_1 + ... +
# b_st(s-1) g_(s-1))) + b_sts g_s`, the terms of stage `st`'s row added to
# its stiffness product `r` one after another, in a fixed order
@generated function stagerowterms(r, t, a::NTuple{S, Any}, b, c, g, st) where {S}
    ex = :t
    for l in 1:S
        ex = :($ex + a[st][$l]*c[$l])
    end
    for l in 1:S - 1
        ex = :($ex + b[st][$l]*g[$l])
    end
    return :(Base.@_inline_meta; @inbounds (r + $ex) + b[st][$S]*g[$S])
end

# the stage values of row `i` and column `j`, one per entry of `e`
@inline stageentries(X, i, j, e::NTuple{S, Any}) where {S} = ntuple(l -> @inbounds(X[i, j, l]), Val(S))

# The rows of a device's column maxima: those of the residual weighted
# by its tolerance, of the residual over its tolerance, of the increments,
# the state, the junction currents, the stage values and the right hand
# side (see `columnmaxima!`); the work items of a workgroup over a block
# of a column's rows, which a fused kernel reduces its maxima over.
const COLUMNMAXIMA = 7
const ROWGROUP = 64

# The device arrays of the column maxima of `N` columns of `n` rows: the
# maxima of each column's blocks of `ROWGROUP` rows, and the maxima of
# each column, a slot each for the evaluations at the base point and at
# the trial, in two generations, an evaluation folding its blocks into
# one and clearing the other for the slot's next (see
# `stageresidualkernel!`), `gens` the one each slot's last evaluation
# wrote, `bits` the same array as unsigned integers, and a zero per
# column, which an evaluation of every column passes as the columns it
# skips.
function devicecolumnmaxima(backend, n::Int, N::Int)
    finals = backendzeros(backend, Float64, COLUMNMAXIMA, N, 2, 2)
    return (; partial = backendzeros(backend, Float64, COLUMNMAXIMA, max(cld(n, ROWGROUP), 1), N), finals,
        bits = reinterpret(UInt64, finals), gens = [2, 2], none = backendzeros(backend, Int32, N))
end

# The stage residual of every row and condition, one work item each: the
# capacitive, conductive, stiffness and junction products of the stages'
# increments and currents summed into the residual in the order of the
# broadcast this fuses, less the blocks' `source` where `hassource`, the
# stage values `X = x + delta`, each row's tolerance `atol + rtol
# max(scale_i, c_i, l_i, j_i)`, `c`, `l` and `j` the capacitors', the
# inductors' and the junctions' terms there of a row of an inertialess
# direction, as `stagetolerance!` takes them, in its order, the scale
# completed by the junctions' currents at the last stage of the rows
# the step integrates at the step's `first` evaluation (see
# `steptolerance!`), and
# the maxima of a workgroup's block of
# rows of the residual weighted by its tolerance, over it, the increments,
# the junction currents its rows read and the stage values, with the
# step's of the state and the right hand side from `partial` (see
# `stepbeginkernel!`), folded into the columns' maxima
# `finals[:, j, slot, gen]` by an atomic maximum of their bit patterns,
# which order as the nonnegative values do, the other generation cleared
# for the slot's next evaluation. Every junction touches a node, so every
# current is read by a row. The ndrange covers whole workgroups; the items
# past the last row take part in the reduction alone, as do all the items
# of a condition whose entry of `skip` is nonzero, which only clear the
# other generation.
@kernel function stageresidualkernel!(residual, X, rowtol, @Const(delta), finals, @Const(partial), slot, gen, @Const(C),
        @Const(G), @Const(L), @Const(RJt), @Const(Cpoint), @Const(Lpoint), @Const(Jstart), @Const(Jpoint), @Const(x), @Const(v), @Const(jwork), @Const(lx),
        @Const(rhs), scale, first::Bool, @Const(source), hassource::Bool, @Const(skip), a, b, w, atol, rtol)
    i, j = @index(Global, NTuple)
    item = @index(Local, Linear)
    blk = @index(Group, NTuple)[1]
    local5 = @localmem Float64 (ROWGROUP, 5)
    weighted, over, dm, jm, Xm = 0.0, 0.0, 0.0, 0.0, 0.0
    active = @inbounds skip[j] == 0
    @inbounds if active && i <= size(residual, 1)
        c = stagerowproducts(C, delta, i, j, a)
        g = stagerowproducts(G, delta, i, j, a)
        for st in 1:length(a)
            jn = 0.0
            for e in Int(RJt.rowptr[i]):Int(RJt.rowptr[i + 1]) - 1
                cur = jwork[Int(RJt.colind[e]), j, st]
                jn += RJt.nzval[e]*cur
                jm = bitmax(jm, abs(cur))
            end
            r = stagerowproduct(L.rowptr, L.colind, L.nzval, delta, i, j, st)
            r = stagerowterms(r, (lx[i, j] + jn) - rhs[i, j, st], a, b, c, g, st)
            hassource && (r = r - source[i, j, st])
            residual[i, j, st] = r
            d = delta[i, j, st]
            Xv = x[i, j] + d
            X[i, j, st] = Xv
            qi, cabs, labs, jabs = stagesecond(v, delta, i, j, a, w, st), 0.0, 0.0, 0.0
            for e in Int(Cpoint.rowptr[i]):Int(Cpoint.rowptr[i + 1]) - 1
                col = Int(Cpoint.colind[e])
                cabs += pairterm(Cpoint.nzval[e], i, col, qi, stagesecond(v, delta, col, j, a, w, st))
            end
            for e in Int(Lpoint.rowptr[i]):Int(Lpoint.rowptr[i + 1]) - 1
                col = Int(Lpoint.colind[e])
                labs += pairterm(Lpoint.nzval[e], i, col, Xv, x[col, j] + delta[col, j, st])
            end
            for e in Int(Jpoint.rowptr[i]):Int(Jpoint.rowptr[i + 1]) - 1
                jabs += Jpoint.nzval[e]*abs(jwork[Int(Jpoint.colind[e]), j, st])
            end
            sc = scale[i, j, st]
            if first
                js = 0.0
                for e in Int(Jstart.rowptr[i]):Int(Jstart.rowptr[i + 1]) - 1
                    js += Jstart.nzval[e]*abs(jwork[Int(Jstart.colind[e]), j, length(a)])
                end
                sc = bitmax(sc, js)
                scale[i, j, st] = sc
            end
            ra, t = abs(r), atol + rtol*bitmax(bitmax(bitmax(sc, cabs), labs), jabs)
            rowtol[i, j, st] = t
            weighted = bitmax(weighted, ra/t)
            over = bitmax(over, ifelse(ra > t, ra, 0.0))
            dm = bitmax(dm, abs(d))
            Xm = bitmax(Xm, abs(Xv))
        end
    end
    @inbounds local5[item, 1], local5[item, 2], local5[item, 3], local5[item, 4], local5[item, 5] = weighted, over, dm, jm, Xm
    @synchronize
    stride = ROWGROUP ÷ 2
    while stride > 0
        if item <= stride
            @inbounds for q in 1:5
                local5[item, q] = bitmax(local5[item, q], local5[item + stride, q])
            end
        end
        @synchronize
        stride ÷= 2
    end
    # a work item per row of the maxima
    if item <= COLUMNMAXIMA
        @inbounds begin
            m = item == 4 || item == 7 ? partial[item, blk, j] : local5[1, item - (item > 4)]
            active && Atomix.@atomic max(finals[item, j, slot, gen], reinterpret(UInt64, m))
            finals[item, j, slot, 3 - gen] = zero(UInt64)
        end
    end
end


# The largest magnitudes of each column of a stage residual `res`, `(n,
# N, 2)`, and of what its roundoff floor reads, the rows of `maxima`,
# `(COLUMNMAXIMA, N)`, on the host: the residual weighted by the
# tolerance `tol` of its row, `max_i |r_i|/tol_i`, which is at most one
# where every row is within its own tolerance; the largest residual of a
# row over its tolerance, zero where none is; and the largest increment
# `delta`, state `x`, junction current `jcur`, stage value `X` and right
# hand side `rhs`. A device takes them in its residual's kernel (see
# `devicestageresidual!`); a maximum does not round, so the values are
# this loop's. The stage count `S` is the rule's, known to the compiler,
# which unrolls the stages' loop.
function columnmaxima!(maxima::AbstractMatrix{Float64}, res, tol, delta, x, X, jcur, rhs, ::Val{S}) where {S}
    @inbounds for col in axes(res, 2)
        weighted, over, dm, xm, jm, Xm, rm = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        for row in axes(res, 1)
            xm = max(xm, abs(x[row, col]))
            for i in 1:S
                r, t = abs(res[row, col, i]), tol[row, col, i]
                weighted = max(weighted, r/t)
                over = max(over, ifelse(r > t, r, 0.0))
                dm = max(dm, abs(delta[row, col, i]))
                Xm = max(Xm, abs(X[row, col, i]))
                rm = max(rm, abs(rhs[row, col, i]))
            end
        end
        for i in 1:S, k in axes(jcur, 1)
            jm = max(jm, abs(jcur[k, col, i]))
        end
        maxima[1, col], maxima[2, col], maxima[3, col], maxima[4, col] = weighted, over, dm, xm
        maxima[5, col], maxima[6, col], maxima[7, col] = jm, Xm, rm
    end
    return maxima
end

# the units of roundoff each term of a step's residual is taken to carry,
# in the cheap bound of a column and in the bound of each row, which a
# column is routed between, so that the two must agree, and in the floor
# of the projection onto the constraints (`constraintresidual!`), a
# residual of the same terms along the constraints' directions
const RESIDUALROUNDOFF = ROUNDOFFUNITS*eps(Float64)

# the roundoff of the blocks' reflected waves per unit of their bound,
# a unit for each stacked state they sum, in the cheap bound and in the
# bound of each row alike
blockroundoff(cp::RationalCoupling) = cp.nstates*eps(Float64)

# The roundoff floor of each column's residual just formed, in the units
# of its weighted norm, which Newton stops on where a row cannot reach
# its tolerance: the column's norm where every row over its tolerance is
# at its own rounding, and zero otherwise. It is decided in two stages.
# The cheap one bounds the rounding of every term by a row sum of its
# matrix times the largest entry it multiplies, an upper bound of any
# row's rounding from a few reductions of the column: the capacitance,
# conductance and stiffness on the increments, the stiffness on the
# state, the junction currents and the rounding of their phases, whose
# difference of node fluxes may be far larger than the phase, the right
# hand side, and the blocks' reflected waves. A column with a row over
# its tolerance by more than that has not converged, and one without a
# row over its tolerance has. For a column in between, the rounding is
# bounded row by row from each row's own terms (see
# `stepresidualexcess!`), and the column is at its floor when every
# row's residual lies within its tolerance or that row's own rounding. A
# quiet node with a large capacitance, or a block's state far from
# another's, then sets the threshold of its own rows and not of the
# others. Base and trial evaluations keep separate floors, as they keep
# separate norms.
function residualroundoff!(roundoff, norms, maxima, sys::TransientSystem, tab::LobattoCoefficients,
        residual, delta, x, X,
        phi, jwork, rhs, rowtol, bound, work, blockcol, dwork, @nospecialize(rw::Union{Nothing, AbstractRationalWork});
        excess::Bool = true)
    cs, gs, ls, js, jr = sys.rowsums
    h = sys.h
    a2, a1 = maximum(abs, tab.ainv2)/h^2, maximum(abs, tab.ainv)/h
    cp = sys.collocation.coupling
    if isnothing(rw) || isnothing(cp)
        fill!(blockcol, 0.0)
    else
        # the increments' and stage values' terms here, where `maxima` is
        # typed: a view passed through the blocks' dispatch is boxed
        pd, px, _ = cp.Prows
        for j in eachindex(blockcol)
            blockcol[j] = pd*maxima[3, j] + px*maxima[6, j]
        end
        stackedscatterbound!(blockcol, rw, cp)
    end
    # the cheap bound from the column maxima (see `columnmaxima!`), per
    # unit of the increments, the state, the junction currents, the stage
    # values' phases and the right hand side, with the blocks' bound
    s = length(tab.c)
    rounding, jphase = s*a2*cs + s*a1*gs + ls, js*relationslope(sys, phi, dwork)
    for j in eachindex(roundoff)
        roundoff[j] = RESIDUALROUNDOFF*(rounding*maxima[3, j] + ls*maxima[4, j] + jr*maxima[5, j] + jphase*maxima[6, j] +
            maxima[7, j]) + blockcol[j]
    end
    between = j -> norms[j] > 1 && maxima[2, j] <= roundoff[j]
    if !any(between, eachindex(norms))
        fill!(roundoff, 0.0)
        return true
    end
    excess || return false
    over = stepresidualexcess!(bound, sys, a2, a1, residual, delta, x, X, phi, jwork, rhs, work, dwork, rw, rowtol)
    for j in eachindex(norms)
        roundoff[j] = between(j) && over[j] <= 1 ? norms[j] : 0.0
    end
    return true
end

# The cheap bound of the rounding of the blocks' reflected waves per
# column into the host vector `out`: the largest row sum of the output
# terms' `|S|` at the stages' weights times a bound of the stacked states'
# terms, in as many units of roundoff as the states it sums. On entry
# `out` holds the increments' and stage values' terms, the largest row
# sums of `|P_d|` and `|P_x|` times the column's largest increment and
# stage value (see `columnmaxima!`); the largest row sum of `|P_z|` times
# the column's largest state and the largest of the start's terms are
# added here. Typed on the work, so that the callers, which hold it
# unspecialized, reach it through one dispatch.
function stackedscatterbound!(out, rw::RationalWork, cp::RationalCoupling)
    s1 = sum(j -> abs(rw.weights[j, 1])*cp.SCrows[j], eachindex(cp.SCrows))
    s2 = sum(j -> abs(rw.weights[j, 2])*cp.SCrows[j], eachindex(cp.SCrows))
    weight = blockroundoff(cp)*max(s1, s2)
    pz = cp.Prows[3]
    z, ys = rw.z, rw.ystartabs
    if z isa Array
        @inbounds for col in axes(z, 2)
            zm, ym = 0.0, 0.0
            for k in axes(z, 1)
                zm = max(zm, abs(z[k, col]))
            end
            if cp.start
                for k in axes(ys, 1)
                    ym = max(ym, ys[k, col])
                end
            end
            out[col] = weight*(out[col] + pz*zm + ym)
        end
    else
        zm = vec(Array(maximum(abs, z; dims = 1, init = 0.0)))
        ym = cp.start ? vec(Array(maximum(ys; dims = 1, init = 0.0))) : zeros(length(out))
        out .= weight .* (out .+ pz .* zm .+ ym)
    end
    return out
end

# The excess of a step's residual over its rounding, row by row (see
# `residualexcess`), each row's bound from its own terms: the matrices of
# `stagerounding!` on the increments, the stiffness on the state, the
# junction currents `|RJ'| |lmolj relation(phi)|` from `jwork`, which is
# then overwritten, the rounding of the junction phases of the stage
# values `X`, the right hand side, and the blocks' `|S| |y|`, weighted by
# the tolerance `rowtol` of each row. `bound` and `work` are `(n, N, 2)`
# work.
function stepresidualexcess!(bound, sys::TransientSystem, a2, a1, residual, delta, x, X, phi, jwork, rhs, work, dwork,
        @nospecialize(rw::Union{Nothing, AbstractRationalWork}), rowtol)
    dsum, prod = stage(work, 1), stage(work, 2)
    stagerounding!(bound, sys, a2, a1, delta, dsum, prod)
    dsum .= abs.(x)
    stepmul!(prod, sys.Labs, dsum)
    for i in axes(bound, 3)
        stage(bound, i) .+= prod
    end
    if size(jwork, 1) > 0
        jwork .= abs.(jwork)
        for i in axes(jwork, 3)
            stepmul!(prod, sys.RJtabs, stage(jwork, i))
            stage(bound, i) .+= prod
        end
        junctionrounding!(bound, sys, phi, X, dsum, stage(jwork, 1), dwork, prod)
    end
    bound .= RESIDUALROUNDOFF .* (bound .+ abs.(rhs))
    if !isnothing(rw)
        reflectedwavesbound!(rw, sys.collocation.coupling)
        bound .+= blockroundoff(sys.collocation.coupling) .* rw.sbound
    end
    return residualexcess(residual, bound, rowtol.rows)
end


"""
    stageweights!(rw::RationalWork, sys::TransientSystem, t0, h, tab)

Set the weights of the output terms of the rational blocks at the stage
times `t0 + c_i h` of the step from `t0` about to be formed, which the
reflected waves at the stages read; the weight of the unconverted
response is one and those of the modulated outputs of the pumped blocks
their modulation at the time. A circuit without a pumped block has only
the first, and its weights never change.
"""
function stageweights!(rw::RationalWork, sys::TransientSystem, t0, h, tab::LobattoCoefficients)
    size(rw.weights, 1) == 1 && return rw
    cp = sys.collocation.coupling
    for i in axes(rw.weights, 2)
        modulationweights!(view(rw.weights, :, i), sys.problem, cp, t0 + tab.c[i]*h)
    end
    return rw
end

# the correction of a work, built on first use
function stagecorrectionwork!(rw::RationalWork, sys::TransientSystem)
    isnothing(rw.correction) || return rw.correction
    cp = sys.collocation.coupling
    backend = sys.backend
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    s = size(rw.weights, 2)
    n = size(cp.Phost, 2) ÷ s
    ports = cp.modulated
    np, nw = length(ports), length(cp.W)
    r = s*np
    m = size(rw.z, 2)
    Ucols = allocate(n, np)
    copyto!(Ucols, Matrix(cp.Shost[:, ports]))
    sc = StageCorrection(Ucols, allocate(n, m, s, r), zeros(np, r, m, nw), LU{Float64,Matrix{Float64},Vector{Int}}[],
        allocate(n, m, s), allocate(n, m, s), allocate(np, m), zeros(np, m), zeros(r, m), allocate(m, r), zeros(m, r),
        zeros(r, r))
    rw.correction = sc
    return sc
end

# The pieces of the correction which depend on the factorization, built
# on the current one after a refresh: the solves `K = J*^(-1) U` with the
# products `W_ij K`; then the step's `M`.
function stagefactors!(rw::RationalWork, sys::TransientSystem, bf::AbstractBatchFactor, tab::LobattoCoefficients, rc, zc)
    sys.collocation.pumped || return nothing
    cp = sys.collocation.coupling
    sc = stagecorrectionwork!(rw, sys)
    np, nw = length(cp.modulated), length(cp.W)
    for col in 1:size(rw.weights, 2)*np
        i, q = (col - 1) ÷ np + 1, (col - 1) % np + 1
        fill!(sc.rhs, 0)
        view(sc.rhs, :, :, i) .= view(sc.Ucols, :, q)
        batchtransform!(sc.sol, sc.rhs, bf, tab, rc, zc)
        view(sc.K, :, :, :, col) .= sc.sol
        stack!(rw.dstack, sc.sol)
        for w in 1:nw
            stepmul!(sc.y, cp.W[w], rw.dstack)
            copyto!(sc.ys, sc.y)
            view(sc.Q, :, col, :, w) .= sc.ys
        end
    end
    stagemultipliers!(rw, sys)
    return nothing
end

# The pieces of the correction at the step's weights, from those of the
# factorization: `M` per column. The term `w` of `W` is stage `i` and
# converted output `j`, the frozen operator's weight of which is zero, so
# its weight is the step's own.
function stagemultipliers!(rw::RationalWork, sys::TransientSystem)
    sys.collocation.pumped || return nothing
    sc = rw.correction
    isnothing(sc) && return nothing
    cp = sys.collocation.coupling
    s = size(rw.weights, 2)
    np, nw = length(cp.modulated), length(cp.W)
    nmod = nw ÷ s
    r = s*np
    weight = w -> rw.weights[(w - 1) % nmod + 2, (w - 1) ÷ nmod + 1]
    empty!(sc.M)
    for c in axes(sc.Q, 3)
        Mc = sc.Mh
        fill!(Mc, 0)
        for k in 1:r
            Mc[k, k] = 1
        end
        for w in 1:nw
            d = weight(w)
            iszero(d) && continue
            i = (w - 1) ÷ nmod + 1
            view(Mc, (i - 1)*np + 1:i*np, :) .-= d .* view(sc.Q, :, :, c, w)
        end
        push!(sc.M, lu(Mc))
    end
    return nothing
end

# the products on the block's rows at the stages of a stage stack `c`,
# `V' c`, into the host copy `sc.yh` as `(r, m)` stage major
function stagerows!(sc::StageCorrection, rw::RationalWork, cp::RationalCoupling, c)
    np, nw = length(cp.modulated), length(cp.W)
    nmod = nw ÷ size(rw.weights, 2)
    stack!(rw.dstack, c)
    fill!(sc.yh, 0)
    for w in 1:nw
        i = (w - 1) ÷ nmod + 1
        d = rw.weights[(w - 1) % nmod + 2, i]
        iszero(d) && continue
        stepmul!(sc.y, cp.W[w], rw.dstack)
        copyto!(sc.ys, sc.y)
        view(sc.yh, (i - 1)*np + 1:i*np, :) .-= d .* sc.ys
    end
    return sc.yh
end

# the correction of a solution `c` of the frozen operator, `(n, m, 2)`,
# to that of the true one
function stagecorrect!(c, rw::RationalWork, sys::TransientSystem)
    sys.collocation.pumped || return c
    sc = rw.correction
    isnothing(sc) && return c
    cp = sys.collocation.coupling
    r = size(rw.weights, 2)*length(cp.modulated)
    yh = stagerows!(sc, rw, cp, c)
    for cc in axes(sc.zh, 1)
        view(sc.zh, cc, :) .= sc.M[cc] \ view(yh, :, cc)
    end
    copyto!(sc.z, sc.zh)
    for col in 1:r
        c .-= view(sc.K, :, :, :, col) .* reshape(view(sc.z, :, col), 1, :, 1)
    end
    return c
end

# the same at the endpoint of a step, which its reading and the resting
# waves see
function endweights!(rw::RationalWork, sys::TransientSystem, t)
    size(rw.weights, 1) == 1 && return rw
    modulationweights!(rw.endweights, sys.problem, sys.collocation.coupling, t)
    return rw
end

# the reflected waves at the stages from the stacked states `rw.ystack`,
# scattered onto the blocks' rows into `rw.source`: the terms weighted by
# the stage's weights
function reflectedwaves!(rw::RationalWork, cp::RationalCoupling)
    nz = cp.nstates
    for i in axes(rw.weights, 2)
        yi = view(rw.ystack, (i - 1)*nz + 1:i*nz, :)
        si = stage(rw.source, i)
        fill!(si, 0)
        for j in eachindex(cp.SC)
            w = rw.weights[j, i]
            iszero(w) && continue
            stepmul!(rw.swork, cp.SC[j], yi)
            si .+= w .* rw.swork
        end
    end
    return rw
end

# The rounding of `reflectedwaves!` per unit of roundoff: the same sum
# with every entry in magnitude, so a scatter row reaches only the states
# it multiplies. `|S| |y|` rather than `norm(S) norm(y)`, which for a fit
# whose poles span decades overstates the sum by as many. The stacked
# states are taken as the magnitudes of the terms they sum, `|P_d|
# |delta| + |P_x| |X| + |P_z| |z|` and the start's (see
# `rationalsources!`), so that a state small beside the incident waves
# and the states it is formed from carries their rounding.
function reflectedwavesbound!(rw::RationalWork, cp::RationalCoupling)
    nz = cp.nstates
    rw.tstack .= abs.(rw.dstack)
    stepmul!(rw.yabs, cp.Pdabs, rw.tstack)
    rw.tstack .= abs.(rw.xstack)
    stepmul!(rw.ywork, cp.Pxabs, rw.tstack)
    rw.yabs .+= rw.ywork
    rw.zwork .= abs.(rw.z)
    stepmul!(rw.ywork, cp.Pzabs, rw.zwork)
    rw.yabs .+= rw.ywork
    cp.start && (rw.yabs .+= rw.ystartabs)
    for i in axes(rw.weights, 2)
        yi = view(rw.yabs, (i - 1)*nz + 1:i*nz, :)
        si = stage(rw.sbound, i)
        fill!(si, 0)
        for j in eachindex(cp.SCabs)
            w = abs(rw.weights[j, i])
            iszero(w) && continue
            stepmul!(rw.swork, cp.SCabs[j], yi)
            si .+= w .* rw.swork
        end
    end
    return rw
end

# the transpose: multipliers `mu` on the blocks' rows at the stages
# carried to the stacked states, into `rw.ystack`
function reflectedwavesbar!(rw::RationalWork, cp::RationalCoupling, mu)
    nz = cp.nstates
    for i in axes(rw.weights, 2)
        yi = view(rw.ystack, (i - 1)*nz + 1:i*nz, :)
        fill!(yi, 0)
        mui = stage(mu, i)
        for j in eachindex(cp.SCt)
            w = rw.weights[j, i]
            iszero(w) && continue
            stepmul!(rw.zwork2, cp.SCt[j], mui)
            yi .+= w .* rw.zwork2
        end
    end
    return rw
end

# the stages of a `(n, N, s)` array stacked into `(s n, N)`, and the
# two halves of a stacked array summed onto a `(n, N)` array
function stack!(s, a)
    n = size(a, 1)
    for i in axes(a, 3)
        view(s, (i - 1)*n + 1:i*n, :) .= stage(a, i)
    end
    return s
end
function stacksum!(y, s)
    n = size(y, 1)
    part = i -> view(s, (i - 1)*n + 1:i*n, :)
    y .+= part(1) .+ part(2)
    return y
end

# the reflected waves of the rational parts at the stages scattered onto
# the blocks' rows, from the stage increments, the stage values and the
# states: the stacked states `P_d delta + P_x X + P_z z` through the
# output terms at the stages' weights, and the start's part of the step
function rationalsources!(rw::RationalWork, sys::TransientSystem, delta, X)
    cp = sys.collocation.coupling
    stack!(rw.dstack, delta)
    stack!(rw.xstack, X)
    stepmul!(rw.ystack, cp.Pd, rw.dstack)
    stepmul!(rw.ywork, cp.Px, rw.xstack)
    rw.ystack .+= rw.ywork
    stepmul!(rw.ywork, cp.Pz, rw.z)
    rw.ystack .+= rw.ywork
    cp.start && (rw.ystack .+= rw.ystart)
    reflectedwaves!(rw, cp)
    return rw
end

# the states of the rational blocks at the end of a step from the states
# at its start, the stage increments and the stage values, and under
# Lobatto IIIA the start's part of the step
function rationalstates!(rw::RationalWork, sys::TransientSystem, delta, X)
    cp = sys.collocation.coupling
    stack!(rw.dstack, delta)
    stack!(rw.xstack, X)
    stepmul!(rw.zwork, cp.Ez, rw.z)
    stepmul!(rw.zwork2, cp.Ed, rw.dstack)
    rw.zwork .+= rw.zwork2
    stepmul!(rw.zwork2, cp.Ex, rw.xstack)
    rw.zwork .+= rw.zwork2
    cp.start && (rw.zwork .+= rw.zstart)
    copyto!(rw.z, rw.zwork)
    return rw
end

# The start's part of the rational blocks' stacked states and update of
# a Lobatto IIIA step, from the flux `x` and the rate `v` at its start:
# the incident waves at the first stage and the start's part of the
# stage rates, constant over the step's Newton iteration, and the first's
# terms in magnitude for the bound of its rounding.
function rationalstart!(rw::RationalWork, sys::TransientSystem, x, v)
    cp = sys.collocation.coupling
    cp.start || return rw
    stepmul!(rw.ystart, cp.Pv, v)
    stepmul!(rw.ywork, cp.Ps, x)
    rw.ystart .+= rw.ywork
    rw.swork .= abs.(v)
    stepmul!(rw.ystartabs, cp.Pvabs, rw.swork)
    rw.swork .= abs.(x)
    stepmul!(rw.ywork, cp.Psabs, rw.swork)
    rw.ystartabs .+= rw.ywork
    stepmul!(rw.zstart, cp.Ev, v)
    stepmul!(rw.zwork2, cp.Es, x)
    rw.zstart .+= rw.zwork2
    return rw
end

# The adjoint's states. The cotangent of the states after a step reaches
# the stage unknowns through the increment and the value parts of the
# update, and the state's flux through the value part, as the value at
# a stage is the flux plus the increment; then the multipliers of the
# step carry the reflected waves they weigh to the states before the
# step, and the value part of those waves' incident waves to the flux as
# well; and the multiplier of the endpoint reading carries the resting
# waves it saw to the states.
function statesbartostages!(rw::RationalWork, sys::TransientSystem, wst, xextra, vbar)
    cp = sys.collocation.coupling
    n = size(xextra, 1)
    if cp.start
        # the update's start part, to the rate and the flux at the start
        stepmul!(rw.swork, cp.Evt, rw.z)
        vbar .+= rw.swork
        stepmul!(rw.swork, cp.Est, rw.z)
        xextra .+= rw.swork
    end
    stepmul!(rw.tstack, cp.Edt, rw.z)
    for i in axes(wst, 3)
        stage(wst, i) .+= view(rw.tstack, (i - 1)*n + 1:i*n, :)
    end
    stepmul!(rw.tstack, cp.Ext, rw.z)
    for i in axes(wst, 3)
        stage(wst, i) .+= view(rw.tstack, (i - 1)*n + 1:i*n, :)
    end
    stacksum!(xextra, rw.tstack)
    return rw
end
function statesbarstep!(rw::RationalWork, sys::TransientSystem, mu, xextra, vbar)
    cp = sys.collocation.coupling
    reflectedwavesbar!(rw, cp, mu)
    if cp.start
        stepmul!(rw.swork, cp.Pvt, rw.ystack)
        vbar .+= rw.swork
        stepmul!(rw.swork, cp.Pst, rw.ystack)
        xextra .+= rw.swork
    end
    stepmul!(rw.zwork, cp.Ezt, rw.z)
    stepmul!(rw.zwork2, cp.Pzt, rw.ystack)
    rw.z .= rw.zwork .+ rw.zwork2
    stepmul!(rw.tstack, cp.Pxt, rw.ystack)
    stacksum!(xextra, rw.tstack)
    return rw
end

# the reflected waves of the rational parts at rest at their states at
# the time `t`, per port on the host, the source the endpoint reading and
# the consistency check see on the blocks' rows
function restingwaves(sys::TransientSystem, z, t)
    cp = sys.collocation.coupling
    w = modulationweights!(ones(length(cp.terms)), sys.problem, cp, t)
    zh = Array(z)
    out = w[1] .* (cp.Cblk[1]*zh)
    for j in 2:length(cp.terms)
        iszero(w[j]) || (out .+= w[j] .* (cp.Cblk[j]*zh))
    end
    return out
end

# the drives of every condition at a time, as the scaled node currents in
# the columns of `b`, and the drive values
function batchdrivecurrent!(b, sys::TransientSystem, problems, values, hostvalues, t)
    drivevalues!(hostvalues, problems, t)
    values === hostvalues || copyto!(values, hostvalues)
    stepmul!(b, sys.injection, values)
    b .+= sys.constant
    return b
end

# the drive current of a stepper at a time, the lines' forced currents
# from their histories included
function batchdrivecurrent!(b, st, t)
    batchdrivecurrent!(b, st.sys, st.problems, st.values, st.hostvalues, t)
    if !isempty(st.sys.problem.lines)
        linevalues!(st, t)
        stepmul!(st.lwork, st.sys.lineinjection, st.linevalues)
        b .+= st.lwork
    end
    return b
end

# The wave arriving at each line port at time `t`, the far port's wave a
# delay earlier read from the history, and the current it forces,
# `2 q / sqrt(Z)`, into the values on the backend. The history is a ring
# of the wave leaving each port at the grid times, `column c` at
# `tpre + (c - 1) h` in `slot mod1(c, nring)`, the first `npre` columns
# the prehistory before and at the start, the sampled history the
# initial state carries in a solve, constant where that history is one
# column, and a perturbation in a response, and the ring long enough
# for the longest delay and the stencil's reach; the columns are
# accepted through `st.accepted`. A read interpolates with the centered
# Lagrange stencil of as many samples as the history holds on both sides
# of the query's interval, up to three on each side, so the quintic
# where the delay leaves three accepted samples past the query, the
# cubic with two and the linear with one. Every one of these is a
# contraction, its magnitude at most one at every frequency, so a wave
# gains nothing on a round trip through any delay of at least a step,
# and a passive line stays passive; a one sided stencil is not, its
# gain reaching 2.4 near a delay of a step, and would let a mismatched
# short line grow without bound. The quintic keeps the rule's order; a
# delay under four steps reads at lower order. A query before the
# history reads its first column. The stencil of every port is the same
# for every condition, so it is set on the host and the read is one
# gather over the ports and the conditions.
function linevalues!(values, st, t)
    linestencil!(st.stencil, st.sys.problem.lines, t, linestart(st), st.sys.h, st.accepted)
    copyto!(st.dstencil, st.stencil)
    wavegather!(values, st.waves, st.dstencil, st.far, st.readscale, st.sys.backend)
    return values
end
linevalues!(st, t) = linevalues!(st.linevalues, st, t)

# the samples of prehistory a response keeps before the start at step
# `h`: enough for every read before the start, the longest delay and the
# stencil's reach, one for a circuit without lines; the reads of one
# line's ports reach the last of them, as many as its own delay and the
# reach take; and the ring that holds a window of them
lineprehistory(line::TransientLine, h) = ceil(Int, line.delay/h) + 6
lineprehistory(p::TransientProblem, h) = isempty(p.lines) ? 1 : maximum(line -> lineprehistory(line, h), p.lines)
# the first column of the prehistory the reads of each line port reach,
# two ports per line
function lineprehistorystarts(p::TransientProblem, h)
    npre = lineprehistory(p, h)
    return [npre - lineprehistory(line, h) + 1 for line in p.lines for _ in 1:2]
end
linering(npre::Int) = npre + 2
# the time of the first column of a history whose column `npre` is at `t0`
linestart(t0, npre, h) = t0 - (npre - 1)*h
linestart(st) = linestart(first(st.times), st.npre, st.sys.h)

# the stencils of every port's read at time `t`, the far port's wave a
# delay earlier, in the columns of `stencil`: the column before the
# first sample read, the number of samples, and their six weights
function linestencil!(stencil, lines, t, tpre, h, accepted)
    for (l, line) in enumerate(lines), q in 1:2
        row = 2(l - 1) + q
        first, nst = linestencil!(view(stencil, 3:8, row), t - line.delay, tpre, h, accepted)
        stencil[1, row] = first
        stencil[2, row] = nst
    end
    return stencil
end

# the stencil of a read at time `s` of a history whose first column is at
# time `tpre` with `accepted` columns: the query's interval between two
# samples, and as many samples on each side of it as the history holds,
# up to three, so the stencil is centered, moved `shift` samples into the
# past as far as the history holds them; the weights into `weights`, the
# column before the first read and the count returned; a query before
# the history reads its first column, and one past it its last interval
function linestencil!(weights, s, tpre, h, accepted; shift::Int = 0)
    fill!(weights, 0)
    if s <= tpre || accepted < 2
        weights[1] = 1.0
        return 0, 1
    end
    u = (s - tpre)/h
    # the interval, its left sample `i` counted from zero
    i = min(floor(Int, u), accepted - 2)
    half = min(i + 1, accepted - 1 - i, 3)
    first = i - half + 1 - min(shift, i - half + 1)
    x = u - first
    nst = 2half
    for k in 1:nst
        w = 1.0
        for m in 0:nst - 1
            m == k - 1 && continue
            w *= (x - m)/(k - 1 - m)
        end
        weights[k] = w
    end
    return first, nst
end
# the read of every port's far wave through its stencil, scaled, over
# the ports and the conditions, and its transpose scattering a value
# onto the samples it read, with a sign, accumulating; the columns in
# the slots of the ring. Each port and condition is one item, whose body
# the kernel and the host loop share.
@inline function wavegatheritem!(values, waves, stencil, far, scale, nring, row, j)
    @inbounds begin
        f = far[row]
        first = Int(stencil[1, row])
        nst = Int(stencil[2, row])
        total = 0.0
        for k in 1:nst
            total += stencil[2 + k, row]*waves[f, mod1(first + k, nring), j]
        end
        values[row, j] = scale[row]*total
    end
    return nothing
end
@inline function wavescatteritem!(wavesbar, values, stencil, far, scale, sign, nring, row, j)
    @inbounds begin
        f = far[row]
        first = Int(stencil[1, row])
        nst = Int(stencil[2, row])
        v = sign*scale[row]*values[row, j]
        for k in 1:nst
            wavesbar[f, mod1(first + k, nring), j] += stencil[2 + k, row]*v
        end
    end
    return nothing
end
@kernel function wavegatherkernel!(values, @Const(waves), @Const(stencil), @Const(far), @Const(scale), nring)
    row, j = @index(Global, NTuple)
    wavegatheritem!(values, waves, stencil, far, scale, nring, row, j)
end
function wavegather!(values, waves, stencil, far, scale, backend)
    isempty(values) && return values
    wavegatherkernel!(backend, (64, 1))(values, waves, stencil, far, scale, size(waves, 2); ndrange = size(values))
    return values
end
# on the host a loop: a kernel launch there costs more than the read
function wavegather!(values, waves, stencil, far, scale, ::CPU)
    nring = size(waves, 2)
    for j in axes(values, 2), row in axes(values, 1)
        wavegatheritem!(values, waves, stencil, far, scale, nring, row, j)
    end
    return values
end
@kernel function wavescatterkernel!(wavesbar, @Const(values), @Const(stencil), @Const(far), @Const(scale), sign, nring)
    row, j = @index(Global, NTuple)
    wavescatteritem!(wavesbar, values, stencil, far, scale, sign, nring, row, j)
end
function wavescatter!(wavesbar, values, stencil, far, scale, sign, backend)
    isempty(values) && return wavesbar
    wavescatterkernel!(backend, (64, 1))(wavesbar, values, stencil, far, scale, Float64(sign), size(wavesbar, 2); ndrange = size(values))
    return wavesbar
end
function wavescatter!(wavesbar, values, stencil, far, scale, sign, ::CPU)
    nring = size(wavesbar, 2)
    for j in axes(values, 2), row in axes(values, 1)
        wavescatteritem!(wavesbar, values, stencil, far, scale, sign, nring, row, j)
    end
    return wavesbar
end

# the slot of a column of the ring, and the columns `c1:c2` of the ring
# set from the columns of `tail`, or read into them
ringslot(c, nring) = mod1(c, nring)
# in at most two contiguous segments, where the columns wrap
function ringsegments(nring, c1, count)
    count <= nring || throw(ArgumentError("the history is longer than the ring."))
    s1 = ringslot(c1, nring)
    s1 + count - 1 <= nring && return [(s1:s1 + count - 1, 1:count)]
    first = nring - s1 + 1
    return [(s1:nring, 1:first), (1:count - first, first + 1:count)]
end
function fillhistory!(ring, tail, c1)
    for (slots, columns) in ringsegments(size(ring, 2), c1, size(tail, 2))
        view(ring, :, slots, :) .= view(tail, :, columns, :)
    end
    return ring
end
function readhistory!(tail, ring, c1)
    for (slots, columns) in ringsegments(size(ring, 2), c1, size(tail, 2))
        view(tail, :, columns, :) .= view(ring, :, slots, :)
    end
    return tail
end

# the tables of the line ports on the backend: each port's far port, the
# read's scale `2/sqrt(Z)`, and `sqrt(Z)`
function linetables(p::TransientProblem, backend)
    far = [2(l - 1) + (3 - q) for l in eachindex(p.lines) for q in 1:2]
    sqrtz = [sqrt(line.Z) for line in p.lines for q in 1:2]
    return tobackend(backend, far), tobackend(backend, 2 ./ sqrtz), tobackend(backend, sqrtz)
end

# the waves leaving the line ports at the endpoint just accepted, from
# the rates across the ports and the waves that arrived, into column
# `c` of the history
function linewaves!(st, c)
    stepmul!(st.linerates, st.sys.linegather, st.v)
    view(st.waves, :, ringslot(c, size(st.waves, 2)), :) .= phi0 .* st.linerates ./ st.sqrtz .- st.linevalues .* st.sqrtz ./ 2
    return st.waves
end

# the drive values of a stepper's conditions at a time on its backend,
# which the port waves of a saved time read
function stepperdrives!(st, t)
    drivevalues!(st.hostvalues, st.problems, t)
    copyto!(st.values, st.hostvalues)
    return st.values
end

# the currents of every condition's drives at a time, on the host, and
# the balance of the floating subnetworks a condition's drives feed, read
# in the same pass over the conditions
function drivevalues!(hostvalues, problems, t)
    balanced = true
    @inbounds for (j, p) in enumerate(problems)
        for (k, d) in enumerate(p.drives)
            hostvalues[k, j] = d.current(t)
        end
        balanced &= isempty(p.balance.islands)
    end
    all(isfinite, hostvalues) || throw(ArgumentError(lazy"a source returned a nonfinite current at t = $(t) s."))
    if !balanced
        for (j, p) in enumerate(problems)
            checkbalance(p, view(hostvalues, :, j), t)
        end
    end
    return hostvalues
end

# The stepper of a batch: the buffers of a step, the
# batch's factorizations, the Newton engine's closures, which hold the
# residual's own work, and the state, so that the solve advances it step
# by step and a response replays a window from a checkpoint with the same
# code.
mutable struct BatchStepper{S, P, A, M, C, F, W, B, R, T, E, U, K, Q, D, HW, FI, NW, DM, CP, AR}
    sys::S
    problems::P
    N::Int
    x::M
    v::M
    X::A
    delta::A
    lastdelta::A
    residual::A
    trial::A
    trialresidual::A
    correction::A
    rhs::A
    cv::M
    lx::M
    b1::M
    b2::M
    phi::A
    # the derivative of the relation at one stage, for a circuit which has
    # a polynomial one, and empty for the Josephson relation, which is
    # broadcast in place
    dwork::M
    cosphi::C
    rc::C
    zc::C
    hostvalues::Matrix{Float64}
    values::F
    # the drives at both stage times of a step, on the host and the
    # backend, which a device's step reads in one copy
    hoststagevalues::Array{Float64, 3}
    stagevalues::A
    portwork::M
    bf::B
    baseresidual!::R
    trialresidual!::T
    refresh!::E
    solve!::U
    accept!::K
    # the base point's and the trial's residuals left on a device, and
    # their norms fetched in one copy (see `newtonsolve!`); nothing on the
    # host and with rational blocks, whose floor reads their work
    pending::Q
    # the Newton iteration decided on the device (see `devicenewton!`), or
    # nothing where the host decides it: on the host, with rational blocks,
    # under a relation other than the Josephson one, whose floor reads the
    # slopes at the stage phases, and on cuDSS, which solves every
    # condition, so that a correction launched ahead costs a whole solve
    decided::D
    # the lines: the ring of the waves leaving their ports on the
    # backend, `(port, slot, condition)`, the prehistory columns, the
    # grid times, the columns accepted so far, the currents the arriving
    # waves force, and at both stage times of a device's step, the stencils
    # of a read on the host and the backend,
    # the ports' tables, and the rates across the ports
    waves::HW
    npre::Int
    times::Vector{Float64}
    accepted::Int
    linevalues::M
    stagelines::A
    stencil::Matrix{Float64}
    dstencil::M
    far::FI
    readscale::W
    sqrtz::W
    linerates::M
    lwork::M
    # the rational blocks' work, or nothing, as a union within the
    # stepper's array types for the same reason the stage's are
    rw::Union{Nothing, RationalWork{M, A}}
    newtonwork::NW
    # the tolerance of every row of every stage, set by each evaluation
    # of the residual at its point, which the residual's norm is weighted
    # by, and that of the weighted norm of each column, one
    rowtol::RowTolerance{A, M}
    tolerance::Vector{Float64}
    # the junction currents of the last residual, and its columns' maxima
    # on the host, a slot each for the base point and the trial, and, on a
    # device, its blocks' (see `columnmaxima!`)
    jwork::A
    maxima::Array{Float64, 3}
    devicemaxima::DM
    roundoff::Tuple{Vector{Float64}, Vector{Float64}}
    iterations::Int
    # per condition, whether the last step refreshed its factorization,
    # which the next then refreshes before its first correction, the
    # refresh the step began with included (see `newtonsolve!`), and which
    # `setstate!` clears
    stalefailed::Vector{Bool}
    # the indices of the conditions in the batch, which a failed step
    # names
    conditions::Vector{Int}
    # the factorizations of every condition at once (those of each
    # condition's own refreshes, and its corrections, are the Newton
    # work's)
    factorizations::Int
    # the capacitive current at the step's start, the work of its
    # update, the range of the capacitance and the perfect couplings'
    # pivots, and the algebraic directions
    ca::M
    accel::M
    range::CapacitiveRange
    pivots::CP
    algebraic::AR
end

# The Newton iteration's evaluations of a stepper (`newtonsolve!`), each
# holding the arrays it reads. The residual at the base point (`slot`
# one) or the trial (two) with its columns' norms, its rational blocks'
# work read from `cell`; with `fetch` false the residual alone is left on
# the device, its norms read later with the other's (`BatchFetch`),
# and with a device vector `skip` the conditions whose entry is nonzero
# not evaluated (see `devicenewton!`).
struct BatchResidual{S, G, M, A, DM, W, K} <: Function
    sys::S
    tab::G
    x::M
    lx::M
    X::A
    phi::A
    junction::A
    jwork::A
    cwork::A
    gwork::A
    rhs::A
    roundoff::Vector{Float64}
    maxima::Array{Float64, 3}
    devicemaxima::DM
    slot::Int
    blockcol::Vector{Float64}
    rowtol::RowTolerance{A, M}
    dwork::M
    cell::W
    fetch::Bool
    skip::K
end
(f::BatchResidual)(norms, r, D) = batchresidual!(norms, r, f.sys, f.tab, D, f.x, f.lx, f.X, f.phi, f.junction,
    f.jwork, f.cwork, f.gwork, f.rhs, f.roundoff, f.maxima, f.devicemaxima, f.slot, f.blockcol, f.rowtol, f.dwork,
    f.fetch ? f.cell.work : nothing; fetch = f.fetch, skip = f.skip)
(f::BatchResidual)(r, D) = f(nothing, r, D)
# the residual at the trial point `D = y - steps c`, which a device's
# evaluation takes in its own launch
evaluatetrial!(f::BatchResidual, norms, r, D, y, steps, c) = batchresidual!(norms, r, f.sys, f.tab, D, f.x, f.lx,
    f.X, f.phi, f.junction, f.jwork, f.cwork, f.gwork, f.rhs, f.roundoff, f.maxima, f.devicemaxima, f.slot, f.blockcol,
    f.rowtol, f.dwork, f.fetch ? f.cell.work : nothing; fetch = f.fetch, from = (y, steps, c), skip = f.skip)
evaluatetrial!(f::BatchResidual, r, D, y, steps, c) = evaluatetrial!(f, nothing, r, D, y, steps, c)
# the norms of the trial's and the base point's residuals left on a
# device, the trial's first, from one copy of their columns' maxima;
# whether the base point's floor was settled
struct BatchFetch{B, DM, S, G, A, M} <: Function
    backend::B
    maxima::Array{Float64, 3}
    devicemaxima::DM
    # the host's copy of every slot and generation of the device's maxima
    hostfinals::Array{Float64, 4}
    roundoff::Tuple{Vector{Float64}, Vector{Float64}}
    sys::S
    tab::G
    residual::A
    delta::A
    phi::A
    trialresidual::A
    trial::A
    trialphi::A
    x::M
    X::A
    jwork::A
    rhs::A
    rowtol::RowTolerance{A, M}
    cwork::A
    gwork::A
    blockcol::Vector{Float64}
    dwork::M
end
function (f::BatchFetch)(norms, trialnorms)
    awaitdevice(f.backend)
    d = f.devicemaxima
    copyto!(f.hostfinals, d.finals)
    for slot in 1:2
        view(f.maxima, :, :, slot) .= view(f.hostfinals, :, :, slot, d.gens[slot])
    end
    batchfinish!(trialnorms, f.roundoff[2], view(f.maxima, :, :, 2), f.sys, f.tab, f.trialresidual, f.trial, f.x, f.X,
        f.trialphi, f.jwork, f.rhs, f.rowtol, f.cwork, f.gwork, f.blockcol, f.dwork, nothing)
    return batchfinish!(norms, f.roundoff[1], view(f.maxima, :, :, 1), f.sys, f.tab, f.residual, f.delta, f.x, f.X,
        f.phi, f.jwork, f.rhs, f.rowtol, f.cwork, f.gwork, f.blockcol, f.dwork, nothing; excess = false)
end
# a new factorization of the frozen operator of the columns which asked,
# and the stage correction of a pumped block rebuilt on it
struct BatchRefresh{B, S, G, A, C, M, W} <: Function
    bf::B
    sys::S
    tab::G
    phi::A
    cosphi::C
    dwork::M
    rc::C
    zc::C
    cell::W
end
function (f::BatchRefresh)(columns)
    batchjacobian!(f.bf, f.sys, f.phi, f.cosphi, f.dwork, columns)
    isnothing(f.cell.work) || stagefactors!(f.cell.work, f.sys, f.bf, f.tab, f.rc, f.zc)
    return nothing
end
# the correction of every condition from its residual, by the factors and
# a pumped block's stage correction; with a device vector `skip` the
# batched LU does not solve the conditions whose entry is nonzero
struct BatchSolve{B, S, G, C, W, K} <: Function
    bf::B
    sys::S
    tab::G
    rc::C
    zc::C
    cell::W
    skip::K
end
function (f::BatchSolve)(c, r)
    batchtransform!(c, r, f.bf, f.tab, f.rc, f.zc; skip = f.skip)
    isnothing(f.cell.work) || stagecorrect!(c, f.cell.work, f.sys)
    return nothing
end
# the trial taken by the columns of `mask`
struct BatchAccept{A, NW} <: Function
    delta::A
    residual::A
    phi::A
    trial::A
    trialresidual::A
    trialphi::A
    newtonwork::NW
end
(f::BatchAccept)(mask) = acceptcolumns!(f.delta, f.residual, f.phi, f.trial, f.trialresidual, f.trialphi, mask,
    f.newtonwork.newly)

# The Newton iteration of a step decided on a device (see
# `devicenewton!`): each condition's state, active, converged or handed to
# the host, in two columns of `flags`, `status[1]` and `status[2]`, which a
# correction reads and writes in turn (see `acceptdecidekernel!`), the
# first set active at the step's start, and its corrections in the third
# column, with two host buffers for their reads, the reads' handles (see
# `readlater!`) and the corrections each read follows; the most
# corrections a condition took in each of the last two steps, which the
# next launches before its read (see `launchnewton!`); each condition's
# weighted norm at its base point, in two columns read and written in
# turn; the evaluation at the base point, and at the trial and the
# correction for each column of states, each skipping the conditions not
# active in it; the factors of the cheap roundoff bound (see
# `residualroundoff!`), per unit of the increments, the state, the
# junction currents and the stage values' phases; and the state, its rate
# and the predictor at the start of the last step an endpoint wrote, and
# the capacitive current carried into it, which a step run ahead of its read returns to (see `batchrun!`).
struct DeviceNewton{I, V, F, R, T, U, M, A}
    flags::I
    status::NTuple{2, V}
    corrections::V
    hostflags::NTuple{2, Matrix{Int32}}
    reads::Vector{Any}
    launched::Vector{Int}
    taken::Vector{Int}
    norms::F
    base!::R
    trial!::NTuple{2, T}
    solve!::NTuple{2, U}
    bound::NTuple{4, Float64}
    x::M
    v::M
    lastdelta::A
    ca::M
end

# whether a batch's factorizations solve the conditions of a mask alone,
# which a Newton iteration decided on a device needs: the batched LU's
devicedecides(bf) = false
devicedecides(bf::StaticBatchFactor) = true

# a condition's state in a Newton iteration decided on a device
const NEWTONACTIVE = Int32(0)
const NEWTONDONE = Int32(1)
const NEWTONHOST = Int32(2)

function devicenewton(sys::TransientSystem, tab::LobattoCoefficients, N::Int, x, lx, X, phi, trialphi, junction, jwork, cwork,
        gwork, rhs, roundoff, maxima, devicemaxima, blockcol, rowtol, dwork, cell, bf, rc, zc)
    flags = backendzeros(sys.backend, Int32, N, 3)
    status = (view(flags, :, 1), view(flags, :, 2))
    base! = BatchResidual(sys, tab, x, lx, X, phi, junction, jwork, cwork, gwork, rhs, roundoff[1], maxima, devicemaxima,
        1, blockcol, rowtol, dwork, cell, false, status[1])
    trial! = map(s -> BatchResidual(sys, tab, x, lx, X, trialphi, junction, jwork, cwork, gwork, rhs, roundoff[2], maxima,
        devicemaxima, 2, blockcol, rowtol, dwork, cell, false, s), status)
    cs, gs, ls, js, jr = sys.rowsums
    h = sys.h
    a2, a1 = maximum(abs, tab.ainv2)/h^2, maximum(abs, tab.ainv)/h
    s = stagecount(tab)
    bound = (s*a2*cs + s*a1*gs + ls, ls, jr, js*relationslope(sys, nothing, nothing))
    hostflags = (pinnedhost(sys.backend, zeros(Int32, N, 3)), pinnedhost(sys.backend, zeros(Int32, N, 3)))
    return DeviceNewton(flags, status, view(flags, :, 3), hostflags, Any[readhandle(sys.backend) for _ in 1:2], [0, 0], [1, 1],
        backendzeros(sys.backend, Float64, N, 2), base!, trial!, map(s -> BatchSolve(bf, sys, tab, rc, zc, cell, s), status),
        bound, similar(x), similar(x), similar(X), similar(x))
end

function batchstepper(sys::TransientSystem, problems, rtol, atol, iterations, bf; conditions = 1:length(problems))
    p = sys.problem
    backend = sys.backend
    tab = sys.collocation.coefficients
    s = stagecount(tab)
    N = length(problems)
    n, np, nd = length(p), length(p.portimpedances), length(p.drives)
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    x, v = allocate(n, N), allocate(n, N)
    X, delta, lastdelta, residual, trial, trialresidual, correction, rhs = [allocate(n, N, s) for _ in 1:8]
    junction, cwork, gwork = [allocate(n, N, s) for _ in 1:3]
    cv, lx, b1, b2 = [allocate(n, N) for _ in 1:4]
    nj = length(sys.lmolj)
    phi, trialphi, jwork = [allocate(nj, N, s) for _ in 1:3]
    dwork = allsinusoidal(sys.relations) ? allocate(nj, 0) : allocate(nj, N)
    cosphi = backendzeros(backend, ComplexF64, nj, N)
    rc, zc = [backendzeros(backend, ComplexF64, n, N) for _ in 1:2]
    roundoff = (zeros(N), zeros(N))
    hostvalues = zeros(nd, N)
    values = tobackend(backend, zeros(nd, N))
    hoststagevalues = zeros(nd, N, s)
    stagevalues = allocate(nd, N, s)
    portwork = allocate(np, N)
    newtonwork = NewtonWork(backend, N)
    rw = isnothing(sys.collocation.coupling) ? nothing : rationalwork(p, backend, n, N, stagecount(tab))
    cell = RationalWorkCell{typeof(x), typeof(X)}(rw)
    # the tolerance of each row, set by each evaluation, the columns'
    # maxima of a residual on the host, reduced first on a device, and
    # the blocks' part of the floor on the host
    junctions = backend isa CPU ? sparse(transpose(sys.RJtstart)) : spzeros(0, 0)
    rowtol = RowTolerance(allocate(n, N, s), allocate(n, N, s), v, [Float64(atol), Float64(rtol)],
        sort!(unique!(reduce(vcat, p.inertialess; init = Int[]))), junctions,
        [i for i in axes(junctions, 2) if !isempty(nzrange(junctions, i))], Ref(true))
    maxima = zeros(COLUMNMAXIMA, N, 2)
    devicemaxima = backend isa CPU ? nothing : devicecolumnmaxima(backend, n, N)
    blockcol = zeros(N)
    baseresidual! = BatchResidual(sys, tab, x, lx, X, phi, junction, jwork, cwork, gwork, rhs, roundoff[1], maxima,
        devicemaxima, 1, blockcol, rowtol, dwork, cell, true, nothing)
    trialresidual! = BatchResidual(sys, tab, x, lx, X, trialphi, junction, jwork, cwork, gwork, rhs, roundoff[2],
        maxima, devicemaxima, 2, blockcol, rowtol, dwork, cell, true, nothing)
    # The two left on the device, and their norms fetched together: the
    # trial's floor first, on the buffers its evaluation left, then the
    # base point's, false where that needs its own evaluation's.
    pending = backend isa CPU || !isnothing(rw) ? nothing : (
        base! = BatchResidual(sys, tab, x, lx, X, phi, junction, jwork, cwork, gwork, rhs, roundoff[1], maxima,
            devicemaxima, 1, blockcol, rowtol, dwork, cell, false, nothing),
        trial! = BatchResidual(sys, tab, x, lx, X, trialphi, junction, jwork, cwork, gwork, rhs, roundoff[2], maxima,
            devicemaxima, 2, blockcol, rowtol, dwork, cell, false, nothing),
        fetch! = BatchFetch(backend, maxima, devicemaxima, zeros(COLUMNMAXIMA, N, 2, 2), roundoff, sys, tab, residual,
            delta, phi, trialresidual, trial, trialphi, x, X, jwork, rhs, rowtol, cwork, gwork, blockcol, dwork))
    # a new factorization of the frozen operator of the columns which
    # asked, and the stage correction of a pumped block rebuilt on it
    refresh! = BatchRefresh(bf, sys, tab, phi, cosphi, dwork, rc, zc, cell)
    solve! = BatchSolve(bf, sys, tab, rc, zc, cell, nothing)
    accept! = BatchAccept(delta, residual, phi, trial, trialresidual, trialphi, newtonwork)
    decided = isnothing(pending) || !allsinusoidal(sys.relations) || !devicedecides(bf) ? nothing :
        devicenewton(sys, tab, N, x, lx, X, phi, trialphi, junction, jwork, cwork, gwork, rhs, roundoff, maxima, devicemaxima,
            blockcol, rowtol, dwork, cell, bf, rc, zc)
    nl = 2length(p.lines)
    far, readscale, sqrtz = linetables(p, backend)
    npre = lineprehistory(p, sys.h)
    return BatchStepper(sys, problems, N, x, v, X, delta, lastdelta, residual, trial, trialresidual, correction, rhs,
        cv, lx, b1, b2, phi, dwork, cosphi, rc, zc,
        hostvalues, values, hoststagevalues, stagevalues, portwork, bf, baseresidual!, trialresidual!, refresh!, solve!, accept!,
        pending, decided,
        allocate(nl, linering(npre), N), npre, Float64[], 0, allocate(nl, N), allocate(nl, N, s), zeros(8, nl), allocate(8, nl),
        far, readscale, sqrtz, allocate(nl, N), allocate(n, N), rw,
        newtonwork, rowtol, ones(N), jwork, maxima, devicemaxima, roundoff, Int(iterations), fill(false, N),
        collect(Int, conditions), 0, allocate(n, N), allocate(n, N), capacitiverange(sys.problem),
        coupledpivots(p, N, backend), algebraicrates(p, hostsparse(sys.lineinjection), N, backend))
end

# the stepper given its grid and the `npre` columns of history before
# the start of step `k + 1`, the columns `k + 1` to `npre + k`, the last
# at the step's start, accepted through them
function sethistory!(st::BatchStepper, times, tail, k)
    st.times = times
    fillhistory!(st.waves, tail, k + 1)
    st.accepted = st.npre + k
    return st
end

# The drive of the constraints' rows at a time, `gb`, and the magnitudes
# of its terms, `gbabs`, which set the residual's floor: from the sources'
# values `drive` and their magnitudes `driveabs`, the currents the lines
# force, `linedrive`, and the blocks' resting waves, `resting`, either of
# them nothing where the circuit has none. The projection of a start
# (see `projectedstate`) takes it, compiled once whichever of the two
# terms a circuit has.
function constraintdrive!(gb, gbabs, pr::ConstraintProjection, drive, driveabs, @nospecialize(linedrive),
        @nospecialize(resting))
    mul!(gb, pr.Zcinj, drive)
    gb .+= pr.Zcconstant
    mul!(gbabs, pr.Zcinjabs, driveabs)
    gbabs .+= abs.(pr.Zcconstant)
    if !isnothing(linedrive)
        mul!(gb, pr.Zcline, linedrive::AbstractVecOrMat, 1.0, 1.0)
        mul!(gbabs, pr.Zclineabs, abs.(linedrive)::AbstractVecOrMat, 1.0, 1.0)
    end
    if !isnothing(resting)
        mul!(gb, pr.Zcblock, resting::AbstractVecOrMat, 1.0, 1.0)
        mul!(gbabs, pr.Zcblockabs, abs.(resting)::AbstractVecOrMat, 1.0, 1.0)
    end
    return gb, gbabs
end

# the drive of the index one rows at a time, `gq`, from the same terms
function readdrive!(gq, pr::ConstraintProjection, drive, @nospecialize(linedrive), @nospecialize(resting))
    mul!(gq, pr.Qinj, drive)
    gq .+= pr.Qconst
    isnothing(linedrive) || mul!(gq, pr.Qline, linedrive::AbstractVecOrMat, 1.0, 1.0)
    isnothing(resting) || mul!(gq, pr.Qblock, resting::AbstractVecOrMat, 1.0, 1.0)
    return gq
end

# A state made consistent with the circuit's algebraic equations at the
# time `t`, the start of a record: the flux projected onto the
# constraints of the directions a junction or a source touches and the
# index one unknowns read from their equations, at most `iterations`
# corrections of the projection. The lines force the currents the
# state's history says arrive at `t`; the history is the state's. A harmonic balance orbit meets the constraints
# along a junction's node without capacitance only to the truncation of
# its harmonics, and the transient's check of its start holds them to the
# solve's tolerance.
function projectedstate(state::TransientState, sys::TransientSystem, t::Real; iterations::Int = 15)
    p = sys.problem
    n = length(p)
    x, v = copy(state.flux), copy(state.rate)
    X, V = reshape(x, n, 1), reshape(v, n, 1)
    pr = sys.projection
    # the currents the lines force at `t`, the state's history ending there
    linedrive = isempty(p.lines) ? nothing : reshape(first(stateforcing(state, p)), :, 1)
    if !isnothing(pr)
        pw = projectionwork(pr, CPU(), n, 1, 1)
        drive = drivevalues!(zeros(length(p.drives), 1), [p], t)
        resting = isnothing(sys.collocation.coupling) ? nothing :
            restingwaves(sys, reshape(initialblockstates(state, p), :, 1), t)
        if !isempty(pr.directions)
            gb, gbabs = constraintdrive!(pw.gb, pw.gbabs, pr, drive, abs.(drive), linedrive, resting)
            projectendpoint!(X, pw, pr, gb, gbabs, iterations) || throw(ArgumentError(
                lazy"the state cannot be projected onto the algebraic constraints at t = $(t) s in $(iterations) corrections."))
        end
        if !isempty(pr.readrows) || !isempty(pr.auxrows)
            isempty(pr.pj) || (stepmul!(pw.phip, pr.RJp, X); copyto!(pw.hphi, pw.phip))
            gq = readdrive!(pw.gqdrive, pr, drive, linedrive, resting)
            relationinto!(pw.current, pr.relationsp, pw.hphi)
            pw.current .*= pr.lmoljp
            endpointread!(V, X, pr, pw, pw.current, gq)
        end
    end
    return TransientState(x, v, state.waves, state.wavesdt, state.blockstates)
end

# the stepper set to a state and the stage increments to start from, its
# stage matrices and its projection's Jacobians assembled at that state,
# factorized anew with `fresh`
function setstate!(st::BatchStepper, x, v, lastdelta; fresh::Bool = false)
    copyto!(st.x, x)
    copyto!(st.v, v)
    isnothing(lastdelta) ? fill!(st.lastdelta, 0) : copyto!(st.lastdelta, lastdelta)
    st.X .= st.x
    for i in axes(st.X, 3)
        stepmul!(stage(st.phi, i), st.sys.RJ, stage(st.X, i))
    end
    batchjacobian!(st.bf, st.sys, st.phi, st.cosphi, st.dwork; fresh)
    isnothing(st.rw) || stagefactors!(st.rw, st.sys, st.bf, st.sys.collocation.coefficients, st.rc, st.zc)
    st.factorizations += 1
    fill!(st.stalefailed, false)
    return st
end

# the stepper set to a state (`setstate!`), with the factorization of its
# stage matrices at the state of step `step` ending at `t`, a failed
# static pivot the batch does not recover thrown as the step's error
function pivotchecked!(st::BatchStepper, x, v, lastdelta, step, t; fresh::Bool = false)
    try
        setstate!(st, x, v, lastdelta; fresh)
    catch e
        e isa StaticPivotError || rethrow()
        throw(TransientStepError(step, t, st.conditions[e.conditions], :pivot))
    end
    return nothing
end

# the start of a step from `tprev` to `t` of every condition: the blocks'
# weights at the stage times and the end, the right hand side from the
# drives at the stage times, the stiffness on the state, each row's
# tolerance, and the increments at the predictor; on a device one kernel
# (see `devicebeginstep!`)
function beginstep!(st::BatchStepper, tprev, t)
    sys, tab = st.sys, st.sys.collocation.coefficients
    h = sys.h
    if !isnothing(st.rw)
        stageweights!(st.rw, sys, tprev, h, tab)
        endweights!(st.rw, sys, t)
        # a pumped block's stage correction at this step's weights
        stagemultipliers!(st.rw, sys)
        rationalstart!(st.rw, sys, st.x, st.v)
    end
    # the force of the first stage, the capacitive current carried and
    # the conductance's on the rate, which a device forms in the step's
    # first kernel
    sys.backend isa CPU || return devicebeginstep!(st, tprev)
    stepmul!(st.accel, sys.G, st.v)
    st.accel .+= st.ca
    stepmul!(st.cv, sys.C, st.v)
    for i in axes(st.rhs, 3)
        batchdrivecurrent!(st.b1, st, tprev + tab.c[i]*h)
        stage(st.rhs, i) .= st.b1 .+ (tab.ainvone[i]/h) .* st.cv
        stage(st.rhs, i) .+= tab.force[i] .* st.accel
    end
    stepmul!(st.lx, sys.L, st.x)
    # the scale of each row's tolerance, of the terms the start sets (see
    # `stagetolerance!`)
    pairterms!(st.b1, sys.Cpairs, st.v)
    pairterms!(st.b2, sys.Lpairs, st.x)
    tol = st.rowtol
    atol, rtol = tol.limits
    for i in axes(tol.rows, 3)
        stage(tol.rows, i) .= atol .+ rtol .* max.(abs.(stage(st.rhs, i)), (abs(tab.ainvone[i])/h) .* st.b1, st.b2)
        isempty(tol.point) ||
            (stage(tol.scale, i) .= max.(abs.(stage(st.rhs, i)), (abs(tab.ainvone[i])/h) .* st.b1, st.b2))
    end
    tol.first[] = true
    copyto!(st.delta, st.lastdelta)
    return st
end

# The start of a step on a device: the drives of both stage times in one
# copy, and the lines' arriving waves at both, then one kernel (see
# `stepbeginkernel!`).
function devicebeginstep!(st::BatchStepper, tprev)
    sys, tab = st.sys, st.sys.collocation.coefficients
    h = sys.h
    S = Val(stagecount(tab))
    for i in eachindex(tab.c)
        drivevalues!(view(st.hoststagevalues, :, :, i), st.problems, tprev + tab.c[i]*h)
    end
    copyto!(st.stagevalues, st.hoststagevalues)
    lines = !isempty(sys.problem.lines)
    if lines
        for i in eachindex(tab.c)
            linevalues!(view(st.stagelines, :, :, i), st, tprev + tab.c[i]*h)
        end
    end
    partial = st.devicemaxima.partial
    w, aw = ntuple(i -> tab.ainvone[i]/h, S), ntuple(i -> abs(tab.ainvone[i])/h, S)
    force = tab.force
    status = isnothing(st.decided) ? st.devicemaxima.none : st.decided.status[1]
    st.rowtol.first[] = true
    stepbeginkernel!(sys.backend, (ROWGROUP, 1))(st.lx, st.rhs, st.rowtol.scale, st.delta, partial, status, devicerows(sys.C),
        devicerows(sys.G), devicerows(sys.L), devicerows(sys.Cpairs), devicerows(sys.Lpairs), devicerows(sys.injection),
        devicerows(sys.lineinjection), st.x, st.v, st.stagevalues, st.stagelines, sys.constant, st.lastdelta, st.ca, lines, w,
        aw, force;
        ndrange = (ROWGROUP*size(partial, 2), st.N))
    return st
end

# The start of a step of every row and condition, one work item each, in
# the order of the host's products and broadcasts it fuses: the drive
# current of every stage from the drives `values` at their times, `(nd,
# N, s)`, the constant current and, where the circuit has `lines`, the
# currents their waves `linevalues` force; the right hand sides `b_i +
# w_i C v + force_i a` with the start's force `a = G v + ca`, the
# carried capacitive current `ca`; the stiffness on the state `lx`; the
# `scale` of each row's tolerance (see `stagetolerance!`), its
# capacitors' terms at the weights `aw`; the increments at the predictor
# `lastdelta`; and the maxima of the state and the right hand side over a workgroup's block of rows into rows 4 and 7 of
# `partial`, which the step's residuals reduce with their own (see
# `stageresidualkernel!`); and every condition active in the Newton
# iteration the device decides, its `status` (see `DeviceNewton`).
@kernel function stepbeginkernel!(lx, rhs, scale, delta, partial, status, @Const(C), @Const(G), @Const(L), @Const(Cpairs),
        @Const(Lpairs), @Const(injection), @Const(lineinjection), @Const(x), @Const(v), @Const(values), @Const(linevalues),
        @Const(constant), @Const(lastdelta), @Const(ca), lines::Bool, w, aw, force)
    i, j = @index(Global, NTuple)
    item = @index(Local, Linear)
    blk = @index(Group, NTuple)[1]
    local2 = @localmem Float64 (ROWGROUP, 2)
    xm, rm = 0.0, 0.0
    @inbounds if i <= size(lx, 1)
        cv, l, cabs, labs = 0.0, 0.0, 0.0, 0.0
        for e in Int(C.rowptr[i]):Int(C.rowptr[i + 1]) - 1
            cv += C.nzval[e]*v[Int(C.colind[e]), j]
        end
        for e in Int(Cpairs.rowptr[i]):Int(Cpairs.rowptr[i + 1]) - 1
            col = Int(Cpairs.colind[e])
            cabs += pairterm(Cpairs.nzval[e], i, col, v[i, j], v[col, j])
        end
        for e in Int(Lpairs.rowptr[i]):Int(Lpairs.rowptr[i + 1]) - 1
            col = Int(Lpairs.colind[e])
            labs += pairterm(Lpairs.nzval[e], i, col, x[i, j], x[col, j])
        end
        a = 0.0
        for e in Int(G.rowptr[i]):Int(G.rowptr[i + 1]) - 1
            a += G.nzval[e]*v[Int(G.colind[e]), j]
        end
        a += ca[i, j]
        for e in Int(L.rowptr[i]):Int(L.rowptr[i + 1]) - 1
            l += L.nzval[e]*x[Int(L.colind[e]), j]
        end
        lx[i, j] = l
        for st in 1:length(w)
            b = stagerowproduct(injection.rowptr, injection.colind, injection.nzval, values, i, j, st) + constant[i]
            lines && (b += stagerowproduct(lineinjection.rowptr, lineinjection.colind, lineinjection.nzval, linevalues, i, j, st))
            r = b + w[st]*cv
            r += force[st]*a
            rhs[i, j, st] = r
            scale[i, j, st] = bitmax(bitmax(abs(r), aw[st]*cabs), labs)
            delta[i, j, st] = lastdelta[i, j, st]
            rm = bitmax(rm, abs(r))
        end
        xm = abs(x[i, j])
    end
    @inbounds local2[item, 1], local2[item, 2] = xm, rm
    @synchronize
    stride = ROWGROUP ÷ 2
    while stride > 0
        if item <= stride
            @inbounds for q in 1:2
                local2[item, q] = bitmax(local2[item, q], local2[item + stride, q])
            end
        end
        @synchronize
        stride ÷= 2
    end
    if item == 1
        @inbounds partial[4, blk, j], partial[7, blk, j] = local2[1, 1], local2[1, 2]
        @inbounds blk == 1 && (status[j] = NEWTONACTIVE)
    end
end

# one step of every condition from `tprev` to `t`: the drives at the stage
# times, the Newton solve of the stage increments from the predictor, the
# endpoint, and the next predictor; the phases of the stages are left in
# `st.phi`
function advance!(st::BatchStepper, tprev, t, step)
    sys, tab = st.sys, st.sys.collocation.coefficients
    h = sys.h
    st.accepted = st.npre + step - 1
    beginstep!(st, tprev, t)
    # the iteration decided on the device where no condition begins on a
    # refresh, the host's for the conditions it hands back
    converged = try
        decided = !isnothing(st.decided) && st.iterations > 0 && !any(st.stalefailed) && devicenewton!(st, st.decided)
        decided || newtonsolve!(st.delta, st.correction, st.trial,
            st.residual, st.trialresidual, st.baseresidual!, st.trialresidual!, st.refresh!, st.solve!,
            st.tolerance, st.iterations, st.stalefailed, length(sys.lmolj) > 0, st.newtonwork;
            accept! = st.accept!, roundoff = st.roundoff, pending = st.pending,
            rest = predictorrounding(st.rowtol.limits[2]), maxima = st.maxima)
    catch e
        e isa StaticPivotError || rethrow()
        throw(TransientStepError(step, t, st.conditions[e.conditions], :pivot))
    end
    converged || throw(TransientStepError(step, t, st.conditions[unconverged(st.newtonwork, st.tolerance, st.roundoff[1])], :newton))
    st.stalefailed .= st.newtonwork.fresh
    # the rational blocks' states at the end of the step, from the stage
    # values of the accepted increments: those the last evaluation left
    # are a trial's for a condition which converged before others of the
    # batch, so that its states would depend on the conditions beside it
    if !isnothing(st.rw)
        st.X .= st.x .+ st.delta
        rationalstates!(st.rw, sys, st.delta, st.X)
    end
    # the endpoint, the last stage, and the next step's stages on this
    # step's collocation polynomial extrapolated
    if sys.backend isa CPU
        previousincrement!(st.b2, st.lastdelta, tab, st.algebraic)
        carriedforce!(st.ca, st.accel, sys.C, st.v, st.delta, tab, h, st.pivots, st.b1)
        hostendpoint!(st.x, st.x, st.v, st.lastdelta, st.delta, tab, h)
        nullrate!(st.v, st.delta, st.b2, step == 1, h, st.algebraic, st.b1)
        pivotsread!(st.v, st.pivots)
    else
        deviceendpoint!(st, st.x; first = step == 1)
    end
    # the waves leaving the line ports into the history
    if !isempty(sys.problem.lines)
        linevalues!(st, t)
        linewaves!(st, st.npre + step)
        st.accepted = st.npre + step
    end
    return st
end

# The endpoint of a step on the host from the stage increments `delta`
# and the state `x`, `v` at its start, into `xend` and `v`, and the next
# step's stages on the step's collocation polynomial extrapolated, into
# `lastdelta`: the last stage, its flux and its rate `(A^{-1} delta)_s/h`,
# which carries nothing of the rate at the start.
function hostendpoint!(xend, x, v, lastdelta, delta, tab::LobattoCoefficients, h)
    stependpoint!(xend, x, v, delta, tab, h)
    S = Val(stagecount(tab))
    ds = ntuple(l -> stage(delta, l), S)
    for i in axes(delta, 3)
        broadcast!(StageSum(ntuple(l -> entry(tab.predict, i, l), S)), stage(lastdelta, i), ds...)
    end
    return nothing
end

# the weighted sum of the stages' values, in the stages' order
struct StageSum{S}
    w::NTuple{S, Float64}
end
@inline function (f::StageSum{S})(d::Vararg{Any, S}) where {S}
    acc = f.w[1]*d[1]
    for l in 2:S
        acc += f.w[l]*d[l]
    end
    return acc
end

# The Newton iteration of a step decided on a device, for the common
# case: the conditions whose corrections are each accepted at the full
# step on the kept factorization, as `newtonsolve!` decides it, with the
# same rules on the same norms. The base point's residual and the
# corrections the last steps took are launched (see `launchnewton!`), then the
# conditions' states are read in one copy, and while a condition is active
# and the budget allows, one more correction and its read. A condition the device
# cannot decide alone is handed to the host: its base point or a trial
# whose norm is near its roundoff floor, where the floor needs each row's
# bound; a trial rejected, which retries on a refresh; a correction
# whose residual has not contracted enough, which refreshes; or a
# correction that leaves the budget spent. The conditions handed back
# restart at the predictor in `newtonsolve!`, which is handed the converged
# ones as converged (`settled`) and finds them so at their base points, so that every condition takes the
# iterates and the counts the host's iteration gives it. Returns whether
# every condition converged on the device.
function devicenewton!(st::BatchStepper, dn::DeviceNewton)
    nw = st.newtonwork
    launched = launchnewton!(st, dn, 1)
    while true
        awaitread(dn.reads[1])
        (launched < st.iterations && any(==(NEWTONACTIVE), view(dn.hostflags[1], :, statuscolumn(launched)))) || break
        launched = launchcorrections!(st, dn, launched, 1)
        readlater!(dn.reads[1], dn.hostflags[1], dn.flags)
    end
    flags, k = dn.hostflags[1], statuscolumn(launched)
    notetaken!(dn, flags)
    handed = false
    for j in 1:st.N
        if flags[j, k] == NEWTONDONE
            nw.corrections[j] += flags[j, 3]
            nw.newly[j] = false
        else
            nw.newly[j] = handed = true
        end
    end
    fill!(nw.fresh, false)
    handed || return true
    nw.settled .= .!nw.newly
    copyto!(nw.mask, nw.newly)
    maskcolumns!(st.delta, st.lastdelta, nw.mask)
    return false
end

# the column of a device's Newton states after `launched` corrections
statuscolumn(launched::Int) = isodd(launched) ? 2 : 1

# The launches of a step's Newton iteration on a device, every condition
# active from the step's start (see `stepbeginkernel!`): the base point's
# residual, as many corrections as either of the last two steps took (see
# `launchcorrections!`) and the read of the conditions' states into host
# buffer `b`, which the host awaits later (`awaitread`). A step run ahead
# which needs one more is taken again with the step after it, where one too
# many skips the conditions which converged; the count changes within a
# period of the drive, and the larger of two follows it. Returns the
# corrections launched.
function launchnewton!(st::BatchStepper, dn::DeviceNewton, b::Int)
    dn.base!(st.residual, st.delta)
    launched = launchcorrections!(st, dn, 0, max(1, maximum(dn.taken)))
    readlater!(dn.reads[b], dn.hostflags[b], dn.flags)
    dn.launched[b] = launched
    return launched
end

# the most corrections a condition took in the step read into `flags`
function notetaken!(dn::DeviceNewton, flags)
    dn.taken[1], dn.taken[2] = dn.taken[2], maximum(view(flags, :, 3))
    return nothing
end

# `count` more corrections of the active conditions, within the budget,
# after `launched`: each the solve, the trial's residual at the full step,
# and the decisions with the accepted trials taken into the base point
# (see `acceptdecidekernel!`); returns the corrections launched
function launchcorrections!(st::BatchStepper, dn::DeviceNewton, launched::Int, count::Int)
    nw, a = st.newtonwork, st.accept!
    backend = st.sys.backend
    d = st.devicemaxima
    for _ in 1:min(count, st.iterations - launched)
        p = statuscolumn(launched)
        dn.solve![p](st.correction, st.residual)
        evaluatetrial!(dn.trial![p], st.trialresidual, st.trial, st.delta, nw.onesdev, st.correction)
        acceptdecidekernel!(backend, (DECIDEGROUP, 1, 1))(a.delta, a.residual, a.phi, a.trial, a.trialresidual, a.trialphi,
            dn.status[p], dn.status[3 - p], dn.corrections, view(dn.norms, :, p), view(dn.norms, :, 3 - p), d.finals,
            d.gens[1], d.gens[2], launched == 0, launched + 1 == st.iterations, dn.bound..., NEWTONARMIJO, NEWTONCONTRACTION,
            DEVICEFLOORMARGIN, predictorrounding(st.rowtol.limits[2]);
            ndrange = (DECIDEGROUP*cld(max(size(a.delta, 1), size(a.phi, 1)), DECIDEGROUP), st.N, size(a.delta, 3)))
        launched += 1
    end
    return launched
end

# the work items of a workgroup of `acceptdecidekernel!`, which share one
# decision
const DECIDEGROUP = 64

# The margin of the device's cheap roundoff bound (see
# `newtondecision`) over the host's, so that a rounding of its sum
# never keeps on the device a condition the host takes to its rows' bound.
const DEVICEFLOORMARGIN = 2.0

# The weighted norm of a residual at the rounding of the currents its
# tolerance is relative to, `RESIDUALROUNDOFF` of them against `rtol`: a
# predictor within it which predicts no change of the state, a circuit
# at rest, takes no correction, which would replace that rounding by its
# own and so move the state, off an unstable equilibrium for good.
# Without a relative tolerance only a residual of zero takes none.
predictorrounding(rtol) = rtol > 0 ? RESIDUALROUNDOFF/rtol : 0.0

# the cheap roundoff bound of column `j` from its maxima `m[:, j, slot,
# gen]` (see `residualroundoff!`), without the blocks', by the
# factors `rounding`, `ls`, `jr` and `jphase`
@inline cheapfloor(m, j, slot, gen, rounding, ls, jr, jphase) = @inbounds RESIDUALROUNDOFF*(rounding*m[3, j, slot, gen] +
    ls*m[4, j, slot, gen] + jr*m[5, j, slot, gen] + jphase*m[6, j, slot, gen] + m[7, j, slot, gen])

# The decision of one correction of condition `j` in state `s` from the
# columns' maxima `finals` of the trial's evaluation (slot two, generation
# `g2`) and, at the `first`, of the base point's (slot one, `g1`), the
# base point's norm `nb` otherwise, as `newtonsolve!` takes it where no
# refresh is due: the weighted norms against their tolerance, one; at the
# first the base point, the predictor, converged only at a residual of
# zero or, with no increment, within `rest` (see `predictorrounding`),
# and over its tolerance near its floor handed to the host, which
# takes its correction; the trial near its floor handed to the host, accepted by the tolerance
# or the Armijo rule at the full step, and otherwise handed to the host,
# which retries it; an accepted trial converged, or with the budget spent
# (`last`) or a residual above `contraction` times the base point's handed
# to the host, active otherwise. A norm near the floor is one over the
# tolerance whose largest row over its own is within `margin` times the
# cheap bound. Returns the new state, whether the trial is accepted, the
# trial's norm, and whether the condition took the correction.
@inline function newtondecision(s, nb, finals, j, g1, g2, first::Bool, last::Bool, rounding, ls, jr, jphase, armijo,
        contraction, margin, rest)
    @inbounds begin
        if first
            nb = finals[1, j, 1, g1]
            if nb > 1 && finals[2, j, 1, g1] <= margin*cheapfloor(finals, j, 1, g1, rounding, ls, jr, jphase)
                s = NEWTONHOST
            elseif iszero(nb) || (nb <= rest && iszero(finals[3, j, 1, g1]))
                s = NEWTONDONE
            end
        end
        s == NEWTONACTIVE || return s, false, nb, false
        tn = finals[1, j, 2, g2]
        if tn > 1 && finals[2, j, 2, g2] <= margin*cheapfloor(finals, j, 2, g2, rounding, ls, jr, jphase)
            return NEWTONHOST, false, tn, true
        elseif isfinite(tn) && (tn <= 1 || tn < (1 - armijo)*nb)
            return (tn <= 1 ? NEWTONDONE : last || tn > contraction*nb ? NEWTONHOST : NEWTONACTIVE), true, tn, true
        end
        return NEWTONHOST, false, tn, true
    end
end

# The decisions of one correction (see `newtondecision`) and the accepted
# trials taken into the base point, as `acceptkernel!` takes them, one
# work item per row, condition and stage, the ndrange covering whole
# workgroups of one condition and stage: the first item of a workgroup
# decides from the condition's state in `statusin` and its norm in
# `normsin`, which the launch does not write, and hands the decision to
# the others through local memory; the first of the condition writes its
# new state into `statusout`, the accepted trial's norm into `normsout`
# and its count of corrections, reset at the `first`.
@kernel function acceptdecidekernel!(delta, residual, phi, @Const(trial), @Const(trialresidual), @Const(trialphi),
        @Const(statusin), statusout, corrections, @Const(normsin), normsout, @Const(finals), g1, g2, first::Bool, last::Bool,
        rounding, ls, jr, jphase, armijo, contraction, margin, rest)
    i, j, st = @index(Global, NTuple)
    shared = @localmem Bool (1,)
    if @index(Local, Linear) == 1
        @inbounds begin
            s, accept, norm, took = newtondecision(statusin[j], first ? 0.0 : normsin[j], finals, j, g1, g2, first, last,
                rounding, ls, jr, jphase, armijo, contraction, margin, rest)
            shared[1] = accept
            if i == 1 && st == 1
                statusout[j] = s
                normsout[j] = norm
                corrections[j] = (first ? Int32(0) : corrections[j]) + Int32(took)
            end
        end
    end
    @synchronize
    i, j, st = @index(Global, NTuple)
    @inbounds if shared[1]
        if i <= size(delta, 1)
            delta[i, j, st] = trial[i, j, st]
            residual[i, j, st] = trialresidual[i, j, st]
        end
        i <= size(phi, 1) && (phi[i, j, st] = trialphi[i, j, st])
    end
end

# The launches of step `step` from `tprev` to `t` run ahead of its read
# into buffer `b` (see `batchrun!`): its start and its Newton
# iteration on the device (see `launchnewton!`), its endpoint launched by
# the caller once the step before is settled.
function launchahead!(st::BatchStepper, tprev, t, step, b::Int)
    st.accepted = st.npre + step - 1
    beginstep!(st, tprev, t)
    launchnewton!(st, st.decided, b)
    return nothing
end

# Whether the step run ahead whose read is in buffer `b` converged on the
# device in every condition, its corrections then counted; otherwise the
# step is to be taken again from its start (see `retakestep!`).
function settleahead!(st::BatchStepper, b::Int)
    dn = st.decided
    awaitread(dn.reads[b])
    flags, k = dn.hostflags[b], statuscolumn(dn.launched[b])
    all(j -> flags[j, k] == NEWTONDONE, 1:st.N) || return false
    notetaken!(dn, flags)
    for j in 1:st.N
        st.newtonwork.corrections[j] += flags[j, 3]
    end
    return true
end

# Step `step` from `tprev` to `t` taken again by `advance!`, after the
# device's work is done, from the state, the rate and the predictor its
# endpoint kept.
function retakestep!(st::BatchStepper, tprev, t, step)
    KernelAbstractions.synchronize(st.sys.backend)
    dn = st.decided
    copyto!(st.x, dn.x)
    copyto!(st.v, dn.v)
    copyto!(st.lastdelta, dn.lastdelta)
    copyto!(st.ca, dn.ca)
    advance!(st, tprev, t, step)
    return nothing
end

# the endpoint of a stepper's step on a device into `xend` (see
# `endpointkernel!`), the state, its rate and the predictor it starts
# from kept first in `keep`, a `DeviceNewton`, where given, and the rate
# along the algebraic directions that of the first step with `first`
function deviceendpoint!(st::BatchStepper, xend, keep = nothing; first::Bool = false)
    tab, h = st.sys.collocation.coefficients, st.sys.h
    S = Val(stagecount(tab))
    s = stagecount(tab)
    kx, kv, kd = isnothing(keep) ? (st.x, st.v, st.lastdelta) : (keep.x, keep.v, keep.lastdelta)
    isnothing(keep) || copyto!(keep.ca, st.ca)
    previousincrement!(st.b2, st.lastdelta, tab, st.algebraic)
    f = ntuple(l -> entry(tab.ainv, s, l)/h, S)
    p = ntuple(i -> ntuple(l -> entry(tab.predict, i, l), S), S)
    r = -tab.force[2]
    b = (entry(tab.ainv2, 2, 1)/h^2, entry(tab.ainv2, 2, 2)/h^2, tab.ainvone[2]/h)
    endpointkernel!(st.sys.backend, 64)(xend, st.v, st.lastdelta, st.accel, st.x, st.delta, kx, kv, kd, !isnothing(keep), f,
        r, p, b; ndrange = size(st.x))
    # the carried capacitive current, `-r ca + C a` (see `carriedforce!`)
    pivotsread!(st.accel, st.pivots)
    stepmulshift!(st.ca, st.sys.C, st.accel, st.ca, r)
    nullrate!(st.v, st.delta, st.b2, first, h, st.algebraic, st.b1)
    pivotsread!(st.v, st.pivots)
    return nothing
end

# The endpoint of a step on a device, one work item per row and
# condition, in the order of the host's broadcasts (see `stependpoint!`):
# `xend = x + d_s` and the rate `f_1 d_1 + ... + f_s d_s + r v`, which
# carries the start's rate `v`, the acceleration of the last stage
# `accel = b_1 d_1 + b_2 d_2 - b_3 v` from the start's rate, and the next
# step's predictor `lastdelta_i = p_i1 d_1 + ... + p_is d_s`, with `keep`
# the state, the rate and the predictor before it first copied into
# `kx`, `kv` and `kd`. `xend` may be `x`.
@kernel function endpointkernel!(xend, v, lastdelta, accel, x, @Const(delta), kx, kv, kd, keep::Bool, f, r, p, b)
    i, j = @index(Global, NTuple)
    @inbounds begin
        if keep
            kx[i, j], kv[i, j] = x[i, j], v[i, j]
            for st in 1:length(f)
                kd[i, j, st] = lastdelta[i, j, st]
            end
        end
        d = stageentries(delta, i, j, f)
        xend[i, j] = x[i, j] + d[length(f)]
        rate = f[1]*d[1]
        for l in 2:length(f)
            rate = rate + f[l]*d[l]
        end
        accel[i, j] = b[1]*d[1] + b[2]*d[2] - b[3]*v[i, j]
        v[i, j] = rate + r*v[i, j]
        for st in 1:length(f)
            q = p[st][1]*d[1]
            for l in 2:length(f)
                q = q + p[st][l]*d[l]
            end
            lastdelta[i, j, st] = q
        end
    end
end

# The accepted trial columns, where `mask` holds, taken into the base
# point of a step's Newton solve: the increments, the residual and the
# junction phases, nothing where the host's `newly` marks none, and on a
# device in one kernel.
function acceptcolumns!(delta, residual, phi, trial, trialresidual, trialphi, mask, newly)
    any(newly) || return nothing
    if delta isa Array
        maskcolumns!(delta, trial, mask)
        maskcolumns!(residual, trialresidual, mask)
        maskcolumns!(phi, trialphi, mask)
    else
        acceptkernel!(KernelAbstractions.get_backend(delta), 64)(delta, residual, phi, trial, trialresidual, trialphi, mask;
            ndrange = (max(size(delta, 1), size(phi, 1)), size(delta, 2), size(delta, 3)))
    end
    return nothing
end

@kernel function acceptkernel!(delta, residual, phi, @Const(trial), @Const(trialresidual), @Const(trialphi), @Const(mask))
    i, j, st = @index(Global, NTuple)
    @inbounds if mask[j]
        if i <= size(delta, 1)
            delta[i, j, st] = trial[i, j, st]
            residual[i, j, st] = trialresidual[i, j, st]
        end
        i <= size(phi, 1) && (phi[i, j, st] = trialphi[i, j, st])
    end
end

# The arrays a batch of `N` conditions fills, allocated before the
# conditions are split. Every one carries the condition last, so the
# arrays of a chunk are views along that axis and the batch's solution is
# the whole set. Every array is typed by its rank, and one the record
# does not keep is there with no saved times, so that the outputs of
# every record level are one type, the views of them a chunk steps into
# another, and the stepping compiles once for each with every save
# typed; the solution is built with `nothing` for the arrays not kept
# (see `recordedarray`). The checkpoints are the state and the stage
# predictor every `every` steps, `every` zero without any, the
# capacitive current carried into the step, and the factorization the
# solve stepped on, on which the responses replay the windows between.
struct BatchCheckpoints{A3, A4}
    every::Int
    flux::A3
    rate::A3
    increment::A4
    states::A3
    waves::A4
    force::A3
    factorization::AbstractFactorization
end
struct BatchOutputs{A2, A3, A4}
    voltage::A3
    incident::A3
    outgoing::A3
    phases::A4
    linewaves::A3
    history::A3
    flux::A3
    rate::A3
    stages::A4
    blockstates::A3
    checkpoints::BatchCheckpoints{A3, A4}
    # the waves leaving the line ports over the delay window before the
    # end, and the block states at the end
    finalwaves::A3
    finalstates::A2
    initialflux::A2
    initialrate::A2
    finalflux::A2
    finalrate::A2
    # the initial waves and block states on the host, written once
    initialwaves::Any
    initialstates::Any
end
# whether an array of the outputs is kept by the record: it then has its
# saved times, the dimension before the conditions
recorded(a) = size(a, ndims(a) - 1) > 0
recordedarray(a) = recorded(a) ? a : nothing

function batchoutputs(sys::TransientSystem, N, nsteps, saveevery, record, checkpointevery)
    savephases, savestates, savecheckpoints = recordlevel(record, saveevery)
    p = sys.problem
    backend = sys.backend
    n, np, nj = length(p), length(p.portimpedances), length(sys.lmolj)
    nl = 2length(p.lines)
    npre = lineprehistory(p, sys.h)
    nzs = blockstates(p)
    tab = sys.collocation.coefficients
    nstages = stagecount(tab)
    nsaved = cld(nsteps, saveevery) + 1
    # the checkpoints, and the history of the line waves before each of
    # them when that history would not outweigh the record of the waves
    K = checkpointevery > 0 ? Int(checkpointevery) : max(1, round(Int, sqrt(nsteps)))
    nc = savecheckpoints ? cld(nsteps, K) : 0
    tails = savecheckpoints && npre*nc <= nsteps + 1
    zeroed = (dims...) -> backendzeros(backend, Float64, dims...)
    voltage, incident, outgoing = [KernelAbstractions.allocate(backend, Float64, np, nsaved, N) for _ in 1:3]
    kept = keep -> keep ? nsaved : 0
    checkpoints = BatchCheckpoints(savecheckpoints ? K : 0, zeroed(n, nc, N), zeroed(n, nc, N), zeroed(n, nstages, nc, N),
        zeroed(nzs, nc, N), zeroed(nl, nl > 0 && tails ? npre : 0, tails ? nc : 0, N),
        zeroed(n, nc, N), sys.factorization)
    return BatchOutputs(voltage, incident, outgoing,
        zeroed(nj, nstages, kept(savephases), N),
        zeroed(nl, nl > 0 && (savephases || (savecheckpoints && !tails)) ? nsteps + 1 : 0, N),
        zeroed(nl, nl > 0 ? npre : 0, N),
        KernelAbstractions.allocate(backend, Float64, n, kept(savestates), N),
        KernelAbstractions.allocate(backend, Float64, n, kept(savestates), N),
        zeroed(n, nstages, kept(savestates), N),
        zeroed(nzs, kept(savestates && nzs > 0), N),
        checkpoints, zeroed(nl, nl > 0 ? npre : 0, N), zeroed(nzs, N),
        zeroed(n, N), zeroed(n, N), zeroed(n, N), zeroed(n, N), zeros(nl, N), zeros(nzs, N))
end

# the arrays of the conditions `ch`, views of the batch's along the
# condition axis, which a chunk fills as though they were its own
function chunkoutputs(out::BatchOutputs, ch)
    slice = a -> selectdim(a, ndims(a), ch)
    checkpoints = BatchCheckpoints(values(mapcheckpoints(slice, out.checkpoints))...)
    return BatchOutputs(slice(out.voltage), slice(out.incident), slice(out.outgoing),
        slice(out.phases), slice(out.linewaves), slice(out.history),
        slice(out.flux), slice(out.rate), slice(out.stages), slice(out.blockstates), checkpoints,
        slice(out.finalwaves), slice(out.finalstates), slice(out.initialflux), slice(out.initialrate), slice(out.finalflux), slice(out.finalrate),
        slice(out.initialwaves), slice(out.initialstates))
end

# the checkpoints of a batch's solution: the record's named tuple, or
# nothing without any
recordedcheckpoints(cp::BatchCheckpoints) = cp.every > 0 ? mapcheckpoints(identity, cp) : nothing

# the checkpoints of a record, a named tuple or the outputs', with `f`
# applied to each of their arrays and the factorization as it is, as a
# named tuple, or nothing without any
mapcheckpoints(f, cp) = isnothing(cp) ? nothing : (; every = cp.every, flux = f(cp.flux), rate = f(cp.rate),
    increment = f(cp.increment), states = f(cp.states), waves = f(cp.waves), force = f(cp.force),
    factorization = cp.factorization)

# The factorizations of every chunk, kept between the solves of one
# batch: one per chunk, taken over when the chunks are laid out as the
# kept ones are, since a factor holds the analyses of its conditions and
# an ordering is not cheap to find again.
function batchfactors(sys::TransientSystem, chunks, reuse)
    kept = isnothing(reuse) ? nothing : reuse.factor
    if kept isa Vector && length(kept) == length(chunks) && all(k -> kept[k] isa AbstractBatchFactor &&
            kept[k].ncolumns == length(chunks[k]), eachindex(chunks))
        return kept
    end
    return [batchfactor(sys, length(ch)) for ch in chunks]
end

# The bytes one condition of a host batch steps in, which the host groups
# its conditions by (see `conditionchunks`): the LU factors of its complex
# stage matrix, from the fill the system's ordering predicts
# (`sparsefactorbytes`), or under the batched LU its values and factors
# on the static plan (`staticbatchbytes`), and the arrays `batchstepper`
# holds for it over the states and the junctions. A device steps its
# batch as one chunk, whatever a condition holds.
function conditionbytes(sys::TransientSystem)
    sys.backend isa CPU || return Inf
    n, nj = length(sys.problem), length(sys.lmolj)
    # over the states: the state, its rate and the lines' work, the five
    # vectors of a step's start, the eight stage arrays and the three
    # products' and the rows' tolerances at every stage, and the two
    # complex vectors of the transform
    s = stagecount(sys.collocation.coefficients)
    states = 3 + 5 + s*(8 + 3 + 1) + 2*2
    # over the junctions: the phases of the base point and of the trial
    # and their currents at every stage, the complex mean slopes and the
    # relation's derivative
    junctions = s*3 + 2 + 1
    factors = sys.factorization isa BatchedLUFactorization ?
        staticbatchbytes(staticplan!(sys), sys.backend, ComplexF64, nnz(sys.jacobian)) :
        sparsefactorbytes(sys.collocation.cjacobian, ComplexF64, sys.collocation.ordering.ordering)
    return sizeof(Float64)*(states*n + junctions*nj) + factors
end

# The bytes one condition of a host batch's tangent or adjoint steps in
# along `ncolumns` directions or objectives, which the host groups its
# conditions by (see `conditionchunks`): the factors of its real stage
# pair's matrix (`sparsefactorbytes`) with the matrix's values, and the
# arrays of its workspace, a dozen over the states for each direction or
# objective and two more, those over the junctions and the stage
# stiffness.
function responsebytes(sys::TransientSystem, ncolumns::Integer)
    sys.backend isa CPU || return Inf
    plan = stageplan!(sys)
    n, nj = length(sys.problem), length(sys.lmolj)
    return sizeof(Float64)*(12*n*ncolumns + 2*n + nj*(ncolumns + 5) + nnz(plan.pattern)) +
        sparsefactorbytes(plan.pattern, Float64, plan.ordering.ordering)
end

# The statistics of a batch from those of its conditions. Every
# condition walks the same grid; the corrections, the factorizations and
# the retries are those of the condition which needed the most, each the
# largest; summing them would count one grid several times over. The
# recoveries are the conditions which moved to cuDSS, each once, and the
# step of the first move, zero without any.
function mergebatchstats(each)
    s = first(each)
    moves = [c.recoverystep for c in each if c.recoveries > 0]
    return (; steps = s.steps, newtoncorrections = maximum(c -> c.newtoncorrections, each),
        factorizations = maximum(c -> c.factorizations, each), retries = maximum(c -> c.retries, each),
        recoveries = length(moves), recoverystep = isempty(moves) ? 0 : minimum(moves),
        rtol = s.rtol, atol = s.atol, iterations = s.iterations, factorization = s.factorization)
end

# the stepping of the chunk `k` of a batch, its conditions `ch`, which the
# queue's workers call (`runqueue`)
struct BatchChunk{O, S, P, I, F} <: Function
    out::O
    sys::S
    problems::P
    init::I
    times::Vector{Float64}
    saveevery::Int
    rtol::Float64
    atol::Float64
    iterations::Int
    factors::F
    recover::Bool
end
(c::BatchChunk)(_, k, ch) = batchrun!(chunkoutputs(c.out, ch), c.sys, c.problems[ch], chunkinitial(c.init, ch),
    c.times, c.saveevery, c.rtol, c.atol, c.iterations, c.factors[k], ch; c.recover)

# The integration of a batch under the Lobatto IIIA rule: the arrays of
# every condition allocated once, the conditions split into chunks, on the
# host as many conditions each as fit a worker's cache, and each chunk
# stepped into its own views of them, the workers of the session taking
# the chunks one after another (see `conditionchunks`). A device steps the
# whole batch as one chunk.
function batchintegrate(sys::TransientSystem, problems, t0, tf, nsteps, initialstates,
        saveevery, record, checkpointevery, rtol, atol, iterations, reuse;
        chunks = conditionchunks(sys.backend, length(problems), conditionbytes(sys)), recover::Bool = false)
    h = sys.h
    times = [k == nsteps ? tf : t0 + k*h for k in 0:nsteps]
    savedtimes = [times[1]; [times[step + 1] for step in 1:nsteps if step % saveevery == 0 || step == nsteps]]
    out = batchoutputs(sys, length(problems), nsteps, saveevery, record, checkpointevery)
    init = batchinitial(sys, problems, initialstates, t0, rtol, atol)
    factors = batchfactors(sys, chunks, reuse)
    # one chunk steps into the same views of the arrays as the chunks of
    # a threaded batch do, so that the stepping compiles for one form of
    # its outputs
    # the chunks share the system and nothing else: their steppers,
    # factors and arrays are their own; a host chunk reads the system and
    # does not write it, and a device's one chunk assembles its stage
    # values in the values of the system's Jacobian (see `stagevalues!`)
    each = runqueue(BatchChunk(out, sys, problems, init, times, saveevery, rtol, atol, iterations, factors,
        recover), chunks, queueworkers(sys.backend, length(chunks)))
    stats = Vector{NamedTuple}(undef, length(problems))
    for (ch, s) in zip(chunks, each)
        for (c, j) in zip(ch, eachindex(s))
            stats[c] = s[j]
        end
    end
    checkendpoint(out.finalflux, out.finalrate, nsteps, Float64(tf))
    isnothing(reuse) || (reuse.factor = factors)
    arrays = (; out.voltage, out.incident, out.outgoing, phases = recordedarray(out.phases),
        linewaves = recordedarray(out.linewaves), history = recordedarray(out.history), flux = recordedarray(out.flux),
        rate = recordedarray(out.rate), stages = recordedarray(out.stages), checkpoints = recordedcheckpoints(out.checkpoints),
        finalwaves = isempty(sys.problem.lines) ? nothing : out.finalwaves,
        finalstates = isnothing(sys.collocation.coupling) ? nothing : out.finalstates, out.initialflux, out.initialrate,
        out.finalflux, out.finalrate, blockstates = recordedarray(out.blockstates), out.initialwaves, out.initialstates,
        initialdrive = init.b0, initialgrid = init.grid)
    return TransientBatchSolution(problems, sys.method, h, savedtimes, arrays, stats)
end

# The initial states of every condition of a batch, read on the host and
# checked against the algebraic equations before any chunk steps, so that
# a state a condition refuses is refused from the caller's task before a
# thread has begun stepping another: the fluxes and the rates, the
# history of the line waves before the start of every condition and its
# last column, the waves at the start, the block states, and with
# perfect couplings the drive at the start their multipliers are read
# with (see `startmultipliers!`), `(state, condition)`, else empty, and
# the columns and the spacing of each state's history of the waves,
# `(2, condition)`, on which the tangent takes its initial waves. The
# currents the lines force at the start, read from each state's own
# history at its own step as a stepper reads them (see `stateforcing`),
# are what the check and that drive read. The check runs on the host
# under every backend, once per call, on the host's initial states: a
# few sparse products per condition, which take less than one device
# step of the batch where no direction is inertialess and a few device
# steps where one is, against the launches and the reads of a device
# check.
function batchinitial(sys::TransientSystem, problems, initialstates, t0, rtol, atol)
    p = sys.problem
    N = length(problems)
    n = length(p)
    h = sys.h
    nl = 2length(p.lines)
    npre = lineprehistory(p, h)
    x0, v0, w0, tailh = zeros(n, N), zeros(n, N), zeros(nl, N), zeros(nl, npre, N)
    q0, qerror = zeros(nl, N), zeros(nl, N)
    grid = zeros(2, N)
    for (j, state) in enumerate(initialstates)
        xj, vj = state.flux, state.rate
        (length(xj) == n && length(vj) == n) || throw(DimensionMismatch(lazy"the state has $(n) entries; use transientstate."))
        (all(isfinite, xj) && all(isfinite, vj)) || throw(ArgumentError("the initial state must be finite."))
        x0[:, j] .= xj
        v0[:, j] .= vj
        wj = initialwaves(state, p, h, npre)
        all(isfinite, wj) || throw(ArgumentError("the initial line waves must be finite."))
        grid[:, j] .= (isempty(state.waves) ? 0 : size(state.waves, 2), state.wavesdt)
        tailh[:, :, j] .= wj
        w0[:, j] .= view(wj, :, npre)
        if nl > 0
            forced, readerror = stateforcing(state, p)
            q0[:, j] .= forced
            qerror[:, j] .= readerror
        end
    end
    z0 = zeros(blockstates(p), N)
    withblocks = !isnothing(sys.collocation.coupling)
    if withblocks
        for (j, state) in enumerate(initialstates)
            zj = initialblockstates(state, p)
            length(zj) == size(z0, 1) && all(isfinite, zj) || throw(DimensionMismatch(lazy"the state needs $(size(z0, 1)) finite block states; use transientstate."))
            z0[:, j] .= zj
        end
    end
    # the check of the algebraic equations at the start, per condition
    # under its own drives, the lines forcing what their history says
    # arrives at the start, to within the error of that read
    resting = withblocks ? restingwaves(sys, z0, t0) : nothing
    # the drive the multipliers are read with, kept for the tangent of
    # the reading (see `startreadingtangent!`), since the record holds
    # the lines' history only resampled at the solve's step
    coupled = size(p.couplednull, 2) > 0
    b0 = zeros(coupled ? n : 0, N)
    for j in 1:N
        if coupled
            b0[:, j] .= hostdrivecurrent(sys, t0, problems[j], q0[:, j], isnothing(resting) ? nothing : resting[:, j])
            startmultipliers!(view(x0, :, j), view(v0, :, j), p, sys.projection, view(b0, :, j))
        end
        c = transientconsistency(sys, view(x0, :, j), view(v0, :, j), t0, problems[j],
            q0[:, j], isnothing(resting) ? nothing : resting[:, j], qerror[:, j])
        consistentstate(c, atol, rtol) || throw(ArgumentError(
            lazy"the initial state of condition $(j) violates the algebraic equations of the circuit along a direction without capacitance to ground (a node no capacitor touches, a capacitive island, a coupled inductor or gauge row); supply a consistent transientstate, or start the drive from an equilibrium."))
    end
    return (; x0, v0, w0, tailh, z0, b0, grid)
end

# the initial arrays of the conditions `ch` of a batch, copied so that a
# chunk moves plain host arrays to its backend
chunkinitial(init, ch) = (; x0 = init.x0[:, ch], v0 = init.v0[:, ch], w0 = init.w0[:, ch],
    tailh = init.tailh[:, :, ch], z0 = init.z0[:, ch])

# One chunk of a batch stepped along `times` into the arrays `out`, on
# the factorizations `bf`, from the initial arrays `init` of its
# conditions, whose indices in the batch are `conditions`: every step
# advanced and saved. The record is whichever arrays of `out` are there to
# be filled. With `recover`, a device's batched LU moves a condition whose
# static pivot fails to cuDSS (see `recovery!`), and its statistics name
# the step it moved in, the first step for the factorization at the
# start. Returns the statistics of each of its conditions.
function batchrun!(out, sys::TransientSystem, problems, init, times, saveevery,
        rtol, atol, iterations, bf::AbstractBatchFactor, conditions; recover::Bool = false)
    p = sys.problem
    backend = sys.backend
    N = length(problems)
    n = length(p)
    t0, nsteps = first(times), length(times) - 1
    savelinewaves, savehistory = recorded(out.linewaves), recorded(out.history)
    checkpoints = out.checkpoints
    savecheckpoints = checkpoints.every > 0
    K = checkpoints.every
    tails = savecheckpoints && size(checkpoints.waves, 2) > 0
    st = batchstepper(sys, problems, rtol, atol, iterations, bf; conditions)
    recovery!(bf, sys, recover)
    moves = zeros(Int, N)
    nl = 2length(p.lines)
    npre = st.npre
    isnothing(st.rw) || copyto!(st.rw.z, init.z0)
    copyto!(out.initialwaves, init.w0)
    copyto!(out.initialstates, init.z0)
    # With checkpoints, the factorizations begin anew at the initial
    # state, whatever a kept factor held, which the first window of steps
    # starts on, and every later window starts on its checkpoint, as the
    # replay starts each (see `responsewindows`), so the replay retraces
    # the solve's steps exactly
    pivotchecked!(st, init.x0, init.v0, nothing, 0, t0; fresh = savecheckpoints)
    notemoves!(moves, bf, 1)
    # the history of the line waves before the start; with a record of
    # the phases or the states the waves leaving every port at every step,
    # which the responses read, and with checkpoints the history before
    # each of them, or those waves where that history would outweigh them
    tail = tobackend(backend, init.tailh)
    sethistory!(st, times, tail, 0)
    startforce!(st, t0)
    savehistory && copyto!(out.history, tail)
    savelinewaves && (view(out.linewaves, :, 1, :) .= tobackend(backend, init.w0))
    stepperdrives!(st, t0)
    saveoutputs!(out, 1, st, sys)
    copyto!(out.initialflux, st.x)
    copyto!(out.initialrate, st.v)
    saved = 1
    tprev = t0
    # the steps run ahead of their reads where the device decides the
    # Newton iteration and nothing else in a step reads the device: no
    # lines or checkpoints; `open` the step
    # whose read is outstanding, and `retake!(k)` step `k` taken again
    # from its start, with its outputs. The first step is taken by
    # `advance!`, the path of a step taken again, so that a call compiles
    # both at its start, the precompile workload's call among them.
    runahead = !isnothing(st.decided) && iterations > 0 && nl == 0 && !savecheckpoints
    open = 0
    retake! = k -> begin
        retakestep!(st, times[k], times[k + 1], k)
        if k % saveevery == 0 || k == nsteps
            stepperdrives!(st, times[k + 1])
            saveoutputs!(out, k ÷ saveevery + 1 + (k % saveevery != 0), st, sys)
        end
        return nothing
    end
    for step in 1:nsteps
        checkchunks(step)
        t = times[step + 1]
        if savecheckpoints && (step - 1) % K == 0
            c = (step - 1) ÷ K + 1
            copyto!(view(checkpoints.flux, :, c, :), st.x)
            copyto!(view(checkpoints.rate, :, c, :), st.v)
            isnothing(st.rw) || (view(checkpoints.states, :, c, :) .= st.rw.z)
            size(checkpoints.force, 1) > 0 && copyto!(view(checkpoints.force, :, c, :), st.ca)
            for i in axes(st.lastdelta, 3)
                view(checkpoints.increment, :, i, c, :) .= stage(st.lastdelta, i)
            end
            nl > 0 && tails && readhistory!(view(checkpoints.waves, :, :, c, :), st.waves, step)
            c > 1 && pivotchecked!(st, st.x, st.v, st.lastdelta, step - 1, tprev)
        end
        # A step whose Newton iteration the device decides runs ahead of
        # its read: the step before is settled while this one's iteration
        # runs, and this one's endpoint launched after, keeping the state
        # it starts from. A step before whose read refuses it, a condition
        # not converged on the device, returns to its start and is taken
        # again as `advance!` takes it, its outputs saved again, and this
        # one launched anew.
        if runahead && step > 1 && !any(st.stalefailed)
            b = isodd(step) ? 1 : 2
            launchahead!(st, tprev, t, step, b)
            if open > 0 && !settleahead!(st, 3 - b)
                retake!(open)
                if any(st.stalefailed)
                    open = 0
                    advance!(st, tprev, t, step)
                else
                    launchahead!(st, tprev, t, step, b)
                    deviceendpoint!(st, st.x, st.decided)
                    open = step
                end
            else
                deviceendpoint!(st, st.x, st.decided)
                open = step
            end
        else
            open > 0 && !settleahead!(st, isodd(open) ? 1 : 2) && retake!(open)
            open = 0
            advance!(st, tprev, t, step)
        end
        notemoves!(moves, bf, step)
        tprev = t
        savelinewaves && (view(out.linewaves, :, step + 1, :) .=
            view(st.waves, :, ringslot(npre + step, size(st.waves, 2)), :))
        if step % saveevery == 0 || step == nsteps
            saved += 1
            stepperdrives!(st, t)
            saveoutputs!(out, saved, st, sys)
        end
    end
    open > 0 && !settleahead!(st, isodd(open) ? 1 : 2) && retake!(open)
    KernelAbstractions.synchronize(backend)
    checkfactors(bf)
    copyto!(out.finalflux, st.x)
    copyto!(out.finalrate, st.v)
    # a carried force out of the floating-point range is an endpoint out
    # of it as well, which `checkendpoint` refuses by the rate it marks
    for j in findall(!, vec(Array(all(isfinite, st.ca; dims = 1))))
        fill!(view(out.finalrate, :, j), NaN)
    end
    nl > 0 && readhistory!(out.finalwaves, st.waves, nsteps + 1)
    isnothing(st.rw) || copyto!(out.finalstates, st.rw.z)
    stats = [conditionstats(st, moves, 1, nsteps, rtol, atol, iterations, sys.factorization)]
    for j in 2:N
        push!(stats, conditionstats(st, moves, j, nsteps, rtol, atol, iterations, sys.factorization))
    end
    return stats
end

# the statistics of condition `j` of a stepper which took `nsteps` steps,
# the condition's first move to cuDSS at step `moves[j]`
function conditionstats(st::BatchStepper, moves, j, nsteps, rtol, atol, iterations, factorization)
    nw = st.newtonwork
    return (; steps = nsteps, newtoncorrections = nw.corrections[j], factorizations = st.factorizations + nw.factorizations[j],
        retries = nw.retries[j], recoveries = Int(moves[j] > 0), recoverystep = moves[j],
        rtol = Float64(rtol), atol = Float64(atol), iterations = Int(iterations), factorization)
end

# The outputs of the saved time `saved` of a chunk's arrays `out`: the
# port waves, the phases and the states
function saveoutputs!(out, saved, st::BatchStepper, sys::TransientSystem)
    portwaves!(view(out.voltage, :, saved, :), view(out.incident, :, saved, :),
        view(out.outgoing, :, saved, :), sys, st.v, st.values, st.portwork)
    if recorded(out.phases)
        for i in axes(st.phi, 3)
            view(out.phases, :, i, saved, :) .= stage(st.phi, i)
        end
    end
    if recorded(out.flux)
        copyto!(view(out.flux, :, saved, :), st.x)
        copyto!(view(out.rate, :, saved, :), st.v)
        for i in axes(st.delta, 3)
            view(out.stages, :, i, saved, :) .= stage(st.delta, i)
        end
        recorded(out.blockstates) && (view(out.blockstates, :, saved, :) .= st.rw.z)
    end
    return nothing
end

# A window of steps a response walks: its steps, `phases!(buffer, k)`
# filling the `(nj, N, 2)` buffer with the phases of the step from time
# `k` to `k + 1`, the replay to run before the window, if any,
# and `state!(x, v, k)` and `stages!(buffer, k)` filling the states and
# the stage increments where
# a response reads them. The readers are held
# untyped, so that a window of a phase record and a window of
# checkpoints, with or without the states, are one type and a response
# compiles once for every kind; a reader is one dynamic call per step.
struct ResponseWindow
    steps::UnitRange{Int}
    phases!::Any
    replay::Any
    state!::Any
    stages!::Any
end

# The windows of steps a response walks and the phases of each. With a
# phase record, one window of every step reading the record; with
# checkpoints, one window per checkpoint, replayed from its state by the
# stepper into a buffer of the window's stage phases, walked forward by
# the tangent and backward by the adjoint, on the stepper given, a
# workspace's kept one, or one built here. A replayed window ends within
# `replayrtol` of the largest entry of the next checkpoint, as it retraces
# the solve's steps, or the record was not reproduced. The return type is
# declared, as the call is dynamic on the solution's untyped record and
# the responses step on the windows.
function responsewindows(sol::TransientBatchSolution, sys::TransientSystem, forward::Bool;
        withstates::Bool = false, stepper = nothing, replayrtol::Float64 = 8eps(Float64))::Vector{ResponseWindow}
    nt = length(sol.times)
    ns = stagecount(sys.collocation.coefficients)
    isnothing(sol.phases) || return [recordwindow(sol, withstates)]
    cps = sol.checkpoints
    K, nc = cps.every, size(cps.flux, 2)
    N = length(sol.problems)
    nj = length(sys.lmolj)
    st = isnothing(stepper) ? replaystepper(sys, sol) : stepper
    rsys = st.sys
    # the factorizations begun anew at the first checkpoint, the initial
    # state, as the solve began them, so that each window's are the ones
    # the solve had at its checkpoint whatever window was replayed before:
    # the first window's those, begun anew again where another window was
    # replayed since (`atstart`), and a later window's refactorized at its
    # checkpoint; a device's batched LU moves a condition to cuDSS where
    # the solve did, its static pivots failing at the same values, and a
    # window begins with those the solve had moved before it (see
    # `recovery!`)
    moves = [s.recoverystep for s in sol.conditionstats]
    recovery!(st.bf, rsys, true)
    Base.invokelatest(setstate!, st, view(cps.flux, :, 1, :), view(cps.rate, :, 1, :), nothing; fresh = true)
    atstart = Ref(true)
    nl = 2length(sys.problem.lines)
    npre = st.npre
    record = sol.linewaves
    buffer = backendzeros(sys.backend, Float64, nj, ns, K + 1, N)
    # the states of the window and the stage increments of its steps, for
    # the responses which read them
    n = length(sys.problem)
    nx = withstates ? n : 0
    xbuffer = backendzeros(sys.backend, Float64, nx, K + 2, N)
    vbuffer = backendzeros(sys.backend, Float64, nx, K + 2, N)
    dbuffer = backendzeros(sys.backend, Float64, nx, ns, K + 1, N)
    windows = map(1:nc) do c
        kstart = (c - 1)*K + 1
        kend = min(c*K, nt - 1)
        replay = () -> begin
            lastdelta = similar(st.lastdelta)
            for i in 1:ns
                stage(lastdelta, i) .= view(cps.increment, :, i, c, :)
            end
            # the first window on the setup's factorizations keeps the
            # conditions the setup moved, as the solve's first window does
            if c > 1 || !atstart[]
                recovery!(st.bf, rsys, true, findall(s -> 0 < s < kstart, moves))
                Base.invokelatest(setstate!, st, view(cps.flux, :, c, :), view(cps.rate, :, c, :), lastdelta; fresh = c == 1)
            end
            atstart[] = false
            isnothing(st.rw) || (st.rw.z .= view(cps.states, :, c, :))
            size(cps.force, 1) > 0 && copyto!(st.ca, view(cps.force, :, c, :))
            if nl > 0 && size(cps.waves, 2) > 0
                sethistory!(st, sol.times, view(cps.waves, :, :, c, :), kstart - 1)
            elseif nl > 0
                # the history columns `kstart` to `npre + kstart - 1` from the
                # record, whose column `j` is history column `npre + j - 1`,
                # and before it the history the solve started from, whose
                # column `npre` the record's first repeats
                st.times = sol.times
                before = max(npre - kstart, 0)
                if before > 0
                    fillhistory!(st.waves, view(sol.history, :, kstart:npre - 1, :), kstart)
                end
                fillhistory!(st.waves, view(record, :, max(kstart - npre + 1, 1):kstart, :), kstart + before)
                st.accepted = npre + kstart - 1
            end
            withstates && (copyto!(view(xbuffer, :, 1, :), st.x); copyto!(view(vbuffer, :, 1, :), st.v))
            for k in kstart:kend
                advance!(st, sol.times[k], sol.times[k + 1], k)
                for i in 1:ns
                    view(buffer, :, i, k - kstart + 2, :) .= stage(st.phi, i)
                end
                if withstates
                    for i in 1:ns
                        view(dbuffer, :, i, k - kstart + 1, :) .= stage(st.delta, i)
                    end
                    copyto!(view(xbuffer, :, k - kstart + 2, :), st.x)
                    copyto!(view(vbuffer, :, k - kstart + 2, :), st.v)
                end
            end
            # the replayed window ends where the next checkpoint was taken,
            # to roundoff, as it retraces the solve's steps
            if c < nc
                next = view(cps.flux, :, c + 1, :)
                gap = maximum(abs, st.x .- next)
                gap <= replayrtol*maximum(abs, next) || error(
                    lazy"the replay of a window of checkpoints does not reach the next checkpoint, by $(gap); the record was not reproduced.")
            end
            nothing
        end
        phases! = (b, k) -> begin
            for i in 1:ns
                view(b, :, :, i) .= view(buffer, :, i, k - kstart + 2, :)
            end
            nothing
        end
        state! = !withstates ? nothing : (x, v, k) -> begin
            copyto!(x, view(xbuffer, :, k - kstart + 1, :))
            copyto!(v, view(vbuffer, :, k - kstart + 1, :))
            nothing
        end
        stages! = !withstates ? nothing : (b, k) -> begin
            for i in 1:ns
                view(b, :, :, i) .= view(dbuffer, :, i, k - kstart + 1, :)
            end
            nothing
        end
        ResponseWindow(kstart:kend, phases!, replay, state!, stages!)
    end
    return forward ? windows : reverse(windows)
end

# The one window of a phase record, every step, reading the record: its
# phases, and with `withstates` its states and stage increments.
function recordwindow(sol::TransientBatchSolution, withstates::Bool)
    phases = sol.phases
    phases! = (buffer, k) -> begin
        for i in axes(phases, 2)
            view(buffer, :, :, i) .= view(phases, :, i, k + 1, :)
        end
        nothing
    end
    # the states and the stage increments of the record, when asked for
    flux, rate, stages = sol.flux, sol.rate, sol.stages
    withstates && isnothing(stages) && throw(ArgumentError("the record holds no states; solve with record = :states or :checkpoints."))
    state! = !withstates ? nothing : (x, v, k) -> (copyto!(x, view(flux, :, k, :)); copyto!(v, view(rate, :, k, :)); nothing)
    stages! = !withstates ? nothing : (buffer, k) -> begin
        for i in axes(stages, 2)
            view(buffer, :, :, i) .= view(stages, :, i, k + 1, :)
        end
        nothing
    end
    return ResponseWindow(1:length(sol.times) - 1, phases!, nothing, state!, stages!)
end

# The stepper a record of checkpoints is replayed on: the batch's
# stepper on its own factorizations, at the solve's tolerances and under
# the record's problems, on the system of the response `sys` where it
# factorizes as the solve did, and otherwise on one of its circuit which
# does, so that the replay takes the solve's factorizations call for
# call whatever factorization the response solves on. A workspace keeps
# its own across the responses of its shape, the factorizations with
# their analyses along with it, and hands it over set to the record in
# hand.
function replaystepper(sys::TransientSystem, sol::TransientBatchSolution)
    f = sol.checkpoints.factorization
    rsys = f == sys.factorization ? sys : transientsystem(sys.problem, sys.h, sys.method, sys.backend, f)
    return batchstepper(rsys, sol.problems, sol.stats.rtol, sol.stats.atol, sol.stats.iterations,
        batchfactor(rsys, length(sol.problems)))
end
# whether the system `rsys` replays a record of checkpoints factorized by
# `f` for a response on `sys`, as `replaystepper` chooses it
replays(rsys::TransientSystem, sys::TransientSystem, f) =
    f == sys.factorization ? rsys === sys : rsys.problem === sys.problem && rsys.h == sys.h && rsys.factorization == f
function replaystepper!(w, sol::TransientBatchSolution, sys::TransientSystem)
    isnothing(sol.checkpoints) && return nothing
    st = w.replay
    if !(st isa BatchStepper) || !replays(st.sys, sys, sol.checkpoints.factorization) || st.N != length(sol.problems)
        st = replaystepper(sys, sol)
        w.replay = st
    end
    st.problems = sol.problems
    st.rowtol.limits .= (sol.stats.atol, sol.stats.rtol)
    st.iterations = sol.stats.iterations
    return st
end

# an array of a solution with a trailing dimension of one: a condition
# of a batch is a view of the batch's array at its index, and gets that
# index back as a range, a view of the same array again rather than a
# reshape of the view, so that the readers of a response walk a strided
# view as they do for a range of conditions
function expand(a)
    isnothing(a) && return nothing
    if a isa SubArray && last(parentindices(a)) isa Integer
        j = last(parentindices(a))
        return view(parent(a), Base.front(parentindices(a))..., j:j)
    end
    return reshape(a, size(a)..., 1)
end

# an ordinary solution as a batch of one, its arrays with a trailing
# dimension of one: the responses' entries take the batch form, and a
# solution through this
batchof(sol::TransientSolution) =
    TransientBatchSolution([sol.problem], sol.method, sol.dt, sol.times, solutionarrays(expand, sol), [sol.stats])
# the arrays of a response of a batch of one without the trailing
# dimension of one, as the response of the solution
dropcondition(a) = isnothing(a) ? nothing : reshape(a, size(a)[1:end-1]...)

# a batch of one is an ordinary solution
function unbatch(b::TransientBatchSolution)
    return TransientSolution(b.problems[1], b.method, b.dt, b.times, solutionarrays(dropcondition, b), b.conditionstats[1])
end
