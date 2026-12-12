"""
    JosephsonCircuitsCUDSSExt

Package extension loaded with `using CUDSS`. It supplies the cuDSS
factorizations: `_cudss_factorize` and `_cudss_factorize!` for one sparse
system, real or complex, from the host or with its values on the device,
with the solves of `myldiv!` and, for several right hand sides at once,
`matrixsolve!`, and of the transposed system through `transpose`; and
`_cudss_sweep`, a uniform batch analyzed, with `_cudss_sweepbytes`,
cuDSS's estimate of its memory, by which a sweep sizes its batch,
`_cudss_sweeprefactorize!`, its factorization, `_cudss_sweeppivots`, the
pivots that factorization replaced, `_cudss_sweepapply!`, a solve of
the batch or of its transpose on that factorization, and
`_cudss_sweepcheck`, the check of cuDSS's device-side error information,
for a frequency sweep, which solves both directions on one factorization,
and for the transient batch, which solves many times per factorization.
"""
module JosephsonCircuitsCUDSSExt

using JosephsonCircuits
using CUDA
using CUDA.CUSPARSE
using CUDSS
using SparseArrays
using LinearAlgebra

import JosephsonCircuits: _cudss_factorize, _cudss_factorize!,
    _cudss_analyze, _cudss_firstfactorization!, _cudss_bytes,
    _cudss_sweep, _cudss_sweeprefactorize!, _cudss_sweepapply!,
    _cudss_sweeprestart!,
    _cudss_release!, _cudss_sweeppivots,
    _cudss_sweepbytes, _cudss_sweepheldbytes, _cudss_sweepcheck, myldiv!, cscvaluepermutation, rowpointer, columnindices

# ---------------------------------------------------------------------------
# binding the caller's vectors to a cuDSS descriptor
# ---------------------------------------------------------------------------

# cuDSS reads the right hand side and writes the solution through a descriptor
# which carries a device pointer, and `cudss(phase, solver, x::CuVector,
# b::CuVector)` builds a fresh pair of descriptors on every call. Building them
# once and rebinding them to the caller's vectors saves both the construction
# and a copy through an owned buffer.
#
# Rebinding needs the vector to be a device vector of the right element type
# and length. The right hand sides of the Krylov iteration are columns of the
# Arnoldi basis; CUDA.jl represents a contiguous view of a `CuMatrix` as a
# `CuArray`, so they qualify, but a caller with anything else still gets a
# correct answer through the staging path below.
bindable(v, ::Type{T}, n::Integer) where {T} = v isa CuVector{T} && length(v) == n

# Bind the solution and right hand side descriptors of a uniform batch to
# `X` and `B`, `(n, nrhs, nbatch)` device arrays. A batch of one is not a
# batch: cuDSS rejects the batched descriptors, so the single system's
# matrices are bound directly.
function bindbatch!(xdesc, bdesc, X::CuArray{T,3}, B::CuArray{T,3}) where {T}
    if size(X, 3) > 1
        CUDSS.cudss_update(xdesc, X)
        CUDSS.cudss_update(bdesc, B)
    else
        CUDSS.cudss_update(xdesc, reshape(X, size(X, 1), :))
        CUDSS.cudss_update(bdesc, reshape(B, size(B, 1), :))
    end
    return xdesc, bdesc
end

# The settings every factorization here is made with, then the caller's
# own (the keywords of the factorization object), so that either can be
# overridden. An ideal short scattering block has S = -1, so its
# constitutive coefficient C = R^(1/2)(I + S) is exactly zero: the block's
# auxiliary port current appears with a zero diagonal, a pure constraint
# row. Host KLU pivots through that structure. cuDSS pivots within a
# supernode, and on such systems it has returned a factorization whose
# solves fall short of the host's, which stalls the Newton-Krylov solve,
# and a batched factorization without a number. The matching which would
# permute and scale the matrix ahead of the factorization is off
# ("default", none): a uniform batch does not support it, and a sweep's
# analysis runs before its values are assembled, from which cuDSS's default
# matching, on for a general matrix, scales a one-system batch to
# solutions without a number; a system of a sweep whose solve misses its
# backward error tolerance is factorized again on its own, from its
# assembled values, with matching (`resolvematched!`). So pivots below a
# threshold are
# perturbed, and the solves on a factorization which perturbed one take `ir_n_steps` steps of
# iterative refinement to clean up after it (`refinement!`); the solves on
# any other factorization take none, which saves two substitutions and two
# products with the matrix a solve for the digit or two cuDSS's pivoting
# within its supernodes can lose on systems of many modes. The threshold is
# absolute, below the scaled Jacobian entries, which are of order one, and
# below the entries of the frequency sweep, which divides each row and then
# each column by its largest entry (`SweepEquilibration`), so a well
# pivoted system is unaffected. The solver starts without refinement, and
# the number of steps it takes after a perturbed pivot is returned.
#
# A uniform batch also refines the solves on every factorization by
# `refinesteps` steps (`_cudss_sweep`), which a frequency sweep sets
# (`DEVICEREFINESTEPS`) and the transient leaves at none; it is the
# package's setting, not handed to cuDSS.
#
# https://docs.nvidia.com/cuda/cudss/advanced_features.html#numerical-pivoting
function configure!(solver; ir_n_steps::Integer = 2, refinesteps = nothing,
    kwargs...)
    CUDSS.cudss_set(solver, "matching_alg", "default")
    CUDSS.cudss_set(solver, "pivot_epsilon", 1e-8)
    CUDSS.cudss_set(solver, "ir_n_steps", 0)
    for (k, v) in kwargs
        CUDSS.cudss_set(solver, string(k), v)
    end
    return Int(ir_n_steps)
end

# After a numeric phase: the pivots it replaced, read on the host, which
# waits for the factorization, and the refinement of the solves which
# follow it set to `steps` if it replaced any and to `base` if not,
# `current` being the setting the solver holds. A factorization whose
# setting does not depend on the count (`steps` equal to `base`) is not
# read unless `count` asks for the pivots. Returns the pivot count, or -1
# if it was not read, and the new setting.
function refinement!(solver, steps::Int, current::Int; count::Bool = false,
    base::Int = 0)
    (steps != base || count) || return -1, setrefinement!(solver, base, current)
    npivots = Int(cudss_get(solver, "npivots"))
    return npivots, setrefinement!(solver, npivots > 0 ? steps : base, current)
end
setrefinement!(solver, want::Int, current::Int) =
    (want == current || CUDSS.cudss_set(solver, "ir_n_steps", want); want)

# The device-side error information `CUDSS_DATA_INFO` of `solver`: an error
# naming the value, cuDSS's release and `phase`, the phases since the value
# was last read, for a nonzero one, which is set back to zero first, as
# cuDSS's reference does before it factorizes again, so that an error is
# reported once and a factorization made after it reports its own. cuDSS
# documents that it reports
# asynchronous failures there, apart from each call's status, that it gives
# the value a numerical meaning only for positive definite matrix types (a
# general matrix's small pivots are replaced and counted instead), and that
# the query synchronizes as the value needs: the read waits for the phases
# queued before it. That a nonzero value stays through the later solves,
# factorizations and refactorizations until it is set again is observed on
# cuDSS 1.0.0, for one system and for a uniform batch, not documented;
# CUDSS.jl sets the value to zero before every refactorization, which
# therefore reads it first.
function checkinfo(solver, phase::AbstractString)
    info = Int(cudss_get(solver, "info"))
    iszero(info) && return nothing
    CUDSS.cudss_set(solver, "info", 0)
    error(lazy"cuDSS $(CUDSS.version()) reports device-side error information $(info) after the $(phase), which is not a documented numerical condition.")
end

# ---------------------------------------------------------------------------
# unbatched: one sparse system on the device, analysis reused across steps
# ---------------------------------------------------------------------------

mutable struct CUDSSSolve{TS,TM,TV,TD,Tv<:Union{AbstractFloat,Complex}}
    solver::TS
    A::TM              # device copy of the matrix, values overwritten in place
    x::TV
    b::TV
    # the solution and right hand side descriptors, created once and rebound
    # to the caller's vectors on each solve
    xdesc::TD
    bdesc::TD
    # the device matrix is CSR and the host one CSC, so its stored values are
    # a permutation of theirs. the pattern never changes, so the permutation
    # is computed once here and the values are reordered on the host, where
    # they already are, into one contiguous transfer.
    perm::Vector{Int}
    # the staging buffer for that reorder, in the element type of the matrix:
    # cuDSS factorizes in single as well as in double precision, and the
    # working precision of the solve is what the caller handed in.
    vals::Vector{Tv}
    # a host vector of the system's length, through which a right hand side
    # or a solution on the host other than an `Array`, a column of a host
    # matrix say, crosses to and from the device
    host::Vector{Tv}
    # the refinement steps of a solve after a factorization which replaced
    # a pivot, and the setting the solver holds for the current one
    steps::Int
    irsteps::Int
    # the pivots the last factorization replaced, -1 if it was not read
    npivots::Int
    # whether the numeric factorization has run: an analysis made to size
    # a coupling (`_cudss_analyze`) is factorized at its first use
    factored::Bool
end

# one sparse system from the host, real or complex: the matrix crosses to
# the device, with the permutation which reorders its column major values
# into the row major order stored there
function _cudss_factorize(A::SparseMatrixCSC{Tv,<:Integer};
    kwargs...) where {Tv<:Union{AbstractFloat,Complex}}
    return _cudss_factorize(CuSparseMatrixCSR(A), cscvaluepermutation(A);
        kwargs...)
end

# ---------------------------------------------------------------------------
# values already on the device, in the row major order the device matrix
# stores: nothing crosses to the host at all
# ---------------------------------------------------------------------------

# The permutation and the host staging buffer of the SparseMatrixCSC methods
# exist to reorder column major host values into row major device ones. A
# DeviceValuedSparseMatrix already carries its values in that order, on the
# device, so both are empty here and a refactorization is one device to device
# copy. Its structure is read once, at the analysis.
_cudss_factorize(A::JosephsonCircuits.DeviceValuedSparseMatrix; kwargs...) =
    firstfactorization!(_cudss_analyze(A; kwargs...))

# the analysis of a matrix whose values are on the device, without its
# numeric factorization: the structure is already a row pointer and a
# column index array, so the device matrix is built from copies of it made
# where it is, and nothing of the structure or the values crosses to the
# host
function _cudss_analyze(A::JosephsonCircuits.DeviceValuedSparseMatrix{Tv};
    kwargs...) where {Tv<:Union{AbstractFloat,Complex}}
    nzval = CUDA.similar(A.nzval)
    copyto!(nzval, A.nzval)
    Ti = csrindextype(size(A, 1), length(nzval))
    Agpu = CuSparseMatrixCSR{Tv,Ti}(CuVector{Ti}(rowpointer(A)),
        CuVector{Ti}(columnindices(A)), nzval, size(A))
    return _cudss_analyze(Agpu; kwargs...)
end

# the index type of a device matrix of `n` rows and `nz` stored entries:
# Int32 where its row pointer, whose last entry is `nz + 1`, fits, Int64
# beyond, which cuDSS takes as well
csrindextype(n::Integer, nz::Integer) =
    max(n, nz + 1) <= typemax(Int32) ? Int32 : Int64

# a matrix already on the device: the analysis and the first numeric
# factorization, which the methods above reach after converting theirs.
# The descriptors start bound to the owned buffers, which is what the
# analysis and every later refactorization use. The keywords of the
# factorization object are cuDSS configuration settings applied after the
# defaults (`configure!`); `ir_n_steps = 0` turns the refinement after a
# replaced pivot off.
_cudss_factorize(Agpu::CuSparseMatrixCSR, perm::Vector{Int} = Int[];
    kwargs...) = firstfactorization!(_cudss_analyze(Agpu, perm; kwargs...))
function _cudss_analyze(Agpu::CuSparseMatrixCSR{Tv},
    perm::Vector{Int} = Int[]; kwargs...) where {Tv}
    n = size(Agpu, 1)
    x = CUDA.zeros(Tv, n)
    b = CUDA.zeros(Tv, n)
    solver = CudssSolver(Agpu, "G", 'F')
    steps = configure!(solver; kwargs...)
    xdesc = CudssMatrix(x)
    bdesc = CudssMatrix(b)
    cudss("analysis", solver, xdesc, bdesc)
    return CUDSSSolve(solver, Agpu, x, b, xdesc, bdesc, perm,
        Vector{Tv}(undef, length(perm)), Vector{Tv}(undef, n), steps, 0, -1,
        false)
end
function firstfactorization!(F::CUDSSSolve)
    cudss("factorization", F.solver, F.xdesc, F.bdesc)
    F.npivots, F.irsteps = refinement!(F.solver, F.steps, F.irsteps)
    F.factored = true
    return F
end
_cudss_firstfactorization!(F::CUDSSSolve) = firstfactorization!(F)

# the device memory an analyzed factorization takes at the peak of its
# numeric factorization, by cuDSS's estimate (the second of its sixteen
# memory estimates, the device's peak), with the device copy of the matrix
# and the two vectors it holds
function _cudss_bytes(F::CUDSSSolve)
    estimates = zeros(Int64, 16)
    GC.@preserve estimates begin
        cudss_set(F.solver, "memory_estimates", estimates)
        cudss_get(F.solver, "memory_estimates")
    end
    return Int(estimates[2]) + sum(sizeof, (F.A.nzVal, F.A.rowPtr,
        F.A.colVal, F.x, F.b))
end

function _cudss_factorize!(F::CUDSSSolve,
    A::JosephsonCircuits.DeviceValuedSparseMatrix; kwargs...)
    copyto!(F.A.nzVal, A.nzval)
    return refactorize!(F)
end

function _cudss_factorize!(F::CUDSSSolve, A::SparseMatrixCSC; kwargs...)
    # the pattern is unchanged, so only the values move and only the numeric
    # phase is redone. they are reordered into the row major order of the
    # device matrix first: copying `nonzeros(A)` straight across would put
    # column major values into a row major array.
    nz = nonzeros(A)
    @inbounds for k in eachindex(F.perm)
        F.vals[k] = nz[F.perm[k]]
    end
    copyto!(F.A.nzVal, F.vals)
    return refactorize!(F)
end

# the refactorization phase reads whatever the descriptors point at, and the
# last solve left them bound to the caller's vectors, which may since have
# been freed. Rebind them to the owned buffers first.
function refactorize!(F::CUDSSSolve)
    checkinfo(F.solver, "last factorization and its solves")
    CUDSS.cudss_update(F.solver, F.A)
    CUDSS.cudss_update(F.xdesc, F.x)
    CUDSS.cudss_update(F.bdesc, F.b)
    # an analysis made to size a coupling has not been factorized yet
    F.factored || return firstfactorization!(F)
    cudss("refactorization", F.solver, F.xdesc, F.bdesc)
    F.npivots, F.irsteps = refinement!(F.solver, F.steps, F.irsteps)
    return F
end

# the pivots the last factorization replaced, as `refinement!` read them
# where it waited for the factorization to set the refinement of its
# solves, which it does unless `ir_n_steps = 0`; none where it did not
JosephsonCircuits.pivotsperturbed(F::CUDSSSolve) = max(F.npivots, 0)

# the caller's vectors bound directly when they qualify, and otherwise
# staged through the owned buffers
function myldiv!(x::AbstractVector, F::CUDSSSolve, b::AbstractVector)
    T, n = eltype(F.x), length(F.x)
    direct = bindable(x, T, n) && bindable(b, T, n)
    direct || stage!(F.b, b, F.host)
    CUDSS.cudss_update(F.xdesc, direct ? x : F.x)
    CUDSS.cudss_update(F.bdesc, direct ? b : F.b)
    cudss("solve", F.solver, F.xdesc, F.bdesc)
    direct || stage!(x, F.x, F.host)
    # a solution copied to the host has waited for its solve, which is read
    # then; one on the device is read by the operation that takes it
    # (`checksolves`) or at the next refactorization
    x isa CUDA.AnyCuArray || checkinfo(F.solver, "last factorization and its solves")
    return x
end
JosephsonCircuits.solveerrors(F::CUDSSSolve) =
    checkinfo(F.solver, "last factorization and its solves")

# the factors, which cuDSS allocated outside CUDA.jl's memory pool,
# destroyed at once, and the device copy of the matrix and the two vectors
# returned to the pool; `F` is not used again
function _cudss_release!(F::CUDSSSolve)
    finalize(F.solver.data)
    foreach(CUDA.unsafe_free!, (F.A.nzVal, F.A.rowPtr, F.A.colVal, F.x, F.b))
    return nothing
end

# copy `src` into `dest`, one of them an owned device buffer: directly
# between device arrays and from or to a host `Array`, and through the
# host buffer `host` for any other host vector, which a device array
# cannot copy from or to
function stage!(dest::AbstractVector, src::AbstractVector, host::Vector)
    other = dest isa CuArray ? src : dest
    (other isa Array || other isa CUDA.AnyCuArray) && return copyto!(dest, src)
    return copyto!(dest, copyto!(host, src))
end

# every column of a right hand side matrix in one solve: the dense
# descriptors of the caller's matrices are made for the call, since cuDSS
# takes any number of right hand sides against one analysis; a matrix that
# is not a device matrix of the factorization's type goes column by column
function myldiv!(X::AbstractMatrix, F::CUDSSSolve, B::AbstractMatrix)
    T, n = eltype(F.x), length(F.x)
    size(X) == size(B) && size(B, 1) == n || throw(DimensionMismatch("the right hand side and the solution must be n by nrhs."))
    if X isa CuMatrix{T} && B isa CuMatrix{T}
        cudss("solve", F.solver, CudssMatrix(X), CudssMatrix(B))
    else
        for j in axes(B, 2)
            myldiv!(view(X, :, j), F, view(B, :, j))
        end
    end
    return X
end
JosephsonCircuits.matrixsolve!(X, F::CUDSSSolve, B) = myldiv!(X, F, B)

# ---------------------------------------------------------------------------
# a frequency sweep as a uniform batch
# ---------------------------------------------------------------------------

# The linearized system matrices of a frequency sweep differ only in their
# stored values, so the batch shares one row pointer, one column index array
# and one symbolic analysis, and holds an `nnz` by `nbatch` matrix of values.
# The right hand sides are the same for every frequency but cuDSS wants one
# per system, so they are replicated into an `n` by `nrhs` by `nbatch` array;
# that costs a few tens of megabytes and saves a descriptor rebind per system.
# The batch is made analyzed; its first numeric phase is the factorization,
# which allocates the factors, and every later one a refactorization. One
# factorization solves the batch and its transpose, the operator of a solve
# being a setting of the solver (`"solve_mode"`), which a solve sets only
# when it changes.
mutable struct CUDSSSweep{T,INT,TS,TD}
    solver::TS
    rowptr::CuVector{INT}
    colind::CuVector{INT}
    nzval::CuMatrix{T}
    # the values as the vector cuDSS reads, made once: on a device a vector
    # of a matrix is an array of its own, which holds the matrix's memory
    # until it is freed
    nzvec::CuVector{T}
    X::CuArray{T,3}
    B::CuArray{T,3}
    xdesc::TD
    bdesc::TD
    factorized::Bool
    # the refinement steps of a solve after a factorization which replaced
    # a pivot and after one which did not, the setting the solver holds for
    # the current one, and the pivots the last factorization replaced (-1
    # if it was not read)
    steps::Int
    base::Int
    irsteps::Int
    npivots::Int
    # whether the solver's solves are of the transpose
    transposed::Bool
end

function _cudss_sweep(rowptr::CuVector{INT}, colind::CuVector{INT},
    nzval::CuMatrix{T}, X::CuArray{T,3}, B::CuArray{T,3};
    refinesteps::Integer = 0,
    kwargs...) where {T<:Union{AbstractFloat,Complex},INT}

    n = length(rowptr) - 1
    nrhs, nbatch = size(X, 2), size(X, 3)
    size(nzval, 2) == nbatch || throw(DimensionMismatch(
        "the value matrix and the solution array must agree on the batch size."))
    nzvec = vec(nzval)
    solver = CudssSolver(rowptr, colind, nzvec, "G", 'F')
    steps = configure!(solver; kwargs...)
    nbatch > 1 && cudss_set(solver, "ubatch_size", nbatch)
    xdesc, bdesc = bindbatch!(CudssMatrix(T, n, nrhs; nbatch = nbatch),
        CudssMatrix(T, n, nrhs; nbatch = nbatch), X, B)
    # the analysis reads the pattern alone, so the values need not be
    # assembled yet
    cudss("analysis", solver, xdesc, bdesc)
    return CUDSSSweep{T,INT,typeof(solver),typeof(xdesc)}(
        solver, rowptr, colind, nzval, nzvec, X, B, xdesc, bdesc, false,
        max(steps, refinesteps), refinesteps, 0, -1, false)
end

# cuDSS's sixteen memory estimates of the analyzed batch: the device's
# permanent and peak memory, then the host's
function sweepestimates(S::CUDSSSweep)
    estimates = zeros(Int64, 16)
    GC.@preserve estimates begin
        cudss_set(S.solver, "memory_estimates", estimates)
        cudss_get(S.solver, "memory_estimates")
    end
    return estimates
end
# the device memory the batch takes at the peak of its factorization, and
# the memory it keeps after it
_cudss_sweepbytes(S::CUDSSSweep) = Int(sweepestimates(S)[2])
_cudss_sweepheldbytes(S::CUDSSSweep) = Int(sweepestimates(S)[1])

# the factorization data of a finished sweep, which cuDSS allocated outside
# CUDA.jl's memory pool, destroyed at once, and its vector of the values let
# go; `S` is not used again
function _cudss_release!(S::CUDSSSweep)
    finalize(S.solver.data)
    CUDA.unsafe_free!(S.nzvec)
    return nothing
end

# the pivots the batch's last factorization replaced, below
# `pivot_epsilon`: one count for the batch as a whole, read on the host
# when the factorization finished
_cudss_sweeppivots(S::CUDSSSweep) = S.npivots

# the two phases apart: the factorization against the values `S.nzval`
# holds, reusing the one analysis, the descriptors bound to the owned
# buffers, and the refinement of the solves set from the pivots it
# replaced, which waits for it when there is a refinement to set or
# `count` asks for the pivots (`_cudss_sweeppivots`); and a solve of the
# caller's `X` and `B`, `(n, nrhs, nbatch)` device arrays of the batch's
# shape, bound for the call, of the batch's systems or, `transposed`, of
# their transposes (not their adjoints), with no synchronization. With
# `check` a refactorization first reads the device-side error information
# of the factorization and solves before it (`checkinfo`), which waits for
# them. Without it nothing is read: every numeric phase is a factorization,
# which CUDSS.jl, unlike a refactorization, does not precede by setting
# the information to zero, so that what any phase of the run left is still
# there when the caller reads it once the run has finished
# (`_cudss_sweepcheck`); the two phases reuse the analysis alike.
function _cudss_sweeprefactorize!(S::CUDSSSweep; count::Bool = false, check::Bool = true)
    check && S.factorized && checkinfo(S.solver, "batch's last factorization and its solves")
    CUDSS.cudss_update(S.solver, S.rowptr, S.colind, S.nzvec)
    bindbatch!(S.xdesc, S.bdesc, S.X, S.B)
    cudss(check && S.factorized ? "refactorization" : "factorization", S.solver,
        S.xdesc, S.bdesc)
    S.factorized = true
    S.npivots, S.irsteps = refinement!(S.solver, S.steps, S.irsteps;
        base = S.base,
        count = count)
    return S
end
# the next numeric phase of a kept batch its factorization, as the first of
# a fresh one is, from the analysis it holds
function _cudss_sweeprestart!(S::CUDSSSweep)
    S.factorized = false
    return S
end
function _cudss_sweepapply!(S::CUDSSSweep, X::CuArray{T,3}, B::CuArray{T,3};
    transposed::Bool = false) where {T}
    size(X) == size(S.X) && size(B) == size(S.B) || throw(DimensionMismatch("the batch solve takes arrays of the batch's shape."))
    if transposed != S.transposed
        cudss_set(S.solver, "solve_mode", transposed ? 'T' : 'N')
        S.transposed = transposed
    end
    bindbatch!(S.xdesc, S.bdesc, X, B)
    cudss("solve", S.solver, S.xdesc, S.bdesc)
    return X
end
# the device-side error information of the batch's last factorization and
# the solves since (`checkinfo`)
_cudss_sweepcheck(S::CUDSSSweep) =
    checkinfo(S.solver, "batch's factorization and solves")

using JosephsonCircuits.PrecompileTools: @compile_workload

# a one tone pump solve on the device and its linearized sweep, on the
# structured factors the sweep takes by default (`linearizedfactorization`).
# The CUDA extension compiles the default paths too, but a session rejects
# at load part of what that extension and CUDA.jl store (the device
# compiler's own host code, the pump's preconditioner), and the methods of
# this extension invalidate more; this extension loads last, and the code
# its workload compiles is kept.
# The sweep factorized by cuDSS (`factorization = CUDSSFactorization()`) is
# not the default and compiles at its first call.
function deviceworkload()
    JC = JosephsonCircuits
    jpa = JC.Circuit([("P1", "1", "0", JC.Port(1; Z0 = 50.0)), ("C1", "1", "2", JC.Capacitor(100e-15)),
        ("Lj1", "2", "0", JC.JosephsonJunction(1000e-12)), ("C2", "2", "0", JC.Capacitor(1000e-15))])
    JC.hbsolve(2pi .* collect(range(4.5e9, 5.0e9; length = 11)), (2pi*4.75001e9,),
        [(mode = (1,), port = 1, current = 0.00565e-6)], (8,), (8,), jpa; backend = CUDABackend())
    CUDA.synchronize()
    return nothing
end

# the workload runs when the extension precompiles with a functional
# device, as the CUDA extension's does; `WORKLOADRAN` says whether it ran
const WORKLOADRAN = JosephsonCircuits.precompiledevice(CUDA.functional, "CUDSS") do
    @compile_workload deviceworkload()
    return true
end !== nothing

end # module
