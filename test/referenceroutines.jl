# Reference routines the tests compare the package with, and a summary of
# the structured factors they read, which nothing in the package calls.
# Files include this defensively (`isdefined(Main, ...) || include(...)`)
# so each test file still runs standalone.
using JosephsonCircuits, LinearAlgebra, SparseArrays

# The signed Fourier indices of the sums of the retained modes
# `truncfrequencies.modes[i] + truncfrequencies.modes[j]`, aliased back onto
# the sampled grid of `frequencies` (the retained modes' own grid when it is
# not given): the entries of the frequency domain matrix the coupling of
# the modes to their complex conjugates reads, negative where it reads the
# conjugate, zero where the sum is absent.
hbconjmatind(truncfrequencies::JosephsonCircuits.Frequencies) =
    sumindices(JosephsonCircuits.fullmodeaxes(truncfrequencies),
        truncfrequencies.Nt, truncfrequencies.modes)
hbconjmatind(frequencies::JosephsonCircuits.Frequencies,
    truncfrequencies::JosephsonCircuits.Frequencies) =
    sumindices(JosephsonCircuits.modeindexdict(frequencies), frequencies.Nt,
        truncfrequencies.modes)
sumindices(grid, Nt, truncmodes) =
    [JosephsonCircuits.storedmodeindex(grid, truncmodes[i] .+ truncmodes[j], Nt, true)
        for i in eachindex(truncmodes), j in eachindex(truncmodes)]

# The real form of `x -> A*x` under the row layout `rl` of its output and
# the column layout `cl` of its input, built from coordinates, one real
# block per stored entry: `[re -im; im re]`, its rows and columns cut to
# the one of a self conjugate mode.
function sparse_complex_to_real(A::SparseMatrixCSC{Complex{T},Ti}, rl, cl) where {T,Ti}
    I, J, V = Ti[], Ti[], T[]
    for j in axes(A, 2), idx in nzrange(A, j)
        i, a = rowvals(A)[idx], nonzeros(A)[idx]
        r0, wr = rl.ptr[i], rl.ptr[i+1] - rl.ptr[i]
        c0, wc = cl.ptr[j], cl.ptr[j+1] - cl.ptr[j]
        push!(I, r0); push!(J, c0); push!(V, real(a))
        wr == 2 && (push!(I, r0+1); push!(J, c0); push!(V, imag(a)))
        if wc == 2
            push!(I, r0); push!(J, c0+1); push!(V, -imag(a))
            wr == 2 && (push!(I, r0+1); push!(J, c0+1); push!(V, real(a)))
        end
    end
    return sparse(I, J, V, rl.rdim, cl.rdim)
end

# the counts of the structured factors `F` the tests read: the Schur
# updates by the kinds of block they multiply (mode diagonal by mode
# diagonal, mixed and dense by dense), the promoted and the dense input
# blocks, and the bytes of the factors' values
function structurestatistics(F)
    p = F.symbolic
    dd = mixed = dense = 0
    for st in p.steps
        ld = count(i -> p.lower[i].diagonal, st.lower)
        ud = count(i -> p.upper[i].diagonal, st.upper)
        ln = length(st.lower) - ld
        un = length(st.upper) - ud
        dd += ld*ud
        mixed += ld*un + ln*ud
        dense += ln*un
    end
    return (; dd, mixed, denseupdates = dense, promoted = p.promoted,
        inputdense = p.inputdense,
        factorbytes = sum(sizeof, F.blocks; init = 0) + sizeof(F.scalars))
end

# The solution of `A x = B` by the dense LU factorization in double
# precision: a solver's reference. The `\` of a sparse matrix compiles
# every structure it may find in it, for every element type anew.
function referencesolve(A::AbstractMatrix, B::AbstractVecOrMat)
    T = eltype(A) <: Real && eltype(B) <: Real ? Float64 : ComplexF64
    return lu(Matrix{T}(A)) \ Array{T}(B)
end
