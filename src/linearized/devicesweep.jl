# The linearized sweep on a backend: the system matrices of a batch of
# frequencies assembled and solved together, the forward and adjoint
# solutions gathered at the ports, and the outputs reduced in place.

"""
    FrequencySweepPlan

Everything needed to assemble the linearized system matrix of
[`hblinsolve`](@ref) at many signal frequencies at once, on a backend.

The per-frequency assembly of [`assemblesystemmatrix!`](@ref) is

    A = AoLjnm + invLnm + im*Gnm*w - Cnm*w^2 + Amna0

with the frequency of each stored entry taken from its column's mode, and
with the stored value of every term conjugated where that mode frequency is
negative (see [`modevalue`](@ref)). Each stored entry is therefore an
independent quadratic in its own mode frequency, and the whole assembly
collapses to four constant coefficient vectors and one kernel:

    A[q] = cst[q] + sel(kinvL[q]) + im*wm*sel(kG[q]) - wm^2*sel(kC[q])

where `wm = ws + wpumpmodes[mode of q]` and `sel` conjugates when `wm < 0`.
The terms which share a frequency power and a conjugation rule are summed
into one coefficient at build time: `Amna0`, the coupled inductances, is
conjugated at a negative mode frequency as `invLnm` is, and goes with it,
while `AoLjnm`, the pump's junction term, is evaluated at the signed modes
and is not conjugated. Conjugation distributes over a sum, so this is
exact.

Because the coefficients do not depend on the signal frequency, one kernel
fills the stored values of a whole batch of frequencies, which is what a
uniform batch wants:
the batch shares one sparsity pattern and one symbolic analysis, and only
the values differ. The matrices hold the components whose values depend on
the frequency open, so the coefficients leave them out; their stamps are
added to the batch by [`applyfrequencydependent!`](@ref).

# Fields
- `colof`: the matrix column of each stored entry, from which its mode
    follows, so the kernel needs no search.
- `cst`, `kinvL`, `kG`, `kC`: the four coefficient vectors, in the stored
    order of the matrix.
- `wpump`: the pump mode frequency offsets of the signal modes.
- `assemble!`, `backend`: the compiled assembly kernel and the backend it
    was compiled for.
- `nmodes`, `nnz`: the mode count the kernel takes a column's mode from,
    and the number of stored entries, which sizes the value matrix.
"""
struct FrequencySweepPlan{VI,VC,VR,K,B}
    colof::VI
    cst::VC
    kinvL::VC
    kG::VC
    kC::VC
    wpump::VR
    assemble!::K
    backend::B
    nmodes::Int
    nnz::Int
end

# one work item per (stored entry, frequency) pair of the batch
@kernel function sweepassemblykernel!(nzval, @Const(colof), @Const(cst),
        @Const(kinvL), @Const(kG), @Const(kC), @Const(wpump), @Const(ws),
        Nmodes, nnzA)
    gid = @index(Global)
    @inbounds begin
        q = gid
        e = (q - 1) % nnzA + 1
        b = (q - 1) ÷ nnzA + 1
        # the mode of the entry's column
        m = (Int(colof[e]) - 1) % Nmodes + 1
        wm = ws[b] + wpump[m]
        neg = wm < 0
        vL = neg ? conj(kinvL[e]) : kinvL[e]
        vG = neg ? conj(kG[e]) : kG[e]
        vC = neg ? conj(kC[e]) : kC[e]
        nzval[q] = cst[e] + vL + (im*wm)*vG - (wm*wm)*vC
    end
end

"""
    planfrequencysweep(lsys::HBLinearizedSystem, backend)

Build a [`FrequencySweepPlan`](@ref) for `lsys` on `backend`, together with the
compressed sparse row structure a device direct solver factorizes, as
`(plan, rowptr, colind, colindhost)`. The column index array comes back on
the host as well, which is where the grouping of
[`planequilibration`](@ref) is built.

The structure is that of the transpose of the system matrix: compressed
sparse row of the transpose is compressed sparse column of the matrix,
which is how the host holds it, so the plan's coefficients are in the
matrix's own stored order against its own structure. A solve of the batch
is one of the transposed system, whose solutions are the adjoint ones the
noise, quantum efficiency and sensitivity calculations need, and a solve
of its transpose (the factorization's transposed solve) is one of the system itself, so
one factorization serves both directions, as it does on the host with
[`trysolvetranspose!`](@ref).
"""
function planfrequencysweep(lsys::HBLinearizedSystem, backend)
    A = lsys.Asparse
    nz = nnz(A)
    # the backend's arrays are the sweep's own, never the system's (see
    # `backendcopy`)
    colptr = backendcopy(backend, SparseArrays.getcolptr(A))
    colof = KernelAbstractions.allocate(backend, Int, nz)
    size(A, 2) > 0 && storedcolumnskernel!(backend, 64)(colof, colptr;
        ndrange = size(A, 2))
    # the four coefficients, in the stored order of A
    cst = backendcopy(backend, lsys.AoLjnmnzval)
    kinvL, kG, kC = (KernelAbstractions.allocate(backend, Complex{Float64}, nz)
        for _ in 1:3)
    scattercoefficients!(kinvL, kG, kC, lsys, backend)
    wpump = tobackend(backend, Vector{Float64}(lsys.wpumpmodes))
    assemble! = sweepassemblykernel!(backend, 64)
    plan = FrequencySweepPlan{typeof(colof),typeof(cst),typeof(wpump),
        typeof(assemble!),typeof(backend)}(
        colof, cst, kinvL, kG, kC, wpump, assemble!, backend,
        Int(lsys.Nmodes), nz)
    return plan, colptr, backendcopy(backend, rowvals(A)), rowvals(A)
end

# one work item per column: the column of each of its stored entries
@kernel function storedcolumnskernel!(colof, @Const(colptr))
    j = @index(Global)
    @inbounds for q in colptr[j]:colptr[j+1]-1
        colof[q] = j
    end
end

# one work item per stored entry of a matrix: its value added into the
# slot of `v` its index map names, which no other entry of the matrix
# names
@inline function scattercoefficientitem!(v, nz, indexmap, j)
    @inbounds v[indexmap[j]] += nz[j]
    return nothing
end
@kernel function scattercoefficientkernel!(v, @Const(nz), @Const(indexmap))
    scattercoefficientitem!(v, nz, indexmap, @index(Global))
end

# The linear coefficients of the sweep's assembly (see
# `FrequencySweepPlan`), written into `kinvL`, `kG` and `kC` on `backend`:
# the stored values of the inverse inductances and the augmentation, the
# conductances and the capacitances, which are few next to the system's,
# scattered there into the stored order of the system matrix.
function scattercoefficients!(kinvL, kG, kC, lsys::HBLinearizedSystem,
    backend)
    for (v, terms) in ((kinvL, ((lsys.invLnm, lsys.invLnmindexmap),
            (lsys.Amna0, lsys.Amna0indexmap))),
            (kG, ((lsys.Gnm, lsys.Gnmindexmap),)),
            (kC, ((lsys.Cnm, lsys.Cnmindexmap),)))
        fill!(v, zero(eltype(v)))
        for (As, indexmap) in terms
            nz = nonzeros(As)
            length(indexmap) == length(nz) || throw(DimensionMismatch(
                lazy"the index map has length $(length(indexmap)) but the matrix has $(length(nz)) stored entries."))
            isempty(nz) && continue
            # one kernel a matrix: the slots of two may coincide. On a
            # device the values and the map are copies, given back once the
            # kernel has run, so the sweep holds no more than its plan; the
            # host adopts the system's own (`tobackend`)
            values = tobackend(backend, convert(Vector{Complex{Float64}}, nz))
            slots = tobackend(backend, indexmap)
            foreachitem!(scattercoefficientitem!, scattercoefficientkernel!,
                backend, length(nz), v, values, slots)
            KernelAbstractions.synchronize(backend)
            backend isa CPU || foreach(releasearray!, (values, slots))
        end
    end
    KernelAbstractions.synchronize(backend)
    return nothing
end

# the column of each stored entry of a compressed sparse column matrix
function storedcolumns(A::SparseMatrixCSC)
    colof = Vector{Int}(undef, nnz(A))
    @inbounds for j in 1:size(A, 2)
        for q in nzrange(A, j)
            colof[q] = j
        end
    end
    return colof
end

# the coefficients and pump mode offsets of `lsys`, a system of the
# structure `plan` was built for, written into `plan`
function refreshfrequencysweep!(plan::FrequencySweepPlan,
    lsys::HBLinearizedSystem)
    copyto!(plan.cst, lsys.AoLjnmnzval)
    scattercoefficients!(plan.kinvL, plan.kG, plan.kC, lsys, plan.backend)
    copyto!(plan.wpump, lsys.wpumpmodes)
    return plan
end

"""
    assemblesweep!(nzval::AbstractMatrix, plan::FrequencySweepPlan,
        ws::AbstractVector)

Assemble the stored values of the linearized system matrix at each signal
frequency of `ws` into the corresponding column of `nzval`, which must have
one row per stored entry and one column per frequency.

Every stored value is written, so `nzval` need not be zeroed first.
"""
function assemblesweep!(nzval::AbstractMatrix, plan::FrequencySweepPlan,
    ws::AbstractVector)

    size(nzval, 1) == plan.nnz || throw(DimensionMismatch(
        lazy"`nzval` has $(size(nzval,1)) rows but the plan assembles $(plan.nnz) stored entries."))
    size(nzval, 2) == length(ws) || throw(DimensionMismatch(
        lazy"`nzval` has $(size(nzval,2)) columns but there are $(length(ws)) frequencies."))
    plan.assemble!(nzval, plan.colof, plan.cst, plan.kinvL, plan.kG, plan.kC,
        plan.wpump, ws, plan.nmodes, plan.nnz; ndrange = length(nzval))
    KernelAbstractions.synchronize(plan.backend)
    return nzval
end

# ---------------------------------------------------------------------------
# the frequency dependent components on a backend
# ---------------------------------------------------------------------------

# Add the frequency dependent stamps of one stored entry, for one frequency
# of the batch, into that frequency's system matrix: each stamp is the
# value of its function at its mode frequency, read from the batch's
# table, or the inverse of that value, with its sign, conjugated at a
# negative mode frequency and multiplied by its frequency factor, `-w^2`
# for a capacitance and `im*w` for a conductance, as
# `addfrequencydependent!` adds them on the host. The stamps are grouped by
# destination, as the scattering stamps are, so each address is written by
# one work item and the sum needs no atomic.
@kernel function frequencydependentkernel!(nzval, @Const(dest),
        @Const(order), @Const(segptr), @Const(mode), @Const(tablerow),
        @Const(kind), @Const(sign), @Const(table), @Const(wpump), @Const(ws),
        ndest, nzA)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        k = q % ndest + 1
        f = q ÷ ndest + 1
        acc = zero(eltype(table))
        for s in Int(segptr[k]):(Int(segptr[k+1]) - 1)
            p = Int(order[s])
            wm = ws[f] + wpump[Int(mode[p])]
            c = kind[p]
            v = modevalue(termvalue(c, sign[p], table[Int(tablerow[p]), f]),
                wm)
            acc += c == TERM_CAPACITANCE ? -(wm*wm)*v :
                c == TERM_CONDUCTANCE ? (im*wm)*v : v
        end
        nzval[Int(dest[k]) + (f-1)*nzA] += acc
    end
end

"""
    DeviceFrequencyDependentStamps

The stamps of the frequency dependent components of a linearized system
(see [`FrequencyDependentStamps`](@ref)) on a backend, for a batch of
signal frequencies.

[`assemblesweep!`](@ref) covers the terms which are a constant quadratic in
the signal frequency, and the matrices it reads hold these components
open. Their values are those of their functions at the mode frequencies,
arbitrary Julia callables, so the functions are evaluated on the host, each
distinct one once a mode frequency, into the batch's `table`, a column per
frequency and a row per function and mode, which is sent; a kernel then
forms each stamp from its row of the table and adds it
([`applyfrequencydependent!`](@ref)).
"""
struct DeviceFrequencyDependentStamps{VI,VK,M,B}
    providers::Vector{Any}
    # the stamps grouped by destination; see `groupdestinations`
    dest::VI
    order::VI
    segptr::VI
    # of each stamp: its mode, the row of its function's value at that mode
    # in a column of the table, its kind and its sign
    mode::VI
    tablerow::VI
    kind::VK
    sign::VK
    table::M                # nproviders*Nmodes by nbatch, on the backend
    host::Matrix{Complex{Float64}}
    # one frequency's values, a row per function and a column per mode, and
    # its mode frequencies
    values::Matrix{Complex{Float64}}
    wmodes::Vector{Float64}
    backend::B
    nzA::Int
end

"""
    plandevicefrequencydependent(fd, dest, nzA, nbatch, backend, Nmodes)

Build a [`DeviceFrequencyDependentStamps`](@ref) from the stamps `fd` of a
linearized system, with their destinations `dest` in the stored order of
the system matrix, which the batch uses, or `nothing` when `fd` is
`nothing`.
"""
function plandevicefrequencydependent(fd, dest::AbstractVector{<:Integer},
    nzA::Integer, nbatch::Integer, backend, Nmodes::Integer)
    isnothing(fd) && return nothing
    np = length(fd.providers)
    Ti = nzA*nbatch < typemax(Int32) ? Int32 : Int
    order, groups, segptr = groupdestinations(dest)
    # copies, which the backend adopts on the host
    d = x -> tobackend(backend, Vector{Ti}(x))
    return DeviceFrequencyDependentStamps(fd.providers, d(groups), d(order),
        d(segptr), d(fd.mode), d(fd.provider .+ np .* (fd.mode .- 1)),
        tobackend(backend, copy(fd.kind)), tobackend(backend, copy(fd.sign)),
        KernelAbstractions.allocate(backend, Complex{Float64}, np*Nmodes,
            nbatch),
        Matrix{Complex{Float64}}(undef, np*Nmodes, nbatch),
        Matrix{Complex{Float64}}(undef, np, Nmodes), zeros(Float64, Nmodes),
        backend, Int(nzA))
end

# the arrays frequency dependent stamps hold on the backend; the functions
# and host buffers stay on the host
foreacharray(f, st::DeviceFrequencyDependentStamps) =
    foreacharray(f, (st.dest, st.order, st.segptr, st.mode,
        st.tablerow, st.kind, st.sign, st.table))

"""
    stagefrequencydependent!(st::DeviceFrequencyDependentStamps, w, lo, k,
        wpumpmodes)

Evaluate the functions of the frequency dependent components on the host
at the mode frequencies of the batch of `k` signal frequencies of `w`
beginning at `lo`, each distinct function once a mode frequency, and send
the table to the backend. A short final batch repeats its last frequency,
as its assembly does.
"""
function stagefrequencydependent!(st::DeviceFrequencyDependentStamps, w,
    lo::Integer, k::Integer, wpumpmodes)
    n = length(st.values)
    @inbounds for j in 1:size(st.host, 2)
        if j <= k
            for m in eachindex(st.wmodes)
                st.wmodes[m] = w[lo + j - 1] + wpumpmodes[m]
            end
            providervalues!(st.values, st.providers, st.wmodes)
            copyto!(st.host, (j - 1)*n + 1, st.values, 1, n)
        else
            copyto!(st.host, (j - 1)*n + 1, st.host, (k - 1)*n + 1, n)
        end
    end
    copyto!(st.table, st.host)
    return st
end

"""
    applyfrequencydependent!(nzval::AbstractMatrix,
        st::DeviceFrequencyDependentStamps, wpump, ws)

Add the stamps of the frequency dependent components into the stored
values `nzval` of a batch of system matrices at the signal frequencies
`ws`, from the table [`stagefrequencydependent!`](@ref) staged for the
batch; `wpump` holds the pump mode offsets of the signal modes.
"""
function applyfrequencydependent!(nzval::AbstractMatrix,
    st::DeviceFrequencyDependentStamps, wpump, ws)
    ndest = length(st.dest)
    frequencydependentkernel!(st.backend, 64)(nzval, st.dest, st.order,
        st.segptr, st.mode, st.tablerow, st.kind, st.sign, st.table, wpump,
        ws, ndest, st.nzA; ndrange = ndest*size(st.table, 2))
    KernelAbstractions.synchronize(st.backend)
    return nzval
end

"""
    SweepEquilibration

The row and column scaling of the system matrices of a batch.

The sweep's factorizations, the structured factors and cuDSS's, choose
their pivots within the blocks their ordering fixes, by the size of the
candidates, and replace a pivot below an absolute threshold
([`SWEEPPIVOTEPS`](@ref StructuredLU.SWEEPPIVOTEPS), the CUDSS extension's
`configure!`), so the units the equations and the unknowns
are written in decide which candidates it can tell apart and which it
perturbs. The linearized system is assembled in physical units: a node's
row holds admittances, while the constitutive row of a coupled inductor
branch holds the incidence of its node fluxes and, on its diagonal, the
inductance itself, many orders smaller. So each system of a batch is
scaled here: every row is divided by its largest entry, then every column
of the result by its largest, which makes the pivot candidates of every
row and column comparable. For the scaled matrix `R⁻¹ M C⁻¹` of `M`, with
the row scales `R` and the column scales `C`, the right-hand side of each
system is divided by its row scales and its solution by its column scales
on the way out; the transpose of the scaled matrix is `C⁻¹ Mᵀ R⁻¹`, so a
transposed solve divides its right-hand side by the column scales and its
solution by the row scales. cuDSS's matching, which permutes and scales
the matrix ahead of the factorization, is not supported for a uniform
batch.

# Fields
- `rowptr`: the row pointer of the structure the solver is handed, whose
    rows are contiguous in the stored values.
- `order`, `segptr`: the stored entries of that structure grouped by its
    column, so one work item owns a column and no two write the same scale.
- `rowscale`, `scale`: the scale of each row and of each column of each
    system of the batch.
"""
struct SweepEquilibration{VR,VI,VS}
    rowptr::VR
    order::VI
    segptr::VI
    rowscale::VS
    scale::VS
end

# one work item per (row, system): the largest entry of the row, then the
# row divided by it
@kernel function rowequilibratekernel!(nzval, rowscale, @Const(rowptr), n)
    gid = @index(Global)
    @inbounds begin
        i = (gid - 1) % n + 1
        k = (gid - 1) ÷ n + 1
        lo = Int(rowptr[i]); hi = Int(rowptr[i+1]) - 1
        m = zero(real(eltype(nzval)))
        for q in lo:hi
            m = max(m, abs(nzval[q, k]))
        end
        s = m > 0 ? m : one(m)
        rowscale[i, k] = s
        for q in lo:hi
            nzval[q, k] /= s
        end
    end
end

# one work item per right-hand side entry of each system of `B`: the
# unscaled right-hand side divided by the scale of its row of the system
# `offset` further on in the batch
@kernel function scalerighthandsidekernel!(B, @Const(B0), @Const(scale),
        n, nrhs, offset)
    gid = @index(Global)
    @inbounds begin
        i = (gid - 1) % n + 1
        r = ((gid - 1) ÷ n) % nrhs + 1
        k = (gid - 1) ÷ (n*nrhs) + 1
        B[i, r, k] = B0[i, r]/scale[i, k + offset]
    end
end

# one work item per (column, system): the largest entry of the column, then
# the column divided by it
@kernel function columnequilibratekernel!(nzval, scale, @Const(order),
        @Const(segptr), n)
    gid = @index(Global)
    @inbounds begin
        j = (gid - 1) % n + 1
        k = (gid - 1) ÷ n + 1
        lo = Int(segptr[j]); hi = Int(segptr[j+1]) - 1
        m = zero(real(eltype(nzval)))
        for q in lo:hi
            m = max(m, abs(nzval[Int(order[q]), k]))
        end
        s = m > 0 ? m : one(m)
        scale[j, k] = s
        for q in lo:hi
            nzval[Int(order[q]), k] /= s
        end
    end
end

# one work item per solution entry, undoing the change of variable
@kernel function unscalesolutionkernel!(X, @Const(scale), n, nrhs)
    gid = @index(Global)
    @inbounds begin
        i = (gid - 1) % n + 1
        r = ((gid - 1) ÷ n) % nrhs + 1
        k = (gid - 1) ÷ (n*nrhs) + 1
        X[i, r, k] /= scale[i, k]
    end
end

# the stored entries of each column of the structure handed to the solver,
# grouped by column: a counting sort of the column index array
function groupstoredcolumns(colind::AbstractVector{<:Integer}, n::Integer)
    segptr = zeros(Int32, n + 1)
    @inbounds for c in colind
        segptr[c + 1] += 1
    end
    segptr[1] = 1
    @inbounds for j in 1:n
        segptr[j+1] += segptr[j]
    end
    next = copy(segptr)
    order = Vector{Int32}(undef, length(colind))
    @inbounds for k in eachindex(colind)
        c = colind[k]
        order[next[c]] = k
        next[c] += 1
    end
    return order, segptr
end

"""
    planequilibration(rowptr, colind::AbstractVector{<:Integer}, n, nb,
        backend)

The [`SweepEquilibration`](@ref) of a batch of `nb` systems of order `n`
handed to the solver as the structure `rowptr` (on the backend) and
`colind` (on the host).
"""
function planequilibration(rowptr, colind::AbstractVector{<:Integer},
    n::Integer, nb::Integer, backend)
    order, segptr = groupstoredcolumns(colind, n)
    return SweepEquilibration(rowptr, tobackend(backend, order),
        tobackend(backend, segptr),
        KernelAbstractions.allocate(backend, Float64, Int(n), Int(nb)),
        KernelAbstractions.allocate(backend, Float64, Int(n), Int(nb)))
end

"""
    equilibrate!(nzval::AbstractMatrix, eq::SweepEquilibration, backend)

Divide each row of each system of the batch by its largest entry, then
each column of the result by its largest, recording the scales in `eq`.
"""
function equilibrate!(nzval::AbstractMatrix, eq::SweepEquilibration, backend)
    n, nb = size(eq.scale)
    rowequilibratekernel!(backend, 64)(nzval, eq.rowscale, eq.rowptr, n;
        ndrange = n*nb)
    columnequilibratekernel!(backend, 64)(nzval, eq.scale, eq.order,
        eq.segptr, n; ndrange = n*nb)
    KernelAbstractions.synchronize(backend)
    return nzval
end

"""
    scalerighthandside!(B, B0, eq::SweepEquilibration, backend;
        transposed::Bool = false, first::Integer = 1)

Write into `B` the right-hand side `B0` of every system of the batch
scaled as [`equilibrate!`](@ref) scaled its matrix: divided by its row
scales, or `transposed`, for a solve of the transposed system, by its
column scales. `B` holds the systems from `first` on, as many as it has,
so that one system's is written alone into an array of one.
"""
function scalerighthandside!(B, B0, eq::SweepEquilibration, backend;
    transposed::Bool = false, first::Integer = 1)
    n = size(eq.scale, 1)
    nrhs = size(B0, 2)
    scalerighthandsidekernel!(backend, 64)(B, B0,
        transposed ? eq.scale : eq.rowscale, n, nrhs, Int(first) - 1;
        ndrange = n*nrhs*size(B, 3))
    KernelAbstractions.synchronize(backend)
    return B
end

"""
    unscalesolution!(X::AbstractArray{<:Any,3}, eq::SweepEquilibration,
        backend; transposed::Bool = false)

Undo on the solutions of a batch the change of variable
[`equilibrate!`](@ref) made: divide them by the column scales, or
`transposed`, the solutions of the transposed system, by the row scales.
"""
function unscalesolution!(X::AbstractArray{<:Any,3}, eq::SweepEquilibration,
    backend; transposed::Bool = false)
    n, nrhs, nb = size(X)
    unscalesolutionkernel!(backend, 64)(X, transposed ? eq.rowscale : eq.scale,
        n, nrhs; ndrange = n*nrhs*nb)
    KernelAbstractions.synchronize(backend)
    return X
end

# the magnitude of a complex number as LAPACK's refinement measures it,
# |re| + |im|, within a factor of the square root of two of its modulus
# and without the square root
magnitude1(z) = abs(real(z)) + abs(imag(z))

# `x` multiplied by `s`, or unchanged for `nothing`, which compiles to no
# operation at all
scaledby(x, ::Nothing) = x
scaledby(x, s) = s*x

# the larger of two floats which are nonnegative or not a number, compared
# as their bit patterns, which order them as their values with a not a
# number above every other: integer operations, where a device's double
# precision comparisons take the units its arithmetic is limited by
@inline bitmax(x::T, y::T) where {T<:AbstractFloat} =
    reinterpret(T, max(reinterpret(Unsigned, x), reinterpret(Unsigned, y)))

# the residual `b - M x` of one row of the solutions of the right-hand sides
# `r0 + 1:last`, `C` of them, its scale `|M| |x| + |b|`, the magnitude of
# `b` and the largest magnitude of the entries of `x` the row reads through
# a nonzero entry, in `magnitude1`, with `x` and `b` multiplied by `s`
# (`nothing`: by one), and the sum of the magnitudes of the row's entries,
# `‖M_i‖₁`; the entries past `last` are zero. The row's entries are
# `lo:hi` of `nzval`, read through `entry`, and multiply the solution's
# rows `unknown`.
@inline function rowresidual(nzval, X, B, i, k, lo, hi, entry, unknown, r0,
        last, s, ::Val{C}) where {C}
    @inbounds begin
        res = ntuple(c -> r0 + c <= last ? scaledby(B[i, r0 + c, k], s) :
            zero(eltype(B)), Val(C))
        bmag = map(magnitude1, res)
        scale = bmag
        xread = map(zero, bmag)
        rownorm = zero(real(eltype(nzval)))
        for q in lo:hi
            e = entry[q]
            a = nzval[e, k]
            m = magnitude1(a)
            rownorm += m
            j = unknown[e]
            x = ntuple(c -> r0 + c <= last ? scaledby(X[j, r0 + c, k], s) :
                zero(eltype(X)), Val(C))
            res = map((y, xc) -> y - a*xc, res, x)
            scale = map((y, xc) -> y + m*magnitude1(xc), scale, x)
            # an entry stored as zero, as a node diagonal which cancels
            # exactly at its resonance, reads nothing; the maximum taken on
            # the bit patterns (`bitmax`)
            nz = !iszero(reinterpret(Unsigned, m))
            xread = map((y, xc) -> nz ? bitmax(y, magnitude1(xc)) : y, xread,
                x)
        end
    end
    return res, scale, bmag, xread, rownorm
end

# the backward error of one row and right-hand side from its residual `y`,
# its componentwise scale `z = (|M| |x| + |b|)_i`, the scale of the
# entries it reads `w = ‖M_i‖₁ max_{j: M_ij ≠ 0} |x_j| + |b_i|` and its
# scale by row `v = ‖M_i‖₁ ‖x‖∞ + |b_i|`: the componentwise error `|y|/z`,
# and on a row whose entries of the solution, right-hand side and
# residual are within `level` of its scale by row, a row which reads only
# the rounding of a solution whose exact entries there are zero, the error
# by row `|y|/v`, and on the others, where `level` is above zero, `z` no
# less than the rounding of the row's coefficients (`floorscale`); zero
# where the residual and both scales are zero, and
# infinite where it is not a number. A scale by row which is not finite,
# from a solution entry whose `magnitude1` passes the largest float,
# leaves the row its componentwise error; the test is on the bit pattern,
# where a not a number lies above infinity. The entries themselves are
# compared, not their products with the row's coefficients (`z`): a row
# which reads entries above the rounding through small coefficients, as a
# branch current's row reads it through the inductance in henries, holds
# what no other row may hold of those entries and keeps the componentwise
# error
@inline function rowomega(y, z, w, v, level)
    r = magnitude1(y)
    iszero(z) && iszero(r) && return zero(z)
    finite = reinterpret(Unsigned, v) < reinterpret(Unsigned, oftype(v, Inf))
    floored = finite && !iszero(level)
    q = finite && w <= level*v && r <= level*v ? r/v :
        r/(floored ? floorscale(z, w) : z)
    return isnan(q) ? oftype(q, Inf) : q
end

# the right-hand sides `rowbackwarderror` takes at a time
const BACKWARDERRORCHUNK = 4

# the backward error indicator of one row of the solutions of the
# right-hand sides `cols`, the largest over them (`rowomega`), with
# `xnorm[r + nrhs*(k - 1)]` the largest magnitude of right-hand side `r`'s
# solution of system `k` and `level` the rounding a row is judged by row
# within. The right-hand sides are taken `C` at a time, held in
# registers, so that each entry of the row and its indices are read once
# for `C` of them; a lane of `lanes` which share the row takes the groups
# of `C` from its own, `lane` (from zero), in steps of `lanes`. A sum past
# the largest float is taken again with `x` and `b` divided by a power of
# two above four times the row's terms, which leaves the ratios as they
# are and keeps every sum finite when the row's entries are at most one,
# as they are on an equilibrated system; a residual which still overflows
# gives an infinite error. `xnorm` is not divided: where it passes the
# largest float the row keeps its componentwise error (`rowomega`).
@inline function rowbackwarderror(nzval, X, B, xnorm, nrhs, level, i, k, lo,
        hi, entry, unknown, cols::UnitRange{Int}, lane, lanes,
        ::Val{C}) where {C}
    T = real(eltype(X))
    worst = zero(T)
    lv = T(level)
    lst = last(cols)
    for r0 in (first(cols) - 1 + lane*C):(lanes*C):(lst - 1)
        o = r0 + nrhs*(k - 1)
        res, scale, w, v = rowscales(nzval, X, B, xnorm, o, i, k, lo, hi,
            entry, unknown, r0, lst, nothing, Val(C))
        if !(all(isfinite, res) && all(isfinite, scale) && all(isfinite, v))
            p = 8*sizeof(Int) - leading_zeros(4*(hi - lo + 2) - 1)
            s = inv(T(one(Int) << p))
            res, scale, w, v = rowscales(nzval, X, B, xnorm, o, i, k, lo, hi,
                entry, unknown, r0, lst, s, Val(C))
        end
        # through a named function: a closure capturing the element type is
        # not inferred inside a kernel on Julia 1.11
        omega = map(rowomega, res, scale, w, v, ntuple(_ -> lv, Val(C)))
        worst = max(worst, omega...)
    end
    return worst
end
# the residual and the componentwise scale of `rowresidual`, the scale of
# the entries the row reads `‖M_i‖₁ max_j |x_j| + |b_i|` and the scale by
# row `‖M_i‖₁ ‖x‖∞ + |b_i|`, `xnorm[o + c]` the largest magnitude of the
# solution of the right-hand side `r0 + c`, all multiplied by `s`
@inline function rowscales(nzval, X, B, xnorm, o, i, k, lo, hi, entry,
        unknown, r0, lst, s, ::Val{C}) where {C}
    res, scale, bmag, xread, rownorm = rowresidual(nzval, X, B, i, k, lo, hi,
        entry, unknown, r0, lst, s, Val(C))
    xn = ntuple(c -> r0 + c <= lst ? @inbounds(xnorm[o + c]) :
        zero(eltype(xnorm)), Val(C))
    w = map((xc, bc) -> rownorm*xc + bc, xread, bmag)
    v = map((xc, bc) -> rownorm*scaledby(xc, s) + bc, xn, bmag)
    return res, scale, w, v
end

# the work items of a group of the residual and backward error kernels
const BACKWARDERRORTHREADS = 128

# the lanes which share a row of a system in the residual and backward
# error kernels, a group of `BACKWARDERRORCHUNK` of its `nrhs` right-hand
# sides each, at most a group's work items
rowlanes(nrhs::Integer) = min(cld(nrhs, BACKWARDERRORCHUNK), BACKWARDERRORTHREADS)

# the right-hand sides of column `g` (from zero) of the errors a backward
# error kernel writes, groups of `width` of the `nrhs` of each system, and
# the system it belongs to
@inline function errorcolumns(g, nrhs, width)
    groups = cld(nrhs, width)
    c0 = (g % groups)*width
    return (c0 + 1):min(c0 + width, nrhs), g ÷ groups + 1
end

# One row of a column of `omega` a slot of `lanes` adjacent work items of a
# group, each lane groups of `BACKWARDERRORCHUNK` of the column's
# right-hand sides (`rowbackwarderror`), so that the lanes read each entry
# of the row together and it is read once from memory; their largest
# error is taken in local memory. `columns` is the number of columns of
# `omega`. A row's entries are `ptr[i]:ptr[i+1]-1`, read through `entry`,
# and multiply the solution's rows `unknown`: the batch's systems, whose
# rows are contiguous in the stored values, `entry` the identity and
# `unknown` the column index array, or their transposes, whose rows are
# the systems' columns, their entries grouped by column and `unknown` the
# row of each stored entry.
@kernel function backwarderrorkernel!(omega, @Const(nzval), @Const(ptr),
        @Const(entry), @Const(unknown), @Const(X), @Const(B), @Const(xnorm),
        level, n, nrhs, width, columns, lanes)
    t = @index(Local, Linear) - 1
    gi = @index(Group, Linear) - 1
    worst = @localmem Float64 (BACKWARDERRORTHREADS,)
    @inbounds begin
        rows = BACKWARDERRORTHREADS ÷ lanes
        slot = t ÷ lanes
        rs = gi*rows + slot
        e = 0.0
        if slot < rows && rs < n*columns
            i = rs % n + 1
            g = rs ÷ n
            cols, k = errorcolumns(g, nrhs, width)
            e = Float64(rowbackwarderror(nzval, X, B, xnorm, nrhs, level, i,
                k, Int(ptr[i]), Int(ptr[i + 1]) - 1, entry, unknown, cols,
                t - slot*lanes, lanes, Val(BACKWARDERRORCHUNK)))
        end
        worst[t + 1] = e
    end
    @synchronize
    # the indices taken again: a CPU backend splits the kernel at the barrier
    # and carries over only the plain index assignments
    t = @index(Local, Linear) - 1
    gi = @index(Group, Linear) - 1
    @inbounds begin
        rows = BACKWARDERRORTHREADS ÷ lanes
        slot = t ÷ lanes
        rs = gi*rows + slot
        if t == slot*lanes && slot < rows && rs < n*columns
            e = worst[t + 1]
            for u in 1:lanes - 1
                e = max(e, worst[t + u + 1])
            end
            omega[rs % n + 1, rs ÷ n + 1] = e
        end
    end
end

# the work items of `backwarderrorkernel!` for `n` rows of `columns`
# columns, `lanes` a row: whole groups
backwarderroritems(n, columns, lanes) =
    cld(n*columns, BACKWARDERRORTHREADS ÷ lanes)*BACKWARDERRORTHREADS

# the entry `(i, k)` of a matrix, and the magnitude of entry `i` of the
# solution `k` of a batch, its right-hand sides of each system in turn, read
# in place so that no array derived from the batch's outlives it
@inline matrixentry(A, i, k) = @inbounds A[i, k]
@inline function solutionmagnitude(X, i, k)
    nrhs = size(X, 2)
    return magnitude1(@inbounds X[i, (k - 1) % nrhs + 1, (k - 1) ÷ nrhs + 1])
end

# the work items of a group of `columnmaximumkernel!`, whose halvings are
# written for this many
const BACKWARDERRORGROUP = 256

# one group of work items per column `k` of `A`, the largest `f(A, i, k)`
# over its rows `i` written to `worst`: each item the largest of a stride
# of rows, then the group's maximum by halvings in local memory. A column
# with an entry which is not a number gives `NaN`, which `max` keeps.
@kernel function columnmaximumkernel!(worst, @Const(A), n, f)
    k = @index(Group, Linear)
    t = @index(Local, Linear)
    shared = @localmem Float64 (BACKWARDERRORGROUP,)
    @inbounds begin
        m = 0.0
        i = t
        while i <= n
            m = max(m, Float64(f(A, i, k)))
            i += BACKWARDERRORGROUP
        end
        shared[t] = m
    end
    @synchronize
    # the halvings written out, each followed by a barrier at the top level
    # of the kernel, where every backend takes one
    t <= 128 && @inbounds(shared[t] = max(shared[t], shared[t + 128]))
    @synchronize
    t <= 64 && @inbounds(shared[t] = max(shared[t], shared[t + 64]))
    @synchronize
    t <= 32 && @inbounds(shared[t] = max(shared[t], shared[t + 32]))
    @synchronize
    t <= 16 && @inbounds(shared[t] = max(shared[t], shared[t + 16]))
    @synchronize
    t <= 8 && @inbounds(shared[t] = max(shared[t], shared[t + 8]))
    @synchronize
    t <= 4 && @inbounds(shared[t] = max(shared[t], shared[t + 4]))
    @synchronize
    t <= 2 && @inbounds(shared[t] = max(shared[t], shared[t + 2]))
    @synchronize
    t == 1 && @inbounds(worst[k] = max(shared[1], shared[2]))
end

"""
    backwarderrors!(omega, worst, xnorm, nzval, rowptr, colind,
        eq::SweepEquilibration, rowof, X, B, backend;
        transposed::Bool = false, columnwise::Bool = false,
        level = ROUNDINGEPS*eps(Float64))

The backward error indicator of the solutions `X` of each system of a
batch, the largest over its rows and right-hand sides, as a host vector
with an entry per system, or `columnwise`, per right-hand side of each
system: on each row, the componentwise error `|b - M x|_i/(|M| |x| +
|b|)_i`, and on a row whose entries of the solution, `|x_j|` with
`M_ij ≠ 0`, each times `‖M_i‖₁`, and whose right-hand side and residual
are within `level` of its scale by row `‖M_i‖₁ ‖x‖∞ +
|b_i|`, the error by row `|b - M x|_i/(‖M_i‖₁ ‖x‖∞ + |b_i|)`, as the
host judges a solve whose refinement stalled ([`floorerror`](@ref)), the
scale of the componentwise error no less than the rounding of the row's
coefficients ([`floorscale`](@ref)); `level = 0` gives the componentwise
error on every row. The magnitude of each complex
number taken as `|re| + |im|` (`magnitude1`), as LAPACK's refinement
takes it, which needs no square root. The componentwise error is the
smallest relative change of the entries of `M` and `b`, each in
proportion to itself, for which `X` is the exact solution, for real data;
for complex data it lies between half that error, measured in the
modulus, and the square root of two times it (`a = x = 1 + i`, `b = 0`
gives one half, where the error is one). On a row whose exact solution
reads only zero entries, as a perfectly coupled pair's current with no
source, the computed solution reads entries of rounding size, the
componentwise error is near one whatever the solve, and the row is
judged by the error by row, which holds its residual to the rounding of
the row's entries times the solution; every other row keeps the
componentwise error. The
test reads the computed entries, so a row whose computed entries come out
at rounding size for another reason is judged by row as well. The
entries the row reads are compared with the solution's largest, not their
products with the row's coefficients: a solution whose unknowns span many
decades has rows which read entries well above the rounding through
coefficients small beside the row's largest, as a branch current's row
reads its currents through inductances in henries, and such a row may be
the only one which determines those entries to the accuracy of the
outputs, so it keeps the componentwise error, as does every row of a
solution whose largest magnitude passes the largest float.
It is infinite for a solution which is not a number. The systems `M` are
those the batch's stored values `nzval` hold, in the compressed sparse row
structure `rowptr`, `colind`, or `transposed` their transposes, whose rows
are read through the grouping of `eq` and `rowof`, the row of each stored
entry. A diagonal scaling of the rows leaves it unchanged, and one of the
columns the componentwise error, so it is measured on the equilibrated
systems, whose entries are at most one and whose unknowns are those the
factorization rounds; a row whose sums pass the largest float is measured
again scaled by a power of two. `omega`, an `n` by batch array (by
right-hand sides times batch, `columnwise`), receives the error of each
row, `xnorm`, a vector of right-hand sides times batch, the largest
magnitude of each solution, and `worst`, a vector of the columns of
`omega`, the error of each system or right-hand side on the backend, so
that nothing is allocated there.
"""
function backwarderrors!(omega::AbstractMatrix, worst::AbstractVector,
    xnorm::AbstractVector, nzval::AbstractMatrix, rowptr, colind,
    eq::SweepEquilibration, rowof, X::AbstractArray{<:Any,3},
    B::AbstractArray{<:Any,3}, backend; transposed::Bool = false,
    columnwise::Bool = false, level::Real = ROUNDINGEPS*eps(Float64))
    ptr, entry, unknown = transposed ? (eq.segptr, eq.order, rowof) :
        (rowptr, Base.OneTo(length(colind)), colind)
    return rowbackwarderrors!(omega, worst, xnorm, nzval, ptr, entry,
        unknown, X, B, backend; columnwise, level)
end
# `backwarderrors!` of the systems whose rows are the entries
# `ptr[i]:ptr[i+1]-1` of the stored values, read through `entry`, and
# multiply the solution's rows `unknown`
function rowbackwarderrors!(omega::AbstractMatrix, worst::AbstractVector,
    xnorm::AbstractVector, nzval::AbstractMatrix, ptr, entry, unknown,
    X::AbstractArray{<:Any,3}, B::AbstractArray{<:Any,3}, backend;
    columnwise::Bool = false, level::Real = ROUNDINGEPS*eps(Float64))
    n, nrhs, nb = size(X)
    # the largest magnitude of each solution, the scale of the error by row
    columnmaximumkernel!(backend, BACKWARDERRORGROUP)(xnorm, X, n,
        solutionmagnitude; ndrange = BACKWARDERRORGROUP*nrhs*nb)
    # the right-hand sides of each column of the errors
    width = columnwise ? 1 : nrhs
    m = cld(nrhs, width)*nb
    lanes = rowlanes(width)
    backwarderrorkernel!(backend, BACKWARDERRORTHREADS)(omega, nzval, ptr,
        entry, unknown, X, B, xnorm, Float64(level), n, nrhs, width, m, lanes;
        ndrange = backwarderroritems(n, m, lanes))
    columnmaximumkernel!(backend, BACKWARDERRORGROUP)(worst, omega, n,
        matrixentry; ndrange = BACKWARDERRORGROUP*m)
    KernelAbstractions.synchronize(backend)
    return copyto!(Vector{Float64}(undef, m), 1, worst, 1, m)
end

"""
    portsolutionrows(nodeindices, portindices, Nmodes::Integer)

The rows of a solution of the linearized system which the scattering
parameter calculation reads: for each port, each of its two nodes which is
not ground, and each mode.

[`calcoutputwaves!`](@ref) reads a solution only through
[`calcportvoltage`](@ref), which touches these rows and no others. On a
backend the solutions are produced there, so gathering these rows and
copying back only them replaces a transfer of the whole solution, which is
the same size as the state of the whole circuit, with one the size of the
scattering matrix.
"""
function portsolutionrows(nodeindices, portindices, Nmodes::Integer)
    rows = Int[]
    for p in portindices
        for t in 1:2
            key = nodeindices[t, p]
            key == 1 && continue        # ground carries no variable
            for j in 1:Nmodes
                push!(rows, (key - 2)*Nmodes + j)
            end
        end
    end
    sort!(rows)
    unique!(rows)
    return rows
end

# gather the named rows of every solution of every system in the batch
@kernel function gatherrowskernel!(out, @Const(X), @Const(rows), nrows, nrhs)
    gid = @index(Global)
    @inbounds begin
        q = gid - 1
        r = q % nrows + 1
        k = (q ÷ nrows) % nrhs + 1
        b = q ÷ (nrows*nrhs) + 1
        out[r, k, b] = X[Int(rows[r]), k, b]
    end
end

"""
    gatherportrows!(out, X, rows, backend)

Gather the rows named by `rows` from every right hand side of every system of
the batch `X` into `out`, with a kernel on `backend`. See
[`portsolutionrows`](@ref).
"""
function gatherportrows!(out::AbstractArray{<:Any,3}, X::AbstractArray{<:Any,3},
    rows::AbstractVector, backend)

    nrows, nrhs, nb = size(out)
    nrows == length(rows) || throw(DimensionMismatch(
        lazy"`out` has $(nrows) rows but $(length(rows)) were named."))
    (size(X, 2), size(X, 3)) == (nrhs, nb) || throw(DimensionMismatch(
        "`out` and `X` must agree in the number of right hand sides and the batch size."))
    gatherrowskernel!(backend, 64)(out, X, rows, nrows, nrhs;
        ndrange = length(out))
    KernelAbstractions.synchronize(backend)
    return out
end

"""
    needsadjointsolve(arrays::LinearizedArrays,
        noiseportimpedanceindices, noiseplan)

Whether the transposed (adjoint) linearized system must be solved at each
signal frequency: for the scattering parameter sensitivities always, and
otherwise when a consumer of the adjoint solution (the noise scattering
parameters, the noise covariances, the quantum efficiency, the occupations,
the commutation relations, or the adjoint node outputs) is requested
together with a source of it. The dissipative scattering blocks of the
[`ScatteringNoisePlan`](@ref) `noiseplan`, `nothing` without any, are such
a source, as the lumped noise ports are.

This does not depend on the frequency, and both the host loop and the device
sweep test it, the latter to decide whether to allocate and solve the
adjoint direction at all, and whether it can stand in for the forward one
(see [`AdjointPortResponses`](@ref)).
"""
function needsadjointsolve(arrays::LinearizedArrays,
    noiseportimpedanceindices, noiseplan)
    isempty(arrays.Ssensitivity) || return true
    hassource = !isempty(noiseportimpedanceindices) ||
        !isnothing(noiseplan) ||
        !isempty(arrays.nodefluxadjoint) || !isempty(arrays.voltageadjoint)
    hasconsumer = readsnoise(arrays) ||
        !isempty(arrays.nodefluxadjoint) || !isempty(arrays.voltageadjoint)
    return hassource && hasconsumer
end

# whether an output of `arrays` reads the noise channels: the noise
# scattering parameters, the noise covariances, the quantum efficiency,
# the occupations or the commutation relations
readsnoise(arrays::LinearizedArrays) = !isempty(arrays.Snoise) ||
    !isempty(arrays.QE) || !isempty(arrays.CM) || !isempty(arrays.Cnoise) ||
    !isempty(arrays.nbar) || !isempty(arrays.Vout)

"""
    DeviceSweep

The state of a linearized sweep computed on a device a batch of
frequencies at a time, built by [`devicesolutions`](@ref) and driven by
four verbs: [`solvebatch!`](@ref) solves the batch beginning at a
frequency index and stages its solutions on the host,
[`forwardsolution!`](@ref) and [`adjointsolution!`](@ref) fill the
solution of any frequency of the staged batch, and the adjoint solutions
of the batch, `adj.X`, are read where they were computed for the noise
scattering parameters.

# Fields
- `backend`, `nb`, `F`: the backend, the batch size and the number of
    frequencies.
- `w`, `wpumpmodes`, `wshost`, `wsdev`: the signal frequencies, the pump
    mode offsets, and the frequencies of the current batch on the host and
    on the device.
- `fwd`, `adj`: the solutions of each direction, `(X,)`, or `nothing` for a
    direction which is not solved.
- `fstage`, `astage`: the staging of each direction, `(full, rows, rowsd,
    gathered, host)`, or `nothing` for a direction which is not solved.
- `batch`: `(plan, rowptr, colind, nzval, B, B0, berr, berrmax, xnorm,
    equil, X, Xadj)`, `B0` the unscaled right-hand side each solve scales
    into `B`, `berr` and `berrmax` the backward error of each row of each
    system's solves and of each system, and `xnorm` the largest magnitude
    of each solution.
- `scatstamps`, `providers`: the scattering block stamps and the providers
    they are evaluated through.
- `fdstamps`: the stamps of the frequency dependent components
    ([`DeviceFrequencyDependentStamps`](@ref)), or `nothing` when there are
    none.
- `factorization`: the factorization of the batch, its structured factors
    ([`StructuredSweep`](@ref)) or cuDSS's, which solves both directions,
    made on the first batch unless the sizing made it.
- `solverkwargs`: the factorization's options, forwarded to it as it is
    made so a caller can override the sweep's own defaults.
- `batchlo`: the first signal frequency of the batch currently staged.
- `sensitivity`: the [`DeviceSensitivityPlan`](@ref) which contracts the
    scattering parameter sensitivities of each batch where its solutions
    are, or `nothing`.
- `factorbytes`: the device bytes of the batch's factorization, those
    which do not depend on the batch and those of each system, by which
    the batch was sized with the arrays of the sweep (`sweepbytes`): the
    structured factors' from their schedule, cuDSS's its estimate of the
    batch, shared among its systems (see `factorbytes`).
- `stampbytes`: the device bytes of the stamps and their providers, those
    which do not depend on the batch and those of each system.
- `matched`: the factorization with matching of one system, with its
    values, solutions and right-hand side, the batch's solutions it is
    compared with and the backward errors of each row and right-hand side,
    which solves the systems of the sweep whose solves miss their backward
    error tolerance ([`resolvematched!`](@ref)), or `nothing` before the
    first.
- `record`: the [`RefinementInfo`](@ref) of the sweep, the systems solved
    again and those brought within the tolerance.
- `unresolved`: the frequency and the backward error of each system which
    still missed the tolerance.
"""
struct DeviceSweep{TB,TFw,TAd,TFs,TAs,TBa,TSt,TPr,TFd,TK<:NamedTuple,
        TSe}
    backend::TB
    nb::Int
    F::Int
    w::Vector{Float64}
    wpumpmodes::Vector{Float64}
    wshost::Vector{Float64}
    wsdev::Any
    fwd::TFw
    adj::TAd
    fstage::TFs
    astage::TAs
    batch::TBa
    scatstamps::TSt
    providers::TPr
    fdstamps::TFd
    factorization::Base.RefValue{Any}
    solverkwargs::TK
    batchlo::Base.RefValue{Int}
    sensitivity::TSe
    factorbytes::NamedTuple{(:fixed, :system),Tuple{Int,Int}}
    stampbytes::NTuple{2,Int}
    matched::Base.RefValue{Any}
    record::Base.RefValue{RefinementInfo}
    unresolved::Vector{Tuple{Float64,Float64}}
end

"""
    LinearizedReuse()

What a device sweep of [`hblinsolve`](@ref) builds and the next device
sweep of the same system takes over: the batch on the device, its
pattern, equilibration plan, values, right-hand side and the solutions of
each direction, the staging of the solutions, and its factorization, the
structured factors on their plan of the pattern or cuDSS's analysis of the
pattern with its factors, which the next sweep factorizes anew from its
own values. Hand one to `hblinsolve` as `reuse`; the first device sweep
fills it, and each later one takes it over when its system has the same
sparsity pattern and modes and the sweep the same number of signal
frequencies, right-hand sides, outputs read from each direction, backend,
device, factorization options and size of its sensitivity contraction, and
its batch fits the sweep's memory budget beside the workspace of its
sensitivity contraction and the stamps built for it, which replace the
kept ones, as a batch built afresh is sized; otherwise the
sweep gives back the one held and builds its own. A batch the budget holds
is taken over at its size, also when a larger budget would size a fresh
batch larger; `reset!` gives it back for the next sweep to size anew. What depends on the component values, the pump and the circuit's
blocks is rebuilt at every sweep: the coefficients of the assembly, the
pump mode frequencies, the right-hand sides, the stamps of the scattering
blocks and of the frequency dependent components, and the contraction of
the sensitivities. The solutions a sweep returns are its own. The
structured plan is kept with its matching, made from the first sweep's
first frequency ([`matchsweep!`](@ref)), and the blocks it delayed: every
later sweep factorizes in that order, the pump points of a gain map
included, and its first batch delays further the blocks whose pivots it
replaced ([`delaysweep!`](@ref)). The backward error of every solve is
checked, and a system it misses is factorized again with a matching of
its own values ([`resolvematched!`](@ref)), which guards the solves of a
sweep whose values the kept matching no longer suits.

A sweep on the host does not read it. The device memory it holds stays held until the next sweep takes
it over or [`JosephsonCircuits.reset!`](@ref) gives it back; a sweep which
fails gives it back. It belongs to one sweep at a time: do not share a
reuse between concurrent sweeps.
"""
mutable struct LinearizedReuse
    # what the kept sweep was built for (see `sweepkey`) and the sweep,
    # `nothing` while none is kept
    key::Any
    sweep::Any
end
LinearizedReuse() = LinearizedReuse(nothing, nothing)

"""
    reset!(reuse::LinearizedReuse)

Give back the device memory of the sweep `reuse` holds; the next sweep
through it builds its own.
"""
function reset!(reuse::LinearizedReuse)
    isnothing(reuse.sweep) || releasesweep!(reuse.sweep)
    reuse.key = nothing
    reuse.sweep = nothing
    return reuse
end

# What a device sweep is built for, which a kept sweep must match to be
# taken over: the pattern of the system matrix and its modes, the right-hand
# sides' count, the number of signal frequencies, which with the memory the
# arrays take sized the batch, the outputs read from each direction, the
# backend and the device its memory and solver state belong to
# ([`deviceidentity`](@ref)), the factorization options and the bytes per
# system of a sensitivity contraction.
function sweepkey(lsys::HBLinearizedSystem, nrhs::Integer, F::Integer,
    backend, forward, adjoint, kwargs, sensitivitybytes::Integer;
    device = deviceidentity(backend))
    A = lsys.Asparse
    return (n = size(A, 1), colptr = SparseArrays.getcolptr(A),
        rowval = rowvals(A), nmodes = Int(lsys.Nmodes), nrhs = Int(nrhs),
        F = Int(F), backend = backend, device = device, forward = forward,
        adjoint = adjoint, kwargs = kwargs,
        sensitivitybytes = Int(sensitivitybytes))
end

# the kept sweep of `reuse` when it was built for `key`, taken out of it,
# else `nothing`, the sweep it held given back; `reuse` then records `key`,
# the description of the sweep it will keep (`nothing`: none)
function takesweep!(reuse::Union{Nothing,LinearizedReuse}, key)
    isnothing(reuse) && return nothing
    kept = reuse.sweep
    match = !isnothing(kept) && !isnothing(key) && reuse.key == key
    match || reset!(reuse)
    reuse.sweep = nothing
    reuse.key = key
    return match ? kept : nothing
end

"""
    keepsweep!(reuse, ds::DeviceSweep, finished::Bool)

At the end of a sweep: keep `ds` in `reuse` for the next sweep when it
`finished` and [`devicesolutions`](@ref) recorded what it was built for,
giving back what was its own (its sensitivity contraction and its
factorization with matching), and otherwise give all of it back
([`releasesweep!`](@ref)).
"""
function keepsweep!(reuse::Union{Nothing,LinearizedReuse}, ds::DeviceSweep,
    finished::Bool)
    if finished && !isnothing(reuse) && !isnothing(reuse.key)
        releasearrays!(ds.sensitivity)
        # a factorization with matching is chosen from one sweep's values
        releasematched!(ds)
        # the pattern the key holds is the system's, copied to outlive it
        reuse.key = (; reuse.key..., colptr = copy(reuse.key.colptr),
            rowval = copy(reuse.key.rowval))
        # kept without the contraction given back, which giving the kept
        # sweep back would otherwise free a second time
        reuse.sweep = withoutsensitivity(ds)
    else
        releasesweep!(ds)
        isnothing(reuse) || (reuse.key = nothing)
    end
    return nothing
end

# `ds` without its sensitivity contraction
withoutsensitivity(ds::DeviceSweep) = DeviceSweep(ntuple(fieldcount(DeviceSweep)) do i
    fieldname(DeviceSweep, i) === :sensitivity ? nothing : getfield(ds, i)
end...)

"""
    devicesolutions(lsys::HBLinearizedSystem, bnm, w, backend, forward,
        adjoint = nothing; factorization = nothing,
        sensitivity = nothing, budget = memorybudget(backend),
        sensitivityworkspace = DEVICESENSITIVITYWORKSPACE, reuse = nothing)

The [`DeviceSweep`](@ref) which computes the solutions of the linearized
system on `backend` a batch of frequencies at a time, factorized and
solved in double precision. `factorization` is the linearized solve's
factorization, whose options ([`solverkwargs`](@ref)) the batches are
made with: `nothing` takes the structured factors
([`linearizedfactorization`](@ref), [`StructuredSweep`](@ref)), and a
[`CUDSSFactorization`](@ref) a uniform cuDSS batch; either asking for a
`precision` other than double is refused. `budget` is the device memory the batch may take, by default
([`memorybudget`](@ref)) measured as though the sweep `reuse` holds were
given back, since its memory is not free. `reuse`, a
[`LinearizedReuse`](@ref) or `nothing`, hands over the sweep a previous
call built for the same system and outputs, whose values, pump, stamps and right-hand sides are
rewritten ([`refreshsweep`](@ref)) rather than built again when its batch
fits `budget` as a fresh one is sized, and which is given back for a
smaller batch when it does not; the caller keeps the sweep in it at the
end ([`keepsweep!`](@ref)). `sensitivity`, the
[`SensitivityEntries`](@ref) of the scattering parameter sensitivities or
`nothing`, has each batch contract them against both directions' solutions
on the device ([`contractsensitivities!`](@ref)), so that neither direction
need be brought back whole for them; both directions are then solved, and
the contraction's workspace, `sensitivityworkspace` bytes, and the gathered
solutions it reads are taken from the budget.

The sweep is driven by [`solvebatch!`](@ref), which solves the batch of
frequencies beginning at an index and stages its solutions on the host;
[`forwardsolution!`](@ref) and [`adjointsolution!`](@ref) then fill the
solution of any frequency of that batch, and the noise scattering parameters
are formed from the batch's adjoint solutions where they were computed
rather than brought back (see [`devicenoise`](@ref)). The `providers` field
is the [`DeviceProviders`](@ref) the scattering blocks are evaluated
through, or `nothing` when there are none or they cannot be evaluated on
`backend`; the noise channels of the dissipative blocks are read through the
same one. The components whose values depend on the frequency are stamped
from a table of their functions' values at the batch's modes, which the host
fills for each batch ([`DeviceFrequencyDependentStamps`](@ref)).

The split is what keeps the host work parallel. `solvebatch!` is the only verb
which touches the device; once it has returned, its batch's frequencies can be
post-processed by as many workers as the host path uses, because reading a
solution touches staged host memory and nothing else.

The systems of a batch share one sparsity pattern, so it is planned once,
the structured factors' schedule from its nested dissection order and
its matching on the host, or cuDSS's analysis, and each batch is then
factorized and solved together, from the values of one
[`assemblesweep!`](@ref). The batch size is capped by
[`UNIFORMBATCHLIMIT`](@ref) and by `budget` ([`memorybudget`](@ref) by
default) at the bytes of the batch's factorization, the structured
factors' from their schedule ahead of the batch and cuDSS's own estimate
from its analysis, with the arrays the sweep holds (`sweepbytes`,
[`cudssbatchlimit`](@ref)), and evened over the sweep, so that its batches
are as equal as they can be. cuDSS's estimate needs an analysis, which
the batch size must precede: the largest batch those arrays allow is
analyzed and kept when the estimate fits beside them, and a smaller one
made when it does not. What does not depend on the batch, among it the
stamps' tables, the unscaled right-hand side and one system factorized
again with matching ([`resolvematched!`](@ref)), is taken from `budget`
first, and what each system holds, among it its values, right-hand side,
solutions, backward errors, stamps and staging, is sized with the batch.
A kept sweep is held to the budget by the same count.

`forward` and `adjoint` each describe what a direction needs, as a named tuple
`(full, rows)`, or are `nothing` when that direction is not solved; at least
one is solved. With `full` the whole solution is copied back, which the node
flux, voltage and sensitivity outputs need; otherwise only `rows` are gathered
and returned, which for the scattering parameters is a handful of port rows
out of the whole circuit (see [`portsolutionrows`](@ref)). When the outputs
read the forward solutions only at the ports, the adjoint solutions carry
them too ([`AdjointPortResponses`](@ref)), so a sweep which solves the
adjoint direction for its noise passes `forward = nothing`.

Each batch is factorized once, whichever directions it solves, from one
batch of values assembled in the matrix's stored order, the compressed
sparse row form of its transpose (see [`planfrequencysweep`](@ref)): the
adjoint solutions solve that batch, and the forward ones its transpose
with the factorization's transposed solve, as the host gets its
adjoint solutions from the forward factors with
[`trysolvetranspose!`](@ref).
"""
function devicesolutions(lsys::HBLinearizedSystem, bnm, w, backend, forward,
    adjoint = nothing; factorization = nothing,
    sensitivity = nothing, budget = nothing,
    sensitivityworkspace::Integer = DEVICESENSITIVITYWORKSPACE,
    reuse::Union{Nothing,LinearizedReuse} = nothing)

    checksweepprecision(factorization)
    factorization = something(factorization, factorizationlayout(
        linearizedfactorization(), Int(lsys.Nmodes); backend))
    T = Complex{Float64}
    n = size(lsys.Asparse, 1)
    nrhs = size(bnm, 2)
    F = length(w)
    # the right hand sides do not depend on the frequency, and are the same for
    # both directions, but cuDSS wants one set per system of the batch; they
    # reach the device as `bnm` holds them (`sourcearray`)
    # one factorization per frequency solves both directions, filled from
    # the values assembled in the stored order. A batch is held to the
    # device's memory budget, at the bytes of its factorization and the
    # arrays the sweep holds (`sweepbytes`). The structured factors' bytes
    # follow from their schedule, made before the batch, which is sized by
    # them. cuDSS's estimate needs an analysis, which the batch size must
    # precede, so the largest batch the cap, the sweep and those arrays
    # allow is made and analyzed; the first batch factorizes that analysis.
    # When the estimate does not fit beside the arrays, a smaller batch is
    # made instead, analyzed at its first batch.
    isnothing(forward) && isnothing(adjoint) && throw(ArgumentError(
        "the sweep must solve at least one direction."))
    isnothing(sensitivity) || (!isnothing(forward) && !isnothing(adjoint)) ||
        throw(ArgumentError(
            "the sweep contracts the sensitivities against both directions, so it solves both."))
    # the contraction's gathered solutions and contractions per system, and
    # its workspace, which the batch's arrays share the budget with
    sensitivitybytes = isnothing(sensitivity) ? 0 :
        sensitivitysystembytes(sensitivity, nrhs)
    # a sweep built for this one is taken over, and one which is not is
    # given back before the free memory sizes this one
    key = isnothing(reuse) ? nothing :
        sweepkey(lsys, nrhs, F, backend, forward, adjoint,
            sweepoptions(factorization), sensitivitybytes)
    kept = takesweep!(reuse, key)
    if !isnothing(kept)
        # the kept sweep is this call's from here: it is made this one's
        # and returned, or given back, once, whatever fails
        try
            # the kept batch is held to this sweep's budget by the count a
            # fresh one is sized by, with the share of cuDSS's estimate it
            # was sized by, this sweep's stamps, which replace the kept
            # ones, and its contraction; the default budget counts the
            # memory the kept sweep holds as free, which it is once given
            # back
            keptbudget = isnothing(budget) ? memorybudget(backend) +
                heldbytes(kept) : budget
            isnothing(sensitivity) ||
                (keptbudget = max(keptbudget - sensitivityworkspace, 0))
            fixed, persystem = sweepbytes(lsys, nrhs, forward, adjoint,
                kept.nb, heldfactorbytes(kept))
            cudssbatchlimit(persystem + sensitivitybytes,
                max(keptbudget - fixed, 0)) >= kept.nb &&
                return refreshsweep(kept, lsys, bnm, w, sensitivity,
                    sensitivityworkspace)
        catch
            releasesweep!(kept)
            rethrow()
        end
        # one which does not fit is given back before this one is sized
        releasesweep!(kept)
    end
    budget = isnothing(budget) ? memorybudget(backend) : budget
    isnothing(sensitivity) ||
        (budget = max(budget - sensitivityworkspace, 0))
    # the arrays which do not depend on the batch come out of the budget
    # first, and those of each system are sized with the batch, at the
    # index type of the largest batch the sweep makes
    nbmax = min(UNIFORMBATCHLIMIT, F)
    # the structured plan of the sweep's matrix, made once a sweep, and the
    # bytes of its factors; none before cuDSS's analysis
    structure = sweepstructure(lsys, factorization)
    planned = factorbytes(structure, nrhs)
    fixed, persystem = sweepbytes(lsys, nrhs, forward, adjoint, nbmax,
        something(planned, NOFACTORBYTES))
    largest = evenbatch(F, cudssbatchlimit(persystem + sensitivitybytes,
        max(budget - fixed, 0)))
    batch = devicebatch(lsys, backend, bnm, largest, forward, adjoint,
        structure)
    # what is built from here on is given back, once, when a later part
    # fails, before the sweep owns it
    firstfactor = scatstamps = scatproviders = fdstamps = fstage = astage =
        wsdev = contraction = nothing
    try
        firstfactor = cudssbatch(batch, solverkwargs(factorization))
        bytes = something(planned, factorbytes(firstfactor, largest))
        fixed, persystem = sweepbytes(lsys, nrhs, forward, adjoint, nbmax,
            bytes)
        fits = evenbatch(F, min(cudssbatchlimit(persystem + sensitivitybytes,
            max(budget - fixed, 0)), largest))
        if fits < largest
            _cudss_release!(firstfactor)
            firstfactor = nothing
            releasearrays!(batch)
            batch = nothing
            batch = devicebatch(lsys, backend, bnm, fits, forward, adjoint,
                structure)
        end
        nb = fits

        scatstamps, scatproviders, fdstamps = devicestamps(lsys, nb, backend)

        fstage = isnothing(forward) ? nothing :
            devicestage(forward, n, nrhs, nb, backend)
        astage = isnothing(adjoint) ? nothing :
            devicestage(adjoint, n, nrhs, nb, backend)
        fwd = isnothing(forward) ? nothing : (X = batch.X,)
        adj = isnothing(adjoint) ? nothing : (X = batch.Xadj,)

        wshost = zeros(Float64, nb)
        wsdev = tobackend(backend, zeros(Float64, nb))
        contraction = isnothing(sensitivity) ? nothing :
            plandevicesensitivity(sensitivity, nrhs, nb, lsys.wpumpmodes,
                backend; workspace = sensitivityworkspace)

        return DeviceSweep(backend, nb, F, collect(Float64, w),
            collect(Float64, lsys.wpumpmodes), wshost, wsdev, fwd, adj, fstage,
            astage, batch, scatstamps, scatproviders, fdstamps,
            Ref{Any}(firstfactor), solverkwargs(factorization), Ref(0),
            contraction, bytes, stampbytes(lsys, nb), Ref{Any}(nothing),
            Ref(RefinementInfo()), Tuple{Float64,Float64}[])
    catch
        releaseparts!(batch, contraction, wsdev, fstage, astage,
            (scatstamps, scatproviders, fdstamps), firstfactor)
        rethrow()
    end
end

# The stamps of a sweep's batch of `nb` systems: the scattering blocks' and
# the providers they are evaluated through, and the frequency dependent
# components', each landing on its entries in the matrix's stored order,
# which both directions solve on.
function devicestamps(lsys::HBLinearizedSystem, nb::Integer, backend)
    nzA = nnz(lsys.Asparse)
    ssys = lsys.scattering
    fd = lsys.frequencydependent
    # what was built is given back when a later part cannot be
    scatstamps = scatproviders = fdstamps = nothing
    try
        scatstamps = plandevicescattering(ssys,
            isnothing(ssys) ? Int[] : ssys.Aindex, nzA, nb, backend,
            lsys.Nmodes)
        # when every block's data is tabulated or constant the values are
        # computed on the backend and the host does nothing per frequency;
        # a callable provider is an arbitrary Julia function, so those stay
        # on the host
        scatproviders = plandeviceproviders(ssys, nb, backend,
            lsys.wpumpmodes, isnothing(ssys) ? 1.0 : ssys.scale)
        fdstamps = plandevicefrequencydependent(fd,
            isnothing(fd) ? Int[] : fd.Aindex, nzA, nb, backend, lsys.Nmodes)
    catch
        releasestamps!((scatstamps, scatproviders, fdstamps))
        rethrow()
    end
    return scatstamps, scatproviders, fdstamps
end

# Give back the stamps of a sweep as `devicestamps` returns them.
releasestamps!(stamps::Tuple) = foreach(releasearrays!, stamps)

# The device bytes the stamps of a sweep of `lsys` hold (`devicestamps`),
# as `(fixed, persystem)`: the destinations, the tables of the providers
# and the frequency dependent stamps, which do not depend on the batch, and
# the values, the table and the frequency of each system of it. The index
# type is the one a batch of `nbmax` systems takes, the largest the sweep
# makes.
function stampbytes(lsys::HBLinearizedSystem, nbmax::Integer)
    nzA = nnz(lsys.Asparse)
    Ti = nzA*nbmax < typemax(Int32) ? sizeof(Int32) : sizeof(Int)
    fixed = persystem = 0
    # the destinations of `n` stamps landing on `g` stored entries: their
    # order, the entries and the segments
    destinations(n, g) = (n + 2g + 1)*Ti
    ssys = lsys.scattering
    if !isnothing(ssys)
        n = length(ssys.Aindex)
        fixed += destinations(n, length(unique(ssys.Aindex))) +
            providerbytes(ssys, length(lsys.wpumpmodes))
        persystem += n*sizeof(Complex{Float64}) +
            (candeviceevaluate(ssys) ? sizeof(Float64) : 0)
    end
    fd = lsys.frequencydependent
    if !isnothing(fd)
        n = length(fd.mode)
        fixed += destinations(n, length(unique(fd.Aindex))) + 2n*Ti +
            n*(sizeof(eltype(fd.kind)) + sizeof(eltype(fd.sign)))
        persystem += length(fd.providers)*lsys.Nmodes*sizeof(Complex{Float64})
    end
    return fixed, persystem
end

# The device bytes of a sweep of `lsys` with `nrhs` right-hand sides, the
# directions `forward` and `adjoint` describe and batches of at most
# `nbmax` systems, as `(fixed, persystem)`, with `factor`, the bytes of the
# batch's factorization as `factorbytes` gives them: its fixed part once,
# its part of a system for each system of the batch, and both once more for
# the system factorized again with matching (`resolvematched!`), a batch of
# one on its own schedule, which a sweep keeps from its first until it ends.
# What does not depend on the batch: the stamps' tables, the assembly plan,
# the structure, the equilibration's grouping of the entries by column, the
# unscaled right-hand side, the rows the staging gathers, and the system
# with matching, its values, solutions and right-hand side, the batch's
# solution it is compared with, the errors of both by right-hand side and
# the largest magnitude of each solution. What each system of the batch
# holds: its stamps, values, right-hand side and the solutions of each
# direction, the backward errors of its rows and of the system, the
# largest magnitude of each solution, the scales of its rows and columns,
# the staging and the frequency. The sensitivity contraction is the caller's to count.
function sweepbytes(lsys::HBLinearizedSystem, nrhs::Integer, forward,
    adjoint, nbmax::Integer, factor::NamedTuple = NOFACTORBYTES)
    A = lsys.Asparse
    n, nz = size(A, 1), nnz(A)
    T, R = sizeof(Complex{Float64}), sizeof(Float64)
    Ti = sizeof(eltype(rowvals(A)))
    rows = directionrows(n, forward, adjoint)
    slab = n*nrhs*T
    stampfixed, stampsystem = stampbytes(lsys, nbmax)
    fixed = stampfixed + nz*sizeof(Int) + 4*nz*T +
        length(lsys.wpumpmodes)*R + (n + 1 + nz)*Ti +
        (nz + n + 1)*sizeof(Int32) + slab +
        sum(length, rows; init = 0)*sizeof(Int) +
        nz*T + 3*slab + (n + 2)*nrhs*R + 2*factor.fixed + factor.system
    persystem = stampsystem + nz*T + (1 + length(rows))*slab +
        (3n + 1 + nrhs)*R + stagedbytes(rows, nrhs*T) + R + factor.system
    return fixed, persystem
end
# the factorization's bytes before they are known
const NOFACTORBYTES = (fixed = 0, system = 0)
# the rows each direction the sweep solves stages (`stagerows`)
function directionrows(n, forward, adjoint)
    rows = Vector{Int}[]
    isnothing(forward) || push!(rows, stagerows(forward, n))
    isnothing(adjoint) || push!(rows, stagerows(adjoint, n))
    return rows
end
# the bytes of the staged solutions of `bytes` a row, a row at least for
# each direction
function stagedbytes(rows, bytes)
    total = 0
    for r in rows
        total += max(length(r), 1)*bytes
    end
    return total
end

"""
    refreshsweep(ds::DeviceSweep, lsys, bnm, w, sensitivity,
        sensitivityworkspace)

The sweep `ds`, which an earlier call built for a system of the structure
of `lsys` (see [`LinearizedReuse`](@ref)), made the sweep of `lsys` at the
signal frequencies `w`: its batch's assembly coefficients, pump mode
offsets and right-hand side `bnm` rewritten, its stamps and sensitivity
contraction built for `lsys`, the stamps they replace given back, and its
factorization set to factorize anew from the kept plan or analysis, as a
fresh sweep's first batch does. `ds` is not used afterwards; when this throws,
its own stamps are still held, for [`releasesweep!`](@ref) to give back.
"""
function refreshsweep(ds::DeviceSweep, lsys::HBLinearizedSystem, bnm, w,
    sensitivity, sensitivityworkspace::Integer)
    refreshfrequencysweep!(ds.batch.plan, lsys)
    fillsources!(ds.batch.B0, bnm, ds.backend)
    isnothing(ds.factorization[]) || _cudss_sweeprestart!(ds.factorization[])
    # the stamps built for `lsys` replace the kept ones, which are given
    # back once these exist; when they cannot be made the kept ones stay
    # for the caller to give back with the rest
    stamps = devicestamps(lsys, ds.nb, ds.backend)
    contraction = try
        isnothing(sensitivity) ? nothing :
            plandevicesensitivity(sensitivity, size(bnm, 2), ds.nb,
                lsys.wpumpmodes, ds.backend; workspace = sensitivityworkspace)
    catch
        releasestamps!(stamps)
        rethrow()
    end
    releasestamps!(sweepstamps(ds))
    return DeviceSweep(ds.backend, ds.nb, length(w), collect(Float64, w),
        collect(Float64, lsys.wpumpmodes), ds.wshost, ds.wsdev, ds.fwd,
        ds.adj, ds.fstage, ds.astage, ds.batch, stamps...,
        ds.factorization, ds.solverkwargs, Ref(0), contraction, ds.factorbytes,
        stampbytes(lsys, ds.nb), Ref{Any}(nothing), Ref(RefinementInfo()),
        Tuple{Float64,Float64}[])
end

"""
    releasesweep!(ds::DeviceSweep)

Return the device memory of a finished sweep at once rather than when the
collector finds it ([`releasearray!`](@ref)): the factors, values,
solutions and right-hand side of its batch, the staging of its
solutions, the frequencies of its batch, its stamps and their providers,
its sensitivity contraction, and its factorization. What the caller
handed it, the system and its right-hand sides, stays the caller's. The
next solve or sweep sizes itself against the free memory
([`freememory`](@ref)), which memory the collector has not yet found would
shrink. `ds` is not used afterwards.
"""
function releasesweep!(ds::DeviceSweep)
    releasematched!(ds)
    return releaseparts!(ds.batch, ds.sensitivity, ds.wsdev, ds.fstage,
        ds.astage, sweepstamps(ds), ds.factorization[])
end

# the factorization with matching of a sweep and its arrays given back, the
# next system to need one analyzing its own
function releasematched!(ds::DeviceSweep)
    m = ds.matched[]
    isnothing(m) && return nothing
    ds.matched[] = nothing
    isnothing(m.factorization) || _cudss_release!(m.factorization)
    releasearrays!((m.nzval, m.X, m.B, m.original, m.berr, m.berrmax, m.xnorm))
    return nothing
end

# the arrays a sweep owns, `nothing` for a part not built: its batch's (the
# directions' solutions are the batch's or the blocks'), its contraction's,
# its frequencies on the backend, its staging's and its stamps'
ownedarrays(batch, contraction, wsdev, fstage, astage, stamps) =
    (batch, contraction, wsdev, stagearrays(fstage), stagearrays(astage),
        stamps)

# give back the parts a sweep owns and its factorization, `nothing` for
# one not built
function releaseparts!(batch, contraction, wsdev, fstage, astage, stamps,
    factorization)
    releasearrays!(ownedarrays(batch, contraction, wsdev, fstage, astage,
        stamps))
    isnothing(factorization) || _cudss_release!(factorization)
    return nothing
end

# the device bytes a sweep holds, which giving it back frees: its arrays,
# by their sizes, and cuDSS's estimate of the memory its factorization
# keeps (not the peak of a factorization, which `persystem` is sized by)
function heldbytes(ds::DeviceSweep)
    bytes = Ref(0)
    foreacharray(x -> (bytes[] += sizeof(x)), ownedarrays(ds.batch,
        ds.sensitivity, ds.wsdev, ds.fstage, ds.astage, sweepstamps(ds)))
    f = ds.factorization[]
    return bytes[] + (isnothing(f) ? 0 : _cudss_sweepheldbytes(f))
end

# the bytes of a sweep's factorization as `factorbytes` gives them: its
# structured factors' from the schedule they hold, a delayed plan's
# included, and cuDSS's as the sweep was sized by
heldfactorbytes(ds::DeviceSweep) = ds.factorization[] isa StructuredSweep ?
    factorbytes(ds.factorization[], ds.nb) : ds.factorbytes

# the stamps of a sweep, in the order `devicestamps` returns them
sweepstamps(ds::DeviceSweep) = (ds.scatstamps, ds.providers, ds.fdstamps)

# `f` on each array a part of a sweep holds on the backend, through its
# named tuples, its assembly plan and equilibration, and the plans and
# stamps, whose methods name the arrays that are their own
foreacharray(f, x) = nothing
foreacharray(f, x::AbstractArray{<:Number}) = (f(x); nothing)
function foreacharray(f, x::Union{Tuple,NamedTuple,AbstractVector{<:AbstractArray}})
    for y in x
        foreacharray(f, y)
    end
end
function foreacharray(f, x::AbstractDict)
    for y in values(x)
        foreacharray(f, y)
    end
end
foreacharray(f, p::FrequencySweepPlan) =
    foreacharray(f, (p.colof, p.cst, p.kinvL, p.kG, p.kC, p.wpump))
# the row pointers are the batch's, given back with it
foreacharray(f, e::SweepEquilibration) =
    foreacharray(f, (e.order, e.segptr, e.rowscale, e.scale))
releasearrays!(x) = foreacharray(releasearray!, x)
# the staging's arrays on the backend; the rows it gathers are the caller's
# and its host copy stays on the host
stagearrays(stage) = isnothing(stage) ? () : (stage.rowsd, stage.gathered)

# the uniform batch of the sparse device factorization path: its sweep
# plan, pattern, values, right hand side and equilibration, the solutions
# of the directions `forward` and `adjoint` describe, `nothing` for one
# which is not solved, and the structured plan of its systems
# (`sweepstructure`), `nothing` for cuDSS's
function devicebatch(lsys, backend, bnm::AbstractMatrix, nb::Int, forward,
    adjoint, structure = nothing)
    T = Complex{Float64}
    n = size(lsys.Asparse, 1)
    nrhs = size(bnm, 2)
    plan, rowptr, colind, colindhost = planfrequencysweep(lsys, backend)
    nzval = KernelAbstractions.allocate(backend, T, nnz(lsys.Asparse), nb)
    B = KernelAbstractions.allocate(backend, T, n, nrhs, nb)
    # the unscaled right-hand side, from which each solve writes every
    # system's own scaled one into `B`
    B0 = fillsources!(KernelAbstractions.allocate(backend, T, n, nrhs), bnm,
        backend)
    # the backward error of each row of each system's solves, and of each
    # system, and the largest magnitude of each solution
    berr = KernelAbstractions.allocate(backend, Float64, n, nb)
    berrmax = KernelAbstractions.allocate(backend, Float64, nb)
    xnorm = KernelAbstractions.allocate(backend, Float64, nrhs*nb)
    return (plan = plan, rowptr = rowptr, colind = colind, nzval = nzval,
        B = B, B0 = B0, berr = berr, berrmax = berrmax, xnorm = xnorm,
        equil = planequilibration(rowptr, colindhost, n, nb, backend),
        X = sweepsolutions(forward, backend, T, n, nrhs, nb),
        Xadj = sweepsolutions(adjoint, backend, T, n, nrhs, nb), structured = structure)
end

# The unscaled right-hand sides `bnm` written into `B0` on `backend`: a
# dense matrix copied, and the sparse port sources (`portsources`), an
# entry or two a column, scattered into zeros there, so that the dense
# matrix of the sweep's right-hand sides is never formed on the host
fillsources!(B0, bnm::AbstractMatrix, backend) = copyto!(B0, bnm)
function fillsources!(B0, bnm::SparseMatrixCSC, backend)
    fill!(B0, zero(eltype(B0)))
    rows, cols, vals = findnz(bnm)
    isempty(vals) && return B0
    # on a device the entries and their slots are copies, given back once
    # the kernel has run; the host adopts them (`tobackend`)
    values = tobackend(backend, convert(Vector{eltype(B0)}, vals))
    slots = tobackend(backend, rows .+ (cols .- 1) .* size(bnm, 1))
    # into `B0` as a vector, so that the kernel is the one the sweep's
    # coefficients compiled; the vector shares `B0`'s memory, and is given
    # back with the copies, or it would hold that memory past the sweep's
    # release until collected
    target = vec(B0)
    foreachitem!(scattercoefficientitem!, scattercoefficientkernel!,
        backend, length(vals), target, values, slots)
    KernelAbstractions.synchronize(backend)
    backend isa CPU || foreach(releasearray!, (target, values, slots))
    return B0
end

# the solutions of a direction the batch solves, none for `nothing`
sweepsolutions(spec, backend, T, n, nrhs, nb) = isnothing(spec) ? nothing :
    fill!(KernelAbstractions.allocate(backend, T, n, nrhs, nb), zero(T))

# The batch of a sweep of `F` frequencies in batches of at most `nb`
# systems: the fewest batches, as equal as they can be. A short final
# batch repeats its last frequency (`loadfrequencies!`), whose systems
# cost as much as any, so equal batches waste least.
evenbatch(F::Integer, nb::Integer) = cld(F, cld(F, clamp(nb, 1, F)))

# The `n` systems of a uniform batch in consecutive chunks of at most
# `UNIFORMBATCHLIMIT`, the fewest chunks, as equal as they can be
# (`evenbatch`)
function uniformchunks(n::Integer)
    n > 0 || return UnitRange{Int}[]
    b = evenbatch(n, UNIFORMBATCHLIMIT)
    return [first:min(first + b - 1, n) for first in 1:b:n]
end

# the factorization of a batch: its structured factors
# ([`StructuredSweep`](@ref)), or cuDSS's, analyzed, with the options
# `kwargs`, which refines every solve by `DEVICEREFINESTEPS` steps unless
# they say otherwise, its solutions bound to whichever direction is
# solved, the shape it reads from them being the same
cudssbatch(b, kwargs) = isnothing(b.structured) ? _cudss_sweep(b.rowptr, b.colind, b.nzval,
    something(b.X, b.Xadj), b.B; (; refinesteps = DEVICEREFINESTEPS, kwargs...)...) :
    structuredsweep(b, KernelAbstractions.get_backend(b.nzval))

# The staging for one direction. A whole batch is brought back at once and
# read from host memory afterwards, so reading a solution does not touch
# the device and any number of workers may do it at once.
#
# Gathering only the named rows pays while they are a small part of the
# solution, below `gatherfraction` of its rows; past that the whole
# solution is staged instead. A circuit whose loss is spread along the line
# reaches this, since its noise ports touch almost every node.
function devicestage(spec, n::Int, nrhs::Int, nb::Int, backend)
    T = Complex{Float64}
    rows = stagerows(spec, n)
    full = isempty(rows)
    return (full = full, rows = rows,
        rowsd = tobackend(backend, copy(rows)),
        gathered = KernelAbstractions.allocate(backend, T,
            max(length(rows), 1), nrhs, nb),
        host = Array{T}(undef, full ? n : length(rows), nrhs, nb))
end

# the rows a direction gathers of each solution, none when the whole
# solution is staged
stagerows(spec, n::Integer; gatherfraction::Real = 1/4) =
    spec.full || length(spec.rows) >= gatherfraction*n ? Int[] : spec.rows

# the frequencies of the batch beginning at `lo`, padded with the last real
# one so every system of a short final batch is well posed
function loadfrequencies!(ds::DeviceSweep, lo::Int)
    hi = min(lo + ds.nb - 1, ds.F)
    k = hi - lo + 1
    @inbounds for j in 1:ds.nb
        ds.wshost[j] = ds.w[j <= k ? lo + j - 1 : hi]
    end
    copyto!(ds.wsdev, ds.wshost)
    return hi
end

# the staging of a solved direction: its whole solutions, or the rows of
# them it gathers, which a stage that is not whole always has
function stagebatch!(ds::DeviceSweep, b, stage)
    if stage.full
        copyto!(stage.host, b.X)
    else
        gatherportrows!(stage.gathered, b.X, stage.rowsd, ds.backend)
        copyto!(stage.host, stage.gathered)
    end
    return nothing
end

# the sparse device factorization path: the batch is assembled,
# equilibrated, analyzed on the first batch unless the sizing analyzed it,
# and factorized once, and each direction asked for is solved on that
# factorization, the forward one as the transpose of the batch, and
# cuDSS's device-side error information checked. Every solve of the batch
# takes `DEVICEREFINESTEPS` steps of refinement, without a measurement
# between them, and the backward error of every solve of the first `count`
# systems, the batch's own frequencies, is then measured once
# (`backwarderrors!`), one wait for the device a direction; a system with
# a solve above `backwardtol` is solved again on its own factorization
# with matching and refined there (`resolvematched!`); the solutions are
# then returned to the unscaled unknowns and staged.
function runbatch!(ds::DeviceSweep, count::Integer = ds.nb;
    backwardtol::Real = sweepacceptance())
    b = ds.batch
    assemblesweep!(b.nzval, b.plan, ds.wsdev)
    isnothing(ds.scatstamps) ||
        applyscatteringstamps!(b.nzval, ds.scatstamps)
    isnothing(ds.fdstamps) || applyfrequencydependent!(b.nzval, ds.fdstamps,
        b.plan.wpump, ds.wsdev)
    equilibrate!(b.nzval, b.equil, ds.backend)
    if isnothing(ds.factorization[])
        ds.factorization[] = cudssbatch(b, ds.solverkwargs)
    end
    S = ds.factorization[]
    # the structured factors' first batch of the sweep matches the plan's
    # row blocks to its first system, then delays the blocks whose pivots
    # it replaced
    iszero(ds.batchlo[]) && (S = matchsweep!(ds, S))
    _cudss_sweeprefactorize!(S)
    iszero(ds.batchlo[]) && (S = delaysweep!(ds, S, count))
    directions = sweepdirections(ds)
    # the backward error of each system's solves, a vector per direction
    errors = map(BatchDirectionSolve(b, S, ds.backend), directions)
    # the batch's results are taken only without a device-side error
    _cudss_sweepcheck(S)
    failed = [k for k in 1:count if any(e -> !(e[k] <= backwardtol), errors)]
    isempty(failed) || resolvematched!(ds, failed, errors; backwardtol)
    for d in directions
        unscalesolution!(d.X, b.equil, ds.backend; transposed = d.transposed)
        stagebatch!(ds, d, d.stage)
    end
    return nothing
end

# the solves of a direction of the batch `b` on the factors `S`, each
# refined by `DEVICEREFINESTEPS` steps inside the solve, and the backward
# error of each system's, measured once, with the rows which read only the
# rounding of zero judged by row
struct BatchDirectionSolve{B, F, K} <: Function
    b::B
    S::F
    backend::K
end
function (f::BatchDirectionSolve)(d)
    b = f.b
    scalerighthandside!(b.B, b.B0, b.equil, f.backend; transposed = d.transposed)
    _cudss_sweepapply!(f.S, d.X, b.B; transposed = d.transposed)
    return backwarderrors!(b.berr, b.berrmax, b.xnorm, b.nzval, b.rowptr, b.colind,
        b.equil, b.plan.colof, d.X, b.B, f.backend; transposed = d.transposed)
end

"""
    refinesolves!(S, X, B, measure, shape, backend; transposed,
        backwardtol = sweepacceptance(), steps = BLOCKREFINESTEPS)

The backward errors of the solutions `X` of one system's factors `S`, in
the recovery of a sweep's system ([`resolvematched!`](@ref)), judged and
refined as the host judges a checked solve (`refinedsolve!`):
`measure(; level)` returns the error of each system, or of each
right-hand side, with the rows which read only the rounding of zero
within `level` judged by row ([`backwarderrors!`](@ref)), the
componentwise error at `level = 0`. Factors which take a step of
refinement against the residual of the stored values (`sweeprefine!`),
the structured ones, are measured by the componentwise error, and the
solutions above `backwardtol` refined while each step at least halves
their error, the correction added to those solutions alone (`shape` is
that of a mask of the errors which broadcasts over `X`); a step which
fails to halve an error is the last of its solution, which is left as
that step made it. The solutions still above `backwardtol` are then
judged, and refined on by the same rule, with the rows which read only
the rounding of zero by row, at most `steps` steps in all. cuDSS's
factors take their refinement inside their solves (`refinesteps`), and
are judged so at once.
"""
function refinesolves!(S, X, B, measure, shape, backend;
    transposed::Bool, backwardtol::Real = sweepacceptance(),
    steps::Integer = BLOCKREFINESTEPS)
    refines(S) || return measure()
    errors = measure(; level = 0)
    all(<=(backwardtol), errors) && return errors
    remaining = steps
    for level in (0, nothing)
        # the measure of this pass: componentwise, then with its floor
        judged() = isnothing(level) ? measure() : measure(; level)
        isnothing(level) && (errors = judged())
        active = [!(e <= backwardtol) && isfinite(e) for e in errors]
        while remaining > 0 && any(active)
            remaining -= 1
            mask = tobackend(backend, reshape(Float64.(active), shape))
            try
                sweeprefine!(S, X, B, mask; transposed)
            finally
                releasearrays!((mask,))
            end
            new = judged()
            for k in eachindex(errors)
                active[k] || continue
                halved = new[k] <= errors[k]/2
                errors[k] = new[k]
                active[k] = halved && !(new[k] <= backwardtol)
            end
        end
        all(<=(backwardtol), errors) && break
    end
    return errors
end
# whether the factors `S` take a step of refinement of their own
# (`sweeprefine!`)
refines(S) = false

# the directions a sweep solves, each its solutions, whether it is the
# transpose of the batch, and its staging
sweepdirections(ds::DeviceSweep) = ((isnothing(ds.fwd) ? () :
    ((X = ds.fwd.X, transposed = true, stage = ds.fstage),))...,
    (isnothing(ds.adj) ? () :
    ((X = ds.adj.X, transposed = false, stage = ds.astage),))...)

"""
    resolvematched!(ds::DeviceSweep, systems, errors;
        backwardtol = sweepacceptance())

Solve again the `systems` of the batch whose solves missed `backwardtol`,
each on its own factorization with a matching of its own values (the
structured factors of a plan made from them, or cuDSS's with
[`SWEEPMATCHING`](@ref)), in
the directions whose backward error, in
`errors`, a vector of the systems' errors per direction of
`sweepdirections`, missed it. A right-hand side which still misses it
after the structured factors with matching is solved by cuDSS's
factorization with matching of the system, when CUDA.jl's CUDSS
extension is loaded ([`cudssloaded`](@ref)). Each right-hand side of
such a direction keeps the batch's solution when it met `backwardtol`,
and otherwise the solution with the smallest backward error among those
tried, written over the batch's, still in its scaled unknowns; the
directions which met it are not solved again. A right-hand side which no
factorization brought within `backwardtol` has no solution: its solution
is set to `NaN`, so that every output read from it is `NaN`.

The batch pivots within the blocks of its fixed ordering: the structured
factors within their node blocks, with the matching made once a sweep, a
uniform cuDSS batch without matching, which cuDSS does not support for
one. The structured plan delays the node blocks whose pivots the first
batch replaced, as the block of a node joined only by perfectly coupled
inductors needs, to the end of its order ([`delaysweep!`](@ref)). A system whose ordering
puts a zero or tiny entry on the diagonal with its pivot outside the
block at its own frequency, or whose frozen matching no longer suits its
values, has that pivot replaced or grown, and refinement need not recover
from it. The matching permutes and scales the system ahead of the
factorization so that its diagonal holds large entries, and the plan of
the single system delays its failed blocks as the sweep's does; the
structured factors still pivot within the node blocks of their nested
dissection, and a pivot which needs a row from another node block is
replaced there too, which cuDSS's elimination with matching avoids. The single
system is analyzed for each system which needs it, the matching chosen
from that system's values: cuDSS's analysis is made again, and the
structured plan is made again where the system's matching differs from
the plan's and refactorized otherwise, with the blocks whose pivots its
factors replaced delayed (`delaymatched!`); its solves are
refined while each step at least halves their error and measured by
right-hand side (`refinesolves!`). Its arrays, one system's
beside the batch's, are held until the sweep ends, and its factors until
the next system replaces them, within the budget the batch was sized by
(`sweepbytes`). cuDSS's factorization behind the structured factors is
analyzed for each system which needs it, on that system's arrays, and
given back once its solves are measured. A system whose returned
solutions still miss `backwardtol` is recorded with its frequency and the
largest backward error among them, for the sweep to warn of, and the
count of systems checked and of those it brought within the tolerance
in the sweep's [`RefinementInfo`](@ref).
"""
function resolvematched!(ds::DeviceSweep, systems, errors;
    backwardtol::Real = sweepacceptance())
    b = ds.batch
    n, nrhs = size(b.B, 1), size(b.B, 2)
    directions = sweepdirections(ds)
    # the solution of system `k` at right-hand side `r`, in a batch of one
    # or of the sweep's
    at(slot, r) = (slot - 1)*n*nrhs + (r - 1)*n + 1
    for k in systems
        matched = matchedsystem!(ds, k)
        _cudss_sweeprefactorize!(matched.factorization)
        m = delaymatched!(ds, matched)
        # cuDSS's factorization behind the structured factors, made at the
        # first solve which needs it
        lastresort = nothing
        worst = 0.0
        try
            for (d, e) in zip(directions, errors)
                if e[k] <= backwardtol
                    worst = max(worst, e[k])
                    continue
                end
                scalerighthandside!(m.B, b.B0, b.equil, ds.backend;
                    transposed = d.transposed, first = k)
                copyto!(m.original, 1, d.X, at(k, 1), n*nrhs)
                columnerrors(X; kwargs...) = backwarderrors!(m.berr, m.berrmax, m.xnorm,
                    m.nzval, b.rowptr, b.colind, b.equil, b.plan.colof, X, m.B,
                    ds.backend; transposed = d.transposed, columnwise = true, kwargs...)
                best = columnerrors(m.original)
                improve!(m.factorization, m, d, best, k; transposed = d.transposed,
                    columnerrors, at, backwardtol)
                if !all(<=(backwardtol), best) && !isnothing(b.structured) && cudssloaded()
                    if isnothing(lastresort)
                        lastresort = cudssmatched(b.rowptr, b.colind, m.nzval, m.X, m.B, ds.solverkwargs)
                        _cudss_sweeprefactorize!(lastresort)
                    end
                    improve!(lastresort, m, d, best, k; transposed = d.transposed,
                        columnerrors, at, backwardtol)
                end
                for r in 1:nrhs
                    best[r] <= backwardtol ||
                        fill!(view(vec(d.X), at(k, r):at(k, r) + n - 1), NaN)
                end
                worst = max(worst, maximum(best))
            end
        finally
            isnothing(lastresort) || _cudss_release!(lastresort)
        end
        resolved = worst <= backwardtol
        ds.record[] = mergerefinement(ds.record[],
            RefinementInfo(checked = 1, recovered = 1, unresolved = !resolved))
        resolved || push!(ds.unresolved, (ds.wshost[k], worst))
    end
    return nothing
end

# the solves of the matched system `m`'s right-hand sides on the
# factorization `F`, written over the solution of system `k` in the
# direction `d` at each right-hand side which missed `backwardtol` and
# whose backward error they reduce, `best` the errors of those kept
function improve!(F, m, d, best, k; transposed::Bool, columnerrors, at, backwardtol)
    n = size(m.X, 1)
    _cudss_sweepapply!(F, m.X, m.B; transposed)
    _cudss_sweepcheck(F)
    trial = refinesolves!(F, m.X, m.B, (; kwargs...) -> columnerrors(m.X; kwargs...),
        (1, size(m.X, 2), 1), KernelAbstractions.get_backend(m.X); transposed,
        backwardtol)
    for r in eachindex(best)
        # a smaller error, or a finite one where the kept is not
        if !(best[r] <= backwardtol) && isless(trial[r], best[r])
            copyto!(d.X, at(k, r), m.X, at(1, r), n)
            best[r] = trial[r]
        end
    end
    return best
end

# the system of a sweep factorized with matching, with the values of system
# `k` of its batch: a batch of one, with its solutions, right-hand side, a
# copy of the batch's solutions it is compared with and the backward
# errors of each row and right-hand side, its arrays made at the first
# system to need it and kept; its factorization analyzed with matching
# from the system's own values. cuDSS's is analyzed again for each system;
# the structured factors are planned again where the system's matching
# (`systemmatching`) differs from the plan's, and refactorized on the plan
# otherwise, a plan of the same inputs being the same plan, the sweep's
# delayed blocks and those `delaymatched!` added for the systems before.
function matchedsystem!(ds::DeviceSweep, k::Integer)
    b = ds.batch
    n, nz = size(b.B, 1), size(b.nzval, 1)
    nrhs = size(b.B, 2)
    if isnothing(ds.matched[])
        nzval = X = B = original = berr = berrmax = xnorm = nothing
        try
            nzval = similar(b.nzval, nz, 1)
            X = similar(b.B, n, nrhs, 1)
            B = similar(b.B, n, nrhs, 1)
            original = similar(b.B, n, nrhs, 1)
            berr = similar(b.berr, n, nrhs)
            berrmax = similar(b.berrmax, nrhs)
            xnorm = similar(b.xnorm, nrhs)
        catch
            releasearrays!((nzval, X, B, original, berr, berrmax, xnorm))
            rethrow()
        end
        ds.matched[] = (factorization = nothing, roworder = nothing, delayed = Int[],
            nodeorder = Int[], levels = Vector{Int}[], nzval = nzval, X = X, B = B, original = original, berr = berr, berrmax = berrmax,
            xnorm = xnorm)
    end
    m = ds.matched[]
    copyto!(m.nzval, 1, b.nzval, (k - 1)*nz + 1, nz)
    if isnothing(b.structured)
        isnothing(m.factorization) || _cudss_release!(m.factorization)
        ds.matched[] = merge(m, (; factorization = nothing))
        F = cudssmatched(b.rowptr, b.colind, m.nzval, m.X, m.B, ds.solverkwargs)
        ds.matched[] = merge(m, (; factorization = F))
    else
        roworder = systemmatching(b, m.nzval)
        if roworder != m.roworder
            isnothing(m.factorization) || _cudss_release!(m.factorization)
            ds.matched[] = merge(m, (; factorization = nothing))
            delayed = copy(b.structured.delayed)
            plan = matchedplan(b.structured, roworder, delayed)
            F = structuredmatched(b, m.nzval, m.B, ds.backend, plan)
            ds.matched[] = merge(m, (; factorization = F, roworder, delayed,
                nodeorder = plan.nodeorder, levels = plan.levels))
        end
    end
    return ds.matched[]
end

# The node blocks whose pivots the matched system `m`'s structured factors
# replaced, those of the first level of its plan where any was
# (`sweepfailedsteps`), delayed to the end of the order of its
# plan, and the factors planned again, of the same matching, and
# refactorized, at most `rounds` times, as the sweep's first batch delays
# its own (`delaysweep!`); within the memory budget, and the factors kept
# where a plan exceeds it. cuDSS's factorization pivots across the nodes
# and is returned as it is.
function delaymatched!(ds::DeviceSweep, m; rounds::Integer = StructuredLU.DELAYROUNDS)
    m.factorization isa StructuredSweep || return m
    b = ds.batch
    for _ in 1:rounds
        F = m.factorization.factors
        blocks = unique!(m.nodeorder[sweepfailedsteps(F, m.levels, 1)])
        delayed = vcat(filter(x -> !(x in blocks), m.delayed), blocks)
        (isempty(blocks) || delayed == m.delayed) && break
        plan = matchedplan(b.structured, m.roworder, delayed)
        schedule = StructuredLU.sweepschedule(b.structured.pattern, b.structured.input,
            b.structured.layout, plan)
        old, new = schedulebytes(F.schedule, F.nrhs), schedulebytes(schedule, F.nrhs)
        new.fixed + new.system - old.fixed - old.system <= memorybudget(ds.backend) || break
        _cudss_release!(m.factorization)
        ds.matched[] = m = merge(m, (; factorization = nothing))
        S = structuredsweep(b, m.nzval, m.B, schedule, ds.backend; refinesteps = SWEEPRECOVERYSTEPS)
        ds.matched[] = m = merge(m, (; factorization = S, delayed, nodeorder = plan.nodeorder,
            levels = plan.levels))
        _cudss_sweeprefactorize!(S)
    end
    return m
end

# the cuDSS factorization of one system of a sweep, a batch of one, with
# the options `kwargs` and matching, analyzed from the values it holds
cudssmatched(rowptr, colind, nzval, X, B, kwargs) = _cudss_sweep(rowptr,
    colind, nzval, X, B; (; refinesteps = DEVICEREFINESTEPS, kwargs...,
    matching_alg = SWEEPMATCHING)...)

"""
    solvebatch!(ds::DeviceSweep, lo::Integer)

Solve the batch of frequencies beginning at index `lo` on the device and
stage its solutions on the host. This is the only verb which touches the
device; once it has returned, the batch's frequencies can be read by as
many workers as the host path uses through [`forwardsolution!`](@ref) and
[`adjointsolution!`](@ref), because reading a solution touches staged host
memory and nothing else.
"""
function solvebatch!(ds::DeviceSweep, lo::Integer)
    hi = loadfrequencies!(ds, Int(lo))
    k = hi - lo + 1
    if !isnothing(ds.scatstamps)
        if isnothing(ds.providers)
            stagescatteringstamps!(ds.scatstamps, ds.w, lo, k, ds.wpumpmodes)
        else
            stagedeviceproviders!(ds.scatstamps.values, ds.providers, ds.w,
                lo, k)
        end
    end
    isnothing(ds.fdstamps) || stagefrequencydependent!(ds.fdstamps, ds.w, lo,
        k, ds.wpumpmodes)
    runbatch!(ds, k)
    isnothing(ds.sensitivity) ||
        contractsensitivities!(ds.sensitivity, ds.fwd.X, ds.adj.X, ds.wsdev,
            ds.w, lo, k)
    ds.batchlo[] = lo
    return nothing
end

# the slot of frequency `i` in the staged batch
function batchslot(ds::DeviceSweep, i::Integer)
    s = i - ds.batchlo[] + 1
    (1 <= s <= ds.nb) || throw(ArgumentError(
        lazy"frequency $(i) is not in the batch beginning at $(ds.batchlo[])."))
    return s
end

function fillsolution!(phin, ds::DeviceSweep, stage, i::Integer, rows)
    s = batchslot(ds, i)
    if stage.full
        copyto!(phin, view(stage.host, :, :, s))
    else
        fillrows!(phin, stage.host, s, isnothing(rows) || isempty(rows) ? stage.rows : rows)
    end
    return phin
end
# down the rows for each right hand side in turn, which reads the staged
# block contiguously
function fillrows!(phin, host, s, rows)
    @inbounds for k in axes(phin, 2)
        for (r, row) in enumerate(rows)
            phin[row, k] = host[r, k, s]
        end
    end
    return phin
end

"""
    forwardsolution!(phin, ds::DeviceSweep, i::Integer, rows = nothing)
    adjointsolution!(phin, ds::DeviceSweep, i::Integer, rows = nothing)

Fill `phin` with the forward or adjoint solution of frequency `i` of the
batch staged by the last [`solvebatch!`](@ref): the whole solution when the
direction was staged in full, otherwise only its gathered rows, into the
rows of `phin` they are, or, when `rows` is given and not empty, into
`rows`, one for each gathered row (see `compactsolutions`). The form [`hblinsolve_inner!`](@ref) takes as
`presolved` and `presolvedadjoint`.
"""
forwardsolution!(phin, ds::DeviceSweep, i::Integer, rows = nothing) =
    fillsolution!(phin, ds, ds.fstage, i, rows)

"""
    adjointsolution!(phin, ds::DeviceSweep, i::Integer, rows = nothing)

The adjoint counterpart of [`forwardsolution!`](@ref).
"""
adjointsolution!(phin, ds::DeviceSweep, i::Integer, rows = nothing) =
    fillsolution!(phin, ds, ds.astage, i, rows)

# The layout of the workers' solutions of a sweep: where neither direction
# is staged whole they hold the staged rows alone, `nrows` of them, the rows
# either direction stages, with the gathered rows of each direction among
# them (`forward`, `adjoint`, empty for one not solved), and `keys`, the
# node indices renumbered so that a solution read through them at a node
# the rows hold reads the same entry of the rows alone, a node outside them
# zero, which no read takes. The staged rows are the whole mode blocks of
# their nodes (`portsolutionrows`), the ports' among them. Where a direction
# is staged whole the solutions are the whole state, `n` rows read through
# `nodeindices`, each direction's rows its own (empty). One type either way,
# so that the sweep's outputs compile once.
function compactsolutions(ds::DeviceSweep, nodeindices::Matrix{Int}, portindices,
    Nmodes::Integer, n::Integer)
    stages = (ds.fstage, ds.astage)
    any(st -> !isnothing(st) && st.full, stages) && return (keys = nodeindices,
        forward = Int[], adjoint = Int[], nrows = Int(n))
    rows = sort!(union((st.rows for st in stages if !isnothing(st))...))
    position(r) = searchsortedfirst(rows, r)
    keys = zeros(Int, size(nodeindices))
    for (q, key) in pairs(nodeindices)
        if key == 1
            keys[q] = 1
        else
            p = position((key - 2)*Nmodes + 1)
            # a node is held whole or not at all
            p + Nmodes - 1 <= length(rows) && rows[p] == (key - 2)*Nmodes + 1 &&
                rows[p + Nmodes - 1] == (key - 1)*Nmodes &&
                (keys[q] = (p - 1) ÷ Nmodes + 2)
        end
    end
    for c in portindices, t in 1:2
        nodeindices[t, c] == 1 || !iszero(keys[t, c]) || throw(ArgumentError(
            "the staged rows of the sweep must hold the nodes of its ports."))
    end
    held(st) = isnothing(st) ? Int[] : [position(r) for r in st.rows]
    return (keys = keys, forward = held(ds.fstage), adjoint = held(ds.astage),
        nrows = length(rows))
end

"""
    AdjointPortResponses(bnm, portindices, nodeindices, Nmodes, stage)

The port responses of the forward solutions of a sweep, read from the
adjoint ones, so that a sweep which solves the transposed system for its
noise need not also solve the system itself.

The right-hand side of each port mode `r` is its source current `s_r` on
the port's branch, `b_r = s_r*d_r`, where `d_r` is the incidence through
which [`calcportvoltage`](@ref) reads the port's branch flux (see
[`portsources`](@ref) and [`calcsourcecurrent`](@ref)). With `A*x_j = b_j`
and `transpose(A)*z_r = b_r`, the branch flux of port mode `r` in the
forward solution of column `j` is

    transpose(d_r)*x_j = transpose(z_r)*b_j/s_r,

and `b_j` is zero outside the port rows, so the port rows of the adjoint
solutions give every port's response to every drive: one small product per
frequency in place of a solve of the forward direction. The result differs
from the forward solve's in rounding only.

[`adjointportflux!`](@ref) writes those branch fluxes as a matrix with a
row per port mode, which [`calcoutputwaves!`](@ref) reads through `keys`,
the node indices with port `i` between node `i + 1` and ground, so that
port's mode `j` is the row `(i - 1)*Nmodes + j`.

# Fields
- `rows`: the positions of the port rows in what `stage`, the staging of
    the adjoint direction (see [`devicesolutions`](@ref)), holds of each
    solution: the rows it gathers, or the whole solution.
- `portrows`: the rows of the solution where `bnm` is not zero.
- `sources`: `bnm` at those rows.
- `inverse`: the inverse of each port mode's own source current.
- `keys`: the node indices through which the outputs read the branch
    fluxes.
"""
struct AdjointPortResponses
    rows::Vector{Int}
    portrows::Vector{Int}
    sources::Matrix{ComplexF64}
    inverse::Vector{ComplexF64}
    keys::Matrix{Int}
end

function AdjointPortResponses(bnm::AbstractMatrix, portindices, nodeindices,
    Nmodes::Integer, stage)
    portrows = findall(r -> any(!iszero, view(bnm, r, :)), axes(bnm, 1))
    positions = stage.full ? portrows :
        [searchsortedfirst(stage.rows, r) for r in portrows]
    stage.full || (all(<=(length(stage.rows)), positions) &&
        stage.rows[positions] == portrows) || throw(ArgumentError(
        "the staged rows of the adjoint direction must hold the port rows."))
    inverse = inv.(portsourcecurrents(bnm, portindices, nodeindices, Nmodes))
    keys = copy(nodeindices)
    for (i, p) in enumerate(portindices)
        keys[1, p] = i + 1
        keys[2, p] = 1
    end
    return AdjointPortResponses(positions, portrows,
        Matrix{ComplexF64}(bnm[portrows, :]), inverse, keys)
end

"""
    adjointportflux!(flux, z, ds::DeviceSweep, i::Integer,
        ap::AdjointPortResponses)

Write into `flux` the branch flux of every port mode (the rows) in the
forward solution of every drive (the columns) at frequency `i` of the
staged batch, from its adjoint solutions (see [`AdjointPortResponses`](@ref)),
and return `(flux, ap.keys)`, the solution and node indices
[`calcoutputwaves!`](@ref) reads them through. `z` receives the port rows
of the adjoint solutions.
"""
function adjointportflux!(flux::AbstractMatrix, z::AbstractMatrix,
    ds::DeviceSweep, i::Integer, ap::AdjointPortResponses)
    s = batchslot(ds, i)
    host = ds.astage.host
    @inbounds for k in axes(z, 2)
        for (r, row) in enumerate(ap.rows)
            z[r, k] = host[row, k, s]
        end
    end
    return portfluxes!(flux, z, ap)
end

# the branch fluxes of the port modes in the forward solutions, read from
# the adjoint solutions `phin` of a sweep on the host (see
# `AdjointPortResponses`, whose `ap.rows` are then the solution's rows)
function adjointportflux!(flux::AbstractMatrix, z::AbstractMatrix,
    phin::AbstractMatrix, ap::AdjointPortResponses)
    @inbounds for k in axes(z, 2)
        for (r, row) in enumerate(ap.rows)
            z[r, k] = phin[row, k]
        end
    end
    return portfluxes!(flux, z, ap)
end

# the branch fluxes of the port modes from the port rows `z` of the adjoint
# solutions, and the node indices they are read through
function portfluxes!(flux::AbstractMatrix, z::AbstractMatrix, ap::AdjointPortResponses)
    mul!(flux, transpose(z), ap.sources)
    flux .*= ap.inverse
    return flux, ap.keys
end

"""
    sensitivitycontractions(ds::DeviceSweep, i::Integer)

The contractions of the scattering parameter sensitivity stamps at
frequency `i` of the staged batch, as [`contractsensitivities!`](@ref)
formed them on the device, a matrix of port modes per stamp: the form
[`hblinsolve_inner!`](@ref) takes as `presolvedsensitivity`.
"""
sensitivitycontractions(ds::DeviceSweep, i::Integer) =
    view(ds.sensitivity.host, :, :, :, batchslot(ds, i))

"""
    stagedtable!(table, ds::DeviceSweep, i::Integer)

Fill `table` with the values of the frequency dependent functions at the
modes of frequency `i` of the batch staged by the last
[`solvebatch!`](@ref), a row per function and a column per mode, as
[`stagefrequencydependent!`](@ref) evaluated them for its assembly. The
form [`hblinsolve_inner!`](@ref) takes as `presolvedtable`.
"""
function stagedtable!(table::Matrix{ComplexF64}, ds::DeviceSweep, i::Integer)
    n = length(table)
    copyto!(table, 1, ds.fdstamps.host, (batchslot(ds, i) - 1)*n + 1, n)
    return table
end
