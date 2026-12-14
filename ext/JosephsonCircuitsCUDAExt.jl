"""
    JosephsonCircuitsCUDAExt

Package extension loaded with `using CUDA`. It supplies six things: the
real transform plans, through CUFFT, which the residual and the matrix-free
Jacobian-vector and Hessian-vector products of
[`JosephsonCircuits.HBSystem`](@ref) need on a CUDA device; the complex in
place transform plans of the transient's windowed I/Q measurement
(`transientiqfftplans`); the device's free memory, which the automatic
choices of preconditioner and linearized factorization are sized against,
and the release of a device array to the memory pool (`releasearray!`);
the solve of the transient's batched LU by one block of threads per
condition or by several (`staticsolvelaunch!`); the kernels and the vendor
calls of the device structured factors (`JosephsonCircuits.StructuredLU`);
and the period map's dense eigensolve, cuSOLVER's `geev` with the left
vectors it needs checked (see `mapspectrum!`).

Everything else on that path is device generic: the linear maps around the
pointwise time domain nonlinearity are KernelAbstractions kernels of
`NonlinearTermPlan`, the pointwise and normalization steps are broadcasts,
the transform is a batched real transform over all but the last dimension,
which is the layout CUFFT batches over, and the Jacobian assembly is a
KernelAbstractions kernel per stored entry. The pump preconditioner's
structured factors (`StructuredFactorization`) run here, on CUDA.jl
alone; the direct solves and the linearized sweep need a device sparse
factorization (see `CUDSSFactorization` and the CUDSS extension).

"""
module JosephsonCircuitsCUDAExt

using CUDA
using CUDA.CUFFT
using KernelAbstractions
import LinearAlgebra
import JosephsonCircuits: fftplans, freememory, releasearray!,
    transientiqfftplans, mapspectrum!, staticsolvelaunch!, staticfactorlaunch!,
    registerrows, levelprocessors, awaitdevice, readlater!, awaitread, readhandle, pinnedhost
using JosephsonCircuits: StaticBatchFactor, STATICWARP, STATICSOLVETHREADS, STATICLUGROUP, staticprograms, staticpivot!,
    staticinverse, staticpanelroom, csubmul, cmuladd, cmul, staticfactorprogram
using JosephsonCircuits: eigenvector, LEVELPANELROWS, LEVELPANELTILE
using Base.Cartesian: @nexprs

# Real transform plans on the device with the same dimensions, direction
# and normalization convention as the FFTW plans of the CPU backend: the
# transform runs over all but the last dimension, the inverse is the
# unnormalized backward transform, and the caller scales the forward one by
# `1/prod(size(td)[1:end-1])`.
function fftplans(fd::AbstractArray{Complex{T}}, td::AbstractArray{T},
    stepsperperiod::Int, backend::CUDABackend) where T
    dims = 1:length(size(fd))-1
    irfftplan = CUFFT.plan_brfft(fd, stepsperperiod, dims)
    rfftplan = CUFFT.plan_rfft(td, dims)
    return irfftplan, rfftplan
end


# the device's free memory and what CUDA.jl's memory pool holds without an
# array in it, which an allocation takes before the device's: the pool keeps
# what a solve or a sweep released
function freememory(::CUDABackend)
    free = Int(CUDA.free_memory())
    reserved, used = CUDA.cached_memory(), CUDA.used_memory()
    (ismissing(reserved) || ismissing(used)) && return free
    return free + max(Int(reserved) - Int(used), 0)
end
releasearray!(x::CuArray) = CUDA.unsafe_free!(x)
# a device allocation failure, which an attempt of the automatic full
# Jacobian falls back from, and the memory such an attempt dropped given
# back: collected, and the pool's returned to the device, where cuDSS
# allocates outside it
import JosephsonCircuits: isoutofmemory, reclaimmemory!, trimmemorypool!
isoutofmemory(::CUDA.OutOfGPUMemoryError) = true
reclaimmemory!(::CUDABackend) = (GC.gc(true); CUDA.reclaim(); nothing)
# the pool's cache returned to the device, the task's library handles kept
trimmemorypool!(::CUDABackend) = (CUDA.reclaim(CUDA.RECLAIM_GC); nothing)
# the current context, which names the device and is the one CUDA.jl's
# arrays and cuDSS's state are made in
import JosephsonCircuits: deviceidentity
deviceidentity(::CUDABackend) = CUDA.context()

# the complex in place plans of the transient's windowed I/Q measurement
transientiqfftplans(work, ::CUDABackend) = (CUFFT.plan_fft!(work), CUFFT.plan_bfft!(work))

# the real transform along the times of the noise's kept bath columns
import JosephsonCircuits: binrfft
binrfft(kept::CuArray{Float64,3}, ::CUDABackend) = CUFFT.rfft(kept, 2)

# the shift-invert of the stability pencil: the shifted pencil factorized
# in place by cuSOLVER's getrf, refused where a pivot is within
# `pivotrtol` of the largest, its solve `X` against `B`, and the
# eigenvalues and right vectors of `X` by cuSOLVER's geev, which works on
# a copy
import JosephsonCircuits: pencileigen
function pencileigen(M::CuMatrix{ComplexF64}, B::CuMatrix{ComplexF64}, pivotrtol::Float64, ::CUDABackend)
    F, ipiv, info = CUDA.CUSOLVER.getrf!(M)
    pivots = abs.(view(F, LinearAlgebra.diagind(F)))
    info == 0 && minimum(pivots) > pivotrtol*maximum(pivots) || return nothing
    X = CUDA.CUSOLVER.getrs!('N', F, ipiv, copy(B))
    values, _, vectors = CUDA.CUSOLVER.Xgeev!('N', 'V', copy(X))
    return (; values, vectors, X)
end

# The multipliers of the balanced period map `M` on the device (see
# `JosephsonCircuits.mapspectrum!`), which it leaves as it is: cuSOLVER's
# geev of every right vector of the map (cuSOLVER's geev forms no left
# vectors), and the left vectors of the chosen ones in two rungs, both on
# the device. The first takes them from the inverse of the right vectors,
# by one factorization: the row of a real multiplier's column is its left
# vector, and the rows of a complex pair's two columns hold the first's
# left vector as LAPACK holds it, twice over. That holds a left vector to
# working accuracy only where the right vectors are well conditioned
# together, which a defective block anywhere in the map undoes. The
# second, taken from the first call whose vectors fail onwards, is a geev
# of every right vector of the transpose, whose conjugates are the map's
# left vectors (see `transposedleft`). Each left vector is checked against
# its backward error, its residual in the map's transpose at the
# multiplier it belongs to over the map's 1-norm and its own norm, which
# must be within `tolerance`, `n` eps,
# that of a backward stable vector; where the second rung's are not,
# `vectors` gives nothing and the map is refused (see `mapeigen!`). The
# residuals are device reductions, of which the host reads one number per
# vector, and `rung` records the last rung taken, `:inverse` or
# `:transpose`. It gives no Hessenberg form of the map.
function mapspectrum!(M::Matrix{Float64}, ilo::Int, ihi::Int, ::CUDABackend;
        tolerance::Float64 = size(M, 1)*eps())
    n = size(M, 1)
    B = CuArray(M)
    W, _, V = CUDA.CUSOLVER.Xgeev!('N', 'V', copy(B))
    values = Array(W)
    wi = imag.(values)
    norm1 = LinearAlgebra.opnorm(M, 1)
    factors, transposed = Ref{Any}(nothing), Ref{Any}(nothing)
    rung = Ref(:inverse)
    function vectors(ks)
        firsts = sort!(unique!([wi[k] < 0 ? k - 1 : k for k in ks]))
        at, columns, lead, c = Pair{Int,Int}[], Int[], Int[], 1
        for k in firsts
            push!(at, k => c); push!(columns, k); push!(lead, c)
            wi[k] == 0 || (push!(at, k + 1 => c + 1); push!(columns, k + 1))
            c += wi[k] == 0 ? 1 : 2
        end
        L = nothing
        if rung[] == :inverse
            if isnothing(factors[])
                F, ipiv, info = CUDA.CUSOLVER.getrf!(copy(V))
                factors[] = info == 0 ? (F, ipiv) : false
            end
            if factors[] !== false
                F, ipiv = factors[]
                E = zeros(n, length(columns))
                for (j, k) in enumerate(columns)
                    E[k, j] = 1.0
                end
                L = CUDA.CUSOLVER.getrs!('T', F, ipiv, CuArray(E))
                backwardstable(B, L, values[firsts], columns, lead, wi, tolerance*norm1) || (L = nothing)
            end
            isnothing(L) && (rung[] = :transpose)
        end
        if isnothing(L)
            isnothing(transposed[]) && (transposed[] = CUDA.CUSOLVER.Xgeev!('N', 'V', permutedims(B)))
            paired = transposedleft(transposed[], V, values, firsts, columns, at, wi, tolerance*norm1)
            isnothing(paired) && return nothing
            L, own = paired
            backwardstable(B, L, own, columns, lead, wi, tolerance*norm1) || return nothing
        end
        return Array(V[:, columns]), Array(L), at
    end
    return values, vectors, nothing, rung
end

# whether each left vector, of the multiplier `mus[i]`, at the column
# `lead[i]` of `L`, which holds `columns`' vectors as LAPACK holds them,
# has a residual in the map's transpose `B'` within `bound` of its norm
function backwardstable(B, L, mus, columns, lead, wi, bound)
    local_wi = [wi[k] for k in columns]
    image = complexcolumns(transpose(B)*L, lead, local_wi)
    U = complexcolumns(L, lead, local_wi)
    shifts = CuArray(conj.(mus))
    errors = Array(vec(sqrt.(sum(abs2, image .- transpose(shifts) .* U; dims = 1)) ./ sqrt.(sum(abs2, U; dims = 1))))
    return all(e -> e <= bound, errors)
end

# The left vectors of the multipliers `firsts` of the map, as LAPACK holds
# them at the columns `at` gives, from the transpose's geev `(Wt, _, Vt)`,
# whose vectors are their conjugates; `V` the map's right vectors. The two
# geevs order the multipliers each its own way, and a defective block's,
# perturbed apart by roundoff, are not told apart by value: a multiplier
# takes, among the transpose's of its kind (real, or the first of a pair)
# within `window` of the one nearest it, the vector whose cosine with its
# right vector, `|y' x|`, is the largest. A defective block's left and
# right vectors are nearly orthogonal whichever is taken, and its
# multipliers' bounds are then their own size, as on the host. Returns
# the left vectors and the transpose's multipliers they belong to, which
# their backward errors are taken at: a defective block's multipliers
# differ between the two runs by far more than eps.
function transposedleft((Wt, _, Vt), V, values, firsts, columns, at, wi, window)
    tvalues = Array(Wt)
    twi = imag.(tvalues)
    X = complexcolumns(V, firsts, wi)
    partner = zeros(Int, length(firsts))
    for (i, k) in enumerate(firsts)
        pool = filter(j -> wi[k] == 0 ? twi[j] == 0 : twi[j] > 0, eachindex(tvalues))
        isempty(pool) && return nothing
        d0 = minimum(j -> abs(tvalues[j] - values[k]), pool)
        near = filter(j -> abs(tvalues[j] - values[k]) <= d0 + window, pool)
        if length(near) == 1
            partner[i] = only(near)
        else
            Y = complexcolumns(Vt, near, twi)
            cosines = Array(vec(abs.(transpose(Y)*view(X, :, i:i)) ./ sqrt.(sum(abs2, Y; dims = 1))'))
            partner[i] = near[argmax(cosines)]
        end
    end
    # the conjugates, a pair's real and imaginary parts side by side
    Y = conj.(complexcolumns(Vt, partner, twi))
    L = CUDA.zeros(Float64, size(V, 1), length(columns))
    for (i, k) in enumerate(firsts)
        j = last(at[findfirst(p -> first(p) == k, at)])
        L[:, j] .= real.(view(Y, :, i))
        wi[k] == 0 || (L[:, j + 1] .= imag.(view(Y, :, i)))
    end
    return L, tvalues[partner]
end

# The complex vectors of the eigenvalues `ks` from the columns of `X` held
# as LAPACK holds them (see `JosephsonCircuits.eigenvector`), with `wi`
# the eigenvalues' imaginary parts, the columns in the order of `ks`.
function complexcolumns(X::CuMatrix{Float64}, ks::Vector{Int}, wi::Vector{Float64})
    re = [wi[k] < 0 ? k - 1 : k for k in ks]
    im = [wi[k] > 0 ? k + 1 : wi[k] < 0 ? k : k for k in ks]
    sgn = [wi[k] > 0 ? 1.0 : wi[k] < 0 ? -1.0 : 0.0 for k in ks]
    return complex.(X[:, CuArray(re)], X[:, CuArray(im)] .* transpose(CuArray(sgn)))
end

# The solve of the transient's batched LU on a CUDA device, by the
# programs of `staticprograms`: a block of threads per right-hand side
# (`nrhs` a condition) where the route takes one block, else, in one
# cooperative launch, the parts' blocks of each right-hand side, which take
# the top's steps between grid barriers (see `staticsplitcuda!`). A block
# reads its rows' permuted right-hand sides into the work vector, takes the
# levels of its forward substitution's parts, the sums of its segments
# into `partial`, the levels of the top, those of its backward
# substitution, and writes its rows' solutions permuted out. A level sums
# each row's entries outside its block by its lanes, each lane from the
# row's value (the first) or zero less its products in order, by fused
# multiply-adds, the partial sums then added by shuffles; a top row first
# adds its segments' sums in order. Each thread reads its row of the next
# level, all but the values the level writes, before the level's barrier.
# A level holding blocks writes its blocks' rows' sums to the scratch, at
# their places in the level, and then takes each of those rows from its
# block's inverse against the scratch; the backward substitution scales a
# row outside the blocks by its inverted pivot. The narrow levels are taken
# by the first warp alone, with warp barriers between them. The lanes of a
# row are the plan's, so that every route, number of threads and share of
# the top sums each row alike. The work vector is in shared memory where
# one block takes a right-hand side and the device's opt-in limit holds it
# with the scratch, the scratch alone where it fits. With `transform`, the
# stage transform of the Lobatto IIIA step is taken in the same launches:
# the complex right hand side `tinv11 r_1 + tinv12 r_2` of the real stage
# pair `r` into the work vector, and the real pair `2 Re(t_i z)` out into
# `d` (see `batchtransform!`). A condition whose entry of `skip` is
# nonzero is not solved, its solution left as it was: the blocks of a
# right-hand side return at once, the parts' blocks take the grid barriers
# alone.
# The limit is the device's the launch runs on, `limit` queried from it
# at each launch.
solvelimit(device::CuDevice = CUDA.device()) =
    CUDA.attribute(device, CUDA.DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK_OPTIN)

# the registers a thread of the solve's kernel may hold, so that a block of
# `STATICSOLVETHREADS` threads fits an SM's register file
const STATICSOLVEREGISTERS = 128
# the entries a block of `STATICSOLVETHREADS` threads sums, as the rows of
# a substitution sum theirs, in the time of a grid barrier of a cooperative
# launch of a block per multiprocessor, by which the split solve's top
# weighs its steps' barriers (see `staticsteps!`): a barrier takes about a
# microsecond, and a block sums about an entry a nanosecond where its
# double precision products bound it, more where they do not, so that a
# barrier weighs more there and the top's levels are taken alone more often
const STATICBARRIER = 1024
# the most dense blocks the factorization takes into shared memory together
const STATICFACTORGROUP = 64

# A solve's route for a number of right-hand sides (see `solveroute!`):
# its programs' tables, and its steps where it splits, its blocks per
# right-hand side and their threads, the blocks' scratch and the segments'
# sums.
struct SolveRoute{T}
    columns::Int
    tables::Tuple
    blocks::Int
    threads::Int
    scratch::CuMatrix{T}
    partial::CuMatrix{T}
end

# the task's stream polled until its work is done, yielding to the
# session's other tasks (see `awaitdevice`)
function awaitdevice(::CUDABackend)
    s = CUDA.stream()
    while !CUDA.isdone(s)
        yield()
    end
    return nothing
end

# A read the host awaits later (see `readlater!`): the copy into a
# page-locked host array without waiting, its place in the task's stream
# marked by an event, which the host polls, yielding as `awaitdevice` does.
readhandle(::CUDABackend) = CuEvent(CUDA.EVENT_DISABLE_TIMING)
pinnedhost(::CUDABackend, a::Array) = CUDA.pin(a)
function readlater!(e::CuEvent, host::Array{T}, dev::CuArray{T}) where {T}
    s = CUDA.stream()
    GC.@preserve host dev unsafe_copyto!(pointer(host), pointer(dev), length(dev); stream = s, async = true)
    CUDA.record(e, s)
    return nothing
end
function awaitread(e::CuEvent)
    while !CUDA.isdone(e)
        yield()
    end
    return nothing
end

# The factorization of the conditions `conds`, by one block of
# `STATICLUGROUP` threads each or, where the plan has parts and the device
# launches cooperatively, by the parts' blocks of each condition in one
# cooperative launch, as many as fill the multiprocessors the conditions
# leave (at most the plan's parts, see `splitblocks` and
# `staticfactorprogram`): a column's updates are dense work, which the
# blocks share level by level, so more blocks shorten every level while
# the top's few levels end in grid barriers. Every route takes each
# entry's updates in the order of the host's factorization and by the same
# fused multiply-adds (`csubmul`, `cmul`), in the factors or in shared
# memory, so the factors are the host's bit for bit on any of them. The
# entries of shared memory of the route taken are returned: the blocks
# they hold leave the factorization inverted (see `sharedblocks!`).
function staticfactorlaunch!(::CUDABackend, bf::StaticBatchFactor, nconds::Int)
    routes = bf.factorroutes isa Dict ? bf.factorroutes : (bf.factorroutes = Dict{Int, Any}())
    route = get!(() -> factorroute(bf, nconds), routes, nconds)
    launchfactor(bf, nconds, route)
    return route[2]
end

# the blocks per condition a split route of `conditions` conditions takes
# at most: as many as fill the device's multiprocessors, at most the plan's
# parts, or none where the plan has no parts or the device does not launch
# cooperatively
function splitblocks(plan, conditions::Int)
    device = CUDA.device()
    plan.parts >= 2 && CUDA.attribute(device, CUDA.DEVICE_ATTRIBUTE_COOPERATIVE_LAUNCH) == 1 || return 0
    return min(Int(levelprocessors(CUDABackend())) ÷ conditions, plan.parts)
end

# `kernel` allowed `shmem` bytes of dynamic shared memory where they and
# its static shared memory exceed the 48 KiB a block takes without
# opting in
function sharedoptin!(kernel, shmem::Int)
    shmem + CUDA.memory(kernel).shared > 48*1024 &&
        (CUDA.attributes(kernel.fun)[CUDA.FUNC_ATTRIBUTE_MAX_DYNAMIC_SHARED_SIZE_BYTES] = shmem)
    return kernel
end

# the route of `nconds` conditions: the split program of at most `ctas`
# blocks per condition where it takes two or more, else one block each,
# with the entries of its shared memory (see `factorroom`)
function factorroute(bf::StaticBatchFactor, nconds::Int; ctas::Int = splitblocks(bf.plan, nconds))
    plan = bf.plan
    T = eltype(bf.lu)
    if ctas >= 2
        F = staticfactorprogram(plan, ctas)
        if F.nb >= 2
            room = factorroom(plan, T, ((F.ablocks, F.abptr), (F.tblocks, F.tbptr)),
                Iterators.flatten((zip(F.ashift, F.alen, F.apairs),
                    zip(Iterators.repeated(trailing_zeros(STATICWARP)), F.tlen, F.tpairs))))
            return (merge(map(a -> a isa AbstractArray ? CuArray(a) : a, F), (; ctas)), room)
        end
    end
    flane, flen, fpairs = Array(bf.device.flane), Array(bf.device.flen), Array(bf.device.fpairs)
    return (nothing, factorroom(plan, T, ((plan.lblocks, plan.lblockptr),), zip(flane, flen, fpairs)))
end

# The entries of type `T` of the shared memory of a route's factorization:
# the most one of its lists of dense blocks takes together (see
# `factorblocks!`, `staticpanelroom`), each list `blocks[ptr[l]:ptr[l + 1] - 1]`,
# or one of its runs of columns (see `cachedcolumns!`), the lanes, the
# longest column and the most pairs of one of each in `columns`, at most
# what the device's limit holds beside the kernels' table of a group's
# blocks.
function factorroom(plan, ::Type{T}, lists, columns) where {T}
    W = STATICLUGROUP ÷ STATICWARP
    most = 0
    for (shift, len, pairs) in columns
        most = max(most, (STATICLUGROUP >> Int(shift))*columnroom(T, Int(len), Int(pairs), 1 << Int(shift)))
    end
    most = cld(most, sizeof(T))
    for (blocks, ptr) in lists, l in 1:length(ptr) - 1
        need, widest = 0, 0
        for k in Int(ptr[l]):Int(ptr[l + 1]) - 1
            j = Int(plan.bstart[Int(blocks[k])])
            s = Int(plan.bstop[Int(blocks[k])]) - j
            need += staticpanelroom(s, Int(plan.colptr[j + 1]) - Int(plan.diag[j])) - W*s
            widest = max(widest, s)
        end
        most = max(most, need + W*widest)
    end
    return min(most, (solvelimit() - 4*STATICFACTORGROUP*sizeof(Int32)) ÷ sizeof(T))
end

# the factorization by a route: one block per condition (program
# `nothing`), or the split program `F`'s blocks per condition in one
# cooperative launch, with `room` entries of shared memory
function launchfactor(bf::StaticBatchFactor, nconds::Int, (F, room))
    shmem = room*sizeof(eltype(bf.lu))
    if isnothing(F)
        args = (bf.lu, bf.dinv, bf.linv, bf.uinv, bf.status, bf.values, bf.conds, bf.device, Int32(bf.plan.nlevels),
            Int32(room))
        kernel = @cuda launch = false staticfactorcuda!(args...)
        sharedoptin!(kernel, shmem)
        kernel(args...; threads = STATICLUGROUP, blocks = nconds, shmem)
    else
        args = (bf.lu, bf.dinv, bf.linv, bf.uinv, bf.status, bf.values, bf.conds, bf.device, F, Int32(bf.plan.nlevels),
            Int32(room))
        kernel = @cuda launch = false staticsplitfactorcuda!(args...)
        sharedoptin!(kernel, shmem)
        kernel(args...; threads = STATICLUGROUP, blocks = (F.nb, nconds), cooperative = true, shmem)
    end
    return nothing
end

# One block per condition: the values scattered into the factors, then
# level by level the level's columns (see `factorcolumns!`, at the level's
# lanes `flane`, see `staticcolumnlanes`), a barrier, and its dense
# blocks (see `factorblocks!`, `room` entries of shared memory, the
# inverses of those it holds into `linv` and `uinv`). A failed pivot is
# stored as its column in `status`.
function staticfactorcuda!(lu, dinv, linv, uinv, status, vals, conds, P, nlevels::Int32, room::Int32)
    g, t, G = blockIdx().x, Int(threadIdx().x), Int(blockDim().x)
    c = @inbounds Int(conds[g])
    sh = CuDynamicSharedArray(eltype(lu), Int(room))
    geo = CuStaticSharedArray(Int32, (4, STATICFACTORGROUP))
    clearfactors!(lu, c, t, G)
    sync_threads()
    placevalues!(lu, vals, P, c, t, G)
    sync_threads()
    for level in 1:Int(nlevels)
        shift = @inbounds Int(P.flane[level])
        columns!(lu, dinv, status, P, P.cols, @inbounds(Int(P.levels[level])), @inbounds(Int(P.levels[level + 1])),
            shift, 0, 1, G >> shift, t, G, c, sh, @inbounds(Int(P.flen[level])), @inbounds(Int(P.fpairs[level])))
        sync_threads()
        factorblocks!(lu, dinv, status, P, P.lblocks, @inbounds(Int(P.lblockptr[level])),
            @inbounds(Int(P.lblockptr[level + 1])) - 1, 1, t, G, c, sh, geo, linv, uinv)
    end
    return nothing
end

# The split factorization, block `blockIdx().x` of the `nb` of condition
# `blockIdx().y`: its share of the values scattered, a grid barrier; level
# by level its parts' columns and their dense blocks (program `F`), a grid
# barrier; then level by level the top's columns over every block's lanes
# and a grid barrier, and the top's dense blocks, dealt to the blocks in
# turn, and a grid barrier. The dense blocks take `room` entries of shared
# memory (see `factorblocks!`), the inverses of those it holds into `linv`
# and `uinv`.
function staticsplitfactorcuda!(lu, dinv, linv, uinv, status, vals, conds, P, F, nlevels::Int32, room::Int32)
    b, nb = Int(blockIdx().x), Int(gridDim().x)
    t, G = Int(threadIdx().x), Int(blockDim().x)
    c = @inbounds Int(conds[blockIdx().y])
    sh = CuDynamicSharedArray(eltype(lu), Int(room))
    geo = CuStaticSharedArray(Int32, (4, STATICFACTORGROUP))
    grid = CUDA.CG.this_grid()
    clearfactors!(lu, c, (b - 1)*G + t, nb*G)
    CUDA.CG.sync(grid)
    placevalues!(lu, vals, P, c, (b - 1)*G + t, nb*G)
    CUDA.CG.sync(grid)
    for level in 1:Int(nlevels)
        a = (level - 1)*nb + b
        columns!(lu, dinv, status, P, F.acols, @inbounds(Int(F.aptr[a])), @inbounds(Int(F.aptr[a + 1])),
            @inbounds(Int(F.ashift[a])), 0, 1, G >> @inbounds(Int(F.ashift[a])), t, G, c, sh, @inbounds(Int(F.alen[a])),
            @inbounds(Int(F.apairs[a])))
        sync_threads()
        factorblocks!(lu, dinv, status, P, F.ablocks, @inbounds(Int(F.abptr[a])), @inbounds(Int(F.abptr[a + 1])) - 1, 1,
            t, G, c, sh, geo, linv, uinv)
    end
    CUDA.CG.sync(grid)
    for level in 1:Int(nlevels)
        k0, k1 = @inbounds Int(F.tptr[level]), Int(F.tptr[level + 1])
        if k1 > k0
            shift = trailing_zeros(STATICWARP)
            columns!(lu, dinv, status, P, F.tcols, k0, k1, shift, b - 1, nb, nb*(G >> shift), t, G, c, sh,
                @inbounds(Int(F.tlen[level])), @inbounds(Int(F.tpairs[level])))
            CUDA.CG.sync(grid)
        end
        lb0, lb1 = @inbounds Int(F.tbptr[level]), Int(F.tbptr[level + 1]) - 1
        if lb1 >= lb0
            factorblocks!(lu, dinv, status, P, F.tblocks, lb0 + b - 1, lb1, nb, t, G, c, sh, geo, linv, uinv)
            CUDA.CG.sync(grid)
        end
    end
    return nothing
end

# the factors of condition `c` cleared, slot `s` from `t` by `step`
@inline function clearfactors!(lu, c::Int, t::Int, step::Int)
    @inbounds begin
        s = t
        while s <= size(lu, 1)
            lu[s, c] = zero(eltype(lu))
            s += step
        end
    end
    return nothing
end

# condition `c`'s values placed in its factors, value `e` from `t` by `step`
@inline function placevalues!(lu, vals, P, c::Int, t::Int, step::Int)
    @inbounds begin
        e = t
        while e <= length(P.amap)
            lu[Int(P.amap[e]), c] = vals[e, c]
            e += step
        end
    end
    return nothing
end

# The columns `cols[k0:k1 - 1]` of condition `c` (see `factorcolumns!`), in
# the shared memory `sh` where each group of lanes of the block's `G`
# threads has room for a column of `len` slots and `pairs` pairs (see
# `cachedcolumns!`), else in the factors.
@inline function columns!(lu, dinv, status, P, cols, k0::Int, k1::Int, shift::Int, slot0::Int, spread::Int,
        slots::Int, t::Int, G::Int, c::Int, sh, len::Int, pairs::Int)
    if (G >> shift)*columnroom(eltype(sh), len, pairs, 1 << shift) <= length(sh)*sizeof(eltype(sh))
        cachedcolumns!(lu, dinv, status, P, cols, k0, k1, shift, slot0, spread, slots, t, c, sh, len, pairs)
    else
        factorcolumns!(lu, dinv, status, P, cols, k0, k1, shift, slot0, spread, slots, t, c)
    end
    return nothing
end

# the pairs' sources a lane holds in flight (see `cachedcolumns!`), and
# the multipliers of a pair a lane stages (three, as `applypair!` unrolls)
const STATICSTAGES = 4
const STATICSTAGED = 3

# the bytes of shared memory a group of `L` lanes takes for a column of
# `len` slots of type `T`, the offsets of its `pairs` pairs and the stages
# of its lanes' sources (see `cachedcolumns!`)
@inline columnroom(::Type{T}, len::Int, pairs::Int, L::Int) where {T} =
    len*sizeof(T) + 16*pairs + STATICSTAGES*STATICSTAGED*L*(sizeof(T) + 4)

# The columns `cols[k0:k1 - 1]` as `factorcolumns!` deals them, each held
# in the shared memory `sh` while it takes its updates, its group's room
# (see `columnroom`) from `q` rooms in: the column and its pairs' offsets
# loaded; its pairs applied there in order, each lane's sources of a pair
# (its first `STATICSTAGED` multipliers and their targets) staged in
# shared memory `STATICSTAGES - 1` pairs ahead by asynchronous copies (see
# `stagepair!`); a plain column's pivot inverted by every lane of its group
# and its column of L scaled; and the column stored.
@inline function cachedcolumns!(lu, dinv, status, P, cols, k0::Int, k1::Int, shift::Int, slot0::Int, spread::Int,
        slots::Int, t::Int, c::Int, sh, len::Int, pairs::Int)
    @inbounds begin
        T = eltype(sh)
        L = 1 << shift
        q, l = (t - 1) >> shift, (t - 1) & (L - 1)
        mask = ((UInt32(1) << L) - UInt32(1)) << (((t - 1) & (STATICWARP - 1)) & ~(L - 1))
        room = columnroom(T, len, pairs, L)
        words = CuDynamicSharedArray(Int32, length(sh)*sizeof(T) ÷ 4)
        # the group's pairs' offsets, four each, from `o + 1` of `words`; the
        # lane's staged multipliers from `v + 1` of `sh` and their targets
        # from `w + 1` of `words`, stage after stage
        o = (q*room + len*sizeof(T)) ÷ 4
        v = (q*room + len*sizeof(T) + 16*pairs) ÷ sizeof(T) + l*STATICSTAGES*STATICSTAGED
        w = (q*room + len*sizeof(T) + 16*pairs + STATICSTAGES*STATICSTAGED*L*sizeof(T)) ÷ 4 +
            l*STATICSTAGES*STATICSTAGED
        idx = k0 + slot0 + q*spread
        while idx < k1
            j = Int(cols[idx])
            b = Int(P.blockof[j])
            c0, c1 = Int(P.colptr[j]), Int(P.colptr[j + 1])
            # the column's slot `s` at `base + s` of `sh`
            base = q*room ÷ sizeof(T) + 1 - c0
            s = c0 + l
            while s < c1
                sh[base + s] = lu[s, c]
                s += L
            end
            p0 = Int(P.pairptr[j])
            n = Int(P.pairptr[j + 1]) - p0 - (b == 0 ? 0 : j - Int(P.bstart[b]))
            k = l
            while k < n
                words[o + 4k + 1] = base + P.pairslot[p0 + k]
                words[o + 4k + 2] = P.pairtarget[p0 + k]
                words[o + 4k + 3] = P.pairfirst[p0 + k]
                words[o + 4k + 4] = P.paircount[p0 + k]
                k += L
            end
            L > 1 && sync_warp(mask)
            for k in 0:STATICSTAGES - 2
                stagepair!(sh, words, lu, P, o, v, w, k, n, l, L, c)
            end
            for k in 0:n - 1
                stagewait()
                stagepair!(sh, words, lu, P, o, v, w, k + STATICSTAGES - 1, n, l, L, c)
                applypair!(sh, words, base, lu, P, o, v, w, k, l, L, c)
                L > 1 && sync_warp(mask)
            end
            if b == 0
                inv, good = staticinverse(sh[base + Int(P.diag[j])], P.pivotbound[j])
                if l == 0
                    good || (status[c] = Int32(j))
                    dinv[j, c] = inv
                end
                s = Int(P.diag[j]) + 1 + l
                while s < c1
                    sh[base + s] = cmul(sh[base + s], inv)
                    s += L
                end
                L > 1 && sync_warp(mask)
            end
            s = c0 + l
            while s < c1
                lu[s, c] = sh[base + s]
                s += L
            end
            L > 1 && sync_warp(mask)
            idx += slots
        end
    end
    return nothing
end

# Lane `l`'s sources of the column's pair `k` (its offsets from `o + 4k +
# 1` of `words`) staged at stage `k mod STATICSTAGES`: its multipliers
# `L`-th apart from its first, up to `STATICSTAGED`, from condition `c`'s
# factors into `sh` from `v + 1`, and their targets into `words` from
# `w + 1`, by asynchronous copies where the device has them, and the copies
# committed as one group, empty past the column's `n` pairs.
@inline function stagepair!(sh, words, lu, P, o::Int, v::Int, w::Int, k::Int, n::Int, l::Int, L::Int, c::Int)
    @inbounds if k < n
        off, first, count = Int(words[o + 4k + 2]), Int(words[o + 4k + 3]), Int(words[o + 4k + 4])
        r = (k % STATICSTAGES)*STATICSTAGED
        for i in 0:STATICSTAGED - 1
            m = l + i*L
            m < count || break
            stagecopy!(sh, v + r + i + 1, lu, (c - 1)*size(lu, 1) + first + m)
            stagecopy!(words, w + r + i + 1, P.targets, off + m)
        end
    end
    stagecommit()
    return nothing
end

# the pair `k` applied to the column at `base` of `sh`, lane `l` of `L`, its
# staged sources and the rest read from the factors of condition `c`: its
# targets less their multipliers times its `u`, the staged targets' values
# all read before any is written, as a pair's targets are distinct
@inline function applypair!(sh, words, base::Int, lu, P, o::Int, v::Int, w::Int, k::Int, l::Int, L::Int, c::Int)
    @inbounds begin
        slot, off, first, count = Int(words[o + 4k + 1]), Int(words[o + 4k + 2]), Int(words[o + 4k + 3]),
            Int(words[o + 4k + 4])
        u = sh[slot]
        r = (k % STATICSTAGES)*STATICSTAGED
        z = zero(eltype(sh))
        @nexprs 3 i -> (live_i = l + (i - 1)*L < count)
        @nexprs 3 i -> (tg_i = live_i ? base + Int(words[w + r + i]) : 1)
        @nexprs 3 i -> (x_i = live_i ? sh[tg_i] : z)
        @nexprs 3 i -> (y_i = live_i ? sh[v + r + i] : z)
        @nexprs 3 i -> (live_i && (sh[tg_i] = csubmul(x_i, y_i, u)))
        m = l + STATICSTAGED*L
        while m < count
            tg = base + Int(P.targets[off + m])
            sh[tg] = csubmul(sh[tg], lu[first + m, c], u)
            m += L
        end
    end
    return nothing
end

# the entry `j` of the global array `src` copied to the entry `i` of the
# shared array `dst`, asynchronously on devices of compute capability 8.0
# and above (completed by `stagewait`), else at once
@inline function stagecopy!(dst::CuDeviceArray{T}, i::Int, src::CuDeviceArray{T}, j::Int) where {T}
    if CUDA.compute_capability().major >= 8 && sizeof(T) == 4
        ccall("llvm.nvvm.cp.async.ca.shared.global.4", llvmcall, Cvoid, (Core.LLVMPtr{T, 3}, Core.LLVMPtr{T, 1}),
            pointer(dst, i), pointer(src, j))
    elseif CUDA.compute_capability().major >= 8 && sizeof(T) == 8
        ccall("llvm.nvvm.cp.async.ca.shared.global.8", llvmcall, Cvoid, (Core.LLVMPtr{T, 3}, Core.LLVMPtr{T, 1}),
            pointer(dst, i), pointer(src, j))
    elseif CUDA.compute_capability().major >= 8 && sizeof(T) == 16
        ccall("llvm.nvvm.cp.async.ca.shared.global.16", llvmcall, Cvoid, (Core.LLVMPtr{T, 3}, Core.LLVMPtr{T, 1}),
            pointer(dst, i), pointer(src, j))
    else
        @inbounds dst[i] = src[j]
    end
    return nothing
end

# the copies a thread has issued since its last commit closed as a group
@inline function stagecommit()
    CUDA.compute_capability().major >= 8 && ccall("llvm.nvvm.cp.async.commit.group", llvmcall, Cvoid, ())
    return nothing
end

# the thread's groups of copies completed but the latest `STATICSTAGES - 2`
@inline function stagewait()
    CUDA.compute_capability().major >= 8 &&
        ccall("llvm.nvvm.cp.async.wait.group", llvmcall, Cvoid, (Int32,), Int32(STATICSTAGES - 2))
    return nothing
end

# The columns `cols[k0:k1 - 1]` of condition `c`, `2^shift` lanes each of
# one warp, dealt to the `slots` groups of lanes, this thread's group the
# block's `q = (t - 1) >> shift` taking the columns from `slot0 + q spread`
# every `slots`-th: each column's updates from outside
# its block, its pairs in order, each pair's targets shared by the lanes,
# which synchronize before the next pair reads its multiplier; a plain
# column's pivot by its first lane and its scaling by all.
@inline function factorcolumns!(lu, dinv, status, P, cols, k0::Int, k1::Int, shift::Int, slot0::Int, spread::Int,
        slots::Int, t::Int, c::Int)
    @inbounds begin
        L = 1 << shift
        q, l = (t - 1) >> shift, (t - 1) & (L - 1)
        mask = ((UInt32(1) << L) - UInt32(1)) << (((t - 1) & (STATICWARP - 1)) & ~(L - 1))
        idx = k0 + slot0 + q*spread
        while idx < k1
            j = Int(cols[idx])
            b = Int(P.blockof[j])
            p1 = Int(P.pairptr[j + 1]) - 1
            b == 0 || (p1 -= j - Int(P.bstart[b]))
            for p in Int(P.pairptr[j]):p1
                columnpair!(lu, P, p, l, L, c)
                L > 1 && sync_warp(mask)
            end
            if b == 0
                l == 0 && staticpivot!(dinv, status, lu, P, j, c)
                L > 1 && sync_warp(mask)
                inv = dinv[j, c]
                s2 = Int(P.diag[j]) + 1 + l
                while s2 < Int(P.colptr[j + 1])
                    lu[s2, c] = cmul(lu[s2, c], inv)
                    s2 += L
                end
            end
            idx += slots
        end
    end
    return nothing
end

# The dense blocks `blocks[lb0:stride:lb1]` of condition `c` by the
# block's `G` threads, each the panel of its `s` columns from its first
# row down, `m` rows: its own and the rows below it its columns share. In
# groups of consecutive blocks, at most `STATICFACTORGROUP`, which fit the
# shared memory `sh` together (see `staticpanelroom`), each group's panels
# loaded, factorized in lockstep, stored and their triangles inverted into
# `linv` and `uinv` (see `sharedblocks!`); a block which alone exceeds it
# in the factors (see `globalblock!`), its inverses left to
# `staticinvertkernel!`. A group's first columns, columns, rows and blocks
# in `geo`; a barrier after each.
@inline function factorblocks!(lu, dinv, status, P, blocks, lb0::Int, lb1::Int, stride::Int, t::Int, G::Int, c::Int,
        sh, geo, linv, uinv)
    W = G ÷ STATICWARP
    g0 = lb0
    while g0 <= lb1
        nload = min(STATICFACTORGROUP, (lb1 - g0) ÷ stride + 1)
        @inbounds if t <= nload
            b = Int(blocks[g0 + (t - 1)*stride])
            j0 = Int(P.bstart[b])
            geo[1, t] = j0
            geo[2, t] = Int(P.bstop[b]) - j0
            geo[3, t] = Int(P.colptr[j0 + 1]) - Int(P.diag[j0])
            geo[4, t] = b
        end
        sync_threads()
        used, steps, n = 0, 0, 0
        @inbounds while n < nload
            s = Int(geo[2, n + 1])
            need = staticpanelroom(s, Int(geo[3, n + 1])) - W*s
            used + need + W*max(steps, s) <= length(sh) || break
            n += 1
            used += need
            steps = max(steps, s)
        end
        if n == 0
            globalblock!(lu, dinv, status, P, @inbounds(Int(geo[1, 1])), @inbounds(Int(geo[2, 1])), t, G, c)
            n = 1
        else
            sharedblocks!(lu, dinv, status, P, n, steps, used, t, G, c, sh, geo, linv, uinv)
        end
        g0 += n*stride
    end
    return nothing
end

# The `n` blocks of `geo` in the shared memory `sh`, their panels one after
# another, their pivots' inverses after them and a column of scratch for
# each warp after those, from `used`: the panels loaded from condition
# `c`'s factors, each block's first pivot and its column of L (see
# `pivotcolumn!`), a barrier; then `steps - 1` steps in lockstep, at each
# the panels' later columns updated by the pivot's column, a warp a column,
# a lane every `STATICWARP`-th row, the warps the columns in turn from the
# block's pivot warp, which takes the next pivot and its column once it has
# updated it; a barrier after each. Then the panels stored and their
# triangles inverted (see `invertpanels!`), and a barrier.
@inline function sharedblocks!(lu, dinv, status, P, n::Int, steps::Int, used::Int, t::Int, G::Int, c::Int, sh, geo,
        linv, uinv)
    r, w, W = (t - 1) % STATICWARP, (t - 1) ÷ STATICWARP, G ÷ STATICWARP
    movepanels!(lu, P, n, r, w, W, c, sh, geo, Val(true))
    sync_threads()
    pbase = 0
    @inbounds for g in 1:n
        pbase += Int(geo[2, g])*Int(geo[3, g])
    end
    off, poff = 0, pbase
    @inbounds for g in 1:n
        j0, s, m = Int(geo[1, g]), Int(geo[2, g]), Int(geo[3, g])
        w == (g - 1) % W && pivotcolumn!(dinv, status, P, sh, off, poff, j0, 0, m, r, c)
        off += s*m
        poff += s
    end
    sync_threads()
    for k in 0:steps - 2
        off, poff = 0, pbase
        @inbounds for g in 1:n
            j0, s, m = Int(geo[1, g]), Int(geo[2, g]), Int(geo[3, g])
            q = k + 1 + mod(w - (g - 1), W)
            while q < s
                u = sh[off + q*m + k + 1]
                i = k + 1 + r
                while i < m
                    sh[off + q*m + i + 1] = csubmul(sh[off + q*m + i + 1], sh[off + k*m + i + 1], u)
                    i += STATICWARP
                end
                if q == k + 1
                    sync_warp()
                    pivotcolumn!(dinv, status, P, sh, off, poff, j0, q, m, r, c)
                end
                q += W
            end
            off += s*m
            poff += s
        end
        sync_threads()
    end
    movepanels!(lu, P, n, r, w, W, c, sh, geo, Val(false))
    invertpanels!(linv, uinv, P, n, pbase, used + w*steps, r, w, W, c, sh, geo)
    sync_threads()
    return nothing
end

# column `k` of a panel at `off` in the shared memory `sh`, `m` rows, by one
# warp, lane `r`: its pivot inverted by every lane (see `staticinverse`,
# its bound from the plan's arrays `P`) and stored by the first
# (column `j0 + k` of condition `c`, and at `poff + k` in `sh`), its entries
# below the pivot scaled
@inline function pivotcolumn!(dinv, status, P, sh, off::Int, poff::Int, j0::Int, k::Int, m::Int, r::Int, c::Int)
    @inbounds begin
        inv, good = staticinverse(sh[off + k*m + k + 1], P.pivotbound[j0 + k])
        if r == 0
            good || (status[c] = Int32(j0 + k))
            dinv[j0 + k, c] = inv
            sh[poff + k + 1] = inv
        end
        i = k + 1 + r
        while i < m
            sh[off + k*m + i + 1] = cmul(sh[off + k*m + i + 1], inv)
            i += STATICWARP
        end
    end
    return nothing
end

# The inverses of the triangles of the `n` blocks of `geo` into `linv` and
# `uinv` (condition `c`), as `staticinvertkernel!` forms them, from their
# panels in the shared memory `sh` and their pivots' inverses from `pbase`:
# a column of `I - L⁻¹` or of `U⁻¹` a warp, the warps the blocks' columns
# in turn, each column's entries in its warp's scratch at `scratch` (lane
# `r` every `STATICWARP`-th row), one step per row, a warp barrier after
# each: forward, a row's entry final, stored, and the rows below it
# updated; backward, from the diagonal up, likewise the rows above.
@inline function invertpanels!(linv, uinv, P, n::Int, pbase::Int, scratch::Int, r::Int, w::Int, W::Int, c::Int, sh,
        geo)
    off, poff, tasks = 0, pbase, 0
    @inbounds for g in 1:n
        s, m = Int(geo[2, g]), Int(geo[3, g])
        io = Int(P.invoff[Int(geo[4, g])])
        q = mod(w - tasks, W)
        while q < 2s
            if q < s
                cc = q
                i = cc + 1 + r
                while i < s
                    sh[scratch + i + 1] = sh[off + cc*m + i + 1]
                    i += STATICWARP
                end
                sync_warp()
                for k in cc + 1:s - 1
                    z = sh[scratch + k + 1]
                    r == 0 && (linv[io + k*s + cc, c] = z)
                    i = k + 1 + r
                    while i < s
                        sh[scratch + i + 1] = csubmul(sh[scratch + i + 1], sh[off + k*m + i + 1], z)
                        i += STATICWARP
                    end
                    sync_warp()
                end
            else
                cc = q - s
                i = r
                while i < cc
                    sh[scratch + i + 1] = zero(eltype(sh))
                    i += STATICWARP
                end
                sync_warp()
                for k in cc:-1:1
                    y = k == cc ? sh[poff + k + 1] : -sh[poff + k + 1]*sh[scratch + k + 1]
                    r == 0 && (uinv[io + k*s + cc, c] = y)
                    i = r
                    while i < k
                        sh[scratch + i + 1] = cmuladd(sh[scratch + i + 1], sh[off + k*m + i + 1], y)
                        i += STATICWARP
                    end
                    sync_warp()
                end
                r == 0 && (uinv[io + cc, c] = cc == 0 ? sh[poff + 1] : -sh[poff + 1]*sh[scratch + 1])
                sync_warp()
            end
            q += W
        end
        tasks += 2s
        off += s*m
        poff += s
    end
    return nothing
end

# the panels of the `n` blocks of `geo` moved from condition `c`'s factors
# into the shared memory `sh` (`load`) or back, lane `r` of warp `w` of `W`
# (see `sharedblocks!`): column `q` of a block's panel the column's entries
# from the block's first row, the last `q` of U above its diagonal
@inline function movepanels!(lu, P, n::Int, r::Int, w::Int, W::Int, c::Int, sh, geo, ::Val{load}) where {load}
    off = 0
    @inbounds for g in 1:n
        j0, s, m = Int(geo[1, g]), Int(geo[2, g]), Int(geo[3, g])
        q = w
        while q < s
            base = Int(P.diag[j0 + q]) - q
            i = r
            while i < m
                if load
                    sh[off + q*m + i + 1] = lu[base + i, c]
                else
                    lu[base + i, c] = sh[off + q*m + i + 1]
                end
                i += STATICWARP
            end
            q += W
        end
        off += s*m
    end
    return nothing
end

# The dense block of condition `c` of `s` columns from `j0` in the factors,
# by the block's `G` threads, `s` steps: at each its next pivot, its column
# of L scaled, and its updates of its later columns through their pairs, a
# barrier after each.
@inline function globalblock!(lu, dinv, status, P, j0::Int, s::Int, t::Int, G::Int, c::Int)
    last = j0 + s - 1
    for col in j0:last
        t == 1 && staticpivot!(dinv, status, lu, P, col, c)
        sync_threads()
        @inbounds begin
            inv = dinv[col, c]
            s2 = Int(P.diag[col]) + t
            while s2 < Int(P.colptr[col + 1])
                lu[s2, c] = cmul(lu[s2, c], inv)
                s2 += G
            end
        end
        sync_threads()
        @inbounds begin
            first = Int(P.diag[col]) + 1
            lc = Int(P.colptr[col + 1]) - first
            item = t - 1
            while item < (last - col)*lc
                jj = col + 1 + item ÷ lc
                m = item % lc
                p = Int(P.pairptr[jj + 1]) - (jj - col)
                target = Int(P.targets[Int(P.pairtarget[p]) + m])
                lu[target, c] = csubmul(lu[target, c], lu[first + m, c], lu[Int(P.pairslot[p]), c])
                item += G
            end
        end
        sync_threads()
    end
    return nothing
end

# the update of a column of condition `c` by its pair `p`, lane `l` of `L`
# taking every `L`-th of the pair's distinct targets, four at a time
@inline function columnpair!(lu, P, p::Int, l::Int, L::Int, c::Int)
    @inbounds begin
        u = lu[Int(P.pairslot[p]), c]
        first = Int(P.pairfirst[p])
        off = Int(P.pairtarget[p])
        count = Int(P.paircount[p])
        m = l
        while m + 3L < count
            t1, t2, t3, t4 = Int(P.targets[off + m]), Int(P.targets[off + m + L]), Int(P.targets[off + m + 2L]),
                Int(P.targets[off + m + 3L])
            l1, l2, l3, l4 = lu[first + m, c], lu[first + m + L, c], lu[first + m + 2L, c], lu[first + m + 3L, c]
            v1, v2, v3, v4 = lu[t1, c], lu[t2, c], lu[t3, c], lu[t4, c]
            lu[t1, c] = csubmul(v1, l1, u)
            lu[t2, c] = csubmul(v2, l2, u)
            lu[t3, c] = csubmul(v3, l3, u)
            lu[t4, c] = csubmul(v4, l4, u)
            m += 4L
        end
        while m < count
            t1 = Int(P.targets[off + m])
            lu[t1, c] = csubmul(lu[t1, c], lu[first + m, c], u)
            m += L
        end
    end
    return nothing
end

# the threads of a block whose widest item takes `lanes` lanes, in whole
# warps, at most the kernel's
solvethreads(lanes::Int) = clamp(STATICWARP*cld(lanes, STATICWARP), STATICWARP, STATICSOLVETHREADS)

# The blocks per right-hand side the solves of `columns` right-hand sides
# of type `T` share a condition's parts among at most: as many as fill the
# multiprocessors (see `splitblocks`) where one block's products of a
# solve take longer than `STATICSPLITTIME` on the device, else one. A block
# takes a substitution's levels in turn whatever their work, so splitting
# shortens a solve by the products it moves off one multiprocessor, and
# costs a cooperative launch, its grid barriers and the levels' reads from
# global memory rather than shared memory. The products are the plan's
# weight (`solveweight`), each a fused multiply-add of a real entry or four
# of a complex one, at a multiprocessor's double precision rate:
# `STATICSMLANES` single precision lanes over the device's ratio of single
# to double precision performance, at its clock.
function solveblocks(plan, columns::Int, ::Type{T}) where {T}
    device = CUDA.device()
    ratio = CUDA.attribute(device, CUDA.DEVICE_ATTRIBUTE_SINGLE_TO_DOUBLE_PRECISION_PERF_RATIO)
    hertz = 1e3*CUDA.attribute(device, CUDA.DEVICE_ATTRIBUTE_CLOCK_RATE)
    seconds = solveweight(plan)*(T <: Complex ? 4 : 1)*ratio/(STATICSMLANES*hertz)
    return seconds > STATICSPLITTIME ? splitblocks(plan, columns) : 0
end

# the time of one block's products of a solve above which the solves
# split a condition among blocks, about twice the split's own cost of a
# cooperative launch and a grid barrier, and the single precision lanes of
# a multiprocessor (see `solveblocks`)
const STATICSPLITTIME = 5e-6
const STATICSMLANES = 128

# the products of a solve of `plan` by one block: its rows' entries
# outside their blocks, their segments and their blocks' inverses, each
# way, as `staticsteps!` weighs them
function solveweight(plan)
    w = 0
    for t in 1:Int(plan.fptr[end]) - 1
        w += Int(plan.feptr[t + 1] - plan.feptr[t]) + Int(plan.fseg[t + 1] - plan.fseg[t]) + max(Int(plan.fdlen[t]), 0)
    end
    for t in 1:Int(plan.bptr[end]) - 1
        w += Int(plan.beptr[t + 1] - plan.beptr[t]) + max(Int(plan.bdlen[t]), 0)
    end
    return w
end

# The route of the solves of `columns` right-hand sides: the parts shared
# among at most `ctas` blocks per right-hand side (by default
# `solveblocks`'s) in runs (see
# `staticprograms`) where that takes two or more, the top's steps weighing
# a grid barrier as `barrier` entries and taking a dense block whose rows'
# lanes exceed `threads` in two steps (see `staticsteps!`), else one block
# per right-hand side; the work vector of each right-hand side, the
# blocks' scratch, theirs together, and the segments' sums sized for them.
function solveroute!(bf::StaticBatchFactor, columns::Int; ctas::Union{Nothing, Int} = nothing,
        barrier::Real = STATICBARRIER, threads::Int = STATICSOLVETHREADS)
    route = bf.route
    route isa SolveRoute && route.columns == columns && return route
    plan = bf.plan
    ctas = something(ctas, solveblocks(plan, columns, eltype(bf.work)))
    up = a -> CuArray(a)
    prog, items, rows, widest, nb, steps = ctas >= 2 ? staticprograms(plan, ctas; barrier, threads) :
        staticprograms(plan, 1)
    tables = nb >= 2 ? (up(prog), up(items), up(rows), up(steps)) : (up(prog), up(items), up(rows))
    count = solvethreads(nb >= 2 ? maximum(widest) : widest[1])
    bf.work = similar(bf.work, plan.n, columns)
    scratch = similar(bf.work, max(plan.nscratch*(nb + 1), 1), columns)
    partial = similar(bf.work, max(length(plan.pseg), 1), columns)
    route = SolveRoute(columns, tables, nb, count, scratch, partial)
    bf.route = route
    return route
end

function staticsolvelaunch!(::CUDABackend, Z, bf::StaticBatchFactor, R, nrhs; limit::Integer = solvelimit(),
        transform = nothing, conds = nothing, skip = nothing)
    route = solveroute!(bf, size(R, 2))
    T = isnothing(transform) ? nothing : (transform.r, transform.d, transform.tinv11, transform.tinv12, transform.t11,
        transform.t21)
    # the factors of the conditions solved, a range of the batch's where
    # given, and the conditions skipped, none by default
    on = a -> isnothing(conds) ? a : view(a, :, conds)
    onskip = a -> isnothing(conds) ? a : view(a, conds)
    args = (bf.work, route.scratch, route.partial, R, on(bf.lval), on(bf.uval), on(bf.dinv), on(bf.linv),
        on(bf.uinv), Int32(nrhs), onskip(isnothing(skip) ? bf.noskip : skip), bf.device.solve)
    launchroute(route, Z, args, bf.plan, limit, T)
    return Z
end

# the launch of a route's solve: one block per right-hand side, its work
# vector and scratch in shared memory where the limit holds them (the
# scratch alone where only it fits), or the parts' blocks in one
# cooperative launch
function launchroute(route::SolveRoute, Z, args, plan, limit, T)
    columns, n, ns = route.columns, plan.n, plan.nscratch
    bytes = sizeof(eltype(first(args)))
    tables, nb, threads = route.tables, route.blocks, route.threads
    if nb == 1
        mode = (n + ns)*bytes <= limit ? 3 : ns*bytes <= limit ? 2 : 0
        shmem = (mode & 1 != 0 ? n : 0)*bytes + (mode & 2 != 0 ? ns : 0)*bytes
        launchsolve((Z, args..., tables..., Int32(0), Int32(ns), Int32(plan.segshift), Val(mode), T), threads,
            (columns, 1), shmem)
    else
        launchsplit((Z, args..., tables..., Int32(ns), Int32(plan.segshift), T), threads, (columns, nb))
    end
    return nothing
end

# the launch of the solve on its arguments, behind a barrier, so that the
# kernel is looked up on their concrete types, which the shared memory's
# mode and the transform set
function launchsolve(args::A, threads::Int, blocks::Tuple{Int, Int}, shmem::Int) where {A}
    kernel = @cuda launch = false maxregs = STATICSOLVEREGISTERS staticsolvecuda!(args...)
    sharedoptin!(kernel, shmem)
    kernel(args...; threads = min(threads, CUDA.maxthreads(kernel)), blocks, shmem)
    return nothing
end

# the cooperative launch of the split solve, whose blocks, one per
# multiprocessor at most (see `solveroute!`), run together
function launchsplit(args::A, threads::Int, blocks::Tuple{Int, Int}) where {A}
    kernel = @cuda launch = false maxregs = STATICSOLVEREGISTERS staticsplitcuda!(args...)
    kernel(args...; threads = min(threads, CUDA.maxthreads(kernel)), blocks, cooperative = true)
    return nothing
end

# the sum of the partial sums of the `g` lanes of a row, a power of two of
# at most a warp, which every lane of the warp takes part in
@inline function lanesum(a::ComplexF64, g::Int32)
    o = Int32(1)
    while o < g
        a = ComplexF64(real(a) + CUDA.shfl_xor_sync(0xffffffff, real(a), o),
            imag(a) + CUDA.shfl_xor_sync(0xffffffff, imag(a), o))
        o <<= Int32(1)
    end
    return a
end
@inline function lanesum(a::Float64, g::Int32)
    o = Int32(1)
    while o < g
        a += CUDA.shfl_xor_sync(0xffffffff, a, o)
        o <<= Int32(1)
    end
    return a
end


# `acc` less the products of the entries `e`, `e + g`, ... before `stop`
# of `vals` (condition `c`) and `x` at their columns `col`, in order, the
# loads of four in flight together
@inline function rowsub(acc, vals, x, col, e::Int32, stop::Int32, g::Int32, c::Int32)
    @inbounds begin
        while e + Int32(3)*g < stop
            k1, k2, k3, k4 = col[e], col[e + g], col[e + Int32(2)*g], col[e + Int32(3)*g]
            v1, v2, v3, v4 = vals[e, c], vals[e + g, c], vals[e + Int32(2)*g, c], vals[e + Int32(3)*g, c]
            x1, x2, x3, x4 = x[k1], x[k2], x[k3], x[k4]
            acc = csubmul(csubmul(csubmul(csubmul(acc, v1, x1), v2, x2), v3, x3), v4, x4)
            e += Int32(4)*g
        end
        while e < stop
            acc = csubmul(acc, vals[e, c], x[col[e]])
            e += g
        end
    end
    return acc
end

# `acc` less (forward) or plus (backward) the products of a block's
# inverse row, its entries `first + k` (condition `c`), and the scratch
# `z[base + k]`, for `k` from `l` by `g` before `len`
@inline function blocksum(acc, inv, z, first::Int32, base::Int32, len::Int32, l::Int32, g::Int32, c::Int32,
        ::Val{backward}) where {backward}
    f = backward ? cmuladd : csubmul
    @inbounds begin
        k = l
        while k + Int32(3)*g < len
            v1, v2, v3, v4 = inv[first + k, c], inv[first + k + g, c], inv[first + k + Int32(2)*g, c],
                inv[first + k + Int32(3)*g, c]
            x1, x2, x3, x4 = z[base + k], z[base + k + g], z[base + k + Int32(2)*g], z[base + k + Int32(3)*g]
            acc = f(f(f(f(acc, v1, x1), v2, x2), v3, x3), v4, x4)
            k += Int32(4)*g
        end
        while k < len
            acc = f(acc, inv[first + k, c], z[base + k])
            k += g
        end
    end
    return acc
end

# A thread's row of a level, read ahead of the level, as nothing the levels
# before it write changes: its position (beyond the run's end where the
# thread takes none), row, its lane's first entry and the row's end, the
# lane's start (for the first lane the row's value, a forward row's plus
# its segments' sums in order, else zero), its first two entries' columns
# and values, and its place in its block (negative outside blocks).
struct RowAhead{E}
    pos::Int32
    i::Int32
    e::Int32
    stop::Int32
    acc::E
    k1::Int32
    k2::Int32
    v1::E
    v2::E
    dlen::Int32
end

# the row ahead at position `pos` of a run ending before `t1`, lane `l` of
# `g`, of a level holding blocks where `blocked`
@inline function rowahead(L, vals, work, partial, pos::Int32, t1::Int32, l::Int32, g::Int32, blocked::Bool, c::Int32,
        ::Val{backward}) where {backward}
    o = Int32(1)
    live = pos < t1
    @inbounds begin
        i = live ? L.row[pos] : o
        e = live ? L.eptr[pos] + l : o
        stop = live ? L.eptr[pos + o] : o
        acc = live && l == Int32(0) ? work[i] : zero(eltype(work))
        k1, v1 = e < stop ? (L.ecol[e], vals[e, c]) : (o, zero(eltype(work)))
        k2, v2 = e + g < stop ? (L.ecol[e + g], vals[e + g, c]) : (o, zero(eltype(work)))
        dlen = live && blocked ? L.dlen[pos] : -o
    end
    return RowAhead(pos, i, e, stop, acc, k1, k2, v1, v2, dlen)
end

# The rows of positions `t0:t1 - 1` of a level of a substitution `L` (its
# first position `p0`) by `threads` threads from thread `t`, `2^shift`
# lanes a row, the thread's first row read ahead (`a`): each row's value,
# a forward top row's plus its segments' sums, less its entries outside
# its block; at a level holding blocks (`blocked`) a block's row into the
# scratch at its place, a row outside them into the work vector (scaled by
# its inverted pivot backward).
@inline function gatherrows!(work, scratch, partial, L, vals, dinv, a::RowAhead, t1::Int32, p0::Int32, shift::Int32,
        blocked::Bool, t::Int32, threads::Int32, c::Int32, ::Val{backward}) where {backward}
    o = Int32(1)
    g = o << shift
    q, l = (t - o) >> shift, (t - o) & (g - o)
    step = threads >> shift
    while a.pos - q < t1
        live = a.pos < t1
        acc = a.acc
        @inbounds if !backward && live && l == Int32(0)
            for s in L.seg[a.pos]:L.seg[a.pos + o] - o
                acc += partial[s]
            end
        end
        e = a.e
        if e < a.stop
            acc = csubmul(acc, a.v1, @inbounds(work[a.k1]))
            e += g
        end
        if e < a.stop
            acc = csubmul(acc, a.v2, @inbounds(work[a.k2]))
            e += g
        end
        acc = rowsub(acc, vals, work, L.ecol, e, a.stop, g, c)
        acc = lanesum(acc, g)
        @inbounds if a.pos < t1 && l == Int32(0)
            if a.dlen >= Int32(0)
                scratch[a.pos - p0 + o] = acc
            else
                work[a.i] = backward ? cmul(acc, dinv[a.i, c]) : acc
            end
        end
        a = rowahead(L, vals, work, partial, a.pos + step, t1, l, g, blocked, c, Val(backward))
    end
    return nothing
end

# The blocks' rows of positions `t0:t1 - 1` of a level holding blocks,
# `2^shift` lanes a row, from their block's inverse against the scratch:
# forward a row's sum less the inverse's products with the rows before it
# in its block, backward the products with itself and the rows after it.
@inline function blockrows!(work, scratch, L, inv, t0::Int32, t1::Int32, p0::Int32, shift::Int32, t::Int32,
        threads::Int32, c::Int32, ::Val{backward}) where {backward}
    o = Int32(1)
    g = o << shift
    q, l = (t - o) >> shift, (t - o) & (g - o)
    pos = t0 + q
    while pos - q < t1
        live = pos < t1
        len = live ? @inbounds(L.dlen[pos]) : -o
        acc = zero(eltype(work))
        if len >= Int32(0)
            place = pos - p0 + o
            l == Int32(0) && !backward && (acc = @inbounds scratch[place])
            acc = blocksum(acc, inv, scratch, @inbounds(L.dinv[pos]), backward ? place : place - len, len, l, g, c,
                Val(backward))
        end
        acc = lanesum(acc, g)
        @inbounds if len >= Int32(0) && l == Int32(0)
            work[L.row[pos]] = acc
        end
        pos += threads >> shift
    end
    return nothing
end

# The items `k0:k1 - 1` of a substitution (see `staticprograms`), level
# after level, a barrier after each: a level's runs of rows, and where it
# holds blocks a barrier and their blocks' rows; a narrow level by the
# first warp alone, a warp barrier after it, and a block barrier before the
# next level the whole block takes and at the end. The next level's first
# item and each thread's row of it are read before the barrier. `phase` 1
# takes the rows' sums alone, 2 the blocks' rows alone (a step of the
# split solve's top, see `staticsteps!`).
@inline function solveitems!(work, scratch, partial, L, vals, inv, dinv, items, k0::Int32, k1::Int32, t::Int32,
        threads::Int32, c::Int32, bw::Val, phase::Int32 = Int32(0))
    o = Int32(1)
    k0 < k1 || return nothing
    warp = t <= Int32(STATICWARP)
    inwarp = false
    item = @inbounds (items[1, k0], items[2, k0], items[3, k0], items[4, k0])
    ahead = itemahead(L, vals, work, partial, item, t, c, bw)
    k = k0
    while k < k1
        _, t1, p0, info = item
        count = info >> Int32(16)
        shift, bshift = info & Int32(31), ((info >> Int32(5)) & Int32(63)) - o
        blocked = bshift >= Int32(0)
        knext = k + count
        next = knext < k1 ? @inbounds((items[1, knext], items[2, knext], items[3, knext], items[4, knext])) : item
        narrow = (info >> Int32(11)) & o != Int32(0)
        width = narrow ? Int32(STATICWARP) : threads
        if narrow
            inwarp = true
        else
            inwarp && sync_threads()
            inwarp = false
        end
        if !narrow || warp
            if phase != Int32(2)
                gatherrows!(work, scratch, partial, L, vals, dinv, ahead, t1, p0, shift, blocked, t, width, c, bw)
                for q in k + o:knext - o
                    more = @inbounds (items[1, q], items[2, q], items[3, q], items[4, q])
                    gatherrows!(work, scratch, partial, L, vals, dinv, itemahead(L, vals, work, partial, more, t, c, bw), more[2],
                        more[3], shift, blocked, t, width, c, bw)
                end
            end
            if blocked && phase != Int32(1)
                phase == Int32(0) && (narrow ? sync_warp() : sync_threads())
                for q in k:knext - o
                    t0q, t1q, p0q = @inbounds items[1, q], items[2, q], items[3, q]
                    blockrows!(work, scratch, L, inv, t0q, t1q, p0q, bshift, t, width, c, bw)
                end
            end
        end
        ahead = knext < k1 ? itemahead(L, vals, work, partial, next, t, c, bw) : ahead
        narrow ? (warp && sync_warp()) : sync_threads()
        item = next
        k = knext
    end
    inwarp && sync_threads()
    return nothing
end

# the row ahead of thread `t` in the item `(t0, t1, p0, info)`
@inline function itemahead(L, vals, work, partial, item, t::Int32, c::Int32, bw::Val)
    o = Int32(1)
    t0, t1, _, info = item
    shift = info & Int32(31)
    g = o << shift
    blocked = ((info >> Int32(5)) & Int32(63)) != Int32(0)
    return rowahead(L, vals, work, partial, t0 + ((t - o) >> shift), t1, (t - o) & (g - o), g, blocked, c, bw)
end

# the sums of the segments `pseg[k0:k1 - 1]` of the forward top rows'
# entries in the parts' columns, `2^shift` lanes a segment, each from
# zero less its products, into `partial`
@inline function segmentsums!(partial, vals, work, S, k0::Int32, k1::Int32, shift::Int32, t::Int32, threads::Int32,
        c::Int32)
    o = Int32(1)
    g = o << shift
    q, l = (t - o) >> shift, (t - o) & (g - o)
    k = k0 + q
    while k - q < k1
        live = k < k1
        s = live ? @inbounds(S.pseg[k]) : o
        e0 = live ? @inbounds(S.segptr[s]) : o
        e1 = live ? @inbounds(S.segptr[s + o]) : o
        acc = lanesum(rowsub(zero(eltype(work)), vals, work, S.f.ecol, e0 + l, e1, g, c), g)
        @inbounds live && l == Int32(0) && (partial[s] = acc)
        k += threads >> shift
    end
    return nothing
end

# the right-hand sides of the rows `rows[k]`, `rows[k + step]`, ...
# before `last` into the work vector, permuted (with `T`, the complex right
# hand side of the real stage pair)
@inline function readrows!(work, R, S, rows, k::Int32, last::Int32, step::Int32, col::Int32, T)
    @inbounds while k < last
        i = rows[k]
        row = S.rowperm[i]
        if isnothing(T)
            work[i] = R[row, col]
        else
            r1, r2 = T[1][row, col, 1], T[1][row, col, 2]
            work[i] = ComplexF64(fma(real(T[4]), r2, real(T[3])*r1), fma(imag(T[4]), r2, imag(T[3])*r1))
        end
        k += step
    end
    return nothing
end

# the solutions of the rows `rows[k]`, `rows[k + step]`, ... before `last`
# out of the work vector, permuted (with `T`, the real stage pair)
@inline function writerows!(Z, work, S, rows, k::Int32, last::Int32, step::Int32, col::Int32, T)
    @inbounds while k < last
        i = rows[k]
        out = S.colperm[i]
        w = work[i]
        if isnothing(T)
            Z[out, col] = w
        else
            T[2][out, col, 1] = 2*fma(real(T[5]), real(w), -imag(T[5])*imag(w))
            T[2][out, col, 2] = 2*fma(real(T[6]), real(w), -imag(T[6])*imag(w))
        end
        k += step
    end
    return nothing
end

function staticsolvecuda!(Z, gwork, gscratch, gpartial, R, lval, uval, dinv, linv, uinv, nrhs::Int32, skip, S, prog,
        items, rows, offset::Int32, nscratch::Int32, segshift::Int32, ::Val{mode}, T) where {mode}
    o = Int32(1)
    col = blockIdx().x
    block = blockIdx().y
    t = threadIdx().x
    threads = blockDim().x
    c = (col - o) ÷ nrhs + o
    # a skipped condition's blocks leave its solution as it was
    @inbounds skip[c] == Int32(0) || return nothing
    n = Int32(length(S.rowperm))
    E = eltype(gwork)
    work = mode & 1 != 0 ? CuDynamicSharedArray(E, n) : view(gwork, :, col)
    scratch = mode & 2 != 0 ? CuDynamicSharedArray(E, nscratch, mode & 1 != 0 ? sizeof(E)*n : 0) :
        view(gscratch, (block - o)*nscratch + o:block*nscratch, col)
    partial = view(gpartial, :, col)
    p = block + offset
    readrows!(work, R, S, rows, @inbounds(prog[1, p]) + t - o, @inbounds(prog[2, p]), threads, col, T)
    sync_threads()
    solveitems!(work, scratch, partial, S.f, lval, linv, dinv, items, @inbounds(prog[3, p]), @inbounds(prog[4, p]), t,
        threads, c, Val(false))
    k0, k1 = @inbounds prog[5, p], prog[6, p]
    if k1 > k0
        segmentsums!(partial, lval, work, S, k0, k1, segshift, t, threads, c)
        sync_threads()
    end
    solveitems!(work, scratch, partial, S.f, lval, linv, dinv, items, @inbounds(prog[7, p]), @inbounds(prog[8, p]), t,
        threads, c, Val(false))
    solveitems!(work, scratch, partial, S.b, uval, uinv, dinv, items, @inbounds(prog[9, p]), @inbounds(prog[10, p]), t,
        threads, c, Val(true))
    writerows!(Z, work, S, rows, @inbounds(prog[11, p]) + t - o, @inbounds(prog[12, p]), threads, col, T)
    return nothing
end

# The split solve in one cooperative launch, block `blockIdx().y` of the
# `nb` of right-hand side `blockIdx().x`: the right-hand sides of its parts'
# rows and its share of the top's, its parts' rows of the forward
# substitution, their segments' sums and its top rows (program `block`); a
# grid barrier; its items of each of the top's steps (`steps`, see
# `staticsteps!`), the scratch of a step which takes the rows' sums or the
# blocks' rows alone the one its right-hand side's blocks share, a grid
# barrier after each step which ends in one; its rows of the backward
# substitution (program `nb + 1 + block`) and the solutions of its rows and
# its share of the top's. The work vector and the scratch are in global
# memory.
function staticsplitcuda!(Z, gwork, gscratch, gpartial, R, lval, uval, dinv, linv, uinv, nrhs::Int32, skip, S, prog,
        items, rows, steps, nscratch::Int32, segshift::Int32, T)
    o = Int32(1)
    col = blockIdx().x
    block = blockIdx().y
    nb = gridDim().y
    t = threadIdx().x
    threads = blockDim().x
    c = (col - o) ÷ nrhs + o
    # a skipped condition's blocks take the grid barriers alone
    active = @inbounds skip[c] == Int32(0)
    work = view(gwork, :, col)
    own = view(gscratch, (block - o)*nscratch + o:block*nscratch, col)
    common = view(gscratch, nb*nscratch + o:(nb + o)*nscratch, col)
    partial = view(gpartial, :, col)
    grid = CUDA.CG.this_grid()
    p, top = block, nb + o
    share = (block - o)*threads + t - o
    if active
        readrows!(work, R, S, rows, @inbounds(prog[1, p]) + t - o, @inbounds(prog[2, p]), threads, col, T)
        readrows!(work, R, S, rows, @inbounds(prog[1, top]) + share, @inbounds(prog[2, top]), nb*threads, col, T)
        sync_threads()
        solveitems!(work, own, partial, S.f, lval, linv, dinv, items, @inbounds(prog[3, p]), @inbounds(prog[4, p]), t,
            threads, c, Val(false))
        k0, k1 = @inbounds prog[5, p], prog[6, p]
        if k1 > k0
            segmentsums!(partial, lval, work, S, k0, k1, segshift, t, threads, c)
            sync_threads()
        end
        solveitems!(work, own, partial, S.f, lval, linv, dinv, items, @inbounds(prog[7, p]), @inbounds(prog[8, p]), t,
            threads, c, Val(false))
    end
    CUDA.CG.sync(grid)
    for s in o:Int32(size(steps, 2))
        kind = @inbounds steps[1, s]
        if active
            k0, k1 = @inbounds steps[o + block, s], steps[Int32(2) + block, s]
            phase = (kind >> o) & Int32(3)
            scratch = phase == Int32(0) ? own : common
            if kind & o == Int32(0)
                solveitems!(work, scratch, partial, S.f, lval, linv, dinv, items, k0, k1, t, threads, c, Val(false), phase)
            else
                solveitems!(work, scratch, partial, S.b, uval, uinv, dinv, items, k0, k1, t, threads, c, Val(true), phase)
            end
        end
        kind & Int32(8) != Int32(0) && CUDA.CG.sync(grid)
    end
    active || return nothing
    q = nb + o + block
    solveitems!(work, own, partial, S.b, uval, uinv, dinv, items, @inbounds(prog[9, q]), @inbounds(prog[10, q]), t,
        threads, c, Val(true))
    writerows!(Z, work, S, rows, @inbounds(prog[11, q]) + t - o, @inbounds(prog[12, q]), threads, col, T)
    writerows!(Z, work, S, rows, @inbounds(prog[11, top]) + share, @inbounds(prog[12, top]), nb*threads, col, T)
    return nothing
end

# === The level kernels of the device structured factors ===
#
# The register LU of the dense pivots of a level (`lukernel`), the solves
# of their panels against those LUs (`levelpanel!`), the forward
# substitution of a level (`levelforward!`) and of a run of levels of one
# step (`levelchainforward!`), and the solve with a diagonal block's LU
# (`lusolve!`). No diagonal block is inverted: each keeps its LU in
# LAPACK's layout, its rows in the order of their pivots, with each factor
# row's origin, the row of the block it was. Each output entry of a kernel
# is written by one thread of one launch, its contributions summed in a
# fixed order, so that the factors do not depend on the scheduling.

# the largest diagonal blocks the register LUs below take: 32 R rows and 31
# C columns of the largest variant of each precision
registerrows(::CUDABackend, ::Type{Float32}) = 186
registerrows(::CUDABackend, ::Type{Float64}) = 64
# the multiprocessors of the current device, over which a level's launches
# spread
levelprocessors(::CUDABackend) =
    CUDA.attribute(CUDA.device(), CUDA.DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT)

const FULLMASK = 0xffffffff
# the threads of a block of the update, panel and substitution kernels, of
# the register LUs and of the substitutions through a run of levels
const LEVELTHREADS = 256
const LUTHREADS = 1024
const CHAINTHREADS = 1024


# The LU with partial pivoting of each diagonal block of a level held in the
# registers of a block of LUTHREADS threads: warp w > 0 the entries (l + 32
# a, j) of the columns j = w - 1 + 31 b, l its lane, a < R, b < C, of a
# block of at most 32 R rows and 31 C columns. The rows stay in place while
# the columns are eliminated, blocked by panels of W columns: warp 0
# factorizes a panel alone, taking at each column the first row of largest
# magnitude among those no earlier column took as its pivot, dividing the
# column's entries of the rows not yet pivots by it, their multipliers, and
# subtracting the products from the panel's later columns of those rows;
# the other columns then take, in the panel's pivot rows, their entries of
# U by the forward substitution through the panel's unit lower triangle,
# and in the rows not yet pivots those entries times the rows' multipliers
# subtracted. The rows are written back in the order of their pivots,
# LAPACK's layout, and each factor row's row of the block, its origin, to
# `origin`. `items` holds per block the offset of D, its first position,
# its order and its supernode, the blocks from `i0` on; `ntot` is the
# positions of a system, a zero pivot is recorded in the system's `status`.
for (R, C, W) in ((1, 1, 8), (1, 2, 8), (2, 2, 8), (2, 3, 8), (3, 3, 8),
        (4, 4, 4), (5, 5, 4), (6, 6, 4),
        (1, 1, 4), (1, 2, 4), (2, 2, 4), (2, 3, 4))
    name = Symbol(:levellu, R, C, W, :!)
    # the indices within a block in Int32, which the device computes
    # natively, the offsets into the buffer in Int
    @eval function $name(buf::CuDeviceVector{T}, origin, items, i0::Int,
            ntot::Int, status) where {T}
        pan = CuStaticSharedArray(T, ($(32R), $W))
        gpan = CuStaticSharedArray(T, ($(32R), $W))
        prow = CuStaticSharedArray(Int32, $W)
        pzero = CuStaticSharedArray(Int32, $W)
        piv = CuStaticSharedArray(Int32, $(32R))
        step = CuStaticSharedArray(Int32, $(32R))
        @inbounds begin
            it = 4*(i0 + Int(blockIdx().x) - 2)
            sys = Int(blockIdx().y) - 1
            n = items[it+3] % Int32
            doff = items[it+1] + sys*Int(n)*Int(n)
            ooff = items[it+2] + sys*ntot
            t = threadIdx().x - Int32(1)
            lane = t & Int32(31); w = t >> Int32(5)
            # the rows of this lane that are pivots of earlier columns or
            # past the block
            done = UInt32(0)
            @nexprs $R a -> begin
                lane + Int32(32*(a - 1)) >= n && (done |= UInt32(1) << (a - 1))
                @nexprs $C b -> begin
                    x_a_b = w > Int32(0) && lane + Int32(32*(a - 1)) < n &&
                        w - Int32(1) + Int32(31*(b - 1)) < n ?
                        buf[doff + Int(lane + Int32(32*(a - 1)) +
                            (w - Int32(1) + Int32(31*(b - 1)))*n) + 1] : zero(T)
                end
            end
            k0 = Int32(0)
            while k0 < n
                wd = min(Int32($W), n - k0)
                # the panel's columns into shared memory
                if w > Int32(0)
                    @nexprs $C b -> begin
                        j = w - Int32(1) + Int32(31*(b - 1))
                        if k0 <= j < k0 + wd
                            @nexprs $R a -> (pan[lane + Int32(32*(a - 1) + 1), j - k0 + Int32(1)] = x_a_b)
                        end
                    end
                end
                sync_threads()
                if w == Int32(0)
                    @nexprs $R a -> @nexprs $W s -> begin
                        p_a_s = Int32(s) <= wd ? pan[lane + Int32(32*(a - 1) + 1), s] : zero(T)
                    end
                    @nexprs $W s -> begin
                        if Int32(s) <= wd
                            k = k0 + Int32(s - 1)
                            m = -one(T)
                            at = Int32($(32R))
                            # every row not yet a pivot is a candidate, one
                            # which is not a number as a zero, so that the
                            # step takes a row of the block whatever the
                            # values of a singular system
                            @nexprs $R a -> begin
                                v = abs(p_a_s)
                                v = done & (UInt32(1) << (a - 1)) != 0 ? -one(T) :
                                    isnan(v) ? zero(T) : v
                                better = v > m
                                m = better ? v : m
                                at = better ? lane + Int32(32*(a - 1)) : at
                            end
                            # the warp's largest, the lowest row of those
                            @nexprs 5 h -> begin
                                m2 = shfl_xor_sync(FULLMASK, m, 32 >> h)
                                a2 = shfl_xor_sync(FULLMASK, at, 32 >> h)
                                if m2 > m || (m2 == m && a2 < at)
                                    m = m2; at = a2
                                end
                            end
                            z = !(m > 0)
                            ra = at >> Int32(5); rl = at & Int32(31)
                            lane == rl && (done |= UInt32(1) << ra)
                            if lane == Int32(0)
                                prow[s] = at
                                pzero[s] = z
                                piv[k+Int32(1)] = at
                                step[at+Int32(1)] = k
                                z && status[sys+1] == 0 && (status[sys+1] = k + Int32(1))
                            end
                            sync_warp()
                            if !z
                                # the pivot row's entries of the panel
                                @nexprs $W q -> begin
                                    v = zero(T)
                                    @nexprs $R a -> (v = Int32(a - 1) == ra ? p_a_q : v)
                                    f_q = shfl_sync(FULLMASK, v, rl + Int32(1))
                                end
                                inv = one(T)/f_s
                                @nexprs $R a -> begin
                                    if done & (UInt32(1) << (a - 1)) == 0
                                        c = p_a_s*inv
                                        p_a_s = c
                                        @nexprs $W q -> begin
                                            q > s && (p_a_q = muladd(-c, f_q, p_a_q))
                                        end
                                    end
                                end
                            end
                        end
                    end
                    @nexprs $R a -> @nexprs $W s -> (gpan[lane + Int32(32*(a - 1) + 1), s] = p_a_s)
                end
                sync_threads()
                if w > Int32(0)
                    # the panel's pivot rows' entries of this warp's
                    # columns, then their entries of U by the forward
                    # substitution through the panel's unit lower triangle
                    @nexprs $W s -> begin
                        pr_s = Int32(s) <= wd ? prow[s] : -Int32(1)
                        live_s = Int32(s) <= wd && pzero[s] == Int32(0)
                        rr = max(pr_s, Int32(0))
                        ra = rr >> Int32(5); rl = rr & Int32(31)
                        @nexprs $C b -> begin
                            v = zero(T)
                            @nexprs $R a -> (v = Int32(a - 1) == ra ? x_a_b : v)
                            y_s_b = shfl_sync(FULLMASK, v, rl + Int32(1))
                        end
                    end
                    @nexprs $W s -> begin
                        if Int32(s) <= wd
                            @nexprs $W q -> begin
                                if q < s && live_q
                                    l = gpan[pr_s + Int32(1), q]
                                    @nexprs $C b -> (y_s_b = muladd(-l, y_q_b, y_s_b))
                                end
                            end
                        end
                    end
                    # each row less its multipliers times the U rows: none
                    # for a pivot of an earlier panel, and for the pivot of a
                    # step of this one those of the steps before it, which
                    # makes its own U row as the forward substitution does
                    @nexprs $R a -> begin
                        i = lane + Int32(32*(a - 1))
                        before = done & (UInt32(1) << (a - 1)) != 0
                        mine = Int32($W + 1)
                        @nexprs $W s -> (pr_s == i && (mine = Int32(s)))
                        @nexprs $W s -> begin
                            g_s = !before && live_s && Int32(s) < mine ?
                                gpan[i + Int32(1), s] : zero(T)
                        end
                        @nexprs $C b -> begin
                            j = w - Int32(1) + Int32(31*(b - 1))
                            if k0 <= j < k0 + wd
                                x_a_b = gpan[i + Int32(1), j - k0 + Int32(1)]
                            elseif j >= k0 + wd
                                v = x_a_b
                                @nexprs $W s -> (v = muladd(-g_s, y_s_b, v))
                                x_a_b = v
                            end
                        end
                    end
                    @nexprs $W s -> begin
                        if pr_s >= Int32(0) && lane == (pr_s & Int32(31))
                            done |= UInt32(1) << (pr_s >> Int32(5))
                        end
                    end
                end
                k0 += Int32($W)
            end
            sync_threads()
            if w > Int32(0)
                @nexprs $R a -> @nexprs $C b -> begin
                    i = lane + Int32(32*(a - 1)); j = w - Int32(1) + Int32(31*(b - 1))
                    if i < n && j < n
                        buf[doff + Int(step[i+Int32(1)] + j*n) + 1] = x_a_b
                    end
                end
            end
            t < n && (origin[ooff + Int(t) + 1] = piv[t+Int32(1)])
        end
        return
    end
end

# the register LU of blocks of up to `n` rows
function lukernel(::Type{Float32}, n::Integer)
    n <= 31 && return levellu118!
    n <= 32 && return levellu128!
    n <= 62 && return levellu228!
    n <= 64 && return levellu238!
    n <= 93 && return levellu338!
    n <= 124 && return levellu444!
    n <= 155 && return levellu554!
    return levellu664!
end
function lukernel(::Type{Float64}, n::Integer)
    n <= 31 && return levellu114!
    n <= 32 && return levellu124!
    n <= 62 && return levellu224!
    return levellu234!
end

# The panel L (m x n) of a supernode solved against the LU of its diagonal
# block, L D^-1, in place, LEVELPANELROWS of its rows by each block of
# LEVELTHREADS threads, which holds them in dynamic shared memory, a row's
# entries n + 1 apart: x U = a forward and then z L = x backward, L the unit
# lower factor, by tiles of LEVELPANELTILE columns. A tile's columns are
# solved a column a step, 16 lanes of a warp a row, each holding two of the
# row's entries of the tile (`paneltile!`); the tile's columns are then
# taken off the later (earlier) columns by products with the tile's rows of
# the factor, staged in shared memory a tile at a time (`panelupdate!`),
# each sum in a fixed order. The rows' entries then go to the columns their
# factor rows' origins name, which makes z P = a D^-1 for the LU of P D.
# `items` holds per block its supernode and first row, the blocks from `i0`
# on, `sup` seven words per supernode (the structured schedule's `panelsup`), `ntot` the
# positions of a system.
function levelpanel!(buf::CuDeviceVector{T}, origin, items, sup, i0::Int,
        ntot::Int) where {T}
    sh = CuStaticSharedArray(T, LEVELPANELTILE*(LEVELPANELTILE + 1))
    @inbounds begin
        it = 2*(i0 + Int(blockIdx().x) - 2)
        P = items[it+1]; r0 = items[it+2]
        sp = 7*(P - 1)
        n = sup[sp+2]; m = sup[sp+3]
        sys = Int(blockIdx().y) - 1
        doff = sup[sp+4] + sys*n*n
        loff = sup[sp+5] + sys*m*n
        ooff = sup[sp+1] + sys*ntot
        ld = n + 1
        ls = CuDynamicSharedArray(T, LEVELPANELROWS*ld)
        h = min(LEVELPANELROWS, m - r0)
        t = Int(threadIdx().x) - 1
        for e in t:LEVELTHREADS:LEVELPANELROWS*n-1
            r = e % LEVELPANELROWS; k = e ÷ LEVELPANELROWS
            ls[r*ld + k + 1] = r < h ? buf[loff + r0 + r + k*m + 1] : zero(T)
        end
        # the row of this thread and its lane among the row's 16, the first
        # of which is lane `base` of the warp
        x = (t >> 4)*ld; q = t & 15; base = (t & 31) - q
        j0 = 0
        while j0 < n
            j1 = min(n, j0 + LEVELPANELTILE)
            panelstage!(sh, buf, doff, n, j0, j1, j0, j1, t)
            paneltile!(ls, x + j0, j1 - j0, sh, q, base, true)
            c0 = j1
            while c0 < n
                c1 = min(n, c0 + LEVELPANELTILE)
                panelstage!(sh, buf, doff, n, j0, j1, c0, c1, t)
                panelupdate!(ls, x, j0, j1 - j0, c0, c1, sh, q)
                c0 = c1
            end
            j0 = j1
        end
        j0 = ((n - 1) ÷ LEVELPANELTILE)*LEVELPANELTILE
        while j0 >= 0
            j1 = min(n, j0 + LEVELPANELTILE)
            panelstage!(sh, buf, doff, n, j0, j1, j0, j1, t)
            paneltile!(ls, x + j0, j1 - j0, sh, q, base, false)
            c0 = 0
            while c0 < j0
                c1 = min(j0, c0 + LEVELPANELTILE)
                panelstage!(sh, buf, doff, n, j0, j1, c0, c1, t)
                panelupdate!(ls, x, j0, j1 - j0, c0, c1, sh, q)
                c0 = c1
            end
            j0 -= LEVELPANELTILE
        end
        sync_threads()
        for e in t:LEVELTHREADS:LEVELPANELROWS*n-1
            r = e % LEVELPANELROWS; k = e ÷ LEVELPANELROWS
            r < h && (buf[loff + r0 + r + Int(origin[ooff + k + 1])*m + 1] =
                ls[r*ld + k + 1])
        end
    end
    return
end
# rows j0..j1-1 and columns c0..c1-1 of the factor (`doff`, order `n`) into
# `sh`, entry (i, j) at i*(LEVELPANELTILE + 1) + j, the rest zero
@inline function panelstage!(sh, buf, doff, n, j0, j1, c0, c1, t)
    T = eltype(sh); W = LEVELPANELTILE
    sync_threads()
    @inbounds for e in t:LEVELTHREADS:W*W-1
        i = e % W; j = e ÷ W
        sh[i*(W + 1) + j + 1] = j0 + i < j1 && c0 + j < c1 ?
            buf[doff + j0 + i + (c0 + j)*n + 1] : zero(T)
    end
    sync_threads()
    return
end
# a row's solve within a tile of `w` columns, its entries in `ls` from `x0`,
# lane `q` holding the entries q and q + 16: through the tile's upper
# triangle forward (`upper`, x U = a), each column divided by its diagonal,
# broadcast and taken off the later entries, or through its unit lower
# triangle backward (z L = x)
@inline function paneltile!(ls, x0, w, sh, q, base, upper::Bool)
    T = eltype(ls); W = LEVELPANELTILE + 1
    @inbounds begin
        v1 = q < w ? ls[x0 + q + 1] : zero(T)
        v2 = q + 16 < w ? ls[x0 + q + 17] : zero(T)
        if upper
            for j in 0:w-1
                xj = shfl_sync(FULLMASK, j < 16 ? v1 : v2, base + (j & 15) + 1)/
                    sh[j*W + j + 1]
                if q == j
                    v1 = xj
                elseif j < q < w
                    v1 = muladd(-xj, sh[j*W + q + 1], v1)
                end
                if q + 16 == j
                    v2 = xj
                elseif j < q + 16 < w
                    v2 = muladd(-xj, sh[j*W + q + 17], v2)
                end
            end
        else
            for j in w-1:-1:0
                zj = shfl_sync(FULLMASK, j < 16 ? v1 : v2, base + (j & 15) + 1)
                q < j && (v1 = muladd(-zj, sh[j*W + q + 1], v1))
                q + 16 < j && (v2 = muladd(-zj, sh[j*W + q + 17], v2))
            end
        end
        q < w && (ls[x0 + q + 1] = v1)
        q + 16 < w && (ls[x0 + q + 17] = v2)
    end
    return
end
# a row's columns c0..c1-1 less its tile's `w` columns from `j0` times the
# tile's rows of the factor staged in `sh`, lane `q` the columns c0 + q and
# c0 + q + 16
@inline function panelupdate!(ls, x, j0, w, c0, c1, sh, q)
    T = eltype(ls); W = LEVELPANELTILE + 1
    @inbounds begin
        acc1 = zero(T); acc2 = zero(T)
        for k in 0:w-1
            y = ls[x + j0 + k + 1]
            acc1 = muladd(y, sh[k*W + q + 1], acc1)
            acc2 = muladd(y, sh[k*W + q + 17], acc2)
        end
        c0 + q < c1 && (ls[x + c0 + q + 1] -= acc1)
        c0 + q + 16 < c1 && (ls[x + c0 + q + 17] -= acc2)
    end
    return
end

# The forward substitution of a level: z[target + r] -= sum_i A_i x_i over
# the contributions of the target node, 64 rows of a target by each block
# of LEVELTHREADS threads, four slices of the columns summed in a fixed
# order. `items` holds per block its group and first row, the blocks from
# `i0` on, `groups` per target its position, rows and contributions'
# range, `contribs` per contribution the offset, leading dimension and
# stride of A, the source position and k. The vectors of `z` are of length
# `n`, `W` per system.
function levelforward!(buf::CuDeviceVector{T}, z, items, groups, contribs,
        i0::Int, n::Int, W::Int) where {T}
    part = CuStaticSharedArray(T, (64, 4))
    @inbounds begin
        it = 2*(i0 + Int(blockIdx().x) - 2)
        g = 4*(items[it+1] - 1); r0 = items[it+2]
        v = Int(blockIdx().y) - 1
        sys = v ÷ W; zo = v*n
        rows = groups[g+2]
        t = Int(threadIdx().x) - 1
        r = t & 63; s = t >> 6
        acc = zero(T)
        if r0 + r < rows
            q0 = groups[g+3]
            for q in q0:q0+groups[g+4]-1
                e = 5*q
                a = contribs[e+1] + sys*contribs[e+3] + r0 + r
                ld = contribs[e+2]; src = zo + contribs[e+4]; k = contribs[e+5]
                for j in s:4:k-1
                    acc = muladd(buf[a + j*ld + 1], z[src + j + 1], acc)
                end
            end
        end
        part[r+1, s+1] = acc
        sync_threads()
        if s == 0 && r0 + r < rows
            z[zo + groups[g+1] + r0 + r + 1] -=
                ((part[r+1, 1] + part[r+1, 2]) + part[r+1, 3]) + part[r+1, 4]
        end
    end
    return
end

# y = D^-1 w for the LU of P D (at `doff`, order `n`, LAPACK's layout) and
# its factor rows' origins (from `ooff`), by the threads `t` of `nt` of a
# block: w (from `wo`) taken in the order of the factor rows into v (from
# `vo`), then the forward substitution through the unit lower factor and the
# back substitution through the upper one, by tiles of 32 rows staged in
# `tri` (shared memory, 32 x 33, entry (i, j) at 33 i + j): the first warp
# solves a tile's triangle, a column a step, each lane a row, and every
# thread takes the tile's columns off one later (earlier) entry, each
# entry's updates in the order of the columns. `w` and `v` are distinct.
@inline function lusolve!(v, vo, w, wo, buf, doff, n, origin, ooff, t, nt, tri)
    T = eltype(v)
    @inbounds begin
        for k in t:nt:n-1
            v[vo + k + 1] = w[wo + Int(origin[ooff + k + 1]) + 1]
        end
        j0 = 0
        while j0 < n
            j1 = min(n, j0 + 32)
            lutile!(tri, buf, doff, n, j0, j1, t, nt)
            if t < 32
                vl = j0 + t < j1 ? v[vo + j0 + t + 1] : zero(T)
                @nexprs 32 s -> begin
                    vs = shfl_sync(FULLMASK, vl, s)
                    t > s - 1 && (vl = muladd(-tri[33t + s], vs, vl))
                end
                j0 + t < j1 && (v[vo + j0 + t + 1] = vl)
            end
            sync_threads()
            for k in j1+t:nt:n-1
                acc = zero(T)
                for c in j0:j1-1
                    acc = muladd(buf[doff + k + c*n + 1], v[vo + c + 1], acc)
                end
                v[vo + k + 1] -= acc
            end
            j0 = j1
        end
        j0 = ((n - 1) ÷ 32)*32
        while j0 >= 0
            j1 = min(n, j0 + 32)
            lutile!(tri, buf, doff, n, j0, j1, t, nt)
            if t < 32
                d = j0 + t < j1 ? tri[34t + 1] : one(T)
                vl = j0 + t < j1 ? v[vo + j0 + t + 1] : zero(T)
                # the columns from the tile's last, each the entry of its
                # lane over its diagonal, broadcast
                @nexprs 32 u -> begin
                    if j0 + 32 - u < j1
                        vs = shfl_sync(FULLMASK, vl/d, 33 - u)
                        if t == 32 - u
                            vl = vs
                        elseif t < 32 - u
                            vl = muladd(-tri[33t + 33 - u], vs, vl)
                        end
                    end
                end
                j0 + t < j1 && (v[vo + j0 + t + 1] = vl)
            end
            sync_threads()
            for k in t:nt:j0-1
                acc = zero(T)
                for c in j0:j1-1
                    acc = muladd(buf[doff + k + c*n + 1], v[vo + c + 1], acc)
                end
                v[vo + k + 1] -= acc
            end
            j0 -= 32
        end
        sync_threads()
    end
    return
end
# the tile of rows and columns j0..j1-1 of the factor (`doff`, order `n`)
# into `tri`, the rest zero, after the block's earlier work
@inline function lutile!(tri, buf, doff, n, j0, j1, t, nt)
    T = eltype(tri)
    sync_threads()
    @inbounds for e in t:nt:1023
        i = e & 31; j = e >> 5
        tri[33i + j + 1] = j0 + i < j1 && j0 + j < j1 ?
            buf[doff + j0 + i + (j0 + j)*n + 1] : zero(T)
    end
    sync_threads()
    return
end


# The forward substitution of the groups g0..g1 of a run of levels of one
# supernode each (as `levelforward!`'s) by one block of CHAINTHREADS
# threads per vector: rows in passes of 128, eight slices of the columns
# summed in a fixed order.
function levelchainforward!(buf::CuDeviceVector{T}, z, groups, contribs,
        g0::Int, g1::Int, n::Int, W::Int) where {T}
    part = CuStaticSharedArray(T, (128, 8))
    @inbounds begin
        v = Int(blockIdx().x) - 1
        sys = v ÷ W; zo = v*n
        t = Int(threadIdx().x) - 1
        r = t & 127; sl = t >> 7
        for gq in g0:g1
            g = 4*(gq - 1)
            rows = groups[g+2]
            r0 = 0
            while r0 < rows
                acc = zero(T)
                if r0 + r < rows
                    q0 = groups[g+3]
                    for q in q0:q0+groups[g+4]-1
                        e = 5*q
                        a = contribs[e+1] + sys*contribs[e+3] + r0 + r
                        ld = contribs[e+2]; src = zo + contribs[e+4]
                        k = contribs[e+5]
                        for j in sl:8:k-1
                            acc = muladd(buf[a + j*ld + 1], z[src + j + 1], acc)
                        end
                    end
                end
                part[r+1, sl+1] = acc
                sync_threads()
                if sl == 0 && r0 + r < rows
                    x = part[r+1, 1]
                    @nexprs 7 i -> (x += part[r+1, i+1])
                    z[zo + groups[g+1] + r0 + r + 1] -= x
                end
                sync_threads()
                r0 += 128
            end
        end
    end
    return
end


# The pointer batched calls of the device structured factors
# (`JosephsonCircuits.StructuredLU`): every block lies in one buffer, and a
# call takes a range of a table of pointers into it, made once. The
# handle's scalars are device pointers, into the factors' constants
# `[1, -1, 0]`.
import JosephsonCircuits.StructuredLU: devicepointers, pointergemm!, blocktrsm!,
    structuredpanels!, recursivelu!, structuredsolve!,
    singlelu!, singletrsm!, structuredchainforward!, structuredchainbackward!,
    registerlu!, pivotlusolves!
using JosephsonCircuits.StructuredLU: PANELBLOCK, LUStep
# The forward substitution of a run of levels of one step by one block of
# threads, the receivers' groups `g0:g1` in turn (`levelchainforward!`)
function structuredchainforward!(Y::CuVector{T}, buf::CuVector{T}, groups, contribs, g0::Int,
        g1::Int, n::Int) where {T}
    g1 >= g0 && @cuda threads = CHAINTHREADS blocks = 1 maxthreads = CHAINTHREADS levelchainforward!(
        buf, Y, groups, contribs, g0, g1, n, 1)
    return Y
end
# The back substitution of the levels `l1` down to `l0`, each of one dense
# step, by one block of threads (`structuredchainbackward!`'s kernel)
function structuredchainbackward!(Y::CuVector{T}, buf::CuVector{T}, origin, steps, groups,
        contribs, diagtargets, diagentries, tfirst, twidth, l0::Int, l1::Int, m::Int,
        n::Int) where {T}
    args = (buf, Y, origin, steps, groups, contribs, diagtargets, diagentries, tfirst,
        twidth, l0, l1, m)
    kernel = @cuda launch = false maxthreads = CHAINTHREADS chainbackward!(args...)
    shmem = m*sizeof(T)
    sharedoptin!(kernel, shmem)
    kernel(args...; threads = CHAINTHREADS, blocks = 1, shmem)
    return Y
end
# For each level from `l1` down to `l0`: its step's block of `z` solved
# against the pivot's LU (`lusolve!`, the rows in their origins' order),
# then the upper panels of its column taken off their receivers, a group a
# pass of 128 rows by eight slices as `levelchainforward!` takes them, and
# those diagonal in their modes a row a thread, the tile of the row
function chainbackward!(buf::CuDeviceVector{T}, z, origin, steps, groups, contribs,
        diagtargets, diagentries, tfirst, twidth, l0::Int, l1::Int, m::Int) where {T}
    sh = CuStaticSharedArray(T, 32*33)
    part = CuStaticSharedArray(T, (128, 8))
    @inbounds begin
        t = Int(threadIdx().x) - 1
        r = t & 127; sl = t >> 7
        w = CuDynamicSharedArray(T, m)
        for l in l1:-1:l0
            e = 7*(l - 1)
            doff = steps[e+1]; ooff = steps[e+2]; yo = steps[e+3]
            lusolve!(w, 0, z, yo, buf, doff, m, origin, ooff, t, CHAINTHREADS, sh)
            for i in t:CHAINTHREADS:m-1
                z[yo + i + 1] = w[i+1]
            end
            sync_threads()
            for gq in steps[e+4]:steps[e+5]
                g = 4*(gq - 1)
                rows = groups[g+2]
                r0 = 0
                while r0 < rows
                    acc = zero(T)
                    if r0 + r < rows
                        q0 = groups[g+3]
                        for q in q0:q0+groups[g+4]-1
                            c = 5*q
                            a = contribs[c+1] + r0 + r
                            ld = contribs[c+2]; src = contribs[c+4]
                            k = contribs[c+5]
                            for j in sl:8:k-1
                                acc = muladd(buf[a + j*ld + 1], z[src + j + 1], acc)
                            end
                        end
                    end
                    part[r+1, sl+1] = acc
                    sync_threads()
                    if sl == 0 && r0 + r < rows
                        x = part[r+1, 1]
                        @nexprs 7 i -> (x += part[r+1, i+1])
                        z[groups[g+1] + r0 + r + 1] -= x
                    end
                    sync_threads()
                    r0 += 128
                end
            end
            for dt in steps[e+6]:steps[e+7]
                to = Int(diagtargets[3dt - 2])
                for i in t:CHAINTHREADS:m-1
                    s0 = Int(tfirst[i+1]); w0 = Int(twidth[s0])
                    v = z[to + i + 1]
                    for u in Int(diagtargets[3dt - 1]):Int(diagtargets[3dt])
                        o = Int(diagentries[2u - 1]); xo = Int(diagentries[2u])
                        for q in s0:s0 + w0 - 1
                            v -= buf[o + i + 1 + (q - s0)*m]*z[xo + q]
                        end
                    end
                    z[to + i + 1] = v
                end
            end
            sync_threads()
        end
    end
    return
end
# the dense panels of a level's substitution, `y[receiver] -= panel *
# y[sender]` summed by receiver, by the level elimination's forward kernel
# (`levelforward!`), `count` work items from `start`; `n` the work vector's
# length
function structuredsolve!(Y::CuVector{T}, buf::CuVector{T}, items, groups, contribs,
        start::Int, count::Int, n::Int) where {T}
    count > 0 && @cuda threads = LEVELTHREADS blocks = (count, 1) levelforward!(buf, Y,
        items, groups, contribs, start, n, 1)
    return Y
end
# the panels of a level's dense pivots solved against their register LUs by
# the level elimination's panel kernel (`levelpanel!`), `count` work items
# of `items` from `start`, each panel described in `sup` as a supernode's
function structuredpanels!(buf::CuVector{T}, origin::CuVector{Int32}, items, sup,
        start::Int, count::Int, n::Int) where {T}
    count > 0 || return buf
    shmem = LEVELPANELROWS*(n + 1)*sizeof(T)
    @cuda threads = LEVELTHREADS blocks = (count, 1) shmem = shmem levelpanel!(buf, origin,
        items, sup, start, 0)
    return buf
end
const CUBLAS = CUDA.CUBLAS
# the pointers of the offsets into the buffer, computed on the device from
# the offsets as they are, with no host array of them. The reinterpreted
# views share their parents' memory, which is freed only once every array
# sharing it is, so they are freed with the offsets: the pointers are
# then the one array holding their memory, which a release frees.
function devicepointers(buf::CuVector{T}, offsets::Vector{Int}) where {T}
    ptrs = CuVector{CuPtr{T}}(undef, length(offsets))
    isempty(offsets) && return ptrs
    d = CuVector(offsets)
    p, o = reinterpret(UInt, ptrs), reinterpret(UInt, d)
    p .= UInt(pointer(buf)) .+ UInt(sizeof(T)) .* o
    foreach(CUDA.unsafe_free!, (p, o, d))
    return ptrs
end
@inline batchpointer(ptrs::CuVector{CuPtr{T}}, r::UnitRange{Int}) where {T} =
    reinterpret(CuPtr{Ptr{T}}, pointer(ptrs, first(r)))
@inline scalar(c::CuVector, i) = CUDA.CUDACore.CuRefArray(c, i)
for (gemm, T) in ((:cublasSgemmBatched, :Float32), (:cublasDgemmBatched, :Float64))
    @eval begin
        # `C -= A B`, `A` of `p` by `r` and `B` of `r` by `q` (`n` each by
        # default), every block of leading dimension `n`
        function pointergemm!(ptrs::CuVector{CuPtr{$T}}, a::UnitRange{Int},
                b::UnitRange{Int}, cr::UnitRange{Int}, n, p, q, r, c::CuVector{$T})
            CUBLAS.$gemm(CUBLAS.handle(), CUBLAS.CUBLAS_OP_N, CUBLAS.CUBLAS_OP_N, p, q, r,
                scalar(c, 2), batchpointer(ptrs, a), n, batchpointer(ptrs, b), n,
                scalar(c, 1), batchpointer(ptrs, cr), n, length(cr))
        end
        pointergemm!(ptrs::CuVector{CuPtr{$T}}, a::UnitRange{Int}, b::UnitRange{Int},
            cr::UnitRange{Int}, n, c::CuVector{$T}) = pointergemm!(ptrs, a, b, cr, n, n, n, n, c)
    end
end


const PANELTHREADS = 512

# The panel of columns k0+1:k0+w, rows k0+1:n, of block `b` (from `b0`, a block of threads each), whose
# offset in `buf` and position are the first and last of the `stride` columns of row `b` of `table`, factorized with partial pivoting in place, LAPACK's getf2: each column's largest
# entry in magnitude (the first of equal ones) its pivot, the rows interchanged across the panel, the column
# below divided by it and the products taken off the panel's later columns. A zero pivot leaves its column
# as it is and is recorded, the first, in `status[q]`, `q` the block's position; the pivots go to
# `pivots[(q - 1)*n + k]`, rows of the block from one.
function panellu!(buf::CuDeviceVector{T}, table, stride::Int, pivots, status, n::Int, k0::Int,
        w::Int, b0::Int) where {T}
    vals = CuStaticSharedArray(T, PANELTHREADS ÷ 32)
    rows = CuStaticSharedArray(Int32, PANELTHREADS ÷ 32)
    @inbounds begin
        b = b0 + Int(blockIdx().x) - 1
        o = Int(table[stride*(b - 1) + 1]); q = Int(table[stride*b])
        t = Int(threadIdx().x)
        lane = (t - 1) & 31; wp = (t - 1) >> 5
        for j in k0 + 1:k0 + w
            # the column's largest entry from row j: each thread's rows
            # (t, t + PANELTHREADS, ...), then its warp's, then the block's
            best = -one(T); at = Int32(n + 1)
            for i in t:PANELTHREADS:n
                i < j && continue
                v = abs(buf[o + i + (j - 1)*n])
                isnan(v) && (v = zero(T))
                if v > best
                    best = v; at = Int32(i)
                end
            end
            @nexprs 5 h -> begin
                v2 = shfl_xor_sync(FULLMASK, best, 32 >> h)
                r2 = shfl_xor_sync(FULLMASK, at, 32 >> h)
                if v2 > best || (v2 == best && r2 < at)
                    best = v2; at = r2
                end
            end
            lane == 0 && (vals[wp + 1] = best; rows[wp + 1] = at)
            sync_threads()
            # the pivot, by the first thread, which interchanges the rows
            # across the panel while the others wait
            if t == 1
                best = vals[1]; at = rows[1]
                for u in 2:PANELTHREADS ÷ 32
                    v2 = vals[u]; r2 = rows[u]
                    if v2 > best || (v2 == best && r2 < at)
                        best = v2; at = r2
                    end
                end
                p = at > n ? j : Int(at)
                pivots[(q - 1)*n + j] = p
                iszero(buf[o + p + (j - 1)*n]) && status[q] == 0 && (status[q] = Int32(j))
                if p != j
                    for c in k0 + 1:k0 + w
                        x = buf[o + j + (c - 1)*n]
                        buf[o + j + (c - 1)*n] = buf[o + p + (c - 1)*n]
                        buf[o + p + (c - 1)*n] = x
                    end
                end
            end
            sync_threads()
            # each thread's rows below the pivot: the multiplier, and the
            # products taken off the panel's later columns
            d = buf[o + j + (j - 1)*n]
            r = iszero(d) ? zero(T) : inv(d)
            for i in t:PANELTHREADS:n
                i <= j && continue
                l = buf[o + i + (j - 1)*n]*r
                buf[o + i + (j - 1)*n] = l
                for c in j + 1:k0 + w
                    buf[o + i + (c - 1)*n] -= l*buf[o + j + (c - 1)*n]
                end
            end
        end
        sync_threads()
    end
    return
end

# the panel's interchanges applied to the columns of the block outside it, a column a thread
function panelswaps!(buf::CuDeviceVector{T}, table, stride::Int, pivots, n::Int, k0::Int,
        w::Int, b0::Int) where {T}
    @inbounds begin
        b = b0 + Int(blockIdx().y) - 1
        o = Int(table[stride*(b - 1) + 1]); q = Int(table[stride*b])
        c = Int((blockIdx().x - 1)*blockDim().x + threadIdx().x)
        (c > n || k0 < c <= k0 + w) && return
        for j in k0 + 1:k0 + w
            p = Int(pivots[(q - 1)*n + j])
            if p != j
                x = buf[o + j + (c - 1)*n]
                buf[o + j + (c - 1)*n] = buf[o + p + (c - 1)*n]
                buf[o + p + (c - 1)*n] = x
            end
        end
    end
    return
end

# the pointer tables of a level's recursive LU: entry `(t - 1)*count + i` the pointer of
# block `i`, `src[i]`, moved on by `offsets[t]` entries of `T`
function lutables!(dst, src, offsets, count::Int, nt::Int, ::Type{T}) where {T}
    g = Int((blockIdx().x - 1)*blockDim().x + threadIdx().x)
    if g <= count*nt
        t = (g - 1) ÷ count + 1; i = (g - 1) % count + 1
        @inbounds dst[g] = src[i] + offsets[t]*sizeof(T)
    end
    return
end

"""
    recursivelu!(buf, table, stride, b0, count, n, ptrs, p0, pivots, status, steps, offsets, work, c)

The LUs with partial pivoting of `count` blocks of order `n` in `buf`, the recursive LU of the plan
`steps` (`JosephsonCircuits.StructuredLU.luplan`): rows `b0:b0+count-1` of `table` hold each block's
offset and, last of their `stride` columns, its position, `ptrs[p0:p0+count-1]` their pointers; each
leaf is factorized by a block of threads a block (`panellu!`), its interchanges applied to the block's
other columns (`panelswaps!`), and the triangular solves and products are batched calls on the
pointer tables `work`, made by one launch from the plan's `offsets`. Pivots and status as
`getrfBatched` gives them, at the blocks' positions; `c` the constants `[1, -1, 0]`.
"""
function recursivelu!(buf::CuVector{T}, table, stride::Int, b0::Int, count::Int, n::Int,
        ptrs::CuVector{CuPtr{T}}, p0::Int, pivots, status, steps::Vector{LUStep}, offsets,
        work::CuVector{CuPtr{T}}, c) where {T}
    count > 0 || return buf
    nt = length(offsets)
    src = view(ptrs, p0:p0 + count - 1)
    nt > 0 && @cuda threads = 256 blocks = cld(count*nt, 256) lutables!(work, src, offsets,
        count, nt, T)
    P(t) = reinterpret(CuPtr{Ptr{T}}, pointer(work, (t - 1)*count + 1))
    R(t) = (t - 1)*count + 1:t*count
    for st in steps
        if st.a == 0
            @cuda threads = PANELTHREADS blocks = count panellu!(buf, table, stride, pivots,
                status, n, st.j0, st.w, b0)
            @cuda threads = 256 blocks = (cld(n, 256), count) panelswaps!(buf, table, stride,
                pivots, n, st.j0, st.w, b0)
        elseif st.c == 0
            lutrsm!(T, P(st.a), P(st.b), st.w, st.r, n, count, c)
        else
            pointergemm!(work, R(st.a), R(st.b), R(st.c), n, st.p, st.q, st.r, c)
        end
    end
    return buf
end
for (trsm, T) in ((:cublasStrsmBatched, :Float32), (:cublasDtrsmBatched, :Float64))
    @eval begin
        # U12 := inv(L11) A12, L11 unit lower w x w, A12 w x r
        lutrsm!(::Type{$T}, a11, a12, w, r, n, count, c) = CUBLAS.$trsm(CUBLAS.handle(),
            CUBLAS.CUBLAS_SIDE_LEFT, CUBLAS.CUBLAS_FILL_MODE_LOWER, CUBLAS.CUBLAS_OP_N,
            CUBLAS.CUBLAS_DIAG_UNIT, w, r, scalar(c, 1), a11, n, a12, n, count)
    end
end


# The columns `j0+1:j0+w` (`w <= PANELBLOCK`) of every row of the panels
# `b0:b0+count-1` of `table` (each the offset of a panel and of its
# pivot's LU, of order `n`) solved against the diagonal block of the
# pivot's U (`upper`, from the first column, divided by the diagonal) or of
# its unit L (from the last), the block in shared memory, a row a thread:
# its columns `TRSMCHUNK` at a time in registers, less the products of the
# columns solved before, read back from the panel
function blocktrsmkernel!(buf::CuDeviceVector{T}, table, b0::Int, n::Int, j0::Int, w::Int,
        ::Val{upper}) where {T,upper}
    sh = CuStaticSharedArray(T, (PANELBLOCK, PANELBLOCK))
    @inbounds begin
        b = b0 + Int(blockIdx().y) - 1
        pb = Int(table[2b - 1]) + j0*n; pu = Int(table[2b]) + j0 + j0*n
        for e in Int(threadIdx().x) - 1:Int(blockDim().x):PANELBLOCK*PANELBLOCK - 1
            i = e % PANELBLOCK + 1; j = e ÷ PANELBLOCK + 1
            sh[i, j] = i <= w && j <= w ? buf[pu + i + (j - 1)*n] : (i == j ? one(T) : zero(T))
        end
        sync_threads()
        r = Int((blockIdx().x - 1)*blockDim().x + threadIdx().x)
        r > n && return
        o = pb + r
        nc = cld(w, TRSMCHUNK)
        for cc in 1:nc
            c0 = TRSMCHUNK*(upper ? cc - 1 : nc - cc)
            @nexprs 8 i -> y_i = c0 + i <= w ? buf[o + (c0 + i - 1)*n] : zero(T)
            if upper
                for k in 1:c0
                    xk = buf[o + (k - 1)*n]
                    @nexprs 8 i -> (y_i = muladd(-xk, sh[k, c0 + i], y_i))
                end
                @nexprs 8 i -> begin
                    @nexprs 8 q -> (q < i && (y_i = muladd(-y_q, sh[c0 + q, c0 + i], y_i)))
                    y_i = y_i/sh[c0 + i, c0 + i]
                end
            else
                for k in c0 + TRSMCHUNK + 1:w
                    xk = buf[o + (k - 1)*n]
                    @nexprs 8 i -> (y_i = muladd(-xk, sh[k, c0 + i], y_i))
                end
                @nexprs 8 ii -> begin
                    @nexprs 8 q -> (q > 9 - ii &&
                        (y_{9 - ii} = muladd(-y_q, sh[c0 + q, c0 + 9 - ii], y_{9 - ii})))
                end
            end
            @nexprs 8 i -> (c0 + i <= w && (buf[o + (c0 + i - 1)*n] = y_i))
        end
    end
    return
end
# the columns of a chunk of `blocktrsmkernel!`, the width its products unroll
const TRSMCHUNK = 8
const BLOCKTRSMTHREADS = 128
function blocktrsm!(buf::CuVector{T}, table, b0::Int, count::Int, n::Int, j0::Int, w::Int,
        upper::Bool) where {T}
    count > 0 || return buf
    @cuda threads = BLOCKTRSMTHREADS blocks = (cld(n, BLOCKTRSMTHREADS), count) blocktrsmkernel!(buf,
        table, b0, n, j0, w, Val(upper))
    return buf
end


# the single block calls of a level of one block (`JosephsonCircuits.StructuredLU`):
# cuSOLVER's LU of the block at offset `o` of `buf`, its pivots to
# `pivots[p]` and its status to `status[q]`; cuBLAS's triangular solve of
# one panel
for (bufname, lufname, trsm, T) in (
        (:cusolverDnSgetrf_bufferSize, :cusolverDnSgetrf, :cublasStrsm_v2, :Float32),
        (:cusolverDnDgetrf_bufferSize, :cusolverDnDgetrf, :cublasDtrsm_v2, :Float64))
    @eval begin
        function singlelu!(buf::CuVector{$T}, o::Int, n::Int, pivots::CuVector{Cint}, p::Int,
                status::CuVector{Cint}, q::Int)
            dh = CUDA.CUSOLVER.dense_handle()
            A = pointer(buf, o + 1)
            lwork = Ref{Cint}(0)
            CUDA.CUSOLVER.$bufname(dh, n, n, A, n, lwork)
            work = CuVector{$T}(undef, max(1, lwork[]))
            CUDA.CUSOLVER.$lufname(dh, n, n, A, n, work, pointer(pivots, p), pointer(status, q))
            CUDA.unsafe_free!(work)
            return buf
        end
        # `B := B inv(op)` for the upper triangle of the block at `a` or its unit lower one,
        # B the panel at `b`
        function singletrsm!(buf::CuVector{$T}, a::Int, b::Int, n::Int, uplo::Char, unit::Bool,
                c::CuVector{$T})
            CUBLAS.$trsm(CUBLAS.handle(), CUBLAS.CUBLAS_SIDE_RIGHT,
                uplo == 'U' ? CUBLAS.CUBLAS_FILL_MODE_UPPER : CUBLAS.CUBLAS_FILL_MODE_LOWER,
                CUBLAS.CUBLAS_OP_N, unit ? CUBLAS.CUBLAS_DIAG_UNIT : CUBLAS.CUBLAS_DIAG_NON_UNIT,
                n, n, scalar(c, 1), pointer(buf, a + 1), n, pointer(buf, b + 1), n)
            return buf
        end
    end
end


# the register LUs of the level elimination (`lukernel`) of `count` blocks of
# `n` rows, from row `start` of `items` (the offset of a block, the first of
# its rows' origins, its order and its position)
function registerlu!(buf::CuVector{T}, items::CuVector{<:Integer}, start::Int, count::Int,
        n::Int, origin::CuVector{Int32}, status) where {T}
    kern = lukernel(T, n)
    @cuda threads = LUTHREADS blocks = (count, 1) maxthreads = LUTHREADS kern(buf, origin,
        items, start, 0, status)
    return buf
end
# The solves of the blocks of `count` dense pivots against their LUs, one
# block of threads each (`lusolve!`): the rows of `items` (from `rstart`)
# give the offset of each pivot and of its origins, `steps` (from `sstart`)
# its position in the work vector `Y`
function pivotlusolve!(buf::CuDeviceVector{T}, Y, origin, items, steps, n::Int, rstart::Int,
        sstart::Int) where {T}
    tri = CuStaticSharedArray(T, 32*33)
    @inbounds begin
        g = Int(blockIdx().x)
        doff = Int(items[4(rstart + g - 1) - 3]); ooff = Int(items[4(rstart + g - 1) - 2])
        yo = Int(steps[2(sstart + g - 1)])
        t = Int(threadIdx().x) - 1
        w = CuDynamicSharedArray(T, n)
        lusolve!(w, 0, Y, yo, buf, doff, n, origin, ooff, t, LEVELTHREADS, tri)
        for r in t:LEVELTHREADS:n-1
            Y[yo + r + 1] = w[r+1]
        end
    end
    return
end
function pivotlusolves!(Y::CuVector{T}, buf::CuVector{T}, origin, items, steps, n::Int,
        rstart::Int, sstart::Int, count::Int) where {T}
    count > 0 || return Y
    args = (buf, Y, origin, items, steps, n, rstart, sstart)
    kernel = @cuda launch = false pivotlusolve!(args...)
    shmem = n*sizeof(T)
    sharedoptin!(kernel, shmem)
    kernel(args...; threads = LEVELTHREADS, blocks = count, shmem)
    return Y
end

include("JosephsonCircuitsCUDAExt/structuredsweep.jl")

import JosephsonCircuits
using JosephsonCircuits.PrecompileTools: @compile_workload

computecapability(device) = (c = CUDA.capability(device); "sm_$(c.major)$(c.minor)")

# the default device paths: a pump solve of two tones with direct current,
# whose default preconditioner factorizes the full Jacobian's structure, its
# linearized sweep on the structured factors the sweep takes by default
# (`linearizedfactorization`), and the transient's default method; the
# sweep factorized by cuDSS (`factorization = CUDSSFactorization()`) is not
# the default and compiles at its first call. The line is long enough that
# a reduction over its unknowns takes two passes, as a device's does, each
# a kernel of its own
function deviceworkload()
    JC = JosephsonCircuits
    net = Any[("P1", "1", "0", JC.Port(1; Z0 = 50.0))]
    for i in 1:32
        a, b, r = string(i), string(i + 1), "r$(i)"
        push!(net, ("J$(i)", a, b, JC.JosephsonJunction(JC.IctoLj(3.4e-6))),
            ("Cj$(i)", a, b, JC.Capacitor(55e-15)), ("Cg$(i)", b, "0", JC.Capacitor(30e-15)),
            ("Cc$(i)", b, r, JC.Capacitor(15e-15)), ("Cr$(i)", r, "0", JC.Capacitor(2.8e-12)),
            ("Lr$(i)", r, "0", JC.Inductor(170e-12)))
    end
    push!(net, ("P2", "33", "0", JC.Port(2; Z0 = 50.0)))
    sources = [(mode = (1, 0), port = 1, current = 1.1e-6), (mode = (0, 1), port = 1, current = 1.1e-6)]
    line = JC.Circuit(net)
    pump = JC.hbnlsolve((2pi*7.12e9, 2pi*6.4e9), (3, 2), sources, line; dc = true, odd = true,
        even = true, backend = CUDABackend())
    JC.hblinsolve(2pi .* collect(range(4.5e9, 5.0e9; length = 5)), line; nonlinear = pump,
        Nmodulationharmonics = (1, 1), threewavemixing = true, fourwavemixing = true,
        backend = CUDABackend())
    jpa = JC.Circuit([("P1", "1", "0", JC.Port(1; Z0 = 50.0)), ("C1", "1", "2", JC.Capacitor(100e-15)),
        ("Lj1", "2", "0", JC.JosephsonJunction(1000e-12)), ("C2", "2", "0", JC.Capacitor(1000e-15))])
    drive = JC.TransientSource(1, t -> t <= 0 ? 0.0 : 0.005e-6*sinpi(2*4.75e9*t))
    JC.transientsolve(JC.transientproblem(jpa; sources = [drive]), (0.0, 1e-9); dt = 2e-12,
        backend = CUDABackend())
    CUDA.synchronize()
    return nothing
end

# The extension runs the default device paths when it precompiles on a
# machine with a functional device, so that their host code and kernels
# are compiled with it; without one nothing runs, and the paths compile at
# their first call. `WORKLOADTARGET` is the compute capability the workload
# ran on, `nothing` when it did not run.
const WORKLOADTARGET = JosephsonCircuits.precompiledevice(CUDA.functional, "CUDA") do
    @compile_workload deviceworkload()
    return computecapability(CUDA.device())
end

function __init__()
    # the kernels compiled for another device compile again at their first
    # call on this one
    if WORKLOADTARGET !== nothing && CUDA.functional() &&
            !any(d -> computecapability(d) == WORKLOADTARGET, CUDA.devices())
        @info "The CUDA extension precompiled its device paths on a $(WORKLOADTARGET) device; " *
            "their kernels compile again at their first call on this node's devices"
    end
end

end # module
