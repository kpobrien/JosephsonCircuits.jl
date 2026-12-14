# The threads of the session, which the sweeps over frequencies, the
# batches of conditions, the network connections and the fits share: the
# chunks of work a batch is split into, run on tasks of their own with the
# first failure reported as the whole would meet it, and the number of
# BLAS threads, held at one while the threads factorize on their own.

# The split of a host batch into one share per thread, for the work which
# keeps a workspace for each share and budgets memory by their number
# (the noise and the gain of a transient batch, the pole monodromy). The
# conditions of a batch are independent of one another, so the whole
# step parallelizes this way, not only the assembly, the factorization
# and the solve, and the arrays of the batch are filled in place through
# views, so nothing is copied to put the batch back together. A device
# keeps the one chunk it has always had: its batch is already the
# parallelism, and driving one device from several tasks at once is not
# how the package uses it.
function batchchunks(backend, N::Integer)
    (backend isa CPU && N > 1) || return [1:N]
    nc = min(Base.Threads.nthreads(), N)
    nc > 1 || return [1:N]
    return [round(Int, (k - 1)*N/nc) + 1:round(Int, k*N/nc) for k in 1:nc]
end

# The chunks a host steps a batch in, which the workers of `runqueue`
# take one after another: the batch split evenly into as few chunks as
# keep each within the cache a worker has to itself, `bytes` the working
# set of one condition, and into at least one chunk per worker. Stepping
# several conditions as one system pays the fixed work of a step, its
# calls, products and broadcasts, once for all of them, which is most of
# a small circuit's step; but every iteration then sweeps the factors and
# states of all of them, and once those outgrow the cache the threads
# wait on memory. A circuit whose condition fills that cache alone steps
# one condition per chunk, so a worker holds one condition at a time
# whatever the size of the batch, and so does a batch whose working set
# is not given. A device keeps the one chunk its batch is.
function conditionchunks(backend, N::Integer, bytes::Real = Inf; cache::Integer = workercache())
    backend isa CPU || return [1:N]
    fits = max(floor(Int, min(cache/bytes, N)), 1)
    nc = clamp(cld(N, fits), queueworkers(backend, N), N)
    return [round(Int, (k - 1)*N/nc) + 1:round(Int, k*N/nc) for k in 1:nc]
end

# The bytes of cache a worker of a host batch has to itself, which
# `conditionchunks` keeps a chunk's conditions within: a hardware thread's
# share of the second level cache, its size over the logical processors
# which share it, as the system reports it (Linux's sysfs, macOS's
# sysctl), or `ASSUMEDWORKERCACHE` where it reports none. Read once a
# process: the value a precompiled image holds is the compiling
# process's, which another process reads again; the bytes are published
# before the process, so a thread which finds its process finds its bytes.
const WORKERCACHEBYTES = Threads.Atomic{Int}(0)
const WORKERCACHEPROCESS = Threads.Atomic{Int}(0)
function workercache()
    WORKERCACHEPROCESS[] == getpid() && return WORKERCACHEBYTES[]
    reported = Sys.islinux() ? linuxcache() : Sys.isapple() ? applecache() : nothing
    bytes = isnothing(reported) || reported <= 0 ? ASSUMEDWORKERCACHE : reported
    WORKERCACHEBYTES[] = bytes
    WORKERCACHEPROCESS[] = getpid()
    return bytes
end

# The cache a worker has to itself where the system does not report it: a
# hardware thread's half of a 256 KiB second level cache, the smallest
# that current desktop and server processors give a core.
const ASSUMEDWORKERCACHE = 128*1024

# the second level cache of the first processor in Linux's sysfs over the
# processors listed as sharing it, or nothing
function linuxcache(dir::AbstractString = "/sys/devices/system/cpu/cpu0/cache")
    isdir(dir) || return nothing
    for index in readdir(dir)
        files = joinpath.(dir, index, ("level", "type", "size", "shared_cpu_list"))
        all(isfile, files) || continue
        level, type, size, shared = readchomp.(files)
        (level == "2" && type in ("Data", "Unified")) || continue
        m = match(r"^(\d+)([KMG]?)$", size)
        sharing = sum(split(shared, ','); init = 0) do r
            ends = tryparse.(Int, split(r, '-'))
            any(isnothing, ends) ? 0 : last(ends) - first(ends) + 1
        end
        (isnothing(m) || sharing < 1) && return nothing
        return parse(Int, m[1])*1024^(findfirst(==(m[2]), ("", "K", "M", "G")) - 1) ÷ sharing
    end
    return nothing
end

# the second level cache of macOS's first (performance) cores over the
# cores sharing it, or of a core over its hardware threads, or nothing
function applecache()
    size, sharing = sysctlinteger("hw.perflevel0.l2cachesize"), sysctlinteger("hw.perflevel0.cpusperl2")
    if isnothing(size) || isnothing(sharing)
        size, logical, physical = sysctlinteger("hw.l2cachesize"), sysctlinteger("hw.logicalcpu"), sysctlinteger("hw.physicalcpu")
        (isnothing(size) || isnothing(logical) || isnothing(physical)) && return nothing
        sharing = cld(logical, max(physical, 1))
    end
    return size ÷ max(sharing, 1)
end

# an integer sysctl value of macOS by name, or nothing
function sysctlinteger(name::String)
    value, bytes = Ref{Int64}(0), Ref{Csize_t}(sizeof(Int64))
    status = ccall(:sysctlbyname, Cint, (Cstring, Ptr{Int64}, Ptr{Csize_t}, Ptr{Cvoid}, Csize_t),
        name, value, bytes, C_NULL, 0)
    return status == 0 ? value[] : nothing
end

# the workers a queue of `n` chunks runs on: the threads of the session on
# the host, at most one per chunk, and one on a device
queueworkers(backend, n::Integer) = backend isa CPU ? clamp(Base.Threads.nthreads(), 1, max(n, 1)) : 1

# the error the chunks' tasks met, out of the failure of the tasks the
# threaded batch reports it as: the failed steps of the chunks as the
# first of them, with the conditions of every chunk which failed there,
# or else the first other error
function chunkerror(err::CompositeException)
    isempty(err.exceptions) && return err
    steps = TransientStepError[]
    for e in err.exceptions
        c = chunkerror(e)
        c isa ChunkAborted && continue
        c isa TransientStepError || return c
        push!(steps, c)
    end
    isempty(steps) && return err
    step = minimum(e -> e.step, steps)
    at = filter(e -> e.step == step, steps)
    return TransientStepError(step, first(at).time, sort!(reduce(vcat, [e.conditions for e in at])), first(at).cause)
end
chunkerror(err::TaskFailedException) = chunkerror(err.task.result)
chunkerror(err) = err

# The chunks of one `runchunks` share a flag, the step past which none
# goes on, kept in each chunk's task storage so that the stepping loops
# read it without an argument (`checkchunks`). A chunk whose step fails
# lowers it to that step: the others step on up to it, where a failure
# of theirs would still be the first, and stop there rather than at the
# end, so the error is the one the whole batch would meet. Any other
# error lowers it to zero, and a chunk stopped by it throws
# `ChunkAborted`, which the chunks' error leaves out.
struct ChunkAborted <: Exception end
const CHUNKFLAG = :transientchunkflag

# the stop of a chunk at a step past the flag its task holds, if it holds
# one; a step counts forward in a solve and a tangent and backward in an
# adjoint, whose errors all lower the flag to zero
function checkchunks(step::Integer)
    flag = get(task_local_storage(), CHUNKFLAG, nothing)
    flag isa Threads.Atomic{Int} && step > flag[] && throw(ChunkAborted())
    return nothing
end

# `f(k, chunk)` for every chunk of conditions, returned as a vector: on
# the calling task for one chunk, and otherwise each chunk on a task of
# its own across the threads of the session, which stop after a failure
# as the flag above says, a failure thrown as the chunks' error (see
# `chunkerror`). `f` is called once a chunk, and compiled for its own
# type; this is compiled once whatever closure it is given.
function runchunks(@nospecialize(f), chunks)
    length(chunks) == 1 && return Any[f(1, only(chunks))]
    each = Vector{Any}(undef, length(chunks))
    flag = Threads.Atomic{Int}(typemax(Int))
    try
        Base.Threads.@sync for (k, ch) in enumerate(chunks)
            Base.Threads.@spawn begin
                task_local_storage(CHUNKFLAG, flag)
                try
                    each[k] = f(k, ch)
                catch err
                    err isa ChunkAborted || Threads.atomic_min!(flag, err isa TransientStepError ? err.step : 0)
                    rethrow()
                end
            end
        end
    catch err
        throw(chunkerror(err))
    end
    return each
end

# the chunks the workers of `runqueue` take, what they return, the next to
# take and the failures met, with the flag of `runchunks`
struct ChunkQueue
    f::Any
    chunks::Any
    each::Vector{Any}
    flag::Threads.Atomic{Int}
    next::Threads.Atomic{Int}
    failures::Vector{Any}
    failed::ReentrantLock
end

# `f(w, k, chunk)` for every chunk of `chunks`, returned as a vector, on
# `nworkers` workers, each on a task of its own taking the next chunk
# when it is done with one, `w` the worker, whose workspace the chunk may
# use. The chunks share the flag of `runchunks`: a chunk whose step fails
# lowers it, the chunks after it still run up to that step, where a
# failure of theirs would still be the first, and any other error stops
# every worker; the error is the one the whole batch would meet. One
# chunk runs on the calling task as it is. Inferred for no `f` and no
# chunks in particular, so that it compiles once whatever it is given.
Base.@nospecializeinfer function runqueue(@nospecialize(f), @nospecialize(chunks), nworkers::Int)
    n = length(chunks)::Int
    n == 1 && return Any[f(1, 1, chunks[1])]
    queue = ChunkQueue(f, chunks, Vector{Any}(undef, n), Threads.Atomic{Int}(typemax(Int)),
        Threads.Atomic{Int}(1), Any[], ReentrantLock())
    nw = clamp(nworkers, 1, n)
    if nw == 1
        saved = get(task_local_storage(), CHUNKFLAG, nothing)
        try
            queueworker(queue, 1)
        finally
            isnothing(saved) ? delete!(task_local_storage(), CHUNKFLAG) : task_local_storage(CHUNKFLAG, saved)
        end
    else
        Base.Threads.@sync for w in 1:nw
            Base.Threads.@spawn queueworker(queue, w)
        end
    end
    isempty(queue.failures) || throw(chunkerror(CompositeException(queue.failures)))
    return queue.each
end

# a worker of `runqueue`: the next chunk until there is none, or until an
# error other than a failed step has stopped them all
function queueworker(queue::ChunkQueue, w::Int)
    task_local_storage(CHUNKFLAG, queue.flag)
    n = length(queue.each)
    while true
        k = Threads.atomic_add!(queue.next, 1)
        (k > n || queue.flag[] == 0) && break
        try
            queue.each[k] = queue.f(w, k, queue.chunks[k])
        catch err
            err isa ChunkAborted && continue
            Threads.atomic_min!(queue.flag, err isa TransientStepError ? err.step : 0)
            lock(queue.failed)
            try
                push!(queue.failures, err)
            finally
                unlock(queue.failed)
            end
        end
    end
    return nothing
end

# The number of BLAS threads is a setting of the whole process, so the
# sweeps and host Newton-Krylov iterations which run with one are counted:
# the first to start saves the setting and the last to finish restores it,
# which is right however many run at once and however they end.
const BLASLIMITED = Ref(0)
const BLASSAVED = Ref(1)
const BLASLIMITLOCK = ReentrantLock()

function withoneblasthread(f)
    lock(BLASLIMITLOCK) do
        if BLASLIMITED[] == 0
            BLASSAVED[] = BLAS.get_num_threads()
            BLAS.set_num_threads(1)
        end
        BLASLIMITED[] += 1
    end
    try
        return f()
    finally
        lock(BLASLIMITLOCK) do
            BLASLIMITED[] -= 1
            BLASLIMITED[] == 0 && BLAS.set_num_threads(BLASSAVED[])
        end
    end
end
# `f()` with the session's BLAS threads within a `withoneblasthread` of the
# calling task which is the only one held, its hold given up meanwhile and
# taken again however `f` ends: a host iteration's preconditioner refresh,
# whose large dense blocks take the BLAS threads. Under another hold, a
# sweep's or a concurrent solve's, the count stays at one.
function withsessionblasthreads(f)
    lifted = lock(BLASLIMITLOCK) do
        BLASLIMITED[] == 1 || return false
        BLASLIMITED[] = 0
        BLAS.set_num_threads(BLASSAVED[])
        return true
    end
    lifted || return f()
    try
        return f()
    finally
        lock(BLASLIMITLOCK) do
            if BLASLIMITED[] == 0
                BLASSAVED[] = BLAS.get_num_threads()
                BLAS.set_num_threads(1)
            end
            BLASLIMITED[] += 1
        end
    end
end

# The host never launches a kernel of the CPU backend: the work items of a
# kernel run there as a loop of the item function the kernel calls, and a
# zeroed array is a plain `zeros`; a device takes the kernels. (A launch on
# the CPU backend costs more task scheduling than a small map or assembly
# costs, and the callers of one lose their precompiled code at load on the
# backends of KernelAbstractions 0.10.)

# a zeroed array on `backend`, allocated and filled on a device rather than
# by `KernelAbstractions.zeros`, so that a caller whose backend is not
# inferred keeps no edge to the CPU backend's fill kernel
backendzeros(::CPU, ::Type{T}, dims...) where {T} = zeros(T, dims...)
backendzeros(backend::Backend, ::Type{T}, dims...) where {T} =
    fill!(KernelAbstractions.allocate(backend, T, dims...), zero(T))

# `item!(args..., i)` for every `i` in `1:n` on the host: a plain loop, or,
# with several threads and more than `hostlooplimit` items, the range split
# evenly over the session's threads. A kernel's items write disjoint
# entries, so they run in any order.
function hostitems!(item!::F, n::Integer, args::Vararg{Any,N}) where {F,N}
    nt = Threads.nthreads()
    if nt == 1 || n <= hostlooplimit
        for i in 1:n
            item!(args..., i)
        end
    else
        @sync for r in Iterators.partition(1:n, cld(n, nt))
            Threads.@spawn for i in r
                item!(args..., i)
            end
        end
    end
    return nothing
end

# the item count up to which the host runs the items of a kernel on the
# calling task even with threads available: spawning tasks costs more than
# the items
const hostlooplimit = 1 << 16

# `item!(args..., i)` for every `i` in `1:n`: the host's items on the host,
# and on a device `kernel`, whose work item `i` calls the same `item!`, in
# work groups of `groupsize`
function foreachitem!(item!::F, kernel::K, backend, n::Integer,
        args::Vararg{Any,N}; groupsize::Integer = 64) where {F,K,N}
    if backend isa CPU
        hostitems!(item!, n, args...)
    elseif n > 0
        launch(kernel(backend, groupsize), args...; ndrange = n)
    end
    return nothing
end

# the launch of a kernel where the backend or the arrays are not inferred:
# behind a barrier, so that the caller's compiled code does not stand on
# what `KernelAbstractions` launches for types unknown, which the methods
# of a package loaded later replace
launch(kernel, args...; ndrange) = (Base.invokelatest(kernel, args...; ndrange); nothing)
