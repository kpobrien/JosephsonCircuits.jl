# The solve in time: the scaled system of a problem at one step and rule,
# the entries of `transientsolve` with their check of the start, and the
# Newton engine of the step; the Lobatto IIIA rule, defined in
# lobatto.jl, steps in batch.jl. Each implicit step is solved by Newton on the
# Jacobian of harmonic balance at one mode with the linear term of the
# step folded in. The system is scaled by the problem's `Lscale`, and lives on the backend the
# solve runs on: the products are the package's sparse products, the
# Jacobian is assembled by its plan, and the factorization is its KLU or
# cuDSS.

"""
    AbstractTransientIntegrator

The methods [`transientsolve`](@ref) chooses between: the package's own
stepping rule, [`LobattoIIIA`](@ref), or
[`WRspice`](@ref), which runs the same problem through the WRSPICE
simulator.
"""
abstract type AbstractTransientIntegrator end

# The step's factorization when none is given: KLU on the CPU, and on a
# device the batched LU, whose cost grows slowly with the conditions of a
# batch. In the step, Newton's residual check catches what a solve leaves;
# the tangent and the adjoint solve once per step without such a check, to
# the accuracy of their factorization.
transientfactorization(backend::Backend) =
    backend isa CPU ? KLUFactorization() : BatchedLUFactorization()

# the step's factorization: the one given, or the backend's default
steppingfactorization(factorization, backend::Backend) =
    isnothing(factorization) ? transientfactorization(backend) : factorization

# The factorization of the systems the stepping factorization does not
# solve, the noise's operators and the host's real stage pairs of the
# tangent and the adjoint (a device's take the batched LU under it, see
# `stagefactorsteps!`): the stepping one, or under the batched LU the
# backend's pivoting factorization.
pivotingfactorization(sys) = sys.factorization isa BatchedLUFactorization ?
    (sys.backend isa CPU ? KLUFactorization() : CUDSSFactorization()) : sys.factorization

# The products of a step. A device product is launched without the full
# device synchronization the package's `mul!` performs after each kernel:
# the work of a step is ordered by the stream it is launched on, and a
# host read (a norm, a copy) waits for it, so the synchronization only
# holds the host back between launches.
stepmul!(y, A::SparseMatrixCSC, x) = mul!(y, A, x)
function stepmul!(y::AbstractVector, A::DeviceValuedSparseMatrix, x::AbstractVector)
    backend = KernelAbstractions.get_backend(A.nzval)
    launch(devicecsrmulkernel!(backend, 64), y, rowpointer(A), columnindices(A), A.nzval, x;
        ndrange = size(A, 1))
    return y
end
function stepmul!(Y::AbstractMatrix, A::DeviceValuedSparseMatrix, X::AbstractMatrix)
    backend = KernelAbstractions.get_backend(A.nzval)
    launch(devicecsrmulmatrixkernel!(backend, (64, 1)), Y, rowpointer(A), columnindices(A), A.nzval, X;
        ndrange = (size(A, 1), size(X, 2)))
    return Y
end

# The elements of the matrix `A` of a term `A x` of the node equations,
# a weighted Laplacian over the first `nn` unknowns, the node fluxes,
# plus the elements to ground, bordered by the rows and columns of the
# auxiliary currents: the magnitude of the element between two nodes off
# the diagonal, of a node's elements to ground, its row's sum over the
# nodes, on it, and the magnitude of every entry of an auxiliary row or
# column negated, which marks it as read on its own unknown.
function pairmagnitudes(A::SparseMatrixCSC, nn::Int)
    is, js, vs = findnz(A)
    ground = zeros(size(A, 1))
    for (i, j, a) in zip(is, js, vs)
        i <= nn && j <= nn && (ground[i] += a)
    end
    for q in eachindex(vs)
        i, j = is[q], js[q]
        vs[q] = i > nn || j > nn ? -abs(vs[q]) : i == j ? 0.0 : abs(vs[q])
    end
    return sparse(vcat(is, 1:nn), vcat(js, 1:nn), vcat(vs, abs.(view(ground, 1:nn))), size(A)...)
end

# the elements `B` of `pairmagnitudes` of the rows outside the
# inertialess directions and of the rows within them, in the order of
# the system's fields
function pairrows(B::SparseMatrixCSC, inertialess)
    point = falses(size(B, 1))
    for z in inertialess
        point[z] .= true
    end
    is, js, vs = findnz(B)
    at = point[is]
    part = keep -> dropzeros!(sparse(is[keep], js[keep], vs[keep], size(B)...))
    return part(.!at), part(at)
end

# the magnitude of the term of the entry `b` of `pairmagnitudes` in row
# `i` and column `j` at the values `xi` and `xj` of their unknowns
@inline pairterm(b, i, j, xi, xj) = abs(b)*abs(ifelse(i == j || b < 0, xj, xj - xi))

# The magnitudes of the elements' terms in each row of `A x` into `out`,
# with `B` of `pairmagnitudes`: an element between two nodes carries the
# difference of their values and one to ground its node's, so the terms
# of two nodes an element ties are those of what it carries, nothing
# where they move together, and not the products of the matrix' entries
# with each value, which cancel there to the nodes' own elements to
# ground however large the tie, and which a common value of a
# subnetwork nothing ties to ground would enter; an auxiliary current
# and the rows of one are read entry by entry.
function pairterms!(out::AbstractVecOrMat, B::SparseMatrixCSC, x::AbstractVecOrMat)
    rows, vals = rowvals(B), nonzeros(B)
    fill!(out, 0.0)
    @inbounds for k in axes(x, 2), j in axes(B, 2), q in nzrange(B, j)
        i = rows[q]
        out[i, k] += pairterm(vals[q], i, j, x[i, k], x[j, k])
    end
    return out
end

# `y + alpha A x`, on a device through `work` of the size of `y`
stepmuladd!(y, A::SparseMatrixCSC, x, alpha, work) = mul!(y, A, x, alpha, 1.0)
function stepmuladd!(y, A::DeviceValuedSparseMatrix, x, alpha, work)
    stepmul!(work, A, x)
    y .+= alpha .* work
    return y
end

# `y = beta z + A x`, `y` may be `z`; on a device in one kernel
function stepmulshift!(y, A::SparseMatrixCSC, x, z, beta)
    if y === z
        y .*= beta
        mul!(y, A, x, 1.0, 1.0)
    else
        mul!(y, A, x)
        y .+= beta .* z
    end
    return y
end
function stepmulshift!(y::AbstractMatrix, A::DeviceValuedSparseMatrix, x::AbstractMatrix, z::AbstractMatrix, beta)
    backend = KernelAbstractions.get_backend(A.nzval)
    devicecsrshiftkernel!(backend, (64, 1))(y, rowpointer(A), columnindices(A), A.nzval, x, z, beta;
        ndrange = (size(A, 1), size(x, 2)))
    return y
end

@kernel function devicecsrshiftkernel!(y, @Const(rowptr), @Const(colind), @Const(nzval), @Const(x), z, beta)
    i, j = @index(Global, NTuple)
    @inbounds begin
        s = zero(eltype(y))
        for e in Int(rowptr[i]):Int(rowptr[i + 1]) - 1
            s += nzval[e]*x[Int(colind[e]), j]
        end
        y[i, j] = beta*z[i, j] + s
    end
end

# a host sparse matrix, or its values on the backend in the row order a
# device product and a device factorization read
devicesparse(A::SparseMatrixCSC, ::CPU) = A
function devicesparse(A::SparseMatrixCSC, backend::Backend)
    At = sparse(transpose(A))
    pattern = DeviceSparsePattern(tobackend(backend, copy(SparseArrays.getcolptr(At))),
        tobackend(backend, copy(rowvals(At))), size(At)...)
    return DeviceValuedSparseMatrix(pattern, tobackend(backend, copy(nonzeros(At))))
end

"""
    TransientSystem

The scaled system of a [`TransientProblem`](@ref) at one step size and
one stepping rule, on one backend: the padded and scaled capacitance,
conductance and augmented inverse inductance matrices, the junction
incidence and coefficients, the drive injection, the port readout, the
real Jacobian plan of harmonic balance at one mode carrying the real part
of the stage matrix, the Jacobian it fills and the factorization of it,
the projection onto the algebraic constraints which a start is checked
against, and the stage data of the Lobatto IIIA rule. Built by
[`transientsystem`](@ref); [`transientsolve`](@ref), the tangent and the
adjoint all step on it.
"""
struct TransientSystem{B, M, MJ, V, J, P, G, RM, RB}
    problem::TransientProblem
    backend::B
    method::AbstractTransientIntegrator
    h::Float64
    Lscale::Float64
    # the scaled matrices, on the backend
    C::M
    G::M
    L::M
    # the transposes of the conductance and the stiffness, which the
    # scattering blocks make unsymmetric
    Gt::M
    Lt::M
    # the largest absolute row or column sums of `C`, `G`, `L`, of the
    # junction stamp `|RJ'| lmolj |RJ|` and of `RJ'`, which bound the
    # rounding of a product with each by the size of what it multiplies: a
    # product cancels along an algebraic direction, and its result then
    # understates the rounding in it, so a convergence test that stops at
    # roundoff reads these; and the entrywise magnitudes of those matrices
    # and of the junction incidence, which bound it row by row where the
    # sums, pairing the largest row of one with the largest entry of the
    # other whatever rows they are in, do not suffice
    rowsums::NTuple{5, Float64}
    Cabs::M
    Gabs::M
    Labs::M
    # the elements of the capacitance and of the stiffness, between two
    # nodes and to ground, which weigh the capacitors' and the inductors'
    # terms a row's tolerance reads (see `pairterms!`): those of the rows
    # a step integrates, read at its start, and those of the rows of the
    # inertialess directions, the algebraic equations, read at the point
    # an iteration has reached (see `stagetolerance!`); and the magnitudes
    # of the junction incidence's transpose, which weigh the junctions'
    # currents, of the same rows
    Cpairs::M
    Cpoint::M
    Lpairs::M
    Lpoint::M
    RJtstart::MJ
    RJtpoint::MJ
    RJabs::MJ
    RJtabs::MJ
    # the junction incidence, its transpose and the coefficients Lscale/Lj
    RJ::MJ
    RJt::MJ
    lmolj::V
    # the drive injection, scaled, and the constant current
    injection::M
    constant::V
    # the rational blocks: the scatter of a wave source on the rows of
    # the port rates and port currents of every block, scaled
    blockscatter::M
    # the lines: the injection of the currents their arriving waves force,
    # scaled, and the gather of the rates across their ports
    lineinjection::M
    linegather::M
    linescatter::M
    # the port terminals as a difference matrix, the impedances and the
    # termination conductances
    ports::M
    portst::M
    portdrives::M
    portimpedances::V
    portconductances::V
    # the Jacobian plan, its matrix and the factorization method, untyped:
    # the steps call it through holders that are untyped already, so the
    # system's type, and with it every stepper's and response's, is one
    # whatever method the caller chooses
    plan::P
    jacobian::J
    factorization::AbstractFactorization
    # The current-phase relation of every junction, on the backend. The
    # empty table is every junction sinusoidal,
    # which is every circuit that does not ask for another, and the steps
    # then take the `sin` and `cos` they always did. A table rather than a
    # `nothing` so that the type of a system does not depend on what the
    # circuit holds.
    relations::JunctionRelations{RM, RB}
    # The projection onto the algebraic constraints a junction or a source
    # touches, which a start is checked against and projected onto, nothing
    # without any, as a union within the backend's types: the system's
    # type, and with it the stepper's and every response's, is then the
    # backend's alone, so a circuit with a constraint runs on the code
    # compiled for one without, and a presence check is a branch rather
    # than a specialization.
    projection::Union{Nothing, ConstraintProjection{M, M}}
    # the stage data of the Lobatto IIIA rule; a type parameter, so that
    # the step loop reading the tableau is typed
    collocation::G
    # The only constructor, and it takes the parameters: `M` sits in the
    # union field of the projection as well as in plain ones, and solving
    # it against that union is what the default constructor would spend
    # its inference on, at every use of the system. `transientsystem`
    # reads the parameters off the arrays it built.
    TransientSystem{B, M, MJ, V, J, P, G, RM, RB}(args...) where {B, M, MJ, V, J, P, G, RM, RB} =
        new{B, M, MJ, V, J, P, G, RM, RB}(args...)
end

# the parameters of a relations table, for the system's
relationparameters(::JunctionRelations{RM, RB}) where {RM, RB} = (RM, RB)

"""
    TransientReuse()

What a transient solve builds and a later solve, tangent or adjoint of
the same problem at the same step, rule and backend takes over rather
than building again: the scaled [`TransientSystem`](@ref) with its
Jacobian plan, the factorization of the step matrix as it was left, and
the workspaces of the tangent and adjoint, one per chunk of conditions, with
their stage factorizations and the stepper a record of checkpoints is
replayed on, taken over by a later tangent or adjoint of the same shape
and, for a sensitivity, the same components in the same order; and for
the noise and the gain on the host, the reuses of the other threads'
workers, kept the same way. Pass one as
`reuse` to [`transientsolve`](@ref), [`transienttangent`](@ref) and
[`transientadjoint`](@ref). The kept system serves every problem of one
compiled circuit driving the same targets, the problems of one batch
(see [`transientproblem`](@ref)), so a sweep of drives keeps it; a solve
of another circuit, or at another step, rule or backend, replaces it.
The counterpart of the
harmonic balance solver's reuse between the solves of an [`hbcache`](@ref).
The kept objects are mutable and belong to one solve at a time: do not
share a reuse between concurrent solves.
"""
mutable struct TransientReuse
    system::Any
    factor::Any
    tangent::Any
    adjoint::Any
    # the reuses of the other workers of a noise or a gain on the host,
    # on the same system
    children::Any
end
TransientReuse() = TransientReuse(nothing, nothing, nothing, nothing, nothing)

# the kept system when it is the one asked for, or a new one, kept
function transientsystem(reuse::Union{Nothing,TransientReuse}, p::TransientProblem, h::Real,
        method::AbstractTransientIntegrator, backend::Backend, factorization::AbstractFactorization)
    if !isnothing(reuse) && !isnothing(reuse.system)
        s = reuse.system
        if sharedsystem(s.problem, p) && s.h == Float64(h) && s.method === method &&
                s.backend == backend && s.factorization == factorization
            return s
        end
        reuse.factor = nothing
        reuse.tangent = nothing
        reuse.adjoint = nothing
        reuse.children = nothing
    end
    s = transientsystem(p, h, method, backend, factorization)
    isnothing(reuse) || (reuse.system = s)
    return s
end

"""
    transientsystem(problem, h, method, backend, factorization)

The [`TransientSystem`](@ref) of `problem` at the step `h` under `method`
on `backend`, factorizing with `factorization`.
"""
function transientsystem(p::TransientProblem, h::Real, method::AbstractTransientIntegrator,
        backend::Backend, factorization::AbstractFactorization)
    nm = p.matrices
    Ntot = length(p)
    Naux = p.Naux
    # the scale of the equations is the problem's, so that a state means
    # the same at every step
    Lscale = p.Lscale
    C, G, L, lineE = p.C, p.G, p.L, p.lineE
    for l in p.lines
        l.delay >= h || throw(ArgumentError(
            lazy"the transmission line at $(l.path) has a delay of $(l.delay) s, shorter than the step $(h) s; a step reads accepted history only, so reduce dt below the delay."))
    end
    Rbnm = hcat(nm.Rbnm, spzeros(eltype(nm.Rbnm), size(nm.Rbnm, 1), Naux))
    tab = rulecoefficients(method)
    # the real part of the complex stage matrix is the plan's linear term
    mu = complexeigenvalue(tab)
    alpha, beta = real((mu/h)^2), real(mu/h)
    K = spaddkeepzeros(spaddkeepzeros(scaledsparse(alpha, C), scaledsparse(beta, G)), L)
    # the blocks' unconverted responses at the stage frequency
    response = rationalmatrix(p, mu/h, Lscale, Ntot)
    checkstage(p, h, alpha, beta, response)
    # the junction rows of the incidence matrix and the coefficients
    Ljb = nm.Ljb
    RJ, lmolj = p.RJ, p.lmolj
    RJt = sparse(transpose(RJ))
    # the drives and the constant current, scaled: a current I enters the
    # node equations as Lscale*I/phi0
    injection = (Lscale/phi0) .* p.injection
    constant = (Lscale/phi0) .* p.constantcurrent
    lineinjection = (Lscale/phi0) .* lineE
    linegather = sparse(transpose(lineE))
    blockgather, blockscatter = transientblockmaps(p, Ntot, Lscale)
    # the port voltages as differences of node rates
    np = length(p.portimpedances)
    prow, pcol, pval = Int[], Int[], Float64[]
    for k in 1:np
        p.portpositive[k] > 0 && (push!(prow, k); push!(pcol, p.portpositive[k]); push!(pval, 1.0))
        p.portnegative[k] > 0 && (push!(prow, k); push!(pcol, p.portnegative[k]); push!(pval, -1.0))
    end
    ports = sparse(prow, pcol, pval, np, Ntot)
    portst = sparse(transpose(ports))
    # the drive current into each port: the drives on the port, summed
    driven = [k for (k, d) in enumerate(p.drives) if d.portindex > 0]
    portdrives = sparse([p.drives[k].portindex for k in driven], driven, ones(length(driven)), np, length(p.drives))
    # the real Jacobian of harmonic balance at one real mode: its pattern
    # is that of the stage matrix and the junction pairs, its linear term
    # the real part of the stage matrix, and the junction term the cosines
    # the plan reads
    devicej = !(backend isa CPU)
    ami = fill(1, 1, 1)
    amc = zeros(Int, 1, 1)
    layout = ModeLayout([true], Ntot)
    Z = spzeros(Float64, Ntot, Ntot)
    Nbranches = p.circuit.topology.Nbranches
    Jrs = realjacobianstructure(ami, amc, Ljb, Rbnm, 1, Nbranches, K, Z, Z,
        layout, Float64; transposed = devicej, backend)
    junctions = junctionstructure(Float64, ami, amc, Ljb, Lscale, Rbnm, 1,
        Nbranches, 1, backend)
    wzero = Diagonal(zeros(Ntot))
    plan = planstructurerealjacobian(Jrs, Float64, junctions, K, Z, Z, wzero,
        wzero, layout, backend; transposed = devicej)
    jacobian = devicej ? DeviceValuedSparseMatrix(Jrs, tobackend(backend, zeros(Float64, nnz(Jrs)))) : Jrs
    d = Base.Fix2(devicesparse, backend)
    v = Base.Fix1(tobackend, backend)
    # the imaginary part of the stage matrix, `Im((mu/h)^2) C + Im(mu/h) G`,
    # and the blocks' responses, on the pattern of the real Jacobian
    imvals = patternvalues(imag((mu/h)^2) .* C .+ imag(mu/h) .* G, Jrs, devicej)
    cjacobian = devicej ? DeviceValuedSparseMatrix(Jrs, tobackend(backend, zeros(ComplexF64, nnz(Jrs)))) :
        SparseMatrixCSC(size(Jrs)..., copy(SparseArrays.getcolptr(Jrs)), copy(rowvals(Jrs)), zeros(ComplexF64, nnz(Jrs)))
    rationalvals = patternvalues(response, Jrs, devicej)
    stages = rationalstages(p, tab, h)
    coupling = isempty(stages) ? nothing : rationalcoupling(p, stages, tab, h, Lscale, blockgather, blockscatter, backend)
    pumped = any(b -> !isempty(b.modulations), p.blocks)
    rule = collocation(tab, v(imvals), cjacobian, v(rationalvals), coupling, backend, pumped, factorization)
    Cd, RJd, lmoljd = d(C), d(RJ), v(lmolj)
    sums = A -> max(opnorm(A, 1), opnorm(A, Inf))
    rowsums = (sums(C), sums(G), sums(L), opnorm(RJt, Inf)*maximum(lmolj; init = 0.0)*opnorm(RJ, Inf), opnorm(RJt, Inf))
    # the algebraic directions partitioned for the projection
    partition = algebraicpartition(p, L, RJ, injection, lineinjection, blockscatter)
    relations = torelations(p.relations, v(zeros(0)))
    RM, RB = relationparameters(relations)
    return TransientSystem{typeof(backend), typeof(Cd), typeof(RJd), typeof(lmoljd), typeof(jacobian),
            typeof(plan), typeof(rule), RM, RB}(p, backend, method, Float64(h), Lscale,
        Cd, d(G), d(L), d(sparse(transpose(G))), d(sparse(transpose(L))), rowsums,
        d(abs.(C)), d(abs.(G)), d(abs.(L)), d.(pairrows(pairmagnitudes(C, p.Nnodal), p.inertialess))...,
        d.(pairrows(pairmagnitudes(L, p.Nnodal), p.inertialess))..., d.(pairrows(abs.(RJt), p.inertialess))...,
        d(abs.(RJ)), d(abs.(RJt)),
        RJd, d(RJt), lmoljd, d(injection), v(constant), d(blockscatter),
        d(lineinjection), d(linegather), d(lineE),
        d(ports), d(portst), d(portdrives), v(p.portimpedances), v(p.portconductances), plan, jacobian,
        factorization, relations,
        constraintprojection(p, G, L, RJ, lmolj, injection, constant, lineinjection, blockscatter, partition, backend),
        rule)
end

# a sparse matrix scaled with every stored entry kept, zero or not: the
# pattern of the step operator must hold every entry a block's rows can
# take, and a broadcast drops the ones that vanish at a particular value,
# as an ideal through's conductance entries do
scaledsparse(a, A::SparseMatrixCSC) = SparseMatrixCSC(A.m, A.n, copy(SparseArrays.getcolptr(A)), copy(rowvals(A)), a .* nonzeros(A))

# The maps of the rational blocks: the gather of the rate across each
# port and of each port current, as `(2 nports, n)` with the rates first,
# and the scatter of a source `2 eta` on the block's port current rows,
# scaled as the rows are, `(n, nports)`
function transientblockmaps(p::TransientProblem, Ntot::Int, Lscale::Float64)
    gi, gj, gv = Int[], Int[], Float64[]
    si, sj, sv = Int[], Int[], Float64[]
    offset = 0
    for b in p.blocks
        n = length(b.signal)
        for q in 1:n
            b.signal[q] > 0 && (push!(gi, offset + q); push!(gj, b.signal[q]); push!(gv, 1.0))
            b.ref[q] > 0 && (push!(gi, offset + q); push!(gj, b.ref[q]); push!(gv, -1.0))
            push!(gi, offset + n + q); push!(gj, b.auxbase + q); push!(gv, 1.0)
            push!(si, b.auxbase + q); push!(sj, offset ÷ 2 + q); push!(sv, 2Lscale/phi0)
        end
        offset += 2n
    end
    nports = sum(b -> length(b.signal), p.blocks; init = 0)
    return sparse(gi, gj, gv, 2nports, Ntot), sparse(si, sj, sv, Ntot, nports)
end

# The scaled linear matrices of a problem: the augmentation of the
# coupled inductors' constitutive rows and the gauge rows folded into
# the inverse inductance, as hbnlsolve does, the padded and scaled
# capacitance, conductance and stiffness, the scattering blocks'
# constitutive rows on the rates and the port currents with the
# currents' Kirchhoff couplings, and the lines' conductances at their
# impedance; also the lines' incidence. The same matrices classify the
# directions of a problem at its construction and step it.
function transientlinearmatrices(nm::CircuitMatrices, coupledbranches, Rbn, gaugeindices, blocks, lines, Lscale, Nnodal, Naux)
    Ntot = Nnodal + Naux
    AmnaL = calcAmnaind(coupledbranches, nm.Lc, Rbn, 1, Nnodal, Ntot, Lscale)
    Amna = real.(spaddkeepzeros(calcAmna(gaugeindices, Ntot), AmnaL))
    C = mnapad(Lscale .* real.(nm.Cnm), Naux)
    G = mnapad(Lscale .* real.(nm.Gnm), Naux)
    L = spaddkeepzeros(mnapad(Lscale .* real.(nm.invLnm), Naux), Amna)
    if !isempty(blocks)
        blockG, blockL = transientblockstamps(blocks, Ntot, Lscale)
        G = spaddkeepzeros(G, blockG)
        L = spaddkeepzeros(L, blockL)
    end
    if !isempty(lines)
        lineG, lineE = transientlinestamps(lines, Ntot, Lscale)
        G = spaddkeepzeros(G, lineG)
    else
        lineE = spzeros(Ntot, 0)
    end
    return C, G, L, lineE
end

# The stamps of the lines: the conductance `Lscale/Z` across each port,
# and the incidence of a port's forced current into its signal node and
# out of its reference node, whose transpose reads the rate across the
# port. Returns the conductance contribution and the incidence.
function transientlinestamps(lines::Vector{TransientLine}, Ntot::Int, Lscale::Float64)
    gi, gj, gv = Int[], Int[], Float64[]
    ei, ej, ev = Int[], Int[], Float64[]
    for (l, line) in enumerate(lines), q in 1:2
        g = Lscale/line.Z
        s, r = line.signal[q], line.ref[q]
        col = 2(l - 1) + q
        s > 0 && (push!(gi, s); push!(gj, s); push!(gv, g); push!(ei, s); push!(ej, col); push!(ev, 1.0))
        r > 0 && (push!(gi, r); push!(gj, r); push!(gv, g); push!(ei, r); push!(ej, col); push!(ev, -1.0))
        (s > 0 && r > 0) && (push!(gi, s); push!(gj, r); push!(gv, -g); push!(gi, r); push!(gj, s); push!(gv, -g))
    end
    return sparse(gi, gj, gv, Ntot, Ntot), sparse(ei, ej, ev, Ntot, 2length(lines))
end

# The stamps of the scattering blocks in the scaled equations. A block's
# constitutive row for port `p` is `Lscale (I - S) R^(-1/2) E' xdot -
# (I + S) R^(1/2) u = 0`, the hybrid equation of the linearized solver
# with the voltage `phi0 xdot` and the current `phi0 u / Lscale` in the
# units of the state, so its conductance entries go to `G` on the nodes
# of the ports and its current entries to `L` on the port unknowns; the
# current of a port enters its signal node and leaves its reference node
# in the node equations, as the currents of the coupled inductors
# do. Returns the conductance and the stiffness contributions.
function transientblockstamps(blocks::Vector{TransientBlock}, Ntot::Int, Lscale::Float64)
    gi, gj, gv = Int[], Int[], Float64[]
    li, lj, lv = Int[], Int[], Float64[]
    for b in blocks
        n = length(b.signal)
        Bb = Lscale .* (I - b.S) .* transpose(1 ./ sqrt.(b.R))
        Cb = (I + b.S) .* transpose(sqrt.(b.R))
        for q in 1:n
            aux = b.auxbase + q
            b.signal[q] > 0 && (push!(li, b.signal[q]); push!(lj, aux); push!(lv, 1.0))
            b.ref[q] > 0 && (push!(li, b.ref[q]); push!(lj, aux); push!(lv, -1.0))
            for r in 1:n
                push!(li, aux); push!(lj, b.auxbase + r); push!(lv, -Cb[q, r])
                b.signal[r] > 0 && (push!(gi, aux); push!(gj, b.signal[r]); push!(gv, Bb[q, r]))
                b.ref[r] > 0 && (push!(gi, aux); push!(gj, b.ref[r]); push!(gv, -Bb[q, r]))
            end
        end
    end
    return sparse(gi, gj, gv, Ntot, Ntot), sparse(li, lj, lv, Ntot, Ntot)
end

"""
    TransientSolution

Result of [`transientsolve`](@ref). `dt` is the step of the grid, in
seconds, `dt` of the call shortened to end on the final time. `times` is
in seconds; `voltage` holds the port voltages in Volts and `incident`
and `outgoing` the real instantaneous power waves in sqrt(W), one row
per port in the order of the port numbers, as harmonic balance's port
axis, and one column per saved time. `initialflux`, `initialrate`,
`finalflux` and `finalrate` always hold the first and the last scaled
state, and `finalwaves` and `finalstates` the rest of the last, the
waves leaving each line port over the delay window before the end as
`(port, column)` and the states of the rational blocks, or `nothing`
without lines or blocks, so that [`transientstate`](@ref)`(solution)`
is the state to continue from whatever was recorded. With
`record = :phases` or `:states`, `phases` holds the junction phases the
tangent and the adjoint read, at the two implicit stages of each step, as
`(junction, stage, time)`, and `linewaves`
the wave leaving each port of each transmission line at every step, as
`(port, time)` in sqrt(W), or `nothing` without lines, or with
checkpoints when the history before each of them, kept as their
`waves`, is smaller than the record, which is kept instead once the
longest delay exceeds the checkpoint interval, and `history` the waves
leaving each line port over the delay window before the start, which
the lines read after it; on the solve's backend as every record is; with
`record = :states`, `flux` and `rate` hold the scaled node fluxes and
their rates at every saved time as well, and `stages` the two stage increments of the step
ending at each saved time, as `(state, stage, time)`, which the
sensitivity to a component value reads, and `blockstates` the rational
blocks' states at every saved time; with `record = :checkpoints`,
`checkpoints` holds the state and the stage predictor every
`checkpointevery` steps, from which the responses replay the steps
between on the solve's factorization, its `factorization`, so that a
record of any length costs the checkpoints and one window of phases.
`initialwaves` and `initialstates` are the lines'
waves and the blocks' states the solve started from, which the noise
reads, on the host, empty without lines or blocks, and `nothing` in a
solution WRspice computed. `initialdrive` is the scaled current the
drive forces into each equation at the start: the sources', the lines'
read from the history the initial state carries at its own step, and
the blocks' resting waves'. The start reads the currents of perfectly
coupled inductors with it, and the sensitivity to a capacitance reads
it; on the host, empty without perfect couplings, and `nothing` in a
solution WRspice computed. `initialgrid` is the number of columns of
the history of the lines' waves the initial state carried and their
spacing (zero for a single column carried unchanged), the history on
which [`transienttangent`](@ref) takes its initial waves and
[`transientadjoint`](@ref) returns their cotangent; on the host, and
`nothing` in a solution WRspice computed. `stats` counts the
steps, the Newton corrections, the numeric factorizations, the retries
of a rejected correction after a fresh factorization at its base point,
and, under the default batched LU of a device,
whether the solve moved to cuDSS (`recoveries`, one or zero) and the
step it moved in (`recoverystep`, zero without a move; see
[`BatchedLUFactorization`](@ref)); it also holds the tolerances and the
factorization the solve stepped on (`factorization`), which the
responses use by default. The arrays live on the backend of the solve.
"""
struct TransientSolution
    problem::TransientProblem
    method::AbstractTransientIntegrator
    dt::Float64
    times::Vector{Float64}
    # every array untyped, the outputs and the states as the records, so
    # that a solution is one type whatever its backend and its record
    # level, a condition of a batch, a view of its arrays, is the type a
    # solve returns, and the responses compile once
    voltage::Any
    incident::Any
    outgoing::Any
    phases::Any
    linewaves::Any
    # the history of the waves leaving the line ports before the start,
    # `(port, column)`, the columns at the step ending at the start
    history::Any
    flux::Any
    rate::Any
    stages::Any
    checkpoints::Any
    # the rest of the state at the end, which `transientstate` continues
    # from: the waves leaving the line ports over the delay window before
    # the end, `(port, column)`, and the states of the rational blocks
    finalwaves::Any
    finalstates::Any
    initialflux::Any
    initialrate::Any
    finalflux::Any
    finalrate::Any
    blockstates::Any
    # the initial waves of the lines and states of the blocks, the rest
    # of the state the solve started from, which the noise checks
    initialwaves::Any
    initialstates::Any
    # the drive at the start, as the start read the perfect couplings'
    # multipliers with it, which the sensitivity reads
    initialdrive::Any
    # the columns and the spacing of the history of the waves the initial
    # state carried, on which the tangent takes its initial waves
    initialgrid::Any
    stats::NamedTuple
end

function transientstate(sol::TransientSolution)
    p = sol.problem
    lines, blocks = !isempty(p.lines), blockstates(p) > 0
    (sol.method isa WRspice || (lines && isnothing(sol.finalwaves)) || (blocks && isnothing(sol.finalstates))) && throw(ArgumentError(
        "the solution holds no final state to continue from; it is not a solve of the package's own rule."))
    waves = lines ? Float64.(Array(sol.finalwaves)) : zeros(0, 1)
    states = blocks ? Float64.(Array(sol.finalstates)) : zeros(0)
    return TransientState(Float64.(Array(sol.finalflux)), Float64.(Array(sol.finalrate)), waves, lines ? sol.dt : 0.0, states)
end

# the levels of the record: the port waves, the junction phases the
# responses read, or the whole state history
function recordlevel(record::Symbol, saveevery)
    record in (:ports, :phases, :states, :checkpoints) || throw(ArgumentError("record must be :ports, :phases, :states or :checkpoints."))
    (record == :ports || saveevery == 1) || throw(ArgumentError("a record of the phases, the states or the checkpoints needs saveevery = 1, since the derivatives read every step."))
    return record in (:phases, :states), record == :states, record == :checkpoints
end

# the port voltages and waves of a state, from the node rates and the
# drive currents into the ports
function portwaves!(voltage, incident, outgoing, sys::TransientSystem, v, drivevalues, work)
    if !(sys.backend isa CPU) && v isa AbstractMatrix
        P, D = devicerows(sys.ports), devicerows(sys.portdrives)
        isempty(voltage) || portwaveskernel!(sys.backend, 64)(voltage, incident, outgoing, P.rowptr, P.colind, P.nzval, D.rowptr, D.colind, D.nzval,
            v, drivevalues, sys.portconductances, sys.portimpedances; ndrange = size(voltage))
        return nothing
    end
    stepmul!(work, sys.ports, v)
    voltage .= phi0 .* work
    # the current into each port, in the work
    stepmul!(work, sys.portdrives, drivevalues)
    work .-= sys.portconductances .* voltage
    z = sys.portimpedances
    incident .= (voltage .+ z .* work) ./ (2 .* sqrt.(z))
    outgoing .= (voltage .- z .* work) ./ (2 .* sqrt.(z))
    return nothing
end

# The port waves of every port and condition on a device, one work item
# each, in the order of the products and broadcasts of the host's
# `portwaves!`.
@kernel function portwaveskernel!(voltage, incident, outgoing, @Const(prowptr), @Const(pcolind), @Const(pnzval),
        @Const(drowptr), @Const(dcolind), @Const(dnzval), @Const(v), @Const(drivevalues), @Const(conductances),
        @Const(impedances))
    k, j = @index(Global, NTuple)
    @inbounds begin
        acc = 0.0
        for e in Int(prowptr[k]):Int(prowptr[k + 1]) - 1
            acc += pnzval[e]*v[Int(pcolind[e]), j]
        end
        u = phi0*acc
        current = 0.0
        for e in Int(drowptr[k]):Int(drowptr[k + 1]) - 1
            current += dnzval[e]*drivevalues[Int(dcolind[e]), j]
        end
        current = current - conductances[k]*u
        z = impedances[k]
        voltage[k, j] = u
        incident[k, j] = (u + z*current)/(2*sqrt(z))
        outgoing[k, j] = (u - z*current)/(2*sqrt(z))
    end
end

# The part of a step the rounding of an absolute time may be, both where
# a solve lays out its grid and where a plan measures the times it
# saved, so that every record a solve produces can be measured.
const TIMERESOLUTION = 1e-6

# whether the times up to `tmax` from their origin are represented finely
# enough for the step `step`: their spacing at most `resolution` of it
timesresolved(tmax, step; resolution = TIMERESOLUTION) = eps(Float64(tmax)) <= resolution*step

# the checks of the arguments every solve makes, and the uniform grid.
# The steps and the stage times inside them are absolute times, at which
# the sources and modulations are read, so the grid is refused where the
# spacing of the floating point numbers at its far end exceeds
# `timeresolution` of a step (`timesresolved`): there the rounded stage
# times would merge or move by a sizable part of a step and change the
# evolution. A step count within the rounding of the span's endpoints,
# and `countulps` roundings of the count itself, of an integer is that
# integer, so a span of a whole number of steps is not given one more,
# and a short last step, for its rounding; `maxsteps` bounds the count so
# snapped.
function transientgrid(tspan, dt, maxsteps, saveevery, iterations, rtol, atol, reuse;
        timeresolution::Float64 = TIMERESOLUTION, countulps::Int = 8)
    length(tspan) == 2 || throw(ArgumentError("tspan must have two endpoints."))
    t0, tf = Float64(tspan[1]), Float64(tspan[2])
    (isfinite(t0) && isfinite(tf) && tf > t0) || throw(ArgumentError("tspan must be finite and increasing."))
    (isfinite(dt) && dt > 0 && t0 + dt > t0) || throw(ArgumentError("dt must be finite, positive, and resolvable at tspan[1]."))
    (saveevery > 0 && iterations > 0 && maxsteps > 0) || throw(ArgumentError("saveevery, iterations and maxsteps must be positive."))
    (isfinite(rtol) && isfinite(atol) && rtol >= 0 && atol > 0) || throw(ArgumentError("rtol must be nonnegative and atol positive."))
    count = (tf - t0)/Float64(dt)
    # a count past one more than the cap cannot snap to it
    isfinite(count) && count <= maxsteps + 1 ||
        throw(ArgumentError(lazy"the transient needs more than maxsteps = $(maxsteps) steps."))
    nearest = round(count)
    abs(count - nearest) <= (eps(t0) + eps(tf))/Float64(dt) + countulps*eps(count) && (count = nearest)
    nsteps = max(1, ceil(Int, count))
    nsteps <= maxsteps || throw(ArgumentError(lazy"the transient needs more than maxsteps = $(maxsteps) steps."))
    h = (tf - t0)/nsteps
    spacing = eps(max(abs(t0), abs(tf)))
    timesresolved(max(abs(t0), abs(tf)), h; resolution = timeresolution) || throw(ArgumentError(lazy"the times of the grid are represented to $(spacing) s at $(max(abs(t0), abs(tf))) s, more than $(timeresolution) of the step $(h) s, so its steps and stage times cannot be told apart; shift tspan toward zero or take a longer step."))
    isnothing(reuse) || reuse isa TransientReuse || throw(ArgumentError("reuse must be a TransientReuse or nothing."))
    return t0, tf, nsteps, h
end

"""
    transientsolve(problems::AbstractVector{TransientProblem}, tspan; dt,
        method = LobattoIIIA(), backend = CPU(), factorization = nothing,
        reuse = nothing, initialstate = transientstate of each, saveevery = 1,
        record = :ports, checkpointevery = 0, rtol = 1e-9, atol = 1e-10,
        iterations = 15, maxsteps = 10^7)

The same circuit under every drive condition of `problems`, built by
[`transientproblem`](@ref)`(problem; sources)` so that they share one
compiled circuit and drive the same targets, stepped as one system under
[`LobattoIIIA`](@ref): the states are matrices with the conditions as
columns, every product takes all conditions in one call, the junction
stiffness and the factorization are one per condition, KLU on the CPU
and the batched LU of [`BatchedLUFactorization`](@ref) on a device,
which by default moves a condition whose static pivot fails to cuDSS
where CUDSS.jl is loaded, or there the uniform cuDSS batch of [`CUDSSFactorization`](@ref), which
pivots, and the Newton engine accepts
and refreshes per condition. On a device this is where the throughput
lies, since the launches of a step serve every condition; while the
device computes a step's residuals the calling thread polls it, yielding
to the session's other tasks, rather than sleeping, which keeps a core
busy and spares each read a thread's wakeup. `initialstate`
is one [`TransientState`](@ref) for all conditions or a vector of them.
Returns a
[`TransientBatchSolution`](@ref), whose `solution[j]` is the ordinary
solution of condition `j`, its `stats` the counts of that condition
solved alone.

On the host the conditions are also split into chunks, which the threads
of the session step at once, since the conditions of a batch are
independent of one another: as many conditions in a chunk as fit beside
one another in the cache a thread has to itself, so that a small
circuit's conditions share the fixed work of a step and a large
circuit's are stepped one at a time, and at least one chunk per thread.
The whole step parallelizes that way, not only the assembly, the
factorization and the solve, and the chunks fill the arrays of the batch
in place, so the split costs no copy and changes no result: any layout
of chunks gives the same bits and the same counts. Start Julia with
`-t` to use it. A device keeps the one chunk its uniform batch already
is.
"""
function transientsolve(problems::AbstractVector{TransientProblem}, tspan; dt::Real,
        method::AbstractTransientIntegrator = LobattoIIIA(), backend::Backend = CPU(),
        factorization = nothing, reuse = nothing, initialstate = nothing,
        saveevery::Integer = 1, record::Symbol = :ports, checkpointevery::Integer = 0, rtol::Real = 1e-9,
        atol::Real = 1e-10, iterations::Integer = 15, maxsteps::Integer = 10^7)
    p = batchcompatible(problems)
    method isa LobattoIIIA ||
        throw(ArgumentError("a batch of conditions steps under LobattoIIIA(); run WRspice() one problem at a time."))
    t0, tf, nsteps, h = transientgrid(tspan, dt, maxsteps, saveevery, iterations, rtol, atol, reuse)
    states = if isnothing(initialstate)
        [transientstate(q) for q in problems]
    elseif initialstate isa TransientState
        fill(initialstate, length(problems))
    elseif initialstate isa AbstractVector && all(s -> s isa TransientState, initialstate)
        length(initialstate) == length(problems) || throw(DimensionMismatch("give one initial state per condition, or one for all."))
        TransientState[s for s in initialstate]
    else
        throw(ArgumentError("initialstate is a TransientState, from transientstate, or one per condition."))
    end
    fact = steppingfactorization(factorization, backend)
    sys = transientsystem(reuse, p, h, method, backend, fact)
    # a kept system is held untyped, and a call on it would be compiled
    # over every kind of system there is; invoked dynamically instead, so
    # that only the one in hand is, with the counts as `Int` and the
    # tolerances as `Float64` whatever types the caller gave; the default
    # factorization recovers a condition whose static pivot fails
    return Base.invokelatest(batchintegrate, sys, collect(problems), t0, tf, nsteps, states, Int(saveevery), record,
        Int(checkpointevery), Float64(rtol), Float64(atol), Int(iterations), reuse; recover = isnothing(factorization))
end

"""
    transientsolve(problem, tspan; dt, method = LobattoIIIA(), backend = CPU(),
        factorization = nothing, reuse = nothing,
        initialstate = transientstate(problem), saveevery = 1,
        record = :ports, checkpointevery = 0, rtol = 1e-9, atol = 1e-10,
        iterations = 15, maxsteps = 10^7)

Integrate the circuit in physical time on a uniform grid, the fewest
equal steps no longer than `dt` that end on `tspan[2]`; a grid whose
times are represented to more than `1e-6` of a step, far from the time
origin, is refused, since its stage times could not be told apart. `method` is
[`LobattoIIIA`](@ref), the package's fourth order stepping rule, by
default, or [`WRspice`](@ref) to run the same problem through the WRSPICE
simulator and read its output back as the same solution; `backend` is
where the solve runs, and `factorization` the sparse factorization, by
default KLU on the CPU and on a CUDA device
[`BatchedLUFactorization`](@ref), which moves the solve to cuDSS where
its static pivots fail and CUDSS.jl is loaded, or on a device
[`CUDSSFactorization`](@ref), or on the CPU [`LUFactorization`](@ref) or
[`QRFactorization`](@ref), which factorizes anew wherever the others
refactorize. `reuse`, a [`TransientReuse`](@ref), carries the system and
its factorization and the responses' workspaces to a later solve,
tangent or adjoint of the same problem at the same step, rule and
backend. The
Jacobian's pattern is fixed and its symbolic analysis done once; a linear
circuit factorizes once. `atol` and `rtol` control the Newton residual
of a step, not the temporal error, row by row: each row of the step's
residual, the current balance of a node, is converged to `atol` plus
`rtol` times the magnitudes of the currents it sums, its drive, the
currents of its capacitors, each on the difference of the rates of the
nodes it joins, those of its inductors, each on the difference of
their fluxes, and those of its junctions, so a weak signal is converged relative to itself whatever a bias on another node carries
or flux a floating part of the circuit sits at; a bias on the signal's
own node sets that row's scale, and `rtol` must then be lowered by the
ratio of the bias to the signal. `atol` is absolute, in the units of
the scaled equations, where a current `I` is `Lscale*I/phi0` with
`Lscale` the problem's inductance scale and `phi0` the reduced flux
quantum, so that it is a current of `atol*phi0/Lscale`; a row whose
currents are weaker than that is converged to `atol` alone, so lower it
for a weaker drive. A node with capacitance to ground reads its
capacitors and its inductors at the step's start and its junctions at
the step's predicted end; a node without, whose equation is algebraic,
reads them at the point the iteration has reached. Every step takes at
least one correction, however small the residual its predictor leaves,
so that a signal weaker than `atol` is solved to the first order of the
linearized step rather than extrapolated; only a circuit at rest takes
none, which an `rtol` near the rounding of a double, 1e-14 and below,
does not tell from a drive weaker than `atol`. `iterations` bounds the corrections of a
step; a step that fails throws a [`TransientStepError`](@ref).

By default only the port outputs and the first and last states are
kept, which is what the port responses need; `saveevery` decimates the
saved samples without changing the grid and keeps both endpoints, so
the saved times are uniform when the step count is a multiple of it.
`record = :phases` with `saveevery = 1` records the junction phases at
every step, the least [`transienttangent`](@ref),
[`transientadjoint`](@ref) and the noise need, `record = :states` the
whole flux and rate history as well, and `record = :checkpoints` only the
state every `checkpointevery` steps
(the square root of the step count by default), from which the
responses replay the steps between at the cost of one more solve, so
the memory of a record of any length is bounded; the solve refactorizes
at every checkpoint after the initial state, as the replay starts each
window, so that the replay retraces it exactly.
`initialstate` is the [`TransientState`](@ref) of
[`transientstate`](@ref), from physical values or from the end of
another solution; the solver checks that it satisfies the algebraic
equations of the circuit at the start, each to the tolerances of a step
relative to its own terms.
"""
function transientsolve(p::TransientProblem, tspan; dt::Real,
        method::AbstractTransientIntegrator = LobattoIIIA(), backend::Backend = CPU(),
        factorization = nothing, reuse = nothing,
        initialstate::TransientState = transientstate(p),
        saveevery::Integer = 1, record::Symbol = :ports, checkpointevery::Integer = 0, rtol::Real = 1e-9,
        atol::Real = 1e-10, iterations::Integer = 15, maxsteps::Integer = 10^7)
    if method isa WRspice
        return wrspicetransient(p, tspan, method; dt, saveevery, record,
            initialstate, backend, factorization, reuse,
            checkpointevery, rtol, atol, iterations, maxsteps)
    end
    # the problem steps as a batch of one condition
    return unbatch(transientsolve([p], tspan; dt, method, backend, factorization, reuse, initialstate, saveevery,
        record, checkpointevery, rtol, atol, iterations, maxsteps))
end

# The scaled node current of the drives and the constant sources of a
# problem at a time, on the host, for the checks made once at the start;
# the problem is a condition's, which the system holds only in its
# injection and its scale. The blocks' waves, or nothing, unspecialized,
# so that a system's checks compile once.
Base.@nospecializeinfer function hostdrivecurrent(sys::TransientSystem, t, p::TransientProblem = sys.problem,
        linevalues::Vector{Float64} = zeros(2length(p.lines)), @nospecialize(blockwaves::Union{Nothing,Vector{Float64}} = nothing))
    values = [d.current(t) for d in p.drives]
    all(isfinite, values) || throw(ArgumentError(lazy"a source returned a nonfinite current at t = $(t) s."))
    checkbalance(p, values, t)
    b = hostsparse(sys.injection)*values .+ (sys.Lscale/phi0) .* p.constantcurrent .+ hostsparse(sys.lineinjection)*linevalues
    isnothing(blockwaves) || (b .+= hostsparse(sys.blockscatter)*blockwaves)
    return b
end

# The consistency of a state with the algebraic equations of a condition,
# as the start of a record at `t`. Along each inertialess direction `z` of
# the problem the equations are `z' (G v + L x + J(x)) = z' b(t)`, which
# nothing integrates and which every endpoint of the rule meets, being a
# stage. The rate along a direction with neither capacitance nor
# conductance enters no equation, of the start or of a step, and is not
# checked, but for the perfect couplings' constraints differentiated,
# `H v = 0`, which the step's endpoint holds (see `CoupledPivots`) and
# which are rows of the check after the inertialess directions'. Returns,
# on the host and in the scaled units, the violation of the equations
# along each inertialess direction, `rows`, with `rowscale` the
# magnitudes of the terms a step's rows on it sum, element by element,
# the capacitive rate term of the last stage included, which cancels
# along the direction but not in each row, and the coupled inductors'
# currents' through their constitutive rows, so that a step's own
# endpoint, each row within the step's tolerance, passes; `rowfloor` the
# error of the lines' read of their history, `lineerror`, along each
# direction, and the rounding of the terms at the state as given, that
# of the junctions' phases among them, the step's own floor, beyond
# which a row is held to its tolerance; and
# `violation` the largest of them relative to its own terms, beyond its
# floor, zero where there are none. The state, on the backend or a view
# of a batch's, and the blocks' waves are unspecialized and read on the
# host, so that a system's check compiles once.
Base.@nospecializeinfer function transientconsistency(sys::TransientSystem, @nospecialize(x), @nospecialize(v), t,
        p::TransientProblem = sys.problem, linevalues::Vector{Float64} = zeros(2length(p.lines)),
        @nospecialize(blockwaves::Union{Nothing,Vector{Float64}} = nothing), lineerror::Vector{Float64} = zeros(2length(p.lines)))
    isempty(p.inertialess) && return (; violation = 0.0, rows = zeros(0), rowscale = zeros(0), rowfloor = zeros(0))
    G, L, RJ, lmolj = p.G, p.L, p.RJ, p.lmolj
    xh, vh = Array(x)::Vector{Float64}, Array(v)::Vector{Float64}
    b = hostdrivecurrent(sys, t, p, linevalues, blockwaves)
    phi = RJ*xh
    hr = hostrelations(sys.relations)
    current = lmolj .* relationat(hr, phi)
    gv, lx, j = G*vh, L*xh, transpose(RJ)*current
    r = gv .+ lx .+ j .- b
    # the magnitudes of the terms each row sums, which cancel along a
    # direction and within a row
    RJt = transpose(abs.(RJ))
    tab = sys.collocation.coefficients
    w = abs(tab.ainvone[end])/sys.h
    # element by element (`elementterms`), a conductance on the difference
    # of the rates and an inductor on that of the fluxes of the nodes it
    # joins, so that neither the voltage nor the flux a subnetwork nothing
    # ties to ground sits at enters the scale of a row within it
    capacitive = w .* pairterms!(similar(vh), pairmagnitudes(p.C, p.Nnodal), vh)
    terms = abs.(b) .+ capacitive .+ termmagnitudes(vh, elementterms(G, p), CPU()) .+ termmagnitudes(xh, elementterms(L, p), CPU()) .+
        RJt*abs.(current)
    # the rounding of those terms, of the products at the rates and the
    # fluxes as given
    rounding = abs.(b) .+ capacitive .+ abs.(G)*abs.(vh) .+ abs.(L)*abs.(xh) .+ RJt*abs.(current)
    # the coupled inductors' currents solve their constitutive rows,
    # `Lc i = R' x`, and carry those rows' terms through `|Lc^+|`, which a
    # coupling near one amplifies by `1/(1 - k^2)`
    nc = length(p.coupledbranches)
    if nc > 0
        nn, cc = p.Nnodal, p.Nnodal .+ (1:nc)
        Lc = sparse(L[cc, cc])
        Lci = zeros(nc, nc)
        for (R, _) in blockcomponents(Lc)
            Lci[R, R] .= abs.(pinv(Matrix(Lc[R, R])))
        end
        carried = abs.(L[1:nn, cc])*(Lci*(abs.(L[cc, :])*abs.(xh)))
        terms[1:nn] .+= carried
        rounding[1:nn] .+= carried
    end
    # the rounding of the junctions' phases, differences of node fluxes
    # which may be far larger than them, through their stiffness
    if !isempty(phi)
        rounding .+= RJt*(lmolj .* abs.(derivativeat(hr, phi)) .* (abs.(RJ)*abs.(xh)))
    end
    rows = [abs(sum(view(r, z))) for z in p.inertialess]
    rowscale = [sum(view(terms, z)) for z in p.inertialess]
    # the error of the lines' read of their history, which the rows carry
    # whatever the state, and the rounding of the terms, the step's own
    # floor (see `residualroundoff!`)
    lineterms = abs.(hostsparse(sys.lineinjection))*lineerror
    rowfloor = [sum(view(lineterms, z)) + RESIDUALROUNDOFF*sum(view(rounding, z)) for z in p.inertialess]
    # the perfect couplings' constraints differentiated, `H v = 0`, which
    # the multipliers read at the start would otherwise absorb into the
    # rows of a node without capacitance; their scale is the rate's terms
    # and the constraint's own over a step, `|H| |x|/h` at the weight of
    # the capacitive terms, since an error in `H v` moves `H x` by the
    # step's share of it
    if size(p.couplednull, 2) > 0
        H = couplingconstraints(p, L)
        append!(rows, abs.(H*vh))
        append!(rowscale, abs.(H)*(abs.(vh) .+ w .* abs.(xh)))
        append!(rowfloor, zeros(size(H, 1)))
    end
    relative = (a, s) -> s > 0 ? a/s : 0.0
    violation = maximum(relative.(max.(rows .- rowfloor, 0.0), rowscale); init = 0.0)
    return (; violation, rows, rowscale, rowfloor)
end

# Whether a state's violation of the algebraic equations, from
# `transientconsistency`, is within the tolerances of a step: each
# equation within `atol` and `rtol` of the terms it sums, beyond its
# floor, the error of the lines' read of their history, so that a weak
# island is held to its own terms whatever a bias elsewhere carries
consistentstate(c, atol, rtol) = all(c.rows .<= atol .+ rtol .* c.rowscale .+ c.rowfloor)

# The Newton solve of one implicit step on a batch of conditions held as
# the columns of the state. `x` is the
# base point and is left at the converged state; `baseresidual!(norms, r, y)`
# and `trialresidual!(norms, r, y)` evaluate the residual at `y` into `r`
# and its norm per column into `norms`, each keeping its own cache of what
# the Jacobian reads, so that a rejected trial never overwrites the base
# point's; `refresh!(mask)` assembles and factorizes the Jacobians of the
# columns of `mask` at the base point; `solve!(c, r)` solves for the
# correction; `accept!(mask)` takes the trial's columns of `mask` into
# the base point, the point, the residual and the cache, whose residual
# is then adopted rather than evaluated again. The policy: a kept
# factorization is tried for the first correction unless the caller marks
# it stale (`stalefailed`), which the step does where the last step
# refreshed it (`work.fresh`, a refresh the step began with included, so
# a condition whose phases move within every step refreshes at every
# step's predictor, one factorization a step and no correction spent on
# an operator already known to drift, until a predictor meets its
# tolerance without one). No predictor converges by itself: a column
# within its tolerance at the predictor takes one correction on the kept
# factorization, so that a residual below the tolerance at every step, a
# signal weaker than the absolute tolerance, is still solved, to the
# first order of the linearized step, rather than extrapolated; a
# residual of zero, or a state at rest whose residual is its rounding
# (see `predictorrounding`), takes none. A refresh at the predictor is a factorization at an
# extrapolated point, so it does not take the step's own refresh: a
# column refreshed there alone refreshes again where its corrections
# drift or a correction is rejected after one has moved it. A rejected
# correction refreshes the factorization at the base point and rebuilds
# the correction from the base point's residual; the line search halves a
# rejected column's correction, accepting a step `s` that reduces the
# residual below `1 - armijo s` of the base point's, in at most `trials`
# steps, the whole correction and its halvings. A second correction is
# the rule rather than a sign of staleness, since the factorization is an
# approximation of the Jacobian even when fresh, as the stage matrix is;
# the solve refreshes it when the residual is above `contraction` times
# the one before, the frozen operator having drifted. Every decision is a
# column's own, read from its own residuals, and a refresh factorizes the
# columns which asked alone, so a condition takes the iterates it would
# take on its own whatever conditions share its batch. Returns whether
# every column converged; `work` holds the host vectors of the per
# column bookkeeping, the mask on the backend, which columns were
# refreshed in this solve and which of them at the predictor alone, the
# columns handed in converged (`settled`, which the solve clears), and
# the corrections, refreshes and retries of every column over the solves
# it has served. A column counts the
# corrections it would take alone: the solves at which it had not
# converged and the retries it asked for, not those the others needed.
struct NewtonWork{V, M}
    norms::Vector{Float64}
    trialnorms::Vector{Float64}
    previous::Vector{Float64}
    steps::Vector{Float64}
    stepsdev::V
    onesdev::V
    mask::M
    accepted::Vector{Bool}
    newly::Vector{Bool}
    fresh::Vector{Bool}
    marked::Vector{Bool}
    flagged::Vector{Bool}
    corrected::Vector{Bool}
    settled::Vector{Bool}
    corrections::Vector{Int}
    factorizations::Vector{Int}
    retries::Vector{Int}
end
function NewtonWork(backend, ncolumns)
    return NewtonWork(zeros(ncolumns), zeros(ncolumns), fill(Inf, ncolumns), ones(ncolumns),
        tobackend(backend, ones(ncolumns)), tobackend(backend, ones(ncolumns)), tobackend(backend, fill(false, ncolumns)),
        fill(false, ncolumns), fill(false, ncolumns), fill(false, ncolumns), fill(false, ncolumns), fill(false, ncolumns),
        fill(false, ncolumns), fill(false, ncolumns), zeros(Int, ncolumns), zeros(Int, ncolumns), zeros(Int, ncolumns))
end
# the columns of `dst` where `mask` holds are replaced by `src`'s, in one
# broadcast, on a vector, one column, or on the columns of the step's
# stage arrays, their second dimension
maskcolumns!(dst::AbstractVector, src, mask) = (dst .= ifelse.(mask, src, dst); dst)
maskcolumns!(dst::AbstractArray{<:Any,3}, src, mask) = (dst .= ifelse.(reshape(mask, 1, :, 1), src, dst); dst)
# on the host a loop over the columns, without the reshaped mask
function maskcolumns!(dst::Array{T,3}, src::Array{T,3}, mask::Vector{Bool}) where {T}
    @inbounds for i in axes(dst, 3), col in axes(dst, 2)
        mask[col] || continue
        for row in axes(dst, 1)
            dst[row, col, i] = src[row, col, i]
        end
    end
    return dst
end
# the trial point `x - steps c` with a step per column, on a vector or on
# the columns of a stage array, as `maskcolumns!` takes them, and on the
# host a loop, without the reshaped steps
trialpoint!(trial::AbstractVector, x, steps, c) = (trial .= x .- steps .* c; trial)
trialpoint!(trial::AbstractArray{<:Any,3}, x, steps, c) = (trial .= x .- reshape(steps, 1, :, 1) .* c; trial)
function trialpoint!(trial::Array{T,3}, x::Array{T,3}, steps::Vector{Float64}, c::Array{T,3}) where {T}
    @inbounds for i in axes(c, 3), col in axes(c, 2), row in axes(c, 1)
        trial[row, col, i] = x[row, col, i] - steps[col]*c[row, col, i]
    end
    return trial
end

# the contraction a correction on a kept factorization must reach for the
# next to keep it, the stage operator's (see `newtonsolve!`) and the
# start's projection's (see `projectendpoint!`)
const NEWTONCONTRACTION = 0.25
# the sufficient decrease of the line search's Armijo rule, the host's
# (see `newtonsolve!`) and the device's (see `devicenewton!`)
const NEWTONARMIJO = 1e-4

function newtonsolve!(x, correction, trial, residual, trialresidual, baseresidual!,
        trialresidual!, refresh!, solve!, tol::AbstractVector, iterations, stalefailed::AbstractVector{Bool}, nonlinear,
        work::NewtonWork; accept! = nothing, roundoff = nothing, pending = nothing, contraction::Float64 = NEWTONCONTRACTION,
        armijo::Float64 = NEWTONARMIJO, trials::Int = 13, rest::Float64 = 0.0, maxima = nothing)
    norms, trialnorms, previous, steps = work.norms, work.trialnorms, work.previous, work.steps
    fresh, flagged, accepted, newly = work.fresh, work.flagged, work.accepted, work.newly
    # refreshed at the predictor only because the caller marked it stale,
    # which leaves the column one more refresh
    marked = work.marked
    # The residual callbacks may supply a floor for each column. A trial's
    # floor belongs to that trial alone and is adopted only with its point.
    basefloor, trialfloor = isnothing(roundoff) ? (nothing, nothing) : roundoff
    # a predictor converges by no test of its own: a column converges
    # once a correction has moved it, or where its residual is zero,
    # which no correction would move, or where it predicts no change of
    # the state (the largest increment of the column's `maxima`) and
    # its residual is within `rest`, the rounding of the currents its
    # tolerance is relative to (see `predictorrounding`), which a
    # correction would only replace by its own; the floor, which ends an
    # iteration, excuses none before; the columns the caller hands in
    # converged (`work.settled`) have taken theirs
    corrected = work.corrected
    copyto!(corrected, work.settled)
    fill!(work.settled, false)
    met = j -> isfinite(norms[j]) && norms[j] <= newtontolerance(tol, corrected[j] ? basefloor : nothing, j)
    atrest = j -> iszero(norms[j]) || (!isnothing(maxima) && norms[j] <= rest && iszero(maxima[3, j, 1]))
    done = j -> met(j) && (corrected[j] || atrest(j))
    converged = false
    fill!(previous, Inf)
    fill!(fresh, false)
    fill!(marked, false)
    adopted = false
    for iteration in 0:iterations
        # At the predictor with no column marked stale the refresh below
        # flags none, whatever the norms: a device (`pending`) evaluates the
        # residual, the first correction and its trial before it reads both
        # norms in one copy. Where the base point's floor needs its own
        # evaluation, or the predictor has converged, the base point is
        # evaluated again, which leaves the work as the general path does;
        # the trial, which the correction from the same residual repeats,
        # is then evaluated again in the line search.
        early = iteration == 0 && iteration < iterations && !isnothing(pending) && !any(stalefailed)
        pretrial = false
        if early
            pending.base!(residual, x)
            solve!(correction, residual)
            fill!(steps, 1.0)
            evaluatetrial!(pending.trial!, trialresidual, trial, x, devicesteps!(work), correction)
            pretrial = pending.fetch!(norms, trialnorms) && !all(done, eachindex(norms))
            pretrial || baseresidual!(norms, residual, x)
        else
            adopted || baseresidual!(norms, residual, x)
        end
        adopted = false
        if all(done, eachindex(norms))
            converged = true
            break
        end
        iteration == iterations && break
        # the refresh of the columns which have not converged and ask for
        # it: the caller marks theirs stale, or it has drifted
        if nonlinear && !early
            for j in eachindex(norms)
                drifted = norms[j] > contraction*previous[j]
                flagged[j] = (!fresh[j] || (marked[j] && drifted)) && !met(j) && (stalefailed[j] || drifted)
                flagged[j] && (marked[j] = iteration == 0 && !drifted)
            end
            refreshcolumns!(refresh!, work)
        end
        copyto!(previous, norms)
        early || solve!(correction, residual)
        for j in eachindex(norms)
            done(j) || (work.corrections[j] += 1)
        end
        # the line search, per column: an accepted column is taken into the
        # base point through the mask, a rejected one is retried on a
        # fresh factorization at its base point if its own is not, and
        # otherwise halves its step
        fill!(steps, 1.0)
        fill!(accepted, false)
        for _ in 1:trials
            # an accepted column has a zero step, so its trial is its base
            if pretrial
                pretrial = false
            else
                evaluatetrial!(trialresidual!, trialnorms, trialresidual, trial, x, devicesteps!(work), correction)
            end
            fill!(newly, false)
            for j in eachindex(norms)
                accepted[j] && continue
                # a column already converged is accepted as it is
                if done(j)
                    accepted[j] = true
                elseif isfinite(trialnorms[j]) && (trialnorms[j] <= newtontolerance(tol, trialfloor, j) || trialnorms[j] < (1 - armijo*steps[j])*norms[j])
                    accepted[j] = true
                    newly[j] = true
                end
                accepted[j] && (steps[j] = 0.0)
            end
            corrected .|= newly
            copyto!(work.mask, newly)
            if isnothing(accept!)
                maskcolumns!(x, trial, work.mask)
            else
                accept!(work.mask)
                for j in eachindex(norms)
                    if newly[j]
                        norms[j] = trialnorms[j]
                        isnothing(basefloor) || (basefloor[j] = trialfloor[j])
                    end
                end
                adopted = true
            end
            all(accepted) && break
            # the retry: the Jacobian and the correction at the base point,
            # whose residual and cache the trial left alone. The correction
            # is solved again for every column, which gives the others the
            # one they had. A column refreshed at its predictor alone
            # retries on a refresh once a correction has moved it from
            # there, a refresh at the predictor itself being the one it has.
            for j in eachindex(norms)
                flagged[j] = !accepted[j] && (!fresh[j] || (marked[j] && iteration > 0)) && nonlinear
                flagged[j] && (marked[j] = false)
            end
            if any(flagged)
                work.retries .+= flagged
                work.corrections .+= flagged
                refreshcolumns!(refresh!, work)
                solve!(correction, residual)
            end
            # a rejected column keeps its base point: its step is zero for
            # the accepted ones now, so their trial columns are untouched
            for j in eachindex(norms)
                (accepted[j] || flagged[j]) || (steps[j] *= 0.5)
            end
        end
        all(accepted) || break
    end
    return converged
end

# The residual at the trial point `trial = x - steps c` of a Newton solve,
# by its evaluation `f!(norms, r, trial)`, or `f!(r, trial)` without the
# norms; an evaluation which takes the point in its own launch has its
# own methods.
function evaluatetrial!(f!, norms, r, trial, x, steps, c)
    trialpoint!(trial, x, steps, c)
    f!(norms, r, trial)
    return nothing
end
function evaluatetrial!(f!, r, trial, x, steps, c)
    trialpoint!(trial, x, steps, c)
    f!(r, trial)
    return nothing
end

# the steps of a Newton solve's line search on its backend: the ones
# kept there at the full step, copied otherwise
function devicesteps!(work::NewtonWork)
    all(isone, work.steps) && return work.onesdev
    copyto!(work.stepsdev, work.steps)
    return work.stepsdev
end

# the refresh of the flagged columns of a Newton solve, counted
function refreshcolumns!(refresh!, work::NewtonWork)
    any(work.flagged) || return nothing
    refresh!(work.flagged)
    work.fresh .|= work.flagged
    work.factorizations .+= work.flagged
    return nothing
end

# The conditions whose state at the end of a call, the columns of `x` and
# `v` (on the backend), left the floating-point range, a carried force out
# of it marking its condition's rate (see `batchintegrate`): the endpoint of the
# last step, which no later Newton solve begins from, so that the last
# step fails itself, a `TransientStepError` of its Newton solve, rather
# than returning a nonfinite state. An endpoint of an earlier step out of
# the range fails the Newton solve of the step after it.
function checkendpoint(x, v, nsteps::Int, tf::Float64)
    xh, vh = Array(x), Array(v)
    bad = [j for j in axes(xh, 2) if !(all(isfinite, view(xh, :, j)) && all(isfinite, view(vh, :, j)))]
    isempty(bad) || throw(TransientStepError(nsteps, tf, bad, :newton))
    return nothing
end

newtontolerance(tol, ::Nothing, j) = tol[j]
newtontolerance(tol, floor, j) = max(tol[j], isfinite(floor[j]) ? floor[j] : 0.0)

# the columns a Newton solve left unconverged, at its last base point
unconverged(work::NewtonWork, tol, floor) =
    findall(j -> !(isfinite(work.norms[j]) && work.norms[j] <= newtontolerance(tol, floor, j)), eachindex(work.norms))

"""
    TransientStepError(step, time, conditions, cause)

The error [`transientsolve`](@ref) throws when a step cannot be taken:
the index `step` of the step, the `time` in seconds it ends at, the
`conditions` of the batch which failed it, `[1]` for a single problem,
the others having converged at that step, and its `cause`, `:newton`
when the Newton solve of the step did not converge within `iterations`
corrections, or left an endpoint out of the floating-point range (an
earlier step's endpoint fails the next step's solve, the last step's its
own), or `:pivot` when a pivot of the
static sequence of [`BatchedLUFactorization`](@ref), passed as the
`factorization`, was zero, not finite or grown past its bound at the
stage matrix of the step (step zero at the initial state), which a pivoting factorization
(`CUDSSFactorization()`) does not meet and from which the default
factorization moves the condition to cuDSS, or, without CUDSS.jl, which
that factorization needs, ends the solve. A smaller `dt`, or an
initial state consistent with the circuit, is the remedy for the
others.
"""
struct TransientStepError <: Exception
    step::Int
    time::Float64
    conditions::Vector{Int}
    cause::Symbol
end
function Base.showerror(io::IO, e::TransientStepError)
    if e.cause == :pivot
        print(io, "TransientStepError: a static pivot of the batched LU at step ", e.step, ", t = ", e.time,
            " s, was zero, not finite or grown past its bound for condition",
            length(e.conditions) == 1 ? " " : "s ", join(e.conditions, ", "),
            cudssloaded() ?
                "; factorize with CUDSSFactorization(), which pivots, or leave the factorization to its default, which moves such a condition to cuDSS." :
                "; the pivoting factorization, CUDSSFactorization(), to which the default moves such a condition, needs CUDSS.jl: load it (`using CUDSS`), or solve on the host.")
        return
    end
    print(io, "TransientStepError: the Newton solve of step ", e.step, " at t = ", e.time, " s did not converge for condition",
        length(e.conditions) == 1 ? " " : "s ", join(e.conditions, ", "),
        "; reduce dt, raise atol and rtol where they lie below the rounding of the circuit's largest terms, ",
        "which no step can reach, or check the initial states and the circuit.")
end

"""
    transientdemodulate(solution, port, frequency; quantity = :outgoing,
        window = t -> 1.0)

The complex peak amplitude of the saved trace of `port` at the angular
`frequency` in rad/s: the integral of
`2*window(t)*trace(t)*exp(-im*frequency*t)` over the integral of `window`,
by trapezoidal quadrature on the saved samples.
`quantity` is `:voltage`, `:incident` or `:outgoing`. A smooth window
suppresses leakage from a strong pump; the saved rate must resolve the
carrier. On a device solution the port trace is downloaded once.
"""
function transientdemodulate(sol::TransientSolution, port::Integer, frequency::Real;
        quantity::Symbol = :outgoing, window = t -> 1.0)
    isfinite(frequency) || throw(ArgumentError("the frequency must be finite."))
    quantity in (:voltage, :incident, :outgoing) || throw(ArgumentError(lazy"quantity must be :voltage, :incident or :outgoing, not $(quantity)."))
    signal = Array(view(getproperty(sol, quantity), portindex(sol.problem, port), :))
    total, weight = 0.0im, 0.0
    tprev = sol.times[1]
    wprev = Float64(window(tprev))
    yprev = wprev*signal[1]*cis(-frequency*tprev)
    for k in 2:length(sol.times)
        t = sol.times[k]
        w = Float64(window(t))
        y = w*signal[k]*cis(-frequency*t)
        dt = t - tprev
        total += dt*(y + yprev)
        weight += dt*(w + wprev)/2
        tprev, wprev, yprev = t, w, y
    end
    (isfinite(weight) && weight > 0) || throw(ArgumentError("the window must have a positive finite integral."))
    return total/weight
end
