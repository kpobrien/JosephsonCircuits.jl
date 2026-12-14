# =====================================================================
# The harmonic balance nonlinear system as a standalone, evaluable object.
#
# `hbnlsolve` builds the residual, the matrix-free Jacobian-vector product
# and the mode layout, uses them once, and throws them away. Exposing them
# lets an external nonlinear solver drive the same system: the residual and
# the products are what any of them ask for.
#
# The equivalent *real* representation is the vector space to hand out. The
# harmonic balance residual is not complex differentiable, so the implicit
# function theorem does not hold with the holomorphic Jacobian, while in
# the real representation it applies directly. Every external solver which
# relies on a Jacobian -- Newton, trust region, pseudo-transient -- needs
# the real form.
# =====================================================================

# =====================================================================
# The direct current augmentation.
#
# With an explicit direct current block the system being solved is not the
# `HBSystem`: its scattering rows still say `i = 0` and its resistors still
# carry no direct current. The average voltages, the transport rows and the
# blocks' own zero frequency rows live in canonical coordinates around it.
#
# So there are two candidate definitions of the same operating point, and
# handing out the harmonic one is how a caller ends up differentiating a
# problem which is not the one that was solved. The augmentation is carried
# on the problem rather than in a second problem type: one object, one
# interface, and an external solver written against it does not have to know
# whether the circuit has direct current in it.
#
# Everything the augmentation adds is affine. Writing `G` for the gather
# into canonical coordinates and `S = G'` for the scatter back, the residual
# is
#
#     R(u) = D (G F(S u)) + M u + s c
#
# with `M` the block's constant matrix, `c` its drive dependent constant,
# `s` the drive scale, and `D` the diagonal which is zero on the rows the
# block replaces rather than adds to -- the transport rows, which the
# harmonic residual knows nothing about, and the reference rows. Every
# derivative follows from that: the Jacobian is `D G J S + M`, the
# transposed product is `S' J' G' D` plus `M'`, and the second and third
# derivatives lose `M` entirely because it is linear.

"""
    DCAugmentation

The explicit direct current block of an [`HBNonlinearProblem`](@ref).

# Fields
- `work`: the [`CanonicalWork`](@ref) holding the layout, the transport rows
  and the blocks' zero frequency rows.
- `jplan`: the [`CanonicalJacobianPlan`](@ref), or `nothing` when no
  Jacobian was assembled.
- `jint`: the internal Jacobian the plan reads, or `nothing`.
- `keep`: the diagonal `D` over the direct current window: one where a row
  is added to and zero where the block replaces it.
- `constant`: the block's drive dependent constant, at the drive the problem
  was built with.
- `dcmatrix`: the transpose of the block's constant matrix `M`, restricted
  to the window, which is what the transposed product needs.
- `scale`: the drive scale, kept in step with [`setdrive!`](@ref).
- `win`: the canonical positions of the direct current window, which the
  transposed product gathers and scatters by, held because they are a
  property of the layout and the product runs inside the Krylov loop.
- `dwork`, `Fwork`, `zwork`, `mwork`: workspaces for the transposed product.
"""
struct DCAugmentation{W,JP,JI}
    work::W
    jplan::JP
    jint::JI
    keep::Vector{Float64}
    constant::Vector{Float64}
    dcmatrix::SparseMatrixCSC{Float64,Int}
    scale::Base.RefValue{Float64}
    win::Vector{Int}
    dwork::Vector{Float64}
    Fwork::Vector{Float64}
    zwork::Vector{Float64}
    mwork::Vector{Float64}
end

function DCAugmentation(work, jint)
    L = work.layout
    N = canonicaldim(L)
    nw = L.ndc + L.nvdc
    # `keep`, the constant and the matrix are read off the scalar
    # implementation by probing it, exactly as the device form is, so the
    # three cannot disagree with the residual they describe
    up = dcupdate(work)
    isnothing(up) && throw(ArgumentError("a direct current augmentation needs a direct current block"))
    Mt = SparseMatrixCSC(nw, nw, copy(up.rowptr), copy(up.colval),
        copy(up.nzval))
    keep = ones(Float64, N)
    constant = zeros(Float64, N)
    win = windowindices(L)
    keep[win] .= up.keep
    constant[win] .= up.cresidual
    jplan = isnothing(jint) ? nothing : canonicaljacobianplan(jint, work)
    return DCAugmentation(work, jplan, jint, keep, constant, Mt,
        Ref(1.0), win, zeros(Float64, nw), zeros(Float64, L.rdim),
        zeros(Float64, N), zeros(Float64, nw))
end

"""
    HBNonlinearProblem

The harmonic balance system as a nonlinear problem: the residual, its exact
derivatives and the pieces a preconditioner reads, with the unknowns a plain
real vector so that a solver written elsewhere can drive it.

Build one with [`hbnonlinearproblem`](@ref). `length(p)` is the number of
unknowns; [`hbresidual!`](@ref), [`hbjvp!`](@ref), [`hbjacobian!`](@ref) and
[`hbvjp!`](@ref) evaluate at any point, and [`setdrive!`](@ref) scales the
drive for continuation.

When the circuit injects direct current the unknowns are the canonical state
rather than the harmonic one, and `augmentation` carries the block which
makes the difference. [`isaugmented`](@ref) says which, and every entry
point above routes through the block when it is there, so a caller does not
have to know. See [`DCAugmentation`](@ref).

# Fields
- `sys`: the harmonic balance system the residual is evaluated on.
- `modelayout`: the layout relating the real unknowns to the complex modes.
- `u0`: the point the problem was built at.
- `jacobian`: the assembled Jacobian, or `nothing` when none was asked for.
- `parts`: the pieces a preconditioner needs.
- `bnm0`: the drive as built, which `setdrive!` scales.
- `tplan`: the transposed gather maps the vector-Jacobian product walks.
- `Pwork`, `Qwork`, `betawork`, `dirtd3`: transform workspaces.
- `augmentation`: the direct current block, or `nothing`.
- `atol`: the residual tolerance a root is held to, `norm(F) <= atol` with
  the norm finite: the norm the residual at `u0` would have with its
  largest equation at the tolerance of the solve ([`normtolerance`](@ref)).
"""
struct HBNonlinearProblem{S,ML,J,X,B,TP,FD,TD,A}
    sys::S
    modelayout::ML
    u0::Vector{Float64}
    jacobian::J
    parts::X          # the pieces a preconditioner needs
    bnm0::B           # the drive as built, for setdrive!
    tplan::TP         # transposed gather maps for the vjp
    Pwork::FD; Qwork::FD; betawork::TD; dirtd3::TD
    augmentation::A   # the direct current block, or `nothing`
    # incremented at every move of the evaluation point, so an operator
    # built at one point can tell that the problem has since moved on
    pointstamp::Base.RefValue{Int}
    atol::Float64
end

function HBNonlinearProblem(sys, ml, u0, J, parts; augmentation = nothing,
        atol::Real)
    fd = sys.phimatrix; td = sys.phitd
    # The transpose plan is built here rather than on first use so the field
    # is concretely typed. A `Ref{Any}` filled lazily makes every call into
    # the transposed product a dynamic dispatch, which allocates on each
    # Jacobian application in the innermost Krylov loop; the build itself is
    # a counting sort over the plan's own index arrays and costs nothing.
    tp = plannonlineartermtranspose(sys.nonlineartermplan, ml, fd, td)
    return HBNonlinearProblem(sys, ml, u0, J, parts, copy(sys.bnm),
        tp, Ref(similar(fd)), Ref(similar(fd)), Ref(similar(td)),
        Ref(similar(td)), augmentation, Ref(0), Float64(atol))
end

"""
    isaugmented(p::HBNonlinearProblem)

Whether `p` carries an explicit direct current block, so that its unknowns
are the canonical state rather than the harmonic one.
"""
isaugmented(p::HBNonlinearProblem) = !isnothing(p.augmentation)

# the harmonic residual and its derivatives, evaluated at the internal point
# a canonical one scatters to
function _setcanonical!(p::HBNonlinearProblem, u::AbstractVector)
    a = p.augmentation
    scattercanonical!(a.work.xint, u, a.work.layout)
    setpoint!(p.sys, a.work.xint)
    p.pointstamp[] += 1
    return a
end

# the evaluation point of a problem without a direct current block: the
# harmonic state itself
function _movepoint!(p::HBNonlinearProblem, u::AbstractVector)
    setpoint!(p.sys, u)
    p.pointstamp[] += 1
    return p
end

Base.length(p::HBNonlinearProblem) = length(p.u0)

# every vector an entry point is handed has the problem's length: a short
# one would be read or written past its end, where the harmonic system
# indexes without bounds checks, and a long one read in part
function checklength(p::HBNonlinearProblem, x::AbstractVector, name)
    length(x) == length(p) || throw(DimensionMismatch(
        lazy"`$(name)` has length $(length(x)) but the problem has $(length(p)) unknowns."))
    return nothing
end

"""
    hbnonlinearproblem(w, Nharmonics, sources, circuit,
        circuitdefs = Dict{Symbol,Any}(); assemblejacobian = true, kwargs...)

Build the harmonic balance system as an [`HBNonlinearProblem`](@ref)
without solving it, by calling [`hbnlsolve`](@ref) with
`returnsystem = true` and the remaining keywords; `circuitdefs` is
optional when every component value is numeric, as it is there. The
problem lives on the host: a device `backend` is refused.
`assemblejacobian = false` leaves out the assembled real Jacobian, which a
matrix-free solver does not need. The problem's `atol` is the norm of the
residual which meets the solve's `rtol` and `atol` at the start point.
"""
function hbnonlinearproblem(w, Nharmonics, sources, circuit,
        circuitdefs = Dict{Symbol,Any}(); assemblejacobian::Bool = true,
        kwargs...)
    get(kwargs, :method, nothing) isa Staged && throw(ArgumentError(
        "a `Staged` method solves a continuation of systems at its own truncations and drives, and has no single system to hand out; build the problem with the method of its stages."))
    # the transposed gather maps and the drive scaling read the system's
    # plans element by element, on the host
    backend = get(kwargs, :backend, CPU())
    backend isa CPU || throw(ArgumentError(
        lazy"the problem interface is built on the host, and `backend` = $(backend) is not; build it with the default `backend = CPU()`."))
    d = hbnlsolve(w, Nharmonics, sources, circuit, circuitdefs;
        returnsystem = true, assemblejacobian = assemblejacobian, kwargs...)
    d.dcexplicit || return HBNonlinearProblem(d.sys, d.modelayout,
        copy(d.xr), d.Jr, d; atol = d.atol)
    # with an explicit direct current block the unknowns are the canonical
    # state and the Jacobian is the canonical one, so the problem handed out
    # is the system which was solved rather than the harmonic part of it
    a = DCAugmentation(d.canonicalwork, d.Jr)
    L = a.work.layout
    u0 = zeros(Float64, canonicaldim(L))
    gathercanonical!(u0, d.xr, L)
    return HBNonlinearProblem(d.sys, d.modelayout, u0,
        isnothing(a.jplan) ? nothing : a.jplan.J, d; augmentation = a,
        atol = d.atol)
end

"""
    hbresidual!(F, prob::HBNonlinearProblem, u)

The harmonic balance residual at `u`, in place.
"""
function hbresidual!(F::AbstractVector{<:Real}, p::HBNonlinearProblem,
        u::AbstractVector{<:Real})
    checklength(p, F, "F")
    checklength(p, u, "u")
    if !isaugmented(p)
        _movepoint!(p, u)
        residual!(F, p.sys)
        return F
    end
    a = _setcanonical!(p, u)
    w = a.work
    residual!(w.Fint, p.sys)
    gathercanonical!(F, w.Fint, w.layout)
    # the block's rows, which replace where the harmonic system has nothing
    # and add where it has something. `residual = false` leaves out the
    # drive dependent constant, which is added back at the current scale so
    # that `setdrive!` moves the direct current injection with the rest
    addtransport!(F, w, u; residual = false)
    @. F += a.scale[]*a.constant
    return F
end

"""
    hbjvp!(Jv, prob::HBNonlinearProblem, u, v)

The exact matrix-free Jacobian-vector product `J(u)*v`. Two transforms plus
the linear term, with no Jacobian assembled.

This convenience form re-sets the evaluation point on every call, which
costs one extra forward transform. Inside a Krylov loop use a
[`JacobianOperator`](@ref), which sets the point once at construction and
whose `mul!` pays only the product itself.
"""
function hbjvp!(Jv::AbstractVector{<:Real}, p::HBNonlinearProblem,
        u::AbstractVector{<:Real}, v::AbstractVector{<:Real})
    checklength(p, Jv, "Jv")
    checklength(p, u, "u")
    checklength(p, v, "v")
    if !isaugmented(p)
        _movepoint!(p, u)
        jacobianvectorproduct!(Jv, p.sys, v)
        return Jv
    end
    a = _setcanonical!(p, u)
    return _canonicaljvp!(Jv, p, v)
end

# the product at the point already set, which is what a Krylov loop wants
function _canonicaljvp!(Jv::AbstractVector, p::HBNonlinearProblem,
        v::AbstractVector)
    a = p.augmentation
    w = a.work
    L = w.layout
    scattercanonical!(w.xint, v, L)
    jacobianvectorproduct!(w.Fint, p.sys, w.xint)
    gathercanonical!(Jv, w.Fint, L)
    addtransport!(Jv, w, v; residual = false)
    return Jv
end

"""
    hbjacobian!(J, prob::HBNonlinearProblem, u)

Assemble the exact real Jacobian at `u`.
"""
function hbjacobian!(J, p::HBNonlinearProblem, u::AbstractVector{<:Real})
    checklength(p, u, "u")
    if !isaugmented(p)
        _movepoint!(p, u)
        jacobian!(J, p.sys)
        return J
    end
    a = _setcanonical!(p, u)
    isnothing(a.jplan) && throw(ArgumentError("this problem assembled no Jacobian; build it with assemblejacobian = true"))
    jacobian!(a.jint, p.sys)
    canonicaljacobian!(a.jplan, a.jint)
    J === a.jplan.J || copyto!(J.nzval, a.jplan.J.nzval)
    return J
end

# =====================================================================
# The Jacobian and the preconditioner as operators.
#
# `mul!` and `ldiv!` are the closest thing to a universal interface for
# linear algebra in Julia: Krylov.jl, IterativeSolvers.jl, KrylovKit.jl,
# LinearSolve.jl, LinearMaps.jl and BifurcationKit all consume them, and
# they cost no dependency because they live in `Base`/`LinearAlgebra`.
#
# Handing out these objects, rather than the closures they wrap, is what
# lets an external solver be used without a package extension: the user
# writes `Krylov.gmres(J, -F; N = P)` in their own script.
# =====================================================================

"""
    JacobianOperator(prob::HBNonlinearProblem, u)

The Jacobian of `prob` at `u` as a linear operator.

Implements `size`, `eltype`, `LinearAlgebra.mul!`, and the same for its
`adjoint` and `transpose` (which are matrix free through the transposed
gather maps; see [`hbvjp!`](@ref)). Construction sets the system's
evaluation point ONCE -- one forward transform -- and neither `mul!`
touches it again unless something else has moved it since, so the
products inside a Krylov loop, in either direction, pay exactly two
transforms each and nothing more. The operator keeps a copy of `u`, so moving `u`
afterwards, in place or not, leaves it where it was; construct a new
operator at the new point: that is the point update, and it is the same
cost the internal solver pays once per Newton step.

```julia
J = JacobianOperator(prob, u)
Krylov.gmres(J, -F; N = preconditioner(prob, u), atol = 0.0)
```

!!! warning "Set the absolute tolerance to zero inside a Newton loop"
    `rtol` in a Krylov solver is relative to the norm of the right hand
    side, and in a Newton loop that right hand side is the residual being
    driven to zero. Any absolute floor eventually exceeds it, at which
    point the linear solver correctly reports success for a system it never
    touched, the Newton step is zero, and the iteration stagnates with
    nothing reporting a failure.

    Krylov.jl defaults to `atol = sqrt(eps())`, about 1.5e-8, which is
    sensible standalone and wrong here. This package's own `gmres!`
    defaults to `atol = 0.0`, and `nlsolvekrylov!` passes a tenth of its
    nonlinear tolerance, tying the floor to that rather than to machine
    epsilon.
"""
struct JacobianOperator{P<:HBNonlinearProblem,U<:AbstractVector}
    prob::P
    u::U
    # the problem's point stamp when the point was last set to `u`
    stamp::Base.RefValue{Int}
end
function JacobianOperator(prob::HBNonlinearProblem, u)
    checklength(prob, u, "u")
    # its own copy of the point, so that the caller moving `u` in place
    # does not move the operator
    u = copy(u)
    isaugmented(prob) ? _setcanonical!(prob, u) : _movepoint!(prob, u)
    return JacobianOperator{typeof(prob),typeof(u)}(prob, u,
        Ref(prob.pointstamp[]))
end

# the point is frozen at `u`: when something else (a residual evaluation,
# another operator) has moved the problem's point since, it is set back
# before the product, and not otherwise, so the products of a Krylov loop
# pay nothing for the check
function _synchronize!(J::JacobianOperator)
    J.stamp[] == J.prob.pointstamp[] && return J
    isaugmented(J.prob) ? _setcanonical!(J.prob, J.u) :
        _movepoint!(J.prob, J.u)
    J.stamp[] = J.prob.pointstamp[]
    return J
end

Base.size(J::JacobianOperator) = (length(J.u), length(J.u))
Base.size(J::JacobianOperator, i::Integer) = size(J)[i]
Base.eltype(::JacobianOperator) = Float64
Base.axes(J::JacobianOperator) = (Base.OneTo(size(J,1)), Base.OneTo(size(J,2)))
Base.axes(J::JacobianOperator, i::Integer) = axes(J)[i]

# the point was set at construction and is only set again if the problem
# has moved since; the product is two transforms plus the linear term
function LinearAlgebra.mul!(y::AbstractVector, J::JacobianOperator,
        v::AbstractVector)
    checklength(J.prob, y, "y")
    checklength(J.prob, v, "v")
    _synchronize!(J)
    return isaugmented(J.prob) ? _canonicaljvp!(y, J.prob, v) :
        jacobianvectorproduct!(y, J.prob.sys, v)
end

# `alpha J v + beta y`, the destination not read where `beta` is zero, as
# `mul!` takes it for arrays, so that a destination of NaN is overwritten
function LinearAlgebra.mul!(y::AbstractVector, J::JacobianOperator,
        v::AbstractVector, alpha::Number, beta::Number)
    return scaledproduct!(y, mul!(similar(y), J, v), alpha, beta)
end
function scaledproduct!(y, product, alpha, beta)
    if iszero(beta)
        @. y = alpha*product
    else
        @. y = alpha*product + beta*y
    end
    return y
end

# `JacobianOperator` is deliberately not an `AbstractMatrix` -- it has no
# `getindex` -- so the lazy wrappers are constructed explicitly.
Base.adjoint(J::JacobianOperator) = LinearAlgebra.Adjoint(J)
Base.transpose(J::JacobianOperator) = LinearAlgebra.Transpose(J)
# `AbstractVector` is too wide: AxisKeys and NamedDims define `*` for a
# generic `AbstractMatrix` against their own vector wrappers, and the two
# signatures are mutually unreachable. The operator only ever multiplies
# plain strided vectors, so narrowing removes the ambiguity without losing
# anything.
Base.:*(J::JacobianOperator, v::StridedVector) =
    mul!(similar(v, size(J,1)), J, v)

# The transposed and adjoint products are matrix free through the
# transposed gather maps -- no assembled Jacobian is required. The output
# eltype is narrowed to `Float64` because the `Adjoint`/`Transpose`
# wrappers are `AbstractMatrix`, and a generic `y::AbstractVector` is
# ambiguous against packages which define `mul!` for their own element
# types over all of `AbstractVecOrMat` (MutableArithmetics does).
# Like the forward product, the transposed one sets the operator's point
# only if the problem has moved since, so that a Krylov method alternating
# the two pays for neither.
for W in (:(LinearAlgebra.Adjoint), :(LinearAlgebra.Transpose))
    @eval begin
        function LinearAlgebra.mul!(y::AbstractVector{Float64},
                Jt::$W{<:Any,<:JacobianOperator}, w::AbstractVector)
            J = parent(Jt)
            checklength(J.prob, y, "y")
            checklength(J.prob, w, "w")
            _synchronize!(J)
            return _hbvjpat!(y, J.prob, w)
        end
        LinearAlgebra.mul!(y::AbstractVector{Float64}, Jt::$W{<:Any,<:JacobianOperator},
            w::AbstractVector, alpha::Number, beta::Number) =
            scaledproduct!(y, mul!(similar(y), Jt, w), alpha, beta)
        Base.:*(Jt::$W{<:Any,<:JacobianOperator}, w::StridedVector) =
            mul!(similar(w, Float64, size(Jt,1)), Jt, w)
    end
end

"""
    preconditioner(prob::HBNonlinearProblem, u; spec = BlockDiagonal(),
        precision = Float64)

The mode coupling preconditioner of `prob` (see
[`ModeCouplingPreconditioner`](@ref) for `spec`, a member of the mode
coupling family), updated at `u`, its matrix assembled in `precision`,
in which it is factorized too, except that KLU and UMFPACK factorize in
double precision whatever they are handed and a factorization with a
`precision` of its own holds its factors in that
([`factorizationprecision`](@ref)). With an explicit direct current block
it is wrapped in the canonical coordinates with the direct current
subsystem solved exactly.

Applied by `ldiv!` and by `mul!`, so it can be handed straight to any
external Krylov solver: `Krylov.gmres(J, -F; N = preconditioner(prob, u),
atol = 0.0)`. See [`JacobianOperator`](@ref) for why `atol = 0.0`.
`updatepreconditioner!(P, u)` refactorizes it at another point, reusing
its structure and symbolic analysis. Building or updating it sets the
problem's evaluation point, which an operator built at another point
notices and sets back.
"""
function preconditioner(p::HBNonlinearProblem, u::AbstractVector;
        spec::AbstractModeCoupling = BlockDiagonal(), precision = Float64)
    checklength(p, u, "u")
    d = p.parts
    pc = ModeCouplingPreconditioner(p.sys, d.Amatrixindicesaliased,
        d.Amatrixconjindices, d.Rbnm, d.Nmodes, d.Nbranches, d.Nfreq,
        p.modelayout; spec = spec, precision = precision,
        Amatrixmodes = d.Amatrixmodes, paired = d.paired)
    # with an explicit direct current block, the same wrapper the internal
    # solve uses: the mode coupling preconditioner in the canonical
    # coordinates, with the direct current subsystem factorized and solved
    # exactly
    inner = isaugmented(p) ? CanonicalPreconditioner(pc, p.augmentation.work) :
        pc
    return updatepreconditioner!(
        SizedPreconditioner(inner, length(u), p.pointstamp), u)
end

"""
    SizedPreconditioner(pc, n, pointstamp)

A preconditioner carrying its dimension, so it satisfies the `size`/
`eltype`/`mul!` contract external Krylov solvers check, and the point
stamp of the problem whose evaluation point it sets, which every update
moves (see [`JacobianOperator`](@ref)).
"""
struct SizedPreconditioner{P} <: AbstractWrappedPreconditioner
    pc::P
    n::Int
    pointstamp::Base.RefValue{Int}
end
innerpreconditioner(p::SizedPreconditioner) = p.pc
Base.size(p::SizedPreconditioner) = (p.n, p.n)
Base.size(p::SizedPreconditioner, i::Integer) = p.n
Base.eltype(::SizedPreconditioner) = Float64

# subtyping `AbstractPreconditioner` inherits the whole interface: the two
# and three argument `ldiv!`, `\\` and `mul!`. IterativeSolvers.jl calls the
# two argument in-place form on a view, KrylovKit and Krylov.jl call `mul!`,
# LinearSolve calls the three argument `ldiv!`.
function applypreconditioner!(z::AbstractVector, p::SizedPreconditioner,
        r::AbstractVector)
    (length(z) == p.n && length(r) == p.n) || throw(DimensionMismatch(
        lazy"the preconditioner of $(p.n) unknowns was applied to vectors of length $(length(r)) and $(length(z))."))
    return applypreconditioner!(z, p.pc, r)
end
updatepreconditioner!(p::SizedPreconditioner, u::AbstractVector) =
    (updatepreconditioner!(p.pc, u); p.pointstamp[] += 1; p)
# every other hook forwards through `AbstractWrappedPreconditioner`

# =====================================================================
# The nonlinear solver behind the operating point.
#
# `hbnlsolve` fuses three phases: build the system, solve it, and convert
# the result back. Only the middle one is replaceable, and only it has
# nothing harmonic balance specific about it: given a residual, a
# Jacobian-vector product and a preconditioner, find the root.
#
# The solver is a value rather than a symbol so it carries its own options,
# and so an external one can be passed in without the package naming it.
# =====================================================================

# `ExternalSolver` is declared in solvers/options.jl beside the other
# solver options; the problem object it hands out is defined here.

"""
    setdrive!(prob::HBNonlinearProblem, scale)

Scale the drive of `prob` by `scale`, in place, and return the problem.

The residual is `F(u) = B(f(A*u)) + K*u - b`, with `f` the current-phase
relation of each junction (`sin` for a Josephson junction, the polynomial
of a [`PolynomialCPR`](@ref) for a nonlinear inductor), and the drive
enters only through `b`. Scaling it is therefore the one parameter which
can be varied without rebuilding anything: the sparsity, the plans and the
preconditioner structure are all untouched.

This is what makes continuation in pump power possible. `scale = 0` is the
undriven problem, whose solution is zero and whose Jacobian is the linear
circuit; stepping up to `scale = 1` and carrying the converged state
forward walks onto the driven branch, which is the reliable way to reach an
operating point a cold solve cannot find.

The scale is relative to the drive the problem was built with, so
`setdrive!(prob, 1)` restores it.
"""
function setdrive!(p::HBNonlinearProblem, scale::Real)
    @. p.sys.bnm = scale*p.bnm0
    complex_to_real!(p.sys.bnmr, p.sys.bnm, p.modelayout.isreal)
    # the direct current injection is part of the same drive and moves with
    # it; the block's constant is the injection, so scaling it is enough
    isaugmented(p) && (p.augmentation.scale[] = scale)
    return p
end

"""
    drivenresidual!(F, prob, u, scale)

The residual at `u` with the drive scaled by `scale`: the `F(u, p)` form a
continuation library asks for, with `p` the drive scale.
"""
function drivenresidual!(F::AbstractVector{<:Real}, p::HBNonlinearProblem,
        u::AbstractVector{<:Real}, scale::Real)
    setdrive!(p, scale)
    return hbresidual!(F, p, u)
end

# =====================================================================
# The remaining ingredients for matrix-free continuation.
#
# A continuation library asks for more than the residual and the Jacobian
# product. Codim-2 continuation and the minimally augmented formulations
# need the transposed product; normal forms need the second and third
# directional derivatives; the tangent predictor needs the derivative with
# respect to the continuation parameter.
#
# All of them are available without assembling anything. The second and
# third derivatives in particular are nearly free: the plan's forward and
# backward maps are shared, and only the pointwise time domain function
# between the two transforms changes.
# =====================================================================

"""
    hbvjp!(out, prob, u, w)

The transposed product `transpose(J(u))*w`, matrix free.

Needed by BifurcationKit for minimally augmented codim-2 continuation, fold
and Hopf continuation and left eigenvectors, and accepted by NonlinearSolve
as `vjp`.

The adjoints of the two transforms compose so that the normalizations
cancel, leaving the conjugate multiplicity divided out in one kernel and
multiplied back in through the coefficients of the other; see
[`NonlinearTermTransposePlan`](@ref).
"""
function hbvjp!(out::AbstractVector{<:Real}, p::HBNonlinearProblem,
        u::AbstractVector{<:Real}, w::AbstractVector{<:Real})
    checklength(p, out, "out")
    checklength(p, u, "u")
    checklength(p, w, "w")
    isaugmented(p) ? _setcanonical!(p, u) : _movepoint!(p, u)
    return _hbvjpat!(out, p, w)
end

# the transposed product at the point already set, which is what an
# operator whose point is set wants
function _hbvjpat!(out::AbstractVector, p::HBNonlinearProblem,
        w::AbstractVector)
    _ensurecos!(p.sys)
    if !isaugmented(p)
        # the transpose plan and the work buffers are concretely typed
        # fields built at construction, so nothing here dispatches
        # dynamically or allocates
        return _hbvjp!(out, p.sys, p.tplan, p.Pwork[], p.Qwork[],
            p.betawork[], w)
    end
    a = p.augmentation
    L = a.work.layout
    # The canonical Jacobian is `D G J S + M`, so its transpose is
    # `S' J' G' D + M'`: mask the direction by `D` first, take the harmonic
    # transposed product through the scatter and the gather, then add the
    # block's own transpose. `M` lives entirely in the window, and so does
    # its transpose.
    z = a.zwork
    @. z = a.keep*w
    scattercanonical!(a.work.xint, z, L)
    _hbvjp!(a.Fwork, p.sys, p.tplan, p.Pwork[], p.Qwork[], p.betawork[],
        a.work.xint)
    fill!(out, 0.0)
    gathercanonical!(out, a.Fwork, L)
    # the window, gathered by index: `M'` is a window matrix
    win = a.win
    dw = a.dwork
    @inbounds for k in eachindex(win)
        dw[k] = w[win[k]]
    end
    mw = mul!(a.mwork, a.dcmatrix, dw)
    @inbounds for k in eachindex(win)
        out[win[k]] += mw[k]
    end
    return out
end

function _hbvjp!(out, sys, tp, P, Q, beta, w)
    applybackwardjosephsontranspose!(P, tp, sys.nonlineartermplan, w)
    if !isnothing(sys.rfftplan)
        applyifft!(beta, P, sys.irfftplan)
        beta .*= sys.costd
        applyfft!(Q, beta, sys.rfftplan)
    else
        fill!(Q, 0)
    end
    applyforwardtranspose!(out, tp, Q, w)
    return out
end

"""
    hbd2F!(out, prob, u, v, w)

The exact second directional derivative
`H(u)[v,w] = B(f''(A*u).*(A*v).*(A*w))`, with `f''` the second derivative
of the current-phase relation of each junction, `-sin` for a Josephson
junction; the linear term contributes nothing.
"""
function hbd2F!(out::AbstractVector{<:Real}, p::HBNonlinearProblem,
        u::AbstractVector{<:Real}, v::AbstractVector{<:Real},
        w::AbstractVector{<:Real})
    for (x, name) in ((out, "out"), (u, "u"), (v, "v"), (w, "w"))
        checklength(p, x, name)
    end
    if !isaugmented(p)
        _movepoint!(p, u)
        hessianvectorproduct!(out, p.sys, v, w)
        return out
    end
    # the block is affine, so it contributes nothing beyond the first
    # derivative; what remains is the harmonic second derivative in the
    # canonical coordinates, with the replaced rows masked out
    a = _setcanonical!(p, u)
    L = a.work.layout
    scattercanonical!(a.work.xint, v, L)
    scattercanonical!(a.Fwork, w, L)
    hessianvectorproduct!(a.work.Fint, p.sys, a.work.xint, a.Fwork)
    fill!(out, 0.0)
    gathercanonical!(out, a.work.Fint, L)
    @. out *= a.keep
    return out
end

"""
    hbd3F!(out, prob, u, v, w, z)

The exact third directional derivative
`d3F(u)[v,w,z] = B(f'''(A*u).*(A*v).*(A*w).*(A*z))`, with `f'''` the third
derivative of the current-phase relation of each junction, `-cos` for a
Josephson junction.

Supplying this exactly rather than by finite differences is what makes a
continuation library's normal form computation -- cusp, Bogdanov-Takens,
Bautin -- accurate.
"""
function hbd3F!(out::AbstractVector{<:Real}, p::HBNonlinearProblem,
        u::AbstractVector{<:Real}, v::AbstractVector{<:Real},
        w::AbstractVector{<:Real}, z::AbstractVector{<:Real})
    for (x, name) in ((out, "out"), (u, "u"), (v, "v"), (w, "w"), (z, "z"))
        checklength(p, x, name)
    end
    if isaugmented(p)
        # affine again, so only the harmonic term survives; it is taken in
        # the internal coordinates and carried back
        a = _setcanonical!(p, u)
        L = a.work.layout
        vi = similar(a.Fwork); wi = similar(a.Fwork); zi = similar(a.Fwork)
        scattercanonical!(vi, v, L)
        scattercanonical!(wi, w, L)
        scattercanonical!(zi, z, L)
        _hbd3F!(a.work.Fint, p, vi, wi, zi)
        fill!(out, 0.0)
        gathercanonical!(out, a.work.Fint, L)
        @. out *= a.keep
        return out
    end
    _movepoint!(p, u)
    return _hbd3F!(out, p, v, w, z)
end

function _hbd3F!(out::AbstractVector{<:Real}, p::HBNonlinearProblem,
        v::AbstractVector{<:Real}, w::AbstractVector{<:Real},
        z::AbstractVector{<:Real})
    sys = p.sys
    _ensurecos!(sys)
    plan = sys.nonlineartermplan
    applyforwardterm!(sys.phimatrix, plan, v)
    applyifft!(sys.dirtd, sys.phimatrix, sys.irfftplan)
    applyforwardterm!(sys.phimatrix, plan, w)
    applyifft!(sys.dirtd2, sys.phimatrix, sys.irfftplan)
    applyforwardterm!(sys.phimatrix, plan, z)
    applyifft!(p.dirtd3[], sys.phimatrix, sys.irfftplan)
    if allsinusoidal(sys.relations)
        _scaledproduct!(sys.worktd, -1, sys.costd, sys.dirtd, sys.dirtd2,
            p.dirtd3[])
    else
        _scaledproduct!(sys.worktd, 1, _third!(sys), sys.dirtd, sys.dirtd2,
            p.dirtd3[])
    end
    applyfft!(sys.phimatrix, sys.worktd, sys.rfftplan)
    applybackwardterm!(out, plan, sys.phimatrix, v; addlinearterm = false)
    return out
end

"""
    hbdFdp!(out, prob)

The derivative of the residual with respect to the drive scale, which is
`-b`: the residual is `B(f(A*u)) + K*u - scale*b`, with `f` the
current-phase relation of each junction, so the parameter derivative is
exact and constant, and a continuation tangent never needs a finite
difference in the parameter.
"""
function hbdFdp!(out::AbstractVector{<:Real}, p::HBNonlinearProblem)
    checklength(p, out, "out")
    # the drive in double precision, whatever the precision of the system
    b = convert(Vector{ComplexF64}, Array(p.bnm0))
    if !isaugmented(p)
        br = zeros(Float64, length(out))
        complex_to_real!(br, b, p.modelayout.isreal)
        @. out = -br
        return out
    end
    # the alternating current drive through the gather, with the replaced
    # rows masked out, plus the block's own constant, which is the direct
    # current injection and carries its own sign
    a = p.augmentation
    L = a.work.layout
    br = zeros(Float64, L.rdim)
    complex_to_real!(br, b, p.modelayout.isreal)
    @. br = -br
    fill!(out, 0.0)
    gathercanonical!(out, br, L)
    @. out = a.keep*out + a.constant
    return out
end
