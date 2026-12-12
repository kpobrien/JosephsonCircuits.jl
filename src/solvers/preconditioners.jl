# The preconditioner interface of the Newton-Krylov solve: the operator wrapper
# handed to a linear solver, the abstract preconditioner and every hook a wrapper
# may implement, the record of one linear solve, and the erased forms in which
# the iteration receives its residual, product and preconditioner.

"""
    FunctionOperator(f!, n)

Wraps an in-place product `f!(y, v)` as a `mul!`-able operator of dimension
`n`, so the Krylov machinery can be written against `mul!` alone while
still accepting a bare closure.
"""
struct FunctionOperator{F}
    f!::F
    n::Int
end
Base.size(A::FunctionOperator) = (A.n, A.n)
Base.size(A::FunctionOperator, i::Integer) = A.n
Base.eltype(::FunctionOperator) = Float64
LinearAlgebra.mul!(y::AbstractVector, A::FunctionOperator, v::AbstractVector) =
    (A.f!(y, v); y)

"""
    asoperator(A, n)

`A` itself when it is already `mul!`-able, and a [`FunctionOperator`](@ref)
when it is a bare in-place product.

The Krylov solvers of this package apply the Jacobian through `mul!`, which
is the interface every external linear algebra package in the ecosystem
consumes. Normalizing here means a `JacobianOperator` can be handed
straight through with no wrapper, and a bare in-place product works as
well.
"""
asoperator(f::Function, n::Integer) = FunctionOperator(f, Int(n))
asoperator(A, ::Integer) = A

"""
    ErasedFunction(f)

A callable which calls `f` and returns `nothing`, with `f` held in a field
of type `Any`. Code which calls it is compiled once whatever `f` is, where a
closure over an [`HBSystem`](@ref) has a type of its own for every
precision, backend, tone count and layout of the system. Each call is one
dynamic dispatch, and its arguments cross it boxed unless they are heap
objects already, so it suits a call which does heavy work on arrays: the
residual and the Jacobian-vector product of [`nlsolvekrylov!`](@ref).
"""
struct ErasedFunction <: Function
    f::Any
end
# a product `f(y, v)` and a residual `f(F, J, x)`, spelled out: a splatted
# call through an untyped function allocates its argument tuple
(e::ErasedFunction)(a, b) = (e.f(a, b); nothing)
(e::ErasedFunction)(a, b, c) = (e.f(a, b, c); nothing)



"""
    AbstractPreconditioner

Supertype of the preconditioners of [`nlsolvekrylov!`](@ref). A preconditioner
`pc` approximates the Jacobian of the nonlinear system by something which can be
inverted cheaply, and must implement two methods:

- `updatepreconditioner!(pc, x)`: rebuild `pc` at the point `x`,
- `applypreconditioner!(z, pc, r)`: overwrite `z` with `inv(P)*r`.

The Jacobian itself is never required, only its approximation, so the nonlinear
solve stays matrix-free. See [`ModeCouplingPreconditioner`](@ref) for the harmonic balance Jacobian with
its mode coupling restricted.

The rest of the interface is hooks the driver calls with an inert default,
which a preconditioner implements when it has something to say:

| hook | default | who implements it |
|---|---|---|
| `stalled!(pc)` | `false` | `Clusters`, which remeasures |
| `escalatepreconditioner!(pc)` | `false` | mode coupling |
| `isexactpreconditioner(pc)` | `false` | an exact factorization |
| `preconditionerproducts(pc)` | `0` | a cluster probe |
| `memoryfallback(pc)` | `false` | mode coupling, whose automatic full Jacobian or grown coupling ran out of device memory |
| `singularpivots(pc)` | `(0, 0)` | mode coupling, which recovers from a singular pivot |

A preconditioner which wraps another subtypes
[`AbstractWrappedPreconditioner`](@ref) and defines
[`innerpreconditioner`](@ref); every hook it does not implement itself is then
forwarded to the inner one, so that wrapping never silently turns a hook
off.
"""
abstract type AbstractPreconditioner end

"""
    AbstractWrappedPreconditioner

A preconditioner which wraps another and presents it in different
coordinates, at a different size or with its type erased. Subtypes define
[`innerpreconditioner`](@ref) and their own `updatepreconditioner!` and
`applypreconditioner!`; every other hook of the interface forwards to the
inner preconditioner unless the wrapper defines it, so escalation, the
report of a slow solve and the count of products reach the inner one
through any number of wrappers.
"""
abstract type AbstractWrappedPreconditioner <: AbstractPreconditioner end

"""
    innerpreconditioner(pc::AbstractWrappedPreconditioner)

The preconditioner `pc` wraps.
"""
function innerpreconditioner end

"""
    updatepreconditioner!(pc::AbstractPreconditioner, x::AbstractVector)

Rebuild the preconditioner `pc` at the point `x` and return `pc`.
"""
function updatepreconditioner! end

"""
    applypreconditioner!(z::AbstractVector, pc::AbstractPreconditioner,
        r::AbstractVector)

Overwrite `z` with the action of the inverse of the preconditioner `pc` on `r`
and return `z`.
"""
function applypreconditioner! end

# the step outcome is only known after the linesearch, so the record is
# completed then
"""
    with(k::KrylovSolveInfo; fields...)

A copy of the record with the named fields replaced: the step outcome
filled in after the line search, an escalation marked after the solve.
"""
function with(k::KrylovSolveInfo; kwargs...)
    T = typeof(k)
    for name in keys(kwargs)
        hasfield(T, name) || throw(ArgumentError(
            lazy"$(T) has no field $(name)."))
    end
    return T((haskey(kwargs, f) ? kwargs[f] : getfield(k, f)
        for f in fieldnames(T))...)
end

"""
    LinearAlgebra.ldiv!(z, pc::AbstractPreconditioner, r)
    LinearAlgebra.ldiv!(pc::AbstractPreconditioner, r)
    pc \\ r

Apply the inverse of the preconditioner, forwarding to
[`applypreconditioner!`](@ref).

`ldiv!` is the de facto interface every external Krylov package consumes:
`Pl`/`Pr` in LinearSolve.jl and IterativeSolvers.jl, `M`/`N` in Krylov.jl,
`Pl` in BifurcationKit's linear solvers. The domain knowledge of this
solver lives in the preconditioner, so defining `ldiv!` is what makes
[`ModeCouplingPreconditioner`](@ref) reusable outside the package without
an adapter.
"""
LinearAlgebra.ldiv!(z::AbstractVector, pc::AbstractPreconditioner,
    r::AbstractVector) = applypreconditioner!(z, pc, r)

function LinearAlgebra.ldiv!(pc::AbstractPreconditioner, r::AbstractVector)
    z = applypreconditioner!(similar(r), pc, r)
    copyto!(r, z)
    return r
end

Base.:\(pc::AbstractPreconditioner, r::AbstractVector) =
    applypreconditioner!(similar(r), pc, r)

"""
    LinearAlgebra.mul!(z, pc::AbstractPreconditioner, r)

Apply the inverse of the preconditioner, spelled as a multiplication.

The two conventions in the ecosystem disagree. LinearSolve.jl and
IterativeSolvers.jl take a preconditioner and *divide* by it, so they call
`ldiv!`. Krylov.jl takes `M` and `N` to be operators which already
represent the inverse and *multiplies*, so it calls `mul!`. Supporting both
is what lets the same preconditioner object be handed to either without an
adapter, which is the whole point of shipping it as an object.
"""
LinearAlgebra.mul!(z::AbstractVector, pc::AbstractPreconditioner,
    r::AbstractVector) = applypreconditioner!(z, pc, r)


"""
    escalatepreconditioner!(pc::AbstractPreconditioner)

Make the preconditioner `pc` a better approximation of the Jacobian, at greater
cost, and return `true`; return `false` when it cannot be improved further.
Called by [`nlsolvekrylov!`](@ref), when its method's `escalate` is on,
after every linear solve which fails to reach the forcing tolerance, the
symptom of a preconditioner too crude for the problem (stagnation alone is
deliberately not the trigger). The default method returns `false`, which is
correct for any preconditioner that is already exact or has no
cheaper/costlier settings. A preconditioner which can grow must also refuse
when the grown factors would not fit in memory: the driver records the
refusal and carries on with what it has rather than let a rescue exhaust the
machine.
"""
escalatepreconditioner!(::AbstractPreconditioner) = false

"""
    stalled!(pc::AbstractPreconditioner)

Tell the preconditioner that the last linear solve reduced its residual
slowly, by a factor worse than the `slowrate` of [`nlsolvekrylov!`](@ref)
per Arnoldi step, and return whether its next rebuild may build something
else for it. The default does nothing and returns `false`. A
[`ModeCouplingPreconditioner`](@ref) with [`Clusters`](@ref) takes it as
the sign that the coupling has outgrown its clusters and remeasures them
at the next update, and returns `true` while a probe can add to them; a
remeasure at a point already probed finds what it found, so its rebuild
may build the same. Called by [`nlsolvekrylov!`](@ref) after each slow
linear solve; the driver retries a step with
no decrease from a preconditioner rebuilt at its point only when this
returned `true`. Wrappers forward it.
"""
stalled!(pc::AbstractPreconditioner) = false

"""
    preconditionerproducts(pc)

The number of Jacobian products the preconditioner `pc` has taken itself:
a [`ModeCouplingPreconditioner`](@ref)'s with [`Clusters`](@ref), one per
mode at every probe. Together with `products` in
[`KrylovSolveInfo`](@ref) this is the exact cost of a solve.
"""
preconditionerproducts(::AbstractPreconditioner) = 0

"""
    rebuildsolves(pc)

The arithmetic of a rebuild of the preconditioner `pc` in solves with
it: the flops its factorization counts over the two flops a solve takes
for each entry of its factors, which [`StaleBudget`](@ref) compares with
its `rebuildsolves`. `Inf` for a preconditioner whose factorization counts
no flops, which is then kept by the budget alone; the structured factors
([`StructuredFactorization`](@ref)) count theirs.
"""
rebuildsolves(::AbstractPreconditioner) = Inf
rebuildsolves(F) = Inf

"""
    memoryfallback(pc)

Whether the preconditioner `pc` fell back after the device ran out of
memory: a [`ModeCouplingPreconditioner`](@ref)'s, which takes
[`Clusters`](@ref) when the full Jacobian an [`Automatic`](@ref) request
attempted does not fit, and keeps the coupling set it has when a grown
one does not ([`growcoupling!`](@ref)), recorded in the solve's
[`IterationInfo`](@ref).
"""
memoryfallback(::AbstractPreconditioner) = false

"""
    singularpivots(pc)

The recoveries of the preconditioner `pc` from a singular pivot of its
factors so far, `(promotions, perturbations)`: a
[`ModeCouplingPreconditioner`](@ref)'s promotions of reduced precision
factors to the iteration's precision and the pivots its factors
perturbed, summed over its factorizations ([`refactorize!`](@ref)), whose
growth over a solve its [`IterationInfo`](@ref) records.
"""
singularpivots(::AbstractPreconditioner) = (0, 0)

# the hooks of a wrapper forward to what it wraps
stalled!(pc::AbstractWrappedPreconditioner) =
    stalled!(innerpreconditioner(pc))
escalatepreconditioner!(pc::AbstractWrappedPreconditioner) =
    escalatepreconditioner!(innerpreconditioner(pc))
isexactpreconditioner(pc::AbstractWrappedPreconditioner) =
    isexactpreconditioner(innerpreconditioner(pc))
preconditionerproducts(pc::AbstractWrappedPreconditioner) =
    preconditionerproducts(innerpreconditioner(pc))
rebuildsolves(pc::AbstractWrappedPreconditioner) =
    rebuildsolves(innerpreconditioner(pc))
memoryfallback(pc::AbstractWrappedPreconditioner) =
    memoryfallback(innerpreconditioner(pc))
singularpivots(pc::AbstractWrappedPreconditioner) =
    singularpivots(innerpreconditioner(pc))
checksolves(pc::AbstractWrappedPreconditioner) =
    checksolves(innerpreconditioner(pc))

"""
    ErasedPreconditioner(pc::AbstractPreconditioner)

`pc` held in a field of abstract type, the counterpart of
[`ErasedFunction`](@ref) for a preconditioner: code which applies it is
compiled once whatever `pc` is, and every hook reaches `pc` through one
dynamic dispatch. A column view, which GMRES applies the preconditioner to
at every Arnoldi step, crosses the dispatch as its matrix and its column
index rather than as a view, which the dispatch would box.
"""
struct ErasedPreconditioner <: AbstractWrappedPreconditioner
    inner::AbstractPreconditioner
end

innerpreconditioner(pc::ErasedPreconditioner) = pc.inner

updatepreconditioner!(pc::ErasedPreconditioner, x::AbstractVector) =
    (updatepreconditioner!(pc.inner, x); pc)

applypreconditioner!(z::AbstractVector, pc::ErasedPreconditioner,
    r::AbstractVector) = (applypreconditioner!(z, pc.inner, r); z)

function applypreconditioner!(z::AbstractVector, pc::ErasedPreconditioner,
        r::SubArray{<:Any,1,<:AbstractMatrix,<:Tuple{Base.Slice,Int}})
    applycolumn!(z, pc.inner, parent(r), last(parentindices(r)))
    return z
end

# the application to column `j` of `V`, specialized on the preconditioner
applycolumn!(z, pc, V, j) =
    (applypreconditioner!(z, pc, view(V, :, j)); nothing)

"""
    RowScaledResidual(f, d, on)
    RowScaledOperator(op, d, on)
    RowScaledPreconditioner(pc, d, scratch, on)

The residual `f(F, J, x)`, the Jacobian product `op` and the right
preconditioner `pc` of a system whose equations are divided by the
weights `d` ([`rowweights!`](@ref)) when `on`: the residual `D⁻¹F`, the
product `D⁻¹J` and the preconditioner solve `P⁻¹D`, with `D` the
diagonal of the weights, so that the preconditioned operator `D⁻¹JP⁻¹D`
is similar to the unweighted one. A linear solve and a line search on
them measure every equation in its own units. The weights are read at
each call, so the caller changes them in place between the steps of an
iteration; `scratch` holds the weighted vector the preconditioner is
applied to. Not `on`, each is the object it holds.
"""
struct RowScaledResidual{F,V} <: Function
    f::F
    d::V
    on::Bool
end
function (r::RowScaledResidual)(F, J, x)
    r.f(F, J, x)
    r.on && !isnothing(F) && (F ./= r.d)
    return nothing
end

struct RowScaledOperator{A,V}
    op::A
    d::V
    on::Bool
end
Base.size(A::RowScaledOperator) = size(A.op)
Base.size(A::RowScaledOperator, i::Integer) = size(A.op, i)
Base.eltype(A::RowScaledOperator) = eltype(A.op)
function LinearAlgebra.mul!(y::AbstractVector, A::RowScaledOperator,
        v::AbstractVector)
    mul!(y, A.op, v)
    A.on && (y ./= A.d)
    return y
end

struct RowScaledPreconditioner{P<:AbstractPreconditioner,V} <: AbstractPreconditioner
    pc::P
    d::V
    scratch::V
    on::Bool
end
function applypreconditioner!(z::AbstractVector, S::RowScaledPreconditioner,
        r::AbstractVector)
    S.on || return applypreconditioner!(z, S.pc, r)
    S.scratch .= S.d .* r
    return applypreconditioner!(z, S.pc, S.scratch)
end

"""
    erased(f)
    erased(pc::AbstractPreconditioner)

The residual or product `f` as an [`ErasedFunction`](@ref), and `pc` as an
[`ErasedPreconditioner`](@ref); either unchanged when it is erased already.
"""
erased(f::Function) = ErasedFunction(f)
erased(f::ErasedFunction) = f
erased(pc::AbstractPreconditioner) = ErasedPreconditioner(pc)
erased(pc::ErasedPreconditioner) = pc
