# GMRES with restarts over a reusable workspace, the Krylov vectors a Newton loop
# keeps between steps, and the linear solver objects (`GMRES`, `KrylovJL`) the
# Newton-Krylov driver dispatches on.

"""
    GMRESWorkspace{T<:AbstractFloat}

Preallocated storage for [`gmres!`](@ref) with a restart length of `m` on a
system of dimension `n`. Holds the `n x (m+1)` Arnoldi basis `V` and its
images `Z` under the preconditioner, the `(m+1) x m` Hessenberg matrix `H`
as the Givens rotations leave it, the Givens rotations `cs` and `sn` which
reduce it, the least squares right hand side `s`, its solution `y`, the
length `n` work vectors `w` and `z`, `wm`, `w` as a one column matrix, the
staging buffers `hd` (length `m + 2`) and `cd` (length `m`) of the block
Gram-Schmidt projection, allocated like `V`, `hh`, the host copy of `hd`,
and `external`, the workspace an external linear solver ([`KrylovJL`](@ref))
keeps between the solves of one system, `nothing` until one is made.

The dominant cost is `V` and `Z`, which are `2n*(m+1)` numbers, so `m`
trades memory and orthogonalization work against restart frequency. It is
not paid up front: the basis is allocated with a few columns and grows, by
doubling, to what the iteration uses, up to `m + 1` and as far as the
memory admits. A restart length long enough for the hardest solve is then
free on the easy ones, where a warm started Newton step takes a handful of
Arnoldi steps, and the cost of a solve is no longer dominated by touching a
basis it never fills. See [`ensurecolumns!`](@ref).
"""
mutable struct GMRESWorkspace{T<:AbstractFloat,TV<:AbstractVector{T},TM<:AbstractMatrix{T},
        TW<:AbstractMatrix{T}}
    # system sized, and therefore allocated like the right hand side, so on a
    # device backend they live on the device. `V` holds the columns built so
    # far and is replaced by a wider one as the iteration needs them; `H`
    # is host resident and small, and is allocated in full.
    V::TM
    # the preconditioned basis, `Z[:, i]` the preconditioner's image of
    # `V[:, i]`, as wide as `V`
    Z::TM
    w::TV
    # the image of an Arnoldi step's basis vector, copied into `Z`: the
    # erased product and preconditioner are handed heap vectors, which a
    # dynamic call does not box as it does a view
    z::TV
    # the projected quantities, at most `m` by `m`, kept on the host: the
    # Givens rotations and the back substitution index them entry by entry,
    # which a device array must not be asked to do, and they are small
    # enough that the cost is one small transfer per Arnoldi step
    H::Matrix{T}
    cs::Vector{T}
    sn::Vector{T}
    s::Vector{T}
    y::Vector{T}
    # staging buffers for the block Gram-Schmidt projections, allocated like
    # `V`, so that only the finished column of `H` and the two norms of an
    # Arnoldi step cross to the host, in one copy into `hh`
    hd::TV
    cd::TV
    hh::Vector{T}
    # `w` as an `n` by 1 matrix, whose product with `w` forms its squared
    # norm where `w` is
    wm::TW
    # an external solver's own workspace, made at its first solve and kept
    # for the next; never read by `gmres!`
    external::Any
end

"""
    GMRESWorkspace(b::AbstractVector{T}, m::Integer)

Build a workspace for a restart length of `m` on a system whose right hand
side is `b`. The system sized arrays are allocated with `similar(b)`, so they
live wherever `b` does and the iteration runs on that device; the projected
`m` x `m` quantities are host arrays regardless, because the Givens rotations
and the back substitution index them entry by entry.
"""
function GMRESWorkspace(b::AbstractVector{T}, m::Integer) where {T<:AbstractFloat}
    n = length(b)
    m >= 1 || throw(ArgumentError(lazy"the restart length `m` = $(m) must be at least 1."))
    cols = min(m + 1, GMRESINITIALCOLUMNS)
    w = similar(b)
    wm = reshape(w, n, 1)
    return GMRESWorkspace{T,typeof(w),typeof(similar(b, n, cols)),typeof(wm)}(
        similar(b, n, cols), similar(b, n, cols), w, similar(b),
        zeros(T, m + 1, m),
        Vector{T}(undef, m), Vector{T}(undef, m),
        Vector{T}(undef, m + 1), Vector{T}(undef, m),
        similar(b, m + 2), similar(b, m), Vector{T}(undef, m + 2), wm, nothing)
end

# the columns a basis is born with. Sixteen covers the Arnoldi steps of a
# well preconditioned or warm started Newton step without a copy, and a
# solve which needs more doubles its way there; at most log2(m/16) copies of
# what was built, which is a fraction of the orthogonalization that built it
const GMRESINITIALCOLUMNS = 16

"""
    ensurecolumns!(ws::GMRESWorkspace, k)

Return the basis `ws.V` with at least `k` columns, replacing it and its
preconditioned images `ws.Z` with wider ones when it has fewer and the
memory admits them, and as it is otherwise. The columns built so far are
copied across; the new ones are uninitialized, as the whole basis was
before. The width doubles and is capped at `size(ws.H, 1)`, which is
`m + 1`, so a basis never grows past the restart length. A widening is
judged against the memory budget of the arrays' backend at the time
([`memorybudget`](@ref)): the new basis and images
([`krylovbasisbytes`](@ref)) are allocated while the old ones are held,
which are already out of the free memory, and a widening they do not fit
is refused, leaving the basis at the width it has; [`gmres!`](@ref) then
restarts at that width. The old arrays are given back to the backend's
pool once copied ([`releasearray!`](@ref)).
"""
function ensurecolumns!(ws::GMRESWorkspace{T}, k::Integer) where {T}
    k <= min(size(ws.V, 2), size(ws.Z, 2)) && return ws.V
    cap = size(ws.H, 1)
    cv, cz = widths(ws.V, k, cap), widths(ws.Z, k, cap)
    # the columns allocated beside the ones held
    new = (cv > size(ws.V, 2) ? cv : 0) + (cz > size(ws.Z, 2) ? cz : 0)
    new*size(ws.V, 1)*sizeof(T) <=
        memorybudget(KernelAbstractions.get_backend(ws.V)) || return ws.V
    ws.V = widened(ws.V, cv)
    ws.Z = widened(ws.Z, cz)
    return ws.V
end

# the columns of `B` widened to hold at least `k`, at most `cap`: its own,
# or twice as many
widths(B::AbstractMatrix, k::Integer, cap::Integer) =
    k <= size(B, 2) ? size(B, 2) : min(max(k, 2*size(B, 2)), cap)

# `B` as a copy into one of `cols` columns, `B` given back to its pool
function widened(B::AbstractMatrix, cols::Integer)
    have = size(B, 2)
    cols == have && return B
    Bnew = similar(B, size(B, 1), cols)
    copyto!(view(Bnew, :, 1:have), B)
    releasearray!(B)
    return Bnew
end


"""
    KrylovVectors(x, F, m)

The system sized vectors of one Newton-Krylov solve: the GMRES workspace
for a restart length of `m`, and the step, the trial point, the product
and the best residual, allocated like `x` and `F`. Handed back to
[`nlsolvekrylov!`](@ref) through its `workspace` argument they are reused
across solves of one system, which a sweep over component values is.
`weights` and `scratch` are the weights of the equations and the vector
the weighted preconditioner applies through (`RowScaledPreconditioner`).
"""
struct KrylovVectors{V,VF,W}
    ws::W
    deltax::V
    xcandidate::V
    Jv::V
    Fbest::VF
    weights::VF
    scratch::VF
end

KrylovVectors(x::AbstractVector, F::AbstractVector, m::Integer) =
    KrylovVectors(GMRESWorkspace(x, m), similar(x), similar(x), similar(x),
        similar(F), similar(F), similar(F))

"""
    isexactpreconditioner(pc::AbstractPreconditioner)

Whether `pc` currently applies the exact Jacobian, so that it cannot be
escalated. `false` for any preconditioner that does not say otherwise.
"""
isexactpreconditioner(::AbstractPreconditioner) = false

"""
    gmres_orthogonalize!(w, V, H, hd, c, j, wm, hh)

Orthogonalize `w` against the first `j` Arnoldi basis vectors (the columns of
`V`) by block classical Gram-Schmidt with one reorthogonalization (CGS2),
accumulating the coefficients into column `j` of the Hessenberg matrix `H`.
`c` is scratch of length at least `j`. Both passes accumulate into the same
entries of `H`, so `H` remains the exact projection. Writes the subdiagonal
`H[j+1, j]` and returns `(hsub, normw0)`: the norm of the orthogonalized `w`
and its norm on entry, the pair the caller compares to detect a breakdown.
`j` is at least one.

For a `Float64` vector both norms are formed as inner products
([`norm2`](@ref)) by products of `wm`, `w` as a one column matrix, into
`hd[j+2]` and `hd[j+1]` beside the projection `hd[1:j]`, so that the column
and the two norms reach the host `hh` in one copy, the step's only read
on a device; any other precision takes its norms by `norm`, a read each.
On the host a `Float64` norm whose square underflowed to zero or
overflowed is taken again, by `norm` and from the projection.

CGS2 is chosen over modified Gram-Schmidt with a DGKS test for its shape
rather than its accuracy, which is equivalent: both are orthogonal to machine
precision. Each pass here is two level 2 BLAS calls over the whole basis,
where the modified form is `j` dependent pairs of a dot product and an axpy,
each dot having to complete before the axpy that follows it. The second pass
is unconditional, which costs what the DGKS path costs whenever it does
reorthogonalize and removes a branch on a freshly computed scalar. Neither the
coefficient vector nor the branch has to reach the host, which is what makes
this form usable on a device.
"""
function gmres_orthogonalize!(w::AbstractVector{T}, V::AbstractMatrix{T},
    H::AbstractMatrix{T}, hd::AbstractVector{T}, c::AbstractVector{T},
    j::Integer, wm::AbstractMatrix{T}, hh::Vector{T}) where {T<:AbstractFloat}
    fused = T === Float64
    normw0 = fused ? zero(T) : norm(w)
    fused && mul!(view(hd, j+2:j+2), transpose(wm), w)
    Vj = view(V, :, 1:j)
    # the projections are formed in buffers allocated like `V`, so on a
    # device they stay there
    hj = view(hd, 1:j)
    cj = view(c, 1:j)
    # block classical Gram-Schmidt, two unconditional passes (see the
    # docstring for why)
    mul!(hj, transpose(Vj), w)
    mul!(w, Vj, hj, -one(T), one(T))
    mul!(cj, transpose(Vj), w)
    mul!(w, Vj, cj, -one(T), one(T))
    hj .+= cj
    fused && mul!(view(hd, j+1:j+1), transpose(wm), w)
    # `H` is deliberately host resident. copyto! between a host view and a
    # device view falls back to scalar indexing of the device array, so the
    # staging crosses through its contiguous linear range instead
    copyto!(hh, 1, hd, 1, fused ? j + 2 : j)
    copyto!(H, (j-1)*size(H,1)+1, hh, 1, j)
    hsub = fused ? sqrt(hh[j+1]) : norm(w)
    fused && (normw0 = sqrt(hh[j+2]))
    # on the host a square which underflowed to zero or overflowed, at an
    # extreme scale of the operator, is taken again: the orthogonalized
    # vector's norm by `norm`, and its norm on entry from the projection
    # beside it, the two orthogonal parts of the vector
    if fused && (iszero(hsub) || !isfinite(hsub)) && _onhost(w)
        hsub = norm(w)
    end
    if fused && (iszero(normw0) || !isfinite(normw0)) && _onhost(w)
        normw0 = hypot(norm(view(hh, 1:j)), hsub)
    end
    H[j+1, j] = hsub
    return hsub, normw0
end

"""
    gmres_givens(a, b)

The Givens rotation `(c, s, r)` with `c*a + s*b = r` and `-s*a + c*b = 0`,
computed through `hypot` so it cannot overflow, with the identity rotation
returned for the zero input.
"""
function gmres_givens(a::T, b::T) where {T<:AbstractFloat}
    r = hypot(a, b)
    iszero(r) && return one(T), zero(T), zero(T)
    return a/r, b/r, r
end

"""
    gmres_applyrotations!(H, cs, sn, s, j)

Reduce column `j` of the Hessenberg matrix `H` to upper triangular form:
apply the `j-1` previous Givens rotations to the new column, compute and
store the rotation which annihilates the new subdiagonal `H[j+1, j]`, and
apply it to the least squares right hand side `s`. After this the magnitude
of `s[j+1]` is the residual norm of the least squares problem, which with
right preconditioning is the true residual norm of the original system.
Allocation free.
"""
function gmres_applyrotations!(H::AbstractMatrix{T}, cs::AbstractVector{T},
    sn::AbstractVector{T}, s::AbstractVector{T}, j::Integer) where {T<:AbstractFloat}
    for i in 1:j-1
        tmp       =  cs[i]*H[i, j] + sn[i]*H[i+1, j]
        H[i+1, j] = -sn[i]*H[i, j] + cs[i]*H[i+1, j]
        H[i, j]   = tmp
    end
    cs[j], sn[j], r = gmres_givens(H[j, j], H[j+1, j])
    H[j, j]   = r
    H[j+1, j] = zero(T)
    s[j+1] = -sn[j]*s[j]
    s[j]   =  cs[j]*s[j]
    return abs(s[j+1])
end

"""
    gmres_correction!(x, ws::GMRESWorkspace, j)

Solve the reduced `j x j` triangular least squares problem by back
substitution and add the correction `Z[:, 1:j]*y` to `x` in place: the
combination of the preconditioner's images of the basis vectors which the
Arnoldi relation `A Z = V H` holds for, so that the explicit residual of the
correction is the recurrence's, whatever the rounding of the
preconditioner. Applying the preconditioner once to the combination
`V[:, 1:j]*y` instead gives the same correction in exact arithmetic, but a
preconditioner in less precision than the iteration, whose rounding its
condition amplifies, does not apply linearly: on a long pumped line the
residual of such a correction has come out hundreds of times the right
hand side. A zero diagonal entry, which can only arise from an exact
breakdown, contributes a zero coefficient rather than a division by zero.
Allocation free.
"""
function gmres_correction!(x::AbstractVector{T}, ws::GMRESWorkspace{T},
    j::Integer) where {T<:AbstractFloat}
    H, s, y, Z = ws.H, ws.s, ws.y, ws.Z

    # The projected problem can be rank deficient, on a singular or
    # inconsistent system or after a near breakdown. Back substituting
    # through a tiny pivot then amplifies roundoff without bound: a pivot of
    # order eps relative to the rest of the triangle produces a coefficient
    # of order 1/eps, and the returned "solution" is dominated by a spurious
    # basis direction. (Testing exactly for a zero pivot does not help, since
    # the damaging case is a pivot which is small but nonzero.) Instead the
    # numerically well determined leading part of the triangle is solved and
    # the remaining coefficients are set to zero, which is the minimizer over
    # the subspace the cycle actually resolved. The test is relative to the
    # largest pivot, so that a solve does not depend on the scale of the
    # operator.
    rank = j
    dmax = zero(T)
    for i in 1:j
        dmax = max(dmax, abs(H[i, i]))
    end
    pivottol = eps(T)*dmax*j
    for i in 1:j
        if abs(H[i, i]) <= pivottol
            rank = i - 1
            break
        end
    end
    for i in rank+1:j
        y[i] = zero(T)
    end
    for i in rank:-1:1
        acc = s[i]
        for k in i+1:rank
            acc -= H[i, k]*y[k]
        end
        y[i] = acc/H[i, i]
    end
    for i in 1:rank
        axpy!(y[i], view(Z, :, i), x)
    end
    return x
end

_applyprecond!(z::AbstractVector, M::AbstractPreconditioner,
    v::AbstractVector) = applypreconditioner!(z, M, v)
_applyprecond!(z::AbstractVector, M, v::AbstractVector) = (M(z, v); z)

"""
    preconditionedproduct!(w, z, Aop, M, v)

One right preconditioned Arnoldi step: overwrite `z` with `inv(M)*v` and `w`
with `A*z`, and return the seconds spent inside the preconditioner. The timing
excludes the Jacobian product so that `precondtime` in
[`KrylovSolveInfo`](@ref) means the same thing whatever the preconditioner.
"""
function preconditionedproduct!(w::AbstractVector, z::AbstractVector, Aop,
    M, v::AbstractVector)
    tpc = time()
    _applyprecond!(z, M, v)
    tpc = time() - tpc
    mul!(w, Aop, z)
    return tpc
end

"""
    norm2(v::AbstractVector)

The Euclidean norm of `v`: for a `Float64` vector formed through the inner
product, `sqrt(dot(v, v))`, and otherwise `LinearAlgebra.norm`.

`LinearAlgebra.norm` scales its argument before squaring so that an entry
cannot overflow or underflow on its way to the sum. On a device that guard
is not free in double precision: cuBLAS routes a `Float64` vector to a
scaled `nrm2` kernel running at a small fraction of memory bandwidth, where
the inner product runs at the bandwidth, and that kernel would be the
largest single device kernel of a double precision solve. In single
precision cuBLAS selects another kernel with no such gap, and the narrower
exponent range of a shorter float is where the guard is worth the most, so
the inner product is used for `Float64` alone.

It is safe there. The vectors this is applied to are carried at the scale
of the harmonic balance residual of a nondimensionalized system, which runs
from a few units down to the solver tolerance, and squaring that stays far
inside the double precision exponent: overflow would need an entry above
1e154, and underflow to zero an entry below 1e-162. On the host a norm of
zero or one which is not finite is taken again by `norm`, at no cost
otherwise, so that a host vector outside that range has its norm too; the
device keeps the inner product alone. This is deliberately
not exported and not used outside the Newton-Krylov iteration and its
Krylov solver; anything whose scale is not controlled should keep using
`norm`.
"""
function norm2(v::AbstractVector{Float64})
    # on the host the inner product's norm is checked: one which underflowed
    # to zero or overflowed is taken again by `norm`, so that a vector at an
    # extreme scale has its norm, a view or a plain vector alike; a norm
    # which is zero or not finite in truth is the same either way
    n = sqrt(dot(v, v))
    return (iszero(n) || !isfinite(n)) && _onhost(v) ? norm(v) : n
end
norm2(v::AbstractVector) = norm(v)

"""
    gmres!(x, Aop!, b, ws::GMRESWorkspace; Mop! = nothing, rtol = 1e-6,
        atol = 0.0, maxrestarts = 10, maxiterations = typemax(Int),
        bnorm = nothing)

Solve `A*x = b` with restarted GMRES from the zero start, overwriting `x`
with the solution, where `mul!(w, Aop, v)` computes `w = A*v` and
the optional `Mop!` applies a preconditioner `z = M \\ v`, either as a bare
in-place closure `Mop!(z, v)` or as an [`AbstractPreconditioner`](@ref), which
is applied through [`applypreconditioner!`](@ref). The matrix `A`
is never formed; only its action is required, which is what makes this usable
with the matrix-free [`jacobianvectorproduct!`](@ref).

Preconditioning is applied on the right, solving `A*inv(M)*u = b` and then
`x = inv(M)*u`. Right preconditioning keeps the recurrence's residual estimate
equal to the true residual of the original system, so the stopping test is on
`norm(b - A*x)` and does not depend on the quality of `M`. The
preconditioner is applied once per Arnoldi step, and its image of every
basis vector is kept, from which the correction of a cycle is combined
([`gmres_correction!`](@ref)).

The Arnoldi basis is built by block classical Gram-Schmidt with an
unconditional second pass, CGS2 ([`gmres_orthogonalize!`](@ref)). A
subdiagonal which collapses relative to the vector it came from is a
(lucky) breakdown: the Krylov space is invariant, the reduced least squares
solution is exact, and the cycle ends there rather than continuing with a
spurious basis vector. The residual is
recomputed explicitly at every restart so restarts cannot drift from the
recurrence estimate.

Converges when `norm(b - A*x) <= max(rtol*norm(b), atol)`, a norm which is
not finite never. Returns the named
tuple `(iterations, residual, converged, cycles, reason, precondtime,
residualvector, products)`, where `iterations` counts Arnoldi steps across
all cycles, `cycles` the number of restart cycles begun, `reason` is one of
`:converged`, `:breakdown` (an unhappy breakdown: the Krylov space went
invariant without the residual coming down), `:stagnation` (a cycle failed
to reduce the explicit residual, or produced a non-finite one; a
non-finite product or preconditioner application ends its cycle at that
Arnoldi step and leaves `x` where the cycle started), `:nonfinite` (the
norm of `b` is not finite, from an entry which is not or from finite
entries whose norm overflows, and sets no tolerance: nothing is solved,
`x` is zero and `residual` that norm), `:memory` (the cycles ran out
with a basis the memory held below the restart length: a widening it did
not fit was refused ([`ensurecolumns!`](@ref)), and the cycles restarted at
the width the basis had), or `:iterationlimit`, `precondtime` the seconds spent applying the
preconditioner, and `residualvector` the final residual `b - A*x` when it
was formed explicitly (`nothing` otherwise; the caller reads it with `get`,
as it does `precondtime` and `products`).

`iterations` is *not* the total number of `Aop!` calls: each cycle costs one
further application for the explicit residual recomputation; `products` in
the returned tuple is that total, not counting products a preconditioner
takes inside its own application. `maxrestarts` bounds the number of cycles
including the first, so the Arnoldi work is capped at `maxrestarts*m` steps,
and `maxiterations` caps it further, ending the cycle it falls in.
`bnorm` is the norm of `b` when the caller holds it, which saves forming
it; the norms of `b` and of the explicit residuals are otherwise
[`norm2`](@ref)'s.

Allocation free once the basis has grown to the columns the iteration uses
([`ensurecolumns!`](@ref)), apart from whatever `Aop!` and `Mop!` themselves
allocate. A widening reads the free memory of the arrays' backend once.
"""
function gmres!(x::AbstractVector{T}, Aop_, b::AbstractVector{T},
    ws::GMRESWorkspace{T}; Mop! = nothing, rtol = 1e-6, atol = 0.0,
    maxrestarts::Integer = 10, maxiterations::Integer = typemax(Int),
    bnorm::Union{Nothing,Real} = nothing) where {T<:AbstractFloat}

    n = length(b)
    # a bare in-place product is accepted alongside any `mul!`-able operator
    Aop = asoperator(Aop_, n)
    precondtime = 0.0
    products = 0
    length(x) == n || throw(DimensionMismatch(
        lazy"`x` has length $(length(x)) but `b` has length $(n)."))
    size(ws.V, 1) == n || throw(DimensionMismatch(
        lazy"the workspace is for dimension $(size(ws.V,1)) but `b` has length $(n)."))
    (rtol >= 0 && isfinite(rtol)) || throw(ArgumentError(
        lazy"`rtol` = $(rtol) must be nonnegative and finite."))
    (atol >= 0 && isfinite(atol)) || throw(ArgumentError(
        lazy"`atol` = $(atol) must be nonnegative and finite."))
    maxrestarts >= 1 || throw(ArgumentError(
        lazy"`maxrestarts` = $(maxrestarts) must be at least 1."))
    maxiterations >= 1 || throw(ArgumentError(
        lazy"`maxiterations` = $(maxiterations) must be at least 1."))

    m = size(ws.H, 2)
    V, H, cs, sn, s = ws.V, ws.H, ws.cs, ws.sn, ws.s
    w, z = ws.w, ws.z

    bnorm = isnothing(bnorm) ? norm2(b) : T(bnorm)
    tol = max(rtol*bnorm, atol)
    # the solve starts from zero, whose residual is `b`
    fill!(x, zero(T))

    # a right hand side whose norm is not finite, from an entry which is not
    # or from finite entries whose norm overflows, sets no tolerance: an
    # infinite one would accept any residual. The solve ends here, not
    # converged.
    if !isfinite(bnorm)
        return (iterations = 0, residual = bnorm, converged = false,
            cycles = 0, reason = :nonfinite, precondtime = 0.0,
            residualvector = nothing, products = 0)
    end

    # a zero right hand side has the zero solution; return it rather than
    # dividing by a zero residual norm below
    if iszero(bnorm)
        return (iterations = 0, residual = zero(T), converged = true,
            cycles = 0, reason = :converged, precondtime = 0.0,
            residualvector = nothing, products = 0)
    end

    copyto!(w, b)
    resnorm = bnorm

    totaliterations = 0
    cycles = 0
    unhappy = false
    stagnated = false
    # whether the memory held the basis below the restart length
    held = false
    for _ in 1:maxrestarts
        # no convergence test accepts a norm which is not finite, whatever
        # the tolerance
        isfinite(resnorm) && resnorm <= tol && break
        totaliterations < maxiterations || break

        cycles += 1
        beta = resnorm
        @views V[:, 1] .= w ./ beta
        fill!(s, zero(T))
        s[1] = beta

        j = 0
        nonfinite = false
        while j < m
            j += 1
            # the Arnoldi step on A*inv(M)
            if isnothing(Mop!)
                @views copyto!(z, V[:, j])
                mul!(w, Aop, z)
            else
                precondtime += preconditionedproduct!(w, z, Aop, Mop!,
                    view(V, :, j))
            end
            copyto!(view(ws.Z, :, j), z)

            hsub, normw0 = gmres_orthogonalize!(w, V, H, ws.hd, ws.cd, j,
                ws.wm, ws.hh)
            resnorm = gmres_applyrotations!(H, cs, sn, s, j)
            totaliterations += 1
            products += 1

            # A non-finite value from the operator or the preconditioner
            # reaches the recurrence residual at once, and makes both tests
            # below false: every later step would build on it and the
            # correction would write it into `x`. The cycle ends here.
            if !isfinite(resnorm)
                nonfinite = true
                break
            end

            # A subdiagonal which collapsed relative to the incoming vector
            # means the Krylov space is invariant and there is no valid next
            # basis vector to normalize. This is not automatically a *lucky*
            # breakdown: that additionally requires the projected problem to
            # be compatible, so that the reduced solution really is the
            # solution. On a singular or inconsistent system the space is
            # invariant while the residual is not reducible in it at all, an
            # unhappy breakdown, and continuing to restart only rebuilds the
            # same useless space. The two are separated by whether the
            # recurrence residual actually came down.
            breakdown = hsub <= eps(T)*normw0
            if breakdown
                unhappy = resnorm > tol && resnorm > (1 - sqrt(eps(T)))*beta
                break
            end
            resnorm <= tol && break
            totaliterations < maxiterations || break

            V = ensurecolumns!(ws, j + 1)
            # a widening the memory refused: the cycle ends at the `j`
            # steps the basis holds, and the next restarts at that width
            if min(size(V, 2), size(ws.Z, 2)) <= j
                held = true
                break
            end
            @views V[:, j+1] .= w ./ hsub
        end

        if nonfinite
            # nothing of this cycle is usable: `x` is left where the cycle
            # started, whose explicit residual is `beta*V[:, 1]`
            @views w .= beta .* V[:, 1]
            resnorm = beta
            stagnated = true
            break
        end

        gmres_correction!(x, ws, j)

        # recompute the residual explicitly for the next cycle so restarts
        # cannot drift from the recurrence estimate
        mul!(w, Aop, x)
        products += 1
        @. w = b - w
        previous = beta
        resnorm = norm2(w)

        # a cycle which did not reduce the explicit residual will not do
        # better on a rebuild of the same space, so stop rather than burn the
        # remaining cycle budget on it
        if !isfinite(resnorm)
            stagnated = true
            break
        end
        if unhappy || resnorm >= (1 - sqrt(eps(T)))*previous
            stagnated = true
            break
        end
    end

    converged = isfinite(resnorm) && resnorm <= tol
    reason = if converged
        :converged
    elseif unhappy
        :breakdown
    elseif stagnated
        :stagnation
    elseif held
        :memory
    else
        :iterationlimit
    end
    # `w` is the explicit residual `b - A x` of the returned `x`: it is
    # recomputed after every cycle and never estimated, so a caller which
    # needs `A x` has it without another product
    return (iterations = totaliterations, residual = resnorm,
        converged = converged, cycles = cycles, reason = reason,
        precondtime = precondtime, residualvector = w, products = products)
end

# `AbstractHBLinearSolver` is declared in solvers/options.jl, before the
# `NewtonKrylov` option which holds one.

"""
    GMRES(; restart = 400, maxrestarts = 4)

The restarted GMRES of this package, with Givens rotations: the default
linear solver. `restart` is the cycle length and `maxrestarts` the restart
budget per solve. A long cycle is the default because a restricted
preconditioner leaves a few directions a short Krylov space cannot resolve,
and a restart discards the progress on them; the basis of `restart + 1`
vectors is cheap next to the sparse factorization an escalation would build.
"""
struct GMRES <: AbstractHBLinearSolver
    restart::Int
    maxrestarts::Int
    # refused here whichever constructor builds it, so that the solves
    # which read them need not check them again
    function GMRES(restart::Integer, maxrestarts::Integer)
        restart >= 1 || throw(ArgumentError(lazy"`restart` = $(restart) must be at least 1."))
        maxrestarts >= 1 || throw(ArgumentError(
            lazy"`maxrestarts` = $(maxrestarts) must be at least 1."))
        return new(restart, maxrestarts)
    end
end
GMRES(; restart::Integer = 400, maxrestarts::Integer = 4) =
    GMRES(restart, maxrestarts)
# the Krylov workspace and the budget of an external solver are those of
# the default `GMRES()`
restartlength(ls::GMRES) = ls.restart
restartlength(::AbstractHBLinearSolver) = restartlength(GMRES())
maxrestarts(ls::GMRES) = ls.maxrestarts
maxrestarts(::AbstractHBLinearSolver) = maxrestarts(GMRES())

"""
    KrylovJL(method::Symbol = :gmres; kwargs...)

Solve the Newton step with Krylov.jl: `:gmres`, `:fgmres`, `:bicgstab`,
`:dqgmres` or any other solver taking an operator and a right hand side.
Requires Krylov.jl to be loaded; the method lives in the package extension.

Only the linear solve changes. The forcing term, the line search, the
preconditioner escalation and the stagnation handling are untouched, and
the mode coupling preconditioner is passed through unchanged because it is
applied by `mul!`, which is what Krylov.jl's `N` argument consumes. The
Krylov.jl workspace, which allocates a restarting method's whole basis when
it is made, is made at the first linear solve of a system and kept for the
rest; `kwargs` naming its size (`memory`, `window`) go to it, the others to
each solve.
"""
struct KrylovJL <: AbstractHBLinearSolver
    method::Symbol
    kwargs::NamedTuple
end
KrylovJL(method::Symbol = :gmres; kwargs...) = KrylovJL(method, NamedTuple(kwargs))

"""
    hblinearsolve!(ls, deltax, jvp!, F, ws, Mop!; rtol, atol, maxrestarts,
        maxiterations = typemax(Int), bnorm = nothing)

Solve for the Newton step and return the output named tuple `gmres!`
produces. `converged`, `residual`, `iterations`, `cycles` and `reason` are
required; `residualvector` (the explicit final residual, which the line
search slope and its residual model read, formed from one extra Jacobian
product when it is missing), `precondtime` and `products` are read with `get` and may be
omitted by an external solver.
`jvp!(y, v)` applies the Jacobian, in place, and `Mop!` is the
preconditioner, an [`AbstractPreconditioner`](@ref) or a closure
`Mop!(z, r)`. `maxiterations` caps the Arnoldi steps below the budget of
`maxrestarts` cycles. `bnorm`, the norm of `F` when the caller holds it, is taken
by `GMRES` alone, which the Newton iteration hands it to
(`steplinearsolve!`); other solvers are not handed it.

This is the one part of the Newton-Krylov loop with nothing harmonic
balance specific about it: an operator, a right hand side, a preconditioner
and a tolerance. Putting it behind an interface lets an external Krylov
library be substituted without touching anything else.
"""
function hblinearsolve!(::GMRES, deltax, jvp!, F, ws, Mop!;
        rtol, atol, maxrestarts, maxiterations = typemax(Int), bnorm = nothing)
    return gmres!(deltax, jvp!, F, ws; Mop! = Mop!, rtol = rtol,
        atol = atol, maxrestarts = maxrestarts, maxiterations = maxiterations,
        bnorm = bnorm)
end

# the Newton step's linear solve, handing `GMRES` the norm `bnorm` of the
# right hand side, which the Newton iteration holds, so that it need not
# form it, and the package's solvers the Arnoldi steps the iteration's work
# budget has left, `workcap`, as a cap of their `maxiterations`; another
# solver is handed `maxiterations` only where the iteration sets one, as
# its interface has it, and its steps count against the budget once taken.
# A solver other than `GMRES` is called through `invokelatest`: its method
# comes with the package or the code which defines it, and the iteration
# compiled before that stands on no lookup the method would change. Its
# result takes the form of `GMRES`'s, whose types the iteration infers
steplinearsolve!(ls::GMRES, args...; bnorm, workcap = typemax(Int),
        maxiterations = typemax(Int), kwargs...) =
    hblinearsolve!(ls, args...; bnorm,
        maxiterations = min(maxiterations, workcap), kwargs...)
steplinearsolve!(ls::KrylovJL, deltax, args...; bnorm, workcap = typemax(Int),
        maxiterations = typemax(Int), kwargs...) =
    steplinearresult(Base.invokelatest(hblinearsolve!, ls, deltax, args...;
        maxiterations = min(maxiterations, workcap), kwargs...), deltax)
steplinearsolve!(ls::AbstractHBLinearSolver, deltax, args...; bnorm,
        workcap = typemax(Int), kwargs...) =
    steplinearresult(Base.invokelatest(hblinearsolve!, ls, deltax, args...;
        kwargs...), deltax)
function steplinearresult(out, deltax::V) where {V<:AbstractVector}
    T = real(eltype(V))
    w = get(out, :residualvector, nothing)
    return (iterations = Int(out.iterations)::Int, residual = T(out.residual)::T,
        converged = out.converged::Bool, cycles = Int(out.cycles)::Int,
        reason = out.reason::Symbol,
        precondtime = Float64(get(out, :precondtime, NaN))::Float64,
        residualvector = isnothing(w) ? nothing : convert(V, w)::V,
        products = Int(get(out, :products, 0))::Int)
end

hblinearsolve!(ls::AbstractHBLinearSolver, args...; kwargs...) =
    throw(ArgumentError(lazy"no hblinearsolve! method for $(typeof(ls)); "*
        "KrylovJL requires Krylov.jl to be loaded."))
