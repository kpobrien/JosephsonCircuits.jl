# Beyn's block-moment contour reduction (LAA 436, 2012, 3839–3863,
# doi:10.1016/j.laa.2011.03.030). Moments use the unit circle coordinate
# (s-center)/radius, avoiding powers of a GHz-sized physical frequency.
# One circuit-wide CSC pattern, including every local response entry even
# when it vanishes at a sampled frequency. All destinations are computed
# once; contour evaluation changes only nzval. A workspace belongs to one
# search, so independent searches can safely use the same pole system.
struct PoleMatrixWorkspace
    matrix::SparseMatrixCSC{ComplexF64,Int}
    q0::Vector{ComplexF64}
    q1::Vector{ComplexF64}
    q2::Vector{ComplexF64}
    destinations::Vector{Matrix{Int}}
end

function PoleMatrixWorkspace(sys)
    n = size(sys.Q0, 1)
    rows, cols = Int[], Int[]
    for Q in (sys.Q0, sys.Q1, sys.Q2), col in 1:n, k in nzrange(Q, col)
        push!(rows, rowvals(Q)[k]); push!(cols, col)
    end
    for term in sys.terms, col in term.cols, row in term.rows
        push!(rows, row); push!(cols, col)
    end
    Q = sparse(rows, cols, zeros(ComplexF64, length(rows)), n, n)
    function destination(row, col)
        range = nzrange(Q, col)
        return first(range) - 1 + searchsortedfirst(view(rowvals(Q), range), row)
    end
    function align(A)
        values = zeros(ComplexF64, nnz(Q))
        for col in 1:n, k in nzrange(A, col)
            values[destination(rowvals(A)[k], col)] = nonzeros(A)[k]
        end
        return values
    end
    destinations = [[destination(row, col) for row in term.rows, col in term.cols]
        for term in sys.terms]
    return PoleMatrixWorkspace(Q, align(sys.Q0), align(sys.Q1), align(sys.Q2), destinations)
end

function polematrix!(work::PoleMatrixWorkspace, sys, z)
    Q = work.matrix
    nonzeros(Q) .= work.q0 .+ z .* work.q1 .+ z^2 .* work.q2
    for (term, destinations) in zip(sys.terms, work.destinations)
        localmatrix = poleterm(term, z, sys.scale)
        for (k, value) in zip(destinations, localmatrix)
            nonzeros(Q)[k] += value
        end
    end
    all(isfinite, nonzeros(Q)) || throw(ArgumentError("the pole operator is nonfinite at s = $(z*sys.scale)."))
    return Q
end

# `l` fixed quasi-random vectors of length `n`, the probes of the contour
# and the start of the shifted search: they leave the caller's random
# stream alone and favour no symmetry of a circuit, as a constant vector,
# orthogonal to the antisymmetric modes of a symmetric one, would
probevectors(n, l) =
    ComplexF64[sin(i*j*sqrt(2)) + im*cos(i*j*sqrt(3)) for i in 1:n, j in 1:l]/sqrt(n)

# The contributions of the nodes `nodes` of the unit circle to the moment
# sums `sums[k]`, the sum over the nodes `t` of `t^(k-1) X_t`, `X_t` the
# solve of the probes `V` by the operator scaled by rows `rows` and
# columns `cols`, `Diagonal(rows) T Diagonal(cols)`, at the point
# `center + radius*t`, times `radius*t`, and to `bound`, the sum of their
# norms, and `least`, the smallest of them, both returned. The sums
# hold every node a rule has reached, so a doubled rule adds only the
# nodes between, and the rule of `N` nodes is the sums over `N`; every
# point refactors the one pattern of `work` in `cache`.
function addmoments!(sums, bound, least, work, cache, factorization, sys, center, radius, nodes, V, rows, cols)
    for t in nodes
        tryfactorize!(cache, factorization, polematrix!(work, sys, center + radius*t))
        X = ((cache.factorization \ (V ./ rows)) ./ cols) .* (radius*t)
        magnitude = norm(X)
        bound += magnitude
        least = min(least, magnitude)
        power = one(ComplexF64)
        for k in eachindex(sums)
            sums[k] .+= power .* X
            power *= t
        end
    end
    return bound, least
end

# the nodes of the trapezoidal rule of `N` points on the unit circle,
# `offset` half steps past the angles 2pi*j/N: offset 0 gives the rule,
# and offset 1 the nodes between, which double it
rulenodes(N, offset) = (cis(pi*(2j + offset)/N) for j in 0:N-1)

# The poles inside the circle from the trapezoidal rule of `N` nodes: the
# block Hankel matrices of the moments, the first's rank cut at `ranktol`
# of its size or of the rule's bound, and the eigenvalues of the reduced
# pencil inside the unit circle, those outside being artifacts of the
# quadrature. The cut is the scale of the moments' roundoff, which the
# largest solves set, and it leaves out a pole whose singular value is
# below it. While it stays under `least`, the smallest solve, no pole
# whose singular value reaches that solve is cut; once a delay's growth
# raises it past `least` over `margin`, poles of the size of the solves
# on the quiet side of the circle can be: the rank is then `masked`, not
# decided. Returns too the first block Hankel matrix and `below`, the
# largest singular value under the cut, zero if none.
function polereduce(sums, bound, least, N, K, ranktol, margin, center, radius)
    A = [s ./ N for s in sums]
    n, l = size(first(A))
    H0, H1 = zeros(ComplexF64, n*K, l*K), zeros(ComplexF64, n*K, l*K)
    for i in 1:K, j in 1:K
        H0[(i-1)*n+1:i*n, (j-1)*l+1:j*l] = A[i+j-1]
        H1[(i-1)*n+1:i*n, (j-1)*l+1:j*l] = A[i+j]
    end
    S = svd(H0)
    cut = ranktol*max(first(S.S), bound/N, floatmin(Float64))
    rank = count(>(cut), S.S)
    capacity = min(n*K, l*K)
    masked = cut > least/margin
    below = rank < length(S.S) ? S.S[rank+1] : 0.0
    rank == 0 && return (; values = ComplexF64[], vectors = zeros(ComplexF64, n, 0),
        rank, capacity, moments = A, bound = bound/N, masked, hankel = H0, below)
    U, W = S.U[:, 1:rank], S.V[:, 1:rank]
    eig = eigen((U'*H1*W)*Diagonal(inv.(S.S[1:rank])))
    inside = findall(z -> isfinite(z) && abs(z) < 1, eig.values)
    return (; values = center .+ radius .* eig.values[inside],
        vectors = U[1:n, :]*eig.vectors[:, inside], rank, capacity, moments = A,
        bound = bound/N, masked, hankel = H0, below)
end

# The candidates `values` of a rule, with their `vectors`, those which
# miss `tol` refined on the operator itself; the rule's own are left as
# they are, and copies returned. A rule holds a pole to the roundoff of
# its moment sums, eps times the largest solve on the circle over the
# pole's residue, and a delay, growing as `exp(-s*delay)` to the left,
# makes that solve many orders larger than the residue; the operator at
# the pole has no such term. Newton's iteration on `T(z) q = 0` with `q`
# held along the candidate's vector `c`, `u = T(z) \ (T'(z) q)`,
# `z -= (c'q)/(c'u)`, `q = u/|u|`, at most `steps` times, the derivative
# by the central difference of the operator over `difference` of the
# pole's size, and of the `radius` where that is smaller, so that the
# difference stays within the circle's own scale, which an analytic
# response admits. An iterate further than `distance` from its candidate,
# or outside the circle about `center`, ends the iteration before the
# operator is evaluated there, where it need not be finite, and the
# candidate stays as the rule gave it; so does one whose residual has not
# fallen.
function polerefine(values, vectors, work, cache, factorization, sys, tol, center, radius, distance;
        steps::Integer = 2, difference::Real = cbrt(eps(Float64)))
    values, vectors = copy(values), copy(vectors)
    norms = (opnorm(sys.Q0, Inf), opnorm(sys.Q1, Inf), opnorm(sys.Q2, Inf))
    for k in eachindex(values)
        z, q = values[k], vectors[:, k]
        nq = norm(q)
        isfinite(z) && isfinite(nq) && nq > 0 || continue
        q ./= nq
        c = copy(q)
        initial = poleresidual(sys, norms, z, q)
        residual, within = initial, true
        for _ in 1:steps
            residual <= tol && break
            h = difference*min(max(1, abs(z)), radius)
            forward = polematrix!(work, sys, z + h)*q
            backward = polematrix!(work, sys, z - h)*q
            # a pole met to the last bit leaves nothing to solve
            factored = try
                tryfactorize!(cache, factorization, polematrix!(work, sys, z))
                true
            catch err
                err isa SingularException || rethrow()
                false
            end
            factored || break
            u = cache.factorization \ ((forward .- backward) ./ (2h))
            step, nu = dot(c, q)/dot(c, u), norm(u)
            isfinite(step) && isfinite(nu) && nu > 0 || break
            z -= step
            q = u ./ nu
            within = abs(z - values[k]) <= distance && abs(z - center) < radius
            within || break
            residual = poleresidual(sys, norms, z, q)
        end
        if within && residual < initial
            values[k] = z
            vectors[:, k] .= q
        end
    end
    return values, vectors
end

# the largest number of `poles` within `tol` of one of them
largestcluster(poles, tol) = maximum((count(q -> abs(q - p) <= tol, poles) for p in poles); init = 0)

# the poles inside a circle, by the rule of `quadrature` nodes doubled
# until two rules agree (see ContourIntegral)
function polesolve(method::ContourIntegral, sys, factorization)
    n = size(sys.Q0, 1)
    l = min(n, method.probes)
    # every unit vector for a small reference; otherwise the fixed probes
    V = l == n ? Matrix{ComplexF64}(I, n, n) : probevectors(n, l)
    center, radius = method.center/sys.scale, method.radius/sys.scale
    K, N = method.moments, method.quadrature
    work, cache = PoleMatrixWorkspace(sys), FactorizationCache()
    # The operator equilibrated by rows and columns at the circle's
    # farthest point from zero ([`equilibration`](@ref)), which has its
    # poles: the cut is relative to the largest solve, and an unknown of
    # other units, whose part of the solves the poles do not share, would
    # otherwise set it above their moments. The moments' vectors are in
    # the scaled unknowns, `cols` times them the operator's.
    reach = abs(center) + radius
    rows, cols = equilibration(abs.(sys.Q0) .+ reach .* abs.(sys.Q1) .+ reach^2 .* abs.(sys.Q2))
    sums = [zeros(ComplexF64, n, l) for _ in 1:2K]
    bound, least = addmoments!(sums, 0.0, Inf, work, cache, factorization, sys, center, radius,
        rulenodes(N, 0), V, rows, cols)
    previous = polereduce(sums, bound, least, N, K, method.ranktol, method.maskmargin, center, radius)
    distance(a, b) = isempty(a) ? 0.0 : isempty(b) ? Inf :
        maximum(x -> minimum(abs.(x .- b)), a)/radius
    result = nothing
    for _ in 1:method.refinements
        bound, least = addmoments!(sums, bound, least, work, cache, factorization, sys, center, radius,
            rulenodes(N, 1), V, rows, cols)
        N *= 2
        current = polereduce(sums, bound, least, N, K, method.ranktol, method.maskmargin, center, radius)
        change = max(distance(previous.values, current.values), distance(current.values, previous.values))
        momentchange = maximum(norm(a - b) for (a, b) in zip(current.moments, previous.moments))/
            max(current.bound, previous.bound, floatmin(Float64))
        saturated = current.rank == current.capacity
        # A singular value under the cut but beyond `maskmargin` times the
        # measured error of the Hankel matrix, the change between the two
        # rules (which bounds each singular value's, by Weyl's inequality),
        # at least its roundoff, is a feature the moments resolve and the
        # cut leaves out, as a pole whose residue is small beside a part of
        # the solves analytic inside the circle is: the rank is masked.
        hankelerror = max(norm(current.hankel - previous.hankel), eps()*current.bound)
        masked = current.masked || current.below > method.maskmargin*hankelerror
        samecount = current.rank == previous.rank && length(current.values) == length(previous.values)
        settled = samecount && change <= method.changetol && momentchange <= method.changetol
        # the poles the result holds, refined where the rules agree; the
        # next rule's change is taken from this rule's own
        vectors = cols .* current.vectors
        poles, modes = settled ? polerefine(current.values, vectors, work, cache, factorization,
            sys, method.tol, center, radius, method.changetol*radius) : (current.values, vectors)
        # `l` probes span at most `l` directions of one semisimple pole, so
        # a pole found `l` times, of fewer probes than unknowns, may have
        # more copies than the moments show
        multiplicity = largestcluster(poles, method.changetol*radius)
        unresolved = l < n && multiplicity >= l
        converged = settled && length(current.values) == current.rank && !saturated && !masked &&
            !unresolved
        boundarydistance = isempty(poles) ? Inf :
            minimum(radius .- abs.(poles .- center))*sys.scale
        diagnostics = (; quadrature = N, rank = current.rank, capacity = current.capacity,
            saturated, change, momentchange, boundarydistance, masked,
            multiplicity, unresolved)
        result = poleresult(sys, poles, modes,
            zeros(Int, length(poles)), NamedTuple[diagnostics], converged,
            nothing, method.tol, method)
        result.converged && return result
        # more nodes cannot raise the rank's capacity, nor even the solves
        # around the circle: report either at once, for more probes or
        # moments, or a circle the solves grow less on
        settled && (saturated || masked || unresolved) && return result
        previous = current
    end
    return result
end
