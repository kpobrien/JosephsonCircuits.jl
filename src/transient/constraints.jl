# The algebraic constraints of a circuit in time, which a start must meet:
# the partition of the algebraic directions, and the projection of a state
# onto the constraints a junction or a source touches, with the reading
# of its index one unknowns, which make a harmonic balance orbit's state a
# consistent start (see `projectedstate`). The steps need none of it: every equation
# of the circuit is a stage equation, and the endpoint is the last stage.

# The projection of a state onto the algebraic constraints. Along an
# algebraic direction `z` of the problem, where neither capacitance nor
# conductance acts, the equation `z' (L x + J(x)) = z' b(t)` constrains
# the flux alone; a constraint with a junction on its nodes or a source on
# them is nonlinear or moves, and those directions are the columns of
# `Z`. What the projection reads: `Z` on the backend, `Z' L`, the rows of
# the junction incidence of the junctions on those nodes (`RJp`) with
# their coefficients, `RJ Z` and `Z' L Z` on the host for the small
# Jacobians `Z' (L + J'(x)) Z`, and `Z'` of the drive injection and the
# constant current for the residual.
#
# The other algebraic unknowns are index one: the rate along an
# inertialess direction a resistor reaches, and the port current of a
# scattering block, which the equations along those directions and rows
# determine linearly given the flux and the rates elsewhere. They are read
# from their equations, `Q (G v + L x + J(x) - b) = 0` with `Q` the stack
# of the resistive directions `Zr'` and the block rows `Ea'`, for the rate
# along `Zr` and the current on `Ea`, whose Jacobian `M = [Q G Zr, Q L Ea]`
# is constant. The rows may not determine every unknown: a through, whose
# `I + S` is singular, fixes the sum of its two currents and leaves their
# difference to the nodes it joins, so the reading is the minimum norm
# correction through the pseudoinverse of `M`, which moves the
# combinations the rows determine and nothing else. The currents of a
# group of perfectly coupled inductors are read there too, with their
# constitutive rows, where a null vector `w` of their inductance matrix
# has a resistive direction on its constraint: the current along `w` is
# then the multiplier of the constraint `w' Rc x = 0` on nodes without
# capacitance, of index two, which the node rows determine together with
# the constraint differentiated, `w' Rc v = 0`, a row of its own below `Q`
# (the hidden rows `H`, so that the rows of `M` are
# `[Q G Zr, Q L Ea; H Zr, 0]`). Where the constraint's nodes all have
# capacitance the multiplier is of index three; the node rows give the
# acceleration and the constraint twice differentiated holds it, a row of
# `Q` of its own (see `coupledreading`), read the same way.
struct ConstraintProjection{M, MP}
    # the algebraic directions as their supports, the projected junctions,
    # the directions `Z` as columns, the constraints' rows times the
    # stiffness `ZcL`, the junction rows of the incidence, the junction
    # phases along the constraints, the projected junctions' coefficients,
    # the stiffness along the constraints and directions, and the
    # constraints' rows of the injection, the constant current, the lines'
    # forcing and the blocks' resting waves
    directions::Vector{Vector{Int}}
    pj::Vector{Int}
    Z::M
    ZcL::M
    RJp::MP
    RJpabs::MP
    RJZl::SparseMatrixCSC{Float64,Int}
    lmoljp::Vector{Float64}
    # the current-phase relations of the projected junctions, in the order
    # of `pj`. The projection evaluates them on the host, from `hphi`, and
    # moves the result where a device array needs it, so one host table
    # serves both.
    relationsp::JunctionRelations{Matrix{Float64},Vector{Int}}
    # the pattern of the small Jacobians `Z' (L + J'(x)) Z` with the values
    # of `Z' L Z`, and for each projected junction the positions of the
    # values its stiffness adds to and their coefficients, from `jptr[p]`
    # to `jptr[p + 1] - 1` (see projectionplan)
    jacobian::SparseMatrixCSC{Float64,Int}
    jptr::Vector{Int}
    jidx::Vector{Int}
    jcoef::Vector{Float64}
    Zcinj::SparseMatrixCSC{Float64,Int}
    Zcconstant::Vector{Float64}
    Zcline::SparseMatrixCSC{Float64,Int}
    Zcblock::SparseMatrixCSC{Float64,Int}
    # the entrywise magnitudes of `Z' L`, of `RJZl'` and of the rows of
    # the injection, the lines' forcing and the blocks' scatter, which
    # bound the rounding of the residual, whose terms cancel at the
    # solution; `RJpabs` above is that of `RJp`, which bounds the
    # rounding of the projected junctions' phases
    ZcLabs::M
    RJZltabs::SparseMatrixCSC{Float64,Int}
    Zcinjabs::SparseMatrixCSC{Float64,Int}
    Zclineabs::SparseMatrixCSC{Float64,Int}
    Zcblockabs::SparseMatrixCSC{Float64,Int}
    # the reading of the start: the capacitor free islands and the block
    # current rows and the currents of the perfectly coupled groups it
    # reads, their indicators, the rows `Q = [Zr'; Ea'; A3; 0]`, with the
    # index three rows `A3` and zero along the hidden rows, the rows of the
    # residual `QG = [Q G; H]` and `QL = Q L`, the junction rows times
    # `Q'`, the rate system's pseudoinverse on its range, and the rows of
    # the drives, the constant, the lines' forcing and the resting waves
    readrows::Vector{Vector{Int}}
    auxrows::Vector{Int}
    Zr::M
    Ea::M
    Q::M
    QG::M
    QL::M
    RJQ::SparseMatrixCSC{Float64,Int}
    Minv::RatePseudoinverse
    Qinj::SparseMatrixCSC{Float64,Int}
    Qconst::Vector{Float64}
    Qline::SparseMatrixCSC{Float64,Int}
    Qblock::SparseMatrixCSC{Float64,Int}
    # the reading of the perfect couplings' multipliers at the start, on
    # the host (see `startreading`), the factorization of the bordered
    # capacitance its index three rows were formed with, which the
    # tangent of the reading solves with (see `startreadingtangent!`),
    # `nothing` without them, and the null vectors of the multipliers the
    # endpoint reads over the state and their transpose, along which the
    # reading holds the rate at zero
    start::@NamedTuple{rows::SparseMatrixCSC{Float64,Int}, map::SparseMatrixCSC{Float64,Int},
        along::SparseMatrixCSC{Float64,Int}}
    bordered::Union{Nothing,SparseArrays.UMFPACK.UmfpackLU{Float64,Int}}
    multipliers::M
    multiplierst::M
    # the projector onto the index three constraints of the perfect
    # couplings, `I - P c'`, as `P`, its transpose, `c'` and its transpose
    # (see `constraintonto!`)
    Pc::M
    Pct::M
    crows::M
    crowst::M
end

# the buffers of the projection over `N` conditions and `m` columns: the
# projected junctions' phases per condition on the backend and the host,
# their products with `m` columns, the coefficients along the directions
# on the host and the backend, and two full columns of work
struct ProjectionWork{A, H, B}
    phip::A
    hphi::H
    hphiabs::H
    phim::A
    zwork::B
    zwork2::B
    g::Matrix{Float64}
    alpha::Matrix{Float64}
    dalpha::B
    work::B
    work2::B
    qwork::B
    qwork2::B
    gq::Matrix{Float64}
    theta::Matrix{Float64}
    thetar::B
    thetaa::B
    # the conditions whose projection has not reached its floor
    open::Vector{Bool}
    # host work of the residual and of the small solves: the projected
    # junctions' currents and slopes per condition, `(npj, N)`, the
    # floors per condition, the terms along the directions, `(k, m)`, and
    # one condition's Jacobian on the projection's pattern
    current::Matrix{Float64}
    slope::Matrix{Float64}
    floor::Vector{Float64}
    kwork::Matrix{Float64}
    jacobian::SparseMatrixCSC{Float64,Int}
    # the sparse factorizations of the Jacobians and the fill reducing
    # ordering of their pattern, none without directions: one,
    # refactorized for every condition at every solve, or, for the Newton
    # iteration of a stepper's endpoint, one kept per condition (see
    # `projectendpoint!`), nothing until its condition's first
    factors::Vector{Union{Nothing,KLU.KLUFactorization{Float64,Int}}}
    ordering::Union{Nothing,FillOrdering}
    # per condition, for that iteration: the residual before its last
    # correction and its floor there, whether its next correction
    # refreshes its factorization, and the factorizations it has made; and
    # one condition's slopes
    previous::Vector{Float64}
    previousfloor::Vector{Float64}
    refresh::Vector{Bool}
    factorizations::Vector{Int}
    dcol::Vector{Float64}
    # the buffers of the rate system's factorized blocks (see ratework)
    ratework::Vector{NTuple{3,Matrix{Float64}}}
    # the drive of a stepper's endpoint along the constraints' rows and
    # the magnitudes of its terms, `(k, N)`, along the reading's rows,
    # `(kq, N)`, and the magnitudes of the drive values
    gb::Matrix{Float64}
    gbabs::Matrix{Float64}
    gqdrive::Matrix{Float64}
    hostabs::Matrix{Float64}
    # the multipliers' rates along their null vectors (see
    # `zeromultiplierrate!`)
    mwork::B
    cwork::B
end

# The algebraic directions, as columns of `Zall` with their constraints
# as rows of `Zcall`, split into those with a junction on their nodes or a
# drive, line or block on them, which the projection handles, and the
# rest, whose linear constraint with a constant right hand side a state
# meets or not whatever the others do. A direction the stiffness couples
# to a touched one, through either's constraint, is projected with it:
# the touched set is closed under the couplings `Zc L Z`.
function touchedalgebraic(Zall, Zcall, L, RJ, injection, lineinjection, blockscatter)
    touched = Int[]
    # the drives, the lines' forcing and the blocks' scatter along each
    # constraint's row, one column per row
    alongrows = A -> sparse(transpose(Zcall*A))
    drives, lines, onblock = alongrows(injection), alongrows(lineinjection), alongrows(blockscatter)
    # the junctions each direction moves, one column per direction, without
    # those whose two nodes it moves alike
    moved = dropzeros!(RJ*Zall)
    for c in 1:size(Zall, 2)
        junctions = !isempty(nzrange(moved, c))
        block = !isempty(nzrange(onblock, c))
        driven = !isempty(nzrange(drives, c)) || !isempty(nzrange(lines, c)) || block
        (junctions || driven) && push!(touched, c)
    end
    if !isempty(touched) && length(touched) < size(Zall, 2)
        # the union of the couplings' pattern with its transpose's: the
        # entries' signs follow the bases of the directions and of the
        # constraints, which are chosen apart, and a coupling would cancel
        # against its transpose where they differ
        coupling = abs.(droptol!(Zcall*L*Zall, ALGEBRAICDROPTOL))
        coupling = coupling + sparse(transpose(coupling))
        reached = falses(size(Zall, 2))
        reached[touched] .= true
        queue = copy(touched)
        while !isempty(queue)
            c = popfirst!(queue)
            for d in rowvals(coupling)[nzrange(coupling, c)]
                reached[d] && continue
                reached[d] = true
                push!(queue, d)
            end
        end
        touched = findall(reached)
    end
    return touched
end

# The partition of a problem's algebraic directions for the projection:
# the directions and the constraints with their negligible entries
# dropped, and the touched ones of `touchedalgebraic`.
function algebraicpartition(p::TransientProblem, L::SparseMatrixCSC, RJ::SparseMatrixCSC, injection::SparseMatrixCSC,
        lineinjection::SparseMatrixCSC, blockscatter::SparseMatrixCSC)
    Zall, Zcall = sparse(p.directions), sparse(p.constraints)
    droptol!(Zall, ALGEBRAICDROPTOL); droptol!(Zcall, ALGEBRAICDROPTOL)
    touched = touchedalgebraic(Zall, Zcall, L, RJ, injection, lineinjection, blockscatter)
    return (; Zall, Zcall, touched)
end

# The constraints at the time `t` on the rates of the nodes with
# capacitance and on the blocks' states, as an orthonormal basis of their
# rows' span over the rates and then the states, a column each, none when
# there are none, in the coordinates `scales .* u`: a state scaled to the
# size its output terms take in the blocks' rows over the pump's period
# beside the rates' (see `outputsizes`), its own scale being its
# realization's. They are the combinations of the
# equations without capacitance, the capacitor free islands' and the
# scattering blocks' rows, in which the islands' rates and the blocks'
# port currents cancel (the left null vectors of `ratesystem`) and no
# flux, junction or line wave remains: a block whose `I + S` is singular,
# an ideal through or transformer between nodes with capacitance, ties
# their voltages so, and a rational or a pumped block whose direct term
# is such a block ties them to its states, whose output terms its rows
# carry. The rule keeps the residual of such a linear constraint without
# a source, so a rate off it is carried as it is, a multiplier of one.
# The last `turning` columns weigh a pumped block's converted outputs,
# with their weights at `t`, and turn with the pump: the rule keeps their
# residuals within the steps' error only. The perfect couplings'
# constraints differentiated, `h v = 0` on the node rates (see
# `couplingconstraints`), are among those which do not turn. The first
# `rates` coordinates are the rates.
function rateconstraints(p::TransientProblem, t::Real = 0.0; rtol = RATESYSTEMRTOL)
    (; islands, auxrows, rs) = circuitratesystem(p.subnetworks, p.G, p.L, p.blocks; rtol)
    Y = Matrix(nullcombinations(rs, islands, auxrows, size(p.G, 1)))
    nn = p.Nnodal
    O = blockoutputs(p, t)
    # the largest entry of a sparse matrix, of its stored ones: a reduction
    # over the matrix with a start value reads every entry
    largest(M) = maximum(abs, nonzeros(M); init = 0.0)
    gmax = max(largest(p.G), floatmin(Float64))
    scales = vcat(ones(nn), [s > 0 ? s/gmax : 1.0 for s in outputsizes(p)])
    coupling = vcat(Matrix(transpose(couplingconstraints(p, p.L)[:, 1:nn])), zeros(length(scales) - nn, size(p.couplednull, 2)))
    size(Y, 2) == 0 && return (; Q = orthonormalcolumns(coupling), scales, turning = 0, rates = nn)
    # the combinations of them without a flux, a junction or a wave, and
    # their rates and states, each part against the largest entry of its
    # matrix, as what cancels in a null vector does so to roundoff
    scaled(A, M) = (s = largest(M); iszero(s) ? A : A ./ s)
    rest = vcat(scaled(transpose(p.L)*Y, p.L), scaled(p.RJ*Y, p.RJ),
        scaled(transpose(p.lineE)*Y, p.lineE))
    K = size(rest, 1) == 0 ? Matrix(1.0I, size(Y, 2), size(Y, 2)) :
        nullspace(rest; atol = rtol)
    YK = Y*K
    rows = vcat(transpose(p.G[:, 1:nn])*YK, transpose(O)*YK) ./ (gmax .* scales)
    # the combinations which weigh no converted output, and the others,
    # told apart in the rows' coordinates
    T = convertedweights(p, YK, gmax .* scales[nn + 1:end])
    still = iszero(T) ? Matrix(1.0I, size(YK, 2), size(YK, 2)) : nullspace(T; atol = rtol)
    kept(A) = A[:, [norm(c) > rtol for c in eachcol(A)]]
    Qstill = orthonormalcolumns(hcat(kept(rows*still), coupling))
    turns = kept(rows*nullspace(transpose(still)))
    Qturn = orthonormalcolumns(kept(turns .- Qstill*(transpose(Qstill)*turns)))
    return (; Q = hcat(Qstill, Qturn), scales, turning = size(Qturn, 2), rates = nn)
end

# The weights of the combinations `YK` of the equations on the pumped
# blocks' converted outputs at their largest, two, a row per converted
# output and state, a column per combination, each state's over its
# divisor in `statescales`: the rows of `rateconstraints` in its
# coordinates, and so whatever a block's realization scales its states by.
function convertedweights(p::TransientProblem, YK::Matrix{Float64}, statescales::Vector{Float64})
    weights = [(4p.Lscale/phi0) .* (transpose(m.C)*YK[b.auxbase .+ eachindex(b.signal), :]) ./
        statescales[b.zbase .+ axes(b.A, 1)] for b in p.blocks for m in b.modulations]
    return reduce(vcat, weights; init = zeros(0, size(YK, 2)))
end

# The size of each block state's output terms in its block's rows over
# the pump's period, a converted one at its largest weight, two: the
# largest over the rows of the sum of their magnitudes, zero for a state
# which no output reads.
function outputsizes(p::TransientProblem)
    sizes = zeros(blockstates(p))
    for b in p.blocks, q in eachindex(b.signal), k in axes(b.A, 1)
        v = abs(b.C[q, k]) + sum(m -> 2abs(m.C[q, k]), b.modulations; init = 0.0)
        sizes[b.zbase + k] = max(sizes[b.zbase + k], 2p.Lscale/phi0*v)
    end
    return sizes
end

# The terms of the blocks' states in their port rows at the time `t`, as
# the step's residual carries them, `(n, states)`: minus each output term,
# the unconverted one and the converted ones with their weights at `t`,
# scattered onto the rows of its block's ports (see `rationalcoupling`).
function blockoutputs(p::TransientProblem, t::Real)
    oi, oj, ov = Int[], Int[], Float64[]
    for b in p.blocks, q in eachindex(b.signal), k in axes(b.A, 1)
        v = b.C[q, k]
        for m in b.modulations
            v += modulationweight(b, m, t)*m.C[q, k]
        end
        iszero(v) || (push!(oi, b.auxbase + q); push!(oj, b.zbase + k); push!(ov, -2p.Lscale/phi0*v))
    end
    return sparse(oi, oj, ov, length(p), blockstates(p))
end

# The correction along the directions from the violation in the work's
# `g`: the coefficients `alpha = -(Z' (L + J'(x)) Z)^-1 g` per condition,
# with the Jacobians at the phases in `hphi`, or with `kept` on the
# factorizations the conditions keep (see `projectionsolve!`), and the
# state's move `Z alpha` into the work's `work`; none for the conditions
# `open` does not hold, when it is given.
function constraintcorrection!(pw::ProjectionWork, pr::ConstraintProjection, open = nothing; kept::Bool = false)
    projectionsolve!(pw, pr, false, open; kept)
    pw.alpha .*= -1
    copyto!(pw.dalpha, pw.alpha)
    stepmul!(pw.work, pr.Z, pw.dalpha)
    return pw.work
end

# The endpoint `x`, one column per condition, projected onto the
# constraints: Newton on the coefficients along the directions, from the
# residual and its floor of `constraintresidual!` and the correction of
# `constraintcorrection!`, until the residual is at its floor, or at the
# floor of the state the last correction was computed at, whose rounding
# the correction carries (a state the projection moves toward zero, as a
# junction at zero phase on a node without capacitance, shrinks the terms
# and their floor with the residual), `gb` being
# the drive along the constraints' rows, `(directions, conditions)` on
# the host, and `gbabs` the magnitudes of its terms; a linear constraint
# is met by one correction. Each condition keeps its factorization of
# the Jacobian across corrections and endpoints, as the stage operator
# keeps its own (see `newtonsolve!`), a correction on it a chord
# (simplified Newton) step, and refreshes it at the current state before
# a correction when the last left the residual above `contraction` times
# the one before, or when at the rate it contracted the floor lies beyond
# the corrections left, the floor being many orders below an endpoint's
# first residual, or when it has none of its own yet. A refresh is the
# Jacobian at that state, so poorly contracting corrections refresh as
# often as Newton does, and it is not carried to the next endpoint,
# whose residual always asks for a correction. The work holds one
# factorization per condition, or one for one condition. A condition is
# corrected until its own residual has reached its floor and no further,
# so that its endpoint does not depend on the conditions beside it, and
# the work's `open` holds the conditions which have not. `moved!` is
# called with each move of the state. Returns whether every residual
# reached its floor within `iterations` corrections.
function projectendpoint!(x, pw::ProjectionWork, pr::ConstraintProjection, gb, gbabs, iterations::Int, moved! = nothing;
        contraction::Float64 = NEWTONCONTRACTION)
    open = pw.open
    fill!(pw.previous, Inf)
    fill!(pw.previousfloor, 0.0)
    for iteration in 1:iterations + 1
        floor = constraintresidual!(pw, pr, x, gb, gbabs)
        for j in axes(gb, 2)
            residual = maximum(abs, view(pw.g, :, j))
            open[j] = !(residual <= max(floor[j], pw.previousfloor[j]))
            pw.previousfloor[j] = floor[j]
            rate = residual/pw.previous[j]
            slow = 0 < rate < 1 && floor[j] < residual && log(floor[j]/residual)/log(rate) > iterations - iteration + 1
            pw.refresh[j] = pw.factorizations[j] == 0 || rate > contraction || slow
            pw.previous[j] = residual
        end
        any(open) || return true
        iteration > iterations && return false
        constraintcorrection!(pw, pr, open; kept = true)
        x .+= pw.work
        isnothing(moved!) || moved!(pw.work)
        isempty(pr.pj) && return true
    end
    return false
end

# The violation of the constraints along the projected directions at the
# state `x`, one column per condition: `Z' (L x + J(x)) - gb` with `gb`
# the drive along the rows, `(directions, conditions)` on the host, into
# the work's `g`, the projected junctions' phases left in `hphi`. Returns
# the roundoff floor of the violation per condition, the unit roundoff
# times the magnitudes of the terms summed, entry by entry, `gbabs` being
# those of the drive: the terms cancel at the solution, two junctions in
# series on an island balancing their currents, so their sum says
# nothing of the rounding in it. A junction's phase is a difference of
# node fluxes which may be far larger than it, in a series array or in
# the voltage state, so the rounding of the phases, `|RJp| |x|`, enters
# through the junctions' stiffness as well.
function constraintresidual!(pw::ProjectionWork, pr::ConstraintProjection, x, gb, gbabs)
    if !isempty(pr.pj)
        stepmul!(pw.phip, pr.RJp, x)
        copyto!(pw.hphi, pw.phip)
    end
    stepmul!(pw.zwork, pr.ZcL, x)
    copyto!(pw.g, pw.zwork)
    pw.work .= abs.(x)
    stepmul!(pw.zwork2, pr.ZcLabs, pw.work)
    copyto!(pw.alpha, pw.zwork2)
    current, slope = pw.current, pw.slope
    relationinto!(current, pr.relationsp, pw.hphi)
    current .*= pr.lmoljp
    slope .= abs.(current)
    mul!(pw.kwork, pr.RJZltabs, slope)
    pw.alpha .+= pw.kwork .+ gbabs
    if !isempty(pr.pj)
        stepmul!(pw.phim, pr.RJpabs, pw.work)
        copyto!(pw.hphiabs, pw.phim)
        derivativeinto!(slope, pr.relationsp, pw.hphi)
        slope .= pr.lmoljp .* abs.(slope) .* pw.hphiabs
        mul!(pw.kwork, pr.RJZltabs, slope)
        pw.alpha .+= pw.kwork
    end
    for j in axes(gb, 2)
        pw.floor[j] = RESIDUALROUNDOFF*maximum(view(pw.alpha, :, j))
    end
    mul!(pw.g, transpose(pr.RJZl), current, 1.0, 1.0)
    pw.g .-= gb
    return pw.floor
end

# The projection of a problem under the scaled matrices, or nothing
# where no direction needs one. A direction whose constraint no junction,
# drive, line or block enters is linear with a constant right hand side,
# which the stages keep exactly, so it is left alone; the others are
# projected. The reading covers every capacitor free island and block
# current row through the rate system's pseudoinverse, which determines
# what the equations determine and leaves the algebraic directions to
# the projection.
function constraintprojection(p::TransientProblem, G::SparseMatrixCSC, L::SparseMatrixCSC, RJ::SparseMatrixCSC,
        lmolj::Vector{Float64}, injection::SparseMatrixCSC, constant::Vector{Float64}, lineinjection::SparseMatrixCSC,
        blockscatter::SparseMatrixCSC, partition, backend)
    n = length(p)
    Zall, Zcall, touched = partition.Zall, partition.Zcall, partition.touched
    directions = p.algebraic[touched]
    Zh, Zch = Zall[:, touched], Zcall[touched, :]
    Zlh = sparse(transpose(Zch))
    # the reading: the capacitor free islands and the block current rows
    readrows = [z for z in p.inertialess if all(<=(p.Nnodal), z)]
    auxrows = [b.auxbase + q for b in p.blocks for q in eachindex(b.signal)]
    coupled, H, accel, crows, bordered = coupledreading(p, L, readrows, Zh)
    append!(auxrows, coupled)
    (isempty(directions) && isempty(readrows) && isempty(auxrows)) && return nothing
    indicator = dirs -> sparse(foldl(append!, dirs; init = Int[]), [c for (c, z) in enumerate(dirs) for _ in z],
        ones(sum(length, dirs; init = 0)), n, length(dirs))
    support = [i for c in 1:size(Zh, 2) for i in findnz(Zh[:, c])[1]]
    accelnodes = unique!(rowvals(sparse(transpose(accel))))
    pj = sort!(unique!([i for node in vcat(support, foldl(append!, readrows; init = Int[]), accelnodes)
        for i in rowvals(RJ)[nzrange(RJ, node)]]))
    RJph = RJ[pj, :]
    RJZl = RJph*Zlh
    jacobian, jptr, jidx, jcoef = projectionplan(Zch*L*Zh, RJZl, RJph*Zh)
    Zrh = indicator(readrows)
    Eah = sparse(auxrows, 1:length(auxrows), ones(length(auxrows)), n, length(auxrows))
    nh = size(H, 1)
    Qh = vcat(sparse(transpose(hcat(Zrh, Eah))), accel)
    QGh = Qh*G
    if nh > 0
        QGh = vcat(QGh, H)
        Qh = vcat(Qh, spzeros(nh, n))
    end
    Minv = ratesystem(G, L, Zrh, Eah; hidden = H, extra = accel).pinv
    start = startreading(p, L, readrows, coupled, accel)
    # the projector onto the index three constraints, `I - P c'` with
    # `c' = g' H` and `P = C^+ c (c' C^+ c)^-1`, whose columns are those of
    # the rows `accel` (see `constraintonto!`)
    Pc = size(crows, 1) == 0 ? spzeros(n, 0) : sparse(transpose(accel))*inv(Matrix(crows*transpose(accel)))
    d = A -> devicesparse(A, backend)
    return ConstraintProjection(directions, pj, d(Zh), d(Zch*L), d(RJph), d(abs.(RJph)), RJZl, lmolj[pj],
        isnothing(p.relations) ? emptyrelations(zeros(0)) :
            hostrelations(p.relations, pj),
        jacobian, jptr, jidx, jcoef, Zch*injection, Vector(Zch*constant), Zch*lineinjection, Zch*blockscatter,
        d(abs.(Zch*L)), abs.(sparse(transpose(RJZl))), abs.(Zch*injection), abs.(Zch*lineinjection), abs.(Zch*blockscatter),
        readrows, auxrows, d(Zrh), d(Eah), d(Qh), d(QGh), d(Qh*L), RJph*sparse(transpose(Qh)), Minv,
        Qh*injection, Vector(Qh*constant), Qh*lineinjection, Qh*blockscatter,
        start, bordered, d(start.along), d(sparse(transpose(start.along))),
        d(sparse(Pc)), d(sparse(transpose(Pc))), d(crows), d(sparse(transpose(crows))))
end

# The constraints of the perfect couplings over the state, `w' Rc phi = 0`
# for each null vector `w` of the inductance matrix, a row each, which
# the constitutive rows `Rc' phi - Lc u = 0` of the coupled currents give
# along `w` and which act on the node fluxes, or differentiated on their
# rates; none without a perfect coupling.
function couplingconstraints(p::TransientProblem, L::SparseMatrixCSC)
    W, nn, n = p.couplednull, p.Nnodal, length(p)
    nc = size(W, 1)
    return hcat(SparseMatrixCSC{Float64,Int}(sparse(transpose(W))*L[nn .+ (1:nc), 1:nn]), spzeros(size(W, 2), n - nn))
end

# The currents the endpoint reading reads for the perfect couplings, and
# the rows it reads them with (see `ConstraintProjection`), for the
# groups of coupled inductors none of whose currents the projection holds
# among its directions `Zp`, whose constraints it keeps. The multiplier
# along a null vector `w` whose constraint `h = w' Rc` reaches a
# resistive direction among the islands `readrows`, `h Zr != 0`, is of
# index two, read from the islands' rows with the constraint
# differentiated, `h v = 0`, a hidden row of `hidden`. A combination
# `g` of the null vectors whose constraints reach no island,
# `g' H Zr = 0`, their nodes all with capacitance, or with those of
# several vectors cancelling on an island they share, is of index three:
# the node rows give the acceleration `C a = -(G v + L x + J(x) - b)` but
# along the islands, which the combination does not weigh, so its
# constraint twice differentiated, `g' H a = 0`, is the row
# `g' H C^+ (G v + L x + J(x) - b) = 0` of `accel` over the equations,
# `C^+` the inverse of the capacitance on the complement of the islands.
# Returns the currents of the groups read, the hidden rows, the rows of
# the index three combinations, their constraints `g' H`, and the
# factorization of the bordered capacitance `accel` was formed with,
# `nothing` without such combinations.
function coupledreading(p::TransientProblem, L::SparseMatrixCSC, readrows, Zp::SparseMatrixCSC)
    n, W, nn = length(p), p.couplednull, p.Nnodal
    size(W, 2) == 0 && return Int[], spzeros(0, n), spzeros(0, n), spzeros(0, n), nothing
    nc = size(W, 1)
    projected = falses(nc)
    for i in rowvals(Zp)
        nn < i <= nn + nc && (projected[i - nn] = true)
    end
    H = couplingconstraints(p, L)
    Zr = sparse(foldl(append!, readrows; init = Int[]), [c for (c, z) in enumerate(readrows) for _ in z],
        ones(sum(length, readrows; init = 0)), n, length(readrows))
    groups = blockcomponents(p.matrices.Lc)
    group = zeros(Int, nc)
    for (k, (g, _)) in enumerate(groups)
        group[g] .= k
    end
    # the null vectors of the groups the projection leaves, and their
    # constraints summed over each island, each of unit size and zero
    # where its terms cancel
    free = [q for q in axes(W, 2) if !any(i -> projected[i], groups[group[rowvals(W)[first(nzrange(W, q))]]][1])]
    isempty(free) && return Int[], spzeros(0, n), spzeros(0, n), spzeros(0, n), nothing
    HZr = droptol!(H[free, :]*Zr, ALGEBRAICDROPTOL)
    HZrt = sparse(transpose(HZr))
    reach = [free[i] for i in eachindex(free) if !isempty(nzrange(HZrt, i))]
    # the combinations of the free null vectors on which the islands'
    # sums vanish, per set of vectors the islands join
    gr, gc, gv = Int[], Int[], Float64[]
    k3 = 0
    at = zeros(Int, length(free))
    for (isles, cols) in blockcomponents(HZrt)
        isempty(cols) && continue
        Gm = isempty(isles) ? Matrix(1.0I, length(cols), length(cols)) :
            nullspace(transpose(densesub!(at, HZr, cols, isles)); atol = ALGEBRAICDROPTOL*sqrt(length(isles)))
        for j in axes(Gm, 2)
            k3 += 1
            for (i, c) in enumerate(cols)
                iszero(Gm[i, j]) || (push!(gr, free[c]); push!(gc, k3); push!(gv, Gm[i, j]))
            end
        end
    end
    accel, crows, F = spzeros(0, n), spzeros(0, n), nothing
    if k3 > 0
        Gamma = sparse(gr, gc, gv, size(W, 2), k3)
        # the inverse of the capacitance on the islands' complement, for a
        # right hand side the islands do not weigh: the capacitance
        # bordered by the islands' indicators, regular whatever the scale
        # of the capacitance against them
        Zn = Zr[1:nn, :]
        ni = size(Zn, 2)
        F = lu([p.C[1:nn, 1:nn] Zn; sparse(transpose(Zn)) spzeros(ni, ni)]; check = false)
        if !issuccess(F)
            nodes = join(p.circuit.nodenames[sort!(unique!([i for c in gr for i in findnz(H[c, 1:nn])[1]])) .+ 1], ", ")
            throw(ArgumentError(string("the perfect coupling of the inductors on the nodes ", nodes,
                " leaves the capacitance singular where its constraint reaches; the circuit is singular in time.")))
        end
        X = (F \ vcat(Matrix(transpose(H[:, 1:nn])*Gamma), zeros(ni, k3)))[1:nn, :]
        for j in axes(X, 2)
            c = view(X, :, j)
            tol = ALGEBRAICDROPTOL*maximum(abs, c; init = 0.0)
            c[abs.(c) .<= tol] .= 0
        end
        accel = hcat(sparse(transpose(X)), spzeros(k3, n - nn))
        crows = sparse(transpose(Gamma))*H
    end
    readgroups = falses(length(groups))
    for q in vcat(reach, gr)
        readgroups[group[rowvals(W)[first(nzrange(W, q))]]] = true
    end
    coupled = sort!([nn + c for k in findall(readgroups) for c in groups[k][1]])
    return coupled, H[reach, :], accel, crows, F
end

# The reading of the perfect couplings' multipliers at the start (see
# `startmultipliers!`): the rows over the equations it reads them from,
# the islands' sums and the index three rows `accel`, and the map from
# their residuals to the correction of the state, along the null vectors
# whose currents are all among the currents `coupled` the endpoint reads,
# by the minimum norm least squares solution of each set of null vectors
# and rows that share no other, its rows and columns balanced, and those
# null vectors over the state, `along`; nothing without them. The rows and the map depend on the circuit alone, so a
# batch reads every condition's multipliers with two sparse products.
function startreading(p::TransientProblem, L::SparseMatrixCSC, readrows, coupled::Vector{Int}, accel::SparseMatrixCSC)
    n, W, nn = length(p), p.couplednull, p.Nnodal
    nc = size(W, 1)
    read = falses(nc)
    for i in coupled
        read[i - nn] = true
    end
    cols = [q for q in axes(W, 2) if all(c -> read[c], view(rowvals(W), nzrange(W, q)))]
    isempty(cols) && return (; rows = spzeros(0, n), map = spzeros(n, 0), along = spzeros(n, 0))
    Zr = sparse(foldl(append!, readrows; init = Int[]), [c for (c, z) in enumerate(readrows) for _ in z],
        ones(sum(length, readrows; init = 0)), n, length(readrows))
    rows = vcat(sparse(transpose(Zr)), accel)
    # the state along each null vector
    EW = vcat(spzeros(nn, length(cols)), W[:, cols], spzeros(n - nn - nc, length(cols)))
    # the rows' entries, each against the largest of its row, an entry
    # within the rounding of its terms being zero
    Bt = sparse(transpose(rows*L*EW))
    for j in axes(Bt, 2)
        r = nzrange(Bt, j)
        tol = ALGEBRAICDROPTOL*maximum(abs, view(nonzeros(Bt), r); init = 0.0)
        for q in r
            abs(nonzeros(Bt)[q]) <= tol && (nonzeros(Bt)[q] = 0.0)
        end
    end
    B = sparse(transpose(dropzeros!(Bt)))
    mr, mc, mv = Int[], Int[], Float64[]
    at = zeros(Int, size(B, 1))
    for (R, C) in blockcomponents(B)
        (isempty(R) || isempty(C)) && continue
        Bb = densesub!(at, B, R, C)
        dr = [1/maximum(abs, r) for r in eachrow(Bb)]
        P = pinv(dr .* Bb; rtol = RATESYSTEMRTOL) .* transpose(dr)
        for (j, r) in enumerate(R), (i, c) in enumerate(C)
            iszero(P[i, j]) || (push!(mr, c); push!(mc, r); push!(mv, P[i, j]))
        end
    end
    return (; rows, map = EW*sparse(mr, mc, mv, length(cols), size(B, 1)), along = EW)
end

# The multipliers of the perfect couplings the endpoint reads (see
# `coupledreading`), the currents along the null vectors of the
# inductance matrix, which the fluxes of a state do not determine and
# which a state given by its fluxes and rates holds at zero: read at the
# start into the state `x` from the equations of the islands they reach
# and the index three rows, with the rates `v` and the drive `b` there,
# by least squares, the rest of the state as it is (see `startreading`).
# The step reads them at every endpoint, so this is what the start's
# check and its record see. Nothing without such a coupling.
function startmultipliers!(x::AbstractVector, v::AbstractVector, p::TransientProblem, pr, b::AbstractVector)
    (isnothing(pr) || size(pr.start.map, 2) == 0) && return x
    relations = isnothing(p.relations) ? emptyrelations(zeros(0)) : hostrelations(p.relations)
    current = p.lmolj .* relationat(relations, p.RJ*x)
    r = p.G*v .+ p.L*x .+ transpose(p.RJ)*current .- b
    x .-= pr.start.map*(pr.start.rows*r)
    return x
end

# The small solves of the projection per condition, `M_j^-1 g`, or with
# `transposed` `M_j'^-1 g`, on the columns of condition `j` of the work's
# `g` into its `alpha`, with `M_j = Z' (L + J'(x)) Z` the Jacobian of the
# constraints along the projected directions at the condition's phases
# in `hphi`, refactorized (see `factorprojection!`), or with `kept` on
# the factorization the condition keeps, refactorized where the work's
# `refresh` asks (see `projectendpoint!`); zero for the conditions `open`
# does not hold, when it is given.
function projectionsolve!(pw::ProjectionWork, pr::ConstraintProjection, transposed::Bool, open = nothing; kept::Bool = false)
    N = size(pw.hphi, 2)
    dirs = size(pw.g, 2) ÷ N
    isempty(pw.factors) && return pw.alpha
    for j in 1:N
        a = view(pw.alpha, :, (j - 1)*dirs + 1:j*dirs)
        if !isnothing(open) && !open[j]
            fill!(a, 0)
            continue
        end
        f = length(pw.factors) == 1 ? 1 : j
        if !kept || pw.refresh[j]
            factorprojection!(pw, pr, j, f)
            kept && (pw.factorizations[j] += 1)
        end
        F = pw.factors[f]::KLU.KLUFactorization{Float64,Int}
        a .= view(pw.g, :, (j - 1)*dirs + 1:j*dirs)
        transposed ? ldiv!(transpose(F), a) : ldiv!(F, a)
    end
    return pw.alpha
end

# Condition `j`'s Jacobian at its phases in the work's `hphi`, assembled
# into the work's `jacobian` on the projection's pattern, factorized into
# the work's factorization `f`: refactorized on the pivots of its last,
# or a new one where it has none.
function factorprojection!(pw::ProjectionWork, pr::ConstraintProjection, j::Int, f::Int)
    M, d = pw.jacobian, pw.dcol
    values = nonzeros(M)
    copyto!(values, nonzeros(pr.jacobian))
    if !isempty(pr.pj)
        derivativeinto!(d, pr.relationsp, view(pw.hphi, :, j))
        for p in eachindex(d)
            w = pr.lmoljp[p]*d[p]
            for q in pr.jptr[p]:pr.jptr[p + 1] - 1
                values[pr.jidx[q]] += w*pr.jcoef[q]
            end
        end
    end
    F = pw.factors[f]
    pw.factors[f] = isnothing(F) ? kluordered(M, pw.ordering; allowsingular = true) :
        refactorize!(KLUFactorization(), F, M)
    return pw
end

# The pattern of the projection's small Jacobians
# `Z' (L + J'(x)) Z = ZLZ + RJZl' Diagonal(lmolj J'(phi)) RJZ`, the
# couplings of the directions through the stiffness and through the
# junctions they share, with the values of `ZLZ`; and for each junction
# `p`, the positions in the pattern's values of the entries its stiffness
# adds to, `jidx[jptr[p]:jptr[p + 1] - 1]`, with the coefficients its
# stiffness multiplies there, so a condition's Jacobian is assembled in
# place, each junction adding to the couplings of the directions on its
# nodes.
function projectionplan(ZLZ::SparseMatrixCSC, RJZl::SparseMatrixCSC, RJZ::SparseMatrixCSC)
    k = size(ZLZ, 1)
    pattern(A) = SparseMatrixCSC(size(A)..., SparseArrays.getcolptr(A), rowvals(A), ones(nnz(A)))
    S = pattern(ZLZ) + sparse(transpose(pattern(RJZl)))*pattern(RJZ)
    M = SparseMatrixCSC(k, k, copy(SparseArrays.getcolptr(S)), copy(rowvals(S)), zeros(nnz(S)))
    position(i, j) = (r = nzrange(M, j); r[searchsortedfirst(view(rowvals(M), r), i)])
    for j in 1:k, q in nzrange(ZLZ, j)
        nonzeros(M)[position(rowvals(ZLZ)[q], j)] += nonzeros(ZLZ)[q]
    end
    RJZlt, RJZt = sparse(transpose(RJZl)), sparse(transpose(RJZ))
    jptr, jidx, jcoef = [1], Int[], Float64[]
    for p in 1:size(RJZ, 1)
        for qa in nzrange(RJZlt, p), qb in nzrange(RJZt, p)
            push!(jidx, position(rowvals(RJZlt)[qa], rowvals(RJZt)[qb]))
            push!(jcoef, nonzeros(RJZlt)[qa]*nonzeros(RJZt)[qb])
        end
        push!(jptr, length(jidx) + 1)
    end
    return M, jptr, jidx, jcoef
end

function projectionwork(pr::ConstraintProjection, backend, n::Int, N::Int, m::Int; kept::Bool = false)
    k, npj = length(pr.directions), length(pr.pj)
    kr, ka = length(pr.readrows), length(pr.auxrows)
    kq = size(pr.Q, 1)
    allocate = (dims...) -> backendzeros(backend, Float64, dims...)
    # the small Jacobians' factorization, analyzed on their pattern once
    # and first factorized at the junctions' stiffness at zero phase; each
    # condition refactorizes it with its own values. With `kept` each
    # condition keeps a factorization of its own, on the same ordering,
    # first factorized at its own values.
    jacobian = copy(pr.jacobian)
    factors = Union{Nothing,KLU.KLUFactorization{Float64,Int}}[]
    ordering = nothing
    if k > 0
        ordering = fillordering(KLUFactorization(), jacobian)
        if kept
            append!(factors, fill(nothing, N))
        else
            values = nonzeros(jacobian)
            for p in 1:npj, q in pr.jptr[p]:pr.jptr[p + 1] - 1
                values[pr.jidx[q]] += pr.lmoljp[p]*pr.jcoef[q]
            end
            push!(factors, kluordered(jacobian, ordering; allowsingular = true))
        end
    end
    return ProjectionWork(allocate(npj, N), zeros(npj, N), zeros(npj, N), allocate(npj, m), allocate(k, m), allocate(k, m),
        zeros(k, m), zeros(k, m), allocate(k, m), allocate(n, m), allocate(n, m),
        allocate(kq, m), allocate(kq, m), zeros(kq, m), zeros(kq, m), allocate(kr, m), allocate(ka, m), fill(false, N),
        zeros(npj, N), zeros(npj, N), zeros(N), zeros(k, m), jacobian, factors, ordering, fill(Inf, N), zeros(N), fill(false, N),
        zeros(Int, N), zeros(npj), ratework(pr.Minv, m), zeros(k, N), zeros(k, N), zeros(kq, N), zeros(size(pr.Zcinj, 2), N),
        allocate(size(pr.multipliers, 2), m), allocate(size(pr.crows, 1), m))
end

# The index one unknowns of the endpoint read from their equations: the
# residual `Q (G v + L x + J(x) - b)` from two products on the backend and
# the junction term on the host, the small solve, and the rate along the
# resistive directions and the current on the block rows moved by it.
# `junction` is the current of the projected junctions at the endpoint,
# `Lscale/Lj` times their relation at its phases (or, for a linearized
# reading, times their slope and the flux direction's phase) on the host,
# `gq` the drive along `Q` on the host.
function endpointread!(v, x, pr::ConstraintProjection, pw::ProjectionWork, junction, gq)
    kr = length(pr.readrows)
    isempty(pr.readrows) && isempty(pr.auxrows) && return nothing
    constraintonto!(x, pr, pw, pw.work)
    constraintonto!(v, pr, pw, pw.work)
    stepmul!(pw.qwork, pr.QG, v)
    stepmul!(pw.qwork2, pr.QL, x)
    pw.qwork .+= pw.qwork2
    copyto!(pw.gq, pw.qwork)
    mul!(pw.gq, transpose(pr.RJQ), junction, 1.0, 1.0)
    pw.gq .-= gq
    # the unknowns, the island rates and the currents, are as many as the
    # rows but for the hidden rows
    kc = kr + length(pr.auxrows)
    theta = size(pw.theta, 1) == kc ? pw.theta : view(pw.theta, 1:kc, :)
    ratesolve!(theta, pr.Minv, pw.gq, pw.ratework)
    theta .*= -1
    if kr > 0
        copyto!(pw.thetar, pw.theta[1:kr, :])
        stepmul!(pw.work, pr.Zr, pw.thetar)
        v .+= pw.work
    end
    if !isempty(pr.auxrows)
        copyto!(pw.thetaa, pw.theta[kr + 1:kc, :])
        stepmul!(pw.work, pr.Ea, pw.thetaa)
        x .+= pw.work
    end
    zeromultiplierrate!(v, pr, pw)
    return nothing
end

# The rate of the perfect couplings' multipliers the reading reads held
# at zero, `v -= W W' v` along their null vectors over the state: a
# multiplier enters no equation of a stage, so its rate, which the rule
# would carry from step to step with nothing to damp its rounding, is not
# a state of the step; the multiplier itself is read at every endpoint.
# Its own transpose.
function zeromultiplierrate!(v, pr::ConstraintProjection, pw::ProjectionWork)
    size(pr.multipliers, 2) == 0 && return v
    stepmul!(pw.mwork, pr.multiplierst, v)
    stepmul!(pw.work, pr.multipliers, pw.mwork)
    v .-= pw.work
    return v
end

# The flux or the rate `u` set onto the index three constraints of the
# perfect couplings, `c' u = 0` with `c' = g' H` (see `coupledreading`),
# `u -= P c' u`, along `P = C^+ c (c' C^+ c)^-1`, the accelerations the
# multipliers give: the stages hold the constraints, and the rule keeps
# their residuals, which nothing damps, from step to step, so the
# rounding of every step would add to them and, through the rule's
# endpoint, grow. `work` is a column of the state per column of `u`;
# with `transposed`, `u -= c P' u`.
function constraintonto!(u, pr::ConstraintProjection, pw::ProjectionWork, work; transposed::Bool = false)
    size(pr.crows, 1) == 0 && return u
    stepmul!(pw.cwork, transposed ? pr.Pct : pr.crows, u)
    stepmul!(work, transposed ? pr.crowst : pr.Pc, pw.cwork)
    u .-= work
    return u
end
