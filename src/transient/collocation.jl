# The collocation machinery of the stepping rule on the second order
# system: the entries of its tableau, the rational blocks' stage algebra, and the real
# matrix of a step's stages, which the tangent and the adjoint, linear,
# factorize at each step on the stage equations' exact linearization, each
# stage at its own junction stiffness (see `StagePlan`).

# the entries of a column major square tuple
@inline entry(m::NTuple{Q}, i, j) where {Q} = m[i + isqrt(Q)*(j - 1)]

# The stage algebra of a rational block. Its states at the stages are
# linear in the state at the start and the incident waves at the stages,
# `Z = Zz z + Zu U` with `Z = M^(-1) (1 (x) I)` and `Zu = M^(-1) h (A_tab (x) B)`
# for `M = I - h A_tab (x) A`, the reflected waves are `b = C Z + D U`,
# and the state at the end is `z' = Ez z + Eu U` with the rule's weights;
# all constant matrices, factorized once per step size. In the complex
# stage basis the same algebra is the block's scattering matrix at the
# stage frequency `mu/h`, which the frozen operator carries exactly. The
# rule's first stage is the start of the step, whose incident waves
# `u_0` enter as well, with its tableau's column `alpha` on the first
# stage: `Z = Zz z + Zu U + Z0 u_0`, `Zz = M^(-1) (1 (x) I + h alpha (x)
# A)`, `Z0 = M^(-1) h (alpha (x) B)`, and `z' = Ez z + Eu U + E0 u_0`.
struct RationalStage
    block::Int
    Zz::Matrix{Float64}
    Zu::Matrix{Float64}
    Ez::Matrix{Float64}
    Eu::Matrix{Float64}
    Z0::Matrix{Float64}
    E0::Matrix{Float64}
end


# The coupling of every rational block's stage algebra, grouped: sparse
# operators on the stage stacked unknowns `[stage 1; ...; stage s]` of a
# batch, so that the reflected waves of all the blocks at every stage,
# and their states after the step, are a few products on the backend
# with no per-block or per-condition work on the host. With `G` the
# gather of the rates across the ports and the port currents, `S` the
# scatter onto the blocks' rows, `W_d`, `W_x` the incident waves from
# the gathered increments and values, `Z_u`, `Z_z` the stacked states at
# the stages from the incident waves and the states, and `E_z`, `E_u`
# the states' update: `P_d = Z_u W_d G`, `P_x = Z_u W_x G`, `P_z = Z_z`
# give the stacked states, the reflected waves at a stage are
# `sum_j w_j(t) C_j` times the states of that stage, `C_0` the output
# matrix of every block's unconverted response with the weight one and
# the rest the modulated outputs of the pumped blocks with the weights
# of the stage's time (see [`BlockModulation`](@ref)), scattered by `S`;
# `E_d = E_u W_d G`, `E_x = E_u W_x G`; the transposes the adjoint reads;
# and on the host the output matrices `C_j` for the resting waves. A circuit
# without a pumped block has the one term `S C_0`, which is the coupling
# of a block which does not convert. The stacked states and the update
# take the rate `v` and the flux `x` at the start of the step as well,
# through the incident waves at the first stage and the start's part of
# the stage rates, `-r_i v`: `P_v`, `P_s` and `E_v`, `E_s`, with their
# transposes.
struct RationalCoupling{M}
    nstates::Int
    Pd::M
    Px::M
    Pz::M
    Ez::M
    Ed::M
    Ex::M
    Pxt::M
    Pzt::M
    Ezt::M
    Edt::M
    Ext::M
    start::Bool
    Pv::M
    Ps::M
    Ev::M
    Es::M
    Pvt::M
    Pst::M
    Evt::M
    Est::M
    # the scatter of the output of each term onto the blocks' rows,
    # `(n, nstates)`, and its transpose
    SC::Vector{M}
    SCt::Vector{M}
    # which block and which modulated output each term after the first
    # is, for its weight at a time
    terms::Vector{Tuple{Int,Int}}
    # the output matrices of every term on the host, `(nports, nstates)`,
    # for the resting waves
    Cblk::Vector{SparseMatrixCSC{Float64,Int}}
    # on the host, the scatter onto the blocks' rows and the stacked
    # states from the stage unknowns, `P_d + P_x`, for the exact stage
    # solve of a pumped block (see [`StageCorrection`](@ref)) and the two
    # stages' matrix (see `StagePlan`)
    Shost::SparseMatrixCSC{Float64,Int}
    Phost::SparseMatrixCSC{Float64,Int}
    # the port rows with a modulated output term, the only rows the
    # stage correction acts on, and the modulated outputs of every term
    # after the first at each stage on those rows from the stacked stage
    # unknowns, `W_ij = (C_j P_i)[modulated, :]` with `P_i` the stage's
    # rows of `P_d + P_x`, stage by stage and term by term, on the backend
    modulated::Vector{Int}
    W::Vector{M}
    # the output scatter entrywise in magnitude, which bounds its rounding
    # against the states themselves rather than against their largest:
    # the scatter and the states both run over the decades the poles of a
    # fit span, and a norm of each pairs the largest of one with the
    # largest of the other whatever rows they are in; and the largest row
    # sum of each, which gives the cheap bound that decides whether the
    # entrywise one is needed
    SCabs::Vector{M}
    SCrows::Vector{Float64}
    # the stacked states' matrices entrywise in magnitude, `|P_d|`,
    # `|P_x|`, `|P_z|`, `|P_v|`, `|P_s|`, which bound their rounding against
    # the terms they sum, and the largest row sums of the first three
    Pdabs::M
    Pxabs::M
    Pzabs::M
    Pvabs::M
    Psabs::M
    Prows::NTuple{3,Float64}
end

function rationalcoupling(p::TransientProblem, stages::Vector{RationalStage}, tab::LobattoCoefficients, h, Lscale,
        blockgather::SparseMatrixCSC, blockscatter::SparseMatrixCSC, backend)
    nports = size(blockscatter, 2)
    nz = blockstates(p)
    s = stagecount(tab)
    # the incident waves at the stages, `(s nports)` stage major, from
    # the gathered rates and currents at the stages, `(2 s nports)`
    di, dj, dv = Int[], Int[], Float64[]
    xi, xj, xv = Int[], Int[], Float64[]
    offset, prow = 0, 0
    for b in p.blocks
        np = length(b.signal)
        for i in 1:s, q in 1:np
            row = (i - 1)*nports + prow + q
            for l in 1:s
                push!(di, row); push!(dj, (l - 1)*2nports + offset + q)
                push!(dv, entry(tab.ainv, i, l)/h*phi0/(2sqrt(b.R[q])))
            end
            push!(xi, row); push!(xj, (i - 1)*2nports + offset + np + q)
            push!(xv, sqrt(b.R[q])*phi0/(2Lscale))
        end
        offset += 2np
        prow += np
    end
    Wd = sparse(di, dj, dv, s*nports, 2s*nports)
    Wx = sparse(xi, xj, xv, s*nports, 2s*nports)
    # qualified: the package's quantum optics library defines a dense
    # `blockdiag` of its own
    Gs = SparseArrays.blockdiag(ntuple(_ -> blockgather, s)...)
    # the stacked states at the stages from the incident waves and from
    # the states, and the states' update
    ui, uj, uv = Int[], Int[], Float64[]
    zi, zj, zv = Int[], Int[], Float64[]
    ei, ej, ev = Int[], Int[], Float64[]
    fi, fj, fv = Int[], Int[], Float64[]
    prows = cumsum([0; [length(b.signal) for b in p.blocks]])
    for rs in stages
        b = p.blocks[rs.block]
        np, nzb = length(b.signal), size(b.A, 1)
        pr, zb = prows[rs.block], b.zbase
        ucol = (i, q) -> (i - 1)*nports + pr + q
        zrow = (i, k) -> (i - 1)*nz + zb + k
        # the stage algebra of a block whose realization is several
        # filters side by side, a pumped block's, is block diagonal over
        # them, and its structural zeros are not stored
        for i in 1:s, k in 1:nzb
            for l in 1:s, r in 1:np
                v = rs.Zu[(i - 1)*nzb + k, (l - 1)*np + r]
                iszero(v) || (push!(ui, zrow(i, k)); push!(uj, ucol(l, r)); push!(uv, v))
            end
            for l in 1:nzb
                v = rs.Zz[(i - 1)*nzb + k, l]
                iszero(v) || (push!(zi, zrow(i, k)); push!(zj, zb + l); push!(zv, v))
            end
        end
        for k in 1:nzb, l in 1:nzb
            v = rs.Ez[k, l]
            iszero(v) || (push!(ei, zb + k); push!(ej, zb + l); push!(ev, v))
        end
        for k in 1:nzb, i in 1:s, q in 1:np
            v = rs.Eu[k, (i - 1)*np + q]
            iszero(v) || (push!(fi, zb + k); push!(fj, ucol(i, q)); push!(fv, v))
        end
    end
    Zu = sparse(ui, uj, uv, s*nz, s*nports)
    Zz = sparse(zi, zj, zv, s*nz, nz)
    Ezb = sparse(ei, ej, ev, nz, nz)
    Eub = sparse(fi, fj, fv, nz, s*nports)
    Pd = Zu*Wd*Gs
    Px = Zu*Wx*Gs
    Ed = Eub*Wd*Gs
    Ex = Eub*Wx*Gs
    # the start's rate and flux: the incident waves at the first stage,
    # `W1d G v + W1x G x`, and the start's part of the stage rates,
    # `-r_i W1d G v` at stage `i`
    start = any(!iszero, startcolumn(tab))
    W1d, W1x = startwaves(p, nports, Lscale)
    r = startrateweights(tab)
    Wv = sparse(kron(reshape(-collect(r), :, 1), W1d*blockgather))
    Z0, E0 = startstates(stages, p, s, nz, nports, prows)
    Pv = Zu*Wv + Z0*W1d*blockgather
    Ps = Z0*W1x*blockgather
    Ev = Eub*Wv + E0*W1d*blockgather
    Es = E0*W1x*blockgather
    # the output terms: the unconverted response of every block, then
    # each modulated output of the pumped blocks
    Cblk = SparseMatrixCSC{Float64,Int}[]
    terms = Tuple{Int,Int}[]
    ci, cj, cv = Int[], Int[], Float64[]
    for rs in stages
        b = p.blocks[rs.block]
        np, nzb = length(b.signal), size(b.A, 1)
        for q in 1:np, k in 1:nzb
            iszero(b.C[q, k]) || (push!(ci, prows[rs.block] + q); push!(cj, b.zbase + k); push!(cv, b.C[q, k]))
        end
    end
    push!(Cblk, sparse(ci, cj, cv, nports, nz))
    push!(terms, (0, 0))
    for rs in stages
        b = p.blocks[rs.block]
        np, nzb = length(b.signal), size(b.A, 1)
        for (mi, m) in enumerate(b.modulations)
            ci, cj, cv = Int[], Int[], Float64[]
            for q in 1:np, k in 1:nzb
                iszero(m.C[q, k]) || (push!(ci, prows[rs.block] + q); push!(cj, b.zbase + k); push!(cv, m.C[q, k]))
            end
            push!(Cblk, sparse(ci, cj, cv, nports, nz))
            push!(terms, (rs.block, mi))
        end
    end
    t = A -> sparse(transpose(A))
    d = A -> devicesparse(sparse(A), backend)
    SC = [blockscatter*C for C in Cblk]
    Phost = sparse(Pd + Px)
    modulated = sort!(unique!(reduce(vcat, [rowvals(C) for C in Cblk[2:end]]; init = Int[])))
    W = [d((Cblk[j]*Phost[(i - 1)*nz + 1:i*nz, :])[modulated, :]) for i in 1:s for j in 2:length(Cblk)]
    return RationalCoupling(nz, d(Pd), d(Px), d(Zz), d(Ezb), d(Ed), d(Ex),
        d(t(Px)), d(t(Zz)), d(t(Ezb)), d(t(Ed)), d(t(Ex)),
        start, d(Pv), d(Ps), d(Ev), d(Es), d(t(Pv)), d(t(Ps)), d(t(Ev)), d(t(Es)),
        [d(M) for M in SC], [d(t(M)) for M in SC], terms, Cblk,
        sparse(blockscatter), Phost, modulated, W,
        [d(abs.(M)) for M in SC], [opnorm(M, Inf) for M in SC],
        d(abs.(Pd)), d(abs.(Px)), d(abs.(Zz)), d(abs.(Pv)), d(abs.(Ps)),
        (opnorm(sparse(Pd), Inf), opnorm(sparse(Px), Inf), opnorm(sparse(Zz), Inf)))
end

# the weight of every output term at the time `t`: one for the
# unconverted response, and the modulation of each converted output
function modulationweights!(w::AbstractVector, p::TransientProblem, cp::RationalCoupling, t)
    for (j, (bi, mi)) in enumerate(cp.terms)
        w[j] = j == 1 ? 1.0 : modulationweight(p.blocks[bi], p.blocks[bi].modulations[mi], t)
    end
    return w
end


function rationalstages(p::TransientProblem, tab::LobattoCoefficients, h)
    s = stagecount(tab)
    tableau = [entry(tab.a, i, j) for i in 1:s, j in 1:s]
    alpha = reshape(collect(startcolumn(tab)), :, 1)
    b0 = startweight(tab)
    start = any(!iszero, alpha)
    stages = RationalStage[]
    for (k, b) in enumerate(p.blocks)
        nz = size(b.A, 1)
        nz == 0 && continue
        np = size(b.B, 2)
        M = Matrix{Float64}(I, s*nz, s*nz) - h .* kron(tableau, b.A)
        F = lu(M)
        ones1 = kron(ones(s, 1), Matrix{Float64}(I, nz, nz))
        Zz = F \ (start ? ones1 .+ h .* kron(alpha, b.A) : ones1)
        Zu = F \ (h .* kron(tableau, b.B))
        Z0 = start ? F \ (h .* kron(alpha, b.B)) : zeros(s*nz, 0)
        # the weights on the stages' rates, the first stage's `b0` where
        # it is the start
        Ab = reduce(hcat, [tab.b[i] .* b.A for i in 1:s])
        Ez = Matrix{Float64}(I, nz, nz) .+ h .* (Ab*Zz)
        start && (Ez .+= (h*b0) .* b.A)
        Eu = h .* (Ab*Zu .+ reduce(hcat, [tab.b[i] .* b.B for i in 1:s]))
        E0 = start ? h .* (Ab*Z0 .+ b0 .* b.B) : zeros(nz, 0)
        push!(stages, RationalStage(k, Zz, Zu, Ez, Eu, Z0, E0))
    end
    return stages
end

# The incident waves of the blocks' ports from the gathered rates and
# currents of one time, `(nports, 2 nports)`: the rate's part and the
# current's, as `rationalcoupling` weighs them at each stage.
function startwaves(p::TransientProblem, nports::Int, Lscale)
    di, dj, dv = Int[], Int[], Float64[]
    xi, xj, xv = Int[], Int[], Float64[]
    offset, prow = 0, 0
    for b in p.blocks
        np = length(b.signal)
        for q in 1:np
            push!(di, prow + q); push!(dj, offset + q); push!(dv, phi0/(2sqrt(b.R[q])))
            push!(xi, prow + q); push!(xj, offset + np + q); push!(xv, sqrt(b.R[q])*phi0/(2Lscale))
        end
        offset += 2np
        prow += np
    end
    return sparse(di, dj, dv, nports, 2nports), sparse(xi, xj, xv, nports, 2nports)
end

# the stacked states at the stages and the states' update from the
# incident waves at the first stage, `(s nstates, nports)` and
# `(nstates, nports)`, each block's `Z0` and `E0` placed; empty where the
# rule's first stage is not the start
function startstates(stages::Vector{RationalStage}, p::TransientProblem, s::Int, nz::Int, nports::Int, prows)
    zi, zj, zv = Int[], Int[], Float64[]
    ei, ej, ev = Int[], Int[], Float64[]
    for rs in stages
        size(rs.Z0, 2) == 0 && continue
        b = p.blocks[rs.block]
        np, nzb = length(b.signal), size(b.A, 1)
        pr, zb = prows[rs.block], b.zbase
        for i in 1:s, k in 1:nzb, q in 1:np
            v = rs.Z0[(i - 1)*nzb + k, q]
            iszero(v) || (push!(zi, (i - 1)*nz + zb + k); push!(zj, pr + q); push!(zv, v))
        end
        for k in 1:nzb, q in 1:np
            v = rs.E0[k, q]
            iszero(v) || (push!(ei, zb + k); push!(ej, pr + q); push!(ev, v))
        end
    end
    return sparse(zi, zj, zv, s*nz, nports), sparse(ei, ej, ev, nz, nports)
end

# the rational blocks' frequency dependent hybrid entries at the complex
# frequency `s` as a sparse matrix on the state: their unconverted
# response, which the frozen stage operator carries at the stage
# frequency `mu/h` (a pumped block's converted outputs are the stage
# correction's, see [`StageCorrection`](@ref))
function rationalmatrix(p::TransientProblem, s, Lscale, n)
    rows, cols, vals = Int[], Int[], ComplexF64[]
    for b in p.blocks
        size(b.A, 1) == 0 && continue
        np = length(b.signal)
        Sr = b.C*((s*I - b.A) \ b.B)
        Bb = -s*Lscale .* Sr .* transpose(1 ./ sqrt.(b.R))
        Cb = -Sr .* transpose(sqrt.(b.R))
        for q in 1:np, r in 1:np
            push!(rows, b.auxbase + q); push!(cols, b.auxbase + r); push!(vals, Cb[q, r])
            b.signal[r] > 0 && (push!(rows, b.auxbase + q); push!(cols, b.signal[r]); push!(vals, Bb[q, r]))
            b.ref[r] > 0 && (push!(rows, b.auxbase + q); push!(cols, b.ref[r]); push!(vals, -Bb[q, r]))
        end
    end
    return sparse(rows, cols, vals, n, n)
end

# The values of one orientation of the stages' matrix (see `StagePlan`),
# the matrix or its transpose, in the compressed column order of that
# orientation, with its pattern `colptr` and `rowval`: the constant part
# `base`, and gathered per stored entry in a fixed order, so that a matrix
# is the same whatever assembles it, the junction terms, `jcoef` times the
# stiffness of the junction and stage `jrow` (the junctions at the first
# stage, then at the next), and the converted outputs, `bval` times the
# weight `brow` of the term and stage (the terms at the first stage, then
# at the next).
struct StageGather{VF, VI}
    colptr::VI
    rowval::VI
    base::VF
    jptr::VI
    jrow::VI
    jcoef::VF
    bptr::VI
    brow::VI
    bval::VF
end

"""
    StagePlan

The real matrix of a collocation step's stages, which the tangent and the
adjoint solve. On the stage stacked unknowns `[stage 1; ...; stage s]`
its block `(i, l)` is

    A2_il C/h^2 + A1_il G/h + delta_il (L + J_i) - B_il,

with `A1` and `A2` the entries of the inverse tableau and of its square,
`J_i` the junction stamp at stage `i`'s phases, so that each stage has its
own stiffness, and `B_il` the rational blocks' coupling of the stages at
stage `i`'s weights, the converted outputs of a pumped block among them.
Its pattern is the step operator's with the junction pairs and the blocks'
coupling, in every block. The plan holds the pattern on the host, the
values' gather in the matrix's own order (see `StageGather`), which a
host factorization and the adjoint's device factorization read, and on a
device in its transpose's order, which the device reads the matrix in for
the tangent; the counts of the stages, of the junctions and of the output
terms; whether the matrix is constant, without junctions and converted
outputs; and the host's fill reducing ordering of the pattern, each
node's stages together in the step operator's order, rows and columns,
which differ
where the step operator's diagonal has gaps.
"""
struct StagePlan{G}
    n::Int
    nstages::Int
    nj::Int
    nterms::Int
    constant::Bool
    pattern::SparseMatrixCSC{Float64,Int}
    natural::G
    transposed::Union{Nothing, G}
    ordering::FactorizationCache
    # the batched LU's static plans of the matrix, for the tangent, and of
    # its transpose, for the adjoint, from the pattern alone, each planned
    # at the first response that asks and kept for the responses after
    staticplans::Vector{Any}
    # the only constructor, and it takes the parameter, which a host's
    # plan leaves to its plain field alone
    StagePlan{G}(n, nstages, nj, nterms, constant, pattern, natural, transposed, ordering) where {G} =
        new{G}(n, nstages, nj, nterms, constant, pattern, natural, transposed, ordering, Any[nothing, nothing])
end

# the plan of a system's stages' matrix from its scaled matrices `C`,
# `G`, `L`, the step operator `K`, all on the host, the junction incidence
# `RJ` and the blocks' coupling or nothing, on `backend`
function stageplan(C, G, L, K, RJ, tab::LobattoCoefficients, h, coupling, backend)
    n, nj = size(K, 1), size(RJ, 1)
    s = stagecount(tab)
    # the blocks' coupling of stage `l` into stage `i` through each output
    # term: the unconverted response at the weight one, then the converted
    # outputs at the stage's weights
    nz = isnothing(coupling) ? 0 : coupling.nstates
    nterms = isnothing(coupling) ? 0 : length(coupling.Cblk)
    blocks = [sparse(coupling.Shost*coupling.Cblk[j]*coupling.Phost[(i - 1)*nz + 1:i*nz, (l - 1)*n + 1:l*n])
        for j in 1:nterms, i in 1:s, l in 1:s]
    # every entry as row, column and value in the matrix's coordinates:
    # the constant part, the junction terms with their stiffness's row, and
    # the converted outputs with their weight's
    rb, cb, vb = Int[], Int[], Float64[]
    rj, cj, jrow, jcoef = Int[], Int[], Int[], Float64[]
    rt, ct, brow, bval = Int[], Int[], Int[], Float64[]
    place! = (M, i, l, s) -> begin
        I, J, V = SparseArrays.findnz(M)
        append!(rb, I .+ (i - 1)*n); append!(cb, J .+ (l - 1)*n); append!(vb, s .* V)
        nothing
    end
    for i in 1:s, l in 1:s
        place!(C, i, l, entry(tab.ainv2, i, l)/h^2)
        place!(G, i, l, entry(tab.ainv, i, l)/h)
        i == l && place!(L, i, l, 1.0)
        nterms > 0 && place!(blocks[1, i, l], i, l, -1.0)
    end
    RJt = sparse(transpose(RJ))
    for i in 1:s, k in 1:nj, pa in nzrange(RJt, k), pb in nzrange(RJt, k)
        push!(rj, rowvals(RJt)[pa] + (i - 1)*n); push!(cj, rowvals(RJt)[pb] + (i - 1)*n)
        push!(jrow, k + (i - 1)*nj); push!(jcoef, nonzeros(RJt)[pa]*nonzeros(RJt)[pb])
    end
    for j in 2:nterms, i in 1:s, l in 1:s
        I, J, V = SparseArrays.findnz(blocks[j, i, l])
        append!(rt, I .+ (i - 1)*n); append!(ct, J .+ (l - 1)*n)
        append!(brow, fill(j + (i - 1)*nterms, length(I))); append!(bval, .-V)
    end
    # the pattern: the step operator's, the junction pairs' and the
    # blocks' coupling's, in every block
    kcol = Vector{Int}(undef, nnz(K))
    for j in 1:n
        kcol[nzrange(K, j)] .= j
    end
    P = sparse(vcat(rowvals(K), mod1.(rb, n), mod1.(rj, n), mod1.(rt, n)), vcat(kcol, mod1.(cb, n), mod1.(cj, n),
        mod1.(ct, n)), zeros(nnz(K) + length(rb) + length(rj) + length(rt)), n, n)
    pattern = stagepattern(P, s)
    gather = transposed -> stagegather(pattern, transposed, (rb, cb, vb), (rj, cj, jrow, jcoef), (rt, ct, brow, bval), backend)
    natural = gather(false)
    return StagePlan{typeof(natural)}(n, s, nj, nterms, nj == 0 && isempty(bval), pattern, natural,
        backend isa CPU ? nothing : gather(true), FactorizationCache())
end

# the pattern of the `s` by `s` blocks of the square `P`, its values zero
function stagepattern(P::SparseMatrixCSC, s::Int)
    n, m = size(P, 1), nnz(P)
    cp, rv = SparseArrays.getcolptr(P), rowvals(P)
    colptr, rowval = Vector{Int}(undef, s*n + 1), Vector{Int}(undef, s*s*m)
    colptr[1] = 1
    q = 0
    for block in 0:s - 1, j in 1:n
        for shift in 0:n:(s - 1)*n, e in cp[j]:cp[j + 1] - 1
            q += 1
            rowval[q] = rv[e] + shift
        end
        colptr[block*n + j + 1] = q + 1
    end
    return SparseMatrixCSC(s*n, s*n, colptr, rowval, zeros(s*s*m))
end

# the gather of the values of the matrix of pattern `pattern`, or of its
# transpose, from the entries of its constant part, its junction terms and
# its converted outputs (see `StageGather`)
function stagegather(pattern::SparseMatrixCSC, transposed::Bool, constantpart, junctions, converted, backend)
    S = transposed ? sparse(transpose(pattern)) : pattern
    colptr, rowval = SparseArrays.getcolptr(S), rowvals(S)
    position = (r, c) -> transposed ? storedposition(colptr, rowval, c, r) : storedposition(colptr, rowval, r, c)
    rb, cb, vb = constantpart
    base = zeros(nnz(S))
    for k in eachindex(rb)
        base[position(rb[k], cb[k])] += vb[k]
    end
    # each list grouped by its entries, in the order it was formed
    grouped = (rows, cols) -> begin
        at = [position(rows[k], cols[k]) for k in eachindex(rows)]
        order = sortperm(at; alg = MergeSort)
        ptr = zeros(Int, nnz(S) + 1)
        ptr[1] = 1
        for q in at
            ptr[q + 1] += 1
        end
        cumsum!(ptr, ptr)
        ptr, order
    end
    rj, cj, jrow, jcoef = junctions
    jptr, jorder = grouped(rj, cj)
    rt, ct, brow, bval = converted
    bptr, border = grouped(rt, ct)
    host = backend isa CPU
    index = x -> host ? Vector{Int}(x) : tobackend(backend, Vector{Int32}(x))
    value = x -> tobackend(backend, Vector{Float64}(x))
    return StageGather(index(colptr), index(rowval), value(base), index(jptr), index(jrow[jorder]), value(jcoef[jorder]),
        index(bptr), index(brow[border]), value(bval[border]))
end

# the fill reducing ordering of the stages' pattern from the step
# operator's, `nothing` for KLU's own: each node's stages one after the
# other, the nodes in the step operator's order, which eliminates the
# pattern's small blocks as that order eliminates its entries. Where
# the step operator's rows are matched to other columns, its diagonal
# having gaps (see `fillordering`), each stage's rows are matched to that
# stage's columns alike, and the fill is the pattern's so permuted.
function stageordering(ordering, pattern::SparseMatrixCSC, n::Int)
    isnothing(ordering) && return nothing
    perm = orderingpermutation(ordering)
    s = size(pattern, 1) ÷ n
    stages = p -> vec(transpose(reduce(hcat, [p .+ (i - 1)*n for i in 1:s])))
    if ordering.rows == perm
        pairs = stages(perm)
        fill, _ = symbolicfill(_symmetricpattern(pattern), pairs)
        return FillOrdering(pairs, fill)
    end
    # the column matched to each row, in either stage
    cols = similar(perm)
    cols[ordering.rows] = perm
    rows = stages(ordering.rows)
    fill, _ = symbolicfill(_symmetricpattern(pattern[:, reduce(vcat, [cols .+ (i - 1)*n for i in 1:s])]), rows)
    return FillOrdering(stages(perm), fill, rows)
end

# What a transient system holds of its collocation rule: the
# coefficients, the imaginary part of the complex stage matrix, at the
# eigenvalue `mu` of the inverse tableau in the upper half plane, on the
# Jacobian's pattern, the complex matrix the factorization reads, the
# stage algebra of the rational blocks, and the plan of the stages' matrix
# the tangent and the adjoint solve, built at their first use.
struct Collocation{C, V, M, R, SM, P}
    coefficients::C
    imvals::V
    cjacobian::M
    # the complex entries of the rational blocks' unconverted responses
    # at the stage frequency on the pattern, and the blocks' stage
    # algebra: the grouped coupling of the blocks, or nothing without
    # any, as a union within the backend's sparse matrix type, so that
    # the stage's type, and with it the system's, the stepper's and every
    # response's, is the backend's alone, a circuit with a block runs on
    # the code compiled for one without, and a presence check is a branch
    # rather than a specialization; and whether any block is pumped, which
    # is when the step's solves carry a correction
    rationalvals::R
    coupling::Union{Nothing, RationalCoupling{SM}}
    pumped::Bool
    # The fill reducing ordering of the stage matrix's pattern for a host
    # factorization, chosen once for the system: every fresh factorization
    # of a condition, a chunk or a checkpoint window on the system takes
    # it, and only reads it, so the chunks of a batch share it across
    # threads. Empty on a device, which orders its batch itself, and under
    # the batched LU, whose static plan orders it.
    ordering::FactorizationCache
    # the static plan of the stage pattern under the batched LU, a
    # `StaticLUPlan`, chosen at the system's first batch and kept for the
    # batches after; nothing until then
    staticplan::Base.RefValue{Any}
    # the plan of the stages' matrix, whose host ordering derives from
    # the stage matrix's, built by the first response that factorizes it
    # (see `stageplan!`), and nothing until then: a solve alone never
    # reads it; the lock keeps the chunks of a batch from building it twice
    stages::Base.RefValue{Union{Nothing, P}}
    stageslock::ReentrantLock
    # The only constructor, and it takes the parameters: `SM` appears in
    # the union field alone, so a circuit without a coupling passes
    # `nothing` and leaves it with nothing to infer from. `collocation`
    # reads it off the backend.
    Collocation{C, V, M, R, SM, P}(coefficients, imvals, cjacobian, rationalvals, coupling, pumped, ordering,
        staticplan) where {C, V, M, R, SM, P} =
        new{C, V, M, R, SM, P}(coefficients, imvals, cjacobian, rationalvals, coupling, pumped, ordering,
            staticplan, Ref{Union{Nothing, P}}(nothing), ReentrantLock())
end

# the stage with its union field's type taken from the backend, and on
# the host the ordering `factorization` chooses for its pattern
function collocation(tab, imvals, cjacobian, rationalvals, coupling, backend, pumped, factorization)
    SM = typeof(devicesparse(sparse(zeros(1, 1)), backend))
    ordering = FactorizationCache()
    backend isa CPU && seedordering!(ordering, cjacobian, fillordering(factorization, cjacobian))
    return Collocation{typeof(tab), typeof(imvals), typeof(cjacobian), typeof(rationalvals), SM, stageplantype(backend)}(tab,
        imvals, cjacobian, rationalvals, coupling, pumped, ordering, Ref{Any}(nothing))
end

# the type of the plan of the stages' matrix on `backend`, whose gathers
# hold host vectors on the host and the device's 32 bit indices on a device
stageplantype(::CPU) = StagePlan{StageGather{Vector{Float64}, Vector{Int}}}
stageplantype(backend::Backend) =
    StagePlan{StageGather{typeof(tobackend(backend, Float64[])), typeof(tobackend(backend, Int32[]))}}

# The plan of a system's stages' matrix, built at its first use from the
# problem's scaled matrices and the step operator, and on the host with
# the ordering derived from the stage matrix's, and kept on the stage.
function stageplan!(sys::TransientSystem)
    g = sys.collocation
    plan = g.stages[]
    isnothing(plan) || return plan
    lock(g.stageslock)
    try
        plan = g.stages[]
        isnothing(plan) || return plan
        p, h, tab = sys.problem, sys.h, g.coefficients
        mu = complexeigenvalue(tab)
        K = spaddkeepzeros(spaddkeepzeros(scaledsparse(real((mu/h)^2), p.C), scaledsparse(real(mu/h), p.G)), p.L)
        built = stageplan(p.C, p.G, p.L, K, p.RJ, tab, h, g.coupling, sys.backend)
        sys.backend isa CPU && seedordering!(built.ordering, built.pattern,
            stageordering(g.ordering.ordering, built.pattern, built.n))
        g.stages[] = built
        return built
    finally
        unlock(g.stageslock)
    end
end

# The entries of a sparse matrix `A` placed on the pattern of the real
# Jacobian, which holds every entry of the step matrix and of the blocks'
# rows, as the values of the pattern; on a device the pattern is stored
# transposed, as the column structure of the transpose, and `A` is
# placed transposed on it.
patterncolumns(Jrs::SparseMatrixCSC) = SparseArrays.getcolptr(Jrs), rowvals(Jrs)
patterncolumns(Jrs::DeviceSparsePattern) = Array(Jrs.colptr), Array(Jrs.rowval)
function patternvalues(A::SparseMatrixCSC{T}, Jrs, transposed::Bool) where {T}
    colptr, rowval = patterncolumns(Jrs)
    n = length(colptr) - 1
    pattern = SparseMatrixCSC(n, n, Vector{Int}(colptr), Vector{Int}(rowval), ones(Bool, length(rowval)))
    B = dropzeros(transposed ? sparse(transpose(A)) : A)
    vals = zeros(T, length(rowval))
    vals[sparseaddmap(pattern, B)] .= nonzeros(B)
    return vals
end

# a stage of a stage pair: the column of an `(n, 2)` array, or the
# contiguous matrix of an `(n, ndir, 2)` array of directions
stage(a::AbstractMatrix, i) = view(a, :, i)
stage(a::AbstractArray{<:Any,3}, i) = view(a, :, :, i)
# The cubic Lagrange stencil that reads a current at a stage time of the
# step from recorded time `k` to `k + 1` off the recorded grid: the four
# grid indices and their weights, one sided at the ends of the record, and
# linear on a record too short for four points, whose last two weights
# are zero. Fourth order, so a smooth current keeps the method's order.
# Tuples, which a step reads without allocating.
function stagestencil(k::Int, nt::Int, c::Float64)
    if nt < 4
        return (k, k + 1, k, k), (1 - c, c, 0.0, 0.0)
    end
    first = k == 1 ? 1 : k == nt - 1 ? nt - 3 : k - 1
    s = c + (k - first)
    weight = j -> prod((s - m)/(j - m) for m in 0:3 if m != j)
    return (first, first + 1, first + 2, first + 3), (weight(0), weight(1), weight(2), weight(3))
end
