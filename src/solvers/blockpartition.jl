# Uniform harmonic nodes retain their specialized indexing. Explicit real
# unknowns add scalar nodes, and use the same elimination with rectangular panels.
abstract type BlockPartition end
struct UniformPartition <: BlockPartition
    width::Int
    count::Int
end
struct MixedPartition <: BlockPartition
    widths::Vector{Int}
    ptr::Vector{Int}
    index::Vector{Int}
end
function MixedPartition(widths)
    ptr = cumsum(vcat(1, widths))
    index = Vector{Int}(undef, ptr[end] - 1)
    for k in eachindex(widths)
        fill!(view(index, ptr[k]:ptr[k + 1] - 1), k)
    end
    MixedPartition(copy(widths), ptr, index)
end
function partition(n, m, widths)
    m > 0 || throw(ArgumentError("block width must be positive"))
    if widths === nothing
        n%m == 0 || throw(DimensionMismatch("equal square blocks required"))
        return UniformPartition(m, n÷m)
    end
    all(w -> w == 1 || w == m, widths) && sum(widths) == n ||
        throw(DimensionMismatch("block sizes must be scalar or harmonic and sum to the matrix dimension"))
    all(==(m), widths) ? UniformPartition(m, length(widths)) : MixedPartition(Int.(widths))
end
@inline blockcount(p::UniformPartition) = p.count
@inline blockcount(p::MixedPartition) = length(p.widths)
@inline blockwidth(p::UniformPartition, k) = p.width
@inline blockwidth(p::MixedPartition, k) = @inbounds p.widths[k]
@inline blockstart(p::UniformPartition, k) = (k - 1)*p.width + 1
@inline blockstart(p::MixedPartition, k) = @inbounds p.ptr[k]
@inline blockindex(p::UniformPartition, i) = (i - 1)÷p.width + 1
@inline blockindex(p::MixedPartition, i) = @inbounds p.index[i]
@inline blockmode(layout, p::UniformPartition, k) = layout
@inline blockmode(layout, p::MixedPartition, k) = blockwidth(p,
    k) == 1 ? ScalarModes() : layout
permute(p::UniformPartition, order) = p
permute(p::MixedPartition, order) = MixedPartition(p.widths[order])
@inline workpanel(W, p::UniformPartition, k) = view(W, :, :, k)
# Mixed blocks share one column-major RHS buffer without padded rows.
# Each block is a strided view with contiguous rows for BLAS/LAPACK.
@inline workpanel(W, p::MixedPartition, k) = view(W, p.ptr[k]:p.ptr[k + 1] - 1, :, 1)
workshape(p::UniformPartition, r) = (p.width, r, p.count)
workshape(p::MixedPartition, r) = (p.ptr[end] - 1, r, 1)
inverseshape(p::UniformPartition) = (p.width, p.count)
inverseshape(p::MixedPartition) = (p.ptr[end] - 1, 1)
@inline inverseblock(R, p::UniformPartition, k) = (R, k)
@inline inverseblock(R, p::MixedPartition, k) = (view(R, p.ptr[k]:p.ptr[k + 1] - 1, :), 1)
