
# the indices in consecutive batches of at most `size`, each a view of
# them, the chunks a connection runs on (see `runchunks`)
batchviews(indices, size::Integer) =
    [view(indices, b) for b in Base.Iterators.partition(1:length(indices), max(size, 1))]

# the batch size of a connection of `n` frequencies on `nbatches` tasks: a
# connection is cheap per frequency, so the frequencies are split between
# tasks only when there are more of them than tasks
connectbatchsize(n, nbatches) = nbatches > 1 && n > nbatches ? cld(n, nbatches) : n

# the size of an array of `n` by `n` matrices with the dimensions after the
# first two of `S`, one matrix per frequency as in `S`
squaresize(n, S) = (n, n, Base.tail(Base.tail(size(S)))...)

# the checks of a connection of the ports `k` and `l` of `Sa` into `Sout`
function checkintraconnect(Sout, Sa, k::Int, l::Int)
    if ndims(Sa) != ndims(Sout)
        throw(DimensionMismatch(lazy"`Sout` and `Sa` must have the same number of dimensions."))
    end

    if ndims(Sa) < 2
        throw(DimensionMismatch(lazy"`Sout` and `Sa` must have at least two dimensions."))
    end

    if size(Sa,1) != size(Sa,2)
        throw(DimensionMismatch(lazy"Lengths of first two dimensions of `Sa` must be equal."))
    end

    if size(Sout,1) != size(Sout,2)
        throw(DimensionMismatch(lazy"Lengths of first two dimensions of `Sout` must be equal."))
    end

    if size(Sa,1) -2 != size(Sout,1)
        throw(DimensionMismatch(lazy"Length of first two dimensions must be 2 smaller for `Sout` than `Sa` because we are merging two ports."))
    end

    for i in 3:ndims(Sa)
        if size(Sa,i) != size(Sout,i)
            throw(DimensionMismatch(lazy"Non-port axis lengths of `Sa` and `Sout` must be equal."))
        end
    end

    if k > size(Sa,1)
        throw(ArgumentError(lazy"Port `k` is larger than number of ports in `Sa`."))
    end

    if l > size(Sa,1)
        throw(ArgumentError(lazy"Port `l` is larger than number of ports in `Sa`."))
    end

    if l < 1
        throw(ArgumentError(lazy"Port `l` is smaller than one."))
    end

    if k < 1
        throw(ArgumentError(lazy"Port `k` is smaller than one."))
    end

    if l == k
        throw(ArgumentError(lazy"`k` and `l` cannot be equal because a port cannot be merged with itself."))
    end

    return nothing
end

# the noise covariances `C` must have the size of the scattering parameters
# `S`, which the messages name `Cname` and `Sname`
function checkcovariance(C, S, Cname, Sname)
    if size(C) != size(S)
        throw(DimensionMismatch(lazy"The size of `$(Cname)` must be the same as the size of `$(Sname)`."))
    end
    return nothing
end

# the checks of a connection of port `k` of `Sa` to port `l` of `Sb` into
# `Sout`
function checkinterconnect(Sout, Sa, Sb, k::Int, l::Int)
    if ndims(Sa) != ndims(Sb)
        throw(DimensionMismatch(lazy"`Sa` and `Sb` must have the same number of dimensions."))
    end

    if ndims(Sa) != ndims(Sout)
        throw(DimensionMismatch(lazy"`Sout`, `Sa`, and `Sb` must have the same number of dimensions."))
    end

    if ndims(Sa) < 2
        throw(DimensionMismatch(lazy"`Sout`, `Sa`, and `Sb` must have at least two dimensions."))
    end

    if size(Sa,1) != size(Sa,2)
        throw(DimensionMismatch(lazy"Lengths of first two dimensions of `Sa` must be equal."))
    end

    if size(Sb,1) != size(Sb,2)
        throw(DimensionMismatch(lazy"Lengths of first two dimensions of `Sb` must be equal."))
    end

    if size(Sout,1) != size(Sout,2)
        throw(DimensionMismatch(lazy"Lengths of first two dimensions of `Sout` must be equal."))
    end

    if size(Sa,1) + size(Sb,1) - 2 != size(Sout,1)
        throw(DimensionMismatch(lazy"First two dimensions of `Sout` must be `m+n-2`."))
    end

    for i in 3:ndims(Sa)
        if size(Sa,i) != size(Sout,i)
            throw(DimensionMismatch(lazy"Non-port axis lengths of `Sa`, `Sb`, and `Sout` must be equal."))
        end
    end

    if k > size(Sa,1)
        throw(ArgumentError(lazy"Port `k` is larger than number of ports in `Sa`."))
    end

    if l > size(Sb,1)
        throw(ArgumentError(lazy"Port `l` is larger than number of ports in `Sb`."))
    end

    if l < 1
        throw(ArgumentError(lazy"Port `l` is smaller than one."))
    end

    if k < 1
        throw(ArgumentError(lazy"Port `k` is smaller than one."))
    end

    return nothing
end

"""
    intraconnectS(Sa::AbstractArray, k::Int, l::Int;
        nbatches::Int = Base.Threads.nthreads())

Connect ports `k` and `l` on the same `m` port microwave network represented
by the scattering parameter matrix `Sa`, resulting in an `(m-2)` port network,
as illustrated below:

Input network:
```
      m |         | l+1    
        |   ...   |         l
        |_________|__________ 
        |         |          |
        |   Sa    |  ...     |
        |  m x m  |          |
    ____|_________|_____ k+1 |
    1   |   ...   |          |
        |         | k        |
      2 |         |__________|
```
Output network:
```
    m-2 |         | l-1     
        |         |         
        |   ...   |         
        |_________|         
        |         |         
        |    S    |  ...    
        |m-2 x m-2|         
    ____|_________|_________
    1   |   ...         k   
        |                   
        |                   
      2 |                   
```
# Arguments
- `Sa::Array`: Array of scattering parameters representing the network
    with ports along first two dimensions, followed by an arbitrary number
    of other dimensions (eg. frequency).
- `k::Int`: First port to connect, with one based indexing.
- `l::Int`: Second port to connect, with one based indexing.

# References
R. C. Compton and D. B. Rutledge, "Perspectives in Microwave Circuit
Analysis," Proceedings of the 32nd Midwest Symposium on Circuits and Systems,
vol. 2, pp. 716–718, Aug. 1989. doi: 10.1109/MWSCAS.1989.101955
V. A. Monaco and P. Tiberio, "Computer-Aided Analysis of Microwave Circuits,"
in IEEE Transactions on Microwave Theory and Techniques, vol. 22, no. 3, pp.
249-263, Mar. 1974, doi: 10.1109/TMTT.1974.1128208.
"""
function intraconnectS(Sa::AbstractArray{T,N}, k::Int, l::Int;
    nbatches::Int = Base.Threads.nthreads()) where {T,N}

    # the size of the output: the first two dimensions are two smaller
    sizeS = squaresize(size(Sa,1)-2, Sa)

    # an uninitialized array like Sa, which the connection fills
    Sout = similar(Sa,sizeS)

    # remove the self loop
    intraconnectS!(Sout,Sa,k,l;nbatches = nbatches)

    return Sout
end

"""
    intraconnectS!(Sout, Sa, k::Int, l::Int; nbatches::Int = Base.Threads.nthreads())

See [`intraconnectS`](@ref) for description.

"""
function intraconnectS!(Sout, Sa, k::Int, l::Int;
    nbatches::Int = Base.Threads.nthreads())

    checkintraconnect(Sout, Sa, k, l)

    # loop over the dimensions of the array greater than 2
    indices = CartesianIndices(axes(Sout)[3:end])
    runchunks(batchviews(indices, connectbatchsize(length(indices), nbatches))) do _, batch
        intraconnectS_inner!(Sout, Sa, k, l, batch)
    end

    return Sout
end

"""
    intraconnectS_inner!(Sout, Sa, k::Int, l::Int, batch::AbstractArray)

See [`intraconnectS`](@ref) for description.

"""
function intraconnectS_inner!(Sout, Sa, k::Int, l::Int, batch::AbstractArray)

    # the number of ports in the input matrix
    m = size(Sa,1)

    # order the ports as k < l
    k, l = ifelse(k>l,(l,k),(k,l))

    range1 = 1:k-1
    range2 = k+1:l-1
    range3 = l+1:m
    ranges = (range1,range2,range3)

    @inbounds for b in batch
        gammaii_Sii = StaticArrays.SMatrix{2,2}(
            -Sa[k,k,b],
            one(Sa[l,k,b])-Sa[l,k,b],
            one(Sa[k,l,b])-Sa[k,l,b],
            -Sa[l,l,b]
        )
        gammaii_Sii_lu = lu_2x2(gammaii_Sii)

        # ii and jj are the indices which extend up to m and skip k,l
        # i and j extend up to m-2 and are consecutive 
        for jindex in eachindex(ranges)
            for jj in ranges[jindex]
                j = jj-jindex+1

                Sie = StaticArrays.SVector{2}(Sa[k,jj,b],Sa[l,jj,b])

                # solve the linear system
                ai1jj, ai2jj = ldiv_2x2(gammaii_Sii_lu,Sie)

                for iindex in eachindex(ranges)
                    for ii in ranges[iindex]
                        i = ii-iindex+1
                        Sout[i,j,b] = Sa[ii,jj,b] + Sa[ii,k,b]*ai1jj + Sa[ii,l,b]*ai2jj
                    end
                end
            end
        end
    end

    return Sout
end

"""
    intraconnectS(Sa::AbstractArray, Ca::AbstractArray, k::Int, l::Int;
        nbatches::Int = Base.Threads.nthreads())

Connect ports `k` and `l` on the same `m` port microwave network represented
by the scattering parameter matrix `Sa`, and noise covariance matrix `Ca`
resulting in an `(m-2)` port network, as illustrated below:

Input network:
```
      m |         | l+1    
        |   ...   |         l
        |_________|__________ 
        |         |          |
        |   Sa    |  ...     |
        |  m x m  |          |
    ____|_________|_____ k+1 |
    1   |   ...   |          |
        |         | k        |
      2 |         |__________|
```
Output network:
```
    m-2 |         | l-1     
        |         |         
        |   ...   |         
        |_________|         
        |         |         
        |    S    |  ...    
        |m-2 x m-2|         
    ____|_________|_________
    1   |   ...         k   
        |                   
        |                   
      2 |                   
```
# Arguments
- `Sa::Array`: Array of scattering parameters representing the network
    with ports along first two dimensions, followed by an arbitrary number
    of other dimensions (eg. frequency).
- `Ca::Array`: Array of noise covariances of the same dimensions as
    `Sa`.
- `k::Int`: First port to connect, with one based indexing.
- `l::Int`: Second port to connect, with one based indexing.

# References
S. W. Wedge, "Computer-aided design of low noise microwave circuits," PhD
thesis (1991).
R. C. Compton and D. B. Rutledge, "Perspectives in Microwave Circuit
Analysis," Proceedings of the 32nd Midwest Symposium on Circuits and Systems,
vol. 2, pp. 716–718, Aug. 1989. doi: 10.1109/MWSCAS.1989.101955
V. A. Monaco and P. Tiberio, "Computer-Aided Analysis of Microwave Circuits,"
in IEEE Transactions on Microwave Theory and Techniques, vol. 22, no. 3, pp.
249-263, Mar. 1974, doi: 10.1109/TMTT.1974.1128208.
"""
function intraconnectS(Sa::AbstractArray{T,N}, Ca::AbstractArray{T,N}, k::Int,
    l::Int; nbatches::Int = Base.Threads.nthreads()) where {T,N}

    # the size of the output: the first two dimensions are two smaller
    sizeS = squaresize(size(Sa,1)-2, Sa)

    # uninitialized arrays like Sa and Ca, which the connection fills
    Sout = similar(Sa,sizeS)
    Cout = similar(Ca,sizeS)

    # remove the self loop
    intraconnectS!(Sout,Cout,Sa,Ca,k,l;nbatches = nbatches)

    return Sout, Cout
end

"""
    intraconnectS!(Sout, Cout, Sa, Ca, k::Int, l::Int; nbatches::Int = Base.Threads.nthreads())

See [`intraconnectS`](@ref) for description.

"""
function intraconnectS!(Sout, Cout, Sa, Ca, k::Int, l::Int;
    nbatches::Int = Base.Threads.nthreads())

    checkintraconnect(Sout, Sa, k, l)
    checkcovariance(Ca, Sa, "Ca", "Sa")
    checkcovariance(Cout, Sout, "Cout", "Sout")

    # loop over the dimensions of the array greater than 2
    indices = CartesianIndices(axes(Sout)[3:end])
    runchunks(batchviews(indices, connectbatchsize(length(indices), nbatches))) do _, batch
        intraconnectS_inner!(Sout, Cout, Sa, Ca, k, l, batch)
    end

    return Sout, Cout
end

function intraconnectS_inner!(Sout, Cout, Sa, Ca, k::Int, l::Int,
    batch::AbstractArray)

    # the number of ports in the input matrix
    m = size(Sa,1)

    # order the ports as k < l
    k, l = ifelse(k>l,(l,k),(k,l))

    range1 = 1:k-1
    range2 = k+1:l-1
    range3 = l+1:m
    ranges = (range1,range2,range3)

    # the rows of the solve, of the element type of the output, which
    # holds the products of the inputs
    il_lk_ll_ik = similar(Sout,m-2)
    ik_kl_kk_il = similar(Sout,m-2)

    @inbounds for b in batch
        # the transpose of gammaii - Sii, whose solves give rows
        gammaii_Sii = StaticArrays.SMatrix{2,2}(
            -Sa[k,k,b],
            one(Sa[k,l,b])-Sa[k,l,b],
            one(Sa[l,k,b])-Sa[l,k,b],
            -Sa[l,l,b]
        )
        gammaii_Sii_lu = lu_2x2(gammaii_Sii)

        # compute the terms we will use in the inner loop: the rows of
        # Sei*inv(gammaii - Sii), with Sei the columns k and l of Sa, so
        # il_lk_ll_ik = (Sa[i,l]*(1-Sa[l,k])+Sa[l,l]*Sa[i,k])/denom
        # ik_kl_kk_il = (Sa[i,k]*(1-Sa[k,l])+Sa[k,k]*Sa[i,l])/denom
        # denom = (1-Sa[k,l])*(1-Sa[l,k]) - Sa[k,k]*Sa[l,l]
        for iindex in eachindex(ranges)
            for ii in ranges[iindex]
                i = ii-iindex+1
                Sie = StaticArrays.SVector{2}(Sa[ii,k,b],Sa[ii,l,b])
                il_lk_ll_ik[i], ik_kl_kk_il[i] = ldiv_2x2(gammaii_Sii_lu,Sie)
            end
        end

        # ii and jj are the indices which extend up to m and skip k,l
        # i and j extend up to m-2 and are consecutive 
        for jindex in eachindex(ranges)
            for jj in ranges[jindex]
                j = jj-jindex+1

                # the same terms for row jj, computed above
                jl_lk_ll_jk = il_lk_ll_ik[j]
                jk_kl_kk_jl = ik_kl_kk_il[j]

                for iindex in eachindex(ranges)
                    for ii in ranges[iindex]
                        i = ii-iindex+1

                        # compute the scattering matrix
                        # Wedge thesis Eq. 3.14
                        Sout[i,j,b] = Sa[ii,jj,b] +
                           Sa[l,jj,b]*ik_kl_kk_il[i] +
                           Sa[k,jj,b]*il_lk_ll_ik[i]

                        # compute the noise covariance matrix
                        # Wedge thesis Eq. 3.17
                        Cout[i,j,b] = Ca[ii,jj,b] +
                            Ca[l,k,b]*ik_kl_kk_il[i]*conj(jl_lk_ll_jk) +
                            Ca[k,l,b]*il_lk_ll_ik[i]*conj(jk_kl_kk_jl) +
                            Ca[l,l,b]*ik_kl_kk_il[i]*conj(jk_kl_kk_jl) +
                            Ca[k,k,b]*il_lk_ll_ik[i]*conj(jl_lk_ll_jk) +
                            Ca[l,jj,b]*ik_kl_kk_il[i] +
                            Ca[k,jj,b]*il_lk_ll_ik[i] +
                            Ca[ii,l,b]*conj(jk_kl_kk_jl) +
                            Ca[ii,k,b]*conj(jl_lk_ll_jk)
                    end
                end
            end
        end
    end
    return Sout, Cout
end

"""
    interconnectS(Sa::AbstractArray, Sb::AbstractArray, Ca::AbstractArray,
        Cb::AbstractArray,k::Int, l::Int;
        nbatches::Int = Base.Threads.nthreads())

Connect port `k` on an `m` port network, represented by the scattering
parameter matrix `Sa`, to port `l` on an `n` port network, represented by the
scattering parameter matrix `Sb`, resulting in a single `(m+n-2)` port
network, as illustrated below:

Input network:
```
      m |        | k+1                       | 2
        |        |                           |
        |   ...  |                     ...   |
        |________|                  _________|________
        |        |                  |        |       1
        |   Sa   |                  |   Sb   |
        |  m x m |                  |  n x n |
    ____|________|__________________|________|
    1   |   ...     k           l   |   ...  |
        |                           |        |
        |                           |        |
      2 |                       l+1 |        | n
```
Output network:
```
    m-1 |        | k      | m+1    
        |        |        |        
        |   ...  |   ...  |        
        |________|________|________
        |                 |     m  
        |        S        |        
        |  m+n-2 x m+n-2  |        
    ____|_________________|        
    1   |   ...  |   ...  |        
        |        |        |        
        |        |        |        
      2 |        |        |  m+n-2 
                m-1+l              
```
# Arguments
- `Sa::Array`: Array of scattering parameters representing the first network
    with ports along first two dimensions, followed by an arbitrary number
    of other dimensions (eg. frequency).
- `Sb::Array`: Array of scattering parameters representing the second network
    with ports along first two dimensions, followed by an arbitrary number
    of other dimensions (eg. frequency).
- `Ca::Array`: Array of noise covariances of the same dimensions as
    `Sa`.
- `Cb::Array`: Array of noise covariances of the same dimensions as
    `Sb`.
- `k::Int`: Port on first network, with one based indexing.
- `l::Int`: Port on second network, with one based indexing.

# References
S. W. Wedge, "Computer-aided design of low noise microwave circuits," PhD
thesis (1991).
R. C. Compton and D. B. Rutledge, "Perspectives in Microwave Circuit
Analysis," Proceedings of the 32nd Midwest Symposium on Circuits and Systems,
vol. 2, pp. 716–718, Aug. 1989. doi: 10.1109/MWSCAS.1989.101955
V. A. Monaco and P. Tiberio, "Computer-Aided Analysis of Microwave Circuits,"
in IEEE Transactions on Microwave Theory and Techniques, vol. 22, no. 3, pp.
249-263, Mar. 1974, doi: 10.1109/TMTT.1974.1128208.
"""
function interconnectS(Sa::AbstractArray{T,N}, Sb::AbstractArray{T,N},
    Ca::AbstractArray{T,N}, Cb::AbstractArray{T,N}, k::Int, l::Int;
    nbatches::Int = Base.Threads.nthreads()) where {T,N}

    # the size of the output: the first two dimensions are the sums of
    # those of Sa and Sb less two
    sizeS = squaresize(size(Sa,1)+size(Sb,1)-2, Sa)

    # uninitialized arrays like the inputs, which the connection fills
    Sout = similar(Sa,sizeS)
    Cout = similar(Ca,sizeS)

    # connect the networks
    interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,k,l;nbatches = nbatches)

    return Sout, Cout
end


"""
    interconnectS!(Sout, Cout, Sa, Sb, Ca, Cb, k, l;
        nbatches = Base.Threads.nthreads())

In place version of [`interconnectS`](@ref) with noise covariances,
writing into `Sout` and `Cout` and returning both.

"""
function interconnectS!(Sout, Cout, Sa, Sb, Ca, Cb, k::Int, l::Int;
    nbatches::Int = Base.Threads.nthreads())

    checkinterconnect(Sout, Sa, Sb, k, l)
    checkcovariance(Ca, Sa, "Ca", "Sa")
    checkcovariance(Cb, Sb, "Cb", "Sb")
    checkcovariance(Cout, Sout, "Cout", "Sout")

    # loop over the dimensions of the array greater than 2
    indices = CartesianIndices(axes(Sout)[3:end])
    runchunks(batchviews(indices, connectbatchsize(length(indices), nbatches))) do _, batch
        interconnectS_inner!(Sout, Cout, Sa, Sb, Ca, Cb, k, l, batch)
    end

    return Sout, Cout
end

"""
    interconnectS_inner!(Sout, Cout, Sa, Sb, Ca, Cb, k::Int, l::Int,
        batch::AbstractArray)

See [`interconnectS`](@ref) for description.

"""
function interconnectS_inner!(Sout, Cout, Sa, Sb, Ca, Cb, k::Int, l::Int,
    batch::AbstractArray)

    # the number of ports in the input matrix
    m = size(Sa,1)
    n = size(Sb,1)

    range1a = 1:k-1
    range1b = k+1:m
    range2a = m+1:m+l-1
    range2b = m+l+1:m+n

    # this indexes across the first part
    ranges1 = (range1a, range1b)

    # this indexes across the second part
    ranges2 = (range2a, range2b)

    # the rows of the solve, of the element type of the output: they mix
    # the entries of Sa and Sb, which may differ in element type
    a_ik = similar(Sout,m)
    a_ik_b_ll = similar(Sout,m)
    b_il = similar(Sout,n)
    b_il_a_kk = similar(Sout,n)

    # loop over the axes of the scattering parameter matrices after the first
    # two (eg. frequencies).
    @inbounds for b in batch

        gammaii_Sii = StaticArrays.SMatrix{2,2}(
            -Sa[k,k,b],
            one(Sa[k,k,b]),
            one(Sa[k,k,b]),
            -Sb[l,l,b]
        )
        gammaii_Sii_lu = lu_2x2(gammaii_Sii)

        # solve the linear system to compute Sa[i,k]*Sb[l,l]/denom and
        # Sa[i,k]/denom
        for iindex in eachindex(ranges1)
            for ii in ranges1[iindex]
                Sie = StaticArrays.SVector{2}(Sa[ii,k,b],0)
                a_ik_b_ll[ii], a_ik[ii] = ldiv_2x2(gammaii_Sii_lu,Sie)
            end
        end

        # solve the linear system to compute Sb[i,l]*Sa[k,k]/denom and
        # Sb[i,l]/denom
        for iindex in eachindex(ranges2)
            for ii in ranges2[iindex]
                Sie = StaticArrays.SVector{2}(0,Sb[ii-m,l,b])
                b_il[ii-m], b_il_a_kk[ii-m] = ldiv_2x2(gammaii_Sii_lu,Sie)
            end
        end

        # with denom = 1 - Sa[k,k,b]*Sb[l,l,b]

        # ii and jj index across the concatenated Sa and Sb arrays skipping
        # the k'th and l'th elements. Imagine the Sa nxn array in the upper
        # left quadrant and the Sb mxm in the lower right quadrant. These are
        # used to pick out the elements of Sa and Sb. i and j index into the 
        # m+n-2 output array. These indices are contiguous.

        # left side
        for jindex in eachindex(ranges1)

            for jj in ranges1[jindex]
                j = jj-jindex+1

                # upper left quadrant
                for iindex in eachindex(ranges1)
                    for ii in ranges1[iindex]
                        i = ii-iindex+1

                        # Eq. 3.15a from Wedge thesis
                        Sout[i,j,b] = Sa[ii,jj,b] + Sa[k,jj,b]*a_ik_b_ll[ii]
                        # Eq. 3.19a from Wedge thesis
                        Cout[i,j,b] = Ca[ii,jj,b] +
                            Ca[ii,k,b]*conj(a_ik_b_ll[jj]) +
                            Ca[k,jj,b]*a_ik_b_ll[ii] +
                            Cb[l,l,b]*a_ik[ii]*conj(a_ik[jj]) +
                            Ca[k,k,b]*a_ik_b_ll[ii]*conj(a_ik_b_ll[jj])
                    end
                end

                # lower left quadrant
                for iindex in eachindex(ranges2)
                    for ii in ranges2[iindex]
                        i = ii-iindex+1-1

                        # Eq. 3.15b from Wedge thesis
                        Sout[i,j,b] = Sa[k,jj,b]*b_il[ii-m]
                        # Eq. 3.19b from Wedge thesis
                        Cout[i,j,b] = Cb[ii-m,l,b]*conj(a_ik[jj]) +
                            Ca[k,jj,b]*b_il[ii-m] +
                            Cb[l,l,b]*b_il_a_kk[ii-m]*conj(a_ik[jj]) +
                            Ca[k,k,b]*b_il[ii-m]*conj(a_ik_b_ll[jj])
                    end
                end

            end

        end

        # right side
        for jindex in eachindex(ranges2)

            for jj in ranges2[jindex]
                j = jj-jindex+1-1

                # upper right quadrant
                for iindex in eachindex(ranges1)
                    for ii in ranges1[iindex]
                        i = ii-iindex+1

                        # Eq. 3.15b from Wedge thesis
                        Sout[i,j,b] = Sb[l,jj-m,b]*a_ik[ii]
                        # Eq. 3.19b from Wedge thesis
                        Cout[i,j,b] = Ca[ii,k,b]*conj(b_il[jj-m]) +
                            Cb[l,jj-m,b]*a_ik[ii] +
                            Ca[k,k,b]*a_ik_b_ll[ii]*conj(b_il[jj-m]) +
                            Cb[l,l,b]*a_ik[ii]*conj(b_il_a_kk[jj-m])
                    end
                end

                # lower right quadrant
                for iindex in eachindex(ranges2)
                    for ii in ranges2[iindex]
                        i = ii-iindex+1-1

                        # Eq. 3.15a from Wedge thesis
                        Sout[i,j,b] = Sb[ii-m,jj-m,b] + Sb[l,jj-m,b]*b_il_a_kk[ii-m]
                        # Eq. 3.19a from Wedge thesis
                        Cout[i,j,b] = Cb[ii-m,jj-m,b] +
                            Cb[ii-m,l,b]*conj(b_il_a_kk[jj-m]) +
                            Cb[l,jj-m,b]*b_il_a_kk[ii-m] +
                            Ca[k,k,b]*b_il[ii-m]*conj(b_il[jj-m]) +
                            Cb[l,l,b]*b_il_a_kk[ii-m]*conj(b_il_a_kk[jj-m])
                    end
                end

            end

        end

    end

    return Sout, Cout

end

"""
    interconnectS(Sa::AbstractArray, Sb::AbstractArray, k::Int, l::Int;
        nbatches::Int = Base.Threads.nthreads())

Connect port `k` on an `m` port network, represented by the scattering
parameter matrix `Sa`, to port `l` on an `n` port network, represented by the
scattering parameter matrix `Sb`, resulting in a single `(m+n-2)` port
network, as illustrated below:

Input network:
```
      m |        | k+1                       | 2
        |        |                           |
        |   ...  |                     ...   |
        |________|                  _________|________
        |        |                  |        |       1
        |   Sa   |                  |   Sb   |
        |  m x m |                  |  n x n |
    ____|________|__________________|________|
    1   |   ...     k           l   |   ...  |
        |                           |        |
        |                           |        |
      2 |                       l+1 |        | n
```
Output network:
```
    m-1 |        | k      | m+1    
        |        |        |        
        |   ...  |   ...  |        
        |________|________|________
        |                 |     m  
        |        S        |        
        |  m+n-2 x m+n-2  |        
    ____|_________________|        
    1   |   ...  |   ...  |        
        |        |        |        
        |        |        |        
      2 |        |        |  m+n-2 
                m-1+l              
```
# Arguments
- `Sa::Array`: Array of scattering parameters representing the first network
    with ports along first two dimensions, followed by an arbitrary number
    of other dimensions (eg. frequency).
- `Sb::Array`: Array of scattering parameters representing the second network
    with ports along first two dimensions, followed by an arbitrary number
    of other dimensions (eg. frequency).
- `k::Int`: Port on first network, with one based indexing.
- `l::Int`: Port on second network, with one based indexing.

# References
V. A. Monaco and P. Tiberio, "Computer-Aided Analysis of Microwave Circuits,"
in IEEE Transactions on Microwave Theory and Techniques, vol. 22, no. 3, pp.
249-263, Mar. 1974, doi: 10.1109/TMTT.1974.1128208.
"""
function interconnectS(Sa::AbstractArray{T,N}, Sb::AbstractArray{T,N}, k::Int,
    l::Int; nbatches::Int = Base.Threads.nthreads()) where {T,N}

    # the size of the output: the first two dimensions are the sums of
    # those of Sa and Sb less two
    sizeS = squaresize(size(Sa,1)+size(Sb,1)-2, Sa)

    # an uninitialized array like Sa, which the connection fills
    Sout = similar(Sa,sizeS)

    # connect the networks
    interconnectS!(Sout,Sa,Sb,k,l;nbatches = nbatches)

    return Sout
end

"""
    interconnectS!(Sout, Sa, Sb, k, l; nbatches = Base.Threads.nthreads())

In place version of [`interconnectS`](@ref), writing into `Sout`.

"""
function interconnectS!(Sout, Sa, Sb, k::Int, l::Int;
    nbatches::Int = Base.Threads.nthreads())

    checkinterconnect(Sout, Sa, Sb, k, l)

    # loop over the dimensions of the array greater than 2
    indices = CartesianIndices(axes(Sout)[3:end])
    runchunks(batchviews(indices, connectbatchsize(length(indices), nbatches))) do _, batch
        interconnectS_inner!(Sout, Sa, Sb, k, l, batch)
    end

    return Sout
end

"""
    interconnectS_inner!(Sout,Sa,Sb,k::Int,l::Int,batch::AbstractArray)

See [`interconnectS`](@ref) for description.

"""
function interconnectS_inner!(Sout, Sa, Sb, k::Int, l::Int, batch::AbstractArray)

    # the number of ports in the input matrix
    m = size(Sa,1)
    n = size(Sb,1)

    range1a = 1:k-1
    range1b = k+1:m
    range2a = m+1:m+l-1
    range2b = m+l+1:m+n

    # this indexes across the first part
    ranges1 = (range1a, range1b)

    # this indexes across the second part
    ranges2 = (range2a, range2b)

    # loop over the axes of the scattering parameter matrices after the first
    # two (eg. frequencies).
    @inbounds for b in batch

        gammaii_Sii = StaticArrays.SMatrix{2,2}(
            -Sa[k,k,b],
            one(Sa[k,k,b]),
            one(Sa[k,k,b]),
            -Sb[l,l,b]
        )
        gammaii_Sii_lu = lu_2x2(gammaii_Sii)

        # ii and jj are the indices which extend up to m+n and skip k,l
        # i and j extend up to m+n-2 and are consecutive 

        # left side
        for jindex in eachindex(ranges1)

            for jj in ranges1[jindex]
                j = jj-jindex+1
                Sie = StaticArrays.SVector{2}(Sa[k,jj,b],zero(Sa[k,jj,b]))

                # solve the linear system
                ai1jj, ai2jj = ldiv_2x2(gammaii_Sii_lu,Sie)

                # upper left quadrant
                for iindex in eachindex(ranges1)
                    for ii in ranges1[iindex]
                        i = ii-iindex+1
                        Sout[i,j,b] = Sa[ii,jj,b] + Sa[ii,k,b]*ai1jj
                    end
                end

                # lower left quadrant
                for iindex in eachindex(ranges2)
                    for ii in ranges2[iindex]
                        i = ii-iindex+1-1
                        Sout[i,j,b] = Sb[ii-m,l,b]*ai2jj
                    end
                end

            end

        end

        # right side
        for jindex in eachindex(ranges2)

            for jj in ranges2[jindex]
                j = jj-jindex+1-1
                Sie = StaticArrays.SVector{2}(zero(Sb[l,jj-m,b]),Sb[l,jj-m,b])

                # solve the linear system.
                ai1jj, ai2jj = ldiv_2x2(gammaii_Sii_lu,Sie)

                # upper right quadrant
                for iindex in eachindex(ranges1)
                    for ii in ranges1[iindex]
                        i = ii-iindex+1
                        Sout[i,j,b] =  Sa[ii,k,b]*ai1jj
                    end
                end

                # lower right quadrant
                for iindex in eachindex(ranges2)
                    for ii in ranges2[iindex]
                        i = ii-iindex+1-1
                        Sout[i,j,b] = Sb[ii-m,jj-m,b] + Sb[ii-m,l,b]*ai2jj
                    end
                end

            end

        end

    end

    return Sout

end

"""
    intraconnectSports(portsa::AbstractVector, k::Int, l::Int)

Return the ports `portsa` of a network, such as tuples of (networkname,
portindex), after its ports `k` and `l` have been connected. See
[`connectS`](@ref) for more information.

# Examples
```jldoctest
julia> JosephsonCircuits.intraconnectSports([(:S1,1),(:S1,2),(:S1,3),(:S1,4),(:S1,5)],3,4)
3-element Vector{Tuple{Symbol, Int64}}:
 (:S1, 1)
 (:S1, 2)
 (:S1, 5)
```
"""
function intraconnectSports(portsa::AbstractVector, k::Int, l::Int)

    if k > length(portsa)
        throw(ArgumentError(lazy"Port `k` is larger than number of ports."))
    end

    if l > length(portsa)
        throw(ArgumentError(lazy"Port `l` is larger than number of ports."))
    end

    if l < 1
        throw(ArgumentError(lazy"Port `l` is smaller than one."))
    end

    if k < 1
        throw(ArgumentError(lazy"Port `k` is smaller than one."))
    end

    if l == k
        throw(ArgumentError(lazy"`k` and `l` cannot be equal because a port cannot be merged with itself."))
    end

    # the ports of the network after the connections
    ports = similar(portsa,length(portsa)-2)

    # loop over the ports
    j = 0
    for i in eachindex(ports)
        j += 1
        # skip over the ports that are connected together
        if j == k || j == l
            j += 1
        end

        if j == k || j == l
            j += 1
        end

        ports[i] = portsa[j]
    end

    return ports
end

"""
    interconnectSports(portsa::AbstractVector, portsb::AbstractVector, k::Int,
        l::Int)

Return the ports, such as tuples of (networkname, portindex), with `portsa`
from the first network and `portsb` from the second network after ports `k`
and `l` from the first and second networks have been connected. If the
first network has `n` ports and the second network has `m` ports, then the
combined network has `(m+n-2)` ports. See [`connectS`](@ref) for more
information.

# Examples
```jldoctest
julia> JosephsonCircuits.interconnectSports([(:S1,1),(:S1,2),(:S1,3),(:S1,4),(:S1,5)],[(:S2,1),(:S2,2),(:S2,3),(:S2,4),(:S2,5)],3,4)
8-element Vector{Tuple{Symbol, Int64}}:
 (:S1, 1)
 (:S1, 2)
 (:S1, 4)
 (:S1, 5)
 (:S2, 1)
 (:S2, 2)
 (:S2, 3)
 (:S2, 5)
```
"""
function interconnectSports(portsa::AbstractVector, portsb::AbstractVector,
        k::Int, l::Int)

    if k > length(portsa)
        throw(ArgumentError(lazy"Port `k` is larger than number of ports in `portsa`."))
    end

    if l > length(portsb)
        throw(ArgumentError(lazy"Port `l` is larger than number of ports in `portsb`."))
    end

    if l < 1
        throw(ArgumentError(lazy"Port `l` is smaller than one."))
    end

    if k < 1
        throw(ArgumentError(lazy"Port `k` is smaller than one."))
    end

    # the ports of the network after the connections
    ports = similar(portsa,length(portsa)+length(portsb)-2)


    # loop over the first network ports, skipping k
    j = 0
    for i in 1:length(portsa)-1
        j += 1
        # skip over the ports that are connected together
        if j == k
            j += 1
        end
        ports[i] = portsa[j]
    end

    # loop over the second network ports, skipping l
    j = 0
    for i in length(portsa):length(portsa)+length(portsb)-2
        j += 1
        # skip over the ports that are connected together
        if j == l
            j += 1
        end
        ports[i] = portsb[j]
    end

    return ports
end


"""
    cascadeS(Sa, Sb)

Cascade the scattering parameter matrix `Sa` with the scattering matrix `Sb`
and return the combined scattering matrix. Each is a `2n` port network
whose first `n` ports are its inputs and last `n` its outputs, and the
outputs of `Sa` are joined to the inputs of `Sb`, all at one reference
impedance. Arrays of matrices, one per frequency along the dimensions
after the first two, must have the same such dimensions; the element type
of the result is that of the solves of the entries of both.

# Examples
```jldoctest
julia> Sa = [0.0 0.5;0.5 0.0];Sb = [0.0 0.1;0.1 0.0];JosephsonCircuits.cascadeS(Sa,Sb)
2×2 Matrix{Float64}:
 0.0   0.05
 0.05  0.0

julia> Sa=rand(Complex{Float64},2,2);Sb=rand(Complex{Float64},2,2);isapprox(JosephsonCircuits.cascadeS(Sa,Sb),JosephsonCircuits.AtoS(JosephsonCircuits.StoA(Sa)*JosephsonCircuits.StoA(Sb)))
true

julia> Sa=[rand(Complex{Float64},2,2) for i in 1:10];Sb=[rand(Complex{Float64},2,2) for i in 1:10];isapprox(JosephsonCircuits.cascadeS.(Sa,Sb),JosephsonCircuits.AtoS.(JosephsonCircuits.StoA.(Sa).*JosephsonCircuits.StoA.(Sb)))
true
```

# References
D. J. R. Stock and L. J. Kaplan, "A Comment on the Scattering Matrix of 
Cascaded 2n-Ports (Correspondence)," in IRE Transactions on Microwave 
Theory and Techniques, vol. 9, no. 5, pp. 454-454, September 1961, doi:
10.1109/TMTT.1961.1125369 .
"""
function cascadeS(Sa, Sb)

    if size(Sa)[3:end] != size(Sb)[3:end]
        throw(DimensionMismatch(lazy"`Sa` and `Sb` must have the same dimensions after the first two, not sizes $(size(Sa)) and $(size(Sb))."))
    end
    # both in the element type of the solves of the entries of both, which
    # copies only an input of another type
    T = promote_type(eltype(Sa), eltype(Sb))
    Tout = typeof(one(T) / one(T))
    Sa = convert(AbstractArray{Tout}, Sa)
    Sb = convert(AbstractArray{Tout}, Sb)
    S = similar(Sa)
    # loop over the dimensions of the array greater than 2
    for i in CartesianIndices(axes(S)[3:end])
        cascadeS!(view(S,:,:,i),view(Sa,:,:,i),view(Sb,:,:,i))
    end

    return S

end

"""
    cascadeS!(S, Sa, Sb)

See [`cascadeS`](@ref) for description.

"""
function cascadeS!(S::AbstractMatrix, Sa::AbstractMatrix, Sb::AbstractMatrix)
    n = size(Sa,1)
    if size(Sa) != (n, n) || isodd(n) || size(Sb) != (n, n) || size(S) != (n, n)
        throw(DimensionMismatch(lazy"`Sa`, `Sb` and `S` must be square with the same even number of ports, not of sizes $(size(Sa)), $(size(Sb)) and $(size(S))."))
    end
    range1 = 1:size(Sa,1)÷2
    range2 = size(Sa,1)÷2+1:size(Sa,1)

    # make views of the block matrices
    S11a = view(Sa,range1,range1)
    S12a = view(Sa,range1,range2)
    S21a = view(Sa,range2,range1)
    S22a = view(Sa,range2,range2)

    S11b = view(Sb,range1,range1)
    S12b = view(Sb,range1,range2)
    S21b = view(Sb,range2,range1)
    S22b = view(Sb,range2,range2)

    S11 = view(S,range1,range1)
    S12 = view(S,range1,range2)
    S21 = view(S,range2,range1)
    S22 = view(S,range2,range2)

    tmp1 = (I-S22a*S11b)\S21a
    tmp2 = (I-S11b*S22a)\S12b
    S11 .= S11a + S12a*S11b*tmp1 # typo in ref: S21 should be S21a
    S12 .= S12a*tmp2 # typo in ref: S11a should be S11b
    S21 .= S21b*tmp1
    S22 .= S22b + S21b*S22a*tmp2

    return nothing
end

"""
    PassiveNetwork(network_name, scattering_parameters; noise = false,
        atol = passivitytolerance(scattering_parameters))
    PassiveNetwork(network_name, scattering_parameters, noise_covariances)
    PassiveNetwork(network_name, scattering_parameters, port_names;
        noise = false, atol = passivitytolerance(scattering_parameters))
    PassiveNetwork(network_name, scattering_parameters, noise_covariances,
        port_names)

A network to connect: its name, its scattering parameters, their noise
covariances and the names of its ports, `(network_name, i)` for port `i`
by default. Without noise covariances, `noise = false` leaves an empty
array in their place, which [`connectS!`](@ref) and [`solveS!`](@ref)
replace with the passive covariance `(I - S*S')/2` of the scattering
parameters `S` as they are when noise is connected, and `noise = true`
computes that covariance at construction. A network with gain has no
passive covariance and is refused there (see
[`calc_noise_covariances`](@ref)). The `noise` keyword of the constructors
given noise covariances has no effect. With `noise = true`, `atol`
bounds how far below zero the smallest eigenvalue of `I - S*S'` may be
before the network is refused; it is the `atol` of
[`ScatteringParameters`](@ref), which holds a block's data passive the
same way, and defaults to the square root of the machine epsilon of the
element type (see [`passivitytolerance`](@ref)). Scattering parameters in
an array of an abstract element type are held as an array of the type
their entries promote to (see [`narrowed`](@ref)), and with `noise = true`
integer ones as floating point ones, which hold the half quantum of the
vacuum (see [`halvingtype`](@ref)).
"""
struct PassiveNetwork{T,N}
    network_name::T
    scattering_parameters::N
    noise_covariances::N
    port_names::Vector{Tuple{T, Int}}

    # 1. network_name, scattering_parameters
    function PassiveNetwork(network_name::T, scattering_parameters::AbstractArray; noise = false,
            atol::Real = passivitytolerance(scattering_parameters)) where {T}
        S = narrowed(scattering_parameters)
        noise && (S = halvable(S))
        new{T,typeof(S)}(
            network_name,
            S,
            calc_noise_covariances(S; noise = noise,
                network = lazy"network $(network_name)", atol = atol),
            calc_port_names(network_name,S),
            )
    end

    # 2. network_name, scattering_parameters, noise_covariances
    function PassiveNetwork(network_name::T, scattering_parameters::N, noise_covariances::N; noise = true) where {T,N}
        new{T,N}(
            network_name,
            scattering_parameters,
            noise_covariances,
            calc_port_names(network_name,scattering_parameters),
            )
    end

    # 3. network_name, scattering_parameters, port_names
    function PassiveNetwork(network_name::T, scattering_parameters::AbstractArray, port_names::Vector{Tuple{T, Int}}; noise = false,
            atol::Real = passivitytolerance(scattering_parameters)) where {T}
        S = narrowed(scattering_parameters)
        noise && (S = halvable(S))
        new{T,typeof(S)}(
            network_name,
            S,
            calc_noise_covariances(S; noise = noise,
                network = lazy"network $(network_name)", atol = atol),
            port_names,
            )
    end

    # 4. network_name, scattering_parameters, noise_covariances, port_names
    function PassiveNetwork(network_name::T, scattering_parameters::N, noise_covariances::N, port_names::Vector{Tuple{T, Int}}; noise = true) where {T,N}
        new{T,N}(
            network_name,
            scattering_parameters,
            noise_covariances,
            port_names,
            )
    end
end

"""
    calc_noise_covariances(scattering_parameters; noise = true,
        network = "the network",
        atol = passivitytolerance(scattering_parameters))

Return the noise covariances `(I - S*S')/2` of a passive network at every
frequency of its scattering parameters `S` (Bosma's theorem), or, with
`noise = false`, an empty array of their type, which stands for that
covariance where networks are connected: see [`PassiveNetwork`](@ref).
A network with gain has no passive covariance: an eigenvalue of
`I - S*S'` below `-atol` throws an `ArgumentError` naming `network` (see
[`checkpassivecovariance`](@ref)), and such a network is given with its
noise covariances instead.
"""
function calc_noise_covariances(scattering_parameters::AbstractArray;
        noise = true, network::AbstractString = "the network",
        atol::Real = passivitytolerance(scattering_parameters))
    if !noise
        # an empty array of the type of the scattering parameters, which
        # `similar` with other dimensions does not give for every array type
        return scattering_parameters[ntuple(i -> 1:0,
            ndims(scattering_parameters))...]
    end
    noise_covariances = similar(scattering_parameters,
        halvingtype(eltype(scattering_parameters)))
    for i in CartesianIndices(axes(scattering_parameters)[3:end])
        calcCnoise!(view(noise_covariances,:,:,i),view(scattering_parameters,:,:,i))
    end
    checkpassivecovariance(noise_covariances, network; atol = atol)
    return noise_covariances
end

"""
    narrowed(S::AbstractArray)
    narrowed(networks::AbstractVector)

The scattering parameters `S` as an array of the type their entries
promote to, where it is held as an array of an abstract element type, a
`Matrix{Real}` of numbers say; otherwise `S` itself. For `networks`, the
networks with the scattering parameters and the covariances given with
them so converted. A connection then computes in the type of the values
it holds, and a network is held passive by those values (see
[`checkpassivecovariance`](@ref)), whatever type of array they came in.

# Examples
```jldoctest
julia> JosephsonCircuits.narrowed(Real[0 1; 1 0.5])
2×2 Matrix{Float64}:
 0.0  1.0
 1.0  0.5
```
"""
function narrowed(S::AbstractArray)
    isconcretetype(eltype(S)) && return S
    T = valuetype(S)
    return isconcretetype(T) ? convert(AbstractArray{T}, S) : S
end
function narrowed(networks::AbstractVector)
    all(n -> narrowed(n[2]) === n[2], networks) && return networks
    return [(n[1], narrowed(n[2]), (x isa AbstractArray{<:Number} ?
        narrowed(x) : x for x in n[3:end])...) for n in networks]
end

# the type the values of the array `X` promote to: its element type where
# that is concrete, and otherwise the promotion of the types of its entries,
# or its element type where it has none
function valuetype(X::AbstractArray)
    isconcretetype(eltype(X)) && return eltype(X)
    T = mapreduce(typeof, promote_type, X; init = Union{})
    return T === Union{} ? eltype(X) : T
end

# the type the values of the arrays `arrays` promote to, an empty array
# having none
function commonvaluetype(arrays::AbstractVector)
    E = eltype(eltype(arrays))
    isconcretetype(E) && return E
    return mapreduce(X -> isempty(X) ? Union{} : valuetype(X), promote_type,
        arrays; init = Union{})
end

"""
    halvingtype(T::Type)

The element type in which the noise covariance `(I - S*S')/2` of scattering
parameters of element type `T` is held: `T` where it holds the half of the
vacuum, a floating point, rational or symbolic type, and the floating point
type an integer one divides into, `Float64` for `Int` or `Complex{Float64}`
for `Complex{Int}`. An abstract `T` is kept.

# Examples
```jldoctest
julia> JosephsonCircuits.halvingtype(Int8), JosephsonCircuits.halvingtype(Rational{Int}), JosephsonCircuits.halvingtype(Real)
(Float64, Rational{Int64}, Real)
```
"""
halvingtype(::Type{T}) where {T} =
    isconcretetype(T) && T <: Number ? typeof(one(T)/2) : T

# the scattering parameters `S`, or those of each network of `networks`
# and the covariances given with them, in the type of `halvingtype`, so
# that a connection with noise computes and holds its covariances there;
# the arrays are returned as they are where that is their own type
halvable(S::AbstractArray) = halvingtype(eltype(S)) === eltype(S) ? S :
    convert(AbstractArray{halvingtype(eltype(S))}, S)
function halvable(networks::AbstractVector)
    all(n -> halvable(n[2]) === n[2], networks) && return networks
    return [(n[1], halvable(n[2]), (x isa AbstractArray{<:Number} ?
        halvable(x) : x for x in n[3:end])...) for n in networks]
end

"""
    passivitytolerance(S::AbstractArray)
    passivitytolerance(T::Type)

The default tolerance `atol` to which the scattering parameters `S`, or
those of element type `T`, of a network given without noise covariances
are held passive: the square root of the machine epsilon of a floating
point type, and zero for others, exact and symbolic ones say (see
[`checkpassivecovariance`](@ref)). That of `S` is that of the type its
values promote to, which it is held in (see [`narrowed`](@ref)), so that
a `Matrix{Number}` of complex floating point numbers has the tolerance
of a `Matrix{ComplexF64}`.
"""
passivitytolerance(S::AbstractArray) = passivitytolerance(valuetype(S))
passivitytolerance(::Type{T}) where {T<:Union{AbstractFloat,Complex{<:AbstractFloat}}} =
    sqrt(eps(real(T)))
passivitytolerance(::Type) = 0.0

# the exact numbers, whose passivity is decided by their values
const ExactNumber = Union{Integer,Rational,Complex{<:Integer},Complex{<:Rational}}

# the numbers whose passivity is compared, by their double precision values
const ComparableNumber = Union{AbstractFloat,Complex{<:AbstractFloat},ExactNumber}

"""
    checkpassivecovariance(C, network; atol = passivitytolerance(C))

Throw an `ArgumentError` naming `network` where, at a frequency, `I - S*S'`,
twice the passive covariances `C = (I - S*S')/2` of its scattering
parameters `S`, is not positive semidefinite to `atol` of the scale of
each port, `max(1, sum_l |S[p,l]|^2)` (see [`passivitymet!`](@ref)): the
network then emits more power than reaches it for some input, in a
combination of its ports if not from one of them, so it has gain, and `C`
is not a covariance. This is the passivity a
[`ScatteringParameters`](@ref) block is held to. The default tolerance,
the square root of the machine epsilon of the element type (see
[`passivitytolerance`](@ref)), is well above the rounding of a lossless
network. The verdict is a Cholesky factorization in double precision,
whose pivots are resolved to the rounding of each port's terms. Exact
numbers, integer and rational ones, are compared as their double
precision values, to that rounding; covariances of other numbers,
symbolic ones say, which have no value to compare, are not. The entries
of an array of an abstract element type, a `Matrix{Real}` say, are
compared where they are such numbers.
"""
function checkpassivecovariance(C::AbstractArray, network::AbstractString;
        atol::Real = passivitytolerance(C))
    # numbers which have no value to compare, symbolic ones say, are not
    # compared; those of an array of an abstract element type are compared
    # by their values
    eltype(C) <: ComparableNumber ||
        (!isconcretetype(eltype(C)) && all(x -> x isa ComparableNumber, C)) ||
        return nothing
    n = size(C, 1)
    # a network without ports has nothing to hold passive
    n == 0 && return nothing
    # twice the Hermitian part of `C` at a frequency, in double precision
    K = Vector{Complex{Float64}}(undef, n*n)
    for i in CartesianIndices(axes(C)[3:end])
        finite = true
        for b in 1:n, a in b:n
            k = Complex{Float64}(C[a, b, i] + conj(C[b, a, i]))
            K[(b-1)*n + a] = k
            finite &= isfinite(k)
        end
        # an entry which is not finite is refused as gain is
        finite && psdcholesky!(K, 0, n, atol) && continue
        at = isempty(Tuple(i)) ? "" : lazy" at frequency index $(Tuple(i))"
        H = [Complex{Float64}(C[a, b, i] + conj(C[b, a, i])) for a in 1:n, b in 1:n]
        margin = finite ? scaledmargin(H, [max(1.0, 1 - real(H[p, p])) for p in 1:n]) : NaN
        throw(ArgumentError(lazy"The scattering parameters of $(network) have gain$(at): the smallest eigenvalue of I - S*S', each port in units of its own scale, is $(margin), below -$(atol), so its passive noise covariance (I - S*S')/2 is not a covariance. Give the network with its noise covariances, (name, S, C), which are zero for a lossless parametric amplifier given with its idler modes."))
    end
    return nothing
end

# a noise covariance left empty, which stands for the passive covariance of
# the scattering parameters of its network
isdefaultcovariance(C::AbstractArray) = ndims(C) > 0 && all(iszero, size(C))

# the noise covariances of the networks, with each empty one, that of a
# network given without noise covariances, computed from the network's
# scattering parameters as they are now, once for networks which share
# their scattering parameters, and held passive to `atol`. A network
# refused for gain is named by `names[i]` where the caller knows the names,
# and otherwise by its position; the splitters after the networks named
# carry their covariances.
function passivecovariances(scattering_parameters::AbstractVector,
        noise_covariances::AbstractVector, names = nothing; atol::Real)
    covariances = copy(noise_covariances)
    computed = IdDict{Any,Int}()
    for i in eachindex(covariances)
        isdefaultcovariance(covariances[i]) || continue
        S = scattering_parameters[i]
        j = get(computed, S, 0)
        if j == 0
            network = isnothing(names) || !checkbounds(Bool, names, i) ?
                lazy"the network at position $(i)" : lazy"network $(names[i])"
            covariances[i] = calc_noise_covariances(S; network = network,
                atol = atol)
            computed[S] = i
        else
            covariances[i] = covariances[j]
        end
    end
    return covariances
end

# the scattering parameters of the networks named `names` must be square
# matrices, with the same trailing (frequency) dimensions and element type
function checknetworks(names::AbstractVector, scattering_parameters::AbstractVector)
    sizeS = size(scattering_parameters[1])[3:end]
    typeS = eltype(scattering_parameters[1])
    for i in eachindex(names, scattering_parameters)
        S = scattering_parameters[i]
        if size(S,1) != size(S,2)
            throw(ArgumentError(lazy"The sizes of the first two dimensions ($(size(S,1)),$(size(S,2))) of the scattering matrix $(names[i]) must be the same."))
        end
        if sizeS != size(S)[3:end]
            throw(ArgumentError(lazy"The sizes of the third and higher dimensions of the scattering matrices must be the same. Size of $(names[1]) is $(size(scattering_parameters[1])) and size of $(names[i]) is $(size(S))."))
        end
        if typeS != eltype(S)
            throw(ArgumentError(lazy"The element types of the scattering matrices must be the same. Element type of $(names[1]) is $(typeS) and element type of $(names[i]) is $(eltype(S))."))
        end
    end
    return nothing
end

checknetworks(networks::AbstractVector{<:PassiveNetwork}) =
    checknetworks([network.network_name for network in networks],
        [network.scattering_parameters for network in networks])

# the networks must have different names
function checknetworknames(networks::AbstractVector{<:PassiveNetwork})
    if !allunique(network.network_name for network in networks)
        throw(ArgumentError(lazy"Duplicate network names detected [(networkname,count)]: $(find_duplicate_network_names(networks))."))
    end
    return nothing
end

# the network and the index within it of every port of `networks`, keyed
# by the name of the port; a network with other than one name per port, or
# a port named twice, is refused
function portindices(networks::AbstractVector{PassiveNetwork{T,N}}) where {T,N}
    portdict = Dict{Tuple{T,Int},Tuple{Int,Int}}()
    for i in eachindex(networks)
        nnames = length(networks[i].port_names)
        nports = size(networks[i].scattering_parameters, 1)
        if nnames != nports
            throw(ArgumentError(lazy"The number of port names $(nnames) of $(networks[i].network_name) must be its number of ports $(nports)."))
        end
        for (j,port) in enumerate(networks[i].port_names)
            if haskey(portdict,port)
                throw(ArgumentError(lazy"Duplicate port $(port) in network $(networks[i].network_name)."))
            end
            portdict[port] = (i,j)
        end
    end
    return portdict
end

# the entries of `portdict` of the two ports the connection
# `(src_name, dst_name, src_port, dst_port)` joins, refusing a port not in it
function connectionports(portdict, connection)
    src_name, dst_name, src_port, dst_port = connection
    src = (src_name,src_port)
    dst = (dst_name,dst_port)
    if !haskey(portdict,src)
        throw(ArgumentError(lazy"Source (network name, port number) ($(src_name), $(src_port)) not found for connection ($(src_name),$(dst_name),$(src_port),$(dst_port))."))
    end
    if !haskey(portdict,dst)
        throw(ArgumentError(lazy"Destination (network name, port number) ($(dst_name), $(dst_port)) not found for connection ($(src_name),$(dst_name),$(src_port),$(dst_port))."))
    end
    return portdict[src], portdict[dst]
end

function calc_port_names(network_name,scattering_parameters)
    return [(network_name,i) for i in 1:size(scattering_parameters,1)]
end

# the networks as `PassiveNetwork`s, their ports named and each noise
# covariance given with them or else left empty, to be computed from the
# scattering parameters when noise is connected
function add_covariances_and_port_names(networks::AbstractVector)

    checknetworks([network[1] for network in networks],
        [network[2] for network in networks])

    return [PassiveNetwork(network[1], network[2], givencovariance(network),
        get_ports(network)) for network in networks]
end

# the noise covariances given with a network, `(name, S, C)` or
# `(name, S, C, ports)`, which must be an array of numbers of the size of
# its scattering parameters, held as an array of their type, or else an
# empty array
function givencovariance(network)
    name, S = network[1], network[2]
    given = length(network) == 4 ||
        (length(network) == 3 && !(network[3] isa AbstractVector{<:Tuple}))
    given || return calc_noise_covariances(S; noise = false)
    C = network[3]
    if !(C isa AbstractArray{<:Number})
        throw(ArgumentError(lazy"The noise covariances of $(name) must be an array of numbers, not a $(typeof(C))."))
    end
    if size(C) != size(S)
        throw(DimensionMismatch(lazy"The size $(size(C)) of the noise covariances of $(name) must be the size $(size(S)) of its scattering parameters."))
    end
    C isa typeof(S) && return C
    if eltype(C) <: Complex && !(eltype(S) <: Complex)
        throw(ArgumentError(lazy"The noise covariances of $(name) are complex and its scattering parameters real; give the scattering parameters as complex numbers."))
    end
    # a covariance of another array type, a real `Matrix` for complex
    # scattering parameters say, as a copy of their type
    return copyto!(similar(S), C)
end

"""
    get_ports(network::Tuple{T, N}) where {T,N}
    get_ports(network::Tuple{T, N, AbstractArray{<:Number}}) where {T,N}

Return the ports for a network `network` given without port names,
`(name, S)` or `(name, S, C)`. The ports are generated based on the network
name, numbered in order.

# Examples
```jldoctest
julia> JosephsonCircuits.get_ports((:S1,[0.0 1.0;1.0 0.0]))
2-element Vector{Tuple{Symbol, Int64}}:
 (:S1, 1)
 (:S1, 2)
```
"""
get_ports(network::Union{Tuple{T, N}, Tuple{T, N, AbstractArray{<:Number}}}) where {T,N} =
    calc_port_names(network[1], network[2])

"""
    get_ports(network::Tuple{T, N, Vector{Tuple{T, Int}}}) where {T,N}

Return the ports for a network `network`. The ports are already present in the
network.

# Examples
```jldoctest
julia> JosephsonCircuits.get_ports((:S1,[0.0 1.0;1.0 0.0],[(:S1,1),(:S2,3)]))
2-element Vector{Tuple{Symbol, Int64}}:
 (:S1, 1)
 (:S2, 3)
```
"""
function get_ports(network::Tuple{T, N, Vector{Tuple{T, Int}}}) where {T,N}
    return network[3]
end

function get_ports(network::Tuple{T, N, AbstractArray{<:Number}, Vector{Tuple{T, Int}}}) where {T,N}
    return network[4]
end

"""
    find_duplicate_network_names(
        networks::AbstractVector{PassiveNetwork{T,N}}) where {T,N}

Return a vector of tuples of (networkname, counts) where counts is the number
of times a given network name appears.

"""
function find_duplicate_network_names(
    networks::AbstractVector{PassiveNetwork{T,N}}) where {T,N}
    # find the duplicates to return a useful error message
    networkdatacounts = Dict{T,Int}()
    # count the number of times each network occurs
    for network in networks
        if haskey(networkdatacounts,network.network_name)
            networkdatacounts[network.network_name] += 1
        else
            networkdatacounts[network.network_name] = 1
        end
    end
    # report any networks that occur more than once
    networkdataduplicates = Tuple{T,Int}[]
    for (key,val) in networkdatacounts
        if val > 1
            push!(networkdataduplicates,(key,val))
        end
    end
    return networkdataduplicates
end

"""
    find_duplicate_connections(
        connections::AbstractVector{Tuple{T,T,Int,Int}}) where {T}

Return a vector of tuples of (connection, counts) where counts is the number
of times a given connection appears.
"""
function find_duplicate_connections(
    connections::AbstractVector{Tuple{T,T,Int,Int}}) where {T}
    # find the duplicates to return a useful error message
    connectionscounts = Dict{Tuple{T,Int},Int}()
    # count the number of times each network occurs
    for connection in connections
        key1 = (connection[1],connection[3])
        if haskey(connectionscounts,key1)
            connectionscounts[key1] += 1
        else
            connectionscounts[key1] = 1
        end
        key2 = (connection[2],connection[4])
        if haskey(connectionscounts,key2)
            connectionscounts[key2] += 1
        else
            connectionscounts[key2] = 1
        end
    end
    # report any networks that occur more than once
    connectionsduplicates = Tuple{Tuple{T,Int},Int}[]
    for (key,val) in connectionscounts
        if val > 1
            push!(connectionsduplicates,(key,val))
        end
    end
    return connectionsduplicates
end

"""
    add_modes(connections::AbstractVector{Tuple{T,T,Int,Int}},
        Nmodes::Integer) where {T}

Assume the scattering parameter matrices are multi-mode and `connections`
specifies the connections between physical ports. Return the connections
vector with the existing connections re-numbered and with added connections
between every mode associated with each physical port.

# Examples
```jldoctest
julia> connections = [("S1","S2",3,4),("S1","S2",2,1)];JosephsonCircuits.add_modes(connections,2)
4-element Vector{Tuple{String, String, Int64, Int64}}:
 ("S1", "S2", 5, 7)
 ("S1", "S2", 6, 8)
 ("S1", "S2", 3, 1)
 ("S1", "S2", 4, 2)
```
"""
function add_modes(connections::AbstractVector{Tuple{T,T,Int,Int}},
    Nmodes::Integer) where {T}

    # initialize an empty vector for the connections that is Nmodes times
    # longer than the input
    connections_modes = Vector{Tuple{T,T,Int,Int}}(undef,Nmodes*length(connections))
    
    # loop over the connections and for each connection between two ports, add
    # a connection between each of the same two ports for each mode. adjust
    # the indices of the ports to follow the all modes for the first port,
    # then all the modes for the next port convention.
    for k in eachindex(connections)
        (name1,name2,port1,port2) = connections[k]
        for i in 1:Nmodes
            connections_modes[(k-1)*Nmodes+i] = (name1,name2,(port1-1)*Nmodes+i,(port2-1)*Nmodes+i)
        end
    end
    return connections_modes
end

"""
    add_modes(connections::AbstractVector{Vector{Tuple{T,Int}}},
        Nmodes::Integer) where {T}

Assume the scattering parameter matrices are multi-mode and `connections`
specifies the connections between physical ports. Return the connections
vector with the existing connections re-numbered and with added connections
between every mode associated with each physical port.

# Examples
```jldoctest
julia> connections = [[("S1",3),("S2",4)],[("S1",2),("S2",1)]];JosephsonCircuits.add_modes(connections,2)
4-element Vector{Vector{Tuple{String, Int64}}}:
 [("S1", 5), ("S2", 7)]
 [("S1", 6), ("S2", 8)]
 [("S1", 3), ("S2", 1)]
 [("S1", 4), ("S2", 2)]
```
"""
function add_modes(connections::AbstractVector{Vector{Tuple{T,Int}}},
    Nmodes::Integer) where {T}

    # initialize an empty vector for the connections that is Nmodes times
    # longer than the input
    connections_modes = Vector{Vector{Tuple{T,Int}}}(undef,Nmodes*length(connections))
    
    # loop over the connections and for each connection between two ports, add
    # a connection between each of the same two ports for each mode. adjust
    # the indices of the ports to follow the all modes for the first port,
    # then all the modes for the next port convention.
    for k in eachindex(connections)
        for i in 1:Nmodes
            connections_modes[(k-1)*Nmodes+i] = [(name,(port-1)*Nmodes+i) for (name,port) in connections[k]]
        end
    end
    return connections_modes
end

"""
    add_splitters(networks::AbstractVector{PassiveNetwork{T,N}},
        connections::AbstractVector{Vector{Tuple{T,Int}}};
        small_splitters = true) where {T,N}

Return the `networks` and `connections` with splitters (ideal lossless
symmetrical reciprocal networks) and connections to the splitters added when
more than two ports intersect. `connections` is also converted from a vector
of vectors of tuples where the tuple contains the network and the port such as
[[(:S1,1),(:S2,1)]] to a vector of tuples where the tuple contains the two
networks and ports being connected [(:S1,:S2,1,1)]. With
`small_splitters = true` an N port splitter is built by combining N-2 three
port splitters; with `false` it is a single N port splitter. Each splitter
is a network with a new name: a UUID for network names which are strings
or symbols, and the integer after the largest name for integer names.

# References
S. F. Cao, Y. C. Jiao, and Z. Zhang. "Applications of Generalized Cascade
Scattering Matrix on the Microwave Circuits and Antenna Arrays". International
Journal of Antennas and Propagation Vol. 2015, 759439,
doi:10.1155/2015/759439.
"""
function add_splitters(networks::AbstractVector{PassiveNetwork{T,N}},
    connections::AbstractVector{Vector{Tuple{T,Int}}};
    small_splitters = true) where {T,N}

    checknetworks(networks)

    # copy the networks vector. don't deepcopy so we don't duplicate all of
    # the arrays contained in the vector.
    netflat = copy(networks)

    # define a new vector to store the connections with splitters added.
    conflat = Tuple{T,T,Int,Int}[]

    # Store the scattering parameter matrices of the splitters, so we can
    # reuse the matrices if the same splitter is used twice. The key is the
    # number of ports of the splitter and the value is the matrix itself.
    splitters = Dict{Int,N}()
    splitter_covariances = Dict{Int,N}()

    # the names taken, by the networks and by their ports, whose names need
    # not be those of their networks, so that each splitter gets a new one
    names = Set{T}(network.network_name for network in networks)
    for network in networks, port in network.port_names
        push!(names, first(port))
    end

    # loop over the connections, converting to the flattened format and adding
    # splitters where more than two ports are connected.
    for k in eachindex(connections)
        c = connections[k]
        # if less than two tuples, not a valid connection
        if length(c) < 2
            throw(ArgumentError(lazy"Invalid connection $(c) with only network and port."))
        # if two tuples, this is a single connection
        elseif length(c) == 2
            push!(conflat,(c[1][1],c[2][1],c[1][2],c[2][2]))
        # if more than two tuples, add a splitter
        # and make all of the connections
        else
            # if small_splitters is true, then generate the N port splitter
            # by combining (N-2) 3 port splitters. if small_splitters is
            # false, then make the N port splitter and connect the components
            # to it.
            if small_splitters
                Nsplitters = length(c)-2

                # make all of the splitters
                for i in 1:Nsplitters

                    # a 3 port splitter with a new name
                    pushsplitter!(netflat, splitters, splitter_covariances,
                        splittername!(names), 3)

                end

                # always make the first two connections between the splitter and
                # the components
                # first port of first splitter to first component
                push!(conflat,(netflat[end-Nsplitters+1].network_name,c[1][1],1,c[1][2]))

                # second port of first splitter to second component
                push!(conflat,(netflat[end-Nsplitters+1].network_name,c[2][1],2,c[2][2]))

                # if only one splitter make a connection between the third port
                # of the splitter to the third component
                if Nsplitters == 1
                    push!(conflat,(netflat[end-Nsplitters+1].network_name,c[3][1],3,c[3][2]))
                # if more than one splitter, then connect the third port of the
                # splitter to the first port of the next splitter
                else
                    push!(conflat,(netflat[end-Nsplitters+1].network_name,netflat[end-Nsplitters+2].network_name,3,1))
                end

                # loop through the rest of the splitters
                # add groups of two connections
                for i in 2:Nsplitters
                    # first is always between the second port of the splitter
                    # and a component
                    push!(conflat,(netflat[end-Nsplitters+i].network_name,c[i+1][1],2,c[i+1][2]))

                    if i == Nsplitters
                        push!(conflat,(netflat[end-Nsplitters+i].network_name,c[i+2][1],3,c[i+2][2]))
                    else
                        push!(conflat,(netflat[end-Nsplitters+i].network_name,netflat[end-Nsplitters+i+1].network_name,3,1))
                    end
                end

            else
                # a splitter of as many ports as the connection, with a
                # new name
                id = splittername!(names)
                pushsplitter!(netflat, splitters, splitter_covariances, id,
                    length(c))

                # add the connections to the splitter
                for j in eachindex(c)
                    push!(conflat,(id,c[j][1],j,c[j][2]))
                end
            end
        end
    end

    return netflat, conflat
end

# add to `netflat` a splitter of `nports` ports named `id`, of the array
# type and frequencies of the networks, whose scattering matrix and zero
# covariance are made on the first use of that number of ports and shared
# by every splitter of it after
function pushsplitter!(netflat::AbstractVector{PassiveNetwork{T,N}},
        splitters, splitter_covariances, id, nports) where {T,N}
    if !haskey(splitters, nports)
        sizeS = squaresize(nports, netflat[1].scattering_parameters)
        splitters[nports] = S_splitter!(similar(N, sizeS))
        splitter_covariances[nports] = zeros(eltype(N), sizeS)
    end
    push!(netflat, PassiveNetwork(id, splitters[nports],
        splitter_covariances[nports], calc_port_names(id, splitters[nports])))
    return netflat
end

# a network name for a splitter which no other network has, recorded in
# `names`: a new UUID for names which are strings or symbols, and the integer
# after the largest name for integer names
function splittername!(names::Set{T}) where {T}
    if T <: Integer
        id = isempty(names) ? one(T) : maximum(names) + one(T)
    else
        id = T(string(UUIDs.uuid1()))
    end
    push!(names, id)
    return id
end

"""
    add_splitters(networks, connections::AbstractVector{Tuple{T,T,Int,Int}};
        small_splitters = true) where T

Connections already in the pairwise `(network1, network2, port1, port2)`
form are returned unchanged along with `networks`; splitters must already
have been added.
"""
function add_splitters(networks::AbstractVector{PassiveNetwork{T,N}},
    connections::AbstractVector{Tuple{T,T,Int,Int}};
    small_splitters = true) where {T,N}
    return networks,connections
end

"""
    ConnectionPlan{T}

The merges by which [`connectS!`](@ref) connects networks, which
[`connectS_initialize`](@ref) works out from the numbers of ports of the
networks and the connections alone. `steps` holds a merge `(a, b, k, l)`
for each connection, in order: port `k` of the network at slot `a` is
joined to port `l` of the network at slot `b`, the merged network taking
slot `a`, or to its own port `l` when `a == b`. The networks left at the
end are those at the slots `remaining`, with the ports `ports`, tuples of
network name and port number. `nports` holds the number of ports of the
network at each slot before the merges, which the networks the plan is
applied to must have.
"""
struct ConnectionPlan{T}
    nports::Vector{Int}
    steps::Vector{NTuple{4,Int}}
    remaining::Vector{Int}
    ports::Vector{Vector{Tuple{T,Int}}}
end

# The merges of a `ConnectionPlan` for networks of `nports` ports joined at
# the pairs of ports `connections`, each a network and the index of the port
# in it: the steps, the slots of the networks left, and their ports, numbered
# by their places among the ports of all the networks in order. A
# connection within one network only makes it smaller and is made at once;
# otherwise the next merge is that of the two networks which leaves the
# fewest open ports, counting every connection between them, all of which
# it makes, the first networks given on a tie. A merge costs more the more
# ports it joins, and this order keeps the networks made small, whatever
# the order in which the connections are listed. The merged network takes
# the lower of the two slots.
function connectionsteps(nports::AbstractVector{Int},
        connections::AbstractVector{NTuple{2,Tuple{Int,Int}}})
    # the ports of the network at each slot by their numbers, and the slot
    # of each port
    ports = Vector{Vector{Int}}(undef, length(nports))
    slot = Int[]
    for s in eachindex(nports)
        ports[s] = collect(length(slot) .+ (1:nports[s]))
        append!(slot, fill(s, nports[s]))
    end
    # the connections of the network at each slot by the slot of the other
    # network, as pairs of port numbers, each list shared by both networks
    links = [Dict{Int,Vector{Tuple{Int,Int}}}() for _ in nports]
    for ((i, k), (j, l)) in connections
        v = links[j][i] = get!(Vector{Tuple{Int,Int}}, links[i], j)
        push!(v, (ports[i][k], ports[j][l]))
    end
    steps = NTuple{4,Int}[]
    function join!(a, b, (p, q))
        slot[p] == a || ((p, q) = (q, p))
        k, l = findfirst(==(p), ports[a])::Int, findfirst(==(q), ports[b])::Int
        push!(steps, (a, b, k, l))
        ports[a] = a == b ? intraconnectSports(ports[a], k, l) :
            interconnectSports(ports[a], ports[b], k, l)
    end
    closeself!(a) = foreach(c -> join!(a, a, c), pop!(links[a], a, ()))
    key(a, b) = (length(ports[a]) + length(ports[b]) - 2length(links[a][b]), a, b)
    foreach(closeself!, eachindex(nports))
    queue = NTuple{3,Int}[]
    for a in eachindex(nports), b in keys(links[a])
        a < b && heappush!(queue, key(a, b))
    end
    remaining = trues(length(nports))
    while !isempty(queue)
        top = heappop!(queue)
        a, b = top[2], top[3]
        # a key made before either network last changed is passed over
        haskey(links[a], b) && key(a, b) == top || continue
        n = length(ports[a])
        between = pop!(links[a], b)
        delete!(links[b], a)
        join!(a, b, first(between))
        slot[ports[b]] .= a
        empty!(ports[b])
        remaining[b] = false
        foreach(c -> join!(a, a, c), between[2:end])
        # the networks joined to `b` are joined to `a` now
        for (x, v) in links[b]
            delete!(links[x], b)
            haskey(links[a], x) ? append!(links[a][x], v) : (links[a][x] = links[x][a] = v)
        end
        # the merges whose keys changed: every merge of `a` if its number of
        # ports did, else those with the networks `b` was joined to
        foreach(x -> heappush!(queue, key(minmax(a, x)...)),
            length(ports[a]) == n ? keys(links[b]) : keys(links[a]))
        empty!(links[b])
    end
    return steps, findall(remaining), ports[remaining]
end

# a binary heap of the keys of the merges, the smallest first
function heappush!(h::Vector, x)
    push!(h, x)
    i = length(h)
    while i > 1 && h[i] < h[i ÷ 2]
        h[i], h[i ÷ 2] = h[i ÷ 2], h[i]
        i ÷= 2
    end
    return h
end
function heappop!(h::Vector)
    x = h[1]
    h[1] = h[end]
    pop!(h)
    i = 1
    while 2i <= length(h)
        j = 2i < length(h) && h[2i + 1] < h[2i] ? 2i + 1 : 2i
        h[j] < h[i] || break
        h[i], h[j] = h[j], h[i]
        i = j
    end
    return x
end

# the networks as `PassiveNetwork`s with their ports named, and splitters
# added where more than two ports meet, and the connections between pairs
# of their ports, of every mode
function flattennetworks(networks::AbstractVector, connections::AbstractVector;
        small_splitters::Bool, Nmodes::Integer)
    networks_ports = add_covariances_and_port_names(networks)
    connections_modes = add_modes(connections, Nmodes)
    return add_splitters(networks_ports, connections_modes;
        small_splitters = small_splitters)
end

"""
    connectS_initialize(networks::AbstractVector, connections::AbstractVector;
        small_splitters::Bool = true, noise = nothing, Nmodes::Integer = 1)

Return what [`connectS!`](@ref) takes: the [`ConnectionPlan`](@ref) of the
merges which connect the networks, made from their numbers of ports and
the connections alone, and the vectors of the networks' scattering
parameters and noise covariances, with splitters added where more than two
ports meet. A network given without noise covariances has an empty array
in their place, which `connectS!` replaces with the passive covariance
`(I - S S')/2` of its scattering parameters when it is called with
`noise = true`; the `noise` keyword of this function is deprecated and has
no effect. With `Nmodes > 1` each physical port of `connections` is
expanded into its `Nmodes` mode ports (see [`add_modes`](@ref)).

# Examples
```jldoctest
networks = [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5])];
connections = [[("S1",1),("S2",2)]];
JosephsonCircuits.connectS_initialize(networks,connections)

# output
(JosephsonCircuits.ConnectionPlan{String}([2, 2], [(1, 2, 1, 2)], [1], [[("S1", 2), ("S2", 1)]]), [[0.0 1.0; 1.0 0.0], [0.5 0.5; 0.5 0.5]], [Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0)])
```
"""
function connectS_initialize(networks::AbstractVector, connections::AbstractVector;
    small_splitters::Bool = true, noise::Union{Bool,Nothing} = nothing,
    Nmodes::Integer = 1)

    # the `noise` keyword of v0.5.4, which warns; in circuit/legacy.jl
    deprecatedconnectnoise(noise)

    networks_flat, connections_flat = flattennetworks(networks, connections;
        small_splitters = small_splitters, Nmodes = Nmodes)

    return connectS_initialize(networks_flat, connections_flat)
end

"""
    connectS_initialize(networks::AbstractVector{PassiveNetwork{T,N}},
        connections::AbstractVector{Tuple{T,T,Int,Int}}) where {T,N}

The method of [`connectS_initialize`](@ref) for networks with their ports
named and splitters added, and connections between pairs of ports: return
the [`ConnectionPlan`](@ref) of the connections and the vectors of the
networks' scattering parameters and noise covariances, which
[`connectS!`](@ref) takes.

# Examples
```jldoctest
networks = [JosephsonCircuits.PassiveNetwork("S1", [0.0 1.0; 1.0 0.0]), JosephsonCircuits.PassiveNetwork("S2", [0.5 0.5; 0.5 0.5])];
connections = [("S1","S2",1,2)];
JosephsonCircuits.connectS_initialize(networks,connections)

# output
(JosephsonCircuits.ConnectionPlan{String}([2, 2], [(1, 2, 1, 2)], [1], [[("S1", 2), ("S2", 1)]]), [[0.0 1.0; 1.0 0.0], [0.5 0.5; 0.5 0.5]], [Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, 0, 0)])
```
"""
function connectS_initialize(networks::AbstractVector{PassiveNetwork{T,N}},
    connections::AbstractVector{Tuple{T,T,Int,Int}}) where {T,N}

    checknetworks(networks)
    checknetworknames(networks)

    # check if the port indices are unique
    duplicateconnections = find_duplicate_connections(connections)
    if !isempty(duplicateconnections)
        throw(ArgumentError(lazy"Duplicate connections detected [(networkname,port),counts]: $(duplicateconnections)."))
    end

    # the network and the index in it of the two ports of each connection
    portdict = portindices(networks)
    pairs = NTuple{2,Tuple{Int,Int}}[connectionports(portdict, connection)
        for connection in connections]
    nports = [size(network.scattering_parameters, 1) for network in networks]
    steps, remaining, ports = connectionsteps(nports, pairs)
    # the names of the ports, by their places among the ports of all the
    # networks in order
    names = Tuple{T,Int}[port for network in networks for port in network.port_names]
    plan = ConnectionPlan(nports, steps, remaining, [names[p] for p in ports])
    return (plan, [network.scattering_parameters for network in networks],
        [network.noise_covariances for network in networks])
end

"""
    connectS!(plan::ConnectionPlan, scattering_parameters::AbstractVector,
        noise_covariances::AbstractVector; noise::Bool = false,
        nbatches::Int = Base.Threads.nthreads(),
        atol = passivitytolerance(first(scattering_parameters)))

Apply the merges of the [`ConnectionPlan`](@ref) `plan` to the networks of
scattering parameters `scattering_parameters` and noise covariances
`noise_covariances`, as [`connectS_initialize`](@ref) returns them, and
return the scattering parameters, noise covariances and ports of the
networks which remain: one network for each set of networks the
connections join. The networks must have the numbers of ports the plan was
made for. The noise covariances are propagated only when `noise = true`,
and those of the networks given without covariances are then computed from
their scattering parameters at each call, so the scattering parameter
arrays of the networks can be updated in place, or replaced, between
calls; a network with gain has no such covariance and is refused, named by
its position. At each call the arrays are taken as arrays of the type
their values promote to, as [`connectS`](@ref) takes them (see
[`narrowed`](@ref)), and with `noise = true` in the floating point type
which holds the half quantum of the vacuum where they hold integers (see
[`halvingtype`](@ref)).
`atol` bounds how far below zero the smallest eigenvalue of `I - S*S'`
of such a network may be before it is refused; it is the `atol`
of [`ScatteringParameters`](@ref), which holds a block's data passive the
same way, and defaults to the square root of the machine epsilon of the
element type (see [`checkpassivecovariance`](@ref)).

# Examples
```jldoctest
networks = [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5])];
connections = [[("S1",1),("S2",2)]];
init = JosephsonCircuits.connectS_initialize(networks, connections);
JosephsonCircuits.connectS!(init...)

# output
(S = [[0.5 0.5; 0.5 0.5]], ports = [[("S1", 2), ("S2", 1)]])
```
"""
function connectS!(plan::ConnectionPlan, scattering_parameters::AbstractVector,
    noise_covariances::AbstractVector; noise::Bool = false,
    nbatches::Int = Base.Threads.nthreads(),
    atol::Real = passivitytolerance(first(scattering_parameters)))

    nports = [size(S, 1) for S in scattering_parameters]
    if nports != plan.nports
        throw(DimensionMismatch(lazy"The connection plan is for networks of $(plan.nports) ports, not $(nports)."))
    end
    S, C = connectionarrays(scattering_parameters, noise_covariances, noise)
    # the passive covariances of networks given without noise covariances
    # are computed now, from their scattering parameters as they are
    if noise
        C = passivecovariances(S, C; atol = atol)
    end
    return mergenetworks!(plan, S, C, noise, nbatches)
end

# the networks' arrays as the `Array`s the connections make, all of the
# type their values promote to, with `noise` together with the covariances
# given and in the type which holds the half quantum of the vacuum (see
# `halvingtype`): an `Array` of that type as it is, never modified, and
# another array, a `KeyedArray` or a `Matrix{Real}` say, as an `Array` of
# its values, taken at each call so that the networks can be updated in
# place, or replaced, between calls
function connectionarrays(scattering_parameters::AbstractVector,
        noise_covariances::AbstractVector, noise::Bool)
    V = commonvaluetype(scattering_parameters)
    T = noise ? halvingtype(promote_type(V, commonvaluetype(noise_covariances))) : V
    if !isconcretetype(T)
        return [convert(Array, X) for X in scattering_parameters],
            [convert(Array, X) for X in noise_covariances]
    end
    S = [convert(Array{T}, X) for X in scattering_parameters]
    # without noise the covariances are not read, and are left as they are
    C = noise ? [convert(Array{T}, X) for X in noise_covariances] :
        [convert(Array, X) for X in noise_covariances]
    return S, C
end

# the merges of the plan `plan` applied to the networks of the arrays `S`
# and `C`, which `connectS!` returns
function mergenetworks!(plan::ConnectionPlan, S::AbstractVector,
        C::AbstractVector, noise::Bool, nbatches::Int)
    # the arrays the merges of two networks make, which once merged in turn
    # are spare, kept by their numbers of ports for a later merge of two
    # networks to write over. A network joined to itself is merged into a
    # new array and its old one is not kept: a network which shrinks by
    # joins to itself would leave a spare of every size it passes through.
    made = falses(length(S))
    Sspare = Dict{Int,eltype(S)}()
    Cspare = Dict{Int,eltype(C)}()
    for (a, b, k, l) in plan.steps
        if a == b && noise
            S[a], C[a] = intraconnectS(S[a], C[a], k, l; nbatches = nbatches)
        elseif a == b
            S[a] = intraconnectS(S[a], k, l; nbatches = nbatches)
        else
            n = size(S[a], 1) + size(S[b], 1) - 2
            Sout = spare!(Sspare, n, S[a])
            if noise
                Cout = spare!(Cspare, n, C[a])
                interconnectS!(Sout, Cout, S[a], S[b], C[a], C[b], k, l;
                    nbatches = nbatches)
                keepspare!(Cspare, C, made, a, b)
                C[a] = Cout
            else
                interconnectS!(Sout, S[a], S[b], k, l; nbatches = nbatches)
            end
            keepspare!(Sspare, S, made, a, b)
            S[a] = Sout
            made[a] = true
        end
    end
    ports = map(copy, plan.ports)
    if noise
        return (S = S[plan.remaining], C = C[plan.remaining], ports = ports)
    else
        return (S = S[plan.remaining], ports = ports)
    end
end

# an array for a network of `n` ports with the trailing dimensions of `X`:
# a spare one of that size, or else a new one
spare!(spares, n, X) = haskey(spares, n) ? pop!(spares, n) :
    similar(X, squaresize(n, X))

# keep as spares the arrays of the networks at the slots `a` and `b` which
# the merges made
function keepspare!(spares, arrays, made, a, b)
    made[a] && (spares[size(arrays[a], 1)] = arrays[a])
    made[b] && (spares[size(arrays[b], 1)] = arrays[b])
    return spares
end

"""
    connectS(networks, connections; small_splitters::Bool = true,
        noise::Bool = false, Nmodes::Integer = 1,
        nbatches::Int = Base.Threads.nthreads(),
        atol = passivitytolerance(networks[1][2]))

Return the networks and ports resulting from connecting the networks in
`networks` according to the connections in `connections`. `networks` is a
vector of tuples of the network name and scattering parameter matrix such as
[("network1name",rand(Complex{Float64},2,2)),
("network2name",rand(Complex{Float64},2,2))], optionally with the
names of the ports as a third element, or with a noise covariance matrix as
the third element and the port names as a fourth. `connections` is a
vector of vectors of tuples of networks names and ports such as
[[("network1name",1),("network2name",2)]] where network1 and network2 are
the two networks being connected and 1 and 2 are integers describing the
ports to connect, or a vector of pairwise connections
`(network1, network2, port1, port2)` such as [("network1name",
"network2name",1,2)]. The scattering parameters of all the networks are
arrays of one type, such as `Array`s, and the connections work on
`Array`s of their values; as for [`solveS`](@ref), wrapped arrays such as
`KeyedArray`s are taken when no connection joins more than two ports. An
array of an abstract element type, a `Matrix{Real}` say, is taken as one
of the type its entries promote to (see [`narrowed`](@ref)), and with
`noise = true` one of integers as one of the floating point type which
holds the half quantum of the vacuum (see [`halvingtype`](@ref)). A
noise covariance of another array type than the scattering parameters of
its network, a real `Matrix` for complex ones say, is taken as one of
theirs. A given covariance is connected as it is: it is not held to the
commutation relations of its scattering parameters, so the covariance of
an amplifier is the user's to form, in the convention of their choosing
(the half quantum of [`hblinsolve`](@ref) for its `Cnoise`, with the
idler modes it has). [`hblinsolve`](@ref) and [`hbsolve`](@ref) hold a
block's stated noise to the commutation relations.

The ports joined by a connection must share one real reference impedance.
This function supports connections between more than two ports by
automatically adding splitters, ideal lossless junctions for that
impedance (see [`S_splitter!`](@ref)). With `noise = true` the noise covariance
matrices are connected as well, the passive covariance `(I - S S')/2` being
used for a network given without one and a network with gain refused there,
by name; `atol` bounds how far below zero the smallest eigenvalue of
`I - S S'` of such a network may be before it is refused, the `atol`
of [`ScatteringParameters`](@ref), which holds a block's data passive the
same way, by default the square root of the machine epsilon of the element
type (see [`checkpassivecovariance`](@ref)). With `Nmodes > 1` the scattering
matrices are multi-mode and `connections` names physical ports, each
expanded to its `Nmodes` modes (see [`add_modes`](@ref)). The frequencies
are split into `nbatches` batches run on threads when there are more of
them than batches; one or fewer batches run on the calling task.

# Returns
A named tuple with one entry per set of networks the connections join,
and one per network they leave unconnected:
- `S`: the vector of the scattering parameter arrays of the connected
    networks.
- `C`: with `noise = true`, the vector of their noise covariance arrays.
- `ports`: the vector of the vectors of their ports, each a tuple of
    network name and port number.
A network which no connection touches is returned as the `Array` it was
given, not a copy, and so is its covariance; a network of another array
type is returned as an `Array` of its values.

# Examples
```jldoctest
networks = [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5])];
connections = [[("S1",1),("S2",2)]];
JosephsonCircuits.connectS(networks,connections)

# output
(S = [[0.5 0.5; 0.5 0.5]], ports = [[("S1", 2), ("S2", 1)]])
```
```jldoctest
networks = [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5],[("S3",5),("S3",6)])];
connections = [("S1","S3",1,6)];
JosephsonCircuits.connectS(networks,connections)

# output
(S = [[0.5 0.5; 0.5 0.5]], ports = [[("S1", 2), ("S3", 5)]])
```
"""
function connectS(networks, connections; noise::Bool = false,
    small_splitters::Bool = true, Nmodes::Integer = 1,
    nbatches::Int = Base.Threads.nthreads(),
    atol::Real = passivitytolerance(networks[1][2]))
    # an integer network's noise is computed in a type holding its halves
    networks = noise ? halvable(narrowed(networks)) : narrowed(networks)
    plan, S, C = connectS_initialize(networks,connections;
        small_splitters = small_splitters, Nmodes = Nmodes)
    # the passive covariances are computed here, where the names of the
    # networks are known to name one refused for gain
    if noise
        C = passivecovariances(S, C, [network[1] for network in networks];
            atol = atol)
    end
    return connectS!(plan, S, C; noise = noise, nbatches = nbatches,
        atol = atol)
end

"""
    parse_connections_sparse(networks::AbstractVector{PassiveNetwork{T,N}},
        connections::AbstractVector{Tuple{T,T,Int,Int}}) where {T,N}

Return the indices of the internal ports `porti_indices`, the external ports
`porte_indices`, the vector of port tuples `ports`, the vectors of the
networks' scattering parameters and noise covariances, the connection
matrix `gamma`, the sparse matrix `Sindices` of the indices into the
networks' arrays of its entries, and a sparse matrix `S` of that
structure with zero values. `S` holds the networks' scattering
parameters at one frequency as a block diagonal matrix.

# References
V. A. Monaco and P. Tiberio, "Computer-Aided Analysis of Microwave Circuits,"
in IEEE Transactions on Microwave Theory and Techniques, vol. 22, no. 3, pp.
249-263, Mar. 1974, doi: 10.1109/TMTT.1974.1128208.
"""
function parse_connections_sparse(networks::AbstractVector{PassiveNetwork{T,N}},
    connections::AbstractVector{Tuple{T,T,Int,Int}}) where {T,N}

    # network data is associated with each node, so also store those as a
    # vector of matrices where the index is the node index.
    scattering_parameters = [network.scattering_parameters for network in networks]
    noise_covariances = [network.noise_covariances for network in networks]

    # first dimension of the final scattering matrix
    m = 0
    # number of nonzero elements in S
    M = 0
    checknetworks(networks)
    for i in eachindex(scattering_parameters)
        m+=size(scattering_parameters[i],1)
        M+=size(scattering_parameters[i],1)*size(scattering_parameters[i],2)
    end

    # the indices in the sparse matrix formed by placing all of the scattering
    # matrices along the diagonal.
    networkdataindices = zeros(Int,length(networks))
    networkdataindices[1] = 1
    for i in 2:length(networkdataindices)
        networkdataindices[i] = networkdataindices[i-1] + size(scattering_parameters[i-1],1)
    end

    checknetworknames(networks)

    # a vector of tuples containing the ports for each of the networks in the
    # same order the networks were supplied. eg.
    # [(:S1,1),(:S1,2),(:S2,1),(:S2,2)]
    ports = Tuple{T,Int}[port for network in networks for port in network.port_names]

    # the network and the index within it of each port
    portdict = portindices(networks)

    # Compute the sparse connection matrix gamma and the port indices as which
    # connections occur which are also called internal ports.
    Igamma = Vector{Int}(undef,2*length(connections))
    Jgamma = Vector{Int}(undef,2*length(connections))
    Vgamma = Vector{Int}(undef,2*length(connections))
    empty!(Igamma)
    empty!(Jgamma)
    empty!(Vgamma)

    porti_indices = Vector{Int}(undef,2*length(connections))
    empty!(porti_indices)

    # loop through the connections and compute the sparse connection matrix
    # gamma
    for connection in connections

        # the indices of the two ports among the ports of all the networks
        (src_network, src_port_index), (dst_network, dst_port_index) =
            connectionports(portdict, connection)
        src_index = networkdataindices[src_network] + src_port_index - 1
        dst_index = networkdataindices[dst_network] + dst_port_index - 1

        push!(Igamma,src_index)
        push!(Jgamma,dst_index)
        push!(Vgamma,1)

        push!(Igamma,dst_index)
        push!(Jgamma,src_index)
        push!(Vgamma,1)

        # add to the vector of internal ports
        push!(porti_indices,src_index)
        push!(porti_indices,dst_index)

    end

    # then sort the internal port indices
    sort!(porti_indices)

    # check if the port indices are unique
    if !allunique(porti_indices)
        throw(ArgumentError(lazy"Duplicate connections detected [(networkname,port),counts]: $(find_duplicate_connections(connections))."))
    end

    # and generate the external port indices
    porte_indices = collect(1:m)
    deleteat!(porte_indices,porti_indices)

    # make the sparse connection matrix
    gamma = sparse(Igamma,Jgamma,Vgamma,m,m)

    # compute the block diagonal scattering matrix formed by placing all of
    # the input networks along the diagonal. Sindices contains the
    # indices from networkdata from which the components should come from.
    # S has the same sparsity pattern so we can use Sindices to copy over
    # the values from networkdata. this is useful when looping over different
    # frequencies.
    Iindices =  Vector{Int}(undef,M)
    Jindices = Vector{Int}(undef,M)
    Vindices = Vector{Tuple{Int,Int,Int}}(undef,M)
    empty!(Iindices)
    empty!(Jindices)
    empty!(Vindices)

    for i in eachindex(scattering_parameters)
        for c in CartesianIndices(axes(scattering_parameters[i])[1:2])
            push!(Iindices,networkdataindices[i]+c[1]-1)
            push!(Jindices,networkdataindices[i]+c[2]-1)
            push!(Vindices,(i,c[1],c[2]))
        end
    end

    # make the sparse matrix, erroring if there are multiple elements with the
    # same coordinates
    Sindices = sparse(Iindices,Jindices,Vindices,m,m,error)

    # compute a block diagonal scattering parameter matrix of zeros to be
    # populated later. we can reuse the sparsity structure from Sindices.
    # its values are zeros rather than unset, because the blocks sliced
    # from it before the networks' values are copied in read them, and a
    # value of an element type which is not a bits type, a `BigFloat` or
    # one of an abstract type, does not exist until it is assigned
    S = SparseMatrixCSC(Sindices.m,Sindices.n,copy(Sindices.colptr),copy(Sindices.rowval),zeros(eltype(N),M))

    return porti_indices, porte_indices, ports, scattering_parameters, noise_covariances, gamma, Sindices, S
end

"""
    solveS_initialize(networks, connections; small_splitters = true,
        noise = false, factorization = KLUFactorization(),
        internal_ports = false, Nmodes = 1,
        nbatches = Base.Threads.nthreads())

Build the arrays [`solveS!`](@ref) works on, from the same arguments as
[`solveS`](@ref): the external and internal port lists and scattering and
covariance outputs, the connection matrix `gammaii` with the index maps
into the networks' matrices, the networks' scattering parameters and
noise covariances, as the arrays they were given in, and the fill
reducing ordering of the connection matrix. Returned as a tuple to be
splatted into `solveS!`.
"""
function solveS_initialize(networks::AbstractVector,
        connections::AbstractVector; small_splitters::Bool = true,
        noise::Bool = false, factorization = KLUFactorization(),
        internal_ports::Bool = false, Nmodes::Integer = 1,
        nbatches::Integer = Base.Threads.nthreads())

    # the plan is made for the type the networks' values promote to, and
    # with noise one which holds the half quantum (an integer network's
    # noise is computed in a type holding its halves)
    held = noise ? halvable(narrowed(networks)) : narrowed(networks)
    networks_flat, connections_flat = flattennetworks(held, connections;
        small_splitters = small_splitters, Nmodes = Nmodes)
    init = solveS_initialize(networks_flat, connections_flat;
        noise = noise, factorization = factorization,
        internal_ports = internal_ports, nbatches = nbatches)
    held === networks && return init

    # but holds the arrays the networks were given in, which solveS! takes
    # by their values at every call, so that an update in place is seen
    given = IdDict{Any,Any}()
    for (h, n) in zip(held, networks), k in 2:length(n)
        n[k] isa AbstractArray{<:Number} && (given[h[k]] = n[k])
    end
    k = length(init) - 6
    return Base.setindex(Base.setindex(init,
        [get(given, X, X) for X in init[k]], k),
        [get(given, X, X) for X in init[k + 1]], k + 1)
end

function solveS_initialize(networks::AbstractVector{PassiveNetwork{T,N}},
        connections::AbstractVector{Tuple{T,T,Int,Int}};
        noise::Bool = false, factorization = KLUFactorization(),
        internal_ports::Bool = false,
        nbatches::Integer = Base.Threads.nthreads()) where {T,N}

    porti_indices, porte_indices, ports, scattering_parameters, noise_covariances, gamma, Sindices, S = parse_connections_sparse(networks,connections)

    portse = ports[porte_indices]
    portsi = ports[porti_indices]

    Sie_indices = Sindices[porti_indices,porte_indices]
    Sei_indices = Sindices[porte_indices,porti_indices]
    See_indices = Sindices[porte_indices,porte_indices]
    Sii_indices = Sindices[porti_indices,porti_indices]

    Sie = S[porti_indices,porte_indices]
    Sei = S[porte_indices,porti_indices]
    See = S[porte_indices,porte_indices]
    Sii = S[porti_indices,porti_indices]

    gammaii = gamma[porti_indices,porti_indices]

    # the outputs: the scattering parameters of the external ports, and
    # their noise covariances; and, when asked for, those of the waves the
    # internal ports emit
    trailing = size(scattering_parameters[1])[3:end]
    Se = zeros(eltype(N), length(portse), length(portse), trailing...)
    Ce = noise ? zeros(eltype(N), length(portse), length(portse), trailing...) :
        zeros(eltype(N), 0)
    Si = internal_ports ? zeros(eltype(N), length(portsi), length(portse),
        trailing...) : zeros(eltype(N), 0)
    Ci = internal_ports && noise ? zeros(eltype(N), length(portsi),
        length(portsi), trailing...) : zeros(eltype(N), 0)


    # make gammaii - Sii. Sii can contain zeros (eg. a match at some
    # frequency). we want to retain these structural zeros because the
    # scattering matrix structure must not change.
    gammaii_Sii = spaddkeepzeros(gammaii,-Sii)

    # generate the index maps so we can perform non-allocating sparse matrix
    # addition
    gammaii_indexmap = sparseaddmap(gammaii_Sii,gammaii)
    Sii_indexmap = sparseaddmap(gammaii_Sii,Sii)

    # the fill reducing ordering depends only on the pattern of
    # gammaii - Sii, which is fixed from here on, so it is chosen once for
    # every batch of every call
    ordering = fillordering(factorization, gammaii_Sii)

    return Se, Si, Ce, Ci, portse, portsi, gammaii, See, Sei, Sie, Sii,
        See_indices, Sei_indices, Sie_indices, Sii_indices, gammaii_indexmap,
        Sii_indexmap, scattering_parameters, noise_covariances, nbatches,
        factorization, internal_ports, noise, ordering
end


"""
    solveS_update!(See, Sei, Sie, Sii, See_indices, Sei_indices,
        Sie_indices, Sii_indices, networkdata, i)

Update the sparse matrices `See`, `Sei`, `Sie`, and `Sii` using the indices
from `See_indices`, `Sei_indices`, `Sie_indices`, and `Sii_indices` which
are indices into `networkdata` with frequency index `i`.
"""
function solveS_update!(See, Sei, Sie, Sii, See_indices, Sei_indices,
    Sie_indices, Sii_indices, networkdata, i)
    updatestored!(See, See_indices, networkdata, i)
    updatestored!(Sei, Sei_indices, networkdata, i)
    updatestored!(Sie, Sie_indices, networkdata, i)
    updatestored!(Sii, Sii_indices, networkdata, i)
    return nothing
end

# the stored entries of the sparse matrix `A` at the frequency index `i`,
# from the arrays `networkdata` of the networks, each at the network, row
# and column its entry of `indices` holds
function updatestored!(A, indices, networkdata, i)
    for (j,c) in enumerate(indices.nzval)
        A.nzval[j] = networkdata[c[1]][c[2],c[3],i]
    end
    return A
end

# write the stored entries of the sparse matrix `A` into the dense matrix
# `B`, whose other entries are left as they are; with `adjoint`, those of
# the adjoint of `A`
function copystored!(B, A::SparseMatrixCSC; adjoint::Bool = false)
    if adjoint
        for k in 1:length(A.colptr)-1
            for l in A.colptr[k]:(A.colptr[k+1]-1)
                B[k,A.rowval[l]] = conj(A.nzval[l])
            end
        end
    else
        for k in 1:length(A.colptr)-1
            for l in A.colptr[k]:(A.colptr[k+1]-1)
                B[A.rowval[l],k] = A.nzval[l]
            end
        end
    end
    return B
end


function solveS_inner!(Se, Si, Ce, Ci, gammaii, See, Sei, Sie, Sii,
            See_indices, Sei_indices, Sie_indices, Sii_indices,
            gammaii_indexmap, Sii_indexmap, scattering_parameters,
            noise_covariances, batch, @nospecialize(factorization), noise,
            @nospecialize(ordering))

    # make a copy of the scattering matrices for each thread
    See = copy(See)
    Sei = copy(Sei)
    Sie = copy(Sie)
    Sii = copy(Sii)

    # make a copy for the noise covariance matrices for each thread
    if noise
        Cee = copy(See)
        Cei = copy(Sei)
        Cie = copy(Sie)
        Cii = copy(Sii)
    end

    # a dense matrix version of Sie
    Sie_dense = zeros(eltype(Se),size(Sie,1),size(Sie,2))
    ai = similar(Se,size(Sii,1),size(See,1))

    # for the noise of the waves the internal ports emit: dense matrices of
    # the size of Sii, and the internal port each internal port is connected
    # to, the permutation gammaii is
    if !isempty(Ci)
        ni = size(Sii, 1)
        Cii_dense = zeros(eltype(Ci), ni, ni)
        Yii = similar(Cii_dense)
        Yiit = similar(Cii_dense)
        Wii = similar(Cii_dense)
        partner = [gammaii.rowval[gammaii.colptr[q]] for q in 1:ni]
    end

    # update the scattering matrices for the first element in the batch
    solveS_update!(See, Sei, Sie, Sii, See_indices, Sei_indices,
        Sie_indices, Sii_indices, scattering_parameters, first(batch))

    if noise
        # update the noise covariance matrices for the first element in the batch
        solveS_update!(Cee, Cei, Cie, Cii, See_indices, Sei_indices,
            Sie_indices, Sii_indices, noise_covariances, first(batch))
    end

    # make gammaii - Sii. Sii can contain zeros (eg. a match at some
    # frequency). we want to retain these structural zeros because the
    # scattering matrix structure must not change.
    gammaii_Sii = spaddkeepzeros(gammaii,-Sii)

    # a factorization cache for the batch, which takes the fill reducing
    # ordering chosen for the pattern by solveS_initialize
    cache = FactorizationCache()
    isnothing(ordering) || seedordering!(cache, gammaii_Sii, ordering)

    # loop over the dimensions of the array greater than 2
    for (i,j) in enumerate(batch)
        # only perform the updates for the second or later element in the
        # batch
        if i > 1
            # update the scattering matrices for the other elements in the batch
            solveS_update!(See, Sei, Sie, Sii, See_indices, Sei_indices,
                Sie_indices, Sii_indices, scattering_parameters, j)

            if noise
                # update the noise covariance matrices for the other elements in the batch
                solveS_update!(Cee, Cei, Cie, Cii, See_indices, Sei_indices,
                    Sie_indices, Sii_indices, noise_covariances, j)
            end

            fill!(gammaii_Sii,0)
            sparseadd!(gammaii_Sii,1,gammaii,gammaii_indexmap)
            sparseadd!(gammaii_Sii,-1,Sii,Sii_indexmap)
        end

        # with no connections there are no internal ports and nothing to
        # solve: the result is the external ports' block as it is
        if iszero(size(Sii, 1))
            Se[:,:,j] .= See
            if noise
                Ce[:,:,j] .= Cee
            end
            continue
        end

        # perform a factorization or update the factorization
        tryfactorize!(cache, factorization, gammaii_Sii)

        if noise
            # use this identity to evaluate using ldiv instead of rdiv, so
            # we can use the same factorization
            # A*inv(B)*C == A*(B \ C) == (A / B) * C == (B' \ A')' * C
            copystored!(Sie_dense, Sei; adjoint = true)
            trysolve!(ai, cache.factorization', Sie_dense)

            # Eq. 3.9 from Wedge thesis
            # Snet = See + Sei*inv(gamma_ii - Sii)*Sie
            #      = See + ((gamma_ii - Sii)' \Sei')'*Sie
            Se[:,:,j] .= See .+  ai'*Sie

            # Eq. 3.13 from Wedge thesis
            # Cnet = [I | Sei*inv(gamma_ii - Sii)] Cs [I | Sei*inv(gamma_ii - Sii)]'
            # Cs = [Cee Cei;Cie Cii]
            # Cnet = [I, Aie]    * [Cee Cei;    * [I;
            #                       Cie Cii]       Aie']
            # Cnet = [Cee+Aie*Cie, Cei+Aie*Cii]    * [I;
            #                                         Aie']
            # Cnet = Cee + Aie*Cie + Cei*Aie' + Aie*Cii*Aie'
            Ce[:,:,j] .= Cee .+  ai'*Cie .+ Cei*ai .+ ai'*Cii*ai
        end

        # the scattering parameters, without noise, or those of the internal
        # ports
        if !noise || !isempty(Si)

            # copy only the nonzero elements. the rest of the temporary array
            # is always zero
            copystored!(Sie_dense, Sie)

            # solve the linear system
            # Eq. 26
            trysolve!(ai, cache.factorization, Sie_dense)

            # Eq. 3.9 from Wedge thesis or Eq. 28 from Monaco and Tiberio
            # Snet = See + Sei*inv(gamma_ii - Sii)*Sie
            #      = See + Sei*((gamma_ii - Sii) \ Sie)
            # (with noise it was computed above)
            if !noise
                Se[:,:,j] .= See + Sei*ai
            end

            if !isempty(Si)
                # derived from Eqns. 24, 28
                # Si = Sie + Sii*inv(gamma_ii-Sii)*Sie
                #    = Sie + Sii*(gamma_ii-Sii)\Sie
                Si[:,:,j] .= Sie .+ Sii*ai
            end
        end

        if !isempty(Ci)
            # the internal ports emit bi = gammaii*ai for the waves ai they
            # take in, and with the noise waves ci of the networks
            # (gammaii - Sii)*ai = Sie*ae + ci, so bi carries
            # gammaii*M*ci with M = inv(gammaii - Sii), whose covariance is
            # gammaii*M*Cii*M'*gammaii
            fill!(Cii_dense, zero(eltype(Cii_dense)))
            copystored!(Cii_dense, Cii)
            # M*Cii*M' = (M*(M*Cii)')'
            trysolve!(Yii, cache.factorization, Cii_dense)
            adjoint!(Yiit, Yii)
            trysolve!(Wii, cache.factorization, Yiit)
            # gammaii permutes the rows and the columns
            for q in axes(Wii, 2), p in axes(Wii, 1)
                Ci[p,q,j] = conj(Wii[partner[q],partner[p]])
            end
        end
    end

    return nothing
end

"""
    solveS!(Se, Si, Ce, Ci, portse, portsi, gammaii, See, Sei, Sie, Sii,
        See_indices, Sei_indices, Sie_indices, Sii_indices, gammaii_indexmap,
        Sii_indexmap, scattering_parameters, noise_covariances, nbatches,
        factorization, internal_ports, noise, ordering;
        atol = passivitytolerance(first(scattering_parameters)))

In place version of [`solveS`](@ref), taking the arrays returned by
[`solveS_initialize`](@ref), which it is meant to be called with as
`solveS!(init...)`. `ordering` is the fill reducing ordering of the
connection matrix, chosen once by `solveS_initialize` (see
[`fillordering`](@ref)), which every batch's factorization takes. It
allows a network connection to be updated in place: change the arrays referenced by `networks`, then recompute the scattering
parameters of the connected system. The tuple holds those arrays, of
whatever type, and so do arrays given in place of its arrays: at each
call, those which hold numbers of another type than the results, a
`Matrix{Real}`, integers or another precision say, are taken as arrays of
their values in the element type of the results. With noise, the passive
covariances of the networks given without covariances are computed at
each call from the values of their scattering parameters, in the type
those promote to (see [`narrowed`](@ref)), so that a network is held
passive in its own precision, and a network with gain is refused, named
by its position. `atol` bounds how far below zero the smallest
eigenvalue of `I - S*S'` of such a network may be before it is refused,
the `atol`
of [`ScatteringParameters`](@ref), which holds a block's data passive the
same way, by default the square root of the machine epsilon of the element
type (see [`checkpassivecovariance`](@ref)). The arrays returned are those
of the tuple, which the next call overwrites: copy a result to keep it.

# Examples
```jldoctest
networks = [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5])];
connections = [[("S1",1),("S2",2)]];
init = JosephsonCircuits.solveS_initialize(networks, connections);
JosephsonCircuits.solveS!(init...)

# output
(S = [0.5 0.5; 0.5 0.5], ports = [("S1", 2), ("S2", 1)], Sinternal = Float64[], portsinternal = [("S1", 1), ("S2", 2)])
```

# References
V. A. Monaco and P. Tiberio, "Computer-Aided Analysis of Microwave Circuits,"
in IEEE Transactions on Microwave Theory and Techniques, vol. 22, no. 3, pp.
249-263, Mar. 1974, doi: 10.1109/TMTT.1974.1128208.
"""
function solveS!(Se, Si, Ce, Ci, portse, portsi, gammaii, See, Sei, Sie, Sii,
    See_indices, Sei_indices, Sie_indices, Sii_indices, gammaii_indexmap,
    Sii_indexmap, scattering_parameters, noise_covariances, nbatches,
    factorization, internal_ports, noise, ordering;
    atol::Real = passivitytolerance(first(scattering_parameters)))

    # solve the linear system for the specified frequencies. the response for
    # each frequency is independent, so the frequencies are split into
    # `nbatches` batches run in parallel, each reusing its own factorization
    # and arrays across its frequencies
    npoints = prod(size(scattering_parameters[1])[3:end])
    # the passive covariances of networks given without noise covariances
    # are computed now, from the values of their scattering parameters as
    # they are, in the type those promote to, before they are taken in the
    # element type of the results; the networks' arrays are taken in that
    # type, as arrays of their values where they are of another
    covariances = valuesin(eltype(Se), noise ? passivecovariances(
        [halvable(narrowed(S)) for S in scattering_parameters],
        valuesin(eltype(Se), noise_covariances); atol = atol) : noise_covariances)
    scattering_parameters = valuesin(eltype(Se), scattering_parameters)
    # the batches take every array with its trailing dimensions as one, so
    # that they compile once for an element type
    outputs = map(X -> overpoints(X, npoints), (Se, Si, Ce, Ci))
    S = Array{eltype(Se),3}[networkpoints(X, npoints) for X in scattering_parameters]
    C = Array{eltype(Se),3}[networkpoints(X, npoints)
        for X in (noise ? covariances : ())]
    # fewer than one batch is one batch, as for the connections
    runchunks(batchviews(1:npoints, cld(npoints, max(nbatches, 1)))) do _, batch
        solveS_inner!(outputs..., gammaii, See, Sei, Sie, Sii,
            See_indices, Sei_indices, Sie_indices, Sii_indices,
            gammaii_indexmap, Sii_indexmap, S, C, batch, factorization, noise,
            ordering)
    end

    if noise
        return (S=Se, C=Ce, ports=portse, Sinternal=Si, Cinternal=Ci,  portsinternal = portsi)
    else
        return (S=Se, ports=portse, Sinternal=Si, portsinternal = portsi)
    end
end

# the array `X`, of one matrix a point or empty, with its `npoints` points
# as its third dimension, sharing its memory; and a network's, which is
# read only, as an `Array`, a copy of one of another type
overpoints(X::AbstractArray, npoints::Integer) =
    reshape(X, size(X, 1), size(X, 2), npoints)
networkpoints(X::Array, npoints::Integer) = overpoints(X, npoints)
networkpoints(X::AbstractArray, npoints::Integer) = overpoints(Array(X), npoints)

# the arrays `arrays`, each as it is where it holds numbers of type `T` and
# otherwise as an `Array` of its values in that type
valuesin(::Type{T}, arrays::AbstractVector{<:AbstractArray{T}}) where {T} = arrays
valuesin(::Type{T}, arrays::AbstractVector) where {T} =
    [X isa AbstractArray{T} ? X : convert(Array{T}, X) for X in arrays]

"""
    solveS(networks, connections; small_splitters::Bool = true,
        noise::Bool = false, factorization = JosephsonCircuits.KLUFactorization(),
        internal_ports::Bool = false, Nmodes::Integer = 1,
        nbatches::Integer = Base.Threads.nthreads(),
        atol = passivitytolerance(networks[1][2]))

Perform the connections between the networks in `networks` specified by the
vector of vectors of tuples `connections` by solving one sparse linear
system per frequency for the waves at the connected (internal) ports, and
return the scattering parameters of the unconnected (external) ports. The
ports joined by a connection must share one real reference impedance, and
a connection of more than two ports is an ideal lossless junction for it
(see [`S_splitter!`](@ref)).

# Arguments
- `networks`: a vector of tuples of the network name, scattering parameter
    matrix, and optionally the ports  such as
    [("network1name",rand(Complex{Float64},2,2))] or
    [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5])]. The scattering
    parameters of all the networks are arrays of one type, such as
    `Array`s; views of arrays are not supported. Other wrapped arrays, such
    as `KeyedArray`s, are supported only when no connection joins more than
    two ports, since the splitter of such a junction is built as an
    `Array`. An array of an abstract element type, a `Matrix{Real}` say,
    is taken as one of the type its entries promote to (see
    [`narrowed`](@ref)), and with `noise = true` one of integers as one of
    the floating point type which holds the half quantum of the vacuum
    (see [`halvingtype`](@ref)).
- `connections`: a vector of vectors of tuples of networks names and ports
    such as [[("S1",1),("S2",2)]] or [[("network1name",1),("network2name",2)]]
    where network1 and network2 are the two networks being connected and 1
    and 2 are integers describing the ports to connect, or a vector of
    pairwise connections `(network1, network2, port1, port2)` such as
    [("S1","S2",1,2)].

# Keywords
- `small_splitters::Bool = true`: if true, then generate any N port splitter
    by combining (N-2) 3 port splitters. if false, then make the N port
    splitter and connect the components to it.
- `noise::Bool = false`: also connect the noise covariance matrices of the
    networks. A network given as `(name, S)` gets the passive covariance
    `(I - S S')/2`, and is refused if it has gain, which a passive
    covariance cannot describe (see [`checkpassivecovariance`](@ref)); one
    given as `(name, S, C)` uses `C`, taken as an array of the type of `S`
    if it is of another, a real `Matrix` for a complex `S` say. `C` is
    connected as it is, not held to the commutation relations of `S`:
    the covariance of an amplifier is the user's to form, in the
    convention of their choosing, its added noise, zero for a lossless
    parametric amplifier given with its idler modes.
    [`hblinsolve`](@ref) and [`hbsolve`](@ref) hold a block's stated
    noise to the commutation relations.
- `factorization = JosephsonCircuits.KLUFactorization()`: the sparse factorization of the
    connection system; [`LUFactorization`](@ref) is another good choice.
    The connection system is singular when the connections close a
    lossless loop of zero length, such as two ports of a lossless junction
    joined to each other, which [`connectS`](@ref) resolves;
    [`QRFactorization`](@ref) solves such a system. Near it, as for a
    resonator between nearly lossless mirrors, both `solveS` and
    `connectS` lose accuracy as the machine epsilon over the distance to
    singularity, the noise covariances as well as the scattering
    parameters; `connectS` does better only for the scattering
    parameters, and only very close to a lossless loop.
- `internal_ports::Bool = false`: also return the waves at the internal
    ports.
- `Nmodes::Integer = 1`: the number of modes of each physical port when
    the scattering matrices are multi-mode, in which case `connections`
    names physical ports and each is expanded to its modes (see
    [`add_modes`](@ref)).
- `nbatches::Integer = Base.Threads.nthreads()`: the number of batches to run
    on threads, one or fewer being one. Defaults to the number of threads
    with which Julia was launched.
- `atol = passivitytolerance(networks[1][2])`: how far below zero the
    smallest eigenvalue of `I - S S'` of a network given without noise
    covariances may be before it is refused with `noise = true`;
    the `atol` of [`ScatteringParameters`](@ref), which holds a block's
    data passive the same way, by default the square root of the machine
    epsilon of the element type (see [`checkpassivecovariance`](@ref)).

# Returns
A named tuple of:
- `S`: the scattering parameters of the external ports, an array of size
    `(ne, ne, ...)` with the trailing dimensions of the networks' arrays.
- `C`: with `noise = true`, the noise covariances of the waves the
    connected network emits at the external ports, of the size of `S`.
- `ports`: the vector of tuples of network name and port number for the
    external ports.
- `Sinternal`: with `internal_ports = true`, the waves leaving the networks
    at the internal ports for a unit wave incident at each external port, of
    size `(ni, ne, ...)`; otherwise an empty vector.
- `Cinternal`: with `noise = true`, the noise covariances of the waves
    leaving the networks at the internal ports, of size `(ni, ni, ...)` with
    `internal_ports = true`; otherwise an empty vector.
- `portsinternal`: the vector of tuples of network name and port number for the
    internal ports.

# Examples
```jldoctest
networks = [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5])];
connections = [[("S1",1),("S2",2)]];
JosephsonCircuits.solveS(networks,connections;internal_ports=true)

# output
(S = [0.5 0.5; 0.5 0.5], ports = [("S1", 2), ("S2", 1)], Sinternal = [1.0 0.0; 0.5 0.5], portsinternal = [("S1", 1), ("S2", 2)])
```
```jldoctest
networks = [("S1",[0.0 1.0;1.0 0.0]),("S2",[0.5 0.5;0.5 0.5],[("S3",5),("S3",6)])];
connections = [("S1","S3",1,6)];
JosephsonCircuits.solveS(networks,connections)

# output
(S = [0.5 0.5; 0.5 0.5], ports = [("S1", 2), ("S3", 5)], Sinternal = Float64[], portsinternal = [("S1", 1), ("S3", 6)])
```

# References
V. A. Monaco and P. Tiberio, "Computer-Aided Analysis of Microwave Circuits,"
in IEEE Transactions on Microwave Theory and Techniques, vol. 22, no. 3, pp.
249-263, Mar. 1974, doi: 10.1109/TMTT.1974.1128208.
"""
function solveS(networks::AbstractVector, connections::AbstractVector;
    small_splitters::Bool = true, noise::Bool = false,
    factorization = KLUFactorization(), internal_ports::Bool = false,
    Nmodes::Integer = 1, nbatches::Integer = Base.Threads.nthreads(),
    atol::Real = passivitytolerance(networks[1][2]))

    init = solveS_initialize(networks,connections;
        noise = noise, small_splitters = small_splitters,
        factorization = factorization, internal_ports = internal_ports,
        Nmodes = Nmodes, nbatches = nbatches)

    # the passive covariances are computed here, where the names of the
    # networks are known to name one refused for gain; the networks'
    # scattering parameters and covariances are the seventh and sixth
    # arguments of solveS! from its last
    if noise
        k = length(init) - 5
        init = Base.setindex(init, passivecovariances(init[k-1], init[k],
            [network[1] for network in networks]; atol = atol), k)
    end
    return solveS!(init...; atol = atol)
end

# === the 2 by 2 solves of a connection ===
#
# Joining two ports solves a 2 by 2 system per connection and frequency,
# factorized here without allocating, and without pivoting away from a
# symbolic entry which is not an exact zero.

"""
    ldiv_2x2(fact,b)

Solve the linear system A*x = b for x using left division when given `fact`
which is the LU factorization of `A`. A singular `A` is solved when the
system is consistent, with the unknown of a zero diagonal entry of the
upper triangular factor taken as zero; otherwise an `ArgumentError` is
thrown.
"""
function ldiv_2x2(fact::Union{LU,StaticArrays.LU},b::AbstractVector)
    p1, p2 = fact.p

    # solve P*L*y = b where L = [l11 0; l21 l22] and P = [1 0; 0 1] if not
    # pivoting and [0 1;1 0] if pivoting
    if p1 == 1 && p2 == 2
        y1 = b[1]/fact.L[1,1]
        y2 = (b[2]-y1*fact.L[2,1])/fact.L[2,2]
    elseif p1 == 2 && p2 == 1
        y1 = b[2]/fact.L[1,1]
        y2 = (b[1]-y1*fact.L[2,1])/fact.L[2,2]
    else
        throw(ArgumentError(lazy"Unknown pivot."))
    end

    # solve U*x = y where U = [u11 u12; 0 u22]. if u11 or u22 is zero, the
    # matrix is singular and the linear system has potentially no solution
    # or no unique solution. the unknown of a zero diagonal entry is then
    # taken as zero, as for a matrix of rank one (a solution which is not
    # unique), and the solution found is checked against the system below.
    u11 = fact.U[1,1]
    u12 = fact.U[1,2]
    u22 = fact.U[2,2]
    if iszero(u11)
        # the first column of the matrix is zero: x2 from the row holding it
        x1 = zero(y1)
        if !iszero(u22)
            x2 = y2/u22
        elseif !iszero(u12)
            x2 = y1/u12
        else
            x2 = zero(y2)
        end
    else
        x2 = iszero(u22) ? zero(y2) : y2/u22
        x1 = (y1-x2*u12)/u11
    end
    x = StaticArrays.SVector{2}(x1, x2)

    if iszero(u11) || iszero(u22)
        # if the matrix is singular, check that we are returning a valid
        # solution to the linear system
        if p1 == 1 && p2 == 2
            P = StaticArrays.SMatrix{2,2}(1,0,0,1)
        else
            P = StaticArrays.SMatrix{2,2}(0,1,1,0)
        end
        if !(isequal(P*fact.L*fact.U*x,b) || isapprox(P*fact.L*fact.U*x,b))
            throw(ArgumentError(lazy"Failed to solve linear system."))
        end
    end

    return x
end

"""
    lu_2x2(A)

Return the LU factorization of a 2 by 2 matrix as a StaticArrays.LU struct.
Perform the LU factorization even if `A` is singular.
"""
function lu_2x2(A::AbstractArray)
    # decide whether or not to pivot
    if iszero(A[2,1]) && iszero(A[1,1])
        # if A[2,1] and A[1,1] are both zero, no point in pivoting
        # the matrix is singular, but still has an LU decomposition.
        u11 = zero(A[1,1])
        u12 = A[1,2]
        l21 = zero(A[2,1])
        u22 = A[2,2] - l21*u12
        p = StaticArrays.SVector{2}(1,2)
    elseif  pivot_rows(A[1,1],A[2,1])
        u11 = A[2,1]
        u12 = A[2,2]
        l21 = A[1,1]/u11
        u22 = A[1,2] - l21*u12
        p = StaticArrays.SVector{2}(2,1)
    else
        u11 = A[1,1]
        u12 = A[1,2]
        l21 = A[2,1]/u11
        u22 = A[2,2] - l21*u12
        p = StaticArrays.SVector{2}(1,2)
    end

    L = LinearAlgebra.LowerTriangular(StaticArrays.SMatrix{2,2}(one(l21),l21,zero(l21),one(l21)))
    U = LinearAlgebra.UpperTriangular(StaticArrays.SMatrix{2,2}(u11,zero(u11),u12,u22))

    return StaticArrays.LU(L,U,p)
end

"""
    pivot_rows(A11::Union{T,Complex{T}},
    A21::Union{T,Complex{T}}) where {T<:AbstractFloat}

Return true if pivoting during LU decomposition.

# Examples
```jldoctest
julia> JosephsonCircuits.pivot_rows(0.1+0.0im,0.9+0.1im)
true

julia> JosephsonCircuits.pivot_rows(0.9+0.1im,0.1+0.0im)
false
```
"""
function pivot_rows(A11::Union{T,Complex{T}},A21::Union{T,Complex{T}}) where {T<:AbstractFloat}
    # pivoting on the larger entry helps stability but does not work for
    # symbolic values
    if abs(A11) < abs(A21)
        return true
    else
        return false
    end
end

"""
    pivot_rows(A11,A21)

Return true if pivoting during LU decomposition.

# Examples
```jldoctest
julia> JosephsonCircuits.pivot_rows(0,:A21)
true

julia> JosephsonCircuits.pivot_rows(1,:A21)
false
```
"""
function pivot_rows(A11,A21)
    # pivoting only on an exact zero works for symbolic values, at some cost
    # in numerical stability
    if iszero(A11)
        return true
    else
        return false
    end
end
