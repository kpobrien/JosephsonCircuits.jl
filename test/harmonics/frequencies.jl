using JosephsonCircuits
using Test
using SpecialFunctions

isdefined(Main, :hbconjmatind) || include(joinpath(@__DIR__, "..", "referenceroutines.jl"))

@testset verbose=true "the frequency grids" begin

    @testset "calcfreqsrdft" begin

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsrdft((1,)),
            JosephsonCircuits.Frequencies{1}((1,), (2,), (3,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2)], [(0,), (1,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsrdft((2,)),
            JosephsonCircuits.Frequencies{1}((2,), (3,), (5,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2), CartesianIndex(3)], [(0,), (1,), (2,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsrdft((3,)),
            JosephsonCircuits.Frequencies{1}((3,), (4,), (7,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2), CartesianIndex(3), CartesianIndex(4)], [(0,), (1,), (2,), (3,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsrdft((3,3)),
	    JosephsonCircuits.Frequencies{2}((3, 3), (4, 7), (7, 7), CartesianIndex{2}[CartesianIndex(1, 1), CartesianIndex(2, 1), CartesianIndex(3, 1), CartesianIndex(4, 1), CartesianIndex(1, 2), CartesianIndex(2, 2), CartesianIndex(3, 2), CartesianIndex(4, 2), CartesianIndex(1, 3), CartesianIndex(2, 3), CartesianIndex(3, 3), CartesianIndex(4, 3), CartesianIndex(1, 4), CartesianIndex(2, 4), CartesianIndex(3, 4), CartesianIndex(4, 4), CartesianIndex(1, 5), CartesianIndex(2, 5), CartesianIndex(3, 5), CartesianIndex(4, 5), CartesianIndex(1, 6), CartesianIndex(2, 6), CartesianIndex(3, 6), CartesianIndex(4, 6), CartesianIndex(1, 7), CartesianIndex(2, 7), CartesianIndex(3, 7), CartesianIndex(4, 7)], [(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (2, 1), (3, 1), (0, 2), (1, 2), (2, 2), (3, 2), (0, 3), (1, 3), (2, 3), (3, 3), (0, -3), (1, -3), (2, -3), (3, -3), (0, -2), (1, -2), (2, -2), (3, -2), (0, -1), (1, -1), (2, -1), (3, -1)])
        )
    end

    @testset "calcfreqsdft" begin


        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsdft((1,)),
            JosephsonCircuits.Frequencies{1}((1,), (3,), (3,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2), CartesianIndex(3)], [(0,), (1,), (-1,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsdft((2,)),
            JosephsonCircuits.Frequencies{1}((2,), (5,), (5,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2), CartesianIndex(3), CartesianIndex(4), CartesianIndex(5)], [(0,), (1,), (2,), (-2,), (-1,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsdft((3,)),
            JosephsonCircuits.Frequencies{1}((3,), (7,), (7,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2), CartesianIndex(3), CartesianIndex(4), CartesianIndex(5), CartesianIndex(6), CartesianIndex(7)], [(0,), (1,), (2,), (3,), (-3,), (-2,), (-1,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.calcfreqsdft((3,3)),
            JosephsonCircuits.Frequencies{2}((3, 3), (7, 7), (7, 7), CartesianIndex{2}[CartesianIndex(1, 1), CartesianIndex(2, 1), CartesianIndex(3, 1), CartesianIndex(4, 1), CartesianIndex(5, 1), CartesianIndex(6, 1), CartesianIndex(7, 1), CartesianIndex(1, 2), CartesianIndex(2, 2), CartesianIndex(3, 2), CartesianIndex(4, 2), CartesianIndex(5, 2), CartesianIndex(6, 2), CartesianIndex(7, 2), CartesianIndex(1, 3), CartesianIndex(2, 3), CartesianIndex(3, 3), CartesianIndex(4, 3), CartesianIndex(5, 3), CartesianIndex(6, 3), CartesianIndex(7, 3), CartesianIndex(1, 4), CartesianIndex(2, 4), CartesianIndex(3, 4), CartesianIndex(4, 4), CartesianIndex(5, 4), CartesianIndex(6, 4), CartesianIndex(7, 4), CartesianIndex(1, 5), CartesianIndex(2, 5), CartesianIndex(3, 5), CartesianIndex(4, 5), CartesianIndex(5, 5), CartesianIndex(6, 5), CartesianIndex(7, 5), CartesianIndex(1, 6), CartesianIndex(2, 6), CartesianIndex(3, 6), CartesianIndex(4, 6), CartesianIndex(5, 6), CartesianIndex(6, 6), CartesianIndex(7, 6), CartesianIndex(1, 7), CartesianIndex(2, 7), CartesianIndex(3, 7), CartesianIndex(4, 7), CartesianIndex(5, 7), CartesianIndex(6, 7), CartesianIndex(7, 7)], [(0, 0), (1, 0), (2, 0), (3, 0), (-3, 0), (-2, 0), (-1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (-3, 1), (-2, 1), (-1, 1), (0, 2), (1, 2), (2, 2), (3, 2), (-3, 2), (-2, 2), (-1, 2), (0, 3), (1, 3), (2, 3), (3, 3), (-3, 3), (-2, 3), (-1, 3), (0, -3), (1, -3), (2, -3), (3, -3), (-3, -3), (-2, -3), (-1, -3), (0, -2), (1, -2), (2, -2), (3, -2), (-3, -2), (-2, -2), (-1, -2), (0, -1), (1, -1), (2, -1), (3, -1), (-3, -1), (-2, -1), (-1, -1)]),
        )
    end


    @testset "removeconjfreqs" begin

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.removeconjfreqs(JosephsonCircuits.Frequencies{1}((1,), (2,), (3,), CartesianIndex{1}[CartesianIndex(1,), CartesianIndex(2,)], [(0,), (1,)])),
            JosephsonCircuits.Frequencies{1}((1,), (2,), (3,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2)], [(0,), (1,)]),
        )

        frequencies = JosephsonCircuits.Frequencies{2}((2,2), (3, 5), (4, 5), CartesianIndex{2}[CartesianIndex(1, 1), CartesianIndex(2, 1), CartesianIndex(3, 1), CartesianIndex(1, 2), CartesianIndex(2, 2), CartesianIndex(3, 2), CartesianIndex(1, 3), CartesianIndex(2, 3), CartesianIndex(3, 3), CartesianIndex(1, 4), CartesianIndex(2, 4), CartesianIndex(3, 4), CartesianIndex(1, 5), CartesianIndex(2, 5), CartesianIndex(3, 5)], [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (2, 2), (0, -2), (1, -2), (2, -2), (0, -1), (1, -1), (2, -1)]);
        @test isequal(
            JosephsonCircuits.removeconjfreqs(frequencies).modes,
            [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (2, 2), (1, -2), (1, -1)],
        )

        @test isequal(
            JosephsonCircuits.removeconjfreqs(JosephsonCircuits.calcfreqsrdft((2,2))).modes,
            [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (2, 2), (1, -2), (2, -2), (1, -1), (2, -1)],
        )

    end

    @testset "removefreqs" begin

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.removefreqs(JosephsonCircuits.calcfreqsrdft((2,)),Tuple{Int64}[(2,)]),
            JosephsonCircuits.Frequencies{1}((2,), (3,), (5,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2)], [(0,), (1,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.removefreqs(JosephsonCircuits.calcfreqsrdft((2,)),Tuple{Int64}[(0,),(1,),(2,),(3,)]),
            JosephsonCircuits.Frequencies{1}((2,), (3,), (5,), CartesianIndex{1}[], Tuple{Int64}[]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.removefreqs(JosephsonCircuits.calcfreqsrdft((2,)),Tuple{Int64}[]),
            JosephsonCircuits.Frequencies{1}((2,), (3,), (5,), CartesianIndex{1}[CartesianIndex(1), CartesianIndex(2), CartesianIndex(3)], [(0,), (1,), (2,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.removefreqs(JosephsonCircuits.calcfreqsrdft((2,)),CartesianIndex{1}[CartesianIndex(1,)]),
            JosephsonCircuits.Frequencies{1}((2,), (3,), (5,), CartesianIndex{1}[CartesianIndex(2), CartesianIndex(3)], [(1,), (2,)]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.removefreqs(JosephsonCircuits.calcfreqsrdft((2,)),CartesianIndex{1}[CartesianIndex(1,),CartesianIndex(2,),CartesianIndex(3,),CartesianIndex(4,)]),
            JosephsonCircuits.Frequencies{1}((2,), (3,), (5,), CartesianIndex{1}[], Tuple{Int64}[]),
        )

        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.removefreqs(JosephsonCircuits.calcfreqsrdft((2,)),CartesianIndex{1}[]),
            JosephsonCircuits.Frequencies{1}((2,), (3,), (5,), CartesianIndex{1}[CartesianIndex(1,), CartesianIndex(2,), CartesianIndex(3,)], [(0,), (1,), (2,)]),
        )

    end

    @testset "conjsym" begin

        @test isequal(
            JosephsonCircuits.conjsym(JosephsonCircuits.calcfreqsrdft((2,))),
            Dict{CartesianIndex{1}, CartesianIndex{1}}(),
        )

        @test isequal(
            JosephsonCircuits.conjsym(JosephsonCircuits.calcfreqsdft((2,))),
            Dict{CartesianIndex{1}, CartesianIndex{1}}(CartesianIndex(3) => CartesianIndex(4), CartesianIndex(2) => CartesianIndex(5)),
        )

        @test isequal(
            JosephsonCircuits.conjsym(JosephsonCircuits.calcfreqsrdft((2,1))),
            Dict{CartesianIndex{2}, CartesianIndex{2}}(CartesianIndex(1, 2) => CartesianIndex(1, 3)),
        )

        @test isequal(
            JosephsonCircuits.conjsym(JosephsonCircuits.calcfreqsdft((2,1))),
            Dict{CartesianIndex{2}, CartesianIndex{2}}(CartesianIndex(3, 2) => CartesianIndex(4, 3), CartesianIndex(2, 1) => CartesianIndex(5, 1), CartesianIndex(1, 2) => CartesianIndex(1, 3), CartesianIndex(3, 1) => CartesianIndex(4, 1), CartesianIndex(2, 2) => CartesianIndex(5, 3), CartesianIndex(3, 3) => CartesianIndex(4, 2), CartesianIndex(2, 3) => CartesianIndex(5, 2)),
        )

        @test isequal(
            JosephsonCircuits.conjsym(JosephsonCircuits.calcfreqsrdft((2,1,1))),
            Dict{CartesianIndex{3}, CartesianIndex{3}}(CartesianIndex(1, 1, 2) => CartesianIndex(1, 1, 3), CartesianIndex(1, 2, 3) => CartesianIndex(1, 3, 2), CartesianIndex(1, 2, 1) => CartesianIndex(1, 3, 1), CartesianIndex(1, 2, 2) => CartesianIndex(1, 3, 3)),
        )
    end


    # the transform to the time domain, `f` applied there, and the transform
    # back, allocating, for the checks against analytic expansions below
    function applynl(fd::Array{Complex{Float64}}, f)
        td, irfftplan, rfftplan = JosephsonCircuits.plan_applynl(fd)
        out = copy(fd)
        JosephsonCircuits.applynl!(out, td, f, irfftplan, rfftplan)
        return out
    end

    @testset "applynl: cos(z*cos(theta))" begin
        # test against Jacobi-Anger expansion for cos(z*cos(theta))
        z = 0.9
        theta = rand()
        mmax = 8
        N = 16
        tolerance = 1e-15

        am = zeros(Complex{Float64},N,1)
        am[2] = z/2*exp(im*(theta)) # z*cos(theta)

        @test isapprox(
            applynl(am,(x)->cos(x))[1:2:2*mmax],
            # Jacobi-Anger expansion for cos(z*cos(theta))
            [(-1)^m*SpecialFunctions.besselj(2*m,z)*exp(1im*2*m*theta) for m=0:mmax-1],
            atol = tolerance)

        @test isapprox(
            applynl(am,(x)->cos(x))[2:2:2*mmax],
            zeros(Complex{Float64},mmax),
            atol = tolerance)
    end

    @testset "applynl: sin(z*sin(theta))" begin
        # test against Jacobi-Anger expansion for sin(z*sin(theta))
        z = 0.9
        theta = rand()
        mmax = 8
        N = 16
        tolerance = 1e-15

        am = zeros(Complex{Float64},N,1)
        am[2] = z/2*exp(im*(theta-pi/2)) # z*sin(theta)

        @test isapprox(
            applynl(am,(x)->sin(x))[2:2:2*mmax],
            # Jacobi-Anger expansion for sin(z*sin(theta))
            [SpecialFunctions.besselj(2*m-1,z)*-im*exp(1im*(2*m-1)*theta) for m=1:mmax],
            atol = tolerance)

        @test isapprox(
            applynl(am,(x)->sin(x))[1:2:2*mmax],
            zeros(Complex{Float64},mmax),
            atol = tolerance)
    end

    @testset "applynl: x-x^3/6 for z1*cos(theta1)+z2*cos(theta2)" begin
        # test series expansion of sin(z1*cos(theta1)+z2*cos(theta2))
        z1 = 1.1
        z2 = 0.9
        theta1 = rand()
        theta2 = rand()
        N = 8
        tolerance = 1e-15

        am = zeros(Complex{Float64},N,N,1)
        am[2,1,1] = z1/2*exp(im*theta1)
        am[1,2,1] = z2/2*exp(im*theta2)
        am[1,N,1] = z2/2*exp(-im*theta2)

        am2 = applynl(am,(x)->x-x^3/6)[:,:,1]

        d = Dict(
            CartesianIndex(2,1) => (z1-(3*z1^3/4+3*z1*z2^2/2)/6)*exp(im*theta1)/2, 
            CartesianIndex(1,2) => (z2-(3*z2^3/4+3*z2*z1^2/2)/6)*exp(im*theta2)/2,
            CartesianIndex(4,1) => -z1^3/4/6*exp(im*3*theta1)/2,
            CartesianIndex(1,4) => -z2^3/4/6*exp(im*3*theta2)/2,
            CartesianIndex(2,3) => -3/4*z1*z2^2/6*exp(im*(theta1+2*theta2))/2,
            CartesianIndex(3,2) => -3/4*z1^2*z2/6*exp(im*(2*theta1+theta2))/2,
            CartesianIndex(3,N) => -3/4*z1^2*z2/6*exp(im*(2*theta1-theta2))/2,
            CartesianIndex(2,N-1) => -3/4*z1*z2^2/6*exp(im*(theta1-2*theta2))/2,
            CartesianIndex(1,N) => (z2-(3*z2^3/4+3*z2*z1^2/2)/6)*exp(-im*theta2)/2,
            CartesianIndex(1,N-2) => -z2^3/4/6*exp(-im*3*theta2)/2,
        )
        for i in CartesianIndices(am2)
            if haskey(d,i)
                @test isapprox(am2[i], d[i], atol = tolerance)
            else
                @test isapprox(am2[i], 0, atol = tolerance)
            end
        end
    end

    @testset "applynl: 1-x^2/2 for z1*cos(theta1)+z2*cos(theta2)" begin
        # test series expansion of cos(z1*cos(theta1)+z2*cos(theta2))
        z1 = 1.1
        z2 = 0.9
        theta1 = rand()
        theta2 = rand()
        N = 8
        tolerance = 1e-15

        am = zeros(Complex{Float64},N,N,1)
        am[2,1,1] = z1/2*exp(im*theta1)
        am[1,2,1] = z2/2*exp(im*theta2)
        am[1,N,1] = z2/2*exp(-im*theta2)

        am2 = applynl(am,(x)->1-x^2/2)[:,:,1]

        d = Dict(
            CartesianIndex(1, 1) => 1-(z1^2/2+z2^2/2)/2,
            CartesianIndex(1, 3) => -((z2^2/2)/2)*exp(im*2*theta2)/2,
            CartesianIndex(3, 1) => -((z1^2/2)/2)*exp(im*2*theta1)/2,
            CartesianIndex(2, 2) => -(z1*z2/2)*exp(im*(theta1+theta2))/2,
            CartesianIndex(2, N) => -(z1*z2/2)*exp(im*(theta1-theta2))/2,
            CartesianIndex(1, N-1) => (-(z2^2/2)/2)*exp(-im*2*theta2)/2,
        )
        for i in CartesianIndices(am2)
            if haskey(d,i)
                @test isapprox(am2[i], d[i], atol = tolerance)
            else
                @test isapprox(am2[i], 0, atol = tolerance)
            end
        end
    end

    @testset "applynl" begin
        out1 = ComplexF64[0.9603982266595633 + 0.0im; -8.831900994670556e-8 + 0.0im; -0.01973466311703025 + 0.0im; 6.61351077009899e-5 + 0.0im;;]
        out2 = applynl([[0, 0.2+0.0im, 0, 0];;],cos)
        @test isapprox(out1,out2)
    end

    @testset "phivectortomatrix! and its inverse" begin

        # the vector back from the array, read at the positions the index map
        # gives, which the packing must have written
        function phimatrixtovector!(phivector, phimatrix, indexmap, Nbranches)
            Nvector = length(phivector) ÷ Nbranches
            Nmatrix = prod(size(phimatrix)[1:end-1])
            for i in 1:Nbranches, j in eachindex(indexmap)
                phivector[j+(i-1)*Nvector] = phimatrix[indexmap[j]+(i-1)*Nmatrix]
            end
            return phivector
        end

        # test whether vector -> matrix -> vector gives the same result
        Nharmonics = (4,3)
        maxintermodorder = 3

        freq = JosephsonCircuits.calcfreqsrdft(Nharmonics);
        truncfreq = JosephsonCircuits.truncfreqs(freq;dc=false,odd=true,even=false,maxintermodorder=maxintermodorder)
        noconjtruncfreq = JosephsonCircuits.removeconjfreqs(truncfreq)
        conjsymdict = JosephsonCircuits.conjsym(noconjtruncfreq)
        freqindexmap, conjsourceindices, conjtargetindices = JosephsonCircuits.calcphiindices(noconjtruncfreq,conjsymdict)
        modes = noconjtruncfreq.modes
        Nt = noconjtruncfreq.Nt
        Nw = noconjtruncfreq.Nw

        Nbranches = 2
        Nfrequencies = length(freqindexmap)

        phivector = rand(Complex{Float64},Nbranches*Nfrequencies);
        phivector1 = rand(Complex{Float64},Nbranches*Nfrequencies);

        phimatrix = zeros(Complex{Float64},(Nw...,Nbranches));

        JosephsonCircuits.phivectortomatrix!(phivector,
            phimatrix,
            freqindexmap,
            conjsourceindices,
            conjtargetindices,
            Nbranches,
        )

        phimatrixtovector!(phivector1, phimatrix, freqindexmap, Nbranches)

        # isapprox(phivector,phivector1)
        @test all(phivector .== phivector1)

    end



    @testset "phivectortomatrix!"  begin
        begin
            freqindexmap = [2, 4, 6, 8, 12, 16, 27, 33]
            conjsourceindices = [16, 6]
            conjtargetindices = [21, 31]
            Nbranches = 1

            phimatrix = [0.0 + 0.0im 0.0 + 3.0im 0.0 + 0.0im 0.0 + 6.0im 0.0 - 6.0im 0.0 + 0.0im 0.0 - 3.0im; 0.0 + 1.0im 0.0 + 0.0im 0.0 + 5.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 7.0im 0.0 + 0.0im; 0.0 + 0.0im 0.0 + 4.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 8.0im; 0.0 + 2.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im; 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im 0.0 + 0.0im;;;]
            phivector = 1im.*Complex.(1:Nbranches*length(freqindexmap));

            phimatrix1 = similar(phimatrix)
            phivector1 = similar(phivector)

            JosephsonCircuits.phivectortomatrix!(phivector,
                phimatrix1,
                freqindexmap,
                conjsourceindices,
                conjtargetindices,
                Nbranches,
            )

            @test all(phimatrix .== phimatrix1)
        end

        begin
            freqindexmap = [2, 4, 6, 8, 12, 16, 27, 33]
            conjsourceindices = [16, 6]
            conjtargetindices = [21, 31]
            Nbranches = 1

            phivector = 1im.*Complex.(1:(Nbranches*length(freqindexmap)-1));
            phimatrix=zeros(Complex{Float64},5,7,1)

            @test_throws(
                DimensionMismatch("Unexpected length for phivector"),
                JosephsonCircuits.phivectortomatrix!(phivector,
                    phimatrix,
                    freqindexmap,
                    conjsourceindices,
                    conjtargetindices,
                    Nbranches,
                )
            )
        end
    end

end

@testset "a system with nothing to transform" begin
    # The batch dimension of the frequency domain array is the Josephson
    # junction count, so a linear circuit has none. FFTW plans a transform of
    # no batches and cuFFT rejects it as an invalid size, which made the
    # nonlinear solver fail on a backend and not on the host. There is
    # nothing to transform either way, so no plan is made and applying one is
    # the identity.
    empty = zeros(Complex{Float64}, 3, 0)
    td, irfftplan, rfftplan = JosephsonCircuits.plan_applynl(empty)
    @test size(td) == (5, 0)
    @test isnothing(irfftplan) && isnothing(rfftplan)
    @test JosephsonCircuits.applyifft!(td, empty, irfftplan) === td
    @test JosephsonCircuits.applyfft!(empty, td, rfftplan) === empty
    @test JosephsonCircuits.applynl!(empty, td, cos, irfftplan,
        rfftplan) === empty
    # a non-empty one still gets its plans
    full = zeros(Complex{Float64}, 3, 2)
    td2, ip2, rp2 = JosephsonCircuits.plan_applynl(full)
    @test !isnothing(ip2) && !isnothing(rp2)
    @test size(td2) == (5, 2)
end

@testset "truncfreqs: the frequency window" begin
    JC = JosephsonCircuits
    w = (2*pi*7.12e9, 2*pi*6.4e9, 2*pi*5.2e9)
    base = JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); dc = true, odd = true, even = true)
    f(m) = abs(sum(w .* m))
    # a floor removes every mode below it except the zero frequency mode
    fl = JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); dc = true, odd = true, even = true,
        w = w, frequencywindow = (2*pi*1e9, Inf))
    @test all(m -> all(==(0), m) || f(m) >= 2*pi*1e9, fl.modes)
    @test (0, 0, 0) in fl.modes
    @test length(fl.modes) < length(base.modes)
    @test all(m -> m in fl.modes, filter(m -> all(==(0), m) || f(m) >= 2*pi*1e9, base.modes))
    # a ceiling removes the modes above it
    ce = JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); dc = true, odd = true, even = true,
        w = w, frequencywindow = (0, 2*pi*40e9))
    @test all(m -> f(m) <= 2*pi*40e9, ce.modes)
    @test length(ce.modes) < length(base.modes)
    # a box is both, and without `w` the window is ignored
    box = JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); dc = true, odd = true, even = true,
        w = w, frequencywindow = (2*pi*1e9, 2*pi*40e9))
    @test Set(box.modes) == intersect(Set(fl.modes), Set(ce.modes))
    @test JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); dc = true, odd = true, even = true,
        frequencywindow = (2*pi*1e9, 2*pi*40e9)).modes == base.modes
    # the zero frequency mode still follows `dc`
    nodc = JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); dc = false, odd = true, even = true,
        w = w, frequencywindow = (2*pi*1e9, Inf))
    @test !((0, 0, 0) in nodc.modes)
    @test_throws ArgumentError JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); w = w,
        frequencywindow = (2*pi*2e9, 2*pi*1e9))
    @test_throws ArgumentError JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); w = w,
        frequencywindow = (-1.0, Inf))
    @test_throws DimensionMismatch JC.truncfreqs(JC.calcfreqsrdft((6, 4, 4)); w = w[1:2],
        frequencywindow = (2*pi*1e9, Inf))
end

@testset "signed Fourier indices of harmonic couplings" begin
    JC = JosephsonCircuits
    # the positions read from the axes of the grid against those of its
    # enumerated modes, on grids with an even first dimension (a real
    # Nyquist coordinate) and with a single mode on an axis
    for full in (JC.calcfreqsrdft((3,)), JC.calcfreqsdft((3, 2)),
            JC.calcfreqs((3, 2), (4, 4), (6, 4)), JC.calcfreqsrdft((2, 1, 0)))
        grid = JC.fullmodeaxes(full)
        positions = Dict(mode => i for (i, mode) in enumerate(full.modes))
        probes = Iterators.product((-(n + 1):(n + 1) for n in full.Nw)...)
        @test all(m -> JC.modeposition(grid, m) == get(positions, m, 0), probes)
        retained = JC.removeconjfreqs(JC.truncfreqs(full; dc = true, even = false))
        differences = JC.ModeDifferences(retained.modes)
        @test hbconjmatind(retained) == hbconjmatind(full, retained)
        for alias in (false, true)
            @test JC.differenceindices(grid, full.Nt, differences, alias) ==
                JC.hbmatindices(full, differences; alias)
        end
        # the same positions computed entry by entry, and as the matrix
        # an assembly of every pair reads
        sums = JC.FourierPairMap(retained, true)
        @test sums == hbconjmatind(full, retained)
        @test JC.FourierPairMap(retained, false) ==
            JC.hbmatindices(full, differences; alias = true)
        @test JC.denseindices(sums) == hbconjmatind(full, retained)
    end
end
