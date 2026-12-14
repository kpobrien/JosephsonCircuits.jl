using JosephsonCircuits
using LinearAlgebra
using Test
import StaticArrays
isdefined(Main, :flatapprox) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

@testset verbose=true "network connection" begin

    # one network
    @testset "intraconnectS errors" begin
        begin
            Sa = Complex{Float64}[1 2;3 4]
            Ca = Complex{Float64}[1 2;3 4]

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,0,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,Ca,0,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,1,0)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,Ca,1,0)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,3,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,Ca,3,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,1,3)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,Ca,1,3)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,1,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.intraconnectS(Sa,Ca,1,1)
            )

        end

        begin
            Sa = Complex{Float64}[1 2 3;4 5 6]
            Ca = Complex{Float64}[1 2 3;4 5 6]

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS(Sa,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS(Sa,Ca,1,2)
            )
        end

        begin
            Sa = Complex{Float64}[1 2;3 4]
            Ca = Complex{Float64}[1 2 3;4 5 6;7 8 9]

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS(Sa,Ca,1,2)
            )
        end

        # one network, in place
        begin
            Sa = rand(Complex{Float64},3,3)
            Ca = rand(Complex{Float64},3,3)
            Sout = zeros(Complex{Float64},2,2)
            Cout = zeros(Complex{Float64},2,2)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Sa,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Cout,Sa,Ca,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},4,4)
            Ca = rand(Complex{Float64},4,4)
            Sout = zeros(Complex{Float64},2,2)
            Cout = zeros(Complex{Float64},3,3)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Cout,Sa,Ca,1,2)
            )
        end
    end

    @testset "intraconnectS! errors" begin
        begin
            Sa = rand(Complex{Float64},4,4)
            Ca = rand(Complex{Float64},4,4)
            Sout = zeros(Complex{Float64},2,2,1)
            Cout = zeros(Complex{Float64},2,2,1)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Sa,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Cout,Sa,Ca,1,2)
            )

        end

        begin
            Sa = rand(Complex{Float64},4)
            Ca = rand(Complex{Float64},4)
            Sout = zeros(Complex{Float64},2)
            Cout = zeros(Complex{Float64},2)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Sa,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Cout,Sa,Ca,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},4,4)
            Ca = rand(Complex{Float64},4,4)
            Sout = zeros(Complex{Float64},2,3)
            Cout = zeros(Complex{Float64},2,3)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Sa,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Cout,Sa,Ca,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},3,3,3)
            Ca = rand(Complex{Float64},3,3,3)
            Sout = zeros(Complex{Float64},1,1,4)
            Cout = zeros(Complex{Float64},1,1,4)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Sa,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.intraconnectS!(Sout,Cout,Sa,Ca,1,2)
            )
        end
    end

    # two networks
    @testset "interconnectS errors" begin
        begin
            Sa = Complex{Float64}[1 2;3 4]
            Ca = Complex{Float64}[1 2;3 4]
            Sb = Complex{Float64}[5 6;7 8]
            Cb = Complex{Float64}[5 6;7 8]

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,0,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,0,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,1,0)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,1,0)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,3,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,3,1)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,1,3)
            )

            @test_throws(
                ArgumentError,
                JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,1,3)
            )
        end

        begin
            Sa = Complex{Float64}[1 2 3;4 5 6]
            Ca = Complex{Float64}[1 2 3;4 5 6]
            Sb = Complex{Float64}[5 6;7 8]
            Cb = Complex{Float64}[5 6;7 8]

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS(Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,1,2)
            )
        end

        begin
            Sa = Complex{Float64}[1 2;4 5]
            Ca = Complex{Float64}[1 2;4 5]
            Sb = Complex{Float64}[5 6 7;8 9 10]
            Cb = Complex{Float64}[5 6 7;8 9 10]

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS(Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,1,2)
            )
        end
    end

    # two networks, in place
    @testset "interconnectS! errors" begin
        begin
            Sa = rand(Complex{Float64},3,3)
            Ca = rand(Complex{Float64},3,3)
            Sb = rand(Complex{Float64},3,3)
            Cb = rand(Complex{Float64},3,3)
            Sout = zeros(Complex{Float64},2,2)
            Cout = zeros(Complex{Float64},2,2)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )

        end

        begin
            Sa = rand(Complex{Float64},3,3)
            Ca = rand(Complex{Float64},3,3)
            Sb = rand(Complex{Float64},3,3,1)
            Cb = rand(Complex{Float64},3,3,1)
            Sout = zeros(Complex{Float64},4,4)
            Cout = zeros(Complex{Float64},4,4)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )

        end

        begin
            Sa = rand(Complex{Float64},4,4)
            Ca = rand(Complex{Float64},4,4)
            Sb = rand(Complex{Float64},4,4)
            Cb = rand(Complex{Float64},4,4)
            Sout = zeros(Complex{Float64},6,6,1)
            Cout = zeros(Complex{Float64},6,6,1)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},4)
            Ca = rand(Complex{Float64},4)
            Sb = rand(Complex{Float64},4)
            Cb = rand(Complex{Float64},4)
            Sout = zeros(Complex{Float64},6)
            Cout = zeros(Complex{Float64},6)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},4,4)
            Ca = rand(Complex{Float64},4,4)
            Sb = rand(Complex{Float64},4,4)
            Cb = rand(Complex{Float64},4,4)
            Sout = zeros(Complex{Float64},6,7)
            Cout = zeros(Complex{Float64},6,7)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},3,3,3)
            Ca = rand(Complex{Float64},3,3,3)
            Sb = rand(Complex{Float64},3,3,3)
            Cb = rand(Complex{Float64},3,3,3)
            Sout = zeros(Complex{Float64},4,4,4)
            Cout = zeros(Complex{Float64},4,4,4)

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Sa,Sb,1,2)
            )

            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},3,3,3)
            Ca = rand(Complex{Float64},4,4,3)
            Sb = rand(Complex{Float64},3,3,3)
            Cb = rand(Complex{Float64},3,3,3)
            Sout = zeros(Complex{Float64},4,4,3)
            Cout = zeros(Complex{Float64},4,4,3)
            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},3,3,3)
            Ca = rand(Complex{Float64},3,3,3)
            Sb = rand(Complex{Float64},3,3,3)
            Cb = rand(Complex{Float64},4,4,3)
            Sout = zeros(Complex{Float64},4,4,3)
            Cout = zeros(Complex{Float64},4,4,3)
            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )
        end

        begin
            Sa = rand(Complex{Float64},3,3,3)
            Ca = rand(Complex{Float64},3,3,3)
            Sb = rand(Complex{Float64},3,3,3)
            Cb = rand(Complex{Float64},3,3,3)
            Sout = zeros(Complex{Float64},4,4,3)
            Cout = zeros(Complex{Float64},3,3,3)
            @test_throws(
                DimensionMismatch,
                JosephsonCircuits.interconnectS!(Sout,Cout,Sa,Sb,Ca,Cb,1,2)
            )
        end

    end

    # check for consistency between the one and two network functions
    @testset "interconnectS, intraconnectS consistency" begin

        begin
            Sa = rand(Complex{Float64},3,3,3)
            Ca = rand(Complex{Float64},3,3,3)
            Sb = rand(Complex{Float64},3,3,3)
            Cb = rand(Complex{Float64},3,3,3)
            Sboth = zeros(Complex{Float64},6,6,3)
            Sboth[1:size(Sa,1),1:size(Sa,1),:,:] .= Sa
            Sboth[size(Sa,1)+1:end,size(Sa,1)+1:end,:,:] .= Sb
            Cboth = zeros(Complex{Float64},6,6,3)
            Cboth[1:size(Ca,1),1:size(Ca,1),:,:] .= Ca
            Cboth[size(Ca,1)+1:end,size(Ca,1)+1:end,:,:] .= Cb

            # test
            Sout1 = JosephsonCircuits.intraconnectS(Sboth,1,2+size(Sa,1))
            Sout2 = JosephsonCircuits.interconnectS(Sa,Sb,1,2)
            Sout3, Cout3 = JosephsonCircuits.intraconnectS(Sboth,Cboth,1,2+size(Sa,1))
            Sout4, Cout4 = JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,1,2)
            @test flatapprox(Sout1,Sout2)
            @test flatapprox(Sout2,Sout3)
            @test flatapprox(Sout3,Sout4)
            @test flatapprox(Cout3,Cout4)

            # test with nbatches=1
            Sout1 = JosephsonCircuits.intraconnectS(Sboth,1,2+size(Sa,1);nbatches=1)
            Sout2 = JosephsonCircuits.interconnectS(Sa,Sb,1,2;nbatches=1)
            Sout3, Cout3 = JosephsonCircuits.intraconnectS(Sboth,Cboth,1,2+size(Sa,1);nbatches=1)
            Sout4, Cout4 = JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,1,2;nbatches=1)
            @test flatapprox(Sout1,Sout2)
            @test flatapprox(Sout2,Sout3)
            @test flatapprox(Sout3,Sout4)
            @test flatapprox(Cout3,Cout4)

            # test with nbatches=2
            Sout1 = JosephsonCircuits.intraconnectS(Sboth,1,2+size(Sa,1);nbatches=2)
            Sout2 = JosephsonCircuits.interconnectS(Sa,Sb,1,2;nbatches=2)
            Sout3, Cout3 = JosephsonCircuits.intraconnectS(Sboth,Cboth,1,2+size(Sa,1);nbatches=2)
            Sout4, Cout4 = JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,1,2;nbatches=2)
            @test flatapprox(Sout1,Sout2)
            @test flatapprox(Sout2,Sout3)
            @test flatapprox(Sout3,Sout4)
            @test flatapprox(Cout3,Cout4)

            # the in place connections with noise return both outputs
            Sout5, Cout5 = similar(Sout4), similar(Cout4)
            @test JosephsonCircuits.interconnectS!(Sout5,Cout5,Sa,Sb,Ca,Cb,1,2) == (Sout5,Cout5)
            @test flatapprox(Cout5,Cout4)
        end

        begin
            # test a bunch of matrix sizes and port numbers
            for m in 1:3
                for n in 1:3
                    Sa = rand(Complex{Float64},m,m)
                    Ca = rand(Complex{Float64},m,m)
                    Sb = rand(Complex{Float64},n,n)
                    Cb = rand(Complex{Float64},n,n)
                    Sboth = zeros(Complex{Float64},m+n,m+n)
                    Sboth[1:size(Sa,1),1:size(Sa,1),:,:] .= Sa
                    Sboth[size(Sa,1)+1:end,size(Sa,1)+1:end,:,:] .= Sb
                    Cboth = zeros(Complex{Float64},m+n,m+n)
                    Cboth[1:size(Ca,1),1:size(Ca,1),:,:] .= Ca
                    Cboth[size(Ca,1)+1:end,size(Ca,1)+1:end,:,:] .= Cb

                    for k in 1:m
                        for l in 1:n
                            Sout1 = JosephsonCircuits.intraconnectS(Sboth,k,l+size(Sa,1))
                            Sout2 = JosephsonCircuits.interconnectS(Sa,Sb,k,l)
                            Sout3, Cout3 = JosephsonCircuits.intraconnectS(Sboth,Cboth,k,l+size(Sa,1))
                            Sout4, Cout4 = JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,k,l)
                            @test isapprox(Sout1,Sout2)
                            @test isapprox(Sout2,Sout3)
                            @test isapprox(Sout3,Sout4)
                            @test isapprox(Cout3,Cout4)
                        end
                    end
                end
            end
        end

        begin
            Sa = rand(Complex{Float64},3,3)
            Ca = rand(Complex{Float64},3,3)
            Sb = rand(Complex{Float64},3,3)
            Cb = rand(Complex{Float64},3,3)
            Sboth = zeros(Complex{Float64},6,6)
            Sboth[1:size(Sa,1),1:size(Sa,1),:,:] .= Sa
            Sboth[size(Sa,1)+1:end,size(Sa,1)+1:end,:,:] .= Sb
            Cboth = zeros(Complex{Float64},6,6)
            Cboth[1:size(Ca,1),1:size(Ca,1),:,:] .= Ca
            Cboth[size(Ca,1)+1:end,size(Ca,1)+1:end,:,:] .= Cb

            # convert to MMatrix
            Sa = StaticArrays.MMatrix{size(Sa,1),size(Sa,2)}(Sa)
            Ca = StaticArrays.MMatrix{size(Ca,1),size(Ca,2)}(Ca)
            Sb = StaticArrays.MMatrix{size(Sb,1),size(Sb,2)}(Sb)
            Cb = StaticArrays.MMatrix{size(Cb,1),size(Cb,2)}(Cb)
            Sboth = StaticArrays.MMatrix{size(Sboth,1),size(Sboth,2)}(Sboth)
            Cboth = StaticArrays.MMatrix{size(Cboth,1),size(Cboth,2)}(Cboth)

            Sout1 = JosephsonCircuits.intraconnectS(Sboth,2,1+size(Sa,1))
            Sout2 = JosephsonCircuits.interconnectS(Sa,Sb,2,1)
            Sout3, Cout3 = JosephsonCircuits.intraconnectS(Sboth,Cboth,2,1+size(Sa,1))
            Sout4, Cout4 = JosephsonCircuits.interconnectS(Sa,Sb,Ca,Cb,2,1)
            @test isapprox(Sout1,Sout2)
            @test isapprox(Sout2,Sout3)
            @test isapprox(Sout3,Sout4)
            @test isapprox(Cout3,Cout4)
        end

        # a real and a complex network connect with noise into complex
        # outputs as they do both stored complex
        Sa, Sb = rand(Float64, 2, 2, 3), rand(Complex{Float64}, 2, 2, 3)
        Ca, Cb = rand(Float64, 2, 2, 3), rand(Complex{Float64}, 2, 2, 3)
        Sout = zeros(Complex{Float64}, 2, 2, 3)
        Cout = zeros(Complex{Float64}, 2, 2, 3)
        JosephsonCircuits.interconnectS!(Sout, Cout, Sa, Sb, Ca, Cb, 2, 1)
        Sref, Cref = JosephsonCircuits.interconnectS(complex(Sa), Sb,
            complex(Ca), Cb, 2, 1)
        @test flatapprox(Sout, Sref) && flatapprox(Cout, Cref)
    end

    @testset "cascadeS" begin
        # two two-ports in cascade: the wave between them bounces between
        # the output of the first and the input of the second, so each
        # entry carries the factor 1/(1 - Sa22*Sb11)
        function cascade2(a, b)
            d = 1 - a[2,2]*b[1,1]
            return [a[1,1] + a[1,2]*b[1,1]*a[2,1]/d a[1,2]*b[1,2]/d;
                a[2,1]*b[2,1]/d b[2,2] + b[2,1]*a[2,2]*b[1,2]/d]
        end
        # arrays of matrices, a real and a complex one, whose cascade is
        # complex
        Sa = rand(Float64, 2, 2, 3)
        Sb = rand(Complex{Float64}, 2, 2, 3)
        S = JosephsonCircuits.cascadeS(Sa, Sb)
        @test flatapprox(S, stack(cascade2(Sa[:, :, i], Sb[:, :, i]) for i in 1:3))
        # arrays with different numbers of frequencies
        @test_throws DimensionMismatch JosephsonCircuits.cascadeS(
            rand(2, 2, 3), rand(Complex{Float64}, 2, 2, 5))
        @test_throws DimensionMismatch JosephsonCircuits.cascadeS(
            rand(2, 2, 5), rand(Complex{Float64}, 2, 2, 3))
    end

    # one network
    @testset "intraconnectSports errors" begin
        portsa = [(:S1,1),(:S1,2)]
        @test_throws(
            ArgumentError,
            JosephsonCircuits.intraconnectSports(portsa,0,1)
        )

        @test_throws(
            ArgumentError,
            JosephsonCircuits.intraconnectSports(portsa,1,0)
        )

        @test_throws(
            ArgumentError,
            JosephsonCircuits.intraconnectSports(portsa,3,1)
        )

        @test_throws(
            ArgumentError,
            JosephsonCircuits.intraconnectSports(portsa,1,3)
        )

        @test_throws(
            ArgumentError,
            JosephsonCircuits.intraconnectSports(portsa,1,1)
        )
    end

    # two networks
    @testset "interconnectSports errors" begin
        portsa = [(:S1,1),(:S1,2)]
        portsb = [(:S2,1),(:S2,2)]
        @test_throws(
            ArgumentError,
            JosephsonCircuits.interconnectSports(portsa,portsb,0,1)
        )

        @test_throws(
            ArgumentError,
            JosephsonCircuits.interconnectSports(portsa,portsb,1,0)
        )

        @test_throws(
            ArgumentError,
            JosephsonCircuits.interconnectSports(portsa,portsb,3,1)
        )

        @test_throws(
            ArgumentError,
            JosephsonCircuits.interconnectSports(portsa,portsb,1,3)
        )
    end

    @testset "find_duplicate_connections" begin
        @test isequal(
                JosephsonCircuits.find_duplicate_connections([(:S1,:S2,1,1),(:S1,:S2,1,1)]),
                [((:S2, 1), 2),((:S1, 1), 2)],
            )
    end

    @testset "connectS with list of connections" begin
        # define an open
        Sopen = ones(Complex{Float64},1,1)

        # and a short
        Sshort = -ones(Complex{Float64},1,1)

        # and a match
        Smatch = zeros(Complex{Float64},1,1)

        # a splitter
        Ssplitter = Complex{Float64}[-1/3 2/3 2/3;2/3 -1/3 2/3;2/3 2/3 -1/3]

        S1 = rand(Complex{Float64},3,3)
        S2 = rand(Complex{Float64},2,2)

        # with strings
        networks = [("S1",S1),("S2",S2),("S3",Ssplitter),("S4",Sopen)]
        connections = [("S1","S1",1,2),("S1","S2",3,1),("S3","S2",2,2),("S3","S4",3,1)]
        Sout1, ports = JosephsonCircuits.connectS(networks,connections)

        Sout2 = begin
            S = JosephsonCircuits.interconnectS(Ssplitter,Sopen,3,1)
            S = JosephsonCircuits.interconnectS(S,S2,2,2)
            S = JosephsonCircuits.interconnectS(S1,S,3,2)
            S = JosephsonCircuits.intraconnectS(S,1,2)
        end
        @test isapprox(Sout1[1],Sout2)

    end

    @testset "connectS with list of connections, many frequencies" begin
        N = 100

        # define an open
        Sopen = ones(Complex{Float64},1,1,N)

        # and a short
        Sshort = -ones(Complex{Float64},1,1,N)

        # and a match
        Smatch = zeros(Complex{Float64},1,1,N)

        # a splitter
        Ssplitter = stack([Complex{Float64}[-1/3 2/3 2/3;2/3 -1/3 2/3;2/3 2/3 -1/3] for i in 1:N])
        
        S1 = rand(Complex{Float64},3,3,N)
        S2 = rand(Complex{Float64},2,2,N)

        networks = [("S1",S1),("S2",S2),("S3",Ssplitter),("S4",Sopen)]
        connections = [("S1","S1",1,2),("S1","S2",3,1),("S3","S2",2,2),("S3","S4",3,1)]
        networkdata, ports = JosephsonCircuits.connectS(networks,connections)
        Sout1 = networkdata[1]

        Sout2 = begin
            S = JosephsonCircuits.interconnectS(Ssplitter,Sopen,3,1)
            S = JosephsonCircuits.interconnectS(S,S2,2,2)
            S = JosephsonCircuits.interconnectS(S1,S,3,2)
            S = JosephsonCircuits.intraconnectS(S,1,2)
        end

        @test flatapprox(Sout1,Sout2)

        Sout3 = JosephsonCircuits.solveS(networks,connections)

        @test flatapprox(Sout1,Sout3[1])

    end

    @testset "connectS with list of connections, small_splitters" begin
        N = 100

        port1 = rand(Complex{Float64},2,2,N)
        port2 = rand(Complex{Float64},2,2,N)
        port3 = rand(Complex{Float64},2,2,N)
        port4 = rand(Complex{Float64},2,2,N)
        port5 = rand(Complex{Float64},2,2,N)

        networks = [
            ("port1",port1),("port2",port2),("port3",port3),("port4",port4),
            ("port5",port5),
            ]

        connections = [
            [("port1", 1),("port2", 1),("port3", 1),("port4", 1),("port5", 1)],
        ]

        out1 = JosephsonCircuits.connectS(networks, connections;
            small_splitters=false);

        out2 = JosephsonCircuits.connectS(networks, connections;
            small_splitters=true);
        @test isapprox(out1[1],out2[1])

        # test solveS
        out3 = JosephsonCircuits.solveS(networks, connections;
            small_splitters=false,
            factorization=JosephsonCircuits.LUFactorization())
        @test flatapprox(out1[1][1],out3[1])

        out4 = JosephsonCircuits.solveS(networks, connections;
            small_splitters=false,
            factorization=JosephsonCircuits.KLUFactorization())
        @test flatapprox(out1[1][1],out4[1])

        out5 = JosephsonCircuits.solveS(networks, connections;
            small_splitters=true,
            factorization=JosephsonCircuits.LUFactorization())
        @test flatapprox(out1[1][1],out5[1])

        out6 = JosephsonCircuits.solveS(networks, connections;
            small_splitters=true,
            factorization=JosephsonCircuits.KLUFactorization())
        @test flatapprox(out1[1][1],out6[1])

        # test the noise case, with the networks scaled to be passive, as
        # networks given without noise covariances must be
        passive = [(name, S ./ 4) for (name, S) in networks]
        out7 = JosephsonCircuits.connectS(passive, connections;
            noise = true);
        out8 = JosephsonCircuits.solveS(passive, connections;
            noise = true);
        @test flatapprox(out7[1][1],out8[1])
        @test flatapprox(out7[2][1],out8[2])
    end

    @testset "connectS_initialize errors" begin

        begin
            networks = [("S1",Complex{Float64}[0.0 1.0;1.0 0.0]),("S2",Complex{Float64}[0.5 0.5;0.5 0.5])];
            connections = [("S3","S2",1,2)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        begin
            networks = [("S1",Complex{Float64}[0.0 1.0;1.0 0.0]),("S2",Complex{Float64}[0.5 0.5;0.5 0.5])];
            connections = [("S1","S3",1,2)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        begin
            networks = [("S1",Complex{Float64}[0.0 1.0 1.0;1.0 0.0 0.0]),("S2",Complex{Float64}[0.5 0.5;0.5 0.5])];
            connections = [("S1","S2",1,2)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        begin
            networks = [(:S1,Complex{Float64}[0.0 1.0;1.0 0.0]),(:S2,Complex{Float64}[0.5 0.5;0.5 0.5]),(:S1,Complex{Float64}[0.0 1.0;1.0 0.0])];
            connections = [(:S1,:S2,1,2)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        begin
            networks = [(:S1,Complex{Float64}[0.0 1.0;1.0 0.0],[(:S1,1),(:S1,2)]),(:S2,Complex{Float64}[0.5 0.5;0.5 0.5],[(:S2,1),(:S2,2)]),(:S3,Complex{Float64}[0.0 1.0;1.0 0.0],[(:S3,1),(:S3,2)])];
            connections = [(:S1,:S2,1,2),(:S1,:S3,1,2)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        begin
            networks = [(:S1,Complex{Float64}[0.0 1.0;1.0 0.0;;;0.0 1.0;1.0 0.0]),(:S2,Complex{Float64}[0.5 0.5;0.5 0.5]),(:S1,Complex{Float64}[0.0 1.0;1.0 0.0])];
            connections = [(:S1,:S2,1,2)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        begin
            networks = [(:S1,[0 1;1 0]),(:S2,[0.5 0.5;0.5 0.5])];
            connections = [(:S1,:S2,1,2)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        begin
            networks = [(:S1,Complex{Float64}[0.0 1.0;1.0 0.0]),(:S2,Complex{Float64}[0.5 0.5;0.5 0.5],[(:S3,5),(:S3,5)])];
            connections = [(:S1,:S3,1,5)];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.connectS_initialize(networks,connections)
            )
        end

        # a network given port names has one for each of its ports
        S = Complex{Float64}[0.0 1.0;1.0 0.0]
        for names in ([("S1",1),("S1",2),("S1",3)], [("S1",1)])
            networks = [("S1",S,names),("S2",S)]
            @test_throws ArgumentError JosephsonCircuits.connectS(networks,[("S1","S2",1,2)])
            @test_throws ArgumentError JosephsonCircuits.solveS(networks,[("S1","S2",1,2)])
        end

    end

    @testset "add_splitters errors" begin
        begin
            networks = [JosephsonCircuits.PassiveNetwork(:S1,Complex{Float64}[0.0 1.0;1.0 0.0],[(:S1,1),(:S1,2)]),JosephsonCircuits.PassiveNetwork(:S2,Complex{Float64}[0.5 0.5;0.5 0.5],[(:S2,1),(:S2,2)])];
            connections = [[(:S1,1)]];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.add_splitters(networks,connections)
            )
        end

        begin
            networks = [JosephsonCircuits.PassiveNetwork(:S1,Complex{Float64}[0.0 1.0 0.0;1.0 0.0 0.0],[(:S1,1),(:S1,2)]),JosephsonCircuits.PassiveNetwork(:S2,Complex{Float64}[0.5 0.5;0.5 0.5],[(:S2,1),(:S2,2)])];
            connections = [[(:S1,1),(:S2,2)]];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.add_splitters(networks,connections)
            )
        end

        begin
            networks = [JosephsonCircuits.PassiveNetwork(:S1,Complex{Float64}[0.0 1.0;1.0 0.0;;;0.0 1.0;1.0 0.0],[(:S1,1),(:S1,2)]),JosephsonCircuits.PassiveNetwork(:S2,Complex{Float64}[0.5 0.5;0.5 0.5;;;],[(:S2,1),(:S2,2)])];
            connections = [[(:S1,1),(:S2,2)]];
            @test_throws(
                ArgumentError,
                JosephsonCircuits.add_splitters(networks,connections)
            )
        end

    end

    @testset "connectS solveS comparison" begin

        networks =[("S1",rand(Complex{Float64},4,4,10)),("S2",rand(Complex{Float64},3,3,10))];
        connections = [[("S1",1),("S1",2),("S1",3)],[("S1",4),("S2",2)]];
        out1 = JosephsonCircuits.connectS(networks,connections)
        out2 = JosephsonCircuits.solveS(networks,connections)
        @test flatapprox(out1[1][1],out2[1])

        # integer network names give the splitters of junctions integer
        # names; the result is that of the same networks named by strings
        S = [rand(Complex{Float64},2,2,3), rand(Complex{Float64},2,2,3),
            rand(Complex{Float64},1,1,3)]
        out3 = JosephsonCircuits.connectS([(i,S[i]) for i in 1:3],
            [[(1,2),(2,1),(3,1)]])
        out4 = JosephsonCircuits.solveS([(i,S[i]) for i in 1:3],
            [[(1,2),(2,1),(3,1)]])
        out5 = JosephsonCircuits.connectS([("$i",S[i]) for i in 1:3],
            [[("1",2),("2",1),("3",1)]])
        @test flatapprox(out3.S[1],out5.S[1])
        @test flatapprox(out4.S,out5.S[1])

        # and names which the ports of another network use are left to
        # them: the splitter after the network names 1 to 3 is not named 4
        networks = [(1, S[1], [(4, 1), (4, 2)]), (2, S[2]), (3, S[3])]
        out6 = JosephsonCircuits.connectS(networks, [[(4, 2), (2, 1), (3, 1)]])
        out7 = JosephsonCircuits.solveS(networks, [[(4, 2), (2, 1), (3, 1)]])
        @test flatapprox(out6.S[1], out5.S[1])
        @test flatapprox(out7.S, out5.S[1])
    end

    @testset "connectS and solveS take the same arrays" begin
        # the connections of keyed arrays and of their noise, which solveS
        # takes, against solveS of the arrays of their values; the networks
        # are passive, as networks given without noise covariances must be
        keyed(n) = JosephsonCircuits.AxisKeys.KeyedArray(rand(Complex{Float64}, n, n, 3) ./ (2n);
            out = 1:n, in = 1:n, f = [1.0, 2.0, 3.0])
        connections = [[("A", 2), ("B", 1)], [("A", 1), ("A", 3)]]
        networks = [("A", keyed(4)), ("B", keyed(2))]
        c = JosephsonCircuits.connectS(networks, connections; noise = true)
        s = JosephsonCircuits.solveS([(name, Array(K)) for (name, K) in networks],
            connections; noise = true)
        order = [findfirst(==(port), only(c.ports)) for port in s.ports]
        @test flatapprox(only(c.S)[order, order, :], s.S)
        @test flatapprox(only(c.C)[order, order, :], s.C)

        # a covariance of another array type than its scattering
        # parameters, a real one for complex ones, is taken as theirs, and
        # a complex one for real ones is refused
        S = Complex{Float64}[0.0 0.5; 0.5 0.0]
        C = [0.375 0.0; 0.0 0.375]
        connections = [[("A", 2), ("B", 1)]]
        reference = JosephsonCircuits.solveS([("A", S, complex(C)), ("B", S)],
            connections; noise = true)
        @test only(JosephsonCircuits.connectS([("A", S, C), ("B", S)], connections;
            noise = true).C) ≈ reference.C
        @test_throws ArgumentError JosephsonCircuits.givencovariance(("A", real(S), complex(C)))

        # a network of numbers which are not bits types, with no connection
        # to solve, is its own result, as connectS gives it
        a = BigFloat[0 1; 1 0]
        none = Tuple{Symbol,Symbol,Int,Int}[]
        @test JosephsonCircuits.solveS([(:a, a)], none).S ==
            only(JosephsonCircuits.connectS([(:a, a)], none).S) == a

        # an array of an abstract element type is held by its values: an
        # amplifier of gain three in a Matrix{Real} is refused as in a
        # Matrix{Float64}, and a through gives the Float64 one's result
        for solve in (JosephsonCircuits.connectS, JosephsonCircuits.solveS)
            joined = [[("a", 2), ("t", 1)]]
            @test_throws ArgumentError solve([("a", Real[0 3; 1 0]),
                ("t", Real[0 1; 1 0])], joined; noise = true)
            r = solve([("a", Real[0 1; 1 0]), ("t", Real[0 1; 1 0])], joined;
                noise = true)
            f = solve([("a", [0.0 1; 1 0]), ("t", [0.0 1; 1 0])], joined;
                noise = true)
            @test r.S == f.S && r.C == f.C
        end
        # and the products of a small integer type do not overflow
        @test JosephsonCircuits.calcCnoise(Int8[0 15; 15 0]) ==
            JosephsonCircuits.calcCnoise([0.0 15; 15 0])

        # exact numbers are held passive by their values, as floating
        # point ones are: an amplifier of gain three is refused without its
        # noise, and the exact through gives the floating point one's
        # covariance
        through = [0 1; 1 0]
        @test_throws ArgumentError JosephsonCircuits.connectS([("amp", [0 3; 1 0]), ("t", through)],
            [[("amp", 2), ("t", 1)]]; noise = true)
        @test only(JosephsonCircuits.connectS([("a", [0 1; 1 0]), ("t", through)],
            [[("a", 2), ("t", 1)]]; noise = true).C) == only(JosephsonCircuits.connectS(
            [("a", Float64[0 1; 1 0]), ("t", Float64.(through))], [[("a", 2), ("t", 1)]]; noise = true).C)
        # and a match emits the vacuum, half a quantum in each port, held in
        # a type which has halves
        for solve in (JosephsonCircuits.connectS, JosephsonCircuits.solveS)
            C = solve([("m", [0 0; 0 0]), ("t", through)],
                [[("m", 2), ("t", 1)]]; noise = true).C
            @test (solve === JosephsonCircuits.solveS ? C : only(C)) == [1 0; 0 1]//2
        end
        for T in (Int, Rational{Int})
            @test JosephsonCircuits.PassiveNetwork("m", T[0 0; 0 0];
                noise = true).noise_covariances == [1 0; 0 1]//2
        end
        # an integer amplifier whose products overflow, to a covariance which
        # would pass for a passive one, is refused as the Float64 one is, its
        # covariance formed where it cannot overflow
        g = 2^32 - 1
        @test (1 - g*g) > 0
        for solve in (JosephsonCircuits.connectS, JosephsonCircuits.solveS)
            @test_throws ArgumentError solve([("amp", [0 g; g 0]), ("t", through)],
                [[("amp", 2), ("t", 1)]]; noise = true)
        end
    end

    @testset "connectS! solveS! in-place updates" begin
        S1 = rand(Complex{Float64},4,4,10)
        S2 = rand(Complex{Float64},3,3,10)
        networks =[("S1",S1),("S2",S2)];
        connections = [[("S1",1),("S1",2),("S1",3)],[("S1",4),("S2",2)]];
        init1 = JosephsonCircuits.connectS_initialize(networks,connections)
        init2 = JosephsonCircuits.solveS_initialize(networks,connections)

        S1a = JosephsonCircuits.connectS!(init1...)[1][1]
        S2a = copy(JosephsonCircuits.solveS!(init2...)[1])
        @test flatapprox(S1a,S2a)

        # update the S1 scattering matrix. check that the two solvers give
        # the same results and that it's different from the initial solution
        S1 .= rand(Complex{Float64},4,4,10)
        S1b = JosephsonCircuits.connectS!(init1...)[1][1]
        S2b = copy(JosephsonCircuits.solveS!(init2...)[1])
        @test flatapprox(S1b,S2b)
        @test !flatapprox(S1a,S1b)
        @test !flatapprox(S2a,S2b)

        # with noise, the passive covariances (I - S*S')/2 of networks given
        # without covariances follow the update: the result is the passive
        # covariance of the connected network
        passive(n) = stack([0.8 .* (X ./ opnorm(X)) for X in
            [randn(Complex{Float64}, n, n) for f in 1:10]])
        networks = [("A", passive(4)), ("B", passive(3))]
        connections = [[("A", 4), ("B", 2)]]
        init1 = JosephsonCircuits.connectS_initialize(networks, connections)
        init2 = JosephsonCircuits.solveS_initialize(networks, connections;
            noise = true)
        JosephsonCircuits.connectS!(init1...; noise = true)
        JosephsonCircuits.solveS!(init2...)
        networks[1][2] .= passive(4)
        c = JosephsonCircuits.connectS!(init1...; noise = true)
        s = JosephsonCircuits.solveS!(init2...)
        for f in 1:10
            Sc, Cc = c.S[1][:, :, f], c.C[1][:, :, f]
            @test isapprox(Cc, (I - Sc*Sc')/2; atol = 1e-14)
            Ss, Cs = s.S[:, :, f], s.C[:, :, f]
            @test isapprox(Cs, (I - Ss*Ss')/2; atol = 1e-13)
        end
    end

    @testset "connectS! and solveS! hold their networks as the one-shot calls do" begin
        # the reusable calls take the networks' values as connectS and
        # solveS do, at every call: a reflection of gain two in a
        # Matrix{Real} is refused, given to the plan or in place of the
        # arrays of a plan made for floating point ones, and an integer
        # match emits the vacuum, half a quantum
        none = Tuple{String,String,Int,Int}[]
        gain, match = Real[2.0;;], Int[0;;]
        init = JosephsonCircuits.connectS_initialize([("s", gain)], none)
        @test_throws ArgumentError JosephsonCircuits.connectS!(init...; noise = true)
        init = JosephsonCircuits.connectS_initialize([("s", match)], none)
        @test only(JosephsonCircuits.connectS!(init...; noise = true).C) == [0.5;;]
        plan = first(JosephsonCircuits.connectS_initialize([("s", zeros(1, 1))], none))
        @test_throws ArgumentError JosephsonCircuits.connectS!(plan, [gain],
            [Matrix{Real}(undef, 0, 0)]; noise = true)
        @test only(JosephsonCircuits.connectS!(plan, [match],
            [Matrix{Int}(undef, 0, 0)]; noise = true).C) == [0.5;;]
        init = JosephsonCircuits.solveS_initialize([("s", zeros(1, 1))], none;
            noise = true)
        k = length(init) - 6
        @test_throws ArgumentError JosephsonCircuits.solveS!(
            Base.setindex(init, [gain], k)...)
        @test JosephsonCircuits.solveS!(Base.setindex(init, [match], k)...).C == [0.5;;]
        # the plan of solveS holds the arrays it was given, whatever their
        # type, so an update in place is seen: a reflection set to two is
        # refused, and one set back to a match is solved
        for S in (Real[0.0;;], Int[0;;])
            init = JosephsonCircuits.solveS_initialize([("s", S)], none; noise = true)
            S[1] = 2
            @test_throws ArgumentError JosephsonCircuits.solveS!(init...)
            S[1] = 0
            @test JosephsonCircuits.solveS!(init...).C == [0.5;;]
        end
        # a network given in place of the arrays of a single precision plan
        # is held passive in its own precision, as solveS holds it: a gain
        # of 1 + 1e-8 is refused at zero tolerance
        g = [1.0 + 1e-8;;]
        init = JosephsonCircuits.solveS_initialize([("s", Float32[0;;])], none;
            noise = true)
        @test_throws ArgumentError JosephsonCircuits.solveS([("s", g)], none;
            noise = true, atol = 0)
        @test_throws ArgumentError JosephsonCircuits.solveS!(
            Base.setindex(init, [g], k)...; atol = 0)

        # the default tolerance is that of the values: a lossless
        # reflection whose abs2 rounds above one is accepted in a
        # Matrix{Number} as in a Matrix{ComplexF64}, with the same
        # covariance, and an explicit zero tolerance accepts its rounding
        # too, the pivot floor of each port's scale (see psdcholesky!)
        z = cis(0.08)
        @test abs2(z) > 1
        for solve in (JosephsonCircuits.connectS, JosephsonCircuits.solveS)
            r = solve([("s", fill(z, 1, 1))], none; noise = true).C
            @test solve([("s", Number[z;;])], none; noise = true).C == r
            @test solve([("s", Number[z;;])], none; noise = true, atol = 0).C == r
        end
        init = JosephsonCircuits.connectS_initialize([("s", Number[z;;])], none)
        @test only(JosephsonCircuits.connectS!(init...; noise = true).C) ≈ [0.0;;] atol = 1e-15
    end

    @testset "connectS's networks of several sets, and its plan" begin
        # two sets of joined networks, one of two networks joined twice and
        # one of a network joined to itself and another, and a network no
        # connection touches: connectS gives one network for each, the
        # untouched one as it was given, and solveS the blocks of each
        passive(n) = stack([0.8 .* (X ./ opnorm(X)) for X in
            [randn(Complex{Float64}, n, n) for f in 1:3]])
        networks = [("A", passive(3)), ("B", passive(2)), ("D", passive(2)),
            ("E", passive(4)), ("F", passive(2))]
        connections = [[("A", 2), ("B", 1)], [("A", 3), ("B", 2)],
            [("E", 1), ("E", 2)], [("E", 3), ("F", 1)]]
        c = JosephsonCircuits.connectS(networks, connections; noise = true)
        s = JosephsonCircuits.solveS(networks, connections; noise = true)
        @test c.ports == [[("A", 1)], [("D", 1), ("D", 2)], [("E", 4), ("F", 2)]]
        @test c.S[2] === networks[3][2]
        for (S, C, ports) in zip(c.S, c.C, c.ports)
            i = [findfirst(==(port), s.ports) for port in ports]
            @test flatapprox(S, s.S[i, i, :]) && flatapprox(C, s.C[i, i, :])
        end

        # a plan holds only for networks of the numbers of ports it was
        # made for
        init = JosephsonCircuits.connectS_initialize(networks, connections)
        @test_throws DimensionMismatch JosephsonCircuits.connectS!(init[1],
            [init[2][1:4]; [passive(3)]], init[3])
    end

    @testset "connectS merges a ladder along itself, however it is listed" begin
        # a ladder of 32 cells, two rails of two-ports and a two-port rung
        # at each inner node, its four rail ends open, its connections
        # listed one rail after the other: the merges never make a network
        # of more than six ports, and connectS agrees with solveS, noise
        # included
        n = 32
        passive() = (X = randn(Complex{Float64}, 2, 2);
            reshape(0.9 .* X ./ opnorm(X), 2, 2, 1))
        networks = [[("a$i", passive()) for i in 1:n];
            [("b$i", passive()) for i in 1:n]; [("r$i", passive()) for i in 1:n-1]]
        connections = [[("$rail$i", 2), ("$rail$(i + 1)", 1), ("r$i", port)]
            for (rail, port) in (("a", 1), ("b", 2)) for i in 1:n-1]
        plan = first(JosephsonCircuits.connectS_initialize(networks, connections))
        sizes = copy(plan.nports)
        largest = maximum(sizes)
        for (a, b, k, l) in plan.steps
            sizes[a] = a == b ? sizes[a] - 2 : sizes[a] + sizes[b] - 2
            largest = max(largest, sizes[a])
        end
        @test largest <= 6
        c = JosephsonCircuits.connectS(networks, connections; noise = true)
        s = JosephsonCircuits.solveS(networks, connections; noise = true)
        i = [findfirst(==(port), s.ports) for port in only(c.ports)]
        @test flatapprox(only(c.S), s.S[i, i, :]) && flatapprox(only(c.C), s.C[i, i, :])
    end

    @testset "noise and internal waves against a dense solve of every wave" begin
        # the waves b leaving the ports of the networks obey b = S*a + c with
        # a = P*b + E*ae, where P joins the connected ports and E feeds the
        # external ones, so one dense solve gives b at every port: its
        # external rows are the S and C of the connected network, and its
        # internal rows Sinternal and Cinternal. The networks have noise
        # other than the passive one.
        nf = 2
        sizes = [3, 3, 2]
        names = ["A", "B", "C"]
        S = [stack([0.8 .* (X ./ opnorm(X)) for X in
            [randn(Complex{Float64}, n, n) for f in 1:nf]]) for n in sizes]
        C = [stack([X*X' for X in [randn(Complex{Float64}, n, n)
            for f in 1:nf]]) for n in sizes]
        networks = [(names[k], S[k], C[k]) for k in eachindex(names)]
        connections = [[("A", 2), ("B", 1)], [("B", 2), ("C", 1)],
            [("C", 2), ("A", 3)]]
        s = JosephsonCircuits.solveS(networks, connections; noise = true,
            internal_ports = true)
        c = JosephsonCircuits.connectS(networks, connections; noise = true)

        ports = [(names[k], p) for k in eachindex(names) for p in 1:sizes[k]]
        index = Dict(p => i for (i, p) in enumerate(ports))
        P = zeros(length(ports), length(ports))
        for (p, q) in connections
            P[index[p], index[q]] = P[index[q], index[p]] = 1
        end
        e = [index[p] for p in s.ports]
        i = [index[p] for p in s.portsinternal]
        ec = [findfirst(==(p), c.ports[1]) for p in s.ports]
        @test size(s.Cinternal) == (length(i), length(i), nf)
        for f in 1:nf
            Sd = cat([Sk[:, :, f] for Sk in S]...; dims = (1, 2))
            Cd = cat([Ck[:, :, f] for Ck in C]...; dims = (1, 2))
            K = inv(I - Sd*P)
            B = K*Sd
            N = K*Cd*K'
            @test isapprox(s.S[:, :, f], B[e, e])
            @test isapprox(s.C[:, :, f], N[e, e])
            @test isapprox(s.Sinternal[:, :, f], B[i, e])
            @test isapprox(s.Cinternal[:, :, f], N[i, i])
            @test isapprox(c.S[1][ec, ec, f], B[e, e])
            @test isapprox(c.C[1][ec, ec, f], N[e, e])
        end

        # a junction of three ports, which is the lossless network J of
        # scattering matrix 2/3 - I joined to each of them, with the
        # splitters of either size
        sizes = [4, 4, 3]
        S = [stack([0.8 .* (X ./ opnorm(X)) for X in
            [randn(Complex{Float64}, n, n) for f in 1:nf]]) for n in sizes]
        C = [stack([X*X' for X in [randn(Complex{Float64}, n, n)
            for f in 1:nf]]) for n in sizes]
        networks = [(names[k], S[k], C[k]) for k in eachindex(names)]
        pairs = [[("A", 2), ("B", 1)], [("B", 2), ("C", 1)], [("C", 2), ("A", 3)]]
        junction = [("A", 1), ("B", 3), ("C", 3)]
        ports = [[(names[k], p) for k in eachindex(names) for p in 1:sizes[k]];
            [("J", p) for p in 1:3]]
        index = Dict(p => i for (i, p) in enumerate(ports))
        P = zeros(length(ports), length(ports))
        for (p, q) in [pairs; [[junction[j], ("J", j)] for j in 1:3]]
            P[index[p], index[q]] = P[index[q], index[p]] = 1
        end
        SJ = fill(2/3, 3, 3) - I
        for small_splitters in (true, false)
            s = JosephsonCircuits.solveS(networks, [pairs; [junction]];
                noise = true, small_splitters = small_splitters)
            c = JosephsonCircuits.connectS(networks, [pairs; [junction]];
                noise = true, small_splitters = small_splitters)
            e = [index[p] for p in s.ports]
            ec = [findfirst(==(p), c.ports[1]) for p in s.ports]
            for f in 1:nf
                Sd = cat([Sk[:, :, f] for Sk in S]..., SJ; dims = (1, 2))
                Cd = cat([Ck[:, :, f] for Ck in C]..., zeros(3, 3); dims = (1, 2))
                K = inv(I - Sd*P)
                B = K*Sd
                N = K*Cd*K'
                @test isapprox(s.S[:, :, f], B[e, e])
                @test isapprox(s.C[:, :, f], N[e, e])
                @test isapprox(c.S[1][ec, ec, f], B[e, e])
                @test isapprox(c.C[1][ec, ec, f], N[e, e])
            end
        end

        # a covariance must be the size of its scattering parameters
        networks[1] = ("A", S[1], rand(Complex{Float64}, 5, 5, nf))
        @test_throws(DimensionMismatch,
            JosephsonCircuits.solveS(networks, connections; noise = true))
        @test_throws(DimensionMismatch,
            JosephsonCircuits.connectS(networks, connections; noise = true))
    end

    @testset "a network with gain is given with its noise covariances" begin
        # a parametric amplifier of power gain cg^2 = 4 given with its
        # idler, the ports those of the signal and the conjugate of the
        # idler at its input (1, 2) and at its output (3, 4), each output
        # cg times its own input and sg times the other, cg^2 - sg^2 = 1,
        # into an attenuator of power transmission 1/4 on each: the
        # passive covariance (I - S*S')/2 of the amplifier, -sg^2 = -3 at
        # each port, is no covariance, and both routes refuse the
        # amplifier given without covariances. Given zero, which is its
        # covariance, the attenuators' 3/8 reach the input through both
        # modes, (cg^2 + sg^2)*3/8 on each and 2*cg*sg*3/8 between them, and
        # the output as it is.
        cg, sg = 2.0, sqrt(3.0)
        B = Complex{Float64}[cg sg; sg cg]
        Sjpa = [zeros(2, 2) B; B zeros(2, 2)]
        Satt = Complex{Float64}[0 0.5; 0.5 0]
        connections = [[("jpa", 3), ("att1", 1)], [("jpa", 4), ("att2", 1)]]
        atts = [("att1", Satt), ("att2", Satt)]
        for connect in (JosephsonCircuits.solveS, JosephsonCircuits.connectS)
            @test_throws(ArgumentError, connect([("jpa", Sjpa); atts],
                connections; noise = true))
            # which name the network
            @test_throws("jpa", connect([atts; ("jpa", Sjpa)],
                connections; noise = true))
        end
        function expected(ports)
            i1, i2 = indexin([("jpa", 1), ("jpa", 2)], ports)
            C = Matrix(0.375*I(4))
            C[i1, i1] = C[i2, i2] = 0.375*(cg^2 + sg^2)
            C[i1, i2] = C[i2, i1] = 0.375*2*cg*sg
            return C
        end
        networks = [("jpa", Sjpa, zero(Sjpa)); atts]
        sol = JosephsonCircuits.solveS(networks, connections; noise = true)
        @test isapprox(sol.C, expected(sol.ports))
        con = JosephsonCircuits.connectS(networks, connections; noise = true)
        @test isapprox(only(con.C), expected(only(con.ports)))

        # gain in a combination of the ports, each of which emits less
        # than reaches it: the largest singular value of S is 1.2, and the
        # passive covariance has the eigenvalue (1 - 1.2^2)/2
        Smixed = fill(0.6 + 0.0im, 2, 2)
        @test all(i -> sum(abs2, Smixed[i, :]) < 1, 1:2)
        for connect in (JosephsonCircuits.solveS, JosephsonCircuits.connectS)
            @test_throws("mixed", connect([("mixed", Smixed), ("att", Satt)],
                [[("mixed", 2), ("att", 1)]]; noise = true))
        end
        @test_throws ArgumentError JosephsonCircuits.calc_noise_covariances(Smixed)

        # a passive network of a wider element type with lossless
        # directions, exact in binary: the double precision computation
        # rounds its eigenvalue zero to about -1e-16, far below the
        # tolerance of that type and within its own rounding; and a
        # network without ports
        H = Complex{BigFloat}[1 1 1 1; 1 -1 1 -1; 1 1 -1 -1; 1 -1 -1 1]/2
        Sbig = H*Diagonal(big.([1, 1, 0.5, 0.25]))*H'
        @test JosephsonCircuits.calc_noise_covariances(Sbig) == (I - Sbig*Sbig')/2
        @test isempty(JosephsonCircuits.calc_noise_covariances(zeros(Complex{Float64}, 0, 0)))

        # a lossless network which rounding leaves a few machine epsilons
        # above unity is passive
        Sthru = Complex{Float64}[0 1; 1 0] .* (1 + 4eps())
        @test isapprox(JosephsonCircuits.solveS([("thru", Sthru), ("att", Satt)],
            [[("thru", 2), ("att", 1)]]; noise = true).C, Diagonal([0.375, 0.375]))

        # a near lossless two-port, as measured data can be, a unitary
        # one scaled to emit 1 + 1e-4 of the power which reaches it, is
        # refused at the default tolerance and taken at atol = 1e-3, by
        # both routes and their in place forms alike
        near = Complex{Float64}[0.6 0.8im; 0.8im 0.6] .* sqrt(1 + 1e-4)
        networks = [("near", near), ("att", Satt)]
        connections = [[("near", 2), ("att", 1)]]
        for connect in (JosephsonCircuits.solveS, JosephsonCircuits.connectS)
            @test_throws(ArgumentError, connect(networks, connections; noise = true))
        end
        s = JosephsonCircuits.solveS(networks, connections; noise = true, atol = 1e-3)
        c = JosephsonCircuits.connectS(networks, connections; noise = true, atol = 1e-3)
        order = [findfirst(==(port), only(c.ports)) for port in s.ports]
        @test only(c.C)[order, order] ≈ s.C
        init = JosephsonCircuits.connectS_initialize(networks, connections)
        @test_throws ArgumentError JosephsonCircuits.connectS!(init...; noise = true)
        @test only(JosephsonCircuits.connectS!(init...; noise = true,
            atol = 1e-3).C) ≈ only(c.C)
        init = JosephsonCircuits.solveS_initialize(networks, connections; noise = true)
        @test_throws ArgumentError JosephsonCircuits.solveS!(init...)
        @test JosephsonCircuits.solveS!(init...; atol = 1e-3).C ≈ s.C
    end

    @testset "connectS solveS splitters" begin
        # tests from https://github.com/scikit-rf/scikit-rf/issues/1221

        # first test of connecting two splitters
        S_splitter = JosephsonCircuits.S_splitter!(zeros(Complex{Float64},3,3))

        networks = [("S1_splitter",S_splitter),("S2_splitter",S_splitter)]
        connections = [
            [("S1_splitter",2),("S2_splitter",2)],
            [("S1_splitter",3),("S2_splitter",3)],
        ]
        sol1 = JosephsonCircuits.solveS(networks,connections;factorization=JosephsonCircuits.LUFactorization())
        sol2 = JosephsonCircuits.connectS(networks,connections)
        sol3 = Complex{Float64}[0 1;1 0]

        @test isapprox(sol1[1],sol3)
        @test isapprox(sol2[1][1],sol3)

        # test the case with noise
        sol4 = JosephsonCircuits.solveS(networks,connections;factorization=JosephsonCircuits.LUFactorization(), noise = true)
        sol5 = JosephsonCircuits.connectS(networks,connections; noise = true)
        @test isapprox(sol4[1],sol3)
        @test isapprox(sol5[1][1],sol3)

        # second test of connecting two splitters with through lines
        S_thru = JosephsonCircuits.S_splitter!(zeros(Complex{Float64},2,2))
        networks = [
            ("S1",S_thru),("S2",S_thru),("S3",S_thru),
            ("S4",S_thru),("S5",S_thru),("S6",S_thru),
        ]
        connections = [
            [("S1",2),("S2",1),("S3",1)],
            [("S2",2),("S4",1)],
            [("S3",2),("S5",1)],
            [("S4",2),("S5",2),("S6",1)],
        ]
        sol2 = JosephsonCircuits.connectS(networks,connections)
        sol3 = Complex{Float64}[0 1;1 0]
        @test isapprox(sol2[1][1],sol3)

        # check with noise
        sol4 = JosephsonCircuits.connectS(networks,connections;noise = true)
        @test isapprox(sol4[1][1],sol3)

    end

    @testset "connectS solveS mirror" begin
        # test from https://github.com/scikit-rf/scikit-rf/issues/1221

        S1 = rand(Complex{Float64},3,3)
        S1_mirror = inv(S1)

        networks = [("S1",S1),("S1_mirror",S1_mirror)]
        connections = [[("S1",2),("S1_mirror",2)],[("S1",3),("S1_mirror",3)]]
        
        ## solveS sometimes gives singular matrix errors, so don't test on this
        ## network.
        sol1 = JosephsonCircuits.solveS(networks,connections;factorization=JosephsonCircuits.QRFactorization())
        sol2 = JosephsonCircuits.connectS(networks,connections)
        sol3 = Complex{Float64}[0 1;1 0]

        @test isapprox(sol1[1],sol3)
        @test isapprox(sol2[1][1],sol3)

        # same as above with noise, given since the mirror is not passive
        networks = [(name, S, zero(S)) for (name, S) in networks]
        sol5 = JosephsonCircuits.solveS(networks,connections;factorization=JosephsonCircuits.QRFactorization(),noise = true)
        sol6 = JosephsonCircuits.connectS(networks,connections;noise = true)
        @test isapprox(sol5[1],sol3)
        @test isapprox(sol6[1][1],sol3)
    end

    @testset "solveS's exceptions, and no frequencies" begin
        # a three port junction with two of its ports joined, a loop of zero
        # length: connectS resolves it to an open; its connection system is
        # singular, which the factorization reports as its own exception
        # whatever the number of batches, and QR factorization solves
        Ssplit = JosephsonCircuits.S_splitter!(zeros(Complex{Float64}, 3, 3))
        networks = [("J", Ssplit)]
        connections = [[("J", 2), ("J", 3)]]
        @test isapprox(JosephsonCircuits.connectS(networks, connections).S[1], [1.0;;])
        @test isapprox(JosephsonCircuits.solveS(networks, connections;
            factorization = JosephsonCircuits.QRFactorization()).S, [1.0;;])
        twofrequencies = [("J", JosephsonCircuits.S_splitter!(zeros(Complex{Float64}, 3, 3, 2)))]
        for nbatches in (1, 2)
            @test_throws(
                LinearAlgebra.SingularException,
                JosephsonCircuits.solveS(twofrequencies, connections; nbatches = nbatches),
            )
        end

        # a lossless ring of zero length, two ports of a perfect through
        # joined, decoupled from the third port: the pairwise connection
        # system is zero, and consistent, and the result is the third
        # port's reflection, as the QR solution of solveS gives it
        Sring = Complex{Float64}[0 1 0; 1 0 0; 0 0 0.5]
        networks = [("A", Sring)]
        connections = [[("A", 1), ("A", 2)]]
        @test isapprox(JosephsonCircuits.intraconnectS(Sring, 1, 2), [0.5;;])
        @test isapprox(JosephsonCircuits.connectS(networks, connections).S[1], [0.5;;])
        @test isapprox(JosephsonCircuits.connectS(networks, connections;
            noise = true).S[1], [0.5;;])
        @test isapprox(JosephsonCircuits.solveS(networks, connections;
            factorization = JosephsonCircuits.QRFactorization()).S, [0.5;;])

        # fewer than one batch is one batch
        networks = [("S1", rand(Complex{Float64}, 4, 4, 5)),
            ("S2", rand(Complex{Float64}, 3, 3, 5))]
        connections = [[("S1", 1), ("S1", 2), ("S1", 3)], [("S1", 4), ("S2", 2)]]
        s1 = JosephsonCircuits.solveS(networks, connections; nbatches = 1)
        for nbatches in (0, -1)
            @test JosephsonCircuits.solveS(networks, connections;
                nbatches = nbatches).S == s1.S
        end

        # no connections leave the network as it is
        Sa = rand(Complex{Float64}, 2, 2, 3) ./ 4
        networks = [("A", Sa)]
        for noise in (false, true)
            s = JosephsonCircuits.solveS(networks, Vector{Tuple{String,Int}}[];
                noise = noise)
            @test s.S == Sa
            @test s.ports == [("A", 1), ("A", 2)]
            noise && @test flatapprox(s.C, JosephsonCircuits.connectS(networks,
                Vector{Tuple{String,Int}}[]; noise = true).C[1])
        end

        # no frequencies give no scattering parameters
        networks = [("A", zeros(Complex{Float64}, 2, 2, 0)),
            ("B", zeros(Complex{Float64}, 2, 2, 0))]
        connections = [[("A", 2), ("B", 1)]]
        for noise in (false, true)
            s = JosephsonCircuits.solveS(networks, connections; noise = noise)
            c = JosephsonCircuits.connectS(networks, connections; noise = noise)
            @test size(s.S) == (2, 2, 0)
            @test size(c.S[1]) == (2, 2, 0)
            @test s.ports == c.ports[1]
        end
    end

    @testset "PassiveNetwork" begin
        network_name = "S1"
        scattering_parameters = rand(Complex{Float64},10,10) ./ 20
        noise_covariances = JosephsonCircuits.calc_noise_covariances(scattering_parameters;noise = true)
        port_names = JosephsonCircuits.calc_port_names(network_name,scattering_parameters)
        
        p1 = JosephsonCircuits.PassiveNetwork(network_name, scattering_parameters; noise = true)
        p2 = JosephsonCircuits.PassiveNetwork(network_name, scattering_parameters, noise_covariances; noise = true)
        p3 = JosephsonCircuits.PassiveNetwork(network_name, scattering_parameters, port_names; noise = true)
        p4 = JosephsonCircuits.PassiveNetwork(network_name, scattering_parameters, noise_covariances, port_names; noise = true)

        @test JosephsonCircuits.comparestruct(p1,p2)
        @test JosephsonCircuits.comparestruct(p1,p3)
        @test JosephsonCircuits.comparestruct(p1,p4)

        # the constructors without covariances have the same default
        @test JosephsonCircuits.comparestruct(
            JosephsonCircuits.PassiveNetwork(network_name, scattering_parameters),
            JosephsonCircuits.PassiveNetwork(network_name, scattering_parameters,
                port_names))
    end

    @testset "lu_2x2" begin
        A = StaticArrays.SMatrix{2,2}(rand(Complex{Float64},2,2))
        Afact1 = LinearAlgebra.lu(A)
        Afact2 = JosephsonCircuits.lu_2x2(A)
        @test isapprox(Afact1.L,Afact2.L)
        @test isapprox(Afact1.U,Afact2.U)
        @test isapprox(Afact1.p,Afact2.p)

        A = StaticArrays.SMatrix{2,2}(rand(Complex{Float64},2,2))
        A = StaticArrays.SMatrix{2,2}(A[1,1],0*A[2,1],A[1,2],A[2,2])
        Afact1 = LinearAlgebra.lu(A)
        Afact2 = JosephsonCircuits.lu_2x2(A)
        @test isapprox(Afact1.L,Afact2.L)
        @test isapprox(Afact1.U,Afact2.U)
        @test isapprox(Afact1.p,Afact2.p)

        # LU decomposition of a matrix where A[1,1] = A[2,1] = 0
        A = rand(Complex{Float64},2,2)
        A[1,1] = 0
        A[2,1] = 0
        fact = JosephsonCircuits.lu_2x2(A);
        @test isapprox(fact.L*fact.U,A)
    end

    @testset "ldiv_2x2 errors" begin
        A = StaticArrays.SMatrix{2,2}(rand(Complex{Float64},2,2))
        b = StaticArrays.SVector{2}(rand(Complex{Float64},2))
        fact = JosephsonCircuits.lu_2x2(A)

        @test_throws(
            ArgumentError,
            JosephsonCircuits.ldiv_2x2(StaticArrays.LU(fact.L,fact.U,
            StaticArrays.SVector{2}(3,4)),b)
        )

        # test the warning
        u11 = fact.U[1,1]
        u12 = fact.U[1,2]
        u22 = fact.U[2,2]*0
        U = LinearAlgebra.UpperTriangular(StaticArrays.SMatrix{2,2}(u11,zero(u11),u12,u22))
        fact2 = StaticArrays.LU(fact.L,U,fact.p)
        @test_throws(
            ArgumentError,
            JosephsonCircuits.ldiv_2x2(fact2,b)
        )
    end

    @testset "ldiv_2x2" begin
        A = StaticArrays.SMatrix{2,2}(rand(Complex{Float64},2,2))
        b = StaticArrays.SVector{2}(rand(Complex{Float64},2))
        @test isapprox(
            JosephsonCircuits.ldiv_2x2(JosephsonCircuits.lu_2x2(A),b),
            LinearAlgebra.lu(A) \ b,
        )

        @test isapprox(
            JosephsonCircuits.ldiv_2x2(LinearAlgebra.lu(A),b),
            JosephsonCircuits.lu_2x2(A) \ b,
        )

        # set A21 equal to zero to test LU without pivoting.
        A = StaticArrays.SMatrix{2,2}(rand(Complex{Float64},2,2))
        B = StaticArrays.SMatrix{2,2}(A[1,1],0,A[1,2],A[2,2])
        @test isapprox(
            JosephsonCircuits.ldiv_2x2(JosephsonCircuits.lu_2x2(B),b),
            LinearAlgebra.lu(B) \ b,
        )

        @test isapprox(
            JosephsonCircuits.ldiv_2x2(LinearAlgebra.lu(B),b),
            JosephsonCircuits.lu_2x2(B) \ b,
        )

        # test the singular case when !(p1 == 1 && p2 == 2)
        A = StaticArrays.SMatrix{2,2}(0.0,1.0,1.0,1.0)
        b = StaticArrays.SVector{2}(2,1)
        x = JosephsonCircuits.ldiv_2x2(JosephsonCircuits.lu_2x2(A),b)
        @test isapprox(A*x,b)

        # a matrix whose first column is zero: a consistent system is
        # solved, with the free unknown zero, and an inconsistent one refused
        for (A, b) in (([0.0 0.0; 0.0 0.0], [0.0, 0.0]),
                ([0.0 2.0; 0.0 3.0], [4.0, 6.0]), ([0.0 2.0; 0.0 0.0], [4.0, 0.0]))
            x = JosephsonCircuits.ldiv_2x2(JosephsonCircuits.lu_2x2(A), b)
            @test isapprox(A * x, b) && iszero(x[1])
        end
        @test_throws ArgumentError JosephsonCircuits.ldiv_2x2(
            JosephsonCircuits.lu_2x2([0.0 2.0; 0.0 3.0]), [1.0, 1.0])

    end

end
