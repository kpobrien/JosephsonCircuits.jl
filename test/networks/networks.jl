using JosephsonCircuits
using LinearAlgebra
using Test
import StaticArrays
isdefined(Main, :flatapprox) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

@testset verbose=true "networks" begin

    # one argument functions
    for fname in [:ABCD_seriesZ, :ABCD_shuntY, :Y_seriesY, :Z_shuntZ]
        f! = @eval JosephsonCircuits.$(Symbol(String(fname)*"!"))
        f = @eval JosephsonCircuits.$fname

        # check errors
        @testset "$(f), $(f!) errors" begin
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},3,2),1.0)
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},2,2),ones(1))
            )
        end

        # check consistency for different input types
        @testset "$(f), $(f!) consistency" begin
            x1 = rand(Complex{Float64})
            # out-of-place, scalar input
            y1 = f(x1)
            # out-of-place, vector input
            @test isapprox(
                y1,
                f([x1]),
            )
            # in-place matrix, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2),x1),
            )
            # in-place array, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2,1),x1),
            )
            # in-place array, vector input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2,1),[x1]),
            )
        end
    end

    # two argument functions, complex
    for fname in [:ABCD_tline, :Z_tline]
        f! = @eval JosephsonCircuits.$(Symbol(String(fname)*"!"))
        f = @eval JosephsonCircuits.$fname

        # check errors
        @testset "$(f), $(f!) errors" begin
            @test_throws(
                ArgumentError,
                f(ones(2),ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},3,2),1.0,1.0)
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},2,2),ones(1),ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},2,2),1.0,ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},2,2,1),ones(2),ones(1))
            )
        end

        # check consistency for different input types
        @testset "$(f), $(f!) consistency" begin
            x1 = rand(Complex{Float64})
            x2 = rand(Complex{Float64})
            # out-of-place, scalar input
            y1 = f(x1,x2)
            # out-of-place, vector input
            @test isapprox(
                y1,
                f([x1],[x2]),
            )
            # out-of-place, scalar and vector input
            @test isapprox(
                y1,
                f(x1,[x2]),
            )
            # in-place matrix, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2),x1,x2),
            )
            # in-place array, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2,1),x1,x2),
            )
            # in-place array, vector input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2,1),[x1],[x2]),
            )
            # in-place array, scalar and vector input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2,1),x1,[x2]),
            )
        end
    end

    # three argument functions
    for fname in [:ABCD_PiY, :Y_PiY, :ABCD_TZ, :Z_TZ]
        f! = @eval JosephsonCircuits.$(Symbol(String(fname)*"!"))
        f = @eval JosephsonCircuits.$fname

        # check errors
        @testset "$(f), $(f!) errors" begin
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},3,2),1.0,1.0,1.0)
            )
            @test_throws(
                ArgumentError,
                f(ones(2),ones(1),ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},2,2),ones(2),ones(1),ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},3,2),ones(1),ones(1),ones(1))
            )
        end

        # check consistency for different input types
        @testset "$(f), $(f!) consistency" begin
            x1 = rand(Complex{Float64})
            x2 = rand(Complex{Float64})
            x3 = rand(Complex{Float64})
            # out-of-place, scalar input
            y1 = f(x1,x2,x3)
            # out-of-place, vector input
            @test isapprox(
                y1,
                f([x1],[x2],[x3]),
            )
            # in-place matrix, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2),x1,x2,x3),
            )
            # in-place array, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2,1),x1,x2,x3),
            )
            # in-place array, vector input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},2,2,1),[x1],[x2],[x3]),
            )
        end
    end

    # four argument functions, complex
    for fname in [:ABCD_coupled_tline, :Z_coupled_tline]
        f! = @eval JosephsonCircuits.$(Symbol(String(fname)*"!"))
        f = @eval JosephsonCircuits.$fname

        # check errors
        @testset "$(f), $(f!) errors" begin
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},4,3),1.0,1.0,1.0,1.0)
            )
            @test_throws(
                ArgumentError,
                f(ones(2),ones(1),ones(1),ones(1))
            )
            @test_throws(
                ArgumentError,
                f(1.0,1.0,ones(2),ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},4,4),1.0,1.0,ones(2),ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},4,4),1.0,1.0,ones(2),ones(2))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},4,4),ones(1),ones(1),ones(2),ones(1))
            )
            @test_throws(
                ArgumentError,
                f!(zeros(Complex{Float64},4,4),ones(2),ones(2),ones(2),ones(2))
            )
        end

        # check consistency for different input types
        @testset "$(f), $(f!) consistency" begin
            x1 = rand(Complex{Float64})
            x2 = rand(Complex{Float64})
            x3 = rand(Complex{Float64})
            x4 = rand(Complex{Float64})
            # out-of-place, scalar input
            y1 = f(x1,x2,x3,x4)
            # out-of-place, vector input
            @test isapprox(
                y1,
                f([x1],[x2],[x3],[x4]),
            )
            # out-of-place, scalar and vector input
            @test isapprox(
                y1,
                f(x1,x2,[x3],[x4]),
            )
            # in-place matrix, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},4,4),x1,x2,x3,x4),
            )
            # in-place array, scalar input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},4,4,1),x1,x2,x3,x4),
            )
            # in-place array, vector input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},4,4,1),[x1],[x2],[x3],[x4]),
            )
            # in-place array, scalar and vector input
            @test isapprox(
                y1,
                f!(zeros(Complex{Float64},4,4,1),x1,x2,[x3],[x4]),
            )
        end
    end


    for f in [JosephsonCircuits.S_short!,JosephsonCircuits.S_open!,JosephsonCircuits.S_match!,JosephsonCircuits.S_splitter!]

        @testset "$(f) errors" begin
            @test_throws(
                ArgumentError,
                f(ones(3,2))
            )
            @test_throws(
                ArgumentError,
                f(ones(1))
            )
        end
    end

    @testset "consistency checks" begin

        x1 = rand(Complex{Float64})
        x2 = rand(Complex{Float64})
        x3 = rand(Complex{Float64})
        x4 = rand(Complex{Float64})

        @test isapprox(
            JosephsonCircuits.ABCD_seriesZ(x1),
            JosephsonCircuits.YtoA(JosephsonCircuits.Y_seriesY(1/x1)),
        )

        @test isapprox(
            JosephsonCircuits.ABCD_shuntY(1/x1),
            JosephsonCircuits.ZtoA(JosephsonCircuits.Z_shuntZ(x1)),
        )

        @test isapprox(
            JosephsonCircuits.ABCD_tline(x1,x2),
            JosephsonCircuits.ZtoA(JosephsonCircuits.Z_tline(x1,x2)),
        )

        @test isapprox(
            JosephsonCircuits.ABCD_PiY(x1,x2,x3),
            JosephsonCircuits.YtoA(JosephsonCircuits.Y_PiY(x1,x2,x3)),
        )

        @test isapprox(
            JosephsonCircuits.ABCD_TZ(x1,x2,x3),
            JosephsonCircuits.ZtoA(JosephsonCircuits.Z_TZ(x1,x2,x3)),
        )

        @test isapprox(
            JosephsonCircuits.ABCD_coupled_tline(x1,x2,x3,x4),
            JosephsonCircuits.ZtoA(JosephsonCircuits.Z_coupled_tline(x1,x2,x3,x4)),
        )

    end

    @testset "Z_invC, Y_C, Z_L, Y_invL, Z_L!, Z_invC!, Y_C!, Y_invL!" begin

        C = rand(Complex{Float64},2,2)
        w=rand()
        @test isapprox(JosephsonCircuits.Z_invC(inv(C),w),inv(JosephsonCircuits.Y_C(C,w)))

        L = rand(Complex{Float64},2,2)
        w=rand()
        @test isapprox(JosephsonCircuits.Z_L(L,w),inv(JosephsonCircuits.Y_invL(inv(L),w)))

        L = rand(Complex{Float64},2,2)
        w=rand()
        Z = zeros(Complex{Float64},2,2)
        @test isapprox(JosephsonCircuits.Z_L(L,w),JosephsonCircuits.Z_L!(Z,L,w))

        invC = rand(Complex{Float64},2,2)
        w=rand()
        Z = zeros(Complex{Float64},2,2)
        @test isapprox(JosephsonCircuits.Z_invC(invC,w),JosephsonCircuits.Z_invC!(Z,invC,w))

        C = rand(Complex{Float64},2,2)
        w=rand()
        Y = zeros(Complex{Float64},2,2)
        @test isapprox(JosephsonCircuits.Y_C(C,w),JosephsonCircuits.Y_C!(Y,C,w))

        invL = rand(Complex{Float64},2,2)
        w=rand()
        Y = zeros(Complex{Float64},2,2)
        @test isapprox(JosephsonCircuits.Y_invL(invL,w),JosephsonCircuits.Y_invL!(Y,invL,w))

    end

    @testset "Z_L!, Z_invC!, Y_C!, Y_invL! errors" begin

        A = rand(Complex{Float64},2,2)
        w=rand()
        B = zeros(Complex{Float64},4,4)
        @test_throws(
            ArgumentError,
            JosephsonCircuits.Z_L!(A,B,w),
        )
        @test_throws(
            ArgumentError,
            JosephsonCircuits.Z_invC!(A,B,w),
        )
        @test_throws(
            ArgumentError,
            JosephsonCircuits.Y_C!(A,B,w),
        )
        @test_throws(
            ArgumentError,
            JosephsonCircuits.Y_invL!(A,B,w),
        )
    end

    @testset "ZC_basis_coupled_lines" begin
        Cg = 1.6670474181399462e-10
        Cm = 9.320861870486729e-12
        Ls = 4.167618545349866e-7
        Lm = 2.330215467621682e-8
        C = [Cg -Cm;-Cm Cg]
        L = [Ls Lm;Lm Ls]
        b = JosephsonCircuits.ZC_basis_coupled_tlines(L,C)
        ZC = b.ZC
        TI = b.TI
        TV = b.TV
        theta = b.theta
        U = b.U
        lambda = b.lambda
        S = b.S
        @test isapprox(U'*C*U,theta^2)
        @test isapprox(S'*(theta*U'*L*U*theta)*S,lambda^2)
        @test isapprox(inv(TI)*C*L*TI,lambda^2)
        @test isapprox(TV'*TI,I)
    end

    @testset "A_coupled_tlines" begin

        Zeven = 51.0
        Zodd = 49.0
        neven = 1.1
        nodd = 1.08
        l = 3.5e-3
        c = JosephsonCircuits.speed_of_light
        omega = 2*pi*(1:10)*1e9

        L, C = JosephsonCircuits.even_odd_to_maxwell(Zeven, Zodd, neven, nodd)
        A1 = JosephsonCircuits.A_coupled_tlines(L,C,l,omega)
        A2 = stack(JosephsonCircuits.ABCD_coupled_tline.(Zeven,Zodd,neven*omega/c*l,nodd*omega/c*l))
        @test flatapprox(A1,A2)

        # lines in a homogeneous dielectric, L*C = I/v^2, whose modes share
        # one velocity: three striplines, each coupled to its neighbors,
        # have the chain matrix [cos(b*l)*I im*sin(b*l)*Z; im*sin(b*l)*inv(Z)
        # cos(b*l)*I] with b = omega/v and Z = v*L
        v = c/1.5
        C3 = [2.0 -0.5 0.0; -0.5 2.0 -0.5; 0.0 -0.5 2.0]*1e-10
        L3 = inv(C3)/v^2
        Z = v*L3
        @test flatapprox(JosephsonCircuits.A_coupled_tlines(L3, C3, l, omega),
            stack([cos(b)*I im*sin(b)*Z; im*sin(b)*inv(Z) cos(b)*I]
                for b in omega*l/v))

        # the same lines in a dielectric with loss, a complex capacitance
        # C3*(1 - 0.01im), which slows and attenuates every mode alike,
        # b = omega*sqrt(1 - 0.01im)/v and Z = v*L3/sqrt(1 - 0.01im)
        loss = sqrt(1 - 0.01im)
        @test flatapprox(JosephsonCircuits.A_coupled_tlines(L3, C3*loss^2, l, omega),
            stack([cos(b)*I im*sin(b)*Z/loss; im*sin(b)*inv(Z/loss) cos(b)*I]
                for b in omega*l*loss/v))

        # lines of different velocities whose capacitances have different
        # loss tangents, so that the eigenvectors of the capacitance are
        # not orthonormal: the chain matrix is the exponential of the
        # telegrapher's equations over the length
        Ci = [100.0 -20 -2; -20 120 -25; -2 -25 90]*1e-12
        Cl = Ci .* (1 .- im*Diagonal([0.02, 0.001, 0.05]))
        @test isapprox(JosephsonCircuits.A_coupled_tlines(L3, Cl, l, omega[3]),
            exp(im*omega[3]*l*[zeros(3, 3) L3; Cl zeros(3, 3)]); rtol = 1e-10)

        # no frequencies give no chain matrices, and one an array of one,
        # as a number gives the one matrix
        @test size(JosephsonCircuits.A_coupled_tlines(L, C, l, Float64[])) == (4, 4, 0)
        A3 = JosephsonCircuits.A_coupled_tlines(L, C, l, omega[3:3])
        @test size(A3) == (4, 4, 1)
        @test A3[:, :, 1] == JosephsonCircuits.A_coupled_tlines(L, C, l, omega[3])

    end

    @testset "Z_canonical_coupled_line_circuits" begin
        Zeven = 52.0
        Zodd = 48.0
        neven = 2.2
        nodd = 2.1
        l = 2*3.0e-3
        c = 2.998e8
        omega = 2*pi*5e9

        function S_canonical_coupled_line_circuits(i::Int, Ze, Zo, thetae, thetao)

            # define an open
            Sopen = ones(Complex{Float64},1,1)

            # and a short
            Sshort = -ones(Complex{Float64},1,1)
            
            # and a coupled transmission line
            S = JosephsonCircuits.ZtoS(JosephsonCircuits.Z_coupled_tline(Zeven,Zodd,thetae,thetao));

            if i == 1
                S = JosephsonCircuits.interconnectS(S,Sopen,3,1)
                S = JosephsonCircuits.interconnectS(S,Sshort,1,1)
            elseif i == 2
                S = JosephsonCircuits.interconnectS(S,Sshort,4,1)
                S = JosephsonCircuits.interconnectS(S,Sshort,1,1)
            elseif i == 3
                S = JosephsonCircuits.interconnectS(S,Sopen,4,1)
                S = JosephsonCircuits.interconnectS(S,Sopen,1,1)
            elseif i == 4
                S = JosephsonCircuits.interconnectS(S,Sopen,4,1)
                S = JosephsonCircuits.interconnectS(S,Sshort,3,1)
            elseif i == 5
                S = JosephsonCircuits.interconnectS(S,Sopen,3,1)
                S = JosephsonCircuits.interconnectS(S,Sopen,1,1)
            elseif i == 6
                S = JosephsonCircuits.interconnectS(S,Sshort,3,1)
                S = JosephsonCircuits.interconnectS(S,Sshort,1,1)
            elseif i == 7
                S = JosephsonCircuits.intraconnectS(S,4,3)
            elseif i == 8
                S = JosephsonCircuits.interconnectS(S,Sopen,4,1)
                S = JosephsonCircuits.interconnectS(S,Sshort,1,1)
            elseif i == 9
                S = JosephsonCircuits.interconnectS(S,Sshort,4,1)
                S = JosephsonCircuits.interconnectS(S,Sshort,3,1)
            elseif i == 10
                S = JosephsonCircuits.interconnectS(S,Sopen,4,1)
                S = JosephsonCircuits.interconnectS(S,Sopen,3,1)
            else
                throw(ArgumentError("Canonical coupled line circuit number must be 1-10."))
            end
                
            return S
        end

        for i in 1:10
            S1 = S_canonical_coupled_line_circuits(i, Zeven, Zodd, neven*omega/c*l, nodd*omega/c*l)
            S2 = JosephsonCircuits.ZtoS(JosephsonCircuits.Z_canonical_coupled_line_circuits(i, Zeven, Zodd, neven*omega/c*l, nodd*omega/c*l));
            @test isapprox(S1,S2)
        end

        @test_throws(
            ArgumentError,
            JosephsonCircuits.Z_canonical_coupled_line_circuits(11, Zeven, Zodd, neven*omega/c*l, nodd*omega/c*l),
        )

    end

    @testset "canonical_coupled_line_circuits" begin

        Zeven = 52.0
        Zodd = 48.0
        neven = 2.2
        nodd = 2.1

        # the element values, by name
        for (i, outa) in (
                (3, (L1 = 1.1963832214440388e-7, L2 = 1.1963832214440388e-7, M = -3.780393078912389e-9, C1 = 1.4112327104537203e-10, C2 = 1.4112327104537203e-10, Cm = 2.4055103019097465e-12)),
                (8, (L1 = 1.1941849319292907e-7, L2 = 3.5891496643321166e-7, M = -8.333511920257754e-9, C1 = 1.4352878134728178e-10)),
                (9, (L1 = 3.5891496643321166e-7, L2 = 3.5891496643321166e-7, M = 2.268235847347433e-8)),
                (10, (L1 = 1.1963832214440388e-7, L2 = 1.1963832214440388e-7, M = 7.560786157824777e-9, C1 = 1.4112327104537203e-10, C2 = 1.4112327104537203e-10, Cm = 2.4055103019097465e-12)))
            outb = JosephsonCircuits.canonical_coupled_line_circuits(i, Zeven, Zodd, neven, nodd)
            @test keys(outb) == keys(outa)
            @test isapprox(collect(outb), collect(outa))
        end

        # against the impedance matrices of the lines, of length l short
        # against the wavelength: the inductances are the coefficients of
        # im*w*l in the impedance matrix, and for the circuits with open
        # ends, 3 and 10, the capacitances give the coefficient of im*w*l
        # in the admittance matrix, [C1+Cm -Cm; -Cm C2+Cm]; the other terms,
        # in 1/w, cancel between w and 2w
        c = JosephsonCircuits.speed_of_light
        l, w = 1e-5, 2*pi*1e9
        for i in (3, 8, 9, 10)
            m = JosephsonCircuits.canonical_coupled_line_circuits(i, Zeven, Zodd, neven, nodd)
            Z1, Z2 = (JosephsonCircuits.Z_canonical_coupled_line_circuits(i,
                Zeven, Zodd, neven*wk*l/c, nodd*wk*l/c) for wk in (w, 2w))
            @test isapprox(imag.(2*Z2 - Z1)/(3*w*l), [m.L1 m.M; m.M m.L2]; rtol = 1e-5)
            if i in (3, 10)
                @test isapprox(imag.(2*inv(Z2) - inv(Z1))/(3*w*l),
                    [m.C1+m.Cm -m.Cm; -m.Cm m.C2+m.Cm]; rtol = 1e-5)
            end
        end

        @test_throws(
            ArgumentError,
            JosephsonCircuits.canonical_coupled_line_circuits(11, Zeven, Zodd, neven, nodd),
        )

    end

    @testset "directional couplers" begin

        Z0 = 50.0
        couplingdB = 20

        # compute the scattering parameters for an ideal directional coupler
        S = JosephsonCircuits.S_directional_coupler_symmetric(couplingdB)
        @test isapprox(-10*log10(abs2(S[3,1])),couplingdB)

        # compute the even and odd mode characteristic impedance for a
        # directional coupler, then compare this with the scattering
        # parameters from coupled transmission lines.
        Zeven, Zodd = JosephsonCircuits.coupling_to_even_odd(couplingdB,Z0)
        theta = pi/2
        S = JosephsonCircuits.AtoS(JosephsonCircuits.ABCD_coupled_tline(Zeven,Zodd,theta,theta));
        @test isapprox(-10*log10(abs2(S[2,1])),couplingdB)


        # test that the in-place and out-of-place directional coupler,
        # hybrid coupler, and circulator functions give the same results
        S1 = JosephsonCircuits.S_directional_coupler_symmetric(couplingdB)
        S2 = similar(S1)
        JosephsonCircuits.S_directional_coupler_symmetric!(S2,couplingdB)
        @test isequal(S1,S2)

        S1 = JosephsonCircuits.S_directional_coupler_antisymmetric(couplingdB)
        S2 = similar(S1)
        JosephsonCircuits.S_directional_coupler_antisymmetric!(S2,couplingdB)
        @test isequal(S1,S2)

        S1 = JosephsonCircuits.S_hybrid_coupler_symmetric()
        S2 = similar(S1)
        JosephsonCircuits.S_hybrid_coupler_symmetric!(S2)
        @test isequal(S1,S2)

        S1 = JosephsonCircuits.S_hybrid_coupler_antisymmetric()
        S2 = similar(S1)
        JosephsonCircuits.S_hybrid_coupler_antisymmetric!(S2)
        @test isequal(S1,S2)

        # a hybrid splits the power of each port equally between two others
        for S in (JosephsonCircuits.S_hybrid_coupler_symmetric(),
                JosephsonCircuits.S_hybrid_coupler_antisymmetric())
            @test isapprox(abs2.(S), [0 1 1 0; 1 0 0 1; 1 0 0 1; 0 1 1 0]/2;
                atol = 1e-15)
        end

        # test for array input
        S1 = JosephsonCircuits.S_directional_coupler_symmetric(couplingdB)
        S2 = similar(S1,4,4,10)
        JosephsonCircuits.S_directional_coupler_symmetric!(S2,couplingdB)
        for i in 1:size(S2,3)
            @test isequal(S1,S2[:,:,i])
        end

        @test_throws(
            ArgumentError,
            JosephsonCircuits.S_directional_coupler!(zeros(Complex{Float64},2,2),1,2,3,4),
        )

    end

    @testset "attenuators" begin

        @test_throws(
            ArgumentError,
            JosephsonCircuits.ABCD_attenuator_T(50,60,0),
        )
        # a resistive attenuator is between positive real impedances, which
        # a complex number of zero imaginary part is
        @test_throws ArgumentError JosephsonCircuits.ABCD_attenuator_T(50.0 + 1im, 50.0, 3.0)
        @test_throws ArgumentError JosephsonCircuits.ABCD_attenuator_Pi!(zeros(2, 2), 50.0, -50.0, 3.0)
        @test JosephsonCircuits.ABCD_attenuator_Pi(50.0 + 0im, 75.0, 10.0) ≈
            JosephsonCircuits.ABCD_attenuator_Pi(50.0, 75.0, 10.0)

        # an attenuator between Zs and Zl reflects nothing on either side and
        # transmits 10^(-dB/20), down to no attenuation at all, in each of
        # its eight forms
        ABCD = zeros(2, 2)
        for (Zs, Zl, dBs) in ((50.0, 50.0, (0.0, 1e-9, 0.01, 10.0)),
                (50.0, 75.0, (10.0, 20.0)))
            for dB in dBs
                forms = [
                    JosephsonCircuits.ABCD_attenuator_T(Zs, Zl, dB),
                    JosephsonCircuits.ABCD_attenuator_Pi(Zs, Zl, dB),
                    copy(JosephsonCircuits.ABCD_attenuator_T!(ABCD, Zs, Zl, dB)),
                    copy(JosephsonCircuits.ABCD_attenuator_Pi!(ABCD, Zs, Zl, dB)),
                ]
                if Zs == Zl
                    append!(forms, [
                        JosephsonCircuits.ABCD_attenuator_T(Zs, dB),
                        JosephsonCircuits.ABCD_attenuator_Pi(Zs, dB),
                        copy(JosephsonCircuits.ABCD_attenuator_T!(ABCD, Zs, dB)),
                        copy(JosephsonCircuits.ABCD_attenuator_Pi!(ABCD, Zs, dB)),
                    ])
                end
                tau = 10^(-dB/20)
                for A in forms
                    S = JosephsonCircuits.ABCDtoS(A; portimpedances = [Zs, Zl])
                    @test isapprox(S, [0 tau; tau 0]; atol = 1e-14)
                end
            end
        end
    end

    @testset "maxwell_combine" begin
        # an entry given by several matrices is their mean, and a zero is
        # averaged like any other value
        d = Dict((1, 2) => [1.0 0.5; 0.5 4.0], (1, 3) => [2.0 0.25; 0.25 6.0],
            (1, 4) => [3.0 0.125; 0.125 8.0])
        @test JosephsonCircuits.maxwell_combine(4, d) == [
            2.0 0.5 0.25 0.125; 0.5 4.0 0.0 0.0; 0.25 0.0 6.0 0.0;
            0.125 0.0 0.0 8.0]
        d = Dict((1, 2) => [0.0 1.0; 1.0 3.0], (1, 3) => [2.0 1.0; 1.0 5.0])
        @test JosephsonCircuits.maxwell_combine(3, d)[1, 1] == 1.0
        # sets of terminals of different sizes
        d = Dict((1, 2) => [1.0 2.0; 4.0 5.0],
            (1, 2, 3) => [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0])
        @test JosephsonCircuits.maxwell_combine(3, d) == [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0]
    end


    @testset "ideal elements and the attenuator have their closed form values" begin
        # a short reflects with a sign change, an open without, a match not
        # at all, on every port independently
        @test JosephsonCircuits.S_short!(zeros(Complex{Float64}, 2, 2)) == -I
        @test JosephsonCircuits.S_open!(zeros(Complex{Float64}, 2, 2)) == I
        @test iszero(JosephsonCircuits.S_match!(ones(Complex{Float64}, 2, 2)))
        # a matched T pad attenuator transmits 10^(-dB/20) and reflects
        # nothing, from either side and at either impedance
        for Z0 in (50.0, 75.0), dB in (3.0, 10.0, 20.0)
            S = JosephsonCircuits.ABCDtoS(JosephsonCircuits.ABCD_attenuator_T(Z0, dB);
                portimpedances = Z0)
            tau = 10^(-dB/20)
            @test isapprox(S, [0 tau; tau 0]; atol = 1e-14)
            Spi = JosephsonCircuits.ABCDtoS(JosephsonCircuits.ABCD_attenuator_Pi(Z0, dB);
                portimpedances = Z0)
            @test isapprox(Spi, [0 tau; tau 0]; atol = 1e-14)
        end
        # a clockwise circulator terminated in a match on its third port
        # is an isolator passing port 1 to port 2, which is also what
        # terminating a port of any network in a match leaves: the
        # submatrix of the other ports
        S3 = JosephsonCircuits.S_circulator_clockwise()
        iso = JosephsonCircuits.interconnectS(S3, zeros(Complex{Float64}, 1, 1), 3, 1)
        @test isapprox(iso, S3[1:2, 1:2]; atol = 1e-14)
        @test isapprox(iso, [0 0; 1 0]; atol = 1e-14)
    end

    @testset "circulators" begin

        S1 = JosephsonCircuits.S_circulator_clockwise()
        S2 = similar(S1)
        S3 = zeros(Complex{Float64},3,3,1)
        JosephsonCircuits.S_circulator_clockwise!(S2)
        JosephsonCircuits.S_circulator_clockwise!(S3)
        @test isequal(S1,S2)
        @test isequal(S1,S3[:,:,1])

        @test_throws(
            ArgumentError,
            JosephsonCircuits.S_circulator_clockwise!(zeros(Complex{Float64},4,4)),
        )

        S1 = JosephsonCircuits.S_circulator_counterclockwise()
        S2 = similar(S1)
        S3 = zeros(Complex{Float64},3,3,1)
        JosephsonCircuits.S_circulator_counterclockwise!(S2)
        JosephsonCircuits.S_circulator_counterclockwise!(S3)
        @test isequal(S1,S2)
        @test isequal(S1,S3[:,:,1])

        @test_throws(
            ArgumentError,
            JosephsonCircuits.S_circulator_counterclockwise!(zeros(Complex{Float64},4,4)),
        )

    end

end
