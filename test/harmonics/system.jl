using JosephsonCircuits
using LinearAlgebra
using SparseArrays
using Test

isdefined(Main, :testjpacircuit) || include(joinpath(@__DIR__, "..", "testcircuits.jl"))

@testset verbose=true "hbsystem" begin

    circuitjpa, circuitdefsjpa = testjpacircuit()

    # single-tone and two-tone (the latter has self-conjugate modes and
    # negative frequencies from the multi-dimensional RDFT), and a chain
    # with junctions between pairs of ungrounded nodes.
    Ncells = 4
    circuitchain = Any[]
    push!(circuitchain, ("P1", "1", "0", Port(1; Z0 = :Rl)))
    for i in 1:Ncells
        push!(circuitchain, ("Lj$(i)", "$(i)", "$(i+1)", JosephsonJunction(:Ljx)))
        push!(circuitchain, ("C$(i)", "$(i+1)", "0", Capacitor(:Cg)))
        push!(circuitchain, ("Cj$(i)", "$(i)", "$(i+1)", Capacitor(:Cjx)))
    end
    push!(circuitchain, ("R2", "$(Ncells+1)", "0", Resistor(:Rl)))
    circuitchain = Circuit(circuitchain)
    circuitdefschain = Dict(:Ljx=>200.0e-12, :Cg=>50.0e-15, :Cjx=>100.0e-15,
        :Rl=>50.0)

    # a circuit with mutually coupled inductors, which are promoted to
    # auxiliary branch currents by the modified nodal analysis formulation,
    # so the incidence matrix gains structurally empty columns
    circuitmutual = Any[]
    push!(circuitmutual, ("P1", "1", "0", Port(1; Z0 = :Rl2)))
    push!(circuitmutual, ("C1", "1", "2", Capacitor(:Cc)))
    push!(circuitmutual, ("Lj1", "2", "0", JosephsonJunction(:Lj)))
    push!(circuitmutual, ("C2", "2", "0", Capacitor(:Cj)))
    push!(circuitmutual, ("L1", "2", "0", Inductor(:Lla)))
    push!(circuitmutual, ("L2", "3", "0", Inductor(:Llb)))
    push!(circuitmutual, ("P2", "3", "0", Port(2; Z0 = :Rl2)))
    push!(circuitmutual, ("K1", "L1", "L2", MutualInductor(:Kab)))
    circuitmutual = Circuit(circuitmutual)
    circuitdefsmutual = Dict(:Lj=>500.0e-12, :Cc=>100.0e-15, :Cj=>1000.0e-15,
        :Lla=>300.0e-12, :Llb=>300.0e-12, :Rl2=>50.0, :Kab=>0.99)

    testcases = (
        ("single-tone JPA", (2*pi*4.75001*1e9,),
            [(mode=(1,),port=1,current=0.00565e-6)], (8,), circuitjpa,
            circuitdefsjpa),
        ("two-tone JPA", (2*pi*4.65001*1e9, 2*pi*4.85001*1e9),
            [(mode=(1,0),port=1,current=0.00565e-6*1.7),
             (mode=(0,1),port=1,current=0.00565e-6*1.7)], (4,4), circuitjpa,
            circuitdefsjpa),
        ("two-tone JPA larger grid", (2*pi*4.65001*1e9, 2*pi*4.85001*1e9),
            [(mode=(1,0),port=1,current=0.00565e-6*1.7),
             (mode=(0,1),port=1,current=0.00565e-6*1.7)], (7,5), circuitjpa,
            circuitdefsjpa),
        ("JJ chain", (2*pi*5.0*1e9,),
            [(mode=(1,),port=1,current=1.0e-6)], (8,), circuitchain,
            circuitdefschain),
        ("mutual inductor", (2*pi*4.75001*1e9,),
            [(mode=(1,),port=1,current=1.0e-6)], (6,), circuitmutual,
            circuitdefsmutual),
        )

    for (name, wp, sources, Nharmonics, circuit, circuitdefs) in testcases
        @testset "$name" begin

            d = JosephsonCircuits.hbnlsolve(wp, Nharmonics, sources,
                circuit, circuitdefs; debugJacobian=true)
            sys = d.sys
            nr = length(d.xr)

            # the residual through the system equals the residual through
            # the solver function
            xr = 0.4*randn(nr)
            Fr1 = zeros(nr)
            Fr2 = zeros(nr)
            d.fjreal(Fr1, nothing, copy(xr))
            JosephsonCircuits.setpoint!(sys, xr)
            JosephsonCircuits.residual!(Fr2, sys)
            @test Fr1 == Fr2

            # the combined evaluation and the Jacobian only evaluation
            # assemble the same real Jacobian
            d.fjreal(Fr1, d.Jr, copy(xr))
            Jr1 = copy(d.Jr)
            d.fjreal(nothing, d.Jr, copy(xr))
            @test Jr1 == d.Jr

            # the matrix-free Jacobian-vector product equals the assembled
            # real Jacobian applied to the same vector, for single-tone and
            # multi-tone problems alike. The mode coupling indices include
            # the couplings which alias back onto the sampled grid, matching
            # the cyclic Fourier transforms of the residual, so the
            # assembled Jacobian is the exact derivative (the matrix-free
            # product, which matches finite differences of the residual
            # below, is the ground truth).
            JosephsonCircuits.setpoint!(sys, xr)
            JosephsonCircuits.jacobian!(d.Jr, sys)
            Jvr = zeros(nr)
            for trial in 1:5
                vr = randn(nr)
                JosephsonCircuits.jacobianvectorproduct!(Jvr, sys, vr)
                @test isapprox(Jvr, d.Jr*vr, atol = 1e-11,
                    norm = v->maximum(abs,v))
            end

            # the matrix-free Jacobian-vector product equals a central
            # finite difference of the residual
            vr = randn(nr)
            JosephsonCircuits.setpoint!(sys, xr)
            JosephsonCircuits.jacobianvectorproduct!(Jvr, sys, vr)
            h = 1e-7
            Fp = zeros(nr); Fm = zeros(nr)
            JosephsonCircuits.setpoint!(sys, xr .+ h.*vr)
            JosephsonCircuits.residual!(Fp, sys)
            JosephsonCircuits.setpoint!(sys, xr .- h.*vr)
            JosephsonCircuits.residual!(Fm, sys)
            @test isapprox(Jvr, (Fp .- Fm)./(2*h), atol = 1e-4,
                norm = v->maximum(abs,v))

            # the matrix-free Hessian-vector product equals a central
            # finite difference of the Jacobian-vector product, and is
            # symmetric in the two directions
            wr = randn(nr)
            Hvw = zeros(nr)
            Hwv = zeros(nr)
            JosephsonCircuits.setpoint!(sys, xr)
            JosephsonCircuits.hessianvectorproduct!(Hvw, sys, vr, wr)
            JosephsonCircuits.hessianvectorproduct!(Hwv, sys, wr, vr)
            @test isapprox(Hvw, Hwv, atol = 1e-12,
                norm = v->maximum(abs,v))
            Jp = zeros(nr); Jm = zeros(nr)
            JosephsonCircuits.setpoint!(sys, xr .+ h.*wr)
            JosephsonCircuits.jacobianvectorproduct!(Jp, sys, vr)
            JosephsonCircuits.setpoint!(sys, xr .- h.*wr)
            JosephsonCircuits.jacobianvectorproduct!(Jm, sys, vr)
            @test isapprox(Hvw, (Jp .- Jm)./(2*h), atol = 1e-4,
                norm = v->maximum(abs,v))

            # the complex representation entry points agree with the real
            # ones through the layout conversions
            JosephsonCircuits.setpoint!(sys, xr)
            x = JosephsonCircuits.real_to_complex(xr, d.modelayout.isreal)
            v = JosephsonCircuits.real_to_complex(vr, d.modelayout.isreal)
            F = zeros(Complex{Float64}, length(d.x))
            JosephsonCircuits.residual!(F, sys)
            @test isapprox(JosephsonCircuits.complex_to_real(F,
                d.modelayout.isreal), Fr2, atol = 1e-13)
            Jv = zeros(Complex{Float64}, length(d.x))
            JosephsonCircuits.jacobianvectorproduct!(Jvr, sys, vr)
            JosephsonCircuits.jacobianvectorproduct!(Jv, sys, v)
            @test isapprox(JosephsonCircuits.complex_to_real(Jv,
                d.modelayout.isreal), Jvr, atol = 1e-12)
            w = JosephsonCircuits.real_to_complex(wr, d.modelayout.isreal)
            Hc = zeros(Complex{Float64}, length(d.x))
            JosephsonCircuits.hessianvectorproduct!(Hvw, sys, vr, wr)
            JosephsonCircuits.hessianvectorproduct!(Hc, sys, v, w)
            @test isapprox(JosephsonCircuits.complex_to_real(Hc,
                d.modelayout.isreal), Hvw, atol = 1e-12)

            # the assembled complex Jacobian through the system matches the
            # solver function path
            Jx2 = copy(d.Jx)
            d.fj(nothing, d.Jx, copy(x))
            JosephsonCircuits.setpoint!(sys, x)
            JosephsonCircuits.jacobian!(Jx2, sys)
            @test d.Jx == Jx2

            # the point is stored in both representations, and setting it
            # from either gives the same residual
            JosephsonCircuits.setpoint!(sys, xr)
            @test sys.xr == xr
            @test isapprox(sys.x, x, rtol = 1e-12)
            Fr3 = zeros(nr)
            JosephsonCircuits.setpoint!(sys, copy(sys.x))
            JosephsonCircuits.residual!(Fr3, sys)
            @test isapprox(Fr3, Fr2, rtol = 1e-12)

            # the collapsed linear term matrix reproduces the three separate
            # frequency dependent terms
            z = randn(ComplexF64, length(d.x))
            @test isapprox(sys.Knm*z,
                sys.invLnm*z + im*(sys.Gnm*(sys.wmodesm*z)) -
                sys.Cnm*(sys.wmodes2m*z), rtol = 1e-12)
        end
    end

    @testset "two-tone with dc exact Jacobian" begin

        # a two-tone problem with the self-conjugate dc mode retained: the
        # assembled real Jacobian must equal the exact matrix-free product
        # in the presence of self-conjugate modes as well.

        d = JosephsonCircuits.hbnlsolve(
            (2*pi*4.65001*1e9, 2*pi*4.85001*1e9), (4,4),
            [(mode=(1,0),port=1,current=0.00565e-6*1.7),
             (mode=(0,1),port=1,current=0.00565e-6*1.7)],
            circuitjpa, circuitdefsjpa; dc = true, even = true,
            debugJacobian = true)
        sys = d.sys
        nr = length(d.xr)
        xr = 0.3*randn(nr)
        JosephsonCircuits.setpoint!(sys, xr)
        JosephsonCircuits.jacobian!(d.Jr, sys)
        Jvr = zeros(nr)
        for trial in 1:5
            vr = randn(nr)
            JosephsonCircuits.jacobianvectorproduct!(Jvr, sys, vr)
            @test isapprox(Jvr, d.Jr*vr, atol = 1e-11,
                norm = v->maximum(abs,v))
        end
    end

    @testset "both source vectors are on the backend" begin
        # the complex representation residual subtracts sys.bnm from a vector
        # which lives on the backend, so bnm has to be moved there the way
        # bnmr already was, as a copy of the system's own. On CPU() what the
        # host sees of that is a view materialized and an array not adopted.
        d = JosephsonCircuits.hbnlsolve((2*pi*4.75001*1e9,), (2,),
            [(mode=(1,),port=1,current=0.00565e-6)], circuitjpa,
            circuitdefsjpa; debugJacobian=true)
        mk = bnm -> JosephsonCircuits.HBSystem(d.sys.Rbnm,
            d.sys.invLnm, d.sys.Gnm, d.sys.Cnm, d.sys.wmodesm,
            d.sys.wmodes2m, bnm, d.sys.Ljb, d.sys.Ljbm, d.sys.Lscale,
            d.Nbranches, d.sys.freqindexmap, d.sys.conjsourceindices,
            d.sys.conjtargetindices, copy(d.sys.phimatrix),
            copy(d.sys.worktd), d.sys.irfftplan, d.sys.rfftplan,
            d.sys.modelayout, nothing, nothing)

        sys = mk(view(d.sys.bnm, :))
        @test sys.bnm isa Array
        @test sys.bnm == d.sys.bnm
        # the two representations of the source agree on where they live
        @test JosephsonCircuits.KernelAbstractions.get_backend(sys.bnm) ===
            JosephsonCircuits.KernelAbstractions.get_backend(sys.bnmr)

        # the copy is the system's own, which `rebind!` and a drive scaling
        # write without reaching the caller's array
        b = copy(d.sys.bnm)
        sysa = mk(b)
        @test sysa.bnm !== b

        # and the residual is unchanged by the move
        F1 = zeros(ComplexF64, length(d.x)); F2 = similar(F1)
        JosephsonCircuits.setpoint!(sysa, copy(d.x))
        JosephsonCircuits.residual!(F1, sysa)
        JosephsonCircuits.setpoint!(d.sys, copy(d.x))
        JosephsonCircuits.residual!(F2, d.sys)
        @test F1 == F2
    end

    @testset "the cosine coefficients survive a product, and a transform its input" begin
        circuit, defs = testjpacircuitnumeric()
        d = JosephsonCircuits.hbnlsolve((2*pi*4.75001e9,), (8,),
            [(mode=(1,),port=1,current=0.02e-6)], circuit, defs;
            returnsystem = true)
        sys = d.sys
        x = 0.05 .* randn(length(d.xr))
        JosephsonCircuits.setpoint!(sys, x)
        c1 = copy(JosephsonCircuits.cosphimatrix(sys))
        # a product uses `phimatrix` as scratch; the cosine buffer is not it
        v = randn(length(x)); Jv = similar(v)
        JosephsonCircuits.jacobianvectorproduct!(Jv, sys, v)
        F = similar(v); JosephsonCircuits.residual!(F, sys)
        @test JosephsonCircuits.cosphimatrix(sys) == c1
        # the forward transform reads the cached time domain sine as it is
        s1 = copy(sys.sintd)
        JosephsonCircuits.residual!(F, sys)
        @test sys.sintd == s1
        # a new point invalidates the buffer
        JosephsonCircuits.setpoint!(sys, 2 .* x)
        @test JosephsonCircuits.cosphimatrix(sys) != c1
    end

    @testset "jacobian! without a plan throws" begin
        d = JosephsonCircuits.hbnlsolve((2*pi*4.75001*1e9,), (2,),
            [(mode=(1,),port=1,current=0.00565e-6)], circuitjpa,
            circuitdefsjpa; debugJacobian=true)
        sys = JosephsonCircuits.HBSystem(d.sys.Rbnm,
            d.sys.invLnm, d.sys.Gnm, d.sys.Cnm, d.sys.wmodesm,
            d.sys.wmodes2m, d.sys.bnm, d.sys.Ljb, d.sys.Ljbm, d.sys.Lscale,
            d.Nbranches, d.sys.freqindexmap, d.sys.conjsourceindices,
            d.sys.conjtargetindices, copy(d.sys.phimatrix),
            copy(d.sys.worktd), d.sys.irfftplan, d.sys.rfftplan,
            d.sys.modelayout, nothing, nothing)
        JosephsonCircuits.setpoint!(sys, copy(d.xr))
        @test_throws ArgumentError JosephsonCircuits.jacobian!(d.Jr, sys)
        @test_throws ArgumentError JosephsonCircuits.jacobian!(d.Jx, sys)
    end


    @testset "the transpose of applyfft! on the full spectrum" begin
        # the defining property, <alpha, td> == <P, fd> + <Q, conj(fd)>
        # under the non conjugating bilinear pairing, alpha the transform of
        # the covectors P on the stored coefficients and Q on their
        # conjugates placed on the full spectrum, on randomized data over
        # one, two and three tone grids (odd first dimension, as
        # plan_applynl builds), including a singleton trailing tone
        # dimension. this pins the transpose against the forward transform
        # it claims to transpose, for every grid shape the reverse
        # contraction can see.
        for Nw in ((5,), (5,4), (4,3,3), (5,1))
            NLj = 2
            fd = zeros(Complex{Float64}, Nw..., NLj)
            td, irfftplan, rfftplan = JosephsonCircuits.plan_applynl(fd)
            fftplan = JosephsonCircuits.plan_ffttranspose(td)
            fdims, tdims = size(fd)[1:end-1], size(td)[1:end-1]
            W = zeros(Complex{Float64}, size(td))
            alpha = zeros(Complex{Float64}, size(td))
            for trial in 1:3
                td .= randn.()
                JosephsonCircuits.applyfft!(fd, td, rfftplan)
                P = randn(Complex{Float64}, size(fd))
                Q = randn(Complex{Float64}, size(fd))
                fill!(W, 0)
                for j in 1:NLj, k in 1:prod(fdims)
                    stored = k + prod(fdims)*(j - 1)
                    offset = prod(tdims)*(j - 1)
                    W[JosephsonCircuits.fullgridplace(k, fdims, tdims) +
                        offset] += P[stored]
                    W[JosephsonCircuits.fullgridplace(-k, fdims, tdims) +
                        offset] += Q[stored]
                end
                mul!(alpha, fftplan, W)
                rmul!(alpha, 1/prod(tdims))
                @test isapprox(sum(flat(P) .* flat(fd)) + sum(flat(Q) .* conj.(flat(fd))),
                    sum(flat(alpha) .* flat(td)), rtol = 1e-12)
            end
        end
    end
end
