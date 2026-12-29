# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test

using Random
using LinearAlgebra: normalize
using StableRNGs: StableRNG
using AffineMaps: Mul, Add
import Distributions

using MeasureBase
using MeasureBase: StdExponential, StdNormal, StdUniform
using MeasureBase: mbind, mkernel, bindkernel, boundmeasure
using MeasureBase: pushfwd, productmeasure, transport_to, transportmeasure, localmeasure, weightedmeasure
using MeasureBase: superpose, massof, mcombine
import OneTwoMany
using InverseFunctions: inverse

# A value combination function with a specialized split:
struct _SwapCombine <: Function end
(::_SwapCombine)(a, b) = (b, a)
MeasureBase.tpmeasure_split_combined(::_SwapCombine, α::AbstractMeasure, ba::Tuple{Any,Any}) =
    (MeasureBase.transportmeasure(α, ba[2]), ba[2], ba[1])

@testset "bind" begin
    stblrng() = StableRNG(789990641)

    f_β(σ) = pushfwd(Mul(σ + 0.5), StdNormal())
    α = StdExponential()

    @testset "monadic bind" begin
        μ = mbind(f_β, α)
        @test μ isa MeasureBase.Bind
        @test boundmeasure(μ) === α
        @test bindkernel(μ) isa MeasureBase.MKernel
        @test mbind(bindkernel(μ), α) == μ
        @test mbind(f_β)(α) == μ

        a = rand(stblrng(), Float64, α)
        b = rand(copy(stblrng()), Float64, μ)  # not comparable directly, just smoke:
        @test rand(stblrng(), Float64, μ) isa Real

        @test MeasureBase.insupportof(μ, 0.4) isa MeasureBase.NoFastInsupport
        @test MeasureBase.getdof(μ) isa MeasureBase.NoDOF
        @test_throws ArgumentError basemeasure(μ)
        @test_throws ArgumentError MeasureBase.rootmeasure(μ)
    end

    @testset "mbind with tuple and Pair" begin
        for f_c in (tuple, Pair)
            μ = mbind(f_β, α, f_c)
            ab = rand(stblrng(), Float64, μ)
            a, b = f_c === tuple ? ab : (ab.first, ab.second)
            @test logdensityof(μ, ab) ≈ logdensityof(α, a) + logdensityof(f_β(a), b)

            tpm = transportmeasure(μ, ab)
            @test logdensityof(tpm, ab) ≈ logdensityof(μ, ab)
            @test localmeasure(μ, ab) == tpm
        end
    end

    @testset "mbind with vcat" begin
        αv = StdExponential()^1
        f_βv(a) = pushfwd(Mul(a[1] + 0.5), StdNormal())^2
        μ = mbind(f_βv, αv, vcat)

        xy = rand(stblrng(), Float64, μ)
        @test xy isa AbstractVector{<:Real} && length(xy) == 3
        a, b = xy[1:1], xy[2:3]
        @test logdensityof(μ, xy) ≈ logdensityof(αv, a) + logdensityof(f_βv(a), b)

        # Transport to and from a standard measure, dof of μ is not fast-computable:
        y = transport_to(StdUniform()^3, μ)(xy)
        @test y isa AbstractVector{<:Real} && length(y) == 3
        @test all(u -> 0 <= u <= 1, y)
        xy_reco = transport_to(μ, StdUniform()^3)(y)
        @test xy_reco ≈ xy

        # Streams too short for the primary variate:
        μs = mbind(x -> StdNormal()^2, StdNormal(), vcat)
        @test_throws ArgumentError logdensityof(μs, Float64[])
        @test_throws ArgumentError transport_to(StdUniform()^3, μs)(Float64[])

        # Transport between two measures of unknown DOF (standard pivot):
        μ2 = mbind(f_βv, StdUniform()^1, vcat)
        xy2 = transport_to(μ2, μ)(xy)
        @test xy2 isa AbstractVector{<:Real} && length(xy2) == 3
        @test transport_to(μ, μ2)(xy2) ≈ xy
        @test logdensityof(μ2, xy2) isa Real

        # Transport between known-DOF and unknown-DOF measures (standard pivot):
        ν_known = productmeasure((StdNormal(), StdNormal(), StdNormal()))
        z = transport_to(ν_known, μ)(xy)
        @test z isa Tuple{Vararg{Real,3}}
        @test collect(transport_to(μ, ν_known)(z)) ≈ xy

        # DOF mismatches must not go unnoticed:
        @test_throws ArgumentError transport_to(StdUniform()^5, μ)(xy)
        @test_throws ArgumentError transport_to(StdUniform()^2, μ)(xy)

        # Scalar-variate primary measures work in vcat streams:
        f_βs(a) = pushfwd(Mul(abs(a) + 0.5), StdNormal())^2
        μsc = mbind(f_βs, StdExponential(), vcat)
        xys = rand(stblrng(), Float64, μsc)
        @test xys isa AbstractVector{<:Real} && length(xys) == 3
        @test logdensityof(μsc, xys) ≈
              logdensityof(StdExponential(), xys[1]) + logdensityof(f_βs(xys[1]), xys[2:3])
        ysc = transport_to(StdUniform()^3, μsc)(xys)
        @test transport_to(μsc, StdUniform()^3)(ysc) ≈ xys

        # Nested binds evaluate in a single with-rest pass:
        μnest = mbind(f_βv, μ, vcat)
        xyz = rand(stblrng(), Float64, μnest)
        @test length(xyz) == 5
        an, bn = xyz[1:3], xyz[4:5]
        @test logdensityof(μnest, xyz) ≈ logdensityof(μ, an) + logdensityof(f_βv(an), bn)

        # Variates that are too long must not go unnoticed:
        @test_throws ArgumentError logdensityof(μ, vcat(xy, [0.5]))

        # Products of same-typed unknown-DOF marginals transport type-stably:
        P = productmeasure([μ, μ])
        yP = rand(stblrng(), Float64, P)
        z = transport_to(StdUniform()^6, P)(yP)
        @test z isa AbstractVector{<:Real} && length(z) == 6
        yP_reco, rest = MeasureBase.transport_from_std_with_rest(StdUniform, P, z)
        @test yP_reco isa Vector{<:AbstractVector{Float64}}
        @test yP_reco ≈ yP && isempty(rest)
        @test logdensityof(P, yP) ≈ logdensityof(μ, yP[1]) + logdensityof(μ, yP[2])

        # Products with value-dependent marginal sizes, in all marginal
        # container flavors:
        Pt = productmeasure((μ, μ))
        yt = rand(stblrng(), Float64, Pt)
        @test logdensityof(Pt, yt) ≈ logdensityof(μ, yt[1]) + logdensityof(μ, yt[2])
        zt = transport_to(StdUniform()^6, Pt)(yt)
        yt_reco = transport_to(Pt, StdUniform()^6)(zt)
        @test all(map(≈, yt_reco, yt))

        Pnt = productmeasure((a = StdNormal(), b = μ))
        ynt = rand(stblrng(), Float64, Pnt)
        @test logdensityof(Pnt, ynt) ≈
              logdensityof(StdNormal(), ynt.a) + logdensityof(μ, ynt.b)
        znt = transport_to(StdUniform()^4, Pnt)(ynt)
        ynt_reco = transport_to(Pnt, StdUniform()^4)(znt)
        @test ynt_reco.a ≈ ynt.a && ynt_reco.b ≈ ynt.b
    end

    @testset "primary variate layout in vcat streams" begin
        N, E = StdNormal(), StdExponential()
        U(n) = StdUniform()^n
        # The kernel records the primary variates it sees:
        function check_layout(α, f, n, a_ref)
            seen = Any[]
            B = mbind(a -> (push!(seen, a); f(a)), α, vcat)
            x = rand(stblrng(), B)
            ℓ_ref = logdensityof(α, a_ref(x)) + logdensityof(f(a_ref(x)), x[(n + 1):end])
            @test logdensityof(B, x) ≈ ℓ_ref
            u = transport_to(U(length(x)), B)(x)
            @test transport_to(B, U(length(x)))(u) ≈ x
            flat(a::Number) = [a]
            flat(a) = reduce(vcat, [flat(ai) for ai in a])
            @test all(a -> flat(a) ≈ flat(first(seen)), seen)
            @test all(a -> typeof(a).name === typeof(first(seen)).name, seen)
        end
        # Nested powers give arrays of arrays:
        check_layout((N^2)^3, a -> N^length(a), 6, x -> [x[1:2], x[3:4], x[5:6]])
        # Tuple products give tuples:
        check_layout(productmeasure((N, E^2)), a -> N^(length(a[2]) + 1), 3, x -> (x[1], x[2:3]))
        # Powers of tuple products give struct arrays of tuples:
        P3 = productmeasure((N, E))^3
        check_layout(P3, a -> N^length(a), 6, x -> rand(stblrng(), P3))
    end

    @testset "mbind with merge" begin
        αnt = productmeasure((position = StdNormal(),))
        f_βnt(a) = productmeasure((
            noise = pushfwd(Mul(abs(a.position) + 0.5), StdExponential()),
        ))
        μ = mbind(f_βnt, αnt, merge)

        x = rand(stblrng(), Float64, μ)
        @test x isa NamedTuple{(:position, :noise)}
        @test logdensityof(μ, x) ≈
              logdensityof(αnt, (position = x.position,)) +
              logdensityof(f_βnt(x), (noise = x.noise,))

        y = transport_to(StdUniform()^2, μ)(x)
        @test y isa AbstractVector{<:Real} && length(y) == 2
        x_reco = transport_to(μ, StdUniform()^2)(y)
        @test x_reco.position ≈ x.position && x_reco.noise ≈ x.noise

        # Stream names come from the measures where they are declared, so
        # primary measures without random variates are fine:
        αr = productmeasure((position = MeasureBase.restrict(x -> x > 0, StdNormal()),))
        μr = mbind(f_βnt, αr, merge)
        @test logdensityof(μr, (position = 0.3, noise = 0.2)) ≈
              logdensityof(StdNormal(), 0.3) + logdensityof(f_βnt((position = 0.3,)), (noise = 0.2,))
        @test logdensityof(μr, (position = -0.3, noise = 0.2)) == -Inf
        @test logdensities(μr, (position = [0.3, -0.3], noise = [0.2, 0.2])) ≈
              [logdensityof(μr, (position = 0.3, noise = 0.2)), -Inf]
    end

    @testset "powers and products of binds" begin
        ℓN(x) = -x^2 / 2 - log(2π) / 2
        joint_ld(a, b) = ℓN(a) + ℓN(b - a)
        k(a) = pushfwd(Add(a), StdNormal())
        bt = mbind(k, StdNormal(), tuple)
        X = rand(stblrng(), bt^3)
        @test X isa AbstractVector{<:Tuple{Real,Real}}
        ref = sum(x -> joint_ld(x...), X)
        @test logdensityof(bt^3, X) ≈ ref
        @test logdensityof(productmeasure(fill(bt, 3)), X) ≈ ref
        @test logdensities(bt, X) ≈ [joint_ld(x...) for x in X]
        @test logdensities(bt, (0.1, 0.4)) ≈ joint_ld(0.1, 0.4)
        @test_throws ArgumentError logdensities(bt, ([0.0], [0.0, 1.0]))
        @test_throws ArgumentError logdensities(bt, ([0.0, 1.0], [0.0]))
        @test_throws ArgumentError logdensities(mbind(Returns(StdNormal()), StdNormal()^2, tuple), (zeros(3, 2), zeros(2)))
        bv = mbind(Returns(StdNormal()^2), StdNormal(), tuple)
        @test logdensities(bv, (zeros(3), zeros(2, 3))) ≈ fill(3 * ℓN(0.0), 3)
        bn = mbind(Returns(productmeasure((b = StdNormal(),))), StdNormal(), tuple)
        @test_throws ArgumentError logdensities(bn, (zeros(2), (b = zeros(3),)))
        @test logdensityof((bt^3)^2, rand(stblrng(), (bt^3)^2)) isa Real
        @test logdensities(mbind(k, StdExponential(), tuple), ([0.5, -1.0], [0.2, 0.3])) ≈ [-0.5 + ℓN(-0.3), -Inf]

        # Transports of powers of binds, element by element:
        for b in (bt, mbind(k, StdNormal(), vcat), mbind(k, StdNormal(), Pair))
            f = transport_to(StdNormal()^6, b^3)
            x = rand(stblrng(), b^3)
            z = f(x)
            @test z ≈ reduce(vcat, map(xi -> transport_to(StdNormal()^2, b)(xi), x))
            @test all(map((y, xi) -> all(collect(y) .≈ collect(xi)), inverse(f)(z), x))
            @test transports(f, [x, x]) ≈ [z, z]
        end
    end

    @testset "relative densities of measures composed of binds" begin
        ℓN(x, m = 0.0, s = 1.0) = -((x - m) / s)^2 / 2 - log(s) - log(2π) / 2
        k(s) = a -> pushfwd(Add(a), pushfwd(Mul(s), StdNormal()))
        bt, bt2 = mbind(k(1.0), StdNormal(), tuple), mbind(k(2.0), StdNormal(), tuple)
        x = (0.3, 1.0)
        ℓ1, ℓ2 = ℓN(0.3) + ℓN(1.0, 0.3), ℓN(0.3) + ℓN(1.0, 0.3, 2.0)
        @test logdensity_rel(MeasureBase.mintegrate_exp(x -> -x[2]^2, bt), bt, x) ≈ -1
        @test logdensity_rel(weightedmeasure(log(2), bt), bt, x) ≈ log(2)
        @test logdensity_rel(productmeasure((bt, StdNormal())), productmeasure((bt2, StdNormal())), (x, 0.1)) ≈ ℓ1 - ℓ2
        @test logdensity_rel(productmeasure([bt, bt]), productmeasure([bt2, bt2]), [x, x]) ≈ 2 * (ℓ1 - ℓ2)
        @test logdensityof(superpose(bt, bt2), x) ≈ log(exp(ℓ1) + exp(ℓ2))
        @test logdensityof(superpose(bt, bt), x) ≈ ℓ1 + log(2)
        @test logdensityof(MeasureBase.restrict(x -> x[1] > 0, bt), x) ≈ ℓ1
        @test logdensityof(MeasureBase.restrict(x -> x[1] > 0, bt), (-0.3, 1.0)) == -Inf
        m = mcombine(tuple, bt, StdNormal())
        @test logdensity_rel(m, m, (x, 0.1)) == 0

        bv = mbind(k(1.0), StdNormal(), vcat)
        bm = mbind(a -> productmeasure((b = k(1.0)(a.a),)), productmeasure((a = StdNormal(),)), merge)
        for (b, y) in ((bv, [0.3, 1.0]), (bm, (a = 0.3, b = 1.0)))
            @test logdensity_rel(weightedmeasure(log(2), b), b, y) ≈ log(2)
            @test logdensityof(superpose(b, b), y) ≈ ℓ1 + log(2)
            @test logdensity_rel(MeasureBase.mintegrate_exp(_ -> -1.0, b), b, y) ≈ -1
        end
        bv2 = mbind(k(2.0), StdNormal(), vcat)
        @test logdensity_rel(mcombine(vcat, bv, StdNormal()), mcombine(vcat, bv2, StdNormal()), [0.3, 1.0, 0.1]) ≈ ℓ1 - ℓ2
    end

    @testset "relative support at zero density" begin
        endpoint = asmeasure(Distributions.Beta(2.0, 1.0))
        shifted = asmeasure(Distributions.Uniform(2.0, 3.0))
        z = StdNormal()
        b = mbind(Returns(z), endpoint, tuple)
        q = productmeasure((shifted, z))
        x = (0.0, 0.0)
        @test logdensity_rel(b, q, x) == Inf
        @test logdensity_rel(q, b, x) == -Inf
        @test isnan(logdensity_rel(mbind(Returns(shifted), endpoint, tuple), q, x))

        conditional = mbind(Returns(productmeasure((b = endpoint,))), productmeasure((a = z,)), merge)
        outside = productmeasure((a = z, b = shifted))
        @test logdensity_rel(conditional, outside, (a = 0.0, b = 0.0)) == Inf

        flat = mbind(a -> z^Int(a.n), productmeasure((n = z, x = endpoint)), vcat)
        other = mcombine(vcat, productmeasure((n = z, x = shifted)), z)
        @test logdensity_rel(flat, other, [1.0, 0.0, 0.0]) == Inf
        @test logdensity_rel(flat, flat, [1.0, 0.5, 0.0]) == 0
        weighted = mbind(Returns(z), 2productmeasure((z, z)), vcat)
        @test logdensity_rel(weighted, weighted, zeros(3)) == 0
        nested = mbind(a -> z^length(a), (z^2)^3, vcat)
        @test logdensity_rel(nested, nested, zeros(9)) == 0

        projected = mbind(a -> (1 + a) * z, endpoint, OneTwoMany.firstarg)
        @test logdensity_rel(projected, shifted, 0.0) == Inf
        @test logdensity_rel(projected, endpoint, 0.5) ≈ log(1.5)
        zero_mass = mbind(Returns(0 * z), z, OneTwoMany.firstarg)
        @test isnan(logdensity_rel(zero_mass, shifted, 0.0))
        unknown = mbind(Returns(MeasureBase.restrict(>(0), z)), z, OneTwoMany.firstarg)
        @test_throws ArgumentError logdensity_rel(unknown, shifted, 0.0)
    end

    @testset "transformed bind atoms" begin
        scale = Base.BroadcastFunction(Mul(0.1))
        count = Counting(3:3)
        for (μ, i) in ((mbind(n -> StdNormal()^Int(n), count, vcat), 1),
                       (mbind(_ -> count, StdNormal(), vcat), 2))
            ν = pushfwd(scale, μ)
            y = rand(stblrng(), Float32, ν)
            @test y[i] == 0.1 * 3
            z = deleteat!(copy(y), i) ./ 0.1
            ℓ = -(length(z) * log(2π) + sum(abs2, z)) / 2
            @test logdensityof(ν, y) ≈ ℓ
            @test logdensity_rel(ν, ν, y) == 0
            other = copy(y)
            other[i] = nextfloat(y[i])
            @test logdensities(ν, hcat(y, other)) ≈ [ℓ, -Inf]
            @test isnan(logdensity_rel(ν, ν, other))
        end
        joint = pushfwd(scale, mbind(_ -> count, StdNormal(), tuple))
        a, b = rand(stblrng(), Float32, joint)
        @test a === Float32(0.1 * rand(stblrng(), Float32, StdNormal()))
        @test b == 0.1 * 3
        @test logdensities(joint, ([0.0, 0.0], [b, nextfloat(b)])) ≈ [-log(2π) / 2, -Inf]

        primary = mbind(Returns(StdNormal()), count^2, vcat)
        carried = pushfwd(scale, primary, PushfwdRootMeasure())
        y = scale([3.0, 3.0, 0.0])
        @test logdensities(carried, hcat(y, y)) ≈ fill(-log(2π) / 2, 2)
        narrow = Base.BroadcastFunction(Mul(0.1f0))
        @test logdensityof(pushfwd(narrow, primary), narrow([3., 3., 0.])) ≈ -log(2π) / 2
        vector = pushfwd(Base.BroadcastFunction(exp), mbind(Returns(StdNormal()^2), count, tuple))
        @test logdensityof(vector, (exp(3.0), ones(2))) ≈ -log(2π)
        finite = mbind(x -> (1 + x) * Dirac(x), Dirac(1) + Dirac(3), tuple)
        image = normalize(pushfwd(scale, finite))
        @test densityof(image, (0.1 * 3, 0.1 * 3)) ≈ 2 / 3
    end

    @testset "conditional exclusion at a singular primary" begin
        singular = mintegrate_exp(x -> -log(abs(x)) / 2, StdUniform())
        b = mbind(Returns(StdUniform()), singular, tuple)
        @test logdensityof(b, (0.0, 2.0)) == -Inf
        @test logdensityof(b, (0.0, 0.5)) == Inf
        stream = mcombine(vcat, mbind(Returns(StdUniform()), singular, vcat), StdNormal())
        @test logdensityof(stream, [0.0, 2.0, 0.0]) == -Inf
        named = mbind(Returns(productmeasure((b = StdUniform(),))), productmeasure((a = singular,)), merge)
        @test logdensityof(mcombine(merge, named, productmeasure((c = StdNormal(),))), (a = 0.0, b = 2.0, c = 0.0)) == -Inf
    end

    @testset "densities outside of the primary support" begin
        # `log` throws for negative primary variates, the kernel must not be
        # evaluated there:
        k(a) = weightedmeasure(log(a), StdNormal())
        ℓ(a, b) = -a + log(a) + logdensityof(StdNormal(), b)
        for f_c in (tuple, Pair)
            μ = mbind(k, α, f_c)
            @test logdensityof(μ, f_c(-1.0, 0.0)) == -Inf
            @test logdensityof(μ, f_c(2.0, 0.5)) ≈ ℓ(2.0, 0.5)
        end
        μ_v = mbind(k, α, vcat)
        @test logdensityof(μ_v, [-1.0, 0.0]) == -Inf
        @test logdensity_rel(μ_v, mcombine(vcat, StdNormal(), StdNormal()), [-1.0, 0.0]) == -Inf
        @test logdensities(μ_v, [-1.0 2.0; 0.0 0.5]) ≈ [-Inf, ℓ(2.0, 0.5)]
        μ_m = mbind(a -> productmeasure((b = k(a.a),)), productmeasure((a = α,)), merge)
        @test logdensityof(μ_m, (a = -1.0, b = 0.0)) == -Inf
        @test logdensities(μ_m, (a = [-1.0, 2.0], b = [0.0, 0.5])) ≈ [-Inf, ℓ(2.0, 0.5)]
    end

    @testset "custom value combination functions" begin
        μ = mbind(f_β, α, _SwapCombine())
        ba = rand(stblrng(), μ)
        @test logdensityof(μ, ba) ≈ logdensityof(mbind(f_β, α, tuple), (ba[2], ba[1]))
        f = transport_to(StdUniform()^2, μ)
        @test f(ba) ≈ transport_to(StdUniform()^2, mbind(f_β, α, tuple))((ba[2], ba[1]))
        @test_throws ArgumentError logdensityof(mbind(f_β, α, (a, b) -> a + b), 1.0)

        primary = mbind(Returns(StdNormal()), StdNormal(), tuple)
        nested = mbind(Returns(StdNormal()), primary, _SwapCombine())
        x = (0.2, (0.3, 0.4))
        @test logdensityof(nested, x) ≈ sum(v -> logdensityof(StdNormal(), v), (0.2, 0.3, 0.4))
        @test transport_to(StdNormal()^3, nested)(x) ≈ [0.3, 0.4, 0.2]
    end

    @testset "kernel accessors" begin
        kernelmeasure, valuecombinator = MeasureBase.kernelmeasure, MeasureBase.valuecombinator
        μ = mbind(f_β, α, tuple)
        f_k = bindkernel(μ)
        @test kernelmeasure(f_k, 0.7) == f_β(0.7)
        @test kernelmeasure(f_β, 0.7) == f_β(0.7)
        @test kernelmeasure(mkernel(f_β), 0.7) == f_β(0.7)
        # The kernel itself returns the combined measure, `kernelmeasure` not:
        @test f_k(0.7) == mcombine(tuple, MeasureBase.Dirac(0.7), f_β(0.7))
        @test kernelmeasure(a -> StdNormal(), 0.7) === StdNormal()
        @test valuecombinator(μ) === tuple
        @test valuecombinator(f_k) === tuple
        @test valuecombinator(mkernel(f_β)) === OneTwoMany.secondarg
        @test valuecombinator(mbind(f_β, α, vcat)) === vcat

        ab = rand(stblrng(), Float64, μ)
        @test logdensityof(μ, ab) ≈
              logdensityof(boundmeasure(μ), ab[1]) + logdensityof(kernelmeasure(f_k, ab[1]), ab[2])
    end

    @testset "mbind with Dirac" begin
        @test mbind(f_β, MeasureBase.Dirac(1.5)) == asmeasure(f_β(1.5))
        μ = mbind(f_β, MeasureBase.Dirac(1.5), tuple)
        ab = rand(stblrng(), Float64, μ)
        @test ab[1] == 1.5
    end

    @testset "masses of binds and projections" begin
        D = MeasureBase.Dirac
        k(x) = (1 + 8x) * D(x)
        # On finite spaces, the mass is the sum of the densities over the atoms:
        a = superpose(2D(0.0), 3D(1.0))
        μ = mbind(k, a, tuple)
        @test massof(μ) ≈ 2 * 1 + 3 * 9
        @test sum(x -> exp(logdensityof(μ, (x, x))), (0.0, 1.0)) ≈ massof(μ)
        μ1 = mbind(k, a, OneTwoMany.firstarg)
        @test massof(μ1) ≈ massof(μ)
        @test sum(x -> exp(logdensityof(μ1, x)), (0.0, 1.0)) ≈ massof(μ1)
        @test massof(mbind(x -> 3D(1.0), 2D(0.0), OneTwoMany.firstarg)) ≈ 6
        @test logdensityof(mbind(x -> 2 * StdNormal(), α, OneTwoMany.firstarg), 0.3) ≈ log(2) + logdensityof(α, 0.3)
        @test massof(mbind(f_β, α)) isa MeasureBase.UnknownMass

        for w in (98f0, -110f0, 800.0, -800.0)
            prior = D(0) + D(1)
            kernel = a -> weightedmeasure(w + a, D(a))
            b = mbind(kernel, prior, tuple)
            projected = mbind(kernel, prior, OneTwoMany.firstarg)
            prob = exp(1) / (1 + exp(1))
            @test massof(b) ≈ exp(Float64(w)) * (1 + exp(1))
            @test logdensityof(projected, 1) ≈ w + 1
            @test densityof(normalize(projected), 1) ≈ prob
            @test densityof(normalize(b), (1, 1)) ≈ prob
            mix = normalize(superpose(b, weightedmeasure(w, D((2, 2)))))
            @test densityof(mix, (2, 2)) ≈ inv(2 + exp(1))
            draws = rand(Xoshiro(981), normalize(b)^4096)
            @test count(==((1, 1)), draws) / length(draws) ≈ prob atol = 0.04
        end
        # The first atom's weight underflows before its kernel restores it.
        prior = superpose(weightedmeasure(-800.0, D(1)), weightedmeasure(-100.0, D(2)))
        joint = mbind(x -> weightedmeasure(x == 1 ? 700.0 : 0.0, D(0)), prior, tuple)
        @test massof(joint) ≈ 2 * exp(-100)
        @test logdensityof(normalize(joint), (1, 0)) ≈ -log(2)
        for w in (-Inf, Inf)
            bad = mbind(a -> weightedmeasure(w, D(a)), D(0) + D(1), tuple)
            @test_throws ArgumentError normalize(bad)
        end
        # Ancestral sampling of the normalized laws of the components, the
        # primary variates follow the normalized law of `a`:
        p = normalize(mbind(x -> (1 + 9x) * D(x), D(0) + D(1), tuple))
        @test densityof(p, (1, 1)) ≈ 10 / 11
        @test count(==((1, 1)), rand(Xoshiro(981), p^16384)) / 16384 ≈ 10 / 11 atol = 0.012
        rng = Xoshiro(771)
        @test count(_ -> rand(rng, normalize(μ))[1] == 1, 1:8192) / 8192 ≈ 27 / 29 atol = 0.016
        joint = mbind(x -> (1 + 9x) * D(x), D(0) + D(1), tuple)
        for (m, event, prob) in (
            (joint^1, v -> only(v) == (1, 1), 10 / 11),
            (productmeasure((D(2), joint)), v -> last(v) == (1, 1), 10 / 11),
            (pushfwd(first, joint), isone, 10 / 11),
            (joint + D((2, 2)), v -> v == (1, 1), 10 / 12),
            (2joint + D((2, 2)), v -> v == (1, 1), 20 / 23),
        )
            rng = Xoshiro(981)
            p_m = normalize(m)
            @test count(_ -> event(rand(rng, p_m)), 1:4096) / 4096 ≈ prob atol = 0.03
            @test count(event, rand(Xoshiro(733), p_m^4096)) / 4096 ≈ prob atol = 0.03
        end
        atomic_prior = superpose(normalize(D(0) + D(1)), D(2))
        for (prior, kernel, total, prob) in (
            (atomic_prior, Returns(StdUniform()), 2, 1/2),
            (D(2.0) + StdUniform(), Returns(2 * StdUniform()), 4, 1/2),
            (atomic_prior, a -> (1 + a) * StdUniform(), 4.5, 2/3),
        )
            bind = mbind(kernel, prior, tuple)
            @test MeasureBase.dynamic(massof(bind)) ≈ total
            law = normalize(bind)
            @test densityof(law, (2, 0.5)) ≈ prob
            draws = rand(Xoshiro(981), law^4096)
            @test count(t -> first(t) == 2, draws) / length(draws) ≈ prob atol = 0.04
        end
        varying = normalize(mbind(x -> (1 + x) * D(x), StdUniform(), tuple))
        @test_throws ArgumentError rand(varying)
        @test_throws ArgumentError rand(varying^2)
        varying_joint = normalize(mbind(x -> (1 + x) * StdUniform(), StdUniform(), vcat))
        f = transport_to(StdUniform()^2, varying_joint)
        @test_throws ArgumentError f([0.5, 0.5])
        @test_throws ArgumentError inverse(f)([5/12, 0.5])
        @test_throws ArgumentError transport_to((StdUniform()^2)^1, varying_joint^1)([[0.5, 0.5]])
        atomic = normalize(mbind(x -> (1 + x) * StdUniform(), 2D(0.5), vcat))
        h = transport_to(StdUniform()^1, atomic)
        @test h([0.5, 0.3]) == [0.3]
        @test inverse(h)([0.3]) == [0.5, 0.3]
        for kernel in (x -> 2 * StdUniform(), Returns(3 * StdUniform()), x -> 2 * pushfwd(Add(x), StdUniform()))
            raw = mbind(kernel, StdUniform(), vcat)
            g = transport_to(StdUniform()^2, normalize(raw))
            x = [0.25, 0.5]
            @test g(x) ≈ transport_to(StdUniform()^2, raw)(x)
            @test inverse(g)(g(x)) ≈ x
        end
        rng = stblrng()
        @test count(_ -> rand(rng, μ)[1] == 1, 1:2000) / 2000 ≈ 3 / 5 atol = 0.05
    end
end
