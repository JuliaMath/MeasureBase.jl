# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test

using Random, Statistics
using LinearAlgebra: dot
using Adapt: adapt
using StableRNGs: StableRNG
using StructArrays: StructArray
using FillArrays: Fill
using ArraysOfArrays: flatview

using MeasureBase
using MeasureBase: GenContext, get_precision
using MeasureBase.HeterogeneousComputing: AbstractComputeUnit, get_compute_unit, rootrng
using MeasureBase: StdUniform, StdExponential, StdLogistic, StdNormal, Dirac
using MeasureBase: weightedmeasure, superpose, mcombine, mbind, productmeasure, pushfwd
using MeasureBase: rand_impl, batched_rand_impl, asmeasure, logdensities
using Distributions: Normal, MvNormal, Weibull, Poisson, logpdf
using JLArrays: JLArrays, JLArray, JLBackend
using FillArrays: Fill
using StaticArrays: SVector
using Static: static

struct NoBatchRandMeasure <: AbstractMeasure end
MeasureBase.rand_impl(ctx::GenContext, ::NoBatchRandMeasure) = 3 * rand(ctx)

struct NoRandMeasure <: AbstractMeasure end

@testset "batched rand" begin
    stblrng() = StableRNG(789)
    ctx() = GenContext{Float64}(stblrng())

    @testset "single variates as batches with zero batch dimensions" begin
        @test @inferred(batched_rand_impl(ctx(), StdNormal(), ())) isa Float64
        @test batched_rand_impl(ctx(), StdNormal(), ()) == rand(stblrng(), StdNormal())
        @test @inferred(batched_rand_impl(ctx(), StdExponential(), ())) isa Float64
        @test @inferred(batched_rand_impl(ctx(), StdLogistic(), ())) isa Float64
        @test @inferred(batched_rand_impl(ctx(), StdUniform(), ())) isa Float64
        @test @inferred(batched_rand_impl(ctx(), StdNormal()^3, ())) isa Vector{Float64}
        @test batched_rand_impl(ctx(), StdNormal()^3, ()) == rand(stblrng(), StdNormal()^3)
        @test batched_rand_impl(ctx(), (StdNormal()^2)^3, ()) == flatview(rand(stblrng(), (StdNormal()^2)^3))
        @test batched_rand_impl(ctx(), Dirac(2.5), ()) === 2.5
        @test batched_rand_impl(ctx(), Dirac([1.0, 2.0]), ()) == [1.0, 2.0]
        @test batched_rand_impl(ctx(), weightedmeasure(0.3, StdNormal()), ()) isa Float64
        @test batched_rand_impl(ctx(), pushfwd(exp, StdNormal()), ()) isa Float64
        @test batched_rand_impl(ctx(), pushfwd(Base.BroadcastFunction(exp), StdNormal()^2), ()) isa Vector{Float64}
        @test batched_rand_impl(ctx(), 0.5 * StdNormal() + 0.5 * Dirac(0.0), ()) isa Float64
        @test batched_rand_impl(ctx(), superpose(StdNormal(), StdUniform()), ()) isa Float64
        @test rand(ctx(), NoBatchRandMeasure()) isa Float64
        @test batched_rand_impl(ctx(), NoBatchRandMeasure(), (4,)) isa Vector{Float64}
        @test_throws ArgumentError rand(NoRandMeasure())
        @test_throws ArgumentError batched_rand_impl(ctx(), NoRandMeasure(), ())
        @test_throws ArgumentError batched_rand_impl(ctx(), NoRandMeasure(), (3,))
    end

    @testset "large static host draws" begin
        for (f, μ) in ((rand, StdUniform()), (randn, StdNormal()), (randexp, StdExponential()))
            samples = @inferred rand(Xoshiro(981), μ^static(256))
            @test samples isa SVector{256,Float64}
            rng = Xoshiro(981)
            @test samples == [f(rng, Float64) for _ in 1:256]
        end
    end

    @testset "integer draws" begin
        # Integer variates stay integers, also as sizes in binds:
        P = asmeasure(Poisson(3.0))
        @test rand(stblrng(), Float32, P) isa Int
        @test eltype(rand(stblrng(), Float32, P^3)) == Int
        m = mbind(n -> StdNormal()^n, P, tuple)
        n, x = rand(stblrng(), m)
        @test n isa Int && length(x) == n
        @test logdensityof(m, (n, x)) ≈ logpdf(Poisson(3.0), n) + sum(logdensityof.(StdNormal(), x))
        @test length(rand(stblrng(), mbind(n -> StdNormal()^n, P))) isa Int
        for λ in (0.0, 3.0)
            process = mbind(n -> StdUniform()^n, asmeasure(Poisson(λ)), vcat)
            events = rand(Xoshiro(981), process)
            @test first(events) == length(events) - 1
            @test all(t -> 0 <= t <= 1, events[2:end])
        end
    end

    @testset "structured batches" begin
        Pt = productmeasure((StdNormal(), StdExponential()^2))
        Xt = batched_rand_impl(ctx(), Pt, (5,))
        @test Xt isa Tuple && size(Xt[1]) == (5,) && size(Xt[2]) == (2, 5)
        xt = batched_rand_impl(ctx(), Pt, ())
        @test xt isa Tuple{Float64,Vector{Float64}} && xt == rand(stblrng(), Pt)
        XPt = rand(stblrng(), Pt^5)
        @test XPt isa StructArray && length(XPt) == 5
        @test XPt[2] isa Tuple{Float64,<:AbstractVector{Float64}} && length(XPt[2][2]) == 2
        @test logdensityof(Pt^5, collect(XPt)) ≈ sum(logdensityof.(Ref(Pt), XPt))
        Pn = productmeasure((a = StdNormal(), b = StdExponential()^2))
        Xn = batched_rand_impl(ctx(), Pn, (2, 3))
        @test Xn isa NamedTuple{(:a, :b)} && size(Xn.a) == (2, 3) && size(Xn.b) == (2, 2, 3)
        XPn = rand(stblrng(), Pn^4)
        @test XPn isa StructArray && XPn[1] isa NamedTuple{(:a, :b)}
        Pnn = productmeasure((a = StdNormal(), b = productmeasure((c = StdExponential()^2, d = productmeasure((StdUniform(), StdNormal()))))))
        XPnn = rand(stblrng(), Pnn^4)
        @test XPnn isa StructArray && length(XPnn) == 4
        @test XPnn[3] isa NamedTuple{(:a, :b)} && XPnn[3].b isa NamedTuple{(:c, :d)} && XPnn[3].b.d isa Tuple{Float64,Float64}
        @test length(XPnn[3].b.c) == 2
        @test logdensityof(Pnn^4, collect(XPnn)) ≈ sum(logdensityof.(Ref(Pnn), XPnn))

        mm = mcombine(merge, productmeasure((a = StdNormal(),)), productmeasure((b = StdUniform()^2,)))
        Xm = batched_rand_impl(ctx(), mm, (3,))
        @test Xm isa NamedTuple{(:a, :b)} && size(Xm.a) == (3,) && size(Xm.b) == (2, 3)
        @test batched_rand_impl(ctx(), mm, ()) == rand(stblrng(), mm)
        mt = mcombine(tuple, StdNormal(), StdUniform()^2)
        Xtt = batched_rand_impl(ctx(), mt, (3,))
        @test Xtt isa Tuple && size(Xtt[1]) == (3,) && size(Xtt[2]) == (2, 3)
        @test batched_rand_impl(ctx(), mt, ()) == rand(stblrng(), mt)
    end

    @testset "powers and value-dependent sizes" begin
        ragged = mbind(a -> StdNormal()^(a ? 1 : 2), Counting(Set((false, true))), vcat)
        Y = batched_rand_impl(ctx(), ragged, (16,))
        @test sort(unique(length.(Y))) == [2, 3]
        @test Y == rand(ctx(), ragged^16)

        f_β(a) = StdNormal()^length(a)
        μb = mbind(f_β, StdUniform()^1, vcat)
        x = rand(stblrng(), μb^3)
        @test x isa Vector{Vector{Float64}} && length(x) == 3 && all(length.(x) .== 2)
        X = batched_rand_impl(ctx(), μb^3, (4,))
        @test size(X) == (2, 3, 4)
        @test batched_rand_impl(ctx(), μb, ()) == rand(stblrng(), μb)
        @test size(batched_rand_impl(ctx(), (StdNormal()^2)^3, (4, 5))) == (2, 3, 4, 5)
        @test size(batched_rand_impl(ctx(), StdNormal()^(2, 3), (4,))) == (2, 3, 4)
    end

    @testset "empty batches keep the variate dimensions" begin
        b = mbind(a -> StdNormal()^2, StdNormal(), vcat)
        @test size(batched_rand_impl(ctx(), b, (0,))) == (3, 0)
        @test size(batched_rand_impl(ctx(), b, (3, 0))) == (3, 3, 0)
        @test size(batched_rand_impl(ctx(), mcombine(vcat, b, StdUniform()), (0,))) == (4, 0)
        @test size(batched_rand_impl(ctx(), NoBatchRandMeasure(), (0,))) == (0,)
    end

    @testset "moments of batches" begin
        n = 20_000
        X = batched_rand_impl(ctx(), superpose(StdNormal(), Dirac(3.0)), (n,))
        @test isapprox(mean(X), 1.5, atol = 0.05)
        Xs = batched_rand_impl(ctx(), 0.5 * StdNormal()^2 + 0.5 * Dirac([0.0, 0.0]), (n,))
        @test size(Xs) == (2, n) && isapprox(mean(Xs .== 0), 0.5, atol = 0.02)
        Xp = batched_rand_impl(ctx(), pushfwd(Base.BroadcastFunction(exp), StdNormal()^2), (n,))
        @test isapprox(mean(log.(Xp)), 0.0, atol = 0.03)
        Xd = batched_rand_impl(ctx(), MeasureBase.AsMeasure{Normal{Float64}}(Normal(1.0, 2.0)), (n,))
        @test Xd isa Vector{Float64} && isapprox(mean(Xd), 1.0, atol = 0.05)
        xd = batched_rand_impl(ctx(), MeasureBase.AsMeasure{Normal{Float64}}(Normal(1.0, 2.0)), ())
        @test xd isa Float64
        Xmv = batched_rand_impl(ctx(), MeasureBase.AsMeasure{typeof(MvNormal([1.0, 2.0], [1.0, 0.5]))}(MvNormal([1.0, 2.0], [1.0, 0.5])), (n,))
        @test size(Xmv) == (2, n) && isapprox(vec(mean(Xmv, dims = 2)), [1.0, 2.0], atol = 0.05)
    end

    @testset "constant batches" begin
        # Batches of point masses are fills on the host, so constants are
        # recognizable in batches:
        X = batched_rand_impl(ctx(), Dirac(2.5), (4,))
        @test X isa Fill{Float64} && X == fill(2.5, 4)
        @test batched_rand_impl(ctx(), Dirac(2.5), (static(3),)) === SVector(2.5, 2.5, 2.5)
        @test rand(Dirac(2.0)^3) isa Fill
        Xp = rand((Dirac(2.0)^3)^4)
        @test flatview(Xp) isa Fill && size(flatview(Xp)) == (3, 4) && all(==(2.0), flatview(Xp))
        @test flatview(rand(Dirac([1.0, 2.0])^3)) == [1.0 1.0 1.0; 2.0 2.0 2.0]
        P = productmeasure((a = StdNormal(), c = Dirac(2.0)))
        Xn = rand(ctx(), P^5)
        @test Xn.c isa Fill && all(==(2.0), Xn.c) && Xn.a isa Vector{Float64}
        @test logdensities(P, Xn) ≈ logdensityof.(Ref(P), Xn)
    end

    @testset "variates on device compute units" begin
        JLArrays.allowscalar(false)
        dctx = GenContext{Float32}(AbstractComputeUnit(JLBackend()))
        Random.seed!(MeasureBase.get_rng(dctx), 5678)
        n = 10_000
        for (μ, m) in (
            (StdNormal(), 0.0), (StdUniform(), 0.5), (StdExponential(), 1.0), (StdLogistic(), 0.0),
            (StdNormal()^3, 0.0), ((StdNormal()^2)^3, 0.0), (weightedmeasure(0.3, StdExponential()^2), 1.0),
            (mcombine(vcat, StdNormal()^2, StdUniform()^1), 1 / 6), (pushfwd(Base.BroadcastFunction(exp), StdNormal()^2), exp(0.5)),
            (superpose(StdNormal(), StdUniform()), 0.25), (0.5 * StdExponential() + 0.5 * Dirac(0.0f0), 0.5),
            (asmeasure(Normal(0.3, 1.7)), 0.3), (asmeasure(Weibull(1.4, 0.9)), mean(Weibull(1.4, 0.9))),
        )
            X = batched_rand_impl(dctx, μ, (n,))
            @test X isa JLArray{Float32}
            @test all(isfinite, Array(logdensities(μ, X)))
            @test isapprox(mean(Array(X)), m, atol = 0.05)
            @test get_precision(rand(dctx, μ)) == Float32
        end
        Pt = productmeasure((StdNormal(), StdExponential()^2))
        Xt = batched_rand_impl(dctx, Pt, (n,))
        @test Xt isa Tuple{JLArray{Float32,1},JLArray{Float32,2}} && size(Xt[2]) == (2, n)
        @test all(isfinite, Array(logdensities(Pt, Xt)))
        @test isapprox(mean(Array(Xt[2])), 1.0, atol = 0.05)
        Xc = batched_rand_impl(dctx, productmeasure((a = StdNormal(), c = Dirac(2.0f0))), (n,))
        @test Xc.c isa JLArray{Float32,1} && all(==(2.0f0), Array(Xc.c))

        point = [1.0, 2.0]
        spike = Dirac(point)
        x = rand(dctx, spike)
        @test x isa JLArray{Float64,1} && Array(x) == point
        @test rand(Dirac(x)) == point
        B = flatview(rand(dctx, spike^8))
        @test B isa JLArray{Float64,2} && Array(B) == repeat(point, 1, 8)

        chars = rand(dctx, Dirac('a')^3)
        @test chars isa JLArray && Array(chars) == fill('a', 3)
        @test_throws ErrorException rand(dctx, Dirac(:(a + b))^2)
        ragged = rand(dctx, (Dirac(Float32[1]) + Dirac(Float32[2, 3]))^16)
        @test ragged isa Vector{<:JLArray} && all(v -> Array(v) in ([1], [2, 3]), ragged)

        restricted = adapt(JLArray, restrict(==(point), spike))
        @test restricted.base.x isa JLArray && restricted.predicate.x isa JLArray
        @test logdensityof(restricted, x) == 0
        with_density = adapt(JLArray, mintegrate_exp(Base.Fix2(dot, point), spike))
        @test with_density.base.x isa JLArray && logdensityof(with_density.f).x isa JLArray
        @test logdensityof(with_density, x) == dot(point, point)
        for components in ((spike, Dirac(reverse(point))), [spike, Dirac(reverse(point))])
            mix = adapt(JLArray, SuperpositionMeasure(components))
            @test all(m -> m.x isa JLArray, mix.components)
            samples = Array(flatview(rand(dctx, mix^16)))
            @test all(v -> v == point || v == reverse(point), eachcol(samples))
        end

        # Variates generated one by one on the host are moved to the device:
        b = mbind(a -> StdNormal(), StdNormal())
        bv = mbind(a -> StdNormal()^2, StdNormal(), vcat)
        for (μ, sz) in ((b, (3,)), (NoBatchRandMeasure(), (3,)), (bv, (3, 3)), (mcombine(vcat, NoBatchRandMeasure()^2, StdNormal()^2), (4, 3)), (mcombine(vcat, bv^2, StdNormal()^2), (8, 3)))
            X = batched_rand_impl(dctx, μ, (3,))
            @test X isa JLArray{Float32} && size(X) == sz
        end
        Xb = batched_rand_impl(dctx, productmeasure((a = StdNormal(), b = b)), (3,))
        @test Xb.a isa JLArray{Float32,1} && Xb.b isa JLArray{Float32,1}
        @test rand(dctx, NoBatchRandMeasure()^3) isa JLArray{Float32,1}

        # Array products without fused kernels draw marginal by marginal
        # with the context:
        @test rand(dctx, productmeasure([StdNormal()^3, StdNormal()^3])) isa Vector{<:JLArray{Float32,1}}

        # RNGs with stream keys reproduce the draws on the compute unit:
        cunit = get_compute_unit(dctx)
        keyed_ctx(seed) = GenContext{Float32}(cunit, rootrng(cunit, seed))
        Xk = Array(batched_rand_impl(keyed_ctx(1), StdNormal()^2, (8,)))
        @test Array(batched_rand_impl(keyed_ctx(1), StdNormal()^2, (8,))) == Xk
        @test Array(batched_rand_impl(keyed_ctx(2), StdNormal()^2, (8,))) != Xk
    end

    @testset "fill marginals" begin
        # Each marginal draws its own variate:
        x = rand(StableRNG(789), MeasureBase.ProductMeasure(Fill(asmeasure(Poisson(20.0)), 50)))
        @test x isa Vector{Int} && length(x) == 50 && !allequal(x)
    end
end
