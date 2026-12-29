# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test

using Random, Statistics, LinearAlgebra
using Distributions
using StableRNGs
using IntervalSets: (..)

import MeasureBase
using MeasureBase: AbstractMeasure, AsMeasure, asmeasure
using MeasureBase: StdUniform, StdNormal, StdExponential, StdLogistic
using MeasureBase: SuperpositionMeasure, PushforwardMeasure, ProductMeasure
using MeasureBase: logdensityof, massof, insupportof


@testset "conversions" begin
    stblrng() = StableRNG(789990641)

    function test_conversion(d::Distribution, ::Type{M}; wrappable::Bool = false) where {M}
        @testset "conversion $(typeof(d).name) <-> $M" begin
            m = asmeasure(d)
            @test m isa M
            @test typeof(convert(AbstractMeasure, d)) === typeof(m)
            wrappable || @test_throws ArgumentError AsMeasure{typeof(d)}(d)

            d2 = convert(Distribution, m)
            @test d2 isa Distribution
            @test typeof(Distributions.Distribution(m)) === typeof(d2)

            for x in (rand(stblrng(), d) for _ in 1:10)
                @test logdensityof(m, x) ≈ logpdf(d, x)
                @test logpdf(d2, x) ≈ logpdf(d, x)
                @test insupportof(m, x) != false
            end

            x = rand(stblrng(), Float64, m)
            # Tuple-marginal product measures have tuple variates:
            x isa Tuple ? (@test length(x) == length(d)) : (@test size(x) == size(d))
            @test insupportof(m, x) != false
        end
    end

    @testset "Dirac" begin
        d = Distributions.Dirac(4.2)
        m = @inferred asmeasure(d)
        @test m === MeasureBase.Dirac(4.2)
        @test_throws ArgumentError AsMeasure{typeof(d)}(d)
        @test @inferred(Distributions.Distribution(m)) === d
        @test @inferred(convert(Distribution, m)) === d
        @test_throws ArgumentError convert(Distribution, MeasureBase.Dirac([3]))
    end

    @testset "products" begin
        test_conversion(product_distribution(Weibull.([0.7, 1.1, 1.3])), ProductMeasure)
        test_conversion(product_distribution(Poisson.([0.7, 1.4])), ProductMeasure)
        test_conversion(product_distribution([Poisson(3), Distributions.Dirac(3)]), ProductMeasure)

        if isdefined(Distributions, :ProductDistribution)
            test_conversion(product_distribution(Weibull(0.7), Exponential(1.3)), ProductMeasure)
            test_conversion(product_distribution(Poisson(3), Distributions.Dirac(3)), ProductMeasure)
        end
    end

    @testset "reshaped" begin
        test_conversion(reshape(MvNormal([0.7, 0.9], [1.4 0.5; 0.5 1.1]), 1, 2), PushforwardMeasure)
        test_conversion(reshape(product_distribution(Weibull.([0.7, 1.1, 1.3, 0.9, 1.2, 0.8])), 2, 3), PushforwardMeasure)
    end

    @testset "mixtures" begin
        # Continuous univariate mixtures stay wrapped (for their cdf-based
        # transports), other mixtures become superpositions:
        test_conversion(MixtureModel([Normal(-1.0, 1.0), Normal(2.0, 3.0)], [0.3, 0.7]), DistributionMeasure; wrappable = true)
        test_conversion(MixtureModel([Normal(-2.0, 1.0), Normal(0.0, 2.0), Normal(3.0, 1.0)], [0.2, 0.5, 0.3]), DistributionMeasure; wrappable = true)
        test_conversion(MixtureModel([Exponential(0.3), Weibull(2.0, 1.0)], [0.4, 0.6]), DistributionMeasure; wrappable = true)
        test_conversion(UnivariateGMM([-1.0, 2.0], [1.0, 0.5], Categorical([0.4, 0.6])), DistributionMeasure; wrappable = true)
        test_conversion(MixtureModel([MvNormal([0.0, 0.0], I(2)), MvNormal([2.0, 2.0], 2 * I(2))], [0.3, 0.7]), SuperpositionMeasure; wrappable = true)
        test_conversion(MixtureModel([Poisson(1.0), Poisson(4.0)], [0.3, 0.7]), SuperpositionMeasure; wrappable = true)

        d = MixtureModel([Normal(-1.0, 1.0), Normal(2.0, 3.0)], [0.3, 0.7])
        m = asmeasure(d)
        @test probs(convert(Distribution, m)) ≈ probs(d)
        @test MeasureBase.dynamic(massof(m)) ≈ 1
        @test massof(asmeasure(Normal())) == 1
        @test mean(rand(stblrng(), Float64, m^1000)) ≈ mean(d) atol = 0.3

        # Hand-built superpositions of weighted probability measures behave
        # like mixtures:
        m2 = 0.3 * asmeasure(Normal(-1.0, 1.0)) + 0.7 * asmeasure(Normal(2.0, 3.0))
        for x in (rand(stblrng(), d) for _ in 1:10)
            @test logdensityof(m2, x) ≈ logpdf(d, x)
        end
    end

    @testset "censored" begin
        using MeasureBase: logdensity_rel, transport_to
        # Censored continuous distributions have atoms at their finite bounds:
        for d in (censored(Normal(), -1.0, 1.0), censored(Gamma(2.0, 1.5), 0.5, 4.0), censored(Normal(0.3, 2.0); upper = 1.0),
                  censored(Normal(), -Inf, 1.0), censored(Normal(); lower = -1.0), censored(Exponential(), 0.0, 2.0))
            m = asmeasure(d)
            @test m isa SuperpositionMeasure && massof(m) ≈ 1
            for x in (-2.0, -1.0, 0.0, 0.5, 1.0, 2.0, 4.0, 5.0)
                @test logdensityof(m, x) ≈ logpdf(d, x) || logdensityof(m, x) == logpdf(d, x) == -Inf
            end
            d2 = convert(Distribution, m)
            @test d2 isa Distributions.Censored && all(x -> logpdf(d2, x) ≈ logpdf(d, x) || logpdf(d2, x) == logpdf(d, x), (-1.0, 0.5, 1.0, 2.0))
            @test_throws ArgumentError transport_to(StdNormal(), m)(0.3)
        end
        d = censored(Normal(), -1.0, 1.0)
        m = asmeasure(d)
        @test convert(Distribution, m) == d
        @test logdensity_rel(m, asmeasure(Normal()), 1.0) == Inf
        @test logdensity_rel(m, asmeasure(Normal()), 0.5) ≈ 0
        X = rand(stblrng(), m^10^4)
        @test count(==(1.0), X) / 10^4 ≈ ccdf(Normal(), 1.0) atol = 0.02
        @test count(==(-1.0), X) / 10^4 ≈ cdf(Normal(), -1.0) atol = 0.02
        @test all(x -> -1 <= x <= 1, X)
        @test count(==(1), rand(stblrng(), Float32, m^10^3)) > 0
        t, lower, upper = m.components
        @test convert(Distribution, MeasureBase.superpose(t, upper, lower)) == d
        @test_throws ArgumentError convert(Distribution, MeasureBase.superpose(t, lower))
        @test_throws ArgumentError convert(Distribution, MeasureBase.superpose(t, upper))
        deep = asmeasure(censored(Normal(), 39.0, 40.0))
        t_deep, left, right = deep.components
        @test_throws ArgumentError convert(Distribution, MeasureBase.superpose(t_deep, left, 2 * right))
        # Superpositions with other atoms aren't censored distributions:
        @test_throws ArgumentError convert(Distribution, MeasureBase.superpose(truncate(asmeasure(Normal()), -1.0 .. 1.0), 0.5 * MeasureBase.Dirac(-1.0)))
    end
end
