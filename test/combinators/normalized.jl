using Test
using Random: MersenneTwister, Xoshiro

using MeasureBase
using MeasureBase: StdNormal, StdExponential, StdUniform, NormalizedMeasure, BoundedInts
using MeasureBase: normalize, massof, isnormalized, UnknownMass, mbind, weightedmeasure, logdensities
using MeasureBase: getdof, fast_dof, transports
using MeasureBase.Interface: test_transport, test_smf
using ChangesOfVariables: with_logabsdet_jacobian
using InverseFunctions: inverse
using AffineMaps: Add, Mul
using IntervalSets
using Static: static

# Midpoint rule on a uniform grid, exact to O(h²) for piecewise smooth
# integrands with jumps on grid points:
_midpoint_integral(f, a, b, n) = (h = (b - a) / n; h * sum(i -> f(a + (i - 0.5) * h), 1:n))

# Twice the standard exponential measure, with a transport, with and
# without a declared mass:
struct _TwiceStdExp{DeclaredMass} <: MeasureBase.AbstractMeasure end
MeasureBase.basemeasure(::_TwiceStdExp) = StdExponential()
MeasureBase.logdensity_def(::_TwiceStdExp, x) = log(2.0)
MeasureBase.insupportof(::_TwiceStdExp, x) = x >= 0
MeasureBase.mspace_flatsize(::Type{<:_TwiceStdExp}) = ()
MeasureBase.preferred_stdmeasure(::Type{<:_TwiceStdExp}) = StdExponential
MeasureBase.transport_to_std(::Type{StdExponential}, ::_TwiceStdExp, x) = x
MeasureBase.transport_from_std(::Type{StdExponential}, ::_TwiceStdExp, z) = z
MeasureBase.massof(::_TwiceStdExp{true}) = 2.0

@testset "normalize" begin
    @testset "known masses" begin
        @test @inferred(massof(Lebesgue(0 .. 2))) == 2
        @test massof(Lebesgue(1.0 .. 3.5)) == 2.5
        @test @inferred(massof(Counting(BoundedInts(0, 10)))) == 11
        @test massof(Counting(BoundedInts(3, 2))) == 0
        @test @inferred(massof(Counting(BoundedInts(static(1), static(4))))) === static(4)
        @test massof(Counting(BoundedInts(static(0), static(Inf)))) == Inf
        fractional = BoundedInts(0.5, 2.5)
        @test (minimum(fractional), maximum(fractional)) == (1, 2)
        @test massof(Counting(fractional)) == 2
        @test Set(rand(MersenneTwister(981), Counting(fractional)^32)) == Set((1, 2))
        empty_integers = BoundedInts(0.2, 0.7)
        @test isempty(empty_integers) && iszero(massof(Counting(empty_integers)))
        @test_throws ArgumentError rand(Counting(empty_integers))
        halfline = BoundedInts(0.2, Inf)
        @test MeasureBase.testvalue(halfline) == 1 && massof(Counting(halfline)) == Inf
        @test massof(Counting(1:4)) == 4 && massof(Counting(Set([1, 3]))) == 2
        @test massof(Counting()) == Inf
        @test @inferred(massof(3 * StdNormal())) ≈ 3
        @test @inferred(massof(productmeasure((2 * StdNormal(), Lebesgue(0 .. 3))))) ≈ 6
        @test @inferred(massof(Lebesgue(0 .. 2)^3)) == 8
        for x in (0//1, 1//2)
            p = productmeasure((Lebesgue((0//1) .. x), Lebesgue((0//1) .. (1//2))))
            @test @inferred(massof(p)) === x / 2
        end
        @test @inferred(massof(superpose(StdNormal(), 2 * Lebesgue(0 .. 2)))) ≈ 5
        @test @inferred(massof(StdNormal()^3)) === static(1.0)
        @test @inferred(massof(productmeasure((StdNormal(), restrict(x -> x > 0, StdNormal()))))) isa UnknownMass
    end

    @testset "large finite products" begin
        c = Counting(0:1)
        @test massof(c^128) == massof(productmeasure(fill(c, 128))) == 2.0^128
        @test massof(Counting(Set([0, 1]))^64) == 2.0^64
        binary = Counting(BoundedInts(static(0), static(1)))
        @test logdensityof(normalize(binary^128), zeros(Int, 128)) ≈ -128 * log(2)
        @test logdensityof(normalize(Counting(0:9)^40), zeros(Int, 40)) ≈ -40 * log(10)

        # Neither component fits in Float64, but they have equal mass.
        n = 1024
        other = fill(2, n)
        s = superpose(c^n, weightedmeasure(n * log(2), Dirac(other)))
        @test logdensityof(normalize(c^n), zeros(Int, n)) ≈ -n * log(2)
        @test logdensityof(normalize(s), other) ≈ -log(2)
        @test massof(weightedmeasure(-n * log(2), c^n)) ≈ 1

        # Two ordinary factors can give a subnormal intermediate product.
        a = weightedmeasure(-372.0, Dirac(0.0))
        p = productmeasure((a, a, weightedmeasure(700.0, Dirac(0.0)), StdNormal()))
        @test massof(p) ≈ exp(-44)
    end

    s = superpose(0.5 * StdNormal(), 2 * StdExponential())
    b = mbind(a -> pushfwd(Add(a), StdNormal()), StdNormal(), tuple)

    @testset "construction" begin
        @test @inferred(normalize(StdNormal())) === StdNormal()
        @test normalize(Dirac(1.5)) === Dirac(1.5)
        @test @inferred(normalize(3 * StdNormal())) === StdNormal()
        @test @inferred(normalize(s)) isa NormalizedMeasure{typeof(s),Float64}
        @test @inferred(normalize(b)) isa NormalizedMeasure{typeof(b),UnknownMass}
        for μ in (StdNormal(), Lebesgue(0 .. 2), s, b, Counting(BoundedInts(0, 10)))
            @test normalize(normalize(μ)) === normalize(μ)
            @test normalize(weightedmeasure(0.7, μ)) == normalize(μ)
            @test massof(normalize(μ)) == 1 && isnormalized(normalize(μ))
        end
        @test_throws ArgumentError normalize(Lebesgue())
        @test_throws ArgumentError normalize(Lebesgue(2 .. 1))
        @test_throws ArgumentError normalize(Counting())
        # Zero and infinite weights are rejected, not stripped:
        @test_throws ArgumentError normalize(0 * StdNormal())
        @test_throws ArgumentError normalize(Inf * StdNormal())
        @test_throws ArgumentError normalize(weightedmeasure(-Inf, Lebesgue(0 .. 2)))
    end

    @testset "densities" begin
        @test logdensityof(normalize(3 * StdNormal()), 0.7) == logdensityof(StdNormal(), 0.7)
        u = normalize(Lebesgue(0 .. 2))
        @test @inferred(logdensityof(u, 0.5)) ≈ log(1 / 2)
        @test logdensityof(u, 2.5) == -Inf
        @test logdensity_rel(u, Lebesgue(0 .. 2), 1.0) ≈ -log(2)
        ν = normalize(s)
        @test @inferred(logdensityof(ν, 0.3)) ≈ log((0.5 * exp(logdensityof(StdNormal(), 0.3)) + 2 * exp(-0.3)) / 2.5)
        @test _midpoint_integral(x -> exp(logdensityof(ν, x)), -12.0, 40.0, 52_000) ≈ 1 atol = 1e-6
        c = normalize(Counting(BoundedInts(0, 10)))
        @test sum(k -> exp(logdensityof(c, k)), -2:12) ≈ 1
        d = normalize(superpose(2 * Dirac(1.0), 3 * Dirac(2.0)))
        @test exp(logdensityof(d, 1.0)) ≈ 2 / 5 && exp(logdensityof(d, 2.0)) ≈ 3 / 5
    end

    @testset "uniform laws of Lebesgue and counting measures" begin
        u = normalize(Lebesgue(1.0 .. 3.0))
        test_smf(u)
        @test smf(u, 1.0) == 0 && smf(u, 3.0) == 1
        @test invsmf(u, 0) == 1 && invsmf(u, 0.25) ≈ 1.5
        @test smf(Lebesgue(-Inf .. 2.0), 1.0) == 1.0 && invsmf(Lebesgue(-Inf .. 2.0), 1.0) == 1.0
        @test insupportof(Lebesgue(0 .. Inf), testvalue(Lebesgue(0 .. Inf)))
        X = rand(MersenneTwister(1), u^10_000)
        @test all(x -> 1 <= x <= 3, X)
        @test sum(X) / length(X) ≈ 2 atol = 0.03
        @test sum(abs2, X .- 2) / length(X) ≈ 1 / 3 atol = 0.02
        # Unnormalized measures sample their normalized law:
        @test 0 <= rand(Lebesgue(0.0 .. 2.0)) <= 2
        @test rand(MeasureBase.GenContext{Float32}(MersenneTwister(1)), u) isa Float32
        @test_throws ArgumentError rand(Lebesgue(0.0 .. Inf))
        for interval in (OpenInterval(0.0, 1.0), Interval{:closed,:open}(0.0, 1.0))
            draws = rand(Xoshiro(11792), Float16, normalize(Lebesgue(interval))^16384)
            @test eltype(draws) == Float16 && all(in(interval), draws)
            @test any(iszero, draws) == isleftclosed(interval)
        end
        narrow = OpenInterval(1.0, Float64(nextfloat(Float16(1))))
        @test_throws ArgumentError rand(Xoshiro(1), Float16, Lebesgue(narrow))
        rounded = OpenInterval(1.0001, 1.003)
        @test all(in(rounded), rand(Xoshiro(42), Float16, Lebesgue(rounded)^256))

        for w in (90f0, -110f0, 710.0, -750.0)
            shifted = normalize(superpose(weightedmeasure(w, Dirac(11)), weightedmeasure(w, Dirac(17))))
            @test densityof(shifted, 11) ≈ 0.5
            @test densityof(shifted, 17) ≈ 0.5
            @test rand(MersenneTwister(1), shifted^256) == rand(MersenneTwister(1), (Dirac(11) + Dirac(17))^256)
        end
        K = rand(MersenneTwister(1), normalize(Counting(1:6))^60_000)
        @test eltype(K) == Int
        @test [count(==(k), K) for k in 1:6] ≈ fill(10_000, 6) rtol = 0.05
        # Integer indices use the full support even when it exceeds the float grid.
        K16 = rand(MersenneTwister(1), Float16, Counting(1:4096)^1024)
        @test abs(count(iseven, K16) - 512) < 96
        @test rand(MeasureBase.ConstantRNG(), Counting(2:6)^3) == fill(4, 3)
        full = typemin(Int):typemax(Int)
        @test massof(Counting(full)) == big(2)^(8 * sizeof(Int))
        @test rand(MersenneTwister(981), normalize(Counting(full))^5) == rand(MersenneTwister(981), full, 5)
        @test rand(MeasureBase.ConstantRNG(), Counting(full)) == 0
        @test_throws ArgumentError rand(Counting(1:0))
        @test rand(MersenneTwister(1), Counting(Set([2, 5, 7]))) in (2, 5, 7)
        @test all(in(2:4), rand(MersenneTwister(1), Counting(BoundedInts(2, 4))^100))
    end

    @testset "batched densities" begin
        X = [-1.0, 0.3, 2.0]
        @test logdensities(normalize(s), X) ≈ logdensities(s, X) .- log(2.5)
        @test logdensities(normalize(2.0 * Lebesgue(0 .. 2)), [0.5, 3.0]) == [-log(2), -Inf]
        P = superpose(StdNormal()^2, 2 * StdNormal()^2)
        Y = randn(2, 4)
        @test logdensities(normalize(P), Y) ≈ logdensities(P, Y) .- log(3)
        @test logdensities(normalize(Lebesgue(0 .. 2))^2, [0.5 1.0; 1.5 2.5]) ≈ [-2 * log(2), -Inf]
    end

    @testset "variate layout" begin
        # Normalized and weighted measures have the variate layout of their
        # base, also as bases of (nested) powers and marginals of products:
        m = productmeasure((a = 2 * StdNormal(), c = Dirac(3.0)))
        @test normalize(m) isa NormalizedMeasure && normalize(m^2) isa NormalizedMeasure
        for (μ, ref, logw) in (
            (normalize(m), m, -log(2)),
            (normalize(m^2), m^2, -2 * log(2)),
            (productmeasure((x = normalize(m), y = StdNormal())), productmeasure((x = m, y = StdNormal())), -log(2)),
            (productmeasure((2 * m, StdNormal())), productmeasure((m, StdNormal())), log(2)),
        )
            for sz in (2, (2, 3))
                X = rand(MersenneTwister(1), μ^sz)
                X_ref = rand(MersenneTwister(1), ref^sz)
                @test typeof(X) == typeof(X_ref) && X == X_ref
                XX = rand(MersenneTwister(1), (μ^sz)^2)
                @test typeof(XX) == typeof(rand(MersenneTwister(1), (ref^sz)^2))
                @test logdensities(μ, X) ≈ logdensities(ref, X) .+ logw
                @test logdensities(μ^sz, XX) ≈ logdensities(ref^sz, XX) .+ prod(sz) * logw
                n = getdof(ref^sz)
                @test getdof(μ^sz) == fast_dof(μ^sz) == n
                z = randn(MersenneTwister(2), n)
                @test transport_to(μ^sz, StdNormal()^n)(z) == transport_to(ref^sz, StdNormal()^n)(z)
                n1 = getdof(ref)
                Z = transports(transport_to(StdNormal()^n1, μ), X)
                @test Z == transports(transport_to(StdNormal()^n1, ref), X)
                @test transports(transport_to(μ, StdNormal()^n1), Z) == X
            end
        end
    end

    @testset "unknown mass" begin
        halfnormal = normalize(restrict(>(0.0), StdNormal()))
        @test insupportof(halfnormal, 1.0)
        @test_throws ArgumentError rand(Xoshiro(1), halfnormal)
        ν = normalize(b)
        x = rand(ν)
        @test x isa Tuple{Float64,Float64}
        @test rand(MersenneTwister(7), ν) == rand(MersenneTwister(7), b)
        @test insupportof(ν, x) == insupportof(b, x)
        @test_throws ArgumentError logdensityof(ν, x)
        @test_throws ArgumentError logdensities(ν, [x, x])
        # The transport of the bind, z = (a, y - a), has unit Jacobian:
        f = transport_to(StdNormal()^2, ν)
        @test f((0.3, 1.0)) ≈ [0.3, 0.7]
        @test last(with_logabsdet_jacobian(f, (0.3, 1.0))) ≈ 0 atol = 1e-12
    end

    @testset "transport Jacobians" begin
        # Array products are normalized via their mass, the Jacobian of the
        # transport to the uniform distribution is the normal density:
        P = MeasureBase.ProductMeasure([weightedmeasure(log(i), StdNormal()) for i in 1:3])
        x = [0.3, -1.2, 2.0]
        @test last(with_logabsdet_jacobian(transport_to(StdUniform()^3, P), x)) ≈ sum(@. -x^2 / 2 - log(2π) / 2)
        test_transport(StdUniform()^3, normalize(P))
        test_transport(normalize(P), StdNormal()^3)
        # Powers of products of weighted measures, z ~ N(0, 1) to
        # (normal, exponential) pairs:
        Q = productmeasure((2 * StdNormal(), StdExponential()))^2
        g = transport_to(Q, StdNormal()^4)
        z = [0.3, -0.5, 1.1, 0.8]
        y = g(z)
        ℓ_trg = sum(t -> -t[1]^2 / 2 - log(2π) / 2 - t[2], y)
        @test last(with_logabsdet_jacobian(g, z)) ≈ sum(@. -z^2 / 2 - log(2π) / 2) - ℓ_trg
        # Pushforwards of binds of unknown mass are normalized structurally,
        # kernels weighted or not. Variates [a, y] with a ~ U(0, 1),
        # y ~ N(0, 1) resp. N(a, 1), pushed forward by Mul(2) and transported
        # to [Φ⁻¹(a), y] resp. [Φ⁻¹(a), y - a]:
        wb = mbind(a -> weightedmeasure(only(a), StdNormal()^1), StdUniform()^1, vcat)
        nb = mbind(a -> pushfwd(Add(only(a)), StdNormal()^1), StdUniform()^1, vcat)
        for β in (wb, nb)
            h = transport_to(StdNormal()^2, pushfwd(Mul(2.0), β))
            @test h([0.8, 0.4]) ≈ transport_to(StdNormal()^2, β)([0.4, 0.2])
            @test last(with_logabsdet_jacobian(h, [0.8, 0.4])) ≈ -2 * log(2) - logdensityof(StdNormal(), h([0.8, 0.4])[1])
        end
        # u = 1 - exp(-x) has the log-Jacobian -x if the mass is known,
        # without a known mass the Jacobian has no normalized density:
        t = transport_to(StdUniform(), _TwiceStdExp{true}())
        @test last(with_logabsdet_jacobian(t, 1.2)) ≈ -1.2
        @test last(with_logabsdet_jacobian(inverse(t), t(1.2))) ≈ 1.2
        u = transport_to(StdUniform(), _TwiceStdExp{false}())
        @test u(1.2) ≈ t(1.2)
        @test_throws ArgumentError with_logabsdet_jacobian(u, 1.2)
        @test_throws ArgumentError with_logabsdet_jacobian(inverse(u), u(1.2))
    end
end
