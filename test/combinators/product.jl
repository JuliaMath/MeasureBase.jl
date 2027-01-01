# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test

using Random, Statistics
using StableRNGs: StableRNG
using StructArrays: StructArray
using Adapt: adapt
using JLArrays
using AffineMaps: Mul
using ArraysOfArrays: sliced, flatview
using InverseFunctions: inverse

using MeasureBase
using MeasureBase: StdNormal, StdUniform, productmeasure, pushfwd, marginals, transport_to, logdensities
import Distributions

@testset "products over arrays of marginals" begin
    stblrng() = StableRNG(789990641)

    restricted = JLArray([restrict(>(0.0), StdNormal()), restrict(>(1.0), StdNormal())])
    @test massof(ProductMeasure(restricted)) === MeasureBase.UnknownMass()

    @testset "struct array storage" begin
        P = productmeasure([pushfwd(Mul(s), StdNormal()) for s in (1.0, 2.0, 3.0)])
        mar = marginals(P)
        @test mar isa StructArray
        @test length(mar) == 3 && mar[2] == pushfwd(Mul(2.0), StdNormal())
        @test productmeasure(mar) == P

        x = randn(stblrng(), 3)
        ℓ_ref = sum(logdensityof(m, xi) for (m, xi) in zip(mar, x))
        @test @inferred(logdensityof(P, x)) ≈ ℓ_ref
        @test @inferred(MeasureBase.logdensity_def(P, x)) isa Real
        X = randn(stblrng(), 3, 5)
        @test @inferred(logdensities(P, X)) ≈ [logdensityof(P, x) for x in eachcol(X)]
        @test logdensities(P, sliced(X, Val(1))) ≈ logdensities(P, X)

        f = transport_to(StdUniform()^3, P)
        @test inverse(f)(f(x)) ≈ x
        @test flatview(f.(sliced(X, Val(1)))) ≈ stack(map(f, eachcol(X)))
        @test flatview(inverse(f).(f.(sliced(X, Val(1))))) ≈ X

        @test rand(stblrng(), P) isa Vector{Float64}
        Xr = rand(stblrng(), P^100)
        @test size(flatview(Xr)) == (3, 100)
        @test isapprox(vec(mean(flatview(Xr), dims = 2)), zeros(3), atol = 1.0)
        @test isapprox(vec(std(flatview(Xr), dims = 2)), [1.0, 2.0, 3.0], rtol = 0.4)

        # Non-isbits marginals keep their container:
        Pv = productmeasure([pushfwd(Mul(randn(stblrng(), 2, 2)), StdNormal()^2) for _ in 1:2])
        @test !(marginals(Pv) isa StructArray)
    end

    @testset "marginals without a constructor from their fields" begin
        # InverseGamma stores a Gamma but has no constructor taking one:
        d = Distributions.InverseGamma(2.0, 1.0)
        ld(x) = sum(xi -> Distributions.logpdf(d, xi), x)
        for P in (productmeasure([asmeasure(d) for _ in 1:2]), asmeasure(Distributions.product_distribution(fill(d, 2))))
            @test logdensityof(P, [1.0, 2.0]) ≈ ld([1.0, 2.0])
            @test logdensities(P, [1.0 0.5; 2.0 3.0]) ≈ [ld([1.0, 2.0]), ld([0.5, 3.0])]
        end
    end

    @testset "support and relative densities of array-variate marginals" begin
        U(a, b) = asmeasure(Distributions.Uniform(a, b))
        P = productmeasure([U(0, 1)^2, U(5, 6)^2])
        Q = productmeasure([U(0, 2)^2, U(4, 6)^2])
        x = [0.5 5.5; 0.5 5.5]
        @test insupportof(P, x) == true
        @test insupportof(P, [0.5 0.5; 0.5 5.5]) == false
        @test_throws ArgumentError insupportof(P, [0.5, 0.5])
        @test logdensity_rel(P, rootmeasure(P), x) ≈ logdensityof(P, x) ≈ 0
        @test logdensity_rel(P, P, x) == 0
        @test logdensity_rel(P, Q, x) ≈ 4 * log(2)
        @test logdensity_rel(P, Q, [0.5 4.5; 0.5 5.5]) == -Inf

        N(m, s) = Distributions.MvNormal(fill(m, 2), s * [1.0 0.0; 0.0 1.0])
        d1 = Distributions.product_distribution([N(0.0, 1.0), N(1.0, 1.0)])
        d2 = Distributions.product_distribution([N(0.0, 2.0), N(1.0, 1.0)])
        y = rand(stblrng(), d1)
        @test insupportof(asmeasure(d1), y) == true
        @test logdensity_rel(asmeasure(d1), asmeasure(d2), y) ≈ Distributions.logpdf(d1, y) - Distributions.logpdf(d2, y)
    end

    @testset "draws over mapped arrays are eager" begin
        mapped = MeasureBase.MappedArrays.mappedarray(n -> StdNormal()^n, [1, 2])
        x = rand(stblrng(), MeasureBase.ProductMeasure(mapped))
        @test x[1] == x[1] && x[2] == x[2]
        @test length.(x) == [1, 2]
    end

    # The base measure of a lazy product has a new function type each time, so these only end if a product of root
    # measures is its own base measure. Without that, they hang.
    @testset "root measures of lazy products of point masses" begin
        spike(x) = superpose(weightedmeasure(log(0.5), StdNormal()), weightedmeasure(log(0.5), Dirac(x)))
        lazy(f, xs) = (ProductMeasure(f(x) for x in xs), ProductMeasure(MeasureBase.MappedArrays.mappedarray(f, xs)))
        factors(ρ) = collect(marginals(ρ))
        factors(ρ::Dirac) = Dirac.(ρ.x)   # an array of point masses gives a single one
        xs = [0.0, 1.5]
        for f in (Dirac, spike), μ in lazy(f, xs)
            ρ = rootmeasure(μ)
            @test factors(ρ) == rootmeasure.(f.(xs))
            @test basemeasure(ρ) === ρ
            @test rootmeasure(ρ) === ρ
            @test basemeasure_depth(ρ) == 0
            @test logdensityof(μ, xs) ≈ sum(x -> logdensityof(f(x), x), xs)
            @test logdensity_rel(μ, ρ, xs) ≈ logdensityof(μ, xs)
        end
        @test @inferred(rootmeasure(ProductMeasure(Dirac(x) for x in xs))) isa ProductMeasure

        # The compiler can't tell what the factors are
        unknown = Ref{Any}(Dirac)
        for μ in lazy(x -> unknown[](x), xs)
            @test factors(rootmeasure(μ)) == Dirac.(xs)
        end
        # They need different numbers of steps
        for μ in lazy(x -> x == 0 ? Dirac(x) : weightedmeasure(x, StdNormal()), xs)
            @test factors(rootmeasure(μ)) == [Dirac(0.0), MeasureBase.LebesgueBase()]
        end
        # No factors
        @test isempty(factors(rootmeasure(ProductMeasure(unknown[](x) for x in Float64[]))))
        # Equal roots still give a power
        for μ in lazy(x -> weightedmeasure(x, StdNormal()), xs)
            @test rootmeasure(μ) == MeasureBase.LebesgueBase()^2
        end
    end

    @testset "device arrays" begin
        JLArrays.allowscalar(false)
        p = productmeasure((StdUniform(), StdNormal()^2))^2
        q = productmeasure((StdNormal(), StdNormal()^2))^2
        x = JLArray([0.25, 0.1, 0.2, 0.75, 0.3, 0.4])
        @test logdensity_rel(p, q, x) ≈ log(2π) + 0.3125
        P = productmeasure([pushfwd(Mul(s), StdNormal()) for s in (1.0, 2.0, 3.0)])
        Pj = adapt(JLArray, P)
        @test marginals(Pj) isa StructArray
        X = randn(stblrng(), 3, 5)
        Xj = JLArray(X)
        ℓj = logdensities(Pj, Xj)
        @test ℓj isa JLArray && Array(ℓj) ≈ logdensities(P, X)
        f = transport_to(StdUniform()^3, Pj)
        Yj = f.(sliced(Xj, Val(1)))
        @test flatview(Yj) isa JLArray
        @test Array(flatview(Yj)) ≈ flatview(transport_to(StdUniform()^3, P).(sliced(X, Val(1))))

        p = productmeasure([weightedmeasure(log(Float32(i)), StdNormal()^2) for i in 1:3])
        batch = reshape(Float32.(1:24) ./ 10, 2, 3, 4)
        device_batch = JLArray(batch)
        reference = logdensities(p, batch)
        @test Array(logdensities(p, device_batch)) ≈ reference
        device_scores = logdensities(adapt(JLArray, p), device_batch)
        @test device_scores isa JLArray && Array(device_scores) ≈ reference

        atoms = MeasureBase.ProductMeasure([MeasureBase.Dirac(Float32[i, -i]) for i in 1:3])
        moved = adapt(JLArray, atoms)
        @test all(m -> m.x isa JLArray, marginals(moved))
        @test all(m -> m.x isa Vector, marginals(adapt(Array, moved)))
    end
end

@testset "product support and relative density on flat streams" begin
    for wrap in (identity, NamedTuple{(:a, :b)})
        q = productmeasure(wrap((StdNormal(), StdUniform()^2)))
        p = productmeasure(wrap((2 * StdNormal(), StdUniform()^2)))
        x = [0.0, 0.25, 0.5]
        @test insupportof(q, x)
        @test !insupportof(q, [0.0, 0.25, 1.5])
        @test density_rel(p, q, x) ≈ density_rel(p, q, wrap((0.0, [0.25, 0.5]))) ≈ 2
        @test_throws ArgumentError insupportof(q, [x; 0.0])
    end
end

# A non-NamedTuple container with properties, like shaped views of flat
# vectors:
struct _PropertyVariate
    a::Float64
    b::Float64
end

@testset "named tuple products pair fields by name" begin
    P = productmeasure((a = StdNormal(), b = StdExponential()))
    Q = productmeasure((a = StdUniform(), b = StdNormal()))
    ℓP(a, b) = logdensityof(StdNormal(), a) + logdensityof(StdExponential(), b)
    ℓQ(a, b) = logdensityof(StdUniform(), a) + logdensityof(StdNormal(), b)
    x = (a = 0.3, b = 0.5)
    @test logdensityof(P, x) ≈ ℓP(0.3, 0.5)
    @test logdensity_rel(Q, P, x) ≈ ℓQ(0.3, 0.5) - ℓP(0.3, 0.5)
    @test insupportof(P, (a = 0.5, b = -1.0)) == false
    @test logdensityof(P, _PropertyVariate(0.3, 0.5)) ≈ ℓP(0.3, 0.5)
    @test insupportof(P, _PropertyVariate(0.3, -0.5)) == false

    merged = mcombine(merge, productmeasure((a = StdNormal(),)), productmeasure((b = StdExponential(),)))
    f = transport_to(StdNormal, P)
    for y in ((b = 0.5, a = 0.3), (a = 0.3, b = 0.5, c = 1.0), (a = 0.3,), 0.5)
        @test_throws ArgumentError logdensityof(P, y)
        @test_throws ArgumentError logdensityof(merged, y)
        @test_throws ArgumentError insupportof(P, y)
        @test_throws ArgumentError logdensity_rel(Q, P, y)
        @test_throws ArgumentError f(y)
        @test_throws ArgumentError logdensities(P, y)
    end
end
