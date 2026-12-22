using Test

using MeasureBase
using MeasureBase: insupportof as measure_insupport

using DensityInterface: logdensityof

@testset "primitive" begin
    grid = (-Inf, -1.2, -1, 0, 0.0, 1 // 2, 0.5, 1, 1.0, 2, 2.3)
    for (m, x) in [
        (MeasureBase.LebesgueBase(), -1.0f0),
        (MeasureBase.LebesgueBase(), 1.0f0),
        (Lebesgue(), 1.0f0),
        (Lebesgue(), -1.0f0),
        (MeasureBase.CountingBase(), -1.0f0),
        (MeasureBase.CountingBase(), 1.0f0),
        (Counting(), 2),
        (Counting(), 2.0f0),
        (Counting(), 1.5f0),
        (Dirac(4.2), 4.2),
        (Dirac(4.2), -1.0f0),
        (Dirac(4.2f0), 4.2f0),
        (Dirac([1, 2, 3]), [1, 2, 3]),
        (Dirac([4, 5]), [4, 5]),
    ]
        @testset "$(nameof(typeof(m)))" begin
            for y in (x isa Number ? (x, grid...) : (x,))
                if measure_insupport(m, y)
                    @test @inferred(logdensityof(m, y)) ≈ 0
                    @test logdensityof(m, y) isa float(eltype(y))
                    @test MeasureBase.unsafe_logdensityof(m, y) ≈ 0
                else
                    @test @inferred(logdensityof(m, y)) == -Inf
                end
            end
            # Numbers aren't variates of measures with array variates:
            if !(x isa Number)
                for y in grid
                    @test_throws ArgumentError logdensityof(m, y)
                end
            end
        end
    end
end

using IntervalSets: (..)
struct ProxiedUnitInterval <: MeasureBase.AbstractMeasure end
MeasureBase.proxy(::ProxiedUnitInterval) = Lebesgue(0.0 .. 1.0)
MeasureBase.@useproxy ProxiedUnitInterval

@testset "Lebesgue measure on intervals and proxies" begin
    @test basemeasure_depth(Lebesgue()) == 1
    μ = weightedmeasure(0.5f0, Lebesgue())
    @test last(MeasureBase.basemeasure_sequence(μ)) === MeasureBase.LebesgueBase()
    @test logdensity_rel(mintegrate_exp(identity, μ), StdNormal(), 0f0) ≈ 0.5f0 - logdensityof(StdNormal(), 0f0)
    L = Lebesgue(0.0 .. 2.0)
    @test measure_insupport(L, 0.5) == true && measure_insupport(L, 2.5) == false
    @test measure_insupport(L)(0.5) == true && measure_insupport(L)(-0.5) == false
    @test logdensityof(L, 0.5) == 0 && logdensityof(L, -0.5) == -Inf
    p = ProxiedUnitInterval()
    @test measure_insupport(p, 0.5) == true && measure_insupport(p, 1.5) == false
    @test measure_insupport(p)(0.5) == true && measure_insupport(p)(1.5) == false
end

@testset "Lebesgue measure on the standard simplex" begin
    using Random: Xoshiro
    using Statistics: mean, var
    using MeasureBase: StdSimplex, getdof
    @test [0.2, 0.3, 0.5] ∈ StdSimplex(3)
    @test [0.2, 0.3, 0.6] ∉ StdSimplex(3) && [-0.2, 0.7, 0.5] ∉ StdSimplex(3) && [0.5, 0.5] ∉ StdSimplex(3)
    L = Lebesgue(StdSimplex(3))
    @test basemeasure(L) === L && rootmeasure(L) === L
    @test getdof(L) == 2
    # The coordinate measure of the triangle with unit legs, 1/(n - 1)! in general:
    @test massof(L) == 1 / 2 && massof(Lebesgue(StdSimplex(5))) ≈ 1 / 24
    for n in (171, 172, 178, 179)
        simplex = Lebesgue(StdSimplex(n))
        volume = Float64(1 // factorial(big(n - 1)))
        @test massof(simplex) ≈ volume rtol = 4eps()
        @test massof(MeasureBase.normalize(simplex)) == 1
    end
    simplex = Lebesgue(StdSimplex(200))
    @test iszero(massof(simplex))
    @test logdensityof(MeasureBase.normalize(simplex), fill(1 / 200, 200)) ≈ Float64(log(factorial(big(199))))
    @test logdensityof(L, [0.2, 0.3, 0.5]) == 0 && logdensityof(L, [0.2, 0.3, 0.6]) == -Inf
    @test logdensities(L, [0.2 0.5 -0.1; 0.3 0.6 0.6; 0.5 0.1 0.5]) == [0, -Inf, -Inf]
    @test_throws ArgumentError logdensityof(L, [0.5, 0.5])
    # The normalized law is uniform on the simplex, Dirichlet(1, 1, 1):
    X = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float64}(Xoshiro(42)), L, (10^4,))
    @test size(X) == (3, 10^4) && all(x -> x ∈ StdSimplex(3), eachcol(X))
    @test vec(mean(X; dims = 2)) ≈ fill(1 / 3, 3) atol = 0.01
    @test vec(var(X; dims = 2)) ≈ fill(1 / 18, 3) atol = 0.005
    @test testvalue(L) ≈ fill(1 / 3, 3)
end
