using Random: MersenneTwister
using Test

using MeasureBase
using MeasureBase: _logweight, weightedmeasure, WeightedMeasure, StdNormal, logdensities
import Distributions

@testset "weighted" begin
    @test iszero(_logweight(Lebesgue(ℝ)))
    μ₀ = Dirac(0.0)
    w = 2.0
    μ = @inferred w * μ₀
    @test μ == WeightedMeasure(log(w), μ₀) == weightedmeasure(log(w), μ₀)
    @test μ isa WeightedMeasure
    @test _logweight(μ) == log(w)
    @test _logweight(w * μ) == 2 * log(w)
    @test rand(MersenneTwister(123), μ) == rand(MersenneTwister(123), μ₀)
    x = rand()
    @test logdensity_def(μ, x) == log(w)
    @test logdensityof(μ, x) == logdensityof(μ₀, x)

    # Zero weights give zero densities, also where the base density is
    # infinite:
    g = 0 * asmeasure(Distributions.Gamma(0.5))
    @test logdensityof(g, 0.0) == -Inf
    @test logdensityof(g, 1.0) == -Inf
    @test logdensities(g, [0.0, 1.0]) == [-Inf, -Inf]
    @test logdensities(g^2, [0.0 1.0; 1.0 1.0]) == [-Inf, -Inf]
    @test logdensityof(0.5 * StdNormal(), 0.3) ≈ log(0.5) + logdensityof(StdNormal(), 0.3)

    n = StdNormal()
    z = 0 * μ₀
    @test !insupportof(z, 0.0)
    @test logdensity_rel(z, n, 0.0) == -Inf
    @test logdensity_rel(n + z, n, 0.0) == 0
    @test logdensity_rel(n, z + n, 0.0) == 0
    @test logdensity_rel(weightedmeasure(-1_000.0, μ₀), n, 0.0) == Inf

    # Sums of equal measures have static log-weights:
    @test (n + n).logweight isa MeasureBase.StaticFloat64
    @test massof(n + n) ≈ 2
    @test massof(weightedmeasure(MeasureBase.static(0.5), n)) ≈ exp(0.5)
    @test massof(weightedmeasure(MeasureBase.static(-Inf), n)) == 0
    doubled = n + n + MeasureBase.StdExponential()
    @test massof(doubled) ≈ 3
    @test rand(MersenneTwister(123), doubled) isa Float64
end
