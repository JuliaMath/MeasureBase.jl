using FillArrays: Fill, Zeros
using IntervalSets: (..)

d = mintegrate_exp(x -> -x^2, Lebesgue(ℝ))

# function draw2(μ)
#     x = rand(μ)
#     y = rand(μ)
#     while x == y
#         y = rand(μ)
#     end
#     return (x,y)
# end

test_measures = [
    # Chain(x -> Normal(μ=x), Normal(μ=0.0))
    # For(3) do j
    #     Dirac(j)
    # end
    # For(2, 3) do i, j
    #     Dirac(i) + Dirac(j)
    # end
    Lebesgue(ℝ)^3
    Lebesgue(ℝ)^(2, 3)
    3 * Lebesgue(ℝ)
    Dirac(π)
    Lebesgue(ℝ)
    0.2 * Lebesgue(ℝ) + 0.8 * Dirac(0.0)
    Dirac(0) + Dirac(1)
    Dirac(0.0) + Lebesgue(ℝ)
    StdLogistic()
    StdLogistic()^3
    StdLogistic()^(2, 3)
    3 * StdLogistic()
    0.2 * StdLogistic() + 0.8 * Dirac(0.0)
    Dirac(0.0) + StdLogistic()
    StdUniform()
    StdUniform()^3
    StdUniform()^(2, 3)
    3 * StdUniform()
    0.2 * StdUniform() + 0.8 * Dirac(0.0)
    Dirac(0.0) + StdUniform()
    StdExponential()^3
    StdExponential()^(2, 3)
    3 * StdExponential()
    StdExponential()
    0.2 * StdExponential() + 0.8 * Dirac(0.0)
    Dirac(0.0) + StdExponential()

    # d ⊙ d
]

@testset "testvalue" begin
    for μ in test_measures
        @info "testing $μ"
        test_interface(μ)
        test_interface(μ^3)
        test_interface(μ^(3, 2))
        test_interface(5 * μ)
    end
end

# Measures without random variates have no testvalue, check them at given points:
@testset "CountingBase" begin
    μ = CountingBase()
    @test basemeasure(μ) == μ && rootmeasure(μ) == μ
    @test logdensityof(μ, 1.5) == 0 && logdensity_def(μ, 1.5) == 0
    @test_throws ArgumentError testvalue(μ)
    @test_throws ArgumentError rand(μ^0)
end

@testset "TrivialMeasure" begin
    μ = TrivialMeasure()
    @test massof(μ) == 0
    @test basemeasure(μ) == μ
    @test insupportof(μ, 1.5) == false
    @test logdensityof(μ, 1.5) == -Inf
end

@testset "Dirac" begin
    @test rand(Dirac(0.2)) == 0.2
    @test logdensityof(Dirac(0.3), 0.3) == 0.0
    @test logdensityof(Dirac(0.3), 0.4) == -Inf
    @test MeasureBase.atomof(Dirac([1.0, 2.0])) == [1.0, 2.0]
    @test MeasureBase.atomof(pushfwd(x -> 2x, Dirac(0.5))) == 1.0
    @static if VERSION >= v"1.11"
        @test Base.ispublic(MeasureBase, :atomof) && !Base.isexported(MeasureBase, :atomof)
    end
end

# @testset "For" begin
#     FORDISTS = [
#         For(1:10) do j
#             Dirac(j)
#         end
#         For(4, 3) do i, j
#             Dirac(i) ⊗ Dirac(j)
#         end
#         For(1:4, 1:4) do i, j
#             Dirac(i) ⊗ Dirac(j)
#         end
#         For(eachrow(rand(4, 2))) do x
#             Dirac(x[1]) ⊗ Dirac(x[2])
#         end
#         For(rand(4), rand(4)) do i, j
#             Dirac(i) ⊗ Dirac(j)
#         end
#     ]

#     for d in FORDISTS
#         test_interface(d)
#     end
# end

@testset "broadcasting" begin
    @test logdensityof.(Dirac(2), [1, 2, 3]) isa Vector{Float64}
end

@testset "powers" begin
    @test massof((Dirac(0) + Dirac(1))^3) == 8
    @test logdensityof(Lebesgue()^3, [2, 2, 2]) == logdensityof(Lebesgue()^(3,), fill(2, 3))
    @test logdensityof(Lebesgue()^3, fill(2, 3)) ==
          logdensityof(Lebesgue()^(3, 1), fill(2, 3, 1))

    @test @inferred(logdensityof(StdNormal()^3, Fill(0.5, 3))) ≈
          logdensityof(StdNormal()^3, fill(0.5, 3))
    @test @inferred(logdensityof(StdExponential()^2, Fill(-1.0, 2))) == -Inf
    @test @inferred(logdensityof(StdExponential()^(2, 0), Fill(-1.0, 2, 0))) == 0
    @test @inferred(MeasureBase.logdensity_def(StdUniform()^0, Zeros{Bool}(0))) == 0
end

NormalMeasure() = mintegrate_exp(x -> -0.5x^2, Lebesgue(ℝ))

@testset "Half" begin
    HalfNormal() = Half(NormalMeasure())
    @test logdensityof(HalfNormal(), -0.2) == -Inf
    @test logdensity_def(HalfNormal(), 0.2) == logdensity_def(NormalMeasure(), 0.2)
    @test densityof(HalfNormal(), 0.2) ≈ 2 * densityof(NormalMeasure(), 0.2)
end

@testset "Likelihood" begin
    k(μ) = mintegrate_exp(x -> -(x - μ)^2, Lebesgue(ℝ))
    ℓ = Likelihood(k, 3.0)
    @test MeasureBase.DensityKind(ℓ) == MeasureBase.IsDensity()
    @test likelihood_kernel(ℓ) === k && likelihood_obs(ℓ) == 3.0
    for θ in (testvalue(StdNormal()), 1.5, -2.0)
        @test logdensityof(ℓ, θ) ≈ -(3.0 - θ)^2
        @test log(ℓ(θ)) ≈ logdensityof(ℓ, θ)
    end
end

# @testset "Likelihood" begin
#     dps = [
#         (Normal()                             ,    2.0  )
#         # (Pushforward(as((μ=asℝ,)), Normal()^1), (μ=2.0,))
#     ]

#     ℓs = [
#         Likelihood(Normal{(:μ,)},              3.0)
#         Likelihood(kernel(Normal, x -> (μ=x, σ=2.0)), 3.0)
#     ]

#     for (d,p) in dps
#         for ℓ in ℓs
#             @test logdensity_def(d ⊙ ℓ, p) == logdensity_def(d, p) + logdensity_def(ℓ, p)
#         end
#     end
# end

# @testset "ProductMeasure" begin
#     d = For(1:10) do j Poisson(exp(j)) end
#     x = Vector{Int16}(undef, 10)
#     @test rand!(d,x) isa Vector
#     @test rand(d) isa Vector

#     @testset "Indexed by Generator" begin
#         d = For((j^2 for j in 1:10)) do i Poisson(i) end
#         x = Vector{Int16}(undef, 10)
#         @test rand!(d,x) isa Vector
#         @test_broken rand(d) isa Base.Generator
#     end

#     @testset "Indexed by multiple Ints" begin
#         d = For(2,3) do μ,σ Normal(μ,σ) end
#         x = Matrix{Float16}(undef, 2, 3)
#         @test rand!(d, x) isa Matrix
#         @test_broken rand(d) isa Matrix{Float16}
#     end
# end

@testset "Show methods" begin
    @testset "PowerMeasure" begin
        @test repr(Lebesgue(ℝ)^5) == "Lebesgue(ℝ) ^ 5"
        @test repr(Lebesgue(ℝ)^(3, 2)) == "Lebesgue(ℝ) ^ (3, 2)"
        # No type parameters, also for measures inside of others
        @test repr(StdNormal()) == "StdNormal()"
        @test repr(truncate(StdNormal(), 0..2)) == "truncate(StdNormal(), 0 .. 2)"
        @test repr(normalize(truncate(StdNormal(), 0..2))) == "normalize(truncate(StdNormal(), 0 .. 2))"
        @test repr(restrict(isodd, CountingBase())) == "RestrictedMeasure(isodd, CountingBase())"
        @test repr(likelihoodof(Dirac, 1.5)) == "Likelihood(Dirac, 1.5)"
        @test repr(MIME("text/plain"), likelihoodof(Dirac, 1.5)) == "Likelihood(Dirac, 1.5)"
    end
end

@testset "logdensityof" begin
    f1 = let A = randn(Float32, 3, 3)
        x -> sum(A * x)
    end
    f2 = x -> sqrt(abs(sum(x)))
    f3 = x -> 2 * sum(x)
    f4 = x -> sum(sqrt.(abs.(x)))
    m = @inferred mintegrate_exp(f1, mintegrate_exp(f2, mintegrate_exp(f3, mintegrate_exp(f4, StdUniform()^3))))

    for x in [Float32[0.7, 0.2, 0.5], Float32[-0.7, 0.2, 0.5]]
        @test @inferred(logdensityof(m, x)) isa Float32
        @test logdensityof(m, x) ≈
              f1(x) + f2(x) + f3(x) + f4(x) + logdensityof(StdUniform()^3, x)
    end
end

@testset "logdensityof_with_rest" begin
    StdNormal = MeasureBase.StdNormal
    x = [0.3, 0.7, 0.2, 0.9, 0.5]

    # Scalar variates consume one stream element:
    @test MeasureBase.mspace_elsize(StdNormal()) == ()
    ℓ, a, x_rest = MeasureBase.logdensityof_with_rest(StdNormal(), x)
    @test a == 0.3 && length(x_rest) == 4
    @test ℓ ≈ logdensityof(StdNormal(), 0.3)

    # Vector variates:
    @test MeasureBase.mspace_elsize(StdNormal()^2) == (2,)
    ℓ, a, x_rest = MeasureBase.logdensityof_with_rest(StdNormal()^2, x)
    @test a == [0.3, 0.7] && length(x_rest) == 3
    @test ℓ ≈ logdensityof(StdNormal()^2, [0.3, 0.7])

    # Multi-rank variates are consumed in flattened form and reshaped:
    @test MeasureBase.mspace_elsize(StdNormal()^(2, 2)) == (2, 2)
    ℓ, a, x_rest = MeasureBase.logdensityof_with_rest(StdNormal()^(2, 2), x)
    @test a == [0.3 0.2; 0.7 0.9] && length(x_rest) == 1
    @test ℓ ≈ logdensityof(StdNormal()^(2, 2), a)

    @test MeasureBase.mspace_elsize(Dirac([1, 2])) == (2,)
end

@testset "hash follows equality" begin
    a = productmeasure([Dirac([1.0, 2.0]), StdNormal()])
    b = productmeasure([Dirac([1.0, 2.0]), StdNormal()])
    @test a == b && hash(a) == hash(b)
    f, g = transport_to(StdUniform()^1, a), transport_to(StdUniform()^1, b)
    @test f == g && hash(f) == hash(g)
end

@testset "logdensity_rel" begin
    @test logdensity_rel(Dirac(0.0) + Lebesgue(), Dirac(1.0), 0.0) == Inf
    @test logdensity_rel(Dirac(0.0) + Lebesgue(), Dirac(1.0), 1.0) == -Inf
    @test logdensity_rel(Dirac(0.0) + Lebesgue(), Dirac(1.0), 2.0) == Inf
    @test logdensity_rel(Dirac(0.0) + Lebesgue(), Dirac(0.0), 0.0) == 0.0
    @test logdensity_rel(Dirac(0.0) + Lebesgue(), Dirac(0.0), 1.0) == Inf
    @test logdensity_rel(Dirac(0.0) + Lebesgue(), Lebesgue(), 0.0) == Inf
    @test logdensity_rel(Dirac(0.0) + Lebesgue(), Lebesgue(), 1.0) == 0.0

    @test logdensity_rel(Dirac(1.0), Dirac(0.0) + Lebesgue(), 0.0) == -Inf
    @test logdensity_rel(Dirac(1.0), Dirac(0.0) + Lebesgue(), 1.0) == Inf
    @test logdensity_rel(Dirac(1.0), Dirac(0.0) + Lebesgue(), 2.0) == -Inf
    @test logdensity_rel(Dirac(0.0), Dirac(0.0) + Lebesgue(), 0.0) == 0.0
    @test logdensity_rel(Dirac(0.0), Dirac(0.0) + Lebesgue(), 1.0) == -Inf
    @test logdensity_rel(Lebesgue(), Dirac(0.0) + Lebesgue(), 0.0) == -Inf
    @test logdensity_rel(Lebesgue(), Dirac(0.0) + Lebesgue(), 1.0) == 0.0

    @test isnan(logdensity_rel(Dirac(0), Dirac(1), 2))

    # Relative densities inferred through base measure chains:
    let μW = MeasureBase.weightedmeasure(0.7, MeasureBase.StdNormal())
        StdNormal, StdUniform, StdExponential =
            MeasureBase.StdNormal, MeasureBase.StdUniform, MeasureBase.StdExponential
        @test @inferred(logdensity_rel(μW, StdNormal(), 0.5)) ≈ 0.7
        @test @inferred(logdensity_rel(StdNormal(), μW, 0.5)) ≈ -0.7
        @test @inferred(logdensity_rel(StdNormal(), StdUniform(), 0.5)) ≈
              logdensityof(StdNormal(), 0.5)
        p1 = productmeasure((StdNormal(), StdExponential()))
        p2 = productmeasure((StdUniform(), StdExponential()))
        @test @inferred(logdensity_rel(p1, p2, (0.5, 0.5))) ≈
              logdensityof(StdNormal(), 0.5)

        # Incompatible root measures result in an informative exception:
        @test_throws ArgumentError logdensity_rel(
            productmeasure((StdNormal(),)),
            StdNormal()^1,
            (0.5,),
        )
    end
end

@testset "Density measures and Radon-Nikodym" begin
    x = randn()
    f(x) = x^2
    @test log(density_rel(mintegrate_exp(f, Lebesgue()), Lebesgue())(x)) ≈ f(x)

    let f = density_rel(mintegrate_exp(x -> x^2, Lebesgue()), Lebesgue())
        @test log(f(x)) ≈ x^2
    end

    let f = logdensity_rel(mintegrate_exp(x -> x^2, NormalMeasure()), NormalMeasure())
        @test f(x) ≈ x^2
    end
end
