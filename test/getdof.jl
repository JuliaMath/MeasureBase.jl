using Test

using MeasureBase: getdof, check_dof, checked_arg
using MeasureBase: StdUniform, StdExponential, StdLogistic
using ChainRulesTestUtils: test_rrule
using Static: static

@testset "getdof" begin
    μ0 = StdExponential()
    x0 = rand(μ0)

    μ2 = StdExponential()^(2, 3)
    x2 = rand(μ2)

    @test @inferred(getdof(μ0)) === static(1)
    @test (check_dof(μ0, StdUniform()); true)
    @test_throws ArgumentError check_dof(μ2, μ0)
    test_rrule(check_dof, μ0, StdUniform())

    @test @inferred(checked_arg(μ0, x0)) === x0
    @test_throws ArgumentError checked_arg(μ0, x2)
    test_rrule(checked_arg, μ0, x0)

    @test @inferred(getdof(μ2)) == 6
    @test (check_dof(μ2, StdUniform()^(1, 6, 1)); true)
    @test_throws ArgumentError check_dof(μ2, μ0)
    test_rrule(check_dof, μ2, StdUniform()^(1, 6, 1))

    @test @inferred(checked_arg(μ2, x2)) === x2
    @test_throws ArgumentError checked_arg(μ2, x0)
    test_rrule(checked_arg, μ2, x2)

    @test @inferred(getdof((StdExponential()^3)^(static(0), static(0)))) === static(0)
end

# A measure with a weighted base measure, like most normalized laws. The weight type is unusual,
# because inference also succeeds if it has seen the same base measure before.
struct _WeightedBase <: AbstractMeasure end
MeasureBase.basemeasure(::_WeightedBase) = MeasureBase.weightedmeasure(big(-1.0), MeasureBase.LebesgueBase())

# Counts how often its base measure is computed, which can be expensive (think of `loggamma`)
struct _CountedWeight <: AbstractMeasure
    n::Base.RefValue{Int}
end
function MeasureBase.basemeasure(μ::_CountedWeight)
    μ.n[] += 1
    return MeasureBase.weightedmeasure(-1.0, MeasureBase.LebesgueBase())
end
MeasureBase.logdensity_def(::_CountedWeight, x) = -abs(x)
MeasureBase.insupportof(::_CountedWeight, x) = true

@testset "base measures are only computed once" begin
    μ = _CountedWeight(Ref(0))
    count_of(f) = (μ.n[] = 0; f(); μ.n[])
    @test count_of(() -> logdensityof(μ, 0.3)) == 1
    @test count_of(() -> logdensityof(MeasureBase.weightedmeasure(0.5, μ), 0.3)) == 1
    @test count_of(() -> MeasureBase.rootmeasure(μ)) == 1
    @test checked_arg(μ, 0.3) == 0.3
    @test logdensityof(μ, 0.3) == -1.3
    @test MeasureBase.rootmeasure(μ) === MeasureBase.LebesgueBase()
    @test_throws ArgumentError checked_arg(μ, [0.3])
end

# A chain of base measures whose types aren't part of each other. Inference limits recursions over such types.
struct _ChainStart{T} <: AbstractMeasure
    x::T
end
struct _ChainMiddle{T,S} <: AbstractMeasure
    x::T
    y::S
end
struct _ChainEnd{T} <: AbstractMeasure
    x::T
end
MeasureBase.basemeasure(μ::_ChainStart) = _ChainMiddle(μ.x, (μ.x, 1))
MeasureBase.basemeasure(μ::_ChainMiddle) = _ChainEnd((μ.y, (μ.x, 1.0f0)))
MeasureBase.basemeasure(μ::_ChainEnd) = MeasureBase.weightedmeasure(-1.0, MeasureBase.LebesgueBase())

struct _Countdown{N} <: AbstractMeasure end
MeasureBase.basemeasure(::_Countdown{N}) where {N} = _Countdown{N - 1}()
MeasureBase.basemeasure(::_Countdown{0}) = MeasureBase.LebesgueBase()

@testset "base measure sequence of length $n" for n in (0, 6, 7, 8, 9, 20)
    s = MeasureBase.basemeasure_sequence(_Countdown{n}())
    @test s == (ntuple(i -> _Countdown{n + 1 - i}(), n + 1)..., MeasureBase.LebesgueBase())
    @test length(s) == MeasureBase.basemeasure_depth(_Countdown{n}()) + 1
end

@testset "depth and root of long chains are inferred" begin
    μ = _ChainStart(0.5)
    for (ν, n) in ((μ, 4), (MeasureBase.weightedmeasure(0.5, μ), 5), (MeasureBase.normalize(MeasureBase.weightedmeasure(0.5, μ)), 5))
        @test @inferred(MeasureBase.basemeasure_depth(ν)) == n
        @test @inferred(MeasureBase.rootmeasure(ν)) === MeasureBase.LebesgueBase()
        @test length(@inferred(MeasureBase.basemeasure_sequence(ν))) == n + 1
    end
end

@testset "checked_arg of weighted measures is type stable" begin
    for μ in (MeasureBase.WeightedMeasure(0.5, _WeightedBase()), MeasureBase.normalize(MeasureBase.WeightedMeasure(0.5f0, _WeightedBase())))
        @test @inferred(checked_arg(μ, 0.3)) === 0.3
        @test_throws ArgumentError checked_arg(μ, [0.3])
    end
end

@testset "fast_dof" begin
    using MeasureBase: fast_dof, NoFastDOF, NoDOF, StdNormal, Lebesgue, Dirac, Counting
    using MeasureBase: weightedmeasure, productmeasure, mbind, mcombine, transport_to, batched_rand_impl, GenContext
    using InverseFunctions: inverse

    # Static for primitive and standard measures and their wrappers:
    @test @inferred(fast_dof(StdNormal())) === static(1)
    @test @inferred(fast_dof(Lebesgue())) === static(1)
    @test @inferred(fast_dof(Dirac(0.3))) === static(0)
    @test @inferred(fast_dof(weightedmeasure(0.3, StdExponential()))) === static(1)
    @test fast_dof(Counting(Int)) isa NoDOF
    # Constant time for powers, products and combinations of such measures:
    @test @inferred(fast_dof(StdNormal()^static(3))) === static(3)
    @test fast_dof(StdNormal()^(2, 3)) == 6
    @test @inferred(fast_dof(productmeasure((a = StdNormal(), b = StdExponential()^static(2))))) === static(3)
    @test fast_dof(productmeasure([weightedmeasure(log(i), StdNormal()) for i in 1:4])) == 4
    @test fast_dof(mcombine(vcat, StdNormal()^2, StdUniform()^3)) == 5
    @test fast_dof(mbind(x -> StdNormal()^2, StdNormal(), vcat)) isa NoDOF

    # Products over arrays of marginals with several DOF each need a sum
    # over the marginals, transports and draws use the exact DOF:
    p = productmeasure([StdExponential()^2 for _ in 1:3])
    @test fast_dof(p) isa NoFastDOF
    @test getdof(p) == 6
    f = transport_to(StdNormal()^6, p)
    x = [[0.5, 1.0], [2.0, 0.1], [0.3, 0.7]]
    @test inverse(f)(f(x)) ≈ x
    X = batched_rand_impl(GenContext{Float64}(), p, (2,))
    @test size(X) == (2, 3, 2) && all(>(0), X)
    @test size(rand(p)) == (3,) && all(xi -> all(>(0), xi), rand(p))
end
