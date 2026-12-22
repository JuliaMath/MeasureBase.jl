using Test

using MeasureBase
using MeasureBase: mspace_elsize, mspace_flatsize, preferred_stdmeasure, NoStdTransport
using MeasureBase: StdNormal, StdUniform, StdExponential, StdLogistic, Dirac, productmeasure, getdof, transport_to
using Distributions
using LinearAlgebra: I

@testset "shape contract for Distributions" begin
    @test @inferred(mspace_elsize(Normal(1, 2))) === ()
    @test @inferred(mspace_elsize(asmeasure(Normal(1, 2)))) === ()
    @test @inferred(mspace_flatsize(asmeasure(MvNormal(zeros(3), I(3))))) == (3,)
    @test @inferred(mspace_elsize(asmeasure(MvNormal(zeros(3), I(3)))^4)) == (4,)
    @test @inferred(mspace_flatsize(asmeasure(MvNormal(zeros(3), I(3)))^4)) == (3, 4)

    @test @inferred(preferred_stdmeasure(Normal(1, 2))) === StdNormal
    @test @inferred(preferred_stdmeasure(asmeasure(Normal(1, 2)))) === StdNormal
    @test @inferred(preferred_stdmeasure(3 + 2 * Normal())) === StdNormal
    @test @inferred(preferred_stdmeasure(Uniform(1, 2))) === StdUniform
    @test @inferred(preferred_stdmeasure(Exponential(2.0))) === StdExponential
    @test @inferred(preferred_stdmeasure(Logistic(1, 2))) === StdLogistic
    @test @inferred(preferred_stdmeasure(Beta(2, 3))) === StdLogistic
    @test @inferred(preferred_stdmeasure(truncated(Normal(), 0, 1))) === StdLogistic
    @test @inferred(preferred_stdmeasure(MvNormal(zeros(2), I(2)))) === StdNormal
    @test @inferred(preferred_stdmeasure(Dirichlet([1.0, 2.0]))) === StdLogistic
    @test @inferred(preferred_stdmeasure(Poisson(3))) <: NoStdTransport

    @test @inferred(preferred_stdmeasure(productmeasure((asmeasure(Beta(2, 3)), asmeasure(Normal()))))) === StdNormal
    @test @inferred(preferred_stdmeasure(productmeasure((a = Dirac(1.0), b = asmeasure(Beta(2, 3)))))) === StdLogistic
    @test @inferred(preferred_stdmeasure(productmeasure((a = asmeasure(Poisson(2)), b = asmeasure(Beta(2, 3)))))) <: NoStdTransport
    @test @inferred(preferred_stdmeasure(productmeasure([asmeasure(Normal(i, 1)) for i in 1:3]))) === StdNormal
    @test @inferred(preferred_stdmeasure(product_distribution([Beta(2, 3), Beta(1, 1)]))) === StdLogistic

    z = 1 + im
    normal = asmeasure(Normal())
    @test !insupportof(normal, z)
    @test_throws ArgumentError logdensityof(normal, z)
    @test_throws ArgumentError logdensities(asmeasure(Laplace()), [z])
    @test_throws ArgumentError logdensities(normal, ComplexF32[])
    normal_product = productmeasure([Normal(), Normal(1, 2)])
    @test_throws ArgumentError logdensities(normal_product, fill(z, 2, 2))

    # Wrong variate sizes throw instead of broadcasting singleton dimensions:
    for (m, x) in [(asmeasure(MvNormal(zeros(2), I(2))), [0.0]), (asmeasure(MvNormal(zeros(2), I(2))), zeros(3)), (asmeasure(Dirichlet(ones(3))), [1.0])]
        @test_throws ArgumentError logdensityof(m, x)
        @test_throws ArgumentError logdensities(m, repeat(x, 1, 4))
        @test_throws ArgumentError transport_to(StdNormal()^getdof(m), m)(x)
    end

    lkj = asmeasure(LKJCholesky(3, 1.0))
    @test @inferred(mspace_elsize(lkj)) isa MeasureBase.NoMSpaceElementSize
    @test @inferred(mspace_flatsize(lkj)) isa MeasureBase.NoMSpaceElementSize
    X_lkj = [rand(LKJCholesky(3, 1.0)) for _ in 1:3]
    @test logdensities(lkj, X_lkj) ≈ logdensityof.(Ref(lkj), X_lkj)
end
