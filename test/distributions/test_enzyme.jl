# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

import Enzyme

@testset "Enzyme batched Dirichlet observation scores" begin
    batch(m, x) = sum(MeasureBase.logdensities(m, x))
    for T in (Float32, Float64), α in (T[1, 2, 3], T[100, 200, 300])
        m = asmeasure(Dirichlet(α))
        x = repeat(α ./ sum(α), 1, 2)
        expected = (α .- 1) ./ x
        dx = zero(x)
        Enzyme.autodiff(
            Enzyme.Reverse, batch, Enzyme.Active, Enzyme.Const(m), Enzyme.Duplicated(x, dx),
        )
        @test dx ≈ expected rtol=30eps(T)
        forward = first(Enzyme.autodiff(
            Enzyme.Forward, batch, Enzyme.Duplicated, Enzyme.Const(m), Enzyme.Duplicated(x, one.(x)),
        ))
        @test forward ≈ sum(expected) rtol=30eps(T)
    end
end

@testset "Enzyme Multinomial columns with a zero probability" begin
    score(p, X, j) = MeasureBase.logdensities(asmeasure(Multinomial(6, p; check_args = false)), X)[j]
    X = [0 1 1; 3 3 2; 3 3 3]
    for (j, expected) in enumerate(([0.0, 10.0, 30/7], zeros(3), [Inf, 20/3, 30/7]))
        g = first(Enzyme.gradient(Enzyme.Reverse, score, [0.0, 0.3, 0.7], Enzyme.Const(X), Enzyme.Const(j)))
        @test all(isapprox.(g, expected))
    end
end

@testset "Enzyme count endpoint derivatives" begin
    for (d, x, p, slope) in (
        (p -> Bernoulli(p; check_args = false), 0, 0.0, -1.0),
        (p -> Bernoulli(p; check_args = false), 1, 1.0, 1.0),
        (p -> Binomial(5, p; check_args = false), 0, 0.0, -5.0),
        (p -> Binomial(5, p; check_args = false), 5, 1.0, 5.0),
        (p -> Geometric(p; check_args = false), 0, 1.0, 1.0),
        (p -> NegativeBinomial(2.5, p; check_args = false), 0, 1.0, 2.5),
    )
        @test only(Enzyme.gradient(Enzyme.Reverse, q -> logdensityof(asmeasure(d(q)), x), p)) == slope
    end
end

@testset "Poisson floating observation derivative" begin
    for T in (Float32, Float64)
        m = asmeasure(Poisson(one(T)))
        score(x) = logdensity_def(m, x)
        @test only(Enzyme.gradient(Enzyme.Reverse, score, one(T))) ≈ T(Base.MathConstants.eulergamma) - 1
    end
end

@testset "Enzyme negative-binomial parameter scores" begin
    for (r, p, k) in ((2.5, 0.3, 3), (10_000.0f0, prevfloat(1.0f0), 1))
        mass(r, p) = logdensityof(asmeasure(NegativeBinomial(r, p; check_args = false)), k)
        dr = log(p) + sum(j -> inv(r + j), 0:(k - 1))
        dp = r / p - k / (1 - p)
        reverse = Enzyme.gradient(Enzyme.Reverse, mass, r, p)
        @test reverse[1] ≈ dr rtol = 30eps(typeof(r))
        @test reverse[2] ≈ dp rtol = 30eps(typeof(r))
    end
end

@testset "Enzyme shape and probability derivatives" begin
    # The gamma shape derivative is an independent 50-digit reference
    # (also used in test_reference_values.jl); the beta derivatives follow
    # from I_x(a, 1) = x^a and I_x(1, b) = 1 - (1 - x)^b.
    a, x = 2.5, 2.75
    g = Gamma(a, 1)
    dα = -0.245741695389706
    gx = pdf(g, x)
    b = 0.3
    dβa, dβb = b * log(b), -(1 - b) * log1p(-b)
    gamma(a) = Gamma(a, 1; check_args = false)
    beta(a, b) = Beta(a, b; check_args = false)

    for (f, args, expected) in (
        ((a, x) -> smf(gamma(a), x), (a, x), (dα, gx)),
        ((a, x) -> csmf(gamma(a), x), (a, x), (-dα, -gx)),
        ((a, p) -> invsmf(gamma(a), p), (a, cdf(g, x)), (-dα / gx, 1 / gx)),
        ((a, q) -> invcsmf(gamma(a), q), (a, ccdf(g, x)), (-dα / gx, -1 / gx)),
        ((a, b, x) -> smf(beta(a, b), x), (1.0, 1.0, b), (dβa, dβb, 1.0)),
        ((a, b, p) -> invsmf(beta(a, b), p), (1.0, 1.0, b), (-dβa, -dβb, 1.0)),
    )
        reverse = Enzyme.gradient(Enzyme.Reverse, f, args...)
        @test all(isapprox.(reverse, expected; rtol = 1e-10))
        forward = only(
            Enzyme.autodiff(Enzyme.Forward, f, Enzyme.Duplicated.(args, one.(args))...),
        )
        @test forward ≈ sum(expected) rtol = 1e-10
    end

    # Constant shape arguments and zero adjoints at support boundaries.
    @test only(Enzyme.gradient(Enzyme.Reverse, p -> invsmf(g, p), cdf(g, x))) ≈ 1 / gx
    f(a) = smf(gamma(a), 0.0)
    @test only(Enzyme.gradient(Enzyme.Reverse, f, 2.5)) == 0
end

@testset "Enzyme beta constant shapes and Float32 tails" begin
    d, x = Beta(2.0, 3.0), 0.3
    for (f, z, expected) in
        ((z -> smf(d, z), x, pdf(d, x)), (p -> invsmf(d, p), cdf(d, x), inv(pdf(d, x))))
        reverse = only(Enzyme.gradient(Enzyme.Reverse, f, z))
        forward = only(Enzyme.autodiff(Enzyme.Forward, f, Enzyme.Duplicated(z, one(z))))
        @test reverse ≈ expected
        @test forward ≈ expected
    end

    # Q(p; a, 1) = p^(1/a); the mirrored upper-tail quantile uses
    # the complementary coordinate returned by the same inverse call.
    a, p = 50.0f0, 1.0f-6
    q = Float64(p)^(1 / Float64(a))
    dshape = -q * log(Float64(p)) / Float64(a)^2
    dp = q / (Float64(a) * Float64(p))
    for (f, expected) in (
        ((a, p) -> invsmf(Beta(a, 1.0f0; check_args = false), p), (dshape, dp)),
        ((a, p) -> invcsmf(Beta(1.0f0, a; check_args = false), p), (-dshape, -dp)),
    )
        args = (a, p)
        reverse = Enzyme.gradient(Enzyme.Reverse, f, args...)
        forward = only(
            Enzyme.autodiff(Enzyme.Forward, f, Enzyme.Duplicated.(args, one.(args))...),
        )
        @test all(isapprox.(reverse, expected; rtol = 64eps(Float32)))
        @test forward ≈ sum(expected) rtol = 64eps(Float32)
    end
end

@testset "Enzyme normal log-tail derivatives" begin
    for T in (Float32, Float64), x in T.((-16, -2, 0, 2, 16))
        for (f, reference) in ((logsmf, logcdf), (logcsmf, logccdf))
            expected =
                T(exp(logpdf(Normal(), Float64(x)) - reference(Normal(), Float64(x))))
            expected = f === logcsmf ? -expected : expected
            derivative = only(Enzyme.gradient(Enzyme.Reverse, z -> f(StdNormal(), z), x))
            @test derivative ≈ expected rtol = eps(T) * (4 + abs2(x))
        end
    end
    for (f, x) in (
        (MeasureBase._erf, 0.8),
        (MeasureBase._erfc, 1.2),
        (MeasureBase._erfcx, 2.5),
        (MeasureBase._logerfc, -1.2),
        (MeasureBase._erfinv, 0.6),
        (MeasureBase._erfcinv, 1e-25),
        (transport_to(StdUniform(), Half(StdNormal())), 0.8),
        (transport_to(Half(StdNormal()), StdUniform()), 0.9),
    )
        rev = only(Enzyme.gradient(Enzyme.Reverse, f, x))
        fwd = only(Enzyme.autodiff(Enzyme.Forward, f, Enzyme.Duplicated(x, 1.0)))
        @test rev ≈ fwd rtol = 1e-12
        @test rev ≈ ForwardDiff.derivative(f, x) rtol = 1e-12
    end
    rev2 = Enzyme.gradient(Enzyme.Reverse, MeasureBase._erf, -0.3, 1.1)
    fwd2 = only(Enzyme.autodiff(Enzyme.Forward, MeasureBase._erf, Enzyme.Duplicated(-0.3, 1.0), Enzyme.Duplicated(1.1, 1.0)))
    @test collect(rev2) ≈ ForwardDiff.gradient(v -> MeasureBase._erf(v[1], v[2]), [-0.3, 1.1]) rtol = 1e-12
    @test fwd2 ≈ sum(rev2) rtol = 1e-12
end
