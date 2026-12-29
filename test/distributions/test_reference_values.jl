# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

# Densities, derivatives and tails of the wrapped distribution families
# against independent references: analytic values and higher precision.

using Test

using LinearAlgebra
using Distributions
import AffineMaps
using ArraysOfArrays: nestedview, flatview
import Pkg
import ForwardDiff, Zygote
@isdefined(TEST_MOONCAKE) ||
    (const TEST_MOONCAKE = haskey(Pkg.project().dependencies, "Mooncake"))
@static if TEST_MOONCAKE
    import Mooncake
end
using SpecialFunctions: digamma, loggamma, logbeta

using MeasureBase
using MeasureBase: StdNormal, StdUniform, transport_to, logdensities, pushfwd

const _base_derivatives = (
    ForwardDiff = (f, x) -> x isa Real ? ForwardDiff.derivative(f, x) : ForwardDiff.gradient(f, x),
    Zygote = (f, x) -> something(only(Zygote.gradient(f, x)), zero(x)),
)
const _derivatives = @static if TEST_MOONCAKE
    merge(
        _base_derivatives,
        (
            Mooncake = (f, x) ->
                Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(f, x), f, x)[2][2],
        ),
    )
else
    _base_derivatives
end

@testset "reference values" begin
    @testset "count support with observation tangents" begin
        for d in (Poisson(2.0), Bernoulli(0.3), Binomial(4, 0.3), Geometric(0.3), NegativeBinomial(2.5, 0.3)),
            x in (-1.0, -0.5, 0.0, 0.5, 1.0, 4.0, 5.0), seed in (-1.0, 1.0)
            m = asmeasure(d)
            y = ForwardDiff.Dual(x, seed)
            @test MeasureBase.insupportof(m, y) == Distributions.insupport(d, x)
            @test ForwardDiff.value(logdensityof(m, y)) ≈ logpdf(d, x)
        end
        for (d, x, expected) in ((Bernoulli(0.3), 1.0, log(0.3)), (Binomial(4, 0.0), 0.0, 0.0),
                                 (Binomial(4, 1.0), 4.0, 0.0), (Geometric(1.0), 0.0, 0.0),
                                 (NegativeBinomial(2.5, 1.0), 0.0, 0.0))
            y = logdensity_def(asmeasure(d), ForwardDiff.Dual(x, 1.0))
            @test ForwardDiff.value(y) == expected
            @test iszero(only(ForwardDiff.partials(y)))
        end
        m = asmeasure(Poisson(2.0))
        x = [1.0, 4.0]
        @test ForwardDiff.gradient(y -> sum(logdensities(m, y)), x) ≈ log(2.0) .- digamma.(x .+ 1)
    end

    @testset "count probabilities and endpoint derivatives" begin
        ld(d, k) = logdensityof(asmeasure(d), k)
        p = 0.3f0
        @test ld(Bernoulli(p), true) === log(p)
        @test ld(Bernoulli(p), 1.0) === log(Float64(p))
        @test ld(Bernoulli(p), 0.0) === log1p(-Float64(p))
        for (f, θ, slope) in (
            (p -> ld(Bernoulli(p; check_args = false), 0), 0.0, -1.0),
            (p -> ld(Bernoulli(p; check_args = false), 1), 1.0, 1.0),
            (p -> ld(Binomial(5, p; check_args = false), 0), 0.0, -5.0),
            (p -> ld(Binomial(5, p; check_args = false), 5), 1.0, 5.0),
            (λ -> ld(Poisson(λ; check_args = false), 0), 0.0, -1.0),
            (p -> ld(Geometric(p; check_args = false), 0), 1.0, 1.0),
            (p -> ld(NegativeBinomial(2.5, p; check_args = false), 0), 1.0, 2.5),
        )
            @test iszero(f(θ))
            for derivative in _derivatives
                @test derivative(f, θ) == slope
            end
        end
        for k in (1, 2.0), derivative in _derivatives
            @test derivative(λ -> ld(Poisson(λ; check_args = false), k), 0.0) == Inf
        end
        # An interior count has zero mass at either probability endpoint.
        for (n, k) in ((14, 5), (21, 10)), (p, slope) in ((0.0, Inf), (1.0, -Inf))
            f(q) = ld(Binomial(n, q; check_args = false), k)
            @test f(p) == -Inf
            for derivative in _derivatives
                @test derivative(f, p) == slope
            end
        end
        for T in (Float32, Float64)
            for (n, k, p) in ((5, 2, T(0.25)), (21, 10, nextfloat(zero(T))), (100_000, 30_000, T(0.3)))
                q = BigFloat(p)
                reference = loggamma(big(n + 1.0)) - loggamma(big(k + 1.0)) - loggamma(big(n - k + 1.0)) +
                    k * log(q) + (n - k) * log1p(-q)
                @test ld(Binomial(n, p), k) isa T
                @test ld(Binomial(n, p), k) ≈ T(reference) rtol = 16eps(T)
            end
            for (r, k, p) in ((T(2.5), 3, T(0.4)), (T(9), 10, nextfloat(zero(T))), (T(100_000), 50_000, T(2 / 3)))
                a, q = BigFloat(r), BigFloat(p)
                reference = loggamma(a + k) - loggamma(a) - loggamma(big(k + 1.0)) + a * log(q) + k * log1p(-q)
                @test ld(NegativeBinomial(r, p), k) isa T
                @test ld(NegativeBinomial(r, p), k) ≈ T(reference) rtol = 16eps(T)
            end
            @test ld(NegativeBinomial(nextfloat(zero(T)), zero(T); check_args = false), 1) == -Inf
            @test ld(Geometric(T(1)), 0) === zero(T)
            @test ld(Binomial(0, T(1)), 0) === zero(T)
            for d in (Binomial(5, T(0.3)), Geometric(T(0.5)), NegativeBinomial(T(2), T(0.3)))
                @test logdensities(asmeasure(d), T[-1, 0.5, Inf]) == fill(-T(Inf), 3)
            end
        end
    end

    @testset "Categorical with mixed precision" begin
        p = Float32[nextfloat(0.25f0), 0.25f0 - eps(0.25f0), 0.5f0]
        m = asmeasure(Categorical(p))
        for i in eachindex(p)
            expected = Float64(log(BigFloat(p[i])))
            @test logdensityof(m, Float64(i)) ≈ expected rtol = 2eps()
            @test logdensity_def(m, Float64(i)) ≈ expected rtol = 2eps()
            @test logdensityof(m, i) isa Float32
        end
        @test logdensities(m, [2.0, 0.5, 5.0]) ≈ [log(Float64(p[2])), -Inf, -Inf]
    end

    @testset "Multinomial precision and count totals" begin
        reference(p, x, n) = loggamma(BigFloat(n) + 1) + sum(zip(p, x)) do (q, k)
            iszero(k) ? zero(BigFloat) : k * log(BigFloat(q)) - loggamma(BigFloat(k) + 1)
        end
        p = Float32[0.17, 0.31, 0.52]
        x = Float64[2, 1, 3]
        m = asmeasure(Multinomial(6, p))
        @test logdensityof(m, x) isa Float64
        @test logdensityof(m, x) ≈ Float64(reference(p, x, 6)) rtol = 4eps()
        @test logdensity_def(m, x) == logdensityof(m, x)
        @test logdensities(m, hcat(x, [3, 1, 3])) ≈ [logdensityof(m, x), -Inf]
        for T in (Float32, Float64)
            p = T[1/8, 3/8, 1/2]
            n = 2^24
            x = n .* p
            m = asmeasure(Multinomial(n, p))
            for counts in (x, x .+ [2048, 0, -2048])
                @test logdensityof(m, counts) ≈ T(reference(p, counts, n)) rtol = 8eps(T)
            end
            q = prevfloat(one(T))
            for n in (1, 6, 10, 2^24)
                edge = asmeasure(Multinomial(n, T[q, 1 - q]))
                @test logdensityof(edge, T[n, 0]) ≈ n * log(q) rtol = 4eps(T)
                @test logdensityof(asmeasure(Multinomial(n, T[1, 0])), T[n, 0]) == zero(T)
            end
            for n in (2^24, Base.Sys.WORD_SIZE == 64 ? Int(2)^53 : 2^30)
                edge = asmeasure(Multinomial(n, T[0.5, 0.5]))
                valid, invalid = T[n, 0], T[n, 1]
                @test MeasureBase.insupportof(edge, valid)
                @test !MeasureBase.insupportof(edge, invalid)
                @test logdensityof(edge, invalid) == -Inf
                @test logdensities(edge, hcat(valid, invalid)) == [logdensityof(edge, valid), -Inf]
            end
        end
        for n in (0, 6, 48)
            counts = [0, n ÷ 2, n ÷ 2]
            probs = [0.0, 0.25, 0.75]
            data = hcat(counts, counts + [1, 0, 0])
            density(p) = logdensities(asmeasure(Multinomial(n, p; check_args = false)), data)
            for derivative in _derivatives
                @test derivative(p -> density(p)[1], probs) ≈ [0, 2n, 2n/3]
                @test iszero(derivative(p -> density(p)[2], probs))
            end
        end
        xzero = [1, 2, 3]
        at_zero(p) = asmeasure(Multinomial(6, [p, 0.3, 0.7]; check_args = false))
        @test MeasureBase.insupportof(at_zero(0.0), xzero)
        @test logdensityof(at_zero(0.0), xzero) == -Inf
        for derivative in _derivatives
            @test derivative(p -> logdensityof(at_zero(p), xzero), 0.0) == Inf
        end
        columns = [0 1 1; 3 3 2; 3 3 3]
        scores(p) = logdensities(asmeasure(Multinomial(6, p; check_args = false)), columns)
        concentrated(q) = logdensityof(asmeasure(Multinomial(1024, q; check_args = false)), [1, 511, 512])
        p = [0.0, 0.3, 0.7]
        for derivative in _derivatives
            for (j, expected) in enumerate(([0.0, 10.0, 30/7], zeros(3), [Inf, 20/3, 30/7]))
                @test all(isapprox.(derivative(q -> scores(q)[j], p), expected))
            end
            @test all(isapprox.(derivative(concentrated, p), [Inf, 511 / p[2], 512 / p[3]]))
        end
        p16 = Float16[1/8, 3/8, 1/2]
        n = 2^16
        counts = [n ÷ 8, 3n ÷ 8, n ÷ 2]
        @test logdensityof(asmeasure(Multinomial(n, p16)), counts) === Float16(reference(p16, counts, n))
    end

    @testset "concentrated Beta boundary scores" begin
        a, b = 13.5, 21.3
        score(v) = logdensityof(asmeasure(Beta(v[1], v[2]; check_args = false)), v[3])
        for x in (0.0, nextfloat(0.0), 1.0)
            expected = (log(x) + digamma(a + b) - digamma(a), log1p(-x) + digamma(a + b) - digamma(b),
                (a - 1) / x - (b - 1) / (1 - x))
            for derivative in _derivatives
                @test all(isapprox.(derivative(score, [a, b, x]), expected; rtol = 32eps()))
            end
        end
    end

    @testset "densities of affine pushforwards" begin
        # The law of `2z` for a standard normal `z`:
        p = pushfwd(AffineMaps.Mul(2.0I(2)), StdNormal()^2)
        Y = [0.0 0.3 -1.2; 0.0 1.1 0.4]
        ℓ_ref = logpdf(MvNormal(zeros(2), 4.0I(2)), Y)
        @test logdensity_def(p, Y[:, 2]) ≈ ℓ_ref[2]
        @test MeasureBase.batched_logdensity_def(p, zeros(2)) ≈ ℓ_ref[1]
        @test collect(MeasureBase.batched_logdensity_def(p, Y)) ≈ ℓ_ref
        @test logdensities(p, Y) ≈ ℓ_ref
        @test logdensity_def(p^3, Y) ≈ sum(ℓ_ref)
        @test logdensity_rel(p^3, basemeasure(p)^3, Y) ≈ sum(ℓ_ref)
        @test logdensityof(p^3, Y) ≈ sum(ℓ_ref)
    end

    @testset "derivatives at unit shapes and medians" begin
        ld(d, x) = logdensityof(asmeasure(d), x)
        α, x = [1.0, 2.0, 3.0], [0.2, 0.3, 0.5]
        cases = [
            (a -> ld(Gamma(a, 1.5), 2.0), 1.0, log(2.0 / 1.5) - digamma(1.0)),
            (a -> ld(Beta(a, 2.0), 0.2), 1.0, log(0.2) - digamma(1.0) + digamma(3.0)),
            (b -> ld(Beta(2.0, b), 0.2), 1.0, log(0.8) - digamma(1.0) + digamma(3.0)),
            (a -> ld(Weibull(a, 1.5), 2.0), 1.0, 1 + log(2.0 / 1.5) * (1 - 2.0 / 1.5)),
            (a -> ld(Dirichlet(a), x), α, log.(x) .- digamma.(α) .+ digamma(sum(α))),
            (transport_to(asmeasure(Laplace(0.3, 1.3)), StdUniform()), 0.5, 2 * 1.3),
            (transport_to(StdUniform(), asmeasure(Laplace(0.3, 1.3))), 0.3, 1 / (2 * 1.3)),
            (transport_to(asmeasure(Cauchy(0.3, 1.3)), StdUniform()), 0.5, π * 1.3),
            (transport_to(StdUniform(), asmeasure(Cauchy(0.3, 1.3))), 0.3, 1 / (π * 1.3)),
            (transport_to(StdNormal(), asmeasure(Cauchy(0.3, 1.3))), 0.3, sqrt(2π) / (π * 1.3)),
        ]
        @testset "$backend" for (backend, ∂) in pairs(_derivatives)
            for (f, x, ref) in cases
                @test ∂(f, x) ≈ ref
            end
        end
        # The endpoints at unit shapes:
        @test ld(Gamma(1.0, 2.0), 0.0) ≈ -log(2.0)
        @test ForwardDiff.derivative(x -> ld(Gamma(1.0, 2.0), x), 0.0) ≈ -0.5
        @test ld(Beta(1.0, 2.0), 0.0) ≈ log(2.0) && ld(Beta(2.0, 1.0), 1.0) ≈ log(2.0)
        @test ld(Poisson(0.0), 0) == 0
        # Far tails, where the unselected branches overflow:
        @test _derivatives.Zygote(transport_to(StdUniform(), asmeasure(Laplace())), -800.0) == 0
        @test _derivatives.Zygote(transport_to(StdUniform(), asmeasure(Laplace(0f0, 1f0))), -90f0) ≈ exp(-90f0) / 2
    end

    @testset "shape derivatives of the incomplete gamma and beta functions" begin
        # Reference values from mpmath (numerical differentiation at 50 digits):
        for (a, x, ref) in [
            (0.01, 1.0e-5, -9.8167252611925644),
            (0.01, 0.5, -0.56554591171525781),
            (0.01, 20.0, -1.0564460222193207e-10),
            (0.5, 0.01, -0.52251433779748302),
            (0.5, 1.9, -0.15075191952357514),
            (2.5, 2.75, -0.245741695389706),
            (2.5, 125.0, -2.2719815141074742e-51),
            (100.0, 80.0, -0.0044026432434686354),
            (100.0, 117.0, -0.010053392530833614),
            (10000.0, 9800.0, -0.00053081913130245152),
            (10000.0, 10000.0, -0.0039894560494536683),
            (10000.0, 10300.0, -4.7684995140463611e-5),
        ]
            @test MeasureBase._gamma_cdf_dshape(a, x) ≈ ref rtol = 1e-10
        end
        for (a, b, x, ref_a, ref_b) in [
            (0.01, 0.01, 0.5, -25.004009427632699, 25.004009427632699),
            (0.01, 10.0, 1.0e-30, -34.160918876479137, 0.00054187794405317934),
            (0.1, 3.0, 0.2, -0.52003687114105701, 0.021625588481686938),
            (2.0, 3.0, 0.3, -0.2460937277467235, 0.12954506096487189),
            (2.0, 3.0, 0.7, -0.069571251131060496, 0.08187252372208087),
            (3.0, 0.1, 0.99, -0.027525027681462349, 2.3542697095364313),
            (30.0, 30.0, 0.45, -0.040413295224917996, 0.036568626794300736),
            (0.5, 10000.0, 1.0e-5, -0.82292693041303622, 1.6143697022234938e-5),
            (10000.0, 0.5, 0.99999, -1.6143697022205549e-5, 0.82292693041278708),
            (1000.0, 10000.0, 0.09, -0.011439648473102025, 0.001137496159575596),
            (10000.0, 10000.0, 0.497, -0.0019740649137160666, 0.0019622559785972475),
            (0.01, 10000.0, 0.0001, -0.22385735472191154, 3.699968863145381e-7),
        ]
            ∂a, ∂b = MeasureBase._beta_cdf_dshape(a, b, x)
            @test ∂a ≈ ref_a rtol = 1e-10
            @test ∂b ≈ ref_b rtol = 1e-10
        end
        @test MeasureBase._gamma_cdf_dshape(2.5f0, 2.75f0) ≈ -0.245741695389706 rtol = eps(Float32)
        ∂32 = MeasureBase._beta_cdf_dshape(2f0, 3f0, 0.3f0)
        @test ∂32 isa NTuple{2,Float32} && all(isapprox.(∂32, MeasureBase._beta_cdf_dshape(2.0, 3.0, Float64(0.3f0)), rtol = eps(Float32)))
        # Constant at the ends of the support, NaN outside of the domain:
        @test MeasureBase._gamma_cdf_dshape(2.0, 0.0) == 0 == MeasureBase._gamma_cdf_dshape(2.0, Inf)
        @test isnan(MeasureBase._gamma_cdf_dshape(2.0, -1.0)) && isnan(MeasureBase._gamma_cdf_dshape(0.0, 1.0))
        @test MeasureBase._beta_cdf_dshape(2.0, 3.0, 0.0) == (0, 0) == MeasureBase._beta_cdf_dshape(2.0, 3.0, 1.0)
        @test all(isnan, MeasureBase._beta_cdf_dshape(2.0, 3.0, 1.5)) && all(isnan, MeasureBase._beta_cdf_dshape(2.0, -1.0, 0.5))
    end

    @testset "shape derivatives of transports" begin
        # Fourth-order central differences as references:
        fd(f, a::Real) = (h = 1e-4 * a; (8 * (f(a + h) - f(a - h)) - (f(a + 2h) - f(a - 2h))) / (12 * h))
        fd(f, a::AbstractVector) = [fd(t -> f(setindex!(copy(a), t, i)), a[i]) for i in eachindex(a)]
        @testset "$backend" for (backend, ∂) in pairs(_derivatives)
            for shape in [0.05, 0.8, 3.0, 50.0, 2000.0]
                x_gamma = quantile(Gamma(shape, 1.5), 0.3)
                x_beta, y_beta = quantile(Beta(shape, 2.0), 0.6), quantile(Beta(1.5, shape), 0.6)
                for f in [
                    a -> transport_to(StdUniform(), Gamma(a, 1.5))(x_gamma),
                    a -> transport_to(Gamma(a, 1.5), StdUniform())(0.97),
                    a -> transport_to(StdUniform(), Beta(a, 2.0))(x_beta),
                    b -> transport_to(StdUniform(), Beta(1.5, b))(y_beta),
                    a -> transport_to(Beta(a, 2.0), StdUniform())(0.2),
                    b -> transport_to(Beta(1.5, b), StdUniform())(0.9),
                ]
                    # (Below the resolution of the variates near one, where the
                    # finite differences vanish:)
                    @test ∂(f, shape) ≈ fd(f, shape) rtol = 1e-7 atol = 1e-15
                end
            end
            # Families of gamma and beta variates:
            for (f, a) in [
                (ν -> transport_to(StdNormal(), Chisq(ν))(0.7), 2.3),
                (θ -> transport_to(Erlang(3, θ), StdNormal())(0.4), 1.5),
                (α -> transport_to(StdNormal(), InverseGamma(α, 1.3))(0.8), 2.5),
                (θ -> transport_to(InverseGamma(2.5, θ), StdUniform())(0.3), 1.3),
                (ν -> transport_to(StdNormal(), FDist(ν, 5.0))(0.8), 3.0),
                (ν -> transport_to(FDist(3.0, ν), StdNormal())(0.3), 5.0),
                (β -> transport_to(StdUniform(), BetaPrime(2.0, β))(0.8), 3.0),
                (α -> transport_to(BetaPrime(α, 0.6), StdNormal())(1.2), 0.4),
            ]
                @test ∂(f, a) ≈ fd(f, a) rtol = 1e-7
            end
            # Dirichlet transports, also with a concentration that depends on
            # another parameter:
            x, u, U = [0.2, 0.3, 0.5], [0.3, 0.8], [0.3 0.1 0.9; 0.8 0.5 0.2]
            for α in [[0.3, 2.0, 40.0], [2.0, 3.0, 4.0]]
                to_uniform = α -> dot([0.4, -0.7], transport_to(StdUniform()^2, Dirichlet(α))(x))
                from_uniform = α -> dot([0.2, -0.5, 0.7], transport_to(Dirichlet(α), StdUniform()^2)(u))
                @test ∂(to_uniform, α) ≈ fd(to_uniform, α) rtol = 1e-7
                @test ∂(from_uniform, α) ≈ fd(from_uniform, α) rtol = 1e-7
                hierarchical = τ -> from_uniform(τ .* α)
                @test ∂(hierarchical, 1.5) ≈ fd(hierarchical, 1.5) rtol = 1e-7
                batched = α -> sum(flatview(transport_to(Dirichlet(α), StdUniform()^2).(nestedview(U))) .* [0.2, -0.5, 0.7])
                @test ∂(batched, α) ≈ fd(batched, α) rtol = 1e-7
            end
            # Laws of transported variates:
            ℓ_gamma(a) = logdensityof(pushfwd(transport_to(Gamma(a, 1.5), StdNormal()), StdNormal()), 1.7)
            @test ∂(ℓ_gamma, 2.5) ≈ log(1.7 / 1.5) - digamma(2.5)
            α = [0.7, 2.0, 3.0]
            ℓ_dirichlet(α) = logdensityof(pushfwd(transport_to(Dirichlet(α), StdNormal()^2), StdNormal()^2), x)
            @test ∂(ℓ_dirichlet, α) ≈ log.(x) .- digamma.(α) .+ digamma(sum(α))
        end
    end

    @testset "densities of concentrated families" begin
        # The terms of the direct formulas cancel for large shapes, the
        # references are evaluated at 256 bits. Rounding the variate alone
        # changes the densities by about `sqrt(shape) * eps` near the mode:
        ref(f, args...) = setprecision(() -> f(big.(args)...), BigFloat, 256)
        gamma_ref(α, θ, x) = (α - 1) * log(x / θ) - x / θ - loggamma(α) - log(θ)
        beta_ref(α, β, x) = (α - 1) * log(x) + (β - 1) * log1p(-x) - logbeta(α, β)
        poisson_ref(λ, k) = k * log(λ) - λ - loggamma(k + 1)
        a = 1f5
        d = asmeasure(Dirichlet([a, a]))
        midpoint = Float32[0.5, 0.5]
        expected = Float32(ref(beta_ref, a, a, 0.5f0))
        @test logdensityof(d, midpoint) ≈ expected rtol=2eps(Float32)
        @test logdensities(d, hcat(midpoint, midpoint)) ≈ fill(expected, 2) rtol=2eps(Float32)
        function dirichlet_ref(α, x)
            a, y = BigFloat.(α), BigFloat.(x)
            terms = map((ai, yi) -> ai == 1 ? zero(yi) : (ai - 1) * log(yi), a, y)
            loggamma(sum(a)) - sum(loggamma, a) + sum(terms)
        end
        # Compare the represented coordinates, including their sum's low
        # bits for asymmetric shapes, and both sides of the expansion.
        for T in (Float32, Float64), α in (
            T[3, 5, 7], T[5, 10, 15], fill(T(250), 4), fill(T(1e15), 4),
            T[0.5, 100, 400], T[1000, 1300, 1700], T[2e6, 3e6, 7e6],
        )
            x = α ./ sum(α)
            m = asmeasure(Dirichlet(α))
            for y in (x, reverse(x))
                expected = dirichlet_ref(α, y)
                @test logdensityof(m, y) isa T
                @test logdensityof(m, y) ≈ expected atol=16eps(T)*max(1, abs(expected))
                @test logdensities(m, hcat(y, y)) ≈ fill(T(expected), 2) rtol=16eps(T)
                @test ForwardDiff.gradient(z -> logdensityof(m, z), y) ≈ (α .- 1) ./ y rtol=16eps(T)
            end
        end
        for α in (Float32[0.7, 1.5, 2.2], Float32[200, 300, 500])
            x = [0.2, 0.3, 0.5]
            @test logdensityof(asmeasure(Dirichlet(α)), x) ≈ dirichlet_ref(α, x) rtol=16eps()
        end
        α = Float32[7.113917e6, 3.5608822e6, 1.0430871e7]
        x = Float32[0.33695292, 0.16885243, 0.49419463]
        @test logdensityof(asmeasure(Dirichlet(α)), x) ≈ dirichlet_ref(α, x) rtol=8eps(Float32)
        x = [0.0, 0.25, 0.75]
        for a in (0.5, 1.0, 2.0)
            α = [a, 100.0, 300.0]
            @test logdensityof(asmeasure(Dirichlet(α)), x) ≈ dirichlet_ref(α, x)
        end
        @test logdensityof(asmeasure(Dirichlet(Float32[1, 200])), [0, 1]) isa Float32
        α = BigFloat[100, 200, 300]
        x = α ./ sum(α)
        @test logdensityof(asmeasure(Dirichlet(α)), x) ≈ dirichlet_ref(α, x) rtol=256eps(BigFloat)
        for T in (Float32, Float64)
            a = T[100, 200, 300]
            X = T[0.2 0.1; 0.3 0.2; 0.5 0.7]
            f(a, X) = sum(logdensities(asmeasure(Dirichlet(a)), X))
            da, dX = Zygote.gradient(f, a, X)
            expected = vec(sum(log.(X); dims=2)) .+ size(X,2) .* (digamma(sum(a)) .- digamma.(a))
            @test da ≈ expected rtol=30eps(T) atol=40eps(T)
            @test dX ≈ (a .- 1) ./ X rtol=30eps(T)
        end
        for T in (Float32, Float64), s in (10, 1e3, 1e5, 1e7), z in (-3, 0, 2)
            tol = 16 * sqrt(s) * eps(T)
            α, θ = T(s), T(1.5)
            x = T(s * θ * (1 + z / sqrt(s)))
            @test logdensityof(asmeasure(Gamma(α, θ)), x) ≈ ref(gamma_ref, α, θ, x) atol = tol
            α, β = T(s), T(2s / 3)
            x = T(0.6 + z * sqrt(0.24 / (5s / 3)))
            @test logdensityof(asmeasure(Beta(α, β)), x) ≈ ref(beta_ref, α, β, x) atol = tol
            x = T(2 / s * (1 + z / 4))
            @test logdensityof(asmeasure(Beta(T(2), α)), x) ≈ ref(beta_ref, T(2), α, x) atol = tol
            k = round(Int, s + z * sqrt(s))
            @test logdensityof(asmeasure(Poisson(α)), k) ≈ ref(poisson_ref, α, k) atol = tol
        end
        @test logdensityof(asmeasure(Gamma(1f7, 1f0)), 1f7) ≈ -8.977986f0
        @test logdensityof(asmeasure(Beta(1f5, 1f5)), 0.5f0) ≈ 5.8772435f0
        # Shape derivatives across the switch to the expanded forms:
        for a in (prevfloat(10.0), 10.0, 20.0)
            @test ForwardDiff.derivative(a -> logdensityof(asmeasure(Gamma(a, 1.5)), 14.0), a) ≈ log(14.0 / 1.5) - digamma(a)
            @test ForwardDiff.derivative(a -> logdensityof(asmeasure(Beta(a, 12.0)), 0.4), a) ≈ log(0.4) - digamma(a) + digamma(a + 12)
            @test ForwardDiff.derivative(λ -> logdensityof(asmeasure(Poisson(λ)), 12), a) ≈ 12 / a - 1
        end
    end

    @testset "Float32 tails" begin
        # Cauchy quantiles are `-cot(πp)`, up to the rounding of the
        # logistic pivot `logit(p)`:
        f = transport_to(asmeasure(Cauchy(0f0, 1f0)), StdUniform())
        tail = Float32[10.0^-k for k in 37:-1:1]
        ps = vcat(tail, 0.3f0, 0.5f0, 0.7f0, 1 .- reverse(filter(>=(eps(Float32)), tail)))
        xs = f.(ps)
        @test xs isa Vector{Float32}
        pivot_rtol(p) = 4 * eps(Float32) * max(1, abs(log(p / (1 - p))))
        @test all(map((x, p) -> isapprox(x, Float32(-cot(big(π) * p)), rtol = pivot_rtol(Float64(p))), xs, ps))
        @test issorted(xs) && sign.(xs) == sign.(ps .- 0.5f0)
        @test f(1f-9) ≈ -1 / (π * 1f-9) rtol = pivot_rtol(1e-9)
        @test transport_to(asmeasure(Cauchy()), StdUniform())(1e-300) ≈ -1 / (π * 1e-300)

        # Cauchy densities where `z^2` overflows:
        d = Cauchy(0.5f0, 2f0)
        for x in Float32[1f20, -1f25, floatmax(Float32), -floatmax(Float32), 3, 0.25]
            z = (big(x) - d.μ) / d.σ
            @test logdensityof(asmeasure(d), x) ≈ Float32(-log1p(z^2) - log(big(π) * d.σ)) rtol = 4 * eps(Float32)
        end
        @test logdensityof(asmeasure(Cauchy(0f0, 1f0)), 1f20) ≈ logpdf(Cauchy(0.0, 1.0), 1e20)
        for T in (Float32, Float64)
            s = floatmax(T)
            for (d, x, expected) in (
                (Cauchy(zero(T), s), zero(T), -log(big(π) * s)),
                (Laplace(zero(T), s), zero(T), -log(2big(s))),
                (Weibull(s, inv(s)), inv(s), log(big(s) / inv(s)) - 1),
            )
                @test logdensityof(asmeasure(d), x) ≈ T(expected)
                @test logdensities(asmeasure(d), [x, x]) ≈ fill(T(expected), 2)
            end
        end

        # Quantiles of the other family kernels (Distributions' Float64
        # quantiles serve as references, but not for Cauchy):
        ps = Float32[1f-37, 1f-20, 1f-9, 1f-3, 0.3, 0.5, 0.7, 1 - 1f-3, 1 - 6f-8]
        for (D, θ) in [(Normal, (0.3, 1.7)), (Exponential, (0.7,)), (Logistic, (0.2, 1.3)), (Laplace, (-0.4, 1.1)),
                       (LogNormal, (0.2, 0.6)), (Weibull, (1.4, 0.9)), (Gamma, (2.3, 1.2)), (Beta, (0.4, 0.6))]
            xs = transport_to(asmeasure(D(Float32.(θ)...)), StdUniform()).(ps)
            @test xs isa Vector{Float32} && issorted(xs)
            @test all(isapprox.(xs, Float32.(quantile.(D(θ...), Float64.(ps))), rtol = 16 * eps(Float32)))
        end

        # Logistic densities in both tails:
        d = Logistic(0.5f0, 2f0)
        for x in Float32[-floatmax(Float32), -1f30, -80, 0.25, 80, 1f30, floatmax(Float32)]
            z = abs(big(x) - d.μ) / d.θ
            @test logdensityof(asmeasure(d), x) ≈ Float32(-z - 2 * log1p(exp(-z)) - log(big(d.θ))) rtol = 4 * eps(Float32)
        end
    end
end
