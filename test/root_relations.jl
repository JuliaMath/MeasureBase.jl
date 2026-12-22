using Test

using MeasureBase
using MeasureBase: StdNormal, Half, logdensities
using MeasureBase: pushfwd, superpose, productmeasure, PushfwdRootMeasure
import MeasureBase
using Distributions: Normal, Poisson, Binomial, Beta, Dirichlet, MvNormal, Multinomial
using Distributions: DiscreteNonParametric, logpdf, pdf
using AffineMaps: Mul, Add
import ForwardDiff
using Random: Xoshiro
using InverseFunctions: InverseFunctions, setinverse
using IntervalSets
using LinearAlgebra: I
using StaticArrays: SVector
using Static: static
using SpecialFunctions: besseli, besselix

struct _SimplexWarp{T}
    r::T
end
(f::_SimplexWarp)(x) = [x[1]^f.r, 1 - x[1]^f.r]
InverseFunctions.inverse(f::_SimplexWarp) = _SimplexWarp(inv(f.r))

# The von Mises distribution on the unit circle in the plane, with a
# density relative to arc length, a reference measure without a chart:
struct _VonMisesCircle <: MeasureBase.AbstractMeasure
    κ::Float64
end
MeasureBase.basemeasure(::_VonMisesCircle) = MeasureBase.OpaqueRoot(:unit_circle, (2,), static(1))
MeasureBase.logdensity_def(m::_VonMisesCircle, x) = m.κ * (x[1] - 1) - log(2π * besselix(0, m.κ))
MeasureBase.insupportof(::_VonMisesCircle, x) = x[1]^2 + x[2]^2 ≈ 1
MeasureBase.mspace_ndims(::Type{<:_VonMisesCircle}) = 1

struct _OnSphere <: MeasureBase.AbstractMeasure end
MeasureBase.basemeasure(::_OnSphere) = MeasureBase.OpaqueRoot(:unit_sphere, (3,), static(2))
MeasureBase.logdensity_def(::_OnSphere, x) = -log(4π)
MeasureBase.insupportof(::_OnSphere, x) = sum(abs2, x) ≈ 1

# Reference measures exp(slope * x) dx and exp(x²) times such a reference.
struct _TiltedReference{N} <: MeasureBase.AbstractMeasure
    slope::Float64
end
MeasureBase.basemeasure(m::_TiltedReference) = m
MeasureBase.mspace_flatsize(::Type{_TiltedReference{0}}) = ()
MeasureBase.mspace_flatsize(::Type{_TiltedReference{1}}) = (static(2),)
MeasureBase.insupportof(::_TiltedReference, x) = true
MeasureBase.logdensity_def(::_TiltedReference, x) = zero(eltype(x))
MeasureBase.logdensity_rel_def(m::_TiltedReference{0}, ::MeasureBase.LebesgueBase, x) =
    m.slope * x
MeasureBase.logdensity_rel_def(::MeasureBase.LebesgueBase, m::_TiltedReference{0}, x) =
    -m.slope * x
MeasureBase.logdensity_rel_def(m::_TiltedReference{:public}, ::typeof(Lebesgue()), x) = m.slope * x
MeasureBase.logdensity_rel_def(::typeof(Lebesgue()), m::_TiltedReference{:public}, x) = -m.slope * x
MeasureBase.logdensity_rel_def(m::_TiltedReference{1}, ::PowerMeasure{MeasureBase.LebesgueBase}, x) =
    m.slope * sum(x)
MeasureBase.logdensity_rel_def(::PowerMeasure{MeasureBase.LebesgueBase}, m::_TiltedReference{1}, x) =
    -m.slope * sum(x)

struct _QuadraticTilt <: MeasureBase.AbstractMeasure
    base::_TiltedReference{0}
end
MeasureBase.basemeasure(m::_QuadraticTilt) = m.base
MeasureBase.insupportof(::_QuadraticTilt, x) = true
MeasureBase.logdensity_def(::_QuadraticTilt, x) = x^2
MeasureBase.logdensity_rel_def(m::_QuadraticTilt, r::_TiltedReference{0}, x) =
    (m.base.slope - r.slope) * x + x^2
MeasureBase.logdensity_rel_def(r::_TiltedReference{0}, m::_QuadraticTilt, x) =
    -unsafe_logdensity_rel(m, r, x)

@testset "root_relations.jl" begin
    P = asmeasure(Poisson(2.0))

    @testset "pushed-forward Lebesgue roots" begin
        p2 = pushfwd(Mul(2.0), StdNormal(), PushfwdRootMeasure())
        p3 = pushfwd(Mul(3.0), StdNormal(), PushfwdRootMeasure())
        for y in (-1.5, 0.3, 1.0)
            @test logdensity_rel(p2, p3, y) ≈ logpdf(Normal(0, 2), y) - logpdf(Normal(0, 3), y)
            @test logdensity_rel(p2, StdNormal(), y) ≈ logpdf(Normal(0, 2), y) - logpdf(Normal(), y)
        end
        u = pushfwd(Mul(2.0), StdUniform(), PushfwdRootMeasure())
        @test logdensity_rel(u, Lebesgue(), 0.5) ≈ -log(2)
        @test logdensity_rel(u, Lebesgue(), 3.0) == -Inf
        @test logdensity_rel(p2, u, 3.0) == Inf
        @test isnan(logdensity_rel(u, u, 3.0))
        adapted = pushfwd(Mul(2.0), StdUniform())
        @test isnan(logdensity_rel(adapted, u, 3.0))
        @test isnan(logdensity_rel(u^2, adapted^2, [1.0, 3.0]))
        @test logdensity_rel(2 * mintegrate_exp(abs2, u), p2, 3.0) == -Inf
        mixed = productmeasure([u, p2])
        @test logdensity_rel(mixed, p2^2, [3.0, 0.5]) == -Inf
        @test logdensity_rel(mixed, p2^2, [0.5, 3.0]) ≈ -logpdf(Normal(), 0.25)
    end

    @testset "pushed custom references relative to Lebesgue" begin
        p = pushfwd(Mul(2.0), _TiltedReference{0}(1.0))
        @test logdensity_rel(p, Lebesgue(), 2.0) ≈ 1 - log(2)
        @test logdensity_rel(Lebesgue(), p, 2.0) ≈ log(2) - 1
        xs = [0.6, 1.3]
        expected = sum(xs) / 2 - 2log(2)
        @test logdensity_rel(p^2, Lebesgue()^2, xs) ≈ expected
        @test logdensity_rel(Lebesgue()^2, p^2, xs) ≈ -expected
        r = _TiltedReference{:public}(1.0)
        @test logdensity_rel(r, Lebesgue(), 1.0) == 1
        @test logdensity_rel(Lebesgue(), r, 1.0) == -1
        @test @inferred(logdensity_rel(2 * r, Lebesgue(), 0.6)) ≈ log(2) + 0.6
        @test logdensity_rel(2 * Lebesgue(), r, 0.6) ≈ log(2) - 0.6
        @test logdensity_rel(mintegrate_exp(abs2, r), Lebesgue(), 0.6) ≈ 0.6^2 + 0.6
        public_ref = pushfwd(Mul(2.0), r)
        @test logdensity_rel(public_ref, Lebesgue(), 2.0) ≈ 1 - log(2)
        @test logdensity_rel(Lebesgue(), public_ref, 2.0) ≈ log(2) - 1
        edge = pushfwd(exp, _TiltedReference{0}(1.0))
        @test logdensity_rel(edge, Lebesgue(), 0.0) == -Inf
        @test logdensity_rel(Lebesgue(), edge, 0.0) == Inf
        q = pushfwd(Mul(3.0), Lebesgue(), PushfwdRootMeasure())
        @test logdensity_rel(p, q, 2.0) ≈ 1 - log(2) + log(3)
        @test logdensity_rel(q, p, 2.0) ≈ log(2) - 1 - log(3)

        A = [2.0 1.0; 0.0 -3.0]
        p2 = pushfwd(Mul(A), _TiltedReference{1}(0.7))
        λ2 = MeasureBase.LebesgueBase()^2
        x = [0.25, 1.5]
        @test logdensity_rel(p2, λ2, A * x) ≈ 0.7 * sum(x) - log(6)
        @test logdensity_rel(λ2, p2, A * x) ≈ log(6) - 0.7 * sum(x)
        embed = setinverse(x -> [x, zero(x)], first)
        @test_throws ArgumentError logdensity_rel(pushfwd(embed, _TiltedReference{0}(1.0)), λ2, [1.0, 0.0])
        simplex_map = transport_to(asmeasure(Dirichlet([1.0, 2.0])), asmeasure(Dirichlet([2.0, 1.0])))
        @test_throws ArgumentError logdensity_rel(pushfwd(simplex_map, _TiltedReference{1}(0.7)), λ2, [0.25, 0.75])
    end

    @testset "powers of primitive roots" begin
        empty = Float64[]
        @test densityof(StdUniform()^0 + Dirac(empty), empty) ≈ 2
        @test densityof(StdNormal()^0 + Dirac(empty), empty) ≈ 2
        @test logdensity_rel(StdNormal()^0, StdNormal()^0, empty) == 0
        @test massof(restrict(>(0), StdNormal())^0) == 1
        zero_power = (0.0 * StdNormal())^(2, 0)
        @test massof(zero_power) == 1
        @test densityof(zero_power, zeros(2, 0)) == 1
        @test MeasureBase.mspace_flatsize(zero_power) == (2, 0)
        x = [0.1, -0.2, 0.3]
        @test logdensity_rel(StdNormal()^static(3), StdNormal()^3, x) == 0
        @test logdensity_rel(StdNormal()^3, StdNormal()^static(3), SVector(x...)) == 0
        @test logdensity_rel(asmeasure(MvNormal(zeros(3), I(3))), StdNormal()^static(3), SVector(x...)) ≈ 0 atol = 1e-14
        @test logdensity_rel(P^2, StdNormal()^2, [1.0, 2.0]) == Inf
        @test logdensity_rel(StdNormal()^2, P^2, [1.0, 2.0]) == -Inf
        @test logdensity_rel(StdNormal()^2, P^2, [1.5, 2.0]) == Inf
        p2 = pushfwd(Mul(2.0), StdNormal(), PushfwdRootMeasure())
        @test logdensity_rel(p2^3, StdNormal()^3, x) ≈ sum(logpdf.(Normal(0, 2), x) .- logpdf.(Normal(), x))
    end

    @testset "support of flat powers of tuple products" begin
        p = productmeasure((Dirac(1.0), StdNormal()))^2
        q = productmeasure((Dirac(2.0), StdNormal()))^2
        for (a, b, ratio) in ((1.0, 1.0, Inf), (2.0, 2.0, -Inf), (1.0, 2.0, NaN))
            @test isequal(logdensity_rel(p, q, [a, 0.1, b, 0.2]), ratio)
            @test isequal(logdensity_rel(p, q, [(a, 0.1), (b, 0.2)]), ratio)
        end
        u = productmeasure((StdUniform(), StdNormal()))^2
        n = productmeasure((StdNormal(), StdNormal()))^2
        @test logdensity_rel(u, n, [0.5, 0.1, 2.0, 0.2]) == -Inf
        carried = pushfwd(Mul(2.0), StdUniform(), PushfwdRootMeasure())
        p = productmeasure((site = carried, z = StdNormal()^2))^2
        q = productmeasure((site = StdNormal(), z = StdNormal()^2))^2
        @test logdensity_rel(p, q, [1.0, 0.1, 0.2, 3.0, 0.3, 0.4]) == -Inf
    end

    @testset "custom relative densities" begin
        r, s = _TiltedReference{0}(0.7), _TiltedReference{0}(-0.2)
        xs = [0.6, 1.3, -0.4]
        @test @inferred(logdensity_rel(r^3, Lebesgue()^3, xs)) ≈ r.slope * sum(xs)
        p, q = productmeasure((r, r)), productmeasure((Lebesgue(), Lebesgue()))
        @test logdensity_rel(p, q, (xs[1], xs[2])) ≈ r.slope * (xs[1] + xs[2])
        @test logdensity_rel(r + Lebesgue(), Lebesgue(), xs[1]) ≈ log1p(exp(r.slope * xs[1]))
        @test logdensity_rel(r^3, r^3, xs) == 0
        @test_throws ArgumentError logdensity_rel(r^3, s^3, xs)
        @test logdensity_rel(r^0, Lebesgue()^0, Float64[]) == 0

        m, n = _QuadraticTilt(r), 3 * s
        expected = (r.slope - s.slope) * xs[1] + xs[1]^2 - log(3)
        @test @inferred(logdensity_rel(m, n, xs[1])) ≈ expected
        @test @inferred(logdensity_rel(n, m, xs[1])) ≈ -expected

        plane, λ = _TiltedReference{1}(0.7), MeasureBase.LebesgueBase()^static(2)
        X = [0.6 1.1; -0.5 0.1]
        @test @inferred(logdensity_rel(weightedmeasure(0.5, plane), plane, X[:, 1])) == 0.5
        for points in (X, collect.(eachcol(X)))
            @test logdensity_rel(plane^2, λ^2, points) ≈ plane.slope * sum(X)
            @test logdensity_rel(λ^2, plane^2, points) ≈ -plane.slope * sum(X)
        end
    end

    @testset "products of primitive roots" begin
        s = superpose(productmeasure((StdNormal(), StdNormal())), Dirac((0.0, 1.0)))
        @test logdensityof(s, (0.0, 1.0)) == 0
        @test logdensityof(s, (0.5, 1.0)) ≈ logpdf(Normal(), 0.5) + logpdf(Normal(), 1.0)
        c = productmeasure([Counting(1:3), Counting(0:4)])
        @test logdensity_rel(c, StdNormal()^2, [1.0, 2.0]) == Inf
        @test logdensity_rel(c, P^2, [1.0, 2.0]) ≈ -(logpdf(Poisson(2.0), 1) + logpdf(Poisson(2.0), 2))
    end

    @testset "superpositions of continuous and atomic measures" begin
        s = superpose(P^2, StdNormal()^2)
        @test logdensityof(s, [1.0, 2.0]) ≈ logpdf(Poisson(2.0), 1) + logpdf(Poisson(2.0), 2)
        @test logdensityof(s, [1.5, 2.0]) ≈ logpdf(Normal(), 1.5) + logpdf(Normal(), 2.0)

        v = superpose(StdNormal()^2, Dirac([0.0, 0.0]))
        ℓ_cont = logpdf(Normal(), 0.5) + logpdf(Normal(), 0.0)
        @test logdensityof(v, [0.0, 0.0]) == 0
        @test logdensityof(v, [0.5, 0.0]) ≈ ℓ_cont
        @test logdensities(v, [0.0 0.5; 0.0 0.0]) ≈ [0, ℓ_cont]
        @test logdensityof(superpose(StdNormal(), Dirac(0.0)), 0.0) == 0

        spike = 2 * Dirac(0.0)
        slab = asmeasure(Beta(0.5, 1))
        mixture = spike + slab
        @test densityof(mixture, 0.0) ≈ 2
        @test density_rel(mixture, spike, 0.0) ≈ 1
        @test logdensities(mixture, [0.0, 0.25]) ≈ [log(2), 0]

        d3 = superpose(StdNormal()^3, Dirac(0.5)^3)
        @test logdensityof(d3, fill(0.5, 3)) == 0
        @test logdensityof(d3, [0.5, 0.5, 0.4]) ≈ sum(logpdf.(Normal(), [0.5, 0.5, 0.4]))

        # Both components have the same density:
        sv = superpose(StdNormal()^static(2), asmeasure(MvNormal(zeros(2), I(2))))
        @test logdensity_rel(sv, StdNormal()^static(2), SVector(0.1, 0.2)) ≈ log(2)
    end

    @testset "pushed-forward counting roots" begin
        P3 = asmeasure(Poisson(3.0))
        f = Mul(0.1)
        y = f(3)
        for g in (f, Base.BroadcastFunction(f))
            p = pushfwd(g, P3)
            @test insupportof(p, y)
            @test densityof(p, y) ≈ pdf(Poisson(3.0), 3)
            @test !insupportof(p, nextfloat(y))
            @test logdensities(p, [prevfloat(y), y, nextfloat(y)]) ≈ [-Inf, logpdf(Poisson(3.0), 3), -Inf]
        end
        # The inverse of 0.9 rounds to exactly 3, but its forward image is
        # the previous float.
        p = pushfwd(Mul(0.3), P3)
        @test !insupportof(p, 0.9)
        @test densityof(p, 0.9) == 0

        F = Base.BroadcastFunction(f)
        pair = pushfwd(F, P^2)
        v = F([3, 4])
        w = [nextfloat(v[1]), v[2]]
        ℓ = logpdf(Poisson(2.0), 3) + logpdf(Poisson(2.0), 4)
        @test (@inferred logdensityof(pair, v)) ≈ ℓ
        @test logdensities(pair, hcat(v, w)) ≈ [ℓ, -Inf]
        @test logdensities(pair + StdNormal()^2, hcat(v, w)) ≈ [ℓ, sum(logpdf.(Normal(), w))]
        for q in (pushfwd(F, mcombine(vcat, P, P)), pushfwd(f, P^2),
                  pushfwd(Mul([0.1 0.0; 0.0 0.1]), P^2))
            @test logdensityof(q, v) ≈ ℓ
            @test logdensities(q, hcat(v, w)) ≈ [ℓ, -Inf]
        end
        joint = pushfwd(F, asmeasure(Multinomial(7, [0.5, 0.5])))
        @test logdensities(joint, hcat(v, w, F([3, 3]))) ≈ [log(35 / 128), -Inf, -Inf]
        @test logdensityof(pushfwd(Base.BroadcastFunction(exp), pair), exp.(v)) ≈ ℓ
        scale = Mul(0.1f0)
        wide = Float64(scale(3))
        @test logdensities(pushfwd(scale, P), [wide, nextfloat(wide), scale(3.0)]) ≈
            [logpdf(Poisson(2.0), 3), -Inf, -Inf]
        shift = Add(Float32[0.1, 0.2])
        images = hcat(Float64.(shift([3, 4])), shift([3.0, 4.0]))
        @test logdensities(pushfwd(shift, P^2), images) ≈ [ℓ, -Inf]
        mixed = mcombine(vcat, P, StdNormal())
        z = [3.0, 0.25]
        q = pushfwd(F, mixed)
        @test ForwardDiff.derivative(t -> logdensityof(q, [f(3), t]), 0.05) ≈ -5
        # A fixed atom determines the precision of the whole input vector.
        g = Base.BroadcastFunction(scale)
        singleton = pushfwd(g, mcombine(vcat, Counting(3:3), Dirac(1.0)))
        exact = g([3.0, 1.0])
        other = [wide, exact[2]]
        @test logdensities(singleton, hcat(exact, other)) == [0, -Inf]
        @test logdensity_rel(singleton, Dirac(exact), exact) == 0
        @test logdensityof(singleton + Dirac(other), other) == 0
        @test isnan(logdensity_rel(singleton, singleton, other))
        for sibling in (pushfwd(Mul(1.0), Counting(1:1)), Dirac(1.0) + Dirac(2.0))
            atoms = pushfwd(g, mcombine(vcat, Counting(3:3), sibling))
            @test logdensities(atoms, hcat(exact, other)) == [0, -Inf]
        end
        combined = mcombine(vcat, Counting(3:3), Dirac(1.0))
        structured = pushfwd(g, productmeasure((combined, StdNormal())))
        @test logdensities(structured, (hcat(exact, other), zeros(2))) ≈ [logpdf(Normal(), 0.0), -Inf]
        n = Int(maxintfloat(Float32)) + 1
        widecount = pushfwd(g, mcombine(vcat, Counting(n:n), Dirac(1f0)))
        @test logdensityof(widecount, g([Float64(n), 1.0])) == 0
        small = pushfwd(g, mcombine(vcat, Counting(3:3), Dirac(1f0)))
        narrow = Float64.(g(Float32[3, 1]))
        @test logdensities(small, hcat(narrow, nextfloat.(narrow))) == [0, -Inf]
        finite = mcombine(vcat, Counting([0.1]), StdNormal())
        @test logdensityof(pushfwd(Add([0.2, 0.5]), finite), [0.1 + 0.2, 0.5]) ≈ logpdf(Normal(), 0.0)
        point = mcombine(vcat, Dirac([0.1, 0.2]), StdNormal())
        @test logdensityof(pushfwd(F, point), F([0.1, 0.2, 0.0])) ≈ logpdf(Normal(), 0.0)
        shifted = pushfwd(Add([0.4, 0.0]), mcombine(vcat, Counting(1:1), StdNormal()))
        @test ForwardDiff.derivative(t -> logdensityof(shifted, [1.4, t]), 0.25) ≈ -0.25
        # The two count images must come from the same input precision.
        line = pushfwd(g, mcombine(vcat, P^2, StdNormal()))
        @test logdensityof(line, [wide, scale(3.0), 0.0]) == -Inf
        for g in (Base.BroadcastFunction(scale), Mul([0.1 0.0; 0.0 0.2]))
            @test logdensityof(pushfwd(g, mixed), g(z)) ≈ logdensityof(mixed, z)
        end
        for g in (Base.BroadcastFunction(scale), Base.BroadcastFunction(exp))
            widened = Float64.(g(Float32.(z)))
            scores = logdensities(pushfwd(g, mixed), hcat(widened, nextfloat.(widened)))
            @test first(scores) ≈ logdensityof(mixed, z) rtol = eps(Float32)
            @test last(scores) == -Inf
        end
        block = productmeasure(asmeasure.(Poisson.([1.0 2.0; 3.0 4.0])))
        line = mcombine(vcat, block, StdNormal())
        x = [1.0, 3.0, 2.0, 4.0, 0.5]
        @test logdensities(pushfwd(F, line), F(hcat(x, x))) ≈ fill(logdensityof(line, x), 2)
        counts = productmeasure(asmeasure.(Poisson.([2.0, 3.0])))
        @test logdensities(pushfwd(F, counts), hcat(v, w)) ≈ [logdensityof(counts, [3, 4]), -Inf]
        nested = pushfwd(F, (P^2)^2)
        @test insupportof(nested, [v, v])
        @test logdensity_rel(nested, nested, [v, v]) == 0
        @test logdensityof(pushfwd(F, productmeasure((P, P))), Tuple(v)) ≈ ℓ
        @test rand(Xoshiro(42), Float32, pushfwd(f, Counting(3:3))) == f(3)
        @test rand(Xoshiro(42), Float32, pushfwd(F, Counting(3:3)^2)) == F([3, 3])
        for origin in (counts, productmeasure((P, P)))
            q = pushfwd(F, origin)
            @test isfinite(logdensityof(q, rand(Xoshiro(42), Float32, q)))
        end

        atoms = asmeasure(DiscreteNonParametric([0.1, 0.2], [0.2, 0.8]))
        a = exp(0.1)
        image = pushfwd(exp, atoms)
        @test logdensityof(image, a) ≈ log(0.2)
        @test logdensities(image + StdNormal(), [a, nextfloat(a)]) ≈ [log(0.2), logpdf(Normal(), nextfloat(a))]
        @test logdensities(pushfwd(exp, Counting(0.2:-0.1:0.1)), [a, nextfloat(a)]) == [0, -Inf]
        for support in ([0.2, 0.1], Set([0.2, 0.1]))
            @test logdensities(pushfwd(exp, Counting(support)), [a, nextfloat(a)]) == [0, -Inf]
        end

        pp = pushfwd(Mul(2.0), P)
        @test logdensityof(pp, 2.0) ≈ logpdf(Poisson(2.0), 1)
        @test logdensityof(pp, 3.0) == -Inf
        @test insupportof(pp, 2.0) && !insupportof(pp, 3.0)
        @test logdensityof(superpose(pp, StdNormal()), 2.5) ≈ logpdf(Normal(), 2.5)
        @test logdensityof(superpose(pp, StdNormal()), 2.0) ≈ logpdf(Poisson(2.0), 1)
        @test logdensity_rel(pp, Dirac(2.0), 2.0) ≈ logpdf(Poisson(2.0), 1)
        @test logdensity_rel(pp, StdNormal(), 2.0) == Inf
        @test logdensity_rel(StdNormal(), pp, 2.0) == -Inf
        @test logdensity_rel(pp^3, StdNormal()^3, [2.0, 4.0, 6.0]) == Inf
        @test logdensity_rel(pushfwd(Mul(2.0), Dirac(0.0) + Dirac(1.0)), Dirac(0.0) + Dirac(2.0), 2.0) == 0

        P3 = asmeasure(Poisson(3.0))
        q2, q3 = pushfwd(Mul(2.0), P), pushfwd(Mul(3.0), P3)
        @test logdensity_rel(q2, q3, 3.0) == -Inf
        @test logdensity_rel(q2, q3, 6.0) ≈ logpdf(Poisson(2.0), 3) - logpdf(Poisson(3.0), 2)
        s = superpose(q2, q3)
        @test logdensityof(s, 3.0) ≈ logpdf(Poisson(3.0), 1)
        @test logdensity_rel(s, CountingBase(), 6.0) ≈ log(pdf(Poisson(2.0), 3) + pdf(Poisson(3.0), 2))
    end

    @testset "distinct pushed-forward references don't cancel" begin
        d = asmeasure(Dirichlet([1.0, 1.0]))
        m, n = pushfwd(_SimplexWarp(2.0), d), pushfwd(_SimplexWarp(3.0), d)
        y = [0.25, 0.75]
        @test_throws ArgumentError logdensity_rel(m, n, y)
        @test logdensity_rel(m, pushfwd(_SimplexWarp(2.0), d), y) == 0
    end

    @testset "pushed-forward atoms" begin
        b = pushfwd(Add(-1.0), asmeasure(Binomial(2, 0.5)))
        @test_throws ArgumentError Half(b)
        @test_throws ArgumentError truncate(b, 0.0 .. 1.0)
    end

    @testset "opaque roots" begin
        m1, m2 = _VonMisesCircle(1.0), _VonMisesCircle(2.5)
        x = [cos(0.3), sin(0.3)]
        vm(κ, θ) = exp(κ * cos(θ)) / (2π * besseli(0, κ))
        @test logdensityof(m1, x) ≈ log(vm(1.0, 0.3))
        @test logdensity_rel(m1, m2, x) ≈ log(vm(1.0, 0.3) / vm(2.5, 0.3))
        @test logdensity_rel(m1^2, m2^2, [x x]) ≈ 2 * log(vm(1.0, 0.3) / vm(2.5, 0.3))
        @test logdensityof(m1 + m2, x) ≈ log(vm(1.0, 0.3) + vm(2.5, 0.3))
        @test getdof(m1) == 1 && MeasureBase.fast_dof(m1) == 1 && getdof(m1^3) == 3
        @test getdof(_OnSphere()) == 2
        @test getdof(MeasureBase.OpaqueRoot(:unknown, (3, 3))) isa MeasureBase.NoDOF

        # Other roots don't relate:
        @test_throws ArgumentError logdensity_rel(m1, StdNormal()^2, x)
        @test_throws ArgumentError logdensity_rel(StdNormal()^2, m1, x)
        @test_throws ArgumentError logdensity_rel(m1, MeasureBase.Lebesgue()^2, x)
        @test_throws ArgumentError logdensity_rel(m1, MeasureBase.OpaqueRoot(:ellipse, (2,), static(1)), x)
        @test_throws ArgumentError logdensityof(m1 + StdNormal()^2, x)

        # Maps of the ambient space have no volume element for opaque roots,
        # the root can only be pushed forward:
        f = setinverse(x -> 2x, y -> y / 2)
        @test_throws ArgumentError pushfwd(f, m1)
        @test_throws ArgumentError pushfwd(f, m1^3)
        @test_throws ArgumentError pushfwd(f, productmeasure((m1, StdNormal())))
        p = pushfwd(f, m1, PushfwdRootMeasure())
        @test logdensityof(p, 2x) ≈ logdensityof(m1, x)
        @test_throws ArgumentError logdensity_rel(p, m1, x)
        @test_throws ArgumentError logdensity_rel(p, MeasureBase.LebesgueBase()^2, 2x)
    end

    @testset "pushforwards of mixed measures" begin
        to_uniform = transport_to(StdUniform(), StdNormal())
        mixed = StdNormal() + 2 * Dirac(0.0)
        uniform_spike = pushfwd(to_uniform, mixed)
        @test density_rel(uniform_spike, Dirac(0.5), 0.5) ≈ 2
        @test densityof(uniform_spike, 0.75) ≈ 1
        @test density_rel(pushfwd(to_uniform, MeasureBase.normalize(mixed)), Dirac(0.5), 0.5) ≈ 2 / 3
        @test density_rel(pushfwd(to_uniform, P), Dirac(0.5), 0.5) ≈ pdf(Poisson(2.0), 0)

        ps = pushfwd(Mul(2.0), StdNormal() + Dirac(0.5))
        @test rootmeasure(ps) == MeasureBase.MeasureJoin((MeasureBase.LebesgueBase(), Dirac(1.0)))
        @test logdensityof(ps, 1.0) == 0
        @test logdensityof(ps, 0.5) ≈ logpdf(Normal(0, 2), 0.5)
        @test logdensity_rel(ps, pushfwd(Mul(2.0), StdNormal()) + Dirac(1.0), 1.0) == 0
        @test logdensity_rel(ps, pushfwd(Mul(2.0), StdNormal()) + Dirac(1.0), 0.3) ≈ 0 atol = 1e-14

        n = MeasureBase.normalize(0.25 * StdNormal() + 0.75 * Dirac(0.5))
        @test logdensityof(pushfwd(Add(1.0), n), 1.5) ≈ log(0.75)
        @test logdensityof(pushfwd(Add(1.0), n), 1.0) ≈ log(0.25) + logpdf(Normal(), 0.0)

        sm = 0.7 * StdNormal() + 0.3 * Dirac(0.0)
        @test logdensityof(pushfwd(Mul(2.0), sm), 0.0) ≈ log(0.3)
        @test logdensityof(pushfwd(Add(1.0), sm), 1.0) ≈ log(0.3)
        @test logdensityof(pushfwd(Add(1.0), sm), 0.0) ≈ log(0.7) + logpdf(Normal(), -1.0)
        f = setinverse(x -> (2 * x[1], x[2] + 1), y -> (y[1] / 2, y[2] - 1))
        mp = pushfwd(f, productmeasure((StdNormal(), P)))
        @test logdensityof(mp, (1.0, 3.0)) ≈ logpdf(Normal(), 0.5) + logpdf(Poisson(2.0), 2)

        line = mcombine(vcat, Dirac(1.0), StdNormal())
        for scale in ([2.0 0.0; 0.0 1.0], [1.0 0.0; 0.0 2.0])
            image = pushfwd(Mul(scale), line)
            y = scale * [1.0, 0.5]
            @test logdensityof(rootmeasure(image), y) == 0
            @test logdensityof(image, y) ≈ logpdf(Normal(), 0.5)
        end
    end
end

@testset "affine images of mixed streams" begin
    atoms = asmeasure(DiscreteNonParametric([0.1, 0.2], [0.2, 0.8]))
    for (a, x, f, ℓ) in (
        (Counting(1:1), 1.0, Add([0.4, 0.0]), 0.0),
        (Dirac(0.1), 0.1, Mul([0.1 0.0; 0.0 0.2]), 0.0),
        (atoms, 0.1, Mul([0.1 0.05; 0.0 0.2]), log(0.2)),
        (Dirac(0.1), 0.1, Mul([0.1 0.05; 0.2 0.3]), 0.0),
    )
        q = pushfwd(f, mcombine(vcat, a, StdNormal()))
        y = f([x, 0.25])
        w = [nextfloat(y[1]), y[2]]
        expected = ℓ + logpdf(Normal(), 0.25)
        @test logdensityof(q, y) ≈ expected
        @test logdensityof(q, w) == -Inf
        @test logdensities(q, hcat(y, w)) ≈ [expected, -Inf]
    end

    A = [0.1 0.05; 0.2 0.3]
    q = pushfwd(Mul(A), mcombine(vcat, Dirac(0.1), StdUniform()))
    y = A * [0.1, 1.0]
    @test logdensityof(q, y) == 0
    @test logdensities(q, hcat(y, y)) == [0, 0]

    A = [1.0 0.3 0.1; 0 0.1 0; 0 0 1]
    q = pushfwd(Mul(A), mcombine(vcat, Dirac(1.0), StdNormal()^2))
    y = A * [1.0, -3.0, 0.0]
    @test logdensityof(q, y) ≈ logpdf(Normal(), -3.0) + logpdf(Normal(), 0.0)

    a = mcombine(vcat, Counting(0:0), StdNormal())
    A = [1.0 1 0 0; 0 0.1 0 0; 0 0 1 1; 0 0 0 0.1]
    q = pushfwd(Mul(A), mcombine(vcat, a, a))
    @test logdensityof(q, A * [0.0, 0.1, 0.0, 0.1]) ≈ 2logpdf(Normal(), 0.1)

    q = pushfwd(Mul(Float32[0.1 0; 0 1]), mcombine(vcat, Counting(3:3), Dirac(1.0)))
    @test logdensities(q, [0.1f0 * 3.0 Float64(0.1f0 * 3); 1.0 1.0]) == [0, -Inf]
end
