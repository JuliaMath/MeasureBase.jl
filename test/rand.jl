# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test

using Random, Statistics
using LinearAlgebra: normalize
using StableRNGs: StableRNG
using Static: static
using ArraysOfArrays: flatview
using AffineMaps: Add, Mul
using StaticArrays: SVector
import ForwardDiff

using MeasureBase
using MeasureBase: GenContext
using HeterogeneousComputing: CPUnit, get_rng, rootrng, subrng
using MeasureBase: StdUniform, StdExponential, StdLogistic, StdNormal, Dirac, Lebesgue
using MeasureBase: weightedmeasure, superpose, mcombine, mbind, productmeasure, pushfwd, testvalue
using MeasureBase: rand_impl, batched_rand_impl, massof, isnormalized

# An RNG whose uniform draws are all exactly zero:
struct ZeroRNG <: AbstractRNG end
Random.rand(::ZeroRNG, ::Random.SamplerTrivial{Random.CloseOpen01{Float64}}) = 0.0
Random.rand(::ZeroRNG, ::Random.SamplerTrivial{Random.CloseOpen01{Float32}}) = 0.0f0

# External measures implementing only the batched or only the single
# variate sampling hook, uniform on `[0, 2]`, and one implementing neither:
struct _BatchedRandOnly <: AbstractMeasure end
MeasureBase.batched_rand_impl(ctx::GenContext, ::_BatchedRandOnly, sz::MeasureBase.SizeLike) =
    isempty(sz) ? 2 * rand(ctx) : 2 .* rand(ctx, sz)
struct _RandImplOnly <: AbstractMeasure end
MeasureBase.rand_impl(ctx::GenContext, ::_RandImplOnly) = 2 * rand(ctx)
struct _NoSampler <: AbstractMeasure end

# A tree law with an alternative symbolic representation of its two outcomes.
struct _TreeDraw <: AbstractMeasure end
MeasureBase.rand_impl(ctx::GenContext, ::_TreeDraw) = rand(get_rng(ctx), Bool) ? :(leaf()) : :(branch(leaf()))
Base.rand(rng::AbstractRNG, ::Type{Symbol}, ::_TreeDraw) = rand(rng, Bool) ? :leaf : :branch
function MeasureBase.logdensityof_with_rest(::_TreeDraw, x::Expr)
    return x in (:(leaf()), :(branch(leaf()))) ? -log(2) : -Inf, x, ()
end
MeasureBase.transport_def(::Counting{Set{Symbol}}, ::_TreeDraw, x::Expr) = first(x.args)

_positive_named_logdensity(x) = ifelse(first(x.b) > 0, log(2.0), -Inf)
function MeasureBase.rand_impl(
    ctx::GenContext,
    μ::MeasureBase.DensityMeasure{
        <:MeasureBase.LogFuncDensity{typeof(_positive_named_logdensity)},
    },
)
    x = rand(ctx, μ.base)
    b = ifelse(first(x.b) < 0, -x.b, x.b)
    (a = x.a, b = b)
end

_layout_logdensity(x) = 0.0
function MeasureBase.rand_impl(
    ctx::GenContext,
    μ::MeasureBase.DensityMeasure{<:MeasureBase.LogFuncDensity{typeof(_layout_logdensity)}},
)
    rand(ctx, μ.base)
end

@testset "rand" begin
    stblrng() = StableRNG(789990641)

    @testset "convert_realtype" begin
        # Floats convert, integers and dual numbers pass through, the
        # structure is kept:
        y = MeasureBase.convert_realtype(Float32, (a = 1.5, b = [2.5, 3.5], c = 4, d = (2, 0.5)))
        @test y isa NamedTuple{(:a, :b, :c, :d),Tuple{Float32,Vector{Float32},Int,Tuple{Int,Float32}}}
        @test y == (a = 1.5, b = [2.5, 3.5], c = 4, d = (2, 0.5))
        @test MeasureBase.convert_realtype(Float32, [1, 2]) isa Vector{Int}
        d = ForwardDiff.Dual(1.5, 1.0)
        @test MeasureBase.convert_realtype(Float32, d) === d
    end

    @testset "generative contexts" begin
        @test rand(stblrng(), StdNormal()) == rand(stblrng(), StdNormal())
        @test rand(stblrng(), StdNormal()) == rand(GenContext{Float64}(stblrng()), StdNormal())
        @test rand(stblrng(), StdNormal()^3) == rand(stblrng(), StdNormal()^3)
        @test @inferred(rand(stblrng(), Float32, StdNormal())) isa Float32
        @test @inferred(rand(Float32, StdNormal()^3)) isa Vector{Float32}
        @test @inferred(rand(GenContext{Float32}(stblrng()), StdUniform()^(2, 3))) isa Matrix{Float32}
        @test @inferred(rand(StdExponential())) isa Float64
        @test_throws ArgumentError rand(Lebesgue())
        # Batches are variates of powers, Random's batch forms point there:
        for args in ((3,), (3, 4), ((3, 4),))
            @test_throws "rand(μ^dims)" rand(StdNormal(), args...)
            @test_throws ArgumentError rand(stblrng(), StdNormal(), args...)
        end
        @test size(rand(StdNormal()^(3, 4))) == (3, 4)
        # Keyed RNGs (HeterogeneousComputing stream keys) are used as they are:
        keyed = rootrng(CPUnit(), 17)
        @test get_rng(GenContext{Float64}(keyed)) === keyed
        @test rand(copy(keyed), StdNormal()^3) == rand(copy(keyed), StdNormal()^3)
        @test rand(subrng(keyed, 1), StdNormal()^3) != rand(subrng(keyed, 2), StdNormal()^3)
    end

    @testset "minimal sampling hooks" begin
        for μ in (_BatchedRandOnly(), _RandImplOnly())
            x = rand(stblrng(), μ)
            @test x isa Float64 && 0 <= x <= 2
            @test rand(stblrng(), Float32, μ) isa Float32
            X = rand(stblrng(), μ^(10^4))
            @test X isa Vector{Float64} && length(X) == 10^4
            @test isapprox(mean(X), 1, atol = 0.05)
            @test rand(stblrng(), productmeasure((μ, StdNormal()))) isa Tuple{Float64,Float64}
            @test size(batched_rand_impl(GenContext{Float64}(stblrng()), μ, (2, 3))) == (2, 3)
        end
        @test rand(stblrng(), _BatchedRandOnly()) == batched_rand_impl(GenContext{Float64}(stblrng()), _BatchedRandOnly(), ())
        @test_throws ArgumentError rand(_NoSampler())
        @test_throws ArgumentError rand(_NoSampler()^2)
    end

    @testset "typed and structured draws" begin
        μ = _TreeDraw()
        @test rand(Symbol, μ) in (:leaf, :branch)
        p = productmeasure((labels = weightedmeasure(0.5, μ)^3, pair = mbind(a -> Dirac(a), μ, tuple)))
        rng = stblrng()
        labels = [rand(rng, Symbol, μ) for _ in 1:3]
        a = rand(rng, Symbol, μ)
        @test rand(stblrng(), Symbol, p) == (labels = labels, pair = (a, a))
        @test rand(stblrng(), Int, Dirac(:leaf)) === :leaf

        T = ForwardDiff.Dual{:draw,Float32,1}
        rng = stblrng()
        @test rand(stblrng(), T, productmeasure((StdNormal(), StdUniform(), StdExponential()))) ===
            (randn(rng, T), rand(rng, T), randexp(rng, T))
        @test_throws ArgumentError rand(stblrng(), Int, StdUniform())

        ctx() = GenContext{Float32}(stblrng())
        trees = batched_rand_impl(ctx(), μ, (2, 3))
        @test trees == rand(ctx(), μ^(2, 3))
        @test logdensities(μ, trees) == fill(-log(2), 2, 3)
        @test transports(transport_to(Counting(Set((:leaf, :branch))), μ), trees) == map(x -> first(x.args), trees)
        atom = (tree = :(branch(leaf())), count = 2)
        @test batched_rand_impl(ctx(), Dirac(atom), (2,)) == (tree = fill(atom.tree, 2), count = fill(2, 2))
    end

    @testset "precision of draws" begin
        # Floating-point draws follow the context, also through
        # transformations and structural measures:
        p = pushfwd(Mul(2.0), StdNormal())
        _numtype(x::Number) = typeof(x)
        _numtype(x::AbstractArray{<:Number}) = eltype(x)
        _numtype(x::AbstractArray) = mapreduce(_numtype, promote_type, x)
        _numtype(x::Union{Tuple,NamedTuple}) = promote_type(map(_numtype, values(x))...)
        for μ in (
            p, p^3, p^static(3), pushfwd(Mul(2.0), StdNormal()^static(3)),
            StdNormal()^3, StdNormal()^static(3), weightedmeasure(0.3, p), MeasureBase.Half(StdNormal()),
            superpose(StdNormal(), p), mcombine(vcat, StdNormal()^2, p^2),
            productmeasure((a = p, b = StdNormal())), mbind(a -> pushfwd(Mul(abs(a) + 1), StdNormal()), StdNormal(), tuple),
        ), T in (Float32, Float64)
            @test _numtype(rand(stblrng(), T, μ)) == T
            @test _numtype(rand(stblrng(), T, μ^2)) == T
        end
        @test rand(Float32, p^static(3)) isa SVector{3,Float32}

        # Point masses are exact:
        ctx32 = GenContext{Float32}(stblrng())
        @test rand(ctx32, Dirac(0.3)) === 0.3
        @test batched_rand_impl(ctx32, Dirac(0.3), (3,)) == fill(0.3, 3)
        @test eltype(batched_rand_impl(ctx32, Dirac(0.3), (3,))) == Float64
        @test eltype(batched_rand_impl(ctx32, Dirac(0.3), (static(3),))) == Float64
        @test batched_rand_impl(ctx32, Dirac([0.3, 0.4]), (2,)) == [0.3 0.3; 0.4 0.4]
        @test rand(ctx32, pushfwd(Mul(2.0), Dirac(0.3))) === 0.6
    end

    @testset "layout of power variates" begin
        x = rand(StdNormal()^(2, 3))
        @test x isa Matrix{Float64} && size(x) == (2, 3)
        xs = rand(StdNormal()^static(3))
        @test xs isa AbstractVector{Float64} && length(xs) == 3
        xn = rand((StdNormal()^2)^3)
        @test xn isa AbstractVector && length(xn) == 3 && all(x -> length(x) == 2, xn)
        @test size(flatview(xn)) == (2, 3)
        @test logdensityof((StdNormal()^2)^3, xn) ≈ logdensityof(StdNormal()^6, vec(flatview(xn)))
        @test batched_rand_impl(GenContext{Float64}(stblrng()), StdNormal()^2, (4, 5)) isa Array{Float64,3}
        @test size(batched_rand_impl(GenContext{Float64}(stblrng()), (StdNormal()^2)^3, (4,))) == (2, 3, 4)
    end

    @testset "powers of density measures with named variates" begin
        for b in (StdNormal(), StdNormal()^2)
            base = productmeasure((a = StdUniform(), b = b))
            μ = MeasureBase.normalize(mintegrate_exp(_positive_named_logdensity, base))
            rng = stblrng()
            @test rand(stblrng(), μ^(2, 3)) == [rand(rng, μ) for _ in 1:2, _ in 1:3]
        end
    end

    @testset "density powers keep the base's nested layout" begin
        nested = (StdNormal()^2)^3
        named = productmeasure((a = StdUniform(), b = StdNormal()^2))
        for base in (nested, productmeasure((a = StdUniform(), b = nested)), named^3)
            μ = normalize(mintegrate_exp(_layout_logdensity, base))
            rng = stblrng()
            @test rand(stblrng(), μ^(2, 3)) == [rand(rng, μ) for _ in 1:2, _ in 1:3]
        end
    end

    @testset "test values" begin
        @test testvalue(mcombine(vcat, StdNormal()^2, StdUniform()^3)) == [0.0, 0.0, 0.5, 0.5, 0.5]
        @test rand(MeasureBase.ConstantRNG(), Float64, StdUniform()^3) == fill(0.5, 3)
        @test rand(MeasureBase.ConstantRNG(), Float32, StdLogistic()^2) == zeros(Float32, 2)
        @test testvalue(StdNormal()) == 0
        @test testvalue(Float32, StdUniform()) === 0.5f0
        @test testvalue(StdExponential()^3) == ones(3)
        @test testvalue((StdLogistic()^2)^2) == [zeros(2), zeros(2)]
        @test testvalue(productmeasure((a = StdNormal(), b = StdUniform()^2))) == (a = 0.0, b = [0.5, 0.5])
    end

    @testset "finite draws" begin
        # Uniform draws can be exactly zero, standard draws must stay finite:
        zero_rng = ZeroRNG()
        for components in ((0 * Dirac(37), Dirac(12)), [0 * Dirac(37), Dirac(12)])
            μ = superpose(components)
            @test rand(zero_rng, μ) == 12
            @test rand(zero_rng, μ^4) == fill(12, 4)
        end
        @test rand(MeasureBase.ConstantRNG(), Dirac(1) + Dirac(2)) == 2
        @test rand(zero_rng, 0 * Dirac([37]) + Dirac([12, 13])) == [12, 13]
        @test rand(zero_rng, StdUniform()) == 0
        @test isfinite(rand(zero_rng, StdLogistic()))
        @test all(isfinite, rand(zero_rng, StdLogistic()^3))
        @test all(isfinite, rand(zero_rng, StdLogistic()^static(3)))
        @test all(isfinite, rand(GenContext{Float32}(zero_rng), StdLogistic()^(2, 2)))
    end

    @testset "distribution of variates" begin
        n = 10^5
        for (μ, m, v) in [
            (StdUniform(), 0.5, 1 / 12),
            (StdExponential(), 1.0, 1.0),
            (StdLogistic(), 0.0, π^2 / 3),
            (StdNormal(), 0.0, 1.0),
            (weightedmeasure(0.3, StdNormal()), 0.0, 1.0),
            (pushfwd(exp, StdNormal()), exp(0.5), (exp(1) - 1) * exp(1)),
            (MeasureBase.Half(StdNormal()), sqrt(2 / π), 1 - 2 / π),
            (0.25 * Dirac(1.0) + 0.75 * Dirac(0.0), 0.25, 0.25 * 0.75),
        ]
            X = rand(stblrng(), μ^n)
            @test isapprox(mean(X), m, atol = 5 * sqrt(v / n) + 1e-3)
            @test isapprox(var(X), v, rtol = 0.05)
            xs = [rand_impl(GenContext{Float64}(stblrng()), μ) for _ in 1:20]
            @test all(x -> insupportof(μ, x) != false, xs)
        end

        mix = superpose(weightedmeasure(log(0.3), Dirac(0.0)), weightedmeasure(log(0.7), Dirac(1.0)))
        @test isapprox(mean(rand(stblrng(), mix^n)), 0.7, atol = 0.01)
        @test isapprox(mean([rand(mix) for _ in 1:n]), 0.7, atol = 0.01)
        mixn = superpose(weightedmeasure(log(0.5), StdNormal()), weightedmeasure(log(0.5), pushfwd(Add(4.0), StdNormal())))
        @test isapprox(mean(rand(stblrng(), mixn^n)), 2.0, atol = 0.02)
    end

    @testset "structural measures" begin
        P = MeasureBase.ProductMeasure([weightedmeasure(log(i), StdNormal()) for i in 1:3])
        @test @inferred(rand(stblrng(), P)) isa Vector{Float64}
        XP = rand(stblrng(), P^100)
        @test size(flatview(XP)) == (3, 100)
        @test logdensities(P, XP) ≈ [logdensityof(P, x) for x in XP]

        Pt = productmeasure((StdNormal(), StdUniform()^2))
        xt = rand(stblrng(), Pt)
        @test xt isa Tuple{Float64,Vector{Float64}}
        Xt = rand(stblrng(), Pt^5)
        @test Xt isa AbstractVector && length(Xt) == 5

        mc = mcombine(vcat, StdNormal()^2, StdUniform()^3)
        xc = rand(stblrng(), mc)
        @test xc isa Vector{Float64} && length(xc) == 5 && all(0 .<= xc[3:5] .<= 1)
        Xc = rand(stblrng(), mc^50)
        @test size(flatview(Xc)) == (5, 50)
        @test logdensities(mc, Xc) ≈ [logdensityof(mc, x) for x in Xc]

        f_β(a) = StdNormal()^length(a)
        μb = mbind(f_β, StdUniform()^2, vcat)
        xb = rand(stblrng(), μb)
        @test xb isa AbstractVector && length(xb) == 4
        Xb = rand(stblrng(), μb^3)
        @test Xb isa AbstractVector && length(Xb) == 3 && all(x -> length(x) == 4, Xb)

        ctx = GenContext{Float64}(stblrng())
        spd = superpose(weightedmeasure(log(0.5), Dirac([1.0, 2.0])), weightedmeasure(log(0.5), Dirac([3.0, 4.0])))
        Xspd = batched_rand_impl(ctx, spd, (6,))
        @test size(Xspd) == (2, 6) && all(c -> c == [1.0, 2.0] || c == [3.0, 4.0], eachcol(Xspd))
        Xsm = batched_rand_impl(ctx, 0.5 * StdNormal()^3 + 0.5 * Dirac(zeros(3)), (4,))
        @test size(Xsm) == (3, 4) && all(c -> all(iszero, c) || !any(iszero, c), eachcol(Xsm))
        @test massof(StdNormal()) == 1 && massof(StdUniform()^3) == 1 && massof(weightedmeasure(log(2.0), StdNormal()^2)) ≈ 2
        @test isnormalized(StdNormal()) && isnormalized(StdExponential()^(2, 2)) && !isnormalized(2.0 * StdNormal())
        @test !isnormalized(Lebesgue())

        d = Dirac([1.0, 2.0])
        @test rand(d^2) == [[1.0, 2.0], [1.0, 2.0]]
        @test batched_rand_impl(GenContext{Float64}(stblrng()), d, (2,)) == [1.0 1.0; 2.0 2.0]
    end
end
