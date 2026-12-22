# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test

using Random
using StableRNGs: StableRNG
using OneTwoMany: firstarg, secondarg

using MeasureBase
using MeasureBase: StdExponential, StdLogistic, StdNormal, StdUniform
using MeasureBase: mcombine, mbind, productmeasure, transport_to, pushfwd, superpose, restrict, massof
using MeasureBase: normalize, weightedmeasure
using StructArrays: StructArray
using AffineMaps: Mul
import Distributions

@testset "mcombine" begin
    stblrng() = StableRNG(789990641)

    α = StdExponential()
    β = StdLogistic()

    @testset "combination shortcuts" begin
        @test mcombine(firstarg, α, β) === α
        @test mcombine(secondarg, α, β) === β
        @test mcombine(tuple, α, β) == productmeasure((α, β))
        @test mcombine(vcat, StdNormal()^2, StdNormal()^1) == StdNormal()^3
        @test mcombine(vcat, productmeasure([α, α]), productmeasure([α])) ==
              productmeasure([α, α, α])
        @test mcombine(
            merge,
            productmeasure((a = α,)),
            productmeasure((b = β,)),
        ) == productmeasure((a = α, b = β))
        @test mcombine(tuple, MeasureBase.Dirac(1), MeasureBase.Dirac(2)) ==
              MeasureBase.Dirac((1, 2))
    end

    @testset "projections keep the mass of the dropped measure" begin
        D = MeasureBase.Dirac
        # On finite spaces, the mass is the sum of the densities over the atoms:
        a, b = superpose(2D(0.0), 3D(1.0)), superpose(D(5.0), 4D(6.0))
        for (f_c, pts) in ((firstarg, (0.0, 1.0)), (secondarg, (5.0, 6.0)))
            p = mcombine(f_c, a, b)
            @test massof(p) ≈ massof(a) * massof(b) ≈ 25
            @test sum(x -> exp(logdensityof(p, x)), pts) ≈ massof(p)
            @test logdensityof(p, 0.5) == -Inf
        end
        @test massof(mcombine(firstarg, 2D(0.0), 3D(1.0))) ≈ 6
        for w in (-103f0, -110f0, 1000.0)
            a, b = weightedmeasure(-w, D(0.0)), weightedmeasure(w, StdNormal())
            p = mcombine(firstarg, a, b)
            @test massof(p) ≈ massof(mcombine(vcat, a, b)) ≈ 1
            @test logdensityof(p, 0.0) == 0 && logdensity_rel(p, StdNormal(), 0.0) == Inf
        end
        # A subnormal factor times a large factor can have a normal result.
        a, b = weightedmeasure(-744.0, D(0.0)), weightedmeasure(700.0, StdNormal())
        @test massof(mcombine(vcat, a, b)) ≈ massof(mbind(_ -> b, a, tuple)) ≈ exp(-44)
        # Unknown masses give unknown projections without densities:
        p = mcombine(firstarg, StdNormal(), restrict(>(0), StdNormal()))
        @test massof(p) isa MeasureBase.UnknownMass
        @test_throws ArgumentError logdensityof(p, 0.3)
    end

    @testset "common weight inside a combination" begin
        z = StdNormal()
        mix(w) = superpose(
            mcombine(vcat, weightedmeasure(w, Dirac(1.0)), z),
            weightedmeasure(w, mcombine(vcat, Dirac(2.0), z)),
        )
        for w in (-1000.0, 1000.0)
            s = mix(w)
            @test logdensityof(normalize(s), [1.0, 0.0]) ≈ logdensityof(z, 0.0) - log(2)
            @test rand(Xoshiro(42), s^32) == rand(Xoshiro(42), mix(0.0)^32)
        end
    end

    @testset "mcombine of products" begin
        p1 = productmeasure([pushfwd(Mul(1.0), StdNormal()), pushfwd(Mul(2.0), StdNormal())])
        p2 = productmeasure([pushfwd(Mul(3.0), StdNormal())])
        p12 = mcombine(vcat, p1, p2)
        @test p12 isa MeasureBase.ProductMeasure && length(MeasureBase.marginals(p12)) == 3
        x3 = randn(3)
        @test logdensityof(p12, x3) ≈ logdensityof(p1, x3[1:2]) + logdensityof(p2, x3[3:3])

        # Products of different or abstract marginal types stay combined measures:
        mab = mcombine(vcat, StdNormal()^2, StdUniform()^2)
        @test mab isa MeasureBase.CombinedMeasure
        pa = productmeasure(AbstractMeasure[StdNormal(), StdNormal()])
        pb = productmeasure(AbstractMeasure[StdUniform(), StdUniform()])
        mpab = mcombine(vcat, pa, pb)
        @test mpab isa MeasureBase.CombinedMeasure
        x = vcat(randn(2), rand(2))
        @test logdensityof(mpab, x) ≈ logdensityof(mab, x)
        Xab = vcat(randn(2, 3), rand(2, 3))
        @test logdensities(mpab, Xab) ≈ [logdensityof(mpab, x) for x in eachcol(Xab)]

        # Products of array-variate marginals combine into flat streams:
        N2 = StdNormal()^2
        pv = mcombine(vcat, productmeasure([N2, N2]), productmeasure([N2]))
        x6 = randn(6)
        @test logdensityof(pv, x6) ≈ logdensityof(StdNormal()^6, x6)
        @test length(rand(pv)) == 6
        X6 = randn(6, 3)
        @test logdensities(pv, X6) ≈ [logdensityof(StdNormal()^6, x) for x in eachcol(X6)]
        u6 = transport_to(StdUniform()^6, pv)(x6)
        @test u6 ≈ transport_to(StdUniform()^6, StdNormal()^6)(x6)
        @test transport_to(pv, StdUniform()^6)(u6) ≈ x6

        # Merging products with overlapping names is an error:
        pm = mcombine(merge, productmeasure((a = StdNormal(),)), productmeasure((b = StdUniform(),)))
        @test logdensityof(pm, (a = 0.3, b = 0.5)) ≈ logdensityof(StdNormal(), 0.3)
        @test_throws ArgumentError mcombine(merge, productmeasure((a = StdNormal(), b = StdNormal())), productmeasure((b = StdUniform(),)))
        point = productmeasure((a = Dirac(1),))
        @test_throws ArgumentError mcombine(merge, point, productmeasure((a = Dirac(2),)))
        @test_throws ArgumentError mcombine(merge, 2 * productmeasure((a = StdNormal(),)), point)
        @test mcombine(merge, point, Dirac((b = 2,))) == Dirac((a = 1, b = 2))
        dependent = mbind(a -> Dirac((a = a.a,)), productmeasure((a = StdNormal(),)), merge)
        @test_throws ArgumentError rand(stblrng(), dependent)
    end

    @testset "batched densities of merge combinations" begin
        N, E = StdNormal(), StdExponential()
        Bm = mbind(p -> productmeasure((c = pushfwd(Mul(abs(p.a) + 1), N), d = E^length(p.b))), productmeasure((a = N, b = E^2)), merge)
        Cm = mcombine(merge, Bm, productmeasure((e = N,)))
        @test Cm isa MeasureBase.CombinedMeasure
        for M in (Bm, Cm)
            xs = [rand(stblrng(), M) for _ in 1:4]
            @test logdensities(M, StructArray(xs)) ≈ logdensityof.(Ref(M), xs)
        end
    end

    @testset "exact atoms in flat streams" begin
        atom = 2^24 + 1
        line = mcombine(vcat, Dirac(atom), StdNormal())
        x = rand(stblrng(), Float32, line)
        @test x[1] == atom && isfinite(logdensityof(line, x))
        for μ in (line, mcombine(vcat, productmeasure((Dirac(atom), StdNormal())), StdNormal()))
            X = rand(stblrng(), Float32, μ^3)
            @test all(x -> x[1] == atom, X) && isfinite(logdensityof(μ^3, X))
        end
        conditional = mbind(_ -> Dirac(atom), StdNormal(), vcat)
        @test last(rand(stblrng(), Float32, conditional)) == atom
        @test mcombine(vcat, Dirac(atom), Dirac(0.5f0)) == Dirac([atom, 0.5])
        @test_throws ArgumentError rand(stblrng(), mcombine(vcat, Dirac(Int64(2)^53 + 1), StdNormal()))
    end

    @testset "nested vcat combinations" begin
        T = productmeasure((StdNormal(), StdExponential()))
        C = mcombine(vcat, mcombine(vcat, mcombine(vcat, T, StdNormal()), StdNormal())^2, StdNormal())
        x = rand(stblrng(), C)
        @test length(x) == 9
        ℓ_ref = sum(logdensityof(StdNormal(), x[i]) for i in (1, 3, 4, 5, 7, 8, 9)) + sum(logdensityof(StdExponential(), x[i]) for i in (2, 6))
        @test logdensityof(C, x) ≈ ℓ_ref
        @test logdensities(C, hcat(x, x)) ≈ [ℓ_ref, ℓ_ref]
    end

    @testset "CombinedMeasure" begin
        μ = mcombine(Pair, α, β)
        @test μ isa MeasureBase.CombinedMeasure

        ab = rand(stblrng(), Float64, μ)
        @test ab isa Pair
        @test logdensityof(μ, ab) ≈ logdensityof(α, ab.first) + logdensityof(β, ab.second)

        @test MeasureBase.getdof(μ) == 2
        @test MeasureBase.fast_dof(μ) == 2
        @test MeasureBase.insupportof(μ, ab) isa MeasureBase.NoFastInsupport

        y = transport_to(StdUniform()^2, μ)(ab)
        @test y isa AbstractVector{<:Real} && length(y) == 2
        ab_reco = transport_to(μ, StdUniform()^2)(y)
        @test ab_reco.first ≈ ab.first && ab_reco.second ≈ ab.second
    end

    @testset "relative support of combined measures" begin
        endpoint = asmeasure(Distributions.Beta(2.0, 1.0))
        shifted = asmeasure(Distributions.Uniform(2.0, 3.0))
        atom = MeasureBase.Dirac(0.0)
        m, q = mcombine(vcat, atom, endpoint), mcombine(vcat, atom, shifted)
        @test logdensity_rel(m, q, [0.0, 0.0]) == Inf
        @test logdensity_rel(q, m, [0.0, 0.0]) == -Inf

        p = productmeasure((a = StdNormal(),))
        r = productmeasure((b = StdNormal(),))
        weighted = mcombine(merge, 2p, r)
        @test logdensity_rel(weighted, mcombine(merge, p, r), (a = 0.0, b = 0.0)) ≈ log(2)

        inner = mbind(productmeasure((a = StdUniform(),)), merge) do a
            a.a == 1 ? r : productmeasure((c = StdNormal(),))
        end
        outer = mcombine(merge, inner, productmeasure((d = StdNormal(),)))
        @test logdensity_rel(outer, outer, (a = 1.0, b = 0.0, d = 0.0)) == 0
    end

    @testset "weighted products in flat streams" begin
        p = productmeasure((n = Counting(11:20), p = asmeasure(Distributions.Poisson(2.0))))^2
        x = Float32[11, 2, 12, 1, 0]
        m = mcombine(vcat, MeasureBase.weightedmeasure(0.25, p), StdNormal())
        expected = 0.25 + 2log(2) - 4 - log(2π) / 2
        @test logdensityof(m, x) ≈ expected rtol = eps(Float32)
        @test logdensities(m, hcat(x, x)) ≈ fill(expected, 2) rtol = eps(Float32)
    end

    @testset "relative densities of vcat combinations and binds" begin
        singular = mintegrate_exp(x -> -log(abs(x)) / 2, StdUniform())
        @test logdensityof(productmeasure((StdUniform(), singular)), (-1.0, 0.0)) == -Inf
        X = [-1.0 0.5; 0.0 0.0]
        @test logdensities(mcombine(vcat, StdUniform(), singular), X) == [-Inf, Inf]
        @test logdensities(singular^2, X) == [-Inf, Inf]

        bounded = mcombine(vcat, StdUniform(), StdNormal())
        full = mcombine(vcat, StdNormal(), StdNormal())
        outside = [2.0, 0.0]
        @test logdensity_rel(bounded, full, outside) == -Inf
        @test logdensity_rel(full, bounded, outside) == Inf
        @test isnan(logdensity_rel(bounded, bounded, outside))
        unchanged = restrict(Returns(true), bounded)
        @test logdensityof(unchanged, outside) == -Inf
        @test logdensity_rel(unchanged, full, outside) == -Inf

        ℓN(x, m = 0.0, s = 1.0) = -((x - m) / s)^2 / 2 - log(s) - log(2π) / 2
        c1 = mcombine(vcat, StdNormal(), StdExponential()^2)
        c2 = mcombine(vcat, pushfwd(Mul(2.0), StdNormal()), StdNormal()^2)
        x = [0.3, 0.2, 0.1]
        ℓ1, ℓ2 = ℓN(0.3) - 0.3, ℓN(0.3, 0.0, 2.0) + ℓN(0.2) + ℓN(0.1)
        @test logdensity_rel(c1, c2, x) ≈ ℓ1 - ℓ2
        @test logdensity_rel(c1, c1, x) == 0
        @test logdensity_rel(c1, basemeasure(c1), x) ≈ MeasureBase.logdensity_def(c1, x)
        @test logdensity_rel(c1, rootmeasure(c1), x) ≈ logdensityof(c1, x) ≈ ℓ1
        @test logdensity_rel(superpose(c1, c2), rootmeasure(c1), x) ≈ log(exp(ℓ1) + exp(ℓ2))
        c3, c4 = mcombine(vcat, StdNormal()^2, StdExponential()^2), mcombine(vcat, StdNormal()^2, StdNormal()^2)
        @test logdensity_rel(c3, c4, [0.1, 0.2, 0.3, 0.4]) ≈ -0.7 - ℓN(0.3) - ℓN(0.4)

        b1 = mbind(a -> pushfwd(Mul(1.0), StdNormal()), StdNormal(), vcat)
        b2 = mbind(a -> pushfwd(Mul(2.0), StdNormal()), StdNormal(), vcat)
        @test logdensity_rel(b1, b2, [0.3, 1.0]) ≈ ℓN(1.0) - ℓN(1.0, 0.0, 2.0)
        bp1 = mbind(a -> StdNormal()^2, StdNormal(), vcat)
        bp2 = mbind(a -> pushfwd(Mul(2.0), StdNormal())^2, StdNormal(), vcat)
        @test logdensity_rel(bp1, bp2, [0.3, 1.0, 0.5]) ≈ ℓN(1.0) + ℓN(0.5) - ℓN(1.0, 0.0, 2.0) - ℓN(0.5, 0.0, 2.0)
    end

    @testset "accessors" begin
        μ = mcombine(vcat, StdNormal()^2, StdExponential()^1)
        @test μ isa MeasureBase.CombinedMeasure
        @test MeasureBase.combinedmeasures(μ) == (StdNormal()^2, StdExponential()^1)
        @test MeasureBase.valuecombinator(μ) === vcat
        @test mcombine(MeasureBase.valuecombinator(μ), MeasureBase.combinedmeasures(μ)...) == μ
        a_m, b_m = MeasureBase.combinedmeasures(μ)
        x = [0.3, -1.2, 0.7]
        @test logdensityof(μ, x) ≈ logdensityof(a_m, x[1:2]) + logdensityof(b_m, x[3:3])
    end
end
