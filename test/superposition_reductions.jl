# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

using Test
using InteractiveUtils: code_typed
using Random: Xoshiro, randperm
using LinearAlgebra: I
using MeasureBase
using MeasureBase:
    StdNormal, StdUniform, StdExponential, StdLogistic, Dirac, Lebesgue, Counting,
    superpose, weightedmeasure, productmeasure, pushfwd, mintegrate_exp, mbind, logdensities,
    _LogSumAcc, _lse_empty, _lse_singleton, _lse_add, _lse_merge, _lse_mask, _lse_finish, _lse_tuple,
    _RelLogSumAcc, _rellse_empty, _rellse_singleton, _rellse_merge, _rellse_mask, _rellse_finish,
    _StratifiedAcc, _stratified_empty, _stratified_singleton, _stratified_merge, _stratified_finish,
    _bitmask_stratum, _superposition_plan, _DirectSumPlan, _StratifiedAtomicLebesguePlan,
    _StratifiedProductPlan, _GeneralSuperpositionPlan, isneginf
using Distributions: Normal, TDist, Beta, Poisson, MvNormal, Dirichlet, LKJ, VonMisesFisher, logpdf, PDMats
using AffineMaps: Mul, MulAdd
using LogExpFunctions: logsumexp, logaddexp
using StaticArrays: SVector
using Static: static
using JLArrays: JLArrays, JLArray
import Adapt
import ForwardDiff
import Zygote
import Mooncake
import Enzyme

include("testutils.jl")

# Recursive random binary parenthesization over `accs[lo:hi]` using `op`:
function _random_tree_reduce(rng, op, accs, lo = firstindex(accs), hi = lastindex(accs))
    lo == hi && return accs[lo]
    mid = lo + rand(rng, 0:(hi - lo - 1))
    return op(_random_tree_reduce(rng, op, accs, lo, mid), _random_tree_reduce(rng, op, accs, mid + 1, hi))
end

# All permutations of a small vector:
function _all_perms(v::Vector{T}) where {T}
    length(v) <= 1 && return [copy(v)]
    out = Vector{T}[]
    for i in eachindex(v)
        rest = vcat(v[1:(i - 1)], v[(i + 1):end])
        for p in _all_perms(rest)
            push!(out, pushfirst!(p, v[i]))
        end
    end
    return out
end

# Reference oracle for stratified reductions:
function _stratified_oracle(items)
    active = filter(x -> x.active, items)
    isempty(active) && return -Inf
    any(x -> !isneginf(x.ℓ), active) || return -Inf
    p_join = reduce(|, (x.mask for x in active))
    winners = filter(x -> x.mask == p_join, active)
    isempty(winners) && return NaN
    num = logsumexp([isneginf(x.ℓ) ? -Inf : x.ℓ + x.a for x in winners])
    isneginf(num) && return -Inf
    den = maximum(x.a for x in winners)
    return num - den
end

@testset "superposition_reductions.jl" begin
    @testset "Layer 1: _LogSumAcc algebra and precision" begin
        for T in (Float16, Float32, Float64, BigFloat)
            @test (v = _lse_finish(_lse_empty(T)); v isa T && v == T(-Inf))
            @test (v = _lse_finish(_lse_merge(_lse_empty(T), _lse_empty(T))); v isa T && v == T(-Inf))
            @test (v = _lse_finish(_lse_singleton(T(-2.5))); v isa T && v == T(-2.5))
            @test (v = _lse_finish(_lse_merge(_lse_singleton(T(-Inf)), _lse_singleton(T(-Inf)))); v isa T && v == T(-Inf))
            @test (v = _lse_finish(_lse_merge(_lse_singleton(T(Inf)), _lse_singleton(T(2.0)))); v isa T && v == T(Inf))
            @test (v = _lse_finish(_lse_merge(_lse_singleton(T(Inf)), _lse_singleton(T(Inf)))); v isa T && v == T(Inf))
            @test (v = _lse_finish(_lse_merge(_lse_singleton(T(Inf)), _lse_singleton(T(-Inf)))); v isa T && v == T(Inf))
            @test (v = _lse_finish(_lse_merge(_lse_singleton(T(NaN)), _lse_singleton(T(1.0)))); v isa T && isnan(v))
            @test (v = _lse_finish(_lse_merge(_lse_singleton(T(1.0)), _lse_singleton(T(NaN)))); v isa T && isnan(v))
            @test (v = _lse_finish(_lse_mask(false, _lse_singleton(T(Inf)))); v isa T && v == T(-Inf))
        end

        # `log1p` preserves small secondary tails and their derivatives far past `eps`:
        ref_big = Float64(log(1 + exp(big(-30))))
        @test _lse_finish(_lse_add(_lse_singleton(0.0), -30.0)) ≈ ref_big rtol = 2eps(Float64)
        @test ForwardDiff.derivative(t -> _lse_finish(_lse_add(_lse_singleton(0.0), t)), -50.0) ≈ exp(-50.0)

        # Associativity & commutativity across random scales, permutations, and trees:
        rng = Xoshiro(20261228)
        for _ in 1:40
            n = rand(rng, 1:25)
            vals = [rand(rng) < 0.2 ? -Inf : 200 * randn(rng) for _ in 1:n]
            ref = all(isneginf, vals) ? -Inf : logsumexp(vals)
            for _ in 1:10
                perm = vals[randperm(rng, n)]
                seq = foldl(_lse_add, perm; init = _lse_empty(Float64))
                tree = _random_tree_reduce(rng, _lse_merge, map(_lse_singleton, perm))
                @test isequal(_lse_finish(seq), -Inf) == isequal(ref, -Inf)
                if isfinite(ref)
                    @test _lse_finish(seq) ≈ ref rtol = 16eps(Float64)
                    @test _lse_finish(tree) ≈ ref rtol = 16eps(Float64)
                end
            end
        end
        @test _lse_tuple((1.0, 2.0, -3.0, -Inf, 0.5, 4.0)) ≈ logsumexp([1.0, 2.0, -3.0, -Inf, 0.5, 4.0])
    end

    @testset "Layer 1: _RelLogSumAcc projective coordinates" begin
        @test _rellse_finish(_rellse_empty(Float64)) === -Inf
        @test _rellse_finish(_rellse_merge(_rellse_empty(Float64), _rellse_empty(Float64))) === -Inf

        # Zero-mass active root (`ℓ = -Inf, a = log(10)`) still contributes to denominator:
        s1 = _rellse_singleton(-Inf, log(10.0))
        s2 = _rellse_singleton(-1.0, 0.0)
        @test _rellse_finish(_rellse_merge(s1, s2)) ≈ -1.0 - log(10.0)
        @test _rellse_finish(_rellse_merge(s2, s1)) ≈ -1.0 - log(10.0)

        # Singular reference coordinate with zero measure mass (`ℓ = -Inf, a = +Inf`) avoids NaN:
        s_sing = _rellse_singleton(-Inf, Inf)
        @test _rellse_finish(s_sing) === -Inf
        @test _rellse_finish(_rellse_merge(s_sing, s2)) === -Inf

        # Divergent density with finite reference (`ℓ = +Inf, a = 0`):
        @test _rellse_finish(_rellse_merge(_rellse_singleton(Inf, 0.0), s2)) === Inf

        # Projective invariance: shifting all `a_i` by `c` leaves result invariant,
        # and the gradient with respect to `a` sums to zero:
        ℓs = [-0.7, 1.2, -2.3, 0.4]
        as = [0.3, -1.1, 2.5, 0.8]
        eval_rel(a_vec) = _rellse_finish(reduce(_rellse_merge, map(_rellse_singleton, ℓs, a_vec)))
        base_val = eval_rel(as)
        for c in (-50.0, 0.0, 37.5)
            @test eval_rel(as .+ c) ≈ base_val
        end
        grad_a = ForwardDiff.gradient(eval_rel, as)
        @test abs(sum(grad_a)) < 1e-14
    end

    @testset "Layer 1: _StratifiedAcc semilattice reductions" begin
        P = UInt64
        @test _stratified_finish(_stratified_empty(P, _LogSumAcc{Float64})) === -Inf

        mk_node(item) = _stratified_singleton(
            item.active,
            _bitmask_stratum(UInt64(item.mask)),
            _rellse_singleton(item.ℓ, item.a),
        )

        # 3D z-axis (110), xy-plane (001), and volume (000):
        z_line = (active = true, mask = 0b110, ℓ = -0.4, a = 0.0)
        xy_plane = (active = true, mask = 0b001, ℓ = 0.7, a = 0.0)
        volume = (active = true, mask = 0b000, ℓ = 1.5, a = 0.0)
        pt_pos = (active = true, mask = 0b111, ℓ = log(0.25), a = 0.0)
        pt_pos2 = (active = true, mask = 0b111, ℓ = log(0.75), a = 0.0)
        pt_zero = (active = true, mask = 0b111, ℓ = -Inf, a = 0.0)

        rng = Xoshiro(9911)
        # Unresolved intersection -> NaN in all 3! = 6 permutations and random trees:
        for perm in _all_perms([z_line, xy_plane, volume])
            nodes = map(mk_node, perm)
            @test isnan(_stratified_finish(reduce(_stratified_merge, nodes)))
            @test isnan(_stratified_finish(_random_tree_reduce(rng, _stratified_merge, nodes)))
        end

        # Resolved by positive-weight point mass(es) -> log(0.25 + 0.75) = 0.0 in all 5! = 120 permutations:
        for perm in _all_perms([z_line, xy_plane, volume, pt_pos, pt_pos2])
            nodes = map(mk_node, perm)
            @test _stratified_finish(reduce(_stratified_merge, nodes)) ≈ 0.0 atol = 1e-15
            @test _stratified_finish(_random_tree_reduce(rng, _stratified_merge, nodes)) ≈ 0.0 atol = 1e-15
        end

        # Resolved by zero-weight active point mass -> -Inf in all 4! = 24 permutations:
        for perm in _all_perms([z_line, xy_plane, volume, pt_zero])
            nodes = map(mk_node, perm)
            @test _stratified_finish(reduce(_stratified_merge, nodes)) === -Inf
        end

        # Two 2D planes (100 and 010) resolved by 1D z-axis line (110) without needing 111:
        p_x = (active = true, mask = 0b100, ℓ = 0.2, a = 0.0)
        p_y = (active = true, mask = 0b010, ℓ = -0.9, a = 0.0)
        for perm in _all_perms([p_x, p_y])
            @test isnan(_stratified_finish(reduce(_stratified_merge, map(mk_node, perm))))
        end
        for perm in _all_perms([p_x, p_y, z_line])
            @test _stratified_finish(reduce(_stratified_merge, map(mk_node, perm))) ≈ z_line.ℓ
        end

        # Property test against `_stratified_oracle` across 100 random multi-stratum mixtures:
        for _ in 1:100
            k = rand(rng, 1:12)
            items = [
                (
                    active = rand(rng) < 0.75,
                    mask = rand(rng, 0x00:0x0f),
                    ℓ = rand(rng) < 0.2 ? -Inf : 5 * randn(rng),
                    a = 2 * randn(rng),
                ) for _ in 1:k
            ]
            expected = _stratified_oracle(items)
            for _ in 1:5
                perm = items[randperm(rng, k)]
                got = _stratified_finish(_random_tree_reduce(rng, _stratified_merge, map(mk_node, perm)))
                if isnan(expected)
                    @test isnan(got)
                elseif isinf(expected)
                    @test got == expected
                else
                    @test got ≈ expected rtol = 32eps(Float64)
                end
            end
        end
    end

    @testset "Layer 2: plan selection and zero-allocation fast paths" begin
        # Static plan dispatch checks:
        @test _superposition_plan(typeof((StdNormal(), asmeasure(TDist(3.0))))) === _DirectSumPlan()
        @test _superposition_plan(Vector{typeof(0.5 * asmeasure(Normal(1.0, 2.0)))}) === _DirectSumPlan()
        @test _superposition_plan(Vector{typeof(0.5 * asmeasure(MvNormal(zeros(2), I(2))))}) === _DirectSumPlan()
        @test _superposition_plan(Vector{typeof(asmeasure(Dirichlet([1.0, 2.0, 3.0])))}) === _DirectSumPlan()
        @test _superposition_plan(Vector{typeof(asmeasure(LKJ(3, 2.0)))}) === _DirectSumPlan()
        @test _superposition_plan(Vector{typeof(asmeasure(VonMisesFisher([1.0, 0.0, 0.0], 2.0)))}) === _DirectSumPlan()
        @test _superposition_plan(Vector{Dirac{Float64}}) === _DirectSumPlan()
        @test _superposition_plan(typeof((Dirac(0), Counting(1:5)))) === _DirectSumPlan()
        @test _superposition_plan(
            typeof((productmeasure((asmeasure(Poisson(2.0)), StdNormal())), productmeasure((Dirac(1), StdExponential())))),
        ) === _DirectSumPlan()
        @test _superposition_plan(typeof((StdNormal(), Dirac(0.0)))) === _StratifiedAtomicLebesguePlan{0}()
        @test _superposition_plan(typeof((StdNormal()^2, Dirac([0.0, 0.0])))) === _StratifiedAtomicLebesguePlan{1}()
        @test _superposition_plan(
            typeof((productmeasure((Dirac(0.0), StdNormal())), productmeasure((StdNormal(), Dirac(0.0))))),
        ) === _StratifiedProductPlan{2}()
        bnd = mbind(a -> StdNormal(), StdNormal(), tuple)
        @test _superposition_plan(typeof((bnd, bnd))) === _GeneralSuperpositionPlan()

        # Zero heap allocations on 100-component mixtures:
        rng = Xoshiro(4242)
        ws = rand(rng, 100)
        ws ./= sum(ws)
        μs = randn(rng, 100)
        σs = 0.5 .+ rand(rng, 100)
        gmm100 = superpose([ws[i] * asmeasure(Normal(μs[i], σs[i])) for i in 1:100])
        ref_gmm(x) = logsumexp([log(ws[i]) + logpdf(Normal(μs[i], σs[i]), x) for i in 1:100])
        @test logdensityof(gmm100, 0.37) ≈ ref_gmm(0.37)
        @test allocations_of(logdensityof, gmm100, 0.37) == 0
        ci, rt = only(code_typed(logdensityof, (typeof(gmm100), Float64)))
        @test rt === Float64
        ir_str = string(ci)
        for sym in ("rootmeasure", "_measure_join", "_log_djoin", "allequal", "MeasureJoin")
            @test !occursin(sym, ir_str)
        end

        # Mutating the underlying component vector remains valid:
        cs_mut = [0.4 * asmeasure(Normal(0.0, 1.0)), 0.6 * asmeasure(Normal(1.0, 2.0))]
        s_mut = superpose(cs_mut)
        @test logdensityof(s_mut, 0.5) ≈ logaddexp(log(0.4) + logpdf(Normal(0.0, 1.0), 0.5), log(0.6) + logpdf(Normal(1.0, 2.0), 0.5))
        cs_mut[2] = 0.6 * asmeasure(Normal(-2.0, 0.5))
        @test logdensityof(s_mut, 0.5) ≈ logaddexp(log(0.4) + logpdf(Normal(0.0, 1.0), 0.5), log(0.6) + logpdf(Normal(-2.0, 0.5), 0.5))

        # 100 distinct weighted Diracs: zero allocations, O(K) direct LSE:
        emp100 = superpose([ws[i] * Dirac(Float64(i)) for i in 1:100])
        @test logdensityof(emp100, 42.0) ≈ log(ws[42])
        @test logdensityof(emp100, 42.5) === -Inf
        @test allocations_of(logdensityof, emp100, 42.0) == 0
        @test allocations_of(logdensityof, emp100, 42.5) == 0

        # Static multivariate mixture: zero allocations:
        mv_static = superpose([ws[i] * (pushfwd(MulAdd(σs[i], μs[i]), StdNormal())^static(3)) for i in 1:10])
        sv = SVector(0.2, -0.4, 0.7)
        @test allocations_of(logdensityof, mv_static, sv) == 0

        # Spike-and-slab skips evaluating continuous density when an active atom leads on host:
        slab_calls = Ref(0)
        counted_slab = mintegrate_exp(x -> (slab_calls[] += 1; -x^2 / 2), Lebesgue())
        ss_atom_first = 0.4 * Dirac(0.0) + 0.6 * counted_slab
        slab_calls[] = 0
        @test logdensityof(ss_atom_first, 0.0) ≈ log(0.4)
        @test slab_calls[] == 0
        @test logdensityof(ss_atom_first, 1.0) ≈ log(0.6) - 0.5
        @test slab_calls[] == 1

        # 100 Gaussians + 1 Dirac in a Union vector: zero allocations at and off atom:
        T_u = Union{typeof(0.5 * asmeasure(Normal(0.0, 1.0))),typeof(0.5 * Dirac(0.0))}
        vec_ss = T_u[0.5 / 100 * asmeasure(Normal(μs[i], σs[i])) for i in 1:100]
        push!(vec_ss, 0.5 * Dirac(0.0))
        s_vec_ss = superpose(vec_ss)
        @test _superposition_plan(typeof(vec_ss)) === _StratifiedAtomicLebesguePlan{0}()
        @test logdensityof(s_vec_ss, 0.0) ≈ log(0.5)
        @test allocations_of(logdensityof, s_vec_ss, 0.0) == 0
        @test allocations_of(logdensityof, s_vec_ss, 0.5) == 0
    end

    @testset "Layer 2: mixed-product bitmask strata" begin
        vert = 0.3 * productmeasure((Dirac(0.0), StdNormal()))
        horiz = 0.5 * productmeasure((StdNormal(), Dirac(0.0)))
        origin_pt = 0.2 * Dirac((0.0, 0.0))

        # Without point mass: unambiguous on each axis away from origin, NaN at origin:
        cross = vert + horiz
        @test logdensityof(cross, (0.0, 1.2)) ≈ log(0.3) + logpdf(Normal(), 1.2)
        @test logdensityof(cross, (-0.7, 0.0)) ≈ log(0.5) + logpdf(Normal(), -0.7)
        @test logdensityof(cross, (0.4, 0.5)) === -Inf
        @test isnan(logdensityof(cross, (0.0, 0.0)))
        @test allocations_of(logdensityof, cross, (0.0, 0.0)) == 0

        # With point mass at origin: resolved to log(0.2) regardless of component order!
        for perm in _all_perms(AbstractMeasure[vert, horiz, origin_pt])
            s_perm = SuperpositionMeasure(Tuple(perm))
            @test _superposition_plan(typeof(s_perm.components)) === _StratifiedProductPlan{2}()
            @test logdensityof(s_perm, (0.0, 0.0)) ≈ log(0.2)
            @test logdensityof(s_perm, (0.0, 1.2)) ≈ log(0.3) + logpdf(Normal(), 1.2)
            @test logdensityof(s_perm, (-0.7, 0.0)) ≈ log(0.5) + logpdf(Normal(), -0.7)
        end

        # Zero-weight point mass still resolves the reference join at (0, 0) to -Inf:
        s_zero_pt = SuperpositionMeasure((vert, horiz, 0.0 * Dirac((0.0, 0.0))))
        @test logdensityof(s_zero_pt, (0.0, 0.0)) === -Inf

        # NamedTuple products share the same stratified bitmask semantics:
        nt_v = 0.4 * productmeasure((a = Dirac(0.0), b = StdNormal()))
        nt_h = 0.6 * productmeasure((a = StdNormal(), b = Dirac(0.0)))
        nt_p = 0.25 * Dirac((a = 0.0, b = 0.0))
        @test isnan(logdensityof(nt_v + nt_h, (a = 0.0, b = 0.0)))
        @test logdensityof(SuperpositionMeasure((nt_v, nt_h, nt_p)), (a = 0.0, b = 0.0)) ≈ log(0.25)

        # 3D planes (100 and 010) resolved along z-axis line (110):
        plane_x = productmeasure((Dirac(0.0), StdNormal(), StdNormal()))
        plane_y = productmeasure((StdNormal(), Dirac(0.0), StdNormal()))
        line_z = 0.7 * productmeasure((Dirac(0.0), Dirac(0.0), StdNormal()))
        @test isnan(logdensityof(plane_x + plane_y, (0.0, 0.0, 1.5)))
        for perm in _all_perms(AbstractMeasure[plane_x, plane_y, line_z])
            s3 = SuperpositionMeasure(Tuple(perm))
            @test logdensityof(s3, (0.0, 0.0, 1.5)) ≈ log(0.7) + logpdf(Normal(), 1.5)
        end
    end

    @testset "Layer 2: batched CPU, device (JLArray), and algebraic identities" begin
        JLArrays.allowscalar(false)
        rng = Xoshiro(7788)

        # Batched multivariate Gaussian mixture (CPU + JLArray):
        K = 20
        ws = rand(rng, K)
        ws ./= sum(ws)
        mv_cs = [
            ws[k] * asmeasure(MvNormal(randn(rng, 3), PDMats.PDiagMat(0.5 .+ rand(rng, 3))))
            for k in 1:K
        ]
        mv_mix = superpose(mv_cs)
        X = randn(rng, 3, 64)
        expected = [logdensityof(mv_mix, col) for col in eachcol(X)]
        @test logdensities(mv_mix, X) ≈ expected
        mv_mix_jl = Adapt.adapt(JLArray, mv_mix)
        @test Array(logdensities(mv_mix_jl, JLArray(X))) ≈ expected

        # Batched univariate mixture: allocation count independent of K, plus device component array:
        u_cs5 = [0.2 * asmeasure(Normal(Float64(k), 1.0)) for k in 1:5]
        u_cs50 = [0.02 * asmeasure(Normal(Float64(k), 1.0)) for k in 1:50]
        x_batch = randn(rng, 256)
        @test logdensities(superpose(u_cs50), x_batch) ≈ [logdensityof(superpose(u_cs50), xi) for xi in x_batch]
        @test allocations_of(logdensities, superpose(u_cs50), x_batch) ==
            allocations_of(logdensities, superpose(u_cs5), x_batch)

        dev_cs = JLArray([asmeasure(Normal(0.0f0, 1.0f0)), asmeasure(Normal(1.0f0, 2.0f0))])
        dev_mix = SuperpositionMeasure(dev_cs)
        x_f32 = Float32[-0.5, 0.2, 1.3]
        ref_dev = [logaddexp(logpdf(Normal(0.0f0, 1.0f0), xi), logpdf(Normal(1.0f0, 2.0f0), xi)) for xi in x_f32]
        @test Array(logdensities(dev_mix, JLArray(x_f32))) ≈ ref_dev
        @test logdensityof(dev_mix, 0.2f0) ≈ ref_dev[2]

        # Device SPIR-V broadcast kernel for stratified atomic + continuous tuple:
        dev_ss = 0.4 * StdExponential() + 0.6 * Dirac(0.0f0)
        x_ss = Float32[0.0, 0.5, -1.0]
        @test Array(logdensities(dev_ss, JLArray(x_ss))) ≈ [logdensityof(dev_ss, xi) for xi in x_ss]

        # Algebraic identities (μ + μ = 2μ, associativity, commutativity, a(μ + ν) = aμ + aν):
        μ = 0.7 * asmeasure(Normal(-0.5, 1.2))
        ν = 1.3 * asmeasure(TDist(4.0))
        η = 0.4 * Dirac(0.0)
        for pt in (-1.1, 0.0, 0.8)
            @test logdensityof(μ + μ, pt) ≈ logdensityof(2 * μ, pt)
            @test logdensityof((μ + ν) + η, pt) ≈ logdensityof(μ + (ν + η), pt)
            @test logdensityof(μ + ν, pt) ≈ logdensityof(ν + μ, pt)
            @test logdensityof(μ + η, pt) ≈ logdensityof(η + μ, pt)
            @test logdensityof(2.5 * (μ + η), pt) ≈ logdensityof(2.5 * μ + 2.5 * η, pt)
        end
    end

    @testset "Layer 2: AD across ForwardDiff, Zygote, Mooncake, and Enzyme" begin
        xs = [-0.8, 0.1, 1.4, 2.3]
        # Differentiate array-component mixture wrt parameters AND observations:
        function mix_obj(θ)
            lw = @view θ[1:3]
            ms = @view θ[4:6]
            ls = @view θ[7:9]
            cs = [weightedmeasure(lw[i], asmeasure(Normal(ms[i], exp(ls[i])))) for i in 1:3]
            s = superpose(cs)
            return sum(logdensities(s, xs))
        end
        function mix_obj_point(θ)
            lw = @view θ[1:3]
            ms = @view θ[4:6]
            ls = @view θ[7:9]
            cs = [weightedmeasure(lw[i], asmeasure(Normal(ms[i], exp(ls[i])))) for i in 1:3]
            s = superpose(cs)
            return sum(x -> logdensityof(s, x), xs)
        end
        function mix_ref(θ)
            lw, ms, ls = θ[1:3], θ[4:6], θ[7:9]
            return sum(xs) do x
                logsumexp([lw[i] + logpdf(Normal(ms[i], exp(ls[i])), x) for i in 1:3])
            end
        end

        θ0 = [-0.5, -1.2, -0.8, -1.0, 0.3, 1.8, -0.2, 0.1, 0.4]
        g_ref = ForwardDiff.gradient(mix_ref, θ0)
        @test ForwardDiff.gradient(mix_obj, θ0) ≈ g_ref
        @test ForwardDiff.gradient(mix_obj_point, θ0) ≈ g_ref
        @test Zygote.gradient(mix_obj, θ0)[1] ≈ g_ref
        @test Zygote.gradient(mix_obj_point, θ0)[1] ≈ g_ref

        obs_fn(X) = sum(logdensities(superpose([0.3 * StdNormal(), 0.7 * pushfwd(MulAdd(2.0, 1.0), StdNormal())]), X))
        g_x = ForwardDiff.gradient(obs_fn, xs)
        @test Zygote.gradient(obs_fn, xs)[1] ≈ g_x
        mc_gx = Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(obs_fn, xs), obs_fn, xs)[2][2]
        @test mc_gx ≈ g_x
        enz_dx = zero(xs)
        Enzyme.autodiff(Enzyme.Reverse, obs_fn, Enzyme.Active, Enzyme.Duplicated(copy(xs), enz_dx))
        @test enz_dx ≈ g_x

        # Dominated singular Beta(α, 1) density at x = 0 must not leak NaN into α derivative:
        spike_beta(α, x) = logdensityof(2.0 * Dirac(0.0) + asmeasure(Beta(α, 1.0)), x)
        @test ForwardDiff.derivative(α -> spike_beta(α, 0.0), 0.5) === 0.0
        @test ForwardDiff.derivative(α -> logdensityof(asmeasure(Beta(α, 1.0)) + 2.0 * Dirac(0.0), 0.0), 0.5) === 0.0
        @test ForwardDiff.derivative(α -> spike_beta(α, 0.25), 0.5) ≈
            ForwardDiff.derivative(α -> logpdf(Beta(α, 1.0), 0.25), 0.5)
    end
end
