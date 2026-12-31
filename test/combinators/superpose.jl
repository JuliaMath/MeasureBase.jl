using Test

using MeasureBase
using MeasureBase: superpose, weightedmeasure, StdNormal, StdUniform, StdExponential
using MeasureBase: StdLogistic, Counting, GenContext, MeasureJoin, LebesgueBase, Lebesgue
using MeasureBase: productmeasure, pushfwd, mintegrate_exp, mbind, logdensities, static
using Distributions: Distributions, Poisson, Binomial, MvNormal, Dirichlet, Normal
using Distributions: TDist, Beta, LKJ, VonMisesFisher, DiscreteNonParametric, pdf, logpdf
using StaticArrays: SVector, SOneTo
using AffineMaps: Mul, MulAdd
using ChangesOfVariables: ChangesOfVariables
using IntervalSets: (..)
using InverseFunctions: InverseFunctions, setinverse
using LinearAlgebra: Diagonal, I
using LogExpFunctions: logsumexp
using MeasureBase.HeterogeneousComputing: AbstractComputeUnit
using FillArrays: Fill
using JLArrays: JLArrays, JLArray, JLBackend
using Random: Random, Xoshiro
using StructArrays: StructArray
import Pkg
import ForwardDiff
import Zygote
@isdefined(TEST_MOONCAKE) ||
    (const TEST_MOONCAKE = haskey(Pkg.project().dependencies, "Mooncake"))
@static if TEST_MOONCAKE
    import Mooncake
end
import Enzyme

include(joinpath(@__DIR__, "..", "testutils.jl"))

struct _ZeroBasedVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_ZeroBasedVector) = size(v.data)
Base.axes(v::_ZeroBasedVector) = (0:length(v.data)-1,)
Base.IndexStyle(::Type{<:_ZeroBasedVector}) = IndexCartesian()
Base.getindex(v::_ZeroBasedVector, i::Int) = v.data[i + 1]
Base.setindex!(v::_ZeroBasedVector, x, i::Int) = (v.data[i + 1] = x)
Base.BroadcastStyle(::Type{<:_ZeroBasedVector}) = Broadcast.ArrayStyle{_ZeroBasedVector}()
function Base.similar(
    bc::Broadcast.Broadcasted{Broadcast.ArrayStyle{_ZeroBasedVector}},
    ::Type{S},
) where {S}
    _ZeroBasedVector(Vector{S}(undef, length(first(axes(bc)))))
end
function Base.similar(
    v::_ZeroBasedVector,
    ::Type{S},
    dims::Tuple{AbstractUnitRange,Vararg{AbstractUnitRange}},
) where {S}
    length(dims) == 1 && first(dims) == first(axes(v)) ||
        return Array{S}(undef, map(length, dims))
    _ZeroBasedVector(Vector{S}(undef, length(v.data)))
end

struct _TiltedDist <: Distributions.ContinuousUnivariateDistribution
    slope::Float64
end
struct _TiltedScalarRoot <: AbstractMeasure
    slope::Float64
end
MeasureBase.basemeasure(r::_TiltedScalarRoot) = r
MeasureBase.insupportof(::_TiltedScalarRoot, ::Real) = true
MeasureBase._root_kind(::_TiltedScalarRoot) = MeasureBase._ContinuousRoot()
MeasureBase._lebesgue_logd(r::_TiltedScalarRoot, x) = r.slope * x
MeasureBase.rootmeasure(m::MeasureBase.AsMeasure{_TiltedDist}) =
    _TiltedScalarRoot(m.obj.slope)
Distributions.insupport(::_TiltedDist, x::Real) = isfinite(x)
Distributions.logpdf(::_TiltedDist, x::Real) = -x^2 / 2

struct _OpaqueDist <: Distributions.ContinuousUnivariateDistribution end
MeasureBase.rootmeasure(::MeasureBase.AsMeasure{_OpaqueDist}) =
    MeasureBase.OpaqueRoot(:custom_circle, ())
Distributions.insupport(::_OpaqueDist, x::Real) = isfinite(x)
Distributions.logpdf(::_OpaqueDist, ::Real) = 0.0

struct _ScaleVec <: Function
    s::Float64
end
(f::_ScaleVec)(x) = f.s .* x
InverseFunctions.inverse(f::_ScaleVec) = _ScaleVec(inv(f.s))
ChangesOfVariables.with_logabsdet_jacobian(f::_ScaleVec, x) =
    (f.s .* x, length(x) * log(abs(f.s)))

struct _BoxedNormal <: AbstractMeasure
    s::Base.RefValue{Any}
end
MeasureBase.basemeasure(::_BoxedNormal) = LebesgueBase()
MeasureBase.insupportof(::_BoxedNormal, x::Real) = isfinite(x)
MeasureBase.mspace_flatsize(::Type{_BoxedNormal}) = ()
MeasureBase._ref_descriptor(::Type{_BoxedNormal}) = MeasureBase._UnitLebesgueRef{0,true}()
MeasureBase.logdensity_def(m::_BoxedNormal, x) = -m.s[] * x^2

# Like a measure defined in another package, without a reference descriptor.
# Counts how often its base measure is built, which finding its root does too:
const _BASES_BUILT = Ref(0)
struct _DownstreamNormal <: AbstractMeasure
    s::Float64
end
MeasureBase.basemeasure(::_DownstreamNormal) = (_BASES_BUILT[] += 1; LebesgueBase())
MeasureBase.insupportof(::_DownstreamNormal, x::Real) = isfinite(x)
MeasureBase.mspace_flatsize(::Type{_DownstreamNormal}) = ()
MeasureBase.logdensity_def(m::_DownstreamNormal, x) = -m.s * x^2

struct _ExplodingLebesgue <: AbstractMeasure end
MeasureBase.basemeasure(::_ExplodingLebesgue) = LebesgueBase()
MeasureBase.insupportof(::_ExplodingLebesgue, x::Real) = isfinite(x)
MeasureBase._ref_descriptor(::Type{_ExplodingLebesgue}) =
    MeasureBase._UnitLebesgueRef{0,true}()
MeasureBase.logdensity_def(::_ExplodingLebesgue, ::Any) =
    error("dominated stratum must not be evaluated")

struct _DeviceSwitchRoot <: AbstractMeasure
    kind::UInt8
end
MeasureBase.basemeasure(m::_DeviceSwitchRoot) = m
MeasureBase._atom_free(m::_DeviceSwitchRoot) = m.kind == 0x00
MeasureBase._root_kind(m::_DeviceSwitchRoot) =
    m.kind == 0x00 ? MeasureBase._ContinuousRoot() : MeasureBase._AtomicRoot()
MeasureBase._pushfwd_root(m::_DeviceSwitchRoot) =
    m.kind == 0x00 ? static(false) : static(true)

struct _DevicePickVector{U,M<:AbstractVector{Bool},A,B} <: AbstractVector{U}
    mask::M
    a::A
    b::B
end
_DevicePickVector(mask::AbstractVector{Bool}, a::A, b::B) where {A,B} =
    _DevicePickVector{Union{A,B},typeof(mask),A,B}(mask, a, b)
Base.size(v::_DevicePickVector) = size(v.mask)
Base.IndexStyle(::Type{<:_DevicePickVector}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(v::_DevicePickVector, i::Int) =
    v.mask[i] ? v.a : v.b
MeasureBase.HeterogeneousComputing.get_compute_unit(v::_DevicePickVector) =
    MeasureBase.HeterogeneousComputing.get_compute_unit(v.mask)
MeasureBase.Adapt.adapt_structure(to, v::_DevicePickVector) =
    _DevicePickVector(
        MeasureBase.Adapt.adapt(to, v.mask),
        MeasureBase.Adapt.adapt(to, v.a),
        MeasureBase.Adapt.adapt(to, v.b),
    )
Base.BroadcastStyle(::Type{<:_DevicePickVector{<:Any,M}}) where {M} =
    Base.BroadcastStyle(M)

struct _MixedSupportMixture <: Distributions.AbstractMixtureModel{
    Distributions.Univariate,
    Distributions.Continuous,
    Distributions.UnivariateDistribution,
}
    cs::Vector{Distributions.UnivariateDistribution}
    ps::Vector{Float64}
end
Distributions.components(d::_MixedSupportMixture) = d.cs
Distributions.probs(d::_MixedSupportMixture) = d.ps

function _all_perms(v::Vector{T}) where {T}
    length(v) <= 1 && return [copy(v)]
    out = Vector{T}[]
    for i in eachindex(v)
        rest = vcat(v[1:i-1], v[i+1:end])
        for p in _all_perms(rest)
            push!(out, pushfirst!(p, v[i]))
        end
    end
    out
end

struct _MassProbeAtom <: AbstractMeasure
    atom::Int
    calls::Base.RefValue{Int}
end
MeasureBase.massof(m::_MassProbeAtom) = (m.calls[] += 1; 1)
MeasureBase.rand_impl(ctx::GenContext, m::_MassProbeAtom) = m.atom

struct _EndpointRNG <: Random.AbstractRNG
    u::Float64
end
Random.rand(rng::_EndpointRNG, ::Random.SamplerTrivial{Random.CloseOpen01{Float64}}) = rng.u

@testset "superpose.jl" begin
    μ = Dirac(0)
    ν = Dirac(1)
    μs = μ + ν
    @test μs isa SuperpositionMeasure{<:Tuple{Dirac,Dirac}}
    @test μs == SuperpositionMeasure((μ, ν)) == superpose(μ, ν)
    @test exp(logdensity_def(μs, 0)) == 1.0
    @test basemeasure(μs) == MeasureJoin((μ, ν))
    @test densityof(μs, 0) == 1.0
    @test densityof(μs, 1) == 1.0
    @test densityof(μs, 0.5) == 0

    μs = SuperpositionMeasure([μ, ν])
    @test μs isa SuperpositionMeasure{<:AbstractVector{<:AbstractMeasure}}
    @test exp(logdensity_def(μs, 0)) == 1.0
    @test basemeasure(μs) == MeasureJoin([μ, ν])
    @test densityof(μs, 0) == 1.0
    # Base measures of components count wherever they have mass, not only
    # where the component itself does:
    @test logdensityof(superpose(StdNormal(), StdUniform()), -1.0) ≈ logdensityof(StdNormal(), -1.0)
    @test logdensityof(superpose(StdNormal(), StdUniform()), 0.5) ≈ log(exp(logdensityof(StdNormal(), 0.5)) + 1)

    # Discrete components: bases carry their atoms, densities are relative
    # to the superposition of Lebesgue and counting measures:
    N = StdNormal()
    ld_N(x) = logdensityof(N, x)
    @test logdensityof(superpose(N, StdUniform()), 1.5) ≈ ld_N(1.5)
    sd = N + 0.3 * Dirac(0.0)
    @test logdensityof(sd, 0.0) ≈ log(0.3)
    @test logdensityof(sd, 0.5) ≈ ld_N(0.5)
    @test logdensities(sd, [0.0, 0.5]) ≈ [log(0.3), ld_N(0.5)]
    sc = N + Counting()
    @test logdensityof(sc, 1.0) ≈ 0
    @test logdensityof(sc, 0.5) ≈ ld_N(0.5)
    @test logdensity_rel(Dirac(0.0) + Counting(), Counting(), 0.0) ≈ log(2)
    @test logdensity_rel(Dirac(0.0) + Counting(), Counting(), 1.0) ≈ 0
    @test logdensityof(Dirac(0.0) + Counting(), 0.5) == -Inf
    # Spike and slab with unnormalized weights:
    sm2 = 0.3 * N + 0.5 * Dirac(0.0)
    @test massof(sm2) ≈ 0.8
    @test logdensityof(sm2, 0.0) ≈ log(0.5)
    @test logdensityof(sm2, 1.0) ≈ log(0.3) + ld_N(1.0)
    @test logdensities(sm2, [0.0, 1.0]) ≈ [log(0.5), log(0.3) + ld_N(1.0)]
    draws = [rand(sm2) for _ in 1:10^5]
    @test isapprox(count(iszero, draws) / length(draws), 0.5 / 0.8, atol = 0.01)
    @test isapprox(count(iszero, rand(sm2^(10^5))) / 10^5, 0.5 / 0.8, atol = 0.01)

    @test MeasureBase.insupportof(MeasureBase.TrivialMeasure(), 1.0) == false
    @test logdensity_rel(MeasureBase.TrivialMeasure(), MeasureBase.LebesgueBase(), 1.0) == -Inf

    # Dirac equality is not decidable from types, so no weighted collapse,
    # the equal atoms join to one root:
    μ2 = μ + μ
    @test μ2 isa SuperpositionMeasure
    @test μ2 == superpose(μ, μ)
    @test exp(logdensity_def(μ2, 0)) == 2.0

    # Relative densities of superpositions of equal type don't assume equal
    # components, the oracle is the mass of the atoms:
    let a = superpose((Dirac(0.0), Dirac(0.0))), b = superpose((Dirac(0.0), Dirac(1.0)))
        @test logdensity_rel(a, b, 0.0) ≈ log(2)
        @test logdensity_rel(b, a, 0.0) ≈ -log(2)
        @test logdensity_rel(b, b, 0.0) == 0
        @test logdensity_rel(b, a, 1.0) == Inf
        @test logdensity_rel(a, b, 1.0) == -Inf
    end
    let a = SuperpositionMeasure((2 * StdNormal(), 3 * StdNormal()))
        b = SuperpositionMeasure((StdNormal(), StdNormal()))
        @test logdensity_rel(a, b, 0.3) ≈ log(5 / 2)
    end
    # Deferred support must resolve before combining component ratios.
    let a = mcombine(vcat, StdUniform(), N), x = [2.0, 0.0]
        @test isnan(logdensity_rel(superpose((a, a)), a, x))
        @test logdensity_rel(a + mcombine(vcat, N, N), a, x) == Inf
    end

    # For singleton measure types equal measures combine into weighted measures:
    s2 = StdNormal() + StdNormal()
    @test s2 isa WeightedMeasure
    @test MeasureBase.dynamic(exp(s2.logweight)) ≈ 2
    @test MeasureBase.dynamic(massof(s2)) ≈ 2 && !isnormalized(s2)
    @test basemeasure(s2) == StdNormal()
end

@testset "random variates of superpositions" begin
    # Draws of the components are promoted to a common type, independent of
    # which components are selected:
    s = superpose(StdNormal(), Dirac(0.0))
    for seed in 1:6
        @test MeasureBase.batched_rand_impl(GenContext{Float32}(Xoshiro(seed)), s, (4,)) isa Vector{Float64}
    end
    @test @inferred(MeasureBase.batched_rand_impl(GenContext{Float32}(Xoshiro(1)), s, (4,))) isa Vector{Float64}
    @test @inferred(rand(Xoshiro(1), s)) isa Float64
    weighted = superpose(0.5 * StdNormal(), 0.5 * Dirac(0.0))
    @test @inferred(rand(Xoshiro(1), weighted)) == rand(Xoshiro(1), s)
    @test rand(superpose(StdNormal(), Dirac(0))^4) isa Vector{Float64}
    @test eltype(rand(superpose(asmeasure(Poisson(2.0)), Dirac(0.5))^4)) == Float64
    for m in (Dirac(2^24 + 1) + Dirac(0.5f0), Dirac(1//3) + Dirac(0.5))
        @test insupportof(m, rand(Xoshiro(1), m))
        draws = rand(Xoshiro(1), m^32)
        @test all(insupportof(m), draws) && length(unique(draws)) == 2
    end
    dctx = GenContext{Float32}(AbstractComputeUnit(JLBackend()))
    @test MeasureBase.batched_rand_impl(dctx, s, (5,)) isa JLArray{Float64}
    large_atom = Dirac(2^24 + 1) + Dirac(0.5f0)
    @test all(insupportof(large_atom), Array(rand(dctx, large_atom^32)))

    reference = rand(Xoshiro(981), (Dirac(11) + Dirac(17))^1024)
    for w in (90f0, -110f0, 710.0, -750.0)
        shifted = superpose(weightedmeasure(w, Dirac(11)), weightedmeasure(w, Dirac(17)))
        @test rand(Xoshiro(981), shifted^1024) == reference
        @test rand(Xoshiro(981), shifted) == rand(Xoshiro(981), Dirac(11) + Dirac(17))
    end
    @test_throws ArgumentError rand(0 * Dirac(1) + 0 * Dirac(2))
    @test_throws ArgumentError rand(Counting() + Dirac(2))

    unused = mcombine(vcat, Dirac(Int64(2)^53 + 1), StdNormal())
    supported = superpose(Dirac([1.0, 2.0]), 0.0 * unused)
    @test all(==([1.0, 2.0]), rand(Xoshiro(42), supported^2))

    # Both uniform grids, [0,1) and (0,1], must skip zero-mass atoms.
    cs = (0.0 * Dirac(1), 1.0 * Dirac(2), 1.0 * Dirac(3), 0.0 * Dirac(4))
    for (u, expected) in ((0.0, 2), (1.0, 3)), components in (cs, collect(cs), AbstractMeasure[cs...])
        m = superpose(components)
        @test rand(_EndpointRNG(u), m) == expected
        @test rand(_EndpointRNG(u), m^2) == [expected, expected]
    end

    calls = Ref(0)
    probed = SuperpositionMeasure([_MassProbeAtom(1, calls), _MassProbeAtom(2, calls)])
    draws = rand(Xoshiro(1701), probed^(4, 32))
    @test size(draws) == (4, 32) && Set(draws) == Set((1, 2))
    @test calls[] == 2
    calls[] = 0
    @test MeasureBase.batched_rand_impl(GenContext{Float64}(Xoshiro(1701)), probed, (4, 32)) == draws
    @test calls[] == 2

    pair = SuperpositionMeasure([weightedmeasure(-1.0, m) for m in (StdNormal(), StdExponential())])
    rng = Xoshiro(738)
    expected = [rand(rng, rand(rng) < 0.5 ? StdNormal() : StdExponential()) for _ in 1:2048]
    @test rand(Xoshiro(738), pair^length(expected)) == expected
    @test allocations_of(rand, Xoshiro(738), pair^length(expected)) < 2 * sizeof(expected)

    # Components are selected by mass, single variates like batches:
    m = superpose(0.3 * StdNormal(), 0.7 * Dirac(2.0))
    X = rand(Xoshiro(1), m^100_000)
    @test count(==(2.0), X) / length(X) ≈ 0.7 atol = 0.01
    x = [rand(Xoshiro(i), m) for i in 1:10_000]
    @test count(==(2.0), x) / length(x) ≈ 0.7 atol = 0.02
    v = rand(Xoshiro(1), superpose(StdNormal()^2, Dirac([0.0, 0.0])))
    @test v isa Vector{Float64} && length(v) == 2
    ragged = Dirac([1.0]) + Dirac([2.0, 3.0])
    @test insupportof(ragged, rand(Xoshiro(1), ragged))
    R = rand(Xoshiro(1), ragged^(4, 8))
    @test size(R) == (4, 8) && all(insupportof(ragged), R) && length(unique(R)) == 2
end

@testset "roots of superpositions" begin
    pdfsum(ds, x) = log(sum(d -> pdf(d, x), ds))

    # Components with equal roots have the sum of their densities, in all
    # representations of the superposition:
    ds = (MvNormal([0.0, 1.0], [1.0 0.2; 0.2 1.5]), MvNormal([1.0, -1.0], [2.0 0.0; 0.0 0.5]))
    a, b = map(asmeasure, ds)
    x = [0.3, 0.4]
    for s in (superpose(a, b), a + b, superpose((a, b)), superpose([a, b]))
        @test logdensityof(s, x) ≈ pdfsum(ds, x)
        @test logdensity_rel(s, Lebesgue()^2, x) ≈ pdfsum(ds, x)
    end
    @test logdensityof(superpose(a, b, a), x) ≈ log(2 * pdf(ds[1], x) + pdf(ds[2], x))
    @test logdensityof(0.3 * a + 0.7 * b, x) ≈ log(0.3 * pdf(ds[1], x) + 0.7 * pdf(ds[2], x))
    ℓ_sum(x) = log(exp(logdensityof(StdNormal()^2, x)) + exp(logdensityof(StdExponential()^2, x)))
    @test logdensityof(StdNormal()^2 + StdExponential()^2, x) ≈ ℓ_sum(x)
    @test logdensityof(StdNormal()^static(2) + StdExponential()^static(2), SVector(0.3, 0.4)) ≈ ℓ_sum(x)
    dd = (Dirichlet([1.0, 2.0, 3.0]), Dirichlet([2.0, 2.0, 1.0]))
    @test logdensityof(asmeasure(dd[1]) + asmeasure(dd[2]), [0.2, 0.3, 0.5]) ≈ pdfsum(dd, [0.2, 0.3, 0.5])
    P2, P3 = asmeasure(Poisson(2.0))^2, asmeasure(Poisson(3.0))^2
    @test logdensityof(P2 + P3, [1, 2]) ≈ log(prod(pdf.(Poisson(2.0), [1, 2])) + prod(pdf.(Poisson(3.0), [1, 2])))

    # Mutually singular roots join to their sum, a point mass added to a
    # continuous measure has the weight of the atom at the atom:
    s = StdNormal() + 0.3 * Dirac(0.0)
    J = rootmeasure(s)
    @test J == MeasureJoin((LebesgueBase(), Dirac(0.0)))
    @test logdensityof(s, 0.0) ≈ log(0.3)
    @test logdensityof(s, 0.5) ≈ logpdf(Normal(), 0.5)
    @test logdensity_rel(J, Lebesgue(), 0.5) == 0 && logdensity_rel(J, Lebesgue(), 0.0) == Inf
    @test logdensity_rel(Lebesgue(), J, 0.0) == -Inf && logdensity_rel(Dirac(0.0), J, 0.0) == 0
    @test logdensity_rel(s, J, 0.0) ≈ log(0.3)

    # Joins relate to joins and to other superpositions:
    s2 = StdNormal() + Dirac(0.0) + Dirac(1.0)
    J2 = rootmeasure(s2)
    @test logdensity_rel(J, J2, 0.0) == 0 && logdensity_rel(J, J2, 1.0) == -Inf && logdensity_rel(J2, J, 1.0) == Inf
    @test logdensity_rel(J, J2, 0.5) == 0
    @test logdensity_rel(s, s2, 0.0) ≈ log(0.3)
    @test logdensity_rel(s, s2, 0.5) ≈ 0 atol = 1e-15
    @test logdensity_rel(s2, s, 1.0) == Inf

    # Roots of identical singleton types are the root itself:
    @test rootmeasure(StdNormal() + StdExponential()) === LebesgueBase()
    @test rootmeasure(superpose([StdNormal(), 2 * StdNormal()])) === LebesgueBase()
    @test logdensityof(superpose([StdNormal(), 2 * StdNormal()]), 0.3) ≈ log(3) + logpdf(Normal(), 0.3)

    # Joins of arrays of roots record whether all roots are equal:
    @test MeasureJoin([Dirac(0.0), Dirac(0.0)]).equal_roots
    @test !MeasureJoin([Dirac(0.0), Dirac(1.0)]).equal_roots
    let s = superpose([Dirac(0.0), 0.5 * Dirac(1.0), 0.25 * Dirac(0.0)])
        @test logdensityof(s, 0.0) ≈ log(1.25) && logdensityof(s, 1.0) ≈ log(0.5) && logdensityof(s, 0.5) == -Inf
    end
    @test logdensityof(superpose([Dirac(0.0), 2 * Dirac(0.0)]), 0.0) ≈ log(3)

    # Mixture models convert to superpositions with the pdf of the mixture:
    mix = Distributions.MixtureModel(
        [
            MvNormal([0.0, 0.0], [1.0 0.0; 0.0 1.0]),
            MvNormal([1.0, 1.0], [2.0 0.0; 0.0 2.0]),
        ],
        [0.4, 0.6],
    )
    @test logdensityof(asmeasure(mix), x) ≈ logpdf(mix, x)
end

@testset "compatible reference reductions" begin
    for T in (Float16, Float32, Float64, BigFloat)
        s_emp = SuperpositionMeasure(WeightedMeasure{T,StdNormal}[])
        v_emp = logdensityof(s_emp, zero(T))
        @test v_emp isa T && v_emp == T(-Inf)
        s_zero = SuperpositionMeasure([
            weightedmeasure(T(-Inf), StdNormal()),
            weightedmeasure(T(-Inf), StdNormal()),
        ])
        v_zero = logdensityof(s_zero, zero(T))
        @test v_zero isa T && v_zero == T(-Inf)
        s_inf = SuperpositionMeasure((
            weightedmeasure(T(Inf), Dirac(zero(T))),
            weightedmeasure(zero(T), Dirac(zero(T))),
        ))
        v_inf = logdensityof(s_inf, zero(T))
        @test v_inf isa T && v_inf == T(Inf)
        @test isnan(logdensityof(StdNormal() + StdLogistic(), T(NaN)))
    end

    # Near-maximum accuracy and extreme log-weights without underflow or NaN:
    let s = SuperpositionMeasure((
            weightedmeasure(0.0, Dirac(0.0)),
            weightedmeasure(-45.0, Dirac(0.0)),
        ))
        expected = Float64(log(big(1) + exp(big(-45))))
        @test isapprox(logdensityof(s, 0.0), expected; rtol = 2eps(Float64))
    end
    let s = SuperpositionMeasure([
            weightedmeasure(-10_000.0, Dirac(0.0)),
            weightedmeasure(-10_001.0, Dirac(0.0)),
        ])
        @test logdensityof(s, 0.0) ≈ -10_000.0 + log1p(exp(-1.0))
    end

    # Empty and named superpositions:
    @test logdensityof(SuperpositionMeasure(()), 0.5) === -Inf
    @test logdensityof(SuperpositionMeasure(Union{}[]), 0.5) === -Inf
    @test logdensity_rel(SuperpositionMeasure(()), StdNormal(), 0.5) === -Inf
    @test logdensity_rel(SuperpositionMeasure(Dirac{Float64}[]), StdNormal(), 0.5) === -Inf
    @test logdensityof(SuperpositionMeasure((SuperpositionMeasure(()), StdNormal())), 0.5) ≈
        logpdf(Normal(), 0.5)
    s_emp2 = SuperpositionMeasure((SuperpositionMeasure(()), StdNormal()^2))
    @test logdensityof(s_emp2, [0.1, 0.2]) ≈ logdensityof(StdNormal()^2, [0.1, 0.2])
    s_nt = superpose((a = 0.4 * StdNormal(), b = 0.6 * StdLogistic()))
    @test @inferred(logdensityof(s_nt, 0.3)) ≈ logsumexp((
        log(0.4) + logdensityof(StdNormal(), 0.3),
        log(0.6) + logdensityof(StdLogistic(), 0.3),
    ))
    @test @inferred(logdensities(s_nt, [-0.2, 0.3])) ≈
        [logdensityof(s_nt, -0.2), logdensityof(s_nt, 0.3)]

    # 100-component mixtures evaluate with zero heap allocations:
    rng = Xoshiro(2026)
    ws = rand(rng, 100)
    ws ./= sum(ws)
    mus = randn(rng, 100)
    sigs = 0.5 .+ rand(rng, 100)
    gmm_cs = [
        weightedmeasure(log(ws[i]), asmeasure(Normal(mus[i], sigs[i]))) for i in 1:100
    ]
    gmm100 = superpose(gmm_cs)
    x0 = 0.37
    ref100 = logsumexp(log(ws[i]) + logpdf(Normal(mus[i], sigs[i]), x0) for i in 1:100)
    @test @inferred(logdensityof(gmm100, x0)) ≈ ref100
    @test allocations_of(logdensityof, gmm100, x0) == 0

    atoms100 = [weightedmeasure(log(ws[i]), Dirac(Float64(i))) for i in 1:100]
    emp100 = superpose(atoms100)
    @test @inferred(logdensityof(emp100, 42.0)) ≈ log(ws[42])
    @test logdensityof(emp100, 42.5) === -Inf
    @test allocations_of(logdensityof, emp100, 42.0) == 0

    # Mutating a component array remains consistent because no stale root
    # cache is stored on `SuperpositionMeasure`:
    mut_cs = [0.5 * Dirac(1.0), 0.5 * Dirac(2.0)]
    mut_s = SuperpositionMeasure(mut_cs)
    @test logdensityof(mut_s, 2.0) ≈ log(0.5)
    mut_cs[2] = 0.5 * Dirac(3.0)
    @test logdensityof(mut_s, 2.0) === -Inf
    @test logdensityof(mut_s, 3.0) ≈ log(0.5)

    mv1 = 0.4 * pushfwd(
        MulAdd(Diagonal(SVector(1.5, 0.5)), SVector(0.2, -0.3)),
        StdNormal()^static(2),
    )
    mv2 = 0.6 * pushfwd(
        MulAdd(Diagonal(SVector(0.8, 1.2)), SVector(-0.5, 0.4)),
        StdNormal()^static(2),
    )
    mv_mix = mv1 + mv2
    xv = SVector(0.1, -0.2)
    @test @inferred(logdensityof(mv_mix, xv)) ≈
        logsumexp((logdensityof(mv1, xv), logdensityof(mv2, xv)))
    @test allocations_of(logdensityof, mv_mix, xv) == 0

    # Incompatible simplex or manifold dimensions must throw ArgumentError:
    @test_throws ArgumentError logdensityof(
        Lebesgue(MeasureBase.StdSimplex(2)) + Lebesgue(MeasureBase.StdSimplex(3)),
        [0.4, 0.6],
    )
    @test_throws ArgumentError logdensities(
        Lebesgue(MeasureBase.StdSimplex(2)) + Lebesgue(MeasureBase.StdSimplex(3)),
        [0.4 0.2; 0.6 0.8],
    )
    @test_throws ArgumentError logdensityof(
        asmeasure(Dirichlet([1.0, 2.0])) + Lebesgue(MeasureBase.StdSimplex(99)),
        [0.4, 0.6],
    )
    @test_throws ArgumentError logdensityof(
        asmeasure(LKJ(2, 1.0)) + asmeasure(LKJ(3, 1.0)),
        Matrix(1.0I, 2, 2),
    )
    @test_throws ArgumentError logdensityof(
        asmeasure(VonMisesFisher([1.0, 0.0], 1.0)) +
            asmeasure(VonMisesFisher([1.0, 0.0, 0.0], 1.0)),
        [1.0, 0.0],
    )
    let l1 = 0.4 * asmeasure(LKJ(3, 1.5)), l2 = 0.6 * asmeasure(LKJ(3, 2.5))
        R = [1.0 0.2 -0.1; 0.2 1.0 0.3; -0.1 0.3 1.0]
        @test logdensityof(l1 + l2, R) ≈
            logsumexp((logdensityof(l1, R), logdensityof(l2, R)))
    end

    # Wrapped Distributions with atoms, non-integer supports or custom roots:
    let cm = Distributions.MixtureModel(
            [Distributions.censored(Normal(), 0.0, 1.0), Normal()],
            [0.5, 0.5],
        )
        s_cm = 0.5 * Dirac(0.0) + 0.5 * asmeasure(cm)
        w0 = 0.5 + 0.25 * Distributions.cdf(Normal(), 0.0)
        @test logdensityof(s_cm, 0.0) ≈ log(w0)
        @test logdensityof(s_cm, 0.4) ≈ log(0.5) + logpdf(Normal(), 0.4)
    end
    let d_tr = Distributions.truncated(
            DiscreteNonParametric([0.5, 1.5, 2.5], [0.2, 0.3, 0.5]),
            0.0,
            2.0,
        )
        s_tr = asmeasure(d_tr) + StdNormal()
        @test logdensityof(s_tr, 0.5) ≈ log(0.4)
        @test logdensityof(s_tr, 1.0) ≈ logpdf(Normal(), 1.0)
        @test logdensityof(s_tr, 2.5) ≈ logpdf(Normal(), 2.5)
    end
    let s_af = asmeasure(1 + 2 * Poisson(2.0)) + StdNormal()
        @test logdensityof(s_af, 5.0) ≈ logpdf(Poisson(2.0), 2)
        @test logdensityof(s_af, 2.0) ≈ logpdf(Normal(), 2.0)
    end
    @test logdensityof(asmeasure(0.25 + 0.5 * Poisson(2.0)) + StdNormal(), 1.25) ≈
        logpdf(Poisson(2.0), 2)
    @test logdensityof(asmeasure(0.25 + 0.5 * Poisson(2.0)) + StdNormal(), 1.0) ≈
        logpdf(Normal(), 1.0)
    let m03 = asmeasure(0.3 * Poisson(2.0))
        atom3 = 0.0 + 0.3 * 3
        @test insupportof(m03, atom3) && !insupportof(m03, 0.9)
        @test insupportof(rootmeasure(m03), atom3) && !insupportof(rootmeasure(m03), 0.9)
        @test logdensity_def(m03, atom3) ≈ logpdf(Poisson(2.0), 3)
        @test logdensity_rel(m03, rootmeasure(m03), atom3) ≈ logpdf(Poisson(2.0), 3)
        @test logdensityof(m03 + StdNormal(), atom3) ≈ logpdf(Poisson(2.0), 3)
        @test logdensity_rel(m03 + StdNormal(), rootmeasure(m03 + StdNormal()), atom3) ≈
            logpdf(Poisson(2.0), 3)
        @test logdensityof(m03 + StdNormal(), 0.9) ≈ logpdf(Normal(), 0.9)
        @test rootmeasure(m03) == rootmeasure(asmeasure(0.3 * Poisson(5.0)))
    end
    let m13 = asmeasure(1.0 + 0.1 * Poisson(2.0)), y13 = 1.0 + 0.1 * 3
        @test logdensity_def(m13, y13) ≈ logpdf(Poisson(2.0), 3)
        @test logdensity_rel(m13, rootmeasure(m13), y13) ≈ logpdf(Poisson(2.0), 3)
        s13 = m13 + StdNormal()
        @test logdensityof(s13, y13) ≈ logdensity_rel(s13, rootmeasure(s13), y13)
        draws = rand(Xoshiro(42), asmeasure(0.1 + 0.3 * Poisson(2.0))^64)
        @test all(y -> insupportof(asmeasure(0.1 + 0.3 * Poisson(2.0)), y), draws)
    end
    let m_tp = asmeasure(Distributions.truncated(0.5 * Poisson(2.0), 0.0, 2.0))
        @test logdensityof(m_tp + StdNormal(), 0.5) ≈ logdensityof(m_tp, 0.5)
        @test logdensityof(m_tp + StdNormal(), 0.25) ≈ logpdf(Normal(), 0.25)
        m_tp_lo = asmeasure(Distributions.truncated(0.5 * Poisson(2.0); lower = 0.5))
        m_tp_hi = asmeasure(Distributions.truncated(0.5 * Poisson(2.0); upper = 2.0))
        @test !insupportof(m_tp_lo, 0.0) && insupportof(m_tp_lo, 0.5)
        @test insupportof(m_tp_hi, 0.0) && !insupportof(m_tp_hi, 2.5)
    end
    let m_tb1 = asmeasure(Distributions.truncated(0.3 * Poisson(2.0), 0.9, 2.0)),
        m_tb2 = asmeasure(Distributions.truncated(1.0 + 0.1 * Poisson(2.0), 1.3, 2.0)),
        m_empty = asmeasure(Distributions.truncated(0.3 * Poisson(2.0), 0.9, 0.9))
        @test sum(exp(logdensityof(m_tb1, 0.3 * k)) for k in 0:15) ≈ 1.0
        @test sum(exp(logdensityof(m_tb2, 1.0 + 0.1 * k)) for k in 0:15) ≈ 1.0
        @test all(y -> insupportof(m_tb1, y) && 0.9 <= y <= 2.0, rand(Xoshiro(7), m_tb1^32))
        @test !insupportof(m_empty, 0.9) && logdensityof(m_empty, 0.9) == -Inf
    end
    let m_cp = asmeasure(Distributions.censored(Poisson(2.0), 0, 3)),
        m_cph = asmeasure(Distributions.censored(Poisson(2.0), 0.5, 2.5)),
        lc0 = log(Distributions.cdf(Poisson(2.0), 0))
        @test logdensityof(m_cp + StdNormal(), 0.0) ≈ lc0
        @test logdensityof(m_cph + StdNormal(), 0.5) ≈ lc0
        @test logdensityof(m_cph + StdNormal(), 1.5) ≈ logpdf(Normal(), 1.5)
    end
    let m_td = asmeasure(Distributions.truncated(Distributions.Dirac(0.5), 0.0, 1.0))
        @test logdensityof(m_td + StdNormal(), 0.5) == 0.0
    end
    let m_cd = asmeasure(
            _MixedSupportMixture(
                Distributions.UnivariateDistribution[Normal(), Poisson(2.0)],
                [0.5, 0.5],
            ),
        )
        @test logdensityof(m_cd, 1.0) ≈ log(0.5) + logpdf(Poisson(2.0), 1)
        @test logdensityof(m_cd, 0.5) ≈ log(0.5) + logpdf(Normal(), 0.5)
    end
    let c01 = Distributions.censored(Normal(), 0.0, 1.0),
        tc = Distributions.truncated(c01, -1.0, 2.0),
        tc1 = Distributions.truncated(c01; lower = -1.0),
        tc2 = Distributions.truncated(c01; upper = 2.0)
        s_tc = 0.5 * Dirac(0.0) + 0.5 * asmeasure(tc)
        @test logdensityof(s_tc, 0.0) ≈ log(0.5 + 0.5 * Distributions.cdf(Normal(), 0.0))
        @test isfinite(logdensityof(asmeasure(tc1), 0.5))
        @test isfinite(logdensityof(asmeasure(tc2), 0.5))
    end
    let ac = 1.0 + 2.0 * Distributions.censored(Normal(), 0.0, 1.0)
        s_ac = 0.5 * Dirac(1.0) + 0.5 * asmeasure(ac)
        @test logdensityof(s_ac, 1.0) ≈ log(0.5 + 0.5 * Distributions.cdf(Normal(), 0.0))
    end
    let m_tilt = asmeasure(_TiltedDist(1.5)), s_tilt = m_tilt + StdNormal()
        @test logdensityof(s_tilt, 0.4) ≈ logdensity_rel(s_tilt, rootmeasure(s_tilt), 0.4)
    end
    @test_throws ArgumentError logdensityof(asmeasure(_OpaqueDist()) + StdNormal(), 0.4)
    let j_emp = MeasureJoin(Dirac{Float64}[])
        @test MeasureBase._all_roots_equal(MeasureJoin(MeasureBase.OpaqueRoot[]))
        @test MeasureBase.unsafe_logdensity_rel(Dirac(0.0), j_emp, 0.0) == Inf
        @test MeasureBase.unsafe_logdensity_rel(j_emp, j_emp, 0.0) == -Inf
    end
    @test MeasureBase._dynamic_float_eltype(typeof(static(0.0))) === Float64
    @test MeasureBase._dynamic_float_eltype(typeof(static(1))) === Float64
    let p_emp = MeasureBase.ProductMeasure(()), pn_emp = MeasureBase.ProductMeasure((;))
        @test insupportof(p_emp, ()) && insupportof(pn_emp, (;))
        @test logdensityof(p_emp, ()) == 0.0 && logdensityof(pn_emp, (;)) == 0.0
        @test logdensity_rel(Dirac(()), p_emp, ()) == 0.0
        @test logdensity_rel(Dirac((;)), pn_emp, (;)) == 0.0
    end
end

# Without reference descriptors the join of the roots may still be known from the
# component types alone, and doesn't have to be constructed:
@testset "superpositions with a common singleton root" begin
    function bases_built(μ, x)
        _BASES_BUILT[] = 0
        logdensityof(μ, x)
        _BASES_BUILT[]
    end
    for K in (1, 2, 10)
        cs = [weightedmeasure(-log(K), _DownstreamNormal(0.5k)) for k in 1:K]
        s = SuperpositionMeasure(cs)
        @test MeasureBase._superpos_plan(typeof(cs)) === MeasureBase._GeneralSuperposition()
        # Only for the densities of the components, not for their roots:
        @test bases_built(s, 0.4) == sum(c -> bases_built(c, 0.4), cs)
        @test bases_built(SuperpositionMeasure(Tuple(cs)), 0.4) == bases_built(s, 0.4)
        for x in (-Inf, -1.0, 0.0, 0.4, 0.4f0, 1, Inf)
            y = logdensityof(s, x)
            @test y ≈ logsumexp([logdensityof(c, x) for c in cs])
            @test y ≈ logdensityof(SuperpositionMeasure(Tuple(cs)), x)
        end
        @test logdensities(s, [0.1, 0.4]) ≈ [logdensityof(s, 0.1), logdensityof(s, 0.4)]
        dref = ForwardDiff.derivative(x -> logsumexp([logdensityof(c, x) for c in cs]), 0.4)
        @test ForwardDiff.derivative(x -> logdensityof(s, x), 0.4) ≈ dref
        @test Zygote.gradient(x -> logdensityof(s, x), 0.4)[1] ≈ dref
    end

    # Root types that carry a value still have to be compared:
    tilted(a, b) = SuperpositionMeasure([asmeasure(_TiltedDist(a)), asmeasure(_TiltedDist(b))])
    @test logdensityof(tilted(1.5, 1.5), 0.4) ≈
        log(2) + logdensityof(asmeasure(_TiltedDist(1.5)), 0.4)
    let s = tilted(1.5, 0.5)
        @test logdensityof(s, 0.4) ≈ logdensity_rel(s, rootmeasure(s), 0.4)
        @test !(logdensityof(s, 0.4) ≈
            logsumexp([logdensityof(c, 0.4) for c in s.components]))
    end
end

@testset "stratified atomic and continuous superpositions" begin
    # Dominated continuous Beta(0.5, 1.0) density (+Inf at 0.0) is masked
    # out symmetrically in both component orders:
    b_sing = asmeasure(Beta(0.5, 1.0))
    for s in (2.0 * Dirac(0.0) + b_sing, b_sing + 2.0 * Dirac(0.0))
        @test @inferred(logdensityof(s, 0.0)) ≈ log(2.0)
        @test @inferred(logdensityof(s, 0.25)) ≈ logpdf(Beta(0.5, 1.0), 0.25)
        @test logdensityof(s, -0.5) === -Inf
    end

    # Zero-weight atoms still contribute to the reference join:
    s_zw = 0.0 * Dirac(0.0) + StdNormal()
    @test logdensityof(s_zw, 0.0) === -Inf
    @test logdensityof(s_zw, 0.5) ≈ logdensityof(StdNormal(), 0.5)

    # Commutativity at an active atom when a continuous component is
    # undefined or unnormalized off its domain:
    p_exp = pushfwd(exp, StdNormal())
    @test logdensityof(Dirac(-1.0) + p_exp, -1.0) == 0.0
    @test logdensityof(p_exp + Dirac(-1.0), -1.0) == 0.0
    u_unnorm = MeasureBase.normalize(mintegrate_exp(x -> -x^2, Lebesgue()))
    @test logdensityof(Dirac(0.0) + u_unnorm, 0.0) == 0.0
    @test logdensityof(u_unnorm + Dirac(0.0), 0.0) == 0.0

    # Zero-DOF powers and array products act as atomic roots for both flat
    # and nested variates:
    s_zero_nested = (StdNormal()^0)^3 + (Dirac(Float64[]))^3
    @test densityof(s_zero_nested, zeros(0, 3)) ≈ 2.0
    @test densityof(s_zero_nested, [Float64[], Float64[], Float64[]]) ≈ 2.0
    p_soneto = MeasureBase.PowerMeasure{StdNormal,Tuple{SOneTo}}(StdNormal(), (SOneTo(0),))
    @test densityof(p_soneto + Dirac(SVector{0,Float64}()), SVector{0,Float64}()) ≈ 2.0
    p_push0 = pushfwd(setinverse(identity, identity), StdNormal()^0; varsize = (0,))
    @test densityof(p_push0 + Dirac(Float64[]), Float64[]) ≈ 2.0
    p_emp_arr = productmeasure(typeof(asmeasure(MvNormal(zeros(2), I(2))))[])
    s_emp_arr = p_emp_arr + Dirac(zeros(2, 0))
    @test logdensityof(s_emp_arr, zeros(2, 0)) ≈ log(2.0)
    @test logdensity_rel(s_emp_arr, rootmeasure(s_emp_arr), zeros(2, 0)) ≈ log(2.0)
    p_0d = productmeasure(fill(StdNormal()^0))
    @test logdensityof(p_0d + Dirac(fill(Float64[])), fill(Float64[])) ≈ log(2.0)
    @test_throws ArgumentError logdensityof(StdNormal()^2 + Dirac([0.0, 0.0]), (0.0, 0.0))

    # 100 Gaussians and one Dirac atom evaluate without heap allocations:
    rng = Xoshiro(77)
    cs = Vector{Union{
        WeightedMeasure{Float64,MeasureBase.AsMeasure{Normal{Float64}}},
        WeightedMeasure{Float64,Dirac{Float64}},
    }}(undef, 101)
    for i in 1:100
        cs[i] = weightedmeasure(-log(101.0), asmeasure(Normal(randn(rng), 1.0)))
    end
    cs[101] = weightedmeasure(log(0.25), Dirac(0.0))
    s101 = SuperpositionMeasure(cs)
    @test @inferred(logdensityof(s101, 0.0)) ≈ log(0.25)
    @test allocations_of(logdensityof, s101, 0.0) == 0
    @test allocations_of(logdensityof, s101, 0.5) == 0

    # Nested array superpositions inside a stratified superposition do not
    # allocate a MeasureJoin at evaluation time:
    nested_atoms = 0.5 * SuperpositionMeasure([Dirac(Float64(i)) for i in 1:20])
    s_nested = nested_atoms + 0.5 * StdNormal()
    @test logdensityof(s_nested, 7.0) ≈ log(0.5)
    @test logdensityof(s_nested, 0.5) ≈ log(0.5) + logpdf(Normal(), 0.5)
    @test allocations_of(logdensityof, s_nested, 7.0) == 0
end

@testset "stratified product superpositions" begin
    vert = 0.3 * productmeasure((Dirac(0.0), StdNormal()))
    horiz = 0.5 * productmeasure((StdNormal(), Dirac(0.0)))
    vol = 0.2 * productmeasure((StdNormal(), StdNormal()))
    pt = 0.2 * Dirac((0.0, 0.0))

    for perm in _all_perms(AbstractMeasure[vert, horiz, vol])
        sp = SuperpositionMeasure((perm[1], perm[2], perm[3]))
        sp_vec = SuperpositionMeasure(perm)
        @test isnan(logdensityof(sp, (0.0, 0.0)))
        @test isnan(logdensityof(sp_vec, (0.0, 0.0)))
        @test logdensityof(sp, (0.0, 1.2)) ≈ log(0.3) + logdensityof(StdNormal(), 1.2)
        @test logdensityof(sp, (1.2, 0.0)) ≈ log(0.5) + logdensityof(StdNormal(), 1.2)
        @test logdensityof(sp, (0.7, -0.4)) ≈
            log(0.2) + logdensityof(StdNormal(), 0.7) + logdensityof(StdNormal(), -0.4)
    end

    # Adding a point mass at the origin resolves the intersection in every
    # component order, for both tuple and flat-vector variate streams:
    for perm in _all_perms(AbstractMeasure[vert, horiz, vol, pt])
        sp_t = SuperpositionMeasure((perm[1], perm[2], perm[3], perm[4]))
        sp_v = SuperpositionMeasure(perm)
        @test logdensityof(sp_t, (0.0, 0.0)) ≈ log(0.2)
        @test logdensityof(sp_t, [0.0, 0.0]) ≈ log(0.2)
        @test logdensityof(sp_v, (0.0, 0.0)) ≈ log(0.2)
        @test logdensityof(sp_v, [0.0, 0.0]) ≈ log(0.2)
    end
    @test logdensityof(vol + pt, [0.0, 0.0]) ≈ log(0.2)
    @test logdensity_rel(vol + pt, rootmeasure(vol + pt), [0.0, 0.0]) ≈ log(0.2)
    @test insupportof(0.0 * vol + Dirac((0.0, 0.0)), [0.0, 0.0])
    @test logdensityof(Dirac((0.0, 0.0)) + Dirac((1.0, 1.0)), [0.0, 0.0]) == 0.0

    # Zero-weight point mass at the origin resolves the stratum to -Inf:
    s_zero_pt = SuperpositionMeasure((vert, horiz, 0.0 * Dirac((0.0, 0.0))))
    @test logdensityof(s_zero_pt, (0.0, 0.0)) === -Inf

    # Strictly dominated positive-mass strata must not turn a zero-mass
    # incomparable intersection into NaN:
    t_away = truncate(StdNormal(), 1.0 .. 2.0)
    c1_away = productmeasure((Dirac(0.0), t_away))
    c2_away = productmeasure((t_away, Dirac(0.0)))
    for perm in _all_perms(AbstractMeasure[c1_away, c2_away, vol])
        sp_t = SuperpositionMeasure((perm[1], perm[2], perm[3]))
        sp_v = SuperpositionMeasure(perm)
        @test logdensityof(sp_t, (0.0, 0.0)) === -Inf
        @test logdensityof(sp_v, (0.0, 0.0)) === -Inf
        @test logdensity_rel(sp_t, rootmeasure(sp_t), (0.0, 0.0)) === -Inf
    end
    for perm in _all_perms(AbstractMeasure[0.0 * vert, 0.0 * horiz, vol])
        sp_t = SuperpositionMeasure((perm[1], perm[2], perm[3]))
        @test logdensityof(sp_t, (0.0, 0.0)) === -Inf
    end

    # In 3D, a positive-mass plane dominated by a zero-mass line remains
    # -Inf even when an incomparable zero-mass plane is also active:
    plane_xy = productmeasure((Dirac(0.0), StdNormal(), StdNormal()))
    line_z = 0.0 * productmeasure((Dirac(0.0), Dirac(0.0), StdNormal()))
    plane_yz = 0.0 * productmeasure((StdNormal(), StdNormal(), Dirac(0.0)))
    for perm in _all_perms(AbstractMeasure[plane_xy, line_z, plane_yz])
        sp3 = SuperpositionMeasure((perm[1], perm[2], perm[3]))
        @test logdensityof(sp3, (0.0, 0.0, 0.0)) === -Inf
        @test logdensity_rel(sp3, rootmeasure(sp3), (0.0, 0.0, 0.0)) === -Inf
    end

    # NamedTuple product strata:
    nt_v = 0.35 * productmeasure((a = Dirac(0.0), b = StdNormal()))
    nt_h = 0.40 * productmeasure((a = StdNormal(), b = Dirac(0.0)))
    nt_p = 0.25 * Dirac((a = 0.0, b = 0.0))
    s_nt = SuperpositionMeasure((nt_v, nt_h, nt_p))
    x_nt0 = Ref((a = 0.0, b = 0.0))[]
    x_nt1 = Ref((a = 0.0, b = 0.8))[]
    @test @inferred(logdensityof(s_nt, x_nt0)) ≈ log(0.25)
    @test logdensityof(s_nt, [0.0, 0.0]) ≈ log(0.25)
    @test logdensity_rel(s_nt, rootmeasure(s_nt), [0.0, 0.0]) ≈ log(0.25)
    @test @inferred(logdensityof(s_nt, x_nt1)) ≈
        log(0.35) + logdensityof(StdNormal(), 0.8)
    @test allocations_of(logdensityof, s_nt, x_nt1) == 0
end

@testset "batched and device superpositions" begin
    rng = Xoshiro(999)
    X1 = randn(rng, 64)
    X2 = randn(rng, 3, 40)

    t_mix = superpose(0.25 * StdNormal(), 0.75 * asmeasure(TDist(4.0)))
    @test @inferred(logdensities(t_mix, X1)) ≈ [logdensityof(t_mix, x) for x in X1]
    @test isempty(logdensities(t_mix, Float64[]))
    @test logdensities(t_mix, fill(0.4)) ≈ logdensityof(t_mix, 0.4)

    cs20 = [
        weightedmeasure(log(1 / 20), asmeasure(Normal(0.1 * i, 0.5 + 0.05 * i)))
        for i in 1:20
    ]
    v_mix = superpose(cs20)
    @test @inferred(logdensities(v_mix, X1)) ≈ [logdensityof(v_mix, x) for x in X1]
    @test isempty(logdensities(v_mix, Float64[]))
    s_emp_cs = SuperpositionMeasure(typeof(cs20[1])[])
    @test logdensities(s_emp_cs, X1) == fill(-Inf, length(X1))

    # Non-1-based batch axes are preserved through in-place accumulation:
    zb = _ZeroBasedVector([0.1, -0.4, 0.8])
    zb_res = logdensities(v_mix, zb)
    @test axes(zb_res) == axes(zb)
    @test collect(zb_res) ≈ [logdensityof(v_mix, x) for x in zb.data]

    # Heterogeneous and stratified `AbstractMeasure` vectors recover common rank:
    het_mix = superpose(
        AbstractMeasure[0.3 * StdNormal(), 0.7 * pushfwd(MulAdd(2.0, 1.0), StdNormal())],
    )
    @test logdensities(het_mix, X1) ≈ [logdensityof(het_mix, x) for x in X1]
    strat_het = SuperpositionMeasure(AbstractMeasure[0.4 * StdNormal(), 0.6 * Dirac(0.0)])
    @test logdensities(strat_het, [0.0, 0.5]) ≈ [log(0.6), log(0.4) + logpdf(Normal(), 0.5)]

    # Non-concrete `Union{Int,Float64}` and `Any` component batch element types:
    m_union = mintegrate_exp(x -> x > 0 ? 0 : -Inf, Lebesgue())
    @test logdensities(superpose([m_union, m_union]), [0.5, -0.5]) ≈ [log(2.0), -Inf]
    s_boxed = superpose([_BoxedNormal(Ref{Any}(1.0)), _BoxedNormal(Ref{Any}(2.0))])
    @test logdensities(s_boxed, [0.2, 0.5]) ≈
        [logdensityof(s_boxed, 0.2), logdensityof(s_boxed, 0.5)]

    mv_cs = [
        weightedmeasure(log(0.4), asmeasure(MvNormal([0.1, -0.2, 0.3], 0.8 * I(3)))),
        weightedmeasure(log(0.6), asmeasure(MvNormal([-0.4, 0.5, -0.1], 1.3 * I(3)))),
    ]
    mv_vmix = superpose(mv_cs)
    @test @inferred(logdensities(mv_vmix, X2)) ≈
        [logdensityof(mv_vmix, collect(col)) for col in eachcol(X2)]
    @test isempty(logdensities(mv_vmix, zeros(3, 0)))

    # Batched host LSE allocates only O(N) buffers, independent of K
    # (allow <= 128 bytes for OS allocator cache-line alignment jitter):
    s_cs5 = superpose([weightedmeasure(-log(5.0), StdNormal()) for _ in 1:5])
    s_cs50 = superpose([weightedmeasure(-log(50.0), StdNormal()) for _ in 1:50])
    x_batch = randn(rng, 128)
    GC.gc()
    alloc_cs5 = minimum(allocations_of(logdensities, s_cs5, x_batch) for _ in 1:3)
    alloc_cs50 = minimum(allocations_of(logdensities, s_cs50, x_batch) for _ in 1:3)
    @test abs(alloc_cs50 - alloc_cs5) <= 128
    @test alloc_cs50 < 4 * sizeof(x_batch)

    # Device batches and device component arrays under `allowscalar(false)`:
    JLArrays.allowscalar(false)
    X1_f32 = Float32.(X1)
    jl_X1 = JLArray(X1_f32)
    t_mix32 = superpose(0.25f0 * StdNormal(), 0.75f0 * StdLogistic())
    @test Array(logdensities(t_mix32, jl_X1)) ≈ logdensities(t_mix32, X1_f32)
    v_mix32 = superpose([
        weightedmeasure(log(0.4f0), asmeasure(Normal(0.0f0, 1.0f0))),
        weightedmeasure(log(0.6f0), asmeasure(Normal(1.0f0, 2.0f0))),
    ])
    @test Array(logdensities(v_mix32, jl_X1)) ≈ logdensities(v_mix32, X1_f32)

    dev_cs = JLArray([asmeasure(Normal(0.0f0, 1.0f0)), asmeasure(Normal(1.0f0, 2.0f0))])
    dev_mix = SuperpositionMeasure(dev_cs)
    @test Array(logdensities(dev_mix, jl_X1)) ≈
        logdensities(SuperpositionMeasure(Array(dev_cs)), X1_f32)
    @test logdensityof(dev_mix, 0.2f0) ≈ logsumexp((
        logpdf(Normal(0.0f0, 1.0f0), 0.2f0),
        logpdf(Normal(1.0f0, 2.0f0), 0.2f0),
    ))
    @test logdensity_rel(dev_mix, Lebesgue(), 0.2f0) ≈ logdensityof(dev_mix, 0.2f0)

    # Nested device atom array and StructArray components under `allowscalar(false)`:
    dev_atoms = SuperpositionMeasure(JLArray([Dirac(0.0f0), Dirac(1.0f0)]))
    s_dev_strat = 0.5f0 * dev_atoms + 0.5f0 * StdNormal()
    @test logdensityof(s_dev_strat, 0.0f0) ≈ log(0.5f0)
    @test logdensityof(s_dev_strat, 0.25f0) ≈
        log(0.5f0) + Float32(logpdf(Normal(), 0.25))
    sa_j = StructArray{WeightedMeasure{Float32,StdNormal}}((
        logweight = JLArray([-1.2f0, -0.35f0]),
        base = Fill(StdNormal(), 2),
    ))
    s_j = SuperpositionMeasure(sa_j)
    @test insupportof(s_j, 0.2f0)
    @test logdensity_rel(s_j, Lebesgue(), 0.2f0) ≈ logdensityof(s_j, 0.2f0)
    @test logdensity_rel(0.5f0 * s_j, Lebesgue(), 0.2f0) ≈
        log(0.5f0) + logdensityof(s_j, 0.2f0)
    s_jd = 0.5f0 * s_j + 0.5f0 * Dirac(0.0f0)
    @test logdensityof(s_jd, 0.25f0) ≈ log(0.5f0) + logdensityof(s_j, 0.25f0)
    @test logdensity_rel(s_jd, rootmeasure(s_jd), 0.25f0) ≈ logdensityof(s_jd, 0.25f0)
    @test logdensityof(pushfwd(exp, s_j), 1.5f0) ≈
        logdensityof(s_j, log(1.5f0)) - log(1.5f0)
    @test logdensity_rel(
        mintegrate_exp(x -> -x^2, rootmeasure(dev_atoms)),
        StdNormal(),
        0.0f0,
    ) == Inf32
    @test insupportof(Dirac((0.0f0, 0.0f0)), JLArray([0.0f0, 0.0f0]))
    @test !insupportof(Dirac((0.0f0, 0.0f0)), JLArray([0.5f0, 0.0f0]))
    @test logdensityof(Dirac((0.0f0, 0.0f0)), JLArray([0.0f0, 0.0f0])) == 0.0f0
    @test logdensityof(Dirac((0.0f0, 0.0f0)), JLArray([0.5f0, 0.0f0])) == -Inf32
    let z_line = 0.0 * productmeasure((Dirac(0.0), Dirac(0.0), StdNormal())),
        xy_plane = 0.0 * productmeasure((StdNormal(), StdNormal(), Dirac(0.0))),
        vol_exp = productmeasure((_ExplodingLebesgue(), StdNormal(), StdNormal()))
        @test logdensityof(z_line + xy_plane + vol_exp, (0.0, 0.0, 0.0)) == -Inf
        @test MeasureBase._device_unattained_product_lse(
            [z_line, xy_plane, vol_exp],
            UInt64[7, 9, 1],
            (0.0, 0.0, 0.0),
        ) == -Inf
    end

    # Array-variate superposition mixing a device kernel with a host-slice
    # fallback component falls back cleanly without scalar indexing:
    c_dev = StdNormal()^2
    c_host = pushfwd(_ScaleVec(2.0), StdNormal()^2; varsize = (2,))
    X2_host = randn(rng, 2, 5)
    @test Array(logdensities(c_dev + c_host, JLArray(X2_host))) ≈
        logdensities(c_dev + c_host, X2_host)
    @test Array(logdensities(superpose([c_dev, c_host]), JLArray(X2_host))) ≈
        logdensities(superpose([c_dev, c_host]), X2_host)
end

@testset "mixture automatic differentiation" begin
    xs = [-0.8, 0.1, 1.4]
    function mix_obj(θ)
        cs = [
            weightedmeasure(θ[i], asmeasure(Normal(θ[i + 3], exp(θ[i + 6]))))
            for i in 1:3
        ]
        sum(logdensities(superpose(cs), xs))
    end
    function mix_obj_point(θ)
        cs = [
            weightedmeasure(θ[i], asmeasure(Normal(θ[i + 3], exp(θ[i + 6]))))
            for i in 1:3
        ]
        s = superpose(cs)
        sum(x -> logdensityof(s, x), xs)
    end
    function mix_ref(θ)
        sum(xs) do x
            logsumexp([
                θ[i] + logpdf(Normal(θ[i + 3], exp(θ[i + 6])), x) for i in 1:3
            ])
        end
    end

    @static if TEST_MOONCAKE
        mc_grad(f, z) =
            Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(f, z), f, z)[2][2]
    end
    enz_grad(f, z) = only(Enzyme.gradient(Enzyme.Reverse, Enzyme.Const(f), z))

    θ0 = [-0.5, -1.2, -0.8, -1.0, 0.3, 1.8, -0.2, 0.1, 0.4]
    g_ref = ForwardDiff.gradient(mix_ref, θ0)
    for f in (mix_obj, mix_obj_point)
        @test ForwardDiff.gradient(f, θ0) ≈ g_ref
        @test Zygote.gradient(f, θ0)[1] ≈ g_ref
        @static if TEST_MOONCAKE
            @test mc_grad(f, θ0) ≈ g_ref
        end
        @test enz_grad(f, θ0) ≈ g_ref
    end

    # Mixed constant and active components in both orders, and `AbstractMeasure` vectors:
    for order_first in (true, false)
        function mixed_active(θ)
            c_act = weightedmeasure(θ[1], asmeasure(Normal(θ[2], 1.2)))
            c_cst = 0.3 * StdNormal()
            cs = order_first ? [c_act, c_cst] : [c_cst, c_act]
            sum(logdensities(superpose(cs), xs))
        end
        mixed_ref(θ) = sum(xs) do x
            logsumexp((θ[1] + logpdf(Normal(θ[2], 1.2), x), log(0.3) + logpdf(Normal(), x)))
        end
        p0 = [-0.4, 0.6]
        g_m = ForwardDiff.gradient(mixed_ref, p0)
        @test ForwardDiff.gradient(mixed_active, p0) ≈ g_m
        @test Zygote.gradient(mixed_active, p0)[1] ≈ g_m
        @static if TEST_MOONCAKE
            @test mc_grad(mixed_active, p0) ≈ g_m
        end
        @test enz_grad(mixed_active, p0) ≈ g_m
    end
    function het_param_obj(θ)
        cs = AbstractMeasure[
            weightedmeasure(θ[1], StdNormal()),
            weightedmeasure(θ[2], StdLogistic()),
        ]
        sum(logdensities(SuperpositionMeasure(cs), xs))
    end
    p_het = [-0.3, 0.5]
    g_het = ForwardDiff.gradient(het_param_obj, p_het)
    @test Zygote.gradient(het_param_obj, p_het)[1] ≈ g_het
    @static if TEST_MOONCAKE
        @test mc_grad(het_param_obj, p_het) ≈ g_het
    end
    function het_point_obj(θ)
        s = SuperpositionMeasure(AbstractMeasure[
            weightedmeasure(θ[1], StdNormal()),
            weightedmeasure(θ[2], StdLogistic()),
        ])
        sum(x -> logdensityof(s, x), xs)
    end
    # On 32-bit x86, Enzyme cannot prove types for active 8-byte Float64
    # payloads boxed into 4-byte abstract pointer slots or 4-byte-aligned
    # composite closures/broadcasts (`DiffeGradientUtils.cpp:953`):
    @static if Sys.WORD_SIZE == 64
        @test enz_grad(het_param_obj, p_het) ≈ g_het
        @test enz_grad(het_point_obj, p_het) ≈ g_het
    end

    # 4-tuple tree reduction, tied scores with Hessian, and out-of-support batch entries:
    function tuple4_obj(θ)
        s = SuperpositionMeasure((
            weightedmeasure(θ[1], StdNormal()),
            weightedmeasure(θ[2], StdLogistic()),
            weightedmeasure(θ[3], asmeasure(Normal(0.5, 1.2))),
            weightedmeasure(θ[4], StdUniform()),
        ))
        sum(logdensities(s, [-0.5, 0.4, 1.5]))
    end
    for p4 in ([-0.2, -0.2, -0.2, -0.2], [0.1, -0.4, 0.3, -0.7])
        g4 = ForwardDiff.gradient(tuple4_obj, p4)
        @test Zygote.gradient(tuple4_obj, p4)[1] ≈ g4
        @static if TEST_MOONCAKE
            @test mc_grad(tuple4_obj, p4) ≈ g4
        end
        @static if Sys.WORD_SIZE == 64
            @test enz_grad(tuple4_obj, p4) ≈ g4
        end
    end
    tie_fn(w) = logdensityof(
        SuperpositionMeasure((
            weightedmeasure(w[1], StdNormal()),
            weightedmeasure(w[2], StdNormal()),
        )),
        0.2,
    )
    @test ForwardDiff.gradient(tie_fn, [0.0, 0.0]) ≈ [0.5, 0.5]
    @test ForwardDiff.hessian(tie_fn, [0.0, 0.0]) ≈ [0.25 -0.25; -0.25 0.25]

    # Observation gradients across all four AD backends:
    obs_fn(X) = sum(logdensities(
        superpose([0.3 * StdNormal(), 0.7 * pushfwd(MulAdd(2.0, 1.0), StdNormal())]),
        X,
    ))
    g_x = ForwardDiff.gradient(obs_fn, xs)
    @test Zygote.gradient(obs_fn, xs)[1] ≈ g_x
    @static if TEST_MOONCAKE
        @test mc_grad(obs_fn, xs) ≈ g_x
    end
    @static if Sys.WORD_SIZE == 64
        @test enz_grad(obs_fn, xs) ≈ g_x
    end

    # Dominated singular Beta(α, 1) density at an atom has zero α derivative
    # in both component orders across all four AD backends:
    f_atom_first(α) = logdensityof(2.0 * Dirac(0.0) + asmeasure(Beta(α[1], 1.0)), 0.0)
    f_beta_first(α) = logdensityof(asmeasure(Beta(α[1], 1.0)) + 2.0 * Dirac(0.0), 0.0)
    for f in (f_atom_first, f_beta_first)
        @test ForwardDiff.gradient(f, [0.5]) == [0.0]
        zg = Zygote.gradient(f, [0.5])[1]
        @test zg === nothing || zg == [0.0]
        @static if TEST_MOONCAKE
            @test mc_grad(f, [0.5]) == [0.0]
        end
        @static if Sys.WORD_SIZE == 64
            @test enz_grad(f, [0.5]) == [0.0]
        end
    end
    f_slab(α) = logdensityof(asmeasure(Beta(α[1], 1.0)) + 2.0 * Dirac(0.0), 0.25)
    g_slab = [ForwardDiff.derivative(a -> logpdf(Beta(a, 1.0), 0.25), 0.5)]
    @test ForwardDiff.gradient(f_slab, [0.5]) ≈ g_slab
    @test Zygote.gradient(f_slab, [0.5])[1] ≈ g_slab
    @static if TEST_MOONCAKE
        @test mc_grad(f_slab, [0.5]) ≈ g_slab
    end
    @static if Sys.WORD_SIZE == 64
        @test enz_grad(f_slab, [0.5]) ≈ g_slab
    end

    # Stratified product superposition AD at and away from the origin atom:
    fp_origin(α) = logdensityof(
        productmeasure((Dirac(0.0), asmeasure(Beta(α[1], 1.0)))) + 2.0 * Dirac((0.0, 0.0)),
        (0.0, 0.0),
    )
    fp_line(α) = logdensityof(
        productmeasure((Dirac(0.0), asmeasure(Beta(α[1], 1.0)))) + 2.0 * Dirac((0.0, 0.0)),
        (0.0, 0.25),
    )
    @test ForwardDiff.gradient(fp_origin, [0.5]) == [0.0]
    @static if TEST_MOONCAKE
        @test mc_grad(fp_origin, [0.5]) == [0.0]
    end
    @test ForwardDiff.gradient(fp_line, [0.5]) ≈ g_slab
    @test Zygote.gradient(fp_line, [0.5])[1] ≈ g_slab
    @static if TEST_MOONCAKE
        @test mc_grad(fp_line, [0.5]) ≈ g_slab
    end
    @static if Sys.WORD_SIZE == 64
        @test enz_grad(fp_origin, [0.5]) == [0.0]
        @test enz_grad(fp_line, [0.5]) ≈ g_slab
    end
end

@testset "reference planning and device edge cases" begin
    # Empty, singleton, and NamedTuple superpositions and joins:
    @test MeasureBase._measure_join(()) === MeasureBase.TrivialMeasure()
    @test MeasureBase._max_logd((r, x) -> 0.0, (), 0.5) === -Inf
    @test MeasureBase._lse_tuple((1.25,)) === 1.25
    s_empty = SuperpositionMeasure(())
    s_nt_empty = SuperpositionMeasure(NamedTuple())
    s_nt_pair = SuperpositionMeasure((a = 0.4 * StdNormal(), b = 0.6 * StdLogistic()))
    @test MeasureBase.mspace_ndims(typeof(s_empty)) isa MeasureBase.NoMSpaceElementSize
    @test MeasureBase.mspace_ndims(typeof(s_nt_empty)) isa MeasureBase.NoMSpaceElementSize
    @test MeasureBase.stream_ndims(typeof(s_nt_empty)) isa MeasureBase.NoMSpaceElementSize
    @test MeasureBase.mspace_flatsize(typeof(s_nt_empty)) isa MeasureBase.NoMSpaceElementSize
    @test MeasureBase.mspace_ndims(typeof(s_nt_pair)) === 0
    @test logdensity_rel(s_empty, StdNormal(), 0.5) === -Inf
    @test MeasureBase.unsafe_logdensityof(s_nt_pair, 0.2) ≈ logdensityof(s_nt_pair, 0.2)

    s_one = SuperpositionMeasure((0.5 * StdNormal(),))
    @test logdensityof(s_one, 0.3) ≈ log(0.5) + logdensityof(StdNormal(), 0.3)
    @test logdensities(s_one, [0.1, 0.3]) ≈ [logdensityof(s_one, 0.1), logdensityof(s_one, 0.3)]

    # Nested NamedTuple superposition and TrivialMeasure / 3-way _combine_ref rules:
    s_nested_nt = SuperpositionMeasure((s_nt_pair, 0.5 * StdUniform()))
    @test logdensityof(s_nested_nt, 0.3) ≈
        logsumexp((logdensityof(s_nt_pair, 0.3), log(0.5)))
    @test logdensityof(s_nt_pair + 0.5 * StdUniform(), 0.3) ≈ logdensityof(s_nested_nt, 0.3)
    @test logdensityof(0.5 * StdUniform() + s_nt_pair, 0.3) ≈ logdensityof(s_nested_nt, 0.3)
    @test logdensityof(s_nt_pair + s_nt_pair, 0.3) ≈ log(2.0) + logdensityof(s_nt_pair, 0.3)
    @test logdensityof(SuperpositionMeasure((StdNormal(), s_empty)), 0.4) ≈
        logdensityof(StdNormal(), 0.4)
    @test logdensityof(SuperpositionMeasure((s_empty, s_empty)), 0.4) === -Inf
    @test logdensityof(MeasureBase.TrivialMeasure() + StdNormal(), 0.4) ≈
        logdensityof(StdNormal(), 0.4)
    @test MeasureBase._root_insupport(MeasureBase.TrivialMeasure(), 0.4) == false
    @test MeasureBase._atomic_lebesgue_stratum(MeasureBase._TrivialRef(), s_empty, 0.4) === 0x00
    @test MeasureBase._product_stratum(MeasureBase._TrivialRef(), s_empty, (0.0, 0.0)) === UInt64(0)
    s_3al = 0.2 * Dirac(0.0) + 0.3 * StdNormal() + 0.5 * StdLogistic()
    s_3al_r = SuperpositionMeasure((0.3 * StdNormal(), 0.2 * Dirac(0.0) + 0.5 * StdLogistic()))
    @test logdensityof(s_3al, 0.0) ≈ log(0.2)
    @test logdensityof(s_3al_r, 0.0) ≈ log(0.2)

    # Primitive, combinator, and array-product reference descriptors:
    s_half = 0.5 * MeasureBase.half(StdNormal()) + 0.5 * Dirac(0.0)
    @test logdensityof(s_half, 0.0) ≈ log(0.5)
    @test logdensityof(s_half, 0.4) ≈ log(0.5) + logdensityof(MeasureBase.half(StdNormal()), 0.4)
    s_rest = 0.5 * MeasureBase.restrict(>(0.0), Lebesgue(0.0 .. 2.0)) + 0.5 * Dirac(1.0)
    @test logdensityof(s_rest, 1.0) ≈ log(0.5)
    @test logdensityof(s_rest, 0.5) ≈ log(0.5)
    s_cbase = 0.5 * MeasureBase.CountingBase() + 0.5 * Dirac(2)
    @test logdensityof(s_cbase, 2) == 0.0
    @test logdensityof(s_cbase, 5) ≈ log(0.5)
    s_lbase = 0.5 * LebesgueBase() + 0.5 * Dirac(0.0)
    @test logdensityof(s_lbase, 0.0) ≈ log(0.5)
    @test logdensityof(s_lbase, 0.3) ≈ log(0.5)
    @test MeasureBase._equal_roots(LebesgueBase(), Lebesgue())
    @test MeasureBase._equal_roots(Lebesgue(), LebesgueBase())
    r_p2 = pushfwd(Mul(2.0), Lebesgue(), MeasureBase.PushfwdRootMeasure())
    r_p3 = pushfwd(Mul(3.0), Lebesgue(), MeasureBase.PushfwdRootMeasure())
    @test logdensity_rel(MeasureJoin((r_p2, r_p3)), Lebesgue(), 1.0) ≈ -log(2.0)
    r_nt = productmeasure((a = r_p2, b = Lebesgue()))
    @test logdensity_rel(r_nt, productmeasure((a = Lebesgue(), b = Lebesgue())), (a = 1.0, b = 1.0)) ≈
        -log(2.0)

    # Array products, unknown-ref powers/pushforwards, Dirac checked_arg, and 0-tuple Dirac:
    p_arr_leb = productmeasure([StdNormal(), StdLogistic()])
    @test logdensityof(0.5 * p_arr_leb + 0.5 * StdNormal()^2, [0.2, -0.3]) ≈
        logsumexp((log(0.5) + logdensityof(p_arr_leb, [0.2, -0.3]), log(0.5) + logdensityof(StdNormal()^2, [0.2, -0.3])))
    p_arr_cnt = productmeasure([Dirac(0), Counting(1:3)])
    @test logdensityof(0.5 * p_arr_cnt + 0.5 * Dirac([0, 2]), [0, 2]) == 0.0
    p_arr_u_cnt = productmeasure(Union{Dirac{Int},Counting{UnitRange{Int}}}[Dirac(0), Counting(1:3)])
    @test logdensityof(0.5 * p_arr_u_cnt + 0.5 * Dirac([0, 2]), [0, 2]) == 0.0
    @test MeasureBase._ref_descriptor(Dirac{Union{}}) === MeasureBase._UnknownRef()
    @test MeasureBase._ref_descriptor(Dirac{AbstractArray{Float64}}) === MeasureBase._UnknownRef()
    @test MeasureBase._ref_descriptor(MeasureBase.ProductMeasure{Union{}}) ===
        MeasureBase._UnknownRef()
    @test MeasureBase._ref_descriptor(MeasureBase.ProductMeasure{AbstractArray{StdNormal}}) ===
        MeasureBase._UnknownRef()
    @test MeasureBase._ref_descriptor(MeasureBase.PowerMeasure{StdNormal,Union{}}) ===
        MeasureBase._UnknownRef()
    m_td0 = asmeasure(_TiltedDist(0.0))
    @test logdensityof(
        productmeasure((StdNormal(), m_td0)) +
            productmeasure((StdLogistic(), m_td0)),
        (0.2, 0.3),
    ) ≈ logdensityof(m_td0, 0.3) + logsumexp((
        logdensityof(StdNormal(), 0.2),
        logdensityof(StdLogistic(), 0.2),
    ))
    @test logdensityof(asmeasure(_OpaqueDist())^2 + asmeasure(_OpaqueDist())^2, [0.1, 0.2]) ≈
        log(2.0)
    p_tilt = pushfwd(Mul(2.0), m_td0)
    @test logdensityof(p_tilt + p_tilt, 0.4) ≈ log(2.0) + logdensityof(p_tilt, 0.4)
    @test MeasureBase.checked_arg(Dirac((0.0, 1.0)), [0.0, 1.0]) == [0.0, 1.0]
    @test_throws ArgumentError MeasureBase.checked_arg(Dirac((0.0, 1.0)), [0.0])
    @test logdensityof(SuperpositionMeasure((Dirac(()), Dirac(()))), ()) ≈ log(2.0)

    # Inactive array strata (`pmax == 0` / `ptop == 0`) and _zero_variate_elements fallback:
    s_arr_inactive = SuperpositionMeasure([0.5 * Dirac(0.0), 0.5 * Lebesgue(1.0 .. 2.0)])
    @test logdensityof(s_arr_inactive, -1.0) === -Inf
    s_prod_arr_inactive = SuperpositionMeasure([
        productmeasure((Dirac(0.0), StdNormal())),
        productmeasure((StdNormal(), Dirac(0.0))),
    ])
    @test logdensityof(s_prod_arr_inactive, (1.0, 1.0)) === -Inf
    @test MeasureBase._zero_variate_elements(0.5) == false

    # MeasureJoin _atom_free and device non-singleton/Union arrays (`allowscalar(false)`):
    JLArrays.allowscalar(false)
    @test MeasureBase._atom_free(MeasureJoin(LebesgueBase[]))
    @test MeasureBase._atom_free(MeasureJoin([LebesgueBase()]))
    jl_c_roots = JLArray([_DeviceSwitchRoot(0x00)])
    @test MeasureBase._atom_free(MeasureJoin(jl_c_roots))
    @test MeasureBase._root_kind(MeasureBase.ProductMeasure(jl_c_roots)) ===
        MeasureBase._ContinuousRoot()
    @test MeasureBase._any_pushfwd_root(jl_c_roots) === static(false)
    jl_mixed_roots = JLArray([_DeviceSwitchRoot(0x00), _DeviceSwitchRoot(0x01)])
    @test !MeasureBase._atom_free(MeasureJoin(jl_mixed_roots))
    @test MeasureBase._root_kind(MeasureBase.ProductMeasure(jl_mixed_roots)) ===
        MeasureBase._OtherRoot()
    @test MeasureBase._any_pushfwd_root(jl_mixed_roots) === static(true)

    # Device stratified atomic+Lebesgue and stratified product component arrays:
    jl_al = _DevicePickVector(JLArray([true, false]), Dirac(0.0f0), StdNormal())
    s_jl_al = SuperpositionMeasure(jl_al)
    @test logdensityof(s_jl_al, 0.0f0) == 0.0f0
    @test logdensityof(s_jl_al, 0.5f0) ≈ Float32(logpdf(Normal(), 0.5))
    s_jl_al_inact = SuperpositionMeasure(
        _DevicePickVector(JLArray([true, false]), Dirac(0.0f0), Lebesgue(1.0f0 .. 2.0f0)),
    )
    @test logdensityof(s_jl_al_inact, -1.0f0) == -Inf32
    jl_sp = _DevicePickVector(
        JLArray([true, false]),
        productmeasure((Dirac(0.0f0), StdNormal())),
        productmeasure((StdNormal(), Dirac(0.0f0))),
    )
    s_jl_sp = SuperpositionMeasure(jl_sp)
    @test logdensityof(s_jl_sp, (0.0f0, 0.5f0)) ≈ Float32(logpdf(Normal(), 0.5))
    @test isnan(logdensityof(s_jl_sp, (0.0f0, 0.0f0)))
    @test logdensityof(s_jl_sp, (0.5f0, 0.5f0)) == -Inf32

    # Device array-variate batches (`K > 0`) for vector, device-array, and general superpositions:
    X2_f32 = Float32.(randn(Xoshiro(12), 2, 5))
    jl_X2 = JLArray(X2_f32)
    s_vec_k1 = superpose([0.4f0 * StdNormal()^2, 0.6f0 * StdLogistic()^2])
    @test Array(logdensities(s_vec_k1, jl_X2)) ≈ logdensities(s_vec_k1, X2_f32)
    s_dev_k1 = SuperpositionMeasure(JLArray([StdNormal()^2, StdNormal()^2]))
    @test Array(logdensities(s_dev_k1, jl_X2)) ≈
        logdensities(SuperpositionMeasure([StdNormal()^2, StdNormal()^2]), X2_f32)
    op_root = MeasureBase.OpaqueRoot(:test_sphere, (2,), 1)
    m_op1 = mintegrate_exp(x -> -sum(abs2, x), op_root)
    m_op2 = mintegrate_exp(x -> -2 * sum(abs2, x), op_root)
    @test Array(logdensities(m_op1 + m_op2, jl_X2)) ≈ logdensities(m_op1 + m_op2, X2_f32)
    @test MeasureBase._is_host_batch(1.0) == false

    # Distributions extension coverage (censored, discrete affine/truncated, mixtures, ref descriptors):
    c_norm = Distributions.censored(Normal(), 0.0, 1.0)
    @test_throws ArgumentError MeasureBase.AsMeasure{typeof(c_norm)}(c_norm)
    d_cont_mix = Distributions.MixtureModel([Normal(), Normal(1.0, 2.0)], [0.4, 0.6])
    @test asmeasure(d_cont_mix) isa MeasureBase.AsMeasure
    s_cmix = 0.5 * asmeasure(d_cont_mix) + 0.5 * StdNormal()
    @test logdensityof(s_cmix, 0.3) ≈
        logsumexp((log(0.5) + logpdf(d_cont_mix, 0.3), log(0.5) + logpdf(Normal(), 0.3)))
    d_nested_atoms = Distributions.truncated(
        Distributions.MixtureModel([Normal(), 1.0 + 2.0 * c_norm], [0.5, 0.5]),
        -2.0,
        4.0,
    )
    @test isfinite(logdensityof(asmeasure(d_nested_atoms), 0.5))

    m_ac = asmeasure(1.0 + 2.0 * c_norm)
    f_sa = first(m_ac.components).f
    @test InverseFunctions.inverse(InverseFunctions.inverse(f_sa)) == f_sa
    @test ChangesOfVariables.with_logabsdet_jacobian(f_sa, 0.5) == (2.0, log(2.0))
    @test ChangesOfVariables.with_logabsdet_jacobian(InverseFunctions.inverse(f_sa), 2.0) ==
        (0.5, -log(2.0))

    m_af_disc = asmeasure(1 + 2 * Poisson(3.0))
    @test insupportof(m_af_disc, rand(Xoshiro(1), m_af_disc))
    @test insupportof(m_af_disc, testvalue(m_af_disc))
    d_tr_int = Distributions.truncated(DiscreteNonParametric([1, 2, 3], [0.2, 0.3, 0.5]), 1, 2)
    @test rootmeasure(asmeasure(d_tr_int)) == Counting()

    m_ta_ok = asmeasure(Distributions.truncated(0.5 + 2.0 * Poisson(2.0), 0.0, 10.0))
    @test insupportof(m_ta_ok, rand(Xoshiro(2), m_ta_ok))
    @test insupportof(m_ta_ok, testvalue(m_ta_ok))
    @test length(rand(Xoshiro(2), m_ta_ok^static(3))) == 3
    @test length(rand(Xoshiro(2), m_ta_ok^3)) == 3
    m_ta_emp = asmeasure(Distributions.truncated(0.5 + 2.0 * Poisson(2.0), 0.6, 0.7))
    @test isfinite(rand(Xoshiro(3), m_ta_emp))
    @test isfinite(testvalue(m_ta_emp))
    @test length(rand(Xoshiro(3), m_ta_emp^static(2))) == 2
    @test length(rand(Xoshiro(3), m_ta_emp^2)) == 2
    m_ta_ovf = asmeasure(Distributions.truncated(0.0 + 1e-308 * Poisson(1.0), -1e308, 1e308))
    @test insupportof(m_ta_ovf, 0.0)

    d_tdm = Distributions.truncated(
        Distributions.MixtureModel([Poisson(1.0), Poisson(4.0)], [0.4, 0.6]),
        1,
        3,
    )
    m_tdm = asmeasure(d_tdm)
    @test insupportof(m_tdm, 2) && !insupportof(m_tdm, 5)
    @test logdensityof(m_tdm, 2) ≈ Distributions.logpdf(d_tdm, 2)
    @test logdensityof(m_tdm, 5) === -Inf

    s_mn = 0.4 * asmeasure(Distributions.Multinomial(4, [0.5, 0.5])) +
        0.6 * asmeasure(Distributions.Multinomial(4, [0.2, 0.8]))
    @test logdensityof(s_mn, [2, 2]) ≈ logsumexp((
        log(0.4) + logpdf(Distributions.Multinomial(4, [0.5, 0.5]), [2, 2]),
        log(0.6) + logpdf(Distributions.Multinomial(4, [0.2, 0.8]), [2, 2]),
    ))
    s_tn = 0.5 * asmeasure(Distributions.truncated(Normal(), 0.0, 1.0)) + 0.5 * StdNormal()
    @test logdensityof(s_tn, 0.5) ≈ logsumexp((
        log(0.5) + logpdf(Distributions.truncated(Normal(), 0.0, 1.0), 0.5),
        log(0.5) + logpdf(Normal(), 0.5),
    ))
    s_an = 0.5 * asmeasure(1.0 + 2.0 * Normal()) + 0.5 * StdNormal()
    @test logdensityof(s_an, 0.5) ≈ logsumexp((
        log(0.5) + logpdf(1.0 + 2.0 * Normal(), 0.5),
        log(0.5) + logpdf(Normal(), 0.5),
    ))
end
