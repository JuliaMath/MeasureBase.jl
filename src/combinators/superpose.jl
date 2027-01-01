
using LogarithmicNumbers
using LogExpFunctions

export SuperpositionMeasure

abstract type AbstractSuperpositionMeasure <: AbstractMeasure end

"""
    MeasureBase.MeasureJoin(roots)

The join of the root measures `roots` (a tuple or an array of measures),
the smallest measure that dominates all of them. Its density relative to
each of the roots is the largest density of the roots relative to that
one: equal roots join to the root itself, mutually singular roots (like
Lebesgue measure and a point mass) to their sum.

`MeasureJoin` is the base and root measure of superpositions (see
[`SuperpositionMeasure`](@ref)) and relates to other measures through the
roots it joins. Joins of arrays of roots record at construction whether
all roots are equal.
"""
struct MeasureJoin{R} <: AbstractMeasure
    roots::R
    equal_roots::Bool

    MeasureJoin(roots::Tuple) = new{typeof(roots)}(roots, false)
    MeasureJoin(roots::AbstractArray) = new{typeof(roots)}(roots, allequal(roots))
end

Base.:(==)(a::MeasureJoin, b::MeasureJoin) = a.roots == b.roots
Base.isequal(a::MeasureJoin, b::MeasureJoin) = isequal(a.roots, b.roots)
Base.hash(a::MeasureJoin, h::UInt) = hash(a.roots, hash(:MeasureJoin, h))

function Pretty.tile(J::MeasureJoin)
    Pretty.literal("MeasureJoin(") * Pretty.list_layout([Pretty.tile.(J.roots)...]) * Pretty.literal(")")
end

# Roots of identical singleton types are equal, their join is the root:
@inline _measure_join(roots::Tuple{R,Vararg{R}}) where {R} = Base.issingletontype(R) ? first(roots) : MeasureJoin(roots)
@inline _measure_join(roots::Tuple) = MeasureJoin(roots)
@inline _measure_join(roots::AbstractArray{R}) where {R} = Base.issingletontype(R) ? instance(R) : MeasureJoin(roots)

basemeasure(J::MeasureJoin) = J
logdensity_def(::MeasureJoin, x) = zero(_logd_numtype(x))

@inline insupportof(J::MeasureJoin, x) = mapreduce(r -> _insupport_mask(insupportof(r, x)), |, J.roots)

# The log-density of the join relative to a measure ν, the largest
# log-density of the joined roots relative to ν, roots without mass at `x`
# excluded:
@inline function _log_djoin(J::MeasureJoin, ν, x)
    J.equal_roots && return logdensity_rel(J.roots[begin], ν, x)
    _max_logd(r -> _masked_logd(logdensity_rel(r, ν, x), insupportof(r, x)), J.roots)
end

@inline _max_logd(f::F, roots::Tuple) where {F} = reduce(max, map(f, roots))
@inline _max_logd(f::F, roots::AbstractArray) where {F} = mapreduce(f, max, roots)

@inline logdensity_rel_def(J::MeasureJoin, ν, x) = _log_djoin(J, ν, x)
@inline logdensity_rel_def(ν, J::MeasureJoin, x) = -_log_djoin(J, ν, x)
@inline function logdensity_rel_def(J::MeasureJoin, K::MeasureJoin, x)
    _max_logd(r -> _masked_logd(-_log_djoin(K, r, x), insupportof(r, x)), J.roots)
end

# Joins of roots of one kind have that kind (see `_root_kind`):
@inline _root_kind(J::MeasureJoin) = _common_root_kind(J.roots)
@inline _lebesgue_logd(J::MeasureJoin, x) = _max_logd(r -> _lebesgue_logd(r, x), J.roots)
@inline _atom_free(J::MeasureJoin) = all(_atom_free, J.roots)
@inline _pushfwd_root(J::MeasureJoin) = _any_pushfwd_root(J.roots)

# A finite join of point masses behaves like a finite counting support.
const _PointJoin = MeasureJoin{<:Union{Tuple{Vararg{Dirac{<:Real}}},AbstractArray{<:Dirac{<:Real}}}}
_nearest_atom(J::_PointJoin, x) = argmin(a -> abs(a.x - x), J.roots).x
function _lattice_preimage(J::_PointJoin, f, y, x)
    a = _nearest_atom(J, x)
    return _select(f(a) == y, Returns(a), () -> oftype(x, NaN))
end

@doc raw"""
    struct SuperpositionMeasure{NT} <: AbstractMeasure
        components :: NT
    end

Superposition of measures is analogous to mixture distributions, but (because
measures need not be normalized) requires no scaling.
The superposition of two measures μ and ν can be more concisely written as μ + ν.

The base and root measure of a superposition is the join of the root
measures ``r_i`` of its components (see [`MeasureBase.MeasureJoin`](@ref)).
Relative to it, the superposition has the density

```math
    \frac{\mathrm{d}\sum_i \mu_i}{\mathrm{d}\bigvee_j r_j}(x) = \sum_i
    \frac{\mathrm{d}\mu_i}{\mathrm{d}r_i}(x) \Big/ \max_j \frac{\mathrm{d}r_j}{\mathrm{d}r_i}(x),
```

the sum of the component densities for components with equal roots, the
weight of an atom at the atom for a point mass added to a continuous
measure.

If all components have a Stieltjes measure function (see [`smf`](@ref)), so
does the superposition, their sum. It has no inverse.
"""
struct SuperpositionMeasure{C} <: AbstractSuperpositionMeasure
    components::C
end

# Component collections are traversed by the host sampler; their measures
# and the arrays stored in them move to the target compute unit.
Adapt.adapt_structure(to, μ::SuperpositionMeasure) = SuperpositionMeasure(map(c -> Adapt.adapt(to, c), μ.components))
Adapt.adapt_structure(to, J::MeasureJoin) = MeasureJoin(map(r -> Adapt.adapt(to, r), J.roots))

massof(m::SuperpositionMeasure) = sum(_float_cardinality ∘ massof, m.components)

# The masses of the components add up
smf(μ::SuperpositionMeasure, x) = _superpose_smf(+, c -> smf(c, x), μ)
smf(μ::SuperpositionMeasure, a, x) = _superpose_smf(+, c -> smf(c, a, x), μ)
csmf(μ::SuperpositionMeasure, x) = _superpose_smf(+, c -> csmf(c, x), μ)
logsmf(μ::SuperpositionMeasure, x) = _superpose_smf(logaddexp, c -> logsmf(c, x), μ)
logcsmf(μ::SuperpositionMeasure, x) = _superpose_smf(logaddexp, c -> logcsmf(c, x), μ)

# Reducing the mapped tuple is type stable, also for different types of components
@inline _superpose_smf(op::O, f::F, μ) where {O,F} = _reduce_smf(_SMFReduction(op), f, values(μ.components))
@inline _reduce_smf(op::O, f::F, cs::Tuple) where {O,F} = reduce(op, map(f, cs))
@inline _reduce_smf(op::O, f::F, cs::AbstractArray) where {O,F} = mapreduce(f, op, cs)

# `op`, unless a component has no Stieltjes measure function
struct _SMFReduction{O}
    op::O
end
@inline (r::_SMFReduction)(F, G) = r.op(F, G)
@inline (::_SMFReduction)(::NoSMF, G) = NoSMF()
@inline (::_SMFReduction)(F, ::NoSMF) = NoSMF()
@inline (::_SMFReduction)(::NoSMF, ::NoSMF) = NoSMF()

function Pretty.tile(d::SuperpositionMeasure)
    result = Pretty.literal("SuperpositionMeasure(")
    result *= Pretty.list_layout([Pretty.tile.(d.components)...])
    result *= Pretty.literal(")")
end

testvalue(::Type{T}, μ::SuperpositionMeasure) where {T} = testvalue(T, first(μ.components))

function Base.:+(μ::AbstractMeasure, ν::AbstractMeasure)
    superpose(μ, ν)
end

# Masks components outside of their support with -Inf:
@inline _masked_logd(ℓ, ins) = ifelse(_insupport_mask(ins), ℓ, oftype(ℓ, -Inf))

# Branch-free logsumexp over the components, valid for infinite entries:
@inline function _logsumexp_components(ℓs)
    m = reduce(max, ℓs)
    m_finite = ifelse(isfinite(m), m, zero(m))
    m_finite + log(sum(map(ℓ -> exp(ℓ - m_finite), ℓs)))
end

# The density of a superposition relative to the join of the component
# roots, in log space: each component contributes its own density, divided
# by the density of the join relative to its own root. Components with
# equal roots add their densities:
function logdensity_def(s::SuperpositionMeasure, x)
    cs = values(s.components)
    roots = map(c -> rootmeasure(localmeasure(c, x)), cs)
    return _superpos_logd(cs, _measure_join(roots), x)
end

# Localize only the roots. Each component must check its original support.
unsafe_logdensityof(s::SuperpositionMeasure, x) = logdensity_def(s, x)

# When the roots agree, the batched component densities already have the
# same reference measure. Keep the pointwise join for the other cases.
@inline function batched_logdensityof_impl(s::SuperpositionMeasure, X::AbstractArray{<:Number})
    k = _stream_ndims(s)
    if k isa StaticInteger && 0 < k < ndims(X) && !_is_host_array(X) && _all_roots_equal(basemeasure(s))
        scores = map(c -> logdensities(c, X), values(s.components))
        if all(a -> a isa AbstractArray && !_is_host_array(a), scores)
            return broadcast((ℓs...) -> _logsumexp_components(ℓs), scores...)
        end
    end
    _default_batched_kernel(logdensityof_impl, s, X, k)
end

@inline _all_roots_equal(::AbstractMeasure) = true
@inline _all_roots_equal(J::MeasureJoin) =
    J.equal_roots || all(Base.Fix1(_equal_roots, first(J.roots)), J.roots)

_superpos_logd(cs, ::Any, x) = _logsumexp_components(map(c -> _component_logd(c, x), cs))
function _superpos_logd(cs, J::MeasureJoin, x)
    J.equal_roots && return _superpos_logd(cs, J.roots[begin], x)
    _logsumexp_components(map(cs, J.roots) do cᵢ, rᵢ
        _rel_to_join(_component_logd(cᵢ, x), _log_djoin(J, rᵢ, x))
    end)
end

@inline _component_logd(c, x) = _dynamic_logd(logdensityof(c, x), x)

# Components without mass at `x` contribute nothing, also where the join
# has no density relative to their root:
@inline _rel_to_join(ℓ, log_dJ) = ifelse(isneginf(ℓ) | isposinf(log_dJ), oftype(ℓ, -Inf), ℓ - log_dJ)

function _superpos_logdensity_rel(s::SuperpositionMeasure, β, x)
    cs = values(s.components)
    ds = map(cs) do μ
        _masked_logd(logdensity_rel(μ, β, x), _relative_support(μ, x))
    end
    _logsumexp_components(ds)
end

@inline logdensity_rel_def(s::SuperpositionMeasure, β, x) = _superpos_logdensity_rel(s, β, x)

@inline logdensity_rel_def(s::SuperpositionMeasure, β::SuperpositionMeasure, x) =
    _superpos_logdensity_rel(s, β, x)

@inline logdensity_rel_def(s, β::SuperpositionMeasure, x) = -_superpos_logdensity_rel(β, s, x)

@inline logdensity_rel_def(s::SuperpositionMeasure, J::MeasureJoin, x) = _superpos_logdensity_rel(s, J, x)
@inline logdensity_rel_def(J::MeasureJoin, s::SuperpositionMeasure, x) = -_superpos_logdensity_rel(s, J, x)

# Pushforward is linear, superpositions push forward component by component,
# so that each component keeps or adapts its own root measure:
function _pushfwd_impl(f, μ::SuperpositionMeasure, style::PushFwdStyle, varsize)
    superpose(map(c -> _pushfwd_impl(f, c, style, varsize), μ.components))
end

basemeasure(μ::SuperpositionMeasure) = _measure_join(map(rootmeasure, values(μ.components)))

# Another component may support x even where the local representative of
# this component extends beyond its support.
function localmeasure(μ::SuperpositionMeasure, x)
    cs = map(μ.components) do c
        m = localmeasure(c, x)
        m === c ? c : restrict(Base.Fix1(_relative_support, c), m)
    end
    return SuperpositionMeasure(cs)
end

# Preserve each component's mixing weight while sampling its normalized law.
_normalized_sampling_base(μ::SuperpositionMeasure) = SuperpositionMeasure(map(_normalized_mixture_component, μ.components))
function _normalized_mixture_component(μ)
    ℓ = _sampling_logmass(μ)
    return WeightedMeasure(ℓ, NormalizedMeasure(μ, ℓ))
end

# Relative component masses are unchanged by a common log weight.
function _component_masses(μ::SuperpositionMeasure)
    logs = map(_sampling_logmass, values(μ.components))
    scale = reduce(max, logs)
    _check_normalizable(μ, isfinite(scale))
    masses = map(ℓ -> exp(ℓ - scale), logs)
    return masses, sum(masses)
end

_normalizing_logmass(μ::SuperpositionMeasure, mass) = _sampling_logmass(μ)
_sampling_logmass(μ::SuperpositionMeasure) = _logsumexp_components(map(_sampling_logmass, values(μ.components)))
function _sampling_logmass(μ)
    m = massof(μ)
    m isa AbstractUnknownMass && throw(ArgumentError("Cannot sample from a superposition of measures of unknown mass"))
    return _logmass(m)
end

# Single variates of superpositions with a variate rank are drawn like
# batches, branch-free (also traced), the others select a component by the
# drawn threshold:
rand_impl(ctx::GenContext, μ::SuperpositionMeasure) = _superpose_rand(ctx, μ, _stream_ndims(μ))
rand_impl(s::_TypedDraw, μ::SuperpositionMeasure) = _sample_component_by_mass(s, μ)
_superpose_rand(ctx::GenContext, μ::SuperpositionMeasure, k::StaticInteger) = _superpose_batched_rand(ctx, μ, (), k)
_superpose_rand(ctx::GenContext, μ::SuperpositionMeasure, ::NoMSpaceElementSize) = _sample_component_by_mass(ctx, μ)
function _sample_component_by_mass(ctx, μ)
    components = values(μ.components)
    masses, total = _component_masses(μ)
    return _draw_selected_component(ctx, components, masses, total)
end

function _draw_selected_component(ctx, components, masses, total)
    threshold = _selection_uniform(ctx) * total
    csum = zero(threshold)
    for (mass, c) in zip(masses, components)
        csum += mass
        selected = threshold < csum
        selected isa Bool || throw(ArgumentError("A traced superposition draw requires a common variate shape"))
        selected && return _draw_component(ctx, c)
    end
    # A uniform draw of one selects the last positive mass.
    return _draw_component(ctx, components[findlast(>(0), masses)])
end

@inline _selection_uniform(ctx::GenContext) = rand(ctx)
@inline _selection_uniform(s::_TypedDraw) = rand(s.rng)

# Batches of superpositions draw a batch from each component and select
# by mass, branch-free. The draws are promoted to a common number type,
# point masses stay exact:
function batched_rand_impl(ctx::GenContext, μ::SuperpositionMeasure, sz::SizeLike)
    _superpose_batched_rand(ctx, μ, sz, _stream_ndims(μ))
end
function _superpose_batched_rand(ctx::GenContext, μ::SuperpositionMeasure, sz::SizeLike, k::StaticInteger)
    components = values(μ.components)
    masses, total = _component_masses(μ)
    if !iszero(k) && !_common_draw_shape(components)
        isempty(sz) && return _draw_selected_component(ctx, components, masses, total)
        return map(_ -> _draw_selected_component(ctx, components, masses, total), CartesianIndices(asnonstatic(sz)))
    end
    thresholds = _batch_mask(_rand_bulk(ctx, sz) .* total, k)
    # A zero-mass component may have no representable draw. Traced masses
    # stay in the branch-free selection below.
    if mapreduce(m -> iszero(m) === true, |, masses)
        raw = map(components, masses) do c, m
            iszero(m) === true && return nothing
            _component_draws(ctx, c, sz)
        end
        # Reuse a live draw and its measure to keep the tuple shape for inference.
        i = findfirst(!isnothing, raw)
        fallback = something(raw[i])
        draws = map(x -> something(x, fallback), raw)
        cs = map(raw, components) do x, c
            isnothing(x) ? components[i] : c
        end
        return _select_component_draws(ctx, thresholds, cs, masses, draws)
    end
    draws = map(c -> _component_draws(ctx, c, sz), components)
    return _select_component_draws(ctx, thresholds, components, masses, draws)
end

@inline function _select_component_draws(ctx, thresholds, components, masses, draws)
    T = mapreduce(eltype, promote_type, draws)
    Xs = _promote_draws(ctx, T, draws, components)
    return _select_draws(thresholds, first(Xs), first(masses), _tail(masses), _tail(Xs))
end

function _common_draw_shape(components)
    a = mspace_flatsize(first(components))
    a isa SizeLike && all(c -> _same_draw_shape(a, mspace_flatsize(c)), components)
end
_same_draw_shape(a, b::SizeLike) = size_tuple(a) == size_tuple(b)
_same_draw_shape(a, b) = false

# A batch of varying-size variates already has the nested layout of a power.
_pwr_variate(::SuperpositionMeasure, X::AbstractArray{<:AbstractArray}) = X

@inline _component_draws(ctx::GenContext, μ, ::Tuple{}) = rand_impl(ctx, μ)
@inline _component_draws(ctx::GenContext, μ, sz::SizeLike) = batched_rand_impl(ctx, μ, sz)

@inline function _try_promote_draws(ctx, ::Type{T}, draws, components) where {T}
    converted = map(X -> _convert_draws(T, X), draws)
    all(map((c, x, y) -> _draws_preserved(ctx, c, x, y), components, draws, converted)) && return converted
    return nothing
end

@inline function _promote_draws(ctx, ::Type{T}, draws, components) where {T}
    converted = _try_promote_draws(ctx, T, draws, components)
    isnothing(converted) || return converted
    _on_host(ctx) && return draws
    # A wider float can hold integer atoms that exceed the context's precision.
    _draw_numbertype(T) <: Union{Float16,Float32} && return _promote_draws(ctx, promote_type(T, Float64), draws, components)
    throw(ArgumentError("The device cannot represent these superposition variates in a common number type exactly"))
end

@inline function _draws_preserved(ctx, c, x, y)
    S, T = _draw_numbertype(eltype(x)), _draw_numbertype(eltype(y))
    S === T && return true
    S === Bool && T <: Union{Integer,AbstractFloat} && return true
    S <: AbstractFloat && T <: AbstractFloat && return true
    _preserves_values(ctx, c, T, x, y) === true
end
@inline _draw_numbertype(::Type{T}) where {T} = T
# Compare known values in the underlying number type, outside the trace.
@inline function _preserves_values(ctx, c, T, x, y)
    _values_known(x) || return false
    _same_draws(x, _values_known(y) ? y : _convert_draws(T, x))
end
@inline _preserves_values(ctx, c::Dirac, T, x, y) = _values_known(c.x) && _same_draws(c.x, _convert_draws(T, c.x))
@inline _preserves_values(ctx, c::AbstractWeightedMeasure, T, x, y) = _preserves_values(ctx, basemeasure(c), T, x, y)
function _preserves_values(ctx, c::Counting{<:AbstractRange{<:Integer}}, ::Type{T}, x, y) where {T<:AbstractFloat}
    _values_known(x) && return _preserves_values(ctx, nothing, T, x, y)
    lo, hi = extrema(c.support)
    _values_known(lo) && _values_known(hi) && -maxintfloat(T) <= lo && hi <= maxintfloat(T)
end
@inline _same_draws(x::Number, y::Number) = isequal(x, y)
@inline _same_draws(x, y) = all(isequal.(x, y))

@inline _convert_draws(::Type{T}, X::T) where {T<:Number} = X
@inline _convert_draws(::Type{T}, x::Number) where {T} = _convert_draw_element(T, x)
@inline _convert_draws(::Type{T}, X::AbstractArray{T}) where {T} = X
@inline _convert_draws(::Type{T}, X) where {T} = _convert_draw_array(T, X)
@inline _convert_draw_array(::Type{T}, X) where {T} = broadcast(x -> _convert_draw_element(T, x), X)
@inline _convert_draw_element(::Type{T}, x) where {T} = convert(T, x)
@inline _convert_draw_element(::Type{T}, x::Integer) where {T<:Integer} = x % T

@inline _tail(xs::Tuple) = Base.tail(xs)
@inline _tail(xs::AbstractVector) = view(xs, firstindex(xs)+1:lastindex(xs))

# Keep the last positive mass at the upper endpoint of a (0,1] grid.
@inline _select_draws(thresholds, X, ::Any, ::Tuple{}, ::Tuple{}) = X
@inline function _select_draws(thresholds, X, csum, masses::Tuple, Ys::Tuple)
    X_new = ifelse.((thresholds .< csum) .| iszero(first(masses)), X, first(Ys))
    _select_draws(thresholds, X_new, csum + first(masses), Base.tail(masses), Base.tail(Ys))
end
function _select_draws(thresholds, X, csum, masses::AbstractVector, Ys::AbstractVector)
    for (mass, Y) in zip(masses, Ys)
        X = ifelse.((thresholds .< csum) .| iszero(mass), X, Y)
        csum += mass
    end
    return X
end
_superpose_batched_rand(ctx::GenContext, μ::SuperpositionMeasure, sz::SizeLike, ::NoMSpaceElementSize) =
    _batched_rand_pointwise(ctx, μ, sz)

# A heterogeneous vector can have no common variate rank. Its host draws
# use one cumulative mass table for the whole batch.
function _pointwise_draws(ctx, μ::SuperpositionMeasure{<:AbstractVector}, indices)
    _on_host(ctx) || return map(_ -> rand_impl(ctx, μ), indices)
    masses, _ = _component_masses(μ)
    components = _sampling_components(μ.components, length(indices))
    return _draw_from_cumulative(ctx, components, cumsum(masses), indices)
end

function _draw_from_cumulative(ctx, components, cumulative, indices)
    last_positive = searchsortedfirst(cumulative, last(cumulative))
    return map(indices) do _
        threshold = rand(ctx) * last(cumulative)
        i = min(searchsortedlast(cumulative, threshold) + 1, last_positive)
        rand_impl(ctx, components[i])
    end
end

# A vector with one or two concrete isbits sampler types can store them
# inline and select them without boxing every scalar draw.
_sampling_components(cs, n) = cs
function _sampling_components(cs::Vector{T}, n) where {T}
    (isconcretetype(T) || T isa Union || n <= length(cs)) && return cs
    a = first(cs)
    i = findfirst(c -> typeof(c) !== typeof(a), cs)
    return _sampling_pair(cs, a, isnothing(i) ? a : cs[i])
end
function _sampling_pair(cs, ::A, ::B) where {A,B}
    isbitstype(A) && isbitstype(B) || return cs
    T = Union{A,B}
    return all(c -> c isa T, cs) ? Vector{T}(cs) : cs
end

@inline function insupportof(d::SuperpositionMeasure, x)
    mapreduce(c -> _insupport_mask(insupportof(c, x)), |, values(d.components))
end

@inline _relative_support(d::SuperpositionMeasure, x) = mapreduce(c -> _relative_support(c, x), |, values(d.components))


@inline mspace_flatsize(μ::SuperpositionMeasure) = mspace_flatsize(typeof(μ))
@inline mspace_flatsize(J::MeasureJoin) = mspace_flatsize(typeof(J))

testvalue(::Type{T}, J::MeasureJoin) where {T} = testvalue(T, J.roots[begin])

# The variate rank of a superposition (or a join) is the common rank of its
# components, folded pairwise over the component types so that it stays a
# constant:
const _MeasureCollection{C} = Union{SuperpositionMeasure{C},MeasureJoin{C}}

@inline mspace_ndims(::Type{<:_MeasureCollection{C}}) where {C<:AbstractArray} = mspace_ndims(eltype(C))
@inline function mspace_ndims(::Type{MU}) where {C<:Tuple,MU<:_MeasureCollection{C}}
    tuple_type_mapreduce(mspace_ndims, _CommonNDims{MU}(), C)
end
@inline stream_ndims(::Type{<:_MeasureCollection{C}}) where {C<:AbstractArray} = stream_ndims(eltype(C))
@inline function stream_ndims(::Type{MU}) where {C<:Tuple,MU<:_MeasureCollection{C}}
    tuple_type_mapreduce(stream_ndims, _CommonNDims{MU}(), C)
end
struct _CommonNDims{MU} <: Function end
@inline (::_CommonNDims{MU})(a::Integer, b::Integer) where {MU} = a == b ? a : NoMSpaceElementSize{MU}()
@inline (::_CommonNDims{MU})(::Any, ::Any) where {MU} = NoMSpaceElementSize{MU}()

@inline mspace_flatsize(::Type{MU}) where {C<:AbstractArray,MU<:_MeasureCollection{C}} = _scalar_or_unknown(MU, mspace_flatsize(eltype(C)))
@inline function mspace_flatsize(::Type{MU}) where {C<:Tuple,MU<:_MeasureCollection{C}}
    _scalar_or_unknown(MU, tuple_type_mapreduce(mspace_flatsize, _common_flatsize, C))
end
@inline _common_flatsize(a, b) = a === b ? a : NoMSpaceElementSize{typeof((a, b))}()
