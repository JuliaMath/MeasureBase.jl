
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
"""
struct SuperpositionMeasure{C} <: AbstractSuperpositionMeasure
    components::C
end

# Component collections are traversed by the host sampler; their measures
# and the arrays stored in them move to the target compute unit.
Adapt.adapt_structure(to, μ::SuperpositionMeasure) = SuperpositionMeasure(map(c -> Adapt.adapt(to, c), μ.components))
Adapt.adapt_structure(to, J::MeasureJoin) = MeasureJoin(map(r -> Adapt.adapt(to, r), J.roots))

massof(m::SuperpositionMeasure) = sum(_float_cardinality ∘ massof, m.components)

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


# Static reference descriptors and collection-level superposition plans.
#
# Measures whose roots are restrictions of a common ambient reference with
# unit density on their supports require no relative-density corrections
# (`_DirectSumPlan`), even when the root objects themselves differ (e.g.
# distinct `Dirac` atoms, `LebesgueBase` and `Lebesgue(ℝ)`, or `Counting`
# lattices). Collections mixing unit atomic and unit Lebesgue references, or
# tuple products with differing atomic-coordinate bitmasks, use the
# constant-state semilattice accumulator `_StratifiedAcc`.

abstract type _RefDescriptor end
struct _UnknownRefDesc <: _RefDescriptor end
struct _UnitLebesgueDesc{K,NonEmpty} <: _RefDescriptor end
struct _UnitCountingDesc{K} <: _RefDescriptor end
struct _UnitSimplexDesc <: _RefDescriptor end
struct _UnitManifoldDesc{Space,K} <: _RefDescriptor end
struct _ProductStratumDesc{D,Names,Mask} <: _RefDescriptor end

struct _MixedAtomicLebesgueSummary{K} <: _RefDescriptor end
struct _MixedProductSummary{D,Names} <: _RefDescriptor end

@inline _ref_descriptor(::Type) = _UnknownRefDesc()
@inline _ref_descriptor(::Type{LebesgueBase}) = _UnitLebesgueDesc{0,true}()
@inline _ref_descriptor(::Type{<:Lebesgue{RealValues}}) = _UnitLebesgueDesc{0,true}()
@inline _ref_descriptor(::Type{<:Lebesgue{<:IntervalSets.AbstractInterval}}) = _UnitLebesgueDesc{0,true}()
@inline _ref_descriptor(::Type{<:_SimplexLebesgue}) = _UnitSimplexDesc()
@inline _ref_descriptor(::Type{CountingBase}) = _UnitCountingDesc{0}()
@inline _ref_descriptor(::Type{<:_ScalarCounting}) = _UnitCountingDesc{0}()
@inline _ref_descriptor(::Type{<:Dirac{<:Number}}) = _UnitCountingDesc{0}()
@inline _ref_descriptor(::Type{<:Dirac{<:AbstractArray{<:Number,K}}}) where {K} = _UnitCountingDesc{K}()
@inline function _ref_descriptor(::Type{<:Dirac{T}}) where {D,T<:NTuple{D,Number}}
    return 1 <= D <= 63 ? _ProductStratumDesc{D,nothing,(UInt64(1) << D) - UInt64(1)}() : _UnknownRefDesc()
end
@inline function _ref_descriptor(::Type{<:Dirac{NamedTuple{names,T}}}) where {names,D,T<:NTuple{D,Number}}
    return 1 <= D <= 63 ? _ProductStratumDesc{D,names,(UInt64(1) << D) - UInt64(1)}() : _UnknownRefDesc()
end
@inline _ref_descriptor(::Type{<:StdMeasure}) = _UnitLebesgueDesc{0,true}()
@inline _ref_descriptor(::Type{<:WeightedMeasure{<:Any,M}}) where {M} = _ref_descriptor(M)
@inline _ref_descriptor(::Type{<:NormalizedMeasure{M}}) where {M} = _ref_descriptor(M)
@inline _ref_descriptor(::Type{<:DensityMeasure{<:Any,B}}) where {B} = _ref_descriptor(B)

@inline function _ref_descriptor(::Type{MU}) where {F,I,M,MU<:PushforwardMeasure{F,I,M,AdaptRootMeasure}}
    (F <: Union{TransportFunction,NoInverse} || I <: NoInverse) && return _UnknownRefDesc()
    return _adapted_pushfwd_ref(_type_ref_summary(M), mspace_ndims(MU))
end
@inline _adapted_pushfwd_ref(::Any, ::Any) = _UnknownRefDesc()
@inline _adapted_pushfwd_ref(d::_UnitLebesgueDesc{K}, n::Int) where {K} = n == K ? d : _UnknownRefDesc()

@inline function _ref_descriptor(::Type{MU}) where {F,I,M,MU<:PushforwardMeasure{F,I,M,PushfwdRootMeasure}}
    (F <: NoInverse || I <: NoInverse) && return _UnknownRefDesc()
    return _pushed_root_ref(_type_ref_summary(M), mspace_ndims(MU))
end
@inline _pushed_root_ref(::Any, ::Any) = _UnknownRefDesc()
@inline _pushed_root_ref(::_UnitCountingDesc, n::Int) = _UnitCountingDesc{n}()

@inline function _ref_descriptor(::Type{<:SuperpositionMeasure{C}}) where {C}
    s = _collection_ref_summary(_values_type(C))
    return s isa Union{_MixedAtomicLebesgueSummary,_MixedProductSummary} ? _UnknownRefDesc() : s
end

@inline _values_type(::Type{NamedTuple{names,T}}) where {names,T} = T
@inline _values_type(::Type{C}) where {C} = C

@inline function _type_ref_summary(::Type{T}) where {T}
    return T isa Union ? _combine_ref_desc(_type_ref_summary(T.a), _type_ref_summary(T.b)) : _ref_descriptor(T)
end

@inline _combine_ref_desc(::_RefDescriptor, ::_RefDescriptor) = _UnknownRefDesc()
@inline function _combine_ref_desc(::_UnitLebesgueDesc{K,B1}, ::_UnitLebesgueDesc{K,B2}) where {K,B1,B2}
    return _UnitLebesgueDesc{K,B1 & B2}()
end
@inline _combine_ref_desc(a::_UnitCountingDesc{K}, ::_UnitCountingDesc{K}) where {K} = a
@inline _combine_ref_desc(a::_UnitSimplexDesc, ::_UnitSimplexDesc) = a
@inline _combine_ref_desc(a::_UnitManifoldDesc{S,K}, ::_UnitManifoldDesc{S,K}) where {S,K} = a
@inline function _combine_ref_desc(
    ::_ProductStratumDesc{D,Names,M1}, ::_ProductStratumDesc{D,Names,M2},
) where {D,Names,M1,M2}
    return M1 === M2 ? _ProductStratumDesc{D,Names,M1}() : _MixedProductSummary{D,Names}()
end
@inline _combine_ref_desc(::_UnitLebesgueDesc{K}, ::_UnitCountingDesc{K}) where {K} =
    _MixedAtomicLebesgueSummary{K}()
@inline _combine_ref_desc(::_UnitCountingDesc{K}, ::_UnitLebesgueDesc{K}) where {K} =
    _MixedAtomicLebesgueSummary{K}()
@inline function _combine_ref_desc(
    s::_MixedAtomicLebesgueSummary{K},
    ::Union{_UnitLebesgueDesc{K},_UnitCountingDesc{K},_MixedAtomicLebesgueSummary{K}},
) where {K}
    return s
end
@inline function _combine_ref_desc(
    ::Union{_UnitLebesgueDesc{K},_UnitCountingDesc{K}},
    s::_MixedAtomicLebesgueSummary{K},
) where {K}
    return s
end
@inline function _combine_ref_desc(
    s::_MixedProductSummary{D,Names},
    ::Union{_ProductStratumDesc{D,Names},_MixedProductSummary{D,Names}},
) where {D,Names}
    return s
end
@inline function _combine_ref_desc(
    ::_ProductStratumDesc{D,Names},
    s::_MixedProductSummary{D,Names},
) where {D,Names}
    return s
end

@inline _collection_ref_summary(::Type) = _UnknownRefDesc()
@inline _collection_ref_summary(::Type{Tuple{}}) = _UnitCountingDesc{0}()
@inline function _collection_ref_summary(::Type{C}) where {N,C<:NTuple{N,Any}}
    return tuple_type_mapreduce(_type_ref_summary, _combine_ref_desc, C)
end
@inline _collection_ref_summary(::Type{C}) where {C<:AbstractArray} = _type_ref_summary(eltype(C))

abstract type _SuperpositionPlan end
struct _DirectSumPlan <: _SuperpositionPlan end
struct _StratifiedAtomicLebesguePlan{K} <: _SuperpositionPlan end
struct _StratifiedProductPlan{D} <: _SuperpositionPlan end
struct _GeneralSuperpositionPlan <: _SuperpositionPlan end

@inline _superposition_plan(::Type{Tuple{}}) = _DirectSumPlan()
@inline _superposition_plan(::Type{C}) where {C} = _plan_for_summary(_collection_ref_summary(C))
@inline _plan_for_summary(::_RefDescriptor) = _DirectSumPlan()
@inline _plan_for_summary(::_UnknownRefDesc) = _GeneralSuperpositionPlan()
@inline _plan_for_summary(::_MixedAtomicLebesgueSummary{K}) where {K} = _StratifiedAtomicLebesguePlan{K}()
@inline _plan_for_summary(::_MixedProductSummary{D}) where {D} = _StratifiedProductPlan{D}()


# The density of a superposition relative to the join of the component
# roots, in log space: each component contributes its own density, divided
# by the density of the join relative to its own root. Components with
# compatible unit-density roots add their densities directly without
# constructing the join:
@inline function logdensity_def(s::SuperpositionMeasure, x)
    cs = values(s.components)
    return _superposition_logd(_superposition_plan(typeof(cs)), cs, x)
end

# Each component already checks its own support and returns -Inf outside.
@inline logdensityof_impl(s::SuperpositionMeasure, x) = logdensity_def(s, x)
@inline unsafe_logdensityof(s::SuperpositionMeasure, x) = logdensity_def(s, x)


# Direct-sum kernels:
@inline _superposition_logd(::_DirectSumPlan, ::Tuple{}, x) = _neg_inf_logd(x)
@inline _superposition_logd(::_DirectSumPlan, cs::Tuple{Any}, x) = _component_logd(only(cs), x)
@inline function _superposition_logd(::_DirectSumPlan, cs::Tuple, x)
    return _lse_tuple(map(c -> _component_logd(c, x), cs))
end
@inline function _superposition_logd(::_DirectSumPlan, cs::AbstractArray, x)
    return _is_host_array(cs) ? _direct_lse_array(cs, x) : _device_components_direct_lse(cs, x)
end

function _direct_lse_array(cs::AbstractArray, x)
    idxs = eachindex(cs)
    y = iterate(idxs)
    y === nothing && return _neg_inf_logd(x)
    i0, state = y
    acc = _lse_singleton(_component_logd(@inbounds(cs[i0]), x))
    while true
        y = iterate(idxs, state)
        y === nothing && break
        i, state = y
        acc = _lse_add(acc, _component_logd(@inbounds(cs[i]), x))
    end
    return _lse_finish(acc)
end

function _device_components_direct_lse(cs::AbstractArray, x)
    scores = logdensities(cs, x)
    isempty(scores) && return _neg_inf_logd(x)
    m = maximum(scores)
    m_fin = ifelse(isfinite(m), m, zero(m))
    return m_fin + log(sum(exp.(scores .- m_fin)))
end


# Stratified atomic + unit-Lebesgue kernels:
@inline function _atomic_lebesgue_singleton(c::M, x) where {M}
    return _atomic_lebesgue_singleton(_type_ref_summary(M), c, x)
end
@inline function _atomic_lebesgue_singleton(::_UnitCountingDesc, c, x)
    active = _insupport_mask(insupportof(rootmeasure(c), x))
    return _stratified_singleton(active, 0x03, _lse_singleton(_component_logd(c, x)))
end
@inline function _atomic_lebesgue_singleton(::_UnitLebesgueDesc{K,true}, c, x) where {K}
    active = _insupport_mask(insupportof(rootmeasure(c), x))
    return _stratified_singleton(active, 0x01, _lse_singleton(_component_logd(c, x)))
end
@inline function _atomic_lebesgue_singleton(::_UnitLebesgueDesc{K,false}, c, x) where {K}
    active = _insupport_mask(insupportof(rootmeasure(c), x))
    stratum = ifelse(isempty(x), 0x03, 0x01)
    return _stratified_singleton(active, stratum, _lse_singleton(_component_logd(c, x)))
end

@inline function _merge_atomic_lebesgue(acc, c::M, x, ::Val{K}) where {M,K}
    # At an active scalar atom on the host, strictly dominated continuous
    # densities cannot change the result and need not be evaluated.
    if K == 0 && x isa Real && acc.stratum === 0x03 && acc.attained === true &&
            _type_ref_summary(M) === _UnitLebesgueDesc{0,true}()
        return acc
    end
    return _stratified_merge(acc, _atomic_lebesgue_singleton(c, x))
end

@inline function _superposition_logd(::_StratifiedAtomicLebesguePlan{K}, cs::Tuple, x) where {K}
    acc = _atomic_lebesgue_singleton(first(cs), x)
    return _stratified_finish(_fold_atomic_lebesgue_tuple(acc, Base.tail(cs), x, Val(K)))
end
@inline _fold_atomic_lebesgue_tuple(acc, ::Tuple{}, ::Any, ::Val) = acc
@inline function _fold_atomic_lebesgue_tuple(acc, cs::Tuple, x, vK::Val)
    acc_next = _merge_atomic_lebesgue(acc, first(cs), x, vK)
    return _fold_atomic_lebesgue_tuple(acc_next, Base.tail(cs), x, vK)
end

function _superposition_logd(::_StratifiedAtomicLebesguePlan{K}, cs::AbstractArray, x) where {K}
    idxs = eachindex(cs)
    y = iterate(idxs)
    y === nothing && return _neg_inf_logd(x)
    i0, state = y
    acc = _atomic_lebesgue_singleton(@inbounds(cs[i0]), x)
    vK = Val(K)
    while true
        y = iterate(idxs, state)
        y === nothing && break
        i, state = y
        acc = _merge_atomic_lebesgue(acc, @inbounds(cs[i]), x, vK)
    end
    return _stratified_finish(acc)
end


# Stratified product bitmask kernels:
@inline _product_stratum_code(::Type{M}) where {M} = _product_stratum_code(_type_ref_summary(M))
@inline _product_stratum_code(::_ProductStratumDesc{D,Names,Mask}) where {D,Names,Mask} =
    _bitmask_stratum(Mask)

@inline function _product_stratum_singleton(c::M, x) where {M}
    active = _insupport_mask(insupportof(rootmeasure(c), x))
    return _stratified_singleton(active, _product_stratum_code(M), _lse_singleton(_component_logd(c, x)))
end

@inline function _superposition_logd(::_StratifiedProductPlan, cs::Tuple, x)
    acc = _product_stratum_singleton(first(cs), x)
    return _stratified_finish(_fold_product_stratum_tuple(acc, Base.tail(cs), x))
end
@inline _fold_product_stratum_tuple(acc, ::Tuple{}, ::Any) = acc
@inline function _fold_product_stratum_tuple(acc, cs::Tuple, x)
    acc_next = _stratified_merge(acc, _product_stratum_singleton(first(cs), x))
    return _fold_product_stratum_tuple(acc_next, Base.tail(cs), x)
end

function _superposition_logd(::_StratifiedProductPlan, cs::AbstractArray, x)
    idxs = eachindex(cs)
    y = iterate(idxs)
    y === nothing && return _neg_inf_logd(x)
    i0, state = y
    acc = _product_stratum_singleton(@inbounds(cs[i0]), x)
    while true
        y = iterate(idxs, state)
        y === nothing && break
        i, state = y
        acc = _stratified_merge(acc, _product_stratum_singleton(@inbounds(cs[i]), x))
    end
    return _stratified_finish(acc)
end


# General fallback for dynamic/local roots (`Bind`), custom relative
# densities, and opaque roots whose equality requires runtime value checks:
function _superposition_logd(::_GeneralSuperpositionPlan, cs, x)
    roots = map(c -> rootmeasure(localmeasure(c, x)), cs)
    return _superpos_logd(cs, _measure_join(roots), x)
end


# Batched kernels: when the components are unit-compatible (`_DirectSumPlan`),
# evaluate each component across the whole batch and accumulate online in
# O(N) storage rather than slicing variate by variate.
@inline function batched_logdensityof_impl(s::SuperpositionMeasure, X::AbstractArray{<:Number})
    k = _stream_ndims(s)
    cs = values(s.components)
    if k isa NoMSpaceElementSize && cs isa AbstractArray && !isempty(cs) && _is_host_array(cs)
        k1 = _stream_ndims(first(cs))
        if k1 isa StaticInteger && all(c -> _stream_ndims(c) === k1, cs)
            return _batched_superpos_by_rank(s, cs, X, k1, _runtime_array_plan(cs))
        end
    end
    return _batched_superpos_by_rank(s, cs, X, k, _superposition_plan(typeof(cs)))
end

function _runtime_array_plan(cs::AbstractArray)
    idxs = eachindex(cs)
    i0, state = iterate(idxs)
    d = _type_ref_summary(typeof(@inbounds(cs[i0])))
    while d !== _UnknownRefDesc()
        y = iterate(idxs, state)
        y === nothing && break
        i, state = y
        d = _combine_ref_desc(d, _type_ref_summary(typeof(@inbounds(cs[i]))))
    end
    return _plan_for_summary(d)
end

@inline function _batched_superpos_by_rank(s, cs, X, k, plan)
    if plan === _DirectSumPlan() && k isa StaticInteger && 0 <= Int(k) < ndims(X)
        return _batched_direct_lse(cs, X, k)
    elseif k isa StaticInteger && 0 < Int(k) < ndims(X) && !_is_host_array(X) && _all_roots_equal(basemeasure(s))
        scores = map(c -> logdensities(c, X), cs)
        if all(a -> a isa AbstractArray && !_is_host_array(a), scores)
            return _functional_batched_lse_scores(scores)
        end
    end
    return _default_batched_kernel(logdensityof_impl, s, X, k)
end

@inline function _batched_direct_lse(::Tuple{}, X::AbstractArray, ::StaticInteger{K}) where {K}
    return FillArrays.Fill(_neg_inf_logd(X), ntuple(i -> size(X, K + i), ndims(X) - K))
end
@inline function _batched_direct_lse(cs::Tuple{Any}, X::AbstractArray, ::StaticInteger)
    return _checked_batched_kernel(logdensityof_impl, only(cs), X)
end
@inline function _batched_direct_lse(cs::Tuple, X::AbstractArray, ::StaticInteger)
    scores = map(c -> _checked_batched_kernel(logdensityof_impl, c, X), cs)
    return Broadcast.instantiate(Broadcast.broadcasted(_lse_values, scores...))
end

function _batched_direct_lse(cs::AbstractArray, X::AbstractArray, k::StaticInteger{K}) where {K}
    if isempty(cs)
        return FillArrays.Fill(_neg_inf_logd(X), ntuple(i -> size(X, K + i), ndims(X) - K))
    elseif !_is_host_array(cs)
        K == 0 && return _device_array_components_batched_lse(cs, X)
        return _default_batched_kernel(logdensityof_impl, SuperpositionMeasure(cs), X, k)
    elseif _is_host_array(X)
        return _host_batched_direct_lse(cs, X)
    else
        return _functional_batched_direct_lse(cs, X)
    end
end

function _device_array_components_batched_lse(cs::AbstractArray, X::AbstractArray)
    scores = _measures_ld(vec(cs), reshape(X, 1, size(X)...))
    m = maximum(scores; dims = 1)
    m_fin = ifelse.(isfinite.(m), m, zero.(m))
    res = m_fin .+ log.(sum(exp.(scores .- m_fin); dims = 1))
    return dropdims(res; dims = 1)
end

@inline function _lse_step_r(am, ar, bm)
    am_p, bm_p, ar_p = promote(am, bm, ar)
    swap = bm_p > am_p
    hi_m = ifelse(swap, bm_p, am_p)
    lo_m = ifelse(swap, am_p, bm_p)
    finite_hi = isfinite(hi_m)
    safe_hi = ifelse(finite_hi, hi_m, zero(hi_m))
    safe_lo = ifelse(finite_hi, lo_m, oftype(lo_m, -Inf))
    e = exp(safe_lo - safe_hi)
    return ifelse(swap, muladd(ar_p, e, e), ar_p + e)
end

@inline function _lse_step_m(am, bm)
    am_p, bm_p = promote(am, bm)
    hi_m = ifelse(bm_p > am_p, bm_p, am_p)
    nan_m = ifelse(isnan(am_p), am_p, bm_p)
    return ifelse(isnan(am_p) | isnan(bm_p), nan_m, hi_m)
end

function _functional_batched_direct_lse(cs::AbstractArray, X::AbstractArray)
    idxs = eachindex(cs)
    i0, state = iterate(idxs)
    m = _materialize(_checked_batched_kernel(logdensityof_impl, @inbounds(cs[i0]), X))
    y = iterate(idxs, state)
    y === nothing && return m
    r = zero(m)
    while y !== nothing
        i, state = y
        ℓ = _materialize(_checked_batched_kernel(logdensityof_impl, @inbounds(cs[i]), X))
        r = _materialize(Broadcast.broadcasted(_lse_step_r, m, r, ℓ))
        m = _materialize(Broadcast.broadcasted(_lse_step_m, m, ℓ))
        y = iterate(idxs, state)
    end
    return _materialize(Broadcast.broadcasted((mi, ri) -> mi + log1p(ri), m, r))
end

function _functional_batched_lse_scores(scores::Tuple)
    return Broadcast.instantiate(Broadcast.broadcasted(_lse_values, scores...))
end
function _functional_batched_lse_scores(scores::AbstractArray)
    idxs = eachindex(scores)
    i0, state = iterate(idxs)
    m = scores[i0]
    y = iterate(idxs, state)
    y === nothing && return m
    r = zero(m)
    while y !== nothing
        i, state = y
        ℓ = scores[i]
        r = _materialize(Broadcast.broadcasted(_lse_step_r, m, r, ℓ))
        m = _materialize(Broadcast.broadcasted(_lse_step_m, m, ℓ))
        y = iterate(idxs, state)
    end
    return _materialize(Broadcast.broadcasted((mi, ri) -> mi + log1p(ri), m, r))
end

function _host_batched_direct_lse(cs::AbstractArray, X::AbstractArray)
    idxs = eachindex(cs)
    i0, state = iterate(idxs)
    ℓ1 = _checked_batched_kernel(logdensityof_impl, @inbounds(cs[i0]), X)
    y = iterate(idxs, state)
    m0 = _materialize(ℓ1)
    y === nothing && return m0
    m = (ℓ1 isa _LazyBroadcast && m0 isa Array) ? m0 : collect(m0)
    r = zeros(eltype(m), size(m))
    while y !== nothing
        i, state = y
        ℓ = _checked_batched_kernel(logdensityof_impl, @inbounds(cs[i]), X)
        m, r = _host_lse_accumulate!(m, r, ℓ)
        y = iterate(idxs, state)
    end
    @inbounds @simd for idx in eachindex(m, r)
        m[idx] = m[idx] + log1p(r[idx])
    end
    return m
end

@inline _bc_eltype(A::AbstractArray) = eltype(A)
@inline _bc_eltype(bc::Broadcast.Broadcasted) = Broadcast.combine_eltypes(bc.f, bc.args)

function _host_lse_accumulate!(m::Array{T}, r::Array{T}, ℓ) where {T}
    axes(ℓ) == axes(m) || _throw_batch_shape(size(ℓ), size(m))
    S = _bc_eltype(ℓ)
    if isconcretetype(S) && S <: T
        _host_lse_accumulate_typed!(m, r, ℓ)
        return m, r
    end
    ℓ_mat = _materialize(ℓ)
    U = promote_type(T, eltype(ℓ_mat))
    if U === T
        _host_lse_accumulate_typed!(m, r, ℓ_mat)
        return m, r
    end
    m_w, r_w = convert(Array{U}, m), convert(Array{U}, r)
    _host_lse_accumulate_typed!(m_w, r_w, ℓ_mat)
    return m_w, r_w
end

function _host_lse_accumulate_typed!(m::Array{T}, r::Array{T}, ℓ::AbstractArray) where {T}
    @inbounds for (jm, jl) in zip(eachindex(m, r), eachindex(ℓ))
        acc = _lse_add(_LogSumAcc(m[jm], r[jm]), T(ℓ[jl]))
        m[jm] = acc.m
        r[jm] = acc.r
    end
    return nothing
end

function _host_lse_accumulate_typed!(m::Array{T}, r::Array{T}, ℓ::Broadcast.Broadcasted) where {T}
    @inbounds for I in CartesianIndices(m)
        acc = _lse_add(_LogSumAcc(m[I], r[I]), T(ℓ[I]))
        m[I] = acc.m
        r[I] = acc.r
    end
    return nothing
end

@inline _all_roots_equal(::AbstractMeasure) = true
@inline _all_roots_equal(J::MeasureJoin) =
    J.equal_roots || all(Base.Fix1(_equal_roots, first(J.roots)), J.roots)

_superpos_logd(cs, ::Any, x) = _superposition_logd(_DirectSumPlan(), cs, x)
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

@inline _rel_component_logd(μ, β, x) = _masked_logd(logdensity_rel(μ, β, x), _relative_support(μ, x))

function _superpos_logdensity_rel(s::SuperpositionMeasure, β, x)
    cs = values(s.components)
    return _superpos_rel_reduce(cs, β, x)
end
@inline _superpos_rel_reduce(::Tuple{}, β, x) = _neg_inf_logd(x)
@inline _superpos_rel_reduce(cs::Tuple, β, x) = _lse_tuple(map(μ -> _rel_component_logd(μ, β, x), cs))
function _superpos_rel_reduce(cs::AbstractArray, β, x)
    idxs = eachindex(cs)
    y = iterate(idxs)
    y === nothing && return _neg_inf_logd(x)
    i0, state = y
    acc = _lse_singleton(_rel_component_logd(@inbounds(cs[i0]), β, x))
    while true
        y = iterate(idxs, state)
        y === nothing && break
        i, state = y
        acc = _lse_add(acc, _rel_component_logd(@inbounds(cs[i]), β, x))
    end
    return _lse_finish(acc)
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
