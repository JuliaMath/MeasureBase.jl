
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
    function MeasureJoin(roots::AbstractArray)
        eq = !isempty(roots) && _is_host_array(roots) && allequal(roots)
        new{typeof(roots)}(roots, eq)
    end
end

Base.:(==)(a::MeasureJoin, b::MeasureJoin) = a.roots == b.roots
Base.isequal(a::MeasureJoin, b::MeasureJoin) = isequal(a.roots, b.roots)
Base.hash(a::MeasureJoin, h::UInt) = hash(a.roots, hash(:MeasureJoin, h))

function Pretty.tile(J::MeasureJoin)
    Pretty.literal("MeasureJoin(") * Pretty.list_layout([Pretty.tile.(J.roots)...]) * Pretty.literal(")")
end

# Roots of identical singleton types are equal, their join is the root:
@inline _measure_join(::Tuple{}) = TrivialMeasure()
@inline _measure_join(roots::Tuple{R,Vararg{R}}) where {R} =
    Base.issingletontype(R) ? first(roots) : MeasureJoin(roots)
@inline _measure_join(roots::Tuple) = MeasureJoin(roots)
@inline _measure_join(roots::AbstractArray{R}) where {R} =
    Base.issingletontype(R) ? instance(R) : MeasureJoin(roots)

basemeasure(J::MeasureJoin) = J
logdensity_def(::MeasureJoin, x) = zero(_logd_numtype(x))

@inline _point_bcast_arg(x::Number) = x
@inline _point_bcast_arg(x) = Ref(x)
@inline _map_components(g::G, cs::AbstractArray, x) where {G} =
    _materialize(_marginal_broadcast(g, cs, _point_bcast_arg(x)))

@inline _any_component(g::G, cs, x) where {G} =
    mapreduce(c -> g(c, x), |, cs; init = false)
@inline function _any_component(g::G, cs::AbstractArray, x) where {G}
    isempty(cs) && return false
    _is_host_array(cs) || return any(_map_components(g, cs, x))
    mapreduce(c -> g(c, x), |, cs; init = false)
end

@inline insupportof(J::MeasureJoin, x) =
    _any_component((r, y) -> _insupport_mask(insupportof(r, y)), J.roots, x)

# The log-density of the join relative to a measure ν, the largest
# log-density of the joined roots relative to ν, roots without mass at `x`
# excluded. An infinite dominating ratio absorbs incomparable NaN ratios:
struct _JoinRelLogd{N} <: Function
    ν::N
end
@inline (f::_JoinRelLogd)(r, x) = _masked_logd(logdensity_rel(r, f.ν, x), insupportof(r, x))

@inline function _log_djoin(J::MeasureJoin, ν, x)
    isempty(J.roots) && return _neg_inf_logd(x)
    J.equal_roots && return logdensity_rel(J.roots[begin], ν, x)
    _max_logd(_JoinRelLogd(ν), J.roots, x)
end

@inline _join_max(a, b) =
    ifelse(isposinf(a) | isposinf(b), oftype(a + zero(b), Inf), max(a, b))
@inline _max_logd(::F, ::Tuple{}, x) where {F} = _neg_inf_logd(x)
@inline _max_logd(g::F, roots::Tuple, x) where {F} =
    reduce(_join_max, map(r -> g(r, x), roots))
function _max_logd(g::F, roots::AbstractArray, x) where {F}
    z = _neg_inf_logd(x)
    isempty(roots) && return z
    if !_is_host_array(roots)
        vals = _map_components(g, roots, x)
        return ifelse(any(isposinf, vals), oftype(z, Inf), maximum(vals))
    end
    mapreduce(r -> g(r, x), _join_max, roots)
end

@inline logdensity_rel_def(J::MeasureJoin, ν, x) = _log_djoin(J, ν, x)
@inline logdensity_rel_def(ν, J::MeasureJoin, x) = -_log_djoin(J, ν, x)
struct _InvJoinRelLogd{K} <: Function
    K::K
end
@inline (f::_InvJoinRelLogd)(r, x) =
    _masked_logd(-_log_djoin(f.K, r, x), insupportof(r, x))
@inline logdensity_rel_def(J::MeasureJoin, K::MeasureJoin, x) =
    _max_logd(_InvJoinRelLogd(K), J.roots, x)

# Joins of roots of one kind have that kind (see `_root_kind`):
@inline _root_kind(J::MeasureJoin) = _common_root_kind(J.roots)
@inline _lebesgue_logd(J::MeasureJoin, x) = _max_logd(_lebesgue_logd, J.roots, x)
@inline function _atom_free(J::MeasureJoin)
    rs = J.roots
    if rs isa AbstractArray
        isempty(rs) && return true
        A = Core.Compiler.return_type(_atom_free, Tuple{eltype(rs)})
        Base.issingletontype(A) && return instance(A)
        _is_host_array(rs) || return !_any_component((r, _) -> !_atom_free(r), rs, false)
    end
    all(_atom_free, rs)
end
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
@inline function _logsumexp_components(ℓs::Tuple)
    m = reduce(max, ℓs)
    m_finite = ifelse(isfinite(m), m, zero(m))
    m_finite + log(sum(map(ℓ -> exp(ℓ - m_finite), ℓs)))
end
@inline function _logsumexp_components(ℓs::AbstractArray)
    m = maximum(ℓs)
    m_finite = ifelse(isfinite(m), m, zero(m))
    m_finite + log(sum(exp.(ℓs .- m_finite)))
end


# Mergeable `log1p`-based log-sum-exp accumulator representing
# `exp(m) * (1 + r)` with identity `(-Inf, 0)`:
struct _LogSumAcc{T}
    m::T
    r::T

    @inline function _LogSumAcc(m, r)
        m, r = promote(m, r)
        new{typeof(m)}(m, r)
    end
end

@inline _lse_singleton(ℓ) = _LogSumAcc(ℓ, zero(ℓ))

@inline function _lse_step(am, ar, bm)
    am, bm, ar = promote(am, bm, ar)
    swap = bm > am
    hi_m = ifelse(swap, bm, am)
    lo_m = ifelse(swap, am, bm)
    finite_hi = isfinite(hi_m)
    safe_hi = ifelse(finite_hi, hi_m, zero(hi_m))
    safe_lo = ifelse(finite_hi, lo_m, oftype(lo_m, -Inf))
    e = exp(safe_lo - safe_hi)
    r_raw = ifelse(swap, muladd(ar, e, e), ar + e)
    any_nan = isnan(am) | isnan(bm)
    nan_val = ifelse(isnan(am), am, bm)
    ifelse(any_nan, nan_val, hi_m), ifelse(any_nan, nan_val, r_raw)
end

@inline _lse_add(a::_LogSumAcc, ℓ) = _LogSumAcc(_lse_step(a.m, a.r, ℓ)...)

@inline function _lse_merge(a::_LogSumAcc, b::_LogSumAcc)
    am, bm, ar, br = promote(a.m, b.m, a.r, b.r)
    swap = bm > am
    hi_m = ifelse(swap, bm, am)
    lo_m = ifelse(swap, am, bm)
    hi_r = ifelse(swap, br, ar)
    lo_r = ifelse(swap, ar, br)
    finite_hi = isfinite(hi_m)
    safe_hi = ifelse(finite_hi, hi_m, zero(hi_m))
    safe_lo = ifelse(finite_hi, lo_m, oftype(lo_m, -Inf))
    e = exp(safe_lo - safe_hi)
    r_raw = hi_r + muladd(lo_r, e, e)
    any_nan = isnan(am) | isnan(bm)
    nan_val = ifelse(isnan(am), am, bm)
    _LogSumAcc(ifelse(any_nan, nan_val, hi_m), ifelse(any_nan, nan_val, r_raw))
end

@inline _lse_finish(a::_LogSumAcc) = a.m + log1p(a.r)

@inline _lse_tuple(ℓs::Tuple{Any}) = only(ℓs)
@inline _lse_tuple(ℓs::Tuple{Any,Any}) = _lse_finish(_lse_add(_lse_singleton(ℓs[1]), ℓs[2]))
@inline _lse_tuple(ℓs::Tuple{Any,Any,Any}) =
    _lse_finish(_lse_add(_lse_add(_lse_singleton(ℓs[1]), ℓs[2]), ℓs[3]))
@inline _lse_tuple(ℓs::Tuple) = _lse_finish(_lse_tuple_tree(ℓs))

@generated function _lse_tuple_tree(ℓs::NTuple{N,Any}) where {N}
    function build(lo, hi)
        lo == hi && return :(_lse_singleton(ℓs[$lo]))
        lo + 1 == hi && return :(_lse_add(_lse_singleton(ℓs[$lo]), ℓs[$hi]))
        mid = (lo + hi) >> 1
        :(_lse_merge($(build(lo, mid)), $(build(mid + 1, hi))))
    end
    Expr(:block, Expr(:meta, :inline), build(1, N))
end

@inline _lse_values(ℓs::Number...) = _lse_tuple(ℓs)

@inline function _lse_mapreduce(f::F, cs::AbstractArray, x) where {F}
    isempty(cs) && return _neg_inf_logd(x)
    acc = _lse_singleton(f(@inbounds(cs[firstindex(cs)])))
    for i in Iterators.drop(eachindex(cs), 1)
        acc = _lse_add(acc, f(@inbounds(cs[i])))
    end
    _lse_finish(acc)
end

# Collection-level reference summaries and evaluation plans:
@inline _collection_ref_summary(::Type) = _UnknownRef()
@inline _collection_ref_summary(::Type{Tuple{}}) = _TrivialRef()
@inline _collection_ref_summary(::Type{C}) where {N,C<:NTuple{N,Any}} =
    tuple_type_mapreduce(_type_ref_summary, _combine_ref, C)
@inline _collection_ref_summary(::Type{NamedTuple{names,T}}) where {names,T} =
    _collection_ref_summary(T)
@inline _collection_ref_summary(::Type{C}) where {C<:AbstractArray} =
    _type_ref_summary(eltype(C))

@inline function _ref_descriptor(::Type{<:SuperpositionMeasure{C}}) where {C}
    s = _collection_ref_summary(C)
    s isa Union{_MixedAtomicLebesgue,_MixedProductStrata} ? _UnknownRef() : s
end

@inline _root_insupport(μ::SuperpositionMeasure, x) =
    _any_component(_root_insupport, values(μ.components), x)

struct _DirectSum end
struct _StratifiedAtomicLebesgue{K} end
struct _StratifiedProduct{D,names} end
struct _GeneralSuperposition end

@inline _superpos_plan(::Type{C}) where {C} = _plan_for_summary(_collection_ref_summary(C))
@inline _plan_for_summary(::Any) = _DirectSum()
@inline _plan_for_summary(::_UnknownRef) = _GeneralSuperposition()
@inline _plan_for_summary(::_MixedAtomicLebesgue{K}) where {K} =
    _StratifiedAtomicLebesgue{K}()
@inline _plan_for_summary(::_MixedProductStrata{D,names}) where {D,names} =
    _StratifiedProduct{D,names}()

# The density of a superposition relative to the join of the component
# roots, in log space: each component contributes its own density, divided
# by the density of the join relative to its own root. Components with
# compatible unit-density roots add their densities directly without
# constructing the join:
@inline function logdensity_def(s::SuperpositionMeasure, x)
    cs = values(s.components)
    _superpos_logd(_superpos_plan(typeof(cs)), cs, x)
end

# Each component already checks its own support and returns -Inf outside.
@inline logdensityof_impl(s::SuperpositionMeasure, x) = logdensity_def(s, x)
@inline unsafe_logdensityof(s::SuperpositionMeasure, x) = logdensity_def(s, x)

# Direct-sum kernels:
@inline _superpos_logd(::_DirectSum, ::Tuple{}, x) = _neg_inf_logd(x)
@inline _superpos_logd(::_DirectSum, cs::Tuple{Any}, x) = _component_logd(only(cs), x)
@inline _superpos_logd(::_DirectSum, cs::Tuple, x) =
    _lse_tuple(map(c -> _component_logd(c, x), cs))
@inline _superpos_logd(::_DirectSum, cs::AbstractArray, x) =
    _is_host_array(cs) ? _direct_lse_array(cs, x) : _device_components_direct_lse(cs, x)

_direct_lse_array(cs::AbstractArray, x) = _lse_mapreduce(c -> _component_logd(c, x), cs, x)

function _device_components_direct_lse(cs::AbstractArray, x)
    isempty(cs) && return _neg_inf_logd(x)
    scores = x isa Union{Number,AbstractArray{<:Number}} ?
        logdensities(cs, x) :
        _map_components(_component_logd, cs, x)
    _logsumexp_components(scores)
end

@inline _selected_logd(keep, c, x) =
    _select(keep, () -> _component_logd(c, x), () -> _neg_inf_logd(x))

struct _SelectedLogd{X} <: Function
    x::X
end
@inline (f::_SelectedLogd)(c, keep) = _selected_logd(keep, c, f.x)

# Stratified atomic and unit-Lebesgue kernels:
@inline _atomic_lebesgue_stratum(c::M, x) where {M} =
    _atomic_lebesgue_stratum(_type_ref_summary(M), c, x)
@inline _atomic_lebesgue_stratum(::_TrivialRef, ::Any, ::Any) = 0x00
@inline _atomic_lebesgue_stratum(::_UnitCountingRef, c, x) =
    ifelse(_root_insupport(c, x), 0x03, 0x00)
@inline _atomic_lebesgue_stratum(::_UnitLebesgueRef{K,true}, c, x) where {K} =
    ifelse(_root_insupport(c, x), 0x01, 0x00)
@inline function _atomic_lebesgue_stratum(::_UnitLebesgueRef{K,false}, c, x) where {K}
    s = _zero_variate_elements(x) ? 0x03 : 0x01
    ifelse(_root_insupport(c, x), s, 0x00)
end

@inline _zero_variate_elements(x::AbstractArray{<:Number}) = isempty(x)
@inline _zero_variate_elements(x::AbstractArray) =
    isempty(x) || all(_zero_variate_elements, x)
@inline _zero_variate_elements(::Any) = false

@inline function _superpos_logd(::_StratifiedAtomicLebesgue, cs::Tuple, x)
    ps = map(c -> _atomic_lebesgue_stratum(c, x), cs)
    pmax = reduce(max, ps)
    _select(
        iszero(pmax),
        () -> _neg_inf_logd(x),
        () -> _lse_tuple(map((c, p) -> _selected_logd(p == pmax, c, x), cs, ps)),
    )
end

function _superpos_logd(::_StratifiedAtomicLebesgue, cs::AbstractArray, x)
    isempty(cs) && return _neg_inf_logd(x)
    _is_host_array(cs) || return _device_stratified_atomic_lse(cs, x)
    pmax = mapreduce(c -> _atomic_lebesgue_stratum(c, x), max, cs)
    _select(
        iszero(pmax),
        () -> _neg_inf_logd(x),
        () -> _lse_mapreduce(cs, x) do c
            _selected_logd(_atomic_lebesgue_stratum(c, x) == pmax, c, x)
        end,
    )
end

function _device_stratified_atomic_lse(cs::AbstractArray, x)
    ps = _map_components(_atomic_lebesgue_stratum, cs, x)
    pmax = maximum(ps)
    scores = _materialize(_marginal_broadcast(_SelectedLogd(x), cs, ps .== pmax))
    _select(iszero(pmax), () -> _neg_inf_logd(x), () -> _logsumexp_components(scores))
end

# Stratified product bitmask kernels. `0` is strict bottom (inactive) and
# active atomic-coordinate mask `m` is encoded as `(m << 1) | 1`, so active
# volume (`m == 0`, encoded `1`) sits strictly above inactive `0`:
@inline _bitmask_stratum(mask::UInt64) = (mask << 1) | UInt64(1)
@inline _join_strata(a, b) = |(promote(a, b)...)
@inline _strictly_dominated(p, q) = ((p | q) == q) & (p != q)

@inline _product_stratum(c::M, x) where {M} = _product_stratum(_type_ref_summary(M), c, x)
@inline _product_stratum(::_TrivialRef, ::Any, ::Any) = UInt64(0)
@inline _product_stratum(::_ProductStratumRef{D,names,M}, c, x) where {D,names,M} =
    ifelse(_root_insupport(c, x), _bitmask_stratum(M), UInt64(0))

@inline function _superpos_logd(::_StratifiedProduct, cs::Tuple, x)
    ps = map(c -> _product_stratum(c, x), cs)
    ptop = reduce(_join_strata, ps)
    attained = iszero(ptop) | mapreduce(p -> p == ptop, |, ps)
    _select(
        attained,
        () -> _select(
            iszero(ptop),
            () -> _neg_inf_logd(x),
            () -> _lse_tuple(map((c, p) -> _selected_logd(p == ptop, c, x), cs, ps)),
        ),
        () -> _unattained_product_tuple(cs, ps, x),
    )
end

@inline function _unattained_product_tuple(cs::Tuple, ps::Tuple, x)
    z = _neg_inf_logd(x)
    conflict = _any_unattained_conflict(cs, ps, ps, x)
    ifelse(conflict, oftype(z, NaN), z)
end

@inline _any_unattained_conflict(::Tuple{}, ::Tuple{}, ::Tuple, ::Any) = false
@inline function _any_unattained_conflict(cs::Tuple, ps_rem::Tuple, ps_all::Tuple, x)
    c, p = first(cs), first(ps_rem)
    undom = !iszero(p) & !mapreduce(q -> _strictly_dominated(p, q), |, ps_all; init = false)
    here = _select(undom, () -> !isneginf(_component_logd(c, x)), () -> false)
    here | _any_unattained_conflict(Base.tail(cs), Base.tail(ps_rem), ps_all, x)
end

function _superpos_logd(::_StratifiedProduct, cs::AbstractArray, x)
    isempty(cs) && return _neg_inf_logd(x)
    _is_host_array(cs) || return _device_stratified_product_lse(cs, x)
    ptop = mapreduce(c -> _product_stratum(c, x), _join_strata, cs)
    attained = iszero(ptop) | mapreduce(c -> _product_stratum(c, x) == ptop, |, cs)
    _select(
        attained,
        () -> _select(
            iszero(ptop),
            () -> _neg_inf_logd(x),
            () -> _lse_mapreduce(cs, x) do c
                _selected_logd(_product_stratum(c, x) == ptop, c, x)
            end,
        ),
        () -> _unattained_product_array(cs, x),
    )
end

function _unattained_product_array(cs::AbstractArray, x)
    z = _neg_inf_logd(x)
    conflict = mapreduce(|, cs; init = false) do c
        p = _product_stratum(c, x)
        undom = !iszero(p) & !mapreduce(
            d -> _strictly_dominated(p, _product_stratum(d, x)),
            |,
            cs;
            init = false,
        )
        _select(undom, () -> !isneginf(_component_logd(c, x)), () -> false)
    end
    ifelse(conflict, oftype(z, NaN), z)
end

function _device_stratified_product_lse(cs::AbstractArray, x)
    ps = _map_components(_product_stratum, cs, x)
    ptop = reduce(|, ps; init = zero(eltype(ps)))
    attained = iszero(ptop) | any(ps .== ptop)
    scores = _materialize(_marginal_broadcast(_SelectedLogd(x), cs, ps .== ptop))
    _select(
        attained,
        () -> _select(
            iszero(ptop),
            () -> _neg_inf_logd(x),
            () -> _logsumexp_components(scores),
        ),
        () -> _device_unattained_product_lse(cs, ps, x),
    )
end

function _device_unattained_product_lse(cs::AbstractArray, ps::AbstractArray, x)
    z = _neg_inf_logd(x)
    pv = vec(ps)
    dom = vec(any(_strictly_dominated.(pv, reshape(pv, 1, length(pv))); dims = 2))
    keep = (.!iszero.(pv)) .& (.!dom)
    scores = _materialize(_marginal_broadcast(_SelectedLogd(x), vec(cs), keep))
    conflict = any(.!isneginf.(scores))
    ifelse(conflict, oftype(z, NaN), z)
end

# General fallback for dynamic or local roots (`Bind`), custom relative
# densities, and opaque roots whose equality requires runtime value checks:
function _superpos_logd(::_GeneralSuperposition, cs, x)
    isempty(cs) && return _neg_inf_logd(x)
    if cs isa AbstractArray && _is_host_array(cs)
        plan = @_adignore _runtime_array_plan(cs)
        plan === _DirectSum() && return _superpos_logd(_DirectSum(), cs, x)
        if plan === _StratifiedAtomicLebesgue{0}()
            return _superpos_logd(_StratifiedAtomicLebesgue{0}(), cs, x)
        end
        plan === _GeneralSuperposition() || return _superpos_logd(plan, cs, x)
    end
    # A join of singleton roots is known from its type, without building the roots:
    J = Core.Compiler.return_type(_local_root_join, Tuple{typeof(cs),typeof(x)})
    join = Base.issingletontype(J) ? instance(J) : _local_root_join(cs, x)
    _superpos_join_logd(cs, join, x)
end

_local_root_join(cs, x) = _measure_join(map(c -> rootmeasure(localmeasure(c, x)), cs))

function _runtime_array_plan(cs::AbstractArray)
    d = _type_ref_summary(typeof(@inbounds(cs[firstindex(cs)])))
    for i in Iterators.drop(eachindex(cs), 1)
        d === _UnknownRef() && break
        d = _combine_ref(d, _type_ref_summary(typeof(@inbounds(cs[i]))))
    end
    _plan_for_summary(d)
end

struct _PlannedPointLogd{P} <: Function
    plan::P
end
@inline (f::_PlannedPointLogd)(s::SuperpositionMeasure, x) =
    _superpos_logd(f.plan, values(s.components), x)

# Components with a common unit-density reference are evaluated over the
# whole batch and accumulated in place on the host:
@inline function batched_logdensityof_impl(
    s::SuperpositionMeasure,
    X::AbstractArray{<:Number},
)
    k = _stream_ndims(s)
    cs = values(s.components)
    if k isa NoMSpaceElementSize && cs isa AbstractArray &&
            !isempty(cs) && _is_host_array(cs)
        k1, plan = @_adignore _runtime_rank_and_plan(cs)
        k1 === static(0) && return _batched_runtime_rank(s, cs, X, static(0), plan)
        k1 === static(1) && return _batched_runtime_rank(s, cs, X, static(1), plan)
        k1 isa StaticInteger && return _batched_superpos_by_rank(s, cs, X, k1, plan)
    end
    _batched_superpos_by_rank(s, cs, X, k, _superpos_plan(typeof(cs)))
end

@inline function _batched_runtime_rank(s, cs, X, k::StaticInteger{K}, plan) where {K}
    plan === _DirectSum() && return _batched_superpos_by_rank(s, cs, X, k, _DirectSum())
    if plan === _StratifiedAtomicLebesgue{K}()
        return _batched_superpos_by_rank(s, cs, X, k, _StratifiedAtomicLebesgue{K}())
    end
    _batched_superpos_by_rank(s, cs, X, k, plan)
end

function _runtime_rank_and_plan(cs::AbstractArray)
    i0 = firstindex(cs)
    k1 = _stream_ndims(@inbounds(cs[i0]))
    k1 isa StaticInteger || return nothing, _GeneralSuperposition()
    d = _type_ref_summary(typeof(@inbounds(cs[i0])))
    for i in Iterators.drop(eachindex(cs), 1)
        c = @inbounds cs[i]
        _stream_ndims(c) === k1 || return nothing, _GeneralSuperposition()
        d === _UnknownRef() || (d = _combine_ref(d, _type_ref_summary(typeof(c))))
    end
    k1, _plan_for_summary(d)
end

@inline function _batched_superpos_by_rank(s, cs, X, k, plan)
    if plan === _DirectSum() && k isa StaticInteger && 0 <= k < ndims(X)
        return _batched_direct_lse(s, cs, X, k)
    elseif k isa StaticInteger && 0 < k < ndims(X) && !_is_host_array(X) &&
            (cs isa Tuple || _is_host_array(cs)) && _all_roots_equal(basemeasure(s))
        scores = map(c -> logdensities(c, X), cs)
        if all(a -> a isa AbstractArray && !_is_host_array(a), scores)
            return _functional_batched_lse_scores(scores)
        end
    end
    f = plan === _GeneralSuperposition() ? logdensityof_impl : _PlannedPointLogd(plan)
    _default_batched_kernel(f, s, X, k)
end

@inline _is_host_batch(A::AbstractArray) = _is_host_array(A)
@inline _is_host_batch(bc::Broadcast.Broadcasted) =
    _is_host_unit(get_compute_unit(bc.f)) && all(_is_host_batch_arg, bc.args)
@inline _is_host_batch(::Any) = false
@inline _is_host_batch_arg(A::AbstractArray) = _is_host_array(A)
@inline _is_host_batch_arg(bc::Broadcast.Broadcasted) = _is_host_batch(bc)
@inline _is_host_batch_arg(x) = _is_host_unit(get_compute_unit(x))

@inline _batched_direct_lse(
    ::SuperpositionMeasure,
    cs::Tuple{Any},
    X::AbstractArray,
    ::StaticInteger,
) = _checked_batched_kernel(logdensityof_impl, only(cs), X)
@inline function _batched_direct_lse(
    s::SuperpositionMeasure,
    cs::Tuple,
    X::AbstractArray,
    k::StaticInteger{K},
) where {K}
    scores = map(c -> _checked_batched_kernel(logdensityof_impl, c, X), cs)
    if K > 0 && !_is_host_array(X) && any(_is_host_batch, scores)
        return _default_batched_kernel(logdensityof_impl, s, X, k)
    end
    Broadcast.instantiate(Broadcast.broadcasted(_lse_values, scores...))
end

function _batched_direct_lse(
    s::SuperpositionMeasure,
    cs::AbstractArray,
    X::AbstractArray,
    k::StaticInteger{K},
) where {K}
    if isempty(cs)
        ax = ntuple(i -> axes(X, K + i), Val(ndims(X) - K))
        out = similar(X, _logd_numtype(X), ax)
        fill!(out, _neg_inf_logd(X))
        out
    elseif !_is_host_array(cs)
        K == 0 && return _device_array_components_batched_lse(cs, X)
        _default_batched_kernel(logdensityof_impl, s, X, k)
    elseif _is_host_array(X)
        _host_batched_direct_lse(cs, X)
    else
        _device_batch_direct_lse(s, cs, X, k)
    end
end

function _device_batch_direct_lse(
    s::SuperpositionMeasure,
    cs::AbstractArray,
    X::AbstractArray,
    k::StaticInteger{K},
) where {K}
    if K > 0
        scores = map(
            c -> _materialize(_checked_batched_kernel(logdensityof_impl, c, X)),
            cs,
        )
        if any(_is_host_batch, scores)
            return _default_batched_kernel(logdensityof_impl, s, X, k)
        end
        return _functional_batched_lse_scores(scores)
    end
    _functional_batched_direct_lse(cs, X)
end

function _device_array_components_batched_lse(cs::AbstractArray, X::AbstractArray)
    scores = _materialize(_measures_ld(vec(cs), reshape(X, 1, size(X)...)))
    m = maximum(scores; dims = 1)
    m_fin = ifelse.(isfinite.(m), m, zero.(m))
    res = m_fin .+ log.(sum(exp.(scores .- m_fin); dims = 1))
    dropdims(res; dims = 1)
end

@inline _lse_step_r(am, ar, bm) = last(_lse_step(am, ar, bm))
@inline _lse_step_m(am, bm) = first(_lse_step(am, zero(am), bm))

function _functional_batched_lse(f::F, items::AbstractArray) where {F}
    m = f(@inbounds(items[firstindex(items)]))
    length(items) == 1 && return m
    r = zero(m)
    for i in Iterators.drop(eachindex(items), 1)
        ℓ = f(@inbounds(items[i]))
        r = _materialize(Broadcast.instantiate(Broadcast.broadcasted(_lse_step_r, m, r, ℓ)))
        m = _materialize(Broadcast.instantiate(Broadcast.broadcasted(_lse_step_m, m, ℓ)))
    end
    fin = Broadcast.instantiate(Broadcast.broadcasted((mi, ri) -> mi + log1p(ri), m, r))
    _materialize(fin)
end

_functional_batched_direct_lse(cs::AbstractArray, X::AbstractArray) =
    _functional_batched_lse(
        c -> _materialize(_checked_batched_kernel(logdensityof_impl, c, X)),
        cs,
    )

_functional_batched_lse_scores(scores::Tuple) =
    Broadcast.instantiate(Broadcast.broadcasted(_lse_values, scores...))
_functional_batched_lse_scores(scores::AbstractArray) =
    _functional_batched_lse(identity, scores)

@inline _dynamic_float_eltype(::Type{<:Union{StaticInteger,StaticFloat64}}) = Float64
@inline _dynamic_float_eltype(::Type{T}) where {T} =
    isconcretetype(T) && T <: Number ? typeof(float(dynamic(zero(T)))) : T
@inline function _as_dynamic_float_batch(A::AbstractArray{T}) where {T}
    U = _dynamic_float_eltype(T)
    isconcretetype(U) && T === U ? A : map(x -> float(dynamic(x)), A)
end

@noinline function _materialized_component_batch(c, X)
    ℓ = _checked_batched_kernel(logdensityof_impl, c, X)
    m0 = _materialize(ℓ)
    y = _as_dynamic_float_batch(m0)
    (ℓ isa _LazyBroadcast || y !== m0) && y isa Array ? y : copy(y)
end
@inline _component_batch(::AbstractArray{M}, c, X) where {M} =
    isconcretetype(M) ?
        _checked_batched_kernel(logdensityof_impl, c, X) :
        _materialized_component_batch(c, X)

function _host_batched_direct_lse(cs::AbstractArray, X::AbstractArray)
    i0 = firstindex(cs)
    ℓ1 = _component_batch(cs, @inbounds(cs[i0]), X)
    _is_host_batch(ℓ1) || return _functional_batched_direct_lse(cs, X)
    raw0 = _materialize(ℓ1)
    _is_host_batch(raw0) || return _functional_batched_direct_lse(cs, X)
    m0 = _as_dynamic_float_batch(raw0)
    length(cs) == 1 && return m0
    T0 = _dynamic_float_eltype(eltype(m0))
    owns_m0 = (ℓ1 isa _LazyBroadcast || m0 !== raw0 || !isconcretetype(eltype(cs))) &&
        m0 isa Array{T0}
    m = if isconcretetype(T0) && owns_m0
        m0
    else
        m_buf = similar(m0, T0)
        copyto!(m_buf, m0)
        m_buf
    end
    r = if isconcretetype(T0)
        r_buf = similar(m, T0)
        fill!(r_buf, zero(T0))
        r_buf
    else
        copyto!(similar(m, T0), Iterators.map(zero, m))
    end
    for i in Iterators.drop(eachindex(cs), 1)
        ℓ = _component_batch(cs, @inbounds(cs[i]), X)
        _is_host_batch(ℓ) || return _functional_batched_direct_lse(cs, X)
        m, r = _host_lse_accumulate!(m, r, ℓ)
    end
    if isconcretetype(eltype(m))
        @inbounds @simd for idx in eachindex(m, r)
            m[idx] = m[idx] + log1p(r[idx])
        end
        return m
    end
    map((mi, ri) -> mi + log1p(ri), m, r)
end

@inline _bc_eltype(A::AbstractArray) = eltype(A)
@inline _bc_eltype(bc::Broadcast.Broadcasted) = Broadcast.combine_eltypes(bc.f, bc.args)

@inline function _host_lse_accumulate!(
    m::AbstractArray{T},
    r::AbstractArray{T},
    ℓ,
) where {T}
    axes(ℓ) == axes(m) || _throw_batch_shape(size(ℓ), size(m))
    S = _dynamic_float_eltype(_bc_eltype(ℓ))
    if isconcretetype(T) && isconcretetype(S) && S <: T
        _host_lse_accumulate_typed!(m, r, ℓ)
        return m, r
    end
    ℓ_mat = _as_dynamic_float_batch(_materialize(ℓ))
    U = _dynamic_float_eltype(promote_type(T, eltype(ℓ_mat)))
    if U === T
        _host_lse_accumulate_typed!(m, r, ℓ_mat)
        return m, r
    end
    m_w, r_w = similar(m, U), similar(r, U)
    copyto!(m_w, m)
    copyto!(r_w, r)
    _host_lse_accumulate_typed!(m_w, r_w, ℓ_mat)
    m_w, r_w
end

@inline function _host_lse_accumulate_typed!(
    m::AbstractArray{T},
    r::AbstractArray{T},
    ℓ::AbstractArray,
) where {T}
    @inbounds for (jm, jl) in zip(eachindex(m, r), eachindex(ℓ))
        acc = _lse_add(_LogSumAcc(m[jm], r[jm]), dynamic(ℓ[jl]))
        m[jm] = convert(T, acc.m)
        r[jm] = convert(T, acc.r)
    end
    return nothing
end

@inline function _host_lse_accumulate_typed!(
    m::AbstractArray{T},
    r::AbstractArray{T},
    ℓ::Broadcast.Broadcasted,
) where {T}
    @inbounds for I in CartesianIndices(axes(m))
        acc = _lse_add(_LogSumAcc(m[I], r[I]), dynamic(ℓ[I]))
        m[I] = convert(T, acc.m)
        r[I] = convert(T, acc.r)
    end
    return nothing
end

@inline _all_roots_equal(::AbstractMeasure) = true
@inline function _all_roots_equal(J::MeasureJoin)
    isempty(J.roots) && return true
    J.equal_roots && return true
    J.roots isa AbstractArray && !_is_host_array(J.roots) && return false
    all(Base.Fix1(_equal_roots, J.roots[begin]), J.roots)
end

_superpos_join_logd(cs, ::Any, x) = _superpos_logd(_DirectSum(), cs, x)
function _superpos_join_logd(cs, J::MeasureJoin, x)
    isempty(cs) && return _neg_inf_logd(x)
    _all_roots_equal(J) && return _superpos_join_logd(cs, nothing, x)
    _logsumexp_components(map(cs, J.roots) do cᵢ, rᵢ
        _rel_to_join(_component_logd(cᵢ, x), _log_djoin(J, rᵢ, x))
    end)
end

@inline _component_logd(c, x) = _dynamic_logd(logdensityof(c, x), x)

# Components without mass at `x` contribute nothing, also where the join
# has no density relative to their root:
@inline _rel_to_join(ℓ, log_dJ) =
    ifelse(isneginf(ℓ) | isposinf(log_dJ), oftype(ℓ, -Inf), ℓ - log_dJ)

@inline _rel_component_logd(μ, β, x) =
    _masked_logd(logdensity_rel(μ, β, x), _relative_support(μ, x))

struct _RelComponentLogd{B} <: Function
    β::B
end
@inline (f::_RelComponentLogd)(μ, x) = _rel_component_logd(μ, f.β, x)

_superpos_logdensity_rel(s::SuperpositionMeasure, β, x) =
    _superpos_rel_reduce(values(s.components), β, x)
@inline _superpos_rel_reduce(::Tuple{}, β, x) = _neg_inf_logd(x)
@inline _superpos_rel_reduce(cs::Tuple, β, x) =
    _lse_tuple(map(μ -> _rel_component_logd(μ, β, x), cs))
function _superpos_rel_reduce(cs::AbstractArray, β, x)
    isempty(cs) && return _neg_inf_logd(x)
    if !_is_host_array(cs)
        scores = _map_components(_RelComponentLogd(β), cs, x)
        return _logsumexp_components(scores)
    end
    _lse_mapreduce(μ -> _rel_component_logd(μ, β, x), cs, x)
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
    cs = μ.components
    if cs isa AbstractArray && !_is_host_array(cs)
        return _pushfwd_with_style(f, μ, _pushfwd_style(style, f, μ), varsize)
    end
    superpose(map(c -> _pushfwd_impl(f, c, style, varsize), cs))
end

function basemeasure(μ::SuperpositionMeasure)
    cs = values(μ.components)
    if cs isa AbstractArray && !_is_host_array(cs)
        R = Core.Compiler.return_type(rootmeasure, Tuple{eltype(cs)})
        Base.issingletontype(R) && return instance(R)
        return _measure_join(_map_components((c, _) -> rootmeasure(c), cs, false))
    end
    _measure_join(map(rootmeasure, cs))
end

# Another component may support x even where the local representative of
# this component extends beyond its support.
function localmeasure(μ::SuperpositionMeasure, x)
    cs = μ.components
    if cs isa AbstractArray && !_is_host_array(cs) &&
            !(_pushfwd_root(μ) isa _LocalRootMeasure)
        return μ
    end
    cs_loc = map(cs) do c
        m = localmeasure(c, x)
        m === c ? c : restrict(Base.Fix1(_relative_support, c), m)
    end
    SuperpositionMeasure(cs_loc)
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

@inline insupportof(d::SuperpositionMeasure, x) =
    _any_component((c, y) -> _insupport_mask(insupportof(c, y)), values(d.components), x)

@inline _relative_support(d::SuperpositionMeasure, x) =
    _any_component(_relative_support, values(d.components), x)

@inline mspace_flatsize(μ::SuperpositionMeasure) = mspace_flatsize(typeof(μ))
@inline mspace_flatsize(J::MeasureJoin) = mspace_flatsize(typeof(J))

testvalue(::Type{T}, J::MeasureJoin) where {T} = testvalue(T, J.roots[begin])

# The variate rank of a superposition (or a join) is the common rank of its
# components, folded pairwise over the component types so that it stays a
# constant:
const _MeasureCollection{C} = Union{SuperpositionMeasure{C},MeasureJoin{C}}

@inline mspace_ndims(::Type{MU}) where {C<:AbstractArray,MU<:_MeasureCollection{C}} =
    eltype(C) === Union{} ? NoMSpaceElementSize{MU}() : mspace_ndims(eltype(C))
@inline mspace_ndims(::Type{MU}) where {MU<:_MeasureCollection{Tuple{}}} =
    NoMSpaceElementSize{MU}()
@inline mspace_ndims(::Type{MU}) where {C<:Tuple,MU<:_MeasureCollection{C}} =
    tuple_type_mapreduce(mspace_ndims, _CommonNDims{MU}(), C)
@inline mspace_ndims(
    ::Type{MU},
) where {names,T<:Tuple,MU<:_MeasureCollection{NamedTuple{names,T}}} =
    tuple_type_mapreduce(mspace_ndims, _CommonNDims{MU}(), T)
@inline mspace_ndims(
    ::Type{MU},
) where {names,MU<:_MeasureCollection{NamedTuple{names,Tuple{}}}} =
    NoMSpaceElementSize{MU}()

@inline stream_ndims(::Type{MU}) where {C<:AbstractArray,MU<:_MeasureCollection{C}} =
    eltype(C) === Union{} ? NoMSpaceElementSize{MU}() : stream_ndims(eltype(C))
@inline stream_ndims(::Type{MU}) where {MU<:_MeasureCollection{Tuple{}}} =
    NoMSpaceElementSize{MU}()
@inline stream_ndims(::Type{MU}) where {C<:Tuple,MU<:_MeasureCollection{C}} =
    tuple_type_mapreduce(stream_ndims, _CommonNDims{MU}(), C)
@inline stream_ndims(
    ::Type{MU},
) where {names,T<:Tuple,MU<:_MeasureCollection{NamedTuple{names,T}}} =
    tuple_type_mapreduce(stream_ndims, _CommonNDims{MU}(), T)
@inline stream_ndims(
    ::Type{MU},
) where {names,MU<:_MeasureCollection{NamedTuple{names,Tuple{}}}} =
    NoMSpaceElementSize{MU}()

struct _CommonNDims{MU} <: Function end
@inline (::_CommonNDims{MU})(a::Integer, b::Integer) where {MU} =
    a == b ? a : NoMSpaceElementSize{MU}()
@inline (::_CommonNDims{MU})(::Any, ::Any) where {MU} = NoMSpaceElementSize{MU}()

@inline mspace_flatsize(::Type{MU}) where {C<:AbstractArray,MU<:_MeasureCollection{C}} =
    eltype(C) === Union{} ?
        NoMSpaceElementSize{MU}() :
        _scalar_or_unknown(MU, mspace_flatsize(eltype(C)))
@inline mspace_flatsize(::Type{MU}) where {MU<:_MeasureCollection{Tuple{}}} =
    NoMSpaceElementSize{MU}()
@inline mspace_flatsize(::Type{MU}) where {C<:Tuple,MU<:_MeasureCollection{C}} =
    _scalar_or_unknown(MU, tuple_type_mapreduce(mspace_flatsize, _common_flatsize, C))
@inline mspace_flatsize(
    ::Type{MU},
) where {names,T<:Tuple,MU<:_MeasureCollection{NamedTuple{names,T}}} =
    _scalar_or_unknown(MU, tuple_type_mapreduce(mspace_flatsize, _common_flatsize, T))
@inline mspace_flatsize(
    ::Type{MU},
) where {names,MU<:_MeasureCollection{NamedTuple{names,Tuple{}}}} =
    NoMSpaceElementSize{MU}()
@inline _common_flatsize(a, b) = a === b ? a : NoMSpaceElementSize{typeof((a, b))}()
