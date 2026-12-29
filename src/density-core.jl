using Tricks: static_method_count

export logdensityof
export logdensity_rel
export logdensity_def

export unsafe_logdensityof
export unsafe_logdensity_rel

export densityof
export density_rel

"""
    logdensityof(m::AbstractMeasure, x)

Compute the log-density of the measure `m` at `x`. Density is always relative,
but `DensityInterface.jl` does not account for this. For compatibility with
this, `logdensityof` for a measure is always implicitly relative to
[`rootmeasure(m)`](@ref rootmeasure).

`logdensityof(m, x)` is implemented via
[`MeasureBase.logdensityof_impl`](@ref), measure types should specialize
`logdensityof_impl` instead of `logdensityof` itself.

To compute log-density relative to `basemeasure(m)` or *define* a log-density
(relative to `basemeasure(m)` or another measure given explicitly), see
`logdensity_def`.

To compute a log-density relative to a specific base-measure, see
`logdensity_rel`.

# Extended help

Variates of the right shape and element type never throw: outside the
support of `m` the result is `-Inf`, also for non-integer values of
measures over counting measures and for infinite values. `NaN` inputs give
`NaN` or `-Inf`. Variates of the wrong shape throw an `ArgumentError`.
Implementations of `logdensityof_impl` and `unsafe_logdensityof` must not
throw outside the support, since support masks evaluate both branches.
"""
@inline logdensityof(μ::AbstractMeasure, x) = _point_ld(logdensityof_impl, μ, x)

"""
    MeasureBase.logdensityof_impl(μ::AbstractMeasure, x)

Implements [`logdensityof(μ, x)`](@ref logdensityof).

Measure types should specialize `logdensityof_impl` instead of
`logdensityof` itself. Implementations must return the log-density of `μ`
at `x` relative to [`rootmeasure(μ)`](@ref) and must handle `x` outside of
the support of `μ` (the result must be `-Inf` then).

The default implementation checks `insupportof(μ, x)` (unless the result is
a [`MeasureBase.NoFastInsupport`](@ref)) and computes the density via
[`unsafe_logdensityof`](@ref).
"""
@inline function logdensityof_impl(μ::MU, x) where {MU<:AbstractMeasure}
    if _has_basemeasure(MU)
        result = _dynamic_logd(unsafe_logdensityof(μ, x), x)
        _checksupport(insupportof(μ, x), result)
    else
        _ld_without_basemeasure(μ, x)
    end
end

# Log-density kernels return dynamic numbers, never static ones, so that
# automatic differentiation and tracing see ordinary floating point values
# throughout. Constant log-densities follow the precision of numeric variates.
@inline _logd_numtype(x) = float(_logd_realtype(typeof(x)))

# The structural defaults of real_numtype require a numeric type for every component.
# If T and its representative select the same method, promote the components
# here so an opaque label can contribute Bool. A declared trait takes priority.
@inline _numtype_representative(::Type) = Any
@inline _numtype_representative(::Type{<:AbstractArray}) = AbstractArray
@inline _numtype_representative(::Type{<:NamedTuple{N,T}}) where {N,T} = NamedTuple{(),Tuple{}}

@inline _logd_realtype(::Type{Union{}}) = Bool
@inline _logd_realtype(T::Type{<:Real}) = _declared_logd_realtype(T)
@inline function _logd_realtype(::Type{T}) where {T}
    S = _numtype_representative(T)
    if static_method_count(real_numtype, Tuple{Union{Type{T},Type{S}}}) == 1
        return T isa Union ? _abstract_logd_realtype(T) : _structural_logd_realtype(T)
    end
    return _declared_logd_realtype(T)
end
@inline function _declared_logd_realtype(T)
    R = real_numtype(T)
    return isconcretetype(R) ? R : _abstract_logd_realtype(R)
end
@inline _abstract_logd_realtype(T::Type) =
    T isa Union ? promote_type(_logd_realtype(T.a), _logd_realtype(T.b)) : Bool
@inline _structural_logd_realtype(T::Type{<:AbstractArray}) = _logd_realtype(eltype(T))
@inline _structural_logd_realtype(::Type{<:NamedTuple{N,T}}) where {N,T} = _logd_realtype(T)
@inline _structural_logd_realtype(T::Type{<:NTuple{N,Any}}) where {N} =
    tuple_type_mapreduce(_logd_realtype, promote_type, T)
@inline _structural_logd_realtype(T) =
    T isa DataType ? mapreduce(_logd_typeparameter, promote_type, Tuple(T.parameters); init = Bool) : Bool
@inline function _logd_typeparameter(p)
    T = Base.unwrapva(p)
    return T isa Type ? _logd_realtype(T) : Bool
end
@inline _dynamic_logd(ℓ, x) = dynamic(ℓ)
@inline _neg_inf_logd(x) = _logd_numtype(x)(-Inf)

# Support checks as masks: `NoFastInsupport` means the density is evaluated
# unconditionally.
@inline _insupport_mask(ins) = ins == true
@inline _insupport_mask(::NoFastInsupport) = true

# Support checks as booleans, keeping `NoFastInsupport`:
@inline _insupport_bool(ins) = ins == true
@inline _insupport_bool(ins::NoFastInsupport) = ins

# Combining support checks of components: a known result dominates
# `NoFastInsupport`, it is exact where false and a mask (the density is
# evaluated) where true:
@inline _insupport_and(a, b) = _insupport_bool(a) & _insupport_bool(b)
@inline _insupport_and(::NoFastInsupport, b) = _insupport_bool(b)
@inline _insupport_and(a, ::NoFastInsupport) = _insupport_bool(a)
@inline _insupport_and(a::NoFastInsupport, ::NoFastInsupport) = a

@inline _checksupport(cond, result) = ifelse(_insupport_mask(cond), result, oftype(result, -Inf))

# Transports of variates outside the support of the source measure give
# NaN. Both branches are evaluated, formulas must not throw outside the
# support:
@inline _nan_outside(μ, x, y) = ifelse(_insupport_mask(insupportof(μ, x)), y, oftype(y, NaN))

# On the floating-point grid the endpoints of the unit interval stand for
# their nearest interior points (the smallest normal float above zero,
# since devices may flush subnormals, and the grid point below one), so
# that quantiles stay finite, and tail probabilities in log-space
# conversions never underflow to zero:
@inline _unit_interior(p) = (q = float(p); clamp(q, _unit_bounds(q)...))
@inline _unit_bounds(p) = (_prob_floor(p), prevfloat(one(p)))
@inline _positive_prob(p) = max(p, _prob_floor(p))
@inline _prob_floor(p) = floatmin(typeof(one(p)))

"""
    MeasureBase.logdensityof_with_rest(μ::AbstractMeasure, x)

Consume the variate of `μ` at the beginning of the flat vector stream `x`
(or the named entries of the `NamedTuple` `x`) and compute its log-density.

Returns a tuple `(ℓ, x_μ, x_rest)` of the log-density, the consumed variate
`x_μ` and the unconsumed rest of `x`. Measures whose variates have a fixed
size consume that size (see [`MeasureBase.mspace_flatsize`](@ref) and
[`MeasureBase.some_mspace_elsize`](@ref)), measures with variates of
value-dependent size implement the consumption themselves. Batches of
streams are consumed by [`MeasureBase.batched_logdensityof_with_rest`](@ref).
A measure may specialize this method for its own stream type and return a remainder
supporting `isempty`. A tree-valued measure can also score trees directly
with [`MeasureBase.logdensityof_impl`](@ref).
"""
function logdensityof_with_rest end

function logdensityof_with_rest(μ::AbstractMeasure, x::AbstractVector)
    a, x_rest = _consume_from_stream(x, _stream_consume_size(μ))
    return _point_ld(logdensityof_impl, μ, a), a, x_rest
end

function logdensityof_with_rest(μ::AbstractMeasure, x::NamedTuple)
    a, x_rest = _split_after(x, Val(_mspace_names(μ)))
    return logdensityof_impl(μ, a), a, x_rest
end

@inline _stream_consume_size(μ) = _stream_consume_size(μ, mspace_flatsize(μ))
@inline _stream_consume_size(μ, sz::SizeLike) = sz
@inline _stream_consume_size(μ, ::NoMSpaceElementSize) = some_mspace_elsize(μ)

_mspace_names(μ::AbstractMeasure) = keys(testvalue(μ))


"""
    localmeasure(m::AbstractMeasure, x)::AbstractMeasure

Return a measure that behaves like `m` in the infinitesimal neighborhood
of `x` in respect to density calculation.

Note that the resulting measure may not be well defined outside of the
infinitesimal neighborhood of `x`.

For most measure types simply returns `m` itself. [`mbind`](@ref),
for example, generates measures for which `localmeasure(m, x)` depends
on `x`.
"""
localmeasure(m::AbstractMeasure, x) = m
export localmeasure


"""
    MeasureBase.transportmeasure(m::AbstractMeasure, x)::AbstractMeasure

Return a measure that behaves like `m` in the infinitesimal neighborhood
of `x` in respect to both transport and density calculation.

Note that the resulting measure may not be well defined outside of the
infinitesimal neighborhood of `x`.

For most measure types simply returns `m` itself. [`mbind`](@ref),
for example, generates measures for which `transportmeasure(m, x)` depends
on `x`.
"""
transportmeasure(m::AbstractMeasure, x) = m

export unsafe_logdensityof

# https://discourse.julialang.org/t/counting-iterations-to-a-type-fixpoint/75876/10?u=cscherrer
"""
    unsafe_logdensityof(m, x)

Compute the log-density of the measure `m` at `x` relative to `rootmeasure(m)`.
This is "unsafe" because it does not check `insupportof(m, x)`.

See also `logdensityof`.
"""
@inline function unsafe_logdensityof(μ::AbstractMeasure, x)
    μ_local = localmeasure(μ, x)
    # Extra dispatch boundary to reduce number of required specializations of implementation:
    return _unsafe_logdensityof_local(μ_local, x)
end

# Mapping the heterogeneous chain first keeps the score type inferable in device kernels.
@inline _unsafe_logdensityof_local(μ, x) =
    reduce(+, map(b -> logdensity_def(b, x), basemeasure_sequence(μ)))

"""
    logdensity_rel(m1, m2, x)

Compute the log-density of `m1` relative to `m2` at `x`.

Outside the support of `m2` the result is `+Inf` if `x` is in the support of
`m1`, and `NaN` if it is in neither support. Outside the support of `m1` but
inside the support of `m2` it is `-Inf`. If `x` is known to be in the support
of both, it can be more efficient to call `unsafe_logdensity_rel`.
"""
@inline function logdensity_rel(μ, ν, x)
    inμ = _relative_support(μ, x)
    inν = _relative_support(ν, x)
    _select(
        inμ & inν,
        () -> _dynamic_logd(unsafe_logdensity_rel(μ, ν, x), x),
        () -> _logd_rel_outside(inμ, inν, _logd_numtype(x)),
    )
end

@inline _relative_support(μ, x) = _relative_support(μ, x, insupportof(μ, x))
@inline _relative_support(μ, x, ins) = _insupport_mask(ins)

@inline _logd_rel_outside(inμ, inν, ::Type{T}) where {T} = ifelse(inμ, T(Inf), ifelse(inν, T(-Inf), T(NaN)))

"""
    unsafe_logdensity_rel(m1, m2, x)

Compute the log-density of `m1` relative to `m2` at `x`, assuming `x` is
known to be in the support of both `m1` and `m2`.

See also `logdensity_rel`.
"""
@inline function unsafe_logdensity_rel(μ::AbstractMeasure, ν::AbstractMeasure, x)
    # Localization can replace a public measure by its underlying reference.
    r = _try_logdensity_rel(μ, ν, x)
    r isa _NoLogdensityRel || return r
    μ_local = localmeasure(μ, x)
    ν_local = localmeasure(ν, x)
    return logdensity_def(μ_local, ν_local, x)
end

# No direct relative density applies to this pair of measures at the variate.
struct _NoLogdensityRel end

"""
    MeasureBase.logdensity_rel_def(μ, ν, x)

Specialization point for the log-density of `μ` relative to `ν` at `x`.

Measure types may add methods for pairs of measure types whose relative
density can be computed directly. The generic implementation of
[`logdensity_def(μ, ν, x)`](@ref logdensity_def) uses the specialized
pair reached by the fewest base-measure steps in total. Powers of the
same shape sum their factors' relative log densities.

Do not call `logdensity_rel_def` directly, call
[`logdensity_rel`](@ref) (or `logdensity_def`) instead.
"""
function logdensity_rel_def end

@inline _has_logdensity_rel_def(::Type{M}, ::Type{N}, ::Type{X}) where {M,N,X} =
    @_adignore Core._hasmethod(logdensity_rel_def, Tuple{M,N,X})
@inline function _try_logdensity_rel(μ::M, ν::N, x::X) where {M,N,X}
    _has_logdensity_rel_def(M, N, X) ? logdensity_rel_def(μ, ν, x) : _NoLogdensityRel()
end

# Unroll the search so that dispatch eliminates unsuccessful checks. Evaluate
# the one-sided densities only along the prefixes leading to the selected pair.
@inline function logdensity_def(μ, ν, x)
    r = _try_logdensity_rel(μ, ν, x)
    r isa _NoLogdensityRel || return r
    _logdensity_rel_descent(μ, basemeasure_depth(μ), ν, basemeasure_depth(ν), x)
end

@generated function _logdensity_rel_descent(
    μ,
    ::StaticInteger{M},
    ν,
    ::StaticInteger{N},
    x,
) where {M,N}
    μat(i) = iszero(i) ? :μ : Symbol(:μ_, i)
    νat(j) = iszero(j) ? :ν : Symbol(:ν_, j)
    μprefix(i) = Symbol(:μprefix_, i)
    νprefix(j) = Symbol(:νprefix_, j)
    prog = Expr(:block, Expr(:meta, :inline), :(μprefix_0 = ()), :(νprefix_0 = ()))
    for steps in 1:(M+N), j in max(0, steps-M):min(steps, N)
        i = steps - j
        if j == 0
            push!(prog.args, :($(μprefix(i)) = ($(μprefix(i-1))..., $(μat(i-1)))))
            push!(prog.args, :($(μat(i)) = basemeasure($(μat(i-1)))))
        end
        if i == 0
            push!(prog.args, :($(νprefix(j)) = ($(νprefix(j-1))..., $(νat(j-1)))))
            push!(prog.args, :($(νat(j)) = basemeasure($(νat(j-1)))))
        end
        push!(prog.args, :(r = _try_logdensity_rel($(μat(i)), $(νat(j)), x)))
        push!(prog.args, :(r isa _NoLogdensityRel || return _relative_prefixes($(μprefix(i)), $(νprefix(j)), r, x)))
    end
    μroot, νroot = μat(M), νat(N)
    push!(prog.args, :(r = _root_logdensity_rel($μroot, $νroot, x)))
    if M + N > 0
        # A singular root ratio takes precedence over a divergent density at an atom.
        push!(prog.args, :(_atomic_continuous_pair(_root_kind($μroot), _root_kind($νroot)) && return r))
    end
    push!(prog.args, :(return _relative_prefixes($(μprefix(M)), $(νprefix(N)), r, x)))
    return prog
end

# Assemble the one-sided terms only for the selected pair of prefixes.
@generated function _relative_prefixes(μs::M, νs::N, r, x) where {M<:Tuple,N<:Tuple}
    terms = Any[]
    for k in 1:max(fieldcount(M), fieldcount(N))
        k <= fieldcount(M) && push!(terms, :(logdensity_def(μs[$k], x)))
        k <= fieldcount(N) && push!(terms, :(-logdensity_def(νs[$k], x)))
    end
    isempty(terms) ? :(r) : :(+($(terms...), r))
end

# Root measures relate through the kind of reference measure they have a
# density relative to. Atomic roots have density one relative to counting
# measure on their atoms, continuous roots the density `_lebesgue_logd(μ, x)`
# relative to Lebesgue measure. Atomic roots are singular relative to
# continuous ones, support checks take care of points that aren't atoms.
# Without a specialized relation, other roots must be equal. A root type
# alone does not determine its measure (e.g. a pushforward carries its map).
struct _AtomicRoot end
struct _ContinuousRoot end
struct _OtherRoot end

@inline _atomic_continuous_pair(::Any, ::Any) = false
@inline _atomic_continuous_pair(::_AtomicRoot, ::_ContinuousRoot) = true
@inline _atomic_continuous_pair(::_ContinuousRoot, ::_AtomicRoot) = true

@inline _root_kind(::Any) = _OtherRoot()

function _lebesgue_logd end

@inline _equal_roots(μ, ν) = isequal(μ, ν)

@inline _root_logdensity_rel(μ, ν, x) = _root_rel(_root_kind(μ), _root_kind(ν), μ, ν, x)

@inline _root_rel(::_AtomicRoot, ::_AtomicRoot, μ, ν, x) = zero(_logd_numtype(x))
@inline _root_rel(::_AtomicRoot, ::_ContinuousRoot, μ, ν, x) = -_neg_inf_logd(x)
@inline _root_rel(::_ContinuousRoot, ::_AtomicRoot, μ, ν, x) = _neg_inf_logd(x)
@inline _root_rel(::_ContinuousRoot, ::_ContinuousRoot, μ, ν, x) = _lebesgue_logd(μ, x) - _lebesgue_logd(ν, x)
@inline function _root_rel(::_OtherRoot, ::_OtherRoot, μ, ν, x)
    _equal_roots(μ, ν) || _throw_no_root_rel(μ, ν)
    return zero(_logd_numtype(x))
end
@inline _root_rel(::Any, ::Any, μ, ν, x) = _throw_no_root_rel(μ, ν)

@noinline function _throw_no_root_rel(μ, ν)
    throw(
        ArgumentError(
            lazy"No method available to compute the log-density between measures with root measures of type $(nameof(typeof(μ))) and $(nameof(typeof(ν)))",
        ),
    )
end

# Static descriptors of unit-density reference systems for superposition
# planning. Measures whose roots restrict a common ambient reference with
# unit density need no relative-density corrections; mixed atomic and
# Lebesgue or tuple-product strata reduce by reference stratum:
struct _UnknownRef end
struct _TrivialRef end
struct _UnitLebesgueRef{K,B} end
struct _UnitCountingRef{K} end
struct _ProductStratumRef{D,names,M} end
struct _MixedAtomicLebesgue{K} end
struct _MixedProductStrata{D,names} end

@inline _ref_descriptor(::Type) = _UnknownRef()
@inline _ref_descriptor(::Type{Union{}}) = _TrivialRef()
@inline _ref_descriptor(::Type{<:StdMeasure}) = _UnitLebesgueRef{0,true}()
@inline _ref_descriptor(::Type{<:DensityMeasure{<:Any,B}}) where {B} = _type_ref_summary(B)

@inline _type_ref_summary(::Type{T}) where {T} =
    if T isa Union
        _combine_ref(_type_ref_summary(T.a), _type_ref_summary(T.b))
    else
        _ref_descriptor(T)
    end

@inline _combine_ref(::Any, ::Any) = _UnknownRef()
@inline _combine_ref(::_TrivialRef, b) = b
@inline _combine_ref(a, ::_TrivialRef) = a
@inline _combine_ref(a::_TrivialRef, ::_TrivialRef) = a
@inline _combine_ref(::_TrivialRef, ::_UnknownRef) = _UnknownRef()
@inline _combine_ref(::_UnknownRef, ::_TrivialRef) = _UnknownRef()
@inline _combine_ref(::_UnitLebesgueRef{K,B1}, ::_UnitLebesgueRef{K,B2}) where {K,B1,B2} =
    _UnitLebesgueRef{K,B1 & B2}()
@inline _combine_ref(a::_UnitCountingRef{K}, ::_UnitCountingRef{K}) where {K} = a
@inline _combine_ref(
    ::_ProductStratumRef{D,names,M1},
    ::_ProductStratumRef{D,names,M2},
) where {D,names,M1,M2} =
    M1 === M2 ? _ProductStratumRef{D,names,M1}() : _MixedProductStrata{D,names}()
@inline _combine_ref(::_UnitLebesgueRef{K}, ::_UnitCountingRef{K}) where {K} =
    _MixedAtomicLebesgue{K}()
@inline _combine_ref(::_UnitCountingRef{K}, ::_UnitLebesgueRef{K}) where {K} =
    _MixedAtomicLebesgue{K}()
@inline _combine_ref(
    s::_MixedAtomicLebesgue{K},
    ::Union{_UnitLebesgueRef{K},_UnitCountingRef{K},_MixedAtomicLebesgue{K}},
) where {K} = s
@inline _combine_ref(
    ::Union{_UnitLebesgueRef{K},_UnitCountingRef{K}},
    s::_MixedAtomicLebesgue{K},
) where {K} = s
@inline _combine_ref(
    s::_MixedProductStrata{D,names},
    ::Union{_ProductStratumRef{D,names},_MixedProductStrata{D,names}},
) where {D,names} = s
@inline _combine_ref(
    ::_ProductStratumRef{D,names},
    s::_MixedProductStrata{D,names},
) where {D,names} = s

@inline _root_insupport(μ::AbstractMeasure, x) =
    _insupport_mask(insupportof(rootmeasure(μ), x))
@inline _root_insupport(::StdMeasure, ::Any) = true
@inline _root_insupport(μ::DensityMeasure, x) = _root_insupport(μ.base, x)


"""
    MeasureBase.OpaqueRoot(space, sz, dof = nothing)

A root measure on a variate space without a chart known to MeasureBase,
for measures (like wrapped manifold-valued distributions) whose densities
refer to a reference measure on a submanifold of the space of arrays of
size `sz`. `space` identifies the reference measure, opaque roots with
equal `space` and `sz` are equal. `dof` is the number of degrees of
freedom of the variates, `nothing` if not known
([`MeasureBase.NoDOF`](@ref)).

The default relation between opaque roots requires equal root measures.
Other relative densities need a [`MeasureBase.logdensity_rel_def`](@ref)
method, or they throw an `ArgumentError`.
Maps of the ambient space have no volume element for opaque roots, so
`pushfwd(f, μ)` throws an `ArgumentError` unless it pushes the root
measure forward, `pushfwd(f, μ, PushfwdRootMeasure())`.
"""
struct OpaqueRoot{S,SZ<:Tuple,D} <: AbstractMeasure
    space::S
    size::SZ
    dof::D
end

OpaqueRoot(space, sz::Tuple) = OpaqueRoot(space, sz, nothing)

Base.:(==)(a::OpaqueRoot, b::OpaqueRoot) = a.space == b.space && a.size == b.size
Base.isequal(a::OpaqueRoot, b::OpaqueRoot) = isequal(a.space, b.space) && isequal(a.size, b.size)
Base.hash(a::OpaqueRoot, h::UInt) = hash(a.space, hash(a.size, hash(:OpaqueRoot, h)))

Pretty.tile(μ::OpaqueRoot) = Pretty.list_layout(Pretty.tile.([μ.space, μ.size]); prefix = :OpaqueRoot)

basemeasure(μ::OpaqueRoot) = μ
logdensity_def(::OpaqueRoot, x) = zero(_logd_numtype(x))
@inline insupportof(μ::OpaqueRoot, ::Any) = NoFastInsupport{typeof(μ)}()

@inline getdof(μ::OpaqueRoot) = _opaque_dof(μ, μ.dof)
@inline fast_dof(μ::OpaqueRoot) = getdof(μ)
@inline _opaque_dof(::OpaqueRoot, n::IntegerLike) = n
@inline _opaque_dof(μ::OpaqueRoot, ::Nothing) = NoDOF{typeof(μ)}()

@inline mspace_flatsize(μ::OpaqueRoot) = μ.size
@inline mspace_ndims(::Type{<:OpaqueRoot{<:Any,<:NTuple{N,Any}}}) where {N} = N
batched_logdensity_def(μ::OpaqueRoot, X::AbstractArray) = _zero_logd_batch(X, static(length(μ.size)))
batched_logdensityof_impl(μ::OpaqueRoot, X::AbstractArray) = batched_logdensity_def(μ, X)

@noinline _throw_no_root_rel(μ::OpaqueRoot, ::Any) = _throw_opaque_root_rel(μ)
@noinline _throw_no_root_rel(::Any, ν::OpaqueRoot) = _throw_opaque_root_rel(ν)
@noinline _throw_no_root_rel(μ::OpaqueRoot, ::OpaqueRoot) = _throw_opaque_root_rel(μ)
@noinline function _throw_opaque_root_rel(μ::OpaqueRoot)
    throw(ArgumentError("Measures with an opaque root measure (space $(repr(μ.space)), variate size $(μ.size), no chart known) have densities only relative to measures with the same root measure"))
end

@inline density_rel(μ, ν, x) = exp(logdensity_rel(μ, ν, x))

@deprecate density_def(μ, ν::AbstractMeasure, x) exp(logdensity_def(μ, ν, x)) false
@deprecate density_def(μ, x) exp(logdensity_def(μ, x)) false

"""
    density_def(μ, x)
    density_def(μ, ν, x)

Deprecated, use `exp(logdensity_def(μ, x))` resp.
`exp(logdensity_def(μ, ν, x))`.
"""
density_def
