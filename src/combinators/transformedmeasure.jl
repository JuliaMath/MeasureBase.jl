"""
    abstract type PushFwdStyle

Provides the behavior of a measure's [`rootmeasure`](@ref) under a
pushforward. Either [`AdaptRootMeasure()`](@ref) or
[`PushfwdRootMeasure()`](@ref)
"""
abstract type PushFwdStyle end
export PushFwdStyle

# Backward compatibility with user code, do not use in MeasureBase itself:
const TransformVolCorr = PushFwdStyle

"""
    AdaptRootMeasure()

Indicates that when applying a pushforward to a measure, its
[`rootmeasure`](@ref) need not be pushed forward. Instead, the root measure
should be kept just "reshaped" to the new measurable space if necessary.

Density calculations for pushforward measures constructed with
`AdaptRootMeasure()` take the volume element of the variate
transform (typically via the log-abs-det-Jacobian of the transform) into
account.

Measures with counting root measures (e.g. point masses and discrete
distributions) are always pushed forward with
[`PushfwdRootMeasure()`](@ref): injective maps push counting measure
forward to counting measure on the image, without a volume element. The
same holds for measures on the standard simplex, like Dirichlet
distributions, whose root measure is a coordinate measure on a chart (see
[`MeasureBase.StdSimplex`](@ref)). Superpositions are pushed forward
component by component, other measures with roots that have atomic as well
as continuous parts (products of discrete and continuous measures) push their whole root measure forward. Pushforwards by
transports ([`transport_to`](@ref)) adapt a measure with the source root
to the target root. Custom roots are pushed forward. An explicit
[`MeasureBase.OpaqueRoot`](@ref) requires [`PushfwdRootMeasure()`](@ref).
If a custom root declares a density relative to Euclidean volume,
[`logdensity_rel`](@ref) transforms that density with the Jacobian.
When the root is known only locally, the choice is made at the preimage.
"""
struct AdaptRootMeasure <: PushFwdStyle end
export AdaptRootMeasure

# Backward compatibility with user code, do not use in MeasureBase itself:
const WithVolCorr = AdaptRootMeasure

"""
    PushfwdRootMeasure()

Indicates that when applying a pushforward to a measure, its
[`rootmeasure`](@ref) should be pushed forward with the same function.

Density calculations for pushforward measures constructed with
`PushfwdRootMeasure()` will ignore the volume element of the variate
transform.
"""
struct PushfwdRootMeasure <: PushFwdStyle end
export PushfwdRootMeasure

# Backward compatibility with user code, do not use in MeasureBase itself:
const NoVolCorr = PushfwdRootMeasure

# Resolve the requested adaptation when the origin's reference measure
# becomes known at the preimage.
struct _LocalRootMeasure <: PushFwdStyle end

abstract type AbstractTransformedMeasure <: AbstractMeasure end

abstract type AbstractPushforward <: AbstractTransformedMeasure end

abstract type AbstractPullback <: AbstractTransformedMeasure end

"""
    MeasureBase.gettransform(ν::AbstractTransformedMeasure)

Returns the function that `ν` transforms its origin measure with.
"""
function gettransform(::AbstractTransformedMeasure) end

paramnames(::AbstractTransformedMeasure) = ()

function parent(::AbstractTransformedMeasure) end

export PushforwardMeasure

"""
    struct PushforwardMeasure{F,I,M,S<:PushFwdStyle,VS} <: AbstractPushforward
        f :: F
        finv :: I
        origin :: M
        style :: S
        varsize :: VS
    end

Users should not call `PushforwardMeasure` directly. Instead call or add
methods to `pushfwd`.
"""
struct PushforwardMeasure{F,I,M,S<:PushFwdStyle,VS} <: AbstractPushforward
    f::F
    finv::I
    origin::M
    style::S
    varsize::VS

    function PushforwardMeasure(f, finv, origin::M, style::S, varsize::VS) where {M,S<:PushFwdStyle,VS}
        new{Core.Typeof(f),Core.Typeof(finv),M,S,VS}(f, finv, origin, style, varsize)
    end
end

# Marks variate sizes of pushforwards that are not declared. They come from
# the origin for elementwise functions, else from the type `f` returns for
# variates of the origin's variate rank (by type inference, without
# evaluating `f`), or from `f` applied to a test value of the origin,
# computed on demand:
struct _UndeclaredVarSize end

@inline _declared_varsize(::Nothing) = _UndeclaredVarSize()
@inline _declared_varsize(sz::SizeLike) = canonical_size(sz)
@noinline _declared_varsize(sz) = throw(ArgumentError("The variate size of a pushforward must be a size tuple, got $sz"))

const _UndeclaredPushfwd{F,M} = PushforwardMeasure{F,<:Any,M,<:PushFwdStyle,_UndeclaredVarSize}

# Pushforwards by elementwise functions keep the variate size of their
# origin:
const _ElementwisePushfwd{M,S} = PushforwardMeasure{<:Base.BroadcastFunction,<:Base.BroadcastFunction,M,S}
const _ElementwiseUndeclaredPushfwd{M} =
    PushforwardMeasure{<:Base.BroadcastFunction,<:Base.BroadcastFunction,M,<:PushFwdStyle,_UndeclaredVarSize}

@inline mspace_flatsize(::Type{<:PushforwardMeasure{<:Any,<:Any,<:Any,<:Any,Tuple{}}}) = ()
@inline mspace_flatsize(::Type{<:PushforwardMeasure{<:Any,<:Any,<:Any,<:Any,StaticArrays.Size{S}}}) where {S} = StaticArrays.Size(S)
@inline mspace_flatsize(::Type{MU}) where {F,M,MU<:_UndeclaredPushfwd{F,M}} = _type_flatsize(_image_type(F, M), MU)
@inline mspace_flatsize(::Type{<:_ElementwiseUndeclaredPushfwd{M}}) where {M} = mspace_flatsize(M)

@inline function mspace_ndims(::Type{MU}) where {VS,MU<:PushforwardMeasure{<:Any,<:Any,<:Any,<:Any,VS}}
    _ndims_of_size_type(VS, MU)
end
@inline mspace_ndims(::Type{MU}) where {M,MU<:_ElementwisePushfwd{M}} = mspace_ndims(M)
@inline stream_ndims(::Type{MU}) where {M,MU<:_ElementwisePushfwd{M}} = stream_ndims(M)
@inline _ndims_of_size_type(::Type{<:Tuple{Vararg{Any,N}}}, ::Type) where {N} = N
@inline _ndims_of_size_type(::Type{StaticArrays.Size{S}}, ::Type) where {S} = length(S)
@inline _ndims_of_size_type(::Type{_UndeclaredVarSize}, ::Type{MU}) where {F,M,MU<:_UndeclaredPushfwd{F,M}} = _type_ndims(_image_type(F, M), MU)
# A heterogeneous product may have no common map or origin type.
@inline _ndims_of_size_type(::Type{_UndeclaredVarSize}, ::Type{MU}) where {MU} = NoMSpaceElementSize{MU}()

@inline fixed_stream_size(::Type{<:PushforwardMeasure{<:Any,<:Any,<:Any,<:Any,VS}}) where {VS} = static(VS <: SizeLike)
@inline function fixed_stream_size(::Type{MU}) where {F,M,MU<:_UndeclaredPushfwd{F,M}}
    fixed_stream_size(M) & static(mspace_ndims(MU) isa Integer)
end

# The type `f` returns for variates of origins of type `M` with a fixed
# variate size, inferred for numbers resp. arrays of the variate rank (or
# static size) of `M`, `Union{}` where it isn't known (also for origins
# with nested variates, whose types don't follow from their size):
@inline _image_type(::Type{F}, ::Type{M}) where {F,M} = _applied_type(F, _variate_standin(M, fixed_stream_size(M)))
@inline _applied_type(::Type{F}, ::Type{X}) where {F,X} = Core.Compiler.return_type(_apply_f, Tuple{F,X})
@inline _applied_type(::Type, ::Nothing) = Union{}
@inline _apply_f(f, x) = f(x)

@inline _variate_standin(::Type{M}, ::True) where {M} = _nested_variates(M) ? nothing : _variate_standin(mspace_flatsize(M), mspace_ndims(M))
@inline _variate_standin(::Type, ::False) = nothing
@inline _variate_standin(::Tuple{}, ::Any) = Float64
@inline _variate_standin(::StaticArrays.Size{S}, ::Any) where {S} = StaticArrays.SArray{Tuple{S...},Float64,length(S),prod(S)}
@inline _variate_standin(::Union{SizeLike,NoMSpaceElementSize}, n) = _rank_standin(_static_ndims_of(n))
@inline _rank_standin(::StaticInteger{0}) = Float64
@inline _rank_standin(::StaticInteger{N}) where {N} = Array{Float64,N}
@inline _rank_standin(::NoMSpaceElementSize) = nothing

# Whether single variates of measures of type `M` are nested arrays:
@inline _nested_variates(::Type) = false
@inline _nested_variates(::Type{<:_ElementwisePushfwd{M}}) where {M} = _nested_variates(M)

@inline function _type_flatsize(::Type{T}, ::Type{MU}) where {T,MU}
    if T !== Union{} && T <: Number
        ()
    elseif T !== Union{} && T <: StaticArray && T isa DataType && eltype(T) <: Number
        StaticArrays.Size(T)
    else
        NoMSpaceElementSize{MU}()
    end
end
@inline function _type_ndims(::Type{T}, ::Type{MU}) where {T,MU}
    if T !== Union{} && T <: Number
        0
    elseif T !== Union{} && T <: AbstractArray && T isa DataType && eltype(T) <: Number
        ndims(T)
    else
        NoMSpaceElementSize{MU}()
    end
end

# The image of a test value of the origin:
_testvalue_image(ν::PushforwardMeasure) = _apply_to_variate(ν.f, testvalue(ν.origin))

# Flat variate sizes known without evaluating `f`:
@inline _known_flatsize(::PushforwardMeasure, sz::SizeLike) = sz
@inline _known_flatsize(ν::_ElementwisePushfwd, ::_UndeclaredVarSize) = mspace_flatsize(ν.origin)
@inline _known_flatsize(ν::PushforwardMeasure, ::_UndeclaredVarSize) = mspace_flatsize(typeof(ν))

# Other sizes are learned from the image of a test value, for origins with
# variates of fixed size (recomputed on every call):
@inline mspace_flatsize(ν::PushforwardMeasure) = _value_or_unknown(_learn_flatsize(ν, _known_flatsize(ν, ν.varsize)), ν)
@inline mspace_elsize(ν::PushforwardMeasure) = mspace_flatsize(ν)
@inline _learn_flatsize(::PushforwardMeasure, sz::SizeLike) = sz
@inline _learn_flatsize(ν::PushforwardMeasure, ::NoMSpaceElementSize) = _learn_flatsize(ν, fixed_stream_size(ν.origin))
@inline _learn_flatsize(ν::PushforwardMeasure, ::True) = _pushfwd_varsize(ν)
@inline _learn_flatsize(ν::PushforwardMeasure, ::False) = NoMSpaceElementSize{typeof(ν)}()
@inline _value_or_unknown(sz::SizeLike, ν) = sz
@inline _value_or_unknown(::NoMSpaceElementSize, ν) = NoMSpaceElementSize{typeof(ν)}()

# Learning the size never takes part in automatic differentiation:
_pushfwd_varsize(ν::PushforwardMeasure) = _adignore_call(() -> _value_flatsize(_checked_testvalue_image(ν)))

function _checked_testvalue_image(ν::PushforwardMeasure)
    try
        _testvalue_image(ν)
    catch err
        _throw_unlearnable_varsize(ν, err)
    end
end
@noinline function _throw_unlearnable_varsize(ν, err)
    throw(ArgumentError("The variate size of a pushforward measure of type $(nameof(typeof(ν))) is learned from the image of a test value of its origin, which failed ($(sprint(showerror, err))). Declare the size via `pushfwd(f, μ; varsize)`."))
end

# Point densities need no variate size, the origin checks the variate
# after the inverse:
@inline function _point_ld(f::F, ν::PushforwardMeasure, x::AbstractArray{<:Number}) where {F}
    _pushfwd_point_ld(f, ν, x, _known_flatsize(ν, ν.varsize))
end
@inline _pushfwd_point_ld(f::F, ν, x, ::SizeLike) where {F} = _point_ld_byrank(f, ν, x, _stream_ndims(ν))
@inline _pushfwd_point_ld(f::F, ν, x, ::NoMSpaceElementSize) where {F} = f(ν, x)
# Nested variates of elementwise pushforwards via their flat storage:
@inline _point_ld(f::F, ν::_ElementwisePushfwd, y::AbstractArray{<:AbstractArray}) where {F} = _point_ld(f, ν, _flat_batch(y))
@inline function _point_ld(f::F, ν::_ElementwisePushfwd, y::AbstractArray{<:Union{Tuple,NamedTuple}}) where {F}
    _point_result(_materialize(_batched_kernel(f, ν, _flat_batch(y))), ν)
end

const _NonBijectivePusfwdMeasure{M,S<:PushFwdStyle} = Union{
    PushforwardMeasure{<:Any,<:NoInverse,M,S},
    PushforwardMeasure{<:NoInverse,<:Any,M,S},
    PushforwardMeasure{<:NoInverse,<:NoInverse,M,S},
}
const _LocalPushforward = PushforwardMeasure{<:Any,<:Any,<:Any,_LocalRootMeasure}

gettransform(ν::PushforwardMeasure) = ν.f
parent(ν::PushforwardMeasure) = ν.origin

function Pretty.tile(ν::PushforwardMeasure)
    Pretty.list_layout(Pretty.tile.([ν.f, ν.origin]); prefix = :PushforwardMeasure)
end

# TODO: Would profit from custom pullback:
function _combine_logd_with_ladj(logd_orig::Number, ladj::Number)
    logd_result = logd_orig + ladj
    # Zero μ wins against infinite volume:
    zero_wins = isnan(logd_result) & isneginf(logd_orig) & isposinf(ladj)
    ifelse(zero_wins, oftype(logd_result, -Inf), logd_result)
end

for S in (PushfwdRootMeasure, AdaptRootMeasure, _LocalRootMeasure)
    @eval @noinline function logdensityof_impl(
        @nospecialize(μ::_NonBijectivePusfwdMeasure{M,$S}), @nospecialize(v)
    ) where {M}
        throw(ArgumentError("Can't calculate densities for non-bijective pushforward measure $(nameof(M))"))
    end
end

@inline function localmeasure(ν::PushforwardMeasure, y)
    _local_pushfwd(ν, localmeasure(ν.origin, _pushfwd_preimage(ν, y)), ν.style)
end
@inline localmeasure(ν::_NonBijectivePusfwdMeasure, y) = ν

# A transport carries its unweighted source to its unweighted target.
# Their local references determine whether its volume element applies.
@inline function localmeasure(ν::PushforwardMeasure{<:TransportFunction,<:TransportFunction,M,S}, y) where {M,S<:Union{AdaptRootMeasure,_LocalRootMeasure}}
    source, target = transport_source(ν.f), transport_target(ν.f)
    S === AdaptRootMeasure && !(_pushfwd_root(target) isa _LocalRootMeasure) && return ν
    x = _pushfwd_preimage(ν, y)
    if S === _LocalRootMeasure
        m, s = localmeasure(ν.origin, x), localmeasure(source, x)
        if !_has_basemeasure(typeof(m)) || !_has_basemeasure(typeof(s)) || !_equal_roots(rootmeasure(m), rootmeasure(s))
            return _pushfwd_impl(ν.f, m, PushfwdRootMeasure(), ν.varsize)
        end
    end
    logweight = unsafe_logdensity_rel(ν.origin, _unweighted(source), x)
    return weightedmeasure(logweight, localmeasure(_unweighted(target), y))
end

@inline function _local_pushfwd(ν, origin, style)
    origin === ν.origin && return ν
    _pushfwd_impl(ν.f, origin, style, ν.varsize)
end
@inline function _local_pushfwd(ν, origin, ::_LocalRootMeasure)
    # A stream-only origin can evaluate a density without exposing a root.
    style = origin === ν.origin ? PushfwdRootMeasure() : AdaptRootMeasure()
    _pushfwd_impl(ν.f, origin, style, ν.varsize)
end

# Pushforwards that adapt the root measure have the root measure of their
# origin as their base measure, their density relative to it is the full
# density of the origin with the volume element:
@inline function logdensityof_impl(ν::PushforwardMeasure{F,I,M,<:AdaptRootMeasure}, y) where {F,I,M}
    x, inv_ladj = with_logabsdet_jacobian(unwrap(ν.finv), y)
    return _combine_logd_with_ladj(logdensityof(ν.origin, x), inv_ladj)
end
@inline logdensity_def(ν::PushforwardMeasure{F,I,M,<:AdaptRootMeasure}, y) where {F,I,M} = logdensityof_impl(ν, y)
@inline function logdensityof_impl(ν::_ElementwisePushfwd{M,AdaptRootMeasure}, y::Union{Tuple,NamedTuple}) where {M}
    _point_result(logdensities(ν, y), ν)
end

# Pushforwards that push the root measure forward have the pushforward of
# the base measure of their origin as their base measure:
for (head, func) in [(:logdensityof_impl, :logdensityof), (:logdensity_def, :logdensity_def)]
    @eval function $head(ν::PushforwardMeasure{F,I,M,<:PushfwdRootMeasure}, y) where {F,I,M}
        return $func(ν.origin, _pushfwd_preimage(ν, y))
    end
end

@inline _pushfwd_preimage(ν, y) = _atomic_preimage(ν.origin, unwrap(ν.f), y, _apply_to_variate(unwrap(ν.finv), y))
@inline function _pushfwd_preimage(ν::_ElementwisePushfwd{M,PushfwdRootMeasure}, y::AbstractArray{<:AbstractArray}) where {M}
    flat = _flat_batch(y)
    flat === y && return _apply_to_variate(ν.finv, y)
    return _pushfwd_preimage(ν, flat)
end
@inline function _pushfwd_preimage(ν::_ElementwisePushfwd{M,PushfwdRootMeasure}, y::Union{Tuple,NamedTuple,AbstractArray{<:Number}}) where {M}
    _elementwise_preimage(ν.origin, ν.f.f, ν.finv.f, y)
end
@inline function _elementwise_preimage(origin, f, finv, y)
    scalar(m, t) = _atomic_preimage(m, f, t, finv(t))
    stream(m, t) = _stream_preimage(m, f, finv, t)
    return _map_preimage(scalar, origin, y, false, stream)
end

@inline function _stream_preimage(origin, f, finv, y)
    T = _draw_numbertype(eltype(y))
    S = _stream_draw_type(origin, isconcretetype(T) ? typeof(_count_value(zero(T))) : T)
    if !(S <: AbstractFloat)
        return _map_preimage((m, t) -> _atomic_preimage(m, f, t, finv(t)), origin, y)
    end
    x = _stream_preimage(origin, f, finv, y, S)
    if T === Float64 && S <: Union{Float16,Float32}
        # Concatenation widens even a fixed stream if a count would change.
        _values_known(x) && !any(isnan, x) && return x
        wide = _stream_inverse(origin, f, finv, y, Float64)
        changed = any(k -> isfinite(k) & (_stream_atom(S, k) != k), wide; dims = 1)
        widened = any(isnan, x; dims = 1) .& changed
        return ifelse.(widened, wide, x)
    end
    return x
end

# An outer stream can widen the image. Try only precisions the source
# can draw, and require a common precision for every atom in a variate.
@inline function _stream_preimage(origin, f, finv, y, ::Type{T}) where {T}
    x = _stream_inverse(origin, f, finv, y, T)
    T === Float64 || T === Float32 || return x
    S = _stream_draw_type(origin, T === Float64 ? Float32 : Float16)
    S === T && return x
    _values_known(x) && !any(isnan, x) && return x
    narrow = _stream_preimage(origin, f, finv, y, S)
    return ifelse.(any(isnan, x; dims = 1), narrow, x)
end
@inline function _stream_inverse(origin, f, finv, y, ::Type{T}) where {T}
    image(k) = f(_stream_atom(T, k))
    return _map_preimage((m, t) -> _atomic_preimage(m, image, t, finv(t)), origin, y)
end
@inline _stream_atom(::Type{T}, k) where {T} = convert(T, k)

# Restore marginal layouts before checking each scalar image. A flat
# stream must return in the same order, including powers of products.
@inline function _map_preimage(preimage, origin, y, mixed = false, stream = nothing)
    μ, _ = _pwr_unwrap(origin)
    if μ isa ProductMeasure{<:Union{Tuple,NamedTuple}}
        if y isa AbstractArray
            fixed_stream_size(μ) isa True || return broadcast(Base.Fix1(preimage, nothing), y)
            _check_stream_length(origin, y, static(true))
            fields = _stream_batch(μ, _reshape_consumed(y, (_fixed_stream_length(μ), _pwr_dims(origin)...)))
            return _as_stream_batch(_map_preimage(preimage, μ, fields, false, stream), origin)
        end
        _check_marginal_count(marginals(μ), y)
        return map((m, t) -> _map_preimage(preimage, m, t, false, stream), marginals(μ), y)
    elseif μ isa ProductMeasure{<:AbstractArray}
        mar = marginals(μ)
        if _static_ndims_of(stream_ndims(eltype(mar))) isa StaticInteger{0}
            Y = mixed ? _stream_batch(origin, y) : y
            _check_flatsize(Y, maybestatic_size(mar))
            X = _materialize(_marginal_broadcast(preimage, mar, Y))
            return mixed ? reshape(X, size(y)) : X
        end
    elseif μ isa Dirac{<:AbstractArray{<:Number}}
        Y = mixed ? _stream_batch(origin, y) : y
        X = broadcast((a, t) -> preimage(Dirac(a), t), μ.x, Y)
        return mixed ? reshape(X, size(y)) : X
    elseif _stream_ndims(μ) isa StaticInteger{0}
        return broadcast(Base.Fix1(preimage, μ), y)
    elseif μ isa CombinedMeasure{typeof(vcat)} && fixed_stream_size(μ) isa True
        isnothing(stream) || return stream(origin, y)
        Y = mixed ? _reshape_consumed(y, (_fixed_stream_length(μ), _pwr_dims(origin)...)) : y
        a, b = _batched_split(Y, _fixed_stream_length(μ.α))
        X = vcat(_map_preimage(preimage, μ.α, a, true), _map_preimage(preimage, μ.β, b, true))
        return mixed ? reshape(X, size(y)) : X
    end
    m = _integer_coordinates(μ) ? Counting() : nothing
    return broadcast(Base.Fix1(preimage, m), y)
end

@inline _atomic_preimage(μ, f, y, x) = x
@inline function _atomic_preimage(μ, f, y, x::Number)
    μ === nothing && return x
    _draw_numbertype(typeof(_count_value(x))) <: AbstractFloat || return x
    origin = localmeasure(μ, x)
    _has_basemeasure(typeof(origin)) || return x
    return _lattice_preimage(rootmeasure(origin), f, y, x)
end
@inline _lattice_preimage(root, f, y, x) = x
@inline _lattice_preimage(root::Dirac, f, y, x) =
    _select(f(root.x) == y, Returns(root.x), () -> oftype(x, NaN))
@inline function _lattice_preimage(root::Counting, f, y, x)
    s = root.support
    s isa AbstractRange{<:Real} && return _sorted_preimage(s, f, y, x, step(s) < 0)
    s isa Union{AbstractVector{<:Real},AbstractSet{<:Real}} || return x
    for a in s
        f(a) == y && return a
    end
    return _missing_atom(s, x)
end
@inline _missing_atom(s, x) = eltype(s) <: AbstractFloat ? convert(eltype(s), NaN) : oftype(x, NaN)

# On sorted supports check the two atoms bracketing the rounded inverse.
@inline function _sorted_preimage(s, f, y, x, rev = false)
    i = searchsortedfirst(s, x; rev)
    i <= lastindex(s) && f(s[i]) == y && return s[i]
    i > firstindex(s) && f(s[i - 1]) == y && return s[i - 1]
    return _missing_atom(s, x)
end

const _IntegerCounting = Counting{<:Union{IntegerValues,BoundedInts,AbstractRange{<:Integer},AbstractSet{<:Integer},AbstractVector{<:Integer}}}

# Coupled maps need a candidate before they can check the exact forward image.
@inline _atom_candidate(m, x) = _has_basemeasure(typeof(m)) ? _nearest_atom(rootmeasure(m), x) : x
@inline _nearest_atom(root, x) = x
@inline _nearest_atom(root::Dirac, x) = root.x
@inline _nearest_atom(::_IntegerCounting, x) = round(x)
function _nearest_atom(root::Counting, x)
    s = root.support
    s isa AbstractRange{<:Real} && return _nearest_sorted(s, x, step(s) < 0)
    s isa Union{AbstractVector{<:Real},AbstractSet{<:Real}} && !isempty(s) || return x
    return argmin(a -> abs(a - x), s)
end
function _nearest_sorted(s, x, rev = false)
    isempty(s) && return x
    i = searchsortedfirst(s, x; rev)
    i == firstindex(s) && return first(s)
    i > lastindex(s) && return last(s)
    return abs(s[i] - x) < abs(s[i - 1] - x) ? s[i] : s[i - 1]
end

@inline function _integer_lattice(origin)
    μ, _ = _pwr_unwrap(origin)
    if μ isa CombinedMeasure{typeof(vcat)}
        return _integer_lattice(μ.α) && _integer_lattice(μ.β)
    elseif μ isa ProductMeasure{<:Union{Tuple,AbstractArray}}
        return all(_integer_lattice, marginals(μ))
    end
    return _integer_coordinates(μ)
end
@inline _integer_coordinates(μ) = μ isa _IntegerCounting
@inline function _lattice_preimage(root::_IntegerCounting, f, y, x)
    k = round(_count_value(x))
    # Only an exact forward image carries mass, including when the inverse
    # rounds a neighboring target value to an integer.
    missing = oftype(k, NaN)
    return _select(insupportof(root, k), () -> ifelse(_count_image(f, k) == _count_value(y), k, missing), Returns(missing))
end

# Reapply the map to a count, even if a surrounding stream widened its image.
@inline function _count_image(f, k)
    if typemin(Int) <= k <= typemax(Int) && applicable(f, Int(k))
        return f(Int(k))
    end
    return f(k)
end

# Pushforwards by elementwise functions evaluate densities over flat
# batches, the log-abs-det-Jacobian terms sum over the variate dimensions
# of the origin:
for bhead in (:batched_logdensityof_impl, :batched_logdensity_def)
    @eval function $bhead(ν::_ElementwisePushfwd{M,<:AdaptRootMeasure}, Y) where {M}
        _elementwise_pushfwd_ld(logdensityof_impl, ν, Y, _stream_ndims(ν.origin))
    end
end
for (bhead, head) in [(:batched_logdensityof_impl, :logdensityof_impl), (:batched_logdensity_def, :logdensity_def)]
    @eval function $bhead(ν::_ElementwisePushfwd{M,<:PushfwdRootMeasure}, Y) where {M}
        X = _batched_pushfwd_preimage(ν, Y, _stream_ndims(ν))
        _batched_kernel($head, ν.origin, X)
    end
end
@inline function _batched_pushfwd_preimage(ν, Y, n)
    ν isa _ElementwisePushfwd && return _pushfwd_preimage(ν, Y)
    return _apply_batched(ν.finv, Y, ν)
end
@inline _batched_pushfwd_preimage(ν, Y, ::StaticInteger{0}) = broadcast(Base.Fix1(_pushfwd_preimage, ν), Y)

function _elementwise_pushfwd_ld(f::F, ν::PushforwardMeasure, Y, ::StaticInteger) where {F}
    f_inv = ν.finv.f
    ℓ = _batched_kernel(f, ν.origin, _numberwise(f_inv, Y))
    ladj = _elementwise_ladj(_LadjOf(f_inv), ν.origin, Y)
    return _lazy_combine_ladj(ℓ, ladj)
end
function _elementwise_pushfwd_ld(f::F, ν::PushforwardMeasure, Y, ::NoMSpaceElementSize) where {F}
    _default_batched_kernel(f, ν, Y, _stream_ndims(ν))
end

# Each field has its own variate dimensions, followed by any power axes.
@inline _elementwise_ladj(g, μ, Y) = sum_leading_dims(broadcast(g, Y), _stream_ndims(μ))
@inline _elementwise_ladj(g, μ, y::Number) = g(y)
@inline function _elementwise_ladj(g, μ, Y::Union{Tuple,NamedTuple})
    m, n = _pwr_unwrap(μ)
    parts = map((a, y) -> _elementwise_ladj(g, a, y), values(marginals(m)), values(Y))
    jac = _lazy_sum(parts)
    return iszero(n) ? jac : sum_leading_dims(jac, n)
end

struct _LadjOf{F} <: Function
    f::F
end
@inline (k::_LadjOf)(y) = last(with_logabsdet_jacobian(k.f, y))

@inline _lazy_combine_ladj(ℓ::Number, ladj::Number) = _combine_logd_with_ladj(ℓ, ladj)
@inline _lazy_combine_ladj(ℓ, ladj) = Broadcast.instantiate(Broadcast.broadcasted(_combine_logd_with_ladj, ℓ, ladj))

# Pushed references carry the support of the origin to its image:
insupportof(m::PushforwardMeasure, x) = NoFastInsupport{typeof(m)}()
@inline function insupportof(ν::PushforwardMeasure{F,I,M,PushfwdRootMeasure}, y) where {F,I,M}
    _pushfwd_insupport(ν, y, _pushfwd_root(ν.origin))
end
@inline insupportof(ν::_LocalPushforward, y) = insupportof(ν.origin, _pushfwd_preimage(ν, y))
@inline insupportof(ν::_NonBijectivePusfwdMeasure{M,PushfwdRootMeasure}, y) where {M} = NoFastInsupport{typeof(ν)}()
@inline insupportof(ν::_NonBijectivePusfwdMeasure{M,_LocalRootMeasure}, y) where {M} = NoFastInsupport{typeof(ν)}()

@inline _relative_support(ν::_NonBijectivePusfwdMeasure, y) = true
@inline function _relative_support(ν::PushforwardMeasure, y)
    # Opaque references must establish comparability even off their manifold.
    _pushfwd_root(ν.origin) isa _NoAmbientVolume && return true
    return _relative_support(ν.origin, _pushfwd_preimage(ν, y))
end

# Pushed-forward root measures have the kind of the root they push forward
# (see `_root_kind`): injective maps keep atomic roots atomic, continuous
# roots gain the volume element of the inverse.
const _PushedRoot = PushforwardMeasure{<:Any,<:Any,<:Any,PushfwdRootMeasure}
@inline _same_type_base_depth(ν::_PushedRoot, b) = basemeasure_depth(ν.origin)
@inline function logdensity_rel_def(μ::_PushedRoot, ν::_PushedRoot, y)
    isequal(μ.f, ν.f) || return _NoLogdensityRel()
    unsafe_logdensity_rel(μ.origin, ν.origin, _pushfwd_preimage(μ, y))
end
@inline _root_kind(ν::_PushedRoot) = _root_kind(ν.origin)
@inline function _lebesgue_logd(ν::_PushedRoot, y)
    x, ladj = with_logabsdet_jacobian(unwrap(ν.finv), y)
    return _lebesgue_logd(ν.origin, x) + ladj
end
@inline _equal_roots(μ::_PushedRoot, ν::_PushedRoot) = isequal(μ.f, ν.f) && _equal_roots(μ.origin, ν.origin)

@inline function _ref_descriptor(
    ::Type{MU},
) where {F,I,M,MU<:PushforwardMeasure{F,I,M,AdaptRootMeasure}}
    (F <: Union{TransportFunction,NoInverse} || I <: NoInverse) && return _UnknownRef()
    _adapted_pushfwd_ref(_type_ref_summary(M), mspace_ndims(MU))
end
@inline _adapted_pushfwd_ref(::Any, ::Any) = _UnknownRef()
@inline _adapted_pushfwd_ref(::_UnitLebesgueRef{K}, n::Int) where {K} =
    n == K ? _UnitLebesgueRef{K,K == 0}() : _UnknownRef()

@inline function _ref_descriptor(
    ::Type{MU},
) where {F,I,M,MU<:PushforwardMeasure{F,I,M,PushfwdRootMeasure}}
    (F <: NoInverse || I <: NoInverse) && return _UnknownRef()
    _pushed_root_ref(_type_ref_summary(M), mspace_ndims(MU))
end
@inline _pushed_root_ref(::Any, ::Any) = _UnknownRef()
@inline _pushed_root_ref(::_UnitCountingRef, n::Int) = _UnitCountingRef{n}()

# A publicly supplied density relative to Euclidean volume transforms
# with the inverse Jacobian. Ask for the source ratio before the Jacobian:
# a carried reference can be meaningful without any ambient volume element.
@inline _root_rel(::_OtherRoot, ::_ContinuousRoot, p::_PushedRoot, ν, y) =
    _pushed_euclidean_rel(p, ν, y, true)
@inline _root_rel(::_ContinuousRoot, ::_OtherRoot, ν, p::_PushedRoot, y) =
    _pushed_euclidean_rel(p, ν, y, false)

@inline _real_coordinates(x) = _is_real_variate_type(typeof(x))
@inline _real_coordinates(x::AbstractArray) = _is_real_variate_type(eltype(x))
function _pushed_euclidean_rel(p, ν, y, forward)
    x = _apply_to_variate(unwrap(p.finv), y)
    _real_coordinates(x) && _real_coordinates(y) && length(x) == length(y) || _throw_no_root_rel(p, ν)
    sy = mspace_flatsize(typeof(ν))
    sy isa SizeLike && size_tuple(sy) != size(y) && _throw_no_root_rel(p, ν)
    sx = mspace_flatsize(typeof(p.origin))
    sx isa SizeLike && size_tuple(sx) != size(x) && _throw_no_root_rel(p, ν)
    λ = powermeasure(Lebesgue(), sx isa SizeLike ? sx : size(x))
    r = forward ? unsafe_logdensity_rel(p.origin, λ, x) : unsafe_logdensity_rel(λ, p.origin, x)
    _has_euclidean_jacobian(p.f, x, y) || _throw_no_root_rel(p, ν)
    _, ladj = with_logabsdet_jacobian(unwrap(p.finv), y)
    t = _lebesgue_logd(ν, y)
    return forward ? _combine_logd_with_ladj(r, ladj) - t : t - _combine_logd_with_ladj(-r, ladj)
end
@inline _has_euclidean_jacobian(f, x, y) = true
@inline function _has_euclidean_jacobian(f::TransportFunction, x, y)
    _pushfwd_root(localmeasure(transport_source(f), x)) isa False &&
        _pushfwd_root(localmeasure(transport_target(f), y)) isa False
end

function testvalue(::Type{T}, ν::PushforwardMeasure) where {T}
    _apply_to_variate(ν.f, testvalue(T, parent(ν)))
end

@inline function basemeasure(ν::PushforwardMeasure{F,I,M,PushfwdRootMeasure}) where {F,I,M}
    _pushfwd_base(ν, basemeasure(ν.origin))
end
# Same function, same variate size:
@inline _pushfwd_base(ν::PushforwardMeasure, β) = PushforwardMeasure(ν.f, ν.finv, β, ν.style, ν.varsize)

# The root measure of the origin, reshaped where the pushforward changes
# the variate rank:
@inline function basemeasure(ν::PushforwardMeasure{F,I,M,AdaptRootMeasure}) where {F,I,M}
    _reshape_root(rootmeasure(ν.origin), ν)
end
@inline _reshape_root(root, ::PushforwardMeasure) = root

# The volume element of a transport is the ratio of the densities of its
# source and target relative to their root measures, so pushforwards by
# transports (of measures with the root measure of the source) have the
# root measure of the target, e.g. the simplex reference for transports to
# Dirichlet distributions:
@inline function basemeasure(ν::PushforwardMeasure{<:TransportFunction,I,M,AdaptRootMeasure}) where {I,M}
    rootmeasure(transport_target(ν.f))
end

@inline getdof(ν::MU) where {MU<:PushforwardMeasure} = getdof(ν.origin)
@inline getdof(m::_NonBijectivePusfwdMeasure) = MeasureBase.NoDOF{typeof(m)}()

@inline fast_dof(ν::PushforwardMeasure) = fast_dof(ν.origin)
@inline fast_dof(m::_NonBijectivePusfwdMeasure) = MeasureBase.NoDOF{typeof(m)}()

# Bypass `checked_arg`, would require potentially costly transformation:
@inline checked_arg(::PushforwardMeasure, x) = x

# Pushforward functions take and return single variates in their
# structured form, as `rand` returns them. `Base.BroadcastFunction`s apply
# to the numbers of the variates, nested arrays keep their layout:
@inline _apply_to_variate(f, x) = f(x)
@inline _apply_to_variate(f::Base.BroadcastFunction, x::Union{Tuple,NamedTuple,AbstractArray}) = _numberwise(f.f, x)
@inline _numberwise(g, x::Number) = g(x)
@inline _numberwise(g, x::AbstractArray{<:Number}) = broadcast(g, x)
@inline _numberwise(g, x::Union{Tuple,NamedTuple,AbstractArray}) = map(Base.Fix1(_numberwise, g), x)

# Pushforwards transport via their origin:
@inline transport_to_std(::Type{S}, ν::PushforwardMeasure, y) where {S<:StdMeasure} =
    transport_to_std(S, ν.origin, _apply_to_variate(unwrap(ν.finv), y))
@inline transport_from_std(::Type{S}, ν::PushforwardMeasure, z) where {S<:StdMeasure} =
    _apply_to_variate(unwrap(ν.f), transport_from_std(S, ν.origin, z))
@inline function transport_from_std_with_rest(::Type{S}, ν::PushforwardMeasure, z::AbstractVector) where {S<:StdMeasure}
    x, z_rest = transport_from_std_with_rest(S, ν.origin, z)
    return _apply_to_variate(unwrap(ν.f), x), z_rest
end

# Batches of pushforwards apply the functions to the variates of batches
# of the origin via `batched_apply` (see `_apply_batched`):
function batched_transport_to_std(::Type{S}, ν::PushforwardMeasure, Y) where {S<:StdMeasure}
    batched_transport_to_std(S, ν.origin, _apply_batched(ν.finv, Y, ν))
end
function batched_transport_from_std(::Type{S}, ν::PushforwardMeasure, Z::AbstractArray) where {S<:StdMeasure}
    _apply_batched(ν.f, batched_transport_from_std(S, ν.origin, Z), ν.origin)
end
# Streams are consumed by the origin, also where the pushforward has no
# degrees of freedom of its own (without an inverse):
function batched_transport_from_std_with_rest(::Type{S}, ν::PushforwardMeasure, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    X, Z_rest = batched_transport_from_std_with_rest(S, ν.origin, Z, sz)
    return _apply_batched(ν.f, X, ν.origin), Z_rest
end
function batched_transport_from_std_with_rest(::Type{S}, ν::PushforwardMeasure, z::AbstractVector, ::Tuple{}) where {S<:StdMeasure}
    transport_from_std_with_rest(S, ν, z)
end

# Variates of pushforwards by elementwise functions have the layout of the
# variates of their origin:
@inline _batch_variates(Y, ν::_ElementwisePushfwd) = _batch_variates(Y, ν.origin)
@inline _pwr_variate(ν::_ElementwisePushfwd, A::AbstractArray) = _pwr_variate(ν.origin, A)
@inline _pwr_nest(ν::_ElementwisePushfwd, B::AbstractArray) = _pwr_nest(ν.origin, B)

massof(m::PushforwardMeasure) = massof(m.origin)
_sampling_logmass(m::PushforwardMeasure) = _sampling_logmass(m.origin)
_normalizing_logmass(m::PushforwardMeasure, mass) = _normalizing_logmass(m.origin, mass)
_normalized_sampling_base(ν::PushforwardMeasure) = PushforwardMeasure(ν.f, ν.finv, normalize(ν.origin), ν.style, ν.varsize)
@inline _unweighted(ν::PushforwardMeasure) = PushforwardMeasure(ν.f, ν.finv, _unweighted(ν.origin), ν.style, ν.varsize)

function rand_impl(ctx::_DrawSource, ν::PushforwardMeasure)
    x = _draw_component(ctx, ν.origin)
    return _pushfwd_draw(ctx, ν, _apply_to_variate(unwrap(ν.f), x))
end

# A broadcast preserves the correspondence between tuple fields and
# marginals. Other maps can mix or reorder the fields.
@inline function _pushfwd_draw(ctx::GenContext, ν, y)
    μ, _ = _pwr_unwrap(ν.origin)
    if unwrap(ν.f) isa Base.BroadcastFunction && y isa Union{Tuple,NamedTuple} && μ isa ProductMeasure{<:Union{Tuple,NamedTuple}}
        return map((m, t) -> _image_precision(ctx, m, t), marginals(μ), y)
    end
    return _image_precision(ctx, μ, y)
end
@inline function _image_precision(ctx, μ, y)
    _atomic_draw(μ) && return y
    return convert_realtype(get_precision(ctx), y)
end
@inline _atomic_draw(μ::AbstractMeasure) = _atomic_draw(typeof(μ))
@inline _atomic_draw(μ::PushforwardMeasure) = _atomic_draw(μ.origin)
@inline _atomic_draw(::Type{M}) where {M} = M <: Union{Dirac,Counting}
@inline _atomic_draw(::Type{<:PushforwardMeasure{F,I,M}}) where {F,I,M} = _atomic_draw(M)
@inline _pushfwd_draw(::_TypedDraw, ::Any, y) = y

# Batches of pushforwards apply the function to the variates of a batch of
# the origin:
function batched_rand_impl(ctx::GenContext, ν::PushforwardMeasure, sz::SizeLike)
    _pushfwd_batched_rand(ctx, ν, sz, _stream_ndims(ν.origin))
end
@inline function _pushfwd_batched_rand(ctx::GenContext, ν::PushforwardMeasure, sz::SizeLike, ::StaticInteger)
    _pushfwd_draw(ctx, ν, _apply_batched(ν.f, batched_rand_impl(ctx, ν.origin, sz), ν.origin))
end
@inline function _pushfwd_batched_rand(ctx::GenContext, ν::PushforwardMeasure, sz::SizeLike, ::NoMSpaceElementSize)
    _batched_rand_pointwise(ctx, ν, sz)
end

###############################################################################
# pushfwd

"""
    pushfwd(f, μ, style = AdaptRootMeasure(); varsize)

Return the [pushforward
measure](https://en.wikipedia.org/wiki/Pushforward_measure) of `μ` under the
[measurable function](https://en.wikipedia.org/wiki/Measurable_function) `f`.

To manually specify an inverse, call
`pushfwd(InverseFunctions.setinverse(f, finv), μ, style)`.

`f` takes single variates of `μ` as `rand(μ)` returns them
(numbers, arrays, nested arrays for powers of array-variate measures,
tuples for tuple products) and returns the variates of the pushforward.
Batches of variates are passed through
[`MeasureBase.batched_apply(f, X)`](@ref MeasureBase.batched_apply),
which applies `f` variate by variate unless specialized for `f`.
`Base.BroadcastFunction(g)` applies `g` to each number of the variates,
which keep the layout of the variates of `μ`.

Pushforwards are only defined on the image of `f`. Kernels of measures
never throw for values in their variate space, but the inverse of `f` may
throw outside of the image: `logdensityof(pushfwd(exp, StdNormal()), -1.0)`
throws a `DomainError` from `log`.

`varsize` declares the size of the variates of the pushforward (`()` for
scalars). Without it, the size is that of `μ` for
`Base.BroadcastFunction`s, follows from the type `f` returns for variates
of the variate rank (or static size) of `μ`, or else is learned from `f`
applied to a test value of `μ` (see [`testvalue`](@ref)) when an
operation needs it (batched kernels, streams). Construction does not call
`f` to infer the size. It does map point masses immediately, so
`pushfwd(f, Dirac(x))` returns `Dirac(f(x))`.

The pushforward under a composition `g ∘ h` is
`pushfwd(g, pushfwd(h, μ))`.
"""
function pushfwd end
export pushfwd

@inline pushfwd(f) = Base.Fix1(pushfwd, f)
@inline pushfwd(f, μ; varsize = nothing) = _pushfwd_impl(f, asmeasure(μ), AdaptRootMeasure(), _declared_varsize(varsize))
@inline pushfwd(f, μ, style::PushFwdStyle; varsize = nothing) = _pushfwd_impl(f, asmeasure(μ), style, _declared_varsize(varsize))

@inline pushfwd(::typeof(identity), μ; varsize = nothing) = asmeasure(μ)
@inline pushfwd(::typeof(identity), μ, ::PushFwdStyle; varsize = nothing) = asmeasure(μ)

# The pushforward under a composition is the composition of the
# pushforwards, each function adapts the root measure of its own origin
# (e.g. the root of the target of an inner transport):
@inline pushfwd(f::ComposedFunction, μ; varsize = nothing) = pushfwd(f.outer, pushfwd(f.inner, μ); varsize)
@inline function pushfwd(f::ComposedFunction, μ, style::PushFwdStyle; varsize = nothing)
    pushfwd(f.outer, pushfwd(f.inner, μ, style), style; varsize)
end

_pushfwd_impl(f, μ, style, varsize) = _pushfwd_with_style(f, μ, _pushfwd_style(style, f, μ), varsize)

_pushfwd_with_style(f, μ, style, varsize) = PushforwardMeasure(f, inverse(f), μ, style, varsize)

function _pushfwd_with_style(
    f,
    μ::PushforwardMeasure{F,I,M,S},
    style::S,
    varsize,
) where {F,I,M,S<:PushFwdStyle}
    _composed_pushfwd(f, μ, style, varsize, _root_preserving(f, style) & _root_preserving(μ.f, style))
end
function _composed_pushfwd(f, μ::PushforwardMeasure, style, varsize, ::True)
    PushforwardMeasure(fcomp(f, μ.f), fcomp(μ.finv, inverse(f)), μ.origin, style, varsize)
end
fcomp(f::Base.BroadcastFunction, g::Base.BroadcastFunction) = Base.BroadcastFunction(fcomp(f.f, g.f))
_composed_pushfwd(f, μ::PushforwardMeasure, style, varsize, ::False) = PushforwardMeasure(f, inverse(f), μ, style, varsize)

# Keep a transport's source and target references available for density
# comparisons, even when it carries its root forward.
@inline _root_preserving(::Any, ::PushFwdStyle) = static(true)
@inline _root_preserving(::TransportFunction, ::Union{AdaptRootMeasure,PushfwdRootMeasure}) = static(false)
@inline _root_preserving(::Any, ::_LocalRootMeasure) = static(false)

# Simplifications for Dirac and WeightedMeasure origins are defined in
# smart-constructors.jl.

###############################################################################
# pullback

"""
    pullbck(f, μ, style = AdaptRootMeasure())

A _pullback_ is a dual concept to a _pushforward_. While a pushforward needs a
map _from_ the support of a measure, a pullback requires a map _into_ the
support of a measure. The log-density is then computed through function
composition, together with a volume correction as needed.

This can be useful, since the log-density of a `PushforwardMeasure` is computing
in terms of the inverse function; the "forward" function is not used at all. In
some cases, we may be focusing on log-density (and not, for example, sampling).

To manually specify an inverse, call 
`pullbck(InverseFunctions.setinverse(f, finv), μ, style)`.
"""
function pullbck end
export pullbck

@inline pullbck(f) = Base.Fix1(pullbck, f)
@inline pullbck(f, μ) = _pullback_impl(f, μ, AdaptRootMeasure())
@inline pullbck(f, μ, style::PushFwdStyle) = _pullback_impl(f, μ, style)

function _pullback_impl(f, μ, style = AdaptRootMeasure())
    pushfwd(inverse(f), μ, style)
end

@deprecate pullback(f, μ, style::PushFwdStyle = AdaptRootMeasure()) pullbck(f, μ, style) false

"""
    pullback(f, μ, style = AdaptRootMeasure())

Deprecated, use [`pullbck`](@ref).
"""
pullback

function Adapt.adapt_structure(to, ν::PushforwardMeasure)
    PushforwardMeasure(Adapt.adapt(to, ν.f), Adapt.adapt(to, ν.finv), Adapt.adapt(to, ν.origin), ν.style, ν.varsize)
end
