export WeightedMeasure, AbstractWeightedMeasure

"""
    abstract type AbstractWeightedMeasure <: AbstractMeasure

Supertype of measures that are constant multiples of their base measure,
like [`WeightedMeasure`](@ref) and [`NormalizedMeasure`](@ref). They
sample and transport like their base measure.
"""
abstract type AbstractWeightedMeasure <: AbstractMeasure end

# By default the weight for all measure is 1
_logweight(::AbstractMeasure) = 0
_logweight(μ::AbstractWeightedMeasure) = μ.logweight

@inline logdensity_def(d::AbstractWeightedMeasure, x) = _logweight_for(_logweight(d), x)

# Plain floating-point log-weights adopt the number type of the variate,
# log-weights that carry more information (dual numbers, traced values)
# promote as usual:
@inline _logweight_for(w, x) = w
@inline _logweight_for(w::Union{AbstractFloat,StaticFloat64}, x) = _logd_numtype(x)(dynamic(w))

# The weight-shifted density of a support-safe base density is support-safe,
# no explicit support check required:
@inline function logdensityof_impl(d::AbstractWeightedMeasure, x)
    _add_logweight(_logweight_for(_logweight(d), x), logdensityof_impl(basemeasure(d), x))
end

@inline function batched_logdensityof_impl(d::AbstractWeightedMeasure, X)
    _lazy_add_logweight(_logweight_for(_logweight(d), X), batched_logdensityof_impl(basemeasure(d), X))
end

# The base determines how many rows its variate consumes from a flat stream.
function logdensityof_with_rest(μ::AbstractWeightedMeasure, x::AbstractVector)
    ℓ, a, rest = logdensityof_with_rest(basemeasure(μ), x)
    return _add_logweight(_logweight_for(_logweight(μ), x), ℓ), a, rest
end
function batched_logdensityof_with_rest(μ::AbstractWeightedMeasure, x::AbstractVector, ::Tuple{})
    ℓ, _, rest = logdensityof_with_rest(μ, x)
    return ℓ, rest
end
function batched_logdensityof_with_rest(μ::AbstractWeightedMeasure, X::AbstractArray, sz::SizeLike)
    ℓ, rest = batched_logdensityof_with_rest(basemeasure(μ), X, sz)
    return _lazy_add_logweight(_logweight_for(_logweight(μ), X), ℓ), rest
end

# A zero weight gives zero densities, also where the base density is
# infinite:
@inline _add_logweight(ℓ_w, ℓ) = (y = ℓ_w + ℓ; ifelse(isneginf(ℓ_w), oftype(y, ℓ_w), y))
@inline _add_logweight(ℓ_w::StaticFloat64, ℓ) =
    isneginf(ℓ_w) ?
        (ℓ isa StaticFloat64 ? static(-Inf) : oftype(dynamic(ℓ_w) + ℓ, -Inf)) :
        ℓ_w + ℓ
@inline _lazy_add_logweight(ℓ_w, ℓ::Number) = _add_logweight(ℓ_w, ℓ)
@inline _lazy_add_logweight(ℓ_w, ℓ) = Broadcast.instantiate(Broadcast.broadcasted(_add_logweight, ℓ_w, ℓ))
@inline function batched_logdensity_def(d::AbstractWeightedMeasure, X)
    _lazy_add(_logweight_for(_logweight(d), X), _zero_logd_batch(X, _stream_ndims(basemeasure(d))))
end

@inline rand_impl(ctx::_DrawSource, μ::AbstractWeightedMeasure) = _draw_component(ctx, basemeasure(μ))
@inline batched_rand_impl(ctx::GenContext, μ::AbstractWeightedMeasure, sz::SizeLike) =
    batched_rand_impl(ctx, basemeasure(μ), sz)

testvalue(::Type{T}, μ::AbstractWeightedMeasure) where {T} = testvalue(T, basemeasure(μ))

###############################################################################

"""
    struct WeightedMeasure{R,M} <: AbstractWeightedMeasure
        logweight :: R
        base :: M
    end
"""
struct WeightedMeasure{R,M} <: AbstractWeightedMeasure
    logweight::R
    base::M
end

@inline mspace_elsize(μ::WeightedMeasure) = mspace_elsize(μ.base)
@inline mspace_flatsize(μ::WeightedMeasure) = mspace_flatsize(μ.base)
@inline mspace_flatsize(::Type{<:WeightedMeasure{<:Any,M}}) where {M} = mspace_flatsize(M)
@inline mspace_ndims(::Type{<:WeightedMeasure{<:Any,M}}) where {M} = mspace_ndims(M)
@inline stream_ndims(::Type{<:WeightedMeasure{<:Any,M}}) where {M} = stream_ndims(M)
@inline fixed_stream_size(::Type{<:WeightedMeasure{<:Any,M}}) where {M} = fixed_stream_size(M)
@inline _ref_descriptor(::Type{<:WeightedMeasure{<:Any,M}}) where {M} = _type_ref_summary(M)
@inline _root_insupport(μ::WeightedMeasure, x) = _root_insupport(μ.base, x)

function massof(w::WeightedMeasure)
    m = massof(w.base)
    m isa AbstractUnknownMass && return exp(w.logweight) * m
    return exp(_add_logweight(w.logweight, _normalizing_logmass(w.base, m)))
end
_normalizing_logmass(μ::WeightedMeasure, mass) = _sampling_logmass(μ)
_sampling_logmass(μ::WeightedMeasure) = _add_logweight(μ.logweight, _sampling_logmass(μ.base))

localmeasure(μ::WeightedMeasure, x) = WeightedMeasure(μ.logweight, localmeasure(μ.base, x))

basemeasure(μ::AbstractWeightedMeasure) = μ.base
@inline basemeasure_depth(μ::WeightedMeasure) = static(1) + basemeasure_depth(μ.base)

function Pretty.tile(d::WeightedMeasure)
    weight = round(dynamic(exp(d.logweight)), sigdigits = 4)
    Pretty.pair_layout(Pretty.tile(weight), Pretty.tile(d.base), sep = " * ")
end

function Base.:*(k::T, m::AbstractMeasure) where {T<:Number}
    logk = log(k)
    return weightedmeasure(logk, m)
end

Base.:*(m::AbstractMeasure, k::Number) = k * m

# A zero multiplier removes even an atom singular to the other measure.
# Check the log-weight directly so finite weights cannot underflow to zero.
@inline _nonzero_weight(μ::WeightedMeasure) = !isneginf(dynamic(μ.logweight))
function insupportof(μ::WeightedMeasure, x)
    ins = insupportof(μ.base, x)
    ins isa NoFastInsupport && return ins
    return _nonzero_weight(μ) & _insupport_bool(ins)
end
@inline _relative_support(μ::WeightedMeasure, x) = _nonzero_weight(μ) & _relative_support(μ.base, x)
@inline _relative_support(μ::AbstractWeightedMeasure, x) = _relative_support(basemeasure(μ), x)

# The Stieltjes measure function scales with the weight:
smf(μ::AbstractWeightedMeasure, x) = _scaled_smf(exp(_logweight(μ)), smf(basemeasure(μ), x))
invsmf(μ::AbstractWeightedMeasure, p) = invsmf(basemeasure(μ), p / exp(_logweight(μ)))
smf(μ::AbstractWeightedMeasure, a, x) = _scaled_smf(exp(_logweight(μ)), smf(basemeasure(μ), a, x))
invsmf(μ::AbstractWeightedMeasure, a, p) = invsmf(basemeasure(μ), a, p / exp(_logweight(μ)))
csmf(μ::AbstractWeightedMeasure, x) = _scaled_smf(exp(_logweight(μ)), csmf(basemeasure(μ), x))
invcsmf(μ::AbstractWeightedMeasure, p) = invcsmf(basemeasure(μ), p / exp(_logweight(μ)))
logsmf(μ::AbstractWeightedMeasure, x) = _shifted_logsmf(_logweight(μ), logsmf(basemeasure(μ), x))
logcsmf(μ::AbstractWeightedMeasure, x) = _shifted_logsmf(_logweight(μ), logcsmf(basemeasure(μ), x))
invlogsmf(μ::AbstractWeightedMeasure, logp) = invlogsmf(basemeasure(μ), logp - _logweight(μ))
invlogcsmf(μ::AbstractWeightedMeasure, logp) = invlogcsmf(basemeasure(μ), logp - _logweight(μ))

@inline _scaled_smf(w, F) = w * F
@inline _scaled_smf(w, F::NoSMF) = F
@inline _shifted_logsmf(logw, logF) = logw + logF
@inline _shifted_logsmf(logw, logF::NoSMF) = logF

# Weighted measures transport like their base:
@inline _unweighted(μ::AbstractWeightedMeasure) = _unweighted(basemeasure(μ))
@inline _transport_base(μ::AbstractWeightedMeasure, x) = basemeasure(μ)
@inline transport_to_std(::Type{S}, μ::AbstractWeightedMeasure, x) where {S<:StdMeasure} =
    transport_to_std(S, _transport_base(μ, x), x)
@inline transport_from_std(::Type{S}, μ::AbstractWeightedMeasure, z) where {S<:StdMeasure} =
    transport_from_std(S, _transport_base(μ, z), z)
@inline transport_to_std_with_rest(::Type{S}, μ::AbstractWeightedMeasure, x::AbstractVector) where {S<:StdMeasure} =
    transport_to_std_with_rest(S, _transport_base(μ, x), x)
@inline transport_to_std_with_rest(::Type{S}, μ::AbstractWeightedMeasure, x::NamedTuple) where {S<:StdMeasure} =
    transport_to_std_with_rest(S, _transport_base(μ, x), x)
@inline transport_from_std_with_rest(::Type{S}, μ::AbstractWeightedMeasure, z::AbstractVector) where {S<:StdMeasure} =
    transport_from_std_with_rest(S, _transport_base(μ, z), z)

@inline batched_transport_to_std(::Type{S}, μ::AbstractWeightedMeasure, X) where {S<:StdMeasure} =
    batched_transport_to_std(S, _transport_base(μ, X), X)
@inline batched_transport_from_std(::Type{S}, μ::AbstractWeightedMeasure, Z::AbstractArray) where {S<:StdMeasure} =
    batched_transport_from_std(S, _transport_base(μ, Z), Z)
@inline batched_transport_to_std_with_rest(::Type{S}, μ::AbstractWeightedMeasure, X::AbstractArray, sz::SizeLike) where {S<:StdMeasure} =
    batched_transport_to_std_with_rest(S, _transport_base(μ, X), X, sz)
@inline batched_transport_from_std_with_rest(::Type{S}, μ::AbstractWeightedMeasure, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure} =
    batched_transport_from_std_with_rest(S, _transport_base(μ, Z), Z, sz)

# Weighted measures have the variate layout of their base, also as bases of
# (nested) powers and as marginals of products:
@inline _pwr_unwrap(μ::AbstractWeightedMeasure) = _pwr_unwrap(basemeasure(μ))
@inline _pwr_dims(μ::AbstractWeightedMeasure) = _pwr_dims(basemeasure(μ))
@inline _pwr_variate(μ::AbstractWeightedMeasure, A::AbstractArray) = _pwr_variate(basemeasure(μ), A)
@inline _pwr_variate(μ::AbstractWeightedMeasure, A::Union{Tuple,NamedTuple}) = _pwr_variate(basemeasure(μ), A)
@inline _pwr_nest(μ::AbstractWeightedMeasure, B::AbstractArray) = _pwr_nest(basemeasure(μ), B)
@inline _check_pwr_components(X, μ::AbstractWeightedMeasure, dims::Dims) = _check_pwr_components(X, basemeasure(μ), dims)
@inline _batch_variates(Y, μ::AbstractWeightedMeasure) = _batch_variates(Y, basemeasure(μ))
@inline _as_stream_batch(X::Union{Tuple,NamedTuple}, μ::AbstractWeightedMeasure) = _as_stream_batch(X, basemeasure(μ))
@inline _stream_batch(μ::AbstractWeightedMeasure, R::AbstractArray) = _stream_batch(basemeasure(μ), R)
@inline _stream_variate(μ::AbstractWeightedMeasure, a) = _stream_variate(basemeasure(μ), a)
@inline _fixed_stream_length(μ::AbstractWeightedMeasure) = _fixed_stream_length(basemeasure(μ))

Adapt.adapt_structure(to, μ::WeightedMeasure) = WeightedMeasure(μ.logweight, Adapt.adapt(to, μ.base))
