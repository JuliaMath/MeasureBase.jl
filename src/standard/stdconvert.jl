# Direct transports between standard measures, tail-accurate in both
# directions. Transports via StdUniform lose the upper tail of unbounded
# measures, since the uniform variate saturates at one. The branches not
# taken stay finite, so that reverse-mode derivatives don't become NaN.

# Standard normal log-cdf and log-ccdf:
@inline _normlogcdf(z) = _logerfc(-z * invsqrt2) - logtwo
@inline _normlogccdf(z) = _logerfc(z * invsqrt2) - logtwo

# Complementary standard normal cdf, accurate for large positive arguments:
@inline _normccdf(z) = _erfc(z * invsqrt2) / 2

# In the upper tails via the log-ccdf and its inverse, the square of `z`
# must not overflow:
@inline function transport_def(::StdExponential, ::StdNormal, z)
    T = float(real_numtype(typeof(z)))
    zmax = sqrt(floatmax(T))
    lower = z < zero(z)
    _select(
        lower,
        () -> -log1p(-Φ(ifelse(lower, z, zero(z)))),
        () -> -_normlogccdf(ifelse(z > zmax, zmax, ifelse(lower, zero(z), z))),
    )
end

@inline function transport_def(::StdNormal, μ::StdExponential, x)
    xf = float(x)
    l2 = oftype(xf, logtwo)
    lower = xf < l2
    y = _select(
        lower,
        () -> Φinv(_unit_interior(-expm1(-ifelse(xf < zero(xf), zero(xf), ifelse(lower, xf, zero(xf)))))),
        () -> -_norminvlogcdf(-ifelse(lower, l2, xf)),
    )
    _nan_outside(μ, x, y)
end

@inline function transport_def(::StdLogistic, ::StdNormal, z)
    T = float(real_numtype(typeof(z)))
    zf = float(z)
    zmax = sqrt(floatmax(T))
    central = abs(zf) < T(0.7)
    _select(
        central,
        () -> 2 * atanh(_erf(ifelse(central, zf, zero(zf)) * invsqrt2)),
        () -> begin
            neg = zf < zero(zf)
            a_raw = ifelse(neg, -zf, zf)
            a_lo = ifelse(central, T(0.7), a_raw)
            a = ifelse(a_lo > zmax, zmax, a_lo)
            y = _select(a < T(9), () -> log1p(-_normccdf(a)) - _normlogccdf(a), () -> -_normlogccdf(a))
            ifelse(neg, -y, y)
        end,
    )
end

@inline function transport_def(::StdNormal, ::StdLogistic, l)
    lower = l < zero(l)
    _select(
        lower,
        () -> Φinv(_unit_interior(logistic(ifelse(lower, l, zero(l))))),
        () -> -Φinv(_unit_interior(logistic(-ifelse(lower, zero(l), l)))),
    )
end

@inline transport_def(::StdLogistic, μ::StdExponential, x) = _nan_outside(μ, x, log(_positive_prob(abs(expm1(-float(x))))) + x)

@inline transport_def(::StdExponential, ::StdLogistic, l) = log1pexp(l)


"""
    MeasureBase.stdconvert(::Type{S}, ::Type{T}, x)

Convert a variate `x` of the standard measure type `T` into a variate of
the standard measure type `S`, elementwise for arrays.
"""
function stdconvert end

@inline stdconvert(::Type{S}, ::Type{S}, x) where {S<:StdMeasure} = _std_masked(S(), x)
@inline stdconvert(::Type{S}, ::Type{T}, x) where {S<:StdMeasure,T<:StdMeasure} = _StdConvert{S,T}()(x)

struct _StdConvert{S,T} <: Function end
@inline (::_StdConvert{S,T})(x::Number) where {S,T} = transport_def(S(), T(), x)
@inline (k::_StdConvert)(x::AbstractArray) = broadcast(k, x)


"""
    MeasureBase.StdPowerMeasure{MU<:StdMeasure,N}

The type of an `N`-dimensional power of a standard measure of type `MU`.
"""
const StdPowerMeasure{MU<:StdMeasure,N} = PowerMeasure{MU,<:NTuple{N,OneToLike}}

# Independent marginals can produce the terminal uniform coordinates directly.
@inline _transport_pivot(::StdPowerMeasure{StdUniform}, ::ProductMeasure) = StdUniform

# Concatenation copies the marginal coordinates. A uniform field already
# in support can contribute its own storage directly.
function _marginal_stdstream(
    ::Type{StdUniform}, μ::StdPowerMeasure{T,1}, x::Vector{<:Union{Float32,Float64}},
) where {T<:Union{StdNormal,StdUniform,StdExponential,StdLogistic}}
    _check_pwr_shape(μ, x)
    T === StdUniform && all(Base.Fix1(insupportof, StdUniform()), x) && return x
    return broadcast(Base.Fix1(_ToStd{StdUniform}(), pwr_base(μ)), x)
end

# Powers of standard measures transport directly, by elementwise conversion:
function transport_def(ν::StdPowerMeasure{NU}, μ::StdPowerMeasure{MU}, x) where {NU<:StdMeasure,MU<:StdMeasure}
    _pwr_variate(ν, maybestatic_reshape(stdconvert(NU, MU, x), mspace_flatsize(ν)))
end

function batched_transport_def(ν::StdPowerMeasure{NU}, μ::StdPowerMeasure{MU}, X::AbstractArray) where {NU<:StdMeasure,MU<:StdMeasure}
    _check_flatsize(X, mspace_flatsize(μ))
    Z = _as_stream_batch(stdconvert(NU, MU, X), μ)
    _reshape_consumed(Z, size_tuple(mspace_flatsize(ν)))
end
