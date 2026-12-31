# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseReactantExt

using Reactant: Reactant, TracedRNumber, TracedRArray, @trace
using EnzymeCore: ignore_derivatives, within_autodiff
using SpecialFunctions: erf, erfc, erfinv, loggamma, loggamma1p
import MeasureBase
using MeasureBase: RealValues, IntegerValues, GenContext
using IntervalSets: Interval, endpoints, closedendpoints

Base.in(::TracedRNumber{<:Real}, ::RealValues) = true
Base.in(::TracedRNumber{<:Integer}, ::IntegerValues) = true
Base.in(x::TracedRNumber{<:AbstractFloat}, ::IntegerValues) = isfinite(x) & (x == floor(x))
# Interval membership must evaluate both comparisons when the point or
# either endpoint is traced. Preserve each endpoint's open or closed bound.
function _in_interval(i::Interval, x)
    a, b = endpoints(i)
    left, right = closedendpoints(i)
    (left ? a <= x : a < x) & (right ? x <= b : x < b)
end
MeasureBase.insupportof(μ::MeasureBase.Lebesgue{<:Interval}, x::TracedRNumber{<:Real}) =
    _in_interval(μ.support, x)
MeasureBase.insupportof(μ::MeasureBase.Lebesgue{<:Interval{L,R,<:TracedRNumber{<:Real}}}, x::Real) where {L,R} =
    _in_interval(μ.support, x)
MeasureBase._is_real_variate_type(::Type{<:Reactant.RNumber{<:Real}}) = true
MeasureBase._draw_numbertype(::Type{TracedRNumber{T}}) where {T} = T
MeasureBase._count_image(f, k::TracedRNumber{<:AbstractFloat}) =
    f(Reactant.TracedUtils.promote_to(TracedRNumber{Int}, k))
MeasureBase._stream_atom(::Type{T}, k::TracedRNumber) where {T} =
    Reactant.TracedUtils.promote_to(TracedRNumber{T}, k)
# Concatenate traced vectors directly, avoiding scalar updates in mixed vcat.
MeasureBase._join_stream(x::TracedRNumber, μ) = vcat(x)
MeasureBase._convert_draw_array(::Type{TracedRNumber{T}}, X::AbstractArray{<:Any,N}) where {T,N} =
    Reactant.TracedUtils.promote_to(Reactant.TracedRArray{T,N}, X)

MeasureBase._counting_scalar(samples::Reactant.TracedRArray) = Reactant.@allowscalar only(samples)

@static if isdefined(Reactant.Ops, :ignore_derivatives)
    # The count-table scale is constant, so the centered ratio has the weight derivatives of log(q).
    @inline function MeasureBase._multinomial_centered_logratio(q::TracedRNumber{<:AbstractFloat}, ratio)
        within_autodiff() || return ratio
        lq = MeasureBase._multinomial_logprob(q)
        ignore_derivatives(ratio) + (lq - ignore_derivatives(lq))
    end
    @inline function MeasureBase._integer_logfactorial_residual(k::TracedRNumber{<:AbstractFloat}, y)
        within_autodiff() ? y - ignore_derivatives(y) : zero(y)
    end
end

function MeasureBase._count_logfactorial(k::TracedRNumber{<:AbstractFloat})
    y = loggamma(k + 1)
    unit = iszero(k) | (k == 1)
    # Device loggamma can miss zero at 1 or 2. Preserve its count derivatives.
    ifelse(unit, MeasureBase._integer_logfactorial_residual(ifelse(unit, k, zero(k)), y), y)
end

function MeasureBase._broadcast_variate_slices(f, X::Reactant.AnyTracedRArray, out::AbstractArray)
    dims = collect(1:(ndims(X) - ndims(out)))
    reshape(mapslices(f, X; dims), size(out))
end

function MeasureBase._reject_counting_bits!(ctx, bits::Reactant.TracedRArray, threshold)
    Reactant.@trace while any(<(threshold), bits)
        MeasureBase._redraw_counting_bits!(ctx, bits, threshold)
    end
    return bits
end

MeasureBase._values_known(::Union{TracedRNumber,AbstractArray{<:TracedRNumber}}) = false

# Rejection loops over traced batches are compiled as loops:
function MeasureBase._rejection_loop(round::F, ctx::GenContext, result, pending::TracedRArray{Bool}, param) where {F}
    @trace while any(pending)
        candidate, accepted = round(ctx, param)
        result = ifelse.(pending .& accepted, candidate, result)
        pending = pending .& .!accepted
    end
    return result
end
function MeasureBase._rejection_loop(round::F, ctx::GenContext, result, pending::TracedRNumber{Bool}, param) where {F}
    @trace while pending
        candidate, accepted = round(ctx, param)
        result = ifelse(pending & accepted, candidate, result)
        pending = pending & !accepted
    end
    return result
end

# Traced floating-point numbers aren't `AbstractFloat`s, so the context
# precision would pass them by. Traced integers stay as they are:
MeasureBase.convert_realtype(::Type{T}, x::TracedRNumber{<:AbstractFloat}) where {T<:Real} =
    Reactant.TracedUtils.promote_to(TracedRNumber{T}, x)
MeasureBase.convert_realtype(::Type{T}, x::AbstractArray{<:TracedRNumber{<:AbstractFloat}}) where {T<:Real} = T.(x)

# SpecialFunctions has no traced incomplete Gamma or Beta. Evaluate one
# tail in log space and recover the other with expm1. Accumulate in
# Float64 since the fraction loses precision near a concentrated mode.
const _FixedShape = Union{AbstractFloat,Rational,Integer}
MeasureBase._gamma_tails(a::_FixedShape, x::TracedRNumber{<:AbstractFloat}) =
    _traced_tails(_gamma_logtail, MeasureBase._gamma_logpdf, x, a)
MeasureBase._beta_tails(a::_FixedShape, b::_FixedShape, x::TracedRNumber{<:AbstractFloat}) =
    _traced_tails(_beta_logtail, MeasureBase._beta_logpdf, x, a, b)

function _traced_tails(tail, logpdf, x::TracedRNumber{T}, shapes...) where {T}
    R = promote_type(T, map(a -> typeof(float(a)), shapes)...)
    z = MeasureBase.convert_realtype(Float64, x)
    # Reverse mode cannot store a tape of data-dependent length. With fixed
    # shapes the two CDF slopes are the density and its negative.
    u = within_autodiff() ? ignore_derivatives(z) : z
    params = map(Float64, shapes)
    logd = logpdf(params..., u)
    lower, lp = tail(params..., u, logd)
    lp = min(zero(u), lp)
    p = ifelse(lower, exp(lp), -expm1(lp))
    q = ifelse(lower, -expm1(lp), exp(lp))
    if within_autodiff()
        δ = (z - u) * exp(ifelse(isfinite(logd), logd, -Inf))
        p, q = p + δ, q - δ
    end
    return MeasureBase.convert_realtype(R, p), MeasureBase.convert_realtype(R, q)
end

function _gamma_logtail(a, x, logd)
    if a >= 1e8
        # Beyond a one percent deviation the smaller tail underflows.
        t = clamp((x - a) / a, -0.01, 0.01)
        return x < a, MeasureBase._gamma_central_logtail(a, t, x >= a)
    end
    lower = x <= max(1.0, a)
    budget = MeasureBase._special_budget(a)
    # The lower series uses the Taylor expansion of exp(-x) for a < 1.
    # Its correction to one stays small even as a approaches zero.
    z = ifelse(lower, x, zero(x))
    k, term, s = zero(x), one(x), zero(x)
    @trace while (abs(term) > eps(Float64) * abs(s)) & (k < budget)
        k = k + 1
        r = z / (a + k)
        term = term * ifelse(a < 1, -r * ((a + (k - 1)) / k), r)
        s = s + term
    end
    prefactor = if a < 1
        a * log(x) - loggamma1p(a)
    else
        logd + log(x) - log(a)
    end
    lp = ifelse(k < budget, prefactor + log1p(s), NaN)

    # Wallis recurrence for the upper fraction, normalized by the latest
    # denominator. The two initial state values must not alias under tracing.
    b = ifelse(lower, one(x), x - a) + 1
    r = inv(b)
    prev, h, k = zero(x), copy(r), zero(x)
    @trace while !lower & (abs(h - prev) > eps(Float64) * abs(h)) & (k < budget)
        k = k + 1
        c = k * (a - k) * r
        r = inv(b + 2k + c)
        prev, h = h, ((b + 2k) * h + c * prev) * r
    end
    lq = ifelse(k < budget, logd + log(x) + log(h), NaN)
    return lower, ifelse(lower, lp, lq)
end

# Reactant lacks fma. Center x before multiplying and evaluate the
# rounding error of the fixed center with a host fma.
function _centered_product(x, s, offset)
    center = -offset / s
    (x - center) * s + fma(center, s, offset)
end

function _beta_logtail(a, b, x, logd)
    if a == 1
        return false, b * log1p(-x)
    elseif b == 1
        return true, a * log(x)
    end
    near, central = if min(a, b) >= 1e8
        MeasureBase._beta_central_logcdf(a, b, x, 1 - x, _centered_product)
    else
        false, zero(x)
    end
    lower = x <= (a + 1) / (a + b + 2)
    u, v = ifelse(lower, x, 1 - x), ifelse(lower, 1 - x, x)
    r, s = ifelse(lower, a, b), ifelse(lower, b, a)
    c = one(x)
    d = inv(v + ((1 - s) / (r + 1)) * u)
    k, h = zero(x), copy(d)
    tiny = floatmin(Float64) / eps(Float64)
    @trace while !near & ((k == 0) | (abs(c * d - 1) > 4eps(Float64))) & (k < 100_000)
        k = k + 1
        c, d, h = MeasureBase._beta_fraction_step(r, s, u, v, k, c, d, h, tiny)
    end
    lp = logd + log(x) + log1p(-x) + log(h / r)
    tail = ifelse(u == 0, -Inf, ifelse(k < 100_000, lp, NaN))
    return near | lower, ifelse(near, central, tail)
end

# CHLO provides erf_inv but no erfc_inv, and `erf_inv(2p - 1)` saturates in
# the tails, so traced code uses Wichura's rational approximation of the
# standard normal quantile (algorithm AS 241, PPND16), branch-free and
# accurate to a few 1e-16 relative in both tails for Float64:
MeasureBase.Φinv(p::TracedRNumber{T}) where {T<:Real} = _ppnd16(p, float(T))
# The central numerator has a coefficient larger than floatmax(Float16).
function MeasureBase.Φinv(p::TracedRNumber{Float16})
    q = MeasureBase.convert_realtype(Float32, p)
    MeasureBase.convert_realtype(Float16, _ppnd16(q, Float32))
end

const _ppnd16_a = (3.387132872796366608, 133.14166789178437745, 1971.5909503065514427, 13731.693765509461125,
    45921.953931549871457, 67265.770927008700853, 33430.575583588128105, 2509.0809287301226727)
const _ppnd16_b = (1.0, 42.313330701600911252, 687.1870074920579083, 5394.1960214247511077,
    21213.794301586595867, 39307.89580009271061, 28729.085735721942674, 5226.495278852545925)
const _ppnd16_c = (1.42343711074968357734, 4.6303378461565452959, 5.7694972214606914055, 3.64784832476320460504,
    1.27045825245236838258, 0.24178072517745061177, 0.0227238449892691845833, 7.7454501427834140764e-4)
const _ppnd16_d = (1.0, 2.05319162663775882187, 1.6763848301838038494, 0.68976733498510000455,
    0.14810397642748007459, 0.0151986665636164571966, 5.475938084995344946e-4, 1.05075007164441684324e-9)
const _ppnd16_e = (6.6579046435011037772, 5.4637849111641143699, 1.7848265399172913358, 0.29656057182850489123,
    0.026532189526576123093, 0.0012426609473880784386, 2.71155556874348757815e-5, 2.01033439929228813265e-7)
const _ppnd16_f = (1.0, 0.59983220655588793769, 0.13692988092273580531, 0.0148753612908506148525,
    7.868691311456132591e-4, 1.8463183175100546818e-5, 1.4215117583164458887e-7, 2.04426310338993978564e-15)

@inline _ratpoly(x, num, den, ::Type{T}) where {T} = evalpoly(x, map(T, num)) / evalpoly(x, map(T, den))

# All three regions are evaluated on arguments clamped into their range,
# so that the unselected ones stay finite:
function _ppnd16(p, ::Type{T}) where {T<:AbstractFloat}
    q = p - T(0.5)
    q_c = clamp(q, T(-0.425), T(0.425))
    x_c = q_c * _ratpoly(T(0.180625) - q_c * q_c, _ppnd16_a, _ppnd16_b, T)
    r = sqrt(-log(min(p, 1 - p)))
    x_m = _ratpoly(clamp(r, T(1.6), T(5)) - T(1.6), _ppnd16_c, _ppnd16_d, T)
    x_t = _ratpoly(max(r, T(5)) - T(5), _ppnd16_e, _ppnd16_f, T)
    x_tails = ifelse(r <= T(5), x_m, x_t)
    ifelse(abs(q) <= T(0.425), x_c, ifelse(q < 0, -x_tails, x_tails))
end

# Traced error functions lower via Reactant's SpecialFunctions overlays
# (CHLO erf, erfc, erf_inv) and branch-free rational/asymptotic tails:
const _TracedPlainReal = Union{
    AbstractFloat,Integer,Rational,AbstractIrrational,
    MeasureBase.StaticFloat64,MeasureBase.StaticInt,
}

MeasureBase._erf(x::TracedRNumber{<:Real}) = erf(x)
MeasureBase._erfc(x::TracedRNumber{<:Real}) = erfc(x)
MeasureBase._erfcinv(y::TracedRNumber{<:Real}) = -MeasureBase.Φinv(y / 2) * MeasureBase.invsqrt2
function MeasureBase._erfinv(x::TracedRNumber{<:Real})
    T = float(MeasureBase.real_numtype(typeof(x)))
    neg = x < zero(x)
    ax = ifelse(neg, -x, x)
    central = ax < T(0.75)
    xc = ifelse(central, x, zero(x))
    tail = MeasureBase._erfcinv(one(x) - ifelse(central, T(0.75), ifelse(ax > one(x), one(x), ax)))
    ifelse(central, erfinv(xc), ifelse(neg, -tail, tail))
end

function _traced_erf2(a, b)
    af, bf = promote(float(a), float(b))
    upper = af + bf > zero(af + bf)
    lo, hi = ifelse(upper, -bf, af), ifelse(upper, -af, bf)
    s = oftype(af, MeasureBase.invsqrt2)
    both_central = (abs(af) <= s) & (abs(bf) <= s)
    ifelse(both_central, erf(bf) - erf(af), erfc(-hi) - erfc(-lo))
end
MeasureBase._erf(a::TracedRNumber{<:Real}, b::TracedRNumber{<:Real}) = _traced_erf2(a, b)
MeasureBase._erf(a::TracedRNumber{<:Real}, b::_TracedPlainReal) = _traced_erf2(a, b)
MeasureBase._erf(a::_TracedPlainReal, b::TracedRNumber{<:Real}) = _traced_erf2(a, b)

function MeasureBase._erfcx(x::TracedRNumber{<:Real})
    T = float(MeasureBase.real_numtype(typeof(x)))
    x, cut = promote(x, sqrt(-log(floatmin(T))) - one(T))
    below = x < cut
    xd = ifelse(below, max(x, -cut), zero(x))
    y = ifelse(below, cut, x)
    s = inv(2 * y^2)
    series = 1 - s * (1 - 3s * (1 - 5s * (1 - 7s * (1 - 9s * (1 - 11s)))))
    val = ifelse(below, exp(xd^2) * erfc(xd), series / (y * T(MeasureBase.sqrtπ)))
    ifelse(x < -cut, oftype(val, Inf), val)
end

function MeasureBase._logerfc(x::TracedRNumber{<:Real})
    T = float(MeasureBase.real_numtype(typeof(x)))
    x, cut = promote(x, sqrt(-log(floatmin(T))) - one(T))
    below_cut = x < cut
    x_direct = ifelse(below_cut, x, cut)
    y = ifelse(below_cut, cut, x)
    s = inv(2 * y^2)
    series = 1 - s * (1 - 3s * (1 - 5s * (1 - 7s * (1 - 9s * (1 - 11s)))))
    ifelse(below_cut, log(erfc(x_direct)), log(series) - y^2 - log(y * T(MeasureBase.sqrtπ)))
end

end # module MeasureBaseReactantExt
