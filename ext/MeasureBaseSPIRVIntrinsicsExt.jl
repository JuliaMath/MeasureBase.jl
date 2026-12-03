# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseSPIRVIntrinsicsExt

import MeasureBase as MB
import SPIRVIntrinsics: method_table
using Base.Experimental: @overlay
using SpecialFunctions: gamma_inc_taylor_x, loggamma, loggamma1p, loggammadiv

# Positive shapes need neither reflection nor the recursive sign logic of logabsbeta.
@overlay method_table function MB._positive_logbeta(a::T, b::T) where {T<:Union{Float32,Float64}}
    lo, hi = minmax(a, b)
    hi > 8 && return loggamma(lo) + loggammadiv(lo, hi)
    loggamma(lo) + loggamma(hi) - loggamma(lo + hi)
end

# The regularized Gamma tails use the existing series and continued fraction.
# Near the mode of a very concentrated Gamma they need O(sqrt(a)) terms.
# Temme's uniform expansion (DLMF 8.12.3–4) uses two corrections there.
function _gamma_logtail(a::Float64, x::Float64, upper)
    x == 0 && return upper ? 0.0 : -Inf
    x == Inf && return upper ? -Inf : 0.0
    if a < 1 && x < 1.1
        p, q = gamma_inc_taylor_x(a, x, 0)
        if upper
            p, q = q, p
        end
        return p < q ? log(p) : log1p(-q)
    end
    offset = (x - a) / a
    if a >= 1e8 && abs(offset) <= 0.01
        η = copysign(sqrt(-2MB.log1pmx(offset)), offset)
        z = η * sqrt(a)
        right = x >= a
        abs(z) > 40 && return upper == right ? -Inf : 0.0
        # Taylor coefficients at η=0 avoid cancellation in C0 and C1.
        c0 = evalpoly(η, (-1/3, 1/12, -2/135, 1/864, 1/2835))
        c1 = -1/540 - η/288
        normal = MB._normlogcdf(-abs(z))
        correction = (c0 + c1/a) * exp(-z*z/2 - (log(a) + log(2π))/2 - normal)
        small = normal + log1p(right ? correction : -correction)
        return upper == right ? small : log(-expm1(small))
    end
    lower = x <= max(1.0, a)
    tail = lower ? MB._gamma_lower_series(a, x, true) : MB._gamma_upper_fraction(a, x, true)
    upper == lower ? log(-expm1(min(tail, 0.0))) : tail
end

function _gamma_prob(a, x, upper)
    T = float(promote_type(typeof(a), typeof(x)))
    T(exp(_gamma_logtail(Float64(a), Float64(x), upper)))
end

function _gamma_inverse(shape, prob, upper)
    T = float(promote_type(typeof(shape), typeof(prob)))
    prob == 0 && return upper ? T(Inf) : zero(T)
    prob == 1 && return upper ? zero(T) : T(Inf)
    a, p = Float64(shape), Float64(prob)
    if p > 0.5
        p = 1 - p
        upper = !upper
    end
    logp = log(p)
    lo, hi = log(nextfloat(0.0)), log(floatmax(Float64))
    # Wilson–Hilferty for ordinary shapes, leading power or exponential in a tail.
    z = MB.Φinv(p) * (upper ? -1 : 1)
    w = 1 - inv(9a) + z/(3sqrt(a))
    v = if a >= 1 && w > 0
        log(a) + 3log(w)
    elseif upper && p < a && logp < -2
        log(max(a, -logp + (a-1)*log(-logp) - loggamma(a)))
    else
        lg = a < 0.5 ? loggamma1p(a) : loggamma(a + 1)
        ((upper ? log1p(-p) : logp) + lg) / a
    end
    v < lo - log(2.0) && return zero(T)
    v = clamp(v, lo, hi)
    x = exp(v)
    for _ in 1:80
        tail = _gamma_logtail(a, x, upper)
        residual = tail - logp
        if upper ? residual > 0 : residual < 0
            lo = v
        else
            hi = v
        end
        step = residual * exp(tail - MB._gamma_logpdf(a, x) - v)
        abs(step) <= 4eps() * max(1.0, abs(v)) && break
        next = upper ? v + step : v - step
        lo < next < hi || (next = (lo + hi) / 2)
        next == v && break
        v = next
        x = exp(v)
    end
    tail = _gamma_logtail(a, x, upper)
    isfinite(tail) || return T(x)
    dx = (logp - tail) * exp(tail - MB._gamma_logpdf(a, x))
    T(upper ? x - dx : x + dx)
end

@overlay method_table MB._gamma_cdf_impl(::Type{Nothing}, a, x) = _gamma_prob(a, x, false)
@overlay method_table MB._gamma_ccdf_impl(::Type{Nothing}, a, x) = _gamma_prob(a, x, true)
@overlay method_table MB._gamma_quantile_impl(::Type{Nothing}, a, p) = _gamma_inverse(a, p, false)
@overlay method_table MB._gamma_cquantile_impl(::Type{Nothing}, a, p) = _gamma_inverse(a, p, true)

end # module MeasureBaseSPIRVIntrinsicsExt
