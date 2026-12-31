using ErrorFunctions: erf, erfc, erfcx, erfinv, erfcinv, logerfc, _erfcx_deriv
using IrrationalConstants: invsqrt2, invsqrt2π, invsqrtπ, log2π, logtwo, sqrt2, sqrtπ

# Thin wrappers around ErrorFunctions so that Static numbers unwrap and the
# ForwardDiff, ChainRulesCore, EnzymeCore, Mooncake and Reactant extensions
# can attach derivative and tracing rules without type piracy:
@inline _erf(x::Base.IEEEFloat) = erf(x)
@inline _erf(x::Real) = _erf_nonieee(_dynamic_float(x))
@inline _erf_nonieee(x::Base.IEEEFloat) = _erf(x)
@inline _erf_nonieee(x::Real) = erf(x)

@inline _erf(x::T, y::T) where {T<:Base.IEEEFloat} = erf(x, y)
@inline _erf(x::Real, y::Real) = _erf_nonieee(_promote_dynamic_float(x, y)...)
@inline _erf_nonieee(x::T, y::T) where {T<:Base.IEEEFloat} = _erf(x, y)
@inline _erf_nonieee(x::Real, y::Real) = erf(x, y)

@inline _erfc(x::Base.IEEEFloat) = erfc(x)
@inline _erfc(x::Real) = _erfc_nonieee(_dynamic_float(x))
@inline _erfc_nonieee(x::Base.IEEEFloat) = _erfc(x)
@inline _erfc_nonieee(x::Real) = erfc(x)

@inline _erfcx(x::Base.IEEEFloat) = erfcx(x)
@inline _erfcx(x::Real) = _erfcx_nonieee(_dynamic_float(x))
@inline _erfcx_nonieee(x::Base.IEEEFloat) = _erfcx(x)
@inline _erfcx_nonieee(x::Real) = erfcx(x)

@inline _logerfc(x::Base.IEEEFloat) = logerfc(x)
@inline _logerfc(x::Real) = _logerfc_nonieee(_dynamic_float(x))
@inline _logerfc_nonieee(x::Base.IEEEFloat) = _logerfc(x)
@inline _logerfc_nonieee(x::Real) = logerfc(x)

@inline _erfinv(x::Base.IEEEFloat) = erfinv(x)
@inline _erfinv(x::Real) = _erfinv_nonieee(_dynamic_float(x))
@inline _erfinv_nonieee(x::Base.IEEEFloat) = _erfinv(x)
@inline _erfinv_nonieee(x::Real) = erfinv(x)

@inline _erfcinv(x::Base.IEEEFloat) = erfcinv(x)
@inline _erfcinv(x::Real) = _erfcinv_nonieee(_dynamic_float(x))
@inline _erfcinv_nonieee(x::Base.IEEEFloat) = _erfcinv(x)
@inline _erfcinv_nonieee(x::Real) = erfcinv(x)

@inline _dynamic_float(x::Real) = float(x)
@inline _dynamic_float(x::StaticFloat64) = dynamic(x)
@inline _promote_dynamic_float(x::Real, y::Real) = promote(_dynamic_float(x), _dynamic_float(y))

# exp(s * x^2) for s = ±1, splitting x^2 = hi + lo so large |x| don't
# amplify the rounding error of x^2 in the derivatives:
@inline _exp_x2(x::Number, s::Int) = exp(s * x^2)
@inline function _exp_x2(x::Base.IEEEFloat, s::Int)
    hi = x * x
    isfinite(hi) || return exp(s * hi)
    lo = fma(x, x, -hi)
    return exp(s * hi) * (1 + s * lo)
end

@inline function _erf_deriv(x)
    e = _exp_x2(float(x), -1)
    2 * e * oftype(e, invsqrtπ)
end
@inline _erfc_deriv(x) = -_erf_deriv(x)
@inline _erfcx_slope(x::Base.IEEEFloat, Ω::Base.IEEEFloat) = _erfcx_deriv(x, Ω)
@inline _erfcx_slope(x::Number, Ω) = 2 * muladd(x, Ω, -oftype(Ω, invsqrtπ))
@inline _erfcx_deriv_safe(x, Ω) = isinf(x) & (x > zero(x)) ? zero(Ω) : _erfcx_slope(float(x), Ω)
@inline function _logerfc_deriv(x)
    ex = _erfcx(float(x))
    -2 * (oftype(ex, invsqrtπ) / ex)
end
@inline function _erfinv_deriv(Ω)
    e = _exp_x2(Ω, 1)
    oftype(Ω, sqrtπ) * (e / 2)
end
@inline _erfcinv_deriv(Ω) = -_erfinv_deriv(Ω)

"""
    StdNormal <: StdMeasure

The standard normal measure, the normal distribution with zero mean and
unit variance as a measure.
"""
struct StdNormal <: StdMeasure end

export StdNormal

@inline insupportof(::StdNormal, x) = true

# Integer variates are converted before squaring, which could overflow:
@inline logdensityof_impl(d::StdNormal, x) = (-float(checked_arg(d, x))^2 - log2π) / 2

@inline logdensity_def(::StdNormal, x) = -float(x)^2 / 2
@inline basemeasure(::StdNormal) = WeightedMeasure(static(-0.5 * log2π), LebesgueBase())

@inline rand_impl(ctx::_DrawSource, ::StdNormal) = _standard_draw(randn, ctx)
@inline batched_rand_impl(ctx::GenContext, ::StdNormal, sz::SizeLike) = _randn_bulk(ctx, sz)

@inline Φ(z) = _erfc(-z * invsqrt2) / 2
@inline Φinv(p) = -_erfcinv(2 * p) * sqrt2

InverseFunctions.inverse(::typeof(Φ)) = Φinv
InverseFunctions.inverse(::typeof(Φinv)) = Φ

@inline smf(::StdNormal, x) = Φ(x)
@inline invsmf(μ::StdNormal, p) = transport_def(μ, StdUniform(), p)
@inline csmf(::StdNormal, x) = _normccdf(x)
@inline invcsmf(μ::StdNormal, p) = -invsmf(μ, p)
# The log-cdf rounds to zero above the median, the log of the complement is
# accurate there:
@inline function logsmf(::StdNormal, x)
    lower = x < zero(x)
    # Keep the unselected log1p branch away from the saturated opposite tail.
    _select(
        lower,
        () -> _normlogcdf(ifelse(lower, x, zero(x))),
        () -> log1p(-_normccdf(ifelse(lower, zero(x), x))),
    )
end
@inline logcsmf(μ::StdNormal, x) = logsmf(μ, -x)

@inline invlogsmf(::StdNormal, logp) = _nan_above_zero(logp, _norminvlogcdf(min(logp, zero(logp))))
@inline invlogcsmf(μ::StdNormal, logp) = -invlogsmf(μ, logp)

# The standard normal quantile of `exp(lp)`, also where `exp(lp)` underflows:
# from the quantile of the complement above the median, directly from `Φinv`
# where `exp(lp)` is a normal float, and in the far tail from the asymptotic
# `lp ≈ -x^2/2 - log(-x √(2π))` refined by two Newton steps using `erfcx`
# (`Φ(x) / φ(x) = √(π/2) erfcx(-x / √2)`). Below `-floatmax/4` the square of
# the quantile would overflow.
@inline function _norminvlogcdf(lp)
    T = float(real_numtype(typeof(lp)))
    l = ifelse(lp < -floatmax(T) / 4, -floatmax(T) / 4, lp)
    lower = l < -T(logtwo)
    res = _select(
        lower,
        () -> begin
            far_tail = l < log(floatmin(T))
            _select(
                far_tail,
                () -> _norminvlogcdf_tail(ifelse(far_tail, l, log(floatmin(T)))),
                () -> Φinv(_unit_interior(exp(ifelse(far_tail, -T(logtwo), ifelse(lower, l, -T(logtwo)))))),
            )
        end,
        () -> -Φinv(_unit_interior(-expm1(ifelse(lower, -T(logtwo), ifelse(l > zero(l), zero(l), l))))),
    )
    return ifelse(lp == -Inf, oftype(res, -Inf), res)
end

@inline function _norminvlogcdf_tail(l)
    T = float(real_numtype(typeof(l)))
    t = max(-2 * l, one(T))
    x = -sqrt(max(t - log(t) - T(log2π), zero(T)))
    for _ in 1:2
        u = -x * T(invsqrt2)
        ex = _erfcx(u)
        lc = muladd(-u, u, log(ex)) - T(logtwo)
        x -= (lc - l) * (T(sqrtπ * invsqrt2) * ex)
    end
    return x
end

smf(::StdNormal) = Φ

# Interval masses: short intervals relative to the scale of the density
# (`|x - a| * max(|m|, 1) <= 0.1` around the midpoint `m`) integrate the
# Taylor series of the density around the midpoint,
# `φ(m) h Σ He_2k(m) (h/2)^2k / (2k+1)!`, exact to float precision with six
# terms; wider intervals use the two-argument error function `erf(a/√2, x/√2)`:
@inline smf(μ::StdNormal, a, x) = _std_normal_smf(float(a), float(x))

@inline function _std_normal_smf(a, x)
    h, m = x - a, (a + x) / 2
    # Not differentiated, reverse-mode AD would give infinite ends NaN
    # derivatives from it:
    short = @_adignore abs(h) * max(abs(m), one(m)) <= oftype(h, 0.1)
    _select(
        short,
        () -> begin
            # The series of a long interval stays finite, for traced gradients:
            h_s, m_s = ifelse(short, h, zero(h)), ifelse(short, m, zero(m))
            _normal_interval_series(m_s, h_s)
        end,
        () -> _erf(a * invsqrt2, x * invsqrt2) / 2,
    )
end

@inline function _normal_interval_series(m, h)
    y, t = m^2, (h / 2)^2
    He = (
        y - 1, evalpoly(y, (3, -6, 1)), evalpoly(y, (-15, 45, -15, 1)), evalpoly(y, (105, -420, 210, -28, 1)),
        evalpoly(y, (-945, 4725, -3150, 630, -45, 1)),
    )
    S = evalpoly(t, (one(t), He[1] / 6, He[2] / 120, He[3] / 5040, He[4] / 362880, He[5] / 39916800))
    return exp(-y / 2) * invsqrt2π * h * S
end

# From the quantile of `smf(b) + p` resp. of the complement `csmf(b) - p`
# above the median (floored at the smallest positive float), with `a`
# reflected into the lower half, refined by a Newton step on the accurate
# interval mass, which resolves `x` close to `a`:
@inline function invsmf(μ::StdNormal, a, p)
    upper = a > zero(a)
    b, q = ifelse(upper, -a, a), ifelse(upper, -p, p)
    F_b, G_b = Φ(b), Φ(-b)
    valid = (-F_b <= q) & (q <= G_b)
    s, c = _positive_prob(F_b + q), _positive_prob(G_b - q)
    lower = s <= c
    x_0 = _select(lower, () -> Φinv(min(s, one(s))), () -> -Φinv(min(c, one(c))))
    δ = (smf(μ, b, x_0) - q) / (exp(-x_0^2 / 2) * invsqrt2π)
    x = ifelse(isfinite(δ), x_0 - δ, x_0)
    ifelse(valid, ifelse(upper, -x, x), oftype(x, NaN))
end

@inline transport_def(::StdNormal, μ::StdUniform, p) = _nan_outside(μ, p, Φinv(_unit_interior(p)))
@inline transport_def(::StdUniform, ::StdNormal, x) = Φ(x)
