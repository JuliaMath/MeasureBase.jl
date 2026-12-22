"""
    StdExponential <: StdMeasure

The standard exponential measure, the exponential distribution with unit
scale as a measure.
"""
struct StdExponential <: StdMeasure end

export StdExponential

insupportof(::StdExponential, x) = x ≥ zero(x)

@inline function logdensityof_impl(d::StdExponential, y)
    x = checked_arg(d, y)
    _checksupport(insupportof(d, x), logdensity_def(d, x))
end

@inline logdensity_def(::StdExponential, x) = -float(x)
@inline basemeasure(::StdExponential) = LebesgueBase()

@inline transport_def(::StdUniform, μ::StdExponential, x) = _nan_outside(μ, x, -expm1(-float(x)))
@inline transport_def(::StdExponential, μ::StdUniform, x) = _nan_outside(μ, x, -log1p(-_unit_interior(x)))

@inline rand_impl(ctx::_DrawSource, ::StdExponential) = _standard_draw(randexp, ctx)
@inline batched_rand_impl(ctx::GenContext, ::StdExponential, sz::SizeLike) = _randexp_bulk(ctx, sz)

smf(μ::StdExponential, x) = -expm1(logcsmf(μ, x))
invsmf(μ::StdExponential, p) = transport_def(μ, StdUniform(), p)
csmf(μ::StdExponential, x) = exp(logcsmf(μ, x))
invcsmf(::StdExponential, p) = _nan_outside(StdUniform(), p, -log(_unit_interior(p)))
logsmf(::StdExponential, x) = log1mexp(-max(float(x), zero(float(x))))
logcsmf(::StdExponential, x) = -max(float(x), zero(float(x)))
invlogsmf(::StdExponential, logp) = _nan_above_zero(logp, -log1mexp(min(logp, zero(logp))))
invlogcsmf(::StdExponential, logp) = _nan_above_zero(logp, -float(logp))

# Interval masses and their inverses relative to the lower end, without
# cancellation, the inverses floored at the quantile of the smallest
# positive float:
function smf(::StdExponential, a, x)
    a⁺, x⁺ = float(max(a, zero(a))), float(max(x, zero(x)))
    lo, hi = min(a⁺, x⁺), max(a⁺, x⁺)
    m = exp(-lo) * -expm1(ifelse(lo == hi, zero(lo - hi), lo - hi))
    ifelse(x⁺ < a⁺, -m, m)
end

function invsmf(::StdExponential, a, p)
    a⁺, p = float(max(a, zero(a))), float(p)
    valid = (expm1(-a⁺) <= p) & (p <= exp(-a⁺))
    # Arguments sanitized for invalid `p` and infinite `a`:
    finite = isfinite(a⁺)
    a_s, p_s = ifelse(finite, a⁺, zero(a⁺)), ifelse(valid & finite, p, zero(p))
    x = ifelse(finite, a_s - log1p(-p_s * exp(a_s)), -log(max(-p, zero(p))))
    ifelse(valid, min(x, -log(_prob_floor(x))), oftype(x, NaN))
end

# Log-probabilities above zero are invalid arguments:
@inline _nan_above_zero(logp, y) = ifelse(logp > zero(logp), oftype(y, NaN), y)
