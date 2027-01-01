# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseDistributionsChainRulesCoreExt

using MeasureBase
import Distributions
import ChainRulesCore
using ChainRulesCore: NoTangent, ProjectTo, Tangent, unthunk

using MeasureBase: _dist_params_numtype
using Distributions: Distribution

function ChainRulesCore.rrule(::typeof(MeasureBase._multinomial_logprob), p::Real)
    log(p), δ -> (NoTangent(), MeasureBase._multinomial_logprob_delta(unthunk(δ), p))
end

_dist_params_numtype_pullback(ΔΩ) = (NoTangent(), NoTangent())
using MeasureBase: _gamma_cdf, _gamma_ccdf, _gamma_quantile, _gamma_cquantile, _beta_cdf_pair, _gamma_logpdf, _beta_logpdf
using MeasureBase: _gamma_cdf_dshape, _beta_cdf_dshape, _beta_quantile_pair
using MeasureBase: _beta_cdf

# Derivatives of the regularized incomplete gamma and beta functions and
# their inverses: with respect to the variate resp. probability from the
# density, with respect to the shape parameters from `_gamma_cdf_dshape` and
# `_beta_cdf_dshape` (by the implicit function theorem for the quantiles).
# The cotangents are projected onto the argument types, which may differ in
# precision:

function ChainRulesCore.rrule(::typeof(_gamma_cdf), α::Real, x::Real)
    y = _gamma_cdf(α, x)
    dy_dx = exp(_gamma_logpdf(α, x))
    function _gamma_cdf_pullback(ȳ)
        Δ = unthunk(ȳ)
        return NoTangent(), ProjectTo(α)(_gamma_cdf_dshape(α, x) * Δ), ProjectTo(x)(dy_dx * Δ)
    end
    return y, _gamma_cdf_pullback
end
function ChainRulesCore.rrule(::typeof(_gamma_quantile), α::Real, p::Real)
    x = _gamma_quantile(α, p)
    dx_dp = exp(-_gamma_logpdf(α, x))
    function _gamma_quantile_pullback(x̄)
        Δ = dx_dp * unthunk(x̄)
        return NoTangent(), ProjectTo(α)(-_gamma_cdf_dshape(α, x) * Δ), ProjectTo(p)(Δ)
    end
    return x, _gamma_quantile_pullback
end
function ChainRulesCore.rrule(::typeof(_gamma_ccdf), α::Real, x::Real)
    y = _gamma_ccdf(α, x)
    dy_dx = -exp(_gamma_logpdf(α, x))
    function _gamma_ccdf_pullback(ȳ)
        Δ = unthunk(ȳ)
        return NoTangent(), ProjectTo(α)(-_gamma_cdf_dshape(α, x) * Δ), ProjectTo(x)(dy_dx * Δ)
    end
    return y, _gamma_ccdf_pullback
end
function ChainRulesCore.rrule(::typeof(_gamma_cquantile), α::Real, q::Real)
    x = _gamma_cquantile(α, q)
    dx_dq = -exp(-_gamma_logpdf(α, x))
    function _gamma_cquantile_pullback(x̄)
        Δ = dx_dq * unthunk(x̄)
        return NoTangent(), ProjectTo(α)(_gamma_cdf_dshape(α, x) * Δ), ProjectTo(q)(Δ)
    end
    return x, _gamma_cquantile_pullback
end
@inline function _paired_tangent(pair̄)
    d = unthunk(pair̄)
    d isa ChainRulesCore.AbstractZero ? d : unthunk(first(d)) - unthunk(last(d))
end
function ChainRulesCore.rrule(::typeof(_beta_cdf), α::Real, β::Real, x::Real)
    pq, pullback = ChainRulesCore.rrule(_beta_cdf_pair, α, β, x)
    return first(pq), Δ -> pullback((Δ, ChainRulesCore.ZeroTangent()))
end
function ChainRulesCore.rrule(::typeof(_beta_cdf_pair), α::Real, β::Real, x::Real)
    pq = _beta_cdf_pair(α, β, x)
    dy_dx = exp(_beta_logpdf(α, β, x))
    function _beta_cdf_pullback(ȳ)
        Δ = _paired_tangent(ȳ)
        dy_dα, dy_dβ = _beta_cdf_dshape(α, β, x)
        return NoTangent(), ProjectTo(α)(dy_dα * Δ), ProjectTo(β)(dy_dβ * Δ), ProjectTo(x)(dy_dx * Δ)
    end
    return pq, _beta_cdf_pullback
end
function ChainRulesCore.rrule(::typeof(_beta_quantile_pair), α::Real, β::Real, p::Real)
    x, y = _beta_quantile_pair(α, β, p)
    dx_dp = exp(-_beta_logpdf(α, β, x, y))
    function _beta_quantile_pullback(pair̄)
        Δ = dx_dp * _paired_tangent(pair̄)
        dI_dα, dI_dβ = _beta_cdf_dshape(α, β, x, y)
        return (
            NoTangent(),
            ProjectTo(α)(-dI_dα * Δ),
            ProjectTo(β)(-dI_dβ * Δ),
            ProjectTo(p)(Δ),
        )
    end
    return (x, y), _beta_quantile_pullback
end

# Forward mode, with the same partial derivatives. The tangents are typed as
# a tuple to keep the methods apart from `frule(::RuleConfig, args...)`:

function ChainRulesCore.frule((_, Δα, Δx)::Tuple, ::typeof(_gamma_cdf), α::Real, x::Real)
    return _gamma_cdf(α, x), _gamma_cdf_dshape(α, x) * Δα + exp(_gamma_logpdf(α, x)) * Δx
end
function ChainRulesCore.frule((_, Δα, Δx)::Tuple, ::typeof(_gamma_ccdf), α::Real, x::Real)
    return _gamma_ccdf(α, x), -(_gamma_cdf_dshape(α, x) * Δα + exp(_gamma_logpdf(α, x)) * Δx)
end
function ChainRulesCore.frule((_, Δα, Δp)::Tuple, ::typeof(_gamma_quantile), α::Real, p::Real)
    x = _gamma_quantile(α, p)
    return x, exp(-_gamma_logpdf(α, x)) * (Δp - _gamma_cdf_dshape(α, x) * Δα)
end
function ChainRulesCore.frule((_, Δα, Δq)::Tuple, ::typeof(_gamma_cquantile), α::Real, q::Real)
    x = _gamma_cquantile(α, q)
    return x, -exp(-_gamma_logpdf(α, x)) * (Δq + _gamma_cdf_dshape(α, x) * Δα)
end
function ChainRulesCore.frule(Δargs::Tuple, ::typeof(_beta_cdf), α::Real, β::Real, x::Real)
    pq, Δpq = ChainRulesCore.frule(Δargs, _beta_cdf_pair, α, β, x)
    return first(pq), first(Δpq)
end
function ChainRulesCore.frule((_, Δα, Δβ, Δx)::Tuple, ::typeof(_beta_cdf_pair), α::Real, β::Real, x::Real)
    pq = _beta_cdf_pair(α, β, x)
    dy_dα, dy_dβ = _beta_cdf_dshape(α, β, x)
    Δp = dy_dα * Δα + dy_dβ * Δβ + exp(_beta_logpdf(α, β, x)) * Δx
    return pq, Tangent{typeof(pq)}(Δp, -Δp)
end
function ChainRulesCore.frule((_, Δα, Δβ, Δp)::Tuple, ::typeof(_beta_quantile_pair), α::Real, β::Real, p::Real)
    xy = _beta_quantile_pair(α, β, p)
    dI_dα, dI_dβ = _beta_cdf_dshape(α, β, xy...)
    Δx = exp(-_beta_logpdf(α, β, xy...)) * (Δp - dI_dα * Δα - dI_dβ * Δβ)
    return xy, Tangent{typeof(xy)}(Δx, -Δx)
end

function ChainRulesCore.rrule(::typeof(_dist_params_numtype), d::Distribution)
    _dist_params_numtype(d), _dist_params_numtype_pullback
end

end # module MeasureBaseDistributionsChainRulesCoreExt
