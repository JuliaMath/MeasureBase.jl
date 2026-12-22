# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseDistributionsEnzymeCoreExt

using EnzymeCore: EnzymeRules
import MeasureBase
using EnzymeCore:
    Const, Duplicated, Active, autodiff_deferred, WithPrimal, ReverseWithPrimal

using MeasureBase: _gamma_cdf, _gamma_ccdf, _gamma_quantile, _gamma_cquantile
using MeasureBase: _beta_cdf_pair, _beta_quantile_pair, _gamma_logpdf, _beta_logpdf
using MeasureBase: _gamma_cdf_dshape, _beta_cdf_dshape
using MeasureBase: _positive_logbeta, _digamma_diff
using SpecialFunctions: digamma

function EnzymeRules.augmented_primal(config, ::Const{typeof(MeasureBase._multinomial_logprob)}, ::Type{RT}, p::Union{Active,Const}) where {RT}
    EnzymeRules.AugmentedReturn(EnzymeRules.needs_primal(config) ? log(p.val) : nothing, nothing, nothing)
end
EnzymeRules.reverse(config, ::Const{typeof(MeasureBase._multinomial_logprob)}, δ, tape, p::Const) = (nothing,)
function EnzymeRules.reverse(config, ::Const{typeof(MeasureBase._multinomial_logprob)}, δ, tape, p::Active)
    slope(d) = MeasureBase._multinomial_logprob_delta(d.val, p.val)
    (δ isa Active ? slope(δ) : map(slope, δ),)
end

# For unequal shapes, subtracting two nearly equal digammas loses precision.
function _logbeta_dshape(a, b, ψ)
    0 < b < a / 4 && return -_digamma_diff(promote(float(a), float(b))...)
    digamma(a) - ψ
end

EnzymeRules.@easy_rule(
    _positive_logbeta(a::Real, b::Real),
    @setup(ψ = digamma(a + b)),
    (_logbeta_dshape(a, b, ψ), _logbeta_dshape(b, a, ψ)),
)

# Combined pointwise reverse mode releases each likelihood tape within its GPU thread.
function MeasureBase._device_logdensity_value_gradient!(mode, density, x, gradient)
    effective = isnothing(mode) ? ReverseWithPrimal : WithPrimal(mode)
    _, value = autodiff_deferred(effective, Const(density), Active, Duplicated(x, gradient))
    return value
end

# Differentiate the scalar kernels analytically, including the inverse
# functions by implicit differentiation, rather than their iterative solvers.
EnzymeRules.@easy_rule(
    _gamma_cdf(α::Real, x::Real),
    (_gamma_cdf_dshape(α, x), exp(_gamma_logpdf(α, x))),
)

EnzymeRules.@easy_rule(
    _gamma_ccdf(α::Real, x::Real),
    (-_gamma_cdf_dshape(α, x), -exp(_gamma_logpdf(α, x))),
)

EnzymeRules.@easy_rule(
    _gamma_quantile(α::Real, p::Real),
    @setup(dx_dp = exp(-_gamma_logpdf(α, Ω))),
    (-_gamma_cdf_dshape(α, Ω) * dx_dp, dx_dp),
)

EnzymeRules.@easy_rule(
    _gamma_cquantile(α::Real, q::Real),
    @setup(dx_dq = -exp(-_gamma_logpdf(α, Ω))),
    (_gamma_cdf_dshape(α, Ω) * dx_dq, dx_dq),
)

# Compute the joint shape partials only when needed.
EnzymeRules.@easy_rule(
    _beta_cdf_pair(α::Real, β::Real, x::Real),
    @setup(dshape = nothing),
    (
        first(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x)))),
        last(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x)))),
        exp(_beta_logpdf(α, β, x)),
    ),
    (
        -first(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x)))),
        -last(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x)))),
        -exp(_beta_logpdf(α, β, x)),
    ),
)

EnzymeRules.@easy_rule(
    _beta_quantile_pair(α::Real, β::Real, p::Real),
    @setup((x, y) = Ω, dshape = nothing, dx_dp = exp(-_beta_logpdf(α, β, x, y))),
    (
        -first(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x, y)))) * dx_dp,
        -last(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x, y)))) * dx_dp,
        dx_dp,
    ),
    (
        first(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x, y)))) * dx_dp,
        last(@something(dshape, (dshape = _beta_cdf_dshape(α, β, x, y)))) * dx_dp,
        -dx_dp,
    ),
)

end # module MeasureBaseDistributionsEnzymeCoreExt
