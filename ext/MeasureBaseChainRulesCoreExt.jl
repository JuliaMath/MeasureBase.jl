# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseChainRulesCoreExt

using MeasureBase
using ChainRulesCore: AbstractZero, NoTangent, ZeroTangent, Tangent, ProjectTo, unthunk, @non_differentiable
import ChainRulesCore
using Static: StaticInteger
using StructArrays: StructArray
import StructArrays

# = utils ====================================================================

using MeasureBase: isneginf, isposinf

_isneginf_pullback(::Any) = (NoTangent(), ZeroTangent())
ChainRulesCore.rrule(::typeof(isneginf), x) = isneginf(x), _isneginf_pullback

_isposinf_pullback(::Any) = (NoTangent(), ZeroTangent())
ChainRulesCore.rrule(::typeof(isposinf), x) = isposinf(x), _isposinf_pullback

using MeasureBase: _adignore_call

@inline _adignore_call_pullback(@nospecialize ΔΩ) = (NoTangent(), NoTangent())
ChainRulesCore.rrule(::typeof(_adignore_call), f) = _adignore_call(f), _adignore_call_pullback

using MeasureBase: convert_realtype

_convert_realtype_pullback(ΔΩ) = NoTangent(), NoTangent(), ΔΩ
ChainRulesCore.rrule(::typeof(convert_realtype), ::Type{T}, x) where {T} =
    convert_realtype(T, x), _convert_realtype_pullback

# = error functions ==========================================================

using MeasureBase: _erf, _erfc, _erfcx, _logerfc, _erfinv, _erfcinv
using MeasureBase: _erf_deriv, _erfc_deriv, _erfcx_deriv_safe, _logerfc_deriv, _erfinv_deriv, _erfcinv_deriv

function ChainRulesCore.rrule(::typeof(_erf), x::Real)
    y = _erf(x)
    dx = _erf_deriv(x)
    proj = ProjectTo(x)
    _erf_pullback(ȳ) = (NoTangent(), proj(dx * unthunk(ȳ)))
    return y, _erf_pullback
end

function ChainRulesCore.rrule(::typeof(_erf), x::Real, y::Real)
    z = _erf(x, y)
    dx, dy = _erfc_deriv(x), _erf_deriv(y)
    proj_x, proj_y = ProjectTo(x), ProjectTo(y)
    function _erf2_pullback(z̄)
        Δ = unthunk(z̄)
        return NoTangent(), proj_x(dx * Δ), proj_y(dy * Δ)
    end
    return z, _erf2_pullback
end

function ChainRulesCore.rrule(::typeof(_erfc), x::Real)
    y = _erfc(x)
    dx = _erfc_deriv(x)
    proj = ProjectTo(x)
    _erfc_pullback(ȳ) = (NoTangent(), proj(dx * unthunk(ȳ)))
    return y, _erfc_pullback
end

function ChainRulesCore.rrule(::typeof(_erfcx), x::Real)
    y = _erfcx(x)
    dx = _erfcx_deriv_safe(x, y)
    proj = ProjectTo(x)
    _erfcx_pullback(ȳ) = (NoTangent(), proj(dx * unthunk(ȳ)))
    return y, _erfcx_pullback
end

function ChainRulesCore.rrule(::typeof(_logerfc), x::Real)
    y = _logerfc(x)
    dx = _logerfc_deriv(x)
    proj = ProjectTo(x)
    _logerfc_pullback(ȳ) = (NoTangent(), proj(dx * unthunk(ȳ)))
    return y, _logerfc_pullback
end

function ChainRulesCore.rrule(::typeof(_erfinv), x::Real)
    y = _erfinv(x)
    dx = _erfinv_deriv(y)
    proj = ProjectTo(x)
    _erfinv_pullback(ȳ) = (NoTangent(), proj(dx * unthunk(ȳ)))
    return y, _erfinv_pullback
end

function ChainRulesCore.rrule(::typeof(_erfcinv), x::Real)
    y = _erfcinv(x)
    dx = _erfcinv_deriv(y)
    proj = ProjectTo(x)
    _erfcinv_pullback(ȳ) = (NoTangent(), proj(dx * unthunk(ȳ)))
    return y, _erfcinv_pullback
end

# = collection utils =========================================================

using MeasureBase: _pushfront, _pushback, _rev_cumsum, _exp_cumsum_log

function ChainRulesCore.rrule(::typeof(_pushfront), v::AbstractVector, x)
    result = _pushfront(v, x)
    function _pushfront_pullback(thunked_ΔΩ)
        ΔΩ = ChainRulesCore.unthunk(thunked_ΔΩ)
        (NoTangent(), ΔΩ[firstindex(ΔΩ)+1:lastindex(ΔΩ)], ΔΩ[firstindex(ΔΩ)])
    end
    return result, _pushfront_pullback
end


function ChainRulesCore.rrule(::typeof(_pushback), v::AbstractVector, x)
    result = _pushback(v, x)
    function _pushback_pullback(thunked_ΔΩ)
        ΔΩ = ChainRulesCore.unthunk(thunked_ΔΩ)
        (NoTangent(), ΔΩ[firstindex(ΔΩ):lastindex(ΔΩ)-1], ΔΩ[lastindex(ΔΩ)])
    end
    return result, _pushback_pullback
end


function ChainRulesCore.rrule(::typeof(_rev_cumsum), xs::AbstractVector)
    result = _rev_cumsum(xs)
    function _rev_cumsum_pullback(ΔΩ)
        ∂xs = ChainRulesCore.@thunk cumsum(ChainRulesCore.unthunk(ΔΩ))
        (NoTangent(), ∂xs)
    end
    return result, _rev_cumsum_pullback
end


function ChainRulesCore.rrule(::typeof(_exp_cumsum_log), xs::AbstractVector)
    result = _exp_cumsum_log(xs)
    function _exp_cumsum_log_pullback(ΔΩ)
        ∂xs = inv.(xs) .* _rev_cumsum(exp.(cumsum(log.(xs))) .* ChainRulesCore.unthunk(ΔΩ))
        (NoTangent(), ∂xs)
    end
    return result, _exp_cumsum_log_pullback
end


# = products ===================================================================

using MeasureBase: _sum_leading_logd, _marginal_storage

# Zygote has no rule for `sum` with an `init`:
function ChainRulesCore.rrule(::typeof(_sum_leading_logd), ℓ::AbstractArray, n::StaticInteger{N}; kw...) where {N}
    project = ProjectTo(ℓ)
    function _sum_leading_logd_pullback(thunked_Δ)
        Δ = unthunk(thunked_Δ)
        Δ isa AbstractZero && return (NoTangent(), Δ, NoTangent())
        Δ_lead = Δ isa Number ? Δ : reshape(Δ, (ntuple(_ -> 1, Val(N))..., size(Δ)...))
        return NoTangent(), project(broadcast(_second, ℓ, Δ_lead)), NoTangent()
    end
    return _sum_leading_logd(ℓ, n; kw...), _sum_leading_logd_pullback
end
_second(_, b) = b

# Struct-array storage of marginals: the structural cotangent of the struct
# array becomes an array of per-marginal cotangents:
function ChainRulesCore.rrule(::typeof(_marginal_storage), mar::AbstractArray)
    S = _marginal_storage(mar)
    _marginal_storage_pullback(ΔS) = (NoTangent(), _elementwise_tangent(S, unthunk(ΔS)))
    return S, _marginal_storage_pullback
end
_marginal_storage_identity_pullback(ΔS) = (NoTangent(), ΔS)
ChainRulesCore.rrule(::typeof(_marginal_storage), mar::StructArray) = _marginal_storage(mar), _marginal_storage_identity_pullback

_elementwise_tangent(::AbstractArray, Δ) = Δ
_elementwise_tangent(::StructArray, Δ::AbstractZero) = Δ
_elementwise_tangent(::StructArray, Δ::AbstractArray) = Δ
function _elementwise_tangent(sa::StructArray{T}, Δ) where {T}
    cs = StructArrays.components(sa)
    names = keys(cs)
    Δcols = map((c, n) -> _elementwise_tangent(c, getproperty(Δ.components, n)), values(cs), names)
    all(Base.Fix2(isa, AbstractZero), Δcols) && return ZeroTangent()
    broadcast((Δxs...) -> Tangent{T}(; NamedTuple{names}(Δxs)...), Δcols...)
end


# = insupportof & friends ======================================================

# Variate layouts are type-level information. Tracing through the traits of
# measure types gives pullbacks that are not type-stable, which AD then
# generates at run time:
using MeasureBase: fixed_stream_size, _pushfwd_varsize, _unit_bounds, _prob_floor
using MeasureBase: mspace_ndims, stream_ndims, mspace_flatsize, preferred_stdmeasure, _unit_dof, _fused_marginals
@non_differentiable fixed_stream_size(::Type)
@non_differentiable mspace_ndims(::Type)
@non_differentiable stream_ndims(::Type)
@non_differentiable mspace_flatsize(::Type)
@non_differentiable preferred_stdmeasure(::Type)
@non_differentiable _unit_dof(::Type)
@non_differentiable _fused_marginals(::Type)
@non_differentiable _pushfwd_varsize(ν)
@non_differentiable _unit_bounds(p)
@non_differentiable _prob_floor(p)

using MeasureBase: check_dof, require_insupport, checked_arg, _checksupport, _insupport_mask

@inline function ChainRulesCore.rrule(::typeof(_checksupport), cond, result)
    y = _checksupport(cond, result)
    function _checksupport_pullback(thunked_Δy)
        Δy = ChainRulesCore.unthunk(thunked_Δy)
        return NoTangent(), ZeroTangent(), ifelse(_insupport_mask(cond), Δy, zero(Δy))
    end
    y, _checksupport_pullback
end

_require_insupport_pullback(ΔΩ) = NoTangent(), ZeroTangent()
function ChainRulesCore.rrule(::typeof(require_insupport), μ, x)
    return require_insupport(μ, x), _require_insupport_pullback
end

_check_dof_pullback(ΔΩ) = NoTangent(), NoTangent(), NoTangent()
ChainRulesCore.rrule(::typeof(check_dof), ν, μ) = check_dof(ν, μ), _check_dof_pullback

_checked_arg_pullback(ΔΩ) = NoTangent(), NoTangent(), ΔΩ
ChainRulesCore.rrule(::typeof(checked_arg), ν, x) = checked_arg(ν, x), _checked_arg_pullback

end # module MeasureBaseChainRulesCoreExt
