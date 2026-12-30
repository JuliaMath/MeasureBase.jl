# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseForwardDiffExt

using MeasureBase
using MeasureBase: containsnan
import ForwardDiff

const _Dual = ForwardDiff.Dual
const _PlainReal = Union{
    AbstractFloat,Integer,Rational,AbstractIrrational,
    MeasureBase.StaticFloat64,MeasureBase.StaticInt,
}

@inline MeasureBase._count_value(x::_Dual) =
    MeasureBase._count_value(ForwardDiff.value(x))

function MeasureBase.containsnan(x::_Dual)
    a = containsnan(x.value)
    b = containsnan(x.partials)
    return a || b
end

# A zero directional component contributes zero even when the derivative is infinite.
@inline _scaled_partials(dy, d::_Dual) =
    ForwardDiff.Partials(map(t -> iszero(t) ? zero(t) : t * dy, ForwardDiff.partials(d).values))
@inline _unary_dual(::Type{_Dual{T}}, y, dy, d::_Dual{T}) where {T} =
    _Dual{T}(y, _scaled_partials(dy, d))

@inline function MeasureBase._erf(d::_Dual{T}) where {T}
    x = ForwardDiff.value(d)
    _unary_dual(_Dual{T}, MeasureBase._erf(x), MeasureBase._erf_deriv(x), d)
end
@inline function MeasureBase._erfc(d::_Dual{T}) where {T}
    x = ForwardDiff.value(d)
    _unary_dual(_Dual{T}, MeasureBase._erfc(x), MeasureBase._erfc_deriv(x), d)
end
@inline function MeasureBase._erfcx(d::_Dual{T}) where {T}
    x = ForwardDiff.value(d)
    y = MeasureBase._erfcx(x)
    _unary_dual(_Dual{T}, y, MeasureBase._erfcx_deriv_safe(x, y), d)
end
@inline function MeasureBase._logerfc(d::_Dual{T}) where {T}
    x = ForwardDiff.value(d)
    _unary_dual(_Dual{T}, MeasureBase._logerfc(x), MeasureBase._logerfc_deriv(x), d)
end
@inline function MeasureBase._erfinv(d::_Dual{T}) where {T}
    x = ForwardDiff.value(d)
    y = MeasureBase._erfinv(x)
    _unary_dual(_Dual{T}, y, MeasureBase._erfinv_deriv(y), d)
end
@inline function MeasureBase._erfcinv(d::_Dual{T}) where {T}
    x = ForwardDiff.value(d)
    y = MeasureBase._erfcinv(x)
    _unary_dual(_Dual{T}, y, MeasureBase._erfcinv_deriv(y), d)
end

@inline _outer_dual_type(::Type{_Dual{S}}, ::Type{_Dual{T}}) where {S,T} =
    S === T || !ForwardDiff.:≺(S, T) ? _Dual{S} : _Dual{T}
@inline _add_maybe_partials(a, b) = a + b
@inline _add_maybe_partials(a, ::Nothing) = a
@inline _add_maybe_partials(::Nothing, b) = b
@inline _add_maybe_partials(::Nothing, ::Nothing) = nothing

@inline function _erf2_dual(::Type{_Dual{T}}, a, b) where {T}
    av, bv = ForwardDiff.value(T, a), ForwardDiff.value(T, b)
    y = MeasureBase._erf(av, bv)
    da = a isa _Dual{T} ? _scaled_partials(MeasureBase._erfc_deriv(av), a) : nothing
    db = b isa _Dual{T} ? _scaled_partials(MeasureBase._erf_deriv(bv), b) : nothing
    _Dual{T}(y, _add_maybe_partials(da, db))
end

@inline MeasureBase._erf(a::_Dual{T}, b::_Dual{T}) where {T} = _erf2_dual(_Dual{T}, a, b)
@inline MeasureBase._erf(a::_Dual{S}, b::_Dual{T}) where {S,T} =
    _erf2_dual(_outer_dual_type(_Dual{S}, _Dual{T}), a, b)
@inline MeasureBase._erf(a::_Dual{T}, b::_PlainReal) where {T} = _erf2_dual(_Dual{T}, a, b)
@inline MeasureBase._erf(a::_PlainReal, b::_Dual{T}) where {T} = _erf2_dual(_Dual{T}, a, b)

end # module MeasureBaseForwardDiffExt
