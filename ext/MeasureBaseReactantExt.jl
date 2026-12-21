# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseReactantExt

using Reactant: Reactant, TracedRNumber, TracedRArray, @trace
using EnzymeCore: ignore_derivatives, within_autodiff
using SpecialFunctions: loggamma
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

end # module MeasureBaseReactantExt
