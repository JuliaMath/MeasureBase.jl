# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

# Layer 1: Measure-agnostic monoidal accumulators for superposition densities.
#
# - `_LogSumAcc`: mergeable `log1p`-based log-sum-exp accumulator representing
#   `exp(m) * (1 + r)` with identity `(-Inf, 0)`.
# - `_RelLogSumAcc`: common-reference projective accumulator tracking numerator
#   `LSE(ℓ_i + a_i)` and denominator `max(a_i)` separately until finalization.
# - `_StratifiedAcc`: join-semilattice stratified accumulator `(stratum,
#   attained, any_mass, payload)` with constant-size state. Eliminates
#   strictly dominated strata and detects unattained joins (ambiguous null-set
#   intersections) in one associative, commutative, branch-free pass.

struct _LogSumAcc{T}
    m::T
    r::T

    @inline function _LogSumAcc(m, r)
        m_p, r_p = promote(m, r)
        return new{typeof(m_p)}(m_p, r_p)
    end
end

@inline _lse_empty(::Type{T}) where {T} = _LogSumAcc(T(-Inf), zero(T))
@inline _lse_singleton(ℓ) = _LogSumAcc(ℓ, zero(ℓ))

@inline function _lse_mask(active, a::_LogSumAcc)
    return _LogSumAcc(
        ifelse(active, a.m, oftype(a.m, -Inf)),
        ifelse(active, a.r, zero(a.r)),
    )
end

@inline function _lse_merge(a::_LogSumAcc, b::_LogSumAcc)
    am, bm, ar, br = promote(a.m, b.m, a.r, b.r)
    swap = bm > am
    hi_m = ifelse(swap, bm, am)
    lo_m = ifelse(swap, am, bm)
    hi_r = ifelse(swap, br, ar)
    lo_r = ifelse(swap, ar, br)
    finite_hi = isfinite(hi_m)
    safe_hi = ifelse(finite_hi, hi_m, zero(hi_m))
    safe_lo = ifelse(finite_hi, lo_m, oftype(lo_m, -Inf))
    e = exp(safe_lo - safe_hi)
    r_new = hi_r + muladd(lo_r, e, e)
    nan_m = ifelse(isnan(am), am, bm)
    m_new = ifelse(isnan(am) | isnan(bm), nan_m, hi_m)
    return _LogSumAcc(m_new, r_new)
end

@inline function _lse_add(a::_LogSumAcc, ℓ)
    am, bm, ar = promote(a.m, ℓ, a.r)
    swap = bm > am
    hi_m = ifelse(swap, bm, am)
    lo_m = ifelse(swap, am, bm)
    finite_hi = isfinite(hi_m)
    safe_hi = ifelse(finite_hi, hi_m, zero(hi_m))
    safe_lo = ifelse(finite_hi, lo_m, oftype(lo_m, -Inf))
    e = exp(safe_lo - safe_hi)
    r_new = ifelse(swap, muladd(ar, e, e), ar + e)
    nan_m = ifelse(isnan(am), am, bm)
    m_new = ifelse(isnan(am) | isnan(bm), nan_m, hi_m)
    return _LogSumAcc(m_new, r_new)
end

@inline _lse_finish(a::_LogSumAcc) = a.m + log1p(a.r)

# Balanced tree reduction over tuples keeps register dependency depth O(log K)
# and avoids heap allocation for heterogeneous component tuples.
@inline _lse_tuple(::Tuple{}) = -Inf
@inline _lse_tuple(ℓs::Tuple{Any}) = only(ℓs)
@inline _lse_tuple(ℓs::Tuple{Any,Any}) = _lse_finish(_lse_add(_lse_singleton(ℓs[1]), ℓs[2]))
@inline function _lse_tuple(ℓs::Tuple{Any,Any,Any})
    return _lse_finish(_lse_add(_lse_add(_lse_singleton(ℓs[1]), ℓs[2]), ℓs[3]))
end
@inline _lse_tuple(ℓs::Tuple) = _lse_finish(_lse_tuple_tree(ℓs))

@generated function _lse_tuple_tree(ℓs::NTuple{N,Any}) where {N}
    function build(lo, hi)
        lo == hi && return :(_lse_singleton(ℓs[$lo]))
        lo + 1 == hi && return :(_lse_add(_lse_singleton(ℓs[$lo]), ℓs[$hi]))
        mid = (lo + hi) >> 1
        return :(_lse_merge($(build(lo, mid)), $(build(mid + 1, hi))))
    end
    return Expr(:block, Expr(:meta, :inline), build(1, N))
end

@inline _lse_values(ℓs...) = _lse_tuple(ℓs)


# Projective common-reference accumulator: `LSE_i(ℓ_i + a_i) - max_i(a_i)`.
# Weight/measure support (`ℓ_i`) enters only the numerator; reference activity
# (`a_i > -Inf`) determines `den` independently.
struct _RelLogSumAcc{T}
    num::_LogSumAcc{T}
    den::T

    @inline function _RelLogSumAcc(num::_LogSumAcc, den)
        m, r, d = promote(num.m, num.r, den)
        return new{typeof(m)}(_LogSumAcc(m, r), d)
    end
end

@inline _rellse_empty(::Type{T}) where {T} = _RelLogSumAcc(_lse_empty(T), T(-Inf))

@inline function _rellse_singleton(ℓ, a)
    ℓ_p, a_p = promote(ℓ, a)
    zero_term = isneginf(ℓ_p) | isneginf(a_p)
    safe_ℓ = ifelse(zero_term, zero(ℓ_p), ℓ_p)
    safe_a = ifelse(zero_term, zero(a_p), a_p)
    z = ifelse(zero_term, oftype(ℓ_p, -Inf), safe_ℓ + safe_a)
    return _RelLogSumAcc(_lse_singleton(z), a_p)
end

@inline function _rellse_mask(active, s::_RelLogSumAcc)
    return _RelLogSumAcc(
        _lse_mask(active, s.num),
        ifelse(active, s.den, oftype(s.den, -Inf)),
    )
end

@inline function _rellse_merge(a::_RelLogSumAcc, b::_RelLogSumAcc)
    d1, d2 = promote(a.den, b.den)
    return _RelLogSumAcc(_lse_merge(a.num, b.num), max(d1, d2))
end

@inline function _rellse_finish(s::_RelLogSumAcc)
    num = _lse_finish(s.num)
    zero_num = isneginf(num)
    safe_den = ifelse(zero_num, zero(s.den), s.den)
    return ifelse(zero_num, oftype(num - safe_den, -Inf), num - safe_den)
end


# Payload interface for `_StratifiedAcc`.
@inline _payload_empty(::Type{_LogSumAcc{T}}) where {T} = _lse_empty(T)
@inline _payload_empty(::Type{_RelLogSumAcc{T}}) where {T} = _rellse_empty(T)

@inline _payload_mask(active, a::_LogSumAcc) = _lse_mask(active, a)
@inline _payload_mask(active, a::_RelLogSumAcc) = _rellse_mask(active, a)

@inline _payload_merge(a::_LogSumAcc, b::_LogSumAcc) = _lse_merge(a, b)
@inline _payload_merge(a::_RelLogSumAcc, b::_RelLogSumAcc) = _rellse_merge(a, b)

@inline _payload_finish(a::_LogSumAcc) = _lse_finish(a)
@inline _payload_finish(a::_RelLogSumAcc) = _rellse_finish(a)

@inline _payload_has_mass(a::_LogSumAcc) = !isneginf(a.m)
@inline _payload_has_mass(a::_RelLogSumAcc) = !isneginf(a.num.m)


# Join-semilattice interface for reference strata.
# For unsigned bitmask strata, `0` is strict bottom (inactive) and active
# atomic-coordinate mask `m` is encoded as `(m << 1) | 1`, so active volume
# (`m == 0`, encoded `1`) sits strictly above inactive `0` under bitwise OR.
@inline _bottom_stratum(::Type{P}) where {P<:Unsigned} = zero(P)
@inline _join_strata(a::P, b::P) where {P<:Unsigned} = a | b
@inline _join_strata(a::Unsigned, b::Unsigned) = |(promote(a, b)...)
@inline _bitmask_stratum(mask::P) where {P<:Unsigned} = (mask << 1) | one(P)


struct _StratifiedAcc{P,B1,B2,A}
    stratum::P
    attained::B1
    any_mass::B2
    payload::A
end

@inline function _stratified_empty(::Type{P}, ::Type{A}) where {P,A}
    return _StratifiedAcc(_bottom_stratum(P), true, false, _payload_empty(A))
end

@inline function _stratified_singleton(active, stratum::P, payload::A) where {P,A}
    p = ifelse(active, stratum, _bottom_stratum(P))
    pay = _payload_mask(active, payload)
    has_mass = active & _payload_has_mass(pay)
    return _StratifiedAcc(p, true, has_mass, pay)
end

@inline function _stratified_merge(a::_StratifiedAcc, b::_StratifiedAcc)
    p = _join_strata(a.stratum, b.stratum)
    keep_a = a.attained & (a.stratum == p)
    keep_b = b.attained & (b.stratum == p)
    pay = _payload_merge(_payload_mask(keep_a, a.payload), _payload_mask(keep_b, b.payload))
    return _StratifiedAcc(p, keep_a | keep_b, a.any_mass | b.any_mass, pay)
end

@inline function _stratified_finish(s::_StratifiedAcc)
    val = _payload_finish(s.payload)
    return ifelse(s.attained | !s.any_mass, val, oftype(val, NaN))
end
