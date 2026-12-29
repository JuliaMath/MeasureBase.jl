# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

# Censored continuous distributions have atoms at their finite bounds. They
# become superpositions of the truncation of the uncensored distribution to
# the bounds and of point masses at the bounds that carry the tail masses
# beyond them. Missing and infinite bounds have no atoms:
const _ContinuousCensored = Distributions.Censored{<:Distribution{Univariate,Continuous},Continuous}

function MeasureBase.AbstractMeasure(d::_ContinuousCensored)
    d0 = d.uncensored
    lo, hi = _censoring_bound(d.lower), _censoring_bound(d.upper)
    iv = MeasureBase.IntervalSets.ClosedInterval(something(lo, -Inf), something(hi, Inf))
    t = truncate(asmeasure(d0), iv)
    superpose(
        t,
        _bound_atoms(MeasureBase.logsmf, d0, lo)...,
        _bound_atoms(MeasureBase.logcsmf, d0, hi)...,
    )
end

function AsMeasure{D}(::D) where {D<:Distributions.Censored}
    throw(ArgumentError(
        "Don't wrap Distributions.Censored in AsMeasure, use asmeasure to convert instead.",
    ))
end

struct _ScalarAffine{T,S} <: Function
    μ::T
    σ::S
end
(f::_ScalarAffine)(x) = muladd(f.σ, x, f.μ)
struct _InvScalarAffine{T,S} <: Function
    μ::T
    σ::S
end
(g::_InvScalarAffine)(y) = g.σ \ (y - g.μ)
MeasureBase.InverseFunctions.inverse(f::_ScalarAffine) = _InvScalarAffine(f.μ, f.σ)
MeasureBase.InverseFunctions.inverse(g::_InvScalarAffine) = _ScalarAffine(g.μ, g.σ)
ChangesOfVariables.with_logabsdet_jacobian(g::_InvScalarAffine, y) =
    (g(y), -log(abs(g.σ)))

function MeasureBase.AbstractMeasure(
    d::Distributions.Truncated{<:Distribution{Univariate,Continuous},Continuous},
)
    if _has_atoms_dist(d.untruncated)
        lo, hi = d.lower, d.upper
        r = MeasureBase.restrict(x -> (lo <= x) & (x <= hi), asmeasure(d.untruncated))
        return MeasureBase.weightedmeasure(-log(d.tp), r)
    end
    AsMeasure{typeof(d)}(d)
end

function MeasureBase.AbstractMeasure(
    d::Distributions.AffineDistribution{<:Real,Continuous},
)
    _has_atoms_dist(d.ρ) && return pushfwd(_ScalarAffine(d.μ, d.σ), asmeasure(d.ρ))
    AsMeasure{typeof(d)}(d)
end

@inline _censoring_bound(x::Real) = isfinite(x) ? x : nothing
@inline _censoring_bound(::Nothing) = nothing

@inline _bound_atoms(::Any, ::Distribution, ::Nothing) = ()
@inline _bound_atoms(logtail::F, d0::Distribution, x::Real) where {F} = (MeasureBase.weightedmeasure(logtail(d0, x), MeasureBase.Dirac(x)),)

const _CensoredMeasure = SuperpositionMeasure{
    <:Tuple{MeasureBase.TruncatedMeasure{<:DistributionMeasure{Univariate,Continuous}},Vararg{WeightedMeasure{<:Any,<:MeasureBase.Dirac}}},
}

# Back to a censored distribution where the atoms lie at the bounds of the
# truncation and carry the tail masses of the uncensored distribution:
function Distributions.Distribution(m::_CensoredMeasure)
    t, atoms = first(m.components), Base.tail(m.components)
    d0 = Distribution(t.parent)
    lo, hi = _censoring_bound(t.lo), _censoring_bound(t.hi)
    expected = (_bound_atoms(MeasureBase.logsmf, d0, lo)..., _bound_atoms(MeasureBase.logcsmf, d0, hi)...)
    matches = length(atoms) == length(expected) &&
        (all(map(_same_bound_atom, atoms, expected)) || all(map(_same_bound_atom, reverse(atoms), expected)))
    matches || throw(ArgumentError(
        "Only superpositions of a truncation and of point masses with the tail masses at its bounds convert to censored distributions"
    ))
    Distributions.censored(d0, lo, hi)
end

_same_bound_atom(a, b) = a.base.x == b.base.x &&
    (a.logweight == b.logweight || isapprox(exp(a.logweight - b.logweight), 1))

Base.convert(::Type{Distribution}, m::_CensoredMeasure) = Distributions.Distribution(m)
