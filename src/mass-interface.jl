import LinearAlgebra: normalize

import Base

"""
    abstract type MeasureBase.AbstractUnknownMass <: Number

Supertype of [`UnknownFiniteMass`](@ref) and [`UnknownMass`](@ref), the
results of [`massof`](@ref) when the mass of a measure is not known.
"""
abstract type AbstractUnknownMass <: Number end

"""
    struct MeasureBase.UnknownFiniteMass <: AbstractUnknownMass

The mass of a measure is finite but unknown. See [`massof`](@ref).
"""
struct UnknownFiniteMass <: AbstractUnknownMass end

"""
    struct MeasureBase.UnknownMass <: AbstractUnknownMass

The mass of a measure is unknown, possibly infinite. See [`massof`](@ref).
"""
struct UnknownMass <: AbstractUnknownMass end

for T in (:UnknownFiniteMass, :UnknownMass)
    @eval begin
        Base.:+(::$T, ::$T) = $T()
        Base.:+(x::Real, ::$T) = isfinite(dynamic(x)) ? $T() : UnknownMass()
        Base.:+(::$T, x::Real) = isfinite(dynamic(x)) ? $T() : UnknownMass()
        Base.:*(::$T, ::$T) = $T()
        Base.:*(x::Real, ::$T) = isfinite(dynamic(x)) ? $T() : UnknownMass()
        Base.:*(::$T, x::Real) = isfinite(dynamic(x)) ? $T() : UnknownMass()
        Base.:^(::$T, k::Real) = isfinite(k) ? $T() : UnknownMass()
        # Disambiguation:
        Base.:^(::$T, k::Integer) = isfinite(k) ? $T() : UnknownMass()
        Base.:^(::$T, k::Rational) = isfinite(k) ? $T() : UnknownMass()
    end
end

for op in (:+, :*)
    let
        U = :UnknownMass
        UF = :UnknownFiniteMass
        @eval begin
            Base.$op(::$U, ::$UF) = $U()
            Base.$op(::$UF, ::$U) = $U()
        end
    end
end

export massof

"""
    massof(m)

Get the _mass_ of a measure - that is, integrate the measure over its support.

----------

    massof(m, dom)

Integrate the measure `m` over the "domain" `dom`. Note that domains are not
defined universally, but may be specific to a given measure. If `m` is
`<:AbstractMeasure`, users can also write `m(dom)`. For new measures, users
should *not* add new "call" methods, but instead extend `MeasureBase.massof`.


For example, for many univariate measures `m` with `rootmeasure(m) ==
LebesgueBase()`, users can call `massof(m, a_b)` where
`a_b::IntervalSets.Interval`. Interval masses come from the Stieltjes
measure function (see [`smf`](@ref)), they are exact for left-open,
right-closed intervals `Interval{:open,:closed}(a, b)`. Other intervals
can differ by the masses of the ends and require a root measure without
atoms when nonempty. For example, the probability of the integers 3, 4
and 5 under a Poisson law is

```julia
using MeasureBase, Distributions, IntervalSets
m = asmeasure(Poisson(2))
massof(m, Interval{:open,:closed}(2, 5))  # ≈ 0.3067599753
```

`massof` often returns a `Real`. But in many cases we may only know the mass is
finite, or we may know nothing at all about it. For these cases, it will return
[`UnknownFiniteMass()`](@ref UnknownFiniteMass) or [`UnknownMass()`](@ref UnknownMass),
respectively. When no `massof` method exists, it defaults to `UnknownMass()`.

`massof` must be type stable. Types of normalized measures should return
`static(1.0)`, [`normalize`](@ref) then returns them as they are. Transport
Jacobians are density ratios of normalized measures, they require known
masses.
"""
massof(::AbstractMeasure) = UnknownMass()

# Fixed-width cardinalities can wrap before normalization sees the product.
@inline _float_cardinality(m) = m
@inline _float_cardinality(m::Union{Integer,StaticInteger}) = float(dynamic(m))

# A factor may underflow even if the final product or sum is normal.
# Propagate that loss through the reduction and recompute in log space.
@inline _mass_factor(m) = _float_cardinality(m)
@inline _mass_factor(m::AbstractFloat) = ifelse(m < floatmin(typeof(m)), oftype(m, NaN), m)

# Opposing weights can have a representable product even when a factor
# overflows or underflows. Keep the ordinary path for well-scaled masses.
@inline _normal_mass(m) = isfinite(m) & (m > zero(m))
@inline _normal_mass(m::AbstractFloat) = isfinite(m) && m >= floatmin(typeof(m))
@inline _recover_mass(μ, m) = m
@inline _recover_mass(μ, m::Union{StaticFloat64,Rational}) = m
@inline _recover_mass(μ, m::Real) = _select(_normal_mass(m), Returns(m), () -> exp(_sampling_logmass(μ)))

# The log of a known mass, densities that involve unknown masses are unknown:
@inline _logmass(mass::Union{Real,StaticInteger}) = log(dynamic(mass))
@noinline _logmass(::AbstractUnknownMass) =
    throw(ArgumentError("Density depends on a measure of unknown mass"))

export isnormalized

"""
    isnormalized(m::AbstractMeasure)

Checks whether the measure m is normalized, that is, whether `massof(m) == 1`. 

For convenience, we also provide a method on non-measures that only depends on
`norm`.
"""
isnormalized(m::AbstractMeasure) = isone(massof(m))

"""
    isnormalized(x, p::Real=2)

Check whether `norm(x, p) == 1`.
"""
isnormalized(x, p::Real = 2) = isone(norm(x, p))

Base.isone(::AbstractUnknownMass) = false

function massof(m, s)
    _default_massof_impl(m, s, rootmeasure(m))
end

"""
    (m::AbstractMeasure)(s)

Convenience method for `massof(m, s)`. To make a user-defined measure callable
in this way, users should add the corresponding `massof` method.
"""
(m::AbstractMeasure)(s) = massof(m, s)

# Stieltjes measure functions give the masses of left-open, right-closed
# intervals. Other intervals differ from them by the masses of their ends,
# which only vanish for measures without atoms:
function massof(μ, a_b::AbstractInterval)
    isempty(a_b) && return zero(float(eltype(a_b)))
    return _interval_massof(μ, a_b, _atom_free(rootmeasure(μ)))
end
_interval_massof(μ, a_b::Interval{:open,:closed}, ::Bool) = _smf_interval_massof(μ, a_b)
_interval_massof(μ, a_b::AbstractInterval, atom_free::Bool) =
    atom_free ? _smf_interval_massof(μ, a_b) : _throw_atomic_interval_massof(μ)
@noinline _throw_atomic_interval_massof(μ) = throw(
    ArgumentError(
        "Masses of intervals other than left-open, right-closed ones require a root measure without atoms, the root measure of a measure of type $(nameof(typeof(μ))) has atoms",
    ),
)

_smf_interval_massof(μ, a_b::AbstractInterval) = _checked_interval_mass(μ, smf(μ, endpoints(a_b)...))

@inline _checked_interval_mass(μ, m) = m
@noinline _checked_interval_mass(μ, ::NoSMF) = throw(
    ArgumentError(
        "Can't compute the mass over an interval for a measure of type $(nameof(typeof(μ))), no statistical measure function available",
    ),
)
