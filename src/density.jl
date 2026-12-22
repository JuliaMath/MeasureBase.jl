###################################################################
# Abstract types and methods

abstract type AbstractDensity <: Function end

@inline DensityKind(::AbstractDensity) = IsDensity()

import DensityInterface

####################################################################################
# Density

"""
    struct Density{M,B} <: AbstractDensity
        μ::M
        base::B
    end

For measures `μ` and `ν`, `Density(μ,ν)` represents the _density function_
`dμ/dν`, also called the _Radon-Nikodym derivative_:
https://en.wikipedia.org/wiki/Radon%E2%80%93Nikodym_theorem#Radon%E2%80%93Nikodym_derivative

Instead of calling this directly, users should call `density_rel(μ, ν)`.
"""
struct Density{M,B} <: AbstractDensity
    μ::M
    base::B
end

Base.:∘(::typeof(log), d::Density) = logdensity_rel(d.μ, d.base)

Base.log(d::Density) = log ∘ d

"""
    density_rel(μ, ν)

Returns the density of `μ` relative to `ν` as a function of the variate,
see [`density_rel(μ, ν, x)`](@ref).
"""
density_rel(μ, base) = Density(μ, base)

(f::Density)(x) = density_rel(f.μ, f.base, x)

DensityInterface.logfuncdensity(d::Density) = throw(MethodError(logfuncdensity, (d,)))

####################################################################################
# LogDensity

"""
    struct LogDensity{M,B} <: AbstractDensity
        μ::M
        base::B
    end

For measures `μ` and `ν`, `LogDensity(μ,ν)` represents the _log-density function_
`log(dμ/dν)`, also called the _Radon-Nikodym derivative_:
https://en.wikipedia.org/wiki/Radon%E2%80%93Nikodym_theorem#Radon%E2%80%93Nikodym_derivative

Instead of calling this directly, users should call `logdensity_rel(μ, ν)`.
"""
struct LogDensity{M,B} <: AbstractDensity
    μ::M
    base::B
end

Base.:∘(::typeof(exp), d::LogDensity) = density_rel(d.μ, d.base)

Base.exp(d::LogDensity) = exp ∘ d

logdensity_rel(μ, base) = LogDensity(μ, base)

(f::LogDensity)(x) = logdensity_rel(f.μ, f.base, x)

DensityInterface.funcdensity(d::LogDensity) = throw(MethodError(funcdensity, (d,)))

DensityInterface.logdensityof(d::Union{Density,LogDensity}, x) = logdensity_rel(d.μ, d.base, x)

#######################################################################################
# DensityMeasure

"""
    struct DensityMeasure{F,B} <: AbstractMeasure
        f    :: F
        base :: B
    end

A `DensityMeasure` is a measure defined by a density or log-density with
respect to some other "base" measure.

Users should not instantiate `DensityMeasure` directly, but should instead
call `mintegrate(f, base)` (if `f` is a density function or
`DensityInterface.IsDensity` object) or `mintegrate_exp(f, base)` (if `f`
is a log-density function).
"""
struct DensityMeasure{F,B} <: AbstractMeasure
    f::F
    base::B

    function DensityMeasure(f::F, base::B) where {F,B}
        @assert DensityKind(f) isa IsDensity
        new{F,B}(f, base)
    end
end

# A vanishing integrand shows as a density of `-Inf`, so the support
# check doesn't need to evaluate it:
@inline insupportof(d::DensityMeasure, x) = insupportof(d.base, x)
@inline _relative_support(d::DensityMeasure, x) = _relative_support(d.base, x)

Adapt.adapt_structure(to, μ::DensityMeasure) = DensityMeasure(_adapt_integrand(to, μ.f), Adapt.adapt(to, μ.base))
_adapt_integrand(to, f) = Adapt.adapt(to, f)
_adapt_integrand(to, f::FuncDensity) = funcdensity(Adapt.adapt(to, densityof(f)))
_adapt_integrand(to, f::LogFuncDensity) = logfuncdensity(Adapt.adapt(to, logdensityof(f)))

function Pretty.tile(μ::DensityMeasure{F,B}) where {F,B}
    result = Pretty.literal("mintegrate(")
    result *= Pretty.pair_layout(Pretty.tile(μ.f), Pretty.tile(μ.base); sep = ", ")
    result *= Pretty.literal(")")
end


"""
    MeasureBase.as_integrand(f)
    MeasureBase.as_integrand(density)

Make `f` or `density` (more) suitable as an integrand for
[`mintegrate`](@ref).

`mintegrate(obj, μ::AbstractMeasure)` automatically calls
`as_integrand(obj)` internally.

If a density is passed, it must implement the DensityInterface API.

By default just returns `f` resp. `density`, but may be specialized for
functions and densities that can profit from conversion to a form optimized
for use in `mintegrate`.

See also [`MeasureBase.as_likelihood`](@ref).
"""
function as_integrand end

@inline as_integrand(obj) = _as_integrand_default_impl(obj, DensityKind(obj))

@inline _as_integrand_default_impl(f, ::NoDensity) = funcdensity(f)

@inline _as_integrand_default_impl(density, ::IsDensity) = density

function _as_integrand_default_impl(obj, ::HasDensity)
    throw(
        ArgumentError(
            "`MeasureBase.as_integrand(obj)` requires `DensityKind(obj)` to be `IsDensity()` or `NoDensity()`.",
        ),
    )
end


@doc raw"""
    mintegrate(f, μ::AbstractMeasure)::AbstractMeasure
    mintegrate(density, μ::AbstractMeasure)::AbstractMeasure

Returns a new measure that represents the indefinite
[integral](https://en.wikipedia.org/wiki/Radon%E2%80%93Nikodym_theorem)
of `f` with respect to `μ`.

If a density is passed, it must implement the DensityInterface API.

`ν = mintegrate(f, μ)` generates a measure `ν` that has the mathematical
interpretation

```math
\nu(A) = \int_A f(a) \, \rm{d}\mu(a)
```
"""
function mintegrate end
export mintegrate

@inline mintegrate(obj, μ::AbstractMeasure) = DensityMeasure(as_integrand(obj), μ)


"""
    MeasureBase.as_integrand_exp(log_f)

Convert the logarithm of an integrand to an integrand.

See also [`MeasureBase.as_integrand`](@ref).
"""
function as_integrand_exp end

@inline as_integrand_exp(log_f) = _as_integrand_exp_default_impl(log_f, DensityKind(log_f))

@inline _as_integrand_exp_default_impl(log_f, ::NoDensity) = logfuncdensity(log_f)

function _as_integrand_exp_default_impl(log_f, ::IsDensity)
    throw(
        ArgumentError(
            "`as_integrand_exp(log_f)` is not valid when `DensityKind(log_f) == IsDensity()`. Use `as_integrand(log_f)` instead.",
        ),
    )
end

function _as_integrand_exp_default_impl(log_f, ::HasDensity)
    throw(
        ArgumentError(
            "`as_integrand_exp(log_f)` is not valid when `DensityKind(log_f) == HasDensity()`.",
        ),
    )
end


@doc raw"""
    mintegrate_exp(log_f, μ::AbstractMeasure)

Given a function `log_f` that semantically represents the log of a function
`f`, `mintegrate_exp` returns a new measure that represents the indefinite
[integral](https://en.wikipedia.org/wiki/Radon%E2%80%93Nikodym_theorem)
of `f` with respect to `μ`.

`ν = mintegrate_exp(log_f, μ)` generates a measure `ν` that has the
mathematical interpretation

```math
\nu(A) = \int_A e^{log(f(a))} \, \rm{d}\mu(a) = \int_A f(a) \, \rm{d}\mu(a)
```

Note that `exp(log_f(...))` is usually not run explicitly, calculations that
involve the resulting measure are typically performed in log-space,
internally.
"""
function mintegrate_exp end
export mintegrate_exp

mintegrate_exp(log_f, μ::AbstractMeasure) = DensityMeasure(as_integrand_exp(log_f), μ)


basemeasure(μ::DensityMeasure) = μ.base

# Local measures of the base (e.g. of binds) carry the density:
localmeasure(μ::DensityMeasure, x) = DensityMeasure(μ.f, localmeasure(μ.base, x))

@inline mspace_elsize(μ::DensityMeasure) = mspace_elsize(μ.base)
@inline mspace_flatsize(μ::DensityMeasure) = mspace_flatsize(μ.base)
@inline mspace_flatsize(::Type{<:DensityMeasure{<:Any,B}}) where {B} = mspace_flatsize(B)
@inline mspace_ndims(::Type{<:DensityMeasure{<:Any,B}}) where {B} = mspace_ndims(B)
@inline stream_ndims(::Type{<:DensityMeasure{<:Any,B}}) where {B} = stream_ndims(B)
@inline fixed_stream_size(::Type{<:DensityMeasure{<:Any,B}}) where {B} = fixed_stream_size(B)

@inline _pwr_variate(μ::DensityMeasure, X::Union{Tuple,NamedTuple}) =
    _pwr_variate(μ.base, _components_storage(X))
@inline _pwr_variate(μ::DensityMeasure, X::AbstractArray) = _pwr_variate(μ.base, X)
@inline _pwr_nest(μ::DensityMeasure, X::AbstractArray) = _pwr_nest(μ.base, X)

@inline _integrand_variate(μ, x) = x
logdensity_def(μ::DensityMeasure, x) = logdensityof(μ.f, _integrand_variate(μ.base, x))

# Density measures evaluate the base measure and the integrand directly,
# the base measure validates array variates:
@inline _point_ld(f::F, μ::DensityMeasure, x::AbstractArray{<:Number}) where {F} = f(μ, x)

# The integrand is not evaluated outside of the support of the base measure,
# where it may be undefined, except for traced or device conditions:
function logdensityof_impl(μ::DensityMeasure, x::Any)
    _density_measure_ld(μ, x, logdensityof(μ.base, x))
end

# Batches evaluate the base measure and the integrand over the whole batch.
# On the host, the integrand is evaluated only at the variates within the
# support of the base measure, device and traced batches evaluate it
# everywhere and mask the result:
function batched_logdensityof_impl(μ::DensityMeasure, X)
    _density_measure_ld(μ, X, _materialize(batched_logdensityof_impl(μ.base, X)))
end

function _density_measure_ld(μ::DensityMeasure, x, ℓ_base::Number)
    base_logval = dynamic(ℓ_base)
    _select(isneginf(base_logval), () -> base_logval, () -> dynamic(logdensity_def(μ, x)) + base_logval)
end

function _density_measure_ld(μ::DensityMeasure, X, ℓ_base::AbstractArray)
    Θ = _variates_of_batch(μ.base, X)
    size(Θ) == size(ℓ_base) || _throw_batch_shape(size(ℓ_base), size(Θ))
    broadcast(_add_unless_neginf, ℓ_base, _integrand_lds_insupport(μ.f, μ.base, X, Θ, ℓ_base))
end

@inline function _add_unless_neginf(ℓ_base, ℓ_f)
    ℓ = ℓ_base + ℓ_f
    ifelse(isneginf(ℓ_base), oftype(ℓ, ℓ_base), ℓ)
end

@inline _integrand_lds_insupport(f, μ, X, Θ, ℓ_base) =
    _integrand_lds_insupport(f, μ, X, Θ, ℓ_base, _is_host_array(ℓ_base))
function _integrand_lds_insupport(f, μ, X, Θ, ℓ_base, on_host::Bool)
    if on_host
        return any(isneginf, ℓ_base) ? _integrand_lds_at(f, μ, X, Θ, ℓ_base) : _integrand_lds(f, Θ)
    end
    _integrand_lds_device(f, X, Θ, ℓ_base)
end

@inline _is_host_array(A) = _is_host_unit(get_compute_unit(A))
@inline _is_host_unit(unit) = is_host_unit(unit)
@inline _is_host_unit(::HeterogeneousComputing.ComputeUnitIndependent) = true
@inline _is_host_unit(::HeterogeneousComputing.UnknownComputeUnitOf) = false

# The integrand is evaluated at a variate inside the support in place of
# those outside, the caller masks the results there. No mutation, so that
# automatic differentiation works and the element type follows the
# integrand. Flat batches replace the variates elementwise:
function _integrand_lds_at(f, μ, X::AbstractArray{<:Number}, ::AbstractArray, ℓ_base)
    outside = map(isneginf, ℓ_base)
    i = findfirst(!, vec(outside))
    isnothing(i) && return zero(ℓ_base)
    K = ndims(X) - ndims(ℓ_base)
    x_in = view(X, ntuple(_ -> Colon(), K)..., Tuple(CartesianIndices(ℓ_base)[i])...)
    X_in = ifelse.(reshape(outside, (ntuple(_ -> 1, K)..., size(outside)...)), x_in, X)
    _integrand_lds(f, _variates_of_batch(μ, X_in))
end
function _integrand_lds_at(f, ::Any, ::Any, Θ, ℓ_base)
    outside = map(isneginf, ℓ_base)
    i = findfirst(!, vec(outside))
    isnothing(i) && return zero(ℓ_base)
    θ_in = @_adignore Θ[i]
    broadcast((θ, out) -> logdensityof(f, out ? θ_in : θ), Θ, outside)
end

_integrand_lds(f, Θ::AbstractArray) = broadcast(Base.Fix1(logdensityof, f), Θ)
@inline _integrand_lds_device(f, X, Θ, ℓ_base) = _integrand_lds(f, Θ)
@inline function _integrand_lds_device(
    f,
    X::AbstractArray{<:Number},
    ::AbstractArray{<:AbstractArray},
    ℓ_base,
)
    _broadcast_variate_slices(Base.Fix1(logdensityof, f), X, ℓ_base)
end
