
# Canonical measure type nesting, outer to inner:
#
# WeightedMeasure, Dirac, PowerMeasure, ProductMeasure


###############################################################################
# Half

"""
    half(μ::AbstractMeasure)

Constructs the half-measure of a measure `μ` that is symmetric around zero:
`μ` folded onto the non-negative half-line.
"""
half(μ::AbstractMeasure) = Half(μ)
export half

###############################################################################
# PowerMeaure

"""
    powermeasure(μ, dims)
    powermeasure(μ, axes)

Constructs a power of a measure `μ`.

`powermeasure(μ, exponent)` is semantically equivalent to
`productmeasure(Fill(μ, exponent))`, but more efficient.
"""
function powermeasure end
export powermeasure

@inline powermeasure(μ, exponent) = _generic_powermeasure_stage1(asmeasure(μ), asaxes(_as_counts(exponent)))

# Counts may be integer-valued reals (e.g. Poisson variates as floats):
@inline _as_counts(dims::Tuple) = map(_as_count, dims)
@inline _as_counts(dims) = dims
@inline _as_count(n::IntegerLike) = n
@inline _as_count(n::Real) = isinteger(n) ? Int(n) : _throw_noninteger_count(n)
@inline _as_count(ax) = ax
@noinline _throw_noninteger_count(n) = throw(ArgumentError("Powers of measures need integer counts, got $n"))

@inline _generic_powermeasure_stage1(μ::AbstractMeasure, ::Tuple{}) = μ

@inline function _generic_powermeasure_stage1(μ::AbstractMeasure, exponent::Tuple)
    _generic_powermeasure_stage2(μ, exponent)
end

@inline _generic_powermeasure_stage2(μ::AbstractMeasure, exponent::Tuple) =
    PowerMeasure(μ, exponent)

@inline function _generic_powermeasure_stage2(μ::Dirac{<:Number}, exponent::Tuple)
    Dirac(maybestatic_fill(μ.x, exponent))
end

@inline function _generic_powermeasure_stage2(μ::WeightedMeasure, exponent::Tuple)
    ν = μ.base^exponent
    n = size2length(axes2size(exponent))
    k = iszero(n) ? zero(dynamic(μ.logweight)) : n * μ.logweight
    return weightedmeasure(k, ν)
end

###############################################################################
# ProductMeasure

"""
    productmeasure(μs)

Constructs a product over a collection `μs` of measures.

Examples:

```julia
productmeasure((StdNormal(), StdExponential()))
productmeasure((a = StdNormal(), b = StdExponential()))
productmeasure([pushfwd(AffineMaps.Mul(scale), StdExponential()) for scale in 0.1:0.2:2])
```
"""
function productmeasure end
export productmeasure

@inline productmeasure(mar) = _generic_productmeasure_impl(mar)

@inline _generic_productmeasure_impl(mar::FillArrays.Fill) =
    powermeasure(_fill_value(mar), _fill_axes(mar))

# Empty products are unit measures:
@inline _generic_productmeasure_impl(::Tuple{}) = Dirac(())
@inline _generic_productmeasure_impl(::NamedTuple{()}) = Dirac(NamedTuple())

@inline _generic_productmeasure_impl(mar::Tuple{Vararg{AbstractMeasure}}) =
    ProductMeasure(mar)
_generic_productmeasure_impl(mar::Tuple{Dirac,Vararg{Dirac}}) = Dirac(map(m -> m.x, mar))
_generic_productmeasure_impl(mar::Tuple{WeightedMeasure,Vararg{WeightedMeasure}}) =
    weightedmeasure(sum(map(_logweight, mar)), productmeasure(map(m -> m.base, mar)))
_generic_productmeasure_impl(mar::Tuple) = productmeasure(map(asmeasure, mar))

@inline _generic_productmeasure_impl(
    mar::NamedTuple{names,<:Tuple{Vararg{AbstractMeasure}}},
) where {names} = ProductMeasure(mar)
_generic_productmeasure_impl(
    mar::NamedTuple{names,<:Tuple{Dirac,Vararg{Dirac}}},
) where {names} = Dirac(map(m -> m.x, mar))
_generic_productmeasure_impl(
    mar::NamedTuple{names,<:Tuple{WeightedMeasure,Vararg{WeightedMeasure}}},
) where {names} =
    weightedmeasure(sum(map(_logweight, values(mar))), productmeasure(map(m -> m.base, mar)))
_generic_productmeasure_impl(mar::NamedTuple) = productmeasure(map(asmeasure, mar))

_generic_productmeasure_impl(mar::AbstractArray{<:Dirac}) = Dirac((m -> m.x).(mar))

_generic_productmeasure_impl(mar::AbstractArray{<:WeightedMeasure}) =
    weightedmeasure(sum(_logweight, mar), productmeasure((m -> m.base).(mar)))

@inline function _generic_productmeasure_impl(
    mar::AbstractArray{<:WeightedMeasure{StaticFloat64{W},M}},
) where {W,M}
    return weightedmeasure(
        static(W) * maybestatic_length(mar),
        productmeasure((m -> m.base).(mar)),
    )
end

function _generic_productmeasure_impl(mar::AbstractArray{T}) where {T}
    if Base.issingletontype(T)
        powermeasure(instance(T), axes(mar))
    elseif T <: AbstractMeasure
        ProductMeasure(_marginal_storage(mar))
    else
        ProductMeasure(_marginal_storage(map(asmeasure, mar)))
    end
end

# Arrays of parameterized isbits marginals are stored as struct arrays, so
# that batched kernels broadcast over the numeric parameter columns (also
# on GPUs and in traced code). Kernels rebuild the marginals from their
# fields via ConstructionBase, types without a matching constructor (e.g.
# InverseGamma) are stored as they are:
function _marginal_storage(mar::AbstractArray{T}) where {T}
    if isconcretetype(T) && isbitstype(T) && !Base.issingletontype(T) && _rebuilds_from_fields(T)
        StructArray(mar; unwrap = _unwrap_field)
    else
        mar
    end
end
_marginal_storage(mar::StructArray) = mar

# Function objects stay opaque columns, their wrappers (e.g. `Base.Fix1`)
# can't be rebuilt from their fields via ConstructionBase:
@inline function _unwrap_field(::Type{T}) where {T}
    isstructtype(T) && !Base.issingletontype(T) && fieldcount(T) > 0 &&
        !(T <: Number) && !(T <: AbstractArray) && !(T <: Tuple) && !(T <: AbstractString) &&
        !(T <: Symbol) && !(T <: Function) && _rebuilds_from_fields(T)
end

@inline _rebuilds_from_fields(::Type{T}) where {T} = @_adignore hasmethod(constructorof(T), Tuple{fieldtypes(T)...})

@inline function _generic_productmeasure_impl(
    mar::ReadonlyMappedArray{T,N,A,Returns{M}},
) where {T,N,A,M}
    return powermeasure(mar.f.value, axes(mar.data))
end

@inline _generic_productmeasure_impl(mar::Base.Generator) = ProductMeasure(mar)

###############################################################################
# PushforwardMeasure

# The pushforward of a point mass is a point mass. Note that no density
# volume correction applies, Dirac measures are density-defined relative
# to counting measure:
_pushfwd_impl(f, μ::Dirac, ::PushFwdStyle, ::Any) = Dirac(f(μ.x))

# Injective maps push counting measure forward to counting measure on the
# image, atoms keep their masses. The coordinate measure on the simplex
# (see `StdSimplex`) is the image of Lebesgue measure under a chart, maps of
# the ambient space have no volume element for it. Measures with such root
# measures push their root measure forward instead of adapting it with a
# volume element. A transport's Jacobian relates its source and target
# roots, so it applies to measures with the same root as the source.
# Opaque roots have no volume element for maps of the ambient space, they
# can only be pushed forward. The marker dominates in the folds over the
# roots of components:
struct _NoAmbientVolume{M} end
Base.:|(a::_NoAmbientVolume, ::Any) = a
Base.:|(::Union{Bool,StaticBool}, b::_NoAmbientVolume) = b
Base.:&(a::_NoAmbientVolume, ::Any) = a
Base.:&(::Union{Bool,StaticBool}, b::_NoAmbientVolume) = b
@inline _pushfwd_root(::M) where {M<:OpaqueRoot} = _NoAmbientVolume{M}()
Base.:|(a::_LocalRootMeasure, ::Union{Bool,StaticBool,_LocalRootMeasure}) = a
Base.:|(::Union{Bool,StaticBool}, b::_LocalRootMeasure) = b
Base.:|(::_LocalRootMeasure, b::_NoAmbientVolume) = b

@inline _pushfwd_style(style::PushfwdRootMeasure, f, μ) = style
@inline _pushfwd_style(style::PushFwdStyle, f, μ) = _style_for_root(style, _pushfwd_root(μ))
@inline function _pushfwd_style(style::AdaptRootMeasure, f::TransportFunction, μ)
    source = transport_source(f)
    μ === source && return style
    _pushfwd_root(μ) isa _LocalRootMeasure && return _LocalRootMeasure()
    _pushfwd_root(source) isa _LocalRootMeasure && return _LocalRootMeasure()
    _equal_roots(rootmeasure(μ), rootmeasure(source)) ? style : PushfwdRootMeasure()
end
@inline _style_for_root(::AdaptRootMeasure, ::True) = PushfwdRootMeasure()
@inline _style_for_root(::AdaptRootMeasure, localstyle::_LocalRootMeasure) = localstyle
@inline _style_for_root(::AdaptRootMeasure, ::_NoAmbientVolume{M}) where {M} = _throw_no_ambient_volume(M)
@inline _style_for_root(style::PushFwdStyle, ::Any) = style

@inline _pushfwd_insupport(ν, y, ::Union{False,_NoAmbientVolume}) = NoFastInsupport{typeof(ν)}()
@inline _pushfwd_insupport(ν, y, ::Any) = insupportof(ν.origin, _pushfwd_preimage(ν, y))

@noinline function _throw_no_ambient_volume(::Type{M}) where {M}
    throw(ArgumentError("Pushforwards of measures with a root measure of type $(nameof(M)) (no chart of the variate space is known) can't adapt the root measure with the volume element of the map, push the root measure forward with `pushfwd(f, μ, PushfwdRootMeasure())`"))
end

# Whether pushforwards push the root measure of a measure forward, along
# the chain of base measures and structurally for combinators. Mixed roots
# (products and superpositions with atomic or simplex parts) are pushed
# forward as a whole, a volume element would apply to the atoms too:
@inline _pushfwd_root(μ::M) where {M} = _has_basemeasure(M) ? _pushfwd_root_of(basemeasure(μ), μ) : _LocalRootMeasure()
@inline function _pushfwd_root_of(::M, μ::M) where {M}
    root = rootmeasure(μ)
    root isa M ? static(true) : _pushfwd_root(root)
end
@inline _pushfwd_root_of(β, ::Any) = _pushfwd_root(β)
@inline _pushfwd_root(::LebesgueBase) = static(false)
@inline _pushfwd_root(::Union{Counting,CountingBase,Dirac,_SimplexLebesgue}) = static(true)
@inline _pushfwd_root(μ::PowerMeasure) = _pushfwd_root(μ.parent)
@inline _pushfwd_root(μ::WeightedMeasure) = _pushfwd_root(μ.base)
@inline _pushfwd_root(ν::PushforwardMeasure) = _pushfwd_root(ν.origin)
@inline _pushfwd_root(ν::_PushedRoot) = static(true)
@inline _pushfwd_root(ν::_LocalPushforward) = _LocalRootMeasure()
# Pushforwards by transports have the root measure of the target:
@inline _pushfwd_root(ν::PushforwardMeasure{<:TransportFunction,<:Any,<:Any,AdaptRootMeasure}) = _pushfwd_root(transport_target(ν.f))
@inline _pushfwd_root(μ::AbstractProductMeasure) = _any_pushfwd_root(marginals(μ))
@inline _pushfwd_root(μ::SuperpositionMeasure) = _any_pushfwd_root(μ.components)
@inline _any_pushfwd_root(μs) = mapreduce(_pushfwd_root, |, values(μs); init = static(false))
@inline function _any_pushfwd_root(μs::AbstractArray)
    isempty(μs) && return static(false)
    P = Core.Compiler.return_type(_pushfwd_root, Tuple{eltype(μs)})
    Base.issingletontype(P) && return instance(P)
    if !_is_host_array(μs)
        _any_component((c, _) -> _pushfwd_root(c) isa _LocalRootMeasure, μs, false) &&
            return _LocalRootMeasure()
        _any_component((c, _) -> _pushfwd_root(c) === static(true), μs, false) &&
            return static(true)
        return static(false)
    end
    mapreduce(_pushfwd_root, |, μs; init = static(false))
end

# Avoid scanning homogeneous products, whose marginals can live on a device.
@inline _atomic_draw(μ::ProductMeasure) = _any_atomic_draw(marginals(μ))
@inline _atomic_draw(μ::SuperpositionMeasure) = _any_atomic_draw(μ.components)
@inline _any_atomic_draw(ms) = any(_atomic_draw, values(ms))
@inline function _any_atomic_draw(ms::AbstractArray{M}) where {M}
    isconcretetype(M) && return _atomic_draw(M)
    return any(_atomic_draw, ms)
end
@inline _atomic_draw(μ::Union{AbstractWeightedMeasure,PowerMeasure}) = _atomic_draw(first(_pwr_unwrap(μ)))
@inline _atomic_draw(::Type{<:WeightedMeasure{R,M}}) where {R,M} = _atomic_draw(M)
@inline _atomic_draw(::Type{<:NormalizedMeasure{M}}) where {M} = _atomic_draw(M)
@inline _atomic_draw(::Type{<:PowerMeasure{M}}) where {M} = _atomic_draw(M)
@inline _atomic_draw(::Type{<:Union{ProductMeasure{A},SuperpositionMeasure{A}}}) where {A<:AbstractArray} =
    _atomic_draw(eltype(A))
@inline _atomic_draw(::Type{<:Union{ProductMeasure{T},SuperpositionMeasure{T}}}) where {T<:Union{Tuple,NamedTuple}} =
    any(_atomic_draw, fieldtypes(T))

# Powers of array-variate measures have nested variates (see
# `_nested_variates`):
@inline _nested_variates(::Type{<:PowerMeasure{B}}) where {B} = _nested_variates(B) || !(_static_ndims_of(stream_ndims(B)) isa StaticInteger{0})
@inline _nested_variates(::Type{<:WeightedMeasure{<:Any,M}}) where {M} = _nested_variates(M)

# Pushforward and weighting commute:
function _pushfwd_impl(f, μ::WeightedMeasure, style::PushFwdStyle, varsize)
    weightedmeasure(μ.logweight, _pushfwd_impl(f, μ.base, style, varsize))
end
@inline function _pushfwd_base(ν::PushforwardMeasure, β::WeightedMeasure)
    weightedmeasure(β.logweight, _pushfwd_base(ν, β.base))
end

###############################################################################
# RestrictedMeasure
export restrict

"""
    restrict(f, μ)
    restrict(f)

The measure `μ` restricted to the variates `x` for which `f(x)` is true.
`restrict(f)` is the function `μ -> restrict(f, μ)`.
"""
function restrict end

@inline restrict(f) = Base.Fix1(restrict, f)

restrict(f, μ) = RestrictedMeasure(f, asmeasure(μ))

# Nested restrictions fuse into a single predicate:
restrict(f, μ::RestrictedMeasure) =
    RestrictedMeasure(x -> _insupport_and(μ.predicate(x), f(x)), μ.base)

###############################################################################
# SuperpositionMeasure

"""
    superpose(μs...)
    superpose(μs)

Constructs a superposition of measures, given either as separate arguments or
as a collection (array, tuple or named tuple) of measures.

The vararg form simplifies algebraically: equal measures combine into weighted
measures (`superpose(μ, μ) == weightedmeasure(log(2), μ)`), weighted measures
with equal bases add their weights, and superpositions merge their components.
To keep `superpose` type stable, such simplifications only happen when
equality of the measures involved can be decided from their types alone.
Collections are wrapped as-is, apart from cost-free structural simplifications.
"""
function superpose end
export superpose

superpose(μ::AbstractMeasure) = μ

function superpose(μ::AbstractMeasure, ν::AbstractMeasure, more::AbstractMeasure...)
    superpose(_superpose_two(μ, ν), more...)
end

function superpose(a::AbstractArray{T}) where {T}
    if Base.issingletontype(T)
        weightedmeasure(log(length(a)), asmeasure(instance(T)))
    else
        SuperpositionMeasure(a)
    end
end

superpose(a::FillArrays.Fill) = weightedmeasure(log(length(a)), asmeasure(_fill_value(a)))

superpose(t::Tuple) = SuperpositionMeasure(t)
superpose(nt::NamedTuple) = SuperpositionMeasure(nt)

# Measure equality can typically only be established at runtime, but measure
# construction must be type stable, so simplifications may only depend on
# measure equality that is decidable from the measure types alone:
@inline _static_isequal(::T, ::T) where {T} = static(Base.issingletontype(T))
@inline _static_isequal(::Any, ::Any) = static(false)

function _superpose_two(μ::AbstractMeasure, ν::AbstractMeasure)
    if _static_isequal(μ, ν) isa True
        weightedmeasure(static(float(logtwo)), μ)
    else
        SuperpositionMeasure((μ, ν))
    end
end

function _superpose_two(μ::WeightedMeasure, ν::WeightedMeasure)
    if _static_isequal(μ.base, ν.base) isa True
        weightedmeasure(logaddexp(asnonstatic(μ.logweight), asnonstatic(ν.logweight)), μ.base)
    else
        SuperpositionMeasure((μ, ν))
    end
end

function _superpose_two(μ::WeightedMeasure, ν::AbstractMeasure)
    if _static_isequal(μ.base, ν) isa True
        weightedmeasure(log1pexp(asnonstatic(μ.logweight)), μ.base)
    else
        SuperpositionMeasure((μ, ν))
    end
end

function _superpose_two(μ::AbstractMeasure, ν::WeightedMeasure)
    if _static_isequal(μ, ν.base) isa True
        weightedmeasure(log1pexp(asnonstatic(ν.logweight)), ν.base)
    else
        SuperpositionMeasure((μ, ν))
    end
end

_superpose_two(μ::SuperpositionMeasure, ν::SuperpositionMeasure) =
    SuperpositionMeasure(_cat_measures(μ.components, ν.components))
_superpose_two(μ::SuperpositionMeasure, ν::AbstractMeasure) =
    SuperpositionMeasure(_cat_measures(μ.components, (ν,)))
_superpose_two(μ::AbstractMeasure, ν::SuperpositionMeasure) =
    SuperpositionMeasure(_cat_measures((μ,), ν.components))
_superpose_two(μ::SuperpositionMeasure, ν::WeightedMeasure) =
    SuperpositionMeasure(_cat_measures(μ.components, (ν,)))
_superpose_two(μ::WeightedMeasure, ν::SuperpositionMeasure) =
    SuperpositionMeasure(_cat_measures((μ,), ν.components))

###############################################################################
# WeightedMeasure

"""
    weightedmeasure(logweight::Real, μ)

Constructs a measure that behaves like the measure `μ`, but with its density
scaled by `exp(logweight)`. Weights of nested weighted measures combine
additively.
"""
function weightedmeasure end
export weightedmeasure

weightedmeasure(ℓ, b) = _weightedmeasure(ℓ, asmeasure(b))

_weightedmeasure(ℓ::R, b::M) where {R,M} = WeightedMeasure{R,M}(ℓ, b)
_weightedmeasure(ℓ, b::WeightedMeasure) = _weightedmeasure(ℓ + _logweight(b), b.base)
