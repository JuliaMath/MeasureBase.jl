export ProductMeasure

using MappedArrays
using MappedArrays: ReadonlyMultiMappedArray
using Base: @propagate_inbounds
import Base
using FillArrays

export AbstractProductMeasure

"""
    abstract type AbstractProductMeasure <: AbstractMeasure

Supertype of product measures of independent marginals, see
[`marginals`](@ref).
"""
abstract type AbstractProductMeasure <: AbstractMeasure end

function Pretty.tile(μ::AbstractProductMeasure)
    result = Pretty.literal("ProductMeasure(")
    result *= Pretty.tile(marginals(μ))
    result *= Pretty.literal(")")
end

function massof(m::AbstractProductMeasure)
    ms = marginals(m)
    f = _mass_factor ∘ massof
    if ms isa AbstractArray && !_is_host_array(ms)
        # Device reductions need an explicit identity for a custom operator.
        T = Base.promote_op(f, eltype(ms))
        if isconcretetype(T) && T <: AbstractUnknownMass
            return isempty(ms) ? static(1.0) : T()
        end
        p = mapreduce(f, _mul_mass, ms; init = one(T))
    else
        p = mapreduce(f, _mul_mass, ms)
    end
    return _recover_mass(m, p)
end
@inline _mul_mass(a, b) = _mass_factor(a * b)
Base.reduce_empty(::typeof(_mul_mass), ::Type{T}) where {T} = one(T)
_sampling_logmass(m::AbstractProductMeasure) = sum(_sampling_logmass, marginals(m))
_normalizing_logmass(m::AbstractProductMeasure, mass) = _sampling_logmass(m)

export marginals

"""
    marginals(μ::AbstractProductMeasure)

The marginal measures of the product `μ`, an array, tuple or named tuple.
"""
function marginals end

function Base.:(==)(a::AbstractProductMeasure, b::AbstractProductMeasure)
    marginals(a) == marginals(b)
end
Base.isequal(a::AbstractProductMeasure, b::AbstractProductMeasure) = isequal(marginals(a), marginals(b))
Base.hash(a::AbstractProductMeasure, h::UInt) = hash(marginals(a), hash(:AbstractProductMeasure, h))
Base.length(μ::AbstractProductMeasure) = length(marginals(μ))
Base.size(μ::AbstractProductMeasure) = size(marginals(μ))

basemeasure(d::AbstractProductMeasure) = productmeasure(map(basemeasure, marginals(d)))

rand_impl(ctx::_DrawSource, d::AbstractProductMeasure) = _rand_map(Base.Fix1(_marginal_rand, ctx), marginals(d))

# Draws are eager, a lazily mapped array of marginal draws would draw anew
# on every access, and a mapped fill would repeat a single draw:
@inline _rand_map(f::F, mar) where {F} = _map(f, mar)
@inline _rand_map(f::F, mar::MappedArrays.ReadonlyMappedArray) where {F} = map(f, mar)
@inline function _rand_map(f::F, mar::FillArrays.AbstractFill) where {F}
    m = FillArrays.getindex_value(mar)
    map(_ -> f(m), CartesianIndices(mar))
end

@inline _marginal_rand(ctx::GenContext, m::AbstractMeasure) = rand_impl(ctx, m)
@inline _marginal_rand(ctx::GenContext, d) = convert_realtype(get_precision(ctx), rand(get_rng(ctx), d))
@inline _marginal_rand(s::_TypedDraw, m::AbstractMeasure) = _draw_component(s, m)
@inline _marginal_rand(s::_TypedDraw, d) = rand(s.rng, d)

for (head, func) in [(:logdensityof_impl, :logdensityof), (:logdensity_def, :logdensity_def)]
    @eval @inline function $head(d::AbstractProductMeasure, x)
        _check_marginal_count(marginals(d), x)
        mapreduce($func, _add_logdensities, marginals(d), x)
    end
end


# Variates of products are collections of marginal variates, with the same
# structure as the marginals:
@inline function _check_marginal_count(mar::AbstractArray, x::AbstractArray)
    size(mar) == size(x) || _throw_marginal_mismatch()
    return nothing
end
@inline _check_marginal_count(::AbstractArray, x) = _throw_marginal_mismatch()
# Tuple products also take vectors of marginal variates (numeric vectors
# are flat streams, see below):
@inline function _check_marginal_count(mar::Tuple, x::Union{Tuple,AbstractVector})
    length(mar) == length(x) || _throw_marginal_mismatch()
    return nothing
end
@inline _check_marginal_count(::Tuple, x) = _throw_marginal_mismatch()
@inline _check_marginal_count(mar, x) = nothing

@noinline _throw_marginal_mismatch() =
    throw(ArgumentError("Variate doesn't match the structure of the marginals of a product measure"))

"""
    ProductMeasure(marginals)

The product of the measures in `marginals`, an array, tuple or named tuple
of measures. Its variates have the structure of `marginals`. Construct
products with [`productmeasure`](@ref).
"""
struct ProductMeasure{M} <: AbstractProductMeasure
    marginals::M
end

function basemeasure(d::ProductMeasure{<:NamedTuple{names}}) where {names}
    productmeasure(NamedTuple{names}(map(basemeasure, values(marginals(d)))))
end

# Each base step advances all the factors together.
@inline function _same_type_base_depth(μ::ProductMeasure, b)
    ms = marginals(μ)
    isequal(ms, marginals(b)) && return static(0)
    maximum(basemeasure_depth, ms; init = static(0))
end

proxy(μ::ProductMeasure{<:FillArrays.Fill}) =
    powermeasure(_fill_value(marginals(μ)), _fill_axes(marginals(μ)))

# Array products with fused kernels draw their variates in one batch (also
# on devices):
function rand_impl(ctx::GenContext, d::ProductMeasure{<:AbstractArray{M}}) where {M}
    _array_product_rand(ctx, d, _fused_marginals(M))
end
_array_product_rand(ctx::GenContext, d::ProductMeasure, ::Val{true}) = batched_rand_impl(ctx, d, ())
_array_product_rand(ctx::GenContext, d::ProductMeasure, ::Val{false}) = _rand_map(Base.Fix1(_marginal_rand, ctx), marginals(d))

# Batches of tuple and named tuple products are tuples resp. named tuples
# of marginal batches:
function batched_rand_impl(ctx::GenContext, μ::ProductMeasure{<:Union{Tuple,NamedTuple}}, sz::SizeLike)
    map(m -> batched_rand_impl(ctx, m, sz), marginals(μ))
end

# Numeric batches of tuple and named tuple products are batches of flat
# streams (for scalar marginals, of the marginal variates in order). Fixed
# stream lengths split the batch into marginal batches, others are
# consumed stream by stream:
for (bhead, head) in [(:batched_logdensityof_impl, :logdensityof_impl), (:batched_logdensity_def, :logdensity_def)]
    @eval @inline function $bhead(μ::ProductMeasure{<:Union{Tuple,NamedTuple}}, X::AbstractArray{<:Number})
        _tuple_product_stream_kernel($head, μ, X, fixed_stream_size(μ))
    end
end
function _tuple_product_stream_kernel(f::F, μ, X::AbstractArray, fixed::True) where {F}
    _check_stream_length(μ, X, fixed)
    _batched_kernel(f, μ, _stream_batch(μ, X))
end
_tuple_product_stream_kernel(f::F, μ, X::AbstractArray, ::False) where {F} = _streamwise_ld(f, μ, X)

@inline _check_stream_length(μ, X::AbstractArray, ::True) = size(X, 1) == _fixed_stream_length(μ) || _throw_size_mismatch()
@inline _check_stream_length(μ, ::AbstractArray, ::False) = nothing

# Batches of tuple and named tuple variates are tuples resp. named tuples
# of batches, the marginal densities add up lazily:
for (bhead, head) in [(:batched_logdensityof_impl, :logdensityof_impl), (:batched_logdensity_def, :logdensity_def)]
    @eval @inline function $bhead(μ::ProductMeasure{<:NTuple{N,Any}}, X::NTuple{N,Any}) where {N}
        _lazy_sum(map((m, Xi) -> _product_field_logd($head, m, Xi), marginals(μ), X))
    end
    @eval @inline function $bhead(μ::ProductMeasure{<:NamedTuple{names}}, X::NamedTuple{names}) where {names}
        _lazy_sum(map((m, Xi) -> _product_field_logd($head, m, Xi), values(marginals(μ)), values(X)))
    end
    @eval $bhead(::ProductMeasure{<:Union{Tuple,NamedTuple}}, ::Union{Tuple,NamedTuple}) = _throw_marginal_mismatch()
end
@inline _product_field_logd(f::F, m, X) where {F} = _checked_batched_kernel(f, m, X)
# The marginal batches must have the same batch size, a singleton batch
# would broadcast:
@inline function _lazy_sum(ℓs::Tuple)
    all(ℓ -> size(ℓ) == size(first(ℓs)), ℓs) || _throw_marginal_mismatch()
    reduce(_lazy_add, ℓs)
end

# Relative densities between products evaluate marginal-wise. Support
# checks happen at the logdensity_rel level for the whole products, so the
# unsafe marginal evaluation suffices here:
@inline function _relative_support(μ::ProductMeasure{<:Tuple}, x)
    xs = _product_variate(μ, x)
    _check_marginal_count(marginals(μ), xs)
    reduce(&, map(_relative_support, marginals(μ), xs); init = true)
end
@inline _relative_support(μ::ProductMeasure{<:NamedTuple}, x) = reduce(
    &,
    map(_relative_support, values(marginals(μ)), _named_values(μ, x));
    init = true,
)
@inline function _root_insupport(μ::ProductMeasure{<:Tuple}, x)
    xs = _product_variate(μ, x)
    _check_marginal_count(marginals(μ), xs)
    reduce(&, map(_root_insupport, marginals(μ), xs); init = true)
end
@inline _root_insupport(μ::ProductMeasure{<:NamedTuple}, x) =
    reduce(&, map(_root_insupport, values(marginals(μ)), _named_values(μ, x)); init = true)
@inline _relative_support(μ::ProductMeasure{<:AbstractArray}, x::AbstractArray) =
    all(broadcast(_relative_support, marginals(μ), x))
@inline function _relative_support(μ::ProductMeasure{<:AbstractArray{M}}, x::AbstractArray{<:Number}) where {M}
    k = _static_ndims_of(stream_ndims(M))
    _check_product_arg(marginals(μ), x, k)
    all(broadcast(_relative_support, marginals(μ), _marginal_variates(x, k)))
end

@inline logdensity_def(μ::ProductMeasure, ν::ProductMeasure, x) =
    logdensity_rel_def(μ, ν, x)
@inline function logdensity_rel_def(μ::ProductMeasure, ν::ProductMeasure, x)
    mapreduce(unsafe_logdensity_rel, +, marginals(μ), marginals(ν), x)
end
@inline function logdensity_rel_def(μ::ProductMeasure{<:AbstractArray{M}}, ν::ProductMeasure{<:AbstractArray}, x::AbstractArray{<:Number}) where {M}
    mapreduce(unsafe_logdensity_rel, +, marginals(μ), marginals(ν), _marginal_variates(x, _static_ndims_of(stream_ndims(M))))
end

# The marginal variates of flat variates of array products, sliced by the
# stream rank of the marginals:
@inline _marginal_variates(x::AbstractArray, ::StaticInteger{K}) where {K} = sliced(x, Val(K))
@inline _marginal_variates(x::AbstractArray, ::Union{StaticInteger{0},NoMSpaceElementSize}) = x

# For tuples, `mapreduce` has trouble with type inference:
@inline function logdensity_rel_def(
    μ::ProductMeasure{<:Tuple},
    ν::ProductMeasure{<:Tuple},
    x,
)
    xs, z = _product_variate(μ, x), zero(_logd_numtype(x))
    sum(map(unsafe_logdensity_rel, marginals(μ), marginals(ν), xs); init = z)
end

# Products of root measures are roots of the common kind of their marginals
# (see `_root_kind`), other roots if the kinds differ. Their densities
# relative to Lebesgue measure add up over the marginals:
@inline _root_kind(μ::ProductMeasure) = _common_root_kind(values(marginals(μ)))
@inline _common_root_kind(mar) =
    isempty(mar) ? _AtomicRoot() : mapreduce(_root_kind, _join_root_kinds, mar)
@inline function _common_root_kind(mar::AbstractArray)
    isempty(mar) && return _AtomicRoot()
    K = Core.Compiler.return_type(_root_kind, Tuple{eltype(mar)})
    Base.issingletontype(K) && return instance(K)
    if !_is_host_array(mar)
        has_a = _any_component((r, _) -> _root_kind(r) isa _AtomicRoot, mar, false)
        has_c = _any_component((r, _) -> _root_kind(r) isa _ContinuousRoot, mar, false)
        has_o = _any_component((r, _) -> _root_kind(r) isa _OtherRoot, mar, false)
        return has_o || (has_a && has_c) ? _OtherRoot() :
            has_c ? _ContinuousRoot() : _AtomicRoot()
    end
    mapreduce(_root_kind, _join_root_kinds, mar)
end
@inline _join_root_kinds(a::K, ::K) where {K} = a
@inline _join_root_kinds(::Any, ::Any) = _OtherRoot()
@inline _lebesgue_logd(μ::ProductMeasure{<:Tuple}, x) =
    sum(
        map(_lebesgue_logd, marginals(μ), _product_variate(μ, x));
        init = zero(_logd_numtype(x)),
    )
@inline _lebesgue_logd(μ::ProductMeasure{<:NamedTuple}, x) =
    sum(
        map(_lebesgue_logd, values(marginals(μ)), _named_values(μ, x));
        init = zero(_logd_numtype(x)),
    )
_lebesgue_logd(μ::ProductMeasure, x) = sum(map(_lebesgue_logd, marginals(μ), x); init = zero(_logd_numtype(x)))

# Tuple products of scalar unit Lebesgue and counting measures carry the
# bitmask of their atomic coordinates:
@inline _ref_descriptor(::Type{ProductMeasure{Union{}}}) = _UnknownRef()
@inline _ref_descriptor(::Type{<:ProductMeasure{T}}) where {T<:Tuple} =
    _tuple_product_ref(T, Val(nothing))
@inline _ref_descriptor(
    ::Type{<:ProductMeasure{NamedTuple{names,T}}},
) where {names,T<:Tuple} = _tuple_product_ref(T, Val(names))
@inline _ref_descriptor(::Type{<:ProductMeasure{A}}) where {A<:AbstractArray} =
    _array_product_type_ref(A)
@generated function _array_product_type_ref(::Type{A}) where {A<:AbstractArray}
    (A === Union{} || A isa Union) && return :(_UnknownRef())
    S = A
    while S !== Any
        u = Base.unwrap_unionall(S)
        if u isa DataType && u.name === Base.unwrap_unionall(AbstractArray).name
            M, P = u.parameters[1], u.parameters[2]
            if !Base.has_free_typevars(M) && P isa Int
                return :(_array_product_ref(_type_ref_summary($M), Val($P)))
            end
            return :(_UnknownRef())
        end
        S = supertype(S)
    end
    return :(_UnknownRef())
end
@inline _array_product_ref(::Any, ::Val) = _UnknownRef()
@inline _array_product_ref(::_UnitLebesgueRef{K,true}, ::Val{P}) where {K,P} =
    _UnitLebesgueRef{K + P,false}()
@inline _array_product_ref(::_UnitCountingRef{K}, ::Val{P}) where {K,P} =
    _UnitCountingRef{K + P}()

@generated function _tuple_product_ref(::Type{T}, ::Val{names}) where {T<:Tuple,names}
    T isa DataType || return :(_UnknownRef())
    params = T.parameters
    D = length(params)
    (1 <= D <= 63 && !any(Base.isvarargtype, params)) || return :(_UnknownRef())
    qs = map(P -> :(_type_ref_summary($P)), params)
    Expr(
        :block,
        Expr(:meta, :inline),
        :(
            _product_ref_from_mask(
                Val($D),
                Val($(QuoteNode(names))),
                _product_stratum_mask(Val(UInt64(0)), Val(UInt64(1)), $(qs...)),
            )
        ),
    )
end

@inline _product_stratum_mask(::Val{M}, ::Val) where {M} = Val(M)
@inline _product_stratum_mask(
    ::Val{M},
    ::Val{B},
    ::_UnitLebesgueRef{0,true},
    rest...,
) where {M,B} = _product_stratum_mask(Val(M), Val(B << 1), rest...)
@inline _product_stratum_mask(
    ::Val{M},
    ::Val{B},
    ::_UnitCountingRef{0},
    rest...,
) where {M,B} = _product_stratum_mask(Val(M | B), Val(B << 1), rest...)
@inline _product_stratum_mask(::Val, ::Val, ::Any, rest...) = nothing

@inline _product_ref_from_mask(::Val{D}, ::Val{names}, ::Val{M}) where {D,names,M} =
    _ProductStratumRef{D,names,M}()
@inline _product_ref_from_mask(::Val, ::Val, ::Nothing) = _UnknownRef()

# Named tuple products pair their marginals by name:
@inline function logdensity_rel_def(
    μ::ProductMeasure{<:NamedTuple{names}},
    ν::ProductMeasure{<:NamedTuple{names}},
    x,
) where {names}
    vals = _named_values(μ, x)
    mar_μ, mar_ν = values(marginals(μ)), values(marginals(ν))
    sum(map(unsafe_logdensity_rel, mar_μ, mar_ν, vals); init = zero(_logd_numtype(x)))
end
@inline logdensity_rel_def(::ProductMeasure{<:NamedTuple}, ::ProductMeasure{<:NamedTuple}, ::Any) = _throw_marginal_mismatch()

# Point masses on tuples and named tuples are products of scalar point masses:
@inline _dirac_to_marginal_rel(a, m, xi) = unsafe_logdensity_rel(Dirac(a), m, xi)
@inline _marginal_to_dirac_rel(m, a, xi) = unsafe_logdensity_rel(m, Dirac(a), xi)

@inline function logdensity_rel_def(
    μ::Dirac{<:NTuple{N,Any}},
    ν::ProductMeasure{<:NTuple{N,Any}},
    x,
) where {N}
    xs, z = _product_variate(ν, x), zero(_logd_numtype(x))
    sum(map(_dirac_to_marginal_rel, μ.x, marginals(ν), xs); init = z)
end
@inline function logdensity_rel_def(
    μ::ProductMeasure{<:NTuple{N,Any}},
    ν::Dirac{<:NTuple{N,Any}},
    x,
) where {N}
    xs, z = _product_variate(μ, x), zero(_logd_numtype(x))
    sum(map(_marginal_to_dirac_rel, marginals(μ), ν.x, xs); init = z)
end
@inline function logdensity_rel_def(
    μ::Dirac{<:NamedTuple{names}},
    ν::ProductMeasure{<:NamedTuple{names}},
    x,
) where {names}
    vals, mar, z = _named_values(ν, x), values(marginals(ν)), zero(_logd_numtype(x))
    sum(map(_dirac_to_marginal_rel, values(μ.x), mar, vals); init = z)
end
@inline function logdensity_rel_def(
    μ::ProductMeasure{<:NamedTuple{names}},
    ν::Dirac{<:NamedTuple{names}},
    x,
) where {names}
    vals, mar, z = _named_values(μ, x), values(marginals(μ)), zero(_logd_numtype(x))
    sum(map(_marginal_to_dirac_rel, mar, values(ν.x), vals); init = z)
end

_mspace_names(μ::ProductMeasure{<:NamedTuple{names}}) where {names} = names

# Local measures of products are products of the local measures of the
# marginals (e.g. of binds), see also binds:
localmeasure(μ::ProductMeasure{<:Tuple}, x::Tuple) = ProductMeasure(map(localmeasure, marginals(μ), x))
localmeasure(μ::ProductMeasure{<:Tuple}, x::AbstractVector{<:Number}) = localmeasure(μ, _product_variate(μ, x))
function localmeasure(μ::ProductMeasure{<:NamedTuple{names}}, x) where {names}
    ProductMeasure(NamedTuple{names}(map(localmeasure, values(marginals(μ)), _named_values(μ, x))))
end

function Pretty.tile(d::ProductMeasure{T}) where {T<:Tuple}
    Pretty.list_layout(Pretty.tile.([marginals(d)...]), sep = " ⊗ ")
end

@eval @generated function _product_gen_impl(
    ::Val{func},
    d::ProductMeasure{NamedTuple{N,T}},
    x,
) where {func,N,T}
    isempty(N) && return :(zero(_logd_numtype(x)))
    k1 = QuoteNode(first(N))
    q = quote
        m = marginals(d)
        ℓ = $func(getproperty(m, $k1), getproperty(x, $k1))
    end
    for k in Base.tail(N)
        k = QuoteNode(k)
        qk = :(ℓ = _add_logdensities(ℓ, $func(getproperty(m, $k), getproperty(x, $k))))
        push!(q.args, qk)
    end

    return q
end

for (head, func) in [(:logdensityof_impl, :logdensityof), (:logdensity_def, :logdensity_def)]
    @eval @inline $head(d::ProductMeasure{T}, x) where {T<:Tuple} = _marginalwise_ld($func, d, x)

    @eval function $head(d::ProductMeasure{NamedTuple{N,T}}, x) where {N,T}
        _product_gen_impl(Val($func), d, _named_variate(d, x))
    end

    # Numeric vectors are single streams:
    @eval @inline function $head(d::ProductMeasure{T}, x::AbstractVector{<:Number}) where {T<:Tuple}
        _stream_point_ld($head, $func, d, x, fixed_stream_size(d))
    end
    @eval @inline function $head(d::ProductMeasure{NamedTuple{N,T}}, x::AbstractVector{<:Number}) where {N,T}
        _stream_point_ld($head, $func, d, x, fixed_stream_size(d))
    end
end

# Variates of named tuple products have the names of the marginals in the
# same order. Other property containers (e.g. shaped views of flat
# vectors) are accepted if their property names match:
@inline _named_variate(::ProductMeasure{<:NamedTuple{names}}, x::NamedTuple{names}) where {names} = x
@inline _named_variate(::ProductMeasure{<:NamedTuple{names}}, ::NamedTuple) where {names} = _throw_marginal_mismatch()
@inline function _named_variate(::ProductMeasure{<:NamedTuple{names}}, x) where {names}
    propertynames(x) == names || _throw_marginal_mismatch()
    return x
end

@inline _named_values(::ProductMeasure{<:NamedTuple{names}}, x::NamedTuple{names}) where {names} = values(x)
@inline _named_values(d::ProductMeasure{<:NamedTuple{names}}, x::AbstractVector{<:Number}) where {names} = values(_product_variate(d, x))
@inline _named_values(d::ProductMeasure{<:NamedTuple{names}}, x) where {names} = map(Base.Fix1(getproperty, _named_variate(d, x)), names)

# For tuples, `mapreduce` has trouble with type inference
@inline function _marginalwise_ld(func::F, d::ProductMeasure{<:Tuple}, x) where {F}
    _check_marginal_count(marginals(d), x)
    isempty(marginals(d)) && return zero(_logd_numtype(x))
    reduce(_add_logdensities, map(func, marginals(d), x))
end

@inline function _stream_point_ld(head::F, ::Any, d, x::AbstractVector, fixed::True) where {F}
    _point_result(_materialize(_tuple_product_stream_kernel(head, d, x, fixed)), d)
end
# Without a fixed stream length, numeric vectors of tuple products are
# vectors of scalar marginal variates:
@inline _stream_point_ld(::Any, func::F, d::ProductMeasure{<:Tuple}, x::AbstractVector, ::False) where {F} = _marginalwise_ld(func, d, x)
@inline _stream_point_ld(::Any, ::Any, ::ProductMeasure, ::AbstractVector, ::False) = _throw_marginal_mismatch()

function basemeasure(μ::ProductMeasure{Base.Generator{I,F}}) where {I,F}
    mar = marginals(μ)
    T = Core.Compiler.return_type(mar.f, Tuple{eltype(mar.iter)})
    B = Core.Compiler.return_type(basemeasure, Tuple{T})
    _basemeasure(μ, B, static(Base.issingletontype(B)))
end

function basemeasure(μ::ProductMeasure{A}) where {T,A<:AbstractMappedArray{T}}
    B = Core.Compiler.return_type(basemeasure, Tuple{T})
    _basemeasure(μ, B, static(Base.issingletontype(B)))
end

function _basemeasure(μ::ProductMeasure, ::Type{B}, ::True) where {B}
    return instance(B)^axes(marginals(μ))
end

function _basemeasure(
    μ::ProductMeasure{A},
    ::Type{B},
    ::False,
) where {T,A<:AbstractMappedArray{T},B}
    mar = marginals(μ)
    productmeasure(mappedarray(basemeasure, mar))
end

"""
    MeasureBase.basekernel(f)

For a function `f` that returns a measure, return the function that returns
the base measure instead, satisfying `basekernel(f)(p) == basemeasure(f(p))`.
"""
function basekernel end

basekernel(f) = basemeasure ∘ f
basekernel(f::Returns) = Returns(basemeasure(f.value))

function _basemeasure(
    μ::ProductMeasure{Base.Generator{I,F}},
    ::Type{B},
    ::False,
) where {I,F,B}
    mar = marginals(μ)
    productmeasure(Base.Generator(basekernel(mar.f), mar.iter))
end

marginals(μ::ProductMeasure) = μ.marginals

_normalized_sampling_base(μ::ProductMeasure) = ProductMeasure(map(normalize, marginals(μ)))
@inline _unweighted(μ::ProductMeasure{<:Union{Tuple,NamedTuple}}) = productmeasure(map(_unweighted, marginals(μ)))

@inline mspace_elsize(μ::ProductMeasure{<:AbstractArray}) = maybestatic_size(marginals(μ))

@inline function mspace_flatsize(μ::ProductMeasure{<:AbstractArray{M}}) where {M}
    _cat_sizes(_marginal_flatsize(M), maybestatic_size(marginals(μ)))
end

@inline _marginal_flatsize(::Type{M}) where {M} = _adignore_call(() -> mspace_flatsize(M))

@inline function mspace_ndims(::Type{<:ProductMeasure{<:AbstractArray{M,N}}}) where {M,N}
    _add_ndims(mspace_ndims(M), N)
end
@inline function stream_ndims(::Type{<:ProductMeasure{<:AbstractArray{M,N}}}) where {M,N}
    _add_ndims(stream_ndims(M), N)
end
# Numeric batches of tuple products are batches of flat streams:
@inline function stream_ndims(::Type{MU}) where {MU<:ProductMeasure{<:Union{Tuple,NamedTuple}}}
    _flat_stream_ndims(fixed_stream_size(MU), MU)
end
@inline _flat_stream_ndims(::True, ::Type) = 1
@inline _flat_stream_ndims(::False, ::Type{MU}) where {MU} = NoMSpaceElementSize{MU}()
# Batches of streams consume array products in fused operations only where
# the flat variate size of the marginals is known from their type:
@inline function fixed_stream_size(::Type{<:ProductMeasure{<:AbstractArray{M}}}) where {M}
    _fixed_array_product_stream(fixed_stream_size(M), mspace_flatsize(M))
end
@inline _fixed_array_product_stream(::True, ::SizeLike) = static(true)
@inline _fixed_array_product_stream(::StaticBool, ::Any) = static(false)

# Single streams of array products whose marginals have no known flat
# variate size are consumed marginal by marginal:
function logdensityof_with_rest(μ::ProductMeasure{<:AbstractArray}, x::AbstractVector)
    _array_product_ld_with_rest(μ, x, mspace_flatsize(μ))
end
function _array_product_ld_with_rest(μ::ProductMeasure, x::AbstractVector, sz::SizeLike)
    a, x_rest = _consume_from_stream(x, sz)
    return _point_ld(logdensityof_impl, μ, a), a, x_rest
end
function _array_product_ld_with_rest(μ::ProductMeasure, x::AbstractVector, ::NoMSpaceElementSize)
    ℓ = zero(_logd_numtype(x))
    x_rest = x
    as = [begin
        ℓ_i, a_i, x_rest = logdensityof_with_rest(m, x_rest)
        ℓ = _add_logdensities(ℓ, ℓ_i)
        _stream_variate(m, a_i)
    end for m in marginals(μ)]
    return ℓ, as, x_rest
end

function transport_to_std_with_rest(::Type{S}, μ::ProductMeasure{<:AbstractArray}, x::AbstractVector) where {S<:StdMeasure}
    _array_product_to_std_with_rest(S, μ, x, mspace_flatsize(μ))
end
function _array_product_to_std_with_rest(::Type{S}, μ::ProductMeasure, x::AbstractVector, sz::SizeLike) where {S}
    a, x_rest = _consume_from_stream(x, sz)
    return _as_stdstream(transport_to_std(S, μ, a)), a, x_rest
end
function _array_product_to_std_with_rest(::Type{S}, μ::ProductMeasure, x::AbstractVector, ::NoMSpaceElementSize) where {S}
    x_rest = x
    zs_as = [begin
        z_i, a_i, x_rest = transport_to_std_with_rest(S, m, x_rest)
        (z_i, _stream_variate(m, a_i))
    end for m in marginals(μ)]
    z = isempty(zs_as) ? SVector{0,Bool}() : reduce(vcat, map(first, zs_as))
    return z, map(last, zs_as), x_rest
end

# Batched kernels over flat storage `(marginal variate dims..., product
# dims..., batch dims...)`. Marginals with scalar variates align with the
# leading dimensions of the batch, so one broadcast evaluates all marginal
# densities. Array variates use slices over the leading marginal dimensions.
for (bhead, head) in [(:batched_logdensityof_impl, :logdensityof_impl), (:batched_logdensity_def, :logdensity_def)]
    @eval @inline function $bhead(μ::ProductMeasure{<:AbstractArray{M}}, X::AbstractArray) where {M}
        _array_product_kernel($head, μ, X, _static_ndims_of(stream_ndims(M)))
    end
end

@inline function _array_product_kernel(f::F, μ::ProductMeasure, X::AbstractArray, ::StaticInteger{0}) where {F}
    mar = marginals(μ)
    _check_flatsize(X, maybestatic_size(mar))
    _sum_leading_logd(_marginal_broadcast(_DynamicPointLogd(f), mar, X), static(ndims(mar)); init = zero(_logd_numtype(X)))
end
@inline function _array_product_kernel(f::F, μ::ProductMeasure, X::AbstractArray, ::StaticInteger{K}) where {F,K}
    _marginal_slices_ld(f, marginals(μ), X, Val(K), Val(ndims(X) - K - ndims(marginals(μ))))
end
@noinline function _array_product_kernel(::F, μ::ProductMeasure{<:AbstractArray{M}}, ::AbstractArray, ::NoMSpaceElementSize) where {F,M}
    throw(ArgumentError("Batched density evaluation of products over arrays of marginals of type $(nameof(M)) requires MeasureBase.mspace_ndims to be declared for that type"))
end

struct _DynamicPointLogd{F} <: Function
    f::F
end
@inline (k::_DynamicPointLogd)(m, x) = _dynamic_logd(k.f(m, x), x)

# The marginal densities are summed without mutation, so that automatic
# differentiation works and the element type follows the densities:
function _marginal_slices_ld(f::F, mar::AbstractArray{<:Any,N}, A::AbstractArray, ::Val{K}, ::Val{B}) where {F,N,K,B}
    if ndims(A) != K + N + B || ntuple(i -> size(A, K + i), Val(N)) != size(mar)
        _throw_size_mismatch()
    end
    sz = _marginal_flatsize(eltype(mar))
    if B > 0 && sz isa SizeLike && !isempty(A) && _is_host_array(A) && _is_host_array(mar)
        points = sliced(A, Val(K))
        _check_flatsize(A, sz)
        kernel = _marginal_point_kernel(f, eltype(A), sz)
        # Reduce the lazy pointwise broadcast directly into the output batch.
        style = Broadcast.DefaultArrayStyle{N + B}()
        ℓ = Broadcast.instantiate(Broadcast.broadcasted(style, kernel, mar, points))
        return _sum_leading_logd(ℓ, static(N); init = zero(_logd_numtype(A)))
    end
    lead = ntuple(_ -> Colon(), Val(K))
    trail = ntuple(_ -> Colon(), Val(B))
    isempty(mar) && return _zero_logd(A, ntuple(i -> size(A, K + N + i), Val(B)))
    mapreduce(i -> _materialize(_checked_batched_kernel(f, mar[i], view(A, lead..., Tuple(i)..., trail...))), Broadcast.BroadcastFunction(_add_logdensities), CartesianIndices(mar))
end

_marginal_point_kernel(f, T, sz) = _PointLogd(f, nothing)
function _marginal_point_kernel(f::F, ::Type{T}, sz::StaticSizeLike) where {F,T}
    n = Int(size2length(sz))
    0 < n <= 16 || return _PointLogd(f, nothing)
    S = staticarray_type(T, canonical_size(sz))
    return _static_marginal_kernel(f, S, Val(n))
end

@inline function _static_marginal_kernel(f::F, ::Type{S}, ::Val{N}) where {F,S,N}
    return (m, x) -> _point_ld(f, m, S(ntuple(i -> x[firstindex(x) + i - 1], Val(N))...))
end

@inline _zero_logd(A::AbstractArray, ::Tuple{}) = zero(_logd_numtype(A))
@inline _zero_logd(A::AbstractArray, dims::Tuple) = fill!(similar(A, _logd_numtype(A), dims), 0)

# Point densities of array products at numeric variates go through the
# batched kernel where the variate rank of the marginals is known,
# marginal by marginal otherwise:
@inline _point_ld(f::F, μ::AbstractProductMeasure, x::AbstractArray{<:Number}) where {F} = f(μ, x)
@inline function logdensityof_impl(μ::ProductMeasure{<:AbstractArray{M}}, x::AbstractArray{<:Number}) where {M}
    _array_product_ld(logdensityof_impl, μ, x, stream_ndims(M))
end
@inline function logdensity_def(μ::ProductMeasure{<:AbstractArray{M}}, x::AbstractArray{<:Number}) where {M}
    _array_product_ld(logdensity_def, μ, x, stream_ndims(M))
end
@inline function _array_product_ld(f::F, μ::ProductMeasure, x::AbstractArray, ::Integer) where {F}
    _point_result(_materialize(_batched_kernel(f, μ, x)), μ)
end
@inline function _array_product_ld(f::F, μ::ProductMeasure, x::AbstractArray, ::NoMSpaceElementSize) where {F}
    _array_product_ld_nested(f, μ, x)
end
@inline function _array_product_ld_nested(f::F, μ::ProductMeasure, x::AbstractArray) where {F}
    _check_marginal_count(marginals(μ), x)
    mapreduce(_PointLogd(f, nothing), _add_logdensities, marginals(μ), x)
end
@inline (k::_PointLogd{F,Nothing})(m, x) where {F} = _point_ld(k.f, m, x)

# TODO: Better `map` support in MappedArrays
# `F` keeps the mapped function specialized, it would be passed on
# unspecialized otherwise and its results boxed:
_map(f::F, args...) where {F} = map(f, args...)
# `map` over a named tuple splats its values and boxes the results,
# mapping over the values themselves doesn't:
@inline _map(f::F, nt::NamedTuple{names}) where {F,names} = NamedTuple{names}(map(f, values(nt)))
_map(f::F, x::MappedArrays.ReadonlyMappedArray) where {F} = mappedarray(fchain((x.f, f)), x.data)
# `map` over a struct array builds struct arrays of the results, variates
# of the marginals are wanted as plain arrays:
_map(f::F, x::StructArray) where {F} = [f(m) for m in x]

function testvalue(::Type{T}, d::AbstractProductMeasure) where {T}
    _map(m -> testvalue(T, m), marginals(d))
end


@inline function insupportof(d::AbstractProductMeasure, x::AbstractArray)
    _all_insupport(broadcast(_insupport_bool ∘ insupportof, marginals(d), x))
end
@inline insupportof(d::ProductMeasure{<:Tuple}, x::AbstractVector{<:Number}) = insupportof(d, _product_variate(d, x))

# Flat variates of array products pair the marginals with their variate
# slices:
@inline function insupportof(d::ProductMeasure{<:AbstractArray{M}}, x::AbstractArray{<:Number}) where {M}
    k = _static_ndims_of(stream_ndims(M))
    _check_product_arg(marginals(d), x, k)
    _all_insupport(broadcast(_insupport_bool ∘ insupportof, marginals(d), _marginal_variates(x, k)))
end

@inline function insupportof(d::AbstractProductMeasure, x)
    mapreduce(insupportof, _insupport_and, marginals(d), x; init = true)
end
@inline function insupportof(d::ProductMeasure{<:Tuple}, x::Tuple)
    _check_marginal_count(marginals(d), x)
    reduce(_insupport_and, map(insupportof, marginals(d), x); init = true)
end
@inline insupportof(d::ProductMeasure{<:NamedTuple}, x) = _named_insupport(d, x)
@inline insupportof(d::ProductMeasure{<:NamedTuple}, x::AbstractArray) = _named_insupport(d, x)
@inline _named_insupport(d, x) = reduce(
    _insupport_and,
    map(insupportof, values(marginals(d)), _named_values(d, x));
    init = true,
)

@inline _all_insupport(A::AbstractArray{<:NoFastInsupport{T}}) where {T} = NoFastInsupport{T}()
@inline _all_insupport(A::AbstractArray) = all(A)

getdof(d::AbstractProductMeasure) = _sum_dofs(getdof, marginals(d))
fast_dof(d::AbstractProductMeasure) = _sum_fast_dofs(marginals(d), d)

# Sums over static DOFs of tuples fold at compile time, arrays of marginals
# are summed dynamically (also on GPU arrays):
@inline _sum_dofs(f, mar) = sum(f, mar)
@inline _sum_dofs(f, mar::AbstractArray{M}) where {M} = _sum_dofs(f, mar, _unit_dof(M))
@inline _sum_dofs(f, mar::AbstractArray, ::True) = length(mar)
@inline _sum_dofs(f, mar::AbstractArray, ::False) = mapreduce(_dynamic_dof ∘ f, +, mar; init = 0)

# Summing over a dynamic number of marginals is not constant time:
@inline _sum_fast_dofs(mar, ::Any) = _sum_dofs(fast_dof, mar)
@inline _sum_fast_dofs(mar::AbstractArray{M}, d) where {M} = _sum_fast_dofs(mar, d, _unit_dof(M))
@inline _sum_fast_dofs(mar::AbstractArray, ::Any, ::True) = length(mar)
@inline _sum_fast_dofs(::AbstractArray, d, ::False) = NoFastDOF{typeof(d)}()
@inline _sum_fast_dofs(mar::StaticArray, ::Any, ::False) = _sum_dofs(fast_dof, mar)

# Marginals with scalar variates and a standard transport have one degree
# of freedom each, so their total needs no reduction over the marginals
# (which may live on a device):
@inline function _unit_dof(::Type{M}) where {M}
    static(mspace_ndims(M) === 0 && preferred_stdmeasure(M) isa Type{<:StdMeasure})
end
@inline _sum_dofs(f, mar::StaticArray) = mapreduce(f, +, mar; init = static(0))
@inline _dynamic_dof(n::IntegerLike) = dynamic(n)
@inline _dynamic_dof(nodof::AbstractNoDOF) = nodof

function checked_arg(μ::ProductMeasure{<:NTuple{N,Any}}, x::NTuple{N,Any}) where {N}
    map(checked_arg, marginals(μ), x)
end

# Variates of array products are arrays of marginal variates or, for
# marginals with array variates of declared rank, their flat storage:
@propagate_inbounds function checked_arg(μ::ProductMeasure{<:AbstractArray{M}}, x::AbstractArray) where {M}
    @boundscheck _check_product_arg(marginals(μ), x, _static_ndims_of(stream_ndims(M)))
    return x
end

@inline function _check_product_arg(mar, x::AbstractArray, ::Any)
    _check_marginal_count(mar, x)
    foreach(checked_arg, mar, x)
    return nothing
end
@inline function _check_product_arg(mar::AbstractArray{<:Any,N}, x::AbstractArray{<:Number}, ::StaticInteger{0}) where {N}
    _check_marginal_count(mar, x)
end
@inline function _check_product_arg(mar::AbstractArray{<:Any,N}, x::AbstractArray{<:Number}, ::StaticInteger{K}) where {N,K}
    if ndims(x) != K + N || ntuple(i -> size(x, K + i), Val(N)) != size(mar)
        _throw_marginal_mismatch()
    end
    return nothing
end
@inline _check_product_arg(mar, x::AbstractArray{<:Number}, ::NoMSpaceElementSize) = _check_marginal_count(mar, x)


function checked_arg(
    μ::ProductMeasure{<:NamedTuple{names}},
    x::NamedTuple{names},
) where {names}
    NamedTuple{names}(map(checked_arg, values(marginals(μ)), values(x)))
end
checked_arg(::ProductMeasure{<:NamedTuple}, ::NamedTuple) = _throw_marginal_mismatch()


# Transport marginal by marginal, the standard variates of the marginals
# are concatenated in order. Batches of tuple and named tuple variates are
# tuples resp. named tuples of batches.

function transport_to_std(::Type{S}, μ::ProductMeasure{<:Tuple}, x::Tuple) where {S<:StdMeasure}
    _flatten_to_rv(map((m, xi) -> _marginal_stdstream(S, m, xi), marginals(μ), x))
end

@inline _marginal_stdstream(S, m, x) = _as_stdstream(transport_to_std(S, m, x))

function transport_to_std(::Type{S}, μ::ProductMeasure{<:NamedTuple{names}}, x::NamedTuple{names}) where {S<:StdMeasure,names}
    transport_to_std(S, productmeasure(values(marginals(μ))), values(x))
end

function batched_transport_to_std(::Type{S}, μ::ProductMeasure{<:Tuple}, X::Tuple) where {S<:StdMeasure}
    _vcat_std(map((m, Xi) -> batched_transport_to_std(S, m, Xi), marginals(μ), X))
end

function batched_transport_to_std(::Type{S}, μ::ProductMeasure{<:NamedTuple{names}}, X::NamedTuple{names}) where {S<:StdMeasure,names}
    batched_transport_to_std(S, productmeasure(values(marginals(μ))), values(X))
end

# Numeric variates and batches are flat streams:
function batched_transport_to_std(::Type{S}, μ::ProductMeasure{<:Union{Tuple,NamedTuple}}, X::AbstractArray{<:Number}) where {S<:StdMeasure}
    _check_stream_length(μ, X, fixed_stream_size(μ))
    Z, X_rest = batched_transport_to_std_with_rest(S, μ, X, ())
    size(X_rest, 1) == 0 || _throw_stream_too_long()
    return Z
end
function transport_to_std(::Type{S}, μ::ProductMeasure{<:Union{Tuple,NamedTuple}}, x::AbstractVector{<:Number}) where {S<:StdMeasure}
    batched_transport_to_std(S, μ, x)
end

@inline _vcat_std(Zs::Tuple) = vcat(Zs...)
@inline _vcat_std(::Tuple{}) = SVector{0,Bool}()

function transport_from_std(::Type{S}, μ::ProductMeasure{<:Union{Tuple,NamedTuple}}, z::AbstractVector) where {S<:StdMeasure}
    x, z_rest = transport_from_std_with_rest(S, μ, z)
    isempty(z_rest) || _throw_std_length_mismatch()
    return x
end

# Streams of tuple product variates are consumed marginal by marginal, the
# consumed variate is the tuple of the marginal variates:
function transport_to_std_with_rest(::Type{S}, μ::ProductMeasure{<:Tuple}, x::AbstractVector) where {S<:StdMeasure}
    _marginals_point_to_std_with_rest(S, marginals(μ), x)
end
function transport_to_std_with_rest(::Type{S}, μ::ProductMeasure{<:NamedTuple{names}}, x::AbstractVector) where {S<:StdMeasure,names}
    z, xs, x_rest = _marginals_point_to_std_with_rest(S, values(marginals(μ)), x)
    return z, NamedTuple{names}(xs), x_rest
end

function _marginals_point_to_std_with_rest(::Type{S}, ms::Tuple{Any}, x::AbstractVector) where {S}
    z, a, x_rest = transport_to_std_with_rest(S, only(ms), x)
    return z, (_stream_variate(only(ms), a),), x_rest
end
function _marginals_point_to_std_with_rest(::Type{S}, ms::Tuple, x::AbstractVector) where {S}
    z1, a1, x2 = transport_to_std_with_rest(S, first(ms), x)
    z_rest, as, x_rest = _marginals_point_to_std_with_rest(S, Base.tail(ms), x2)
    return vcat(z1, z_rest), (_stream_variate(first(ms), a1), as...), x_rest
end

function logdensityof_with_rest(μ::ProductMeasure{<:Tuple}, x::AbstractVector)
    _marginals_point_ld_with_rest(marginals(μ), x)
end
function logdensityof_with_rest(μ::ProductMeasure{<:NamedTuple{names}}, x::AbstractVector) where {names}
    ℓ, xs, x_rest = _marginals_point_ld_with_rest(values(marginals(μ)), x)
    return ℓ, NamedTuple{names}(xs), x_rest
end

function _marginals_point_ld_with_rest(ms::Tuple{Any}, x::AbstractVector)
    ℓ, a, x_rest = logdensityof_with_rest(only(ms), x)
    return ℓ, (_stream_variate(only(ms), a),), x_rest
end
function _marginals_point_ld_with_rest(ms::Tuple, x::AbstractVector)
    ℓ1, a1, x2 = logdensityof_with_rest(first(ms), x)
    ℓ_rest, as, x_rest = _marginals_point_ld_with_rest(Base.tail(ms), x2)
    return _add_logdensities(ℓ1, ℓ_rest), (_stream_variate(first(ms), a1), as...), x_rest
end

# The variate of a measure in the layout its `rand` and `transport_from_std`
# produce, from the variate content consumed from a stream (binds hand it
# to their kernel):
@inline _stream_variate(μ, a) = a

# A batch of streams `(stream length, batch dims...)` as the flat batch of
# variates of a measure of fixed stream length, tuple products as tuples of
# marginal batches:
_stream_batch(μ, R::AbstractArray) = _stream_leaf_batch(R, mspace_flatsize(μ))
_stream_leaf_batch(R::AbstractArray, ::Tuple{}) = _drop_stdstream_dim(R)
_stream_leaf_batch(R::AbstractVector, ::Tuple{}) = only(R)
_stream_leaf_batch(R::AbstractArray, vsz::SizeLike) = _reshape_consumed(R, size_tuple(vsz))

# A flat point has the same marginal layout as a single stream of density
# inputs. Value-dependent marginals determine their length as they consume it.
@inline _product_variate(μ, x) = x
@inline _product_variate(μ, x::AbstractVector{<:Number}) = _product_variate(μ, x, fixed_stream_size(μ))
@inline function _product_variate(μ, x, fixed::True)
    _check_stream_length(μ, x, fixed)
    return _stream_batch(μ, x)
end
function _product_variate(μ, x, ::False)
    _, value, rest = logdensityof_with_rest(μ, x)
    isempty(rest) || _throw_stream_too_long()
    return value
end
_stream_batch(μ::ProductMeasure{<:Tuple}, R::AbstractArray) = _marginal_stream_batches(marginals(μ), R)
function _stream_batch(μ::ProductMeasure{<:NamedTuple{names}}, R::AbstractArray) where {names}
    NamedTuple{names}(_marginal_stream_batches(values(marginals(μ)), R))
end
_marginal_stream_batches(::Tuple{}, ::AbstractArray) = ()
function _marginal_stream_batches(ms::Tuple, R::AbstractArray)
    R1, R_rest = _batched_split(R, _fixed_stream_length(first(ms)))
    return (_stream_batch(first(ms), R1), _marginal_stream_batches(Base.tail(ms), R_rest)...)
end

function batched_transport_to_std_with_rest(::Type{S}, μ::ProductMeasure{<:Union{Tuple,NamedTuple}}, X::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _tuple_product_to_std_with_rest(S, μ, X, sz)
end
function _tuple_product_to_std_with_rest(::Type{S}, μ, X::AbstractArray, ::Tuple{}) where {S}
    _marginals_to_std_with_rest(S, values(marginals(μ)), X)
end
function _tuple_product_to_std_with_rest(::Type{S}, μ, X::AbstractArray, sz::SizeLike) where {S}
    X_v, X_rest = _split_stream_variates(μ, X, sz)
    Z, _ = _marginals_to_std_with_rest(S, values(marginals(μ)), X_v)
    return _merge_multiplicity(Z, sz), X_rest
end

function _marginals_to_std_with_rest(::Type{S}, νs::Tuple{Vararg{Any}}, X::AbstractArray) where {S}
    Z1, X_rest = batched_transport_to_std_with_rest(S, νs[1], X, ())
    Z2_end, X_final_rest = _marginals_to_std_with_rest(S, Base.tail(νs), X_rest)
    return vcat(Z1, Z2_end), X_final_rest
end
function _marginals_to_std_with_rest(::Type{S}, νs::Tuple{Any}, X::AbstractArray) where {S}
    batched_transport_to_std_with_rest(S, νs[1], X, ())
end

function transport_from_std_with_rest(::Type{S}, μ::ProductMeasure{<:Tuple}, z::AbstractVector) where {S<:StdMeasure}
    _marginals_from_std_with_rest(S, marginals(μ), z)
end

function transport_from_std_with_rest(::Type{S}, μ::ProductMeasure{<:NamedTuple{names}}, z::AbstractVector) where {S<:StdMeasure,names}
    ys, z_rest = _marginals_from_std_with_rest(S, values(marginals(μ)), z)
    return NamedTuple{names}(ys), z_rest
end

function batched_transport_from_std(::Type{S}, μ::ProductMeasure{<:Union{Tuple,NamedTuple}}, Z::AbstractArray) where {S<:StdMeasure}
    X, Z_rest = batched_transport_from_std_with_rest(S, μ, Z, ())
    size(Z_rest, 1) == 0 || _throw_std_length_mismatch()
    return X
end

function batched_transport_from_std_with_rest(::Type{S}, μ::ProductMeasure{<:Tuple}, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _tuple_product_from_std_with_rest(S, μ, Z, sz)
end

function batched_transport_from_std_with_rest(::Type{S}, μ::ProductMeasure{<:NamedTuple{names}}, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure,names}
    Xs, Z_rest = _tuple_product_from_std_with_rest(S, productmeasure(values(marginals(μ))), Z, sz)
    return NamedTuple{names}(Xs), Z_rest
end

# One variate per stream is consumed marginal by marginal, several per
# stream via the degrees of freedom of the whole product:
function _tuple_product_from_std_with_rest(::Type{S}, μ, Z::AbstractArray, ::Tuple{}) where {S}
    _marginals_batched_from_std_with_rest(S, marginals(μ), Z)
end
function _tuple_product_from_std_with_rest(::Type{S}, μ, Z::AbstractArray, sz::SizeLike) where {S}
    _batched_from_std_bydof(S, μ, Z, sz, fast_dof(μ))
end

function _marginals_batched_from_std_with_rest(::Type{S}, νs::Tuple{Vararg{Any}}, Z::AbstractArray) where {S}
    X1, Z_rest = batched_transport_from_std_with_rest(S, νs[1], Z, ())
    X2_end, Z_final_rest = _marginals_batched_from_std_with_rest(S, Base.tail(νs), Z_rest)
    return (X1, X2_end...), Z_final_rest
end

_marginals_batched_from_std_with_rest(::Type{S}, ::Tuple{}, Z::AbstractArray) where {S} = (), Z

function _marginals_from_std_with_rest(::Type{S}, νs::Tuple{Vararg{Any}}, z::AbstractVector) where {S}
    y1, z_rest = transport_from_std_with_rest(S, νs[1], z)
    y2_end, z_final_rest = _marginals_from_std_with_rest(S, Base.tail(νs), z_rest)
    return (y1, y2_end...), z_final_rest
end

_marginals_from_std_with_rest(::Type{S}, ::Tuple{}, z::AbstractVector) where {S} = (), z

function _marginals_from_std_with_rest(::Type{S}, νs::AbstractArray{M}, z::AbstractVector) where {S,M}
    idxs = eachindex(νs)
    if isconcretetype(M)
        # The variate type is uniform, so the loop is type stable (the type
        # of the remaining stream stays invariant under repeated view-taking):
        y1, z_rest = transport_from_std_with_rest(S, νs[first(idxs)], z)
        ys = similar(Array{typeof(y1)}, axes(νs))
        ys[first(idxs)] = y1
        for i in Iterators.drop(idxs, 1)
            ys[i], z_rest = transport_from_std_with_rest(S, νs[i], z_rest)
        end
        return ys, z_rest
    else
        ys_any = Vector{Any}(undef, length(idxs))
        z_rest = z
        for (j, i) in enumerate(idxs)
            ys_any[j], z_rest = transport_from_std_with_rest(S, νs[i], z_rest)
        end
        return [y for y in ys_any], z_rest
    end
end


# Array products: marginals of scalar variates with one degree of freedom
# each transport in a single broadcast (the marginals align with the leading
# dimensions of the batch), other marginals one by one over their slices of
# the batch.

@inline _fused_marginals(::Type{M}) where {M} = Val(isconcretetype(M) && _unit_dof(M) === static(true))

function batched_transport_to_std(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, X::AbstractArray) where {S<:StdMeasure,M}
    _array_product_batched_to_std(S, μ, X, _fused_marginals(M), _static_ndims_of(stream_ndims(M)))
end
function _array_product_batched_to_std(::Type{S}, μ, X::AbstractArray, ::Val{true}, ::Any) where {S}
    mar = marginals(μ)
    _check_flatsize(X, maybestatic_size(mar))
    _as_stream_batch(_materialize(_marginal_broadcast(_ToStd{S}(), mar, X)), static(ndims(mar)))
end
function _array_product_batched_to_std(::Type{S}, μ, X::AbstractArray, ::Val{false}, ::StaticInteger{K}) where {S,K}
    mar = marginals(μ)
    n_batch = ndims(X) - K - ndims(mar)
    n_batch >= 0 || _throw_size_mismatch()
    _marginals_to_std_loop(S, mar, X, Val(K), Val(n_batch))
end
@noinline function _array_product_batched_to_std(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, ::AbstractArray, ::Val{false}, ::NoMSpaceElementSize) where {S,M}
    throw(ArgumentError("Batched transport of products over arrays of marginals of type $(nameof(M)) requires MeasureBase.mspace_ndims to be declared for that type"))
end

function _marginals_to_std_loop(::Type{S}, mar::AbstractArray{<:Any,N}, X::AbstractArray, ::Val{K}, ::Val{B}) where {S,N,K,B}
    ntuple(i -> size(X, K + i), Val(N)) == size(mar) || _throw_size_mismatch()
    lead = ntuple(_ -> Colon(), Val(K))
    trail = ntuple(_ -> Colon(), Val(B))
    zs = map(i -> batched_transport_to_std(S, mar[i], view(X, lead..., Tuple(i)..., trail...)), vec(CartesianIndices(mar)))
    isempty(zs) ? similar(X, (0, ntuple(i -> size(X, K + N + i), Val(B))...)) : reduce(vcat, zs)
end

function batched_transport_from_std(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, Z::AbstractArray) where {S<:StdMeasure,M}
    _array_product_batched_from_std(S, μ, Z, _fused_marginals(M), _static_ndims_of(stream_ndims(M)))
end
function _array_product_batched_from_std(::Type{S}, μ, Z::AbstractArray, ::Val{true}, ::Any) where {S}
    mar = marginals(μ)
    size(Z, 1) == length(mar) || _throw_std_length_mismatch()
    _materialize(_marginal_broadcast(_FromStd{S}(), mar, maybestatic_reshape(Z, (_batch_dims(mar)..., Base.tail(_batch_dims(Z))...))))
end
function _array_product_batched_from_std(::Type{S}, μ, Z::AbstractArray, ::Val{false}, ::StaticInteger{K}) where {S,K}
    X, Z_rest = _marginals_from_std_loop(S, marginals(μ), Z, Val(K))
    size(Z_rest, 1) == 0 || _throw_std_length_mismatch()
    return X
end
@noinline function _array_product_batched_from_std(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, ::AbstractArray, ::Val{false}, ::NoMSpaceElementSize) where {S,M}
    throw(ArgumentError("Batched transport to products over arrays of marginals of type $(nameof(M)) requires MeasureBase.mspace_ndims to be declared for that type"))
end

function batched_transport_from_std_with_rest(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure,M}
    _array_product_batched_from_std_with_rest(S, μ, Z, sz, _fused_marginals(M), _static_ndims_of(stream_ndims(M)))
end
function _array_product_batched_from_std_with_rest(::Type{S}, μ, Z::AbstractArray, sz::SizeLike, ::Val{true}, ::Any) where {S}
    _batched_from_std_bydof(S, μ, Z, sz, length(marginals(μ)))
end
function _array_product_batched_from_std_with_rest(::Type{S}, μ, Z::AbstractArray, ::Tuple{}, ::Val{false}, ::StaticInteger{K}) where {S,K}
    _marginals_from_std_loop(S, marginals(μ), Z, Val(K))
end
function _array_product_batched_from_std_with_rest(::Type{S}, μ, Z::AbstractArray, sz::SizeLike, ::Val{false}, ::StaticInteger{K}) where {S,K}
    _batched_from_std_bydof(S, μ, Z, sz, fast_dof(μ))
end
@noinline function _array_product_batched_from_std_with_rest(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, ::AbstractArray, ::SizeLike, ::Val{false}, ::NoMSpaceElementSize) where {S,M}
    throw(ArgumentError("Batched transport to products over arrays of marginals of type $(nameof(M)) requires MeasureBase.mspace_ndims to be declared for that type"))
end

# The marginals consume the streams one after the other, their variates
# form the batch `(marginal variate dims..., product dims..., batch
# dims...)`. With known degrees of freedom the chunks of the marginals are
# known up front, and the batch is stacked without mutation:
function _marginals_from_std_loop(::Type{S}, mar::AbstractArray{<:Any,N}, Z::AbstractArray, ::Val{K}) where {S,N,K}
    batch_dims = Base.tail(size(Z))
    if isempty(mar)
        return similar(Z, (ntuple(_ -> 0, Val(K))..., size(mar)..., batch_dims...)), Z
    end
    dofs = @_adignore map(_split_dof, mar)
    if eltype(dofs) <: IntegerLike
        _marginals_from_std_chunks(S, mar, Z, @_adignore(_stream_chunks(Z, vec(dofs))), Val(K))
    else
        _marginals_from_std_seq(S, mar, Z, Val(K))
    end
end
function _marginals_from_std_chunks(::Type{S}, mar::AbstractArray, Z::AbstractArray, chunks::AbstractVector, ::Val{K}) where {S,K}
    batch_axes = Base.tail(axes(Z))
    Xs = map((i, rows) -> batched_transport_from_std(S, mar[i], view(Z, rows, batch_axes...)), vec(CartesianIndices(mar)), chunks)
    X1 = first(Xs)
    X = reshape(stack(Xs; dims = K + 1), (ntuple(i -> size(X1, i), Val(K))..., size(mar)..., Base.tail(size(Z))...))
    return X, view(Z, (last(last(chunks)) + 1):lastindex(Z, 1), batch_axes...)
end
# The row ranges of consecutive chunks of the given lengths:
function _stream_chunks(Z::AbstractArray, lengths::AbstractVector)
    i0 = firstindex(Z, 1)
    sum(dynamic, lengths) <= size(Z, 1) || throw(ArgumentError("Stream of standard variates too short during transport"))
    ends = i0 .- 1 .+ cumsum(map(dynamic, lengths))
    map((e, n) -> (e - dynamic(n) + 1):e, ends, lengths)
end
function _marginals_from_std_seq(::Type{S}, mar::AbstractArray, Z::AbstractArray, ::Val{K}) where {S,K}
    idxs = vec(CartesianIndices(mar))
    batch_dims = Base.tail(size(Z))
    lead = ntuple(_ -> Colon(), Val(K))
    trail = ntuple(_ -> Colon(), Val(length(batch_dims)))
    X1, Z_rest = batched_transport_from_std_with_rest(S, mar[idxs[1]], Z, ())
    X = similar(Z, eltype(X1), (ntuple(i -> size(X1, i), Val(K))..., size(mar)..., batch_dims...))
    X[lead..., Tuple(idxs[1])..., trail...] = X1
    for i in idxs[2:end]
        Xi, Z_rest = batched_transport_from_std_with_rest(S, mar[i], Z_rest, ())
        X[lead..., Tuple(i)..., trail...] = Xi
    end
    return X, Z_rest
end

# Point transport of array products: arrays of marginal variates with flat
# storage and flat variates go through the batched kernels, marginals
# without a declared variate rank transport one by one.
function transport_to_std(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, x::AbstractArray) where {S<:StdMeasure,M}
    _array_product_to_std(S, μ, x, _flat_storage(x), _static_ndims_of(stream_ndims(M)))
end
@inline function _array_product_to_std(::Type{S}, μ, x::AbstractArray, x_flat::AbstractArray, ::StaticInteger) where {S}
    _single_std(batched_transport_to_std(S, μ, x_flat))
end
function _array_product_to_std(::Type{S}, μ, x::AbstractArray, ::Any, ::Any) where {S}
    _check_marginal_count(marginals(μ), x)
    zs = [_as_stdstream(transport_to_std(S, m, xi)) for (m, xi) in zip(marginals(μ), x)]
    isempty(zs) ? SVector{0,Bool}() : reduce(vcat, zs)
end

# Marginals with variates of fixed size and declared rank yield a nested
# view of the flat variate batch, others transport marginal by marginal:
function transport_from_std(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, z::AbstractVector) where {S<:StdMeasure,M}
    _array_product_from_std(S, μ, z, fixed_stream_size(M), _static_ndims_of(mspace_ndims(M)))
end
@inline function _array_product_from_std(::Type{S}, μ, z::AbstractVector, ::True, k::StaticInteger) where {S}
    _nest_leaf(batched_transport_from_std(S, μ, z), k)
end
function _array_product_from_std(::Type{S}, μ, z::AbstractVector, ::Any, ::Any) where {S}
    ys, z_rest = _marginals_from_std_with_rest(S, marginals(μ), z)
    isempty(z_rest) || _throw_std_length_mismatch()
    return ys
end

function transport_from_std_with_rest(::Type{S}, μ::ProductMeasure{<:AbstractArray{M}}, z::AbstractVector) where {S<:StdMeasure,M}
    _array_product_from_std_with_rest(S, μ, z, fixed_stream_size(M), _static_ndims_of(mspace_ndims(M)))
end
function _array_product_from_std_with_rest(::Type{S}, μ, z::AbstractVector, ::True, k::StaticInteger) where {S}
    X, z_rest = batched_transport_from_std_with_rest(S, μ, z, ())
    return _nest_leaf(X, k), z_rest
end
function _array_product_from_std_with_rest(::Type{S}, μ, z::AbstractVector, ::Any, ::Any) where {S}
    _marginals_from_std_with_rest(S, marginals(μ), z)
end


# Streams: tuple products consume marginal by marginal, so marginals of
# value-dependent size are supported for a single variate per stream.
# Several variates per stream are split by the fixed stream length of the
# product.
function batched_logdensityof_with_rest(μ::ProductMeasure{<:Tuple}, X::AbstractArray, ::Tuple{})
    _marginals_ld_with_rest(marginals(μ), X)
end
function batched_logdensityof_with_rest(μ::ProductMeasure{<:Tuple}, x::AbstractVector, ::Tuple{})
    _marginals_ld_with_rest(marginals(μ), x)
end
function batched_logdensityof_with_rest(μ::ProductMeasure{<:Tuple}, X::AbstractArray, sz::SizeLike)
    X_v, X_rest = _split_stream_variates(μ, X, sz)
    ℓ, _ = _marginals_ld_with_rest(marginals(μ), X_v)
    return ℓ, X_rest
end
function batched_logdensityof_with_rest(μ::ProductMeasure{<:NamedTuple{names}}, X::AbstractArray, sz::SizeLike) where {names}
    batched_logdensityof_with_rest(productmeasure(values(marginals(μ))), X, sz)
end

# The rows of `prod(sz)` variates of fixed stream length, as a batch of
# streams `(stream length, sz..., batch dims...)`:
function _split_stream_variates(μ, X::AbstractArray, sz::SizeLike)
    n_rows = _fixed_stream_length(μ)
    X_μ, X_rest = _batched_split(X, _chunk_rows(n_rows, sz))
    return maybestatic_reshape(X_μ, (n_rows, size_tuple(sz)..., Base.tail(_batch_dims(X_μ))...)), X_rest
end

@inline _fixed_stream_length(μ::ProductMeasure{<:Tuple}) = sum(_fixed_stream_length, marginals(μ))
@inline _fixed_stream_length(μ::ProductMeasure{<:NamedTuple}) = sum(_fixed_stream_length, values(marginals(μ)))
function _marginals_ld_with_rest(ms::Tuple, X::AbstractArray)
    ℓ1, X2 = batched_logdensityof_with_rest(ms[1], X, ())
    ℓ_rest, X_rest = _marginals_ld_with_rest(Base.tail(ms), X2)
    return _lazy_add(ℓ1, ℓ_rest), X_rest
end
function _marginals_ld_with_rest(ms::Tuple{Any}, X::AbstractArray)
    batched_logdensityof_with_rest(ms[1], X, ())
end
function batched_logdensityof_with_rest(μ::ProductMeasure{<:NamedTuple{names}}, X::AbstractArray, sz::Tuple{}) where {names}
    batched_logdensityof_with_rest(productmeasure(values(marginals(μ))), X, sz)
end
function batched_logdensityof_with_rest(μ::ProductMeasure{<:NamedTuple{names}}, x::AbstractVector, sz::Tuple{}) where {names}
    batched_logdensityof_with_rest(productmeasure(values(marginals(μ))), x, sz)
end

# Folded pairwise over the marginal types, so that the result is a constant:
@inline fixed_stream_size(::Type{<:ProductMeasure{M}}) where {M<:Tuple} = tuple_type_all(fixed_stream_size, M)
@inline function fixed_stream_size(::Type{<:ProductMeasure{NamedTuple{names,M}}}) where {names,M<:Tuple}
    fixed_stream_size(ProductMeasure{M})
end


# Broadcasts over struct arrays of marginals run over their leaf columns,
# the marginals are rebuilt from the column values inside the kernel:

@inline _leaf_columns(sa::StructArray) = _leaf_columns_of(values(StructArrays.components(sa)))
@inline _leaf_columns_of(cs::Tuple) = (_leaf_columns_of(first(cs))..., _leaf_columns_of(Base.tail(cs))...)
@inline _leaf_columns_of(::Tuple{}) = ()
@inline _leaf_columns_of(c::StructArray) = _leaf_columns(c)
@inline _leaf_columns_of(c::AbstractArray{T}) where {T} = Base.issingletontype(T) ? () : (c,)

function _rebuild_expr(::Type{SA}, i::Int) where {T,N,C,SA<:StructArray{T,N,C}}
    args = Any[]
    for CT in fieldtypes(C)
        if CT <: StructArray
            e, i = _rebuild_expr(CT, i)
            push!(args, e)
        elseif Base.issingletontype(eltype(CT))
            push!(args, :($(eltype(CT).instance)))
        else
            push!(args, :(vals[$i]))
            i += 1
        end
    end
    return :(constructorof($T)($(args...))), i
end

@generated function _rebuild_element(::Type{SA}, vals::Tuple) where {SA<:StructArray}
    expr, _ = _rebuild_expr(SA, 1)
    return expr
end

struct _WithElement{SA,G} <: Function
    g::G
end
_WithElement{SA}(g::G) where {SA,G} = _WithElement{SA,G}(g)
@inline function (k::_WithElement{SA})(args::Vararg{Any,N}) where {SA,N}
    k.g(_rebuild_element(SA, Base.front(args)), args[end])
end

@inline function _marginal_broadcast(g::G, mar::AbstractArray, X) where {G}
    Broadcast.instantiate(Broadcast.broadcasted(g, mar, X))
end
@inline function _marginal_broadcast(g::G, mar::StructArray, X) where {G}
    cols = _leaf_columns(mar)
    # A lazy column preserves the batch axes when all fields are singleton.
    isempty(cols) && (cols = (Fill(false, axes(mar)),))
    Broadcast.instantiate(Broadcast.broadcasted(_WithElement{typeof(mar)}(g), cols..., X))
end

Adapt.adapt_structure(to, μ::ProductMeasure) = ProductMeasure(Adapt.adapt(to, marginals(μ)))

function Adapt.adapt_structure(to, μ::ProductMeasure{<:AbstractArray{M}}) where {M}
    mar = marginals(μ)
    if _static_ndims_of(stream_ndims(M)) isa StaticInteger{0}
        return ProductMeasure(Adapt.adapt(to, mar))
    end
    # Array-variate marginals are visited on the host and operate on device slices.
    ProductMeasure(map(m -> Adapt.adapt(to, m), Adapt.adapt(Array, mar)))
end
