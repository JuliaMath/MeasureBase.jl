import Base
import StaticThings

export PowerMeasure

"""
    struct PowerMeasure{M,...} <: AbstractProductMeasure

A power measure is a product of a measure with itself. The number of elements in
the product determines the dimensionality of the resulting support.

Note that power measures are only well-defined for integer powers.

The nth power of a measure μ can be written μ^n.

See also [`pwr_base`](@ref), [`pwr_axes`](@ref) and [`pwr_size`](@ref).
"""
struct PowerMeasure{M,A} <: AbstractProductMeasure
    parent::M
    axes::A
end

StaticThings.maybestatic_length(μ::PowerMeasure) = size2length(maybestatic_size(μ))
StaticThings.maybestatic_size(μ::PowerMeasure) = axes2size(μ.axes)

"""
    MeasureBase.pwr_base(μ::PowerMeasure)

Returns `ν` for `μ = ν^axs`
"""
@inline pwr_base(μ::PowerMeasure) = μ.parent

"""
    MeasureBase.pwr_axes(μ::PowerMeasure)

Returns `axs` for `μ = ν^axs`, `axs` being a tuple of integer ranges.
"""
@inline pwr_axes(μ::PowerMeasure) = μ.axes

"""
    MeasureBase.pwr_size(μ::PowerMeasure)

Returns `sz` for `μ = ν^sz`, `sz` being a tuple of integers.
"""
@inline pwr_size(μ::PowerMeasure) = axes2size(μ.axes)

function Pretty.tile(μ::PowerMeasure)
    sz = length.(μ.axes)
    arg1 = Pretty.tile(μ.parent)
    arg2 = Pretty.tile(length(sz) == 1 ? only(sz) : sz)
    return Pretty.pair_layout(arg1, arg2; sep = " ^ ")
end

function _cartidxs(axs::Tuple{Vararg{AbstractUnitRange,N}}) where {N}
    CartesianIndices(map(asnonstatic, axs))
end

# Variates of powers are generated as one flat batch of variates of the
# base measure, with the power's size as additional batch dimensions. Base
# measures without fixed variate sizes generate their variates one by one.

rand_impl(ctx::GenContext, μ::PowerMeasure) = _pwr_rand(ctx, μ, fixed_stream_size(pwr_base(μ)))
@inline _preserves_values(ctx, c::PowerMeasure, T, x, y) = _preserves_values(ctx, pwr_base(c), T, x, y)
_pwr_rand(ctx::GenContext, μ::PowerMeasure, ::True) = _pwr_variate(μ, batched_rand_impl(ctx, μ, ()))
function _pwr_rand(ctx::GenContext, μ::PowerMeasure, ::False)
    ν = pwr_base(μ)
    _on_compute_unit(ctx, _pointwise_draws(ctx, ν, _cartidxs(pwr_axes(μ))))
end

function batched_rand_impl(ctx::GenContext, μ::PowerMeasure, sz::SizeLike)
    _pwr_batched_rand(ctx, μ, sz, fixed_stream_size(pwr_base(μ)))
end
function _pwr_batched_rand(ctx::GenContext, μ::PowerMeasure, sz::SizeLike, ::True)
    batched_rand_impl(ctx, pwr_base(μ), (size_tuple(pwr_size(μ))..., size_tuple(sz)...))
end
_pwr_batched_rand(ctx::GenContext, μ::PowerMeasure, sz::SizeLike, ::False) = _batched_rand_pointwise(ctx, μ, sz)

marginals(d::PowerMeasure) = maybestatic_fill(d.parent, d.axes)

@inline mspace_elsize(μ::PowerMeasure) = pwr_size(μ)
@inline mspace_flatsize(μ::PowerMeasure) = _cat_sizes(mspace_flatsize(pwr_base(μ)), pwr_size(μ))
@inline function mspace_flatsize(
    ::Type{MU},
) where {M,A<:Tuple{Vararg{StaticOneToLike}},MU<:PowerMeasure{M,A}}
    if isconcretetype(A)
        _cat_sizes(mspace_flatsize(M), axes2size(A))
    else
        NoMSpaceElementSize{MU}()
    end
end

function Base.:^(μ::AbstractMeasure, dims::Tuple{Vararg{AbstractArray,N}}) where {N}
    powermeasure(μ, dims)
end

Base.:^(μ::AbstractMeasure, dims::Tuple) = powermeasure(μ, maybestatic_oneto.(_as_counts(dims)))
Base.:^(μ::AbstractMeasure, n) = powermeasure(μ, (n,))

paramsof(d::PowerMeasure) = paramsof(first(marginals(d)))

@inline function basemeasure(d::PowerMeasure)
    basemeasure(d.parent)^d.axes
end
@inline _same_type_base_depth(μ::PowerMeasure, b) = basemeasure_depth(pwr_base(μ))

# Root measures of pushforwards that change the number of power dimensions
# of a power of a primitive measure are reshaped:
@inline function _reshape_root(root::PowerMeasure, ν::PushforwardMeasure)
    β, n = _pwr_unwrap(root)
    _reshape_pwr_root(root, β, n, mspace_flatsize(ν))
end
@inline _reshape_pwr_root(root, ::Any, ::Any, ::Any) = root
@inline function _reshape_pwr_root(root, ν::PrimitiveMeasure, n::StaticInteger, sz::SizeLike)
    n == length(size_tuple(sz)) ? root : powermeasure(ν, sz)
end

# Powers of root measures are roots of the kind of their base (see
# `_root_kind`), their densities relative to Lebesgue measure add up over
# the elements. Powers of equal roots and equal sizes are equal, whether
# the sizes are static or not:
@inline _root_kind(μ::PowerMeasure) = any(isempty, pwr_axes(μ)) ? _AtomicRoot() : _root_kind(pwr_base(μ))
@inline _lebesgue_logd(μ::PowerMeasure, x) = _pwr_lebesgue_logd(first(_pwr_unwrap(μ)), μ, x)
@inline _pwr_lebesgue_logd(::LebesgueBase, ::PowerMeasure, x) = zero(_logd_numtype(x))
function _pwr_lebesgue_logd(::Any, μ::PowerMeasure, x)
    sum(Base.Fix1(_lebesgue_logd, pwr_base(μ)), x; init = zero(_logd_numtype(x)))
end
@inline function _equal_roots(μ::PowerMeasure, ν::PowerMeasure)
    pwr_size(μ) == pwr_size(ν) && _equal_roots(pwr_base(μ), pwr_base(ν))
end

@inline _ref_descriptor(::Type{<:PowerMeasure{M,A}}) where {M,A<:Tuple} =
    _pwr_type_ref(M, A)
@generated function _pwr_type_ref(::Type{M}, ::Type{A}) where {M,A<:Tuple}
    (A isa DataType && !any(Base.isvarargtype, A.parameters)) || return :(_UnknownRef())
    :(_pwr_ref_desc(_type_ref_summary($M), $A))
end
@inline _pwr_ref_desc(::Any, ::Type) = _UnknownRef()
@inline _pwr_ref_desc(::_UnitCountingRef{K}, ::Type{A}) where {K,A} =
    _UnitCountingRef{K + fieldcount(A)}()
@inline _pwr_ref_desc(::_UnitLebesgueRef{K,B}, ::Type{A}) where {K,B,A} =
    _UnitLebesgueRef{K + fieldcount(A),B && Bool(tuple_type_all(_nonempty_axis_type, A))}()
@inline _nonempty_axis_type(::Type{T}) where {T} =
    T <: StaticOneToLike && typeintersect(T, StaticOneToLike{0}) === Union{}

# The factors of equally shaped powers relate through their own base
# measures. Flat numeric variates have the same factors as nested variates.
@inline function logdensity_rel_def(μ::PowerMeasure, ν::PowerMeasure, x)
    x isa AbstractArray && pwr_size(μ) == pwr_size(ν) || return _NoLogdensityRel()
    a, b = pwr_base(μ), pwr_base(ν)
    # Equal primitive roots have a constant ratio for the whole power.
    if a isa PrimitiveMeasure && Base.issingletontype(typeof(a)) && a === b
        return _NoLogdensityRel()
    end
    xs = _stream_variate(μ, x)
    # A pushforward can have a local or transformed reference whose relation
    # is only available after descending at the individual variate.
    if !(a isa PushforwardMeasure || b isa PushforwardMeasure) &&
            isconcretetype(eltype(xs)) && !_has_logdensity_rel_def(typeof(a), typeof(b), eltype(xs))
        # Use the batched base-density kernels where the factors have a stream
        # rank. Otherwise, each entry of a power-shaped variate is one point.
        if (_stream_ndims(a) isa StaticInteger && _stream_ndims(b) isa StaticInteger) ||
                size(xs) != pwr_size(μ)
            return _NoLogdensityRel()
        end
    end
    _check_pwr_shape(μ, xs)
    isempty(xs) && return zero(_logd_numtype(x))
    ratio(y) = unsafe_logdensity_rel(a, b, y)
    _is_host_array(xs) && return sum(ratio, xs)
    return sum(_pwr_device_map(ratio, x, xs))
end

# Localization of a power at nested variates can produce an array product.
@inline function logdensity_rel_def(μ::PowerMeasure, ν::ProductMeasure{<:AbstractArray}, x)
    pwr_size(μ) == size(marginals(ν)) || return _NoLogdensityRel()
    logdensity_rel_def(ProductMeasure(marginals(μ)), ν, x)
end
@inline function logdensity_rel_def(μ::ProductMeasure{<:AbstractArray}, ν::PowerMeasure, x)
    size(marginals(μ)) == pwr_size(ν) || return _NoLogdensityRel()
    logdensity_rel_def(μ, ProductMeasure(marginals(ν)), x)
end

# The variates of powers of measures with fixed stream sizes but no
# variate rank (tuple products) are struct arrays over the power
# dimensions:
@inline function mspace_ndims(::Type{<:PowerMeasure{M,A}}) where {M,A<:Tuple}
    _pwr_ndims(mspace_ndims(M), fieldcount(A), fixed_stream_size(M))
end
@inline _pwr_ndims(n::Integer, k::Integer, ::Any) = n + k
@inline _pwr_ndims(::NoMSpaceElementSize, k::Integer, ::True) = k
@inline _pwr_ndims(n::NoMSpaceElementSize, ::Integer, ::False) = n

# Numeric batches of powers have the power dimensions after the stream
# dimensions of the base, the streams of bases without a variate rank
# (tuple products) are concatenated instead:
@inline function stream_ndims(::Type{<:PowerMeasure{M,A}}) where {M,A<:Tuple}
    _pwr_stream_ndims(stream_ndims(M), mspace_ndims(M), fieldcount(A))
end
@inline _pwr_stream_ndims(n::Integer, ::Integer, k::Integer) = n + k
@inline _pwr_stream_ndims(n::Integer, ::NoMSpaceElementSize, ::Integer) = n
@inline _pwr_stream_ndims(n::NoMSpaceElementSize, ::Any, ::Integer) = n

# The stream rank of a base measure that keeps its own dimensions in
# numeric batches of powers:
@inline _base_stream_ndims(ν) = _base_stream_ndims(_static_ndims(ν), ν)
@inline _base_stream_ndims(::StaticInteger, ν) = _stream_ndims(ν)
@inline _base_stream_ndims(n::NoMSpaceElementSize, ::Any) = n

# Local measures of powers at nested variates are products of the local
# measures of the elements:
@inline localmeasure(μ::PowerMeasure, ::AbstractArray{<:Number}) = μ
function localmeasure(μ::PowerMeasure, x::AbstractArray)
    size(x) == asnonstatic(pwr_size(μ)) || return μ
    productmeasure(map(Base.Fix1(localmeasure, pwr_base(μ)), x))
end
@inline fixed_stream_size(::Type{<:PowerMeasure{M}}) where {M} = fixed_stream_size(M)

# The innermost base measure of nested powers and the total number of power
# dimensions:
@inline _pwr_unwrap(μ) = (μ, static(0))
@inline function _pwr_unwrap(μ::PowerMeasure)
    ν, n = _pwr_unwrap(pwr_base(μ))
    ν, n + static(length(pwr_axes(μ)))
end

# Batched kernels: the base kernel runs over the flat batch, the power then
# sums the leading dimensions of the result that belong to its axes.
@inline function _powered_kernel(f::F, μ::PowerMeasure, X) where {F}
    _check_pwr_batch(X, μ)
    _powered_kernel_impl(f, μ, X, _base_stream_ndims(pwr_base(μ)))
end
@inline function _powered_kernel_impl(f::F, μ::PowerMeasure, X, ::Any) where {F}
    _pwr_sum_dims(_batched_kernel(f, pwr_base(μ), X), static(length(pwr_axes(μ))))
end

# `sum_leading_dims`, but naming the measure when the variate isn't an array:
@inline _pwr_sum_dims(ℓ, n::StaticInteger) = _sum_leading_logd(ℓ, n)
@inline _pwr_sum_dims(ℓ::Number, ::StaticInteger{0}) = ℓ
@noinline _pwr_sum_dims(::Number, ::StaticInteger) = _throw_pwr_variate_not_array()
# Numeric batches of powers of bases without a variate rank are batches of
# streams, for bases of fixed stream length (tuple products) they are split
# into the batches of the marginals:
@inline function _powered_kernel_impl(f::F, μ::PowerMeasure, X::AbstractArray{<:Number}, ::NoMSpaceElementSize) where {F}
    _powered_stream_kernel(f, μ, X, fixed_stream_size(pwr_base(μ)))
end
function _powered_stream_kernel(f::F, μ::PowerMeasure, X::AbstractArray, ::True) where {F}
    ν = pwr_base(μ)
    dims = size_tuple(pwr_size(μ))
    n = _fixed_stream_length(ν)
    size(X, 1) == n * prod(dims) || _throw_size_mismatch()
    Xs = _stream_batch(ν, maybestatic_reshape(X, (n, dims..., Base.tail(_batch_dims(X))...)))
    return _pwr_sum_dims(_batched_kernel(f, ν, Xs), static(length(dims)))
end
_powered_stream_kernel(f::F, μ::PowerMeasure, X::AbstractArray, ::False) where {F} = _streamwise_ld(f, μ, X)

# Numeric batches of powers have the power dimensions after the stream
# dimensions of the base measure (where it has a variate rank):
@inline _check_pwr_batch(X::AbstractArray, μ::PowerMeasure) = _check_pwr_dims(X, _base_stream_ndims(pwr_base(μ)), asnonstatic(pwr_size(μ)), false)
@inline _check_pwr_batch(::Any, ::PowerMeasure) = nothing
# Tuples of batches of powers of tuple products carry the power dimensions
# after the variate dimensions of each marginal:
@inline function _check_pwr_batch(X::Union{Tuple,NamedTuple}, μ::PowerMeasure)
    _check_pwr_components(X, pwr_base(μ), asnonstatic(pwr_size(μ)))
end
@inline _check_pwr_components(::Any, ::Any, ::Dims) = nothing
@inline function _check_pwr_components(X::Tuple, ν::ProductMeasure{<:Tuple}, dims::Dims)
    length(X) == length(marginals(ν)) || _throw_size_mismatch()
    foreach((m, Xi) -> _check_pwr_component(Xi, m, dims), marginals(ν), X)
end
@inline function _check_pwr_components(X::NamedTuple{names}, ν::ProductMeasure{<:NamedTuple{names}}, dims::Dims) where {names}
    _check_pwr_components(values(X), productmeasure(values(marginals(ν))), dims)
end
@inline _check_pwr_component(Xi::AbstractArray, m, dims::Dims) = _check_pwr_dims(Xi, _static_ndims(m), dims, false)
@inline _check_pwr_component(Xi::Union{Tuple,NamedTuple}, m, dims::Dims) = _check_pwr_components(Xi, m, dims)
@inline _check_pwr_component(::Any, m, ::Dims) = _throw_size_mismatch()
@inline function _check_pwr_dims(X::AbstractArray, ::StaticInteger{K}, dims::Dims, exact::Bool) where {K}
    n = length(dims)
    if (exact ? ndims(X) != K + n : ndims(X) < K + n) || ntuple(i -> size(X, K + i), Val(length(dims))) != dims
        _throw_size_mismatch()
    end
    return nothing
end
@inline _check_pwr_dims(::AbstractArray, ::NoMSpaceElementSize, ::Dims, ::Bool) = nothing
@inline batched_logdensityof_impl(μ::PowerMeasure, X) = _powered_kernel(logdensityof_impl, μ, X)
@inline batched_logdensity_def(μ::PowerMeasure, X) = _powered_kernel(logdensity_def, μ, X)

# Short static fields can join the enclosing product's broadcast without
# materializing their partial sums. Larger blocks use the column reduction.
@inline function _product_field_logd(f::F, μ::PowerMeasure{<:StdMeasure,<:Tuple{StaticOneToLike{N}}}, X::StridedArray{<:Real,K}) where {F,N,K}
    (1 <= N <= 3 && K > 1) || return _checked_batched_kernel(f, μ, X)
    _check_flatsize(X, mspace_flatsize(μ))
    rows = ntuple(i -> selectdim(X, 1, i), Val(N))
    # Julia 1.10 boxes variadic arguments here without the static arity.
    point(xs::Vararg{Any,N}) = f(μ, SVector{N}(xs))
    Broadcast.instantiate(Broadcast.broadcasted(point, rows...))
end

# Point evaluation: flat variates are batches with zero batch dimensions,
# nested variates without flat storage sum the point densities of the base.
@inline _point_ld(f::F, μ::PowerMeasure, x::AbstractArray{<:Number}) where {F} = f(μ, x)
@inline logdensityof_impl(μ::PowerMeasure, x) = _powered_point(logdensityof_impl, μ, x)
@inline logdensity_def(μ::PowerMeasure, x) = _powered_point(logdensity_def, μ, x)

@inline function _powered_point(f::F, μ::PowerMeasure, x::AbstractArray{<:Number}) where {F}
    _point_result(_materialize(_checked_batched_kernel(f, μ, x)), μ)
end
@inline function _powered_point(f::F, μ::PowerMeasure, x::AbstractArray) where {F}
    _check_pwr_shape(μ, x)
    _powered_point_nested(f, μ, x, _flat_storage(x))
end
@inline function _powered_point_nested(f::F, μ::PowerMeasure, x, x_flat::Union{AbstractArray,Tuple,NamedTuple}) where {F}
    _point_result(_materialize(_checked_batched_kernel(f, μ, x_flat)), μ)
end
function _powered_point_nested(f::F, μ::PowerMeasure, x::AbstractArray, ::NoFlatStorage) where {F}
    ν = pwr_base(μ)
    mapreduce(_PointLogd(f, ν), _add_logdensities, x; init = zero(_logd_numtype(x)))
end
@noinline _powered_point(::F, ::PowerMeasure, x) where {F} = _throw_pwr_variate_not_array()

@noinline _throw_pwr_variate_not_array() =
    throw(ArgumentError("Variates of powers of measures must be arrays"))

# Nested variates have the power's shape:
@inline function _check_pwr_shape(μ::PowerMeasure, x::AbstractArray)
    if maybestatic_size(x) != pwr_size(μ)
        _throw_size_mismatch()
    end
    return nothing
end

# Streams: a power consumes its size times the variates of the base measure
# and sums the base results over its axes. Bases without fixed variate
# sizes are consumed element by element, for single streams.
function batched_logdensityof_with_rest(μ::PowerMeasure, X::AbstractArray, sz::SizeLike)
    _powered_ld_with_rest(μ, X, sz, fixed_stream_size(pwr_base(μ)))
end
function batched_logdensityof_with_rest(μ::PowerMeasure, x::AbstractVector, sz::Tuple{})
    _powered_ld_with_rest(μ, x, sz, fixed_stream_size(pwr_base(μ)))
end
function _powered_ld_with_rest(μ::PowerMeasure, X::AbstractArray, sz::SizeLike, ::True)
    ℓ, X_rest = batched_logdensityof_with_rest(pwr_base(μ), X, (size_tuple(pwr_size(μ))..., size_tuple(sz)...))
    return _pwr_sum_dims(ℓ, static(length(pwr_axes(μ)))), X_rest
end
function _powered_ld_with_rest(μ::PowerMeasure, x::AbstractVector, ::Tuple{}, ::False)
    ν = pwr_base(μ)
    ℓ = zero(_logd_numtype(x))
    x_rest = x
    for _ in 1:length(marginals(μ))
        ℓ_i, _, x_rest = logdensityof_with_rest(ν, x_rest)
        ℓ = _add_logdensities(ℓ, ℓ_i)
    end
    return ℓ, x_rest
end
@noinline function _powered_ld_with_rest(μ::PowerMeasure, ::AbstractArray, ::SizeLike, ::False)
    throw(ArgumentError("Batches of variate streams containing powers of measures of type $(nameof(typeof(pwr_base(μ)))) must be consumed stream by stream"))
end

# Single streams: powers of tuple products (innermost bases without a
# variate rank) are consumed via the batched protocol, bases without fixed
# variate sizes element by element.
function logdensityof_with_rest(μ::PowerMeasure, x::AbstractVector)
    _pwr_point_ld_with_rest(μ, x, fixed_stream_size(pwr_base(μ)), _pwr_leaf_ndims(μ))
end
@inline _pwr_leaf_ndims(μ::PowerMeasure) = _static_ndims(first(_pwr_unwrap(μ)))
function _pwr_point_ld_with_rest(μ::PowerMeasure, x::AbstractVector, ::True, ::StaticInteger)
    a, x_rest = _consume_from_stream(x, _stream_consume_size(μ))
    return _point_ld(logdensityof_impl, μ, a), a, x_rest
end
function _pwr_point_ld_with_rest(μ::PowerMeasure, x::AbstractVector, ::True, ::NoMSpaceElementSize)
    ℓ, x_rest = _powered_ld_with_rest(μ, x, (), static(true))
    a, _ = maybestatic_split(x, maybestatic_length(x) - maybestatic_length(x_rest))
    return _point_result(_materialize(ℓ), μ), a, x_rest
end
function _pwr_point_ld_with_rest(μ::PowerMeasure, x::AbstractVector, ::False, ::Any)
    ν = pwr_base(μ)
    ℓ = zero(_logd_numtype(x))
    x_rest = x
    as = map(_cartidxs(pwr_axes(μ))) do _
        ℓ_i, a_i, x_rest = logdensityof_with_rest(ν, x_rest)
        ℓ = _add_logdensities(ℓ, ℓ_i)
        _stream_variate(ν, a_i)
    end
    return ℓ, as, x_rest
end

# Consumed flat variate content in the nested layout of the power, powers
# of tuple products as struct arrays:
@inline function _stream_variate(μ::PowerMeasure, a::AbstractArray{<:Number})
    ν, _ = _pwr_unwrap(μ)
    _pwr_variate(μ, _pwr_stream_leaves(ν, a, _pwr_dims(μ)))
end
@inline _pwr_stream_leaves(ν, a::AbstractArray, dims) = a
@inline function _pwr_stream_leaves(ν::ProductMeasure{<:Union{Tuple,NamedTuple}}, a::AbstractArray, dims)
    # Reshaping a vector allocates an array header. A view keeps the stream lazy.
    stream = a isa Vector ? view(a, :) : a
    _stream_batch(ν, maybestatic_reshape(stream, (_fixed_stream_length(ν), dims...)))
end

# Resolve both whole-power supports before adding singular factor ratios.
@inline function _relative_support(μ::PowerMeasure, x::AbstractArray)
    _check_pwr_variate(μ, x)
    xs = _stream_variate(μ, x)
    check = Base.Fix1(_relative_support, pwr_base(μ))
    _is_host_array(xs) && return mapreduce(check, &, xs; init = true)
    return all(_pwr_device_map(check, x, xs))
end

# Broadcast over the original device storage when structured factors contain
# array views, which need not share the storage's broadcast style.
@inline _pwr_device_map(f::F, x, xs) where {F} = broadcast(f, xs)
@inline function _pwr_device_map(f::F, x::AbstractArray{<:Number}, xs::StructArray) where {F}
    isempty(x) && return broadcast(f, xs)
    streams = reshape(x, :, size(xs)...)
    _materialize(_broadcast_variate_slices(f, streams, selectdim(streams, 1, 1)))
end

# Support checks of powers run over the flat variate storage where the
# innermost base measure has scalar variates, elementwise otherwise:
@inline function insupportof(μ::PowerMeasure, x::AbstractArray)
    ν, _ = _pwr_unwrap(μ)
    _powered_insupport(μ, x, _flat_storage(x), _static_ndims(ν))
end

@inline function _powered_insupport(μ::PowerMeasure, x, x_flat::AbstractArray, ::StaticInteger{0})
    ν, _ = _pwr_unwrap(μ)
    _all_insupport(broadcast(_insupport_bool ∘ Base.Fix1(insupportof, ν), x_flat))
end
@inline function _powered_insupport(μ::PowerMeasure, x, x_flat::AbstractArray, ::StaticInteger{K}) where {K}
    ν, _ = _pwr_unwrap(μ)
    _all_insupport(map(_insupport_bool ∘ Base.Fix1(insupportof, ν), sliced(x_flat, Val(K))))
end
@inline function _powered_insupport(μ::PowerMeasure, x, ::AbstractArray{<:Number}, ::NoMSpaceElementSize)
    NoFastInsupport{typeof(μ)}()
end
@inline _powered_insupport(μ::PowerMeasure, x, ::Any, ::Any) = _powered_insupport_elementwise(pwr_base(μ), x)

@inline function _powered_insupport_elementwise(ν, x::AbstractArray)
    _all_insupport(broadcast(_insupport_bool ∘ Base.Fix1(insupportof, ν), x))
end

function insupportof(μ::PowerMeasure, x)
    mapreduce(_insupport_bool ∘ Base.Fix1(insupportof, pwr_base(μ)), _insupport_and, x)
end

@inline getdof(μ::PowerMeasure) = getdof(μ.parent) * size2length(axes2size(μ.axes))
@inline fast_dof(μ::PowerMeasure) = fast_dof(μ.parent) * size2length(axes2size(μ.axes))

# Static.SOneTo(0) is not static (yet):
@inline function getdof(::PowerMeasure{<:Any,<:NTuple{N,StaticOneToLike{0}}}) where {N}
    static(0)
end
@inline function fast_dof(::PowerMeasure{<:Any,<:NTuple{N,StaticOneToLike{0}}}) where {N}
    static(0)
end

# Variates may be nested arrays of the power's shape or their flat storage:
@propagate_inbounds function checked_arg(μ::PowerMeasure, x::AbstractArray{<:Any})
    @boundscheck _check_pwr_variate(μ, x)
    return x
end

@inline function _check_pwr_variate(μ::PowerMeasure, x::AbstractArray)
    if maybestatic_size(x) != pwr_size(μ)
        _check_pwr_flat(x, _base_stream_ndims(pwr_base(μ)), μ)
    end
    return nothing
end
@inline _check_pwr_flat(x::AbstractArray, k::StaticInteger, μ) = _check_pwr_dims(x, k, asnonstatic(pwr_size(μ)), true)
@inline _check_pwr_flat(::AbstractArray, ::NoMSpaceElementSize, ::Any) = _throw_size_mismatch()
# Numeric variates of powers of tuple products are flat streams:
@inline function _check_pwr_flat(x::AbstractArray{<:Number}, ::NoMSpaceElementSize, μ)
    _check_pwr_stream(x, μ, fixed_stream_size(pwr_base(μ)))
end
@inline function _check_pwr_stream(x::AbstractArray, μ, ::True)
    if ndims(x) != 1 || length(x) != _fixed_stream_length(μ)
        _throw_size_mismatch()
    end
    return nothing
end
@inline _check_pwr_stream(::AbstractArray, ::Any, ::False) = _throw_size_mismatch()

checked_arg(μ::PowerMeasure, x::Any) = _throw_size_mismatch()

massof(m::PowerMeasure) = _pwr_mass(_float_cardinality(massof(m.parent)), size2length(pwr_size(m)))
@inline _pwr_mass(mass, n::IntegerLike) = dynamic(mass)^dynamic(n)
@inline _pwr_mass(mass::AbstractUnknownMass, n::IntegerLike) = iszero(n) ? 1.0 : mass
# Unit masses stay static, independent of the dynamic exponent:
@inline _pwr_mass(mass::StaticFloat64{1.0}, ::IntegerLike) = mass

function _sampling_logmass(m::PowerMeasure)
    n = dynamic(size2length(pwr_size(m)))
    iszero(n) && return _logmass(massof(m))
    return n * _sampling_logmass(m.parent)
end

_normalized_sampling_base(μ::PowerMeasure) = PowerMeasure(normalize(pwr_base(μ)), pwr_axes(μ))
@inline _unweighted(μ::PowerMeasure) = powermeasure(_unweighted(pwr_base(μ)), pwr_axes(μ))


# Transport: the standard variate of a power is the flat vector of the
# standard variates of its innermost base measure, in the order of the flat
# variate storage. Batches transport over the flat storage `(base variate
# dims..., power dims..., batch dims...)`.

function batched_transport_to_std(::Type{S}, μ::PowerMeasure, X::AbstractArray) where {S<:StdMeasure}
    _check_pwr_batch(X, μ)
    _pwr_batched_to_std(S, μ, X, _base_stream_ndims(pwr_base(μ)))
end
function batched_transport_to_std(::Type{S}, μ::PowerMeasure, X::Union{Tuple,NamedTuple}) where {S<:StdMeasure}
    _check_pwr_batch(X, μ)
    _pwr_batched_to_std(S, μ, X, nothing)
end
@inline function _pwr_batched_to_std(::Type{S}, μ::PowerMeasure, X, ::Any) where {S}
    ν, n = _pwr_unwrap(μ)
    merge_leading_dims(batched_transport_to_std(S, ν, X), static(1) + n)
end
# Numeric batches of powers of bases without a variate rank are batches of
# streams:
function _pwr_batched_to_std(::Type{S}, μ::PowerMeasure, X::AbstractArray{<:Number}, ::NoMSpaceElementSize) where {S}
    Z, X_rest = batched_transport_to_std_with_rest(S, μ, X, ())
    size(X_rest, 1) == 0 || _throw_stream_too_long()
    return Z
end

function batched_transport_from_std(::Type{S}, μ::PowerMeasure, Z::AbstractArray) where {S<:StdMeasure}
    ν, _ = _pwr_unwrap(μ)
    dims = _pwr_dims(μ)
    n_rows = _batch_dims(Z)[1]
    dof_ν = _base_dof(fast_dof(ν), n_rows, prod(dims))
    dof_ν * prod(dims) == n_rows || _throw_std_length_mismatch()
    batched_transport_from_std(S, ν, maybestatic_reshape(Z, (dof_ν, dims..., Base.tail(_batch_dims(Z))...)))
end

# Empty powers leave the degrees of freedom of the base undetermined:
# An empty stream says nothing about the base's degrees of freedom, so
# empty powers take them from the base itself:
@inline _base_dof(dof::IntegerLike, n_rows::IntegerLike, n_pwr::IntegerLike) = n_pwr == 0 ? dynamic(dof) : n_rows ÷ n_pwr
@inline _base_dof(::AbstractNoDOF, n_rows::IntegerLike, n_pwr::IntegerLike) = n_pwr == 0 ? 1 : n_rows ÷ n_pwr
# Static degrees of freedom keep static streams static:
@inline _base_dof(dof::StaticInteger, ::IntegerLike, ::IntegerLike) = dof

# All power dimensions of nested powers, innermost first:
@inline _pwr_dims(μ::PowerMeasure) = (_pwr_dims(pwr_base(μ))..., size_tuple(pwr_size(μ))...)
@inline _pwr_dims(ν) = ()

# Point transport: flat variates are batches with zero batch dimensions,
# nested variates without flat storage, and the variates of bases without
# fixed variate sizes, transport element by element.
function transport_to_std(::Type{S}, μ::PowerMeasure, x::AbstractArray) where {S<:StdMeasure}
    _pwr_to_std(S, μ, x, _pwr_flat_storage(x, fixed_stream_size(pwr_base(μ))))
end
@inline _pwr_flat_storage(x, ::True) = _flat_storage(x)
@inline _pwr_flat_storage(::Any, ::False) = NoFlatStorage()
@inline function _pwr_to_std(::Type{S}, μ::PowerMeasure, x, x_flat::Union{AbstractArray,Tuple,NamedTuple}) where {S}
    _single_std(batched_transport_to_std(S, μ, x_flat))
end
function _pwr_to_std(::Type{S}, μ::PowerMeasure, x::AbstractArray, ::NoFlatStorage) where {S}
    _check_pwr_shape(μ, x)
    _flat_std_of(map(Base.Fix1(_ToStd{S}(), pwr_base(μ)), x))
end

function transport_from_std(::Type{S}, μ::PowerMeasure, z::AbstractVector) where {S<:StdMeasure}
    _pwr_from_std(S, μ, z, fixed_stream_size(pwr_base(μ)))
end
_pwr_from_std(::Type{S}, μ::PowerMeasure, z::AbstractVector, ::True) where {S} = _pwr_variate(μ, batched_transport_from_std(S, μ, z))
function _pwr_from_std(::Type{S}, μ::PowerMeasure, z::AbstractVector, ::False) where {S}
    x, z_rest = transport_from_std_with_rest(S, μ, z)
    isempty(z_rest) || _throw_std_length_mismatch()
    return x
end

# Streams: a power consumes the variates of its base measure with its size
# as additional multiplicity. Bases without fixed variate sizes are
# consumed element by element, for single streams.
function batched_transport_to_std_with_rest(::Type{S}, μ::PowerMeasure, X::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _pwr_to_std_with_rest(S, μ, X, sz, fixed_stream_size(pwr_base(μ)))
end
@inline function _pwr_to_std_with_rest(::Type{S}, μ::PowerMeasure, X::AbstractArray, sz::SizeLike, ::True) where {S}
    batched_transport_to_std_with_rest(S, pwr_base(μ), X, (size_tuple(pwr_size(μ))..., size_tuple(sz)...))
end
function _pwr_to_std_with_rest(::Type{S}, μ::PowerMeasure, x::AbstractVector, ::Tuple{}, ::False) where {S}
    z, _, x_rest = transport_to_std_with_rest(S, μ, x)
    return z, x_rest
end
@noinline function _pwr_to_std_with_rest(::Type{S}, μ::PowerMeasure, ::AbstractArray, ::SizeLike, ::False) where {S}
    throw(ArgumentError("Batches of variate streams containing powers of measures of type $(nameof(typeof(pwr_base(μ)))) must be consumed stream by stream"))
end

function transport_to_std_with_rest(::Type{S}, μ::PowerMeasure, x::AbstractVector) where {S<:StdMeasure}
    _pwr_point_to_std_with_rest(S, μ, x, fixed_stream_size(pwr_base(μ)))
end
function _pwr_point_to_std_with_rest(::Type{S}, μ::PowerMeasure, x::AbstractVector, ::True) where {S}
    _pwr_point_to_std_with_rest(S, μ, x, _pwr_leaf_ndims(μ))
end
function _pwr_point_to_std_with_rest(::Type{S}, μ::PowerMeasure, x::AbstractVector, ::StaticInteger) where {S}
    x_μ, x_rest = _consume_from_stream(x, _stream_consume_size(μ))
    return _as_stdstream(transport_to_std(S, μ, x_μ)), x_μ, x_rest
end
# Powers of tuple products consume streams via the batched protocol:
function _pwr_point_to_std_with_rest(::Type{S}, μ::PowerMeasure, x::AbstractVector, ::NoMSpaceElementSize) where {S}
    z, x_rest = _pwr_to_std_with_rest(S, μ, x, (), static(true))
    x_μ, _ = maybestatic_split(x, maybestatic_length(x) - maybestatic_length(x_rest))
    return z, x_μ, x_rest
end
function _pwr_point_to_std_with_rest(::Type{S}, μ::PowerMeasure, x::AbstractVector, ::False) where {S}
    ν = pwr_base(μ)
    zs = Vector{Any}(undef, length(marginals(μ)))
    x_rest = x
    for i in eachindex(zs)
        zs[i], _, x_rest = transport_to_std_with_rest(S, ν, x_rest)
    end
    x_μ, _ = maybestatic_split(x, maybestatic_length(x) - maybestatic_length(x_rest))
    return reduce(vcat, [z for z in zs]), x_μ, x_rest
end

# Batches of streams consume powers of bases without degrees of freedom
# (e.g. pushforwards without an inverse) through the base:
function batched_transport_from_std_with_rest(::Type{S}, μ::PowerMeasure, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _pwr_batched_from_std_with_rest(S, μ, Z, sz, fast_dof(pwr_base(μ)))
end
_pwr_batched_from_std_with_rest(::Type{S}, μ, Z, sz, ::Any) where {S} = _from_std_with_rest_default(S, μ, Z, sz)
_pwr_batched_from_std_with_rest(::Type{S}, μ, Z, sz, ::NoDOF) where {S} = _pwr_base_from_std_with_rest(S, μ, Z, sz)
# A single stream goes element by element:
_pwr_base_from_std_with_rest(::Type{S}, μ, z::AbstractVector, ::Tuple{}) where {S} = transport_from_std_with_rest(S, μ, z)
function _pwr_base_from_std_with_rest(::Type{S}, μ, Z, sz) where {S}
    _pwr_base_batched_from_std_with_rest(S, μ, Z, sz, fixed_stream_size(pwr_base(μ)))
end
function _pwr_base_batched_from_std_with_rest(::Type{S}, μ, Z, sz, ::True) where {S}
    batched_transport_from_std_with_rest(S, pwr_base(μ), Z, (size_tuple(pwr_size(μ))..., size_tuple(sz)...))
end
@noinline function _pwr_base_batched_from_std_with_rest(::Type{S}, μ, ::AbstractArray, ::SizeLike, ::False) where {S}
    throw(ArgumentError("Batches of standard variate streams for powers of measures of type $(nameof(typeof(pwr_base(μ)))) must be consumed stream by stream"))
end

# Powers of measures without fast degrees of freedom transport their
# elements sequentially:
function transport_from_std_with_rest(::Type{S}, μ::PowerMeasure, z::AbstractVector) where {S<:StdMeasure}
    _pwr_from_std_with_rest(S, μ, z, fast_dof(μ))
end
@inline _pwr_from_std_with_rest(::Type{S}, μ, z, n::IntegerLike) where {S} = _from_std_with_rest_bydof(S, μ, z, n)
function _pwr_from_std_with_rest(::Type{S}, μ, z, ::AbstractNoDOF) where {S}
    _marginals_from_std_with_rest(S, marginals(μ), z)
end

# The stream length of a power with a base of fixed stream length:
@inline function _fixed_stream_length(μ::PowerMeasure)
    _fixed_stream_length(pwr_base(μ)) * size2length(pwr_size(μ))
end

# The nested variate layout of a power over its flat storage, batches of
# tuple variates become struct arrays, nested ones nested struct arrays:
@inline _pwr_variate(μ::PowerMeasure, A::AbstractArray) = _pwr_variate_impl(μ, A)
@inline _pwr_variate(μ::PowerMeasure, A::Union{Tuple,NamedTuple}) = _pwr_variate_impl(μ, A)
@inline _pwr_variate_impl(μ::PowerMeasure, A) = _pwr_nest(pwr_base(μ), _pwr_variate(pwr_base(μ), A))
# A pointwise batch of structured powers can be an array of component batches.
@inline _pwr_variate(
    μ::DensityMeasure{<:Any,<:PowerMeasure},
    X::AbstractArray{<:Union{Tuple,NamedTuple}},
) = _pwr_variate(μ.base, _flat_storage(X))
@inline _pwr_variate(ν, A::AbstractArray) = _nest_leaf(A, _static_ndims(ν))
@inline function _pwr_variate(ν::ProductMeasure{<:Tuple}, X::Tuple)
    StructArray(map(_pwr_marginal_variate, marginals(ν), X))
end
@inline function _pwr_variate(ν::ProductMeasure{<:NamedTuple{names}}, X::NamedTuple{names}) where {names}
    StructArray(NamedTuple{names}(map(_pwr_marginal_variate, values(marginals(ν)), values(X))))
end
@inline _pwr_marginal_variate(m, X::AbstractArray) = _nest_leaf(X, _static_ndims(m))
@inline _pwr_marginal_variate(m::PowerMeasure, X::AbstractArray) = _batch_variates(X, m)
@inline _pwr_marginal_variate(m, X::Union{Tuple,NamedTuple}) = _pwr_variate(m, X)
@inline _nest_leaf(A::AbstractArray, ::StaticInteger{0}) = A
@inline _nest_leaf(A::AbstractArray, ::NoMSpaceElementSize) = A
@inline _nest_leaf(A::AbstractArray{<:Any,N}, ::StaticInteger{N}) where {N} = A
@inline _nest_leaf(A::AbstractArray, ::StaticInteger{K}) where {K} = sliced(A, Val(K))
@inline _pwr_nest(ν::PowerMeasure, B::AbstractArray) = _nested_slices(B, Val(length(pwr_axes(ν))))
@inline _pwr_nest(ν, B::AbstractArray) = B

# Arrays of powers of one shape broadcast their base measures over the
# power dimensions of the batch, where these follow the stream dimensions
# of the base (not for bases with concatenated streams, like tuple
# products):
function _measures_array_ld(ms::AbstractArray{<:PowerMeasure{B,<:NTuple{P,Any}}}, X::AbstractArray, k::StaticInteger{K}) where {B,P,K}
    k_base = _static_ndims_of(stream_ndims(B))
    if k_base isa StaticInteger && k_base + static(P) == k
        _pwr_measures_array_ld(ms, X, k_base, Val(P))
    else
        _measures_bc(ms, _variates_arg(X, Val(K)))
    end
end
function _pwr_measures_array_ld(ms::AbstractArray, X::AbstractArray, k_base::StaticInteger, ::Val{P}) where {P}
    pwr_dims = ntuple(i -> size(X, k_base + i), Val(P))
    all(Base.Fix2(_has_axes_size, pwr_dims), _pwr_axes_of(ms)) || _throw_size_mismatch()
    bases = reshape(_pwr_bases_of(ms), (ntuple(_ -> 1, Val(P))..., size(ms)...))
    _sum_leading_logd(_measures_ld(bases, X, k_base), static(P); init = zero(_logd_numtype(X)))
end
@inline _has_axes_size(axs::Tuple, sz::Tuple) = map(length, axs) == sz
@inline _pwr_bases_of(ms::StructArray) = StructArrays.component(ms, :parent)
@inline _pwr_bases_of(ms::AbstractArray) = map(pwr_base, ms)
@inline _pwr_axes_of(ms::StructArray) = StructArrays.component(ms, :axes)
@inline _pwr_axes_of(ms::AbstractArray) = map(pwr_axes, ms)

# The variates of a batch as an array, for density measures over it,
# numeric batches sliced by their stream rank:
@inline _variates_of_batch(μ, X::AbstractArray{<:Number}) = _variates_of_flat_batch(μ, X, _stream_ndims(μ))
@inline _variates_of_flat_batch(μ, X::AbstractArray, ::StaticInteger{K}) where {K} = _nest_batch(X, Val(K))
@noinline function _variates_of_flat_batch(μ, ::AbstractArray, ::NoMSpaceElementSize{MU}) where {MU}
    throw(ArgumentError("Batches of variates of measures of type $(nameof(MU)) need a declared variate rank (MeasureBase.mspace_ndims)"))
end
@inline _variates_of_batch(μ, X::Union{Tuple,NamedTuple}) = _batch_variates(X, μ)

@inline function _variates_of_flat_batch(
    μ::ProductMeasure{<:Union{Tuple,NamedTuple}},
    X::AbstractArray,
    ::StaticInteger{1},
)
    _batch_variates(_stream_batch(μ, X), μ)
end

@inline function _integrand_variate(
    μ::ProductMeasure{<:Union{Tuple,NamedTuple}},
    x::AbstractVector{<:Number},
)
    fixed_stream_size(μ) isa True || return x
    only(_variates_of_batch(μ, maybestatic_reshape(x, (maybestatic_length(x), static(1)))))
end

Adapt.adapt_structure(to, μ::PowerMeasure) = PowerMeasure(Adapt.adapt(to, pwr_base(μ)), pwr_axes(μ))
