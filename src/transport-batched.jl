# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

# Batched-first transport over flat batches of variates `(variate dims...,
# batch dims...)`, zero batch dims meaning a single variate. Streams of
# standard variates are batches `(dof, batch dims...)`, consumed along their
# first dimension. Kernels know the stream rank of their measure (see
# `stream_ndims`), structural measures implement them once in terms of the
# kernels of their components.

# Coordinate pullback of a constant affine Gaussian transport.
function _gaussian_transport_pullback end
function _gaussian_transport_matrix end

"""
    MeasureBase.batched_transport_to_std(::Type{S}, μ, X)

Transport the flat batch `X` of variates of `μ` to a batch `(getdof(μ),
batch dims...)` of variates of the standard measure type `S`. `X` may be a
single variate, the result is a vector then.

The default implementation broadcasts the point transport
[`MeasureBase.transport_to_std`](@ref) for measures with scalar variates
and maps it over the variate slices of `X` (in a host loop) for measures
with array variates of a declared number of dimensions (see
[`MeasureBase.mspace_ndims`](@ref)). Measure types with array variates
should implement `batched_transport_to_std` directly.
"""
function batched_transport_to_std end

@inline function batched_transport_to_std(::Type{S}, μ, X) where {S<:StdMeasure}
    _batched_to_std(S, μ, X, _stream_ndims(μ))
end

@inline function _batched_to_std(::Type{S}, μ, X, ::StaticInteger{0}) where {S}
    _as_stdstream_batch(broadcast(Base.Fix1(_ToStd{S}(), μ), X))
end
@inline function _batched_to_std(::Type{S}, μ, X::AbstractArray, ::StaticInteger{0}) where {S}
    _as_stdstream_batch(broadcast(Base.Fix1(_ToStd{S}(), μ), X))
end
@inline function _batched_to_std(::Type{S}, μ, X::AbstractArray, ::StaticInteger{K}) where {S,K}
    _to_std_slices(S, μ, X, Val(K))
end
@noinline function _batched_to_std(::Type{S}, μ, X, ::NoMSpaceElementSize) where {S}
    throw(ArgumentError("Batched transport requires MeasureBase.mspace_ndims to be declared for measures of type $(nameof(typeof(μ))) or MeasureBase.batched_transport_to_std to be implemented"))
end

@inline _to_std_slices(::Type{S}, μ, X::AbstractArray{<:Any,K}, ::Val{K}) where {S,K} = _as_stdstream(transport_to_std(S, μ, X))
@inline function _to_std_slices(::Type{S}, μ, X::AbstractArray, ::Val{K}) where {S,K}
    _stack_mapped(Base.Fix1(_ToStd{S}(), μ), sliced(X, Val(K)), X, float(eltype(X)), () -> (_empty_batch_dof(μ),))
end

# A flat batch of variates of `μ` as a batch of streams, the variate
# dimensions merged into the first dimension. Tuples of batches (tuple
# products and their powers) interleave the rows of their components
# variate by variate.
@inline _as_stream_batch(X, μ) = _as_stream_batch(X, _stream_ndims(μ))
@inline function _as_stream_batch(X::AbstractArray, ::StaticInteger{K}) where {K}
    ndims(X) >= K || _throw_size_mismatch()
    merge_leading_dims(X, static(K))
end
@inline _as_stream_batch(x::Number, ::StaticInteger{0}) = SVector(x)
@noinline function _as_stream_batch(X, ::NoMSpaceElementSize)
    throw(ArgumentError("Concatenating batches of variates requires MeasureBase.mspace_ndims to be declared for the measures involved"))
end
@inline function _as_stream_batch(X::Union{Tuple,NamedTuple}, μ::ProductMeasure)
    _vcat_streams(map(_as_stream_batch, values(X), values(marginals(μ)))...)
end
function _as_stream_batch(X::Union{Tuple,NamedTuple}, μ::PowerMeasure)
    ν, _ = _pwr_unwrap(μ)
    n_pwr = length(_pwr_dims(μ))
    n = prod(asnonstatic(_pwr_dims(μ)))
    parts = map(values(X), values(marginals(ν))) do Xi, m
        A = _as_stream_batch(Xi, m)
        reshape(A, (size(A, 1), n, ntuple(i -> size(A, 1 + n_pwr + i), Val(ndims(A) - 1 - n_pwr))...))
    end
    merge_leading_dims(_vcat_streams(parts...), static(2))
end

# The standard variates of a single variate must form a vector:
@inline _single_std(z::AbstractVector) = z
@noinline function _single_std(z)
    throw(ArgumentError("Transport of a single variate resulted in a batch of standard variates, the variate doesn't fit the measure"))
end

@noinline function _throw_std_length_mismatch()
    throw(ArgumentError("Length of standard variates doesn't match the degrees of freedom of the measure"))
end


"""
    MeasureBase.batched_transport_from_std(::Type{S}, μ, Z::AbstractArray)

Transport the batch `Z` of variates of the standard measure type `S`, of
size `(getdof(μ), batch dims...)`, to a flat batch of variates of `μ`. A
single stream `Z` yields a single variate.

The default implementation broadcasts the point transport
[`MeasureBase.transport_from_std`](@ref) for measures with scalar
variates and maps it over the columns of `Z` (in a host loop) for measures
with array variates of a declared number of dimensions.
"""
function batched_transport_from_std end

@inline function batched_transport_from_std(::Type{S}, μ, Z::AbstractArray) where {S<:StdMeasure}
    _batched_from_std(S, μ, Z, _stream_ndims(μ))
end

@inline _batched_from_std(::Type{S}, μ, Z::AbstractArray, ::StaticInteger{0}) where {S} = _from_std_scalar(S, μ, Z)
@inline _batched_from_std(::Type{S}, μ, Z::AbstractArray, ::StaticInteger{K}) where {S,K} = _from_std_columns(S, μ, Z)
@noinline function _batched_from_std(::Type{S}, μ, ::AbstractArray, ::NoMSpaceElementSize) where {S}
    throw(ArgumentError("Batched transport requires MeasureBase.mspace_ndims to be declared for measures of type $(nameof(typeof(μ))) or MeasureBase.batched_transport_from_std to be implemented"))
end

@inline _from_std_scalar(::Type{S}, μ, z::AbstractVector) where {S} = transport_from_std(S, μ, _single_std_element(z))
@inline function _from_std_scalar(::Type{S}, μ, Z::AbstractArray) where {S}
    broadcast(Base.Fix1(_FromStd{S}(), μ), _drop_stdstream_dim(Z))
end
@inline _from_std_columns(::Type{S}, μ, z::AbstractVector) where {S} = transport_from_std(S, μ, z)
@inline function _from_std_columns(::Type{S}, μ, Z::AbstractArray) where {S}
    _stack_mapped(Base.Fix1(_FromStd{S}(), μ), sliced(Z, Val(1)), Z, eltype(Z), () -> _empty_batch_flatsize(μ))
end


"""
    MeasureBase.batched_transport_to_std_with_rest(::Type{S}, μ, X::AbstractArray, sz::SizeLike)

Consume variates of `μ` from the batch `X` of flat vector streams (first
dimension along the streams, further dimensions are batch dimensions), a
batch of variates of size `sz` per stream, and transport them to the
standard measure type `S`.

Returns a tuple `(Z, X_rest)` of the standard variates as a batch
`(getdof(μ) * prod(sz), batch dims...)` and the unconsumed rest of the
streams. The default implementation consumes variates of the size given by
[`MeasureBase.mspace_flatsize`](@ref) or
[`MeasureBase.some_mspace_elsize`](@ref), a single stream with `sz == ()`
goes through [`MeasureBase.transport_to_std_with_rest`](@ref). Measures
whose variates are composed of the variates of other measures implement
`batched_transport_to_std_with_rest` in terms of their components.
"""
function batched_transport_to_std_with_rest end

function batched_transport_to_std_with_rest(::Type{S}, μ, X::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _to_std_with_rest_default(S, μ, X, sz)
end

function _to_std_with_rest_default(::Type{S}, μ, x::AbstractVector, ::Tuple{}) where {S}
    z, _, x_rest = transport_to_std_with_rest(S, μ, x)
    return z, x_rest
end
function _to_std_with_rest_default(::Type{S}, μ, X::AbstractArray, sz::SizeLike) where {S}
    vsz = _stream_consume_size(μ)
    X_μ, X_rest = _batched_consume(X, vsz, sz)
    Z = batched_transport_to_std(S, μ, _consumed_variates(X_μ, vsz))
    return _merge_multiplicity(Z, sz), X_rest
end
@inline _consumed_variates(X_μ::AbstractArray, ::Tuple{}) = _drop_stdstream_dim(X_μ)
@inline _consumed_variates(X_μ::AbstractArray, ::SizeLike) = X_μ

# Standard variates of `prod(sz)` variates per stream, `(dof, sz..., batch
# dims...)`, as one stream chunk `(dof * prod(sz), batch dims...)`, and
# back:
@inline _merge_multiplicity(Z::AbstractArray, sz::SizeLike) = merge_leading_dims(Z, static(1) + maybestatic_length(size_tuple(sz)))
@inline _split_multiplicity(Z::AbstractArray, ::Tuple{}, n) = Z
@inline function _split_multiplicity(Z::AbstractArray, sz::SizeLike, n)
    maybestatic_reshape(Z, (n, size_tuple(sz)..., Base.tail(_batch_dims(Z))...))
end


"""
    MeasureBase.batched_transport_from_std_with_rest(::Type{S}, μ, Z::AbstractArray, sz::SizeLike)

Consume standard variates of type `S` for a batch of variates of size
`sz` per stream from the batch `Z` of streams of standard variates (first
dimension along the streams) and transport them to `μ`.

Returns a tuple `(X, Z_rest)` of the flat batch `(flat variate dims...,
sz..., batch dims...)` of variates of `μ` and the unconsumed rest of the
streams. The default implementation consumes [`MeasureBase.fast_dof(μ)`](@ref)
entries per variate, a single stream with `sz == ()` goes through
[`MeasureBase.transport_from_std_with_rest`](@ref). Measures whose
variates are composed of the variates of other measures implement
`batched_transport_from_std_with_rest` in terms of their components.
"""
function batched_transport_from_std_with_rest end

function batched_transport_from_std_with_rest(::Type{S}, μ, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _from_std_with_rest_default(S, μ, Z, sz)
end

_from_std_with_rest_default(::Type{S}, μ, z::AbstractVector, ::Tuple{}) where {S} = transport_from_std_with_rest(S, μ, z)
function _from_std_with_rest_default(::Type{S}, μ, Z::AbstractArray, sz::SizeLike) where {S}
    _batched_from_std_bydof(S, μ, Z, sz, fast_dof(μ))
end

function _batched_from_std_bydof(::Type{S}, μ, Z::AbstractArray, sz::SizeLike, n::IntegerLike) where {S}
    Z_μ, Z_rest = _batched_split(Z, _chunk_rows(n, sz))
    return batched_transport_from_std(S, μ, _split_multiplicity(Z_μ, sz, n)), Z_rest
end
# Without fast degrees of freedom, the exact ones split the streams:
function _batched_from_std_bydof(::Type{S}, μ, Z::AbstractArray, sz::SizeLike, ::NoFastDOF) where {S}
    _batched_from_std_bydof(S, μ, Z, sz, getdof(μ))
end
function _from_std_with_rest_bydof(::Type{S}, μ, z::AbstractVector, ::NoFastDOF) where {S}
    _from_std_with_rest_bydof(S, μ, z, getdof(μ))
end
@noinline function _batched_from_std_bydof(::Type{S}, μ, ::AbstractArray, ::SizeLike, ::NoDOF) where {S}
    throw(ArgumentError("Batched transport from standard measures requires measures of type $(nameof(typeof(μ))) to have degrees of freedom or to implement MeasureBase.batched_transport_from_std_with_rest"))
end


"""
    MeasureBase.batched_transport_def(ν, μ, X)

Transport the flat batch `X` of variates of `μ` to a flat batch of
variates of `ν`, via the standard measure type the preferences of `ν` and
`μ` promote to. Specialize for pairs of measure types with a direct
batched transport.

Pairs of measure types that specialize only
[`MeasureBase.transport_def`](@ref) are transported variate by variate
with it (for a declared variate rank of `μ`), so that batched and single
transports agree.
"""
function batched_transport_def end

function batched_transport_def(ν, μ, X)
    if _direct_point_transport(ν, μ, X)
        _point_transports(ν, μ, X, _stream_ndims(μ))
    else
        _transport_batch_via_std(ν, μ, X)
    end
end

function _transport_batch_via_std(ν, μ, X)
    S = _transport_pivot(ν, μ)
    Z = batched_transport_to_std(S, μ, X)
    Y, Z_rest = batched_transport_from_std_with_rest(S, ν, Z, ())
    if size(Z_rest, 1) != 0
        throw(ArgumentError("Degrees of freedom of source and target measure of a transport don't match"))
    end
    return Y
end

# Whether the method of `transport_def` for the pair and the variate type
# is a specialization rather than its generic default (looked up via
# Tricks, so that new method definitions take effect):
@inline _direct_point_transport(ν, μ, X) = false
@inline function _direct_point_transport(ν::NU, μ::MU, X::AbstractArray{<:Number}) where {NU,MU}
    _direct_point_transport(NU, MU, _variate_type(X, _stream_ndims(μ)))
end
@inline function _direct_point_transport(ν::NU, μ::MU, X::Union{Tuple,NamedTuple}) where {NU,MU}
    # Check the pair before reconstructing structured variates on the fused path.
    _has_direct_transport(Tuple{NU,MU,Vararg{Any}}) || return false
    _direct_point_transport(NU, MU, _structured_variate_type(_batch_variates(X, μ)))
end
@inline _structured_variate_type(X::AbstractArray) = eltype(X)
@inline _structured_variate_type(x::Union{Tuple,NamedTuple}) = typeof(x)
@inline _direct_point_transport(::Type{NU}, ::Type{MU}, ::Type{X}) where {NU,MU,X} =
    _has_direct_transport(Tuple{NU,MU,X})
@inline function _has_direct_transport(::Type{T}) where {T<:Tuple}
    @_adignore !all(m -> m.sig === Tuple{typeof(transport_def),Any,Any,Any}, static_methods(transport_def, T))
end
@inline _direct_point_transport(::Type, ::Type, ::Nothing) = false
@inline _variate_type(X::AbstractArray, ::StaticInteger{0}) = eltype(X)
@inline _variate_type(X::AbstractArray, ::StaticInteger{K}) where {K} = eltype(_nest_batch(X, Val(K)))
@inline _variate_type(::AbstractArray{<:Any,K}, ::StaticInteger{K}) where {K} = nothing
@inline _variate_type(::AbstractArray, ::NoMSpaceElementSize) = nothing

@inline _point_transports(ν, μ, X::AbstractArray, ::StaticInteger{0}) = broadcast(x -> transport_def(ν, μ, x), X)
_point_transports(ν, μ, X::AbstractArray, ::StaticInteger{K}) where {K} = stacked(map(x -> transport_def(ν, μ, x), sliced(X, Val(K))))
@inline _point_transports(ν, μ, X::Union{Tuple,NamedTuple}, ::Any) =
    _point_transports(ν, μ, _batch_variates(X, μ))
@inline _point_transports(ν, μ, X::AbstractArray) =
    _flat_batch(map(x -> transport_def(ν, μ, x), X))
@inline _point_transports(ν, μ, x::Union{Tuple,NamedTuple}) = transport_def(ν, μ, x)


"""
    transports(f::TransportFunction, X)

Transport each variate in the batch `X` with `f = transport_to(ν, μ)`.

`X` is a batch of variates of `μ` as for [`logdensities`](@ref): an array
of variates, the flat storage of a batch (an array of numbers with the
variate dimensions leading, see [`MeasureBase.stream_ndims`](@ref)), or a
tuple resp. `NamedTuple` of batches for tuple resp. `NamedTuple`
variates. Returns the array of the transported variates over the batch
dimensions of `X` (a single variate for a single variate `X`),
semantically equivalent to `f.(xs)` for the array `xs` of the variates in
`X`. Array variates are returned as nested arrays over flat storage
(ArraysOfArrays), tuple variates as struct arrays. Variates of
value-dependent size (e.g. of binds) are transported one by one, to an
array of variates.

Batches with flat storage are transported in fused operations,
compatible with GPU and traced arrays. The result is materialized, it is
no view of temporary arrays and shares no memory with `X` (also for
identity transports), static batches give static results.
Broadcasting `f`, `f.(X)`, is equivalent to `transports(f, X)`.
"""
function transports end
export transports

@inline transports(f::TransportFunction, X) = _transports(f, X, _flat_storage(X), _stream_ndims(f.μ), _stream_ndims(f.ν))
@inline transports(f::TransportFunction, x::Number) = f(x)
@inline transports(f::TransportFunction, X::Union{Tuple,NamedTuple}) = _transports_tuple(f, X, _components_storage(X))
@inline _transports_tuple(f::TransportFunction, X, X_flat::Union{Tuple,NamedTuple}) = _transported_batch(f, X, X_flat)
# Tuples of ragged batches are transported variate by variate:
@inline _transports_tuple(f::TransportFunction, X, ::NoFlatStorage) = transports(f, StructArray(X))
# Static arrays of scalar variates are transported point by point:
@inline transports(f::TransportFunction, X::StaticArray) = _transports_static(f, X, _stream_ndims(f.μ))
@inline _transports_static(f::TransportFunction, X::StaticArray, ::StaticInteger{0}) = map(_Pointwise(f), X)
@inline function _transports_static(f::TransportFunction, X::StaticArray, k)
    _transports(f, X, _flat_storage(X), k, _stream_ndims(f.ν))
end

function _transports(
    f::TransportFunction,
    X,
    X_flat::AbstractArray{<:Any,N},
    ::StaticInteger{K},
    ::StaticInteger,
) where {N,K}
    _check_flatsize(X_flat, mspace_flatsize(f.μ))
    0 < K == N && return f(X)
    _transported_batch(f, X, X_flat)
end
# Batches of tuple and named tuple variates are tuples of batches:
function _transports(f::TransportFunction, X, X_flat::Union{Tuple,NamedTuple}, ::Any, ::Any)
    _transported_batch(f, X, X_flat)
end
_transports(f::TransportFunction, X, ::Any, k, ::Any) = _map_variates(f, X, k)

_transported_batch(f::TransportFunction, X, X_flat) = _transported_batch(f, X, X_flat, _flat_batchable(f.ν))
function _transported_batch(f::TransportFunction, X, X_flat, ::True)
    Y = _batch_variates(_materialized(batched_transport_def(f.ν, f.μ, X_flat), X_flat), f.ν)
    _check_transported_shape(Y, X)
end
# Variates of value-dependent size (of binds and measures composed of them)
# have no flat batches, they are transported from the standard variates of
# the batch one by one, to an array of variates as `rand` generates them for
# powers of such measures:
function _transported_batch(f::TransportFunction, X, X_flat, ::False)
    S = _transport_pivot(f.ν, f.μ)
    _from_std_variates(S, f.ν, batched_transport_to_std(S, f.μ, X_flat))
end
@inline _from_std_variates(::Type{S}, ν, z::AbstractVector) where {S} = _from_std_stream(S, ν, z, _static_ndims(ν))
function _from_std_variates(::Type{S}, ν, Z::AbstractArray) where {S}
    map(z -> _from_std_stream(S, ν, z, _static_ndims(ν)), sliced(Z, Val(1)))
end

# Measures without fixed stream sizes have variates of value-dependent size
# if they have no degrees of freedom either:
@inline _flat_batchable(ν) = _flat_batchable(ν, fixed_stream_size(ν))
@inline _flat_batchable(::Any, ::True) = static(true)
@inline _flat_batchable(ν, ::False) = _has_dof(getdof(ν))
@inline _has_dof(::Any) = static(true)
@inline _has_dof(::NoDOF) = static(false)

# Arrays of variates must keep their shape, a mismatch means the variate
# rank of the measure doesn't match the batch:
@inline _check_transported_shape(Y, ::Union{AbstractArray{<:Number},Tuple,NamedTuple}) = Y
@inline function _check_transported_shape(Y, X::AbstractArray)
    size(Y) == size(X) || _throw_size_mismatch()
    return Y
end

Broadcast.broadcasted(f::TransportFunction, X::AbstractArray) = transports(f, X)
Broadcast.broadcasted(f::TransportFunction, bc::Broadcast.Broadcasted{Broadcast.Style{Tuple}}) =
    Broadcast.broadcasted(_Pointwise(f), bc)

# Fused broadcast arguments are materialized once, arrays of fixed-size
# array variates directly into flat storage:
function Broadcast.broadcasted(f::TransportFunction, bc::Broadcast.Broadcasted)
    transports(f, _materialized_arg(bc, fixed_stream_size(f.μ)))
end
@inline _materialized_arg(bc::Broadcast.Broadcasted, ::True) = _materialized_arg(bc, Broadcast.combine_eltypes(bc.f, bc.args))
@inline _materialized_arg(bc::Broadcast.Broadcasted{<:StaticArrays.StaticArrayStyle}, ::True) = Broadcast.materialize(bc)
@inline _materialized_arg(bc::Broadcast.Broadcasted, ::Any) = Broadcast.materialize(bc)
@inline function _materialized_arg(bc::Broadcast.Broadcasted, ::Type{<:AbstractArray{<:Number}})
    arg = Broadcast.instantiate(bc)
    isempty(arg) ? Broadcast.materialize(arg) : stack(arg)
end

# Flat batches of array variates are mapped over their variate slices:
_map_variates(f::TransportFunction, X, ::Any) = map(_Pointwise(f), X)
function _map_variates(f::TransportFunction, X::AbstractArray{<:Number,N}, ::StaticInteger{K}) where {N,K}
    N >= K || _throw_size_mismatch()
    if K == 0
        map(_Pointwise(f), X)
    elseif N == K
        f(X)
    else
        map(_Pointwise(f), sliced(X, Val(K)))
    end
end

# Prevents re-entering the broadcast hook from `map` implementations that
# broadcast (e.g. GPU arrays):
struct _Pointwise{F} <: Function
    f::F
end
@inline (p::_Pointwise)(x) = p.f(x)

# The batch of variates of `ν` in their layout over the flat batch `Y`,
# nested powers included, batches of tuple variates as struct arrays.
# Tuples of batches of other measures have the layout of their base
# measure, which shares their variate space:
@inline _batch_variates(Y, ν) = _batch_variates(Y, ν, _static_ndims(ν))
@inline _batch_variates(Y, ν::PowerMeasure) = _nest_batch(_pwr_variate(ν, Y), Val(length(pwr_axes(ν))))
@inline _batch_variates(Y::Union{Tuple,NamedTuple}, ν::ProductMeasure{<:Union{Tuple,NamedTuple}}) = _single_or_batch(_pwr_variate(ν, Y))
@inline function _batch_variates(
    Y::AbstractArray,
    ::ProductMeasure{<:AbstractArray{M,N}},
) where {M,N}
    marginal_variates = _nest_leaf(Y, _static_ndims_of(mspace_ndims(M)))
    _nest_batch(marginal_variates, Val(N))
end
@inline _batch_variates(Y::AbstractArray, ν, ::StaticInteger{K}) where {K} = _nest_batch(Y, Val(K))
@inline _batch_variates(Y::Number, ν, ::StaticInteger{0}) = Y
@inline _batch_variates(Y::Union{Tuple,NamedTuple}, ν, ::Any) = _batch_variates_via(basemeasure(ν), ν, Y)
@inline _batch_variates_via(β, ::Any, Y) = _batch_variates(Y, β)
@noinline function _batch_variates_via(::M, ::M, Y) where {M}
    throw(ArgumentError("Batches of tuple variates of measures of type $(nameof(M)) are not supported"))
end

# A single variate (no batch dimensions) is returned as such:
@inline _single_or_batch(A::AbstractArray{<:Any,0}) = A[]
@inline _single_or_batch(A::AbstractArray) = A

@inline _nest_batch(Y::AbstractArray, ::Val{0}) = Y
@inline _nest_batch(Y::AbstractArray{<:Any,K}, ::Val{K}) where {K} = Y
@inline _nest_batch(Y::AbstractArray, ::Val{K}) where {K} = _nested_slices(Y, Val(K))

# `sliced(A, Val(K))`, but as an array of the slices for nested slices of
# struct arrays (variates of nested powers of tuple products), whose slice
# type ArraysOfArrays can't infer where their fields are arrays. Decided by
# type, inferring the slice type here would leave widened inference results
# for ArraysOfArrays' own slice types:
@inline _nested_slices(A::AbstractArray, ::Val{K}) where {K} = sliced(A, Val(K))
@inline _nested_slices(A::AbstractArray{<:StructArray}, ::Val{K}) where {K} = _collected_slices(A, Val(K))
function _collected_slices(A::AbstractArray{<:Any,N}, ::Val{K}) where {N,K}
    lead = ntuple(_ -> Colon(), Val(K))
    map(i -> view(A, lead..., Tuple(i)...), CartesianIndices(ntuple(i -> axes(A, K + i), Val(N - K))))
end


"""
    transports_with_ladj(f::TransportFunction, X)

Transport each variate in the batch `X` with `f = transport_to(ν, μ)`
and compute the log-abs-det Jacobians of the transport, the batched form
of `ChangesOfVariables.with_logabsdet_jacobian(f, x)`.

Returns a tuple `(Y, ladjs)` of the transported batch `Y`, as returned by
[`transports(f, X)`](@ref transports), and the array `ladjs` of the
log-abs-det Jacobians over the batch dimensions of `X` (a number for a
single variate), like the results of [`logdensities`](@ref). The
Jacobians are the ratios of the normalized densities of `μ` and `ν` (see
[`transport_to`](@ref)). Affine Gaussian transports over finite CPU arrays
use the covariance factors directly, without evaluating those densities.
Their Jacobian remains constant when squared norms overflow. Other storage,
AD representations and nonfinite variates retain the density-ratio path.
"""
function transports_with_ladj end
export transports_with_ladj

function transports_with_ladj(f::TransportFunction, X)
    Y = transports(f, X)
    src = logdensities(_unweighted(f.μ), X)
    target = _unweighted(f.ν)
    # A single nested variate can itself look like a batch.
    dst = src isa Number ? logdensityof(target, Y) : logdensities(target, Y)
    ladjs = broadcast(_transport_ladj, src, dst)
    return Y, ladjs
end


"""
    MeasureBase.batched_apply(f, X)

Apply `f` to each variate of the batch `X`, the batched form of `f(x)`.

`X` is a batch of variates with at least one batch dimension, as
`rand(μ^n)` returns it and [`logdensities`](@ref) takes it:
an array of numbers for scalar variates, nested arrays (over flat storage)
for array variates, a struct array for tuple variates. Returns the batch
of the results, as an array of numbers, an array of the dimensions
`(result dims..., batch dims...)` (or nested arrays over one) for array
results, or a tuple of batches for tuple results.

Pushforwards ([`pushfwd`](@ref)) apply their function and its inverse to
batches of variates with `batched_apply`. The default applies `f` to the
variates of `X` one by one and stacks the results. For
`Base.BroadcastFunction`s it applies the broadcast function to the flat
storage of `X`, number by number. Specialize `batched_apply(::typeof(f), X)`
(keeping the annotation-free `X`, or `X::AbstractArray`) for a fused
implementation over the whole batch.
"""
function batched_apply end

batched_apply(f, X) = _stack_variates(map(_Pointwise(f), X))
batched_apply(f::Base.BroadcastFunction, X) = _numberwise(f.f, _flat_batch(X))

# The flat storage of a batch of variates, stacked where it has none:
@inline _flat_batch(X::AbstractArray{<:Number}) = X
@inline _flat_batch(X::AbstractArray) = _flat_or_stacked(X, _flat_storage(X))
@inline _flat_batch(X) = X
@inline _flat_or_stacked(::AbstractArray, X_flat::Union{AbstractArray,Tuple,NamedTuple}) = X_flat
@inline _flat_or_stacked(X::AbstractArray, ::NoFlatStorage) = _stack_variates(X)

# Apply `f` to the flat batch `X` of variates of `μ`, to a flat batch of
# the results. The variates are passed to `f` in their structured form,
# single variates (no batch dimensions) as they are, `Base.BroadcastFunction`s
# work on the flat storage directly:
@inline _apply_batched(f, X, μ) = _apply_unwrapped(unwrap(f), X, μ)
@inline _apply_unwrapped(f::Base.BroadcastFunction, X, ::Any) = _numberwise(f.f, X)
@inline _apply_unwrapped(f, X, μ) = _apply_to_variates(f, X, μ)
@inline _apply_to_variates(f, x::Number, ::Any) = f(x)
@inline _apply_to_variates(f, X::AbstractArray, μ) = _apply_to_variates(f, X, μ, _stream_ndims(μ))
@inline function _apply_to_variates(f, X::AbstractArray{<:Any,K}, μ, ::StaticInteger{K}) where {K}
    _flat_variate(f(_batch_variates(X, μ)))
end
@inline _apply_to_variates(f, X::AbstractArray, μ, ::StaticInteger) = _flat_batch(batched_apply(f, _batch_variates(X, μ)))
@noinline function _apply_to_variates(f, ::AbstractArray, ::Any, ::NoMSpaceElementSize{MU}) where {MU}
    throw(ArgumentError("Applying functions of type $(nameof(typeof(f))) to batches of variates requires MeasureBase.mspace_ndims to be declared for measures of type $(nameof(MU))"))
end
@inline _apply_to_variates(f, X::Union{Tuple,NamedTuple}, μ) = _apply_to_tuple_variates(f, _batch_variates(X, μ))
@inline _apply_to_tuple_variates(f, x::Union{Tuple,NamedTuple}) = f(x)
@inline _apply_to_tuple_variates(f, X::AbstractArray) = _flat_batch(batched_apply(f, X))

@inline _flat_variate(y::Union{Number,AbstractArray{<:Number}}) = y
@inline _flat_variate(y) = _flat_batch(y)
