# Random variate generation is parameterized by a `GenContext` carrying the
# random number generator, the numerical precision and the compute unit.
# Variates are generated as flat batches `(variate dims..., batch dims...)`
# on the compute unit, a single variate is a batch with zero batch
# dimensions.

# A non-floating type requests a sampling representation from the measure.
# Only floating-point precision belongs in a GenContext.
struct _TypedDraw{T,R<:AbstractRNG}
    rng::R
end
const _DrawSource = Union{GenContext,_TypedDraw}

@inline _draw_source(rng::R, ::Type{T}) where {R,T} = _TypedDraw{T,R}(rng)
@inline _draw_source(rng, ::Type{T}) where {T<:AbstractFloat} = GenContext{T}(rng)
@inline _draw_component(ctx::GenContext, μ) = rand_impl(ctx, μ)
@inline _draw_component(s::_TypedDraw{T}, μ) where {T} = rand(s.rng, T, μ)

@inline _standard_draw(f::F, ctx::GenContext) where {F} = f(ctx)
@inline function _standard_draw(f::F, s::_TypedDraw{T}) where {F,T}
    T <: Real && !(T <: Integer) || throw(ArgumentError("$T cannot represent draws of a continuous real standard measure"))
    return f(s.rng, T)
end

"""
    rand([rng::AbstractRNG], [T::Type], μ::AbstractMeasure)
    rand(ctx::GenContext, μ::AbstractMeasure)

Generate a random variate of `μ`.

The generative context `ctx` (see `HeterogeneousComputing.GenContext`)
determines the random number generator, the numerical precision (`Float64`
by default) and the compute unit that array-valued variates are generated
on. Variates of powers of measures are generated as one flat batch of
variates of the base measure.

Batches of variates are variates of powers of `μ`, `rand(μ^n)` resp.
`rand(μ^dims)`. Variates follow the normalized law of `μ`, weights don't
affect them.
Binds are sampled ancestrally from the normalized laws of their components,
see [`mbind`](@ref).

Continuous draws use the context precision. Counts stay integers and
transformed atoms keep their exact values. A map that mixes atomic and
continuous fields can retain a wider type for the whole result.
Flat `vcat` streams use a common element type, widening it when needed.
A draw throws an `ArgumentError` if that type cannot preserve an atom.
Other types `T` can select a measure-specific representation through
`rand(rng::AbstractRNG, ::Type{T}, μ::MyMeasure)`. Combinators pass this
request to their component measures.
Superpositions use a common number type when it preserves the draws. Otherwise
host draws retain their original values. Device draws require a common exact
representation.

For sampling in a generative context, measure types specialize
[`MeasureBase.batched_rand_impl`](@ref) or [`MeasureBase.rand_impl`](@ref).
"""
Base.rand(ctx::GenContext, μ::AbstractMeasure) = rand_impl(ctx, μ)

Base.rand(μ::AbstractMeasure) = rand(GenContext{Float64}(), μ)
Base.rand(rng::AbstractRNG, μ::AbstractMeasure) = rand(GenContext{Float64}(rng), μ)
Base.rand(T::Type, μ::AbstractMeasure) = rand(Random.default_rng(), T, μ)
Base.rand(rng::AbstractRNG, T::Type, μ::AbstractMeasure) = rand_impl(_draw_source(rng, T), μ)

# Batches of variates are variates of powers:
Base.rand(μ::AbstractMeasure, dims::Dims) = _throw_rand_dims()
Base.rand(μ::AbstractMeasure, dim::Integer, dims::Integer...) = _throw_rand_dims()
Base.rand(rng::AbstractRNG, μ::AbstractMeasure, dims::Dims) = _throw_rand_dims()
Base.rand(rng::AbstractRNG, μ::AbstractMeasure, dim::Integer, dims::Integer...) = _throw_rand_dims()
@noinline _throw_rand_dims() =
    throw(ArgumentError("rand(μ, dims...) is not supported for measures, use rand(μ^dims) for a batch of variates of μ"))


"""
    MeasureBase.batched_rand_impl(ctx::GenContext, μ, sz::SizeLike)

Generate a batch of random variates of `μ` of batch size `sz` in flat
form, an array `(variate dims..., sz...)`, or a single variate for
`sz == ()`. Batches of tuple and named tuple variates are tuples resp.
named tuples of batches. Fully static batch sizes give static arrays on
the CPU. Draws without uniform flat storage, such as recursive trees or
vectors of different lengths, form an array of variates on the host.

This is the primary extension point for random variate generation. The
default implementation draws a batch of variates of the preferred
standard measure of `μ` and transports it to `μ` (see
[`MeasureBase.batched_transport_from_std`](@ref)). Measures without a
standard transport get batches generated variate by variate via
[`MeasureBase.rand_impl`](@ref).
"""
function batched_rand_impl end

"""
    MeasureBase.rand_impl(ctx::GenContext, μ)

Generate one random variate of `μ` in the generative context `ctx`.

The default implementation calls
[`batched_rand_impl(ctx, μ, ())`](@ref MeasureBase.batched_rand_impl).
Measure types may specialize `rand_impl` if they have a more direct way of
generating single variates, measure types without a standard transport
may specialize `rand_impl` instead of `batched_rand_impl`. Structural
measures generate single variates of their components via `rand_impl`.
"""
function rand_impl end

# The defaults call each other only for batches: single variates of
# measures without a standard transport must come from a specialization of
# either function.
@inline rand_impl(ctx::_DrawSource, μ) = _default_single_draw(ctx, μ)
@inline _default_single_draw(ctx::GenContext, μ) = batched_rand_impl(ctx, μ, ())
@noinline _default_single_draw(s::_TypedDraw{T}, μ) where {T} = throw(MethodError(rand, (s.rng, T, μ)))
@inline batched_rand_impl(ctx::GenContext, μ, sz::SizeLike) = _rand_default(ctx, μ, sz)

@inline _rand_default(ctx::GenContext, μ, sz::SizeLike) = _rand_via_std(ctx, μ, sz, preferred_stdmeasure(μ))

@inline function _rand_via_std(ctx::GenContext, μ, sz::SizeLike, ::Type{S}) where {S<:StdMeasure}
    _rand_via_std_dof(ctx, μ, sz, S, _split_dof(μ))
end
@inline _rand_via_std(ctx::GenContext, μ, sz::SizeLike, ::Type{AnyStdMeasure}) = _rand_via_std(ctx, μ, sz, StdUniform)
@inline _rand_via_std(ctx::GenContext, μ, sz::SizeLike, ::Any) = _rand_pointwise(ctx, μ, sz)

function _rand_via_std_dof(ctx::GenContext, μ, sz::SizeLike, ::Type{S}, n::IntegerLike) where {S<:StdMeasure}
    convert_realtype(get_precision(ctx), _transported_std_draw(ctx, μ, sz, S, n, _static_ndims(μ)))
end
@inline _rand_via_std_dof(ctx::GenContext, μ, sz::SizeLike, ::Type, ::Any) = _rand_pointwise(ctx, μ, sz)

@inline _transported_std_draw(ctx::GenContext, μ, sz::SizeLike, ::Type{S}, n::IntegerLike, ::Any) where {S} =
    batched_transport_from_std(S, μ, _rand_std(ctx, S, (n, size_tuple(sz)...)))
# Single scalar variates from single standard variates, device arrays of
# standard variates can't be indexed on the host:
@inline _transported_std_draw(ctx::GenContext, μ, ::Tuple{}, ::Type{S}, ::IntegerLike, ::StaticInteger{0}) where {S} =
    transport_from_std(S, μ, _rand_std(ctx, S, ()))
# A single static degree of freedom without a declared rank may be a
# scalar or a one-element array variate:
@noinline _transported_std_draw(::GenContext, μ, ::SizeLike, ::Type, ::StaticInteger{1}, ::NoMSpaceElementSize) =
    _throw_undeclared_rank("Random variate generation", μ)

# Variates generated one by one in a host loop, stacked into a flat batch
# and moved to the compute unit:
@inline _rand_pointwise(ctx::GenContext, μ, sz::SizeLike) = _batched_rand_pointwise(ctx, μ, sz)
@noinline _rand_pointwise(::GenContext, μ, ::Tuple{}) = _throw_no_rand_impl(μ)
@noinline function _throw_no_rand_impl(μ)
    throw(ArgumentError("Random variate generation is not implemented for measures of type $(nameof(typeof(μ))), define MeasureBase.batched_rand_impl or MeasureBase.rand_impl"))
end

function _batched_rand_pointwise(ctx::GenContext, μ, sz::SizeLike)
    xs = _pointwise_draws(ctx, μ, CartesianIndices(asnonstatic(sz)))
    _on_compute_unit(ctx, _stack_variates(xs, μ))
end
@inline _batched_rand_pointwise(ctx::GenContext, μ, ::Tuple{}) = rand_impl(ctx, μ)
@inline _pointwise_draws(ctx, μ, indices) = map(_ -> rand_impl(ctx, μ), indices)

@inline _stack_variates(xs::AbstractArray, μ) = _stack_variates(xs)
# Empty draws of measures without a sampler never call it, so nothing tells the variate type:
@noinline _stack_variates(::AbstractArray{Union{}}, μ) = _throw_no_rand_impl(μ)
@inline _stack_variates(xs::AbstractArray) = xs
@inline _stack_variates(xs::AbstractArray{<:AbstractArray{<:Number}}) =
    isempty(xs) || !_uniform_size(xs) ? xs : stacked(xs)
function _stack_variates(xs::AbstractArray{<:AbstractArray})
    isempty(xs) && return xs
    parts = map(_stack_variates, xs)
    if parts isa AbstractArray{<:AbstractArray}
        sz = size(first(parts))
        # A part that still contains nested arrays was itself ragged.
        all(p -> !(eltype(p) <: AbstractArray) && size(p) == sz, parts) || return xs
    end
    return stacked(parts)
end
@inline _stack_variates(xs::AbstractArray{<:Union{Tuple,NamedTuple}}) = StructArrays.components(StructArray(xs))
# Empty batches of array variates keep the variate dimensions:
function _stack_variates(xs::AbstractArray{<:AbstractArray{T}}, μ) where {T<:Number}
    isempty(xs) ? similar(xs, T, (_empty_batch_flatsize(μ)..., size(xs)...)) : _stack_variates(xs)
end

# Leaf batches generated on the host move to the context's compute unit.
# Fills, device arrays and traced numbers retain their representation.
@inline _on_compute_unit(ctx::GenContext, X) = _on_host(ctx) ? X : _to_compute_unit(get_compute_unit(ctx), X)
@inline _to_compute_unit(unit, X::Union{Tuple,NamedTuple}) = map(Base.Fix1(_to_compute_unit, unit), X)
@inline _to_compute_unit(unit, X) = X
# Ragged variates keep the outer host collection of their device components.
@inline _to_compute_unit(unit, X::Array{<:Union{AbstractArray,Tuple,NamedTuple}}) = X
function _to_compute_unit(unit, X::Array{T}) where {T}
    T <: Number && !isbitstype(T) && return X
    Y = allocate_array(unit, T, size(X))
    copyto!(Y, X)
    return Y
end


# Bulk draws of standard variates on the compute unit, single draws for
# zero batch dimensions:

@inline _rand_std(ctx::GenContext, ::Type{S}, dims::SizeLike) where {S<:StdMeasure} = batched_rand_impl(ctx, S(), dims)

@inline _rand_bulk(ctx::GenContext, sz::SizeLike) = _bulk_draw(rand, ctx, sz)
@inline _randn_bulk(ctx::GenContext, sz::SizeLike) = _bulk_draw(randn, ctx, sz)
@inline _randexp_bulk(ctx::GenContext, sz::SizeLike) = _bulk_draw(randexp, ctx, sz)

@inline _bulk_draw(f::F, ctx::GenContext, ::Tuple{}) where {F} = f(ctx)
@inline _bulk_draw(f::F, ctx::GenContext, sz::SizeLike) where {F} = _bulk_draw(f, ctx, sz, get_rng(ctx))
@inline _bulk_draw(f::F, ctx::GenContext, sz::SizeLike, ::AbstractRNG) where {F} = _maybestatic_draw(f, ctx, sz)
# Test values use a constant RNG, which only draws single values:
@inline _bulk_draw(f::F, ctx::GenContext, sz::SizeLike, ::ConstantRNG) where {F} = _const_bulk(ctx, f(ctx), sz)

# Fully static batch sizes draw static arrays on the host, so that variates
# of statically sized measures are allocation-free:
@inline _maybestatic_draw(f::F, ctx::GenContext, sz::SizeLike) where {F} = f(ctx, asnonstatic(sz))
@inline function _maybestatic_draw(f::F, ctx::GenContext, sz::StaticSizeLike) where {F}
    _on_host(ctx) || return f(ctx, asnonstatic(sz))
    _static_draw(f, get_rng(ctx), staticarray_type(get_precision(ctx), canonical_size(sz)))
end

# StaticArrays unrolls every RNG call. A loop keeps compilation bounded
# for large, fixed-size batches and preserves the scalar draw sequence.
@inline function _static_draw(f, rng, ::Type{A}) where {S,T,N,L,A<:SArray{S,T,N,L}}
    (L <= 16 || !isbitstype(T)) && return f(rng, A)
    values = StaticArrays.MArray{S,T,N,L}(undef)
    for i in eachindex(values)
        values[i] = f(rng, T)
    end
    return A(values)
end

@inline _on_host(ctx::GenContext) = is_host_unit(get_compute_unit(ctx))

# Masked rejection sampling for batches. `round(ctx, param)` draws a batch
# of candidates and returns it with the mask of the accepted ones, each lane
# keeps its first accepted candidate. Lanes that are not `active` take the
# candidate of the first round and don't keep the loop going, so `round`
# has to give them a valid value. Single variates are batches of one
# number. Compiled code runs the loop as a traced loop (see the Reactant
# extension), which needs the parameter arrays of `round` as `param`
# instead of captured in it. Other compute units sync once per round:
function _rejection_draw(round::F, ctx::GenContext, active, param) where {F}
    result, accepted = round(ctx, param)
    _rejection_rest(get_rng(ctx), round, ctx, result, active .& .!accepted, param)
end

@inline _rejection_rest(::AbstractRNG, round::F, ctx::GenContext, result, pending, param) where {F} =
    _rejection_loop(round, ctx, result, pending, param)
# The rounds of a constant RNG (for test values) all repeat the first, so
# its candidates are taken as they are:
@inline _rejection_rest(::ConstantRNG, round::F, ctx::GenContext, result, pending, param) where {F} = result

function _rejection_loop(round::F, ctx::GenContext, result, pending, param) where {F}
    while _any_pending(pending)
        candidate, accepted = round(ctx, param)
        result = ifelse.(pending .& accepted, candidate, result)
        pending = pending .& .!accepted
    end
    return result
end

@inline _any_pending(pending::Bool) = pending
@inline _any_pending(pending::AbstractArray{Bool}) = any(pending)

# Whether the values of `x` are available to host code (they are not while
# code is traced for compilation):
@inline _values_known(x) = true

# Constant fills keep the type of the constant (point masses are exact):
@inline _const_bulk(ctx::GenContext, x, sz::SizeLike) = fill_array(get_compute_unit(ctx), x, asnonstatic(sz))
@inline _const_bulk(ctx::GenContext, x, sz::StaticSizeLike) =
    _on_host(ctx) ? maybestatic_fill(x, sz) : fill_array(get_compute_unit(ctx), x, asnonstatic(sz))

# A mask over the batch dimensions, aligned with a flat batch of variates
# of rank `k`:
@inline _batch_mask(mask::Number, ::Any) = mask
@inline _batch_mask(mask::AbstractArray, ::StaticInteger{0}) = mask
@inline function _batch_mask(mask::AbstractArray, ::StaticInteger{K}) where {K}
    reshape(mask, (ntuple(_ -> 1, Val(K))..., size(mask)...))
end

# A batch of copies of a constant variate. On the host, batches of numbers
# and fills are fills (static arrays for static sizes), so that constant
# components of batches stay recognizable:
@inline function _const_batch(ctx::GenContext, x, sz::SizeLike)
    _on_host(ctx) && _has_fill_batch(x) ? _fill_batch(x, sz) : _dense_const_batch(ctx, x, sz)
end
@inline _const_batch(::GenContext, x, ::Tuple{}) = x

@inline _has_fill_batch(::Union{Number,FillArrays.AbstractFill}) = true
@inline _has_fill_batch(::Any) = false

@inline _fill_batch(x::Number, sz::SizeLike) = maybestatic_fill(x, sz)
@inline function _fill_batch(x::FillArrays.AbstractFill, sz::SizeLike)
    maybestatic_fill(FillArrays.getindex_value(x), (size(x)..., size_tuple(sz)...))
end

@inline _dense_const_batch(ctx::GenContext, x, sz::SizeLike) = _const_bulk(ctx, x, sz)
@inline _dense_const_batch(ctx::GenContext, x::Union{Tuple,NamedTuple}, sz::SizeLike) =
    map(xi -> _const_batch(ctx, xi, sz), x)
function _dense_const_batch(ctx::GenContext, x::AbstractArray, sz::SizeLike)
    X = allocate_array(ctx, eltype(x), (size(x)..., asnonstatic(sz)...))
    X .= x
    return X
end
