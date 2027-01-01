function _pushfront(v::AbstractVector, x)
    T = promote_type(eltype(v), typeof(x))
    r = similar(v, T, length(eachindex(v)) + 1)
    r[firstindex(r)] = x
    r[firstindex(r)+1:lastindex(r)] = v
    r
end

function _pushback(v::AbstractVector, x)
    T = promote_type(eltype(v), typeof(x))
    r = similar(v, T, length(eachindex(v)) + 1)
    r[lastindex(r)] = x
    r[firstindex(r):lastindex(r)-1] = v
    r
end

_dropfront(v::AbstractVector) = v[firstindex(v)+1:lastindex(v)]

_dropback(v::AbstractVector) = v[firstindex(v):lastindex(v)-1]

_rev_cumsum(xs::AbstractVector) = reverse(cumsum(reverse(xs)))

# Equivalent to `cumprod(xs)``:
_exp_cumsum_log(xs::AbstractVector) = exp.(cumsum(log.(xs)))

# The standard variate of a scalar variate in a single stream of standard
# variates, taken via a reduction to avoid scalar indexing of device arrays:
@inline function _single_std_element(z::AbstractVector)
    length(z) == 1 || _throw_single_std_length(length(z))
    return sum(z)
end
@noinline function _throw_single_std_length(n)
    throw(ArgumentError("A scalar variate needs one standard variate, got $n"))
end

@inline _split_after(x::Tuple, ::Val{N}) where {N} = x[begin:(begin+N-1)], x[(begin+N):end]

@generated function _split_after(x::NamedTuple{names}, ::Val{names_a}) where {names,names_a}
    n = length(names_a)
    if names[begin:(begin+n-1)] == names_a
        names_b = names[(begin+n):end]
        quote
            a, b = _split_after(values(x), Val($n))
            NamedTuple{$names_a}(a), NamedTuple{$names_b}(b)
        end
    else
        quote
            throw(ArgumentError("Can't split NamedTuple{$names} after {$names_a}"))
        end
    end
end


# Field access functions for Fill:
_fill_value(x::FillArrays.Fill) = x.value
_fill_axes(x::FillArrays.Fill) = x.axes


_flatten_to_rv(VV::AbstractVector{<:AbstractVector{<:Number}}) = flatview(VectorOfArrays(VV))
_flatten_to_rv(VV::AbstractVector{<:StaticVector{N,<:Number}}) where {N} =
    vec(flatview(VectorOfSimilarArrays(VV)))

_flatten_to_rv(VV::VectorOfSimilarVectors{<:Number}) = vec(flatview(VV))
_flatten_to_rv(VV::VectorOfVectors{<:Number}) = flatview(VV)

_flatten_to_rv(::Tuple{}) = SVector{0,Bool}()
_flatten_to_rv(tpl::Tuple{Vararg{AbstractVector}}) = vcat(tpl...)
_flatten_to_rv(tpl::Tuple{Vararg{StaticVector}}) = vcat(tpl...)


# `stacked(map(f, xs))`, empty `xs` give an empty array of size
# `(lead()..., size(xs)...)` and element type `T`, similar to `A`:
@inline function _stack_mapped(f::F, xs::AbstractArray, A::AbstractArray, ::Type{T}, lead::L) where {F,T,L}
    isempty(xs) ? similar(A, T, (lead()..., size(xs)...)) : stacked(map(f, xs))
end

# Non-mutating concatenation of measure collections:
_cat_measures(a::Tuple, b::Tuple) = (a..., b...)
_cat_measures(a::AbstractVector, b::Tuple) = vcat(a, [b...])
_cat_measures(a::Tuple, b::AbstractVector) = vcat([a...], b)
_cat_measures(a::AbstractVector, b::AbstractVector) = vcat(a, b)
_cat_measures(a::NamedTuple, b) = _cat_measures(values(a), b)
_cat_measures(a, b::NamedTuple) = _cat_measures(a, values(b))
_cat_measures(a::NamedTuple, b::NamedTuple) = _cat_measures(values(a), values(b))


# Take the beginning of a flat vector stream as a variate of size `sz`,
# scalar variates have size `()` and multi-rank variates are reshaped:
Base.@propagate_inbounds _consume_from_stream(x::AbstractVector, sz::Tuple{IntegerLike}) =
    maybestatic_split(x, sz[1])

Base.@propagate_inbounds function _consume_from_stream(x::AbstractVector, ::Tuple{})
    idxs = maybestatic_eachindex(x)
    isempty(idxs) && _throw_stream_too_short()
    i_first = maybestatic_first(idxs)
    x[i_first], maybestatic_view(x, i_first + one(i_first), maybestatic_last(idxs))
end

@noinline _throw_stream_too_short() = throw(ArgumentError("Variate stream too short"))

function _consume_from_stream(x::AbstractVector, sz::Tuple{Vararg{IntegerLike}})
    a_flat, x_rest = maybestatic_split(x, size2length(sz))
    return maybestatic_reshape(a_flat, sz), x_rest
end

Base.@propagate_inbounds _consume_from_stream(x::AbstractVector, sz::StaticArrays.Size) =
    _consume_from_stream(x, size_tuple(sz))

function _consume_from_stream(x::AbstractVector, @nospecialize(sz))
    throw(ArgumentError("Can't consume a variate of size $sz from a flat vector stream"))
end
