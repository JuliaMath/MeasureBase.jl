
export Dirac

"""
    Dirac(x)

The point mass at `x`, its own base measure. Its log-density is zero at `x`
and `-Inf` elsewhere.

Distributions exports a distribution of the same name. With both packages
loaded, import the name explicitly (`using MeasureBase: Dirac`) or qualify
it. `asmeasure(Distributions.Dirac(x))` is `MeasureBase.Dirac(x)`.
"""
struct Dirac{X} <: AbstractMeasure
    x::X
end

function Pretty.tile(d::Dirac)
    Pretty.literal("Dirac(") * Pretty.tile(d.x) * Pretty.literal(")")
end

"""
    MeasureBase.atomof(μ::Dirac)

The point that the point mass `μ` is located at.
"""
atomof(μ::Dirac) = μ.x

Base.:(==)(a::Dirac, b::Dirac) = a.x == b.x
Base.isequal(a::Dirac, b::Dirac) = isequal(a.x, b.x)
Base.hash(a::Dirac, h::UInt) = hash(a.x, hash(:Dirac, h))
Base.isapprox(a::Dirac, b::Dirac; kwargs...) = isapprox(a.x, b.x; kwargs...)

function (μ::Dirac{X})(s) where {X}
    μ.x ∈ s && return 1
    return 0
end

# A point mass is its own base measure, so that structural measures such as
# superpositions see where its base has mass:
basemeasure(d::Dirac) = d

massof(::Dirac) = static(1.0)

function logdensityof_impl(μ::Dirac, x::Number)
    R = float(typeof(x))
    _checksupport(insupportof(μ, x), zero(R))
end

logdensityof_impl(μ::Dirac, x) = _checksupport(insupportof(μ, x), zero(_logd_numtype(x)))

logdensity_def(::Dirac, x::Number) = zero(float(typeof(x)))
logdensity_def(::Dirac, x) = zero(_logd_numtype(x))

@inline rand_impl(::GenContext, μ::Dirac) = μ.x
@inline rand_impl(s::_TypedDraw, μ::Dirac) = rand(s.rng, μ)
@inline function rand_impl(ctx::GenContext, μ::Dirac{<:Union{AbstractArray,Tuple,NamedTuple}})
    unit = get_compute_unit(ctx)
    _on_host(ctx) && (isbits(μ.x) || get_compute_unit(μ.x) == unit) && return μ.x
    return Adapt.adapt(unit, μ.x)
end
@inline batched_rand_impl(ctx::GenContext, μ::Dirac, sz::SizeLike) = _const_batch(ctx, rand_impl(ctx, μ), sz)

export dirac

"""
    dirac(μ)

The point mass at a random variate of `μ`, `Dirac(rand(μ))`.
"""
function dirac end

dirac(d::AbstractMeasure) = Dirac(rand(d))

insupportof(d::Dirac, x) = x == d.x
@inline insupportof(d::Dirac{<:NTuple{D,Number}}, x::NTuple{D,Number}) where {D} =
    reduce(&, map(==, d.x, x); init = true)
@inline insupportof(
    d::Dirac{<:NamedTuple{names,<:NTuple{D,Number}}},
    x::NamedTuple{names,<:NTuple{D,Number}},
) where {names,D} = reduce(&, map(==, values(d.x), values(x)); init = true)

const _TupleOrNamedDirac{D} =
    Dirac{<:Union{NTuple{D,Number},NamedTuple{<:Any,<:NTuple{D,Number}}}}

@inline function insupportof(
    d::_TupleOrNamedDirac{D},
    x::AbstractVector{<:Number},
) where {D}
    length(x) == D || _throw_size_mismatch()
    vals = values(d.x)
    i0 = firstindex(x) - 1
    idx = ntuple(identity, Val(D))
    if _is_host_array(x)
        mapreduce(i -> @inbounds(x[i0 + i]) == vals[i], &, idx; init = true)
    else
        mapreduce(i -> all(view(x, (i0 + i):(i0 + i)) .== vals[i]), &, idx; init = true)
    end
end

@inline getdof(::Dirac) = static(0)

@inline mspace_elsize(μ::Dirac) = _value_elsize(μ.x)
@inline mspace_flatsize(μ::Dirac) = _value_flatsize(μ.x)
@inline mspace_flatsize(::Type{<:Dirac{<:Number}}) = ()

# Only the shape of variates is checked, values other than the atom are
# valid arguments (outside the support):
@inline checked_arg(::Dirac, x) = x
@inline checked_arg(::Dirac{<:Number}, ::AbstractArray) = _throw_size_mismatch()
@inline checked_arg(::Dirac{<:AbstractArray}, ::Number) = _throw_size_mismatch()
@propagate_inbounds function checked_arg(μ::Dirac{<:AbstractArray}, x::AbstractArray)
    @boundscheck size(x) == size(μ.x) || _throw_size_mismatch()
    x
end
@propagate_inbounds function checked_arg(
    ::_TupleOrNamedDirac{D},
    x::AbstractVector{<:Number},
) where {D}
    @boundscheck length(x) == D || _throw_size_mismatch()
    x
end

# Dirac measures have no degrees of freedom:
@inline transport_to_std(::Type{S}, ::Dirac, x) where {S<:StdMeasure} = SVector{0,Bool}()
@inline transport_from_std(::Type{S}, μ::Dirac, z::AbstractVector) where {S<:StdMeasure} =
    _transport_dirac_atom(μ.x)
@inline transport_from_std_with_rest(::Type{S}, μ::Dirac, z::AbstractVector) where {S<:StdMeasure} =
    transport_from_std(S, μ, z), z

# Flat numeric variates use the ordinary transport-result materialization.
# For structured atoms, copy each array component for each transported variate.
@inline _transport_dirac_atom(x::Union{Number,AbstractArray{<:Number}}) = x
@inline _transport_dirac_atom(x) = _copy_atom_arrays(x)
@inline _copy_atom_arrays(x) = x
@inline _copy_atom_arrays(x::AbstractArray{<:Number}) = copy(x)
@inline _copy_atom_arrays(x::Union{AbstractArray,Tuple,NamedTuple}) = map(_copy_atom_arrays, x)

# Transports between scalar point masses map the atom to the atom and give
# NaN elsewhere, like other transports outside the support of the source:
@inline transport_def(ν::Dirac{<:Real}, μ::Dirac{<:Real}, x) = _nan_outside(μ, x, float(ν.x))
batched_transport_def(ν::Dirac{<:Real}, μ::Dirac{<:Real}, X) = broadcast(x -> transport_def(ν, μ, x), X)

# Batched kernels cover Dirac measures with numbers and numeric arrays as
# flat variates, others have no declared variate rank:
const _FlatDirac = Dirac{<:Union{Number,AbstractArray{<:Number}}}

@inline batched_transport_to_std(::Type{S}, ::Dirac, ::Number) where {S<:StdMeasure} = SVector{0,Bool}()
function batched_transport_to_std(::Type{S}, μ::_FlatDirac, X::AbstractArray) where {S<:StdMeasure}
    n = length(_value_flatsize(μ.x))
    similar(X, Bool, (0, ntuple(i -> size(X, n + i), Val(ndims(X) - n))...))
end

function batched_transport_from_std(::Type{S}, μ::_FlatDirac, Z::AbstractArray) where {S<:StdMeasure}
    _const_variates(μ.x, Z)
end
@inline _const_variates(x::Number, ::AbstractVector) = x
@inline function _const_variates(x, Z::AbstractArray)
    _is_host_array(Z) && _has_fill_batch(x) ? _fill_batch(x, Base.tail(maybestatic_size(Z))) : _dense_const_variates(x, Z)
end
function _dense_const_variates(x, Z::AbstractArray)
    X = similar(Z, eltype(x), (size(x)..., Base.tail(size(Z))...))
    X .= x
    return X
end

@inline mspace_ndims(::Type{<:Dirac{<:AbstractArray{<:Number,N}}}) where {N} = N

# Batches of array variates: all elements of a variate must match.
function batched_logdensityof_impl(μ::Dirac{<:AbstractArray{<:Number,N}}, X::AbstractArray) where {N}
    matches = _all_leading(X .== μ.x, static(N))
    ifelse.(matches, zero(_logd_numtype(X)), _neg_inf_logd(X))
end
# Broadcasts over zero-dimensional arrays only give numbers:
@inline _all_leading(A::AbstractArray, n::StaticInteger) = all_leading_dims(A, n)
@inline _all_leading(b::Bool, ::StaticInteger{0}) = b
function batched_logdensity_def(μ::Dirac{<:AbstractArray{<:Number}}, X::AbstractArray)
    _zero_logd_batch(X, static(ndims(μ.x)))
end

Adapt.adapt_structure(to, μ::Dirac) = Dirac(Adapt.adapt(to, μ.x))

# Counting measures and point masses (also on arrays) are atomic roots, they
# agree with each other where both have mass and are singular relative to
# Lebesgue measure:
@inline _root_kind(::Union{Counting,CountingBase,Dirac}) = _AtomicRoot()

@inline _ref_descriptor(::Type{Dirac{Union{}}}) = _UnknownRef()
@inline _ref_descriptor(::Type{<:Dirac{<:Number}}) = _UnitCountingRef{0}()
@inline _ref_descriptor(::Type{<:Dirac{A}}) where {A<:AbstractArray} =
    _dirac_array_ref(A)
@inline _ref_descriptor(::Type{<:Dirac{T}}) where {T<:Tuple} =
    _dirac_tuple_ref(T, Val(nothing))
@inline _ref_descriptor(
    ::Type{<:Dirac{NamedTuple{names,T}}},
) where {names,T<:Tuple} = _dirac_tuple_ref(T, Val(names))

@generated function _dirac_array_ref(::Type{A}) where {A<:AbstractArray}
    (A === Union{} || A isa Union || !(eltype(A) <: Number)) && return :(_UnknownRef())
    S = A
    while S !== Any
        u = Base.unwrap_unionall(S)
        if u isa DataType && u.name === Base.unwrap_unionall(AbstractArray).name
            P = u.parameters[2]
            return P isa Int ? :(_UnitCountingRef{$P}()) : :(_UnknownRef())
        end
        S = supertype(S)
    end
    return :(_UnknownRef())
end

@generated function _dirac_tuple_ref(::Type{T}, ::Val{names}) where {T<:Tuple,names}
    T isa DataType || return :(_UnknownRef())
    (names === nothing || names isa Tuple{Vararg{Symbol}}) || return :(_UnknownRef())
    params = T.parameters
    D = length(params)
    if 1 <= D <= 63 && !any(Base.isvarargtype, params) && all(p -> p <: Number, params)
        mask = (UInt64(1) << D) - UInt64(1)
        :(_ProductStratumRef{$D,$(QuoteNode(names)),$mask}())
    else
        :(_UnknownRef())
    end
end
@inline _root_insupport(μ::Dirac, x) = _insupport_mask(insupportof(μ, x))
