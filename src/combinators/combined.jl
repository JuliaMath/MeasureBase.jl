"""
    MeasureBase.tpmeasure_split_combined(f_c, α::AbstractMeasure, ab)

Splits a combined value `ab` that originated from combining a point `a`
from the space of a measure `α` with a point `b` from the space of
another measure `β` via `ab = f_c(a, b)`.

Returns a semantic equivalent of
`(MeasureBase.transportmeasure(α, a), a, b)`.

With `a_orig = rand(α)`, `b_orig = rand(β)` and
`ab = f_c(a_orig, b_orig)`, the following must hold true:

```julia
tpm_α, a, b = tpmeasure_split_combined(f_c, α, ab)
a ≈ a_orig && b ≈ b_orig
```
"""
function tpmeasure_split_combined end

function tpmeasure_split_combined(f_c, α::AbstractMeasure, ab)
    a, b = _generic_split_combined(f_c, α, ab)
    return transportmeasure(α, a), a, b
end

@inline _generic_split_combined(::typeof(tuple), ::AbstractMeasure, x::Tuple{Vararg{Any,2}}) = x
@inline _generic_split_combined(::Type{Pair}, ::AbstractMeasure, ab::Pair) = (ab...,)

function _generic_split_combined(f_c::FC, α::AbstractMeasure, ab) where {FC}
    _split_variate_byvalue(f_c, testvalue(α), ab)
end

# Streams are split by the declared variate size of `α` where it is known,
# `a` then has the layout of the variates of `α`:
function _generic_split_combined(::typeof(vcat), α::AbstractMeasure, ab::AbstractVector)
    a, rest = _split_stream_byvalue(α, ab, mspace_flatsize(α))
    return _stream_variate(α, a), rest
end
@inline _split_stream_byvalue(::AbstractMeasure, ab::AbstractVector, sz::SizeLike) = _consume_from_stream(ab, sz)
@inline _split_stream_byvalue(α::AbstractMeasure, ab::AbstractVector, ::NoMSpaceElementSize) = _split_variate_byvalue(vcat, testvalue(α), ab)
_split_stream_byvalue(α::Union{ProductMeasure,PowerMeasure,AbstractWeightedMeasure}, ab::AbstractVector, ::NoMSpaceElementSize) =
    _relative_stream_part(α, ab)

_split_variate_byvalue(::typeof(vcat), test_a::AbstractVector, ab::AbstractVector) =
    maybestatic_split(ab, maybestatic_length(test_a))

_split_variate_byvalue(::typeof(vcat), ::Number, ab::AbstractVector) =
    _consume_from_stream(ab, ())

_split_variate_byvalue(::typeof(vcat), ::NTuple{N,Any}, ab::Tuple) where {N} =
    _split_after(ab, Val{N}())

# Base measures in a relative density may declare names but have no test value.
_mspace_names(μ::AbstractWeightedMeasure) = _mspace_names(basemeasure(μ))
function _generic_split_combined(::typeof(merge), α::AbstractMeasure, ab::NamedTuple)
    _split_after(ab, Val(_mspace_names(α)))
end

@noinline function _split_variate_byvalue(f_c, ::Any, ::Any)
    throw(ArgumentError("Can't split variates combined by functions of type $(nameof(typeof(f_c))), specialize MeasureBase.tpmeasure_split_combined"))
end


@doc raw"""
    mcombine(f_c, α::AbstractMeasure, β::AbstractMeasure)

Combines two measures `α` and `β` to a combined measure via a point
combination function `f_c`.

`f_c` must combine a given point `a` from the space of measure `α` with a
given point `b` from the space of measure `β` to a single value
`ab = f_c(a, b)` in the space of the combined measure
`μ = mcombine(f_c, α, β)`.

The combined measure has the mathematical interpretation (on sets
$$A$$ and $$B$$)

```math
\mu(f_c(A, B)) = \alpha(A)\, \beta(B)
```

so `massof(μ) == massof(α) * massof(β)`. The projections
`mcombine(OneTwoMany.firstarg, α, β)` and `mcombine(OneTwoMany.secondarg, α, β)`
are `α` resp. `β` weighted by the mass of the other measure. If that mass is
unknown, the projection has an unknown mass and no density.

For `merge`, the two named tuples must have disjoint field names.
Construction checks declared names. Combining the draws checks the
actual names.

The parts of a `CombinedMeasure` are available via
[`MeasureBase.combinedmeasures`](@ref) and [`MeasureBase.valuecombinator`](@ref).
"""
function mcombine end
export mcombine

@inline function mcombine(f_c, α::AbstractMeasure, β::AbstractMeasure)
    _generic_mcombine_impl_stage1(f_c, α, β)
end

@inline function mcombine(::typeof(merge), α::AbstractMeasure, β::AbstractMeasure)
    _check_merge_names(_merge_names(α), _merge_names(β))
    _generic_mcombine_impl_stage1(merge, α, β)
end

# Named products can simplify to weighted measures or point masses. Only
# inspect declared names here, since bind kernels can depend on the draw.
_merge_names(::Any) = ()
_merge_names(x::NamedTuple) = keys(x)
_merge_names(μ::Dirac) = _merge_names(μ.x)
_merge_names(μ::AbstractProductMeasure) = _merge_names(marginals(μ))
_merge_names(μ::AbstractWeightedMeasure) = _merge_names(basemeasure(μ))
function _check_merge_names(a, b)
    any(in(b), a) && _throw_overlapping_names(intersect(a, b))
end

@inline _generic_mcombine_impl_stage1(f_c::typeof(firstarg), α::AbstractMeasure, β::AbstractMeasure) =
    _projection(f_c, α, β, α, β)
@inline _generic_mcombine_impl_stage1(f_c::typeof(secondarg), α::AbstractMeasure, β::AbstractMeasure) =
    _projection(f_c, α, β, β, α)

@inline function _projection(f_c, α, β, kept, dropped)
    mass = massof(dropped)
    mass isa AbstractUnknownMass && return _generic_mcombine_impl_stage2(f_c, α, β)
    mass isa StaticFloat64{1.0} && return kept
    return weightedmeasure(_normalizing_logmass(dropped, mass), kept)
end

@inline function _generic_mcombine_impl_stage1(::typeof(tuple), α::AbstractMeasure, β::AbstractMeasure)
    productmeasure((α, β))
end

@inline function _generic_mcombine_impl_stage1(
    f_c::Union{typeof(vcat),typeof(merge)},
    α::AbstractProductMeasure,
    β::AbstractProductMeasure,
)
    _mcombine_product_shortcut(f_c, marginals(α), marginals(β), α, β)
end

# Products of scalar-variate marginals concatenate into a single product,
# the variates of other products are streams:
function _mcombine_product_shortcut(::typeof(vcat), ma::AbstractVector{T}, mb::AbstractVector{T}, α, β) where {T}
    if isconcretetype(T) && mspace_ndims(T) === 0
        productmeasure(vcat(ma, mb))
    else
        _generic_mcombine_impl_stage2(vcat, α, β)
    end
end
function _mcombine_product_shortcut(::typeof(merge), ma::NamedTuple, mb::NamedTuple, α, β)
    productmeasure(merge(ma, mb))
end
@noinline _throw_overlapping_names(names) =
    throw(ArgumentError("Can't merge products of measures with overlapping names $names"))
_mcombine_product_shortcut(f_c, ma, mb, α, β) = _generic_mcombine_impl_stage2(f_c, α, β)

@inline function _generic_mcombine_impl_stage1(f_c, α::AbstractMeasure, β::AbstractMeasure)
    _generic_mcombine_impl_stage2(f_c, α, β)
end

@inline function _generic_mcombine_impl_stage2(f_c, α::AbstractMeasure, β::AbstractMeasure)
    FC, MA, MB = Core.Typeof(f_c), Core.Typeof(α), Core.Typeof(β)
    CombinedMeasure{FC,MA,MB}(f_c, α, β)
end

@inline function _generic_mcombine_impl_stage2(f_c, α::Dirac, β::Dirac)
    Dirac(f_c(α.x, β.x))
end

@inline function _generic_mcombine_impl_stage2(::typeof(vcat), α::_FlatDirac, β::_FlatDirac)
    Dirac(_vcat_streams(α.x, β.x))
end


"""
    struct CombinedMeasure <: AbstractMeasure

Represents a combination of two measures.

User code should not create instances of `CombinedMeasure` directly, but
should call [`mcombine(f_c, α, β)`](@ref) instead.
"""
struct CombinedMeasure{FC,MA<:AbstractMeasure,MB<:AbstractMeasure} <: AbstractMeasure
    f_c::FC
    α::MA
    β::MB
end

_merge_names(μ::CombinedMeasure{typeof(merge)}) = (_merge_names(μ.α)..., _merge_names(μ.β)...)


"""
    MeasureBase.combinedmeasures(μ::CombinedMeasure)

Returns the measures `(α, β)` that went into the combined measure
`μ = mcombine(f_c, α, β)`.

See [`mcombine`](@ref) and [`MeasureBase.valuecombinator`](@ref).
"""
function combinedmeasures end

combinedmeasures(μ::CombinedMeasure) = (μ.α, μ.β)


"""
    MeasureBase.valuecombinator(μ::CombinedMeasure)
    MeasureBase.valuecombinator(μ::MeasureBase.Bind)
    MeasureBase.valuecombinator(f_k::MeasureBase.MKernel)

Returns the value combination function `f_c` of a combined measure
`mcombine(f_c, α, β)`, a bind `mbind(f_β, α, f_c)` or a transition kernel
`mkernel(f_β, f_c)`.

See [`mcombine`](@ref), [`mbind`](@ref) and [`mkernel`](@ref).
"""
function valuecombinator end

valuecombinator(μ::CombinedMeasure) = μ.f_c

@inline function preferred_stdmeasure(::Type{<:CombinedMeasure{<:Any,MA,MB}}) where {MA,MB}
    promote_stdmeasure(preferred_stdmeasure(MA), preferred_stdmeasure(MB))
end


@inline insupportof(μ::CombinedMeasure, ab) = NoFastInsupport{typeof(μ)}()

testvalue(::Type{T}, μ::CombinedMeasure) where {T} =
    _combine_variates(μ.f_c, testvalue(T, μ.α), testvalue(T, μ.β))

# Concatenating two atomic references preserves their unit point masses.
@inline function _root_kind(μ::CombinedMeasure{typeof(vcat)})
    kind = _common_root_kind(combinedmeasures(μ))
    return kind isa _AtomicRoot ? kind : _OtherRoot()
end

# A zero density need not exclude a boundary point. Resolve both component
# supports before descending to their unmasked density definitions.
function _relative_support(μ::CombinedMeasure, ab)
    a, b = _support_parts(μ.f_c, μ.α, ab)
    _relative_support(μ.α, a) & _secondary_support(μ.f_c, μ.β, b)
end

function _support_parts(f_c, α, ab)
    _, a, b = tpmeasure_split_combined(f_c, α, ab)
    return a, b
end
_support_parts(f_c::Union{typeof(tuple),Type{Pair}}, α, ab) = _generic_split_combined(f_c, α, ab)
_secondary_support(f_c, β, b) = _relative_support(β, b)

# In a flat stream even the final part needs its variate shape restored.
function _support_parts(::typeof(vcat), α, ab::AbstractVector)
    a, rest = _relative_stream_part(α, ab)
    return _stream_variate(α, a), rest
end
function _secondary_support(::typeof(vcat), β, rest::AbstractVector)
    b, tail = _relative_stream_part(β, rest)
    isempty(tail) || _throw_stream_too_long()
    return _relative_support(β, b)
end
_relative_stream_part(μ::AbstractWeightedMeasure, x) = _relative_stream_part(basemeasure(μ), x)
function _relative_stream_part(μ, x)
    sz = mspace_flatsize(μ)
    sz isa SizeLike && return _consume_from_stream(x, sz)
    _, a, rest = logdensityof_with_rest(μ, x)
    return a, rest
end

@inline function mspace_flatsize(μ::CombinedMeasure{typeof(vcat)})
    _vcat_flatsize(mspace_flatsize(μ.α), mspace_flatsize(μ.β))
end

@inline _vcat_flatsize(a::SizeLike, b::SizeLike) = canonical_size((size2length(a) + size2length(b),))
@inline _vcat_flatsize(a::NoMSpaceElementSize, ::SizeLike) = a
@inline _vcat_flatsize(::SizeLike, b::NoMSpaceElementSize) = b
@inline _vcat_flatsize(a::NoMSpaceElementSize, ::NoMSpaceElementSize) = a

massof(μ::CombinedMeasure) = _recover_mass(μ, _mass_factor(massof(μ.α)) * _mass_factor(massof(μ.β)))
_sampling_logmass(μ::CombinedMeasure) = _add_logdensities(_sampling_logmass(μ.α), _sampling_logmass(μ.β))
_normalizing_logmass(μ::CombinedMeasure, mass) = _sampling_logmass(μ)

_normalized_sampling_base(μ::CombinedMeasure) = CombinedMeasure(μ.f_c, normalize(μ.α), normalize(μ.β))
@inline _unweighted(μ::CombinedMeasure) = mcombine(μ.f_c, _unweighted(μ.α), _unweighted(μ.β))

@inline getdof(μ::CombinedMeasure) = getdof(μ.α) + getdof(μ.β)
@inline fast_dof(μ::CombinedMeasure) = fast_dof(μ.α) + fast_dof(μ.β)

# Bypass `checked_arg`, would require splitting ab:
@inline checked_arg(::CombinedMeasure, ab) = ab

mdomain(μ::CombinedMeasure) = combinesets(μ.f_c, mdomain(μ.α), mdomain(μ.β))

rootmeasure(μ::CombinedMeasure) = mcombine(μ.f_c, rootmeasure(μ.α), rootmeasure(μ.β))
@inline _pushfwd_root(μ::CombinedMeasure) = _pushfwd_root(μ.α) | _pushfwd_root(μ.β)
@inline _atomic_draw(μ::CombinedMeasure{typeof(vcat)}) = _atomic_draw(μ.α) || _atomic_draw(μ.β)
@inline _atomic_draw(::Type{<:CombinedMeasure{typeof(vcat),A,B}}) where {A,B} = _atomic_draw(A) || _atomic_draw(B)

basemeasure(μ::CombinedMeasure) = mcombine(μ.f_c, basemeasure(μ.α), basemeasure(μ.β))

# Combinations of the local measures of the components (e.g. of binds):
function localmeasure(μ::CombinedMeasure, ab)
    tpm_α, _, b = tpmeasure_split_combined(μ.f_c, μ.α, ab)
    _generic_mcombine_impl_stage2(μ.f_c, tpm_α, localmeasure(μ.β, b))
end

function logdensity_def(μ::CombinedMeasure, ab)
    # Use tpmeasure_split_combined to avoid duplicate calculation of transportmeasure(α):
    tpm_α, a, b = tpmeasure_split_combined(μ.f_c, μ.α, ab)
    return logdensity_def(tpm_α, a) + logdensity_def(μ.β, b)
end

# Streams are split by the declared variate sizes of the components, also
# for base measures without test values:
function logdensity_def(μ::CombinedMeasure{typeof(vcat)}, ab::AbstractVector)
    a, x2 = _relative_stream_part(μ.α, ab)
    b, x_rest = _relative_stream_part(μ.β, x2)
    isempty(x_rest) || _throw_stream_too_long()
    return logdensity_def(μ.α, a) + logdensity_def(μ.β, b)
end

# Density evaluation consumes the variate parts of both component measures
# in a single pass, using the with-rest protocol for value-dependent
# variate sizes:

logdensityof_impl(μ::CombinedMeasure, ab) = _combined_ld_impl(μ.f_c, μ, ab)

unsafe_logdensityof(μ::CombinedMeasure, ab) = logdensityof_impl(μ, ab)

function _combined_ld_impl(::typeof(tuple), μ::CombinedMeasure, ab::Tuple{Vararg{Any,2}})
    _add_logdensities(logdensityof(μ.α, ab[1]), logdensityof(μ.β, ab[2]))
end

function _combined_ld_impl(::Type{Pair}, μ::CombinedMeasure, ab::Pair)
    _add_logdensities(logdensityof(μ.α, ab.first), logdensityof(μ.β, ab.second))
end

function _combined_ld_impl(::typeof(vcat), μ::CombinedMeasure, ab::AbstractVector)
    _point_result(_materialize(_combined_batched_ld(μ, ab, static(true))), μ)
end

function _combined_ld_impl(::typeof(merge), μ::CombinedMeasure, ab::NamedTuple)
    ℓ, _, x_rest = logdensityof_with_rest(μ, ab)
    isempty(x_rest) || _throw_stream_too_long()
    return ℓ
end

# Projections are only combined measures if the mass of the dropped measure
# is unknown:
@noinline function _combined_ld_impl(::Union{typeof(firstarg),typeof(secondarg)}, ::CombinedMeasure, ::Any)
    throw(ArgumentError("Projection of a measure of unknown mass has no density"))
end

function _combined_ld_impl(f_c, μ::CombinedMeasure, ab)
    tpm_α, a, b = tpmeasure_split_combined(f_c, μ.α, ab)
    return _add_logdensities(logdensityof(tpm_α, a), logdensityof(μ.β, b))
end

@inline mspace_ndims(::Type{<:CombinedMeasure{typeof(vcat)}}) = 1
@inline function fixed_stream_size(::Type{<:CombinedMeasure{<:Any,MA,MB}}) where {MA,MB}
    fixed_stream_size(MA) & fixed_stream_size(MB)
end

# Batches of vcat-combined variates are batches of streams: with fixed
# component sizes the whole batch is consumed in fused operations,
# otherwise stream by stream.
@inline function batched_logdensityof_impl(μ::CombinedMeasure{typeof(vcat)}, X::AbstractArray)
    _combined_batched_ld(μ, X, fixed_stream_size(μ))
end
function _combined_batched_ld(μ::CombinedMeasure, X::AbstractArray, ::True)
    ℓ, X_rest = batched_logdensityof_with_rest(μ, X, ())
    size(X_rest, 1) == 0 || _throw_stream_too_long()
    return ℓ
end
_combined_batched_ld(μ::CombinedMeasure, X::AbstractVector, ::False) = _combined_batched_ld(μ, X, static(true))
_combined_batched_ld(μ::CombinedMeasure, X::AbstractArray, ::False) = _streamwise_ld(logdensityof_impl, μ, X)

function batched_logdensityof_with_rest(μ::CombinedMeasure{typeof(vcat)}, X::AbstractArray, ::Tuple{})
    _combined_ld_with_rest(μ, X)
end
batched_logdensityof_with_rest(μ::CombinedMeasure{typeof(vcat)}, x::AbstractVector, ::Tuple{}) = _combined_ld_with_rest(μ, x)
function _combined_ld_with_rest(μ::CombinedMeasure, X::AbstractArray)
    ℓ_a, X2 = batched_logdensityof_with_rest(μ.α, X, ())
    ℓ_b, X_rest = batched_logdensityof_with_rest(μ.β, X2, ())
    return _lazy_add(ℓ_a, ℓ_b), X_rest
end

# Several variates per stream interleave the component parts, so the rows
# of each variate are split by the fixed component sizes:
function batched_logdensityof_with_rest(μ::CombinedMeasure{typeof(vcat)}, X::AbstractArray, sz::SizeLike)
    n_a, n_b = _fixed_stream_length(μ.α), _fixed_stream_length(μ.β)
    X_μ, X_rest = _batched_split(X, _chunk_rows(n_a + n_b, sz))
    X_v = maybestatic_reshape(X_μ, (n_a + n_b, size_tuple(sz)..., Base.tail(_batch_dims(X_μ))...))
    X_a, X_b = _batched_split(X_v, n_a)
    ℓ_a, _ = batched_logdensityof_with_rest(μ.α, X_a, ())
    ℓ_b, _ = batched_logdensityof_with_rest(μ.β, X_b, ())
    return _lazy_add(ℓ_a, ℓ_b), X_rest
end

@inline _fixed_stream_length(μ) = _fixed_stream_length(μ, mspace_flatsize(μ))
@inline _fixed_stream_length(μ::CombinedMeasure{typeof(vcat)}) = _fixed_stream_length(μ.α) + _fixed_stream_length(μ.β)
@inline _fixed_stream_length(μ, sz::SizeLike) = size2length(sz)
@noinline function _fixed_stream_length(μ, ::NoMSpaceElementSize)
    throw(ArgumentError("Consuming several variates per stream requires measures of type $(nameof(typeof(μ))) to have a known variate size"))
end

function logdensityof_with_rest(μ::CombinedMeasure{typeof(vcat)}, x::AbstractVector)
    ℓ_a, a, x2 = logdensityof_with_rest(μ.α, x)
    ℓ_b, b, x_rest = logdensityof_with_rest(μ.β, x2)
    x_μ, _ = maybestatic_split(x, maybestatic_length(x) - maybestatic_length(x_rest))
    return _add_logdensities(ℓ_a, ℓ_b), x_μ, x_rest
end

# Batches of merge-combined variates are named tuples of batches, split by
# the names of the first component:
for (bhead, head) in [(:batched_logdensityof_impl, :logdensityof_impl), (:batched_logdensity_def, :logdensity_def)]
    @eval function $bhead(μ::CombinedMeasure{typeof(merge)}, X::NamedTuple)
        X_α, X_β = _split_after(X, Val(_mspace_names(μ.α)))
        _lazy_add(_batched_kernel($head, μ.α, X_α), _batched_kernel($head, μ.β, X_β))
    end
end

function logdensityof_with_rest(μ::CombinedMeasure{typeof(merge)}, x::NamedTuple)
    ℓ_a, a, x2 = logdensityof_with_rest(μ.α, x)
    ℓ_b, b, x_rest = logdensityof_with_rest(μ.β, x2)
    return _add_logdensities(ℓ_a, ℓ_b), merge(a, b), x_rest
end


function rand_impl(ctx::_DrawSource, μ::CombinedMeasure)
    a = _draw_component(ctx, μ.α)
    b = _draw_component(ctx, μ.β)
    _combine_draws(ctx, μ.f_c, combinedmeasures(μ), a, b)
end

@inline _combine_draws(ctx, f_c, components, a, b) = _combine_variates(f_c, a, b)
@inline _combine_draws(ctx, ::typeof(vcat), components, a, b) =
    _vcat_streams_as(ctx, map(_draw_stream, (a, b), components), components)

@inline _draw_stream(x, μ) = _flat_stream(x)
@inline _draw_stream(x, μ::AbstractWeightedMeasure) = _draw_stream(x, basemeasure(μ))
@inline _draw_stream(x::Union{Tuple,NamedTuple}, μ::ProductMeasure) =
    map(_draw_stream, values(x), values(marginals(μ)))
@inline function _draw_stream(x::AbstractArray, μ::PowerMeasure)
    fixed_stream_size(μ) isa True || return _flat_stream(x)
    X = _flat_storage(x)
    if X isa Union{Tuple,NamedTuple} && first(_pwr_unwrap(μ)) isa ProductMeasure
        return _draw_stream_batch(X, μ)
    end
    return _flat_stream_nested(x, X)
end

@inline _draw_stream_batch(X, μ) = _as_stream_batch(X, μ)
@inline function _draw_stream_batch(X::Union{Tuple,NamedTuple}, μ)
    ν, _ = _pwr_unwrap(μ)
    map(_draw_stream_batch, values(X), values(marginals(ν)))
end

# Variates of vcat-combined measures are flat streams, nested variates of
# the components (e.g. of powers of measures with value-dependent sizes)
# are flattened:
@inline _combine_variates(f_c, a, b) = f_c(a, b)
@inline function _combine_variates(::typeof(merge), a::NamedTuple, b::NamedTuple)
    _check_merge_names(keys(a), keys(b))
    merge(a, b)
end
@inline _combine_variates(::typeof(vcat), a, b) = _vcat_streams(_flat_stream(a), _flat_stream(b))

# A flat stream needs one element type. Widen it if ordinary promotion
# would move an atom outside its support.
@inline _vcat_streams(xs...) = _vcat_streams_as(nothing, xs, map(_ -> nothing, xs))
@inline function _vcat_streams_as(ctx, xs, components, ::Type{T} = _stream_eltype(xs)) where {T}
    ys = _try_promote_draws(ctx, T, xs, components)
    isnothing(ys) || return vcat(map(_join_stream, ys, components)...)
    _draw_numbertype(T) <: Union{Float16,Float32} && return _vcat_streams_as(ctx, xs, components, promote_type(T, Float64))
    throw(ArgumentError("Cannot represent these variates exactly in a flat stream"))
end

# Check each leaf against its own marginal before concatenation loses the
# bounds needed to convert traced counts, even in an all-integer subproduct.
@inline _stream_eltype(x) = eltype(x)
@inline _stream_eltype(xs::Tuple) = promote_type(map(_stream_eltype, xs)...)

# Recover the type a flat draw uses before applying an elementwise map.
# Atoms keep their own types until concatenation promotes the stream.
@inline _stream_draw_type(μ::AbstractMeasure, T) = _stream_draw_type(typeof(μ), T)
@inline _stream_draw_type(::Type, T) = T
@inline _stream_draw_type(::Type{Dirac{X}}, T) where {X} = eltype(X)
@inline _stream_draw_type(::Type{Counting{S}}, T) where {S<:Union{AbstractVector,AbstractSet}} = eltype(S)
@inline _stream_draw_type(::Type{Counting{S}}, T) where {S<:Union{IntegerValues,BoundedInts}} = Int
@inline _stream_draw_type(::Type{<:WeightedMeasure{R,M}}, T) where {R,M} = _stream_draw_type(M, T)
@inline _stream_draw_type(::Type{<:NormalizedMeasure{M}}, T) where {M} = _stream_draw_type(M, T)
@inline _stream_draw_type(::Type{<:PowerMeasure{M}}, T) where {M} = _stream_draw_type(M, T)
@inline _stream_draw_type(::Type{<:CombinedMeasure{typeof(vcat),A,B}}, T) where {A,B} =
    promote_type(_stream_draw_type(A, T), _stream_draw_type(B, T))
@inline _stream_draw_type(::Type{<:Union{ProductMeasure{A},SuperpositionMeasure{A}}}, T) where {A<:AbstractArray} =
    _stream_draw_type(eltype(A), T)
@inline _stream_draw_type(::Type{<:Union{ProductMeasure{A},SuperpositionMeasure{A}}}, T) where {A<:Union{Tuple,NamedTuple}} =
    promote_type(map(m -> _stream_draw_type(m, T), fieldtypes(A))...)
@inline function _stream_draw_type(::Type{<:PushforwardMeasure{F,I,M}}, T) where {F,I,M}
    _atomic_draw(M) || return T
    S = _stream_draw_type(M, T)
    Y = _applied_type(F, mspace_ndims(M) === 0 ? S : Vector{S})
    return isconcretetype(Y) ? eltype(Y) : T
end

# An inner vcat has already joined its integers. During tracing only the
# component bounds can establish that all of them fit the outer stream.
function _preserves_values(ctx, μ::CombinedMeasure{typeof(vcat)}, T, x, y)
    _values_known(x) && return _preserves_values(ctx, nothing, T, x, y)
    return _preserves_values(ctx, μ.α, T, x, y) && _preserves_values(ctx, μ.β, T, x, y)
end

@inline _convert_draws(::Type{T}, xs::Tuple) where {T} = map(x -> _convert_draws(T, x), xs)
@inline function _draws_preserved(ctx, μ, xs::Tuple, ys::Tuple)
    ν, _ = _pwr_unwrap(μ)
    all(map((m, x, y) -> _draws_preserved(ctx, m, x, y), values(marginals(ν)), xs, ys))
end
@inline _join_stream(x, μ) = x
@inline function _join_stream(xs::Tuple, μ)
    ν, n = _pwr_unwrap(μ)
    rows = vcat(map(_join_stream, xs, values(marginals(ν)))...)
    iszero(n) && return rows
    return merge_leading_dims(rows, static(1) + n)
end

@inline _flat_stream(x::Number) = x
@inline _flat_stream(x::AbstractArray{<:Number}) = vec(x)
@inline _flat_stream(x::AbstractArray) = _flat_stream_nested(x, _flat_storage(x))
@inline _flat_stream_nested(::AbstractArray, x_flat::AbstractArray) = vec(x_flat)
_flat_stream_nested(x::AbstractArray, ::Any) = reduce(vcat, [_flat_stream(xi) for xi in x])
@inline _flat_stream(x::Union{Tuple,NamedTuple}) = _vcat_streams(map(_flat_stream, values(x))...)

batched_rand_impl(ctx::GenContext, μ::CombinedMeasure, sz::SizeLike) = _batched_rand_pointwise(ctx, μ, sz)

# Batches of merge-combined measures merge the named tuples of batches:
function batched_rand_impl(ctx::GenContext, μ::CombinedMeasure{typeof(merge)}, sz::SizeLike)
    _combine_variates(merge, batched_rand_impl(ctx, μ.α, sz), batched_rand_impl(ctx, μ.β, sz))
end

# Batches of vcat-combined measures are concatenated along the streams:
function batched_rand_impl(ctx::GenContext, μ::CombinedMeasure{typeof(vcat)}, sz::SizeLike)
    _combined_batched_rand(ctx, μ, sz, fixed_stream_size(μ))
end
function _combined_batched_rand(ctx::GenContext, μ::CombinedMeasure, sz::SizeLike, ::True)
    A = _draw_stream_batch(batched_rand_impl(ctx, μ.α, sz), μ.α)
    B = _draw_stream_batch(batched_rand_impl(ctx, μ.β, sz), μ.β)
    return _vcat_streams_as(ctx, (A, B), combinedmeasures(μ))
end
_combined_batched_rand(ctx::GenContext, μ::CombinedMeasure, sz::SizeLike, ::False) = _batched_rand_pointwise(ctx, μ, sz)


# Transport consumes the variate parts of both component measures in a
# single pass, analogous to density evaluation:

transport_to_std(::Type{S}, μ::CombinedMeasure, ab) where {S<:StdMeasure} = _combined_to_std(S, μ.f_c, μ, ab)

function _combined_to_std(::Type{S}, f_c, μ::CombinedMeasure, ab) where {S}
    tpm_α, a, b = tpmeasure_split_combined(f_c, μ.α, ab)
    vcat(_as_stdstream(transport_to_std(S, tpm_α, a)), _as_stdstream(transport_to_std(S, μ.β, b)))
end

function _combined_to_std(::Type{S}, ::Union{typeof(vcat),typeof(merge)}, μ::CombinedMeasure, ab) where {S}
    z, _, x_rest = transport_to_std_with_rest(S, μ, ab)
    if !isempty(x_rest)
        throw(ArgumentError("Variate too long during transport of a combined measure"))
    end
    return z
end

function transport_to_std_with_rest(::Type{S}, μ::CombinedMeasure{typeof(vcat)}, x::AbstractVector) where {S<:StdMeasure}
    z_a, _, x2 = transport_to_std_with_rest(S, μ.α, x)
    z_b, _, x_rest = transport_to_std_with_rest(S, μ.β, x2)
    x_μ, _ = maybestatic_split(x, maybestatic_length(x) - maybestatic_length(x_rest))
    return vcat(z_a, z_b), x_μ, x_rest
end

function transport_to_std_with_rest(::Type{S}, μ::CombinedMeasure{typeof(merge)}, x::NamedTuple) where {S<:StdMeasure}
    z_a, a, x2 = transport_to_std_with_rest(S, μ.α, x)
    z_b, b, x_rest = transport_to_std_with_rest(S, μ.β, x2)
    return vcat(z_a, z_b), merge(a, b), x_rest
end

function transport_from_std_with_rest(::Type{S}, μ::CombinedMeasure, z::AbstractVector) where {S<:StdMeasure}
    a, z2 = transport_from_std_with_rest(S, μ.α, z)
    b, z_rest = transport_from_std_with_rest(S, μ.β, z2)
    return _combine_variates(μ.f_c, a, b), z_rest
end

function transport_from_std(::Type{S}, μ::CombinedMeasure, z::AbstractVector) where {S<:StdMeasure}
    x, z_rest = transport_from_std_with_rest(S, μ, z)
    isempty(z_rest) || _throw_std_length_mismatch()
    return x
end


# Batches of vcat-combined variates are batches of streams: with fixed
# component sizes the whole batch is consumed in fused operations,
# otherwise stream by stream.

function batched_transport_to_std(::Type{S}, μ::CombinedMeasure{typeof(vcat)}, X::AbstractArray) where {S<:StdMeasure}
    _combined_batched_to_std(S, μ, X, fixed_stream_size(μ))
end
function _combined_batched_to_std(::Type{S}, μ::CombinedMeasure, X::AbstractArray, ::True) where {S}
    Z, X_rest = batched_transport_to_std_with_rest(S, μ, X, ())
    size(X_rest, 1) == 0 || _throw_stream_too_long()
    return Z
end
function _combined_batched_to_std(::Type{S}, μ::CombinedMeasure, x::AbstractVector, ::False) where {S}
    _combined_batched_to_std(S, μ, x, static(true))
end
function _combined_batched_to_std(::Type{S}, μ::CombinedMeasure, X::AbstractArray, ::False) where {S}
    _stack_mapped(x -> _combined_batched_to_std(S, μ, x, static(true)), sliced(X, Val(1)), X, float(eltype(X)), () -> (_empty_batch_dof(μ),))
end

function batched_transport_to_std_with_rest(::Type{S}, μ::CombinedMeasure{typeof(vcat)}, X::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _combined_to_std_with_rest(S, μ, X, sz)
end
function _combined_to_std_with_rest(::Type{S}, μ::CombinedMeasure, X::AbstractArray, ::Tuple{}) where {S}
    Z_a, X2 = batched_transport_to_std_with_rest(S, μ.α, X, ())
    Z_b, X_rest = batched_transport_to_std_with_rest(S, μ.β, X2, ())
    return vcat(Z_a, Z_b), X_rest
end

# Several variates per stream interleave the component parts, so the rows
# of each variate are split by the fixed component sizes:
function _combined_to_std_with_rest(::Type{S}, μ::CombinedMeasure, X::AbstractArray, sz::SizeLike) where {S}
    n_rows = _fixed_stream_length(μ.α) + _fixed_stream_length(μ.β)
    X_μ, X_rest = _batched_split(X, _chunk_rows(n_rows, sz))
    X_v = maybestatic_reshape(X_μ, (n_rows, size_tuple(sz)..., Base.tail(_batch_dims(X_μ))...))
    Z, _ = _combined_to_std_with_rest(S, μ, X_v, ())
    return _merge_multiplicity(Z, sz), X_rest
end

function batched_transport_from_std(::Type{S}, μ::CombinedMeasure{typeof(vcat)}, Z::AbstractArray) where {S<:StdMeasure}
    _combined_batched_from_std(S, μ, Z, fixed_stream_size(μ))
end
function _combined_batched_from_std(::Type{S}, μ::CombinedMeasure, Z::AbstractArray, ::True) where {S}
    X, Z_rest = batched_transport_from_std_with_rest(S, μ, Z, ())
    size(Z_rest, 1) == 0 || _throw_std_length_mismatch()
    return X
end
function _combined_batched_from_std(::Type{S}, μ::CombinedMeasure, z::AbstractVector, ::False) where {S}
    transport_from_std(S, μ, z)
end
function _combined_batched_from_std(::Type{S}, μ::CombinedMeasure, Z::AbstractArray, ::False) where {S}
    _stack_mapped(z -> transport_from_std(S, μ, z), sliced(Z, Val(1)), Z, eltype(Z), () -> _empty_batch_flatsize(μ))
end

function batched_transport_from_std_with_rest(::Type{S}, μ::CombinedMeasure{typeof(vcat)}, Z::AbstractArray, sz::SizeLike) where {S<:StdMeasure}
    _combined_from_std_with_rest(S, μ, Z, sz)
end
# Single streams yield a variate via the point protocol:
function _combined_from_std_with_rest(::Type{S}, μ::CombinedMeasure, z::AbstractVector, ::Tuple{}) where {S}
    transport_from_std_with_rest(S, μ, z)
end
function _combined_from_std_with_rest(::Type{S}, μ::CombinedMeasure, Z::AbstractArray, ::Tuple{}) where {S}
    _combined_batch_from_std_with_rest(S, μ, Z, fixed_stream_size(μ))
end
function _combined_batch_from_std_with_rest(::Type{S}, μ::CombinedMeasure, Z::AbstractArray, ::True) where {S}
    A, Z2 = batched_transport_from_std_with_rest(S, μ.α, Z, ())
    B, Z_rest = batched_transport_from_std_with_rest(S, μ.β, Z2, ())
    return _vcat_streams(_as_stream_batch(A, μ.α), _as_stream_batch(B, μ.β)), Z_rest
end
# Components without fixed variate sizes are consumed stream by stream:
function _combined_batch_from_std_with_rest(::Type{S}, μ::CombinedMeasure, Z::AbstractArray, ::False) where {S}
    isempty(sliced(Z, Val(1))) && return _empty_batch_from_std_with_rest(μ, Z)
    results = map(z -> transport_from_std_with_rest(S, μ, z), sliced(Z, Val(1)))
    return stacked(map(first, results)), stacked(map(last, results))
end
function _empty_batch_from_std_with_rest(μ, Z::AbstractArray)
    _, Z_rest = _batched_split(Z, _empty_batch_dof(μ))
    return similar(Z, (_empty_batch_flatsize(μ)..., Base.tail(size(Z))...)), Z_rest
end
function _combined_from_std_with_rest(::Type{S}, μ::CombinedMeasure, Z::AbstractArray, sz::SizeLike) where {S}
    _batched_from_std_bydof(S, μ, Z, sz, fast_dof(μ))
end

Adapt.adapt_structure(to, μ::CombinedMeasure) = mcombine(μ.f_c, Adapt.adapt(to, μ.α), Adapt.adapt(to, μ.β))
