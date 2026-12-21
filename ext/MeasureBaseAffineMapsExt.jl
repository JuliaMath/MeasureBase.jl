# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseAffineMapsExt

using MeasureBase
using MeasureBase: PushforwardMeasure, AdaptRootMeasure, PushfwdRootMeasure
using MeasureBase: StaticInteger
using AffineMaps: AbstractAffineMap, Mul, Add, Subtract, MulAdd, AddMul, InvMul, InvMulAdd, InvAddMul
using ChangesOfVariables: with_logabsdet_jacobian
using LinearAlgebra: diag, isdiag
import Statistics

# Affine maps treat matrices as batches of column vectors, so batches of
# vector variates are applied to their flat storage as `(n, :)` matrices:
function MeasureBase.batched_apply(f::AbstractAffineMap, X::AbstractArray{<:AbstractVector{<:Number}})
    _affine_on_columns(f, X, MeasureBase._flat_storage(X))
end
_affine_on_columns(f, ::AbstractArray, X::AbstractArray{<:Number}) = _columns_back(f(_as_columns(X)), X)
_affine_on_columns(f, X::AbstractArray, ::Any) = MeasureBase._stack_variates(map(f, X))

@inline _as_columns(x::AbstractVector) = x
@inline _as_columns(X::AbstractArray) = reshape(X, (size(X, 1), :))
@inline _columns_back(y::AbstractVector, ::AbstractVector) = y
@inline _columns_back(Y::AbstractMatrix, X::AbstractArray) = reshape(Y, (size(Y, 1), Base.tail(size(X))...))

const _AffinePushfwd{M,S} = PushforwardMeasure{<:AbstractAffineMap,<:AbstractAffineMap,M,S}

@inline function MeasureBase._pushfwd_preimage(ν::_AffinePushfwd{M,PushfwdRootMeasure}, y::AbstractVector{<:Number}) where {M}
    _affine_preimage(ν, y)
end
@inline function MeasureBase._batched_pushfwd_preimage(ν::_AffinePushfwd, Y, ::StaticInteger{1})
    _columns_back(_affine_preimage(ν, _as_columns(Y)), Y)
end

function _affine_preimage(ν, Y)
    if ν.f isa Mul{<:Number}
        return MeasureBase._elementwise_preimage(ν.origin, ν.f, ν.finv, Y)
    end
    X = ν.finv(Y)
    eltype(X) <: AbstractFloat || return X
    μ = ν.origin
    if !MeasureBase._integer_lattice(μ)
        if μ isa MeasureBase.CombinedMeasure{typeof(vcat)} && ν.f isa Mul{<:AbstractMatrix} &&
                MeasureBase.fixed_stream_size(μ) isa MeasureBase.True &&
                MeasureBase._pushfwd_root(μ) isa MeasureBase.True && isdiag(ν.f.A)
            return _diagonal_preimage(μ, diag(ν.f.A), Y, X)
        end
        return X
    end
    # A matrix can mix coordinates. Check the image of the whole candidate.
    K = round.(X)
    T = _integer_image_type(ν.f, eltype(K))
    if T <: AbstractFloat && T !== eltype(K)
        image = ν.f(T.(K))
    else
        image = ν.f(K)
    end
    return ifelse.(image .== Y, K, oftype.(K, NaN))
end

# Match the first operation on an integer draw, even when the image was
# stored in a wider stream. Keep non-finite inverse values representable.
_integer_image_type(f, T) = T
_integer_image_type(f::Union{Mul,MulAdd,InvMul,InvAddMul}, T) = eltype(f.A)
_integer_image_type(f::Union{Add,Subtract,AddMul,InvMulAdd}, T) = eltype(f.b)

# Diagonal maps preserve the separation of discrete and continuous coordinates.
function _diagonal_preimage(μ, d, Y, X)
    if μ isa MeasureBase.CombinedMeasure{typeof(vcat)}
        parts(A) = MeasureBase._batched_split(A, MeasureBase._fixed_stream_length(μ.α))
        return vcat(map(_diagonal_preimage, (μ.α, μ.β), parts(d), parts(Y), parts(X))...)
    end
    MeasureBase._integer_lattice(μ) || return X
    T = eltype(d)
    if T <: AbstractFloat && T !== eltype(X)
        valid = (d .* round.(X) .== Y) .| (d .* T.(round.(X)) .== Y)
        return ifelse.(valid, round.(X), oftype.(X, NaN))
    end
    return ifelse.(d .* round.(X) .== Y, round.(X), oftype.(X, NaN))
end

# Densities of affine pushforwards of vector variates use the per-column
# log-abs-det-Jacobians of the inverse map. Pushforwards that adapt the root
# measure have the root measure of their origin as their base measure, so
# both kernels use the full density of the origin:
for bhead in (:batched_logdensityof_impl, :batched_logdensity_def)
    @eval function MeasureBase.$bhead(ν::_AffinePushfwd{M,<:AdaptRootMeasure}, Y::AbstractArray) where {M}
        _affine_pushfwd_ld(ν, Y, MeasureBase._stream_ndims(ν))
    end
end
for (bhead, head) in [(:batched_logdensityof_impl, :logdensityof_impl), (:batched_logdensity_def, :logdensity_def)]
    @eval function MeasureBase.$bhead(ν::_AffinePushfwd{M,<:PushfwdRootMeasure}, Y::AbstractArray) where {M}
        X = MeasureBase._batched_pushfwd_preimage(ν, Y, MeasureBase._stream_ndims(ν))
        MeasureBase._batched_kernel(MeasureBase.$head, ν.origin, X)
    end
end

function _affine_pushfwd_ld(ν::PushforwardMeasure, Y::AbstractArray, ::StaticInteger{1})
    X2, ladj2 = with_logabsdet_jacobian(ν.finv, _as_columns(Y))
    ℓ = MeasureBase.batched_logdensityof_impl(ν.origin, _columns_back(X2, Y))
    return MeasureBase._lazy_combine_ladj(ℓ, _ladj_back(ladj2, Y))
end
_affine_pushfwd_ld(ν::PushforwardMeasure, Y::AbstractArray, k) = MeasureBase._default_batched_kernel(MeasureBase.logdensityof_impl, ν, Y, k)

@inline _ladj_back(ladj::Number, ::AbstractVector) = ladj
@inline _ladj_back(ladj::AbstractMatrix, Y::AbstractArray) = reshape(ladj, Base.tail(size(Y)))


# Moments of affine pushforwards follow from those of their origin,
# (co)variances for scalar and vector variates:
Statistics.mean(ν::_AffinePushfwd) = ν.f(Statistics.mean(ν.origin))
Statistics.var(ν::_AffinePushfwd) = _affine_var(ν, Statistics.var(ν.origin))
Statistics.cov(ν::_AffinePushfwd) = _affine_cov(ν, Statistics.var(ν.origin))

_affine_var(ν, v::Number) = _cov_through(ν.f, v)
_affine_var(ν, ::AbstractVector{<:Number}) = diag(Statistics.cov(ν))
_affine_var(ν, ::Any) = MeasureBase._no_moment(ν, :variance)
_affine_cov(ν, ::AbstractVector{<:Number}) = _cov_through(ν.f, Statistics.cov(ν.origin))
_affine_cov(ν, ::Any) = MeasureBase._no_moment(ν, :covariance)

_cov_through(f::Union{Mul,MulAdd,AddMul}, C) = f.A * C * f.A'
_cov_through(::Union{Add,Subtract}, C) = C
_cov_through(f::Union{InvMul,InvMulAdd,InvAddMul}, C) = (f.A \ C) / f.A'

end # module MeasureBaseAffineMapsExt
