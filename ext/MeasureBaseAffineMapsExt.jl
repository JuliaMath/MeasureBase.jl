# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseAffineMapsExt

using MeasureBase
using MeasureBase: PushforwardMeasure, AdaptRootMeasure, PushfwdRootMeasure
using MeasureBase: StaticInteger
using AffineMaps: AbstractAffineMap, Mul, Add, Subtract, MulAdd, AddMul, InvMul, InvMulAdd, InvAddMul
using ChangesOfVariables: with_logabsdet_jacobian
using LinearAlgebra: diag, isdiag, lu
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

# Square affine maps preserve vector size. Computing a sample just to
# discover it can invoke a host sampler while tracing a density.
@inline function MeasureBase._known_flatsize(ν::_AffinePushfwd, ::MeasureBase._UndeclaredVarSize)
    if MeasureBase._stream_ndims(ν.origin) isa StaticInteger{1} && _preserves_vector_size(ν.f)
        return MeasureBase.mspace_flatsize(ν.origin)
    end
    return MeasureBase.mspace_flatsize(typeof(ν))
end
_preserves_vector_size(f) = false
_preserves_vector_size(::Union{Add,Subtract}) = true
const _MatrixMap = Union{Mul,InvMul,MulAdd,AddMul,InvMulAdd,InvAddMul}
_preserves_vector_size(f::_MatrixMap) =
    f.A isa Number || (f.A isa AbstractMatrix && size(f.A, 1) == size(f.A, 2))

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
    S = MeasureBase._draw_numbertype(eltype(X))
    isconcretetype(S) && MeasureBase._count_value(zero(S)) isa AbstractFloat || return X
    μ = ν.origin
    if !MeasureBase._integer_lattice(μ)
        ν.f isa Union{Add,Subtract,Mul,MulAdd,AddMul,InvMul,InvMulAdd,InvAddMul} || return X
        MeasureBase._atomic_draw(μ) && MeasureBase.fixed_stream_size(μ) isa MeasureBase.True || return X
        return _mixed_preimage(μ, ν.f, Y, X)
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

function _mixed_preimage(μ, f, Y, X)
    atoms = MeasureBase._map_preimage((m, x) -> !isnothing(m) && MeasureBase._atomic_draw(m), μ, X)
    K = MeasureBase._map_preimage(MeasureBase._atom_candidate, μ, X)
    T = MeasureBase._stream_draw_type(μ, eltype(X))
    valid, candidate = _affine_matches(f, Y, K, atoms, T)
    # A wider stream may contain the exact image of a narrower draw.
    for S in (Float32, Float16)
        R = MeasureBase._stream_draw_type(μ, S)
        if R === S && S !== T && eltype(X) <: AbstractFloat && precision(S) < precision(eltype(X))
            widened = .!valid .& all(S.(Y) .== Y; dims = 1)
            if any(widened)
                matched, narrow = _affine_matches(f, Y, K, atoms, S)
                candidate = ifelse.(widened .& matched, narrow, candidate)
                valid = valid .| (widened .& matched)
            end
        end
    end
    return ifelse.(valid, candidate, ifelse.(atoms, oftype.(X, NaN), X))
end

function _affine_matches(f, Y, K, atoms, T)
    C = T <: AbstractFloat && T !== eltype(K) ? T.(K) : K
    if f isa Union{Add,Subtract} || f.A isa Number || (f.A isa AbstractMatrix && isdiag(f.A))
        return all(.!atoms .| (f(C) .== Y); dims = 1), C
    end
    if !(f.A isa AbstractMatrix) || isempty(Y) || !MeasureBase._is_host_array(C)
        return all(f(C) .== Y; dims = 1), C
    end
    solve = f isa Union{InvMul,InvMulAdd,InvAddMul}
    rows, free = _coupled_axes(solve ? transpose(f.A) : f.A, first(eachcol(atoms)))
    # Keep the refined coordinate for scoring, including at support boundaries.
    candidate = copyto!(similar(C), C)
    valid = map(eachcol(Y), eachcol(candidate)) do y, k
        _coupled_match!(f, y, k, rows, free, solve)
    end
    return reshape(valid, (1, Base.tail(size(Y))...)), candidate
end

# Ignore continuous blocks disconnected from the atomic inputs.
function _coupled_axes(A, atomic)
    links = .!iszero.(A)
    cols = atomic
    rows = (links * cols) .> 0
    for _ in eachindex(atomic)
        cols = (transpose(links) * rows) .> 0
        reached = (links * cols) .> 0
        reached == rows && break
        rows = reached
    end
    return rows, cols .& .!atomic
end

function _coupled_match!(f, y, c, rows, free, solve)
    image = f(c)
    errors = count(rows .& (image .!= y))
    iszero(errors) && return true
    eltype(c) <: AbstractFloat || return false
    for j in eachindex(free)
        free[j] || continue
        x = c[j]
        refined = _refine_coordinate!(f, y, c, j, solve, image)
        remaining = count(rows .& (refined .!= y))
        iszero(remaining) && return true
        if remaining < errors
            errors, image = remaining, refined
            continue
        end
        c[j] = x
    end
    return false
end

# Roundoff in a free coordinate can move an atomic image by one ulp.
# Refine the inverse along that coordinate with all atoms fixed.
function _refine_coordinate!(f, y, c, j, solve, image)
    slope = solve ? f.A \ (eachindex(c) .== j) : f.A[:, j]
    rows = .!iszero.(slope)
    lo, hi = oftype(c[j], -Inf), oftype(c[j], Inf)
    for _ in 1:precision(eltype(c))
        i = findlast(rows .& (image .!= y))
        isnothing(i) && break
        # If only the first entry of a solve differs, use its residual in A*y.
        δ = y[i] - image[i]
        step = solve && i == 1 ? δ * f.A[j, i] : δ / slope[i]
        isfinite(step) && !iszero(step) || break
        if step > 0
            lo = nextfloat(c[j])
        else
            hi = prevfloat(c[j])
        end
        lo <= hi || break
        if isfinite(lo) && isfinite(hi)
            c[j] = lo + (hi - lo) / 2
        else
            c[j] = clamp(c[j] + step, lo, hi)
        end
        image = f(c)
    end
    return image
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

# Generic logabsdet indexes the factors one entry at a time. On a device,
# reuse the solve's LU factors and reduce the diagonal on the device.
_affine_with_ladj(f, Y) = with_logabsdet_jacobian(f, Y)
function _affine_with_ladj(f::_MatrixMap, Y::AbstractVecOrMat{T}) where {T<:Union{Float32,Float64}}
    A = f.A
    if !(A isa DenseMatrix{T}) || MeasureBase._is_host_array(A) || size(A, 1) != size(A, 2)
        return with_logabsdet_jacobian(f, Y)
    end
    F = lu(A)
    inverse = f isa Union{InvMul,InvMulAdd,InvAddMul}
    X = _apply_factored(f, F, Y)
    # Row permutations have determinant of unit magnitude. One constant
    # suffices for all columns, even when the batch has several axes.
    d = diag(F.factors)
    logabs(x) = inverse ? -log(abs(x)) : log(abs(x))
    ladj = Y isa AbstractVector ? sum(logabs, d) : sum(logabs, d; dims = 1)
    return X, ladj
end
_apply_factored(f, F, Y) = f(Y)
_apply_factored(::InvMul, F, Y) = F \ Y
_apply_factored(f::InvMulAdd, F, Y) = InvMulAdd(F, f.b)(Y)
_apply_factored(f::InvAddMul, F, Y) = InvAddMul(f.b, F)(Y)

function _affine_pushfwd_ld(ν::PushforwardMeasure, Y::AbstractArray, ::StaticInteger{1})
    X2, ladj2 = _affine_with_ladj(ν.finv, _as_columns(Y))
    ℓ = MeasureBase.batched_logdensityof_impl(ν.origin, _columns_back(X2, Y))
    return MeasureBase._lazy_combine_ladj(ℓ, _ladj_back(ladj2, Y))
end
_affine_pushfwd_ld(ν::PushforwardMeasure, Y::AbstractArray, k) = MeasureBase._default_batched_kernel(MeasureBase.logdensityof_impl, ν, Y, k)

@inline _ladj_back(ladj::Number, ::AbstractVector) = ladj
@inline _ladj_back(ladj::AbstractVector, ::AbstractArray) = ladj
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
