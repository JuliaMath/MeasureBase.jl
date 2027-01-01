function Base.show(io::IO, μ::AbstractMeasure)
    io = IOContext(io, :compact => true)
    Pretty.pprint(io, μ)
end

export testvalue

"""
    testvalue([T::Type,] μ)

A deterministic variate in the support of `μ`, used for type and size
inference. A floating-point `T` selects the precision, `Float64` by
default. A measure may also support other sampling representations.

Test values may be lazy arrays (e.g. `Fill`s for powers), so functions
given to [`pushfwd`](@ref) should accept any `AbstractArray`.
"""
function testvalue end

@inline testvalue(μ) = testvalue(Float64, μ)

@inline testvalue(::Type{T}, μ) where {T} = rand(ConstantRNG(), T, μ)

testvalue(::Type{T}) where {T} = zero(T)

export rootmeasure

"""
    rootmeasure(μ::AbstractMeasure)

It's sometimes important to be able to find the fix point of a measure under
`basemeasure`. That is, to start with some measure and apply `basemeasure`
repeatedly until there's no change. That's what this does.
"""
@inline rootmeasure(μ) = last(basemeasure_sequence(μ))

function instance(::Type{T}) where {T}
    return getfield(T, :instance)::T
end

export basemeasure_depth

"""
    basemeasure_depth(μ)

The number of times that `basemeasure` is applied to `μ` to reach its root
measure ([`rootmeasure`](@ref)), as a static integer. The default stops
when the next base has the same type and compares equal under `isequal`.
If the next base has the same type and a different value, define the
depth explicitly, e.g. `basemeasure_depth(m::MyChain) = MeasureBase.static(m.depth)`.
"""
function basemeasure_depth end

@inline function basemeasure_depth(μ::M) where {M}
    b = basemeasure(μ)
    b === μ && return static(0)
    return b isa M ? _same_type_base_depth(μ, b) : static(1) + basemeasure_depth(b)
end
@inline function _same_type_base_depth(μ, b)
    isequal(μ, b) || throw(ArgumentError(
        "Define basemeasure_depth for a measure whose base has the same type and a different value.",
    ))
    return static(0)
end

"""
    basemeasure_sequence(m)

Construct the longest `Tuple` starting with `m` having each term as the base
measure of the previous term, and with no repeated entries.
"""
@inline function basemeasure_sequence(b_1)
    # Base measures can be expensive (think of a weight like `loggamma`), so each is computed only once.
    # The depth is needed only if a type repeats. Unrolled, because inference limits recursions.
    Base.Cartesian.@nexprs 8 i -> begin
        b_{i + 1} = basemeasure(b_i)
        if b_{i + 1} isa typeof(b_i)
            return (Base.Cartesian.@ntuple(i - 1, j -> b_j)..., _basemeasure_sequence(b_i, basemeasure_depth(b_i))...)
        end
    end
    return (Base.Cartesian.@ntuple(8, j -> b_j)..., basemeasure_sequence(b_9)...)
end
@generated function _basemeasure_sequence(μ, ::StaticInteger{N}) where {N}
    quote
        b_1 = μ
        Base.Cartesian.@nexprs $N i -> b_{i + 1} = basemeasure(b_i)
        return Base.Cartesian.@ntuple $(N + 1) b
    end
end

rmap(f, x) = f(x)

function rmap(f, t::Tuple)
    map(x -> rmap(f, x), t)
end

function rmap(f, nt::NamedTuple{N,T}) where {N,T}
    NamedTuple{N}(map(x -> rmap(f, x), values(nt)))
end

insupportof(m::AbstractMeasure) = Base.Fix1(insupportof, m)

using InverseFunctions: FunctionWithInverse

unwrap(f) = f
unwrap(f::FunctionWithInverse) = f.f

fcomp(f, g) = fchain(g, f)
fcomp(::typeof(identity), g) = g
fcomp(f, ::typeof(identity)) = f
fcomp(::typeof(identity), ::typeof(identity)) = identity

isneginf(x) = isinf(x) & (x < zero(x))
isneginf(x::StaticFloat64) = isneginf(dynamic(x))
isposinf(x) = isinf(x) & (x > zero(x))
isposinf(x::StaticFloat64) = isposinf(dynamic(x))

# `cond ? f_true() : f_false()` for plain booleans, so the value not selected
# is never computed. Other conditions (traced or on devices) select
# branch-free between both values, promoted to a common type (one may be a
# constant, the other traced):
@inline _select(cond::Bool, f_true::F, f_false::G) where {F,G} = cond ? f_true() : f_false()
@inline function _select(cond, f_true::F, f_false::G) where {F,G}
    ifelse(cond, promote(f_true(), f_false())...)
end
@inline _select(::True, f_true::F, ::Any) where {F} = f_true()
@inline _select(::False, ::Any, f_false::G) where {G} = f_false()

containsnan(x::Number) = isnan(x)
containsnan(x) = any(containsnan, x)


# ForwardDiffPullbacks dummy `fwddiff`, overloaded by
# ForwardDiffPullbacks extension when loaded:
@inline _fwddiff(f) = f


# Autodiff ignore:

@inline _adignore_call(f) = f()

macro _adignore(expr)
    :(_adignore_call(() -> $(esc(expr))))
end


"""
    MeasureBase.convert_realtype(::Type{T}, x) where {T<:Real}

Convert the floating-point numbers in `x` to `T`. Integers and dual numbers
pass through, and the structure of `x` (arrays, tuples, named tuples) is
preserved.
"""
function convert_realtype end

@inline convert_realtype(::Type{T}, x::T) where {T<:Real} = x
@inline convert_realtype(::Type{T}, x::AbstractFloat) where {T<:Real} = T(x)
@inline convert_realtype(::Type{T}, x::Number) where {T<:Real} = x
@inline convert_realtype(::Type{T}, x::AbstractArray{T}) where {T<:Real} = x
convert_realtype(::Type{T}, x::AbstractArray{<:AbstractFloat}) where {T<:Real} = T.(x)
@inline convert_realtype(::Type{T}, x::AbstractArray{<:Number}) where {T<:Real} = x
convert_realtype(::Type{T}, x::Union{Tuple,NamedTuple}) where {T<:Real} =
    map(Base.Fix1(convert_realtype, T), x)
convert_realtype(::Type{T}, x::AbstractArray) where {T<:Real} =
    map(Base.Fix1(convert_realtype, T), x)

# Regularized incomplete gamma and beta functions and their inverses, with
# the log-densities of the standard gamma and beta distributions for their
# derivatives. Implemented in the Distributions extension, differentiated
# in the autodiff extensions (see also `_gamma_cdf_dshape` and
# `_beta_cdf_dshape`):
function _gamma_cdf end
function _gamma_ccdf end
function _gamma_tails end
function _gamma_central_logtail end
function _gamma_quantile end
function _gamma_cquantile end
function _beta_cdf end
function _beta_cdf_pair end
function _beta_tails end
function _beta_central_logcdf end
function _beta_fraction_step end
function _beta_quantile end
function _beta_quantile_pair end
function _gamma_logpdf end
function _beta_logpdf end
function _dirichlet_logpdf end
function _multinomial_logpdf end
# For a zero weight, only a nonzero sensitivity contributes its infinite rate.
@inline _multinomial_logprob(p) = log(p)
@inline _multinomial_centered_logratio(q, ratio) = ratio
@inline _multinomial_logprob_delta(δ, p) = iszero(δ) ? zero(δ) : δ / p
function _gamma_cdf_impl end
function _gamma_ccdf_impl end
function _gamma_quantile_impl end
function _gamma_cquantile_impl end
function _beta_cdf_pair_impl end
function _beta_quantile_pair_impl end

# The dual number type among the arguments of such a function, `Nothing`
# for plain numbers (the ForwardDiff extension adds dual numbers):
@inline _dualtag() = Nothing
@inline _dualtag(::Number, rest::Number...) = _dualtag(rest...)
@inline _positive_finite(x) = isfinite(x) & (x > 0)
# Support and outcome decisions compare the observation's primal value.
@inline _count_value(x) = x

# Distributions implementation hooks, specialized for dual numbers in the
# ForwardDiff extension:
function _trafo_logcdf_impl end
function _trafo_logccdf_impl end
function _trafo_quantile_impl end
function _trafo_cquantile_impl end
function _dist_quantile end
function _dist_cquantile end
function _dist_call end
function _dist_params_numtype end

# Transports of univariate distributions to and from StdLogistic via their
# preferred standard measure, implemented in the Distributions extension
# (with ForwardDiff rules for reverse-mode AD in the ForwardDiffPullbacks
# extension):
function _to_logistic_via end
function _from_logistic_via end
