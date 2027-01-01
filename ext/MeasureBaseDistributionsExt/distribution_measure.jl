# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).


const DistributionMeasure{F<:VariateForm,S<:ValueSupport,D<:Distribution{F,S}} = AsMeasure{D}

@inline MeasureBase.AbstractMeasure(obj::Distribution) = AsMeasure{typeof(obj)}(obj)
@inline Base.convert(::Type{AbstractMeasure}, obj::Distribution) = AbstractMeasure(obj)

@inline Distributions.Distribution(m::DistributionMeasure) = m.obj
@inline Distributions.Distribution{F}(m::DistributionMeasure{F}) where {F<:VariateForm} = Distribution(m)
@inline Distributions.Distribution{F,S}(m::DistributionMeasure{F,S}) where {F<:VariateForm,S<:ValueSupport} = Distribution(m)

@inline Base.convert(::Type{Distribution}, m::DistributionMeasure) = Distribution(m)
@inline Base.convert(::Type{Distribution{F}}, m::DistributionMeasure{F}) where {F<:VariateForm} = Distribution(m)
@inline Base.convert(::Type{Distribution{F,S}}, m::DistributionMeasure{F,S}) where {F<:VariateForm,S<:ValueSupport} = Distribution(m)


# Distributions' samplers run on host compute units and draw in the
# precision of the distribution parameters. Where that is lower than the
# precision of the context, and on other compute units, variates are
# generated from standard variates of the context precision via the
# transports. Draws of continuous distributions without standard transports
# are converted to the context precision afterwards, only their type
# follows the context then. Atoms of discrete distributions stay exact.
function MeasureBase.rand_impl(ctx::GenContext, m::DistributionMeasure)
    d = m.obj
    if _native_rand(ctx, d)
        _native_draw(get_precision(ctx), d, _dist_rand(get_rng(ctx), d))
    else
        _nonnative_rand(ctx, m, ())
    end
end

function MeasureBase.batched_rand_impl(ctx::GenContext, m::DistributionMeasure, sz::SizeLike)
    d = m.obj
    if _native_rand(ctx, d)
        _flat_powrand(get_rng(ctx), get_precision(ctx), d, sz)
    else
        _nonnative_rand(ctx, m, sz)
    end
end

# Distributions without standard transports only have Distributions'
# samplers, which run on the host. Other compute units need a sampler that
# runs on them, like the ones in discrete_samplers.jl:
function _nonnative_rand(ctx::GenContext, m::DistributionMeasure, sz::SizeLike)
    _check_std_transport(m.obj)
    MeasureBase._rand_default(ctx, m, sz)
end

@inline function _native_rand(ctx::GenContext, d::Distribution)
    MeasureBase._on_host(ctx) && (_native_precision_suffices(get_precision(ctx), d) || !_has_std_transport(d))
end
# Distributions' geometric and rejection samplers for Binomial take Float64.
@inline _native_rand(ctx::GenContext, d::Distributions.Binomial) =
    MeasureBase._on_host(ctx) && Distributions.succprob(d) isa Float64

function _nonnative_rand(ctx::GenContext, m::AsMeasure{<:Distributions.Binomial}, sz::SizeLike)
    MeasureBase._on_host(ctx) || _throw_host_only_sampler(m.obj)
    rng, T = get_rng(ctx), get_precision(ctx)
    rng isa ConstantRNG && return _flat_powrand(rng, T, m.obj, sz)
    n, p = Distributions.params(m.obj)
    P = typeof(p)
    R = P <: AbstractFloat ? promote_type(T, P) : T
    # Large counts need a working precision that distinguishes consecutive trial indices.
    if R <: Union{Float16,Float32} && n >= maxintfloat(R)
        n >= maxintfloat(Float64) && return _binomial_samples(rng, n, p * one(BigFloat), BigFloat, sz)
        W = n < maxintfloat(Float32) ? Float32 : Float64
        return _binomial_samples(rng, n, p * one(W), W, sz)
    end
    _binomial_samples(rng, n, p * one(R), R, sz)
end

function _binomial_samples(rng, n, p, ::Type{T}, sz) where {T}
    draw() = _binomial_draw(rng, n, p, T)
    isempty(asnonstatic(sz)) && return draw()
    if sz isa StaticSizeLike
        A = staticarray_type(Int, canonical_size(sz))
        return A(ntuple(_ -> draw(), Val(length(A))))
    end
    map(_ -> draw(), CartesianIndices(asnonstatic(sz)))
end

# Condition on the middle order statistic of n independent uniforms. Below
# that pivot only the lower uniforms can succeed. Above it the pivot and
# all lower uniforms succeed. Each step at least halves the remaining count.
function _binomial_draw(rng, n::Int, p, ::Type{T}) where {T}
    k = 0
    while n > 16
        p <= 0 && return k
        p >= 1 && return k + n
        # A geometric waiting time skips failures when one outcome is rare.
        q = min(p, 1 - p)
        if n * q < 8
            rate = -log1p(-q)
            remaining, rare = n, 0
            while remaining > 0
                gap = randexp(rng, T) / rate
                gap < remaining || break
                remaining -= floor(Int, gap) + 1
                rare += 1
            end
            return k + (p == q ? rare : n - rare)
        end
        a = n ÷ 2 + 1
        b = n - a + 1
        u = rand(rng, Beta(T(a), T(b); check_args = false))
        if p < u
            n = a - 1
            p /= u
        else
            k += a
            n = b - 1
            p = (p - u) / (1 - u)
        end
    end
    for _ in 1:n
        k += rand(rng, T) < p
    end
    k
end
@inline function _native_precision_suffices(::Type{T}, d::Distribution) where {T<:Real}
    P = float(Distributions.partype(d))
    promote_type(P, T) == P
end
@inline _has_std_transport(d::Distribution) = MeasureBase.preferred_stdmeasure(d) <: StdMeasure

@inline _check_std_transport(d::Distribution) = _has_std_transport(d) || _throw_host_only_sampler(d)
@noinline _throw_host_only_sampler(d::Distribution) = throw(ArgumentError(
    "$(nameof(typeof(d))) has no sampler for compute units other than the host: Distributions' sampler runs only on host compute units, and it has no standard transport"
))

@inline _native_draw(::Type{T}, ::Distribution{<:ArrayLikeVariate,Continuous}, x) where {T<:Real} = convert_realtype(T, x)
@inline _native_draw(::Type{<:Real}, ::Distribution, x) = x

# Transformed atoms stay exact as well:
@inline MeasureBase._atomic_draw(::Type{<:DistributionMeasure{<:Any,Discrete}}) = true
@inline MeasureBase._integer_coordinates(m::DistributionMeasure{<:ArrayLikeVariate,Discrete}) = eltype(m.obj) <: Integer
@inline MeasureBase._stream_draw_type(::Type{AsMeasure{D}}, T) where {D<:Distribution{<:ArrayLikeVariate,Discrete}} = eltype(D)

# Constant RNGs (for test values) only draw floats, but Distributions'
# samplers draw integer ranges and may reject constant draws forever, so
# univariate distributions are sampled by inversion then (in the type of
# their native draws), multinomials by the inversion of their sequential
# binomial draws:
@inline _dist_rand(rng::AbstractRNG, d) = rand(rng, d)
@inline _dist_rand(rng::ConstantRNG, d::Distribution{Univariate}) = convert(eltype(d), Distributions.quantile(d, rand(rng)))
@inline _dist_rand(rng::AbstractRNG, d::Distributions.AffineDistribution{<:Real,Discrete}) =
    _ScalarAffine(d.μ, d.σ)(_dist_rand(rng, d.ρ))
@inline _dist_rand(rng::ConstantRNG, d::Distributions.AffineDistribution{<:Real,Discrete}) =
    _ScalarAffine(d.μ, d.σ)(_dist_rand(rng, d.ρ))
# Samplers of non-array variates (e.g. LKJCholesky) fail with constant draws,
# they draw a fixed variate:
@inline _dist_rand(::ConstantRNG, d::Distribution{<:Union{Distributions.CholeskyVariate,Distributions.NamedTupleVariate}}) =
    rand(Xoshiro(0), d)
# Those of correlation matrices and of the sphere give variates outside of
# the support with constant draws, they draw a fixed variate as well:
@inline _dist_rand(::ConstantRNG, d::Union{Distributions.LKJ,Distributions.VonMisesFisher}) = rand(Xoshiro(0), d)
_dist_rand(rng::ConstantRNG, d::Distributions.Multinomial) = _multinomial_by_inversion(rand(rng), Distributions.ntrials(d), Distributions.probs(d))
function _dist_rand(rng::ConstantRNG, d::Distributions.DirichletMultinomial)
    _multinomial_by_inversion(rand(rng), Distributions.ntrials(d), d.α ./ sum(d.α))
end

function _multinomial_by_inversion(u::Real, n::Integer, p::AbstractVector{<:Real})
    x = zeros(Int, length(p))
    n_rem, p_rem = n, one(eltype(p))
    for i in firstindex(p):(lastindex(p) - 1)
        k = Int(Distributions.quantile(Distributions.Binomial(n_rem, clamp(p[i] / p_rem, 0, 1)), u))
        x[i] = k
        n_rem -= k
        p_rem -= p[i]
    end
    x[end] = n_rem
    return x
end

# A single variate for zero batch dimensions, flat batches otherwise, static
# arrays for static sizes of univariate distributions. Constant RNGs give
# constant batches of the single variate:
_flat_powrand(rng::AbstractRNG, ::Type{T}, d::Distribution, sz::SizeLike) where {T<:Real} = _sized_powrand(rng, T, d, sz)
_flat_powrand(rng::ConstantRNG, ::Type{T}, d::Distribution, sz::SizeLike) where {T<:Real} = _const_powrand(T, d, _dist_rand(rng, d), sz)

_sized_powrand(rng::AbstractRNG, ::Type{T}, d::Distribution, ::Tuple{}) where {T<:Real} = _native_draw(T, d, _dist_rand(rng, d))
_sized_powrand(rng::AbstractRNG, ::Type{T}, d::Distribution, sz::SizeLike) where {T<:Real} = _flat_powrand_batch(rng, T, d, asnonstatic(sz))
function _sized_powrand(rng::AbstractRNG, ::Type{T}, d::Distribution{Univariate}, sz::StaticSizeLike) where {T<:Real}
    smp = Distributions.sampler(d)
    A = similar_type(staticarray_type(T, canonical_size(sz)), _native_draw_type(T, d))
    A(ntuple(_ -> _native_draw(T, d, rand(rng, smp)), Val(length(A))))
end
_sized_powrand(rng::AbstractRNG, ::Type{T}, d::Distribution{Univariate}, ::Tuple{}) where {T<:Real} = _native_draw(T, d, _dist_rand(rng, d))

@inline _native_draw_type(::Type{T}, d::Distribution) where {T<:Real} = typeof(_native_draw(T, d, zero(eltype(d))))

_const_powrand(::Type{T}, d::Distribution, x, ::Tuple{}) where {T<:Real} = _native_draw(T, d, x)
_const_powrand(::Type{T}, d::Distribution{Univariate}, x, ::Tuple{}) where {T<:Real} = _native_draw(T, d, x)
_const_powrand(::Type{T}, d::Distribution{Univariate}, x, sz::SizeLike) where {T<:Real} = maybestatic_fill(_native_draw(T, d, x), sz)
function _const_powrand(::Type{T}, d::Distribution, x, sz::SizeLike) where {T<:Real}
    y = _native_draw(T, d, x)
    reshape(repeat(vec(y), prod(asnonstatic(sz))), size(y)..., asnonstatic(sz)...)
end

function _flat_powrand_batch(rng::AbstractRNG, ::Type{T}, d::Distribution{<:ArrayLikeVariate{0}}, sz::Dims) where {T<:Real}
    _native_draw(T, d, reshape(rand(rng, d, prod(sz)), sz...))
end

function _flat_powrand_batch(rng::AbstractRNG, ::Type{T}, d::Distribution{<:ArrayLikeVariate{1}}, sz::Dims) where {T<:Real}
    _native_draw(T, d, reshape(rand(rng, d, prod(sz)), size(d)..., sz...))
end

function _flat_powrand_batch(rng::AbstractRNG, ::Type{T}, d::ReshapedDistribution{N,<:Any,<:Distribution{<:ArrayLikeVariate{1}}}, sz::Dims) where {T<:Real,N}
    _native_draw(T, d, reshape(rand(rng, d.dist, prod(sz)), d.dims..., sz...))
end

function _flat_powrand_batch(rng::AbstractRNG, ::Type{T}, d::Distribution, sz::Dims) where {T<:Real}
    flatview(ArrayOfSimilarArrays(_native_draw(T, d, rand(rng, d, sz))))
end


@inline MeasureBase.logdensity_def(m::DistributionMeasure, x) = _dist_logdensity(m.obj, x)
@inline _dist_logdensity(d::Distribution, x) = DensityInterface.logdensityof(d, x)

# Promote the selected probability before taking its logarithm.
@inline _dist_logdensity(d::Distributions.Categorical, x::Real) =
    log(convert(_logd_type(d, x), Distributions.pdf(d, x)))

# Distributions' densities may throw outside of the support (e.g.
# InverseGamma below zero, Wishart at matrices that aren't positive
# definite), so they are only evaluated inside of it. Distributions without
# an `insupport` method (Distributions' interface doesn't require one for
# multivariate and matrix-variate distributions) are evaluated at all finite
# variates. Plain conditions branch, traced or device ones select (see
# `MeasureBase._select`). The family kernels don't throw and keep their
# branch-free masks:
@inline function MeasureBase.logdensityof_impl(m::DistributionMeasure, x)
    R = _logd_type(m.obj, x)
    MeasureBase._select(_logpdf_domain(m, x), () -> convert(R, MeasureBase.unsafe_logdensityof(m, x)), () -> R(-Inf))
end
@inline _logd_type(d::Distribution, x) = float(promote_type(_real_eltype(x), Distributions.partype(d)))
@inline _real_eltype(x) = (T = eltype(x); T <: Real ? T : Bool)

# Distributions evaluate flat batches of array variates (the trailing
# dimensions are batch dimensions) directly where all variates lie in the
# support, univariate wrappers broadcast their point kernels:
for (bhead, phead) in ((:batched_logdensityof_impl, :logdensityof_impl), (:batched_logdensity_def, :logdensity_def))
    @eval function MeasureBase.$bhead(m::DistributionMeasure{<:ArrayLikeVariate{N}}, X::AbstractArray) where {N}
        _masked_batch_logpdf(m, X, Val(N))
    end
    @eval function MeasureBase.$bhead(m::DistributionMeasure{<:ArrayLikeVariate{0}}, X::AbstractArray{T}) where {T}
        # Check a known element type before launching a kernel, including for empty batches.
        if m.obj isa _Families && isconcretetype(T)
            MeasureBase._check_real_variate_type(T)
        end
        MeasureBase._scalar_kernel_broadcast(MeasureBase.$phead, m, X)
    end
end

function _masked_batch_logpdf(m::DistributionMeasure, X::AbstractArray, ::Val{N}) where {N}
    ndims(X) == N && return MeasureBase.logdensityof_impl(m, X)
    xs = eachslice(X; dims = ntuple(i -> N + i, ndims(X) - N))
    ins = map(x -> _logpdf_domain(m, x), xs)
    if all(ins)
        Distributions.logpdf(m.obj, X)
    else
        R = _logd_type(m.obj, X)
        map((x, i) -> i ? convert(R, Distributions.logpdf(m.obj, x)) : R(-Inf), xs, ins)
    end
end

@inline MeasureBase.unsafe_logdensityof(m::DistributionMeasure, x) = _dist_logdensity(m.obj, x)
@inline MeasureBase.insupportof(m::DistributionMeasure, x) = _dist_insupportof(m, m.obj, x)

# The support is unknown for distributions without an `insupport` method,
# decided at compile time (see `MeasureBase._has_batched_logdensity_def`):
@inline function _dist_insupportof(μ, d::D, x::X) where {D<:Distribution,X}
    if _has_insupport(D, X)
        Distributions.insupport(d, x) & _finite_variate(d, x)
    else
        NoFastInsupport{typeof(μ)}()
    end
end
@inline _has_insupport(::Type{D}, ::Type{X}) where {D,X} = @_adignore Core._hasmethod(Distributions.insupport, Tuple{D,X})

# Where densities are evaluated:
@inline _logpdf_domain(m::DistributionMeasure, x) = _known_or_finite(MeasureBase.insupportof(m, x), m.obj, x)
@inline _known_or_finite(ins, ::Distribution, x) = ins
@inline _known_or_finite(::NoFastInsupport, d::Distribution, x) = _finite_variate(d, x)

# Infinite values lie outside the support, where Distributions may evaluate
# to NaN:
@inline _finite_variate(::Distribution{Univariate}, x) = isfinite(x)
@inline _finite_variate(::Distribution{<:ArrayLikeVariate}, x) = all(isfinite, x)
@inline _finite_variate(::Distribution, x) = true

@inline MeasureBase.rootmeasure(m::DistributionMeasure{<:ArrayLikeVariate{0},<:Continuous}) = Lebesgue()
@inline MeasureBase.rootmeasure(m::DistributionMeasure{<:ArrayLikeVariate,<:Continuous}) = Lebesgue()^size(m.obj)
@inline MeasureBase.rootmeasure(m::DistributionMeasure{<:ArrayLikeVariate{0},<:Discrete}) = Counting()
@inline MeasureBase.rootmeasure(m::DistributionMeasure{<:ArrayLikeVariate,<:Discrete}) = Counting()^size(m.obj)

# Distributions of non-array variates have no root measure (yet):
@inline MeasureBase.rootmeasure(m::DistributionMeasure) = _throw_no_rootmeasure(m.obj)
@noinline _throw_no_rootmeasure(d::Distribution) = throw(ArgumentError(
    "Wrapped distributions of $(nameof(Distributions.variate_form(typeof(d)))) variates have no root measure"
))

# Distributions on manifolds have densities relative to measures on their
# coordinates (e.g. Lebesgue measure on the free entries of symmetric
# matrices, or the surface measure of the sphere), which aren't declared as
# charts yet. Their opaque roots relate only to equal roots, so that they
# share the root with the distributions on the same manifold. Their degrees
# of freedom are the dimensions of the manifolds:
const _ManifoldDist = Union{
    Distributions.LKJ,Distributions.Wishart,Distributions.InverseWishart,
    Distributions.MatrixBeta,Distributions.MatrixFDist,Distributions.VonMisesFisher,
}

@inline function MeasureBase.rootmeasure(m::AsMeasure{<:_ManifoldDist})
    space, sz = _manifold(m.obj), size(m.obj)
    MeasureBase.OpaqueRoot(space, sz, _manifold_dim(space, sz))
end
@inline MeasureBase.getdof(m::AsMeasure{<:_ManifoldDist}) = getdof(rootmeasure(m))
@inline MeasureBase.fast_dof(m::AsMeasure{<:_ManifoldDist}) = MeasureBase.getdof(m)

# Correlation matrices, positive semi-definite matrices of a given rank, the
# unit sphere:
struct _CorrelationMatrices end
struct _PSDMatrices
    rank::Int
end
struct _UnitSphere end

@inline _manifold(::Distributions.LKJ) = _CorrelationMatrices()
@inline _manifold(d::Distributions.Wishart) = _PSDMatrices(LinearAlgebra.rank(d))
@inline _manifold(d::Union{Distributions.InverseWishart,Distributions.MatrixBeta,Distributions.MatrixFDist}) = _PSDMatrices(first(size(d)))
@inline _manifold(::Distributions.VonMisesFisher) = _UnitSphere()

@inline _manifold_dim(::_CorrelationMatrices, (n, _)::Dims{2}) = n * (n - 1) ÷ 2
@inline _manifold_dim(s::_PSDMatrices, (n, _)::Dims{2}) = n * s.rank - s.rank * (s.rank - 1) ÷ 2
@inline _manifold_dim(::_UnitSphere, (n,)::Dims{1}) = n - 1

# Logit-normal distributions on the simplex, like Dirichlet:
@inline MeasureBase.rootmeasure(m::AsMeasure{<:Distributions.MvLogitNormal}) = Lebesgue(MeasureBase.StdSimplex(length(m.obj)))
@inline MeasureBase.getdof(m::AsMeasure{<:Distributions.MvLogitNormal}) = length(m.obj) - 1
@inline MeasureBase.fast_dof(m::AsMeasure{<:Distributions.MvLogitNormal}) = length(m.obj) - 1

# Discrete distributions over integers count on all integers, those over
# other values on their atoms, so that the base measures of superpositions
# see these:
@inline MeasureBase.rootmeasure(m::AsMeasure{<:Distributions.DiscreteNonParametric}) = _atoms_root(m.obj)
@inline _atoms_root(::Distributions.DiscreteNonParametric{<:Integer}) = Counting()
@inline _atoms_root(d::Distributions.DiscreteNonParametric) = Counting(Distributions.support(d))
@inline MeasureBase.rootmeasure(
    m::AsMeasure{<:Distributions.Truncated{<:Distributions.DiscreteNonParametric,Discrete}},
) = _atoms_root(m.obj)
@inline _atoms_root(
    ::Distributions.Truncated{<:Distributions.DiscreteNonParametric{<:Integer},Discrete},
) = Counting()
@inline function _atoms_root(
    d::Distributions.Truncated{<:Distributions.DiscreteNonParametric,Discrete},
)
    supp = Distributions.support(d.untruncated)
    Counting(filter(Base.Fix1(Distributions.insupport, d), supp))
end
@inline MeasureBase.rootmeasure(
    m::AsMeasure{<:Distributions.Truncated{<:Distribution,Discrete}},
) = rootmeasure(asmeasure(m.obj.untruncated))
function MeasureBase.rootmeasure(
    m::AsMeasure{<:Distributions.Censored{<:Distribution,Discrete}},
)
    d = m.obj
    r0 = rootmeasure(asmeasure(d.uncensored))
    lo, hi = _censoring_bound(d.lower), _censoring_bound(d.upper)
    a_lo = !isnothing(lo) && !MeasureBase.insupportof(r0, lo) ?
        (MeasureBase.Dirac(lo),) : ()
    a_hi = !isnothing(hi) && hi != lo && !MeasureBase.insupportof(r0, hi) ?
        (MeasureBase.Dirac(hi),) : ()
    isempty(a_lo) && isempty(a_hi) && return r0
    MeasureBase._measure_join((r0, a_lo..., a_hi...))
end

struct _ScalarAffine{T,S} <: Function
    μ::T
    σ::S
end
(f::_ScalarAffine)(x) = f.μ + f.σ * x
struct _InvScalarAffine{T,S} <: Function
    μ::T
    σ::S
end
(g::_InvScalarAffine)(y) = g.σ \ (y - g.μ)
MeasureBase.InverseFunctions.inverse(f::_ScalarAffine) = _InvScalarAffine(f.μ, f.σ)
MeasureBase.InverseFunctions.inverse(g::_InvScalarAffine) = _ScalarAffine(g.μ, g.σ)
ChangesOfVariables.with_logabsdet_jacobian(f::_ScalarAffine, x) =
    (f(x), log(abs(f.σ)))
ChangesOfVariables.with_logabsdet_jacobian(g::_InvScalarAffine, y) =
    (g(y), -log(abs(g.σ)))

@inline _affine_discrete_pushfwd(d::Distributions.AffineDistribution) =
    pushfwd(_ScalarAffine(d.μ, d.σ), asmeasure(d.ρ), MeasureBase.PushfwdRootMeasure())
@inline MeasureBase.rootmeasure(
    m::AsMeasure{<:Distributions.AffineDistribution{<:Real,Discrete}},
) = rootmeasure(_affine_discrete_pushfwd(m.obj))
@inline MeasureBase.insupportof(
    m::AsMeasure{<:Distributions.AffineDistribution{<:Real,Discrete}},
    y,
) = MeasureBase.insupportof(_affine_discrete_pushfwd(m.obj), y)
@inline _dist_logdensity(
    d::Distributions.AffineDistribution{<:Real,Discrete},
    y,
) = logdensityof(_affine_discrete_pushfwd(d), y)

const _TruncAffineDiscrete =
    Distributions.Truncated{<:Distributions.AffineDistribution{<:Real,Discrete},Discrete}

function _preimage_lower(f::_ScalarAffine, m, bound, pos::Bool)
    bound == (pos ? -Inf : Inf) && return nothing
    bound == (pos ? Inf : -Inf) && return Inf
    x = f.σ \ (bound - f.μ)
    k = MeasureBase._atom_candidate(m, x)
    if isfinite(k)
        (pos ? f(k) < bound : f(k) > bound) && return nextfloat(float(max(x, k)))
        return float(min(x, k))
    end
    float(x)
end

function _preimage_upper(f::_ScalarAffine, m, bound, pos::Bool)
    bound == (pos ? Inf : -Inf) && return nothing
    bound == (pos ? -Inf : Inf) && return -Inf
    x = f.σ \ (bound - f.μ)
    k = MeasureBase._atom_candidate(m, x)
    if isfinite(k)
        (pos ? f(k) > bound : f(k) < bound) && return prevfloat(float(min(x, k)))
        return float(max(x, k))
    end
    float(x)
end

function _snap_integer_lower(::Type{E}, a) where {E<:Integer}
    (isnothing(a) || a == -Inf) && return nothing, true
    (isnan(a) || a > Float64(typemax(E))) && return nothing, false
    ac = ceil(a)
    ac < Float64(typemin(E)) ? (typemin(E), true) : (E(ac), true)
end

function _snap_integer_upper(::Type{E}, b) where {E<:Integer}
    (isnothing(b) || b == Inf) && return nothing, true
    (isnan(b) || b < Float64(typemin(E))) && return nothing, false
    bf = floor(b)
    bf > Float64(typemax(E)) ? (nothing, true) : (E(bf), true)
end

function _exact_trunc_affine(d::_TruncAffineDiscrete)
    u = d.untruncated
    lo, hi = something(d.lower, -Inf), something(d.upper, Inf)
    lo <= hi || return nothing
    f, m, pos = _ScalarAffine(u.μ, u.σ), asmeasure(u.ρ), u.σ > 0
    a = _preimage_lower(f, m, pos ? lo : hi, pos)
    b = _preimage_upper(f, m, pos ? hi : lo, pos)
    (a === Inf || b === -Inf) && return nothing
    if eltype(u.ρ) <: Integer
        a, ok_a = _snap_integer_lower(eltype(u.ρ), a)
        b, ok_b = _snap_integer_upper(eltype(u.ρ), b)
        (ok_a && ok_b) || return nothing
    end
    (!isnothing(a) && !isnothing(b) && a > b) && return nothing
    ρ_t = Distributions.truncated(u.ρ; lower = a, upper = b)
    (ρ_t isa Distributions.Truncated && iszero(ρ_t.tp)) && return nothing
    Distributions.AffineDistribution(u.μ, u.σ, ρ_t)
end

@inline function MeasureBase.rootmeasure(m::AsMeasure{<:_TruncAffineDiscrete})
    d_ex = _exact_trunc_affine(m.obj)
    isnothing(d_ex) && return rootmeasure(_affine_discrete_pushfwd(m.obj.untruncated))
    rootmeasure(_affine_discrete_pushfwd(d_ex))
end
@inline function MeasureBase.insupportof(m::AsMeasure{<:_TruncAffineDiscrete}, y)
    d_ex = _exact_trunc_affine(m.obj)
    isnothing(d_ex) && return false & isfinite(y)
    MeasureBase.insupportof(_affine_discrete_pushfwd(d_ex), y)
end
@inline function _dist_logdensity(d::_TruncAffineDiscrete, y)
    R = _logd_type(d, y)
    d_ex = _exact_trunc_affine(d)
    isnothing(d_ex) && return R(-Inf)
    convert(R, _dist_logdensity(d_ex, y))
end
@inline function _dist_rand(rng::AbstractRNG, d::_TruncAffineDiscrete)
    d_ex = _exact_trunc_affine(d)
    isnothing(d_ex) ? _dist_rand(rng, d.untruncated) : _dist_rand(rng, d_ex)
end
@inline function _dist_rand(rng::ConstantRNG, d::_TruncAffineDiscrete)
    d_ex = _exact_trunc_affine(d)
    isnothing(d_ex) ? _dist_rand(rng, d.untruncated) : _dist_rand(rng, d_ex)
end
_sized_powrand(
    rng::AbstractRNG,
    ::Type{T},
    d::_TruncAffineDiscrete,
    ::Tuple{},
) where {T<:Real} = _native_draw(T, d, _dist_rand(rng, d))
function _sized_powrand(
    rng::AbstractRNG,
    ::Type{T},
    d::_TruncAffineDiscrete,
    sz::StaticSizeLike,
) where {T<:Real}
    d_ex = _exact_trunc_affine(d)
    isnothing(d_ex) && return _sized_powrand(rng, T, d.untruncated, sz)
    _sized_powrand(rng, T, d_ex, sz)
end
function _flat_powrand_batch(
    rng::AbstractRNG,
    ::Type{T},
    d::_TruncAffineDiscrete,
    sz::Dims,
) where {T<:Real}
    d_ex = _exact_trunc_affine(d)
    isnothing(d_ex) && return _flat_powrand_batch(rng, T, d.untruncated, sz)
    _flat_powrand_batch(rng, T, d_ex, sz)
end

const _TruncDiscreteMixture = Distributions.Truncated{
    <:Distributions.AbstractMixtureModel{Univariate,Discrete},
    Discrete,
}

@inline function MeasureBase.insupportof(m::AsMeasure{<:_TruncDiscreteMixture}, y)
    d = m.obj
    lo, hi = something(d.lower, -Inf), something(d.upper, Inf)
    (lo <= y) & (y <= hi) & MeasureBase.insupportof(asmeasure(d.untruncated), y)
end
@inline function _dist_logdensity(d::_TruncDiscreteMixture, y)
    lo, hi = something(d.lower, -Inf), something(d.upper, Inf)
    R = _logd_type(d, y)
    MeasureBase._select(
        (lo <= y) & (y <= hi),
        () -> convert(R, logdensityof(asmeasure(d.untruncated), y) - d.logtp),
        () -> R(-Inf),
    )
end

@inline function MeasureBase._atom_candidate(m::AsMeasure{<:Distributions.DiscreteNonParametric}, x)
    s = Distributions.support(m.obj)
    eltype(s) <: Integer && return round(x)
    return MeasureBase._nearest_sorted(s, x)
end

@inline function MeasureBase._atomic_preimage(m::AsMeasure{<:Distributions.DiscreteNonParametric}, f, y, x::AbstractFloat)
    s = Distributions.support(m.obj)
    eltype(s) <: Integer && return MeasureBase._lattice_preimage(Counting(), f, y, x)
    return MeasureBase._sorted_preimage(s, f, y, x)
end

@inline MeasureBase.basemeasure(m::DistributionMeasure) = rootmeasure(m)

# Closed Euclidean and integer-lattice distribution families whose static
# type guarantees a unit Lebesgue or unit counting root measure:
const _EuclideanScalarDist = Union{
    Normal,Uniform,Exponential,Logistic,Cauchy,Laplace,LogNormal,Weibull,
    Gamma,Beta,Distributions.TDist,Distributions.Chisq,Distributions.Erlang,
    Distributions.InverseGamma,Distributions.InverseGaussian,Distributions.BetaPrime,
    Distributions.FDist,Distributions.Frechet,Distributions.Gumbel,Distributions.Pareto,
    Distributions.Rayleigh,Distributions.LogitNormal,Distributions.VonMises,
    Distributions.Arcsine,Distributions.TriangularDist,Distributions.SymTriangularDist,
    Distributions.GeneralizedExtremeValue,Distributions.GeneralizedPareto,
    Distributions.Kumaraswamy,Distributions.Levy,Distributions.NormalCanon,
    Distributions.NormalInverseGaussian,Distributions.NoncentralBeta,
    Distributions.NoncentralChisq,Distributions.NoncentralF,Distributions.NoncentralT,
}
const _IntScalarDist = Union{
    Poisson,Bernoulli,Distributions.Binomial,Distributions.Geometric,
    Distributions.NegativeBinomial,Distributions.BetaBinomial,
    Distributions.DiscreteUniform,Distributions.Hypergeometric,
    Distributions.PoissonBinomial,Distributions.Skellam,
}
const _EuclideanArrayDist = Union{
    AbstractMvNormal,Distributions.AbstractMvLogNormal,Distributions.AbstractMvTDist,
}

const _CountArrayDist = Union{Distributions.Multinomial,Distributions.DirichletMultinomial}

@inline MeasureBase._ref_descriptor(::Type{<:AsMeasure{<:_EuclideanScalarDist}}) =
    MeasureBase._UnitLebesgueRef{0,true}()
@inline MeasureBase._ref_descriptor(::Type{<:AsMeasure{<:_IntScalarDist}}) =
    MeasureBase._UnitCountingRef{0}()
@inline MeasureBase._ref_descriptor(
    ::Type{<:AsMeasure{<:Distributions.DiscreteNonParametric}},
) = MeasureBase._UnitCountingRef{0}()
@inline MeasureBase._ref_descriptor(::Type{<:AsMeasure{<:_CountArrayDist}}) =
    MeasureBase._UnitCountingRef{1}()
@inline MeasureBase._ref_descriptor(::Type{<:AsMeasure{<:_EuclideanArrayDist}}) =
    MeasureBase._UnitLebesgueRef{1,false}()
@inline MeasureBase._ref_descriptor(
    ::Type{<:AsMeasure{<:Distributions.Truncated{D,Continuous}}},
) where {D} = MeasureBase._type_ref_summary(AsMeasure{D})
@inline MeasureBase._ref_descriptor(
    ::Type{<:AsMeasure{<:Distributions.Truncated{D,Discrete}}},
) where {D<:Union{_IntScalarDist,Distributions.DiscreteNonParametric}} =
    MeasureBase._UnitCountingRef{0}()
@inline MeasureBase._ref_descriptor(
    ::Type{<:AsMeasure{<:Distributions.AffineDistribution{<:Real,Continuous,D}}},
) where {D} = MeasureBase._type_ref_summary(AsMeasure{D})
@inline function MeasureBase._ref_descriptor(
    ::Type{<:AsMeasure{<:Distributions.AbstractMixtureModel{Univariate,Continuous,C}}},
) where {C}
    s = MeasureBase._type_ref_summary(AsMeasure{C})
    s === MeasureBase._UnitLebesgueRef{0,true}() ? s : MeasureBase._UnknownRef()
end

@inline MeasureBase.massof(::DistributionMeasure) = static(1.0)

@inline MeasureBase.mspace_elsize(d::Distribution) = MeasureBase.NoMSpaceElementSize{typeof(d)}()
@inline MeasureBase.mspace_flatsize(d::Distribution) = MeasureBase.NoMSpaceElementSize{typeof(d)}()
@inline MeasureBase.mspace_elsize(d::Distribution{Univariate}) = ()
@inline MeasureBase.mspace_elsize(d::Distribution{<:ArrayLikeVariate}) = size(d)
@inline MeasureBase.mspace_flatsize(d::Distribution{Univariate}) = ()
@inline MeasureBase.mspace_flatsize(d::Distribution{<:ArrayLikeVariate}) = size(d)
@inline MeasureBase.mspace_elsize(m::DistributionMeasure) = MeasureBase.mspace_elsize(m.obj)
@inline MeasureBase.mspace_flatsize(m::DistributionMeasure) = MeasureBase.mspace_flatsize(m.obj)
@inline MeasureBase.mspace_flatsize(::Type{<:Distribution{Univariate}}) = ()
@inline MeasureBase.mspace_ndims(::Type{<:Distribution{<:ArrayLikeVariate{N}}}) where {N} = N
@inline MeasureBase.mspace_ndims(::Type{AsMeasure{D}}) where {D<:Distribution} = MeasureBase.mspace_ndims(D)
@inline MeasureBase.mspace_flatsize(::Type{AsMeasure{D}}) where {D<:Distribution} = MeasureBase.mspace_flatsize(D)

@inline MeasureBase.preferred_stdmeasure(::Type{AsMeasure{D}}) where {D<:Distribution} = MeasureBase.preferred_stdmeasure(D)

@inline MeasureBase.getdof(m::DistributionMeasure{<:ArrayLikeVariate{0}}) = static(1)
@inline MeasureBase.getdof(m::DistributionMeasure) = _dist_getdof(m, Distributions.variate_form(typeof(m.obj)))
@inline _dist_getdof(m::DistributionMeasure, ::Type{<:ArrayLikeVariate}) = MeasureBase._default_getdof(typeof(m), basemeasure(m))
@inline _dist_getdof(m::DistributionMeasure, ::Type) = MeasureBase.NoDOF{typeof(m)}()
@inline MeasureBase.fast_dof(m::DistributionMeasure) = _dist_fast_dof(m, Distributions.variate_form(typeof(m.obj)))
@inline _dist_fast_dof(m::DistributionMeasure, ::Type{<:ArrayLikeVariate}) = MeasureBase._default_fast_dof(typeof(m), basemeasure(m))
@inline _dist_fast_dof(m::DistributionMeasure, ::Type) = MeasureBase.NoDOF{typeof(m)}()
@inline MeasureBase.fast_dof(m::DistributionMeasure{<:ArrayLikeVariate{0}}) = static(1)

# Delegate transport to the wrapped distribution:
@inline MeasureBase.transport_to_std(::Type{S}, m::DistributionMeasure, x) where {S<:StdMeasure} =
    MeasureBase.transport_to_std(S, m.obj, x)
@inline MeasureBase.transport_from_std(::Type{S}, m::DistributionMeasure, z) where {S<:StdMeasure} =
    MeasureBase.transport_from_std(S, m.obj, z)
@inline MeasureBase.batched_transport_to_std(::Type{S}, m::DistributionMeasure, X::AbstractArray) where {S<:StdMeasure} =
    MeasureBase.batched_transport_to_std(S, m.obj, X)
@inline MeasureBase.batched_transport_from_std(::Type{S}, m::DistributionMeasure, Z::AbstractArray) where {S<:StdMeasure} =
    MeasureBase.batched_transport_from_std(S, m.obj, Z)

@inline MeasureBase.paramnames(m::DistributionMeasure) = MeasureBase.paramnames(m.obj)
@inline MeasureBase.paramsof(m::DistributionMeasure) = MeasureBase.paramsof(m.obj)
