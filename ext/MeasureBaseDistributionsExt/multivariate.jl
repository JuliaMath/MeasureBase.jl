# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

# Multivariate normal and Dirichlet measures with density kernels and
# transports over flat batches `(n, batch dims...)`, in terms of array
# operations on the parameters, so that they run on devices and in traced
# code. Single variates are vectors.

# Column batches: flat batches as `(n, :)` matrices, single variates stay
# vectors. Reductions over the columns give arrays over the batch
# dimensions, numbers for single variates.
@inline _as_columns(x::AbstractVecOrMat) = x
@inline _as_columns(X::AbstractArray) = reshape(X, (size(X, 1), prod(Base.tail(size(X)))))
@inline _from_columns(y::AbstractVector, ::AbstractVector) = y
@inline _from_columns(Y::AbstractMatrix, X::AbstractArray) = reshape(Y, (size(Y, 1), Base.tail(size(X))...))
@inline _column_sums(f, z::AbstractVector) = sum(f, z)
@inline _column_sums(f, Z::AbstractMatrix) = vec(sum(f, Z; dims = 1))
@inline _column_all(z::AbstractVector) = all(z)
@inline _column_all(Z::AbstractMatrix) = vec(all(Z; dims = 1))
@inline _batch_results(r::Number, ::AbstractVector) = r
@inline _batch_results(r::AbstractVector, ::AbstractMatrix) = r
@inline _batch_results(r::AbstractVector, X::AbstractArray) = reshape(r, Base.tail(size(X)))
@inline _rows(z::AbstractVector, r) = view(z, r)
@inline _rows(Z::AbstractMatrix, r) = view(Z, r, :)
@inline _masked(ℓ::Number, ins) = ifelse(ins, ℓ, oftype(ℓ, -Inf))
@inline _masked(ℓ::AbstractArray, ins) = ifelse.(ins, ℓ, eltype(ℓ)(-Inf))
@inline _nan_columns(Z::AbstractArray, ins) = ifelse.(_as_row(ins), Z, eltype(Z)(NaN))
@inline _as_row(ins::Bool) = ins
@inline _as_row(ins::AbstractVector) = reshape(ins, 1, :)

# Multinomial coefficients and probabilities are evaluated at the joint precision.
function _multinomial_max(n, x)
    # Below 2^53 subtraction of nonnegative integer counts is exact in Float64.
    if eltype(x) <: Base.IEEEFloat && n < maxintfloat(Float64)
        return trunc(Int, _multinomial_maximum(x, Float64(n)))
    end
    _multinomial_maximum(x, n)
end
function _multinomial_maximum(x, remaining)
    largest = zero(remaining)
    for k in x
        v = floor(k)
        v == ceil(k) && 0 <= v <= remaining || return -one(remaining)
        c = oftype(remaining, v)
        remaining -= c
        largest = max(largest, c)
    end
    iszero(remaining) ? largest : -one(remaining)
end

@inline function _multinomial_poisson(s, logs, p, k)
    # The integer residual is zero at each count. Its derivative preserves
    # the fixed-trial-count continuation of the log-factorial formula.
    _poisson_logd(s * p, k, MeasureBase._multinomial_logprob) - (k - round(k)) * logs
end

@inline _multinomial_logfactorial(k) = loggamma(k + 1)

# The factorials cancel at a vertex and retain their continuous count tangent.
@inline _multinomial_vertex(k, p) =
    _clog(k, p, MeasureBase._multinomial_logprob) - MeasureBase._integer_logfactorial_residual(k)

# At zero probability, a positive count has a singular derivative. A zero
# count keeps the unused formula finite when a device evaluates both branches.
@inline function _multinomial_term(s, logs, probability, k, vertex)
    # Converting inside the broadcast keeps a captured probability vector in one array.
    p = oftype(k, probability)
    at_vertex = _multinomial_vertex(ifelse(vertex, k, zero(k)), p)
    joint = _multinomial_poisson(s, logs, p, ifelse(vertex, zero(k), k))
    ifelse(vertex, at_vertex, joint)
end

@inline function _multinomial_cell(s, logs, mode, p, k)
    r = round(k)
    vertex = iszero(k) | (k == s)
    joint = _multinomial_term(s, logs, p, k, vertex)
    # On the support, the integer weights r/s sum to one. Each cell can add
    # its exact normalization correction and subtract its share of the mode.
    term = (joint + (s * p - r)) - (r / s) * mode
    ifelse(vertex, joint, term)
end

# At count r, the factorial share is r * log(1/h), with
# h = (r!)^(1/r) / (n!)^(1/n). Centering log(p/h) keeps modes accurate.
function _multinomial_fixed_trials(n, p, counts)
    F = typeof(eps(eltype(counts)))
    s = Float64(n)
    mode = _poisson_logd(s, n) / n
    table = map(0:n) do r
        iszero(r) && return (one(F), zero(F))
        center = _poisson_logd(Float64(r), r) / r - mode
        hi = F((r / s) * exp(-center))
        # log(hi/h) = log1p((n*hi-r)/r) + center, including the rounding error in hi.
        (hi, F(log1p(fma(s, Float64(hi), -Float64(r)) / r) + center))
    end
    i = round.(Int32, counts) .+ Int32(1)
    _column_sums(identity, _multinomial_fixed_cell.(counts, p, first.(table)[i], last.(table)[i]))
end

@inline function _multinomial_fixed_cell(k, probability, h, correction)
    p = oftype(k, probability)
    edge = p <= floatmin(Float32)
    q = ifelse(edge, one(p), p)
    near = abs(q - h) < h / 2
    delta = ifelse(near, (q - h) / h, zero(p))
    ratio = ifelse(near, log1p(delta), MeasureBase._multinomial_logprob(q / h))
    ratio = MeasureBase._multinomial_centered_logratio(q, ratio)
    r = round(k)
    a = log(h) - correction
    raw = _clog(k, ifelse(edge, p, one(p)), MeasureBase._multinomial_logprob) - r * a
    ifelse(edge, raw, k * (ratio + correction) + (k - r) * a) - MeasureBase._integer_logfactorial_residual(k)
end

function _multinomial_point(T, n, p, x)
    kmax = _multinomial_max(n, x)
    kmax < 0 && return T(-Inf)
    iszero(kmax) && return zero(T)
    s = T(n)
    C = promote_type(eltype(x), typeof(eps(T)))
    if kmax == n
        score = zero(s)
        for i in eachindex(x, p)
            score += _multinomial_vertex(C(x[i]), T(p[i]))
        end
        return score
    elseif kmax >= _concentrated && typeof(eps(T)) <: Base.IEEEFloat
        # Conditioning independent Poisson counts on their total leaves the raw
        # probability normalization as a correction to the logarithm.
        logs = log(s)
        joint, hi, lo = zero(s), zero(s), zero(s)
        u = eps(float(T))
        for i in eachindex(x, p)
            q = T(p[i])
            h = round(q / u) * u
            hi += h
            lo += q - h
            joint += _multinomial_poisson(s, logs, q, T(x[i]))
        end
        return (joint - _poisson_logd(s, s)) + s * ((hi - 1) + lo)
    end
    # Compensate the block totals before cancellation with the log factorial of n.
    terms, residual = zero(s), zero(s)
    for block in Iterators.partition(eachindex(x, p), 32)
        subtotal = zero(s)
        for i in block
            k = C(x[i])
            subtotal += _clog(k, T(p[i]), MeasureBase._multinomial_logprob) - _multinomial_logfactorial(k)
        end
        y = subtotal - residual
        next = terms + y
        residual = isfinite(next) ? (next - terms) - y : zero(s)
        terms = next
    end
    (_multinomial_logfactorial(s) + terms) - residual
end

# Saturation keeps an oversize or invalid column distinct from every legal Int trial count.
@inline _multinomial_add(a, b) = min(a, typemax(UInt) - b) + b
Base.reduce_empty(::typeof(_multinomial_add), ::Type{UInt}) = UInt(0)
@inline function _multinomial_count(k, n)
    valid = (k == floor(k)) & (k >= 0) & (k <= n)
    # A traced predicate carries the device's unsigned scalar type through promotion.
    U = promote_type(UInt, typeof(valid))
    ifelse(valid, convert(U, ifelse(valid, k, zero(k))), typemax(UInt))
end
_multinomial_total(C::AbstractVector) = reduce(_multinomial_add, C; init = UInt(0))
_multinomial_total(C::AbstractMatrix) = vec(reduce(_multinomial_add, C; dims = 1, init = UInt(0)))
_multinomial_valid(n, C) = (_multinomial_total(_multinomial_count.(C, n)) .== unsigned(n)) .& (n >= 0)
_multinomial_host(C) = eltype(C) <: Real && MeasureBase._is_host_array(C)

function _dist_insupportof(m, d::Distributions.Multinomial, x::AbstractVector)
    length(x) == length(d) || return false
    n = Distributions.ntrials(d)
    _multinomial_host(x) ? _multinomial_max(n, x) >= 0 : _multinomial_valid(n, x)
end

function MeasureBase._multinomial_logpdf(n, p::AbstractVector, X::AbstractArray)
    C = _as_columns(X)
    T = float(promote_type(eltype(p), eltype(C)))
    R = promote_type(T, Float32)
    scores = _multinomial_columns(R, n, p, C)
    _batch_results(R === T ? scores : T.(scores), X)
end
function _multinomial_columns(T, n, p, C)
    size(C, 1) == length(p) || return _masked(T.(_column_sums(float, C)), false)
    if _multinomial_host(C) && _multinomial_host(p)
        C isa AbstractVector && return _multinomial_point(T, n, p, C)
        return _multinomial_point.(T, n, Ref(p), eachcol(C))
    end
    valid = _multinomial_valid(n, C)
    mask = C isa AbstractVector ? valid : reshape(valid, 1, :)
    counts = ifelse.(mask, T.(C), zero(T))
    # Bound the two constants per count and share them across columns.
    mixed = typeof(eps(T)) === Float64 && typeof(eps(float(eltype(p)))) === Float32
    if n isa Int && 0 < n <= min(size(C, 1), 1024) && (typeof(eps(T)) === Float32 || mixed) && !MeasureBase._values_known(C)
        return _masked(_multinomial_fixed_trials(n, p, counts), valid)
    end
    s = T(max(n, 1))
    # The product of a Float32 probability and this many trials fits exactly
    # in a Float64 significand. Wider products require the split normalization.
    if n isa Integer && mixed && n <= maxintfloat(Float64) / maxintfloat(Float32)
        terms = _multinomial_cell.(s, log(s), _poisson_logd(s, s), p, counts)
        return _masked(_column_sums(identity, terms), valid)
    end
    vertex = _column_sums(!iszero, counts) .<= 1
    vertex_mask = C isa AbstractVector ? vertex : reshape(vertex, 1, :)
    terms = _column_sums(identity, _multinomial_term.(s, log(s), p, counts, vertex_mask))
    concentrated = (terms .- _poisson_logd(s, s)) .+ s .* _simplex_mass_offset(p, s)
    scores = ifelse.(vertex, terms, concentrated)
    _masked(scores, valid)
end

_dist_logdensity(d::Distributions.Multinomial, X::AbstractArray) = MeasureBase._multinomial_logpdf(Distributions.ntrials(d), Distributions.probs(d), X)

MeasureBase.logdensityof_impl(m::AsMeasure{<:Distributions.Multinomial}, x::AbstractVector) = _dist_logdensity(m.obj, x)
_masked_batch_logpdf(m::AsMeasure{<:Distributions.Multinomial}, X::AbstractArray, ::Val{1}) = _dist_logdensity(m.obj, X)


# Multivariate normal: densities via the Cholesky factor of the covariance.

const MvNormalMeasure = AsMeasure{<:MvNormal}

_logdet_cov(Σ::PDMats.PDMat) = 2 * sum(log, diag(Σ.chol.factors))
_logdet_cov(Σ::PDMats.PDiagMat) = sum(log, Σ.diag)
_logdet_cov(Σ::PDMats.ScalMat) = Σ.dim * log(Σ.value)
_logdet_cov(Σ) = logdet(Σ)

# Infinite values lie outside the support:
function _gaussian_density_parts(m::MvNormalMeasure, X::AbstractArray)
    d = m.obj
    Xc = _as_columns(X)
    factor = _cholesky_L(d.Σ)
    Z = factor \ (Xc .- d.μ)
    ld = _logdet_cov(d.Σ)
    ℓ = -_column_sums(abs2, Z) ./ 2 .- (ld + log2π * oftype(ld, length(d))) / 2
    _batch_results(_masked(ℓ, _column_all(isfinite.(Xc))), X), Z, factor
end
for bhead in (:batched_logdensityof_impl, :batched_logdensity_def)
    @eval MeasureBase.$bhead(m::MvNormalMeasure, X::AbstractArray) =
        first(_gaussian_density_parts(m, X))
end

function MeasureBase._gaussian_logdensity_score(m::MvNormalMeasure, X::AbstractMatrix)
    values, Z, factor = _gaussian_density_parts(m, X)
    score = adjoint(factor) \ Z
    score .= ifelse.(_as_row(isfinite.(values)), .-score, zero(eltype(score)))
    return values, score
end
function MeasureBase._gaussian_logdensity_score(
    m::MeasureBase.StdPowerMeasure{StdNormal,1},
    X::AbstractMatrix,
)
    values = MeasureBase.logdensities(m, X)
    score = ifelse.(_as_row(isfinite.(values)), .-X, zero(eltype(X)))
    return values, score
end

MeasureBase.logdensity_def(m::MvNormalMeasure, x::AbstractVector) = MeasureBase.batched_logdensity_def(m, x)
MeasureBase.unsafe_logdensityof(m::MvNormalMeasure, x::AbstractVector) = MeasureBase.batched_logdensityof_impl(m, x)

# Columns with infinite values lie outside the support:
function MeasureBase.batched_transport_to_std(::Type{StdNormal}, d::MvNormal, X::AbstractArray)
    Xc = _as_columns(X)
    Z = _cholesky_L(d.Σ) \ (Xc .- d.μ)
    _from_columns(_nan_columns(Z, _column_all(isfinite.(Xc))), X)
end
function MeasureBase.batched_transport_from_std(::Type{StdNormal}, d::MvNormal, Z::AbstractArray)
    _from_columns(_cholesky_L(d.Σ) * _as_columns(Z) .+ d.μ, Z)
end
MeasureBase.transport_to_std(::Type{StdNormal}, d::MvNormal, x) = MeasureBase.batched_transport_to_std(StdNormal, d, x)
MeasureBase.transport_from_std(::Type{StdNormal}, d::MvNormal, z) = MeasureBase.batched_transport_from_std(StdNormal, d, z)

# Finite Gaussian transports are affine. Read the current factors once per
# call, in the sample/parameter precision, rather than whitening every sample
# again in two reference densities. Other storage and nonfinite variates
# keep the density-ratio convention.
const GaussianTransportMeasure = Union{MvNormalMeasure,MeasureBase.StdPowerMeasure{StdNormal}}
const GaussianTransport = MeasureBase.TransportFunction{<:GaussianTransportMeasure,<:GaussianTransportMeasure}

const VectorGaussianMeasure =
    Union{MvNormalMeasure,MeasureBase.StdPowerMeasure{StdNormal,1}}
const VectorGaussianTransport =
    MeasureBase.TransportFunction{<:VectorGaussianMeasure,<:VectorGaussianMeasure}
_gaussian_score_to(m::MvNormalMeasure, G) = adjoint(_cholesky_L(m.obj.Σ)) * G
_gaussian_score_to(::MeasureBase.StdPowerMeasure{StdNormal,1}, G) = G
_gaussian_score_from(m::MvNormalMeasure, G) = adjoint(_cholesky_L(m.obj.Σ)) \ G
_gaussian_score_from(::MeasureBase.StdPowerMeasure{StdNormal,1}, G) = G
function MeasureBase._gaussian_transport_pullback(
    f::VectorGaussianTransport,
    G::AbstractMatrix,
)
    _gaussian_score_from(f.μ, _gaussian_score_to(f.ν, G))
end
function MeasureBase._gaussian_transport_matrix(
    f::VectorGaussianTransport,
    X::AbstractMatrix,
)
    MeasureBase._flat_storage(MeasureBase.transports(f, X))
end

_gaussian_partype(m::MvNormalMeasure, T) = Distributions.partype(m.obj)
_gaussian_partype(::MeasureBase.StdPowerMeasure{StdNormal}, T) = T
_gaussian_finite(m::MvNormalMeasure) =
    m.obj.Σ isa Union{PDMats.PDMat,PDMats.PDiagMat,PDMats.ScalMat} && all(isfinite, m.obj.μ)
_gaussian_finite(::MeasureBase.StdPowerMeasure{StdNormal}) = true
_gaussian_logdet(m::MvNormalMeasure, T) = _gaussian_logdet(m.obj.Σ, T)
_gaussian_logdet(::MeasureBase.StdPowerMeasure{StdNormal}, T) = zero(T)
_gaussian_logdet(Σ::PDMats.PDMat, T) = 2 * sum(x -> log(T(x)), diag(Σ.chol.factors))
_gaussian_logdet(Σ::PDMats.PDiagMat, T) = sum(x -> log(T(x)), Σ.diag)
_gaussian_logdet(Σ::PDMats.ScalMat, T) = T(Σ.dim) * log(T(Σ.value))

function _gaussian_ladj(f::GaussianTransport, X, Y)
    Xf, Yf = MeasureBase._flat_storage(X), MeasureBase._flat_storage(Y)
    Xf isa StridedArray || return nothing
    Yf isa StridedArray || return nothing
    get_compute_unit(Xf) isa CPUnit || return nothing
    get_compute_unit(Yf) isa CPUnit || return nothing
    isconcretetype(eltype(Xf)) && eltype(Xf) <: Real || return nothing
    T = float(promote_type(eltype(Xf), _gaussian_partype(f.μ, eltype(Xf)), _gaussian_partype(f.ν, eltype(Xf))))
    _gaussian_finite(f.μ) && _gaussian_finite(f.ν) || return nothing
    ladj = (_gaussian_logdet(f.ν, T) - _gaussian_logdet(f.μ, T)) / 2
    return isfinite(ladj) ? ladj : nothing
end

function ChangesOfVariables.with_logabsdet_jacobian(f::GaussianTransport, x)
    y = f(x)
    ladj = _gaussian_ladj(f, x, y)
    if isnothing(ladj) || !all(isfinite, MeasureBase._flat_storage(x)) || !all(isfinite, MeasureBase._flat_storage(y))
        ladj = MeasureBase._transport_ladj(logdensityof(f.μ, x), logdensityof(f.ν, y))
    end
    return y, ladj
end

function MeasureBase.transports_with_ladj(f::GaussianTransport, X)
    Y = MeasureBase.transports(f, X)
    ladj = _gaussian_ladj(f, X, Y)
    if isnothing(ladj)
        return Y, broadcast(MeasureBase._transport_ladj, MeasureBase.logdensities(f.μ, X), MeasureBase.logdensities(f.ν, Y))
    end
    A = MeasureBase._as_stream_batch(MeasureBase._flat_batch(X), f.μ)
    B = MeasureBase._as_stream_batch(MeasureBase._flat_batch(Y), f.ν)
    dims = Base.tail(size(A))
    if all(isfinite, A) && all(isfinite, B)
        return Y, isempty(dims) ? ladj : fill(ladj, dims)
    end
    finite(A) = _batch_results(_column_all(isfinite.(_as_columns(A))), A)
    fallback = MeasureBase._transport_ladj.(MeasureBase.logdensities(f.μ, X), MeasureBase.logdensities(f.ν, Y))
    return Y, ifelse.(finite(A) .& finite(B), ladj, fallback)
end

# Parameters follow the batches to the device:
function Adapt.adapt_structure(to, m::MvNormalMeasure)
    d = m.obj
    asmeasure(MvNormal(Adapt.adapt(to, d.μ), _adapt_cov(to, d.Σ)))
end
function _adapt_cov(to, Σ::PDMats.PDMat)
    chol = Σ.chol
    PDMats.PDMat(Adapt.adapt(to, Σ.mat), Cholesky(Adapt.adapt(to, chol.factors), chol.uplo, chol.info))
end
_adapt_cov(to, Σ::PDMats.PDiagMat) = PDMats.PDiagMat(Adapt.adapt(to, Σ.diag))
_adapt_cov(to, Σ::PDMats.ScalMat) = Σ


# Dirichlet: densities over the simplex, transports via the stick-breaking
# Beta transports (M. J. Betancourt, "Cruising The Simplex: Hamiltonian
# Monte Carlo and the Dirichlet Distribution", arXiv:1010.3436), with the
# cumulative sums and products running along the variate dimension. The
# orientation is FlatPPL's: the break fractions `z_i ~ Beta(α_i, Σ_{j>i} α_j)`
# give `x_i = z_i * (1 - Σ_{j<i} x_j)`.

# The input coordinates need only sum to one up to the simplex tolerance.
# Split each coordinate on the lattice of spacing eps(1). The high parts
# of a simplex point then sum exactly in any order, including on devices.
function _simplex_mass_offset(X, s)
    u = eps(float(promote_type(typeof(s), eltype(X))))
    hi = round.(X ./ u) .* u
    (_column_sums(identity, hi) .- 1) .+ _column_sums(identity, X .- hi)
end

# The change in the Gamma(a,1) log density from a to s*x. Close to the
# mean it is (a-1)*(log1p(t)-t)-t for t=(s*x-a)/a.
@inline _dirichlet_delta(s, x, a) = muladd(s, x, -a)
@inline _dirichlet_delta(s::T, x::T, a::T) where {T<:Union{Float32,Float64}} = fma(s, x, -a)
@inline function _dirichlet_deviance(a, s, x)
    y = s * abs(x)
    δ = _dirichlet_delta(s, abs(x), a)
    t = δ / a
    r = y / a
    near = abs(t) < one(t) / 4
    near === true && return (a - 1) * _log1pmx_of(t, r) - t
    c = a - 1
    finite = isfinite(r)
    logratio = finite === true ? _clog(c, r) :
        _clog(c, ifelse(finite, r, y)) - ifelse(finite, zero(a), _clog(c, a))
    direct = logratio - δ
    near === false && return direct
    tn, rn = ifelse(near, t, zero(t)), ifelse(near, r, one(r))
    ifelse(near, (a - 1) * _log1pmx_of(tn, rn) - tn, direct)
end

# If independent unit Gamma variates are written as s*x_i, their joint
# density is the Dirichlet density times Gamma(sum(α),1) at s, divided by
# s^(K-1). Choosing s=sum(α) puts the Gamma factors near their means.
# The exponential correction accounts for the stored sum of the x_i.
function _concentrated_dirichlet_logd(α, s, X)
    kernel = _column_sums(identity, _dirichlet_deviance.(α, s, X))
    normalizer = _dirichlet_at_mean(α, s)
    (kernel .+ normalizer) .+ s .* _simplex_mass_offset(X, s)
end

_dirichlet_at_mean(α, s) =
    (length(α) - 1) * log(s) + sum(a -> _gamma_logd(a, a), α) - _gamma_logd(s, s)

# Accumulate each host column in one pass without allocating the high and
# low parts or a separate log-density array for every component.
function _concentrated_dirichlet_logd(α::StridedVector{<:AbstractFloat}, s, X::StridedMatrix{<:AbstractFloat})
    normalizer = _dirichlet_at_mean(α, s)
    u = eps(float(promote_type(typeof(s), eltype(X))))
    _dirichlet_column.(Ref(α), s, normalizer, u, eachcol(X))
end

function _dirichlet_column(α, s, normalizer, u, x)
    kernel = zero(normalizer)
    hi, lo = zero(u), zero(u)
    for i in eachindex(α, x)
        y = x[i]
        h = round(y / u) * u
        hi += h
        lo += y - h
        kernel += _dirichlet_deviance(α[i], s, y)
    end
    (kernel + normalizer) + s * ((hi - 1) + lo)
end

_dirichlet_logbeta(α, s, ::Nothing) = sum(loggamma, α) - loggamma(s)
_dirichlet_logbeta(α, s, logB) = logB

function _dirichlet_logd(α, s, logB, X)
    native = typeof(eps(float(eltype(α)))) <: Union{Float16,Float32,Float64}
    concentrated = native && s >= _concentrated * length(α)
    concentrated === true && return _concentrated_dirichlet_logd(α, s, X)
    direct = _column_sums(identity, _clog.(α .- 1, abs.(X))) .- _dirichlet_logbeta(α, s, logB)
    concentrated === false && return direct
    ifelse.(concentrated, _concentrated_dirichlet_logd(α, s, X), direct)
end

_dirichlet_partype(P, X) = promote_type(P, typeof(eps(float(promote_type(P, eltype(X))))))

function _dirichlet_logd(d::Dirichlet, X)
    # A wider observation also requires the normalizer in that precision.
    P = typeof(d.lmnB)
    T = _dirichlet_partype(P, X)
    if T !== P
        α = T.(d.alpha)
        return _dirichlet_logd(α, sum(α), nothing, X)
    end
    _dirichlet_logd(d.alpha, d.alpha0, d.lmnB, X)
end

# Traced concentration arrays cannot be stored in a Distributions.Dirichlet.
function MeasureBase._dirichlet_logpdf(α::AbstractVector, X::AbstractArray)
    Xc = _as_columns(X)
    T = _dirichlet_partype(eltype(α), Xc)
    a = eltype(α) === T ? α : T.(α)
    ℓ = _dirichlet_logd(a, sum(a), nothing, Xc)
    _batch_results(_masked(ℓ, _simplex_mask(Xc)), X)
end

for bhead in (:batched_logdensityof_impl, :batched_logdensity_def)
    @eval function MeasureBase.$bhead(m::DirichletMeasure, X::AbstractArray)
        Xc = _as_columns(X)
        inside = _simplex_mask(Xc)
        inside === false && return oftype(m.obj.lmnB + zero(eltype(X)), -Inf)
        ℓ = _dirichlet_logd(m.obj, Xc)
        _batch_results(inside === true ? ℓ : _masked(ℓ, inside), X)
    end
end
MeasureBase.logdensity_def(m::DirichletMeasure, x::AbstractVector) = MeasureBase.batched_logdensity_def(m, x)
MeasureBase.unsafe_logdensityof(m::DirichletMeasure, x::AbstractVector) = MeasureBase.batched_logdensityof_impl(m, x)

@inline _simplex_mask(Xc::AbstractArray) = MeasureBase._in_stdsimplex(Xc)

# The Beta parameters of the break fractions of the first `K - 1` components:
@inline _stick_breaking_params(d::Dirichlet) = (_dropback(d.alpha), _dropfront(_rev_cumsum(d.alpha)))

# The break fractions `z` and their complements `c = 1 - z` are the shares
# of a component and of the following ones in the remaining stick, both
# from the suffix sums, so that they stay exact also for small components.
# Their incomplete beta functions give the logistic variates of both tails:
function MeasureBase.batched_transport_to_std(::Type{StdLogistic}, d::Dirichlet, X::AbstractArray)
    K = length(d)
    αs, βs = _stick_breaking_params(d)
    Xc = _as_columns(X)
    S = _suffix_sums(Xc)
    Sk = _rows(S, 1:(K - 1))
    z = _unit_clamp.(_ratio_or_zero.(_rows(Xc, 1:(K - 1)), Sk))
    c = _unit_clamp.(_ratio_or_zero.(_rows(S, 2:K), Sk))
    L = _beta_logit.(αs, βs, _nonnan.(z, 1 // 2), _nonnan.(c, 1 // 2))
    _from_columns(_nan_columns(L, _simplex_mask(Xc)), X)
end

@inline _beta_logit(α, β, z, c) = _logit_of_tails(_beta_tails(α, β, z, c)...)

function MeasureBase.batched_transport_from_std(::Type{StdLogistic}, d::Dirichlet, L::AbstractArray)
    αs, βs = _stick_breaking_params(d)
    Lc = _as_columns(L)
    fractions = _beta_quantiles.(αs, βs, logistic.(Lc), logistic.(.-Lc))
    z, r = first.(fractions), last.(fractions)
    # Each component takes its fraction of the remaining stick, the last one
    # all of it:
    X = vcat(z, _ones_row(z)) .* vcat(_ones_row(r), cumprod(r; dims = 1))
    _from_columns(_nan_columns(X, _column_all(.!isnan.(Lc))), L)
end

@inline _suffix_sums(X::AbstractArray) = reverse(cumsum(reverse(X; dims = 1); dims = 1); dims = 1)
@inline _ones_row(X::AbstractVector) = @_adignore fill!(similar(X, 1), 1)
@inline _ones_row(X::AbstractMatrix) = @_adignore fill!(similar(X, 1, size(X, 2)), 1)
@inline _ratio_or_zero(a, b) = ifelse(iszero(b), zero(a), a) / ifelse(iszero(b), one(b), b)

MeasureBase.transport_to_std(::Type{StdLogistic}, d::Dirichlet, x) = MeasureBase.batched_transport_to_std(StdLogistic, d, x)
MeasureBase.transport_from_std(::Type{StdLogistic}, d::Dirichlet, l) = MeasureBase.batched_transport_from_std(StdLogistic, d, l)

Adapt.adapt_structure(to, m::DirichletMeasure) = asmeasure(Dirichlet(Adapt.adapt(to, m.obj.alpha)))
