# Migrating from 0.14 to 0.15

MeasureBase 0.15 requires Julia 1.10 or later. Packages that support only 0.14 must update their compatibility bounds after testing the changes below.

## Updating model code

| In 0.14 | In 0.15 |
|:--|:--|
| `insupport(μ, x)` | `insupportof(μ, x)` |
| `params(μ)` | `paramsof(μ)` |
| `density_def(μ, x)` | `exp(logdensity_def(μ, x))` |
| `pullback(f, ν)` | `pullbck(f, ν)` or `ν ⊙ f` |
| `SpikeMixture(μ, w, s)` | `w * μ + s * Dirac(0.0)` |
| `rand(μ, n)` | `rand(μ^n)` |
| `StandardNormal()`, `StandardUniform()` | `StdNormal()`, `StdUniform()` |

**Check every use of `⊙`.** The operator now constructs a pullback. To form a posterior from a likelihood and a prior, use `mintegrate(ℓ, prior)`.

Use `asmeasure(d)` to work with a Distributions.jl distribution. When both packages export `Dirac`, qualify it as `MeasureBase.Dirac`.

## Sampling and batches

Use a power to request independent draws. In a flat batch, the variate dimensions come first. For example, each column below holds one two-dimensional variate.

```jldoctest
julia> using MeasureBase, Random

julia> μ = StdNormal()^2;

julia> X = rand(Xoshiro(42), Float32, StdNormal()^(2, 5));

julia> size(X), eltype(X), size(logdensities(μ, X))
((2, 5), Float32, (5,))
```

Use `rand(ctx, μ)` with a HeterogeneousComputing `GenContext` to choose the RNG, floating-point precision and compute unit.
Discrete draws and point masses preserve their atoms. A flat stream may widen its element type or reject values that it cannot represent exactly.

## Densities and transports

- Use `logdensity_rel(μ, ν, x)` for a log density ratio. An observation outside both supports gives `NaN`. An observation outside only the numerator's support gives `-Inf`.
- Treat `normalize(μ)` as a measure. Its concrete type can change. If the mass is unknown, the normalized density is unavailable.
- Use `transport_to(target, source)` for a single variate and `transports(f, X)` for a batch. Weight factors no longer contribute to transport Jacobians.
- Dirichlet transports now use the opposite stick-breaking orientation. To reuse standard uniform coordinates from 0.14, complement each coordinate with `1 .- u`. The reference measure is coordinate Lebesgue measure on the simplex.

## Updating a measure implementation

- Define `MeasureBase.insupportof` and `MeasureBase.paramsof` in place of the old names.
- Define `basemeasure` and `logdensity_def`, or specialize `MeasureBase.logdensityof_impl`. Declare `MeasureBase.mspace_flatsize(::Type{<:MyScalar}) = ()` for scalar variates.
- For array variates, declare `MeasureBase.mspace_ndims` and implement the batched density kernel. See [Extension API](@ref) for variable-length streams.
- Replace `transport_origin`, `to_origin` and `from_origin` with `MeasureBase.preferred_stdmeasure`, `MeasureBase.transport_to_std` and `MeasureBase.transport_from_std`. Declare `massof` when the mass is known.
- Implement `MeasureBase.batched_rand_impl` for custom batched draws. A standard transport already supplies a default sampler. Keep `rand(rng, T, μ)` methods for specific nonfloating representations where needed.

Load `Test` to use `MeasureBase.Interface.test_interface` and `test_transport`. See [Implementing measures](@ref) for a complete example and [Concepts](@ref) for the batch and transport conventions.
