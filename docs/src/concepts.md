# Concepts

MeasureBase provides one implementation per measure type for densities,
transports and random variates, for single variates and for batches, on
the CPU, on GPUs and under Reactant.

## Batched first

A single variate is a batch with zero batch dimensions. The point API
(`logdensityof`, `transport_to(ν, μ)(x)`, `rand`) and the batched API
(`logdensities`, `transports`, `rand(μ^n)`) run the same kernels, so they
can't drift apart. Static arrays keep the point path allocation-free.

```julia
using MeasureBase

μ = StdNormal()^3
X = rand(μ^100)            # batch of 100 variates, nested view of a 3×100 matrix
logdensities(μ, X)         # 100 log-densities
f = transport_to(StdUniform()^3, μ)
transports(f, X)           # the batch transported to the unit cube, or f.(X)
Y, ladjs = transports_with_ladj(f, X)   # and the 100 log-abs-det Jacobians
```

**Variate rank.** [`MeasureBase.mspace_ndims`](@ref) gives the number of
dimensions of the variates of a measure type, `0` for scalar variates. It
is derived from [`MeasureBase.mspace_flatsize`](@ref) where the size is
known, declared by array-variate leaf measures and derived by structural
measures. Kernels only need the rank. Sizes are optional declarations,
used for validation, for stream consumption and for static fast paths,
never for routing. Without a rank, the batched defaults throw with a
message naming the missing declaration, point densities and point
transports to standard measures keep working.

**Stream rank.** Numeric batches of measures with structured variates of
fixed stream size, tuple products and powers of them, are batches of flat
streams. [`MeasureBase.stream_ndims`](@ref) gives the number of leading
dimensions of a single variate in a numeric batch: the variate rank for
numeric variates, one for streams. The variates of a power of a tuple
product are struct arrays of the power's rank, so `T^(2, 3)` has variate
rank 2 and stream rank 1. A numeric vector is a single stream, so for
`T = productmeasure((StdNormal(), StdExponential()^2))` the vector
`[a, b1, b2]` stands for the variate `(a, [b1, b2])`, and for scalar
marginals it is the vector of the marginal variates.

**Flat batches.** A flat batch is an array `(variate dims..., batch
dims...)`. Batched kernels return arrays over the batch dimensions (a
number for a single variate), possibly lazily. Entry points accept nested
arrays (ArraysOfArrays containers are fused into their flat storage,
ragged containers are evaluated variate by variate), tuples and named
tuples of batches for tuple-valued variates, struct arrays and arrays of
tuples. `rand` of a power of a tuple product returns a struct array.

**Batched transports.** `transports(f, X)` takes a batch `X` of variates
of `μ` like `logdensities(μ, X)` does and returns the batch of transported
variates of `ν` (for `f = transport_to(ν, μ)`) over the batch dimensions
of `X`: an array of numbers for scalar variates, nested arrays over flat
storage for array variates, struct arrays for tuple variates. The result
is materialized (static for static batches), not a view of temporary
arrays, and shares no memory with `X`, also for identity transports (as
do the results of `f(x)` for array variates). Broadcasting `f.(X)` is the
same operation, so `f.(x)` of a single vector variate `x` of a measure
with vector variates is `f(x)`, and fused arguments (`f.(X .+ 1)`) are
materialized once before the transport. `transports_with_ladj(f, X)`
returns the transported batch together with the log-abs-det Jacobians
of the transport, an array over the batch dimensions like the results of
`logdensities`, the batched form of `with_logabsdet_jacobian(f, x)`.

**Static variates.** Sizes are `MeasureBase.SizeLike` throughout, tuples
of integers and static integers or a `StaticArraysCore.Size`. On the
CPU, bulk draws of a fully static size are static arrays and stream splits
and reshapes keep them static: `rand`, `transport_to` and `logdensityof`
of a measure whose variate sizes are all static are type stable and
allocation-free, for powers, tuple and named tuple products and binds
over them. Each static size compiles separately. Large static draws fill
the array in a loop to limit first-call compilation time. Other compute
units allocate their own arrays.

## Parameter batches

Arrays of measures, for example the measures a likelihood kernel returns
for an array of parameter values, are evaluated as batches. Broadcasting
`logdensityof` (or `densityof`) over an array of measures `ms` keeps the
ordinary broadcasting semantics: `logdensityof.(ms, x)`,
`logdensityof.(ms, xs)`, and `logdensityof.(ms, Ref(x))` for an array
variate `x` shared by all measures. `logdensities(ms, X)` is the named
form for flat batches of variates, the batch dimensions of `X` broadcast
against the dimensions of `ms`. Broadcasting over a likelihood,
`logdensityof.(Ref(ℒ), Θ)`, evaluates the measures of its kernel for an
array (or struct array) of parameter values `Θ` that way, and density
measures, e.g. posteriors `mintegrate(ℒ, prior)`, evaluate batches of
variates as the batch of the base measure plus the batch of the
integrand.

```julia
using MeasureBase, StructArrays
using AffineMaps: MulAdd

data = randn(100)
ℒ = likelihoodof(θ -> pushfwd(MulAdd(θ.σ, θ.μ), StdNormal())^length(data), data)
Θ = StructArray((μ = randn(1000), σ = rand(1000) .+ 0.5))
logdensityof.(Ref(ℒ), Θ)                # 1000 log-likelihoods
prior = productmeasure((μ = StdNormal(), σ = StdExponential()))
logdensities(mintegrate(ℒ, prior), Θ)   # 1000 posterior log-densities
```

Fused evaluation, also on GPUs:

- Measures with scalar variates: one broadcast over the measures and the
  batch, over the parameter columns of struct arrays of measures
  (broadcasting a kernel over a struct array of parameters returns one).
  Likelihoods with scalar observations broadcast over the parameter
  columns directly, also under Reactant.
- Arrays of powers of the same shape, e.g. likelihoods of independent
  observations: one broadcast of their base measures over the power
  dimensions.
- Density measures: the batch of the base measure plus the batch of the
  integrand. On the host, the integrand is evaluated only at the variates
  within the support of the base measure, device and traced batches
  evaluate it everywhere and mask the result.

Other measures with array variates and measures with tuple variates are
evaluated measure by measure, each with its own batched kernel.

### Backend support

- On CUDA, batched Gamma and Beta densities and transports to and from
  `StdNormal()` run on the device. Dirichlet densities and the transport
  from the simplex to the unit cube are also tested. Affine pushforwards
  support density evaluation on CUDA for dense, square, invertible
  matrices and vector variates of the same type (`Float32` or `Float64`).
- Under Reactant, batched Gamma, Beta and Dirichlet densities compile with
  fixed distribution parameters. Gamma and Beta transports to `StdNormal()`
  support traced variates and their first derivatives. The inverse
  transports still require untraced inputs. Capture a fixed `Dirichlet` or
  dense-covariance `MvNormal` when tracing over the variates. Their
  parameter structs cannot store traced arrays. Products of scalar
  `Normal` marginals accept traced variates with captured or
  device-resident mean and scale columns.
- On the host and under Reactant, a Beta shape near machine epsilon
  can make the smaller tail round to zero even at an interior point.
  The resulting standard normal variate then saturates.
- On JLArrays, Dirichlet batches support density evaluation. Use host
  arrays for the transport from standard logistic coordinates to the
  simplex, since its stick-breaking setup requires a `reverse` kernel
  unavailable on the JLArrays CPU backend. For `MvNormal`, use diagonal
  or scalar covariances on JLArrays. Dense covariances depend on
  triangular matrix operations and are tested on CUDA.

## Support and shape conventions

- Log densities are `-Inf` outside of the support. Measures on integer
  counts exclude non-integer values. Atoms can have infinite coordinates,
  for example `logdensityof(Dirac(Inf), Inf) == 0`. `NaN`
  inputs give `NaN` or `-Inf`. Relative densities keep `+Inf`, `-Inf` and
  `NaN`.
- `StdNormal` and `StdLogistic` include `±Inf` in their support,
  `StdExponential` includes `Inf`. Their densities are `-Inf` there, and
  their transports map infinite values to limits or floored values (`Inf`
  in `StdLogistic` to `37.5` in `StdNormal`). Wrapped continuous
  distributions don't include infinite values in their support.
- Transports return `NaN` outside of the support of the source measure.
  Finite inputs can overflow when the transformed value exceeds the
  result type's range. Uniform inputs are clamped into the open unit
  interval before quantiles. Some tail conversions floor probabilities
  at the smallest positive float.
- Components without degrees of freedom, such as point masses in
  products, binds and combinations, contribute no standard coordinates.
  Transports don't return `NaN` for their out-of-support values, which
  show only in densities and as a `-Inf` log-abs-det Jacobian. Other
  discrete measures have no transports.
- Variates of the wrong shape (rank, size, container or
  tuple arity) throw an `ArgumentError` at the entry points, raised by
  [`MeasureBase.checked_arg`](@ref) and, for densities, by comparing flat
  batches with [`MeasureBase.mspace_flatsize`](@ref) where it is known.
  Standard measures and wrapped real distribution families require real
  scalar elements in points and batches.
  A correctly shaped point can still lie outside the domain of a
  pushforward's inverse. Inside an enclosing stream, a [`mbind`](@ref)
  conditional kernel must accept primary values outside their support
  because the stream splitter needs the secondary variate's size there.
- Kernels are branch-free where a condition may be a device or traced
  value (support masks evaluate both branches), so implementations must
  not throw outside the support.

## Streams

Variates of `mcombine(vcat, ...)`, of binds and of tuple products inside
such combinations are flat vectors, consumed with the with-rest protocol.
Point forms take a single stream `x` (a vector) and return
`(result, x_μ, x_rest)`, with the consumed variate `x_μ` (binds need it)
and the unconsumed rest of the stream.

Batched forms take a batch of streams `X`, an array `(rows, batch
dims...)` with the streams along the first dimension, and a multiplicity
`sz::SizeLike`: each stream holds `prod(sz)` consecutive variates of the
measure, which are consumed together, and they return `(result, X_rest)`.
The result is a batch over `(sz..., batch dims...)`: log-densities as an
array of that shape, variates as a flat batch `(variate dims..., sz...,
batch dims...)`, standard variates as streams `(dof * prod(sz), batch
dims...)`. Scalar variates are consumed as `(1, sz..., batch dims...)`.
A single stream with `sz == ()` is the point case. Powers pass their size
as multiplicity to their base, combined measures and tuple products split
rows by their fixed stream lengths.

[`MeasureBase.fixed_stream_size`](@ref) decides whether a batch of
streams is consumed in fused operations or stream by stream: measures for
which it is false are only called with single streams and `sz == ()`, the
outermost stream combinator loops over the streams.

## Transport

`transport_to(ν, μ)` returns a [`MeasureBase.TransportFunction`](@ref).
`f(x)` transports a variate, `transports(f, X)` (or `f.(X)`) a whole
batch. Transports are invertible (`InverseFunctions.inverse`) and provide
their log-abs-det Jacobian (`ChangesOfVariables.with_logabsdet_jacobian`,
batched [`transports_with_ladj`](@ref)). Transports map normalized laws:
weights don't change them, and the log-abs-det Jacobian is the density
ratio of the normalized measures, which requires their masses
([`massof`](@ref)). With unknown mass, a transport or its Jacobian can
still be available from the structure of the measure.

Transport goes through standard measures (`StdUniform`, `StdNormal`,
`StdExponential`, `StdLogistic` and their powers) as pivots. Each measure
type states its preferred standard measure
([`MeasureBase.preferred_stdmeasure`](@ref)), the pivot for a pair of
measures is chosen by [`MeasureBase.promote_stdmeasure`](@ref), and
[`MeasureBase.stdconvert`](@ref) converts between standard measures in
log form. The conversions between `StdNormal`, `StdExponential` and
`StdLogistic` are tail-accurate for finite variates, except from
`StdLogistic` to `StdNormal`, which saturates where the logistic tail
probability falls below the smallest positive float. Conversions from and
to `StdUniform` are limited by the resolution of uniform variates near
one. Measure types implement transport to and from
their preferred standard measure only. Standard variates are flat
streams `(dof, batch dims...)`.

[`getdof`](@ref) gives the degrees of freedom of a measure, and
[`fast_dof`](@ref) gives them where they are static or take constant time:
for standard measures, Lebesgue measure, point masses, wrapped univariate
and Dirichlet distributions, and for powers, tuple products, products over
arrays of marginals with one degree of freedom each and combinations of
measures with fast degrees of freedom. Other measures return
`MeasureBase.NoFastDOF`. Transports and random variate generation split
streams of standard variates into the chunks of single variates with
`fast_dof`. Without it, composed measures consume their standard variates
component by component (the with-rest path, see [Streams](@ref)) and
other measures fall back to `getdof`, once per call. Neither is used
inside kernels.

## Random variates

`rand(ctx::GenContext, μ)` draws a variate with the random number
generator, precision and compute unit of the generative context `ctx`
(from HeterogeneousComputing). Floating-point types in `rand(T, μ)` and
`rand(rng, T, μ)` select the context precision. Other types can request a
representation supplied by `rand(rng::AbstractRNG, ::Type{T}, μ::MyMeasure)`.
Combinators pass this request to their component measures.
Batches of variates are drawn as variates of powers,
`rand(ctx, μ^n)`. By default, standard variates are drawn in bulk on the
compute unit and transported to `μ`.

Variates are generated on the compute unit of the context, there is no
fallback to the host. Wrapped Bernoulli and Poisson distributions have
samplers for other compute units and for compiled code, also as marginals
of array products with their parameters on the compute unit. Measures that
have neither a standard transport nor such a sampler, e.g. wrapped
binomial distributions, draw for host contexts only and throw an
`ArgumentError` for others.

These samplers use the context precision for their parameters. In a
`Float16` context the Poisson sampler uses `Float32` uniforms and
arithmetic to resolve the tails and avoid overflow. In `Float32` contexts
Poisson rates are limited to `2^24 - 2^16`, and the distribution function
of the variates is accurate to about `1e-7`. Host contexts draw with the
samplers of Distributions.

Measures draw from the generator of the context in sequence. Generators
with stream keys (`rootrng`, `subrng` and `subcontext` in
HeterogeneousComputing) give algorithms independent, reproducible
streams, e.g. `rand(subcontext(ctx, :prior, i), μ)`. Deriving them is up
to the caller, since the same key always yields the same draws.

Continuous draws use the context precision. Integer variates (e.g. of
counting measures) stay integers. Point masses and transformed atoms keep
their exact values. A broadcast map on a tuple product applies this rule
to each field. A map that can mix or reorder the fields keeps the whole
result at the precision of the map when any field is atomic.

Flat streams from `vcat` need a common element type. For example, a
`Float32` draw combined with the atom `2^24 + 1` uses `Float64`.
If the stream cannot preserve the atom, the draw throws an `ArgumentError`.
On the host, batches of point masses with numeric atoms are
`FillArrays.Fill`s (static arrays for static sizes), from `rand` and from
transports alike, so constant components of struct array batches are
recognizable. Other compute units get dense arrays.

## Moments

`mean`, `var`, `std` and `cov` (from Statistics) give the moments of the
normalized law of a measure where they are known exactly: for wrapped
distributions, standard measures, point masses, weighted and normalized
measures, products and powers (in the layout of their variates,
covariances for scalar marginals only) and, with AffineMaps loaded, affine
pushforwards. Other measures throw an `ArgumentError`, MeasureBase doesn't
estimate moments by sampling.

## Automatic differentiation

MeasureBase implements the densities, transports and Stieltjes measure
functions of the wrapped Normal, Uniform, Exponential, Logistic, Cauchy,
Laplace, LogNormal, Weibull, Gamma, Beta, Poisson and Bernoulli
distributions itself, and those of Chisq, Erlang, InverseGamma, FDist and
BetaPrime via the gamma and beta families. ForwardDiff, Zygote and
Mooncake differentiate them with respect to variates and parameters.
Other distributions go through the cdfs and quantiles of Distributions,
so their parameter derivatives under Zygote are those of Distributions
and SpecialFunctions. SpecialFunctions has no derivatives with respect to
the shape parameters of the incomplete gamma and beta functions, Zygote
gives zeros for them. Mooncake is recommended for these distributions.

In Multinomial batches, a positive count at a zero probability has
limiting probability derivative `+Inf` and floating-count derivative `-Inf`.
Native ForwardDiff, Zygote, Mooncake and reverse Enzyme preserve the
probability derivative for a selected column and give zero contribution
from unselected columns. Reactant's default reverse mode and native Enzyme
count gradients can propagate `NaN` from an unselected zero-mass column.
Use Enzyme's strong-zero mode for these batches. For example, use
`Reactant.@jit Enzyme.gradient(Enzyme.set_strong_zero(Enzyme.Reverse), f, p)`
with Reactant. ForwardDiff's `nansafe_mode` preference preserves inactive
directions when differentiating floating counts at zero probabilities.

## Measure combinators

- `powermeasure(μ, dims)` or `μ^dims`: variates `(base dims..., power
  dims...)`, the innermost base dimensions first. Results are nested views
  over the flat storage.
- `productmeasure(μs)` for arrays, tuples and named tuples of measures.
  Arrays of isbits parameterized marginals are stored as struct arrays and
  evaluated in fused kernels on supported backends (see [Backend support](@ref)).
- `mcombine(vcat, α, β)` and `mcombine(merge, α, β)`, `mbind(k, μ)`
  (flat stream variates for `vcat`, merged named tuples for `merge`).
- `pushfwd(f, μ)` and `pullbck(f, μ)`, with batched application for
  `Base.BroadcastFunction` and AffineMaps functions. The variate size of a
  pushforward is declared (`pushfwd(f, μ; varsize)`), the size of the
  origin for `Base.BroadcastFunction`s, or follows from the type `f`
  returns for variates of the variate rank (or static size) of the origin.
  Otherwise it is learned from `f` applied to a test value of `μ` when an
  operation needs it. Point masses map immediately, so
  `pushfwd(f, Dirac(x))` returns `Dirac(f(x))`.
- `weightedmeasure`, `superpose`, `restrict`, `mintegrate`,
  `mintegrate_exp`, `half`.
- `truncate(μ, a..b)` for measures with scalar variates and a Stieltjes
  measure function ([`smf`](@ref), the generalization of the cdf to
  measures): densities of `μ` inside the interval, the mass of `μ` on it,
  transports and draws via the interval masses `smf(μ, a, x)` and their
  inverse `invsmf(μ, a, p)` (see [`invsmf`](@ref)). These default to
  differences of `smf`, or of the complementary [`csmf`](@ref) (the
  generalization of the ccdf, with the inverse [`invcsmf`](@ref)) in the
  upper tail, so truncations to either tail keep their precision. The
  standard measures and wrapped normal and logistic distributions also
  resolve variates close to an interior bound. `normalize(truncate(μ,
  a..b))` is the conditional law. [`logsmf`](@ref) and [`logcsmf`](@ref) (with their
  inverses) can resolve probabilities beyond floating-point underflow when
  the parent implements the corresponding log tail and log quantile.
  The defaults take the logarithm of a linear probability or exponentiate
  the input before inversion.

The operators `⋄` (pushforward), `⊙` (pullback), `▷` (bind), `⊗`
(product), `∫`, `∫exp`, `𝒹` and `log𝒹` are shorthands for these, see
[`MeasureBase.MeasureOperators`](@ref).

**Pushforward functions.** The function `f` of `pushfwd(f, μ)` takes
single variates of `μ` as `rand(μ)` returns them (nested arrays for
powers of array-variate measures, tuples for tuple products) and returns
the variates of the pushforward. Batched kernels (`rand(ν^n)`,
`logdensities`, `transports`) apply `f` and its inverse to batches of
variates with [`MeasureBase.batched_apply(f, X)`](@ref MeasureBase.batched_apply),
variate by variate by default. `Base.BroadcastFunction(g)` applies `g` to
each number of the flat storage of a batch, its variates keep the layout
of those of `μ`, and the AffineMaps extension applies affine maps to
batches of vectors as matrices of columns. Functions with a fused
implementation over whole batches specialize `batched_apply`:

```julia
using MeasureBase, InverseFunctions, ChangesOfVariables
using ArraysOfArrays: flatview

struct Rotation
    θ::Float64
end
rotmatrix(f::Rotation) = [cos(f.θ) -sin(f.θ); sin(f.θ) cos(f.θ)]
(f::Rotation)(x) = rotmatrix(f) * x
InverseFunctions.inverse(f::Rotation) = Rotation(-f.θ)
ChangesOfVariables.with_logabsdet_jacobian(f::Rotation, x) = (f(x), zero(eltype(x)))

# A batch of vectors is a vector of views into the columns of a matrix:
MeasureBase.batched_apply(f::Rotation, X) = rotmatrix(f) * flatview(X)

ν = pushfwd(Rotation(0.3), StdNormal()^2; varsize = (2,))
X = rand(ν^1000)   # a single matrix product
logdensities(ν, X)
```

## Extension points

Measure types implement the following, all other functionality is
derived.

| Aspect | Scalar-variate leaf | Array-variate leaf | Composed measure |
|:--- |:--- |:--- |:--- |
| Density | `logdensity_def`, `basemeasure`, `insupportof` | the same, plus `batched_logdensityof_impl`, or define `batched_logdensity_def` for both point and batch inputs | kernels via components, with-rest forms |
| Mass | `massof` | the same | derived, `massof` for value-dependent sizes |
| Transport | `preferred_stdmeasure`, `transport_to_std`, `transport_from_std` | also `batched_transport_to_std`, `batched_transport_from_std` | with-rest forms, `fixed_stream_size` |
| Random | `batched_rand_impl` or `rand_impl` (derived from a transport) | `batched_rand_impl` (derived from a transport) | derived, `rand_impl` for value-dependent sizes |
| Declarations | `mspace_flatsize` | `mspace_ndims`, optionally `mspace_flatsize` | derived, `mspace_ndims` for value-dependent sizes |
| Degrees of freedom | `getdof` and `fast_dof` where they differ from those of the base measure (e.g. over counting measures) | the same | derived |

`logdensity_def(μ, x)` supplies the log density relative to
`basemeasure(μ)` for the base-measure descent in `logdensity_rel`.
A leaf can specialize `logdensityof_impl(μ, x)` for its density relative
to the root. Relative-density evaluation still needs the base-density
hook or a method for the pair of measures. Move pairwise specializations
of `logdensity_def(μ, ν, x)` to `MeasureBase.logdensity_rel_def(μ, ν, x)`
so descent can find them along the base chains.

A custom root can define its log density relative to another reference
through this same method. Products and powers sum the component log ratios.
For example, if `logdensity_rel(r, λ, x) == h(x)`, then
`logdensity_rel(r^2, λ^2, [a, b]) == h(a) + h(b)` on their common support.
Distinct roots need a known relation before their densities can be compared.

A measure whose base has the same concrete type and a different value
declares how many steps reach its root. If `basemeasure` decreases a
`depth` field by one at each step, the declaration is
`MeasureBase.basemeasure_depth(m::MyChain) = MeasureBase.static(m.depth)`.

All of these are declared `public` (see the [Extension API](@ref) page) and
must be qualified with `MeasureBase.` when extended. Methods for new
measure types keep the argument annotations of the generic methods, such
as `sz::MeasureBase.SizeLike` for batch sizes and multiplicities and
`Z::AbstractArray` for batches of standard variates. Without them, the
methods are ambiguous with the defaults. `MeasureBase.size_tuple(sz)`
gives a size as a tuple.

Measures come in two tiers:

- **Fixed-size variates.** Measures whose variates all have the same size
  declare their variate rank, `MeasureBase.mspace_ndims(::Type{<:M})`, and
  optionally their flat variate size, `MeasureBase.mspace_flatsize(::M)`
  (or the type form, for static sizes). They get the fused batched path:
  batches of densities, transports and draws, and the consumption of any
  number of variates per stream in a batch of streams, from their batched
  kernels. Their fast degrees of freedom (`fast_dof`) let transports and
  draws split batches of standard variates up front.
- **Value-dependent stream sizes.** Measures that consume a variable-sized
  part of a stream (like binds) implement the with-rest hooks
  [`MeasureBase.logdensityof_with_rest`](@ref),
  [`MeasureBase.batched_logdensityof_with_rest`](@ref),
  [`MeasureBase.transport_to_std_with_rest`](@ref),
  [`MeasureBase.transport_from_std_with_rest`](@ref),
  [`MeasureBase.batched_transport_to_std_with_rest`](@ref) and
  [`MeasureBase.batched_transport_from_std_with_rest`](@ref) (the batched
  forms for single streams and `sz == ()`), and declare
  `MeasureBase.fixed_stream_size(::Type{<:M}) = MeasureBase.static(false)`.
  Batches of such variates are evaluated variate by variate, see
  [Streams](@ref) for the conventions. These measures can omit
  `basemeasure`. Their densities and point transports of whole streams follow
  from the with-rest hooks, their degrees of freedom are unknown
  (`MeasureBase.NoDOF`) and their arguments are checked by the hooks.
  They also need `insupportof` (returning a `MeasureBase.NoFastInsupport`
  if the density checks the support), `preferred_stdmeasure` (the
  standard measure of their transports), `rand_impl`, `massof`, and
  `mspace_ndims` for vector variates.

Measures over trees and other structured values can implement the point
density and sampling hooks directly. Arrays of these values are scored
and drawn point by point. Point masses and counting measures accept such
values directly. For example, `logdensities(Dirac('a'), ['a', 'b'])` gives
`[0.0, -Inf]`. A constant log density uses `Float64` when the observation carries
no numeric precision and respects an explicit `HeterogeneousComputing.real_numtype`
for the observation type. A pair of tree measures can provide a direct
[`MeasureBase.transport_def`](@ref) that also applies to batches of trees.
The with-rest hooks are useful when a measure consumes part of a larger
stream. A custom stream representation supplies its own split and returns
a remainder supporting `isempty`.

A scalar-variate leaf `M` with `logdensity_def`, `basemeasure` and
`insupportof` has point densities. Batched densities, powers, products
and streams (`mcombine(vcat, ...)`, binds) need its variate size and rank,
both declared by `MeasureBase.mspace_flatsize(::Type{<:M}) = ()`. Random
variates need `batched_rand_impl` or `rand_impl`, or the standard
transport (`preferred_stdmeasure`, `transport_to_std`,
`transport_from_std`), which also provides `transport_to`. Random
variates and test values from the standard transport, and transports from
standard measures, need the variate rank as well, without it they throw
an `ArgumentError` that names the declaration. Transport Jacobians
(also in densities of pushforwards by transports) and the densities of
`normalize` need its mass, `MeasureBase.massof(::M) = MeasureBase.static(1.0)`
for a probability measure (static, so that `normalize` returns the
measure itself). `truncate` needs `smf` and `invsmf`. `csmf` and
`invcsmf` keep truncations to the upper tail accurate, the interval forms
`smf(::M, a, x)` and `invsmf(::M, a, p)` truncations close to their
bounds.

An array-variate leaf implements the density, mass and transport methods
of a scalar-variate leaf, typically with a power of Lebesgue measure
(`Lebesgue()^n`) as its base measure. It declares its variate rank
`MeasureBase.mspace_ndims(::Type{<:M})` and optionally its size
`MeasureBase.mspace_flatsize(::M)`, and implements batched kernels for
flat batches of its variates: `batched_logdensityof_impl` (densities
relative to the root measure), `batched_transport_to_std` and
`batched_transport_from_std`, and optionally `batched_rand_impl`. The
Distributions extension implements `MvNormal` and `Dirichlet` this way.
In place of the point `logdensity_def` and `batched_logdensityof_impl`,
an array-variate leaf may implement only
`MeasureBase.batched_logdensity_def`, from which both are derived.

- [`MeasureBase.logdensityof_impl`](@ref) implements `logdensityof`,
  [`MeasureBase.batched_logdensityof_impl`](@ref) implements
  `logdensities`. Measure types should specialize these (or
  `logdensity_def` and `basemeasure`), not `logdensityof` itself.
  [`MeasureBase.batched_logdensity_def`](@ref) is the batched form of
  `logdensity_def`. It has no generic method: measure types that
  implement it get `logdensity_def` and the default
  `batched_logdensityof_impl` from it, and the kernels of powers, products
  and weighted measures use it for their components.
- [`MeasureBase.batched_rand_impl`](@ref) is the primary extension point
  for random variates. [`MeasureBase.rand_impl`](@ref) defaults to it (with
  zero batch dimensions) and may be specialized for single variates. The
  default `batched_rand_impl` transports standard variates if the measure
  has a standard transport and calls `rand_impl` variate by variate
  otherwise, so measures that specialize `rand_impl` and have a standard
  transport should specialize `batched_rand_impl` as well. Structural
  measures draw single variates of their components via `rand_impl`.
- [`MeasureBase.tpmeasure_split_combined`](@ref) splits variates of
  binds and combinations with other value combination functions than
  `tuple`, `Pair`, `vcat` and `merge`.
- [`MeasureBase.transport_def`](@ref) may be specialized for direct
  transports between specific pairs of measure types. Batched transports
  and broadcasting then transport variate by variate with it, unless
  [`MeasureBase.batched_transport_def`](@ref) is specialized for the pair
  as well, for a fused batched transport. For scalar variates, e.g.
  `MeasureBase.batched_transport_def(ν::A, μ::B, X) = broadcast(x -> MeasureBase.transport_def(ν, μ, x), X)`.

The test utilities in [`MeasureBase.Interface`](@ref) check measure
implementations against these conventions.
