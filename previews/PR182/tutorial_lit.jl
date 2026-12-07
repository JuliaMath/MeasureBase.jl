#md # # Tutorial
#nb # # MeasureBase.jl Tutorial
#jl # # MeasureBase.jl Tutorial
#
# This tutorial introduces the main features of MeasureBase.jl: measures and
# their densities, random variates, measure combinators, transport between
# measures, batches of variates, and likelihoods and posteriors.
#
#md # You can also download this tutorial as a
#md # [Jupyter notebook](measurebase_tutorial.ipynb) and a plain
#md # [Julia source file](measurebase_tutorial.jl).
#
#md # Table of contents:
#md #
#md # ```@contents
#md # Pages = ["tutorial.md"]
#md # Depth = 3
#md # ```


# ## Measures and densities
#
# A measure assigns a size to sets of values, the variates of the measure.
# Probability distributions are measures with a total mass of one. Lebesgue
# measure, which gives lengths and volumes, and counting measure, which
# gives the number of elements of a set, are measures with infinite mass.
#
# MeasureBase provides four standard measures, the standard normal
# distribution `StdNormal()`, the uniform distribution on the unit interval
# `StdUniform()`, the exponential distribution with unit rate
# `StdExponential()` and the standard logistic distribution `StdLogistic()`:

using MeasureBase

μ = StdNormal()
#md nothing # hide

# `logdensityof` and `densityof` (from
# [DensityInterface.jl](https://github.com/JuliaMath/DensityInterface.jl))
# evaluate the density of a measure at a variate:

logdensityof(μ, 0.5)

#-

densityof(μ, 0.5)

# A density is always the density of one measure relative to another. Each
# measure defines its density relative to a base measure, and the chain of
# base measures ends at a root measure: Lebesgue measure for continuous
# measures on the real numbers, counting measure for measures on the
# integers. `logdensityof` gives the density relative to the root measure,
# `logdensity_rel` takes the second measure explicitly:

logdensity_rel(μ, Lebesgue(), 0.5)

#-

logdensity_rel(μ, StdLogistic(), 0.5)

# Outside of the support of a measure, the log-density is `-Inf`.
# `insupportof` tells whether a value lies in the support:

logdensityof(StdExponential(), -1.0), insupportof(StdExponential(), -1.0)

# Measures don't have to be normalized. `massof` returns the total mass of a
# measure, and multiplying a measure with a number scales it:

ν = 2.5 * μ
massof(ν)

#-

logdensityof(ν, 0.5) - logdensityof(μ, 0.5) ≈ log(2.5)

# The mass of the standard measures is known at compile time, shown as
# `static(1.0)`. Lebesgue measure has infinite mass, on an interval (written
# `a..b`, from
# [IntervalSets.jl](https://github.com/JuliaMath/IntervalSets.jl)) its mass
# is the length of the interval:

using IntervalSets

massof(μ), massof(Lebesgue()), massof(Lebesgue(0..2))

# `normalize` (from the LinearAlgebra standard library) divides a measure by
# its mass, here it returns the standard normal distribution again:

using LinearAlgebra

normalize(ν) === μ


# ## Distributions as measures
#
# With [Distributions.jl](https://github.com/JuliaStats/Distributions.jl)
# loaded, `asmeasure` turns a distribution into a measure:

using Distributions

d = asmeasure(Normal(1.0, 2.0))
logdensityof(d, 0.3) ≈ logpdf(Normal(1.0, 2.0), 0.3)

# Discrete distributions have densities relative to counting measure:

logdensityof(asmeasure(Poisson(3.0)), 2) ≈ logpdf(Poisson(3.0), 2)

# `logdensityof`, `rand`, `productmeasure`, `powermeasure`, `pushfwd`,
# `mintegrate` and `transport_to` accept distributions directly. Other
# functions need `asmeasure`, and so do the operators: in Distributions,
# `0.3 * Normal(-1.0, 0.5)` is the distribution of the scaled values, not a
# weighted measure.
#
#md # !!! note
#md #
#md #     MeasureBase and Distributions both export the name `Dirac`. When
#md #     both packages are loaded, write `MeasureBase.Dirac(x)` for the
#md #     point mass at `x`.
#nb # Note: MeasureBase and Distributions both export the name `Dirac`. When
#nb # both packages are loaded, write `MeasureBase.Dirac(x)` for the point
#nb # mass at `x`.


# ## Random variates
#
# `rand(μ)` draws from the standard normal measure defined above. Scaling it
# by a positive finite constant preserves its sampling law. `rand` takes an
# optional random number generator and an optional floating-point type.

using Random

rand(μ), rand(Xoshiro(42), μ), rand(Float32, μ)


# ## Combining measures
#
# Measure combinators build new measures from existing ones.
#
# ### Powers and products
#
# The power `μ^n` is the measure of `n` independent variates of `μ`. Its
# variates are vectors, and the variates of `μ^(m, n)` are matrices:

rand(StdNormal()^3)

#-

rand(StdUniform()^(2, 3))

# `productmeasure` combines different measures. For a named tuple of
# measures, the variates are named tuples:

prior = productmeasure((a = Uniform(0, 2), b = powermeasure(Exponential(2.0), 2)))
θ = rand(prior)

#-

logdensityof(prior, θ)

# ### Weights and superpositions
#
# The sum of measures is their superposition. A sum of weighted probability
# measures whose weights add up to one is a mixture:

mixture = 0.3 * asmeasure(Normal(-1.0, 0.5)) + 0.7 * asmeasure(Normal(2.0, 0.5))
massof(mixture), logdensityof(mixture, 0.1), rand(mixture)

# Components can be of different kinds. The superposition of a point mass
# and a continuous measure has its density relative to the sum of the point
# mass and Lebesgue measure, so the density at the atom is the weight of the
# point mass:

spike_and_slab = 0.2 * MeasureBase.Dirac(0.0) + 0.8 * StdNormal()
logdensityof(spike_and_slab, 0.0) ≈ log(0.2)

# ### Truncation
#
# `truncate` restricts a measure with real scalar variates to an interval.
# It requires an atom-free root measure and a Stieltjes measure function
# `smf`. The restriction keeps the original density on the interval.
# Normalizing a restriction of positive finite mass gives the conditional law.

t = truncate(StdNormal(), 1..3)
massof(t)

#-

logdensityof(normalize(t), 2.0) ≈ logdensityof(StdNormal(), 2.0) - log(massof(t))

# ### Pushforwards
#
# `pushfwd(f, μ)` is the measure of `f(x)` for variates `x` of `μ`. The
# pushforward of the standard normal distribution by `exp` is the standard
# log-normal distribution:

lognormal = pushfwd(exp, StdNormal())
logdensityof(lognormal, 2.0) ≈ logpdf(LogNormal(), 2.0)

# To evaluate the density, MeasureBase needs the inverse of `f` and the
# logarithm of the absolute value of its Jacobian determinant, via
# [InverseFunctions.jl](https://github.com/JuliaMath/InverseFunctions.jl)
# and
# [ChangesOfVariables.jl](https://github.com/JuliaMath/ChangesOfVariables.jl).
# Both support many functions of Julia's standard library, and
# [AffineMaps.jl](https://github.com/oschulz/AffineMaps.jl) provides affine
# transformations. `MulAdd(a, b)` is the function `x -> a * x + b`:

using AffineMaps

shifted = pushfwd(MulAdd(2.0, 1.0), StdNormal())
logdensityof(shifted, 0.3) ≈ logpdf(Normal(1.0, 2.0), 0.3)

# ### Binds
#
# `mbind` builds hierarchical measures. It takes a function that returns a
# measure for each variate of a first measure (given as a `do` block here),
# the first measure, and a function that combines the variates of both.
# Here the location and scale of two observations `x` are variates
# themselves:

hierarchical = mbind(productmeasure((μ = StdNormal(), σ = StdExponential())), merge) do θ
    productmeasure((x = pushfwd(MulAdd(θ.σ, θ.μ), StdNormal())^2,))
end

# `rand` draws the primary value first, then draws from the normalized
# conditional law at that value. This samples the normalized joint law when
# the conditional mass is constant, as it is here. A varying conditional
# mass reweights the primary measure in the normalized joint law. For a
# bind `μ` whose primary is a finite sum of weighted point masses,
# `rand(normalize(μ))` applies this reweighting.

v = rand(hierarchical)

#-

logdensityof(hierarchical, v)


# ## Transport
#
# For probability measures `μ` and `ν` that admit a transport,
# `f = transport_to(ν, μ)` maps a variate `x` with law `μ` to a variate
# `f(x)` with law `ν`. Multiplying either measure by a positive finite
# constant preserves the map. For a bind, the transport normalizes each
# component as in ancestral sampling.

f = transport_to(StdNormal(), Exponential(2.0))
z = f(1.0)

# Transport functions are invertible:

using InverseFunctions, ChangesOfVariables

inverse(f)(z)

# The logarithm of the absolute Jacobian determinant is the log-density
# of the normalized source law at `x` minus the log-density of the
# normalized target law at `f(x)`.

y, ladj = with_logabsdet_jacobian(f, 1.0)
ladj ≈ logpdf(Exponential(2.0), 1.0) - logdensityof(StdNormal(), z)

# A transport can connect measures with differently structured variates.
# They must have the same number of degrees of freedom (`getdof`), the
# number of real numbers that determine a variate. Algorithms that
# operate on unconstrained vectors, like many samplers and optimizers, can
# use a transport from a standard normal measure to explore a structured
# and bounded parameter space:

g = transport_to(prior, StdNormal()^getdof(prior))
g([0.0, 0.0, 0.0])

#-

inverse(g)((a = 0.5, b = [1.0, 3.0]))


# ## Batches
#
# All operations are available for batches of variates. A variate of the
# power `μ^n` is a batch of `n` variates of `μ`. For array variates the
# batch is a vector of arrays, stored as a single flat array with the batch
# dimension last:

using ArraysOfArrays: flatview

μ3 = StdNormal()^3
X = rand(μ3^1000)
X[1], size(flatview(X))

# `logdensities` evaluates the densities of a batch of variates, it also
# accepts the flat array:

logdensities(μ3, X) == logdensities(μ3, flatview(X))

# `transports` transports a batch, broadcasting the transport function does
# the same. `transports_with_ladj` also returns the log-abs-det Jacobians:

h = transport_to(StdUniform()^3, μ3)
U = transports(h, X)
U == h.(X)

#-

U, ladjs = transports_with_ladj(h, X)
ladjs ≈ logdensities(μ3, X)

# Batches of named tuples are tables with one column per name:

samples = rand(prior^1000)
samples.a[1:3]

#-

logdensities(prior, samples)[1:3]

# Batched operations work on the flat storage of a batch, which lets them
# run on GPU arrays and in code compiled with
# [Reactant.jl](https://github.com/EnzymeAD/Reactant.jl).
#md # See [Concepts](@ref) for the batch conventions and for drawing
#md # variates on other compute units, and [Backend support](@ref) for the
#md # operations that are supported there.


# ## Likelihoods and posteriors
#
# A statistical model is a function that returns a measure on the space of
# observations for each value of its parameters. `likelihoodof` turns such
# a model and an observation into a likelihood, a function of the
# parameters:

data = [0.3, -0.5, 1.2, 0.8, 0.1]

model(θ) = powermeasure(Normal(θ.μ, θ.σ), length(data))

ℒ = likelihoodof(model, data)
logdensityof(ℒ, (μ = 0.0, σ = 1.0))

# The posterior measure has the likelihood as its density relative to the
# prior. `mintegrate` builds a measure from a density and a base measure:

parprior = productmeasure((μ = Normal(0.0, 2.0), σ = Exponential(1.0)))
posterior = mintegrate(ℒ, parprior)

logdensityof(posterior, (μ = 0.0, σ = 1.0))

# The posterior is not normalized and its mass, the evidence, is not known:

massof(posterior)

# Broadcasting `logdensityof` over a likelihood evaluates a batch of
# parameter values. With parameter values drawn from the prior, the mean of
# the likelihood values estimates the evidence, and the likelihood values
# are weights for posterior expectations:

using Statistics

Θ = rand(Xoshiro(123), parprior^100_000)
w = exp.(logdensityof.(Ref(ℒ), Θ))

evidence = mean(w)

#-

posterior_mean = (μ = sum(w .* Θ.μ) / sum(w), σ = sum(w .* Θ.σ) / sum(w))

# The likelihood values of larger data sets underflow, such computations
# are then done with logarithms.
#
# MeasureBase does not generate variates of posterior measures, that is the
# task of sampling algorithms. Many of them operate on unconstrained
# vectors. The pullback of the posterior by a transport from a standard
# normal measure to the prior is the posterior in the coordinates of the
# standard normal measure:

to_parprior = transport_to(parprior, StdNormal()^getdof(parprior))
posterior_z = pullbck(to_parprior, posterior)

logdensityof(posterior_z, [0.1, 0.2])

#md # Densities and transports support automatic differentiation, see
#md # [Automatic differentiation](@ref).


# ## Moments
#
# `mean`, `var`, `std` and `cov` return the moments of the normalized law
# of a measure where they are known exactly:

mean(d), std(d)

#-

mean(prior)

# ## Next steps
#
#md # * [Concepts](@ref) describes the conventions for batches, transport and
#md #   random variates, and lists the measure combinators.
#md # * [Implementing measures](@ref) shows how to define a new measure type.
#md # * [API](@ref) is the reference of all exported functions and types.
#nb # The MeasureBase.jl documentation describes the conventions for batches,
#nb # transport and random variates, lists the measure combinators and shows
#nb # how to define new measure types.
#jl # The MeasureBase.jl documentation describes the conventions for batches,
#jl # transport and random variates, lists the measure combinators and shows
#jl # how to define new measure types.
