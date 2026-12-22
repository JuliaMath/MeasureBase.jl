using MeasureBase

μ = StdNormal()

logdensityof(μ, 0.5)

densityof(μ, 0.5)

logdensity_rel(μ, Lebesgue(), 0.5)

logdensity_rel(μ, StdLogistic(), 0.5)

logdensityof(StdExponential(), -1.0), insupportof(StdExponential(), -1.0)

ν = 2.5 * μ
massof(ν)

logdensityof(ν, 0.5) - logdensityof(μ, 0.5) ≈ log(2.5)

using IntervalSets

massof(μ), massof(Lebesgue()), massof(Lebesgue(0..2))

using LinearAlgebra

normalize(ν) === μ

using Distributions

d = asmeasure(Normal(1.0, 2.0))
logdensityof(d, 0.3) ≈ logpdf(Normal(1.0, 2.0), 0.3)

logdensityof(asmeasure(Poisson(3.0)), 2) ≈ logpdf(Poisson(3.0), 2)

using Random

rand(μ), rand(Xoshiro(42), μ), rand(Float32, μ)

rand(StdNormal()^3)

rand(StdUniform()^(2, 3))

prior = productmeasure((a = Uniform(0, 2), b = powermeasure(Exponential(2.0), 2)))
θ = rand(prior)

logdensityof(prior, θ)

mixture = 0.3 * asmeasure(Normal(-1.0, 0.5)) + 0.7 * asmeasure(Normal(2.0, 0.5))
massof(mixture), logdensityof(mixture, 0.1), rand(mixture)

spike_and_slab = 0.2 * MeasureBase.Dirac(0.0) + 0.8 * StdNormal()
logdensityof(spike_and_slab, 0.0) ≈ log(0.2)

t = truncate(StdNormal(), 1..3)
massof(t)

logdensityof(normalize(t), 2.0) ≈ logdensityof(StdNormal(), 2.0) - log(massof(t))

lognormal = pushfwd(exp, StdNormal())
logdensityof(lognormal, 2.0) ≈ logpdf(LogNormal(), 2.0)

using AffineMaps

shifted = pushfwd(MulAdd(2.0, 1.0), StdNormal())
logdensityof(shifted, 0.3) ≈ logpdf(Normal(1.0, 2.0), 0.3)

hierarchical = mbind(productmeasure((μ = StdNormal(), σ = StdExponential())), merge) do θ
    productmeasure((x = pushfwd(MulAdd(θ.σ, θ.μ), StdNormal())^2,))
end

v = rand(hierarchical)

logdensityof(hierarchical, v)

f = transport_to(StdNormal(), Exponential(2.0))
z = f(1.0)

using InverseFunctions, ChangesOfVariables

inverse(f)(z)

y, ladj = with_logabsdet_jacobian(f, 1.0)
ladj ≈ logpdf(Exponential(2.0), 1.0) - logdensityof(StdNormal(), z)

g = transport_to(prior, StdNormal()^getdof(prior))
g([0.0, 0.0, 0.0])

inverse(g)((a = 0.5, b = [1.0, 3.0]))

using ArraysOfArrays: flatview

μ3 = StdNormal()^3
X = rand(μ3^1000)
X[1], size(flatview(X))

logdensities(μ3, X) == logdensities(μ3, flatview(X))

h = transport_to(StdUniform()^3, μ3)
U = transports(h, X)
U == h.(X)

U, ladjs = transports_with_ladj(h, X)
ladjs ≈ logdensities(μ3, X)

samples = rand(prior^1000)
samples.a[1:3]

logdensities(prior, samples)[1:3]

data = [0.3, -0.5, 1.2, 0.8, 0.1]

model(θ) = powermeasure(Normal(θ.μ, θ.σ), length(data))

ℒ = likelihoodof(model, data)
logdensityof(ℒ, (μ = 0.0, σ = 1.0))

parprior = productmeasure((μ = Normal(0.0, 2.0), σ = Exponential(1.0)))
posterior = mintegrate(ℒ, parprior)

logdensityof(posterior, (μ = 0.0, σ = 1.0))

massof(posterior)

using Statistics

Θ = rand(Xoshiro(123), parprior^100_000)
w = exp.(logdensityof.(Ref(ℒ), Θ))

evidence = mean(w)

posterior_mean = (μ = sum(w .* Θ.μ) / sum(w), σ = sum(w .* Θ.σ) / sum(w))

to_parprior = transport_to(parprior, StdNormal()^getdof(parprior))
posterior_z = pullbck(to_parprior, posterior)

logdensityof(posterior_z, [0.1, 0.2])

mean(d), std(d)

mean(prior)
