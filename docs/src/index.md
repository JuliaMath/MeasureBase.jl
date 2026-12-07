# MeasureBase.jl

This package contains core definitions for (probability and non-probability) measures.

MeasureBase provides primitive and standard measures, measure combinators
(powers, products, pushforwards, binds, superpositions and more),
log-densities, transports between measures and random variate generation.
The interface handles single variates and batches. On GPUs and under
Reactant, supported operations vary by measure (see [Backend support](@ref)).

A probability distribution is a measure with a total mass of one.
Statistical computations often involve measures without that property:
posteriors that are not normalized, improper priors, and Lebesgue and
counting measure, relative to which densities are defined. MeasureBase
treats all of these as measures. A measure has a density relative to a
base measure, it can be weighted, restricted, transformed and combined
with other measures, and it is normalized only where that is asked for.

With [Distributions.jl](https://github.com/JuliaStats/Distributions.jl)
loaded, its distributions can be used as measures. MeasureBase implements
the [DensityInterface.jl](https://github.com/JuliaMath/DensityInterface.jl)
API for the densities of measures.

The [Tutorial](@ref) introduces the main features. See [Concepts](@ref) for
an overview of the design, the conventions and the extension points, and
the [API](@ref) for the reference documentation.

!!! note

    MeasureBase.jl requires Julia >= v1.10, we recommend to use [the latest stable Julia version](https://julialang.org/downloads/) for optimal performance.


## Table of contents

```@contents
Pages = [
    "installation.md",
    "tutorial.md",
    "implementing_measures.md",
    "concepts.md",
    "api.md",
    "extensions.md",
    "internals.md",
    "developing.md",
    "LICENSE.md",
]
Depth = 1
```


## Background

MeasureBase.jl originated as the core of
[MeasureTheory.jl](https://github.com/JuliaMath/MeasureTheory.jl). The
article *Scherrer and Schauer, "Applied Measure Theory for Probabilistic
Modeling", [JuliaCon Proceedings (2022)](https://doi.org/10.21105/jcon.00092)*
describes the concepts that both packages build on.
