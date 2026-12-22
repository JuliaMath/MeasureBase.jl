# MeasureBase.jl

[![Documentation for stable version](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaMath.github.io/MeasureBase.jl/stable)
[![Documentation for development version](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaMath.github.io/MeasureBase.jl/dev)
[![License](http://img.shields.io/badge/license-MIT-brightgreen.svg?style=flat)](LICENSE.md)
[![Build Status](https://github.com/JuliaMath/MeasureBase.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaMath/MeasureBase.jl/actions/workflows/CI.yml)
[![Codecov](https://codecov.io/gh/JuliaMath/MeasureBase.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaMath/MeasureBase.jl)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

This package contains core definitions for (probability and non-probability) measures.

MeasureBase.jl provides primitive and standard measures, measure combinators (powers, products, pushforwards, binds, superpositions and more), log-densities, transports between measures and random variate generation. The interface handles single variates and batches. On GPUs and under Reactant, supported operations vary by measure (see [Backend support](docs/src/concepts.md#backend-support)).


## Installation

To install MeasureBase.jl, start Julia and run

```julia
julia> using Pkg
julia> pkg"add MeasureBase"
```

Note: MeasureBase.jl requires Julia >= v1.10, we recommend to use
[the latest stable Julia version](https://julialang.org/downloads/)
for optimal performance.


## Documentation

* [Documentation for stable version](https://JuliaMath.github.io/MeasureBase.jl/stable)
* [Documentation for development version](https://JuliaMath.github.io/MeasureBase.jl/dev)
