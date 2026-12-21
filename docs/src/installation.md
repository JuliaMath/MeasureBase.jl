# Installation

MeasureBase.jl is written in the [Julia programming language](https://julialang.org/). To use it, [download and install Julia](https://julialang.org/downloads/) first.

!!! note

    MeasureBase.jl requires Julia >= v1.10, we recommend to use [the latest stable Julia version](https://julialang.org/downloads/) for optimal performance.


## Installing MeasureBase.jl

MeasureBase.jl is provided as a registered Julia package. To install it, run

```julia
julia> using Pkg
julia> pkg"add MeasureBase"
```

To install the latest development version of MeasureBase (main branch) instead of the latest stable release, use

```julia
julia> pkg"add MeasureBase#main"
```


## Optional packages

Some of the functionality of MeasureBase is provided by package extensions. An extension is loaded automatically when the packages it depends on are loaded together with MeasureBase:

| Packages | Functionality |
|:--- |:--- |
| [Distributions](https://github.com/JuliaStats/Distributions.jl) | Distributions as measures, via `asmeasure` |
| [AffineMaps](https://github.com/oschulz/AffineMaps.jl) | Pushforwards by affine maps for batches of variates, with exact moments |
| [ForwardDiff](https://github.com/JuliaDiff/ForwardDiff.jl), [ForwardDiffPullbacks](https://github.com/oschulz/ForwardDiffPullbacks.jl), [ChainRulesCore](https://github.com/JuliaDiff/ChainRulesCore.jl), [Mooncake](https://github.com/chalk-lab/Mooncake.jl), [Enzyme](https://github.com/EnzymeAD/Enzyme.jl) | Automatic differentiation of densities and transports |
| [Reactant](https://github.com/EnzymeAD/Reactant.jl) | Densities, transports and random variates in compiled code |
| [SPIRVIntrinsics](https://github.com/JuliaGPU/OpenCL.jl) | Gamma and Beta functions on OpenCL devices |
| Test | Test functions for measure implementations in `MeasureBase.Interface` |

If you use Enzyme, install version 0.13.220 or later. OpenCL loads SPIRVIntrinsics automatically.

Install these packages as you need them, for example

```julia
julia> pkg"add MeasureBase Distributions AffineMaps"
```

The [Tutorial](@ref) uses Distributions, AffineMaps, [IntervalSets](https://github.com/JuliaMath/IntervalSets.jl), [ArraysOfArrays](https://github.com/JuliaArrays/ArraysOfArrays.jl), [InverseFunctions](https://github.com/JuliaMath/InverseFunctions.jl) and [ChangesOfVariables](https://github.com/JuliaMath/ChangesOfVariables.jl).

Batched operations also run on GPU arrays, see [Backend support](@ref) for the tested backends.
