import Pkg

if Sys.islinux() && Sys.ARCH === :i686
    # JLArrays 0.5 uses PoCL, whose runtime fails to compile on i686
    # (JuliaGPU/GPUCompiler.jl#1085).
    Pkg.add(name = "JLArrays", version = "0.4")
end

using Test
using Base.Iterators: take
using Random
using LinearAlgebra
import LogarithmicNumbers

using MeasureBase
using MeasureBase.Interface: test_interface, test_smf

include("test_aqua.jl")

include("test_primitive.jl")
include("test_standard.jl")
include("test_basics.jl")

include("getdof.jl")
include("shape_contract.jl")
include("logdensities.jl")
include("structured_batches.jl")
include("parameter_batches.jl")
include("batched_regressions.jl")
include("static_variates.jl")
include("fixed_size_arrays.jl")
include("support_conventions.jl")
include("root_relations.jl")
include("numtype.jl")
include("transport.jl")
include("transport_batched.jl")
include("smf.jl")
include("moments.jl")
include("domains.jl")

include("measure_operators.jl")
include("public_api.jl")
include("contracts.jl")
include("extension_recipes.jl")

include("combinators/smart_constructors.jl")
include("combinators/weighted.jl")
include("combinators/normalized.jl")
include("combinators/truncated.jl")
include("combinators/superpose.jl")
include("combinators/transformedmeasure.jl")
include("combinators/reshape.jl")
include("combinators/implicitlymapped.jl")
include("combinators/combined.jl")
include("combinators/bind.jl")
include("combinators/product.jl")

include("rand.jl")
include("rand_batched.jl")
