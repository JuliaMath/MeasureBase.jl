# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

import Pkg
using Test
using MeasureBase
using Distributions
import ForwardDiff, ForwardDiffPullbacks, ChainRulesCore

@isdefined(TEST_MOONCAKE) ||
    (const TEST_MOONCAKE = haskey(Pkg.project().dependencies, "Mooncake"))

const MeasureBaseDistributionsExt = Base.get_extension(MeasureBase, :MeasureBaseDistributionsExt)
@test MeasureBaseDistributionsExt isa Module

using .MeasureBaseDistributionsExt: DistributionMeasure

@testset "Distributions extension" begin
    include("test_autodiff_utils.jl")
    include("test_enzyme.jl")
    include("test_measure_interface.jl")
    include("test_shape_contract.jl")
    include("test_distribution_measure.jl")
    include("test_conversions.jl")
    include("test_transport.jl")
    include("test_beta_transport.jl")
    include("test_gaussian_ladj.jl")
    include("test_device_kernels.jl")
    include("test_discrete_samplers.jl")
    TEST_MOONCAKE && include("test_mooncake.jl")
    include("test_reference_values.jl")
    include("test_truncated.jl")
    include("test_affine_ad.jl")
    include("test_lognormal_ad.jl")
    include("test_moments.jl")
end
