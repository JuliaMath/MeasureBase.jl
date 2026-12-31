# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseDistributionsMooncakeExt

using MeasureBase
import Distributions
import Mooncake
using Mooncake: @zero_derivative, @from_chainrules, @from_rrule, MinimalCtx
using Base: IEEEFloat

using Distributions: Distribution
using MeasureBase: _dist_params_numtype, _gamma_cdf, _gamma_ccdf, _gamma_quantile, _gamma_cquantile, _beta_cdf_pair, _beta_quantile_pair
using MeasureBase: _beta_cdf

# Mooncake differentiates the generic cdf/quantile-based transports
# natively. The incomplete gamma and beta functions and their inverses use
# the ChainRules rules of the Distributions/ChainRulesCore extension, in
# forward and reverse mode:

@zero_derivative MinimalCtx Tuple{typeof(_dist_params_numtype),Distribution}

@from_rrule MinimalCtx Tuple{typeof(MeasureBase._multinomial_logprob),IEEEFloat}
@from_chainrules MinimalCtx Tuple{typeof(_gamma_cdf),IEEEFloat,IEEEFloat}
@from_chainrules MinimalCtx Tuple{typeof(_gamma_ccdf),IEEEFloat,IEEEFloat}
@from_chainrules MinimalCtx Tuple{typeof(_gamma_quantile),IEEEFloat,IEEEFloat}
@from_chainrules MinimalCtx Tuple{typeof(_gamma_cquantile),IEEEFloat,IEEEFloat}
@from_chainrules MinimalCtx Tuple{typeof(_beta_cdf_pair),IEEEFloat,IEEEFloat,IEEEFloat}
@from_chainrules MinimalCtx Tuple{typeof(_beta_cdf),IEEEFloat,IEEEFloat,IEEEFloat}
@from_chainrules MinimalCtx Tuple{typeof(_beta_quantile_pair),IEEEFloat,IEEEFloat,IEEEFloat}

end # module MeasureBaseDistributionsMooncakeExt
