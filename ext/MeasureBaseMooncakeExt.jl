# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseMooncakeExt

using MeasureBase
import Mooncake
using Mooncake: @zero_derivative, @from_rrule, MinimalCtx
using Base: IEEEFloat

using MeasureBase: isneginf, isposinf, _adignore_call
using MeasureBase: check_dof, require_insupport
using MeasureBase: _erf, _erfc, _erfcx, _logerfc, _erfinv, _erfcinv

# Unlike Zygote, Mooncake differentiates the collection utilities
# (`_pushfront`, etc., mutating code in general), `checked_arg` and
# `_checksupport` natively, so only the non-differentiable functions
# and the bit-level error function kernels need rules:

@zero_derivative MinimalCtx Tuple{typeof(isneginf),Any}
@zero_derivative MinimalCtx Tuple{typeof(isposinf),Any}

@zero_derivative MinimalCtx Tuple{typeof(_adignore_call),Any}

@zero_derivative MinimalCtx Tuple{typeof(require_insupport),Any,Any}
@zero_derivative MinimalCtx Tuple{typeof(check_dof),Any,Any}

@from_rrule MinimalCtx Tuple{typeof(_erf),IEEEFloat}
@from_rrule MinimalCtx Tuple{typeof(_erf),IEEEFloat,IEEEFloat}
@from_rrule MinimalCtx Tuple{typeof(_erfc),IEEEFloat}
@from_rrule MinimalCtx Tuple{typeof(_erfcx),IEEEFloat}
@from_rrule MinimalCtx Tuple{typeof(_logerfc),IEEEFloat}
@from_rrule MinimalCtx Tuple{typeof(_erfinv),IEEEFloat}
@from_rrule MinimalCtx Tuple{typeof(_erfcinv),IEEEFloat}

end # module MeasureBaseMooncakeExt
