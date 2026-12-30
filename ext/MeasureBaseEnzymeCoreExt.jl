# This file is a part of MeasureBase.jl, licensed under the MIT License (MIT).

module MeasureBaseEnzymeCoreExt

using EnzymeCore: EnzymeRules
import MeasureBase
using MeasureBase: _erf, _erfc, _erfcx, _logerfc, _erfinv, _erfcinv
using MeasureBase: _erf_deriv, _erfc_deriv, _erfcx_deriv_safe, _logerfc_deriv, _erfinv_deriv, _erfcinv_deriv

# ErrorFunctions uses table-index rounding and IEEE bit manipulation that
# cannot be differentiated directly through its primal IR.
EnzymeRules.@easy_rule(_erf(x::Real), (_erf_deriv(x),))
EnzymeRules.@easy_rule(_erf(x::Real, y::Real), (_erfc_deriv(x), _erf_deriv(y)))
EnzymeRules.@easy_rule(_erfc(x::Real), (_erfc_deriv(x),))
EnzymeRules.@easy_rule(_erfcx(x::Real), (_erfcx_deriv_safe(x, Ω),))
EnzymeRules.@easy_rule(_logerfc(x::Real), (_logerfc_deriv(x),))
EnzymeRules.@easy_rule(_erfinv(x::Real), (_erfinv_deriv(Ω),))
EnzymeRules.@easy_rule(_erfcinv(x::Real), (_erfcinv_deriv(Ω),))

end # module MeasureBaseEnzymeCoreExt
