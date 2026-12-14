# Package-owned symbolic scalar functions keep construction, rebuild rules,
# differentiation rules, and rendering together under this entry point.
import SpecialFunctions

rebuild_custom_scalar(f,args) = nothing
qfactorial(v)=factorial(BigInt(v))

include("deltas.jl")
include("scalar_normalization.jl")
include("radical_rules.jl")
