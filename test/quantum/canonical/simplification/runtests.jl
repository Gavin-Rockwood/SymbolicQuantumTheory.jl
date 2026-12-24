module SimplificationTests

using Test
using LinearAlgebra: kron
using SymbolicQuantumTheory
using Symbolics: @variables

const SQT = SymbolicQuantumTheory

include("reference.jl")
include("invariants.jl")
include("scheduling.jl")
include("counters.jl")
include("factored.jl")
include("scoped.jl")
include("trace_consumers.jl")

@testset "Canonical simplification" begin
    reference_cases()
    invariant_cases()
    scalar_coefficient_cases()
    budget_cases()
    scheduling_cases()
    counter_cases()
    factored_cases()
    factored_counter_cases()
    factored_exhaustion_cases()
    scoped_cases()
    trace_consumer_cases()
    trace_work_cases()
    consumer_grouping_cases()
end

end
