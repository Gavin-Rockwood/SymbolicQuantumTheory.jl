# julia --startup-file=no --project=. benchmark/compiled_evaluation.jl [samples] [repeats]
using Printf
using Statistics
using SymbolicQuantumTheory
using Symbolics: @variables

function compiled_evaluation_case(dimension, terms)
    @variables g
    space = HilbertSpace(Symbol(:evaluation_benchmark_, dimension); dimension)
    operators = [operator(Symbol(:evaluation_term_, n), space) for n in 1:terms]
    matrices = [[1 / (n + row + col) for row in 1:dimension, col in 1:dimension] for n in 1:terms]
    H = sum(sin(n * g) * op for (n, op) in enumerate(operators))
    return SymbolicQuantumTheory.compile(H, space, Dict(zip(operators, matrices)); scalar=2π, energy_shift=0.125)
end

function evaluate_batch(evaluate_case, values)
    result = evaluate_case(first(values))
    for i in 2:length(values)
        result = evaluate_case(values[i])
    end
    return result
end

function report_evaluation(dimension, terms, label, evaluate_case, values, expected, samples)
    @assert evaluate_batch(evaluate_case, values) ≈ expected
    warm = map(1:samples) do _
        measurement = @timed evaluate_batch(evaluate_case, values)
        @assert measurement.value ≈ expected
        return measurement
    end
    @printf("%9d %7d  %-12s %12.3f %14.1f\n", dimension, terms, label,
            1e6 * median(sample.time for sample in warm) / length(values),
            median(sample.bytes for sample in warm) / length(values))
end

samples = isempty(ARGS) ? 5 : parse(Int, ARGS[1])
repeats = length(ARGS) < 2 ? 32 : parse(Int, ARGS[2])
samples > 0 && repeats > 0 || throw(ArgumentError("samples and repeats must be positive"))
values = range(0.125; step=0.125 / repeats, length=repeats)
println("Source = ", pkgdir(SymbolicQuantumTheory), ", Julia = ", VERSION, ", project = ", Base.active_project())
println("Median of $samples warm batches with $repeats evaluations each")
@printf("%9s %7s  %-12s %12s %14s\n", "Dimension", "Terms", "Mode", "μs/call", "bytes/call")
for (dimension, terms) in ((16, 2), (16, 20), (16, 35), (64, 2), (256, 2))
    plan = compiled_evaluation_case(dimension, terms)
    expected = plan(last(values))
    buffer = similar(expected)
    report_evaluation(dimension, terms, "allocating", plan, values, expected, samples)
    report_evaluation(dimension, terms, "in-place", g -> evaluate!(buffer, plan, g), values, expected, samples)
end
