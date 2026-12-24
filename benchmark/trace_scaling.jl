# julia --startup-file=no --project=. -O0 benchmark/trace_scaling.jl [samples] [source-label]
using Printf
using Statistics
using SymbolicQuantumTheory

@algebra TraceScale HilbertSpace(:trace_scale; dimension=2) begin
    @basis state(n ∈ 0:1) begin end
end

function trace_scale_cases()
    owner = TraceScale(:retained_trace_scale)
    retained = owner.state(0) * owner.state(1)'
    cases = []
    for k in (1, 2, 4, 6)
        traced = Tuple(TraceScale(Symbol(:trace_scale_, i)) for i in 1:k)
        zeroes = map(q -> q.state(0) * q.state(0)', traced)
        ones = map(q -> q.state(1) * q.state(1)', traced)
        independent = retained * prod(zeroes .+ 2 .* ones)
        correlated = retained * (prod(zeroes) + 2 * prod(ones))
        push!(cases, ("independent k=$k", independent, traced, 3^k * retained))
        if k > 1
            push!(cases, ("correlated k=$k", correlated, traced, 3 * retained))
        end
    end
    return cases
end

function report_trace_scale(label, word, traced, expected, samples)
    evaluate_case() = ptrace(word, traced)
    first_run = @timed evaluate_case()
    @assert first_run.value == expected
    warm = map(1:samples) do _
        measurement = @timed evaluate_case()
        @assert measurement.value == expected
        measurement
    end
    @printf("%-23s %10.3f %13d %12.3f %13.3f\n", label,
            1000 * median(sample.time for sample in warm),
            Int(median(sample.bytes for sample in warm)),
            1000 * median(sample.compile_time for sample in warm),
            1000 * first_run.compile_time)
end

samples = isempty(ARGS) ? 3 : parse(Int, ARGS[1])
samples > 0 || throw(ArgumentError("the sample count must be positive"))
source_label = length(ARGS) >= 2 ? ARGS[2] : pkgdir(SymbolicQuantumTheory)
println("Source = ", source_label, ", Julia = ", VERSION, ", project = ", Base.active_project())
options = Base.JLOptions()
println("opt_level = ", options.opt_level, ", startupfile = ", options.startupfile,
        ", compiled_modules = ", options.use_compiled_modules, ", threads = ", Threads.nthreads())
println("Median of $samples warm samples after one warmup per case")
@printf("%-23s %10s %13s %12s %13s\n", "Case", "warm ms", "warm bytes", "compile ms", "first compile")
for (label, word, traced, expected) in trace_scale_cases()
    report_trace_scale(label, word, traced, expected, samples)
end
