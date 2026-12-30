# Run with Python 3 on PATH and a local copy of testing/test.ipynb:
# julia --project=. -t1 --heap-size-hint=2G benchmark/notebook_to_boson.jl 4 6 8 10 12 14
# SQT_BENCH_NOTEBOOK overrides the notebook path. SQT_BENCH_REPEATS defaults to 3.
# Individual samples stop repeating after SQT_BENCH_SAMPLE_MB or SQT_BENCH_SAMPLE_SECONDS
# (defaults 3000 MB of Julia allocations and 20 seconds). These are post-sample guards.
# Replace the degrees with `counters 8` for an untimed simplifier work diagnostic.
using Statistics: median
using SHA: sha256
using SymbolicQuantumTheory

const NOTEBOOK_EXTRACTOR = raw"""
import json, sys
with open(sys.argv[1], encoding="utf-8") as stream:
    cells = ["".join(cell["source"]) for cell in json.load(stream)["cells"]
             if cell["cell_type"] == "code"]
markers = ("@algebra Transmon begin", "@variables EC1 EC2 ECc EJ1 EJ2 EJc", "function to_boson(")
for marker in markers:
    matches = [cell for cell in cells if cell.lstrip().startswith(marker)]
    if len(matches) != 1:
        sys.exit(f"expected one code cell beginning with {marker!r}")
    print(matches[0])
"""

function sample(operation)
    timed = @timed try
        (; value=operation(), failure=nothing)
    catch error
        error isa InterruptException && rethrow()
        (; value=nothing, failure=error)
    end
    return (; timed.value..., timed.time, timed.bytes)
end

function report(order, stage, name, first, runs, written)
    warm_time = isempty(runs) ? missing : median(run.time for run in runs)
    warm_bytes = isempty(runs) ? missing : round(Int, median(run.bytes for run in runs))
    failure = first.failure === nothing ? "" : replace(sprint(showerror, first.failure), '\n' => ' ')
    println(join((order, stage, name, 1000first.time, first.bytes,
                  ismissing(warm_time) ? missing : 1000warm_time, warm_bytes, written, failure), '\t'))
    flush(stdout)
end

within_limits(sample, limits) = sample.bytes <= limits.bytes && sample.time <= limits.seconds
step_name(step) = string(SymbolicQuantumTheory.procedure_step_name(step))
written_summands(expr) = expr.method === (+) ? length(expr.arguments) : 1
apply_step(step, state) = step.operation(state, step.args...; step.kwargs...)

function measure(order, stage, name, operation, repeats, limits; written=_ -> missing)
    first = sample(operation)
    runs = NamedTuple{(:time, :bytes),Tuple{Float64,Int}}[]
    status = !within_limits(first, limits) ? :resource_guard :
             first.failure === nothing ? :ok : :failed
    if status === :ok
        for _ in 1:repeats
            trial = sample(operation)
            if trial.failure !== nothing
                report(order, stage, name, trial, runs, missing)
                return (within_limits(trial, limits) ? :failed : :resource_guard), nothing
            end
            if !within_limits(trial, limits)
                status = :resource_guard
                break
            end
            push!(runs, (; trial.time, trial.bytes))
        end
    end
    report(order, stage, name, first, runs, first.value === nothing ? missing : written(first.value))
    return status, first.value
end

function benchmark_order(factory, input, order, repeats, limits)
    println("# degree ", order)
    flush(stdout)
    status, procedure = measure(order, 0, "construct", () -> factory(; order), repeats, limits)
    status === :ok || return status
    state = input
    for (index, step) in pairs(procedure.steps)
        status, state = measure(order, index, step_name(step), () -> apply_step(step, state),
                                repeats, limits; written=written_summands)
        status === :ok || return status
    end
    status, completed = measure(order, "total", "construct + run with history",
                                () -> factory(; order)(input), repeats, limits;
                                written=result -> written_summands(first(result)))
    if status === :ok
        @assert isequal(first(completed), state)
        println("# degree ", order, " distinct collected coefficient keys ", length(coefficients(state)))
    end
    return status
end

function main(factory, input, orders, repeats, limits)
    println("# first = first invocation of each stage at that degree in this shared Julia process")
    println("# total runs after individual stages, including construction and history")
    println("degree\tstage\toperation\tfirst_ms\tfirst_bytes\twarm_median_ms\twarm_median_bytes\twritten_terms\tfailure")
    for order in orders
        status = benchmark_order(factory, input, order, repeats, limits)
        println("# degree ", order, " status ", status)
        flush(stdout)
        if status === :resource_guard
            println("# stopped after reaching a configured per-sample time or allocation limit")
            break
        end
    end
end

function diagnose_order(factory, input, order)
    procedure = factory(; order)
    state = input
    println(join(("degree", "stage", "max_steps", "visited_nodes", "accepted_edits", "logical_cost",
                  "cache_hits", "polynomial_prefix_hits", "polynomial_prefix_multiplications", "affine_polynomial_terms", "threaded_affine_entries", "threaded_slot_entries", "ordered_polynomial_materializations", "ordered_polynomial_slot_handoffs",
                  "plain_ordering_rounds", "plain_ordering_terms",
                  "formal_proof_hits", "formal_proof_misses", "formal_condition_hits",
                  "formal_condition_misses", "sum_endpoint_reuses", "sum_child_equality_reuses", "sum_condition_reuses",
                  "ordered_sum_slot_edits", "ordered_sum_slot_reuses", "failure"), '\t'))
    for (index, step) in pairs(procedure.steps)
        if step.operation === simplify
            relations = only(step.args)
            relations isa Relations || throw(ArgumentError("expected simplify with a Relations argument"))
            limit = get(step.kwargs, :max_steps, 1000)
            if haskey(ENV, "SQT_BENCH_DIAGNOSTIC_MAX_STEPS")
                limit = parse(Int, ENV["SQT_BENCH_DIAGNOSTIC_MAX_STEPS"])
            end
            counts = SymbolicQuantumTheory.SimplificationCounters()
            observed = sample() do
                SymbolicQuantumTheory.simplify_quantum_scheduled(
                    state, state.algebra, relations, limit; counters=counts)
            end
            println(join((order, index, limit, counts.visited_nodes, counts.accepted_edits,
                          counts.logical_cost, counts.cache_hits, counts.polynomial_prefix_hits,
                          counts.polynomial_prefix_multiplications, counts.affine_polynomial_terms, counts.threaded_affine_entries, counts.threaded_slot_entries, counts.ordered_polynomial_materializations, counts.ordered_polynomial_slot_handoffs,
                          counts.plain_ordering_rounds, counts.plain_ordering_terms,
                          counts.formal_proof_hits, counts.formal_proof_misses,
                          counts.formal_condition_hits, counts.formal_condition_misses, counts.sum_endpoint_reuses, counts.sum_child_equality_reuses, counts.sum_condition_reuses,
                          counts.ordered_sum_slot_edits, counts.ordered_sum_slot_reuses,
                          observed.failure === nothing ? "" : sprint(showerror, observed.failure)), '\t'))
            observed.failure === nothing || return nothing
            state = observed.value
        else
            state = apply_step(step, state)
        end
    end
    println("# degree ", order, " distinct collected coefficient keys ", length(coefficients(state)))
    return nothing
end

notebook = get(ENV, "SQT_BENCH_NOTEBOOK", joinpath(@__DIR__, "..", "testing", "test.ipynb"))
source = read(`python3 -c $NOTEBOOK_EXTRACTOR $notebook`, String)
println("# Julia ", VERSION, ", threads ", Threads.nthreads(), ", opt level ", Base.JLOptions().opt_level)
println("# notebook ", abspath(notebook), ", extracted source SHA-256 ", bytes2hex(sha256(source)))
include_string(Main, source, notebook)

if !isempty(ARGS) && first(ARGS) == "counters"
    length(ARGS) > 1 || throw(ArgumentError("provide at least one degree after counters"))
    for degree in parse.(Int, ARGS[2:end])
        diagnose_order(to_boson, H, degree)
    end
else
    orders = isempty(ARGS) ? [4, 6, 8, 10, 12, 14] : parse.(Int, ARGS)
    repeats = parse(Int, get(ENV, "SQT_BENCH_REPEATS", "3"))
    repeats >= 0 || throw(ArgumentError("SQT_BENCH_REPEATS must be nonnegative"))
    limits = (; bytes=parse(Float64, get(ENV, "SQT_BENCH_SAMPLE_MB", "3000")) * 1e6,
               seconds=parse(Float64, get(ENV, "SQT_BENCH_SAMPLE_SECONDS", "20")))
    main(to_boson, H, orders, repeats, limits)
end
