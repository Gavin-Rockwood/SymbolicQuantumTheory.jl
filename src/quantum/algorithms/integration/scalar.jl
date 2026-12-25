const DEFAULT_INTEGRAL_OPTIONS = (;
    method=:adaptive, abstol=1e-11, reltol=1e-9, maxsteps=100_000,
    maxstates=4096, breakpoints=(),
)

function integral_float(value, description)
    value isa Real && !(value isa Bool) || throw(ArgumentError(
        "$description must be a finite real number, got $value",
    ))
    converted = try
        Float64(value)
    catch error
        error isa InterruptException && rethrow()
        throw(ArgumentError("$description must be a finite real number, got $value"))
    end
    isfinite(converted) || throw(ArgumentError(
        "$description must be a finite real number, got $value",
    ))
    return converted
end

function integral_options(integrator)
    integrator isa NamedTuple || throw(ArgumentError("integrator must be a NamedTuple"))
    for key in keys(integrator)
        key in keys(DEFAULT_INTEGRAL_OPTIONS) ||
            throw(ArgumentError("unknown integrator option: $key"))
    end
    options = merge(DEFAULT_INTEGRAL_OPTIONS, integrator)
    options.method === :adaptive ||
        throw(ArgumentError("integrator method must be :adaptive"))
    abstol = integral_float(options.abstol, "integrator abstol")
    reltol = integral_float(options.reltol, "integrator reltol")
    abstol > 0 || throw(ArgumentError("integrator abstol must be positive"))
    reltol > 0 || throw(ArgumentError("integrator reltol must be positive"))
    for key in (:maxsteps, :maxstates)
        value = options[key]
        value isa Integer && !(value isa Bool) && 0 < value <= typemax(Int) ||
            throw(ArgumentError("integrator $key must be a positive integer"))
    end
    options.breakpoints isa Union{Tuple,AbstractVector} ||
        throw(ArgumentError("integrator breakpoints must be a tuple or vector of real times"))
    breakpoints = Float64[]
    for t in options.breakpoints
        time = integral_float(t, "integrator breakpoint")
        push!(breakpoints, iszero(time) ? 0.0 : time)
    end
    sort!(breakpoints)
    unique!(breakpoints)
    return (;
        options.method, abstol, reltol, maxsteps=Int(options.maxsteps),
        maxstates=Int(options.maxstates), breakpoints=Tuple(breakpoints),
    )
end

struct ScalarIntegralState
    kernel::Int
    children::UnitRange{Int}
end

# A dependency is a node index. Repeated indices multiply the same history
# more than once, without integrating a separate state for each occurrence.
struct ScalarIntegralNode{K}
    kernel::K
    children::Tuple
end

struct ScalarIntegralGroup{K}
    kernels::K
    states::Vector{ScalarIntegralState}
    dependencies::Vector{Int}
    terminals::Vector{Int}
end

function scalar_integral_builder(options)
    return (;
        kernels=Any[], states=ScalarIntegralState[], dependencies=Int[],
        kernel_ids=IdDict{Any,Int}(), state_ids=Dict{Tuple{Int,Tuple},Int}(),
        maxstates=options.maxstates,
    )
end

function scalar_integral_state!(builder, kernel, children)
    kernel_id = get!(builder.kernel_ids, kernel) do
        push!(builder.kernels, kernel)
        length(builder.kernels)
    end
    return get!(builder.state_ids, (kernel_id, children)) do
        length(builder.states) < builder.maxstates || throw(ArgumentError(
            "scalar integral graph exceeds maxstates=$(builder.maxstates)",
        ))
        start = length(builder.dependencies) + 1
        append!(builder.dependencies, children)
        push!(builder.states, ScalarIntegralState(kernel_id, start:length(builder.dependencies)))
        length(builder.states)
    end
end

function finish_scalar_integral_group(builder, terminals)
    # Small, heterogeneous kernel sets specialize without compiling a large tuple type.
    kernels = builder.kernels
    stored_kernels = length(kernels) <= 16 ? Tuple(kernels) : kernels
    return ScalarIntegralGroup(stored_kernels, builder.states, builder.dependencies, terminals)
end

function scalar_integral_group(words, options)
    builder = scalar_integral_builder(options)
    terminals = map(words) do word
        # Index zero represents the empty word, with constant value one.
        child = 0
        for kernel in Iterators.reverse(word)
            child = scalar_integral_state!(builder, kernel, iszero(child) ? () : (child,))
        end
        child
    end
    return finish_scalar_integral_group(builder, collect(Int, terminals))
end

function scalar_integral_group(nodes, roots, options)
    builder = scalar_integral_builder(options)
    positions = Dict{Int,Int}()
    function state(node_id)
        return get!(positions, node_id) do
            node = nodes[node_id]
            children = Tuple(sort!(Int[state(child) for child in node.children]))
            return scalar_integral_state!(builder, node.kernel, children)
        end
    end
    terminals = Int[state(root) for root in roots]
    return finish_scalar_integral_group(builder, terminals)
end

function require_integral_solver()
    extension = Base.get_extension(@__MODULE__, :SymbolicQuantumTheoryTsit5Ext)
    extension === nothing && throw(ArgumentError(
        "adaptive scalar integration requires SciMLBase and OrdinaryDiffEqTsit5. " *
        "Install them in the active environment and run `import SciMLBase, OrdinaryDiffEqTsit5`.",
    ))
    return extension
end

mutable struct ScalarIntegralWork
    solves::Int
    steps::Int
end

record_scalar_integral_work!(::Nothing, report) = nothing

function record_scalar_integral_work!(work::ScalarIntegralWork, report)
    work.solves += report.solves
    work.steps += report.steps
    return nothing
end

function solve_integral_group(group::ScalarIntegralGroup, lower, upper, values, options, work=nothing)
    a = integral_float(lower, "scalar integral lower limit")
    b = integral_float(upper, "scalar integral upper limit")
    isfinite(b - a) || throw(ArgumentError("scalar integral width must be finite on ($a, $b)"))
    state = zeros(Float64, length(group.states))
    if a != b && !isempty(state)
        extension = require_integral_solver()
        report = extension.solve_scalar_integral!(state, group, a, b, values, options)
        record_scalar_integral_work!(work, report)
    end
    return Float64[terminal == 0 ? 1.0 : state[terminal] for terminal in group.terminals]
end

function scalar_kernel_sample(kernel::F, index, t, values, interval) where {F}
    sample = try
        Float64(kernel(t, values))
    catch error
        error isa InterruptException && rethrow()
        message = sprint(showerror, error)
        throw(ArgumentError(
            "scalar integral kernel $index failed at t=$t on $interval: $message",
        ))
    end
    isfinite(sample) || throw(ArgumentError(
        "scalar integral kernel $index returned $sample at t=$t on $interval",
    ))
    return sample
end

function scalar_integral_rhs!(du, u, group, samples, t, values, interval)
    for (index, kernel) in enumerate(group.kernels)
        samples[index] = scalar_kernel_sample(kernel, index, t, values, interval)
    end
    for (index, state) in enumerate(group.states)
        rate = samples[state.kernel]
        for child in state.children
            rate *= u[group.dependencies[child]]
        end
        isfinite(rate) || throw(ArgumentError(
            "scalar integral state $index has a nonfinite derivative at t=$t on $interval",
        ))
        du[index] = rate
    end
    return nothing
end
