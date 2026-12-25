struct CompiledIntegralKernel{C}
    coefficient::C
end

@inline (kernel::CompiledIntegralKernel)(time, values) =
    evaluate_compilation(kernel.coefficient, (values..., time))

struct CompiledIntegralInterval{G,L,U,P}
    group::G
    lower::L
    upper::U
    positions::P
end

struct CompilationIntegrals{G,O}
    intervals::G
    options::O
    slots::Int
end

Base.isempty(::CompilationIntegrals) = false

function compile_integral_bound(bound, inputs, coefficients)
    result = compile_scalar_coefficient(bound, (; inputs, coefficients))
    return result isa Number ? integral_float(result, "scalar integral limit") : result
end

function compile_integral_node!(id, context)
    haskey(context.nodes, id) && return
    node = context.source[id]
    for child in node.children
        compile_integral_node!(child, context)
    end
    value = substitute_compilation_coefficient(node.kernel, context.fixed)
    kernel = get!(context.kernels, value) do
        coefficient = compile_scalar_coefficient(value, (; context.inputs, context.coefficients))
        return CompiledIntegralKernel(coefficient)
    end
    context.nodes[id] = ScalarIntegralNode{CompiledIntegralKernel}(kernel, node.children)
    context.fixed_nodes[id] = integral_kernel_is_fixed(kernel, context.inputs) &&
                              all(child -> context.fixed_nodes[child], node.children)
    return nothing
end

function compile_integrals(lowered, inputs, options)
    isempty(lowered.words) && return inputs, ()
    fixed = copy(inputs.fixed)
    kernel_inputs = (; parameters=(inputs.parameters..., lowered.time))
    bound_coefficients = Dict{Number,Any}()
    intervals = Dict{Tuple{Number,Number},Vector{Int}}()
    for (index, word) in pairs(lowered.words)
        interval = map((word.lower, word.upper)) do bound
            value = substitute_compilation_coefficient(bound, inputs.fixed)
            return numerically_closed(value) ? integral_float(fold_numerical_scalar(value), "scalar integral limit") : value
        end
        push!(get!(() -> Int[], intervals, interval), index)
    end
    nodes = Dict{Int,ScalarIntegralNode{CompiledIntegralKernel}}()
    fixed_nodes = Dict{Int,Bool}()
    kernel_context = (; source=lowered.nodes, nodes, fixed_nodes, fixed=inputs.fixed,
                        inputs=kernel_inputs, coefficients=Dict{Number,Any}(),
                        kernels=Dict{Number,CompiledIntegralKernel}())
    for word in lowered.words
        compile_integral_node!(word.root, kernel_context)
    end
    dynamic = CompiledIntegralInterval[]
    slots = Symbolics.Num[]
    for ((lower, upper), indices) in intervals
        lower = compile_integral_bound(lower, inputs, bound_coefficients)
        upper = compile_integral_bound(upper, inputs, bound_coefficients)
        words = lowered.words[indices]
        fixed_bounds = lower isa Number && upper isa Number
        fixed_words = Int[]
        live_words = Int[]
        for (index, word) in pairs(words)
            if fixed_bounds && (lower == upper || fixed_nodes[word.root])
                push!(fixed_words, index)
            else
                push!(live_words, index)
            end
        end
        if !isempty(fixed_words)
            group = scalar_integral_group(nodes, (words[i].root for i in fixed_words), options)
            # The last argument must be the integration time at position N + 1,
            # even though fixed kernels have no external parameter positions.
            unused = map(_ -> nothing, inputs.parameters)
            values = solve_integral_group(group, lower, upper, unused, options)
            for (index, value) in zip(fixed_words, values)
                fixed[words[index].slot] = value
            end
        end
        if !isempty(live_words)
            group = scalar_integral_group(nodes, (words[i].root for i in live_words), options)
            require_integral_solver()
            first_slot = length(slots) + 1
            append!(slots, (words[index].slot for index in live_words))
            push!(dynamic, CompiledIntegralInterval(group, lower, upper, first_slot:length(slots)))
        end
    end
    coefficient_inputs = (; parameters=(inputs.parameters..., slots...), fixed)
    integrals = isempty(dynamic) ? () : CompilationIntegrals(Tuple(dynamic), options, length(slots))
    return coefficient_inputs, integrals
end

function integral_kernel_is_fixed(kernel, inputs)
    return kernel.coefficient isa Number || all(==(length(inputs.parameters)), kernel.coefficient.positions)
end

struct CompilationValuesWithIntegrals{V}
    parameters::V
    terminal::Vector{Float64}
end

@inline function Base.getindex(values::CompilationValuesWithIntegrals, position::Integer)
    count = length(values.parameters)
    return position <= count ? values.parameters[position] : values.terminal[position - count]
end

@inline compilation_integral_values(::Tuple{}, values, work=nothing) = values

function compilation_integral_values(integrals::CompilationIntegrals, values, work=nothing)
    terminal = Vector{Float64}(undef, integrals.slots)
    for interval in integrals.intervals
        lower = evaluate_compilation(interval.lower, values)
        upper = evaluate_compilation(interval.upper, values)
        result = solve_integral_group(interval.group, lower, upper, values, integrals.options, work)
        copyto!(terminal, first(interval.positions), result, 1, length(interval.positions))
    end
    return CompilationValuesWithIntegrals(values, terminal)
end
