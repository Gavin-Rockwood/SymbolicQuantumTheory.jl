# A scalar with no physical system acts on the unit field.
function scalar_unit_map(value, relations)
    field = ComplexField()
    identity = one(End(field, field))
    return scale_realized_map(value, identity, relations)
end

function scale_realized_map(value, map, relations)
    is_scalar_unit(value) && return map
    return evaluate(scalar_multiplication(arithmetic_space(map, map)), (value, map), relations)
end

function realize_quantum_factors(entries, incoming, outgoing, spectators)
    isempty(spectators) || (entries = (entries..., map(space -> space => identitymap(space), spectators)...))
    field = ComplexField()
    input_keys = (incoming..., spectators...)
    output_keys = (outgoing..., spectators...)
    return tensor_unit_map(entries, input_keys, output_keys, field)
end

# Check actual core endpoints before attaching an identity to a spectator.
# In particular a restricted adjoint may have a smaller domain than its role.
function check_realized_factor(map, input, output)
    field = ComplexField()
    source = input === nothing ? field : input.space
    target = output === nothing ? field : output.space
    isequal(domain(map), source) && isequal(codomain(map), target) ||
        throw(DimensionMismatch("a restricted map cannot be realized on the full joint endpoint"))
    return map
end

function realize_local_quantum(expr, spectators, relations)
    interpreted = interpret_canonical(expr, relations)
    map = interpreted.value
    if interpreted.source === nothing
        if isempty(spectators)
            return scalar_unit_map(map, relations)
        end
        identity = realize_quantum_factors((), (), (), spectators)
        return scale_realized_map(map, identity, relations)
    end
    paths = local_quantum_paths(expr)
    if isempty(paths)
        isempty(spectators) && return map
        return realize_quantum_factors((:scalar => map,), (), (), spectators)
    end
    path = only(paths)
    check_realized_factor(map, path.input, path.output)
    isempty(spectators) && return map
    input_keys = path.input === nothing ? () : (path.system,)
    output_keys = path.output === nothing ? () : (path.system,)
    return realize_quantum_factors((path.system => map,), input_keys, output_keys, spectators)
end

function realize_independent_words(expr, groups, spectators, relations)
    field = ComplexField()
    scale = 1
    entries = Pair[]
    incoming = AbstractSpace[]
    outgoing = AbstractSpace[]
    for (index, positions) in pairs(groups.words)
        word = joint_word(expr.arguments, positions)
        endpoints = quantum_endpoint_data(word)
        input = isempty(endpoints.inputs) ? nothing : only(endpoints.inputs)
        output = isempty(endpoints.outputs) ? nothing : only(endpoints.outputs)
        system = groups.systems[index]
        key = system in spectators ? Symbol("closed_", index) : system
        realized = realize_local_quantum(word, (), relations)
        check_realized_factor(realized, input, output)
        push!(entries, key => realized)
        input === nothing || push!(incoming, system)
        output === nothing || push!(outgoing, system)
    end
    scalar_map = nothing
    for index in Iterators.reverse(groups.scalars)
        factor = interpret_canonical(expr.arguments[index], relations)
        if factor.source === nothing
            scale = evaluate(multiplication(field), (factor.value, scale), relations)
        else
            scalar_map = scalar_map === nothing ? factor.value : factor.value ∘ scalar_map
        end
    end
    scalar_map === nothing || push!(entries, :scalar => scalar_map)
    realized = realize_quantum_factors(Tuple(entries), Tuple(incoming), Tuple(outgoing), spectators)
    return scale_realized_map(scale, realized, relations)
end

function realize_quantum_product(expr, spectators, relations)
    lowered = map(expr.arguments) do term
        return something(factorized_joint_adjoint(term), term)
    end
    if lowered !== expr.arguments
        expr = foldl(*, lowered)
    end
    groups = joint_word_groups(expr.arguments)
    groups === nothing || return realize_independent_words(expr, groups, spectators, relations)

    exposed = Set{AbstractSpace}((spectators..., domain(expr)...))
    result = nothing
    for term in Iterators.reverse(expr.arguments)
        active = Set(path.system for path in local_quantum_paths(term))
        inactive = Tuple(space for space in exposed if !(space in active))
        realized = realize_joint_quantum(term, inactive, relations)
        result = result === nothing ? realized : realized ∘ result
        setdiff!(exposed, active)
        union!(exposed, codomain(term))
    end
    return result
end

function realize_quantum_sum(expr, spectators, relations)
    exposed = domain(expr)
    maps = map(expr.arguments) do term
        missing = setdiff(exposed, domain(term))
        return realize_joint_quantum(term, (spectators..., missing...), relations)
    end
    combined = foldl(maps) do left, right
        return evaluate(addition(arithmetic_space(left, right)), (left, right), relations)
    end
    return collect_coefficients(combined, relations)
end

function factorized_joint_adjoint(expr)
    requires_joint_path(expr) && expr.method === adjoint || return nothing
    operand = only(expr.arguments)
    operand.method === (*) || return nothing
    groups = joint_word_groups(operand.arguments)
    groups === nothing && return nothing
    # Realize the adjoint of each entire local path. Its domain may
    # differ from a composition of the adjoints of the local factors.
    words = map(positions -> joint_word(operand.arguments, positions), groups.words)
    scalars = map(index -> operand.arguments[index], groups.scalars)
    return foldl(*, map(adjoint, (words..., scalars...)))
end

function realize_quantum_adjoint(expr, spectators, relations)
    operand = only(expr.arguments)
    if operand.method === adjoint
        intermediate = realize_joint_quantum(operand, spectators, relations)
        result = realize_joint_quantum(only(operand.arguments), spectators, relations)
        declaration_set(domain_conditions(intermediate, relations)) ==
        declaration_set(domain_conditions(result, relations)) ||
            throw(ArgumentError("the double adjoint would change unresolved domain requirements"))
        return result
    end
    lowered = factorized_joint_adjoint(expr)
    lowered === nothing && (lowered = adjoint_joint_candidate(expr))
    lowered === nothing && throw(ArgumentError("unsupported joint canonical adjoint"))
    return realize_joint_quantum(lowered, spectators, relations)
end

function realize_joint_quantum(expr, spectators, relations)
    dispatch = Base.inferencebarrier(realize_quantum_operation)
    return dispatch(expr, spectators, relations)::Map
end

function realize_quantum_operation(expr, spectators, relations)
    if !requires_joint_path(expr)
        if !isempty(spectators) && expr.method === (*)
            groups = joint_word_groups(expr.arguments)
            isempty(groups.scalars) ||
                return realize_independent_words(expr, groups, spectators, relations)
        end
        return realize_local_quantum(expr, spectators, relations)
    elseif expr.method === identity
        return realize_partial_trace(only(expr.arguments), spectators)
    elseif expr.method === (*)
        return realize_quantum_product(expr, spectators, relations)
    elseif expr.method === (+)
        return realize_quantum_sum(expr, spectators, relations)
    elseif expr.method === (-)
        map = realize_joint_quantum(only(expr.arguments), spectators, relations)
        return evaluate(additive_inverse(arithmetic_space(map, map)), map, relations)
    elseif expr.method === adjoint
        return realize_quantum_adjoint(expr, spectators, relations)
    end
    throw(ArgumentError("unsupported joint canonical operation"))
end

function generate_joint_map(expr, relations)
    quantum_endpoint_data(expr)
    return realize_joint_quantum(expr, (), relations)
end
