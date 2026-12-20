normalize_argument(space::AbstractSpace, argument, relations) = argument

evaluation_reduction(method, map, argument, relations) = nothing

"""
    evaluate(map, argument, relations=Relations())
    map(argument)
    map(arguments...)

Evaluate a map symbolically, retaining unresolved membership requirements.
A contradicted requirement raises an `ArgumentError`. Cartesian product inputs
can be supplied as separate arguments, nested tuples or a product point.
"""
function evaluate(map::Map, argument, relations=Relations())
    argument = normalize_argument(domain(map), argument, relations)
    current = Assumption(argument, Membership(domain(map)))
    current_status = condition_status(current, relations)
    map_statuses = Base.map(condition -> condition_status(condition, relations), domain_requirements(map))
    argument_statuses = Base.map(condition -> condition_status(condition, relations),
                                domain_requirements(argument))
    if current_status === Contradicted || Contradicted in map_statuses ||
       Contradicted in argument_statuses
        throw(ArgumentError("evaluation domain requirements are contradicted"))
    end
    if current_status === Established && all(==(Established), map_statuses)
        is_identity_chain(map) && return argument
        if all(==(Established), argument_statuses)
            # Operation-specific reductions may evaluate other maps. Keep
            # this open dispatch out of the caller's inference graph.
            reduced = Base.inferencebarrier(evaluation_reduction)(map.method, map, argument, relations)
            reduced === nothing || return reduced
            reduced = Base.inferencebarrier(linear_argument_reduction)(map, argument, relations)
            reduced === nothing || return reduced
        end
    end
    space = codomain(map)
    operands = (map, argument)
    if is_function_space(space)
        return Map(evaluate, operands, space, default_signature(space), ())
    end
    return Point(evaluate, operands, space, ())
end

(map::Map)(argument) = evaluate(map, argument)

function (map::Map)(first, second, rest...)
    is_product_space(domain(map)) ||
        throw(ArgumentError("multiple arguments require a Cartesian product domain"))
    return evaluate(map, (first, second, rest...))
end
