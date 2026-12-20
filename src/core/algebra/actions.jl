function algebra_step_budget(max_steps)
    max_steps isa Integer && !(max_steps isa Bool) && max_steps >= 0 ||
        throw(ArgumentError("max_steps must be a nonnegative integer"))
    return Ref(max_steps)
end

function check_algebra_map(map::Map, algebra::Algebra)
    space = algebra.space
    space === nothing && return nothing
    isequal(domain(map), space) && isequal(codomain(map), space) ||
        throw(DimensionMismatch("this algebra acts by endomorphisms of its specified space"))
    return nothing
end

function algebra_rule_step(value, rules, space, relations, validate)
    for rule in rules
        result = if rule isa ParametricRule
            rewrite_parametric(value, rule, space, relations, validate)
        else
            first(rewrite_once(value, rule, relations))
        end
        isequal(result, value) || return result
    end
    return value
end

function parametric_replacement(value, rule, space, relations, validate)
    if validate === validate_product_rule
        value isa Map || return nothing
    else
        is_algebra_application(value) || return nothing
    end
    pair = instantiate_rule(rule, value, relations)
    pair === nothing && return nothing
    replacement = last(pair)
    isequal(value, replacement) && return nothing
    try
        validate(algebra_rule(pair), space)
        accepted_replacement(value, replacement, relations, false) || return nothing
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
    return replacement
end

function rewrite_parametric(value, rule, space, relations, validate)
    replacement = parametric_replacement(value, rule, space, relations, validate)
    replacement === nothing || return replacement

    arguments = expression_operands(value)
    for (index, operand) in pairs(arguments)
        changed = rewrite_parametric(operand, rule, space, relations, validate)
        changed === operand && continue
        rebuilt = try
            rebuild_expression(value, Base.setindex(arguments, changed, index), relations)
        catch error
            error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
            continue
        end
        accepted_replacement(value, rebuilt, relations, false) && return rebuilt
    end

    if validate === validate_product_rule && value isa Map && value.method === (∘)
        return rewrite_parametric_spans(value, rule, space, relations)
    end
    return value
end

function rewrite_parametric_spans(value, rule, space, relations)
    ordered = composition_factors(value)
    boundary = length(composition_factors(first(value.arguments)))
    for start in 1:boundary, stop in (boundary + 1):length(ordered)
        start == 1 && stop == length(ordered) && continue
        span = start:stop
        candidate = foldl(∘, view(ordered, span))
        replacement = parametric_replacement(candidate, rule, space, relations, validate_product_rule)
        replacement === nothing && continue
        rebuilt, _ = replace_composition_span(value, span, replacement, 1)
        accepted_replacement(value, rebuilt, relations, false) && return rebuilt
    end
    return value
end

function algebra_normal_form(value, rules, space, relations, remaining, validate)
    isempty(rules) && return value
    seen = Set{Any}((value,))
    while true
        result = algebra_rule_step(value, rules, space, relations, validate)
        result === value && return value
        result in seen && throw(ArgumentError("the algebra rewrite rules enter a cycle"))
        remaining[] > 0 || throw(ArgumentError("the algebra rewrite step limit was exceeded"))
        remaining[] -= 1
        push!(seen, result)
        value = result
    end
end

algebra_product_form(value, algebra, relations, remaining) =
    algebra_normal_form(value, algebra.products, algebra.space, relations, remaining, validate_product_rule)

algebra_action_form(value, algebra, relations, remaining) =
    algebra_normal_form(value, algebra.actions, algebra.space, relations, remaining, validate_action_rule)

function combine_action_scalars(value, relations)
    while value isa Union{Point,Map} && value.method === (*)
        coefficient, scaled, field = scale_components(value)
        scaled isa Union{Point,Map} && scaled.method === (*) || break
        inner_coefficient, operand, inner_field = scale_components(scaled)
        coefficient isa Number && inner_coefficient isa Number &&
            isequal(field, inner_field) && isequal(value.space, scaled.space) || break
        isempty(domain_conditions(value, relations)) || break
        combined = evaluate(scalar_multiplication(value.space, field),
                            (coefficient * inner_coefficient, operand), relations)
        accepted_replacement(value, combined, relations, false) || break
        value = combined
    end
    return value
end

function algebra_application(map, argument, algebra, relations, remaining)
    reduced = algebra_product_form(map, algebra, relations, remaining)
    value = normalize_argument(domain(reduced), argument, relations)
    written = algebra_written_application(reduced, value)
    conditions = domain_conditions(written, relations)
    rewritten = algebra_action_form(written, algebra, relations, remaining)
    isequal(written, rewritten) || return rewritten
    if reduced.method === (∘) && isempty(conditions)
        for factor in Iterators.reverse(composition_factors(reduced))
            value = evaluate(factor, value, relations)
            value = algebra_action_form(value, algebra, relations, remaining)
            value = combine_action_scalars(value, relations)
        end
        return value
    end
    return algebra_action_form(evaluate(reduced, value, relations), algebra, relations, remaining)
end

function algebra_written_application(map, argument)
    target = codomain(map)
    operands = (map, argument)
    if is_function_space(target)
        return Map(evaluate, operands, target, default_signature(target), ())
    end
    return Point(evaluate, operands, target, ())
end

function algebra_application_chain(value, algebra)
    operators = Map[]
    argument = value
    while argument isa Union{Point,Map} && argument.method === evaluate
        map, input = argument.arguments
        if !isempty(operators) && !isequal(codomain(map), domain(last(operators)))
            break
        end
        space = algebra.space
        if space !== nothing &&
           !(isequal(domain(map), space) && isequal(codomain(map), space))
            break
        end
        push!(operators, map)
        argument = input
    end
    return operators, argument
end

function algebra_value_normal_form(value, algebra, relations, remaining)
    seen = Set{Any}((value,))
    while true
        reduced = algebra_product_form(value, algebra, relations, remaining)
        operators, input = algebra_application_chain(reduced, algebra)
        if !isempty(operators)
            map = foldl(∘, operators)
            fused = algebra_written_application(map, input)
            if valid_replacement(reduced, fused, relations)
                steps = remaining[]
                candidate = algebra_application(map, input, algebra, relations, remaining)
                if accepted_replacement(reduced, candidate, relations, false)
                    reduced = candidate
                else
                    remaining[] = steps
                end
            end
        end
        reduced = algebra_action_form(reduced, algebra, relations, remaining)
        reduced = combine_action_scalars(reduced, relations)
        isequal(value, reduced) && return reduced
        reduced in seen && throw(ArgumentError("the algebra rewrite rules enter a cycle"))
        push!(seen, reduced)
        value = reduced
    end
end

"""
    simplify(value, algebra[, relations]; max_steps=1000)

Apply the algebra's ordered rules until no rule applies. A successful rule
restarts the scan at the first rule. Cycles and exhausted step limits raise
an `ArgumentError`.
"""
function simplify(value::Map, algebra::Algebra, relations::Relations=Relations();
                  max_steps=1000)
    remaining = algebra_step_budget(max_steps)
    if value.method === evaluate &&
       (algebra.space === nothing || belongs(value, algebra.space, relations))
        return algebra_value_normal_form(value, algebra, relations, remaining)
    end
    check_algebra_map(value, algebra)
    return algebra_product_form(value, algebra, relations, remaining)
end

function simplify(value::Point, algebra::Algebra, relations::Relations=Relations();
                  max_steps=1000)
    if algebra.space !== nothing && !belongs(value, algebra.space, relations)
        throw(DimensionMismatch("this point does not belong to the algebra's space"))
    end
    return algebra_value_normal_form(value, algebra, relations, algebra_step_budget(max_steps))
end

"""
    evaluate(map, argument, algebra[, relations]; max_steps=1000)

Reduce the map with the algebra's composition rules, then apply the remaining
factors right to left, using the ordered action rules after each application.
Unresolved domain conditions remain on the resulting expression.
"""
function evaluate(map::Map, argument, algebra::Algebra, relations::Relations=Relations();
                  max_steps=1000)
    check_algebra_map(map, algebra)
    remaining = algebra_step_budget(max_steps)
    normalized = normalize_argument(domain(map), argument, relations)
    value = algebra_written_application(map, normalized)
    domain_conditions(value, relations)
    return algebra_value_normal_form(value, algebra, relations, remaining)
end

"""Apply a map using the composition and action rules of the supplied algebra."""
action(algebra::Algebra, map::Map, argument, relations::Relations=Relations(); max_steps=1000) =
    evaluate(map, argument, algebra, relations; max_steps)
