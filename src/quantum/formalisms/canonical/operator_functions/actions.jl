function declared_operator_eigenvalue(operator, state_factors, scope, relations, values)
    systems = canonical_expression_systems(operator)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(scope, only(systems))
    algebra === nothing && return nothing
    for factor in state_factors
        isequal(canonical_expression_systems(factor), systems) || continue
        ket = retain_joint_scope(factor, scope)
        for rule in prepared_quantum_rules(algebra).actions
            rule isa BasisActionRule && rule.eigen || continue
            same_form = same_quantum_rule_form(operator, rule.operator)
            (same_form || isequal(operator, rule.operator)) || continue
            labels = basis_ket_labels(ket, rule)
            labels === nothing && continue
            value = basis_action_value(rule, labels, values, relations)
            value isa Number && (!is_concrete_scalar(value) || isfinite(value)) &&
                isempty(domain_conditions(value, relations)) || continue
            rule.direct && same_form && return value

            application = unchecked_quantum_product(operator, ket)
            candidate = if symbolic_basis_action(rule)
                symbolic_basis_action_candidate(application, basis_action_expression(rule, value, ket), relations)
            else
                quantum_rule_candidate(application, rule, relations, values)
            end
            candidate === nothing || return value
        end
    end
    return nothing
end

scalar_operator_function(method, value, relations) =
    reduce_exact_scalar(exact_scalar_call(method, value), relations)

function operator_eigenvalue(expr, state_factors, scope, relations, values)
    method = expr.method
    if method === identity
        value = only(expr.arguments)
        if value isa Number
            return isempty(domain_conditions(value, relations)) ? value : nothing
        elseif quantum_identity_operand(expr)
            return 1
        elseif value isa CanonicalLeaf && value.method === zero && isempty(domain_conditions(value, relations))
            return 0
        end
    end

    declared = declared_operator_eigenvalue(expr, state_factors, scope, relations, values)
    declared === nothing || return declared
    if method === (*)
        coefficients = filter(quantum_literal_scalar, expr.arguments)
        if !isempty(coefficients)
            factors = filter(!quantum_literal_scalar, expr.arguments)
            weight = prod(factor -> only(factor.arguments), coefficients)
            isempty(factors) && return weight
            unscaled = retain_joint_scope(quantum_rebuild(*, factors), scope)
            eigenvalue = operator_eigenvalue(unscaled, state_factors, scope, relations, values)
            return eigenvalue === nothing ? nothing : weight * eigenvalue
        end
    end
    (method in ((+), (*), (-)) || is_taylor_operator_function(method)) || return nothing
    scalars = map(expr.arguments) do operand
        operator_eigenvalue(operand, state_factors, scope, relations, values)
    end
    all(value -> value isa Number, scalars) || return nothing
    return is_taylor_operator_function(method) ? scalar_operator_function(method, only(scalars), relations) :
           method(scalars...)
end

function operator_function_state_factor(expr)
    expr.method === identity || return false
    value = only(expr.arguments)
    return value isa Number ||
           (value isa CanonicalLeaf && canonical_role(value.space) isa KetRole)
end

function operator_function_zero_argument(operand)
    if operand.method === identity
        value = only(operand.arguments)
        return value isa CanonicalLeaf ? value.method === zero :
               quantum_literal_scalar(operand) && iszero(value)
    elseif operand.method === (*)
        return any(operator_function_zero_argument, operand.arguments)
    elseif operand.method === (+)
        return all(operator_function_zero_argument, operand.arguments)
    elseif operand.method === (-)
        return operator_function_zero_argument(only(operand.arguments))
    end
    return false
end

function reduce_zero_operator_function(expr, scope, relations)
    operand = only(expr.arguments)
    operator_function_zero_argument(operand) &&
        declared_formal_expansion_word(operand, scope, relations) || return nothing
    expr.method === sin && return operator_function_zero(operator_function_boundaries(operand), scope)
    return retain_joint_scope(operator_function_identity(operand), scope)
end

function reduce_operator_function(expr, scope, relations, values, remaining)
    expr.method === identity && return nothing
    expr.method === (^) && return nothing
    is_taylor_operator_function(expr.method) && return reduce_zero_operator_function(expr, scope, relations)

    for (i, child) in pairs(expr.arguments)
        candidate = reduce_operator_function(child, scope, relations, values, remaining)
        candidate === nothing && continue
        return quantum_rebuild(expr.method, Base.setindex(expr.arguments, candidate, i))
    end
    expr.method === (*) || return nothing

    terms = expr.arguments
    for i in (length(terms)-1):-1:1
        function_node = terms[i]
        method = function_node.method
        is_taylor_operator_function(method) || continue
        stop = i
        while stop < length(terms) && operator_function_state_factor(terms[stop+1])
            stop += 1
        end
        stop > i || continue
        factors = terms[i+1:stop]
        state = quantum_rebuild(*, factors)
        endpoints = quantum_endpoint_data(state)
        isempty(endpoints.inputs) && !isempty(endpoints.outputs) || continue
        targets = quantum_endpoint_data(function_node).inputs
        all(input -> any(isequal(input), endpoints.outputs), targets) || continue

        operator = only(function_node.arguments)
        eigenvalue = operator_eigenvalue(operator, factors, scope, relations, values)
        eigenvalue isa Number && isempty(domain_conditions(eigenvalue, relations)) || continue
        coefficient = scalar_operator_function(method, eigenvalue, relations)
        isempty(domain_conditions(coefficient, relations)) || continue
        resolved = isone(coefficient) ? state : coefficient * state
        candidate = quantum_rebuild(*, (terms[1:i-1]..., resolved, terms[stop+1:end]...))
        same_joint_endpoints(expr, candidate) && return candidate
    end
    return reduce_exponential_conjugation(expr, scope, relations, remaining)
end

function reduce_opaque_function_coefficients(expr, relations)
    if expr.method === identity
        value = only(expr.arguments)
        value isa Number || return expr
        reduced = reduce_exact_scalar(value, relations)
        return isequal(value, reduced) ? expr : CanonicalExpr(reduced)
    end
    operands = map(term -> reduce_opaque_function_coefficients(term, relations), expr.arguments)
    reduced = isequal(expr.arguments, operands) ? expr : quantum_rebuild(expr.method, operands)
    reduced.method === (*) || return reduced
    candidate = quantum_product_coefficients(reduced, relations; preserve_guards=true)
    return same_joint_endpoints(reduced, candidate) ? candidate : reduced
end

function simplify_operator_functions(expr, scope, relations, remaining, values)
    result = expr
    while contains_operator_function(result)
        candidate = reduce_operator_function(result, scope, relations, values, remaining)
        candidate === nothing && return result
        spend_joint_step!(remaining)
        result = candidate
    end
    return result
end
