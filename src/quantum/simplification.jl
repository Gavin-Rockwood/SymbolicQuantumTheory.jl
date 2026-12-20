function quantum_path_is_scalar(value::CanonicalValue)
    return value.source === nothing || (value.source.unit && value.target.unit)
end

function checked_quantum_replacement(before, after, relations)
    isequal(before, after) && return false
    try
        original = interpret_canonical(before, relations)
        replacement = interpret_canonical(after, relations)
        original_conditions = domain_conditions(original.value, relations)
        replacement_conditions = domain_conditions(replacement.value, relations)
        declaration_set(original_conditions) == declaration_set(replacement_conditions) || return false
        if quantum_path_is_scalar(original)
            quantum_path_is_scalar(replacement) || return false
            # Compare scalar values only after discharging their map's domain
            # requirements. A scalar overlap may lower to a map at this point.
            if !isempty(original_conditions)
                return original.value isa Map && replacement.value isa Map &&
                       accepted_replacement(original.value, replacement.value, relations, false)
            end
            left = scalar_result(original, relations)
            right = scalar_result(replacement, relations)
            return belongs(right, ComplexField(), relations) &&
                   declaration_set(domain_conditions(left, relations)) ==
                       declaration_set(domain_conditions(right, relations)) &&
                   preserves_guarantees(left, right, relations)
        end
        isequal(original.source, replacement.source) &&
            isequal(original.target, replacement.target) || return false
        return accepted_replacement(original.value, replacement.value, relations, false)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return false
    end
end

function quantum_zero_product(expr, relations)
    any(expr.arguments) do term
        term.method === identity && is_additive_zero(only(term.arguments))
    end || return nothing
    product = interpret_canonical(expr, relations)
    isempty(domain_conditions(product.value, relations)) || return nothing
    all(expr.arguments) do term
        factor = interpret_canonical(term, relations).value
        !(factor isa Map) || islinear(factor, ComplexField(), relations)
    end || return nothing
    if quantum_path_is_scalar(product)
        return CanonicalExpr(0)
    end
    return CanonicalExpr(zero(product.value.space))
end

function quantum_rebuild(method, arguments)
    method in ((+), (*)) && return foldl(method, arguments)
    return CanonicalExpr(method, Tuple(arguments))
end

function quantum_rule_candidate(value, rule, relations)
    lhs, rhs, premises = quantum_rule_parts(rule)
    lhs isa CanonicalExpr && isequal(value, lhs) || return nothing
    all(condition -> condition_status(condition, relations) === Established, premises) || return nothing
    replacement = try
        typed_quantum_rhs(lhs, rhs, relations)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
    return checked_quantum_replacement(value, replacement, relations) ? replacement : nothing
end

function quantum_rule_candidate(value, rule::BasisActionRule, relations)
    labels = match_basis_action(rule, value)
    labels === nothing && return nothing
    result = basis_action_result(rule, labels)
    result === nothing && return nothing
    return quantum_rule_candidate(value, value => result, relations)
end

function quantum_rule_width(rule, method)
    lhs, _, _ = quantum_rule_parts(rule)
    return lhs isa CanonicalExpr && lhs.method === method ? length(lhs.arguments) : 0
end

function quantum_rule_width(rule::BasisActionRule, method)
    method === (*) || return 0
    operator = rule.operator
    return operator !== nothing && operator.method === (*) ? length(operator.arguments) + 1 : 2
end

function quantum_span_step(expr, rules, relations, rightmost)
    method = expr.method
    method in ((+), (*)) || return nothing
    arguments = expr.arguments
    positions = rightmost ? reverse(eachindex(arguments)) : eachindex(arguments)
    for start in positions, rule in rules
        width = quantum_rule_width(rule, method)
        stop = start + width - 1
        1 < width < length(arguments) && stop <= length(arguments) || continue
        lhs = CanonicalExpr(method, arguments[start:stop])
        replacement = quantum_rule_candidate(lhs, rule, relations)
        replacement === nothing && continue
        operands = (arguments[1:start-1]..., replacement, arguments[stop+1:end]...)
        candidate = quantum_rebuild(method, operands)
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    return nothing
end

function quantum_rule_step(expr, rules, relations; rightmost=false)
    isempty(rules) && return nothing
    for rule in rules
        replacement = quantum_rule_candidate(expr, rule, relations)
        replacement === nothing || return replacement
    end
    expr.method === identity && return nothing
    span = quantum_span_step(expr, rules, relations, rightmost)
    span === nothing || return span
    arguments = expr.arguments
    positions = rightmost ? reverse(eachindex(arguments)) : eachindex(arguments)
    for index in positions
        result = quantum_rule_step(arguments[index], rules, relations; rightmost)
        result === nothing && continue
        candidate = quantum_rebuild(expr.method, Base.setindex(arguments, result, index))
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    return nothing
end

function known_quantum_coefficient(expr, relations)
    expr.method === identity || return nothing
    value = only(expr.arguments)
    value isa Number || return nothing
    return belongs(value, ComplexField(), relations) ? value : nothing
end

function quantum_product_coefficients(expr, relations)
    coefficient = 1
    factors = CanonicalExpr[]
    for term in expr.arguments
        number = known_quantum_coefficient(term, relations)
        if number === nothing
            push!(factors, term)
        else
            coefficient = coefficient * number
        end
    end
    isempty(factors) && return CanonicalExpr(coefficient)
    isone(coefficient) || pushfirst!(factors, CanonicalExpr(coefficient))
    return foldl(*, factors)
end

function quantum_identity_operand(expr)
    expr.method === identity || return false
    value = only(expr.arguments)
    return value isa Map && canonical_role(value.space) isa OperatorRole &&
           is_identity_chain(value)
end

function quantum_identity_product(expr)
    factors = filter(!quantum_identity_operand, expr.arguments)
    length(factors) == length(expr.arguments) && return expr
    if all(term -> term.method === identity && !(only(term.arguments) isa Map), factors)
        # Preserve the operator role of a product containing only identities
        # and scalars, even when the system space equals the tensor unit.
        operator = first(filter(quantum_identity_operand, expr.arguments))
        factors = (factors..., operator)
    end
    return foldl(*, factors)
end

function quantum_coefficient_step(expr, relations)
    expr.method === identity && return nothing
    for (index, term) in pairs(expr.arguments)
        result = quantum_coefficient_step(term, relations)
        result === nothing && continue
        candidate = quantum_rebuild(expr.method, Base.setindex(expr.arguments, result, index))
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    if expr.method === (*)
        zero_product = quantum_zero_product(expr, relations)
        if zero_product !== nothing && checked_quantum_replacement(expr, zero_product, relations)
            return zero_product
        end
        candidate = quantum_product_coefficients(expr, relations)
        checked_quantum_replacement(expr, candidate, relations) && return candidate
        identity_product = quantum_identity_product(expr)
        checked_quantum_replacement(expr, identity_product, relations) && return identity_product
    elseif expr.method === (+)
        coefficients = map(term -> known_quantum_coefficient(term, relations), expr.arguments)
        if all(!isnothing, coefficients)
            candidate = CanonicalExpr(sum(coefficients))
            checked_quantum_replacement(expr, candidate, relations) && return candidate
        end
    end
    return nothing
end

function quantum_algebra_step(expr, algebra, relations)
    result = quantum_rule_step(expr, algebra.commutators, relations)
    result === nothing || return result
    result = quantum_rule_step(expr, algebra.actions, relations; rightmost=true)
    result === nothing || return result
    result = quantum_coefficient_step(expr, relations)
    result === nothing || return result
    return quantum_rule_step(expr, algebra.products, relations)
end

"""
    simplify(expr, algebra::QAlgebra, [relations]; max_steps=1000)

Apply local quantum rules without changing the order of noncommuting factors.
Recognize commutators before rewriting their pieces, and evaluate ket actions
before applying competing product rules. Reduced scalar paths return values.
"""
function simplify(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics},
                  relations::Relations=Relations(); max_steps=1000)
    merge_quantum_algebra(expr.algebra, algebra)
    value = interpret_canonical(expr, relations)
    algebra.space === nothing || check_quantum_system(expr, algebra.space)
    domain_conditions(value.value, relations)
    remaining = algebra_step_budget(max_steps)
    result = expr
    seen = Set{CanonicalExpr}((result,))
    while true
        candidate = quantum_algebra_step(result, algebra, relations)
        candidate === nothing && break
        candidate in seen && throw(ArgumentError("the quantum algebra rewrite rules enter a cycle"))
        remaining[] > 0 || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
        remaining[] -= 1
        push!(seen, candidate)
        result = candidate
    end
    reduced = interpret_canonical(result, relations)
    if quantum_path_is_scalar(reduced) &&
       (result.method === identity || !isequal(result, expr)) &&
       isempty(domain_conditions(reduced.value, relations))
        return scalar_result(reduced, relations)
    end
    return expr.algebra === nothing ? result : bind_algebra(result, algebra)
end

"""Apply the local algebra carried by a bound canonical expression."""
function simplify(expr::CanonicalExpr; max_steps=1000)
    algebra = expr.algebra
    algebra === nothing && return expr
    return simplify(expr, algebra; max_steps)
end

"""Interpret an expression after applying the supplied quantum algebra's local rules."""
function interpret(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics},
                   relations::Relations=Relations(); max_steps=1000)
    reduced = simplify(expr, algebra, relations; max_steps)
    return reduced isa CanonicalExpr ? interpret(reduced, relations) : reduced
end

"""Apply a canonical operator to a ket using a local quantum algebra."""
function action(algebra::QAlgebra{CanonicalQuantumMechanics}, operator::CanonicalExpr,
                state::CanonicalExpr, relations::Relations=Relations(); max_steps=1000)
    quantum_role(operator, relations) === :operator ||
        throw(ArgumentError("quantum action requires an operator"))
    quantum_role(state, relations) === :ket ||
        throw(ArgumentError("quantum action requires a ket"))
    return simplify(operator * state, algebra, relations; max_steps)
end
