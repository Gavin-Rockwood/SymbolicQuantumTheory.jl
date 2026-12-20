function checked_quantum_replacement(before, after, relations)
    isequal(before, after) && return false
    try
        original = interpret_canonical(before, relations)
        replacement = interpret_canonical(after, relations)
        return checked_quantum_values(original, replacement, relations)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return false
    end
end

function checked_quantum_values(original, replacement, relations)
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
        left = quantum_scalar_value(original, relations)
        right = quantum_scalar_value(replacement, relations)
        return belongs(right, ComplexField(), relations) &&
               declaration_set(domain_conditions(left, relations)) ==
                   declaration_set(domain_conditions(right, relations)) &&
               preserves_guarantees(left, right, relations)
    end
    isequal(original.source, replacement.source) &&
        isequal(original.target, replacement.target) || return false
    return accepted_replacement(original.value, replacement.value, relations, false)
end

function standard_quantum_rule_form(expr)
    if expr.method === identity
        value = only(expr.arguments)
        if value isa Map
            return value.method in (identity, identitymap, zero) && !has_restricted_domain(value)
        end
        return value isa Number && is_concrete_scalar(value)
    end
    return expr.method in ((+), (-), (*), adjoint) && all(standard_quantum_rule_form, expr.arguments)
end

function prepare_quantum_guard(lhs, rhs, original, replacement, relations)
    # Scalar values and unusual map constructors may need runtime evaluation.
    standard_quantum_rule_form(lhs) && standard_quantum_rule_form(rhs) || return nothing
    try
        return !isequal(lhs, rhs) && checked_quantum_values(original, replacement, relations)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
end

function quantum_rule_candidate(value, rule, relations)
    lhs, rhs, premises = quantum_rule_parts(rule)
    lhs isa CanonicalExpr && isequal(value, lhs) || return nothing
    all(condition -> condition_status(condition, relations) === Established, premises) || return nothing
    return checked_quantum_rule_rhs(value, lhs, rhs, relations)
end

function checked_quantum_rule_rhs(value, lhs, rhs, relations)
    try
        original = interpret_canonical(lhs, relations)
        replacement, interpreted = typed_quantum_rule_values(original, rhs, relations)
        isequal(value, replacement) && return nothing
        same_quantum_rule_form(value, lhs) || (original = interpret_canonical(value, relations))
        interpreted === nothing && (interpreted = interpret_canonical(replacement, relations))
        return checked_quantum_values(original, interpreted, relations) ? replacement : nothing
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
end

# Composition equality can ignore guarantees on the surrounding map.
# Reuse an interpretation only when its defining leaves agree.
same_quantum_rule_form(left, right) = left === right

function same_quantum_rule_form(left::CanonicalExpr, right::CanonicalExpr)
    left === right && return true
    left.method === right.method && length(left.arguments) == length(right.arguments) || return false
    return all(same_quantum_rule_form(a, b) for (a, b) in zip(left.arguments, right.arguments))
end

function quantum_rule_candidate(value, rule::PreparedQuantumRule, relations)
    isequal(value, rule.lhs) || return nothing
    all(condition -> condition_status(condition, relations) === Established, rule.premises) || return nothing
    if isempty(rule.premises) && empty_quantum_relations(relations) &&
       same_quantum_rule_form(value, rule.lhs)
        rule.unscoped === nothing ||
            return rule.unscoped ? rule.rhs : nothing
        return checked_quantum_replacement(value, rule.rhs, relations) ? rule.rhs : nothing
    end
    return checked_quantum_rule_rhs(value, rule.lhs, rule.original_rhs, relations)
end

quantum_rule_candidate(value, rule, relations, basis_cache) = quantum_rule_candidate(value, rule, relations)

quantum_rule_candidate(value, rule::BasisActionRule, relations) =
    quantum_rule_candidate(value, rule, relations, nothing)

function quantum_rule_width(rule, method)
    lhs, _, _ = quantum_rule_parts(rule)
    return lhs isa CanonicalExpr && lhs.method === method ? length(lhs.arguments) : 0
end

quantum_rule_width(rule::PreparedQuantumRule, method) = rule.lhs.method === method ? rule.width : 0

function quantum_rule_width(rule::BasisActionRule, method)
    method === (*) || return 0
    operator = rule.operator
    return operator !== nothing && operator.method === (*) ? length(operator.arguments) + 1 : 2
end

quantum_span_matches(rule, arguments) = true
quantum_span_matches(rule::PreparedQuantumRule, arguments) = isequal(rule.lhs.arguments, arguments)

function quantum_span_step(expr, rules, relations, rightmost, basis_cache=nothing)
    method = expr.method
    method in ((+), (*)) || return nothing
    arguments = expr.arguments
    positions = rightmost ? reverse(eachindex(arguments)) : eachindex(arguments)
    for start in positions, rule in rules
        width = quantum_rule_width(rule, method)
        stop = start + width - 1
        1 < width < length(arguments) && stop <= length(arguments) || continue
        segment = arguments[start:stop]
        quantum_span_matches(rule, segment) || continue
        lhs = CanonicalExpr(method, segment)
        replacement = quantum_rule_candidate(lhs, rule, relations, basis_cache)
        replacement === nothing && continue
        operands = (arguments[1:start-1]..., replacement, arguments[stop+1:end]...)
        candidate = quantum_rebuild(method, operands)
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    return nothing
end

function quantum_rule_step(expr, rules, relations; rightmost=false, basis_cache=nothing)
    isempty(rules) && return nothing
    for rule in rules
        replacement = quantum_rule_candidate(expr, rule, relations, basis_cache)
        replacement === nothing || return replacement
    end
    expr.method === identity && return nothing
    span = quantum_span_step(expr, rules, relations, rightmost, basis_cache)
    span === nothing || return span
    if rightmost
        dual = quantum_bra_action(expr, rules, relations, basis_cache)
        dual === nothing || return dual
    end
    arguments = expr.arguments
    positions = rightmost ? reverse(eachindex(arguments)) : eachindex(arguments)
    for index in positions
        result = quantum_rule_step(arguments[index], rules, relations; rightmost, basis_cache)
        result === nothing && continue
        candidate = quantum_rebuild(expr.method, Base.setindex(arguments, result, index))
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    return nothing
end

function quantum_bra_action(expr, rules, relations, basis_cache=nothing)
    expr.method === (*) && !isempty(rules) || return nothing
    terms = expr.arguments
    for start in 1:length(terms)-1
        bra = terms[start]
        bra.method === adjoint || continue
        state = quantum_endpoint_data(only(bra.arguments))
        isempty(state.inputs) && !isempty(state.outputs) || continue
        for stop in start+1:length(terms)
            terms[stop].method === adjoint || break
            adjoints = (only(term.arguments) for term in Iterators.reverse(terms[start:stop]))
            ket = foldl(*, adjoints)
            full_quantum_operator_domain(ket) || break
            reduced = nothing
            for rule in rules
                reduced = quantum_rule_candidate(ket, rule, relations, basis_cache)
                reduced === nothing || break
            end
            reduced === nothing && (reduced = quantum_span_step(ket, rules, relations, true, basis_cache))
            reduced === nothing && continue
            candidate = foldl(*, (terms[1:start-1]..., adjoint(reduced), terms[stop+1:end]...))
            checked_quantum_replacement(expr, candidate, relations) && return candidate
        end
    end
    return nothing
end
