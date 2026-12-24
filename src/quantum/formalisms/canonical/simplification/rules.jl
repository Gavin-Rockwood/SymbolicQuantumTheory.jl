function checked_quantum_replacement(before, after, relations)
    isequal(before, after) && return false
    return accepted_replacement(before, after, relations, false)
end

# Only prepared declarations compare already interpreted core values.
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
        if value isa CanonicalLeaf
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

function checked_quantum_rule_rhs(value, _, rhs, relations)
    try
        replacement = typed_quantum_rhs(value, rhs, relations)
        return checked_quantum_replacement(value, replacement, relations) ? replacement : nothing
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
    length(canonical_expression_systems(value)) == length(canonical_expression_systems(rule.lhs)) &&
        isequal(value, rule.lhs) || return nothing
    all(condition -> condition_status(condition, relations) === Established, rule.premises) || return nothing
    if rule.formal
        same_quantum_rule_form(value, rule.lhs) && same_joint_endpoints(value, rule.rhs) &&
            declaration_set(formal_operator_conditions(value, relations)) ==
                declaration_set(formal_operator_conditions(rule.rhs, relations)) || return nothing
        return retain_joint_scope(rule.rhs, value.algebra)
    end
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

quantum_rule_width(rule::ParametricQuantumProduct, method) = method === (*) ? length(rule.patterns) : 0
quantum_rule_width(::BoundParametricBasisAction, method) = method === (*) ? 2 : 0

quantum_rule_width(rule::PreparedQuantumRule, method) = rule.lhs.method === method ? rule.width : 0

function quantum_rule_width(rule::BasisActionRule, method)
    method === (*) || return 0
    operator = rule.operator
    return operator !== nothing && operator.method === (*) ? length(operator.arguments) + 1 : 2
end

quantum_span_matches(rule, arguments) = true
function quantum_span_matches(rule::PreparedQuantumRule, arguments)
    return all(zip(rule.lhs.arguments, arguments)) do (expected, actual)
        length(canonical_expression_systems(expected)) == length(canonical_expression_systems(actual)) &&
            isequal(expected, actual)
    end
end

function quantum_span_step(expr, rules, relations, rightmost, basis_cache=nothing;
                           check=checked_quantum_replacement, positions=nothing)
    method = expr.method
    method in ((+), (*)) || return nothing
    arguments = expr.arguments
    if positions === nothing
        positions = rightmost ? reverse(eachindex(arguments)) : eachindex(arguments)
    end
    for start in positions, rule in rules
        width = quantum_rule_width(rule, method)
        stop = start + width - 1
        1 < width < length(arguments) && stop <= length(arguments) || continue
        segment = arguments[start:stop]
        quantum_span_matches(rule, segment) || continue
        lhs = CanonicalExpr(method, segment, expr.algebra)
        replacement = quantum_rule_candidate(lhs, rule, relations, basis_cache)
        replacement === nothing && continue
        operands = (arguments[1:start-1]..., replacement, arguments[stop+1:end]...)
        candidate = quantum_rebuild(method, operands)
        if rule isa ParametricQuantumProduct && same_joint_endpoints(expr, candidate) &&
           full_quantum_operator_domain(expr) && full_quantum_operator_domain(candidate) &&
           symbolic_basis_result_domain(expr, relations) && symbolic_basis_result_domain(candidate, relations)
            return candidate
        end
        check(expr, candidate, relations) && return candidate
    end
    return nothing
end

function quantum_rule_at_node(expr, rules, relations; rightmost=false, basis_cache=nothing,
                              check=checked_quantum_replacement, dual=check === checked_quantum_replacement)
    isempty(rules) && return nothing
    for rule in rules
        replacement = quantum_rule_candidate(expr, rule, relations, basis_cache)
        replacement === nothing || return replacement
    end
    expr.method === identity && return nothing
    span = quantum_span_step(expr, rules, relations, rightmost, basis_cache; check)
    span === nothing || return span
    if rightmost && dual
        bra = quantum_bra_action(expr, rules, relations, basis_cache)
        bra === nothing || return bra
    end
    return nothing
end

function quantum_bra_action(expr, rules, relations, basis_cache=nothing)
    expr.method === (*) && !isempty(rules) || return nothing
    terms = expr.arguments
    for start in 1:length(terms)-1
        bra = terms[start]
        bra.method === adjoint || continue
        ket = only(bra.arguments)
        state = quantum_endpoint_data(ket)
        isempty(state.inputs) && !isempty(state.outputs) || continue
        for stop in start+1:length(terms)
            term = terms[stop]
            dual = term.method === adjoint ? only(term.arguments) : formal_adjoint(term, term.algebra)
            dual === nothing && break
            ket = flat_quantum(*, dual, ket)
            full_quantum_operator_domain(ket) || break
            reduced = nothing
            for rule in rules
                reduced = quantum_rule_candidate(ket, rule, relations, basis_cache)
                reduced === nothing || break
            end
            reduced === nothing && (reduced = quantum_span_step(ket, rules, relations, true, basis_cache))
            reduced === nothing && continue
            candidate = quantum_rebuild(*, (terms[1:start-1]..., lazy_quantum_adjoint(reduced), terms[stop+1:end]...))
            checked_quantum_replacement(expr, candidate, relations) && return candidate
        end
    end
    return nothing
end

function quantum_rule_candidate(value, rule::ParametricQuantumProduct, relations)
    value.method === (*) || return nothing
    bindings = bind_operator_patterns(rule.patterns, value.arguments, value.algebra, relations)
    bindings === nothing && return nothing
    symbolic_basis_result_domain(value, relations) || return nothing
    return parameterized_rule_rhs(value, rule.build(bindings), relations)
end

quantum_rule_candidate(value, action::BoundParametricBasisAction, relations) =
    quantum_rule_candidate(value, action, relations, nothing)

function quantum_rule_width(rule::IndexedQuantumRelation, method)
    if rule.kind === :product
        return method === (*) ? length(rule.patterns) : 0
    end
    return method === (+) ? 2 : 0
end

function quantum_rule_candidate(value, rule::IndexedQuantumRelation, relations)
    quantum_rule_width(rule, value.method) == length(value.arguments) || return nothing
    algebra = indexed_relation_algebra(value, rule, value.algebra)
    algebra === nothing && return nothing
    if rule.kind === :product
        bindings = bind_operator_patterns(rule.patterns, value.arguments, algebra, relations)
        bindings === nothing && return nothing
        indexed_relation_guard(rule.guard, bindings, relations) || return nothing
        indexed_relation_denominators(rule.denominators, bindings, relations) || return nothing
        indexed_relation_domain(value, relations; formal=true) || return nothing
        result = indexed_relation_build(rule, bindings)
        result === nothing && return nothing
        return indexed_relation_rhs(value, result, relations)
    end

    first_word, second_word = value.arguments
    if rule.kind !== :anticommutator
        if second_word.method === (-)
            second_word = only(second_word.arguments)
        elseif first_word.method === (-)
            first_word, second_word = second_word, only(first_word.arguments)
        else
            return nothing
        end
    end
    for reverse_order in (false, true)
        head, tail = reverse_order ? (second_word, first_word) : (first_word, second_word)
        bindings = indexed_relation_bindings(rule, head, tail, algebra, relations)
        bindings === nothing && continue
        indexed_relation_guard(rule.guard, bindings, relations) || continue
        indexed_relation_denominators(rule.denominators, bindings, relations) || continue
        indexed_relation_domain(value, relations; formal=true) || return nothing
        result = rule.kind === :equality ? 0 : indexed_relation_build(rule, bindings)
        result === nothing && continue
        if reverse_order && rule.kind === :commutator
            result = -1 * as_quantum_expression(result)
        end
        return indexed_relation_rhs(value, result, relations)
    end
    return nothing
end
