# An exchange law has exactly two written words with opposite orientations.
function exchange_orientation(lhs, forward, swapped)
    lhs isa CanonicalExpr && lhs.method === (+) && length(lhs.arguments) == 2 ||
        return nothing
    first_word, second_word = lhs.arguments
    first_word isa CanonicalExpr && second_word isa CanonicalExpr || return nothing
    difference = second_word.method === (-) && length(second_word.arguments) == 1
    difference && (second_word = only(second_word.arguments))
    if same_rewrite_order(first_word, forward) && same_rewrite_order(second_word, swapped)
        return (difference, false)
    elseif same_rewrite_order(first_word, swapped) && same_rewrite_order(second_word, forward)
        return (difference, true)
    end
    return nothing
end

function exchange_identity_coefficient(correction)
    correction.method === (*) && length(correction.arguments) == 2 || return correction
    coefficient, identity_operator = correction.arguments
    coefficient.method === identity && is_scalar_unit(only(coefficient.arguments)) &&
        quantum_identity_operand(identity_operator) && return identity_operator
    return correction
end

function exchange_law(forward, swapped, rule, prepared, expected, scope, relations)
    rule isa ParametricQuantumProduct && return nothing
    lhs, rhs, premises = quantum_rule_parts(rule)
    orientation = exchange_orientation(lhs, forward, swapped)
    orientation === nothing && return nothing
    difference, reversed = orientation
    expected === nothing || difference == expected || return nothing
    if !quantum_rewrite_scope(scope, lhs) || !quantum_rewrite_scope(scope, rhs) ||
       !all(premise -> quantum_rewrite_scope(scope, premise), premises)
        return (; replacement=nothing, rule, premises, reason=:scope)
    end

    head, tail = reversed ? (swapped, forward) : (forward, swapped)
    matched = difference ? head - tail : head + tail
    correction = try
        quantum_rule_candidate(matched, prepared, relations)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return (; replacement=nothing, rule, premises, reason=:guard)
    end
    correction === nothing && return (; replacement=nothing, rule, premises, reason=:guard)

    ordered = difference ? swapped : -swapped
    if correction.method === identity && is_additive_zero(only(correction.arguments))
        return (; replacement=ordered, rule, premises, reason=:exchanged)
    end
    correction = exchange_identity_coefficient(correction)
    replacement = difference && reversed ? ordered - correction : ordered + correction
    if prepared isa PreparedQuantumRule && prepared.formal && quantum_identity_operand(correction)
        constant = (sign=reversed ? -1 : 1, identity=correction)
        return (; replacement, rule, premises, reason=:exchanged, constant)
    end
    return (; replacement, rule, premises, reason=:exchanged)
end

function exchange_law(forward, swapped, rule::IndexedQuantumRelation, prepared, expected, scope, relations)
    rule.kind in (:commutator, :anticommutator, :equality) || return nothing
    width = rule.kind === :equality ? 2 : 1
    all(word -> length(word) == width, rule.patterns) || return nothing
    algebra = indexed_relation_algebra(forward, rule, scope)
    algebra === nothing && return nothing
    applicable = false
    for reversed in (false, true)
        head, tail = reversed ? (swapped, forward) : (forward, swapped)
        bindings = indexed_relation_bindings(rule, head, tail, algebra, relations)
        bindings === nothing && continue
        applicable = true
        indexed_relation_guard(rule.guard, bindings, relations) || continue
        indexed_relation_denominators(rule.denominators, bindings, relations) || continue
        indexed_relation_domain(forward, relations) || continue
        if rule.kind === :equality
            return (; replacement=swapped, rule, premises=(), reason=:exchanged)
        end
        result = indexed_relation_build(rule, bindings)
        result === nothing && continue
        correction = indexed_relation_rhs(forward, result, relations)
        correction === nothing && continue
        ordered = rule.kind === :anticommutator ? -swapped : swapped
        replacement = if quantum_zero_syntax(correction)
            ordered
        elseif reversed && rule.kind === :commutator
            ordered - correction
        else
            ordered + correction
        end
        return (; replacement, rule, premises=(), reason=:exchanged)
    end
    return applicable ? (; replacement=nothing, rule, premises=(), reason=:guard) : nothing
end

function operator_exchange(left::CanonicalExpr, right::CanonicalExpr, scope, relations::Relations)
    forward, swapped = left * right, right * left
    left_system, right_system = only(canonical_expression_systems(left)), only(canonical_expression_systems(right))
    if !isequal(left_system, right_system)
        return (; replacement=swapped, rule=:independent_systems, premises=(), reason=:exchanged)
    end

    failure = (; replacement=nothing, rule=nothing, premises=(), reason=:unknown)
    algebra = quantum_algebra_for(scope, left_system)
    if algebra !== nothing
        prepared = prepared_quantum_rules(algebra)
        for (entries, compiled, difference) in ((algebra.commutators, prepared.commutators, true),
                                                (algebra.products, prepared.products, false))
            for (rule, lowered) in zip(entries, compiled)
                result = exchange_law(forward, swapped, rule, lowered, difference, scope, relations)
                result === nothing && continue
                result.replacement === nothing || return result
                failure = result
            end
        end
    end
    for rule in relations.rules
        result = exchange_law(forward, swapped, rule, rule, nothing, scope, relations)
        result === nothing && continue
        result.replacement === nothing || return result
        failure = result
    end
    return failure
end
