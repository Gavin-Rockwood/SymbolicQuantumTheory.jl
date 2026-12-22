# The indexed rule belongs to the binding that declares this ladder family.
# Its two orientations are matched before reducing either operator word.
struct IndexedModeRelation
    reference::OperatorFamilyReference
    anticommuting::Bool
    formal::Bool
end

mode_indexed_relations(::Val{:boson}, ladder) = (IndexedModeRelation(ladder.reference, false, true),)
mode_indexed_relations(::Val{:fermion}, ladder) = (IndexedModeRelation(ladder.reference, true, true),)

checked_commutator(rule::IndexedModeRelation) = rule
prepare_fixed_quantum_rule(rule::IndexedModeRelation, kind, space; retain=true) =
    (retain ? rule : nothing, nothing)

function mode_ladder_label(term, rule::IndexedModeRelation, algebra)
    adjointed = term.method === adjoint
    label = operator_family_atom(term, adjointed)
    label === nothing && return nothing
    isequal(label.reference, rule.reference) || return nothing
    operand = adjointed ? only(term.arguments) : term
    families = get(getfield(algebra, :_members), :operator_families, (;))
    family = get(families, label.reference.name, nothing)
    family !== nothing && isequal(family.reference, label.reference) &&
        isequal(only(operand.arguments).space, family.operators) || return nothing
    return (only(operator_family_indices(label)), adjointed)
end

quantum_rule_width(rule::IndexedModeRelation, method) =
    method === (+) || (rule.anticommuting && method in ((^), (*))) ? 2 : 0

function indexed_mode_binding(value, rule)
    systems = canonical_expression_systems(value)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(value.algebra, only(systems))
    algebra === nothing && return nothing
    any(r -> r isa IndexedModeRelation && r.anticommuting == rule.anticommuting &&
             isequal(r.reference, rule.reference), prepared_quantum_rules(algebra).commutators) ||
        return nothing
    return algebra
end

function mode_relation_result(value, scalar, relations)
    boundaries = quantum_endpoint_data(value).inputs
    is_additive_zero(scalar) && return operator_function_zero(boundaries, value.algebra)
    unit = operator_function_identity(boundaries, value.algebra)
    is_scalar_unit(scalar) && return unit
    return retain_joint_scope(weighted_quantum_word(scalar, (unit,)), value.algebra)
end

function mode_bracket_value(value, rule, algebra, relations)
    length(value.arguments) == 2 || return nothing
    forward, reversed = value.arguments
    if !rule.anticommuting
        reversed.method === (-) || return nothing
        reversed = only(reversed.arguments)
    end
    forward.method === (*) && reversed.method === (*) && length(forward.arguments) == 2 &&
        same_rewrite_order(forward.arguments, reverse(reversed.arguments)) || return nothing

    left, right = map(term -> mode_ladder_label(term, rule, algebra), forward.arguments)
    (left === nothing || right === nothing) && return nothing
    i, left_adjointed = left
    j, right_adjointed = right
    left_adjointed == right_adjointed && return 0
    weight = delta(i, j)
    weight isa Point && (weight = simplify_scalar_point(delta, weight, relations, 0))
    return left_adjointed && !rule.anticommuting ? negate_quantum_scalar(weight, relations) : weight
end

function mode_square_value(value, rule, algebra, relations)
    if value.method === (^)
        base, exponent = value.arguments
        exponent.method === identity || return nothing
        degree = only(exponent.arguments)
        degree isa Integer && degree >= 2 || return nothing
    else
        length(value.arguments) == 2 || return nothing
        base, right = value.arguments
        same_rewrite_order(base, right) || return nothing
    end
    return mode_ladder_label(base, rule, algebra) === nothing ? nothing : 0
end

function quantum_rule_candidate(value, rule::IndexedModeRelation, relations)
    quantum_rule_width(rule, value.method) == 0 && return nothing
    algebra = indexed_mode_binding(value, rule)
    algebra === nothing && return nothing
    scalar = value.method === (+) ? mode_bracket_value(value, rule, algebra, relations) :
             mode_square_value(value, rule, algebra, relations)
    return scalar === nothing ? nothing : mode_relation_result(value, scalar, relations)
end

transition_candidate(value, rule::IndexedModeRelation, relations) =
    quantum_rule_candidate(value, rule, relations)

function canonical_summary_rule(rule::IndexedModeRelation, category, latex)
    a = canonical_pattern_preview(OperatorFamilyPattern(rule.reference.name, (:i,)), latex)
    dual = canonical_pattern_preview(OperatorFamilyPattern(rule.reference.name, (:j,), true), latex)
    return if rule.anticommuting
        latex ? raw"\{" * a * "," * dual * raw"\}=\delta_{ij} I" : "{$a, $dual} = δ(i, j) I"
    else
        latex ? "[" * a * "," * dual * raw"]=\delta_{ij} I" : "[$a, $dual] = δ(i, j) I"
    end
end

# Ordering larger operator products needs a separate indexed exchange step.
exchange_law(forward, swapped, rule::IndexedModeRelation, prepared, expected, scope, relations) = nothing
