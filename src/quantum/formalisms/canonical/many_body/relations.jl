# The rule belongs to the binding that declares the local ladder.
struct IndexedModeRelation{A,T}
    reference::OperatorFamilyReference
    angle::A
    cap::Union{Nothing,Int}
    top::T
    formal::Bool
end

mode_indexed_relations(angle, cap, ladder, top) =
    (IndexedModeRelation(ladder.reference, angle, cap, top, true),)

checked_commutator(rule::IndexedModeRelation) = rule
prepare_fixed_quantum_rule(rule::IndexedModeRelation, kind, space; retain=true) =
    (retain ? rule : nothing, nothing)

function mode_ladder_label(term, rule::IndexedModeRelation, algebra)
    adjointed = term.method === adjoint
    label = operator_family_atom(term, adjointed)
    label === nothing && return nothing
    isequal(label.reference, rule.reference) || return nothing
    operand = adjointed ? only(term.arguments) : term
    family = declared_label_family(algebra, label)
    family !== nothing && isequal(only(operand.arguments).space, family.operators) || return nothing
    return (only(operator_family_indices(label)), adjointed)
end

function quantum_rule_width(rule::IndexedModeRelation, method)
    method === (+) && return 2
    rule.cap === nothing && return 0
    method === (^) && return 2
    return method === (*) && rule.cap < typemax(Int) ? max(2, rule.cap + 1) : 0
end

function indexed_mode_binding(value, rule, scope=value.algebra)
    systems = canonical_expression_systems(value)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(scope, only(systems))
    algebra === nothing && return nothing
    any(r -> r === rule, prepared_quantum_rules(algebra).commutators) || return nothing
    return algebra
end

function mode_site_guard(comparison, i, j, relations)
    guard = (; comparison, left=first, right=last, denominators=())
    return indexed_relation_guard(guard, (i, j), relations)
end

function mode_delta(i, j, relations)
    weight = delta(i, j)
    return weight isa Point ? simplify_scalar_point(delta, weight, relations, 0) : weight
end

# A swap supplies W = factor * reverse(W) + correction. A correction contains
# the signed delta and, for a finite ordinary bracket, its top-occupation term.
function mode_swap_data(rule, left, right, relations; anticommutator=false)
    i, left_dual = left
    j, right_dual = right
    mixed = left_dual != right_dual
    angle = related_quantum_scalar(rule.angle, relations)
    phase = mode_phase(angle, 1)
    local_car = rule.cap === 1 && (anticommutator || isequal(phase, -1))
    if local_car && isequal(phase, -1)
        return (-1, mixed ? mode_delta(i, j, relations) : 0, false)
    elseif is_scalar_unit(phase) && !local_car
        weight = mixed ? mode_delta(i, j, relations) : 0
        return (1, left_dual ? negate_quantum_scalar(weight, relations) : weight, rule.cap !== nothing)
    end

    difference = mode_delta(i, j, relations)
    if is_scalar_unit(difference)
        local_car && return (-1, mixed ? 1 : 0, false)
        return (1, mixed ? (left_dual ? -1 : 1) : 0, rule.cap !== nothing)
    end
    isequal(phase, -1) && (is_additive_zero(difference) || mode_site_guard(:(!=), i, j, relations)) &&
        return (-1, 0, false)
    is_scalar_unit(phase) && (is_additive_zero(difference) || mode_site_guard(:(!=), i, j, relations)) &&
        return (1, 0, false)
    direction = if mode_site_guard(:<, i, j, relations)
        1
    elseif mode_site_guard(:>, i, j, relations)
        -1
    else
        return nothing
    end
    return (mixed ? mode_phase(angle, direction) : mode_phase(angle, -direction), 0, false)
end

function mode_swap_correction(value, rule, algebra, i, weight, finite, relations)
    unit = indexed_scalar_result(value, weight, relations)
    (!finite || is_additive_zero(weight)) && return unit
    top = BoundQuantumFamily(rule.top, algebra)(i)
    cap = widen(rule.cap)
    top_weight = multiply_quantum_scalars(weight, cap + 1, relations)
    if top_weight isa Real && is_concrete_scalar(top_weight) && top_weight < 0
        return unit + weighted_quantum_word(-top_weight, (top,))
    end
    return unit - weighted_quantum_word(top_weight, (top,))
end

function mode_weighted_bracket(value, rule, algebra, relations)
    length(value.arguments) == 2 || return nothing
    a, b = value.arguments
    weight, forward = ordered_weight_and_word(a, relations)
    reversed_weight, reversed = ordered_weight_and_word(b, relations)
    length(forward) == length(reversed) == 2 &&
        same_rewrite_order(Tuple(forward), reverse(Tuple(reversed))) || return nothing
    left, right = map(term -> mode_ladder_label(term, rule, algebra), forward)
    (left === nothing || right === nothing) && return nothing
    indexed_relation_domain(value, relations; formal=true) || return nothing
    rule.cap === 0 && return indexed_scalar_result(value, 0, relations)
    # A plain commutator remains valid on one site, including at the CAR
    # endpoint, where the default swap instead uses the anticommutator.
    if isequal(weight, 1) && isequal(reversed_weight, -1) &&
       left[2] != right[2] && is_scalar_unit(mode_delta(left[1], right[1], relations))
        return mode_swap_correction(value, rule, algebra, left[1],
                                    left[2] ? -1 : 1, rule.cap !== nothing, relations)
    end
    data = mode_swap_data(rule, left, right, relations;
                          anticommutator=isequal(weight, 1) && isequal(reversed_weight, 1))
    data === nothing && return nothing
    factor, correction, finite = data
    combined = add_quantum_scalars(multiply_quantum_scalars(weight, factor, relations),
                                   reversed_weight, relations)
    is_additive_zero(combined) || return nothing
    return mode_swap_correction(value, rule, algebra, left[1],
                                multiply_quantum_scalars(weight, correction, relations), finite, relations)
end

function mode_nilpotent_word(value, rule, algebra, relations)
    if value.method === (^)
        base, exponent = value.arguments
        exponent.method === identity || return nothing
        degree = only(exponent.arguments)
        degree isa Integer && !(degree isa Bool) && degree > rule.cap || return nothing
        mode_ladder_label(base, rule, algebra) === nothing && return nothing
    else
        length(value.arguments) > rule.cap || return nothing
        base = first(value.arguments)
        label = mode_ladder_label(base, rule, algebra)
        label === nothing && return nothing
        for factor in Iterators.drop(value.arguments, 1)
            other = mode_ladder_label(factor, rule, algebra)
            (other !== nothing && label[2] == other[2] &&
             is_scalar_unit(mode_delta(label[1], other[1], relations))) || return nothing
        end
    end
    return indexed_scalar_result(value, 0, relations)
end

function quantum_rule_candidate(value, rule::IndexedModeRelation, relations)
    method = value.method
    if rule.cap === 0 && method in (identity, adjoint)
        algebra = indexed_mode_binding(value, rule)
        algebra === nothing && return nothing
        mode_ladder_label(value, rule, algebra) === nothing && return nothing
        return indexed_scalar_result(value, 0, relations)
    end
    quantum_rule_width(rule, method) == 0 && return nothing
    algebra = indexed_mode_binding(value, rule)
    algebra === nothing && return nothing
    return method === (+) ? mode_weighted_bracket(value, rule, algebra, relations) :
           mode_nilpotent_word(value, rule, algebra, relations)
end

transition_candidate(value, rule::IndexedModeRelation, relations) =
    quantum_rule_candidate(value, rule, relations)

function canonical_summary_rule(rule::IndexedModeRelation, category, latex)
    a = canonical_pattern_preview(OperatorFamilyPattern(rule.reference.name, (:i,)), latex)
    dual = canonical_pattern_preview(OperatorFamilyPattern(rule.reference.name, (:j,), true), latex)
    phase = mode_phase(rule.angle, 1)
    if rule.cap === 1 && isequal(phase, -1)
        return latex ? raw"\{" * a * "," * dual * raw"\}=\delta_{ij} I" : "{$a, $dual} = δ(i, j) I"
    elseif rule.cap === nothing && is_scalar_unit(phase)
        return latex ? "[" * a * "," * dual * raw"]=\delta_{ij} I" : "[$a, $dual] = δ(i, j) I"
    end
    angle = if latex
        sprint(io -> show_latex_atom(io, rule.angle))
    else
        sprint(show, rule.angle)
    end
    cap = rule.cap === nothing ? (latex ? raw"\infty" : "unbounded") : string(rule.cap)
    return latex ? a * dual * raw"=e^{\mathrm{i}(" * angle * raw")\operatorname{sgn}(j-i)}" *
                   dual * a * raw",\quad i\ne j,\quad K=" * cap :
                   "$a $dual = exp(im ($angle) sign(j-i)) $dual $a for distinct sites, cap $cap"
end

function exchange_law(forward, swapped, rule::IndexedModeRelation, prepared, expected, scope, relations)
    algebra = indexed_mode_binding(forward, rule, scope)
    algebra === nothing && return nothing
    left, right = map(term -> mode_ladder_label(term, rule, algebra), forward.arguments)
    (left === nothing || right === nothing) && return nothing
    indexed_relation_domain(forward, relations; formal=true) || return nothing
    data = mode_swap_data(rule, left, right, relations)
    data === nothing && return (; replacement=nothing, rule, premises=(), reason=:guard)
    factor, correction, finite = data
    ordered = weighted_quantum_word(factor, swapped.arguments)
    replacement = if is_additive_zero(correction)
        ordered
    else
        ordered + mode_swap_correction(forward, rule, algebra, left[1], correction, finite, relations)
    end
    return (; replacement, rule, premises=(), reason=:exchanged)
end
