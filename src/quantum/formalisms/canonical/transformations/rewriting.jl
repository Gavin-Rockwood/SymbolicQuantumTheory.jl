function expression_operands(expr::CanonicalExpr)
    expr.method === identity && !(only(expr.arguments) isa Point) && return ()
    return expr.arguments
end

rewrite_child(parent::CanonicalExpr, child::CanonicalExpr) =
    retain_joint_scope(child, parent.algebra)

rebuild_expression(expr::CanonicalExpr, arguments::Tuple, ::Relations) =
    retain_joint_scope(quantum_rebuild(expr.method, arguments), expr.algebra)

# Joint equality can group independent words; a rewrite matches written operands.
same_rewrite_order(left, right) = isequal(left, right)

function same_rewrite_order(left::CanonicalExpr, right::CanonicalExpr)
    left.method === right.method || return false
    return same_rewrite_order(left.arguments, right.arguments)
end

function same_rewrite_order(left::Tuple, right::Tuple)
    length(left) == length(right) || return false
    return all(same_rewrite_order(a, b) for (a, b) in zip(left, right))
end

quantum_rewrite_scope(scope, value) = true
function quantum_rewrite_scope(scope, value::CanonicalExpr)
    return all(quantum_bindings(value.algebra)) do binding
        any(local_binding -> same_quantum_binding(local_binding, binding), quantum_bindings(scope))
    end
end

quantum_rewrite_scope(scope, entry::Assumption) =
    quantum_rewrite_scope(scope, entry.subject) &&
    all(parameter -> quantum_rewrite_scope(scope, parameter), entry.property.parameters)
quantum_rewrite_scope(scope, entry::Equation) =
    quantum_rewrite_scope(scope, entry.left) && quantum_rewrite_scope(scope, entry.right)
quantum_rewrite_scope(scope, rule::RewriteRule) =
    quantum_rewrite_scope(scope, rule.from) && quantum_rewrite_scope(scope, rule.to) &&
    all(premise -> quantum_rewrite_scope(scope, premise), rule.premises)

function quantum_rewrite_relations(expr, relations)
    compatible(entry) = quantum_rewrite_scope(expr.algebra, entry)
    return Relations(assumptions=filter(compatible, relations.assumptions),
                     equations=filter(compatible, relations.equations),
                     rules=filter(compatible, relations.rules))
end

function rewrite_once(value::CanonicalExpr, rule::RewriteRule, relations::Relations=Relations())
    quantum_rewrite_scope(value.algebra, rule) || return value, relations
    scope = quantum_rewrite_relations(value, relations)
    all(premise -> condition_status(premise, scope) === Established, rule.premises) ||
        return value, relations
    changed, _ = rewrite_step(value, rule.from, rule.to, scope, false)
    return changed, relations
end

function substitute(value::CanonicalExpr, from, to, relations::Relations=Relations())
    quantum_rewrite_scope(value.algebra, from) && quantum_rewrite_scope(value.algebra, to) ||
        return value, relations
    scope = quantum_rewrite_relations(value, relations)
    any(scope.equations) do entry
        (same_rewrite_order(entry.left, from) && same_rewrite_order(entry.right, to)) ||
        (same_rewrite_order(entry.left, to) && same_rewrite_order(entry.right, from))
    end || return value, relations
    changed, extended = rewrite_step(value, from, to, scope, true)
    return changed, extended === scope ? relations : union(relations, extended)
end

const QUANTUM_REWRITE_PROPERTIES = (Normalized(), Unitary(), OrthogonalProjection(), Injective())

function realized_quantum_form(value::Map)
    method = value.method
    arguments = value.arguments
    if method === (∘) && length(arguments) == 2 && all(arg -> arg isa Map, arguments)
        factors = composition_factors(value)
        isempty(factors) || return quantum_rebuild(*, map(realized_quantum_form, factors))
    elseif ((method === (+) && length(arguments) == 2) ||
            (method === (-) && length(arguments) == 1)) && all(arg -> arg isa Map, arguments)
        return quantum_rebuild(method, map(realized_quantum_form, arguments))
    elseif method === (*) && length(arguments) in (2, 3)
        coefficient, operand, field = scale_components(value)
        if coefficient isa ScalarValue && operand isa Map && isequal(field, ComplexField())
            return quantum_rebuild(*, (CanonicalExpr(coefficient), realized_quantum_form(operand)))
        end
    elseif method === adjoint && length(arguments) in (1, 3) && first(arguments) isa Map
        operand = first(arguments)
        role = canonical_role(operand)
        if role isa Union{KetRole,BraRole,OperatorRole}
            unit = pairing_data(ComplexField())
            source = role isa KetRole ? unit : role.pairing
            target = role isa BraRole ? unit : role.pairing
            if isequal(adjoint_pairings(value), (source, target))
                return lazy_quantum_adjoint(realized_quantum_form(operand))
            end
        end
    end
    return CanonicalExpr(value)
end

function matches_realized_quantum_subject(expr, value, relations)
    value isa Map || return false
    # An undecorated composition can be the realization of a functional
    # whose continuity is established only by this assumption.
    (canonical_role(value) !== nothing || value.method === (∘)) || return false
    leaf = quantum_leaf(expr)
    leaf === nothing || return isequal(leaf, value)
    space = quantum_path_space(expr, relations; check_continuity=false)
    space === nothing && return false
    same_endpoints(space, value.space) || return false
    candidate = realized_quantum_form(value)
    same_joint_endpoints(expr, candidate) || return false
    same_rewrite_order(expr, candidate) && return true
    # Core composition historically moves scalar weights to the front.
    expr.method === (*) && candidate.method === (*) && quantum_linear_path(expr, relations) ||
        return false
    a, left = ordered_weight_and_word(expr, relations)
    b, right = ordered_weight_and_word(candidate, relations)
    return isequal(a, b) && same_rewrite_order(Tuple(left), Tuple(right)) &&
           declaration_set(joint_domain_conditions(expr, relations)) ==
               declaration_set(joint_domain_conditions(candidate, relations))
end

function assumes_quantum_expression(expr, property, relations)
    assumes(relations, expr, property) && return true
    return any(relations.assumptions) do entry
        isequal(entry.property, property) && matches_realized_quantum_subject(expr, entry.subject, relations)
    end
end

function quantum_rewrite_property(expr, property, relations)
    assumes_quantum_expression(expr, property, relations) && return true
    quantum_structural_property(expr, property, relations) && return true
    if isequal(property, Unitary()) && expr.method in ((-), (*), adjoint)
        return quantum_unitary_product(expr, relations)
    elseif isequal(property, OrthogonalProjection()) && expr.method === (+)
        return orthonormal_dyad_sum(expr)
    end
    return false
end

function quantum_rewrite_guarantees(before, after, relations)
    value = before.method === identity ? only(before.arguments) : nothing
    properties = value isa CanonicalLeaf ? value.properties : declared_properties(value)
    return filter(unique_declarations((QUANTUM_REWRITE_PROPERTIES..., properties...,
                                       (entry.property for entry in relations.assumptions)...))) do property
        quantum_rewrite_property(before, property, relations) &&
            !quantum_rewrite_property(after, property, relations)
    end
end

function restricted_rewrite_paths!(paths, expr)
    if expr.method === identity
        value = only(expr.arguments)
        if value isa CanonicalLeaf && has_restricted_domain(value)
            push!(paths, (domain(value), codomain(value)))
        end
    else
        foreach(term -> restricted_rewrite_paths!(paths, term), expr.arguments)
    end
    return paths
end

function matching_rewrite_paths(before, after, relations)
    same_joint_endpoints(before, after) || return false
    quantum_linear_path(before, relations) && !quantum_linear_path(after, relations) && return false
    if full_quantum_operator_domain(before) && full_quantum_operator_domain(after)
        return true
    end
    original = quantum_path_space(before, relations)
    replacement = quantum_path_space(after, relations)
    if original !== nothing && replacement !== nothing
        return same_endpoints(original, replacement)
    end
    return isequal(restricted_rewrite_paths!(Tuple[], before), restricted_rewrite_paths!(Tuple[], after))
end

function accepted_replacement(before::CanonicalExpr, after::CanonicalExpr, relations, transfer)
    try
        matching_rewrite_paths(before, after, relations) || return false
        pending = joint_domain_conditions(before, relations)
        declaration_set(pending) == declaration_set(joint_domain_conditions(after, relations)) ||
            return false
        return (transfer && isempty(pending)) || isempty(quantum_rewrite_guarantees(before, after, relations))
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return false
    end
end

function transfer_facts(before::CanonicalExpr, after::CanonicalExpr, relations::Relations)
    isempty(joint_domain_conditions(before, relations)) || return relations
    lost = quantum_rewrite_guarantees(before, after, relations)
    return isempty(lost) ? relations : extend(relations, map(property -> Assumption(after, property), lost)...)
end

function rewrite_at_root(value::CanonicalExpr, from, to, relations, transfer)
    from isa Union{CanonicalExpr,ScalarValue} && to isa Union{CanonicalExpr,ScalarValue} ||
        return value, relations
    same_rewrite_order(value, as_quantum_expression(from)) || return value, relations
    replacement = try
        rhs = if requires_joint_path(value) || (to isa CanonicalExpr && requires_joint_path(to))
            as_quantum_expression(to)
        else
            typed_quantum_rhs(value, to, relations)
        end
        retain_joint_scope(rhs, value.algebra)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return value, relations
    end
    isequal(value, replacement) && return value, relations
    accepted_replacement(value, replacement, relations, transfer) || return value, relations
    return replacement, transfer ? transfer_facts(value, replacement, relations) : relations
end

function rewrite_within_operation(value::CanonicalExpr, from, to, relations, transfer)
    method = value.method
    method in ((+), (*)) && from isa CanonicalExpr && from.method === method ||
        return value, relations
    arguments = value.arguments
    width = length(from.arguments)
    1 < width < length(arguments) || return value, relations
    for start in 1:(length(arguments) - width + 1)
        stop = start + width - 1
        segment = arguments[start:stop]
        same_rewrite_order(segment, from.arguments) || continue
        matched = CanonicalExpr(method, segment, value.algebra)
        replacement, scope = rewrite_at_root(matched, from, to, relations, transfer)
        replacement === matched && continue
        operands = (arguments[1:start-1]..., replacement, arguments[stop+1:end]...)
        result = rebuild_rewrite(value, operands, scope, transfer)
        result === nothing || return result
    end
    return value, relations
end
