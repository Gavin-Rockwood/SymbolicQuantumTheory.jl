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

const QUANTUM_REWRITE_PROPERTIES = (Normalized(), Unitary(), OrthogonalProjection())

function quantum_rewrite_guarantees(before, after, relations)
    return filter(unique_declarations((QUANTUM_REWRITE_PROPERTIES...,
                                       (entry.property for entry in relations.assumptions)...))) do property
        satisfies(before, property, relations) && !satisfies(after, property, relations)
    end
end

function guarded_joint_rewrite(expr)
    expr.method === adjoint && return true
    if expr.method === identity
        value = only(expr.arguments)
        return value isa Map && has_restricted_domain(value)
    end
    return any(guarded_joint_rewrite, expr.arguments)
end

function accepted_replacement(before::CanonicalExpr, after::CanonicalExpr, relations, transfer)
    try
        same_joint_endpoints(before, after) || return false
        pending = joint_domain_conditions(before, relations)
        declaration_set(pending) == declaration_set(joint_domain_conditions(after, relations)) ||
            return false
        may_transfer = transfer && isempty(pending)
        if !requires_joint_path(before) && !requires_joint_path(after)
            original = interpret_canonical(before, relations)
            replacement = interpret_canonical(after, relations)
            if !may_transfer
                checked_quantum_values(original, replacement, relations) || return false
            elseif original.value isa Map && replacement.value isa Map
                valid_replacement(original.value, replacement.value, relations) || return false
            end
        elseif guarded_joint_rewrite(before) || guarded_joint_rewrite(after)
            # Physical role paths describe the ambient systems. Restricted
            # operators and adjoints also need matching actual domains.
            original = generate_map(before, relations)
            replacement = generate_map(after, relations)
            accepted_replacement(original, replacement, relations, may_transfer) || return false
        end
        return may_transfer || isempty(quantum_rewrite_guarantees(before, after, relations))
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return false
    end
end

function transfer_facts(before::CanonicalExpr, after::CanonicalExpr, relations::Relations)
    isempty(joint_domain_conditions(before, relations)) || return relations
    if !requires_joint_path(before) && !requires_joint_path(after)
        original = interpret_canonical(before, relations).value
        replacement = interpret_canonical(after, relations).value
        relations = transfer_facts(original, replacement, relations)
    elseif guarded_joint_rewrite(before) || guarded_joint_rewrite(after)
        original = generate_map(before, relations)
        replacement = generate_map(after, relations)
        relations = transfer_facts(original, replacement, relations)
    end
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
