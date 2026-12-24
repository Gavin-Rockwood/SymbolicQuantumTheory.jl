function adjoint_literal_scalar(expr::CanonicalExpr)
    if expr.method === adjoint || expr.method === (-)
        return adjoint_literal_scalar(only(expr.arguments))
    end
    expr.method === identity || return false
    return conjugatable_scalar(only(expr.arguments))
end

# Reversing a product or removing a double adjoint can change the domain
# for restricted maps. Only propagate through standard full-space syntax.
function structural_adjoint_path(expr::CanonicalExpr)
    method = expr.method
    is_held_binding(method) && return structural_adjoint_path(only(expr.arguments).body)
    if method === identity
        value = only(expr.arguments)
        if value isa CanonicalLeaf
            role = canonical_role(value)
            return role isa Union{KetRole,BraRole,OperatorRole} &&
                   value.method in (identity, identitymap, zero) && !has_restricted_domain(value)
        end
        return adjoint_literal_scalar(expr)
    end
    (method in ((+), (*), (-), adjoint) || is_taylor_operator_function(method)) || return false
    return all(arg -> arg isa CanonicalExpr && structural_adjoint_path(arg), expr.arguments)
end

function rebuild_structural_adjoint(method, arguments, scope)
    if method in ((+), (*)) && any(arg -> arg.method === method, arguments)
        arguments = Tuple(Iterators.flatten(
            arg.method === method ? arg.arguments : (arg,) for arg in arguments))
    end
    return CanonicalExpr(method, arguments, scope)
end

function structural_adjoint(expr::CanonicalExpr)
    declared = quantum_adjoint_partner(expr)
    declared === nothing || return declared
    method = expr.method
    if is_held_binding(method)
        body = only(expr.arguments).body
        return adjoint_bound_expression(expr, method === propagator ? body : structural_adjoint(body))
    end
    if method === identity
        value = only(expr.arguments)
        if conjugatable_scalar(value)
            return CanonicalExpr(identity, (conjugated_scalar(value),), expr.algebra)
        end
        return CanonicalExpr(adjoint, (expr,), expr.algebra)
    elseif method === adjoint
        return retain_joint_scope(only(expr.arguments), expr.algebra)
    elseif method === (*)
        factors = expr.arguments
        scalar = map(adjoint_literal_scalar, factors)
        all(!, scalar) &&
            return rebuild_structural_adjoint(*, map(structural_adjoint, reverse(factors)), expr.algebra)
        non_scalars = reverse(filter(!adjoint_literal_scalar, factors))
        index = 0
        ordered = map(factors, scalar) do factor, is_scalar
            is_scalar && return structural_adjoint(factor)
            index += 1
            return structural_adjoint(non_scalars[index])
        end
        return rebuild_structural_adjoint(*, ordered, expr.algebra)
    end
    return rebuild_structural_adjoint(method, map(structural_adjoint, expr.arguments), expr.algebra)
end

function auto_quantum_adjoint(expr::CanonicalExpr)
    if is_held_binding(expr.method)
        body = only(expr.arguments).body
        return adjoint_bound_expression(expr, expr.method === propagator ? body : adjoint(body))
    end
    structural_adjoint_path(expr) && return structural_adjoint(expr)
    return lazy_quantum_adjoint(expr)
end

function canonical_adjoint(map::Map, relations)
    role = canonical_role(map)
    if role isa KetRole
        adj = adjoint(map, pairing_data(ComplexField()), role.pairing; relations)
        return canonical_map(adj, Bras(role.system; pairing=role.pairing, relations))
    elseif role isa BraRole
        adj = adjoint(map, role.pairing, pairing_data(ComplexField()); relations)
        return canonical_map(adj, Kets(role.system; pairing=role.pairing, relations))
    elseif role isa Union{OperatorRole,RestrictedOperatorRole}
        adj = adjoint(map, role.pairing, role.pairing; relations)
        if isequal(domain(adj), role.system) && isequal(codomain(adj), role.system)
            return canonical_map(adj, Operators(role.system; pairing=role.pairing, relations))
        end
        return canonical_map(adj, Space(adj.space, RestrictedOperatorRole(role.system, role.pairing)))
    end
    return adjoint(map; relations)
end

function evaluation_reduction(::typeof(adjoint), map::Map, point, relations)
    role = canonical_role(map)
    if role isa BraRole
        ket_map = first(map.arguments)
        vector = evaluate(ket_map, 1, relations)
        return evaluate(inner_product(role.system, role.pairing), (vector, point), relations)
    elseif role isa KetRole
        original = first(map.arguments)
        original_role = canonical_role(original.space)
        if original_role isa BraRole
            if original.method === adjoint
                ket_map = first(original.arguments)
                return evaluate(ket_map, point, relations)
            end
            vector = evaluate(inverse_riesz(role.system, role.pairing; relations), original, relations)
            return evaluate(scalar_multiplication(role.system, role.pairing), (point, vector), relations)
        end
    elseif role isa OperatorRole
        original = first(map.arguments)
        if is_identity_chain(original)
            return point
        elseif permitted(original, SelfAdjoint(role.pairing), relations)
            return evaluate(original, point, relations)
        end
    end
    return nothing
end

function lift_ket(ket_map::Map, target::AbstractSpace, relations)
    space = Hom(ComplexField(), ComplexField(), target)
    value = Map(lift_ket, (ket_map, target), space, default_signature(space), ())
    domain_conditions(value, relations)
    return value
end

function operation_requirements(::typeof(lift_ket), arguments::Tuple)
    ket_map, target = arguments
    return (Assumption(evaluate_canonical_map(ket_map, 1, Relations()), Membership(target)),)
end

function evaluation_reduction(::typeof(lift_ket), map::Map, scalar, relations)
    ket_map, target = map.arguments
    value = evaluate_canonical_map(ket_map, scalar, relations)
    belongs(value, target, relations) && return value
    unit = evaluate_canonical_map(ket_map, 1, relations)
    restricted_unit = Point(restricted_vector, (unit, target), target, ())
    return evaluate(scalar_multiplication(target), (scalar, restricted_unit), relations)
end

function restricted_vector end

function operation_requirements(::typeof(restricted_vector), arguments::Tuple)
    vector, target = arguments
    return (Assumption(vector, Membership(target)),)
end
