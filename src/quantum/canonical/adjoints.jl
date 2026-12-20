function canonical_adjoint(map::Map, relations)
    role = canonical_role(map.space)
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
    role = canonical_role(map.space)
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
