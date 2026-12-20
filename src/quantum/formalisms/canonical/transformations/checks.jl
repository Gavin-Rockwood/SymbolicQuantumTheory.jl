function checked_ordered_transformation(before, after, relations)
    if requires_joint_path(before) || requires_joint_path(after)
        cache = (; domains=Dict{JointReductionKey,Tuple}())
        return checked_joint_replacement(before, after, relations, cache)
    end
    return checked_quantum_replacement(before, after, relations)
end

function ordered_transformation(build, expr, relations, check=checked_ordered_transformation)
    try
        candidate = build()
        candidate === nothing && return expr
        check(expr, candidate, relations) || return expr
        return retain_joint_scope(candidate, expr.algebra)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return expr
    end
end

# Distributivity among total complex-linear maps needs only matching paths.
# Keep adjoints, restricted maps and other guarded atoms on the checked path.
function total_operator_syntax(expr, relations)
    if expr.method === identity
        value = only(expr.arguments)
        if value isa Map
            if value.method === zero
                role = canonical_role(value.space)
                return role isa OperatorRole && isequal(domain(value), role.system) &&
                       isequal(codomain(value), role.system) && isempty(domain_conditions(value, relations))
            end
            return contraction_atom(expr, relations) isa OperatorRole
        end
        return contraction_number(value)
    end
    return expr.method in ((+), (-), (*)) &&
           all(term -> total_operator_syntax(term, relations), expr.arguments)
end

function checked_expansion(before, after, relations)
    if empty_quantum_relations(relations) && total_operator_syntax(before, relations)
        return !isequal(before, after) && same_joint_endpoints(before, after)
    end
    return checked_ordered_transformation(before, after, relations)
end

function checked_collection(before, after, relations)
    if empty_quantum_relations(relations) && total_operator_syntax(after, relations)
        return checked_expansion(before, after, relations)
    end
    return checked_ordered_transformation(before, after, relations)
end
