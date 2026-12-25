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
        if value isa CanonicalLeaf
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
           canonical_arguments_all(term -> total_operator_syntax(term, relations), expr.arguments)
end

# Prove full domains from leaves. An adjoint needs boundedness as well as
# totality. Bounded linear maps are closed under sums and composition.
function total_quantum_path_syntax(expr::CanonicalExpr, relations, bounded::Bool=false)
    method = expr.method
    if method === identity
        value = only(expr.arguments)
        value isa CanonicalLeaf || return contraction_number(value)
        has_restricted_domain(value) && return false
        role = if value.method === zero && total_operator_syntax(expr, relations)
            canonical_role(value.space)
        else
            contraction_atom(expr, relations)
        end
        role === nothing && return false
        isequal(role.pairing.field, ComplexField()) || return false
        return bounded ? contraction_adjoint_ready(value, role, relations) :
               contraction_hilbert(role.system, role.pairing, relations)
    elseif method === (^)
        return false
    elseif is_taylor_operator_function(method)
        return total_quantum_path_syntax(only(expr.arguments), relations, bounded)
    elseif method === adjoint
        return total_quantum_path_syntax(only(expr.arguments), relations, true)
    end
    return method in ((+), (-), (*)) &&
           canonical_arguments_all(term -> total_quantum_path_syntax(term, relations, bounded), expr.arguments)
end

function declared_formal_expansion_word(expr, scope, relations; allow_scalar_guards=false, formal=nothing)
    method = expr.method
    if method === identity
        value = only(expr.arguments)
        if value isa Number
            return (!is_concrete_scalar(value) || isfinite(value)) &&
                   belongs(value, ComplexField(), relations) &&
                   (allow_scalar_guards || isempty(domain_conditions(value, relations)))
        end
        return established_scalar_phase(value, relations) || total_operator_syntax(expr, relations)
    end
    if method === adjoint
        if any(algebra -> declared_symbolic_operator(expr, algebra), quantum_bindings(scope))
            formal === nothing || (formal[] = true)
            return true
        end
        return total_quantum_path_syntax(expr, relations, true)
    end
    (method in ((+), (*), (-)) || is_operator_function(method)) || return false
    canonical_arguments_all(term -> declared_formal_expansion_word(term, scope, relations; allow_scalar_guards, formal),
                            expr.arguments) && return true
    # A composite declaration certifies that exact word, including its
    # pairing and system, even if one of its factors has no standalone rule.
    any(algebra -> declared_symbolic_operator(expr, algebra), quantum_bindings(scope)) || return false
    formal === nothing || (formal[] = true)
    return true
end

function formal_operator_conditions(expr, relations)
    expr.method === identity && return domain_conditions(only(expr.arguments), relations)
    return Tuple(append_formal_operator_conditions!(Assumption[], expr, relations))
end

function append_formal_operator_conditions!(conditions, expr, relations)
    if expr.method === identity
        append!(conditions, domain_conditions(only(expr.arguments), relations))
    else
        arguments = expr.arguments
        for i in 1:length(arguments)
            append_formal_operator_conditions!(conditions, getfield(arguments, i), relations)
        end
    end
    return conditions
end

function formal_operator_endomorphism(expr, scope, relations)
    expr.method === identity && return false
    any(quantum_bindings(scope)) do algebra
        has_symbolic_basis_actions(algebra) ||
            any(rule -> !(rule isa IndexedQuantumRelation) && rule.formal, prepared_quantum_rules(algebra).commutators) ||
            any(term -> term.method === adjoint, getfield(algebra, :_rules).order)
    end || return false
    contains_operator_adjoint_syntax(expr) || return false
    formal = Ref(false)
    declared_formal_expansion_word(expr, scope, relations; allow_scalar_guards=true, formal) &&
        formal[] || return false
    endpoints = quantum_endpoint_data(expr)
    return !isempty(endpoints.inputs) && same_joint_boundaries(endpoints.inputs, endpoints.outputs)
end

function contains_operator_adjoint_syntax(expr)
    expr.method === identity && return false
    return (expr.method === adjoint && named_formal_operator_word(only(expr.arguments))) ||
        canonical_arguments_any(contains_operator_adjoint_syntax, expr.arguments)
end

function checked_expansion(before, after, relations)
    isequal(before, after) && return false
    if empty_quantum_relations(relations) && total_quantum_path_syntax(before, relations) &&
       total_quantum_path_syntax(after, relations)
        return same_joint_endpoints(before, after)
    end
    if empty_quantum_relations(relations) &&
       (contains_operator_function(before) || contains_symbolic_operator_adjoint(before))
        scope = before.algebra
        declared_formal_expansion_word(before, scope, relations) &&
            declared_formal_expansion_word(after, scope, relations) &&
            return same_joint_endpoints(before, after)
    end
    if formal_operator_endomorphism(before, before.algebra, relations)
        return checked_formal_operator_replacement(before, after, before.algebra, relations)
    end
    return checked_ordered_transformation(before, after, relations)
end

function checked_collection(before, after, relations)
    if empty_quantum_relations(relations) && total_operator_syntax(after, relations)
        return checked_expansion(before, after, relations)
    end
    if contains_symbolic_operator_adjoint(before) &&
       declared_formal_expansion_word(before, before.algebra, relations; allow_scalar_guards=true)
        return checked_formal_operator_replacement(before, after, before.algebra, relations)
    end
    return checked_ordered_transformation(before, after, relations)
end
