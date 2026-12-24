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

function checked_joint_replacement(before, after, relations, cache; before_endpoints=nothing)
    isequal(before, after) && return false
    try
        original = before_endpoints === nothing ? quantum_endpoint_data(before) : before_endpoints
        replacement = quantum_endpoint_data(after)
        same_joint_boundaries(original.inputs, replacement.inputs) &&
            same_joint_boundaries(original.outputs, replacement.outputs) || return false
        return declaration_set(joint_domain_conditions(before, relations, cache.domains)) ==
               declaration_set(joint_domain_conditions(after, relations, cache.domains))
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return false
    end
end

function checked_symbolic_basis_replacement(before, after, relations)
    isequal(before, after) && return false
    return same_joint_endpoints(before, after) &&
           declaration_set(formal_operator_conditions(before, relations)) ==
               declaration_set(formal_operator_conditions(after, relations))
end

function checked_formal_operator_replacement(before, after, scope, relations)
    return !isequal(before, after) && same_joint_endpoints(before, after) &&
           declared_formal_expansion_word(after, scope, relations; allow_scalar_guards=true) &&
           declaration_set(formal_operator_conditions(before, relations)) ==
               declaration_set(formal_operator_conditions(after, relations))
end

function checked_ordering_exchange(before, after, relations)
    if isempty(relations.assumptions) && total_operator_syntax(before, relations) &&
       total_operator_syntax(after, relations)
        try
            return same_joint_endpoints(before, after)
        catch error
            error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
            return false
        end
    end
    if contains_operator_adjoint_syntax(before)
        formal = Ref(false)
        scope = merge_quantum_algebra(before.algebra, after.algebra)
        if declared_formal_expansion_word(before, scope, relations; allow_scalar_guards=true, formal) &&
           formal[]
            return checked_formal_operator_replacement(before, after, scope, relations)
        end
    end
    return accepted_replacement(before, after, relations, false)
end

# Each producer supplies distinct evidence. Prepared local laws prove their
# own premises. Formal basis actions certify the particular application,
# whereas formal products prove admissible syntax and guard preservation.
# Joint contractions compare boundary and domain data after validating the
# local words. Explicit rewrites can transfer facts on a total path.
