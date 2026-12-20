# Canonical guarantees use the selected local pairings and require no tensor map.
function quantum_property(expr, property, relations)
    name = property.predicate
    if name === :trace_exists ||
       (name === :not && only(property.parameters) isa Property &&
        only(property.parameters).predicate === :trace_exists)
        return assumes(relations, expr, property)
    end
    if isequal(property, Positive())
        return quantum_positivity_conditions(expr, relations) === ()
    end
    if isempty(property.parameters) && name in (:normalized, :unitary, :orthogonal_projection)
        return quantum_measurement_property(expr, property, relations)
    end
    if requires_joint_path(expr)
        return assumes(relations, expr, property)
    end
    return assumes(relations, expr, property) ||
           satisfies(generate_map(expr, relations), property, relations)
end

function quantum_measurement_property(expr, property, relations)
    name = property.predicate
    expected = name === :normalized ? :ket : :operator
    quantum_role(expr, relations) === expected || return false
    isempty(joint_domain_conditions(expr, relations)) || return false
    name === :normalized || full_quantum_operator_domain(expr) || return false
    assumes(relations, expr, property) && return true
    if !requires_joint_path(expr)
        map = interpret_canonical(expr, relations).value
        role = canonical_role(map.space)
        selected = name === :normalized ? property : Property(name, role.pairing, role.pairing)
        permitted(map, selected, relations) && return true
    end
    if name === :normalized
        norm = simplify(expr' * expr, relations)
        return norm isa Number && is_concrete_scalar(norm) && isone(norm)
    elseif name === :unitary
        return quantum_unitary_product(expr, relations)
    end
    return quantum_projection(expr, relations)
end

function full_quantum_operator_domain(expr)
    if expr.method === identity
        value = only(expr.arguments)
        return !(value isa Map && has_restricted_domain(value))
    end
    return all(full_quantum_operator_domain, expr.arguments)
end

function quantum_unitary_product(expr, relations)
    if expr.method in ((-), adjoint)
        return permitted(only(expr.arguments), Unitary(), relations)
    elseif expr.method === (*)
        return all(expr.arguments) do term
            if isempty(quantum_systems(term))
                return unit_modulus(simplify(term, relations), relations)
            end
            return permitted(term, Unitary(), relations)
        end
    end
    return false
end

function quantum_identity(expr, relations)
    if requires_joint_path(expr)
        return expr.method === (*) && all(term -> quantum_identity(term, relations), expr.arguments)
    end
    map = interpret_canonical(expr, relations).value
    return map isa Map && is_identity_chain(map)
end

function orthonormal_dyad_sum(expr)
    systems = canonical_expression_systems(expr)
    length(systems) == 1 || return false
    algebra = quantum_algebra_for(expr.algebra, only(systems))
    algebra === nothing && return false
    families = getfield(algebra, :_members).families
    reference = nothing
    used = Set{Tuple}()
    for term in expr.arguments
        term.method === (*) && length(term.arguments) == 2 || return false
        state, dual = term.arguments
        dual.method === adjoint && isequal(state, only(dual.arguments)) &&
            state.method === identity || return false
        map = only(state.arguments)
        map isa Map && map.method === identity && length(map.arguments) == 1 || return false
        label = only(map.arguments)
        label isa BasisKetLabel || return false
        name = basis_name(label)
        family = get(families, name, nothing)
        family isa DeclaredBasisFamily && family.orthonormal || return false
        reference === nothing && (reference = family.reference)
        isequal(reference, family.reference) || return false
        indices = try
            basis_index_tuple(basis_indices(label))
        catch error
            error isa ArgumentError || rethrow()
            return false
        end
        (indices in used || !basis_ket_matches(family, map, state, indices)) && return false
        push!(used, indices)
    end
    return true
end

function quantum_projection(expr, relations)
    if permitted(expr, SelfAdjoint(), relations) && permitted(expr, Idempotent(), relations)
        return true
    end
    if expr.method === (+)
        orthonormal_dyad_sum(expr) && return true
        length(expr.arguments) == 2 || return false
        left, right = expr.arguments
        operand = if right.method === (-) && quantum_identity(left, relations)
            only(right.arguments)
        elseif left.method === (-) && quantum_identity(right, relations)
            only(left.arguments)
        end
        return operand !== nothing && permitted(operand, OrthogonalProjection(), relations)
    elseif expr.method === adjoint
        return permitted(only(expr.arguments), OrthogonalProjection(), relations)
    elseif expr.method === (*)
        state = quantum_dyad_state(expr, relations)
        state === nothing || return permitted(state, Normalized(), relations)
        groups = joint_word_groups(expr.arguments)
        return groups !== nothing && isempty(groups.scalars) && length(groups.words) > 1 &&
               all(positions -> permitted(joint_word(expr.arguments, positions),
                                          OrthogonalProjection(), relations), groups.words)
    end
    return false
end

function quantum_dyad_state(expr, relations)
    expr.method === (*) && length(expr.arguments) >= 2 || return nothing
    dual = last(expr.arguments)
    dual.method === adjoint || return nothing
    state = foldl(*, expr.arguments[1:end-1])
    isequal(state, only(dual.arguments)) || return nothing
    return quantum_role(state, relations) === :ket ? state : nothing
end

function quantum_nonnegative_conditions(weight, relations)
    original = Assumption(weight, Nonnegative())
    reduced = simplify(weight, relations)
    literal = basis_reduce(related_quantum_scalar(reduced, relations))
    conditions = (original, Assumption(reduced, Nonnegative()),
                  Assumption(literal, Nonnegative()))
    statuses = map(condition -> condition_status(condition, relations), conditions)
    Contradicted in statuses && return nothing
    Established in statuses && return ()
    for entry in relations.assumptions
        isequal(entry.property, AtMost(1)) || continue
        entry.subject isa Union{ScalarValue,CanonicalExpr} || continue
        entry.subject isa CanonicalExpr && quantum_role(entry.subject, relations) !== :scalar &&
            continue
        complement = probability_difference(entry.subject, relations)
        isequal(reduced, complement) &&
            condition_status(entry, relations) === Established && return ()
    end
    return (conditions[2],)
end

# A failed structural proof leaves positivity open, since signed terms can cancel.
function quantum_positivity_conditions(expr, relations)
    quantum_role(expr, relations) === :operator || return nothing
    full_quantum_operator_domain(expr) || return nothing
    isempty(joint_domain_conditions(expr, relations)) || return nothing
    assumes(relations, expr, Not(Positive())) && return nothing
    assumes(relations, expr, Positive()) && return ()
    if !requires_joint_path(expr)
        operation = interpret_canonical(expr, relations).value
        role = canonical_role(operation.space)
        permitted(operation, Positive(role.pairing, role.pairing), relations) && return ()
    end
    quantum_dyad_state(expr, relations) === nothing || return ()
    permitted(expr, OrthogonalProjection(), relations) && return ()
    if expr.method === (+)
        conditions = map(term -> quantum_positivity_conditions(term, relations), expr.arguments)
        any(isnothing, conditions) && return nothing
        return unique_declarations(Tuple(Iterators.flatten(conditions)))
    elseif expr.method === (*)
        weights = filter(term -> isempty(quantum_systems(term)), expr.arguments)
        if !isempty(weights) && length(weights) < length(expr.arguments)
            factors = filter(term -> !isempty(quantum_systems(term)), expr.arguments)
            operator_conditions = quantum_positivity_conditions(foldl(*, factors), relations)
            operator_conditions === nothing && return nothing
            weight_conditions = quantum_nonnegative_conditions(foldl(*, weights), relations)
            weight_conditions === nothing && return nothing
            return unique_declarations((operator_conditions..., weight_conditions...))
        end
    end
    return nothing
end

function quantum_identity_on(expr, relations)
    paths = quantum_endpoint_data(expr)
    return foldl(*, map(paths.outputs) do boundary
        operator(identitymap(boundary.space); pairing=boundary.pairing, relations)
    end)
end
