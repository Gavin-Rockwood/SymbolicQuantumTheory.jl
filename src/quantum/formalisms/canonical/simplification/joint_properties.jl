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
    return quantum_structural_property(expr, property, relations)
end

function quantum_property_pairings(expr, property)
    endpoints = quantum_endpoint_data(expr)
    length(endpoints.inputs) <= 1 && length(endpoints.outputs) <= 1 || return nothing
    isempty(endpoints.inputs) && isempty(endpoints.outputs) && return nothing
    source = isempty(endpoints.inputs) ? unit_boundary() : only(endpoints.inputs)
    target = isempty(endpoints.outputs) ? unit_boundary() : only(endpoints.outputs)
    pairs = (source.pairing, target.pairing)
    isempty(property.parameters) && return pairs
    try
        selected = operator_pair_data(source.space, target.space, property)
        return isequal(pairs, selected) ? pairs : nothing
    catch error
        error isa ArgumentError || rethrow()
        return nothing
    end
end

function quantum_product_property(expr, property, relations)
    groups = joint_word_groups(expr.arguments)
    groups === nothing && return false
    all(groups.scalars) do index
        term = expr.arguments[index]
        term.method === identity && unit_modulus(only(term.arguments), relations)
    end || return false
    if length(groups.words) > 1
        isempty(property.parameters) || return false
        return all(positions -> quantum_structural_property(joint_word(expr.arguments, positions),
                                                            property, relations), groups.words)
    end
    length(groups.words) == 1 || return false
    factors = Tuple(expr.arguments[index] for index in only(groups.words))
    predicate = property.predicate
    if predicate === :normalized
        state = last(factors)
        quantum_structural_property(state, Normalized(), relations) || return false
        return all(factor -> quantum_structural_property(factor, Isometry(), relations),
                   Base.front(factors))
    end
    return all(factor -> quantum_structural_property(factor, Property(predicate), relations), factors)
end

# Addition may be reordered, while each summand keeps its operator word.
function same_quantum_summands(left, right)
    left.method === (+) && right.method === (+) &&
        length(left.arguments) == length(right.arguments) || return false
    counts = Dict{CanonicalExpr,Int}()
    for term in left.arguments
        counts[term] = get(counts, term, 0) + 1
    end
    for term in right.arguments
        count = get(counts, term, 0)
        count > 0 || return false
        counts[term] = count - 1
    end
    return true
end

# Structural guarantees used without recursively calling the simplifier.
function quantum_structural_property(expr, property, relations)
    assumes_quantum_expression(expr, property, relations) && return true
    leaf = quantum_leaf(expr)
    name = property.predicate
    if name in (:isometry, :coisometry, :unitary, :self_adjoint, :orthogonal_projection, :positive)
        pairs = quantum_property_pairings(expr, property)
        if pairs !== nothing
            if name in (:isometry, :coisometry, :unitary)
                (assumes_quantum_expression(expr, Unitary(), relations) ||
                 assumes_quantum_expression(expr, Unitary(pairs...), relations)) && return true
            elseif assumes_quantum_expression(expr, OrthogonalProjection(), relations) ||
                   assumes_quantum_expression(expr, OrthogonalProjection(pairs...), relations)
                return true
            end
        elseif leaf === nothing && !isempty(property.parameters)
            return false
        end
    end
    if name === :unitary && expr.method === propagator
        return propagator_unitary(expr, relations)
    end
    if leaf !== nothing
        if name in (:normalized, :isometry) && canonical_role(leaf) isa KetRole
            label = canonical_label(leaf)
            if label isa BasisKetLabel && canonical_basis_label_certified(label) &&
               (name === :normalized || quantum_property_pairings(expr, property) !== nothing)
                return true
            end
        end
        return runtime_leaf_permitted(leaf, property, relations)
    end
    if name === :bounded && isempty(property.parameters)
        return quantum_bounded_path(expr, relations)
    elseif name === :linear
        return length(property.parameters) == 1 && isequal(only(property.parameters), ComplexField()) &&
               quantum_linear_path(expr, relations)
    elseif name in (:normalized, :isometry, :coisometry, :unitary, :injective)
        if expr.method === (*)
            return quantum_product_property(expr, property, relations)
        elseif expr.method === (-)
            return quantum_structural_property(only(expr.arguments), property, relations)
        elseif expr.method === adjoint && name in (:isometry, :coisometry, :unitary)
            opposite = name === :isometry ? :coisometry : name === :coisometry ? :isometry : :unitary
            dual = Property(opposite, reverse(property.parameters)...)
            return quantum_structural_property(only(expr.arguments), dual, relations)
        end
    elseif name === :self_adjoint
        full_quantum_operator_domain(expr) || return false
        if expr.method === adjoint || quantum_identity(expr, relations)
            endpoints = quantum_endpoint_data(expr)
            if same_joint_boundaries(endpoints.inputs, endpoints.outputs) &&
               isempty(joint_domain_conditions(expr, relations))
                expr.method !== adjoint && return true
                quantum_structural_property(only(expr.arguments), property, relations) && return true
            end
        end
        dual = auto_quantum_adjoint(expr)
        (isequal(dual, expr) || same_quantum_summands(dual, expr)) && return true
        return quantum_dyad_state(expr, relations) !== nothing
    elseif name in (:idempotent, :orthogonal_projection, :positive)
        name === :idempotent && assumes_quantum_expression(expr, OrthogonalProjection(), relations) &&
            return true
        state = quantum_dyad_state(expr, relations)
        if state !== nothing
            return name === :positive || quantum_structural_property(state, Normalized(), relations)
        end
        if name === :positive
            gram = gram_operator(expr)
            return gram !== nothing && quantum_bounded_path(gram, relations)
        elseif name === :orthogonal_projection
            selector = Property(:self_adjoint, property.parameters...)
            return quantum_structural_property(expr, selector, relations) &&
                   quantum_structural_property(expr, Idempotent(), relations)
        end
    end
    return false
end

function quantum_measurement_property(expr, property, relations)
    name = property.predicate
    if name === :unitary
        node = exponential_node(expr)
        node === nothing || return exponential_unitary_property(expr, node, relations)
    end
    expected = name === :normalized ? :ket : :operator
    quantum_role(expr, relations) === expected || return false
    isempty(joint_domain_conditions(expr, relations)) || return false
    name === :normalized || full_quantum_operator_domain(expr) || return false
    quantum_structural_property(expr, property, relations) && return true
    if !requires_joint_path(expr)
        leaf = quantum_leaf(expr)
        if leaf !== nothing
            role = canonical_role(leaf)
            selected = name === :normalized ? property : Property(name, role.pairing, role.pairing)
            runtime_leaf_permitted(leaf, selected, relations) && return true
        end
    end
    if name === :normalized
        norm = simplify(lazy_quantum_adjoint(expr) * expr, relations)
        return norm isa Number && is_concrete_scalar(norm) && isone(norm)
    elseif name === :unitary
        return quantum_unitary_product(expr, relations)
    end
    return quantum_projection(expr, relations)
end

function full_quantum_operator_domain(expr)
    if expr.method === identity
        value = only(expr.arguments)
        return !(value isa CanonicalLeaf && has_restricted_domain(value))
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
    leaf = quantum_leaf(expr)
    leaf === nothing || return is_identity_chain(leaf)
    expr.method in (adjoint, (*)) || return false
    return all(term -> quantum_identity(term, relations), expr.arguments)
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
        map isa CanonicalLeaf && map.method === identity && length(map.arguments) == 1 || return false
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

function gram_operator(expr)
    expr.method === (*) || return nothing
    factors = expr.arguments
    length(factors) >= 2 && iseven(length(factors)) || return nothing
    middle = length(factors) ÷ 2
    operator = quantum_rebuild(*, factors[middle+1:end])
    isequal(auto_quantum_adjoint(operator), quantum_rebuild(*, factors[1:middle])) ||
        return nothing
    return operator
end

function propagated_dyad_operand(expr)
    terms = expr.arguments
    # The default adjoint of a factored ket is flattened into the dyad.
    # Match its suffix in written order, including interleaved scalars.
    length(terms) >= 2 && iseven(length(terms)) || return nothing
    middle = length(terms) ÷ 2
    if middle == 1
        state = retain_joint_scope(first(terms), expr.algebra)
        isequal(auto_quantum_adjoint(state), last(terms)) || return nothing
    else
        state = CanonicalExpr(*, terms[1:middle], expr.algebra)
        dual = auto_quantum_adjoint(state)
        dual.method === (*) && isequal(dual.arguments, terms[middle+1:end]) || return nothing
    end
    return state
end

function quantum_dyad_state(expr, relations)
    expr.method === (*) && length(expr.arguments) >= 2 || return nothing
    dual = last(expr.arguments)
    if dual.method === adjoint
        state = quantum_rebuild(*, expr.arguments[1:end-1])
        if isequal(state, only(dual.arguments))
            return quantum_role(state, relations) === :ket ? state : nothing
        end
    end
    state = propagated_dyad_operand(expr)
    return state !== nothing && quantum_role(state, relations) === :ket ? state : nothing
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
    assumes_quantum_expression(expr, Not(Positive()), relations) && return nothing
    assumes_quantum_expression(expr, Positive(), relations) && return ()
    leaf = quantum_leaf(expr)
    if leaf !== nothing
        role = canonical_role(leaf)
        runtime_leaf_permitted(leaf, Positive(role.pairing, role.pairing), relations) && return ()
    end
    quantum_dyad_state(expr, relations) === nothing || return ()
    gram = gram_operator(expr)
    gram !== nothing && quantum_bounded_path(gram, relations) && return ()
    permitted(expr, OrthogonalProjection(), relations) && return ()
    if expr.method === (+)
        conditions = map(term -> quantum_positivity_conditions(term, relations), expr.arguments)
        any(isnothing, conditions) && return nothing
        return unique_declarations(Tuple(Iterators.flatten(conditions)))
    elseif expr.method === (*)
        weights = filter(term -> isempty(quantum_systems(term)), expr.arguments)
        if !isempty(weights) && length(weights) < length(expr.arguments)
            factors = filter(term -> !isempty(quantum_systems(term)), expr.arguments)
            operator_conditions = quantum_positivity_conditions(quantum_rebuild(*, factors), relations)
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
        ordered_identity(boundary, relations)
    end)
end
