trace_existence(A) = Assumption(A, Property(:trace_exists))
pending_trace_existence(condition::Assumption) = condition.property.predicate === :trace_exists

function validate_quantum_trace(A, relations)
    endpoints = quantum_endpoint_data(A)
    !isempty(endpoints.inputs) && same_joint_boundaries(endpoints.inputs, endpoints.outputs) ||
        throw(DimensionMismatch("trace requires an endomorphism"))
    empty_quantum_relations(relations) && total_quantum_path_syntax(A, relations) &&
        return endpoints.inputs
    full_quantum_operator_domain(A) ||
        throw(ArgumentError("trace requires an operator defined on its whole support"))
    all(pending_trace_existence, joint_domain_conditions(A, relations)) ||
        throw(ArgumentError("trace requires established domain conditions"))
    return endpoints.inputs
end

function trace_families(boundary, scope)
    algebra = quantum_algebra_for(scope, boundary.space)
    algebra === nothing && return BoundQuantumFamily[]
    families = filter(values(getfield(algebra, :_members).families)) do family
        family isa DeclaredBasisFamily && family.reference.kind === :basis &&
            family.orthonormal && isequal(family_boundary(family), boundary)
    end
    return map(family -> BoundQuantumFamily(family, algebra),
               sort!(collect(families); by=family -> family.reference.name))
end

function trace_complete_labels(basis, relations, max_terms)
    family = basis.family
    labels = try
        complete_resolution_labels(family, max_terms)
    catch error
        if error isa ArgumentError &&
           error.msg in ("the basis resolution exceeds max_terms", "the bound sum exceeds max_terms")
            return nothing
        end
        rethrow()
    end
    labels === nothing && return nothing
    boundary = family_boundary(family)
    dimension = trace_space_dimension(boundary.space, boundary.pairing.field, relations)
    dimension === nothing || dimension == length(labels) ||
        throw(ArgumentError("the declared basis size is incompatible with the scoped Hilbert space dimension"))
    return check_basis_labels(family, labels)
end

function trace_dimension(boundary, scope, relations, max_terms)
    dimension = trace_space_dimension(boundary.space, boundary.pairing.field, relations)
    dimension === nothing || return dimension
    for basis in trace_families(boundary, scope)
        sizes = finite_family_domain_sizes(basis.family)
        sizes === nothing && continue
        any(size -> size !== nothing && iszero(size), sizes) && return 0
        all(!isnothing, sizes) && return prod(big, sizes)
        max_terms == 0 && continue
        labels = trace_complete_labels(basis, relations, max_terms)
        labels === nothing || return length(labels)
    end
    return nothing
end

function trace_infinite(boundary, scope, relations)
    trace_space_infinite(boundary.space, boundary.pairing.field, relations) && return true
    return any(trace_families(boundary, scope)) do basis
        domains = values(basis.family.index_domains)
        # Independent, nonempty axes give an infinite orthonormal family as
        # soon as one of them ranges over an infinite lattice.
        infinite(axis) = axis isa Union{IntegerLattice,HalfIntegers}
        any(infinite, domains) &&
            all(axis -> infinite(axis) || something(basis_domain_size(axis), 0) > 0, domains)
    end
end

function trace_finite(boundaries, relations)
    return all(boundaries) do boundary
        finite_dimensional(boundary.space, boundary.pairing.field, relations)
    end
end

function trace_finite(boundaries, scope, relations)
    return all(boundaries) do boundary
        finite_dimensional(boundary.space, boundary.pairing.field, relations) ||
            trace_dimension(boundary, scope, relations, 0) !== nothing
    end
end

"""
    Spec(A; relations=Relations())

Represent the spectrum of a canonical endomorphism symbolically.
"""
struct Spec
    operator::CanonicalExpr

    function Spec(A::CanonicalExpr; relations::Relations=Relations())
        validate_quantum_trace(A, relations)
        return new(A)
    end
end

trace_operand_identity(A) = (A, declaration_set(quantum_bindings(A.algebra)))
Base.isequal(a::Spec, b::Spec) = isequal(trace_operand_identity(a.operator), trace_operand_identity(b.operator))
Base.:(==)(a::Spec, b::Spec) = isequal(a, b)
Base.hash(spectrum::Spec, seed::UInt) = hash(trace_operand_identity(spectrum.operator), hash(Spec, seed))

function Base.show(io::IO, spectrum::Spec)
    print(io, "Spec(")
    show(io, spectrum.operator)
    print(io, ')')
end

function map_sum_scalars(f, spectrum::Spec, scope)
    A = map_sum_scalars(f, spectrum.operator, scope)
    return A === spectrum.operator ? spectrum : Spec(A)
end

function trace_existence_status(A, relations)
    condition = trace_existence(A)
    status = condition_status(condition, relations)
    status === Contradicted && throw(ArgumentError("trace existence is contradicted"))
    return status
end

function symbolic_trace(A, established, relations)
    return trace_scalar(held_trace(A, quantum_endpoint_data(A).inputs, established, relations))
end

function trace_identity(boundary, scope, relations, max_terms)
    A = retain_joint_scope(ordered_identity(boundary, relations),
                           quantum_algebra_for(scope, boundary.space))
    dimension = trace_dimension(boundary, scope, relations, max_terms)
    dimension === nothing || return dimension
    trace_infinite(boundary, scope, relations) && throw(InfiniteIdentityTrace())
    return trace_given_value(A, trace_finite((boundary,), relations), relations)
end

function trace_simplification_context(A, relations, max_terms=1)
    written = A.method === (+) ? length(A.arguments) : 1
    terms = max(written, max_terms)
    budget = terms <= div(typemax(Int), 1000) ? 1000 * Int(terms) : 1000 * big(terms)
    return SimplificationContext(A.algebra, relations, algebra_step_budget(budget))
end

function simplify_trace_expression(A, relations, context; unwrap_scalar=true)
    local_context = nested_simplification_context(context; scope=A.algebra, relations)
    return simplify_quantum(A, local_context; unwrap_scalar)
end

function checked_trace_scalar(expr, relations, context=trace_simplification_context(expr, relations))
    all(pending_trace_existence, joint_domain_conditions(expr, relations)) ||
        throw(ArgumentError("trace requires established domain conditions"))
    result = simplify_trace_expression(expr, relations, context)
    value = result isa CanonicalExpr ? quantum_scalar_value(result, relations) : result
    value isa ScalarValue && belongs(value, ComplexField(), relations) ||
        throw(ArgumentError("trace requires a scalar result"))
    all(pending_trace_existence, domain_conditions(value, relations)) ||
        throw(ArgumentError("trace requires established domain conditions"))
    return value
end

quantum_diagonal_entry(A, state, relations, context=trace_simplification_context(A, relations)) =
    checked_trace_scalar(trace_summand(A, state), relations, context)

function trace_rank_one_parts(A, relations)
    A.method === (*) && length(A.arguments) >= 2 || return nothing
    bra = retain_joint_scope(last(A.arguments), A.algebra)
    adjoint_ket = bra.method === adjoint && trace_ket_endpoints(only(bra.arguments)) &&
                  total_quantum_path_syntax(bra, relations)
    if adjoint_ket
        ket = retain_joint_scope(quantum_rebuild(*, A.arguments[1:end-1]), A.algebra)
        trace_ket_endpoints(ket) && return ket, bra
    end
    state = propagated_dyad_operand(A)
    if state !== nothing && trace_ket_endpoints(state)
        return state, lazy_quantum_adjoint(state)
    end
    adjoint_ket && return nothing
    quantum_role(bra, relations) === :bra || return nothing
    ket = retain_joint_scope(quantum_rebuild(*, A.arguments[1:end-1]), A.algebra)
    trace_ket_endpoints(ket) || return nothing
    return ket, bra
end

function trace_rank_one(A, relations, context=trace_simplification_context(A, relations))
    rank_one = trace_rank_one_parts(A, relations)
    rank_one === nothing && return nothing
    ket, bra = rank_one
    if bra.method === adjoint && isequal(ket, only(bra.arguments)) &&
       permitted(ket, Normalized(), relations)
        return 1
    end
    return checked_trace_scalar(retain_joint_scope(bra * ket, A.algebra), relations, context)
end

function trace_zero_operand(A, relations)
    if A.method === identity
        value = only(A.arguments)
        return value isa CanonicalLeaf && value.method === zero
    end
    if A.method === (*)
        return any(factor -> quantum_literal_scalar(factor) && is_additive_zero(only(factor.arguments)),
                   A.arguments)
    elseif A.method in ((-), adjoint)
        return trace_zero_operand(only(A.arguments), relations)
    elseif A.method === (+)
        terms = A.arguments
        all(term -> trace_zero_operand(term, relations), terms) && return true
        if length(terms) == 2
            left, right = terms
            return (left.method === (-) && isequal(only(left.arguments), right)) ||
                   (right.method === (-) && isequal(only(right.arguments), left))
        end
    end
    return false
end

function trace_matching_scalar(f, relations)
    result = nothing
    for equation in relations.equations
        left, right = equation.left, equation.right
        for (from, to) in ((left, right), (right, left))
            to isa Number && f(from) || continue
            to = basis_reduce(to)
            check_trace_consistency(result, to)
            result = to
        end
    end
    return result
end

trace_scoped_scalar(subject, relations) = trace_matching_scalar(from -> isequal(subject, from), relations)

function trace_operand_equation(A, relations)
    return trace_matching_scalar(relations) do from
        held = unwrap_trace_scalar(from)
        held isa HeldTrace &&
            isequal(trace_operand_identity(A), trace_operand_identity(trace_operator(held)))
    end
end

function check_trace_consistency(left, right)
    if left isa Number && right isa Number &&
       is_concrete_scalar(left) && is_concrete_scalar(right)
        isfinite(left) && isfinite(right) && left == right ||
            throw(ArgumentError("contradictory trace values"))
    end
    return nothing
end

function trace_given_value(A, finite, relations)
    established = trace_existence_status(A, relations) === Established || finite
    if established && isempty(domain_conditions(A, relations))
        scoped = trace_operand_equation(A, relations)
        scoped === nothing || return scoped
    end
    return symbolic_trace(A, established, relations)
end

function trace_checked_result(A, value, relations)
    trace_existence_status(A, relations)
    check_trace_consistency(value, trace_operand_equation(A, relations))
    return basis_reduce(related_quantum_scalar(value, relations))
end

function trace_declared_adjoint(A, relations)
    operand = if A.method === adjoint
        retain_joint_scope(only(A.arguments), A.algebra)
    elseif A.algebra !== nothing
        formal_adjoint(A, A.algebra)
    end
    operand === nothing && return nothing
    value = declared_trace_value(operand)
    return value === nothing ? nothing : conjugated_scalar(value, relations)
end

function trace_structural(A, boundaries, relations, context)
    trace_zero_operand(A, relations) && return 0
    if quantum_identity_operand(A)
        return trace_identity(only(boundaries), A.algebra, relations, 0)
    end
    return trace_rank_one(A, relations, context)
end

function trace_scoped_operand(A, relations)
    for equation in relations.equations
        left, right = equation.left, equation.right
        for (from, to) in ((left, right), (right, left))
            isequal(A, from) && to isa CanonicalExpr && !isequal(A, to) || continue
            checked_quantum_replacement(A, to, relations) || continue
            return retain_joint_scope(to, A.algebra)
        end
    end
    return A
end

function trace_cyclic(A, boundaries, relations, context)
    A.method === (*) && length(boundaries) == 1 || return nothing
    arguments = A.arguments
    all(term -> quantum_role(term, relations) === :operator, arguments) || return nothing
    result = nothing
    visited = Set((A,))
    for index in 2:length(arguments)
        word = retain_joint_scope(foldl(*, (arguments[index:end]..., arguments[1:index-1]...)), A.algebra)
        word in visited && continue
        push!(visited, word)
        value = declared_trace_value(word)
        if value === nothing
            reduced = simplify_trace_expression(word, relations, context)
            if reduced isa CanonicalExpr && same_joint_endpoints(word, reduced)
                reduced = retain_joint_scope(reduced, A.algebra)
                value = declared_trace_value(reduced)
                value === nothing && (value = trace_structural(reduced, boundaries, relations, context))
            end
        end
        value === nothing && continue
        check_trace_consistency(result, value)
        result === nothing && (result = value)
    end
    return result
end

function trace_scalar_value(A, relations, context=trace_simplification_context(A, relations))
    value = simplify_trace_expression(A, relations, context)
    value isa ScalarValue && return related_quantum_scalar(value, relations)
    return evaluate_joint_scalar_expression(value, relations)
end

unchanged_formal_trace(value, A) =
    is_trace_scalar(value) && isequal(trace_operator(only(value.arguments)), A)

function trace_linear(A, boundaries, relations, max_terms, finite, active, remaining, context)
    if A.method === (+)
        values = Any[]
        progress = false
        for term in A.arguments
            value = try
                trace_local(retain_joint_scope(term, A.algebra), boundaries, relations,
                            max_terms, finite, active, remaining, context)
            catch error
                error isa InfiniteIdentityTrace || rethrow()
                return nothing
            end
            value === nothing && return nothing
            isempty(domain_conditions(value, relations)) || return nothing
            progress |= !unchanged_formal_trace(value, term)
            push!(values, value)
        end
        progress || return nothing
        return foldl((a, b) -> add_quantum_scalars(a, b, relations), values)
    elseif A.method in ((-), adjoint)
        term = retain_joint_scope(only(A.arguments), A.algebra)
        value = trace_local(term, boundaries, relations, max_terms, finite, active, remaining, context)
        value === nothing && return nothing
        isempty(domain_conditions(value, relations)) || return nothing
        return A.method === adjoint ? conjugated_scalar(value, relations) :
               negate_quantum_scalar(value, relations)
    elseif A.method === (*)
        scalar, maps = partition_trace_factors(A.arguments)
        isempty(scalar) && return nothing
        coefficient = trace_scalar_value(retain_joint_scope(foldl(*, scalar), A.algebra), relations, context)
        coefficient isa ScalarValue || return nothing
        word = retain_joint_scope(quantum_rebuild(*, maps), A.algebra)
        value = trace_local(word, boundaries, relations, max_terms, finite, active, remaining, context)
        value === nothing && return nothing
        isempty(domain_conditions(value, relations)) || return nothing
        return multiply_quantum_scalars(coefficient, value, relations)
    end
    return nothing
end

function trace_distributed(A, boundaries, relations, max_terms, finite, active, remaining, context)
    A.method === (*) && any(term -> term.method === (+), A.arguments) || return nothing
    max_terms > 0 || return nothing
    count = try
        expansion_term_count(A, max_terms)
    catch error
        error isa ArgumentError && error.msg == "the quantum expansion exceeds max_terms" || rethrow()
        return nothing
    end
    count > 1 || return nothing
    expanded = ordered_sum(expanded_quantum_terms(A, false, relations), A.algebra)
    checked_expansion(A, expanded, relations) || return nothing
    return trace_linear(expanded, boundaries, relations, max_terms, finite, active, remaining, context)
end

function partition_trace_factors(arguments)
    scalar = filter(arguments) do factor
        endpoints = quantum_endpoint_data(factor)
        isempty(endpoints.inputs) && isempty(endpoints.outputs)
    end
    maps = filter(factor -> !(factor in scalar), arguments)
    return scalar, maps
end

function trace_local(A, boundaries, relations, max_terms, finite, active, remaining, context)
    A in active && return nothing
    push!(active, A)
    try
        declared = declared_trace_value(A)
        adjoint_value = trace_declared_adjoint(A, relations)
        check_trace_consistency(declared, adjoint_value)
        declared = declared === nothing ? adjoint_value : declared
        structural = trace_structural(A, boundaries, relations, context)
        check_trace_consistency(declared, structural)
        if A.method === identity && declared !== nothing
            return trace_checked_result(A, declared, relations)
        end

        operand = trace_scoped_operand(A, relations)
        reduced = simplify_trace_expression(operand, relations, context)
        if reduced isa CanonicalExpr && same_joint_endpoints(A, reduced)
            reduced = retain_joint_scope(reduced, A.algebra)
            candidate = declared_trace_value(reduced)
            check_trace_consistency(declared, candidate)
            declared = declared === nothing ? candidate : declared
            candidate = trace_structural(reduced, boundaries, relations, context)
            check_trace_consistency(structural, candidate)
            structural = structural === nothing ? candidate : structural
        else
            reduced = A
        end
        check_trace_consistency(declared, structural)
        declared === nothing || return trace_checked_result(A, declared, relations)
        if structural !== nothing
            if quantum_identity_operand(reduced)
                structural = trace_identity(only(boundaries), A.algebra, relations, remaining[])
            end
            return trace_checked_result(A, structural, relations)
        end

        finite = finite || trace_finite(boundaries, A.algebra, relations)
        if finite
            cyclic = trace_cyclic(reduced, boundaries, relations, context)
            cyclic === nothing || return trace_checked_result(A, cyclic, relations)
        end
        if (finite || trace_existence_status(A, relations) === Established) &&
           isempty(domain_conditions(A, relations))
            scoped = trace_operand_equation(A, relations)
            scoped === nothing || return scoped
        end
        linear = trace_linear(reduced, boundaries, relations, max_terms, finite, active, remaining, context)
        linear === nothing || return trace_checked_result(A, linear, relations)
        distributed = trace_distributed(reduced, boundaries, relations, remaining[], finite, active, remaining, context)
        distributed === nothing || return trace_checked_result(A, distributed, relations)
        return trace_diagonal_or_symbolic(A, boundaries, relations, finite, remaining, context)
    finally
        delete!(active, A)
    end
end

contains_trace_action(A, operator) = isequal(A, operator) ||
    (A.method !== identity && any(term -> contains_trace_action(term, operator), A.arguments))

function trace_action_score(basis, A)
    return count(prepared_quantum_rules(basis.algebra).actions) do rule
        rule isa BasisActionRule && rule.operator !== nothing &&
            rule.family isa DeclaredBasisFamily &&
            isequal(rule.family.reference, basis.family.reference) &&
            contains_trace_action(A, rule.operator)
    end
end

function visit_trace_diagonals(f, A, boundaries, relations, remaining::Ref)
    remaining[] == 0 && return nothing
    candidates = map(boundaries) do boundary
        sort!(trace_families(boundary, A.algebra); by=basis -> -trace_action_score(basis, A))
    end
    any(isempty, candidates) && return nothing
    attempted = false
    for bases in Iterators.product(candidates...)
        labels = map(basis -> trace_complete_labels(basis, relations, remaining[]), bases)
        any(isnothing, labels) && continue
        count = prod(big, map(length, labels); init=1)
        count <= remaining[] || continue
        remaining[] -= count
        attempted = true
        value = f(bases, labels)
        value === nothing || return value, attempted
    end
    return nothing, attempted
end

function known_trace_diagonal(A, bases, labels, relations, context)
    result = finite_diagonal_sum(Iterators.product(labels...), ComplexField(), relations) do indices
        state = foldl(*, map(matrix_basis_state, bases, indices))
        value = quantum_diagonal_entry(A, state, relations, context)
        return value isa Number ? value : nothing
    end
    return basis_reduce(result)
end

function trace_diagonal_or_symbolic(A, boundaries, relations, finite, remaining, context)
    diagonal = visit_trace_diagonals(A, boundaries, relations, remaining) do bases, labels
        known_trace_diagonal(A, bases, labels, relations, context)
    end
    if diagonal !== nothing
        value, complete = diagonal
        value === nothing || return trace_checked_result(A, value, relations)
        finite = finite || complete
    end
    return trace_given_value(A, finite, relations)
end

function evaluate_quantum_trace(A, relations, max_terms; enumerate=false, distribute=false,
                                context=trace_simplification_context(A, relations, max_terms))
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    source = partial_trace_source(A)
    source === nothing || return evaluate_quantum_trace(source, relations, max_terms; enumerate, distribute, context)
    relations = empty_quantum_relations(relations) ? relations : quantum_rewrite_relations(A, relations)
    context = nested_simplification_context(context; scope=A.algebra, relations)
    boundaries = validate_quantum_trace(A, relations)
    direct = contract_quantum_trace(A, boundaries, (), relations, max_terms;
                                    distribute=enumerate || distribute || contains_contraction_ket(A), context)
    direct === nothing || return trace_checked_result(A, direct, relations)
    finite = trace_finite(boundaries, relations)
    remaining = Ref(enumerate ? big(max_terms) : big(0))
    if length(boundaries) == 1
        return trace_local(A, boundaries, relations, max_terms, finite, Set{CanonicalExpr}(), remaining, context)
    end
    rank_one = trace_rank_one(A, relations, context)
    rank_one === nothing || return trace_checked_result(A, rank_one, relations)
    if (finite || trace_existence_status(A, relations) === Established) &&
       isempty(domain_conditions(A, relations))
        scoped = trace_operand_equation(A, relations)
        scoped === nothing || return scoped
    end
    result = joint_trace(A, relations, max_terms; enumerate, context)
    result === nothing || return trace_checked_result(A, result, relations)
    finite = finite || trace_finite(boundaries, A.algebra, relations)
    return trace_diagonal_or_symbolic(A, boundaries, relations, finite, remaining, context)
end

function trace_ket_endpoints(A)
    endpoints = quantum_endpoint_data(A)
    return isempty(endpoints.inputs) && !isempty(endpoints.outputs)
end

function checked_evaluate_quantum_trace(A, relations, max_terms; enumerate=false, distribute=false,
                                        context=trace_simplification_context(A, relations, max_terms))
    try
        return evaluate_quantum_trace(A, relations, max_terms; enumerate, distribute, context)
    catch error
        error isa InfiniteIdentityTrace || rethrow()
        throw(ArgumentError("the trace of an infinite-dimensional identity diverges"))
    end
end

"""
    tr(A::CanonicalExpr; relations=Relations(), max_terms=4096)

Return an exact trace declaration or hold the diagonal sum over all exposed
systems. Use `simplify` to evaluate a held trace with local algebra rules
and `expand` to materialize a finite sum of diagonal elements.
"""
function tr(A::CanonicalExpr; relations::Relations=Relations(), max_terms::Integer=4096)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    relations = quantum_rewrite_relations(A, relations)
    boundaries = validate_quantum_trace(A, relations)
    declared = declared_trace_value(A)
    declared === nothing || return trace_checked_result(A, declared, relations)
    established = trace_finite(boundaries, A.algebra, relations) ||
                  trace_rank_one_parts(A, relations) !== nothing ||
                  assumes(relations, A, trace_existence(A).property)
    return held_trace(A, boundaries, established, relations)
end

"""
    simplify(held; relations=Relations(), max_terms=4096)

Evaluate a held trace using local rules and scoped relations. Use `expand`
to enumerate a finite basis.
"""
function simplify(held::HeldTrace, relations::Relations; max_terms::Integer=4096)
    A = trace_operator(held)
    return simplify_held_trace(held, relations, max_terms, trace_simplification_context(A, relations, max_terms))
end

function simplify_held_trace(held, relations, max_terms, context; distribute=false)
    result = unwrap_trace_scalar(checked_evaluate_quantum_trace(trace_operator(held), relations, max_terms;
                                                              distribute, context))
    result isa HeldTrace && isequal(result, held) || return result

    reduced = simplify_bound_sum(held, relations)
    established = result.summand.established
    if reduced isa BoundQuantumSum
        reduced === held && held.summand.established == established && return held
        body = reduced === held ? held.summand.body : reduced.summand
        return rebuild_trace_sum(held, established, body)
    end
    established && isempty(domain_conditions(held, relations)) && return reduced
    return rebuild_trace_sum(held, established, (indices...) -> reduced)
end

simplify(held::HeldTrace; relations::Relations=Relations(), max_terms::Integer=4096) =
    simplify(held, relations; max_terms)

function simplify(value::Point; relations::Relations=Relations(), max_terms::Integer=4096)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    return simplify_scalar_point(value.method, value, relations, max_terms)
end

simplify(value::Point, relations::Relations; max_terms::Integer=4096) =
    simplify(value; relations, max_terms)

simplify_scalar_point(method, value, relations, max_terms) = value

function simplify_scalar_point(::typeof(sum), value, relations, max_terms)
    is_trace_scalar(value) || return value
    return trace_scalar(simplify(only(value.arguments), relations; max_terms))
end

simplify_scalar_operand(value, relations, max_terms) = value
simplify_scalar_operand(value::Point, relations, max_terms) = simplify(value, relations; max_terms)
simplify_scalar_operand(values::Tuple, relations, max_terms) =
    map(value -> simplify_scalar_operand(value, relations, max_terms), values)

function simplify_scalar_point(::typeof(evaluate), value, relations, max_terms)
    operation, argument = value.arguments
    operation.method in (addition, additive_inverse, multiplication, scalar_multiplication) ||
        return value
    reduced = simplify_scalar_operand(argument, relations, max_terms)
    operation.method === addition && return add_quantum_scalars(reduced..., relations)
    operation.method === additive_inverse && return negate_quantum_scalar(reduced, relations)
    return multiply_quantum_scalars(reduced..., relations)
end

function simplify_scalar_point(method::Union{typeof(+),typeof(-),typeof(*)}, value, relations, max_terms)
    arguments = simplify_scalar_operand(value.arguments, relations, max_terms)
    return rebuild_expression(value, arguments, relations)
end

function simplify_scalar_point(::typeof(conj), value, relations, max_terms)
    return conjugated_scalar(simplify_scalar_operand(only(value.arguments), relations, max_terms), relations)
end
