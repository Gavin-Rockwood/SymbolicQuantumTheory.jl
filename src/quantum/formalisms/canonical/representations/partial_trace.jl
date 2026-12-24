function trace_words(term, scope, relations, context)
    coefficient, factors = ordered_weight_and_word(term, relations)
    groups = joint_word_groups(factors)
    groups === nothing && return nothing
    words = Dict{AbstractSpace,CanonicalExpr}()
    for index in groups.scalars
        value = simplify_trace_expression(retain_joint_scope(factors[index], scope), relations, context)
        value isa CanonicalExpr && return nothing
        coefficient = multiply_quantum_scalars(coefficient, value, relations)
    end
    for (space, positions) in zip(groups.systems, groups.words)
        expression = joint_word(factors, positions)
        word = retain_joint_scope(strip_quantum_scope(expression), quantum_algebra_for(scope, space))
        if any(is_exposed_path, local_quantum_paths(word))
            words[space] = word
        else
            value = simplify_trace_expression(word, relations, context)
            value isa CanonicalExpr && (value = quantum_scalar_value(value, relations))
            value isa ScalarValue || return nothing
            coefficient = multiply_quantum_scalars(coefficient, value, relations)
        end
    end
    return (; coefficient, words)
end

# Expose joint adjoints to the same ordered expansion used elsewhere. In a
# factorized product, take the adjoint of each whole local word.
function lower_trace_adjoints(expr)
    expr.method === identity && return expr
    children = map(lower_trace_adjoints, expr.arguments)
    result = children === expr.arguments ? expr :
        retain_joint_scope(quantum_rebuild(expr.method, children), expr.algebra)
    if result.method === adjoint && requires_joint_path(result)
        lowered = factorized_joint_adjoint(result)
        lowered === nothing && (lowered = adjoint_joint_candidate(result))
        lowered === nothing || return lower_trace_adjoints(retain_joint_scope(lowered, result.algebra))
    end
    return result
end

function trace_factor_terms(A, relations, max_terms, context; distribute=true)
    collected = collect_coefficients(A, relations)
    lowered = lower_trace_adjoints(collected)
    if lowered !== collected && !checked_expansion(collected, lowered, relations)
        lowered = collected
    end
    direct = lowered.method === (+) ? lowered.arguments : (lowered,)
    words = map(term -> trace_words(term, A.algebra, relations, context), direct)
    all(!isnothing, words) && return words
    distribute || return nothing
    try
        expansion_term_count(lowered, max_terms)
    catch error
        error isa ArgumentError && error.msg == "the quantum expansion exceeds max_terms" || rethrow()
        return nothing
    end
    # Attach each nested sum's spectators before composing it with other
    # factors. The outer sum's common support is then supplied during tracing.
    terms = expanded_quantum_terms(lowered, true, relations)
    if length(terms) > 1
        candidate = ordered_sum(terms, A.algebra)
        if !isequal(candidate, lowered) && !checked_expansion(lowered, candidate, relations)
            return nothing
        end
    end
    results = map(term -> trace_words(term, A.algebra, relations, context), terms)
    return any(isnothing, results) ? nothing : results
end

function append_trace_coefficient!(factors, value)
    if value isa Point && value.method === indexed_tensor_coefficient
        append!(factors, value.arguments)
    elseif !is_scalar_unit(value)
        push!(factors, value)
    end
    return factors
end

function zero_trace_word(word, relations, context)
    reduced = simplify_trace_expression(word, relations, context)
    reduced isa CanonicalExpr || return false
    reduced = collect_coefficients(reduced, relations)
    return trace_zero_operand(reduced, relations) && isempty(joint_domain_conditions(reduced, relations))
end

function contract_trace_terms(terms, traced, scope, relations, max_terms, context; require_existence,
                              enumerate=false)
    coefficients = ScalarValue[]
    for term in terms
        zero_coefficient = is_additive_zero(term.coefficient)
        pending_coefficient = !isempty(domain_conditions(term.coefficient, relations))
        factors = append_trace_coefficient!(ScalarValue[], term.coefficient)
        if !zero_coefficient
            for boundary in traced
                word = get(term.words, boundary.space, nothing)
                value = try
                    if word === nothing
                        trace_identity(boundary, scope, relations, enumerate ? max_terms : 0)
                    else
                        evaluate_quantum_trace(word, relations, max_terms; enumerate, context)
                    end
                catch error
                    error isa InfiniteIdentityTrace || rethrow()
                    if isempty(domain_conditions(term.coefficient, relations)) &&
                       any(word -> zero_trace_word(word, relations, context), values(term.words))
                        zero_coefficient = true
                        break
                    end
                    # A divergent summand does not establish divergence of the
                    # whole sum. Leave the sum intact so its terms can cancel.
                    length(terms) > 1 || rethrow()
                    return nothing
                end
                conditions = domain_conditions(value, relations)
                trace_zero = is_additive_zero(value)
                # A zero local trace cannot establish convergence on another
                # system. Preserve the original operation if it would do so.
                require_existence && any(pending_trace_existence, conditions) && return nothing
                zero_coefficient && !isempty(conditions) && return nothing
                trace_zero && pending_coefficient && return nothing
                append_trace_coefficient!(factors, value)
                zero_coefficient |= trace_zero
                pending_coefficient |= !isempty(conditions)
            end
        end
        coefficient = zero_coefficient ? 0 : something(indexed_coefficients(factors, ComplexField(), relations), 1)
        push!(coefficients, coefficient)
    end
    return coefficients
end

function joint_trace(A, relations, max_terms; enumerate=false,
                     context=trace_simplification_context(A, relations, max_terms))
    terms = trace_factor_terms(A, relations, max_terms, context; distribute=enumerate)
    terms === nothing && return nothing
    boundaries = quantum_endpoint_data(A).inputs
    coefficients = contract_trace_terms(terms, boundaries, A.algebra, relations, max_terms, context;
                                        require_existence=true, enumerate)
    coefficients === nothing && return nothing
    return foldl(coefficients) do left, right
        add_quantum_scalars(left, right, relations)
    end
end

function trace_retained_scope(scope, boundaries)
    return foldl(boundaries; init=nothing) do local_scope, boundary
        merge_quantum_algebra(local_scope, quantum_algebra_for(scope, boundary.space))
    end
end

function retained_trace_operator(terms, coefficients, retained, scope, relations, context)
    identities = map(boundary -> ordered_identity(boundary, relations), retained)
    reduced = CanonicalExpr[]
    for (term, coefficient) in zip(terms, coefficients)
        is_additive_zero(coefficient) && continue
        words = map(retained, identities) do boundary, identity
            get(term.words, boundary.space, identity)
        end
        push!(reduced, weighted_quantum_word(coefficient, words))
    end
    result = isempty(reduced) ? typed_ordered_zero(identities, relations) : ordered_sum(reduced, scope)
    scoped = retain_joint_scope(result, scope)
    reduced = simplify_trace_expression(scoped, relations, context; unwrap_scalar=false)
    return collect_coefficients(reduced, relations)
end

function unresolved_partial_trace(A, traced, retained, scope, relations)
    space = if length(retained) == 1
        boundary = only(retained)
        Operators(boundary.space; pairing=boundary.pairing, relations)
    else
        joint = indexed_tensor(map(boundary -> boundary.space => boundary.space, retained)...;
                               field=ComplexField())
        End(ComplexField(), joint)
    end
    systems = map(boundary -> boundary.space, traced)
    operation = CanonicalAtom(ptrace, (A, systems, retained), space, default_signature(space))
    return retain_joint_scope(CanonicalExpr(operation), scope)
end

function realize_partial_trace(atom, spectators)
    operation = realize_atom(atom)
    isempty(spectators) && return operation
    factors = (map(first, tensor_factors(domain(operation)))..., spectators...)
    joint = indexed_tensor(map(space -> space => space, factors)...; field=ComplexField())
    space = End(ComplexField(), joint)
    return Map(realize_partial_trace, (operation, spectators), space, default_signature(space), ())
end

function partial_trace_atom(A)
    A.method === identity || return nothing
    atom = only(A.arguments)
    return atom isa CanonicalLeaf && atom.method === ptrace ? atom : nothing
end

function partial_trace_source(A)
    atom = partial_trace_atom(A)
    return atom === nothing ? nothing : first(atom.arguments)
end

function show_constructed(io::IO, ::typeof(ptrace), value::CanonicalLeaf)
    A, systems, _ = value.arguments
    print(io, "ptrace(")
    show(io, A)
    print(io, ", ")
    length(systems) > 1 && print(io, '(')
    join(io, map(display_space_label, systems), ", ")
    length(systems) > 1 && print(io, ')')
    print(io, ')')
end

function show_latex_partial_trace(io, value)
    A, systems, _ = value.arguments
    print(io, raw"\operatorname{Tr}_{")
    for (index, system) in pairs(systems)
        index == 1 || print(io, ',')
        show_latex_system(io, system)
    end
    print(io, raw"}\!\left(")
    show_quantum_latex(io, A)
    print(io, raw"\right)")
end

trace_selector_space(space::AbstractSpace) = space
trace_selector_space(algebra::CanonicalAlgebra) = algebra.space
trace_selector_space(selector) =
    throw(ArgumentError("partial trace selectors must be bound algebras or their Hilbert spaces"))

"""
    ptrace(A, system; relations=Relations(), max_terms=4096)
    ptrace(A, systems::Tuple; relations=Relations(), max_terms=4096)

Trace out the selected systems of a canonical endomorphism. Select each
system by its bound algebra or Hilbert space. An empty tuple returns `A`,
and selecting every exposed system returns `tr(A)`.
"""
ptrace(A::CanonicalExpr, system; kwargs...) = ptrace(A, (system,); kwargs...)

function ptrace(A::CanonicalExpr, selectors::Tuple;
                relations::Relations=Relations(), max_terms::Integer=4096)
    return partial_trace(A, selectors, relations, max_terms, trace_simplification_context(A, relations, max_terms))
end

function partial_trace(A, selectors, relations, max_terms, context)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    scoped_relations = quantum_rewrite_relations(A, relations)
    boundaries = validate_quantum_trace(A, scoped_relations)
    systems = map(trace_selector_space, selectors)
    allunique(systems) || throw(ArgumentError("partial trace systems must be distinct"))
    all(system -> any(boundary -> isequal(boundary.space, system), boundaries), systems) ||
        throw(ArgumentError("a partial trace system is absent from the endomorphism"))
    isempty(systems) && return A

    length(systems) == length(boundaries) && return tr(A; relations, max_terms)
    atom = partial_trace_atom(A)
    if atom !== nothing
        original, previous, _ = atom.arguments
        return partial_trace(original, (previous..., systems...), relations, max_terms, context)
    end

    relations = scoped_relations
    context = nested_simplification_context(context; scope=A.algebra, relations)
    traced = filter(boundary -> boundary.space in systems, boundaries)
    retained = filter(boundary -> !(boundary.space in systems), boundaries)
    direct = contract_quantum_trace(A, boundaries, retained, relations, max_terms; distribute=true, context)
    direct === nothing || return direct
    scope = trace_retained_scope(A.algebra, retained)
    operand = trace_scoped_operand(A, relations)
    terms = trace_factor_terms(operand, relations, max_terms, context)
    if terms !== nothing
        coefficients = try
            contract_trace_terms(terms, traced, A.algebra, relations, max_terms, context; require_existence=false)
        catch error
            error isa InfiniteIdentityTrace || rethrow()
            throw(ArgumentError("the identity on an infinite-dimensional space has divergent trace"))
        end
        if coefficients !== nothing
            return retained_trace_operator(terms, coefficients, retained, scope, relations, context)
        end
    end
    return unresolved_partial_trace(A, traced, retained, scope, relations)
end
