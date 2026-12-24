function check_density_diagonal(entry, relations)
    value = basis_reduce(related_quantum_scalar(entry, relations))
    condition = Assumption(value, Nonnegative())
    condition_status(condition, relations) === Contradicted &&
        throw(ArgumentError("a density operator requires nonnegative diagonal entries"))
    return nothing
end

function check_density_diagonals(A, boundaries, relations, max_terms, context)
    visit_trace_diagonals(A, boundaries, relations, Ref(big(max_terms))) do bases, labels
        for indices in Iterators.product(labels...)
            state = foldl(*, map((basis, label) -> basis(label...), bases, indices))
            check_density_diagonal(quantum_diagonal_entry(A, state, relations, context), relations)
        end
        return nothing
    end
    return nothing
end

"""
    density_conditions(operator; relations=Relations(), max_terms=4096)

Return the unresolved positivity, nonnegative weights, trace existence and
trace-one requirements for a canonical endomorphism. Contradictions raise
an error.
"""
function density_conditions(A::CanonicalExpr; relations::Relations=Relations(), max_terms::Integer=4096)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    relations = quantum_rewrite_relations(A, relations)
    boundaries = validate_quantum_trace(A, relations)
    condition = Assumption(A, Positive())
    assumes(relations, A, Not(condition.property)) &&
        throw(ArgumentError("density operator positivity is contradicted"))
    pending = quantum_positivity_conditions(A, relations)
    pending === nothing && (pending = (condition,))

    context = trace_simplification_context(A, relations, max_terms)
    value = unwrap_trace_scalar(checked_evaluate_quantum_trace(A, relations, max_terms; enumerate=true, context))
    quantum_dyad_state(A, relations) === nothing &&
        check_density_diagonals(A, boundaries, relations, max_terms, context)
    requirements = domain_conditions(value, relations)
    subject = comparable(value, 1) ? value : as_quantum_expression(value)
    equation_value = trace_scoped_scalar(subject, relations)
    check_trace_consistency(value, equation_value)
    scoped = equation_value === nothing ? value : equation_value
    if scoped isa Number && is_concrete_scalar(scoped)
        isone(scoped) || throw(ArgumentError("a density operator requires trace one"))
        return unique_declarations((pending..., requirements...))
    end
    return unique_declarations((pending..., requirements..., Equation(subject, 1)))
end

"""
    density(state_or_operator; relations=Relations(), max_terms=4096)

Construct the pure-state projector of a normalized ket. For an operator,
require established positivity and trace one and return the original
expression.
"""
function density(A::CanonicalExpr; relations::Relations=Relations(), max_terms::Integer=4096)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    if quantum_role(A, relations) === :ket
        permitted(A, Normalized(), relations) ||
            throw(ArgumentError("a pure density operator requires a normalized ket"))
        return A * A'
    end
    isempty(density_conditions(A; relations, max_terms)) ||
        throw(ArgumentError("density operator conditions are unresolved"))
    return A
end
