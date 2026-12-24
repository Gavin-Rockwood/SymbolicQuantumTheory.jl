import LinearAlgebra: Hermitian, Diagonal, eigen

"""
    purity(ρ; relations=Relations(), max_terms=4096)

Compute `tr(ρ * ρ)` for a density operator by symbolic contraction. The
caller supplies the density operator. An unresolved contraction remains a
symbolic trace.
"""
function purity(ρ::CanonicalExpr; relations::Relations=Relations(), max_terms::Integer=4096)
    square = ρ * ρ
    relations = quantum_rewrite_relations(square, relations)
    trace = tr(square; relations, max_terms)
    trace isa HeldTrace || return trace
    context = trace_simplification_context(square, relations, max_terms)
    return simplify_held_trace(trace, relations, max_terms, context; distribute=max_terms > 0)
end

finite_spectral_number(x) = x isa Number && is_concrete_scalar(x) && isfinite(x)

function spectral_coefficient(term, relations, context)
    scalars, factors = term.method === (*) ? partition_trace_factors(term.arguments) : ((), (term,))
    isempty(factors) && return nothing, term
    weight = isempty(scalars) ? 1 : trace_scalar_value(
        retain_joint_scope(foldl(*, scalars), term.algebra), relations, context)
    return weight, retain_joint_scope(quantum_rebuild(*, factors), term.algebra)
end

function projector_summands(A, relations, max_terms, context)
    terms = Tuple{Number,CanonicalExpr}[]
    function collect_summands(term, coefficient)
        term = retain_joint_scope(term, A.algebra)
        if term.method === (+)
            return all(child -> collect_summands(child, coefficient), term.arguments)
        elseif term.method === (-)
            return collect_summands(only(term.arguments), -coefficient)
        end
        scale, word = spectral_coefficient(term, relations, context)
        finite_spectral_number(scale) || return false
        if word.method === (+)
            return collect_summands(word, coefficient * scale)
        end
        length(terms) < isqrt(big(max_terms)) || return false
        push!(terms, (coefficient * scale, word))
        return true
    end
    return collect_summands(A, 1) ? terms : nothing
end

function orthogonal_projector_weights(A, boundaries, relations, max_terms, context)
    state = quantum_dyad_state(A, relations)
    state !== nothing && permitted(state, Normalized(), relations) && return [1]
    terms = projector_summands(A, relations, max_terms, context)
    terms === nothing && return nothing
    states = CanonicalExpr[]
    weights = Real[]
    for (weight, projector) in terms
        same_joint_boundaries(quantum_endpoint_data(projector).inputs, boundaries) || return nothing
        parts = trace_rank_one_parts(projector, relations)
        parts === nothing && return nothing
        ket, bra = parts
        for previous in states
            overlap = trace_scalar_value(bra * previous, relations, context)
            finite_spectral_number(overlap) && iszero(overlap) || return nothing
            reverse_overlap = trace_scalar_value(lazy_quantum_adjoint(previous) * ket, relations, context)
            finite_spectral_number(reverse_overlap) && iszero(reverse_overlap) || return nothing
        end
        dual = lazy_quantum_adjoint(ket)
        isequal(dual, bra) || isequal(simplify_trace_expression(dual, relations, context),
                                      simplify_trace_expression(bra, relations, context)) || return nothing
        norm_sq = trace_rank_one(projector, relations, context)
        finite_spectral_number(weight) && finite_spectral_number(norm_sq) || return nothing
        value = weight * norm_sq
        isreal(value) && isfinite(value) || return nothing
        push!(states, ket)
        push!(weights, real(value))
    end
    return weights
end

function check_spectral_options(max_terms, atol)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    finite_spectral_number(atol) && atol isa Real && atol >= 0 ||
        throw(ArgumentError("atol must be a finite nonnegative real number"))
    return nothing
end

function count_spectral_labels(axis, limit)
    count = 0
    for _ in axis
        count == limit && throw(ArgumentError("the complete matrix exceeds max_terms entries"))
        count += 1
    end
    count > 0 || throw(ArgumentError("the complete matrix must be nonempty"))
    return count
end

function finite_hermitian_eigen(A, basis, boundaries, relations, max_terms, atol)
    bases = basis isa BoundQuantumFamily ? (basis,) : basis
    bases isa Tuple{Vararg{BoundQuantumFamily}} && !isempty(bases) ||
        throw(ArgumentError("supply a complete finite orthonormal basis"))
    families = map(matrix_family, bases)
    same_joint_boundaries(map(family_boundary, families), boundaries) ||
        throw(DimensionMismatch("the basis must cover the operator's support"))
    sizes = map(finite_family_domain_sizes, families)
    if all(size -> size !== nothing && all(!isnothing, size), sizes)
        dimension = prod(big(size) for local_sizes in sizes for size in local_sizes)
        0 < dimension^2 <= max_terms ||
            throw(ArgumentError("the complete matrix is empty or exceeds max_terms entries"))
    end
    axes = map(default_matrix_axes, families)
    dimension = big(1)
    limit = isqrt(big(max_terms))
    for local_axes in axes, axis in local_axes
        remaining = div(limit, dimension)
        count = count_spectral_labels(axis, remaining)
        dimension *= count
    end
    limit > 0 || throw(ArgumentError("the complete matrix exceeds max_terms entries"))
    entries = operator_matrix(A, basis; relations)
    all(finite_spectral_number, entries) ||
        throw(ArgumentError("the complete matrix must have concrete finite entries"))
    matrix = ComplexF64.(entries)
    all(isfinite, matrix) ||
        throw(ArgumentError("the matrix entries must be representable as finite ComplexF64 values"))
    all(x -> abs(x) <= atol, matrix - matrix') ||
        throw(ArgumentError("the finite matrix must be Hermitian"))
    return eigen(Hermitian(matrix / 2 + matrix' / 2))
end

"""
    entropy(ρ; base=2, basis=nothing, relations=Relations(), max_terms=4096, atol=1e-12)

Compute the von Neumann entropy of a positive, trace-one operator.
Normalized projectors and orthogonal projector mixtures admit a direct
spectrum, with zero eigenvalues contributing zero. Otherwise provide a
complete finite orthonormal `basis` accepted by `operator_matrix`.
The matrix path diagonalizes a numerical Hermitian matrix and uses
`atol` for Hermiticity, positivity and trace-one checks. The matrix
may have at most `max_terms` entries.
"""
function entropy(ρ::CanonicalExpr; base=2, basis=nothing, relations::Relations=Relations(),
                 max_terms::Integer=4096, atol=1e-12)
    check_spectral_options(max_terms, atol)
    finite_spectral_number(base) && base isa Real && base > 0 && base != 1 ||
        throw(ArgumentError("the logarithm base must be finite, positive and different from one"))
    relations = quantum_rewrite_relations(ρ, relations)
    boundaries = validate_quantum_trace(ρ, relations)
    weights = if basis === nothing
        context = trace_simplification_context(ρ, relations, max_terms)
        weight, word = spectral_coefficient(ρ, relations, context)
        if finite_spectral_number(weight) && quantum_identity_operand(word)
            dimensions = map(boundary -> trace_dimension(boundary, ρ.algebra, relations, 0), boundaries)
            all(d -> d !== nothing && d > 0, dimensions) ||
                throw(ArgumentError("the identity requires a known finite dimension"))
            dimension = prod(big, dimensions)
            isreal(weight) && real(weight) > 0 ||
                throw(ArgumentError("a density operator must be positive"))
            tolerance = real(weight) isa Union{Integer,Rational} ? 0 : atol
            abs(real(weight) * dimension - 1) <= tolerance ||
                throw(ArgumentError("a density operator requires trace one"))
            return -(real(weight) * dimension) * log(real(weight)) / log(base)
        end
        values = orthogonal_projector_weights(ρ, boundaries, relations, max_terms, context)
        values === nothing &&
            throw(ArgumentError("the spectrum is unresolved; supply a complete finite orthonormal basis"))
        values
    else
        finite_hermitian_eigen(ρ, basis, boundaries, relations, max_terms, atol).values
    end
    tolerance = all(x -> x isa Union{Integer,Rational}, weights) ? 0 : atol
    all(x -> x >= -tolerance, weights) ||
        throw(ArgumentError("a density operator must be positive"))
    abs(sum(weights) - 1) <= tolerance ||
        throw(ArgumentError("a density operator requires trace one"))
    return sum(x -> x > 0 && x != 1 ? -x * log(x) / log(base) : zero(float(x)), weights)
end

"""
    spectral_function(f, A, basis; relations=Relations(), max_terms=4096, atol=1e-12)

Return the canonical operator `f(A)` assembled in a complete finite orthonormal
`basis` accepted by `operator_matrix`. The operator must be Hermitian
within `atol`. The matrix may have at most `max_terms` entries.
"""
function spectral_function(f, A::CanonicalExpr, basis; relations::Relations=Relations(),
                           max_terms::Integer=4096, atol=1e-12)
    check_spectral_options(max_terms, atol)
    relations = quantum_rewrite_relations(A, relations)
    boundaries = validate_quantum_trace(A, relations)
    decomposition = finite_hermitian_eigen(A, basis, boundaries, relations, max_terms, atol)
    values = map(f, decomposition.values)
    all(finite_spectral_number, values) ||
        throw(ArgumentError("the function must be finite and numeric at every eigenvalue"))
    matrix = decomposition.vectors * Diagonal(values) * decomposition.vectors'
    states = prepare_matrix_states(basis).states
    terms = CanonicalExpr[matrix[row, col] * (states[row] * states[col]')
                          for row in eachindex(states) for col in eachindex(states)
                          if !iszero(matrix[row, col])]
    isempty(terms) && return 0 * (first(states) * first(states)')
    return ordered_sum(terms, merge_quantum_algebra(A.algebra, matrix_selection_scope(basis)))
end
