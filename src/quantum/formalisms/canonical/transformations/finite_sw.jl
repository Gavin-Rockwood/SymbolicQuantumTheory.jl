function sw_basis_dimension(family, limit)
    dimension = basis_known_dimension(family.space)
    axes = finite_basis_axes(family)
    if axes === nothing
        dimension !== nothing && 0 < dimension <= limit ||
            throw(ArgumentError("provide a complete finite basis within max_terms entries"))
        return big(dimension)
    end
    cardinality = big(1)
    for axis in axes
        cardinality *= count_spectral_labels(axis, div(limit, cardinality))
    end
    (dimension === nothing || dimension == cardinality) ||
        throw(ArgumentError("the declared basis and Hilbert space dimensions disagree"))
    return cardinality
end

sw_label_count(labels) =
    cartesian_label_axes(labels) ? prod(axis -> big(explicit_basis_order_size(axis)), labels) :
    big(explicit_basis_order_size(labels))

function sw_complete_basis(basis, labels, max_terms)
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    bases = basis isa BoundQuantumFamily ? (basis,) : basis
    bases isa Tuple{Vararg{BoundQuantumFamily}} && !isempty(bases) ||
        throw(ArgumentError("supply a complete finite orthonormal basis"))
    families = map(finite_basis_family ∘ matrix_family, bases)
    dimension = big(1)
    limit = isqrt(big(max_terms))
    for family in families
        dimension *= sw_basis_dimension(family, div(limit, dimension))
    end
    dimension <= limit || throw(ArgumentError("the complete matrix exceeds max_terms entries"))
    if labels !== nothing
        count = if basis isa Tuple && labels isa Tuple && all(local_label_selection, labels)
            prod(sw_label_count, labels; init=big(1))
        else
            sw_label_count(labels)
        end
        count == dimension ||
            throw(ArgumentError("Schrieffer–Wolff labels must select the entire nonempty basis"))
    end
    selection = prepare_matrix_states(basis, labels)
    0 < length(selection.states) == dimension ||
        throw(ArgumentError("Schrieffer–Wolff labels must select the entire nonempty basis"))
    return selection
end

sw_depends_on(value, parameter) = false
sw_depends_on(value::Complex, parameter) =
    sw_depends_on(real(value), parameter) || sw_depends_on(imag(value), parameter)
sw_depends_on(value::Symbolics.Num, parameter) =
    any(variable -> isequal(Symbolics.value(parameter), variable), Symbolics.get_variables(value))

function sw_check_parameter(parameter, matrices...)
    parameter isa Symbolics.Num && !is_concrete_scalar(parameter) || return nothing
    any(matrix -> any(value -> sw_depends_on(value, parameter), matrix), matrices) &&
        throw(ArgumentError("Schrieffer–Wolff coefficients must be independent of the perturbation parameter"))
    return nothing
end

function sw_matrix(A, selection, relations)
    require_quantum_role(A, :operator, relations)
    check_operator_matrix_endpoints(A, selection.boundaries, selection.boundaries)
    return quantum_matrix_elements(selection.states, selection.states) do bra, ket
        element = simplify(unchecked_quantum_product(bra, A, ket), relations)
        element isa Number && (!is_concrete_scalar(element) || isfinite(element)) ||
            throw(ArgumentError("Schrieffer–Wolff requires resolved finite scalar matrix elements"))
        return basis_reduce(element)
    end
end

function sw_check_hermitian(M, name)
    for col in axes(M, 2), row in 1:col
        iszero(basis_reduce(M[row, col] - conj(M[col, row]))) ||
            throw(ArgumentError("$name must be Hermitian in the selected basis"))
    end
end

sw_product_entry(A, B, row, col) = sum((A[row, k] * B[k, col] for k in axes(A, 2)); init=0)

sw_commutator(A, B) =
    map_rows_cols(axes(A, 1), axes(A, 2)) do row, col
        basis_reduce(sw_product_entry(A, B, row, col) - sw_product_entry(B, A, row, col))
    end

function sw_generator(R, energies, blocks, relations)
    S = Matrix{Number}(undef, size(R)...)
    fill!(S, 0)
    for col in axes(R, 2), row in 1:col-1
        numerator = basis_reduce(R[row, col])
        (isequal(blocks[row], blocks[col]) || iszero(numerator)) && continue
        gap = basis_reduce(energies[row] - energies[col])
        if is_concrete_scalar(gap) && !isfinite(gap)
            throw(ArgumentError("the cross-block energy gap must be finite"))
        end
        quotient = guarded_divide(numerator, gap, relations)
        if quotient isa ScalarQuotient &&
           condition_status(Assumption(-gap, Nonzero()), relations) === Established
            quotient = guarded_divide(-numerator, -gap, relations)
        end
        quotient isa ScalarQuotient &&
            throw(ArgumentError("unresolved cross-block energy gap $gap. Supply a Nonzero assumption or retain the coupled states in one block"))
        value = gap isa Union{Integer,Rational} ? numerator * inv(gap // 1) : quotient
        is_concrete_scalar(value) && !isfinite(value) &&
            throw(ArgumentError("the cross-block generator coefficient must be finite"))
        S[row, col] = basis_reduce(value)
        S[col, row] = -conj(S[row, col])
    end
    return S
end

function sw_operator(M, selection)
    states = selection.states
    terms = CanonicalExpr[]
    for col in axes(M, 2), row in axes(M, 1)
        coefficient = basis_reduce(M[row, col])
        iszero(coefficient) && continue
        push!(terms, coefficient * (states[row] * states[col]'))
    end
    return isempty(terms) ? 0 * (first(states) * first(states)') : reduce(+, terms)
end


function sw_normalize_matrix(M, degree)
    reduced = map(basis_reduce, M)
    all(value -> !is_concrete_scalar(value) || isfinite(value), reduced) ||
        throw(ArgumentError("nonfinite Schrieffer–Wolff matrix coefficient at degree $degree"))
    return reduced
end

function sw_equal_matrix(A, B, _degree, scale=B)
    return all(zip(A, B, scale)) do (a, b, reference)
        difference = basis_reduce(a - b)
        iszero(difference) && return true
        if (a isa AbstractFloat || b isa AbstractFloat || reference isa AbstractFloat ||
            difference isa Complex{<:AbstractFloat}) && all(is_concrete_scalar, (a, b, reference))
            magnitude = max(abs(a), abs(b), abs(reference))
            return abs(difference) <= 64 * eps(typeof(float(real(difference)))) * magnitude
        end
        return false
    end
end

function sw_finite_backend(H, selection, ids, relations, max_terms)
    energies = [H[i, i] for i in axes(H, 1)]
    same_block = [isequal(i, j) for i in ids, j in ids]
    function split(M, degree)
        kept = [same_block[i, j] ? M[i, j] : 0 for i in axes(M, 1), j in axes(M, 2)]
        return kept, sw_normalize_matrix(M - kept, degree)
    end
    # The finite entry limit applies to matrix size. Series operations have a separate budget.
    return (; normalize=sw_normalize_matrix, bracket=(A, B, _) -> sw_commutator(A, B),
            split, solve=(R, _) -> sw_generator(R, energies, ids, relations),
            equal=sw_equal_matrix, adjoint=adjoint,
            max_terms=max(4096, max_terms), output=M -> sw_operator(M, selection),
            input=A -> sw_matrix(A, selection, relations))
end
