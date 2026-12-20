map_rows_cols(f, rows, cols) = [f(row, col) for row in rows, col in cols]

function quantum_matrix_elements(f, target_states, source_states)
    bras = map(adjoint, target_states)
    return map_rows_cols(f, bras, source_states)
end

function basis_overlap_matrix(algebra, target, source, rows, cols)
    target_states = map(label -> target(label...), rows)
    source_states = map(label -> source(label...), cols)
    return quantum_matrix_elements(target_states, source_states) do bra, ket
        simplify(bra * ket, algebra)
    end
end

exact_basis_scalar(value) = false
exact_basis_scalar(value::Union{Integer,Rational}) = isfinite(value)
exact_basis_scalar(value::Complex) = exact_basis_scalar(real(value)) && exact_basis_scalar(imag(value))
exact_basis_scalar(value::Symbolics.Num) = exact_basis_scalar(Symbolics.value(value))
function exact_basis_scalar(value::SymbolicUtils.BasicSymbolic)
    SymbolicUtils.isconst(value) && return exact_basis_scalar(Symbolics.value(value))
    return TermInterface.iscall(value) ? all(exact_basis_scalar, TermInterface.arguments(value)) :
           SymbolicUtils.issym(value)
end

basis_widen(value) = value
basis_widen(value::Union{Integer,Rational}) = big(value)
basis_widen(value::Complex) = complex(basis_widen(real(value)), basis_widen(imag(value)))

basis_reduce(value) = normalize_quantum_scalar(value)
function basis_reduce(value::Symbolics.Num)
    reduced = Symbolics.simplify(value; expand=true)
    literal = Symbolics.value(reduced)
    return literal isa Number ? normalize_quantum_scalar(literal) : reduced
end
function basis_reduce(value::Complex)
    real_part, imaginary_part = basis_reduce(real(value)), basis_reduce(imag(value))
    return iszero(imaginary_part) ? real_part : complex(real_part, imaginary_part)
end

function basis_exact_equal(left, right)
    difference = basis_reduce(basis_widen(left) - basis_widen(right))
    return exact_basis_scalar(difference) && iszero(difference)
end

basis_product_entry(left, right, row, col) =
    sum((basis_widen(left[row, k]) * basis_widen(right[k, col]) for k in axes(left, 2)); init=0)

function check_basis_unitarity(matrix::AbstractMatrix)
    n, m = size(matrix)
    n == m || throw(DimensionMismatch("a complete change of basis must be square"))
    all(exact_basis_scalar, matrix) ||
        throw(ArgumentError("a change of basis requires exact scalar overlaps"))
    reversed = adjoint(matrix)
    for col in axes(matrix, 2), row in axes(matrix, 1)
        expected = Int(row == col)
        basis_exact_equal(basis_product_entry(reversed, matrix, row, col), expected) &&
            basis_exact_equal(basis_product_entry(matrix, reversed, row, col), expected) ||
            throw(ArgumentError("the supplied overlaps do not establish a unitary change of basis"))
    end
    return matrix
end

function check_partial_basis_overlaps(matrix)
    isempty(matrix) && throw(ArgumentError("a partial overlap table needs at least one entry"))
    all(exact_basis_scalar, matrix) || throw(ArgumentError("overlap laws require exact scalars"))
    for entries in Iterators.flatten((eachrow(matrix), eachcol(matrix)))
        norm = basis_reduce(sum((abs2(basis_widen(value)) for value in entries); init=0))
        norm isa Real && is_concrete_scalar(norm) && norm > 1 &&
            throw(ArgumentError("a partial overlap row or column has squared norm greater than one"))
    end
    return nothing
end

function basis_operator_matrix(algebra, operator, states)
    matrix = Matrix{Any}(undef, length(states), length(states))
    try
        quantum_role(operator) === :operator || return nothing
        for col in eachindex(states), row in eachindex(states)
            value = simplify(states[row]' * operator * states[col], algebra)
            exact_basis_scalar(value) || return nothing
            matrix[row, col] = value
        end
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
    return matrix
end

function basis_operator_candidates(algebra, target, source)
    members = getfield(algebra, :_members)
    actions = (rule.operator for rule in algebra.actions if rule isa BasisActionRule &&
               rule.operator !== nothing &&
               (rule.family === target || rule.family === source))
    candidates = (values(members.operators)..., values(members.derived)..., actions...)
    return unique_declarations(candidates)
end

function check_basis_operator_actions(algebra, target, source, rows, cols, matrix)
    target_states = map(label -> target(label...), rows)
    source_states = map(label -> source(label...), cols)
    for operator in basis_operator_candidates(algebra, target, source)
        target_action = basis_operator_matrix(algebra, operator, target_states)
        target_action === nothing && continue
        source_action = basis_operator_matrix(algebra, operator, source_states)
        source_action === nothing && continue
        for col in axes(matrix, 2), row in axes(matrix, 1)
            left = basis_product_entry(target_action, matrix, row, col)
            right = basis_product_entry(matrix, source_action, row, col)
            basis_exact_equal(left, right) ||
                throw(ArgumentError("the supplied overlaps contradict the declared action of $operator"))
        end
    end
    return nothing
end

overlap_callback_label(indices) = length(indices) == 1 ? only(indices) : indices

function finite_overlap_data(data, rows, cols)
    if data isa AbstractMatrix
        size(data) == (length(rows), length(cols)) ||
            throw(DimensionMismatch("the overlap table does not match the basis orders"))
        return Matrix(data)
    end
    if data isa Tuple
        length(data) == length(rows) && all(row -> row isa Tuple && length(row) == length(cols), data) ||
            throw(DimensionMismatch("the overlap table does not match the basis orders"))
        return [data[i][j] for i in eachindex(rows), j in eachindex(cols)]
    end
    return map_rows_cols(rows, cols) do row, col
        i, j = overlap_callback_label(row), overlap_callback_label(col)
        applicable(data, i, j) || throw(ArgumentError("expected an overlap table or a callable of two labels"))
        data(i, j)
    end
end
