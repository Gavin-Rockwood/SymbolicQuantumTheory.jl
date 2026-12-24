function basis_orders(target, source, rows, cols; complete=true)
    a, b = finite_basis_family(target.family), finite_basis_family(source.family)
    check_basis_compatibility(a, b)
    algebra = merge_quantum_algebra(target.algebra, source.algebra)
    return algebra, a, b, basis_order(a, rows; complete), basis_order(b, cols; complete)
end

function verified_basis_matrix(algebra, target, source, rows, cols)
    declared = declared_basis_overlap(algebra, target.reference.name, source.reference.name)
    declared === nothing && return nothing
    rule, reversed = declared
    a, b = reversed ? (rule.source, rule.target) : (rule.target, rule.source)
    isequal(a.reference, target.reference) && isequal(b.reference, source.reference) || return nothing
    rule_rows, rule_cols = reversed ? (rule.cols, rule.rows) : (rule.rows, rule.cols)
    length(rule_rows) == length(rows) && length(rule_cols) == length(cols) || return nothing
    row_positions = map(label -> findfirst(isequal(label), rule_rows), rows)
    col_positions = map(label -> findfirst(isequal(label), rule_cols), cols)
    (any(isnothing, row_positions) || any(isnothing, col_positions)) && return nothing
    return map_rows_cols(row_positions, col_positions) do i, j
        reversed ? conj(rule.data[j][i]) : rule.data[i][j]
    end
end

"""
    overlap_matrix(target, source; rows=nothing, cols=nothing)

Return the matrix of overlaps with the target basis along the rows and the
source basis along the columns. Unresolved entries remain quantum expressions.
Explicit orders use basis labels and may select subsets of either basis.
"""
function overlap_matrix(target::BoundQuantumFamily, source::BoundQuantumFamily; rows=nothing, cols=nothing)
    return basis_overlap_matrix(basis_orders(target, source, rows, cols; complete=false)...)
end

"""
    basis_change(target, source; rows=nothing, cols=nothing)

Return the exact, verified unitary matrix taking source coordinates to
target coordinates.
"""
function basis_change(target::BoundQuantumFamily, source::BoundQuantumFamily; rows=nothing, cols=nothing)
    algebra, a, b, rows, cols = basis_orders(target, source, rows, cols)
    verified = verified_basis_matrix(algebra, a, b, rows, cols)
    verified === nothing || return verified
    matrix = check_basis_unitarity(basis_overlap_matrix(algebra, a, b, rows, cols))
    check_basis_operator_actions(algebra, a, b, rows, cols, matrix)
    return matrix
end

basis_coordinate(value) = value
basis_coordinate(value::BigInt) = typemin(Int) <= value <= typemax(Int) ? Int(value) : value
function basis_coordinate(value::Rational{BigInt})
    n, d = basis_coordinate(numerator(value)), basis_coordinate(denominator(value))
    return n // d
end
basis_coordinate(value::Complex) = complex(basis_coordinate(real(value)), basis_coordinate(imag(value)))

# Exact arithmetic can produce coefficients too large to narrow to Int.
# Canonical expressions need immutable leaves, so wrap those symbolically.
function basis_literal(value)
    x = basis_coordinate(value)
    return x isa Union{BigInt,Rational{BigInt}} ? Symbolics.Num(x) : x
end
basis_literal(value::Complex) = complex(basis_literal(real(value)), basis_literal(imag(value)))

"""
    change_basis(coords, target, source; rows=nothing, cols=nothing)

Convert a vector of source coordinates to target coordinates.
"""
function change_basis(coords::Union{Tuple,AbstractVector}, target::BoundQuantumFamily,
                      source::BoundQuantumFamily; rows=nothing, cols=nothing)
    matrix = basis_change(target, source; rows, cols)
    length(coords) == size(matrix, 2) ||
        throw(DimensionMismatch("the vector must contain one coordinate per source basis vector"))
    columns = Tuple(coords)
    return [basis_coordinate(basis_reduce(sum((basis_widen(matrix[row, col]) * basis_widen(columns[col])
                                                for col in axes(matrix, 2)); init=0)))
            for row in axes(matrix, 1)]
end
