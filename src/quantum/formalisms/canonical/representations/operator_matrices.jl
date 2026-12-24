matrix_selection_scope(selection::BoundQuantumFamily) = selection.algebra
matrix_selection_scope(selection::Tuple) =
    foldl(merge_quantum_algebra, map(matrix_selection_scope, selection); init=nothing)

function matrix_spectators(boundaries, active)
    return filter(boundary -> !any(item -> isequal(item, boundary), active), boundaries)
end

function check_operator_matrix_endpoints(operator, target, source)
    endpoints = quantum_endpoint_data(operator)
    !isempty(endpoints.inputs) && !isempty(endpoints.outputs) ||
        throw(ArgumentError("an operator matrix requires input and output Hilbert spaces"))
    all(input -> any(boundary -> isequal(input, boundary), source), endpoints.inputs) &&
        all(output -> any(boundary -> isequal(output, boundary), target), endpoints.outputs) ||
        throw(DimensionMismatch("the operator endpoints must match the selected matrix bases"))
    incoming = matrix_spectators(source, endpoints.inputs)
    outgoing = matrix_spectators(target, endpoints.outputs)
    same_joint_boundaries(incoming, outgoing) ||
        throw(DimensionMismatch("systems outside the operator must have matching input and output pairings"))
    return nothing
end

"""
    operator_matrix(A, target, source=target; labels=nothing, rows=nothing, cols=nothing, relations=Relations())

Return the matrix with target states along the rows and source states along
the columns. Supply `labels` for a shared ordered selection or `rows` and
`cols` for independent orders. Each omitted order requires a complete finite
basis or a sector selection (whose order is supplied by `occupation_labels`).
A tuple of ranges or vectors, such as `labels=(0:1, -2:2)`, selects
the Cartesian product of the axes with the first varying slowest. Use a
vector of tuples to select specific multi-index or joint labels in system
order. Each entry uses the full expression `A`, and unresolved matrix
elements remain symbolic.
"""
function operator_matrix(A::CanonicalExpr, target, source=target;
                         labels=nothing, rows=nothing, cols=nothing, relations::Relations=Relations())
    if labels !== nothing
        rows === nothing && cols === nothing ||
            throw(ArgumentError("use either labels or separate rows and cols orders"))
        rows = cols = labels
    end
    output = prepare_matrix_states(target, rows)
    input = target === source && rows === cols ? output : prepare_matrix_states(source, cols)
    check_operator_matrix_endpoints(A, output.boundaries, input.boundaries)
    scope = merge_quantum_algebra(matrix_selection_scope(target), matrix_selection_scope(source))
    merge_quantum_algebra(A.algebra, scope)
    if sector_zero_block(A, target, source, relations)
        return zeros(Int, length(output.states), length(input.states))
    end
    return quantum_matrix_elements(output.states, input.states) do bra, ket
        simplify(unchecked_quantum_product(bra, A, ket), relations)
    end
end
