function matrix_family(basis::BoundQuantumFamily)
    family = basis.family
    family isa DeclaredBasisFamily && family.orthonormal ||
        throw(ArgumentError("operator matrices require a declared orthonormal family"))
    return family
end

function default_matrix_axes(family)
    axes = family.reference.kind === :basis ? finite_basis_axes(family) : nothing
    axes === nothing && throw(ArgumentError("provide explicit finite labels for an infinite, unknown, or incomplete basis"))
    return axes
end

function default_matrix_labels(family, axes)
    labels = ordered_basis_product(axes)
    check_basis_labels(family, labels)
    basis_order_complete(family, labels, labels) ||
        throw(ArgumentError("the default order is incomplete; provide explicit finite labels"))
    return labels
end

function matrix_family_labels(family, order)
    order === nothing && return default_matrix_labels(family, default_matrix_axes(family))
    return selected_family_labels(family, order)
end

matrix_basis_state(basis, label) = basis(label...)

function prepare_matrix_states(basis::BoundQuantumFamily, order=nothing)
    family = matrix_family(basis)
    labels = matrix_family_labels(family, order)
    return (; states=map(label -> matrix_basis_state(basis, label), labels),
            boundaries=(family_boundary(family),))
end

local_label_selection(order) = order isa AbstractVector || cartesian_label_axes(order)

function joint_matrix_labels(families, order)
    if order === nothing
        # Check every axis is finite before enumerating any of them.
        axes = map(default_matrix_axes, families)
        local_labels = map(default_matrix_labels, families, axes)
        return ordered_basis_product(local_labels)
    end
    if order isa Tuple && !isempty(order) && all(local_label_selection, order)
        length(order) == length(families) ||
            throw(ArgumentError("a Cartesian selection needs one finite label selection per system"))
        return ordered_basis_product(map(matrix_family_labels, families, order))
    end
    labels = map(explicit_basis_labels(order)) do label
        label isa Tuple && length(label) == length(families) ||
            throw(ArgumentError("each joint label must give one label per system in factor order"))
        return map(basis_index_tuple, label)
    end
    allunique(labels) || throw(ArgumentError("a basis order cannot contain duplicate labels"))
    for (column, family) in pairs(families)
        check_basis_labels(family, unique_declarations(map(label -> label[column], labels)))
    end
    return labels
end

function prepare_matrix_states(bases::Tuple{Vararg{BoundQuantumFamily}}, order=nothing)
    isempty(bases) && throw(ArgumentError("a joint basis requires at least one family"))
    families = map(matrix_family, bases)
    boundaries = map(family_boundary, families)
    allunique(map(boundary -> boundary.space, boundaries)) ||
        throw(DimensionMismatch("the factors of a joint basis must be on distinct systems"))
    labels = joint_matrix_labels(families, order)
    states = map(labels) do indices
        foldl(*, map(matrix_basis_state, bases, indices))
    end
    return (; states, boundaries)
end

prepare_matrix_states(selection, order=nothing) =
    throw(ArgumentError("select an orthonormal family or an ordered tuple of families"))
