function finite_basis_family(algebra, name::Symbol)
    families = getfield(algebra, :_members).families
    haskey(families, name) || throw(ArgumentError("unknown basis $name"))
    return finite_basis_family(getproperty(families, name))
end

function finite_basis_family(family)
    family isa DeclaredBasisFamily && family.reference.kind === :basis ||
        throw(ArgumentError("a complete orthonormal basis declaration is required"))
    return family
end

function check_basis_compatibility(target, source)
    isequal(target.space, source.space) ||
        throw(DimensionMismatch("the bases must belong to the same Hilbert space"))
    target_pairing = target.states === nothing ? pairing_data(target.space) : canonical_role(target.states).pairing
    source_pairing = source.states === nothing ? pairing_data(source.space) : canonical_role(source.states).pairing
    isequal(target_pairing, source_pairing) ||
        throw(DimensionMismatch("the bases must use the same Hilbert pairing"))
    return nothing
end

function finite_basis_axis(axis)
    axis isa Tuple && length(axis) == 2 && first(axis) === :value || return nothing
    key = last(axis)
    key isa Tuple || return nothing
    key === (:empty_range,) && return ()
    if length(key) == 2 && first(key) === :tuple
        labels = last(key)
        return basis_domain_size(labels) === nothing ? nothing : Tuple(unique(labels))
    end
    if length(key) == 6 && first(key) === :range
        _, lower, step, upper, half_lattice, terminal_lattice = key
        lower, step, upper = map(Symbolics.value, (lower, step, upper))
        all(value -> value isa Union{Integer,Rational}, (lower, step, upper)) || return nothing
        domain = FamilyRange(lower, step, upper, half_lattice, terminal_lattice)
        return Iterators.filter(label -> family_domain_accepts(domain, label), lower:step:upper)
    end
    return nothing
end

function finite_basis_axes(family)
    axes = map(finite_basis_axis, family.reference.schema)
    return any(isnothing, axes) ? nothing : axes
end

function ordered_basis_product(axes)
    indices = ((),)
    for labels in axes
        indices = Tuple((prefix..., label) for prefix in indices for label in labels)
    end
    return indices
end

function finite_basis_indices(family)
    axes = finite_basis_axes(family)
    return axes === nothing ? nothing : ordered_basis_product(axes)
end

function basis_index_tuple(label)
    indices = label isa Tuple ? label : (label,)
    values = map(Symbolics.value, indices)
    all(value -> value isa Union{Symbol,Integer,Rational} && !(value isa Bool), values) ||
        throw(ArgumentError("a finite basis order needs concrete labels"))
    return values
end

function explicit_basis_order_size(order)
    order isa Union{Tuple,AbstractVector} &&
        Base.IteratorSize(typeof(order)) isa Union{Base.HasLength,Base.HasShape} ||
        throw(ArgumentError("a basis order must be a finite tuple or vector of labels"))
    if order isa AbstractRange
        size = basis_domain_size(order)
        size === nothing || return size
    end
    return length(order)
end

function explicit_basis_labels(order)
    0 <= explicit_basis_order_size(order) <= typemax(Int) ||
        throw(ArgumentError("the basis order has too many labels to materialize"))
    return Tuple(order)
end

function check_basis_labels(family, labels)
    allunique(labels) || throw(ArgumentError("a basis order cannot contain duplicate labels"))
    for label in labels
        applicable(family.check_labels, label...) || throw(ArgumentError("incorrect number of basis indices"))
        family.check_labels(label...)
    end
    return labels
end

function basis_order_complete(family, labels, expected=nothing)
    dimension = basis_known_dimension(family.space)
    expected === nothing && (expected = finite_basis_indices(family))
    complete = expected === nothing ? dimension !== nothing && dimension == length(labels) :
               issetequal(expected, labels)
    return complete && (dimension === nothing || dimension == length(labels))
end

function basis_order(family, order; complete=true)
    expected = nothing
    if order === nothing
        expected = finite_basis_indices(family)
        expected === nothing &&
            throw(ArgumentError("provide a complete order for a basis without a finite default enumeration"))
        labels = expected
    else
        labels = map(basis_index_tuple, explicit_basis_labels(order))
    end
    check_basis_labels(family, labels)
    (!complete || basis_order_complete(family, labels, expected)) ||
        throw(ArgumentError("the labels must enumerate the complete basis"))
    return labels
end

function family_boundary(family)
    pairing = family.states === nothing ? pairing_data(family.space) : canonical_role(family.states).pairing
    return CanonicalBoundary(family.space, pairing, false)
end

cartesian_label_axes(order) =
    order isa Tuple && !isempty(order) && all(axis -> axis isa AbstractVector, order)

function selected_family_labels(family, order; max_labels=nothing)
    if cartesian_label_axes(order)
        length(order) == length(family.reference.schema) ||
            throw(ArgumentError("a Cartesian selection needs one finite list per family index"))
        sizes = map(explicit_basis_order_size, order)
        any(iszero, sizes) && return ()
        max_labels === nothing || prod(big, sizes) <= max_labels ||
            throw(ArgumentError("the basis selection exceeds max_terms"))
        ordered = ordered_basis_product(map(explicit_basis_labels, order))
    else
        max_labels === nothing || explicit_basis_order_size(order) <= max_labels ||
            throw(ArgumentError("the basis selection exceeds max_terms"))
        ordered = explicit_basis_labels(order)
    end
    return check_basis_labels(family, map(basis_index_tuple, ordered))
end

label_domain_at(domain, prefix) = domain
label_domain_at(domain::Function, prefix) = domain(prefix...)

function enumerate_finite_labels!(labels, domains, prefix, limit, finite_axis)
    position = length(prefix) + 1
    if position > length(domains)
        length(labels) < limit || throw(ArgumentError("the bound sum exceeds max_terms"))
        push!(labels, prefix)
        return true
    end
    axis = finite_axis(label_domain_at(domains[position], prefix))
    axis === nothing && return false
    for label in axis
        enumerate_finite_labels!(labels, domains, (prefix..., label), limit, finite_axis) || return false
    end
    return true
end
