function resolution_axis(domain)
    # Only enumerate domains for which the basis backend can determine a size.
    basis_domain_size(domain) === nothing && return nothing
    return finite_basis_axis((:value, basis_domain_key(domain)))
end

function finite_family_domain_sizes(family)
    domains = values(family.index_domains)
    isempty(domains) && return nothing
    sizes = map(basis_domain_size, domains)
    any(i -> sizes[i] === nothing && !(domains[i] isa Function), eachindex(domains)) &&
        return nothing
    return sizes
end

# A collection of distinct valid basis labels is complete if its size is the
# dimension, or the product of the declared independent finite axis sizes.
function complete_resolution_size(family, count, relations)
    boundary = family_boundary(family)
    trace_space_infinite(boundary.space, boundary.pairing.field, relations) && return false
    dimension = basis_known_dimension(boundary.space)
    sizes = finite_family_domain_sizes(family)
    if sizes !== nothing && all(!isnothing, sizes)
        prod(big, sizes) == count || return false
        return dimension === nothing || dimension == count
    end
    return dimension !== nothing && dimension == count
end

function resolution_term(term, families, relations)
    negative = term.method === (-)
    negative && (term = only(term.arguments))
    term.method === (*) && length(term.arguments) in (2, 3) || return nothing
    terms = term.arguments
    coefficient = 1
    if length(terms) == 3
        slot = findfirst(terms) do factor
            factor.method === identity && only(factor.arguments) isa Number
        end
        slot === nothing && return nothing
        coefficient = only(terms[slot].arguments)
        belongs(coefficient, ComplexField()) || return nothing
        is_concrete_scalar(coefficient) && !isfinite(coefficient) && return nothing
        terms = (terms[1:slot-1]..., terms[slot+1:end]...)
    end
    ket, bra = terms
    ket.method === identity && bra.method === adjoint &&
        same_quantum_rule_form(ket, only(bra.arguments)) || return nothing
    atom = only(ket.arguments)
    atom isa CanonicalLeaf && atom.method === identity && length(atom.arguments) == 1 || return nothing
    label = only(atom.arguments)
    label isa BasisKetLabel || return nothing
    family = get(families, basis_name(label), nothing)
    family isa DeclaredBasisFamily && family.reference.kind === :basis &&
        family.orthonormal && family.states !== nothing || return nothing
    labels = try
        indices = basis_index_tuple(basis_indices(label))
        basis_ket_matches(family, atom, ket, indices) || return nothing
        indices
    catch error
        error isa Union{ArgumentError,DomainError} || rethrow()
        return nothing
    end
    isempty(domain_conditions(atom, relations)) || return nothing
    return (; family, labels, coefficient=negative ? -coefficient : coefficient)
end

function simplify_resolution_sum(expr, scope, relations)
    expr.method === (+) && length(expr.arguments) > 1 || return nothing
    systems = canonical_expression_systems(expr)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(scope, only(systems))
    algebra !== nothing && contraction_rules_only(algebra) || return nothing
    families = getfield(algebra, :_members).families
    reference = resolution_term(first(expr.arguments), families, relations)
    reference === nothing && return nothing
    complete_resolution_size(reference.family, length(expr.arguments), relations) || return nothing

    used = Set{Tuple}((reference.labels,))
    for operand in Base.tail(expr.arguments)
        term = resolution_term(operand, families, relations)
        term !== nothing && term.family === reference.family &&
            isequal(term.coefficient, reference.coefficient) &&
            !(term.labels in used) || return nothing
        push!(used, term.labels)
    end
    identity = ordered_identity(family_boundary(reference.family), relations)
    result = weighted_quantum_word(reference.coefficient, (identity,))
    if !empty_quantum_relations(relations)
        checked_quantum_replacement(expr, result, relations) || return nothing
    end
    return retain_joint_scope(result, scope)
end

function complete_resolution_labels(family, max_terms)
    sizes = finite_family_domain_sizes(family)
    sizes === nothing && return nothing
    domains = values(family.index_domains)
    empty_basis = any(size -> size !== nothing && iszero(size), sizes)
    if all(!isnothing, sizes)
        prod(big, sizes) <= max_terms ||
            throw(ArgumentError("the basis resolution exceeds max_terms"))
    end
    labels = Tuple[]
    if !empty_basis
        enumerate_finite_labels!(labels, domains, (), max_terms, resolution_axis) || return nothing
    end
    order = Tuple(labels)
    basis_order_complete(family, order, order) ||
        throw(ArgumentError("the declared basis size is incompatible with the Hilbert space dimension"))
    return order
end

function resolution_dyad(basis, indices)
    state = basis(indices...)
    return state * state'
end

function finite_resolution(basis, family, order)
    if isempty(order)
        boundary = family_boundary(family)
        maps = Operators(boundary.space; pairing=boundary.pairing)
        return bind_algebra(QExpr(canonical_zero(maps)), basis.algebra)
    end
    return ordered_sum(map(indices -> resolution_dyad(basis, indices), order), basis.algebra)
end

"""
    resolution(basis; labels=nothing, trace=false, max_terms=4096)

Form the ordered sum of the dyads `basis(i) * basis(i)'`. Omitting `labels`
requires a complete orthonormal basis declaration. A finite complete basis
gives an identity resolution, and an infinite or indeterminate basis
gives a formal sum. Explicit finite `labels` select a projector within an
orthonormal family. Use a tuple of ranges for a Cartesian selection and a
vector of tuples to select particular multi-index members.

With `trace=true`, return the `expression`, `basis`, `labels` in order (or
`nothing` for a formal sum), and a `kind` of `:identity`, `:projector`, or
`:formal`. The term limit applies before constructing a finite dyad sum.
"""
function resolution(basis::BoundQuantumFamily; labels=nothing, trace::Bool=false, max_terms::Integer=4096)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    family = basis.family
    family isa DeclaredBasisFamily && family.orthonormal ||
        throw(ArgumentError("a resolution requires a declared orthonormal family"))

    if labels === nothing
        family.reference.kind === :basis ||
            throw(ArgumentError("a full resolution requires a complete basis; provide explicit labels"))
        order = complete_resolution_labels(family, max_terms)
        if order === nothing
            domains = family.index_domains
            expression = sum(keys(domains), values(domains)) do indices...
                resolution_dyad(basis, indices)
            end
            return trace ? (; expression, basis, labels=nothing, kind=:formal) : expression
        end
        kind = :identity
    else
        order = selected_family_labels(family, labels; max_labels=max_terms)
        kind = :projector
    end
    expression = finite_resolution(basis, family, order)
    trace || return expression
    selected = map(indices -> length(indices) == 1 ? only(indices) : indices, order)
    return (; expression, basis, labels=selected, kind)
end
