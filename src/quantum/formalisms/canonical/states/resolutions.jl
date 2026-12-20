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
        return bind_algebra(QExpr(zero(maps)), basis.algebra)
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
