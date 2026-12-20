"""Declare that a vector subspace is dense in the specified ambient space."""
DenseIn(ambient::AbstractSpace) = Property(:dense_in, ambient)

"""Declare a dense operator domain with the data of its underlying vector subspace."""
function dense_domain(ambient::AbstractSpace, subspace::AbstractSpace)
    field = scalar_field(ambient)
    supports_scalar_field(subspace, field) ||
        throw(ArgumentError("a dense domain must be a vector subspace over the ambient field"))
    return Space(dense_domain, (ambient, subspace), subspace, (DenseIn(ambient),), ())
end

function adjoint_domain(map::Map, ambient, p, q)
    return Space(adjoint_domain, (map, ambient, p, q), codomain(map), (), ())
end

function domain_ambient(space::Space)
    space.method === dense_domain && return first(space.arguments)
    space.method === adjoint_domain && return space.underlying
    return space
end

domain_ambient(space::AbstractSpace) = space

has_restricted_domain(map::Map) = !isequal(domain_ambient(domain(map)), domain(map))

function adjoint_pairings(value::Map)
    return adjoint_operand_pairings(value.arguments)
end

function adjoint_operand_pairings(arguments)
    map = first(arguments)
    source, target = domain_ambient(domain(map)), codomain(map)
    p = pairing_data(source, length(arguments) == 1 ? nothing : arguments[2])
    q = pairing_data(target, length(arguments) == 1 ? nothing : arguments[3])
    return p, q
end

"""
    adjoint(map[, source_pairing, target_pairing]; relations=Relations())

Construct a symbolic adjoint for the selected Hilbert pairings. A restricted
operator retains its own adjoint domain and associated conditions.
"""
function Base.adjoint(map::Map, source_pairing=nothing, target_pairing=nothing;
                      relations=Relations())
    source, target = domain_ambient(domain(map)), codomain(map)
    data = bounded_data(map.space)
    if data !== nothing
        source_pairing === nothing && (source_pairing = data.source_pairing)
        target_pairing === nothing && (target_pairing = data.target_pairing)
    end
    p, q = pairing_data(source, source_pairing), pairing_data(target, target_pairing)
    field = p.field
    field == q.field && islinear(map, field, relations) &&
        satisfies(source, Hilbert(p), relations) && satisfies(target, Hilbert(q), relations) ||
        throw(ArgumentError("an adjoint requires linearity and compatible Hilbert pairings"))
    if has_restricted_domain(map)
        restricted = adjoint_domain(map, source, p, q)
        space = Hom(field, restricted, source)
    else
        isbounded(map, relations; source_pairing=p, target_pairing=q) ||
            throw(ArgumentError("a full-space adjoint requires boundedness for the selected pairings"))
        space = BoundedHom(field, target, source; source_pairing=q, target_pairing=p)
    end
    arguments = length(pairing_choices(source)) == 1 && length(pairing_choices(target)) == 1 ?
                (map,) : (map, p, q)
    value = Map(adjoint, arguments, space, default_signature(space), ())
    domain_conditions(value, relations)
    return value
end

function operation_requirements(::typeof(adjoint), arguments::Tuple)
    map = first(arguments)
    p, q = adjoint_operand_pairings(arguments)
    source = domain_ambient(domain(map))
    base = (Assumption(source, Hilbert(p)), Assumption(codomain(map), Hilbert(q)),
            Assumption(map, Linear(p.field)))
    if has_restricted_domain(map)
        return (base..., Assumption(domain(map), DenseIn(source)))
    end
    return (base..., Assumption(map, Bounded(; source_pairing=p, target_pairing=q)))
end

"""Expand a full-space symbolic adjoint as inverse Riesz, precomposition, and Riesz."""
function expand_adjoint(value::Map, relations::Relations=Relations())
    value.method === adjoint || throw(ArgumentError("expected a symbolic adjoint"))
    map = first(value.arguments)
    has_restricted_domain(map) && throw(ArgumentError("restricted adjoints need a domain-specific expansion"))
    p, q = adjoint_pairings(value)
    return inverse_riesz(domain(map), p; relations) ∘
           precomposition(map; source_pairing=p, target_pairing=q, relations) ∘ riesz(codomain(map), q)
end

function adjoint_expansion_reduction(ordered, argument, relations)
    length(ordered) == 3 || return nothing
    inverse, dual, forward = ordered
    inverse.method === inverse_riesz && dual.method === precomposition &&
        forward.method === riesz || return nothing
    only_result = evaluate(forward, argument, relations)
    pulled_back = evaluate(dual, only_result, relations)
    return evaluate(inverse, pulled_back, relations)
end

rebuild_constructed(::typeof(adjoint), value::Map, arguments, relations) =
    adjoint(arguments...; relations)

construct_core_term(::typeof(adjoint), arguments::Tuple{Map,Vararg{Any}}) = adjoint(arguments...)

"""
    simplify_operator(map, [relations])

Apply one adjoint or projection law after checking its hypotheses in scope.
The original expression is returned when no law applies.
"""
function simplify_operator(value::Map, relations::Relations=Relations())
    all(condition -> condition_status(condition, relations) === Established,
        domain_requirements(value)) || return value
    candidate = if value.method === adjoint
        adjoint_reduction(value, relations)
    elseif value.method === (∘)
        operator_product_reduction(value, relations)
    else
        nothing
    end
    candidate === nothing && return value
    valid_replacement(value, candidate, relations) &&
        preserves_guarantees(value, candidate, relations) || return value
    return candidate
end

function adjoint_reduction(value, relations)
    operand = first(value.arguments)
    has_restricted_domain(operand) && return nothing
    p, q = adjoint_pairings(value)
    permitted(operand, paired_property(:self_adjoint, domain(operand), codomain(operand), p, q),
              relations) && isequal(p, q) && return operand
    if is_identity_chain(operand)
        return isequal(p, q) ? operand : nothing
    elseif operand.method === adjoint
        first_p, first_q = adjoint_pairings(operand)
        return isequal((p, q), (first_q, first_p)) ? first(operand.arguments) : nothing
    elseif operand.method === (+)
        left, right = operand.arguments
        left_adj = full_adjoint_candidate(left, p, q, relations)
        right_adj = full_adjoint_candidate(right, p, q, relations)
        (left_adj === nothing || right_adj === nothing) && return nothing
        return left_adj + right_adj
    elseif operand.method === (-)
        reversed = full_adjoint_candidate(only(operand.arguments), p, q, relations)
        return reversed === nothing ? nothing : -reversed
    elseif operand.method === (*)
        coefficient, map, _ = scale_components(operand)
        conjugatable_scalar(coefficient) || return nothing
        reversed = full_adjoint_candidate(map, p, q, relations)
        return reversed === nothing ? nothing : conjugated_scalar(coefficient) * reversed
    elseif operand.method === (∘)
        return adjoint_product(operand, p, q, relations)
    end
    return nothing
end

function full_adjoint_candidate(map, p, q, relations)
    has_restricted_domain(map) && return nothing
    islinear(map, p.field, relations) &&
        satisfies(domain(map), Hilbert(p), relations) &&
        satisfies(codomain(map), Hilbert(q), relations) &&
        isbounded(map, relations; source_pairing=p, target_pairing=q) || return nothing
    return adjoint(map, p, q; relations)
end

function adjoint_product(map, source_pairing, target_pairing, relations)
    ordered = reverse(composition_factors(map))
    reversed = Map[]
    current = source_pairing
    for (index, factor) in enumerate(ordered)
        has_restricted_domain(factor) && return nothing
        selected = bounded_data(factor.space)
        next = if index == length(ordered)
            target_pairing
        else
            following = bounded_data(ordered[index + 1].space)
            if selected !== nothing
                selected.target_pairing
            elseif following !== nothing
                following.source_pairing
            else
                choices = pairing_choices(codomain(factor))
                length(choices) == 1 || return nothing
                only(choices)
            end
        end
        if selected !== nothing &&
           !isequal((current, next), (selected.source_pairing, selected.target_pairing))
            return nothing
        end
        dagger = full_adjoint_candidate(factor, current, next, relations)
        dagger === nothing && return nothing
        push!(reversed, dagger)
        current = next
    end
    return isempty(reversed) ? nothing : foldl(∘, reversed)
end

function show_constructed(io::IO, ::typeof(adjoint), map::Map)
    show(io, first(map.arguments))
    print(io, '†')
    if length(map.arguments) > 1
        p, q = adjoint_pairings(map)
        print(io, '[')
        show(io, p.label)
        print(io, ", ")
        show(io, q.label)
        print(io, ']')
    end
end

permitted(map, property, relations) =
    condition_status(Assumption(map, property), relations) === Established

function operator_product_reduction(value, relations)
    ordered = composition_factors(value)
    for (index, candidate) in enumerate(ordered)
        candidate.method === adjoint || continue
        operand = first(candidate.arguments)
        has_restricted_domain(operand) && continue
        pattern = composition_factors(operand)
        count = length(pattern)
        count > 0 || continue
        p, q = adjoint_pairings(candidate)
        if index + count <= length(ordered) &&
           isequal(view(ordered, index+1:index+count), pattern)
            if permitted(operand, paired_property(:isometry, domain(operand), codomain(operand), p, q),
                         relations)
                return reduce_operator_span(ordered, index, index + count, identitymap(domain(operand)))
            end
            if isequal(p, q) && permitted(operand, paired_property(:orthogonal_projection,
                          domain(operand), codomain(operand), p, q), relations)
                return reduce_operator_span(ordered, index, index + count, operand)
            end
        end
        if index > count && isequal(view(ordered, index-count:index-1), pattern)
            if permitted(operand, paired_property(:coisometry, domain(operand), codomain(operand), p, q),
                         relations)
                return reduce_operator_span(ordered, index - count, index, identitymap(codomain(operand)))
            end
            if isequal(p, q) && permitted(operand, paired_property(:orthogonal_projection,
                          domain(operand), codomain(operand), p, q), relations)
                return reduce_operator_span(ordered, index - count, index, operand)
            end
        end
    end
    for index in 1:length(ordered)-1
        left, right = ordered[index], ordered[index + 1]
        if isequal(left, right) && permitted(left, Idempotent(), relations)
            return reduce_operator_span(ordered, index, index + 1, left)
        end
    end
    return nothing
end

function reduce_operator_span(ordered, start, stop, replacement)
    return foldl(compose_rebuilt, (ordered[1:start-1]..., replacement, ordered[stop+1:end]...))
end
