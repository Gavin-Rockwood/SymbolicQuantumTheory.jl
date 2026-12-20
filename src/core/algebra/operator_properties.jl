Isometry(pairings...) = Property(:isometry, pairings...)
Coisometry(pairings...) = Property(:coisometry, pairings...)
SelfAdjoint(pairings...) = Property(:self_adjoint, pairings...)
Idempotent() = Property(:idempotent)
Unitary(pairings...) = Property(:unitary, pairings...)
OrthogonalProjection(pairings...) = Property(:orthogonal_projection, pairings...)
Positive(pairings...) = Property(:positive, pairings...)

const PAIRED_OPERATOR_PROPERTIES =
    (:isometry, :coisometry, :self_adjoint, :unitary, :orthogonal_projection, :positive)

function operator_pair_data(source, target, property)
    parameters = property.parameters
    if isempty(parameters)
        return pairing_data(source), pairing_data(target)
    elseif length(parameters) == 1 && isequal(source, target)
        pairing = pairing_data(source, only(parameters))
        return pairing, pairing
    elseif length(parameters) == 2
        return pairing_data(source, parameters[1]), pairing_data(target, parameters[2])
    end
    throw(ArgumentError("expected source and target inner-product selections"))
end

function paired_property(name, source, target, p, q)
    if length(pairing_choices(source)) == 1 && length(pairing_choices(target)) == 1
        return Property(name)
    end
    return Property(name, p, q)
end

function operator_components(property, source, target)
    name = property.predicate
    name in PAIRED_OPERATOR_PROPERTIES || return (property,)
    p, q = operator_pair_data(source, target, property)
    component(name) = paired_property(name, source, target, p, q)
    if name === :unitary
        return (component(:isometry), component(:coisometry))
    elseif name === :orthogonal_projection
        return (component(:self_adjoint), Idempotent())
    end
    return (component(name),)
end

function linear_declaration(space, signature, properties, field)
    data = hom_data(space)
    data !== nothing && field_extends(data.field, field) && return true
    signature.linear == (1,) && length(signature.spaces) == 1 &&
        isequal(signature.field, field) && return true
    return any(property -> isequal(Linear(field), property), properties)
end

function normalize_map_properties(method, space, signature, properties)
    isempty(properties) && return ()
    expand = Base.inferencebarrier(expand_map_declaration)
    properties = Tuple(Iterators.flatten(expand(space, property)::Tuple for property in properties))
    any(property -> property.predicate in PAIRED_OPERATOR_PROPERTIES ||
                    property.predicate === :idempotent, properties) || return unique_declarations(properties)
    source, target = domain(space), codomain(space)
    normalized = Property[]
    for property in properties
        name = property.predicate
        if name in PAIRED_OPERATOR_PROPERTIES
            p, q = operator_pair_data(source, target, property)
            p.field == q.field == ComplexField() &&
                satisfies(source, Hilbert(p)) && satisfies(target, Hilbert(q)) ||
                throw(ArgumentError("operator declarations require compatible complex Hilbert pairings"))
            (method === identitymap || linear_declaration(space, signature, properties, p.field)) ||
                throw(ArgumentError("operator declarations require a complex-linear map"))
            if name in (:self_adjoint, :orthogonal_projection, :positive)
                isequal(source, target) && isequal(p, q) ||
                    throw(ArgumentError("the property requires an endomorphism with one pairing"))
            end
        elseif name === :idempotent
            isempty(property.parameters) && isequal(source, target) &&
                any(field -> linear_declaration(space, signature, properties, field), scalar_fields(source)) ||
                throw(ArgumentError("idempotence requires a linear endomorphism"))
        end
        append!(normalized, operator_components(property, source, target))
    end
    return unique_declarations(Tuple(normalized))
end

expand_map_declaration(space, property::Property) = (property,)

additional_map_property(space, map, property, relations) = false

function operator_evidence(map, name, p, q, relations)
    source, target = domain(map), codomain(map)
    for property in Iterators.flatten((map.properties,
                                      (entry.property for entry in relations.assumptions
                                       if isequal(entry.subject, map))))
        property.predicate in (name, :unitary, :orthogonal_projection) || continue
        components = try
            operator_components(property, source, target)
        catch error
            error isa ArgumentError || rethrow()
            continue
        end
        desired = name === :idempotent ? Idempotent() : paired_property(name, source, target, p, q)
        any(component -> isequal(component, desired), components) && return true
    end
    return false
end

function operator_hilbert_pair(map, p, q, relations)
    has_restricted_domain(map) && return false
    return p.field == q.field == ComplexField() && islinear(map, p.field, relations) &&
           satisfies(domain(map), Hilbert(p), relations) &&
           satisfies(codomain(map), Hilbert(q), relations)
end

function operator_chain(ordered, name, source_pairing, target_pairing, relations)
    available = (target_pairing,)
    for map in ordered
        available = filter(pairing_choices(domain(map))) do p
            any(available) do q
                property = paired_property(name, domain(map), codomain(map), p, q)
                operator_satisfies(map, property, relations)
            end
        end
        isempty(available) && return false
    end
    return any(p -> isequal(p, source_pairing), available)
end

function operator_composition_properties(ordered)
    source, target = domain(last(ordered)), codomain(first(ordered))
    properties = Property[]
    for name in (:isometry, :coisometry)
        all(map -> map.method === adjoint ||
                   any(property -> property.predicate === name, map.properties), ordered) || continue
        for p in pairing_choices(source), q in pairing_choices(target)
            operator_chain(ordered, name, p, q, Relations()) || continue
            push!(properties, paired_property(name, source, target, p, q))
        end
    end
    return Tuple(properties)
end

function operator_bound(map, p, q, relations)
    (p === nothing || q === nothing) && return nothing
    for name in (:isometry, :coisometry, :orthogonal_projection)
        property = paired_property(name, domain(map), codomain(map), p, q)
        operator_satisfies(map, property, relations) && return 1
    end
    return nothing
end

function operator_known_bounded(map, p, q, relations)
    isequal(domain(map), codomain(map)) && isequal(p, q) || return false
    property = paired_property(:self_adjoint, domain(map), codomain(map), p, q)
    return operator_hilbert_pair(map, p, q, relations) &&
           (operator_evidence(map, :self_adjoint, p, q, relations) ||
            operator_evidence(map, :positive, p, q, relations))
end

function operator_satisfies(map::Map, property::Property, relations::Relations)
    extra = Base.inferencebarrier(additional_map_property)
    extra(map.space, map, property, relations)::Bool && return true
    name = property.predicate
    if name === :idempotent
        return isempty(property.parameters) && isequal(domain(map), codomain(map)) &&
               (is_identity_chain(map) || map.method === zero ||
                operator_evidence(map, :idempotent, nothing, nothing, relations))
    end
    name in PAIRED_OPERATOR_PROPERTIES || return false
    p, q = try
        operator_pair_data(domain(map), codomain(map), property)
    catch error
        error isa ArgumentError || rethrow()
        return false
    end
    operator_hilbert_pair(map, p, q, relations) || return false
    if name in (:self_adjoint, :orthogonal_projection, :positive)
        isequal(domain(map), codomain(map)) && isequal(p, q) || return false
    end
    if name === :unitary || name === :orthogonal_projection
        return all(component -> operator_satisfies(map, component, relations),
                   operator_components(property, domain(map), codomain(map)))
    end
    is_identity_chain(map) && isequal(p, q) && return true
    operator_evidence(map, name, p, q, relations) && return true
    name === :self_adjoint && operator_evidence(map, :positive, p, q, relations) && return true
    if map.method === adjoint
        original = first(map.arguments)
        isequal(adjoint_pairings(map), (q, p)) || return false
        opposite = name === :isometry ? :coisometry : name === :coisometry ? :isometry : name
        property = paired_property(opposite, domain(original), codomain(original), q, p)
        return operator_satisfies(original, property, relations)
    end
    if name === :isometry || name === :coisometry
        map.method === (∘) || return false
        return operator_chain(composition_factors(map), name, p, q, relations)
    end
    name in (:self_adjoint, :positive) || return false
    map.method === zero && return true
    if name === :positive &&
       operator_satisfies(map, paired_property(:self_adjoint, domain(map), codomain(map), p, q),
                          relations) && operator_satisfies(map, Idempotent(), relations)
        return true
    end
    return positive_square(map, p, relations)
end

function positive_square(map, pairing, relations)
    map.method === (∘) || return false
    ordered = composition_factors(map)
    isempty(ordered) && return false
    adj = first(ordered)
    adj.method === adjoint || return false
    original = first(adj.arguments)
    isequal(view(ordered, 2:length(ordered)), composition_factors(original)) || return false
    p, q = adjoint_pairings(adj)
    !has_restricted_domain(original) && isequal(p, pairing) ||
        return false
    return isbounded(original, relations; source_pairing=p, target_pairing=q)
end

function operator_transfer_properties(value, relations)
    value isa Map || return ()
    properties = Property[]
    for entry in relations.assumptions
        entry.subject isa Map || continue
        entry.property.predicate in (:unitary, :orthogonal_projection) || continue
        try
            append!(properties, operator_components(entry.property, domain(entry.subject),
                                                    codomain(entry.subject)))
        catch error
            error isa ArgumentError || rethrow()
        end
    end
    return Tuple(properties)
end
