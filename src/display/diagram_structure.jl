function diagram_depth(depth, structure)
    depth === nothing && return structure ? typemax(Int) : 0
    depth === :full && return typemax(Int)
    depth isa Integer && !(depth isa Bool) && 0 <= depth <= typemax(Int) ||
        throw(ArgumentError("diagram depth must be a nonnegative integer or :full"))
    return Int(depth)
end

function build_diagram(paths, points, status, subjects, relations;
                       depth=nothing, structure::Bool=false, properties::Bool=false, backend=:latex)
    backend in (:latex, :tikz) || throw(ArgumentError("diagram backend must be :latex or :tikz"))
    levels = diagram_depth(depth, structure)
    facts = Tuple[]
    maps = (subjects..., Iterators.flatten(paths)...)
    # Map equality omits written identities and some declarations. Use object
    # identity here to inspect each distinct map and deduplicate the resulting rows.
    seen = Base.IdSet()
    for map in maps
        map in seen && continue
        push!(seen, map)
        levels > 0 && push!(facts, (:maptype, map, map.space))
        properties && diagram_map_properties!(facts, map, relations)
    end
    if levels > 0
        for value in (maps..., points...), condition in domain_requirements(value)
            condition_state = condition_status(condition, relations)
            condition_state === Established || push!(facts, (:condition, condition, condition_state))
        end
    end
    if levels > 1 || properties
        spaces = unique_declarations(Tuple(Iterators.flatten((domain(map), codomain(map))
                                                            for map in maps)))
        diagram_spaces!(facts, spaces, levels - 1, properties, relations)
    end
    return MapDiagram(paths, points, status, backend, Tuple(unique(facts)))
end

function diagram_guarantees!(facts, subject, candidates, relations)
    for property in unique_declarations(candidates)
        property.predicate === :not && continue
        condition_status(Assumption(subject, property), relations) === Established &&
            push!(facts, (:property, subject, property))
    end
end

diagram_local_properties(subject, relations) =
    Tuple(entry.property for entry in relations.assumptions if isequal(entry.subject, subject))

function diagram_map_properties!(facts, map, relations)
    declared = (map.properties..., diagram_local_properties(map, relations)...)
    if length(pairing_choices(domain(map))) == length(pairing_choices(codomain(map))) == 1 &&
       condition_status(Assumption(map, Unitary()), relations) === Established
        components = operator_components(Unitary(), domain(map), codomain(map))
        declared = (filter(property -> !(property in components), declared)..., Unitary())
    end
    diagram_guarantees!(facts, map, (declared..., Base.map(Linear, linearity_fields(map, relations))...,
                                   COMPOSITION_PROPERTIES...), relations)
    bounded, number = bounded_status(map, relations)
    if bounded
        property = number === nothing ? Bounded() : Bounded(number)
        push!(facts, (:property, map, property))
    end
end

diagram_hilbert(space, relations=Relations()) =
    any(data -> satisfies(space, Hilbert(data), relations), pairing_choices(space))

function diagram_spaces!(facts, spaces, levels, properties, relations)
    visited = Set{AbstractSpace}()
    pending = collect(spaces)
    while !isempty(pending)
        next = AbstractSpace[]
        for space in pending
            space in visited && continue
            push!(visited, space)
            space isa Space || continue
            if properties
                declared = (space.properties..., diagram_local_properties(space, relations)...)
                candidates = levels > 0 ? filter(p -> !diagram_pairing_completeness(space, p), declared) :
                             declared
                diagram_guarantees!(facts, space, candidates, relations)
            end
            levels > 0 || continue
            diagram_space_details!(facts, next, space, relations, levels)
        end
        levels > 1 || break
        levels -= 1
        pending = next
    end
end

function diagram_pairing_completeness(space, property)
    property.predicate === :complete && length(property.parameters) == 1 || return false
    target = only(property.parameters)
    return any(pairing -> isequal(target, pairing) || isequal(target, induced_metric(space, pairing)),
               pairing_choices(space))
end

function diagram_space_details!(facts, next, space, relations, levels)
    native_field_kind(space) in (:real, :complex) && return
    if space.underlying isa AbstractSpace
        push!(facts, (:carrier, space, space.underlying))
        push!(next, space.underlying)
    end
    ambient = domain_ambient(space)
    if !isequal(space, ambient)
        push!(facts, (:restriction, space, ambient))
        push!(next, ambient)
    end
    if is_tensor_space(space) || is_product_space(space) || space.method === pullback
        children = if is_tensor_space(space)
            slots = tensor_factors(space)
            is_indexed_tensor(space) ? map(last, slots) : slots
        elseif is_product_space(space)
            product_factors(space)
        else
            map(domain, space.arguments)
        end
        push!(facts, (:factors, space, children))
        append!(next, children)
    end
    for field in scalar_fields(space)
        inherited = space.underlying isa AbstractSpace &&
                    any(isequal(field), scalar_fields(space.underlying))
        levels > 1 && inherited && continue
        push!(facts, (:field, space, field))
        push!(next, field)
        push!(facts, (:operation, :add, (space, space), space))
        push!(facts, (:operation, :scale, (field, space), space))
        push!(facts, (:operation, :zero, (), space))
    end
    for pairing in pairing_choices(space)
        push!(facts, (:operation, :inner, (space, space), pairing.field))
        push!(next, pairing.field)
        metric = induced_metric(space, pairing)
        satisfies(space, Complete(metric), relations) &&
            push!(facts, (:complete, space, pairing))
    end
end
