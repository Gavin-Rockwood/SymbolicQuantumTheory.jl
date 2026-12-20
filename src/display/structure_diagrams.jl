struct StructureNode
    title::String
    details::Tuple{Vararg{String}}
end

struct StructureEdge
    from::Int
    to::Int
    label::String
end

struct StructureDiagram
    root::Int
    nodes::Tuple{Vararg{StructureNode}}
    edges::Tuple{Vararg{StructureEdge}}
    backend::Symbol
end

struct StructurePart{T}
    owner::AbstractSpace
    part::T
end

structure_name(value) = sprint(diagram_plain, value)

structure_point_label(io, point, context) = diagram_plain(io, point)
structure_name(point::Point) = sprint(structure_point_label, point, diagram_label_context(point))

function structure_name(map::Map)
    if map.method === (∘)
        path = diagram_path(map)
        length(path) > 6 && return "Composite map ($(length(path)) factors)"
        return sprint(diagram_join, reverse(path), " ∘ ", diagram_plain)
    elseif map.method === (+)
        return "Sum of maps"
    elseif is_tensor_unit_map(map)
        return "Tensor-unit map"
    elseif is_tensor_map(map)
        return is_indexed_tensor_map(map) ? "Indexed tensor map" : "Tensor map"
    end
    return sprint(diagram_plain, map)
end

function structure_title(space::Space, relations, role)
    if is_scalar_field(space)
        return structure_name(space) * " · Scalar field"
    elseif diagram_hilbert(space, relations)
        name = display_space_label(space)
        label = name isa Symbol ? "ℋ[$name]" : structure_name(space)
        return label * " · Hilbert space"
    elseif is_tensor_space(space)
        return "Algebraic tensor product"
    elseif space.method === pullback
        return "Pullback"
    elseif is_product_space(space)
        return "Cartesian product"
    elseif space.method === dense_domain || space.method === adjoint_domain
        return "Restricted domain"
    elseif is_function_space(space)
        return sprint(diagram_function_type, space, false)
    elseif !isempty(pairing_choices(space))
        return structure_name(space) * " · Inner product space"
    elseif !isempty(vector_structures(space))
        fields = scalar_fields(space)
        field = length(fields) == 1 ? " over " * structure_name(only(fields)) : ""
        return structure_name(space) * " · Vector space" * field
    elseif role === :carrier && space.method === identity
        return "X[$(only(space.arguments))] · Underlying set"
    end
    return structure_name(space) * " · Space"
end

structure_title(value, relations, role) = structure_name(value)
structure_title(point::Point, relations, role) = structure_name(point) * " · Point"
structure_title(part::StructurePart{InnerProductStructure}, relations, role) =
    "Inner product · $(part.part.label)"
structure_title(::StructurePart{Symbol}, relations, role) = "Vector operations"

function structure_children(map::Map, full)
    source, target = domain(map), codomain(map)
    children = Pair{String,Any}[]
    if isequal(source, target)
        push!(children, "domain and codomain" => source)
    else
        push!(children, "domain" => source, "codomain" => target)
    end
    if map.method === (∘)
        append!(children, ("factor $i" => factor for (i, factor) in enumerate(diagram_path(map))))
    elseif map.method === (+)
        append!(children, ("summand $i" => map for (i, map) in enumerate(map.arguments)))
    elseif is_tensor_map(map) || is_tensor_unit_map(map)
        factors = structure_factors(tensor_factors(map))
        if length(factors) == 2 && is_tensor_space(source) && isequal(source, target)
            # Place the shared tensor space between its two factor maps.
            insert!(children, 1, first(factors))
            push!(children, last(factors))
        else
            append!(children, factors)
        end
    elseif map.method === (×)
        append!(children, structure_factors(map.arguments))
    end
    return children
end

structure_factors(factors) = Tuple(entry isa Pair ?
    "factor $(structure_name(first(entry)))" => last(entry) : "factor $i" => entry
    for (i, entry) in enumerate(factors))

function structure_children(space::Space, full)
    is_scalar_field(space) && return ()
    children = Pair{String,Any}[]
    if space.underlying isa AbstractSpace
        push!(children, "carrier" => space.underlying)
    end
    pairings = pairing_choices(space)
    for pairing in pairings
        push!(children, "inner product" => StructurePart(space, pairing))
    end
    if full && !isempty(structure_operation_fields(space))
        push!(children, "operations" => StructurePart(space, :vector_operations))
    end
    ambient = domain_ambient(space)
    isequal(space, ambient) || push!(children, "ambient space" => ambient)
    if is_tensor_space(space)
        append!(children, structure_factors(tensor_factors(space)))
    elseif is_product_space(space)
        append!(children, structure_factors(product_factors(space)))
    elseif space.method === pullback
        append!(children, ("defining map $i" => map for (i, map) in enumerate(space.arguments)))
    elseif is_function_space(space)
        source, target = domain(space), codomain(space)
        if isequal(source, target)
            push!(children, "domain and codomain" => source)
        else
            push!(children, "domain" => source, "codomain" => target)
        end
    end
    return children
end

structure_children(point::Point, full) = ("member of" => point.space,)
structure_children(value, full) = ()

function structure_operation_fields(space)
    inherited = space.underlying isa AbstractSpace ? vector_structures(space.underlying) : ()
    own = filter(data -> !(data in inherited), vector_structures(space))
    return unique_declarations(map(data -> structure_field(space, data), own))
end

function structure_details(value, levels, full, properties, relations)
    facts = Tuple[]
    if value isa Map
        levels > 0 && push!(facts, (:maptype, value, value.space))
        properties && diagram_map_properties!(facts, value, relations)
    elseif value isa Space
        if properties
            candidates = (value.properties..., diagram_local_properties(value, relations)...)
            if levels > 0
                candidates = filter(property -> !diagram_pairing_completeness(value, property), candidates)
            end
            diagram_guarantees!(facts, value, candidates, relations)
        end
    elseif value isa Point && properties
        diagram_guarantees!(facts, value,
            (value.properties..., diagram_local_properties(value, relations)...), relations)
    end
    for condition in domain_requirements(value)
        state = condition_status(condition, relations)
        state === Established || push!(facts, (:condition, condition, state))
    end
    return Tuple(unique(sprint(structure_detail, fact) for fact in facts))
end

function structure_detail(io, fact)
    kind, value, others... = fact
    if value isa Map && value.method === (+) && kind in (:maptype, :property)
        if kind === :maptype
            print(io, "Sum ∈ ")
            diagram_function_type(io, only(others), false)
        else
            print(io, "Sum : ")
            diagram_property(io, only(others), false)
        end
    else
        diagram_detail(io, fact, false)
    end
end

function structure_details(value::StructurePart{InnerProductStructure}, levels, full, properties, relations)
    space, pairing = value.owner, value.part
    details = String[]
    if full
        push!(details, sprint(diagram_detail, (:operation, :inner, (space, space), pairing.field), false))
    end
    if condition_status(Assumption(space, Complete(induced_metric(space, pairing))), relations) === Established
        push!(details, "Complete in the induced metric")
    end
    return Tuple(details)
end

function structure_details(value::StructurePart{Symbol}, levels, full, properties, relations)
    space = value.owner
    signatures = ((:operation, :add, (space, space), space),
                  (:operation, :zero, (), space),
                  ((:operation, :scale, (field, space), space)
                   for field in structure_operation_fields(space))...)
    return Tuple(sprint(diagram_detail, signature, false) for signature in signatures)
end

# The map's algebraic identity ignores explicit identities in a composition.
# Include the written path when sharing descriptions in the graph.
structure_key(value) = value
structure_key(value::StructurePart) = (StructurePart, value.owner, value.part)
function structure_key(map::Map)
    if map.method === (∘)
        return (map.method, map.space, diagram_path(map))
    end
    return (map.method, map.space, map)
end

"""
    structure_diagram(x; depth=2, properties=false, relations=Relations(), backend=:mermaid)

Inspect a map, space or point as a graph of
structural relationships. Use `depth=:full` to follow all supported layers,
`properties=true` to display established guarantees, and `backend=:outline`
for a text outline. Pending domain conditions are shown at every depth.
"""
function structure_diagram(value::Union{Map,AbstractSpace,Point}; depth=2, properties::Bool=false,
                           relations::Relations=Relations(), backend=:mermaid)
    backend in (:mermaid, :outline) || throw(ArgumentError("structure diagram backend must be :mermaid or :outline"))
    depth === nothing && throw(ArgumentError("diagram depth must be a nonnegative integer or :full"))
    levels = diagram_depth(depth, false)
    nodes = StructureNode[]
    edges = StructureEdge[]
    queue = Tuple{Any,Int,Symbol}[(value, levels, :root)]
    indices = Dict{Any,Int}(structure_key(value) => 1)
    for (position, (subject, remaining, role)) in enumerate(queue)
        title = structure_title(subject, relations, role)
        details = structure_details(subject, remaining, depth === :full, properties, relations)
        push!(nodes, StructureNode(title, details))
        remaining > 0 || continue
        for (label, child) in structure_children(subject, depth === :full)
            index = get!(indices, structure_key(child)) do
                push!(queue, (child, remaining - 1, label == "carrier" ? :carrier : :child))
                return length(queue)
            end
            push!(edges, StructureEdge(position, index, label))
        end
    end
    return StructureDiagram(1, Tuple(nodes), Tuple(edges), backend)
end
