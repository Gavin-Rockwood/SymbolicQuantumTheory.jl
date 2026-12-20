struct MapDiagram
    paths::Tuple
    points::Tuple
    status::Symbol
    backend::Symbol
    details::Tuple
end

function diagram_path(map::Map)
    path = Map[]
    pending = Map[map]
    while !isempty(pending)
        current = pop!(pending)
        if current.method === (∘)
            outer, inner = current.arguments
            push!(pending, outer, inner)
        else
            push!(path, current)
        end
    end
    return Tuple(path)
end

"""
    diagram(f::Map; depth=0, structure=false, properties=false, backend=:latex)
    diagram(f::Map, x::Point; relations=Relations(), options...)

Display the map as a path in application order. With an input point, evaluate
each arrow in the given scope and show its image.

Use `depth=1` for map types, `depth=2` for endpoint structures and
operations, or `depth=:full` to follow all structural layers.
`structure=true` enables full expansion when no depth is specified.
Use `properties=true` for established guarantees and `backend=:tikz`
for TikZ source. Supply `law=:addition` or
`law=:scalar_multiplication` to compare the paths of a linearity law.
When needed, select the scalar field with `field`.
"""
function diagram(map::Map; relations::Relations=Relations(), law=nothing, field=nothing, options...)
    if law === nothing
        field === nothing || throw(ArgumentError("select a field only for a linearity law"))
        return build_diagram((diagram_path(map),), (), :none, (map,), relations; options...)
    end
    return diagram_linearity(map, law, field, relations; options...)
end

function diagram_linearity(map::Map, law, field, relations; options...)
    law in (:addition, :scalar_multiplication) || throw(ArgumentError("unknown diagram law"))
    if field === nothing
        candidates = filter(linearity_fields(map, relations)) do choice
            condition_status(Assumption(map, Linear(choice)), relations) === Established
        end
        length(candidates) == 1 ||
            throw(ArgumentError("a linearity diagram requires an established, unique scalar field"))
        field = only(candidates)
    end
    field isa AbstractSpace && is_scalar_field(field) &&
        condition_status(Assumption(map, Linear(field)), relations) === Established ||
        throw(ArgumentError("the map must be linear over the selected field"))
    source, target = domain(map), codomain(map)
    if law === :addition
        left = addition(target, field) ∘ (map × map)
        right = map ∘ addition(source, field)
    else
        left = scalar_multiplication(target, field) ∘ (identitymap(field) × map)
        right = map ∘ scalar_multiplication(source, field)
    end
    status = islinear(map, field) ? :derived : :assumed
    return build_diagram((diagram_path(left), diagram_path(right)), (), status,
                         (map,), relations; options...)
end

function diagram(map::Map, point::Point; relations::Relations=Relations(), options...)
    path = diagram_path(map)
    points = Any[point]
    for arrow in path
        push!(points, evaluate(arrow, last(points), relations))
    end
    return build_diagram((path,), Tuple(points), :none, (map,), relations; options...)
end

function diagram_comparison(left::Map, right::Map, relations::Relations; asserted=false, options...)
    comparable(left, right) || throw(DimensionMismatch("a diagram comparison requires parallel maps"))
    property = EqualTo(right)
    condition = Assumption(left, property)
    status = condition_status(condition, relations)
    marker = if status === Contradicted
        :contradicted
    elseif status === Established
        intrinsic_condition_status(left, property, relations) === Established ? :derived : :assumed
    else
        asserted ? :assumed : :open
    end
    return build_diagram((diagram_path(left), diagram_path(right)), (), marker,
                         (left, right), relations; options...)
end

"""
    diagram(f::Map, g::Map; relations=Relations())
    diagram(eq::Equation; relations=Relations())

Compare two parallel map paths and display the status of their equality in the
given scope. A supplied equation counts as an assertion for this diagram.
"""
diagram(left::Map, right::Map; relations::Relations=Relations(), options...) =
    diagram_comparison(left, right, relations; options...)

function diagram(equation::Equation; relations::Relations=Relations(), options...)
    left, right = equation.left, equation.right
    left isa Map && right isa Map || throw(ArgumentError("a diagram equation must compare maps"))
    return diagram_comparison(left, right, relations; asserted=true, options...)
end

"""Show the two equal paths from a pullback to its defining common codomain."""
function diagram(space::Space{PullbackSpace}; relations::Relations=Relations(), options...)
    f, g = space.arguments
    return diagram(g ∘ projection(space, 2), f ∘ projection(space, 1); relations, options...)
end
