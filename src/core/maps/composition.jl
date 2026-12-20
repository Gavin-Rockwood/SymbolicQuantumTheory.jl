"""Return the factors of a map in written order, omitting explicit identities."""
factors(map::Map) = Tuple(composition_factors(map))

function composition_factors(map::Map)
    ordered = Map[]
    pending = Map[map]
    while !isempty(pending)
        current = pop!(pending)
        if current.method === (∘)
            outer, inner = current.arguments
            push!(pending, inner, outer)
        elseif current.method !== identitymap
            push!(ordered, current)
        end
    end
    return ordered
end

function is_identity_chain(map::Map)
    map.method === identitymap && return true
    return map.method === (∘) && isempty(composition_factors(map))
end

function Base.:(∘)(outer::Map, inner::Map)
    source, target = domain(inner), codomain(outer)
    isequal(codomain(inner), domain(outer)) ||
        throw(DimensionMismatch("cannot compose maps with unequal intermediate spaces"))

    operands = (outer, inner)
    ordered = composition_factors(outer)
    if isempty(ordered)
        selected = is_identity_chain(inner) ? identity_composition_choice(outer, inner) : inner
        return Map(∘, operands, selected.space, selected.signature, selected.properties)
    end
    inner_factors = composition_factors(inner)
    if isempty(inner_factors)
        return Map(∘, operands, outer.space, outer.signature, outer.properties)
    end

    append!(ordered, inner_factors)
    space = bounded_composition_space(ordered, composition_space(ordered, source, target))
    return Map(∘, operands, space, default_signature(space),
               composition_properties(ordered, space))
end

function Base.isequal(left::Map, right::Map)
    left === right && return true
    isolate_left = left.method !== (∘) && left.method !== identitymap
    isolate_right = right.method !== (∘) && right.method !== identitymap
    if isolate_left && isolate_right
        return isequal(atomic_map_identity(left), atomic_map_identity(right))
    end
    same_endpoints(left.space, right.space) || return false
    return isequal(composition_factors(left), composition_factors(right))
end

Base.:(==)(left::Map, right::Map) = isequal(left, right)

function Base.hash(map::Map, seed::UInt)
    if map.method !== (∘) && map.method !== identitymap
        return hash(atomic_map_identity(map), hash(Map, seed))
    end
    ordered = composition_factors(map)
    isempty(ordered) && return hash((identitymap, domain(map)), hash(Map, seed))
    length(ordered) == 1 && return hash(only(ordered), seed)
    return foldl((state, factor) -> hash(factor, state), ordered;
                 init=hash((∘, length(ordered)), hash(Map, seed)))
end

function Base.show(io::IO, map::Map)
    if map.method === (∘)
        print(io, '(')
        show(io, map.arguments[1])
        print(io, " ∘ ")
        show(io, map.arguments[2])
        print(io, ')')
    elseif map.method === identitymap
        print(io, "id(")
        show(io, domain(map))
        print(io, ')')
    else
        show_value(io, map)
    end
end

function Base.show(io::IO, ::MIME"text/plain", map::Map)
    diagram_plain(io, map)
    print(io, " : ")
    diagram_plain(io, domain(map))
    print(io, " → ")
    diagram_plain(io, codomain(map))
end
