# Keyed assignments retain their written order for display.
struct IndexedTensorMaps
    entries::Tuple
end

Base.isequal(left::IndexedTensorMaps, right::IndexedTensorMaps) =
    isequal(Set(left.entries), Set(right.entries))
Base.hash(value::IndexedTensorMaps, seed::UInt) = hash(Set(value.entries), seed)
expression_operands(value::IndexedTensorMaps) = map(last, value.entries)
rebuild_expression(value::IndexedTensorMaps, arguments::Tuple, relations::Relations) =
    IndexedTensorMaps(map((entry, map) -> first(entry) => map, value.entries, arguments))

function tensor_map_field(maps, selection)
    if selection !== nothing
        is_scalar_field(selection) && all(map -> islinear(map, selection), maps) ||
            throw(ArgumentError("tensor maps require linearity over the selected field"))
        return selection
    end
    candidates = unique_declarations(Tuple(Iterators.flatten(
        (scalar_fields(domain(map))..., linearity_fields(map)...) for map in maps)))
    common = filter(field -> all(map -> islinear(map, field), maps), candidates)
    maximal = filter(common) do field
        !any(other -> !isequal(other, field) &&
             all(map -> map_field_extends(map, other, field), maps), common)
    end
    length(maximal) == 1 ||
        throw(ArgumentError("tensor maps require a unique common field or an explicit selection"))
    return only(maximal)
end

is_positional_tensor_map(map::Map) = map.method === positional_tensor_map
is_indexed_tensor_map(map::Map) = map.method === indexed_tensor_map
is_tensor_map(map::Map) = is_positional_tensor_map(map) || is_indexed_tensor_map(map)
is_keyed_tensor_map(map::Map) = is_indexed_tensor_map(map) || is_tensor_unit_map(map)

tensor_map_factors(map::Map) = is_keyed_tensor_map(map) ? first(map.arguments).entries : map.arguments

function tensor_factors(map::Map)
    (is_tensor_map(map) || is_tensor_unit_map(map)) && return tensor_map_factors(map)
    space = domain(map)
    is_identity_chain(map) && is_tensor_space(space) ||
        throw(ArgumentError("the map has no tensor factors"))
    slots = tensor_factors(space)
    return is_indexed_tensor(space) ?
           Base.map(entry -> first(entry) => identitymap(last(entry)), slots) :
           Base.map(identitymap, slots)
end

"""Construct the tensor of linear maps over their common field."""
function tensor(first::Map, second::Map, rest::Map...; field=nothing)
    maps = (first, second, rest...)
    return positional_tensor_map(maps, tensor_map_field(maps, field))
end

function positional_tensor_map(maps::Tuple, field)
    all(map -> islinear(map, field), maps) ||
        throw(ArgumentError("tensor maps require linearity over the selected field"))
    parts = Tuple(Iterators.flatten(
        is_positional_tensor_map(map) && isequal(scalar_field(map.space), field) ?
        map.arguments : (map,) for map in maps))
    source = tensor(map(domain, parts)...; field)
    target = tensor(map(codomain, parts)...; field)
    all(is_identity_chain, parts) && return one(End(field, source))
    space = Hom(field, source, target)
    return Map(positional_tensor_map, parts, space, default_signature(space), ())
end

"""Construct a tensor of named local maps. Keys determine their positions."""
function indexed_tensor(first::Pair{<:Any,Map}, rest::Pair{<:Any,Map}...; field=nothing)
    entries = (first, rest...)
    return indexed_tensor_map(entries, tensor_map_field(map(last, entries), field))
end

function indexed_tensor_map(entries::Tuple, field)
    all(entry -> islinear(last(entry), field), entries) ||
        throw(ArgumentError("tensor maps require linearity over the selected field"))
    source = indexed_tensor(map(entry -> first(entry) => domain(last(entry)), entries)...; field)
    target = indexed_tensor(map(entry -> first(entry) => codomain(last(entry)), entries)...; field)
    all(entry -> is_identity_chain(last(entry)), entries) && return one(End(field, source))
    space = Hom(field, source, target)
    return Map(indexed_tensor_map, (IndexedTensorMaps(entries),), space, default_signature(space), ())
end

function tensor_lookup(entries, key)
    index = findfirst(entry -> isequal(first(entry), key), entries)
    return index === nothing ? nothing : last(entries[index])
end

function normalize_argument(space::TensorSpace, argument::Point, relations)
    if is_indexed_tensor(space) && argument.method === indexed_tensor
        expected = Set(map(first, tensor_factors(space)))
        actual = Set(map(first, tensor_factors(argument)))
        isequal(expected, actual) ||
            throw(DimensionMismatch("the indexed tensor input needs the same factor keys as the map's domain"))
    end
    return argument
end

"""Embed a linear endomap at one tensor position or key."""
function embed(map::Map, space::AbstractSpace, selection)
    is_tensor_space(space) || throw(ArgumentError("embedding requires a tensor space"))
    field = scalar_field(space)
    slots = tensor_factors(space)
    if is_indexed_tensor(space)
        target = tensor_lookup(slots, selection)
        target === nothing && throw(ArgumentError("unknown tensor factor key"))
        check_embedding(map, target, field)
        entries = Base.map(slots) do slot
            key, factor = slot
            key => (isequal(key, selection) ? map : identitymap(factor))
        end
        return indexed_tensor_map(entries, field)
    end
    selection isa Integer && !(selection isa Bool) && 1 <= selection <= length(slots) ||
        throw(ArgumentError("invalid tensor factor position"))
    check_embedding(map, slots[selection], field)
    factors = ntuple(index -> index == selection ? map : identitymap(slots[index]), length(slots))
    return positional_tensor_map(factors, field)
end

function check_embedding(map, space, field)
    isequal(domain(map), space) && isequal(codomain(map), space) ||
        throw(DimensionMismatch("an embedded map must preserve the selected tensor factor"))
    islinear(map, field) || throw(ArgumentError("an embedded map must be linear over the tensor field"))
    return nothing
end

function embed(map::Map, space::AbstractSpace)
    is_tensor_space(space) || throw(ArgumentError("embedding requires a tensor space"))
    slots = tensor_factors(space)
    spaces = is_indexed_tensor(space) ? Base.map(last, slots) : slots
    matches = findall(candidate -> isequal(candidate, domain(map)), collect(spaces))
    length(matches) == 1 || throw(ArgumentError("select a unique tensor factor position or key"))
    index = only(matches)
    return embed(map, space, is_indexed_tensor(space) ? first(slots[index]) : index)
end

function tensor_block_length(space, field)
    return is_tensor_space(space) && !is_indexed_tensor(space) && isequal(scalar_field(space), field) ?
           length(tensor_factors(space)) : 1
end

function tensor_input_blocks(maps, input, field, relations)
    input isa Point && input.method === tensor || return nothing
    pieces = tensor_factors(input)
    blocks = Any[]
    index = 1
    for map in maps
        target = domain(map)
        index <= length(pieces) || return nothing
        if belongs(pieces[index], target, relations)
            push!(blocks, pieces[index])
            index += 1
            continue
        end
        width = tensor_block_length(target, field)
        start = index
        count = 0
        while index <= length(pieces) && count < width
            value = pieces[index]
            count += value isa Union{Point,Map} ? tensor_block_length(value.space, field) : 1
            index += 1
        end
        count == width && index > start + 1 || return nothing
        block = tensor_points(pieces[start:index-1], field, relations)
        belongs(block, target, relations) || return nothing
        push!(blocks, block)
    end
    return index == length(pieces) + 1 ? Tuple(blocks) : nothing
end

function tensor_coordinate end

operation_requirements(::typeof(tensor_coordinate), arguments::Tuple, space::AbstractSpace) =
    (Assumption(only(arguments), Membership(space)),)

tensor_coordinate_value(value::Point) =
    value.method === tensor_coordinate ? only(value.arguments) : value
tensor_coordinate_value(value) = value

function tensor_image_point(value, space, relations)
    if value isa Point && isequal(value.space, space)
        return value
    elseif value isa Number && belongs(value, space, relations) && is_scalar_field(space)
        iszero(value) && return Point(zero, (space,), space, ())
        unit = Point(tensor_coordinate, (1,), space, ())
        return evaluate(scalar_multiplication(space), (value, unit), relations)
    elseif value isa Point && !is_function_space(space) && belongs(value, space, relations)
        return Point(tensor_coordinate, (value,), space, ())
    end
    return nothing
end

function tensor_join_images(values, keys, field, relations)
    index = findfirst(value -> value.method === (+), values)
    if index !== nothing
        left, right = values[index].arguments
        a = tensor_join_images(Base.setindex(values, left, index), keys, field, relations)
        b = tensor_join_images(Base.setindex(values, right, index), keys, field, relations)
        return evaluate(addition(a.space), (a, b), relations)
    end
    return keys === nothing ? tensor_points(values, field, relations) :
           indexed_tensor_points(map((=>), keys, values), field, relations)
end

function tensor_map_action(map, input, relations, apply_local)
    field = scalar_field(map.space)
    parts = tensor_map_factors(map)
    if is_indexed_tensor_map(map)
        input isa Point && input.method === indexed_tensor || return nothing
        values = tensor_factors(input)
        output = Point[]
        keys = []
        for (key, factor) in parts
            argument = tensor_lookup(values, key)
            argument === nothing && return nothing
            value = apply_local(factor, tensor_coordinate_value(argument), key)
            point = tensor_image_point(value, codomain(factor), relations)
            point === nothing && return nothing
            push!(keys, key)
            push!(output, point)
        end
        return tensor_join_images(Tuple(output), Tuple(keys), field, relations)
    end
    blocks = tensor_input_blocks(parts, input, field, relations)
    blocks === nothing && return nothing
    output = Base.map(parts, blocks, ntuple(identity, length(parts))) do factor, block, index
        value = apply_local(factor, tensor_coordinate_value(block), index)
        tensor_image_point(value, codomain(factor), relations)
    end
    any(isnothing, output) && return nothing
    return tensor_join_images(output, nothing, field, relations)
end

function evaluation_reduction(::Union{typeof(positional_tensor_map),typeof(indexed_tensor_map)},
                              map::Map, input, relations)
    return tensor_map_action(map, input, relations, (factor, value, _) -> evaluate(factor, value, relations))
end

function rebuild_constructed(::typeof(positional_tensor_map), value::Map, arguments, relations)
    return positional_tensor_map(arguments, scalar_field(value.space))
end

function rebuild_constructed(::typeof(indexed_tensor_map), value::Map, arguments, relations)
    return indexed_tensor_map(only(arguments).entries, scalar_field(value.space))
end

construct_core_term(::typeof(positional_tensor_map), arguments::Tuple{Map,Map,Vararg{Map}}) =
    tensor(arguments...)
construct_core_term(::typeof(indexed_tensor_map), arguments::Tuple{IndexedTensorMaps}) =
    indexed_tensor(only(arguments).entries...)

function show_constructed(io::IO,
                          ::Union{typeof(positional_tensor_map),typeof(indexed_tensor_map)}, value::Map)
    print(io, '(')
    join(io, tensor_map_factors(value), " ⊗ ")
    print(io, ')')
end

show_constructed(io::IO, ::typeof(tensor_coordinate), value::Point) =
    show(io, only(value.arguments))

"""An ordered set of local algebras for the factors of a tensor space."""
struct TensorRules
    space::AbstractSpace
    rules::Tuple
end

function check_tensor_rule(algebra::Algebra, space)
    algebra.space === nothing || isequal(algebra.space, space) ||
        throw(DimensionMismatch("a local algebra must act on its assigned tensor factor"))
    return nothing
end

"""
    tensor_rules(space, a, b, ...)
    tensor_rules(space, :left => a, :right => b, ...)

Attach one local algebra to each tensor position or key. The rules remain
separate from the tensor space and from each other.
"""
function tensor_rules(space::AbstractSpace, algebras::Algebra...)
    is_tensor_space(space) && !is_indexed_tensor(space) ||
        throw(ArgumentError("positional rules require a positional tensor space"))
    slots = tensor_factors(space)
    length(slots) == length(algebras) ||
        throw(ArgumentError("supply one local algebra per tensor factor"))
    foreach(check_tensor_rule, algebras, slots)
    return TensorRules(space, algebras)
end

function tensor_rules(space::AbstractSpace, first_rule::Pair{<:Any,Algebra},
                      rest::Pair{<:Any,Algebra}...)
    is_tensor_space(space) && is_indexed_tensor(space) ||
        throw(ArgumentError("keyed rules require an indexed tensor space"))
    entries = (first_rule, rest...)
    slots = tensor_factors(space)
    Set(map(first, entries)) == Set(map(first, slots)) && length(entries) == length(slots) ||
        throw(ArgumentError("supply one local algebra for every tensor key"))
    rules = map(slots) do slot
        key, factor = slot
        algebra = tensor_lookup(entries, key)
        check_tensor_rule(algebra, factor)
        key => algebra
    end
    return TensorRules(space, rules)
end

function local_tensor_algebra(rules, tensor_map, map, key)
    space = rules.space
    is_indexed_tensor(space) == is_keyed_tensor_map(tensor_map) || return nothing
    if is_indexed_tensor(space)
        factor = tensor_lookup(tensor_factors(space), key)
        algebra = tensor_lookup(rules.rules, key)
    else
        field = scalar_field(tensor_map.space)
        tensor_block_length(domain(map), field) == 1 || return nothing
        parts = tensor_map_factors(tensor_map)
        index = 1
        for part in parts[1:key-1]
            index += tensor_block_length(domain(part), field)
        end
        index <= length(rules.rules) || return nothing
        factor = tensor_factors(space)[index]
        algebra = rules.rules[index]
    end
    algebra === nothing && return nothing
    if is_tensor_unit_map(tensor_map)
        tensor_unit_rule_factor(tensor_map, map, key, factor) || return nothing
    else
        isequal(domain(map), factor) || return nothing
    end
    algebra.space === nothing ||
        (isequal(domain(map), algebra.space) && isequal(codomain(map), algebra.space)) || return nothing
    return algebra
end

function tensor_local_products(map, rules, relations, remaining)
    (is_tensor_map(map) || is_tensor_unit_map(map)) || return map
    parts, field = tensor_map_factors(map), scalar_field(map.space)
    reduce_local(factor, key) = begin
        algebra = local_tensor_algebra(rules, map, factor, key)
        algebra === nothing ? factor : algebra_product_form(factor, algebra, relations, remaining)
    end
    if is_keyed_tensor_map(map)
        reduced = Base.map(entry -> first(entry) => reduce_local(last(entry), first(entry)), parts)
        isequal(parts, reduced) && return map
        replacement = is_tensor_unit_map(map) ?
                      rebuild_constructed(tensor_unit_map, map,
                          (IndexedTensorMaps(reduced), map.arguments[2:end]...), relations) :
                      indexed_tensor_map(reduced, field)
    else
        reduced = ntuple(index -> reduce_local(parts[index], index), length(parts))
        isequal(parts, reduced) && return map
        replacement = positional_tensor_map(reduced, field)
    end
    return accepted_replacement(map, replacement, relations, false) ? replacement : map
end

function tensor_interchange(outer, inner, relations)
    is_tensor_map(outer) && outer.method === inner.method || return nothing
    field = scalar_field(outer.space)
    isequal(field, scalar_field(inner.space)) || return nothing
    left, right = tensor_map_factors(outer), tensor_map_factors(inner)
    length(left) == length(right) || return nothing
    if is_indexed_tensor_map(outer)
        result = Pair[]
        for (key, out) in left
            input = tensor_lookup(right, key)
            input === nothing && return nothing
            isequal(codomain(input), domain(out)) || return nothing
            push!(result, key => compose_rebuilt(out, input))
        end
        return indexed_tensor_map(Tuple(result), field)
    end
    all(pair -> isequal(codomain(last(pair)), domain(first(pair))), zip(left, right)) || return nothing
    return positional_tensor_map(map(compose_rebuilt, left, right), field)
end

function tensor_product_form(map::Map, rules, relations, remaining)
    if map.method in ((+), (-), (*))
        operands = Base.map(map.arguments) do operand
            operand isa Map ? tensor_product_form(operand, rules, relations, remaining) : operand
        end
        isequal(operands, map.arguments) && return map
        replacement = rebuild_expression(map, operands, relations)
        return accepted_replacement(map, replacement, relations, false) ? replacement : map
    end
    map.method === (∘) || return tensor_local_products(map, rules, relations, remaining)
    ordered = composition_factors(map)
    isempty(ordered) && return map
    reduced = Map[]
    for part in ordered
        local_map = tensor_local_products(part, rules, relations, remaining)
        if !isempty(reduced)
            previous = last(reduced)
            interchangeable = tensor_interchange(previous, local_map, relations)
            if interchangeable !== nothing &&
               accepted_replacement(previous ∘ local_map, interchangeable, relations, false)
                pop!(reduced)
                local_map = tensor_local_products(interchangeable, rules, relations, remaining)
            end
        end
        push!(reduced, local_map)
    end
    isequal(ordered, reduced) && return map
    replacement = foldl(compose_rebuilt, reduced)
    return accepted_replacement(map, replacement, relations, false) ? replacement : map
end

function check_tensor_rule_input(map::Map, rules)
    isequal(domain(map), rules.space) || matches_tensor_unit_rules(map, rules.space) ||
        throw(DimensionMismatch("the tensor rules' space must match the map's tensor factors"))
    return nothing
end

"""Simplify compatible local tensor compositions, preserving opaque joint factors."""
function simplify(map::Map, rules::TensorRules, relations::Relations=Relations(); max_steps=1000)
    check_tensor_rule_input(map, rules)
    remaining = algebra_step_budget(max_steps)
    return tensor_product_form(map, rules, relations, remaining)
end

function apply_tensor_local(rules, map, factor, input, key, relations, remaining)
    algebra = local_tensor_algebra(rules, map, factor, key)
    algebra === nothing && return evaluate(factor, input, relations)
    written = algebra_written_application(factor, normalize_argument(domain(factor), input, relations))
    domain_conditions(written, relations)
    return algebra_value_normal_form(written, algebra, relations, remaining)
end

function has_tensor_action(map::Map)
    (is_tensor_map(map) || is_tensor_unit_map(map)) && return true
    map.method in ((∘), (+), (-), (*)) || return false
    return any(operand -> operand isa Map && has_tensor_action(operand), map.arguments)
end

function tensor_rule_action(map, input, rules, relations, remaining)
    has_tensor_action(map) || return evaluate(map, input, relations)
    written = algebra_written_application(map, input)
    isempty(domain_conditions(written, relations)) || return evaluate(map, input, relations)
    target = codomain(map)
    result = if map.method === (+)
        left, right = map.arguments
        a = tensor_rule_action(left, input, rules, relations, remaining)
        b = tensor_rule_action(right, input, rules, relations, remaining)
        collect_coefficients(evaluate(addition(target), (a, b), relations), relations)
    elseif map.method === (-)
        value = tensor_rule_action(only(map.arguments), input, rules, relations, remaining)
        evaluate(additive_inverse(target), value, relations)
    elseif map.method === (*)
        coefficient, operand, field = scale_components(map)
        value = tensor_rule_action(operand, input, rules, relations, remaining)
        combine_action_scalars(
            evaluate(scalar_multiplication(target, field), (coefficient, value), relations), relations)
    elseif map.method === (∘)
        foldr((factor, value) -> tensor_rule_action(factor, value, rules, relations, remaining),
              composition_factors(map); init=input)
    elseif is_tensor_map(map) || is_tensor_unit_map(map)
        if input isa Point && input.method === (+)
            left, right = input.arguments
            a = tensor_rule_action(map, left, rules, relations, remaining)
            b = tensor_rule_action(map, right, rules, relations, remaining)
            collect_coefficients(evaluate(addition(target), (a, b), relations), relations)
        elseif input isa Point && input.method === (-)
            value = tensor_rule_action(map, only(input.arguments), rules, relations, remaining)
            evaluate(additive_inverse(target), value, relations)
        elseif input isa Point && input.method === (*)
            coefficient, operand, field = scale_components(input)
            value = tensor_rule_action(map, operand, rules, relations, remaining)
            combine_action_scalars(
                evaluate(scalar_multiplication(target, field), (coefficient, value), relations), relations)
        else
            apply_local = (factor, point, key) ->
                apply_tensor_local(rules, map, factor, point, key, relations, remaining)
            is_tensor_unit_map(map) ? tensor_unit_action(map, input, relations, apply_local) :
                                     tensor_map_action(map, input, relations, apply_local)
        end
    else
        nothing
    end
    if result !== nothing && accepted_replacement(written, result, relations, false)
        return result
    end
    return evaluate(map, input, relations)
end

"""Apply matching local rules to the known factors of a tensor vector."""
function evaluate(map::Map, input, rules::TensorRules, relations::Relations=Relations(); max_steps=1000)
    check_tensor_rule_input(map, rules)
    remaining = algebra_step_budget(max_steps)
    reduced = tensor_product_form(map, rules, relations, remaining)
    value = normalize_argument(domain(reduced), input, relations)
    return tensor_rule_action(reduced, value, rules, relations, remaining)
end

function simplify(point::Point, rules::TensorRules, relations::Relations=Relations(); max_steps=1000)
    point.method === evaluate || return point
    return evaluate(point.arguments..., rules, relations; max_steps)
end
