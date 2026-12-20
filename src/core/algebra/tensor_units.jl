# The key masks distinguish an omitted unit from a physical copy of the field.
struct TensorUnitKeys
    input::Tuple
    output::Tuple
end

tensor_unit_key_set(keys::Tuple) = Set(keys)

Base.isequal(left::TensorUnitKeys, right::TensorUnitKeys) =
    isequal(tensor_unit_key_set(left.input), tensor_unit_key_set(right.input)) &&
    isequal(tensor_unit_key_set(left.output), tensor_unit_key_set(right.output))
Base.hash(keys::TensorUnitKeys, seed::UInt) =
    hash(tensor_unit_key_set(keys.input), hash(tensor_unit_key_set(keys.output), seed))

function tensor_unit_endpoint(entries, keys, endpoint, field)
    slots = Tuple(key => endpoint(map) for (key, map) in entries if key in keys)
    return isempty(slots) ? field :
           length(slots) == 1 ? last(only(slots)) : indexed_tensor(slots...; field)
end

"""
    tensor_unit_map(entries, input_keys, output_keys, field)

Form an indexed tensor of linear maps, identifying omitted scalar-field factors
with the tensor unit. An empty exposed endpoint is the field and a single
exposed endpoint is the original factor space. With every factor exposed on
both sides, return the ordinary indexed tensor map or its sole local factor.
"""
function tensor_unit_map(entries::Tuple, input_keys, output_keys, field)
    all(entry -> entry isa Pair && last(entry) isa Map, entries) ||
        throw(ArgumentError("tensor unit entries must pair keys with maps"))
    check_tensor_keys(entries)
    field isa AbstractSpace || throw(ArgumentError("select a scalar field"))
    tensor_map_field(map(last, entries), field)
    keys = map(first, entries)
    inputs, outputs = Tuple(input_keys), Tuple(output_keys)
    for (retained, endpoint) in ((inputs, domain), (outputs, codomain))
        allunique(retained) && all(in(keys), retained) ||
            throw(ArgumentError("exposed tensor keys must be distinct entry keys"))
        all(entry -> first(entry) in retained || isequal(endpoint(last(entry)), field), entries) ||
            throw(DimensionMismatch("only scalar-field endpoints can be omitted"))
    end
    if length(inputs) == length(outputs) == length(keys)
        return length(entries) == 1 ? last(only(entries)) : indexed_tensor_map(entries, field)
    end
    source = tensor_unit_endpoint(entries, inputs, domain, field)
    target = tensor_unit_endpoint(entries, outputs, codomain, field)
    if isequal(tensor_unit_key_set(inputs), tensor_unit_key_set(outputs)) && all(is_identity_chain ∘ last, entries) &&
       all(entry -> isempty(domain_requirements(last(entry))), entries)
        return one(End(field, source))
    end
    space = Hom(field, source, target)
    arguments = (IndexedTensorMaps(entries), TensorUnitKeys(inputs, outputs), field)
    return Map(tensor_unit_map, arguments, space, default_signature(space), ())
end

is_tensor_unit_map(map::Map) = map.method === tensor_unit_map

function has_tensor_unit_action(map::Map)
    is_tensor_unit_map(map) && return true
    map.method in ((∘), (+), (-), (*)) || return false
    return any(operand -> operand isa Map && has_tensor_unit_action(operand), map.arguments)
end

function tensor_unit_rule_factor(map, local_map, key, space)
    keys = map.arguments[2]
    return (key in keys.input && isequal(domain(local_map), space)) ||
           (key in keys.output && isequal(codomain(local_map), space))
end

function matches_tensor_unit_rules(map, space)
    is_indexed_tensor(space) || return false
    if is_tensor_unit_map(map)
        entries = tensor_map_factors(map)
        return all(tensor_factors(space)) do (key, factor)
            local_map = tensor_lookup(entries, key)
            local_map !== nothing && tensor_unit_rule_factor(map, local_map, key, factor)
        end
    end
    map.method in ((∘), (+), (-), (*)) || return false
    return any(value -> value isa Map && matches_tensor_unit_rules(value, space), map.arguments)
end

function tensor_unit_action(map, input, relations, apply_local)
    factors, keys, field = map.arguments
    if length(keys.input) > 1
        input isa Point && input.method === indexed_tensor || return nothing
        input_factors = tensor_factors(input)
    end
    scalar_images, output = Any[], Pair[]
    isempty(keys.input) && !is_scalar_unit(input) && push!(scalar_images, input)
    for (key, factor) in factors.entries
        argument = if !(key in keys.input)
            one(field)
        elseif length(keys.input) == 1
            input
        else
            tensor_lookup(input_factors, key)
        end
        argument === nothing && return nothing
        value = Base.inferencebarrier(apply_local)(factor, tensor_coordinate_value(argument), key)
        belongs(value, codomain(factor), relations) && tensor_domain_ready(value, relations) ||
            return nothing
        if key in keys.output
            push!(output, key => value)
        else
            is_scalar_unit(value) || push!(scalar_images, value)
        end
    end

    any(is_additive_zero, scalar_images) && return zero(codomain(map), field)
    coefficient = indexed_coefficients(Tuple(scalar_images), field, relations)
    isempty(output) && return coefficient === nothing ? one(field) : coefficient
    image = if length(output) == 1
        last(only(output))
    else
        points = Tuple(tensor_image_point(value, codomain(tensor_lookup(factors.entries, key)), relations)
                       for (key, value) in output)
        any(isnothing, points) && return nothing
        tensor_join_images(points, Tuple(first(entry) for entry in output), field, relations)
    end
    coefficient === nothing && return image
    target = codomain(map)
    return evaluate(scalar_multiplication(target, field), (coefficient, image), relations)
end

function evaluation_reduction(::typeof(tensor_unit_map), map::Map, input, relations)
    apply_local = (factor, value, _) -> evaluate(factor, value, relations)
    return tensor_unit_action(map, input, relations, apply_local)
end

rebuild_constructed(::typeof(tensor_unit_map), value::Map, arguments, relations) =
    construct_core_term(tensor_unit_map, arguments)

function construct_core_term(::typeof(tensor_unit_map),
                             arguments::Tuple{IndexedTensorMaps,TensorUnitKeys,AbstractSpace})
    factors, keys, field = arguments
    return tensor_unit_map(factors.entries, keys.input, keys.output, field)
end

function show_constructed(io::IO, ::typeof(tensor_unit_map), value::Map)
    print(io, '(')
    join(io, tensor_map_factors(value), " ⊗ ")
    keys = value.arguments[2]
    print(io, ") [")
    join(io, keys.input, ", ")
    print(io, " → ")
    join(io, keys.output, ", ")
    print(io, "]")
end
