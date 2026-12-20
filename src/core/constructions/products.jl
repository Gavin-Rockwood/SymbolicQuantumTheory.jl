"""Structure of an ordered Cartesian product."""
struct ProductSpace <: AbstractStructure end

is_product_space(::AbstractSpace) = false
is_product_space(space::Space) =
    space.method === (×) || (space.method === Space && is_product_space(space.underlying))

"""Return a product's individual factors, in order."""
function factors(space::Space)
    is_product_space(space) || throw(ArgumentError("expected a Cartesian product"))
    return space.method === (×) ? space.arguments : factors(space.underlying)
end

product_factors(space::AbstractSpace) = is_product_space(space) ? factors(space) : (space,)

same_product_carrier(left::AbstractSpace, right::AbstractSpace) =
    is_product_space(left) && is_product_space(right) && isequal(factors(left), factors(right))

"""
    productspace(X, Y, ...)
    X × Y

Construct a Cartesian product, flattening nested products in written order.
"""
function productspace(first::AbstractSpace, second::AbstractSpace, rest::AbstractSpace...)
    ordered = (product_factors(first)..., product_factors(second)...,
               Iterators.flatten(map(product_factors, rest))...)
    return Space(×, ordered, nothing, (), (ProductSpace(),))
end

(×)(first::AbstractSpace, second::AbstractSpace, rest::AbstractSpace...) =
    productspace(first, second, rest...)

"""
    projection(product, index)
    projection(product, indices...)

Construct a projection onto the selected factor positions. A tuple of indices
is also accepted. Selection preserves order and repeated indices.
"""
projection(space::AbstractSpace, first::Integer, rest::Integer...) =
    projection(space, (first, rest...))

function projection(space::Space, indices::Tuple)
    ordered = factors(space)
    if isempty(indices) ||
       !all(index -> index isa Integer && !(index isa Bool) && 1 <= index <= length(ordered), indices)
        throw(ArgumentError("projection indices must select one or more product factors"))
    end
    positions = map(Int, indices)
    selected = map(index -> ordered[index], positions)
    target = length(selected) == 1 ? only(selected) : productspace(selected...)
    return Map(projection, (space, positions), Maps(space, target), Signature((space,)), ())
end

function append_product_values!(values, argument, relations)
    if argument isa Tuple
        for element in argument
            append_product_values!(values, element, relations)
        end
    elseif argument isa Point && is_product_space(argument.space)
        # Expanding an opaque point evaluates projections, which can
        # recursively normalize product inputs again.
        Base.inferencebarrier(append_product_point!)(values, argument, relations)
    else
        push!(values, argument)
    end
    return values
end

function append_product_point!(values, argument, relations)
    if argument.method === productpoint && isempty(domain_conditions(argument, relations))
        append!(values, argument.arguments)
    else
        for index in eachindex(factors(argument.space))
            push!(values, evaluate(projection(argument.space, index), argument, relations))
        end
    end
    return values
end

function product_values(arguments, relations)
    values = Any[]
    append_product_values!(values, arguments, relations)
    return Tuple(values)
end

function make_product_point(space::Space, values::Tuple, relations; properties=())
    is_product_space(space) || throw(ArgumentError("expected a Cartesian product space"))
    length(values) == length(factors(space)) ||
        throw(ArgumentError("expected one argument for each product factor"))
    value = Point(productpoint, values, space, properties)
    for requirement in domain_requirements(value)
        condition_status(requirement, relations) === Contradicted &&
            throw(ArgumentError("a product point component does not belong to its factor space"))
    end
    return value
end

"""
    productpoint(values...)
    productpoint(product, values...)

Construct an ordered point of a Cartesian product. Nested tuples and product
points supply their factors in order. Supplying the target explicitly also
allows unresolved factor memberships to remain visible as domain conditions.
"""
function productpoint(arguments...; relations=Relations())
    values = product_values(arguments, relations)
    length(values) >= 2 || throw(ArgumentError("a Cartesian product point needs at least two factors"))
    all(value -> value isa Union{Map,Point}, values) ||
        throw(ArgumentError("inferred product points require symbolic components with distinguished spaces"))
    spaces = map(value -> value.space, values)
    return make_product_point(productspace(spaces...), values, relations)
end

productpoint(space::Space, arguments...; relations=Relations()) =
    make_product_point(space, product_values(arguments, relations), relations)

function operation_requirements(::typeof(productpoint), arguments::Tuple, space::Space)
    return map((value, factor) -> Assumption(value, Membership(factor)), arguments, factors(space))
end

function belongs(arguments::Tuple, space::Space, relations::Relations)
    is_product_space(space) ||
        return invoke(belongs, Tuple{Any,AbstractSpace,Relations}, arguments, space, relations)
    try
        return isempty(domain_conditions(productpoint(space, arguments; relations), relations))
    catch error
        error isa ArgumentError || rethrow()
        return false
    end
end

belongs(arguments::Tuple, space::Space) =
    is_product_space(space) && belongs(arguments, space, Relations())

function normalize_argument(space::Space, argument::Tuple, relations)
    return is_product_space(space) ? productpoint(space, argument; relations) : argument
end

"""Pair maps with a common source into one map into the product of their targets."""
function pairing(first::Map, second::Map, rest::Map...)
    components = (first, second, rest...)
    source = domain(first)
    all(map -> isequal(domain(map), source), components) ||
        throw(DimensionMismatch("paired maps must have the same domain"))
    target = productspace(map(codomain, components)...)
    return Map(pairing, components, Maps(source, target), Signature((source,)), ())
end

function (×)(first::Map, second::Map, rest::Map...)
    components = (first, second, rest...)
    source = productspace(map(domain, components)...)
    target = productspace(map(codomain, components)...)
    return Map(×, components, Maps(source, target), Signature((source,)), ())
end

function evaluation_reduction(::typeof(projection), map::Map, argument, relations)
    argument isa Point && argument.method === productpoint || return nothing
    space, indices = map.arguments
    same_product_carrier(space, argument.space) || return nothing
    selected = map_components(argument.arguments, indices)
    length(selected) == 1 && return only(selected)
    target = codomain(map)
    original = projected_argument(selected, target)
    return original === nothing ? make_product_point(target, selected, relations) : original
end

map_components(components, indices) = map(index -> components[index], indices)

# Regroup projections of the same opaque product point into that point.
function projected_argument(values, space)
    original = nothing
    for (index, value) in pairs(values)
        value isa Union{Map,Point} && value.method === evaluate || return nothing
        projector, argument = value.arguments
        projector.method === projection || return nothing
        projector_space, indices = projector.arguments
        same_product_carrier(projector_space, space) && indices == (index,) || return nothing
        original === nothing || isequal(original, argument) || return nothing
        original = argument
    end
    return original
end
function evaluation_reduction(::typeof(pairing), map::Map, argument, relations)
    values = Tuple(evaluate(component, argument, relations) for component in map.arguments)
    return productpoint(codomain(map), values; relations)
end

function evaluation_reduction(::typeof(×), map::Map, argument, relations)
    source = domain(map)
    start = 1
    values = Any[]
    for component in map.arguments
        stop = start + length(product_factors(domain(component))) - 1
        block = projection(source, Tuple(start:stop))
        input = evaluate(block, argument, relations)
        push!(values, evaluate(component, input, relations))
        start = stop + 1
    end
    return productpoint(codomain(map), Tuple(values); relations)
end

projection_reduction(outer_method, inner_method, outer, inner, relations) = nothing

function projection_reduction(::typeof(projection), ::typeof(pairing),
                              outer, inner, relations)
    _, indices = outer.arguments
    start = 1
    for component in inner.arguments
        stop = start + length(product_factors(codomain(component))) - 1
        indices == Tuple(start:stop) && return component
        start = stop + 1
    end
    return nothing
end

function projection_reduction(::typeof(projection), ::typeof(×), outer, inner, relations)
    _, indices = outer.arguments
    input_start = output_start = 1
    for component in inner.arguments
        input_stop = input_start + length(product_factors(domain(component))) - 1
        output_stop = output_start + length(product_factors(codomain(component))) - 1
        if indices == Tuple(output_start:output_stop)
            return component ∘ projection(domain(inner), Tuple(input_start:input_stop))
        end
        input_start = input_stop + 1
        output_start = output_stop + 1
    end
    return nothing
end

function cartesian_eta(value::Map)
    offset = 1
    common = nothing
    for component in value.arguments
        if component.method === projection
            projector = component
            input = identitymap(domain(projector))
        elseif component.method === (∘) && first(component.arguments).method === projection
            projector, input = component.arguments
        else
            return nothing
        end
        space, indices = projector.arguments
        isequal(space, codomain(value)) || return nothing
        indices == Tuple(offset:(offset + length(indices) - 1)) || return nothing
        offset += length(indices)
        common === nothing || isequal(common, input) || return nothing
        common = input
    end
    return common
end

"""
    simplify_projection(composition, relations=Relations())

Apply an available projection law to a composition when its domain requirements
are established. Return the original composition when no guarded law applies.
"""
function simplify_projection(value::Map, relations::Relations=Relations())
    all(condition -> condition_status(condition, relations) === Established,
        domain_requirements(value)) || return value
    result = if value.method === (∘)
        outer, inner = value.arguments
        projection_reduction(outer.method, inner.method, outer, inner, relations)
    elseif value.method === pairing
        cartesian_eta(value)
    else
        nothing
    end
    result === nothing && return value
    accepted_replacement(value, result, relations, false) || return value
    return result
end

function Base.show(io::IO, space::Space{ProductSpace})
    join(io, factors(space), " × ")
end

show_constructed(io::IO, ::typeof(productpoint), value::Point) = show(io, value.arguments)

function show_constructed(io::IO, ::typeof(pairing), value::Map)
    print(io, '⟨')
    join(io, value.arguments, ", ")
    print(io, '⟩')
end

function show_constructed(io::IO, ::typeof(×), value::Map)
    print(io, '(')
    join(io, value.arguments, " × ")
    print(io, ')')
end

function show_constructed(io::IO, ::typeof(projection), value::Map)
    space, indices = value.arguments
    print(io, "π[")
    join(io, indices, ',')
    print(io, "](")
    show(io, space)
    print(io, ')')
end

rebuild_constructed(::typeof(productpoint), value::Point, arguments, relations) =
    make_product_point(value.space, arguments, relations; properties=value.properties)

rebuild_constructed(::typeof(pairing), value::Map, arguments, relations) = pairing(arguments...)
rebuild_constructed(::typeof(×), value::Map, arguments, relations) = (×)(arguments...)
rebuild_constructed(::typeof(projection), value::Map, arguments, relations) = projection(arguments...)

construct_core_term(::typeof(productpoint), arguments::Tuple) = productpoint(arguments...)
construct_core_term(::typeof(pairing), arguments::Tuple{Vararg{Map}}) = pairing(arguments...)
construct_core_term(::typeof(×), arguments::Tuple{Vararg{Map}}) = (×)(arguments...)
construct_core_term(::typeof(projection), arguments::Tuple{AbstractSpace,Tuple}) = projection(arguments...)
