struct TensorStructure <: VectorSpaceStructure
    field::AbstractSpace
end

const TensorSpace = Space{TensorStructure}

is_tensor_space(::AbstractSpace) = false
is_tensor_space(value::TensorSpace) = value.method in (tensor, indexed_tensor)
is_indexed_tensor(::AbstractSpace) = false
is_indexed_tensor(value::TensorSpace) = value.method === indexed_tensor

"""The ordered factors of a tensor, or its key-to-factor pairs when indexed."""
tensor_factors(space::TensorSpace) = space.arguments

function tensor_factors(point::Point)
    point.method in (tensor, indexed_tensor) ||
        throw(ArgumentError("expected a pure tensor point"))
    return point.arguments
end

function tensor_field(spaces, field)
    if field === nothing
        candidates = unique_declarations(Tuple(Iterators.flatten(map(scalar_fields, spaces))))
        common = filter(candidate -> all(space -> length(vector_choices(space, candidate)) == 1,
                                         spaces), candidates)
        length(common) == 1 ||
            throw(ArgumentError("tensor factors need a unique common scalar field or an explicit choice"))
        return only(common)
    end
    field isa AbstractSpace && is_scalar_field(field) ||
        throw(ArgumentError("a tensor product requires a scalar field"))
    for space in spaces
        select_vector_structure(space, field)
    end
    return field
end

function positional_tensor_block(space, field)
    return is_tensor_space(space) && !is_indexed_tensor(space) && isequal(scalar_field(space), field) ?
           tensor_factors(space) : (space,)
end

"""
    tensor(V, W, ...; field)
    V ⊗ W

The ordered algebraic tensor product over one scalar field. Positional products
over the same field flatten by associativity.
"""
function tensor(first::AbstractSpace, second::AbstractSpace, rest::AbstractSpace...; field=nothing)
    spaces = (first, second, rest...)
    selected = tensor_field(spaces, field)
    ordered = Tuple(Iterators.flatten(map(space -> positional_tensor_block(space, selected), spaces)))
    return Space(tensor, ordered, nothing, (), (TensorStructure(selected),))
end

⊗(left, right) = tensor(left, right)

function check_tensor_keys(pairs)
    isempty(pairs) && throw(ArgumentError("an indexed tensor needs at least one factor"))
    all(entry -> entry.first isa Union{Symbol,AbstractSpace}, pairs) ||
        throw(ArgumentError("tensor keys must be symbols or spaces"))
    allunique(map(first, pairs)) || throw(ArgumentError("tensor keys must be distinct"))
    return nothing
end

"""
    indexed_tensor(key => factor, ...; field)

An algebraic tensor product with structurally keyed factors. Inspection
preserves the supplied pairs, while equality is independent of their order.
"""
function indexed_tensor(first::Pair{<:Any,<:AbstractSpace},
                        rest::Pair{<:Any,<:AbstractSpace}...; field=nothing)
    pairs = (first, rest...)
    check_tensor_keys(pairs)
    selected = tensor_field(map(last, pairs), field)
    return Space(indexed_tensor, pairs, nothing, (), (TensorStructure(selected),))
end

indexed_tensor(; field=nothing) = throw(ArgumentError("an indexed tensor needs at least one factor"))
indexed_tensor(pairs::Pair...; field=nothing) =
    throw(ArgumentError("indexed factors must all be spaces, all points, or all maps"))

function indexed_tensor_coefficient end

space_identity_arguments(::typeof(indexed_tensor), arguments) = Set(arguments)
point_identity_arguments(::typeof(indexed_tensor), arguments) = Set(arguments)
point_identity_arguments(::typeof(indexed_tensor_coefficient), arguments) =
    Set(value => count(item -> isequal(item, value), arguments)
        for value in unique_declarations(arguments))

function append_positional_tensor!(result, value, field)
    if value.method === tensor && isequal(scalar_field(value.space), field)
        append!(result, tensor_factors(value))
    else
        push!(result, value)
    end
    return result
end

function tensor_factor_scale(value, field, relations)
    if value.method === (*)
        coefficient, vector, action_field = scale_components(value)
        if (scalar_structure_extends(value.space, field, action_field) ||
            scalar_structure_extends(value.space, action_field, field)) &&
           belongs(coefficient, field, relations)
            return coefficient, vector
        end
    elseif value.method === (-) && belongs(-1, field, relations)
        return -1, only(value.arguments)
    end
    return nothing, value
end

function multiply_tensor_coefficients(left, right, field, relations)
    left isa Number && right isa Number && return left * right
    return Base.inferencebarrier(evaluate)(multiplication(field), (left, right), relations)
end

function finish_tensor_point(space, method, arguments, coefficient, relations)
    pure = Point(method, arguments, space, ())
    (coefficient === nothing || is_scalar_unit(coefficient)) && return pure
    # Scalar multiplication evaluates a map and can re-enter tensor evaluation.
    return Base.inferencebarrier(evaluate)(scalar_multiplication(space), (coefficient, pure), relations)
end

tensor_domain_ready(value, relations) =
    isempty(Base.inferencebarrier(domain_conditions)(value, relations)::Tuple)

function tensor_points(values::Tuple, field, relations=Relations())
    space = tensor(map(value -> value.space, values)...; field)
    field = scalar_field(space)
    written_factors = Point[]
    for value in values
        append_positional_tensor!(written_factors, value, field)
    end
    written = Point(tensor, Tuple(written_factors), space, ())
    tensor_domain_ready(written, relations) || return written

    result = Point[]
    coefficient = nothing
    for value in written_factors
        while true
            is_additive_zero(value) && return zero(space)
            scalar, operand = tensor_factor_scale(value, field, relations)
            if scalar === nothing
                append_positional_tensor!(result, operand, field)
                break
            end
            coefficient = coefficient === nothing ? scalar :
                          multiply_tensor_coefficients(coefficient, scalar, field, relations)
            value = operand
        end
    end
    return finish_tensor_point(space, tensor, Tuple(result), coefficient, relations)
end

"""Form a pure tensor, pulling scalar coefficients out of its factors."""
tensor(first::Point, second::Point, rest::Point...; field=nothing) =
    tensor_points((first, second, rest...), field)

function indexed_coefficients(values, field, relations)
    isempty(values) && return nothing
    length(values) == 1 && return only(values)
    if all(value -> value isa Number, values)
        # The order here affects only scalar arithmetic (e.g. floating rounding).
        ordered = sort!(collect(values); by=value -> (string(typeof(value)), repr(value)))
        return foldl((left, right) -> multiply_tensor_coefficients(left, right, field, relations), ordered)
    end
    return Point(indexed_tensor_coefficient, Tuple(values), field, ())
end

function indexed_tensor_points(pairs::Tuple, field, relations=Relations())
    space = indexed_tensor(map(entry -> first(entry) => last(entry).space, pairs)...; field)
    field = scalar_field(space)
    written = Point(indexed_tensor, pairs, space, ())
    tensor_domain_ready(written, relations) || return written

    result, coefficients = Pair[], Any[]
    for (key, value) in pairs
        coefficient = nothing
        while true
            is_additive_zero(value) && return zero(space)
            scalar, operand = tensor_factor_scale(value, field, relations)
            if scalar === nothing
                push!(result, key => operand)
                break
            end
            coefficient = coefficient === nothing ? scalar :
                          multiply_tensor_coefficients(coefficient, scalar, field, relations)
            value = operand
        end
        coefficient === nothing || push!(coefficients, coefficient)
    end
    coefficient = indexed_coefficients(coefficients, field, relations)
    return finish_tensor_point(space, indexed_tensor, Tuple(result), coefficient, relations)
end

indexed_tensor(first::Pair{<:Any,<:Point}, rest::Pair{<:Any,<:Point}...; field=nothing) =
    indexed_tensor_points((first, rest...), field)

expression_operands(pair::Pair) = (last(pair),)
rebuild_expression(pair::Pair, values::Tuple, relations::Relations) = first(pair) => only(values)

rebuild_constructed(::typeof(tensor), value::Point, arguments, relations) =
    tensor_points(arguments, scalar_field(value.space), relations)
rebuild_constructed(::typeof(indexed_tensor), value::Point, arguments, relations) =
    indexed_tensor_points(arguments, scalar_field(value.space), relations)
rebuild_constructed(::typeof(indexed_tensor_coefficient), value::Point, arguments, relations) =
    indexed_coefficients(arguments, value.space, relations)

construct_core_term(::typeof(tensor), arguments::Tuple{Point,Point,Vararg{Point}}) =
    tensor(arguments...)
construct_core_term(::typeof(indexed_tensor), arguments::Tuple{Vararg{Pair{<:Any,<:Point}}}) =
    indexed_tensor(arguments...)

"""Construct the canonical multilinear map into a positional tensor space."""
function tensor_map(space::TensorSpace)
    !is_indexed_tensor(space) || throw(ArgumentError("tensor_map requires a positional tensor space"))
    components = tensor_factors(space)
    field = scalar_field(space)
    domain = productspace(components...)
    signature = Signature(components; field, linear=Tuple(eachindex(components)))
    return Map(tensor_map, (space,), Maps(domain, space), signature, ())
end

function evaluation_reduction(::typeof(tensor_map), map, argument, relations)
    values = block_values(map, argument, map.signature.spaces, relations)
    all(value -> value isa Point, values) || return nothing
    result = tensor_points(values, map.signature.field, relations)
    return isequal(result.space, codomain(map)) ? result : nothing
end

rebuild_constructed(::typeof(tensor_map), map::Map, arguments, relations) = tensor_map(only(arguments))
construct_core_term(::typeof(tensor_map), arguments::Tuple{TensorSpace}) = tensor_map(only(arguments))

tensor_factor_spaces(space::TensorSpace) =
    is_indexed_tensor(space) ? map(last, tensor_factors(space)) : tensor_factors(space)

function finite_dimensional(space::TensorSpace, field, relations)
    tensor_field = scalar_field(space)
    return scalar_structure_extends(space, tensor_field, field) &&
           all(factor -> finite_dimensional(factor, tensor_field, relations), tensor_factor_spaces(space))
end

function tensor_factor_dimension(space::AbstractSpace, field, relations)
    if space isa Space
        for prop in (space.properties..., (entry.property for entry in relations.assumptions
                                            if isequal(entry.subject, space))...)
            if prop.predicate === :finite_dimensional && length(prop.parameters) == 2 &&
               isequal(first(prop.parameters), field)
                return last(prop.parameters)
            end
        end
        if is_scalar_field(space) && native_field_kind(space) in (:real, :complex)
            isequal(space, field) && return 1
            isequal(space, ComplexField()) && isequal(field, RealField()) && return 2
        elseif space.method === Space
            return tensor_factor_dimension(space.underlying, field, relations)
        elseif is_product_space(space)
            dimensions = map(factor -> tensor_factor_dimension(factor, field, relations), factors(space))
            any(isnothing, dimensions) || return sum(BigInt.(dimensions))
        end
    end
    return nothing
end

function tensor_factor_dimension(space::TensorSpace, field, relations)
    selected = scalar_field(space)
    isequal(field, selected) || return nothing
    dimensions = map(factor -> tensor_factor_dimension(factor, field, relations), tensor_factor_spaces(space))
    any(isnothing, dimensions) && return nothing
    return prod(BigInt.(dimensions))
end

function analytic_space_guarantee(space::TensorSpace, property::Property, relations)
    if property.predicate === :finite_dimensional && length(property.parameters) == 2
        field, dimension = property.parameters
        return isequal(tensor_factor_dimension(space, field, relations), dimension)
    end
    return invoke(analytic_space_guarantee, Tuple{Space,Property,Any}, space, property, relations)
end

function show_indexed_tensor(io::IO, pairs)
    print(io, "⊗{")
    for (index, entry) in enumerate(pairs)
        index == 1 || print(io, ", ")
        print(io, first(entry), " => ")
        show(io, last(entry))
    end
    print(io, '}')
end

function Base.show(io::IO, space::TensorSpace)
    if is_indexed_tensor(space)
        show_indexed_tensor(io, tensor_factors(space))
    else
        join(io, tensor_factors(space), " ⊗ ")
    end
end

show_constructed(io::IO, ::typeof(tensor), value::Point) = join(io, tensor_factors(value), " ⊗ ")
show_constructed(io::IO, ::typeof(indexed_tensor), value::Point) = show_indexed_tensor(io, tensor_factors(value))
show_constructed(io::IO, ::typeof(indexed_tensor_coefficient), value::Point) =
    join(io, value.arguments, " * ")
