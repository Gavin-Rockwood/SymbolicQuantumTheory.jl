const VectorValue = Union{Point,Map}
const ScalarValue = Union{Number,Point,ScalarQuotient}

function algebra_value(method, arguments, space)
    if is_function_space(space)
        return Map(method, arguments, space, default_signature(space), ())
    end
    return Point(method, arguments, space, ())
end

is_additive_zero(value::VectorValue) = value.method === zero
is_additive_zero(value::Number) = iszero(value)
is_additive_zero(value) = false
is_scalar_unit(value::Number) = isone(value)
is_scalar_unit(value::Point) = value.method === one
is_scalar_unit(value) = false

function vector_sum(space, left, right)
    is_additive_zero(left) && return right
    is_additive_zero(right) && return left
    left isa Number && right isa Number && return left + right
    if (left isa VectorValue && left.method === (-) && isequal(only(left.arguments), right)) ||
       (right isa VectorValue && right.method === (-) && isequal(only(right.arguments), left))
        return zero(space)
    end
    return algebra_value(+, (left, right), space)
end

function vector_negative(space, value)
    is_additive_zero(value) && return value
    value isa Number && return -value
    value isa VectorValue && value.method === (-) && return only(value.arguments)
    return algebra_value(-, (value,), space)
end

function scaled_vector(space, coefficient, value, field, relations)
    is_additive_zero(coefficient) && return zero(space)
    is_scalar_unit(coefficient) && return value
    is_additive_zero(value) && return value
    coefficient isa Number && value isa Number && return coefficient * value
    native_field = scalar_field(space)
    default_action = scalar_structure_extends(space, native_field, field) &&
                     belongs(coefficient, native_field, relations)
    arguments = default_action ? (coefficient, value) : (coefficient, value, field)
    return algebra_value(*, arguments, space)
end

function block_values(map, argument, slots, relations)
    start = 1
    values = Any[]
    for space in slots
        stop = start + length(product_factors(space)) - 1
        push!(values, evaluate(projection(domain(map), Tuple(start:stop)), argument, relations))
        start = stop + 1
    end
    return Tuple(values)
end

function evaluation_reduction(::typeof(addition), map, argument, relations)
    space = codomain(map)
    length(vector_structures(space)) == 1 || return nothing
    left, right = block_values(map, argument, (space, space), relations)
    return vector_sum(space, left, right)
end

function evaluation_reduction(::typeof(additive_inverse), map, argument, relations)
    space = codomain(map)
    length(vector_structures(space)) == 1 || return nothing
    return vector_negative(space, argument)
end

function evaluation_reduction(::typeof(scalar_multiplication), map, argument, relations)
    space = codomain(map)
    length(vector_structures(space)) == 1 || return nothing
    field = first(product_factors(domain(map)))
    coefficient, value = block_values(map, argument, (field, space), relations)
    coefficient isa ScalarQuotient && (coefficient = guarded_divide(coefficient, relations))
    return scaled_vector(space, coefficient, value, field, relations)
end

function evaluation_reduction(::typeof(multiplication), map, argument, relations)
    space = codomain(map)
    length(vector_structures(space)) == 1 || return nothing
    left, right = block_values(map, argument, (space, space), relations)
    if hom_data(space) !== nothing && left isa Map && right isa Map
        (is_additive_zero(left) || is_additive_zero(right)) && return zero(space)
        return left ∘ right
    end
    if is_scalar_field(space)
        is_scalar_unit(right) && return left
        return scaled_vector(space, left, right, space, relations)
    end
    return nothing
end

function evaluation_reduction(::typeof(+), map::Map, argument, relations)
    left, right = map.arguments
    return evaluate(addition(codomain(map), scalar_field(map.space)),
                    (evaluate(left, argument, relations), evaluate(right, argument, relations)), relations)
end

function evaluation_reduction(::typeof(-), map::Map, argument, relations)
    operation = additive_inverse(codomain(map), scalar_field(map.space))
    return evaluate(operation, evaluate(only(map.arguments), argument, relations), relations)
end

function evaluation_reduction(::typeof(*), map::Map, argument, relations)
    coefficient, value, field = scale_components(map)
    target = codomain(map)
    target_field = extension_action_field(target, field, coefficient, relations)
    return evaluate(scalar_multiplication(target, target_field),
                    (coefficient, evaluate(value, argument, relations)), relations)
end

function evaluation_reduction(::typeof(zero), map::Map, argument, relations)
    return zero(codomain(map), scalar_field(map.space))
end

function scale_components(value)
    coefficient, operand = value.arguments
    field = length(value.arguments) == 2 ? scalar_field(value.space) : value.arguments[3]
    return coefficient, operand, field
end

function linear_argument_reduction(map::Map, argument, relations)
    argument isa VectorValue || return nothing
    isequal(argument.space, domain(map)) || return nothing
    fields = filter(field -> islinear(map, field, relations), linearity_fields(map, relations))
    isempty(fields) && return nothing
    method = argument.method
    if method === evaluate
        return linear_operation_reduction(map, argument, relations)
    end
    target = codomain(map)
    length(vector_structures(target)) == 1 || return nothing
    if method === (+)
        left, right = argument.arguments
        return evaluate(addition(target),
                        (evaluate(map, left, relations), evaluate(map, right, relations)), relations)
    elseif method === (-)
        return evaluate(additive_inverse(target), evaluate(map, only(argument.arguments), relations),
                        relations)
    elseif method === zero
        return zero(target)
    elseif method === (*)
        coefficient, value, action_field = scale_components(argument)
        for field in unique_declarations((action_field, fields...))
            scalar_structure_extends(domain(map), action_field, field) &&
                islinear(map, field, relations) &&
                belongs(coefficient, field, relations) || continue
            target_field = extension_action_field(target, field, coefficient, relations)
            return evaluate(scalar_multiplication(target, target_field),
                            (coefficient, evaluate(map, value, relations)), relations)
        end
    end
    return nothing
end

function linear_operation_reduction(map, argument, relations)
    operation, input = argument.arguments
    kind = operation.method
    kind in (addition, additive_inverse, scalar_multiplication) || return nothing
    resolved = evaluate(operation, input, relations)
    isequal(resolved, argument) || return evaluate(map, resolved, relations)

    source, target = domain(map), codomain(map)
    field = kind === scalar_multiplication ? first(product_factors(domain(operation))) :
            scalar_field(operation.arguments...)
    islinear(map, field, relations) || return nothing
    target_operation = try
        isequal(operation, kind(source, field)) || return nothing
        kind(target, field)
    catch error
        error isa ArgumentError || rethrow()
        return nothing
    end
    if kind === scalar_multiplication
        coefficient, vector = block_values(operation, input, (field, source), relations)
        return evaluate(target_operation, (coefficient, evaluate(map, vector, relations)), relations)
    elseif kind === addition
        left, right = block_values(operation, input, (source, source), relations)
        return evaluate(target_operation,
                        (evaluate(map, left, relations), evaluate(map, right, relations)), relations)
    end
    return evaluate(target_operation, evaluate(map, input, relations), relations)
end

function extension_action_field(space, field, coefficient, relations)
    choices = scalar_fields(space)
    if length(choices) == 1 && scalar_structure_extends(space, only(choices), field) &&
       belongs(coefficient, only(choices), relations)
        return only(choices)
    end
    return field
end

function evaluation_reduction(::typeof(∘), map, argument, relations)
    specialized = Base.inferencebarrier(composition_evaluation)(map.space, map, argument, relations)
    specialized === nothing || return specialized
    ordered = composition_factors(map)
    isempty(ordered) && return nothing
    if any(Base.inferencebarrier(has_tensor_unit_action), ordered)
        return foldr((factor, value) -> evaluate(factor, value, relations), ordered; init=argument)
    end
    last(ordered).method === riesz && return adjoint_expansion_reduction(ordered, argument, relations)
    if length(ordered) > 1 && is_scalar_field(codomain(map)) &&
       hom_data(first(ordered).space) !== nothing
        outer, inner = map.arguments
        return evaluate(outer, evaluate(inner, argument, relations), relations)
    end
    last(ordered).method in (addition, additive_inverse, scalar_multiplication) || return nothing
    for factor in @view ordered[1:end-1]
        any(field -> islinear(factor, field, relations), linearity_fields(factor, relations)) ||
            return nothing
    end
    return foldr((factor, value) -> evaluate(factor, value, relations), ordered; init=argument)
end

composition_evaluation(space, map, argument, relations) = nothing

function arithmetic_space(left::Point, right::Point)
    belongs(right, left.space) && return left.space
    belongs(left, right.space) && return right.space
    throw(DimensionMismatch("the points must share a vector space"))
end

function arithmetic_space(left::Map, right::Map)
    same_endpoints(left.space, right.space) ||
        throw(DimensionMismatch("map arithmetic requires parallel maps"))
    for space in (left.space, right.space)
        if hom_data(space) !== nothing && belongs(left, space) && belongs(right, space)
            return space
        end
    end
    for field in linearity_fields(left)
        if islinear(right, field)
            return Hom(field, domain(left), codomain(left))
        end
    end
    throw(ArgumentError("map arithmetic requires a common linear map space"))
end

Base.:+(left::Point, right::Point) = addition(arithmetic_space(left, right))(left, right)
function Base.:+(left::Point, right::Number)
    is_scalar_field(left.space) || throw(DimensionMismatch("a number can only be added to a scalar point"))
    return addition(left.space)(left, right)
end
Base.:+(left::Number, right::Point) = right + left
Base.:+(left::Map, right::Map) = addition(arithmetic_space(left, right))(left, right)
Base.:-(value::Point) = additive_inverse(value.space)(value)
Base.:-(value::Map) = additive_inverse(arithmetic_space(value, value))(value)
Base.:-(left::Point, right::Point) = left + (-right)
Base.:-(left::Point, right::Number) = left + (-right)
Base.:-(left::Number, right::Point) = left + (-right)
Base.:-(left::Map, right::Map) = left + (-right)

function Base.:*(coefficient::ScalarValue, value::VectorValue)
    space = value isa Map ? arithmetic_space(value, value) : value.space
    return scalar_multiplication(space)(coefficient, value)
end

function Base.:*(left::Point, right::Number)
    is_scalar_field(left.space) || throw(DimensionMismatch("the point must be a scalar"))
    return scalar_multiplication(left.space)(right, left)
end

function Base.:*(left::Map, right::Map)
    space = arithmetic_space(left, right)
    return multiplication(space)(left, right)
end

Base.zero(value::Point) = zero(value.space)
Base.zero(value::Map) = zero(arithmetic_space(value, value))

function operation_requirements(::typeof(+), arguments::Tuple, space::AbstractSpace)
    return map(value -> Assumption(value, Membership(space)), arguments)
end

operation_requirements(::typeof(-), arguments::Tuple, space::AbstractSpace) =
    (Assumption(only(arguments), Membership(space)),)

function operation_requirements(::typeof(*), arguments::Tuple, space::AbstractSpace)
    coefficient, value = arguments
    field = length(arguments) == 2 ? scalar_field(space) : arguments[3]
    return (Assumption(coefficient, Membership(field)), Assumption(value, Membership(space)))
end

rebuild_constructed(::typeof(+), value::VectorValue, arguments, relations) =
    evaluate(addition(value.space), arguments, relations)

rebuild_constructed(::typeof(-), value::VectorValue, arguments, relations) =
    evaluate(additive_inverse(value.space), only(arguments), relations)

function rebuild_constructed(::typeof(*), value::VectorValue, arguments, relations)
    coefficient, operand = arguments
    field = length(arguments) == 2 ? scalar_field(value.space) : arguments[3]
    return evaluate(scalar_multiplication(value.space, field), (coefficient, operand), relations)
end

construct_core_term(::typeof(+), arguments::Tuple{Point,Point}) = (+)(arguments...)
construct_core_term(::typeof(+), arguments::Tuple{Map,Map}) = (+)(arguments...)
construct_core_term(::typeof(-), arguments::Tuple{VectorValue}) = (-)(arguments...)
construct_core_term(::typeof(*), arguments::Tuple{ScalarValue,VectorValue}) = (*)(arguments...)

"""
    collect_coefficients(value, [relations])

Collect scalar coefficients of structurally equal terms in a vector or
linear-map sum. Map factors remain in their written order. A supplied
equation can justify collecting two terms that differ structurally.
"""
function collect_coefficients(value::VectorValue, relations::Relations=Relations())
    value.method in ((+), (*)) || return value
    all(condition -> condition_status(condition, relations) === Established,
        domain_requirements(value)) || return value
    space = value.space
    field = scalar_field(space)
    if value.method === (*)
        coefficient, term = coefficient_term(value, space, field, relations)
        reduced = reduce_exact_scalar(coefficient, relations)
        isequal(coefficient, reduced) && return value
        result = evaluate(scalar_multiplication(space, field), (reduced, term), relations)
        return valid_replacement(value, result, relations) &&
               preserves_guarantees(value, result, relations) ? result : value
    end
    summands = ordered_summands(value, space)
    terms = Any[]
    coefficients = Any[]
    combined = false
    for summand in summands
        coefficient, term = coefficient_term(summand, space, field, relations)
        index = findfirst(terms) do existing
            isequal(existing, term) || (existing isa VectorValue && term isa VectorValue &&
                condition_status(Assumption(existing, EqualTo(term)), relations) === Established
            )
        end
        if index === nothing
            push!(terms, term)
            push!(coefficients, coefficient)
        else
            coefficients[index] = evaluate(addition(field), (coefficients[index], coefficient), relations)
            combined = true
        end
    end
    for index in eachindex(coefficients)
        coefficient = coefficients[index]
        reduced = reduce_exact_scalar(coefficient, relations)
        combined |= !isequal(coefficient, reduced)
        coefficients[index] = reduced
    end
    combined || return value
    groups = map(coefficients, terms) do coefficient, term
        evaluate(scalar_multiplication(space, field), (coefficient, term), relations)
    end
    result = foldl((left, right) -> evaluate(addition(space), (left, right), relations), groups)
    valid_replacement(value, result, relations) &&
        preserves_guarantees(value, result, relations) || return value
    return result
end

function coefficient_term(value, space, field, relations)
    if value isa VectorValue && value.method === (*)
        coefficient, operand, action = scale_components(value)
        if scalar_structure_extends(value.space, action, field) &&
           belongs(coefficient, field, relations) && belongs(operand, space, relations)
            return coefficient, operand
        end
    end
    return one(field), value
end

function ordered_summands(value, space)
    result = Any[]
    pending = Any[value]
    while !isempty(pending)
        current = pop!(pending)
        if current isa VectorValue && current.method === (+) && isequal(current.space, space)
            left, right = current.arguments
            push!(pending, right, left)
        else
            push!(result, current)
        end
    end
    return result
end

function show_constructed(io::IO, ::typeof(+), value::VectorValue)
    left, right = value.arguments
    print(io, '(')
    show(io, left)
    print(io, " + ")
    show(io, right)
    print(io, ')')
end

function show_constructed(io::IO, ::typeof(-), value::VectorValue)
    print(io, '-')
    show(io, only(value.arguments))
end

function show_constructed(io::IO, ::typeof(*), value::VectorValue)
    coefficient, operand, _ = scale_components(value)
    wrap = coefficient isa Complex ||
           (coefficient isa Symbolics.Num && TermInterface.iscall(Symbolics.value(coefficient)))
    print(io, '(')
    wrap && print(io, '(')
    show(io, coefficient)
    wrap && print(io, ')')
    print(io, " * ")
    show(io, operand)
    print(io, ')')
end
