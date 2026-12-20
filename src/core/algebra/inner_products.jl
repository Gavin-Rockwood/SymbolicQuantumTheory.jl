"""An inner product over a real or complex field, with immutable defining data."""
struct InnerProductStructure <: VectorSpaceStructure
    field::AbstractSpace
    label

    function InnerProductStructure(field::AbstractSpace, label=:standard)
        native_field_kind(field) in (:real, :complex) ||
            throw(ArgumentError("an inner product requires a real or complex scalar field"))
        check_defining_data(label)
        return new(field, label)
    end
end

"""Equip a vector space with a selected inner product."""
function InnerProductSpace(space::AbstractSpace, label=:standard; properties=(), complete=false)
    data = label isa InnerProductStructure ? label : InnerProductStructure(scalar_field(space), label)
    supports_scalar_field(space, data.field) ||
        throw(ArgumentError("the pairing field must match the underlying vector structure"))
    declarations = complete ? (properties..., Complete(data)) : properties
    return Space(space, data; properties=declarations)
end

pairing_choices(::AbstractSpace) = ()
function pairing_choices(space::Space)
    declared = filter(data -> data isa InnerProductStructure, space.structures)
    isempty(declared) || return declared
    if native_field_kind(space) in (:real, :complex)
        return (InnerProductStructure(space),)
    end
    if space.method === Space
        return pairing_choices(space.underlying)
    end
    return ()
end

function pairing_data(space::AbstractSpace)
    choices = pairing_choices(space)
    isempty(choices) && throw(ArgumentError("space has no inner product"))
    length(choices) == 1 || throw(ArgumentError("select an inner product explicitly"))
    return only(choices)
end

pairing_data(space::AbstractSpace, ::Nothing) = pairing_data(space)

function pairing_data(space::AbstractSpace, selection)
    choices = pairing_choices(space)
    matches = filter(data -> isequal(data, selection) || isequal(data.label, selection), choices)
    length(matches) == 1 || throw(ArgumentError("the selection must identify one available inner product"))
    return only(matches)
end

function pairing_data(space::AbstractSpace, selection::Map)
    selection.method === inner_product && isequal(first(selection.arguments), space) ||
        throw(ArgumentError("expected an inner product map on the supplied space"))
    return pairing_data(space, selection.arguments[2:end]...)
end

function pairing_arguments(space, choice)
    return length(pairing_choices(space)) == 1 ? (space,) : (space, choice)
end

"""Construct the selected inner product map, linear in its second slot."""
function inner_product(space::AbstractSpace, selection...)
    data = pairing_data(space, selection...)
    field = data.field
    signature = native_field_kind(field) === :real ?
        Signature((space, space); field, linear=(1, 2)) :
        Signature((space, space); field, conjugate_linear=(1,), linear=(2,))
    return Map(inner_product, pairing_arguments(space, data), Maps(space × space, field),
               signature, ())
end

"""Construct the norm induced by the selected inner product."""
function induced_norm(space::AbstractSpace, selection...)
    data = pairing_data(space, selection...)
    return Map(induced_norm, pairing_arguments(space, data), Maps(space, RealField()),
               Signature((space,)), ())
end

"""Construct the metric induced by the selected inner product."""
function induced_metric(space::AbstractSpace, selection...)
    data = pairing_data(space, selection...)
    source = space × space
    return Map(induced_metric, pairing_arguments(space, data), Maps(source, RealField()),
               Signature((source,)), ())
end

function inner_carrier(space::AbstractSpace)
    while space isa Space && space.method === Space &&
          any(data -> data isa InnerProductStructure, space.structures)
        space = space.underlying
    end
    return space
end

inner_product_carrier(source::AbstractSpace, target::AbstractSpace) =
    isequal(inner_carrier(source), inner_carrier(target))

function conjugated_scalar(value::Point, relations=Relations())
    belongs(value, RealField(), relations) && return value
    belongs(value, ComplexField(), relations) || throw(ArgumentError("conjugation requires a scalar point"))
    value.method === conj && return only(value.arguments)
    return Point(conj, (value,), ComplexField(), ())
end

conjugated_scalar(value::Number, relations=Relations()) = conj(value)
Base.conj(value::Point) = conjugated_scalar(value)

function block_scale(vector, field)
    vector isa VectorValue || return nothing
    if vector.method === (*)
        coefficient, operand, action = scale_components(vector)
        return scalar_structure_extends(vector.space, action, field) ? (coefficient, operand) : nothing
    end
    if vector.method === productpoint && inner_carrier(vector.space) isa Space{ProductSpace}
        components = map(value -> block_scale(value, field), vector.arguments)
        any(isnothing, components) && return nothing
        coefficient = first(first(components))
        all(item -> isequal(first(item), coefficient), components) || return nothing
        return coefficient, productpoint(vector.space, map(last, components))
    end
    return nothing
end

function evaluation_reduction(::typeof(inner_product), b::Map, argument, relations)
    first_vector, second_vector = block_values(b, argument, b.signature.spaces, relations)
    field = codomain(b)
    if first_vector isa Number && second_vector isa Number
        return conj(first_vector) * second_vector
    elseif is_additive_zero(first_vector) || is_additive_zero(second_vector)
        return zero(field)
    end
    carrier = first(b.arguments)
    basis_value = basis_pairing_value(first_vector, second_vector, carrier,
                                      pairing_data(carrier, b.arguments[2:end]...))
    basis_value === nothing || return basis_value
    vectors = (first_vector, second_vector)
    left, right = map(vector -> block_scale(vector, field), vectors)
    if left !== nothing || right !== nothing
        scalar_left = left === nothing ? one(field) :
            (1 in b.signature.conjugate_linear ? conjugated_scalar(first(left), relations) : first(left))
        scalar_right = right === nothing ? one(field) : first(right)
        scalar = evaluate(multiplication(field), (scalar_left, scalar_right), relations)
        replacement = (left === nothing ? first_vector : last(left),
                       right === nothing ? second_vector : last(right))
        return evaluate(multiplication(field), (scalar, evaluate(b, replacement, relations)), relations)
    end
    for (index, vector) in pairs(vectors)
        vector isa VectorValue || continue
        if vector.method === (+)
            terms = map(vector.arguments) do operand
                evaluate(b, Base.setindex((first_vector, second_vector), operand, index), relations)
            end
            return evaluate(addition(field), terms, relations)
        end
    end
    return nothing
end

basis_pairing_value(left, right, space, pairing) = nothing

"""The guarantee that a scalar is real and nonnegative."""
Nonnegative() = Property(:nonnegative)

function numeric_nonnegative_status(value::Number)
    is_concrete_scalar(value) || return Unresolved
    status = real_scalar_status(value)
    status === Established || return status
    real_value = real(value)
    return isfinite(real_value) && real_value >= 0 ? Established : Contradicted
end

satisfies(value::Number, property::Property) =
    isequal(property, Nonnegative()) && numeric_nonnegative_status(value) === Established

function real_nonnegative_value(value::Point, relations=Relations())
    value.method === evaluate || return false
    operation, argument = value.arguments
    operation.method in (induced_norm, induced_metric) && return true
    operation.method === inner_product || return false
    argument isa Point && argument.method === productpoint || return false
    width = length(product_factors(first(operation.arguments)))
    isequal(argument.arguments[1:width], argument.arguments[(width + 1):end]) && return true
    all(condition -> condition_status(condition, relations) === Established,
        domain_requirements(argument)) || return false
    left, right = block_values(operation, argument, operation.signature.spaces, relations)
    right isa VectorValue && right.method === evaluate || return false
    operator, input = right.arguments
    space = first(operation.arguments)
    isequal(left, input) && isequal(domain(operator), space) && isequal(codomain(operator), space) ||
        return false
    choice = pairing_data(space, operation.arguments[2:end]...)
    return satisfies(operator, Positive(choice), relations)
end

function evaluation_reduction(::typeof(induced_norm), map::Map, argument, relations)
    argument isa Number && return abs(argument)
    is_additive_zero(argument) && return 0
    return nothing
end

function evaluation_reduction(::typeof(induced_metric), map::Map, argument, relations)
    space = first(map.arguments)
    left, right = block_values(map, argument, (space, space), relations)
    left isa Number && right isa Number && return abs(left - right)
    return isequal(left, right) ? 0 : nothing
end

const InnerProductOperation = Union{typeof(inner_product),typeof(induced_norm),typeof(induced_metric)}

rebuild_constructed(operation::InnerProductOperation, value::Map, arguments, relations) =
    operation(arguments...)
construct_core_term(operation::InnerProductOperation, arguments::Tuple) = operation(arguments...)

function show_constructed(io::IO, operation::InnerProductOperation, value::Map)
    print(io, operation, '(')
    join(io, value.arguments, ", ")
    print(io, ')')
end
