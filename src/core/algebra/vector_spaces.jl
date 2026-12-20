"""Declare a named vector space over the supplied scalar field."""
VectorSpace(name::Symbol, field::AbstractSpace; properties=()) =
    Space(Space(name), VectorSpaceStructure(field); properties)

vector_structures(::AbstractSpace) = ()
function vector_structures(space::Space)
    choices = filter(data -> data isa VectorSpaceStructure, space.structures)
    if space.underlying isa AbstractSpace
        isempty(choices) && return vector_structures(space.underlying)
        choices = map(choices) do data
            if data isa InnerProductStructure
                inherited = vector_choices(space.underlying, data.field)
                length(inherited) == 1 && return only(inherited)
            end
            return data
        end
    end
    return unique_declarations(choices)
end

function vector_structures(space::Space{ProductSpace})
    components = factors(space)
    candidates = unique_declarations(Tuple(Iterators.flatten(map(scalar_fields, components))))
    common = filter(field -> all(component -> length(vector_choices(component, field)) == 1,
                                 components), candidates)
    return map(VectorSpaceStructure, common)
end

structure_field(space::AbstractSpace, data::VectorSpaceStructure) = data.field
structure_field(space::AbstractSpace, data::FieldStructure) = space

scalar_fields(space::AbstractSpace) =
    unique_declarations(map(data -> structure_field(space, data), vector_structures(space)))

supports_scalar_field(space::AbstractSpace, field::AbstractSpace) =
    any(choice -> field_extends(choice, field), scalar_fields(space))

# A chosen real structure need not be the restriction of an independently
# declared complex structure on the same space.
function scalar_structure_extends(space, source, target)
    isequal(source, target) && return true
    return field_extends(source, target) &&
           !any(field -> isequal(field, target), scalar_fields(space))
end

function select_vector_structure(space::AbstractSpace)
    choices = vector_structures(space)
    isempty(choices) && throw(ArgumentError("space has no vector structure"))
    length(choices) == 1 ||
        throw(ArgumentError("space has several vector structures; select one explicitly"))
    return only(choices)
end

function select_vector_structure(space::AbstractSpace, selection::VectorSpaceStructure)
    if selection isa InnerProductStructure &&
       any(data -> isequal(data, selection), pairing_choices(space))
        return select_vector_structure(space, selection.field)
    end
    for choice in vector_structures(space)
        isequal(choice, selection) && return choice
    end
    throw(ArgumentError("selected vector structure is absent from the space"))
end

function vector_choices(space::AbstractSpace, field::AbstractSpace)
    choices = vector_structures(space)
    exact = filter(data -> isequal(structure_field(space, data), field), choices)
    return isempty(exact) ?
        filter(data -> field_extends(structure_field(space, data), field), choices) : exact
end

function select_vector_structure(space::AbstractSpace, field::AbstractSpace)
    matches = vector_choices(space, field)
    isempty(matches) && throw(ArgumentError("space has no vector structure over the requested field"))
    length(matches) == 1 ||
        throw(ArgumentError("several vector structures match the requested field"))
    return only(matches)
end

"""Return the field of a selected vector structure."""
scalar_field(space::AbstractSpace, selection...) =
    structure_field(space, select_vector_structure(space, selection...))

function scalar_field(space::AbstractSpace, field::AbstractSpace)
    select_vector_structure(space, field)
    return field
end

function operation_arguments(space, data, field=structure_field(space, data))
    if length(vector_structures(space)) == 1 && isequal(field, structure_field(space, data))
        return (space,)
    end
    if isequal(field, structure_field(space, data))
        return (space, data)
    end
    return (space, field)
end

function operation_map(operation, space, source, signature, data, field=structure_field(space, data))
    return Map(operation, operation_arguments(space, data, field), Maps(source, space),
               signature, ())
end

"""Construct the addition map of a selected vector structure."""
function addition(space::AbstractSpace, selection...)
    data = select_vector_structure(space, selection...)
    source = space × space
    return operation_map(addition, space, source, Signature((source,)), data)
end

"""Construct scalar multiplication for a selected vector structure or field."""
function scalar_multiplication(space::AbstractSpace, selection...)
    data = select_vector_structure(space, selection...)
    field = length(selection) == 1 && only(selection) isa AbstractSpace ?
        only(selection) : structure_field(space, data)
    signature = Signature((field, space); field, linear=(1, 2))
    return operation_map(scalar_multiplication, space, field × space, signature, data, field)
end

"""Construct the additive inverse map of a selected vector structure."""
function additive_inverse(space::AbstractSpace, selection...)
    data = select_vector_structure(space, selection...)
    field = structure_field(space, data)
    return operation_map(additive_inverse, space, space,
                         Signature((space,); field, linear=(1,)), data)
end

"""Construct field multiplication or the product of a selected algebra."""
function multiplication(space::AbstractSpace, selection...)
    data = select_vector_structure(space, selection...)
    data isa Union{FieldStructure,AlgebraStructure} ||
        throw(ArgumentError("multiplication requires a field or algebra structure"))
    source = space × space
    field = structure_field(space, data)
    return operation_map(multiplication, space, source,
                         Signature((space, space); field, linear=(1, 2)), data)
end

function Base.zero(space::Space, selection...)
    native_field_kind(space) in (:real, :complex) && return 0
    data = select_vector_structure(space, selection...)
    arguments = operation_arguments(space, data)
    if is_function_space(space)
        return Map(zero, arguments, space, default_signature(space), ())
    end
    return Point(zero, arguments, space, ())
end

function Base.one(space::Space)
    native_field_kind(space) in (:real, :complex) && return 1
    data = select_vector_structure(space)
    data isa FieldStructure && return Point(one, (space,), space, ())
    data isa AlgebraStructure ||
        throw(ArgumentError("a multiplicative unit requires a field or algebra structure"))
    return algebra_unit(space)
end

Base.show(io::IO, space::Space{VectorData}) = show(io, space.underlying)

"""The classification of a commutative group."""
AbelianGroup() = Property(:abelian_group)

space_guarantees(space::Space, property::Property) =
    (isequal(property, AbelianGroup()) && !isempty(vector_structures(space))) ||
    analytic_space_guarantee(space, property, Relations())

function show_constructed(io::IO, ::typeof(zero), value::Union{Point,Map})
    print(io, '0')
end

const AlgebraOperation = Union{
    typeof(addition),typeof(scalar_multiplication),typeof(additive_inverse),typeof(multiplication)
}

function show_constructed(io::IO, operation::AlgebraOperation, value::Map)
    print(io, operation, '(')
    join(io, value.arguments, ", ")
    print(io, ')')
end

rebuild_constructed(operation::AlgebraOperation, value::Map, arguments, relations) =
    operation(arguments...)

construct_core_term(operation::AlgebraOperation, arguments::Tuple) =
    operation(arguments...)
