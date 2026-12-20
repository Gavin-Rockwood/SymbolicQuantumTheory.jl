"""Function-space data for linear maps over a specified field."""
struct HomSpace <: AbstractFunctionSpace
    field::AbstractSpace
    domain::AbstractSpace
    codomain::AbstractSpace
end

struct EndomorphismAlgebra <: AlgebraStructure
    field::AbstractSpace
end

domain(data::HomSpace) = data.domain
codomain(data::HomSpace) = data.codomain

"""Construct the space of linear maps between vector spaces over a common field."""
function Hom(source::AbstractSpace, target::AbstractSpace)
    candidates = filter(field -> any(other -> isequal(other, field), scalar_fields(target)),
                        scalar_fields(source))
    isempty(candidates) && throw(ArgumentError("no common scalar field; select an explicit field"))
    length(candidates) == 1 || throw(ArgumentError("several common fields; select one explicitly"))
    return Hom(only(candidates), source, target)
end

function Hom(field::AbstractSpace, source::AbstractSpace, target::AbstractSpace)
    is_scalar_field(field) || throw(ArgumentError("expected a scalar field"))
    select_vector_structure(source, field)
    select_vector_structure(target, field)
    data = HomSpace(field, source, target)
    algebra = isequal(source, target) ? EndomorphismAlgebra(field) : VectorSpaceStructure(field)
    return Space(Hom, (field, source, target), nothing, (), (data, algebra))
end

"""The space of linear endomorphisms of a vector space."""
End(space::AbstractSpace) = Hom(space, space)
End(field::AbstractSpace, space::AbstractSpace) = Hom(field, space, space)

algebra_unit(space::Space) =
    Map(identitymap, (domain(space),), space, default_signature(space), ())

function identity_composition_choice(outer::Map, inner::Map)
    hom_data(outer.space) !== nothing && hom_data(inner.space) === nothing && return outer
    return inner
end

"""Declare whole-map linearity over a specified field."""
function Linear(field::AbstractSpace)
    is_scalar_field(field) || throw(ArgumentError("linearity requires a scalar field"))
    return Property(:linear, field)
end

function linear_property_field(property::Property)
    if property.predicate === :linear && length(property.parameters) == 1
        field = only(property.parameters)
        field isa AbstractSpace && is_scalar_field(field) && return field
    end
    return nothing
end

function hom_data(space::AbstractSpace)
    is_function_space(space) || return nothing
    return hom_data(function_structure(space))
end

hom_data(::AbstractFunctionSpace) = nothing
hom_data(data::HomSpace) = data

function default_signature(data::HomSpace)
    return Signature((data.domain,); field=data.field, linear=(1,))
end

function validate_function_signature(signature::Signature, data::HomSpace)
    if isequal(signature.field, data.field) && native_field_kind(data.field) !== :real &&
       !isempty(signature.conjugate_linear)
        throw(ArgumentError("a Hom member cannot declare conjugate-linear slots over its linear field"))
    end
    return nothing
end

function linearity_fields(map::Map)
    declaration_fields = Tuple(filter(!isnothing, Base.map(linear_property_field, map.properties)))
    data = hom_data(map.space)
    fields = data === nothing ? declaration_fields : (declaration_fields..., data.field)
    signature = map.signature
    if length(signature.spaces) == 1 && signature.linear == (1,) &&
       signature.field isa AbstractSpace && is_scalar_field(signature.field)
        fields = (fields..., signature.field)
    end
    return unique_declarations(fields)
end

function linearity_fields(map::Map, relations::Relations)
    local_fields = (linear_property_field(entry.property) for entry in relations.assumptions
                    if isequal(entry.subject, map))
    return unique_declarations((linearity_fields(map)..., filter(!isnothing, Tuple(local_fields))...))
end

function linear_endpoints(map::Map, field::AbstractSpace)
    return supports_scalar_field(domain(map), field) && supports_scalar_field(codomain(map), field)
end

function map_field_extends(map::Map, source, target)
    return scalar_structure_extends(domain(map), source, target) &&
           scalar_structure_extends(codomain(map), source, target)
end

"""Check whether a map is established to be linear over the supplied field."""
function islinear(map::Map, field::AbstractSpace)
    linear_endpoints(map, field) || return false
    return is_identity_chain(map) ||
           any(choice -> map_field_extends(map, choice, field), linearity_fields(map))
end

function islinear(map::Map, field::AbstractSpace, relations::Relations)
    return linear_endpoints(map, field) && satisfies(map, Linear(field), relations)
end

function function_space_membership(map::Map, space::Space, data::HomSpace, relations::Relations)
    return space.method === Hom && islinear(map, data.field, relations)
end

function composition_space(ordered, source, target)
    data = Base.map(map -> hom_data(map.space), ordered)
    any(isnothing, data) && return Maps(source, target)
    candidates = unique_declarations(Tuple(item.field for item in data))
    common = filter(field -> all(map -> islinear(map, field), ordered), candidates)
    return length(common) == 1 ? Hom(only(common), source, target) : Maps(source, target)
end

function validate_space_construction(::typeof(Hom), arguments, declarations)
    length(arguments) == 3 && length(declarations) == 2 &&
        first(declarations) isa HomSpace ||
        throw(ArgumentError("Hom requires a field, two endpoints and its vector structure"))
    data = first(declarations)
    arguments === (data.field, data.domain, data.codomain) ||
        throw(ArgumentError("Hom must record the same field and endpoints as its structure"))
    expected = isequal(data.domain, data.codomain) ?
        EndomorphismAlgebra(data.field) : VectorSpaceStructure(data.field)
    isequal(last(declarations), expected) ||
        throw(ArgumentError("Hom must carry its pointwise vector or endomorphism algebra structure"))
    return nothing
end

function space_identity_structures(::typeof(Hom), declarations)
    # The public Hom construction fixes its function and vector structures
    # from the field and endpoints stored as the operands.
    return declaration_identity(Base.tail(declarations))
end
