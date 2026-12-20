"""Declare that a map is injective."""
Injective() = Property(:injective)

const COMPOSITION_PROPERTIES = (Injective(),)

function satisfies(map::Map, property::Property)
    property.predicate === :bounded && return satisfies_bounded(map, property, Relations())
    field = linear_property_field(property)
    field === nothing || return islinear(map, field)
    return hasprop(map, property) || (isequal(property, Injective()) && is_identity_chain(map)) ||
           operator_satisfies(map, property, Relations())
end

function propagates_property(property::Property)
    return any(entry -> isequal(entry, property), COMPOSITION_PROPERTIES) ||
           linear_property_field(property) !== nothing
end

function composition_properties(factors, space)
    shared = filter(property -> all(map -> satisfies(map, property), factors),
                    COMPOSITION_PROPERTIES)
    fields = unique_declarations(Tuple(Iterators.flatten(map(linearity_fields, factors))))
    data = hom_data(space)
    linear = (Linear(field) for field in fields if
              all(map -> islinear(map, field), factors) &&
              (data === nothing || !scalar_structure_extends(data.domain, data.field, field) ||
               !scalar_structure_extends(data.codomain, data.field, field)))
    return (shared..., linear..., bounded_composition_properties(factors, space)...,
            operator_composition_properties(factors)...)
end
