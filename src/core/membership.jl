"""Declare membership in an additional space."""
Membership(space::AbstractSpace) = Property(:belongs, space)

hasprop(value::Union{Map,Point}, property::Property) =
    any(declaration -> isequal(declaration, property), value.properties)

satisfies(point::Point, property::Property) = hasprop(point, property) ||
    (isequal(property, Nonnegative()) && real_nonnegative_value(point))

belongs(value, space::AbstractSpace) = false

function belongs(point::Point, space::AbstractSpace)
    return isequal(point.space, space) || scalar_point_inclusion(point.space, space) ||
           same_product_carrier(point.space, space) || inner_product_carrier(point.space, space) ||
           (isequal(space, RealField()) && real_nonnegative_value(point)) ||
           hasprop(point, Membership(space))
end

function belongs(map::Map, space::AbstractSpace)
    isequal(map.space, space) && return true
    if is_function_space(space)
        same_endpoints(map.space, space) || return false
        isequal(space, Maps(domain(map), codomain(map))) && return true
        function_space_membership(map, space, function_structure(space), Relations()) && return true
    end
    return hasprop(map, Membership(space))
end

function_space_membership(map, space, data, relations) = false

membership_evidence(value, space::AbstractSpace, relations) = belongs(value, space)

function membership_evidence(point::Point, space::AbstractSpace, relations)
    return belongs(point, space) ||
           (isequal(space, RealField()) && real_nonnegative_value(point, relations))
end

function membership_evidence(map::Map, space::AbstractSpace, relations)
    belongs(map, space) && return true
    return is_function_space(space) && same_endpoints(map.space, space) &&
           function_space_membership(map, space, function_structure(space), relations)
end

same_endpoints(left::AbstractSpace, right::AbstractSpace) =
    isequal(domain(left), domain(right)) && isequal(codomain(left), codomain(right))

function membership_target(property::Property)
    property.predicate === :belongs || return nothing
    length(property.parameters) == 1 && only(property.parameters) isa AbstractSpace ||
        throw(ArgumentError("a membership declaration needs one space"))
    return only(property.parameters)
end

function validate_membership(space::AbstractSpace, property::Property)
    target = membership_target(property)
    if target !== nothing && is_function_space(target) && !same_endpoints(space, target)
        throw(ArgumentError("declared function-space membership contradicts the map endpoints"))
    end
    return nothing
end
