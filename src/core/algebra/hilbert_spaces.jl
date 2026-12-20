"""Specify finite dimensionality, optionally recording the field and dimension."""
FiniteDimensional() = Property(:finite_dimensional)
FiniteDimensional(field::AbstractSpace) = Property(:finite_dimensional, field)

function FiniteDimensional(field::AbstractSpace, dimension::Integer)
    !(dimension isa Bool) && dimension >= 0 ||
        throw(ArgumentError("a dimension must be a nonnegative integer"))
    return Property(:finite_dimensional, field, dimension)
end

"""Specify completeness relative to a metric or to an inner product's induced metric."""
Complete(metric) = Property(:complete, metric)

"""Classify completeness in the selected inner product's induced metric."""
Hilbert(selection...) = Property(:hilbert, selection...)

function finite_dimensional(space::AbstractSpace, field, relations)
    native_field_kind(space) in (:real, :complex) && supports_scalar_field(space, field) && return true
    if space isa Space
        for declaration in (space.properties..., (entry.property for entry in relations.assumptions
                                                   if isequal(entry.subject, space))...)
            declaration.predicate === :finite_dimensional || continue
            if isempty(declaration.parameters)
                length(scalar_fields(space)) <= 1 && return true
            elseif scalar_structure_extends(space, first(declaration.parameters), field)
                return true
            end
        end
        if space.method === Space
            return finite_dimensional(space.underlying, field, relations)
        elseif is_product_space(space)
            return all(component -> finite_dimensional(component, field, relations), factors(space))
        end
    end
    return false
end

function analytic_space_guarantee(space::Space, property::Property, relations)
    if property.predicate === :hilbert
        isempty(pairing_choices(space)) && return false
        data = pairing_data(space, property.parameters...)
        finite_dimensional(space, data.field, relations) && return true
        metric = induced_metric(space, data)
        for p in (Complete(metric), Complete(data))
            (hasprop(space, p) || assumes(relations, space, p)) && return true
        end
    elseif property.predicate === :finite_dimensional && length(property.parameters) <= 1
        field = isempty(property.parameters) ?
            (length(scalar_fields(space)) == 1 ? only(scalar_fields(space)) : nothing) :
            only(property.parameters)
        return field !== nothing && finite_dimensional(space, field, relations)
    elseif property.predicate === :complete && length(property.parameters) == 1
        target = only(property.parameters)
        for data in pairing_choices(space)
            metric = induced_metric(space, data)
            if isequal(target, data) || isequal(target, metric)
                return finite_dimensional(space, data.field, relations) ||
                       any(p -> hasprop(space, p) || assumes(relations, space, p),
                           (Complete(data), Complete(metric)))
            end
        end
    end
    return false
end
