function check_trace_limit(count, max_terms)
    count <= max_terms || throw(ArgumentError("the finite trace exceeds max_terms"))
    return nothing
end

function finite_diagonal_sum(entry, vectors, field, relations)
    add = addition(field)
    total = 0
    for vector in vectors
        value = entry(vector)
        value === nothing && return nothing
        total = evaluate(add, (total, value), relations)
    end
    return total
end

function trace_space_dimension(space::AbstractSpace, field, relations)
    isequal(space, field) && return 1
    space isa Space || return nothing
    for property in (space.properties..., (entry.property for entry in relations.assumptions
                                           if isequal(entry.subject, space))...)
        property.predicate === :finite_dimensional && length(property.parameters) == 2 || continue
        base, dimension = property.parameters
        isequal(base, field) && return dimension
    end
    return space.method === Space ? trace_space_dimension(space.underlying, field, relations) : nothing
end

function validate_trace_map(map::Map, space, field, relations; allow_pending=Returns(false))
    isequal(domain(map), space) && isequal(codomain(map), space) ||
        throw(DimensionMismatch("trace requires an endomorphism defined on the whole space"))
    islinear(map, field, relations) ||
        throw(ArgumentError("trace requires a linear endomorphism"))
    all(allow_pending, domain_conditions(map, relations)) ||
        throw(ArgumentError("trace requires established domain conditions"))
    return nothing
end

struct InfiniteIdentityTrace <: Exception end

function trace_space_infinite(space::AbstractSpace, field, relations)
    space isa Space || return false
    for property in (Property(:infinite_dimensional), Property(:infinite_dimensional, field),
                     Not(FiniteDimensional()), Not(FiniteDimensional(field)))
        (hasprop(space, property) || assumes(relations, space, property)) && return true
    end
    return space.method === Space && trace_space_infinite(space.underlying, field, relations)
end

"""
    tr(map::Map, vectors; pairing=nothing, relations=Relations(), max_terms=4096)

Sum the diagonal pairings of a linear endomorphism in an explicit finite
orthonormal basis. The selected pairing and the space's finite dimension
must establish that the supplied vectors form a complete basis.
"""
function tr(map::Map, vectors::Union{Tuple,AbstractVector}; pairing=nothing,
            relations::Relations=Relations(), max_terms::Integer=4096)
    max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
    Base.IteratorSize(typeof(vectors)) isa Union{Base.HasLength,Base.HasShape} ||
        throw(ArgumentError("provide a finite tuple or vector of basis vectors"))
    check_trace_limit(length(vectors), max_terms)
    space = domain(map)
    isequal(space, codomain(map)) ||
        throw(DimensionMismatch("trace requires an endomorphism"))
    data = pairing_data(space, pairing)
    field = data.field
    trace_space_dimension(space, field, relations) == length(vectors) ||
        throw(ArgumentError("the vectors must enumerate the complete finite basis"))
    validate_trace_map(map, space, field, relations)
    allunique(vectors) || throw(ArgumentError("trace requires distinct basis vectors"))
    product = inner_product(space, data)
    for (i, x) in enumerate(vectors), (j, y) in enumerate(vectors)
        overlap = evaluate(product, (x, y), relations)
        expected = i == j ? 1 : 0
        orthonormal = if overlap isa Number && is_concrete_scalar(overlap)
            overlap == expected
        else
            comparable(overlap, expected) && Equation(overlap, expected) in relations.equations
        end
        orthonormal && isempty(domain_conditions(overlap, relations)) ||
            throw(ArgumentError("trace requires an orthonormal basis"))
    end
    return finite_diagonal_sum(vectors, field, relations) do vector
        image = evaluate(map, vector, relations)
        isequal(image, vector) && return 1
        entry = evaluate(product, (vector, image), relations)
        isempty(domain_conditions(entry, relations)) ||
            throw(ArgumentError("trace requires established domain conditions"))
        return entry
    end
end
