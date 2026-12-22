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

function core_trace_field(map, field, relations)
    space = domain(map)
    isequal(space, codomain(map)) && !has_restricted_domain(map) ||
        throw(DimensionMismatch("trace requires an endomorphism defined on the whole space"))
    if field === nothing
        data = hom_data(map.space)
        field = data === nothing ? scalar_field(space) : data.field
    end
    field isa AbstractSpace && is_scalar_field(field) ||
        throw(ArgumentError("trace requires a scalar field"))
    validate_trace_map(map, space, field, relations;
                       allow_pending=condition -> condition.property.predicate === :trace_exists)
    return field
end

function core_trace_finite(space, field, relations)
    finite_dimensional(space, field, relations) && return true
    if is_tensor_space(space)
        parts = tensor_factors(space)
        spaces = is_indexed_tensor(space) ? Base.map(last, parts) : parts
        return all(part -> core_trace_finite(part, field, relations), spaces)
    end
    return space isa Space && space.method === Space &&
           core_trace_finite(space.underlying, field, relations)
end

function established_core_trace(condition, finite, relations)
    status = condition_status(condition, relations)
    status === Contradicted && throw(ArgumentError("trace existence is contradicted"))
    return finite || status === Established
end

"""
    tr(map::Map; field=nothing, relations=Relations())

Hold the trace of a full linear endomorphism as a scalar point. The field is
inferred when omitted. A trace on a space without established finite dimension
may carry a trace existence requirement.
"""
function tr(map::Map; field=nothing, relations::Relations=Relations())
    selected = core_trace_field(map, field, relations)
    if map.method === core_partial_trace && isequal(selected, last(map.arguments))
        return tr(first(map.arguments); field=selected, relations)
    end
    condition = Assumption(map, Property(:trace_exists))
    finite = core_trace_finite(domain(map), selected, relations)
    established = established_core_trace(condition, finite, relations)
    return Point(tr, (map, established), selected, ())
end

point_identity_arguments(::typeof(tr), arguments::Tuple{Map,Bool}) = (first(arguments),)
operation_requirements(::typeof(tr), arguments::Tuple{Map,Bool}) =
    last(arguments) ? () : (Assumption(first(arguments), Property(:trace_exists)),)

rebuild_constructed(::typeof(tr), value::Point, arguments::Tuple{Map,Bool}, relations) =
    tr(first(arguments); field=value.space, relations)
construct_core_term(::typeof(tr), arguments::Tuple{Map,Bool}) = tr(first(arguments))

function show_constructed(io::IO, ::typeof(tr), value::Point)
    print(io, "tr(")
    show(io, first(value.arguments))
    print(io, ')')
end

function ptrace end
function core_partial_trace end

struct CoreTraceSelection
    keys::Tuple
    established::Bool
end

Base.isequal(left::CoreTraceSelection, right::CoreTraceSelection) = isequal(Set(left.keys), Set(right.keys))
Base.hash(selection::CoreTraceSelection, seed::UInt) = hash(Set(selection.keys), seed)

core_partial_trace_condition(map, selection) =
    Assumption(map, Property(:trace_exists, selection))

"""
    ptrace(map::Map, key; field=nothing, relations=Relations())
    ptrace(map::Map, keys::Tuple; field=nothing, relations=Relations())

Hold the partial trace of a full linear endomorphism over the selected keys of
an indexed tensor. Keep the remaining keys. An empty selection returns the map,
and selecting all keys returns its scalar trace.
"""
ptrace(map::Map, key; kwargs...) = ptrace(map, (key,); kwargs...)

function ptrace(map::Map, keys::Tuple; field=nothing, relations::Relations=Relations())
    selected = core_trace_field(map, field, relations)
    isempty(keys) && return map
    space = domain(map)
    is_indexed_tensor(space) || throw(ArgumentError("partial trace requires an indexed tensor"))
    isequal(selected, scalar_field(space)) ||
        throw(ArgumentError("partial trace requires the field of the indexed tensor"))
    allunique(keys) || throw(ArgumentError("partial trace keys must be distinct"))
    factors = tensor_factors(space)
    all(key -> any(entry -> isequal(key, first(entry)), factors), keys) ||
        throw(ArgumentError("a partial trace key is absent from the indexed tensor"))
    length(keys) == length(factors) && return tr(map; field=selected, relations)

    if map.method === core_partial_trace
        original, previous, _ = map.arguments
        return ptrace(original, (previous.keys..., keys...); field=selected, relations)
    end
    retained = filter(entry -> !(first(entry) in keys), factors)
    traced = filter(entry -> first(entry) in keys, factors)
    ordered_keys = Base.map(first, traced)
    condition = core_partial_trace_condition(map, CoreTraceSelection(ordered_keys, false))
    finite = all(entry -> core_trace_finite(last(entry), selected, relations), traced)
    selection = CoreTraceSelection(ordered_keys, established_core_trace(condition, finite, relations))
    result = End(selected, indexed_tensor(retained...; field=selected))
    return Map(core_partial_trace, (map, selection, selected), result, default_signature(result), ())
end

function operation_requirements(::typeof(core_partial_trace), arguments::Tuple)
    map, selection, _ = arguments
    return selection.established ? () : (core_partial_trace_condition(map, selection),)
end

function rebuild_constructed(::typeof(core_partial_trace), value::Map, arguments, relations)
    map, selection, field = arguments
    return ptrace(map, selection.keys; field, relations)
end

function construct_core_term(::typeof(core_partial_trace), arguments::Tuple{Map,CoreTraceSelection,AbstractSpace})
    map, selection, field = arguments
    return ptrace(map, selection.keys; field)
end

function show_constructed(io::IO, ::typeof(core_partial_trace), value::Map)
    map, selection, _ = value.arguments
    print(io, "ptrace(")
    show(io, map)
    print(io, ", ")
    show(io, length(selection.keys) == 1 ? only(selection.keys) : selection.keys)
    print(io, ')')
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
