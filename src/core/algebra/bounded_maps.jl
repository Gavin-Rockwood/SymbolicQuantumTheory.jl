"""Function-space data for bounded linear maps with specified endpoint pairings."""
struct BoundedHomSpace <: AbstractFunctionSpace
    hom::HomSpace
    source_pairing::InnerProductStructure
    target_pairing::InnerProductStructure
end

hom_data(data::BoundedHomSpace) = data.hom
domain(data::BoundedHomSpace) = domain(data.hom)
codomain(data::BoundedHomSpace) = codomain(data.hom)
default_signature(data::BoundedHomSpace) = default_signature(data.hom)
validate_function_signature(signature::Signature, data::BoundedHomSpace) =
    validate_function_signature(signature, data.hom)

"""
    BoundedHom([field,] source, target; source_pairing, target_pairing)

The space of bounded linear maps between the selected inner product spaces.
"""
function BoundedHom(source::AbstractSpace, target::AbstractSpace;
                    source_pairing=nothing, target_pairing=nothing)
    p, q = pairing_data(source, source_pairing), pairing_data(target, target_pairing)
    field = isequal(p.field, q.field) ? p.field : scalar_field(Hom(source, target))
    return BoundedHom(field, source, target; source_pairing=p, target_pairing=q)
end

function BoundedHom(field::AbstractSpace, source::AbstractSpace, target::AbstractSpace;
                    source_pairing=nothing, target_pairing=nothing)
    hom = Hom(field, source, target)
    p, q = pairing_data(source, source_pairing), pairing_data(target, target_pairing)
    scalar_structure_extends(source, p.field, field) &&
        scalar_structure_extends(target, q.field, field) ||
        throw(ArgumentError("the pairings must supply norms for the selected scalar actions"))
    data = BoundedHomSpace(hom_data(hom), p, q)
    return Space(BoundedHom, (field, source, target, p, q), nothing, (),
                 (data, select_vector_structure(hom)))
end

function bounded_data(space)
    is_function_space(space) || return nothing
    data = function_structure(space)
    return data isa BoundedHomSpace ? data : nothing
end

bounded_number(::Nothing) = nothing
function bounded_number(value::Real)
    value isa Symbolics.Num && throw(ArgumentError("a bound must be a known finite real number"))
    isfinite(value) && value >= 0 ||
        throw(ArgumentError("a bound must be a finite nonnegative real number"))
    return value
end

bounded_number(value) = throw(ArgumentError("a bound must be a finite nonnegative real number"))

"""
    Bounded([M]; source_pairing, target_pairing)

Declare boundedness, with an optional finite upper bound. Specify both pairings
when the endpoint norms are ambiguous.
"""
function Bounded(M=nothing; source_pairing=nothing, target_pairing=nothing)
    number = bounded_number(M)
    if source_pairing === nothing && target_pairing === nothing
        return number === nothing ? Property(:bounded) : Property(:bounded, number)
    end
    source_pairing !== nothing && target_pairing !== nothing ||
        throw(ArgumentError("specify both pairings or neither"))
    return Property(:bounded, number, source_pairing, target_pairing)
end

Bounded(M, source_pairing, target_pairing) = Bounded(M; source_pairing, target_pairing)

function bounded_entries(map, relations)
    return (map.properties..., (entry.property for entry in relations.assumptions
                                if isequal(entry.subject, map))...)
end

function map_pairing_choices(map, endpoint, index, relations)
    intrinsic = pairing_choices(endpoint)
    length(intrinsic) <= 1 && return intrinsic
    selected = (pairing_data(endpoint, property.parameters[index]) for property in
                bounded_entries(map, relations)
                if property.predicate === :bounded && length(property.parameters) == 3)
    return unique_declarations(Tuple(selected))
end

function selected_norms(map::Map, source_pairing=nothing, target_pairing=nothing,
                        relations=Relations())
    data = bounded_data(map.space)
    if source_pairing === nothing
        found = data === nothing ? map_pairing_choices(map, domain(map), 2, relations) :
                (data.source_pairing,)
        length(found) == 1 || return nothing
        source_pairing = only(found)
    end
    if target_pairing === nothing
        found = data === nothing ? map_pairing_choices(map, codomain(map), 3, relations) :
                (data.target_pairing,)
        length(found) == 1 || return nothing
        target_pairing = only(found)
    end
    return (pairing_data(domain(map), source_pairing), pairing_data(codomain(map), target_pairing))
end

function bounded_declaration(map, declaration, norms)
    declaration.predicate === :bounded || return (false, nothing)
    parameters = declaration.parameters
    if length(parameters) <= 1
        isequal(selected_norms(map), norms) || return (false, nothing)
        return (true, isempty(parameters) ? nothing : only(parameters))
    elseif length(parameters) == 3
        number, source, target = parameters
        return (isequal(selected_norms(map, source, target), norms), number)
    end
    return (false, nothing)
end

function known_bound(map, norms, relations)
    data = bounded_data(map.space)
    established = data !== nothing && isequal(norms, (data.source_pairing, data.target_pairing))
    number = nothing
    for declaration in bounded_entries(map, relations)
        proven, candidate = bounded_declaration(map, declaration, norms)
        proven || continue
        established = true
        candidate === nothing || (number = number === nothing ? candidate : min(number, candidate))
    end
    if is_identity_chain(map) && isequal(norms[1], norms[2])
        number = number === nothing ? 1 : min(number, 1)
        established = true
    end
    operator_number = operator_bound(map, norms..., relations)
    algebraic, algebraic_number = arithmetic_bound(map, norms, relations)
    established |= algebraic || operator_known_bounded(map, norms..., relations)
    for candidate in (operator_number, algebraic_number)
        candidate === nothing && continue
        number = number === nothing ? candidate : min(number, candidate)
        established = true
    end
    return established, number
end

function arithmetic_bound(map, norms, relations)
    p, q = norms
    if map.method === zero
        return true, 0
    elseif map.method === (+)
        left, right = map.arguments
        a, m = bounded_status(left, relations; source_pairing=p, target_pairing=q)
        b, n = bounded_status(right, relations; source_pairing=p, target_pairing=q)
        return a && b, combine_bounds(+, m, n)
    elseif map.method === (-)
        return bounded_status(only(map.arguments), relations; source_pairing=p, target_pairing=q)
    elseif map.method === (*)
        scalar, operand, action = scale_components(map)
        scalar_structure_extends(codomain(map), q.field, action) || return (false, nothing)
        known, value = bounded_status(operand, relations; source_pairing=p, target_pairing=q)
        magnitude = scalar_magnitude(scalar)
        return known, combine_bounds(*, magnitude, value)
    elseif map.method === adjoint
        original = first(map.arguments)
        has_restricted_domain(original) && return (false, nothing)
        a, b = adjoint_pairings(map)
        isequal((p, q), (b, a)) || return (false, nothing)
        return bounded_status(original, relations; source_pairing=a, target_pairing=b)
    end
    return false, nothing
end

function scalar_magnitude(value)
    value isa Union{Real,Complex} && !(value isa Symbolics.Num) &&
        is_concrete_scalar(value) || return nothing
    magnitude = try
        value isa Integer ? Base.Checked.checked_abs(value) : abs(value)
    catch error
        error isa OverflowError || rethrow()
        return nothing
    end
    return isfinite(magnitude) && magnitude >= 0 ? magnitude : nothing
end

function bounded_linear_field(map, norms, relations)
    candidates = (norms[1].field, norms[2].field, linearity_fields(map, relations)..., RealField())
    for field in unique_declarations(candidates)
        if scalar_structure_extends(domain(map), norms[1].field, field) &&
           scalar_structure_extends(codomain(map), norms[2].field, field) &&
           islinear(map, field, relations)
            return field
        end
    end
    return nothing
end

function atomic_bounded_status(map, norms, relations)
    field = bounded_linear_field(map, norms, relations)
    field === nothing && return (false, nothing)
    established, number = known_bound(map, norms, relations)
    return established || finite_dimensional(domain(map), field, relations), number
end

function combine_bounds(operation, left, right)
    (left === nothing || right === nothing) && return nothing
    result = try
        if left isa Integer && right isa Integer
            operation === (*) ? Base.Checked.checked_mul(left, right) : Base.Checked.checked_add(left, right)
        else
            operation(left, right)
        end
    catch error
        error isa OverflowError || rethrow()
        return nothing
    end
    return isfinite(result) ? result : nothing
end

function fold_bounded_status(ordered, norms, relations)
    first_factor = first(ordered)
    default = selected_norms(first_factor, nothing, norms[2], relations)
    if default === nothing
        return (false, nothing)
    end
    intermediate = default[1]
    current = (intermediate, norms[2])
    established, number = atomic_bounded_status(first_factor, current, relations)
    prefix = first_factor
    prefix_count = 1
    target = codomain(first_factor)

    for (index, factor) in pairs(ordered[2:end])
        preferred_source = index == length(ordered) - 1 ? norms[1] : nothing
        factor_norms = selected_norms(factor, preferred_source, nothing, relations)
        factor_norms === nothing && return (false, nothing)
        source = index == length(ordered) - 1 ? norms[1] : factor_norms[1]
        previous = (source, intermediate)
        matches = bounded_data(factor.space) === nothing || isequal(factor_norms[2], intermediate)
        factor_established, factor_number = atomic_bounded_status(factor, previous, relations)
        established = established && matches && factor_established
        number = established ? combine_bounds(*, number, factor_number) : nothing

        if !established || !isempty(relations.assumptions)
            for next in (prefix_count + 1):(index + 1)
                component = ordered[next]
                space = Maps(domain(component), target)
                prefix = Map(∘, (prefix, component), space, default_signature(space), ())
            end
            prefix_count = index + 1
            recovered, recovered_number = atomic_bounded_status(prefix, (source, norms[2]), relations)
            established |= recovered
            if recovered_number !== nothing
                number = number === nothing ? recovered_number : min(number, recovered_number)
            end
        end
        intermediate = source
    end
    return established, number
end

function bounded_status(map, relations; source_pairing=nothing, target_pairing=nothing)
    norms = selected_norms(map, source_pairing, target_pairing, relations)
    norms === nothing && return (false, nothing)
    direct, number = atomic_bounded_status(map, norms, relations)
    if map.method === (∘) && number === nothing
        ordered = composition_factors(map)
        isempty(ordered) || return merge_bounded_status((direct, number),
                                                       fold_bounded_status(ordered, norms, relations))
    end
    return direct, number
end

merge_bounded_status(left, right) = (left[1] || right[1], right[2])

"""Check boundedness for the selected endpoint norms."""
isbounded(map::Map, relations::Relations=Relations(); kwargs...) =
    first(bounded_status(map, relations; kwargs...))

"""Return an established numerical upper bound, or `nothing`."""
bound(map::Map, relations::Relations=Relations(); kwargs...) =
    last(bounded_status(map, relations; kwargs...))

function satisfies_bounded(map, property, relations)
    parameters = property.parameters
    number, p, q = length(parameters) == 3 ? parameters :
                   (isempty(parameters) ? nothing : only(parameters), nothing, nothing)
    established, known = bounded_status(map, relations; source_pairing=p, target_pairing=q)
    return established && (number === nothing || (known !== nothing && known <= number))
end

function function_space_membership(map::Map, space::Space, data::BoundedHomSpace,
                                   relations::Relations)
    return space.method === BoundedHom && islinear(map, data.hom.field, relations) &&
           isbounded(map, relations; source_pairing=data.source_pairing,
                     target_pairing=data.target_pairing)
end

function bounded_composition_properties(ordered, space)
    source = selected_norms(last(ordered))
    target = selected_norms(first(ordered))
    (source === nothing || target === nothing) && return ()
    norms = (source[1], target[2])
    established, number = fold_bounded_status(ordered, norms, Relations())
    established || return ()
    if bounded_data(space) !== nothing && number === nothing
        return ()
    end
    if length(pairing_choices(domain(first(ordered)))) == 1 &&
       length(pairing_choices(domain(last(ordered)))) == 1 &&
       length(pairing_choices(codomain(first(ordered)))) == 1
        return (Bounded(number),)
    end
    return (Bounded(number; source_pairing=norms[1], target_pairing=norms[2]),)
end

function bounded_composition_space(ordered, fallback)
    data = map(map -> bounded_data(map.space), ordered)
    any(isnothing, data) && return fallback
    for index in 1:(length(data) - 1)
        isequal(data[index].source_pairing, data[index + 1].target_pairing) || return fallback
    end
    hom = hom_data(fallback)
    hom === nothing && return fallback
    return BoundedHom(hom.field, hom.domain, hom.codomain;
                      source_pairing=last(data).source_pairing, target_pairing=first(data).target_pairing)
end
