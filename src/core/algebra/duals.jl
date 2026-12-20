"""The space of linear functionals, without a continuity requirement."""
algebraic_dual(space::AbstractSpace) = Hom(scalar_field(space), space, scalar_field(space))

"""The space of bounded linear functionals for the chosen inner product."""
function continuous_dual(space::AbstractSpace, selection=nothing)
    pairing = pairing_data(space, selection)
    field = pairing.field
    return BoundedHom(field, space, field; source_pairing=pairing)
end

function riesz_operation(operation, space, selection, relations)
    data = pairing_data(space, selection)
    dual = continuous_dual(space, data)
    if operation === inverse_riesz
        satisfies(space, Hilbert(data), relations) ||
            throw(ArgumentError("inverse Riesz representation requires completeness in the selected inner product"))
        source, target = dual, space
    else
        source, target = space, dual
    end
    signature = Signature((source,); field=data.field,
                          linear=(data.field == RealField() ? (1,) : ()),
                          conjugate_linear=(data.field == RealField() ? () : (1,)))
    arguments = length(pairing_choices(space)) == 1 ? (space,) : (space, data)
    return Map(operation, arguments, Maps(source, target), signature, ())
end

"""Construct the Riesz map for the selected pairing, conjugate-linear over ℂ."""
riesz(space::AbstractSpace, selection=nothing) = riesz_operation(riesz, space, selection, Relations())

"""Construct the inverse Riesz map for a complete pairing."""
inverse_riesz(space::AbstractSpace, selection=nothing; relations=Relations()) =
    riesz_operation(inverse_riesz, space, selection, relations)

function riesz_pairing(map::Map)
    return riesz_pairing(map.arguments)
end

function riesz_pairing(arguments::Tuple)
    space = first(arguments)
    selection = length(arguments) == 1 ? nothing : arguments[2]
    return pairing_data(space, selection)
end

operation_requirements(::typeof(inverse_riesz), arguments::Tuple) =
    (Assumption(first(arguments), Hilbert(riesz_pairing(arguments))),)

"""
    precomposition(map; continuous=true, source_pairing=nothing, target_pairing=nothing, relations=Relations())

Act on functionals by placing the given map on their input side. Continuous
duals require boundedness for the selected pairings.
"""
function precomposition(map::Map; continuous=true, source_pairing=nothing, target_pairing=nothing,
                        relations=Relations())
    source, target = domain(map), codomain(map)
    if continuous
        p, q = pairing_data(source, source_pairing), pairing_data(target, target_pairing)
        field = p.field
        field == q.field && islinear(map, field, relations) &&
            isbounded(map, relations; source_pairing=p, target_pairing=q) ||
            throw(ArgumentError("continuous precomposition requires bounded linearity for the selected pairings"))
        from, to = continuous_dual(target, q), continuous_dual(source, p)
        operands = (map, true, p, q)
    else
        field = scalar_field(source)
        islinear(map, field, relations) && field == scalar_field(target) ||
            throw(ArgumentError("algebraic precomposition requires compatible linearity"))
        from, to = algebraic_dual(target), algebraic_dual(source)
        operands = (map, false)
    end
    space = Hom(field, from, to)
    return Map(precomposition, operands, space, default_signature(space), ())
end

function operation_requirements(::typeof(precomposition), arguments::Tuple)
    map, continuous = arguments
    if continuous
        p, q = arguments[3:4]
        return (Assumption(map, Linear(p.field)),
                Assumption(map, Bounded(; source_pairing=p, target_pairing=q)))
    end
    return (Assumption(map, Linear(scalar_field(domain(map)))),)
end

function riesz_functional(riesz_map, point)
    space = codomain(riesz_map)
    return Map(riesz_functional, (riesz_map, point), space, default_signature(space), ())
end

function evaluation_reduction(::typeof(riesz), map, point, relations)
    if point isa Point && isequal(point.space, domain(map))
        if point.method === (+)
            left, right = point.arguments
            return evaluate(addition(codomain(map)),
                            (evaluate(map, left, relations), evaluate(map, right, relations)), relations)
        elseif point.method === (*)
            coefficient, vector, field = scale_components(point)
            if conjugatable_scalar(coefficient) && field_extends(riesz_pairing(map).field, field)
                return evaluate(scalar_multiplication(codomain(map)),
                                (conjugated_scalar(coefficient), evaluate(map, vector, relations)), relations)
            end
        elseif point.method === evaluate
            inverse, functional = point.arguments
            if inverse.method === inverse_riesz &&
               isequal(domain(map), codomain(inverse)) &&
               isequal(riesz_pairing(map), riesz_pairing(inverse))
                return functional
            end
        end
    end
    return riesz_functional(map, point)
end

conjugatable_scalar(::Number) = true
conjugatable_scalar(value::Point) = belongs(value, ComplexField())
conjugatable_scalar(value) = false

function evaluation_reduction(::typeof(riesz_functional), map, point, relations)
    riesz_map, vector = map.arguments
    pairing = inner_product(domain(riesz_map), riesz_pairing(riesz_map))
    return evaluate(pairing, (vector, point), relations)
end

function evaluation_reduction(::typeof(precomposition), map, functional::Map, relations)
    operand = first(map.arguments)
    isequal(domain(functional), codomain(operand)) || return nothing
    composed = functional ∘ operand
    if isequal(composed.space, codomain(map))
        return composed
    end
    space = codomain(map)
    return Map(∘, (functional, operand), space, default_signature(space), composed.properties)
end

function evaluation_reduction(::typeof(inverse_riesz), map, functional::Map, relations)
    target_pairing = riesz_pairing(map)
    if functional.method === riesz_functional
        forward, vector = functional.arguments
        isequal(codomain(map), domain(forward)) &&
            isequal(target_pairing, riesz_pairing(forward)) && return vector
    elseif functional.method === (∘)
        left, operand = functional.arguments
        if left.method === riesz_functional
            forward, vector = left.arguments
            adj = full_adjoint_candidate(operand, target_pairing, riesz_pairing(forward), relations)
            adj === nothing || return evaluate(adj, vector, relations)
        end
    elseif isequal(functional.space, domain(map))
        target = codomain(map)
        if functional.method === (+)
            left, right = functional.arguments
            return evaluate(addition(target, target_pairing),
                            (evaluate(map, left, relations), evaluate(map, right, relations)), relations)
        elseif functional.method === (*)
            coefficient, operand, field = scale_components(functional)
            if conjugatable_scalar(coefficient) && field_extends(target_pairing.field, field)
                return evaluate(scalar_multiplication(target, target_pairing),
                                (conjugated_scalar(coefficient), evaluate(map, operand, relations)), relations)
            end
        end
    end
    return nothing
end

rebuild_constructed(::typeof(riesz), map::Map, arguments, relations) = riesz(arguments...)
rebuild_constructed(::typeof(inverse_riesz), map::Map, arguments, relations) =
    inverse_riesz(arguments...; relations)
rebuild_constructed(::typeof(riesz_functional), map::Map, arguments, relations) =
    evaluate(arguments..., relations)

function rebuild_constructed(::typeof(precomposition), map::Map, arguments, relations)
    operand, continuous = arguments
    return continuous ? precomposition(operand; source_pairing=arguments[3],
                                target_pairing=arguments[4], relations) :
                         precomposition(operand; continuous=false, relations)
end

construct_core_term(::typeof(riesz), arguments::Tuple{AbstractSpace,Vararg{Any}}) = riesz(arguments...)
construct_core_term(::typeof(inverse_riesz), arguments::Tuple{AbstractSpace,Vararg{Any}}) =
    inverse_riesz(arguments...)
construct_core_term(::typeof(riesz_functional), arguments::Tuple{Map,Any}) =
    evaluate(arguments...)
construct_core_term(::typeof(precomposition), arguments::Tuple{Map,Bool}) =
    precomposition(arguments[1]; continuous=arguments[2])
construct_core_term(::typeof(precomposition), arguments::Tuple{Map,Bool,Any,Any}) =
    precomposition(arguments[1]; continuous=arguments[2], source_pairing=arguments[3],
                   target_pairing=arguments[4])

function show_constructed(io::IO, operation::Union{typeof(riesz),typeof(inverse_riesz)}, map::Map)
    print(io, operation, '(')
    show(io, first(map.arguments))
    if length(map.arguments) > 1
        print(io, ", ")
        show(io, riesz_pairing(map).label)
    end
    print(io, ')')
end

function show_constructed(io::IO, ::typeof(precomposition), map::Map)
    print(io, "precomposition(")
    show(io, first(map.arguments))
    print(io, ')')
end

function show_constructed(io::IO, ::typeof(riesz_functional), map::Map)
    riesz_map, vector = map.arguments
    show(io, riesz_map)
    print(io, '(')
    show(io, vector)
    print(io, ')')
end
