struct PullbackSpace <: AbstractStructure end

"""
    pullback(f, g)

Construct the space of pairs with equal images under the two defining maps.
The maps must have the same codomain.
"""
function pullback(f::Map, g::Map)
    isequal(codomain(f), codomain(g)) ||
        throw(DimensionMismatch("pullback maps must have the same codomain"))
    return Space(pullback, (f, g), nothing, (), (PullbackSpace(),))
end

"""The requirement that a point or map equals the supplied value."""
EqualTo(value::Union{Point,Map}) = Property(:equal_to, value)

function equality_target(property::Property)
    property.predicate === :equal_to && length(property.parameters) == 1 || return nothing
    return only(property.parameters)
end

function intrinsic_condition_status(value::Union{Map,Point}, property::Property)
    target = equality_target(property)
    target isa Union{Map,Point} || return Unresolved
    isequal(value, target) && return Established
    value isa Map && target isa Map && is_pullback_square(value, target) && return Established
    if value isa Point && target isa Point &&
       value.method === target.method === concrete_point && isequal(value.space, target.space)
        return isequal(value.arguments, target.arguments) ? Established : Contradicted
    end
    return Unresolved
end

function intrinsic_condition_status(value::Union{Map,Point}, property::Property, relations::Relations)
    if value isa Point && membership_requirement(property)
        space = only(property.parameters)
        space isa Space{PullbackSpace} && return product_pullback_status(value, space, relations)
    end
    status = intrinsic_condition_status(value, property)
    status === Unresolved || return status
    target = equality_target(property)
    target isa Union{Map,Point} || return Unresolved
    left, right = equality_operand(value, relations), equality_operand(target, relations)
    return intrinsic_condition_status(left, EqualTo(right))
end

function is_pullback_square(left::Map, right::Map)
    left_factors, right_factors = composition_factors(left), composition_factors(right)
    (isempty(left_factors) || isempty(right_factors)) && return false
    p, q = last(left_factors), last(right_factors)
    p.method === q.method === pullback_projection || return false
    space, i = p.arguments
    other_space, j = q.arguments
    isequal(space, other_space) && i != j || return false
    return isequal(left, space.arguments[i] ∘ p) && isequal(right, space.arguments[j] ∘ q)
end

function scoped_condition_status(value::Union{Map,Point}, property::Property, relations::Relations)
    target = equality_target(property)
    target isa Union{Map,Point} || return Unresolved
    declared = declared_equality_status(value, target, relations)
    declared === Unresolved || return declared
    left, right = equality_operand(value, relations), equality_operand(target, relations)
    left === value && right === target && return Unresolved
    return declared_equality_status(left, right, relations)
end

function declared_equality_status(value, target, relations)
    satisfies(value, Not(EqualTo(target)), relations) && return Contradicted
    satisfies(target, Not(EqualTo(value)), relations) && return Contradicted
    comparable(value, target) || return Unresolved
    equation = Equation(value, target)
    if any(entry -> isequal(entry, equation), relations.equations) ||
       satisfies(value, EqualTo(target), relations) ||
       satisfies(target, EqualTo(value), relations)
        return Established
    end
    return Unresolved
end

function equality_operand(value, relations)
    if value.method === evaluate
        all(condition -> condition_status(condition, relations) === Established,
            domain_requirements(value)) || return value
        return evaluate(value.arguments..., relations)
    end
    return value isa Map ? simplify_projection(value, relations) : value
end

"""Declare a point with an explicitly known concrete scalar value."""
function concrete_point(space::AbstractSpace, value::Number)
    is_concrete_scalar(value) || throw(ArgumentError("the point value must be a concrete number"))
    return Point(concrete_point, (value,), space, ())
end

is_concrete_scalar(::Number) = true
is_concrete_scalar(::Symbolics.Num) = false
is_concrete_scalar(value::Complex) =
    is_concrete_scalar(real(value)) && is_concrete_scalar(imag(value))

"""
    concrete_map(formula, source, target)

Declare a map given a scalar formula. Julia evaluates the formula only for
an explicitly concrete input point. Use a pure formula.
"""
function concrete_map(formula::Function, source::AbstractSpace, target::AbstractSpace)
    return Map(concrete_map, (formula,), Maps(source, target), Signature((source,)), ())
end

function evaluation_reduction(::typeof(concrete_map), map, argument, relations)
    argument isa Point && argument.method === concrete_point || return nothing
    result = only(map.arguments)(only(argument.arguments))
    return concrete_point(codomain(map), result)
end

projection(space::Space{PullbackSpace}, index::Integer) = pullback_projection(space, index)

function pullback_projection(space::Space{PullbackSpace}, index::Integer)
    !(index isa Bool) && (index == 1 || index == 2) ||
        throw(ArgumentError("a pullback projection index must be 1 or 2"))
    target = domain(space.arguments[index])
    return Map(pullback_projection, (space, Int(index)), Maps(space, target), Signature((space,)), ())
end

function operation_requirements(::typeof(pullback_projection), arguments::Tuple)
    f, g = first(arguments).arguments
    return (domain_requirements(f)..., domain_requirements(g)...)
end

"""
    pullback_pair(space, a, b, [relations])

Pair parallel-source maps into a pullback. An unresolved compatibility equation
is recoverable from the operands and must be established before projection.
"""
function pullback_pair(space::Space{PullbackSpace}, a::Map, b::Map,
                       relations::Relations=Relations())
    f, g = space.arguments
    isequal(domain(a), domain(b)) ||
        throw(DimensionMismatch("pullback pairing maps must have the same domain"))
    isequal(codomain(a), domain(f)) && isequal(codomain(b), domain(g)) ||
        throw(DimensionMismatch("pairing map codomains must match the pullback factors"))
    source = domain(a)
    value = Map(pullback_pair, (space, a, b), Maps(source, space), Signature((source,)), ())
    domain_conditions(value, relations)
    return value
end

function operation_requirements(::typeof(pullback_pair), arguments::Tuple)
    space, a, b = arguments
    f, g = space.arguments
    return (domain_requirements(f)..., domain_requirements(g)...,
            Assumption(f ∘ a, EqualTo(g ∘ b)))
end

"""
    pullback_point(space, x, y, [relations])

Construct a pullback point with the two supplied coordinates. Its compatibility
condition remains pending if the two images cannot yet be compared.
"""
function pullback_point(space::Space{PullbackSpace}, x, y, relations::Relations=Relations())
    value = Point(pullback_point, (space, x, y), space, ())
    domain_conditions(value, relations)
    return value
end

function operation_requirements(::typeof(pullback_point), arguments::Tuple)
    space, x, y = arguments
    f, g = space.arguments
    left, right = pending_pullback_image(f, x), pending_pullback_image(g, y)
    return (Assumption(x, Membership(domain(f))), Assumption(y, Membership(domain(g))),
            domain_requirements(f)..., domain_requirements(g)...,
            Assumption(left, EqualTo(right)))
end

# The compatibility check may evaluate these only after establishing the
# input memberships with the supplied relations.
function pending_pullback_image(map::Map, input)
    space = codomain(map)
    operands = (map, input)
    if is_function_space(space)
        return Map(evaluate, operands, space, Signature((domain(space),)), ())
    end
    return Point(evaluate, operands, space, ())
end

function belongs(coordinates::Tuple, space::Space{PullbackSpace}, relations::Relations)
    length(coordinates) == 2 || return false
    return pullback_membership_status(coordinates, space, relations) === Established
end

function pullback_membership_status(coordinates, space, relations)
    value = Point(pullback_point, (space, coordinates...), space, ())
    return requirement_status(value, relations)
end

function requirement_status(value, relations)
    statuses = map(condition -> condition_status(condition, relations), domain_requirements(value))
    Contradicted in statuses && return Contradicted
    return Unresolved in statuses ? Unresolved : Established
end

function product_pullback_status(value::Point, space::Space{PullbackSpace}, relations)
    f, g = space.arguments
    product = productspace(domain(f), domain(g))
    isequal(value.space, product) || return Unresolved
    status = requirement_status(value, relations)
    status === Established || return status
    left_count = length(product_factors(domain(f)))
    right_count = length(product_factors(domain(g)))
    left = evaluate(projection(product, Tuple(1:left_count)), value, relations)
    right = evaluate(projection(product, Tuple(left_count + 1:left_count + right_count)), value, relations)
    return pullback_membership_status((left, right), space, relations)
end

belongs(coordinates::Tuple, space::Space{PullbackSpace}) = belongs(coordinates, space, Relations())

function belongs(value::Point, space::Space{PullbackSpace})
    status = product_pullback_status(value, space, Relations())
    status === Unresolved || return status === Established
    return isequal(value.space, space) || hasprop(value, Membership(space))
end

function projection_reduction(::typeof(pullback_projection), ::typeof(pullback_pair),
                              outer, inner, relations)
    return inner.arguments[outer.arguments[2] + 1]
end

function evaluation_reduction(::typeof(pullback_projection), projection_map, argument, relations)
    argument isa Point || return nothing
    isequal(domain(projection_map), argument.space) || return nothing
    index = projection_map.arguments[2]
    if argument.method === pullback_point
        return argument.arguments[index + 1]
    end
    if argument.method === evaluate
        pairing_map, input = argument.arguments
        if pairing_map.method === pullback_pair
            return evaluate(pairing_map.arguments[index + 1], input, relations)
        end
    end
    return nothing
end

rebuild_constructed(::typeof(pullback_pair), value::Map, arguments, relations) =
    pullback_pair(arguments..., relations)

rebuild_constructed(::typeof(pullback_point), value::Point, arguments, relations) =
    pullback_point(arguments..., relations)

rebuild_constructed(::typeof(pullback_projection), value::Map, arguments, relations) =
    pullback_projection(arguments...)

rebuild_constructed(::typeof(concrete_point), value::Point, arguments, relations) =
    concrete_point(value.space, only(arguments))

rebuild_constructed(::typeof(concrete_map), value::Map, arguments, relations) =
    concrete_map(only(arguments), domain(value), codomain(value))

construct_core_term(::typeof(pullback_projection), arguments::Tuple{Space{PullbackSpace},Integer}) =
    pullback_projection(arguments...)
construct_core_term(::typeof(pullback_pair), arguments::Tuple{Space{PullbackSpace},Map,Map}) =
    pullback_pair(arguments...)
construct_core_term(::typeof(pullback_point), arguments::Tuple{Space{PullbackSpace},Any,Any}) =
    pullback_point(arguments...)
