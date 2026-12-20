const CanonicalExpr = QExpr{CanonicalQuantumMechanics}

struct CanonicalBoundary
    space::AbstractSpace
    pairing::InnerProductStructure
    unit::Bool
end

Base.isequal(left::CanonicalBoundary, right::CanonicalBoundary) =
    left.unit == right.unit && isequal(left.space, right.space) && isequal(left.pairing, right.pairing)

struct CanonicalValue
    value
    source::Union{CanonicalBoundary,Nothing}
    target::Union{CanonicalBoundary,Nothing}
end

unit_boundary() = CanonicalBoundary(ComplexField(), pairing_data(ComplexField()), true)
system_boundary(role) = CanonicalBoundary(role.system, role.pairing, false)

function canonical_value(map::Map)
    role = canonical_role(map.space)
    unit = unit_boundary()
    if role isa KetRole
        return CanonicalValue(map, unit, system_boundary(role))
    elseif role isa BraRole
        return CanonicalValue(map, system_boundary(role), unit)
    elseif role isa Union{OperatorRole,RestrictedOperatorRole}
        system = system_boundary(role)
        return CanonicalValue(map, system, system)
    elseif role isa ScalarArrowRole
        return CanonicalValue(map, unit, unit)
    end
    throw(ArgumentError("a quantum map atom requires a distinguished canonical role"))
end

function canonical_value(value)
    value isa ScalarValue && belongs(value, ComplexField()) ||
        throw(ArgumentError("a canonical atom must be a scalar or a distinguished quantum map"))
    return CanonicalValue(value, nothing, nothing)
end

function canonical_result(map, source, target, relations; properties=map.properties)
    space = map.space
    if source.unit && target.unit
        space = scalar_arrow_space()
    elseif source.unit
        space = Kets(target.space; pairing=target.pairing, relations)
    elseif target.unit
        if isbounded(map; source_pairing=source.pairing, target_pairing=target.pairing)
            space = Bras(source.space; pairing=source.pairing, relations)
        end
    elseif isequal(source, target)
        if isequal(domain(map), source.space)
            space = operator_role_space(map, source.space, source.pairing, relations)
        else
            space = Space(map.space, RestrictedOperatorRole(source.space, source.pairing))
        end
    end
    return CanonicalValue(canonical_map(map, space; properties), source, target)
end

function evaluate_canonical_map(map::Map, value, relations)
    if map.method === (∘)
        result = value
        for factor in Iterators.reverse(composition_factors(map))
            result = evaluate_canonical_map(factor, result, relations)
        end
        return result
    end
    return Base.inferencebarrier(evaluate)(map, value, relations)
end

composition_evaluation(::Space{<:CanonicalRole}, map, argument, relations) =
    evaluate_canonical_map(map, argument, relations)

function scalar_result(value::CanonicalValue, relations)
    value.source === nothing && return value.value
    value.source.unit && value.target.unit ||
        throw(ArgumentError("this expression is not a scalar"))
    return evaluate_canonical_map(value.value, 1, relations)
end

function projection_properties(left, right, properties)
    left_role, right_role = canonical_role(left.space), canonical_role(right.space)
    if left_role isa KetRole && right_role isa BraRole && right.method === adjoint &&
       isequal(first(right.arguments), left) && satisfies(left, Normalized())
        return (properties..., OrthogonalProjection(left_role.pairing))
    end
    return properties
end

function compose_quantum(left, right, relations)
    isequal(left.source, right.target) ||
        throw(DimensionMismatch("canonical maps must connect the same system and role"))
    outer, inner = left.value, right.value
    if !isequal(domain(outer), codomain(inner)) && right.source.unit &&
       isequal(domain_ambient(domain(outer)), codomain(inner))
        inner = lift_ket(inner, domain(outer), relations)
    end
    return outer ∘ inner
end

function interpret_product(expr, relations)
    coefficient = 1
    combined = nothing
    rightmost = nothing
    maps = Map[]
    for term in reverse(expr.arguments)
        operand = interpret_canonical(term, relations)
        if operand.source === nothing
            coefficient = evaluate(multiplication(ComplexField()), (operand.value, coefficient), relations)
            continue
        end
        if combined === nothing
            combined = operand
            rightmost = operand
        else
            map = compose_quantum(operand, combined, relations)
            combined = CanonicalValue(map, rightmost.source, operand.target)
        end
        push!(maps, operand.value)
    end
    combined === nothing && return CanonicalValue(coefficient, nothing, nothing)
    map = combined.value
    properties = length(maps) == 2 ? projection_properties(maps[2], maps[1], map.properties) :
                 map.properties
    result = canonical_result(map, combined.source, combined.target, relations; properties)
    if !is_scalar_unit(coefficient)
        scaled = evaluate(scalar_multiplication(result.value.space),
                          (coefficient, result.value), relations)
        return CanonicalValue(scaled, result.source, result.target)
    end
    return result
end

function interpret_sum(expr, relations)
    operands = map(term -> interpret_canonical(term, relations), expr.arguments)
    first_operand = first(operands)
    if first_operand.source === nothing || (first_operand.source.unit && first_operand.target.unit)
        values = map(operand -> scalar_result(operand, relations), operands)
        value = foldl((left, right) -> evaluate(addition(ComplexField()), (left, right), relations), values)
        return CanonicalValue(value, nothing, nothing)
    end
    for operand in operands
        isequal(first_operand.source, operand.source) && isequal(first_operand.target, operand.target) ||
            throw(DimensionMismatch("canonical sums require the same input and output roles"))
    end
    value = foldl((left, right) -> left + right, map(operand -> operand.value, operands))
    return canonical_result(value, first_operand.source, first_operand.target, relations)
end

function interpret_canonical(expr::CanonicalExpr, relations)
    # Interpreting one role can construct core expressions that in turn
    # evaluate other role maps. The result type is fixed across these cases.
    dispatch = Base.inferencebarrier(interpret_canonical_operation)
    return dispatch(expr, relations)::CanonicalValue
end

function interpret_canonical_operation(expr::CanonicalExpr, relations)
    if expr.method === identity
        return canonical_value(only(expr.arguments))
    elseif expr.method === (*)
        return interpret_product(expr, relations)
    elseif expr.method === (+)
        return interpret_sum(expr, relations)
    elseif expr.method === (-)
        operand = interpret_canonical(only(expr.arguments), relations)
        value = operand.value isa Map ? -operand.value :
                evaluate(additive_inverse(ComplexField()), operand.value, relations)
        return CanonicalValue(value, operand.source, operand.target)
    elseif expr.method === adjoint
        operand = interpret_canonical(only(expr.arguments), relations)
        if operand.source === nothing || (operand.source.unit && operand.target.unit)
            value = conjugated_scalar(scalar_result(operand, relations), relations)
            return CanonicalValue(value, nothing, nothing)
        end
        return canonical_value(canonical_adjoint(operand.value, relations))
    end
    throw(ArgumentError("unsupported canonical operation"))
end

"""Interpret a canonical expression and evaluate a complete scalar path at one."""
function interpret(expr::CanonicalExpr, relations::Relations=Relations())
    value = interpret_canonical(expr, relations)
    return value.source !== nothing && value.source.unit && value.target.unit ?
           scalar_result(value, relations) : value.value
end

"""Interpret a complete canonical path as a core map, even for an overlap."""
function interpret_map(expr::CanonicalExpr, relations::Relations=Relations())
    result = interpret_canonical(expr, relations).value
    result isa Map || throw(ArgumentError("this canonical expression has no underlying map"))
    return result
end

function quantum_role(expr::CanonicalExpr, relations::Relations=Relations())
    value = interpret_canonical(expr, relations)
    value.source === nothing && return :scalar
    value.source.unit && value.target.unit && return :scalar
    role = canonical_role(value.value.space)
    role isa KetRole && return :ket
    role isa BraRole && return :bra
    role isa Union{OperatorRole,RestrictedOperatorRole} && return :operator
    if value.target.unit && isbounded(value.value, relations; source_pairing=value.source.pairing,
                                      target_pairing=value.target.pairing)
        return :bra
    end
    return :functional
end

function evaluate(expr::CanonicalExpr, argument, relations::Relations=Relations())
    return evaluate_canonical_map(interpret_map(expr, relations), argument, relations)
end

(expr::CanonicalExpr)(argument) = evaluate(expr, argument)

function ket_vector(expr::CanonicalExpr, relations::Relations=Relations())
    map = interpret_map(expr, relations)
    canonical_role(map.space) isa KetRole || throw(ArgumentError("expected a ket"))
    return evaluate(map, 1, relations)
end

satisfies(expr::CanonicalExpr, property::Property, relations::Relations=Relations()) =
    satisfies(interpret_map(expr, relations), property, relations)
hasprop(expr::CanonicalExpr, property::Property) = hasprop(interpret_map(expr), property)
