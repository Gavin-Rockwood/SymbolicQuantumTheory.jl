# Read scalar syntax without interpreting operator maps or forcing guarded
# quotients. The core numerical method owns scalar reduction and folding.
function numerical_coefficient_value(expr::CanonicalExpr)
    method = expr.method
    if method === identity
        value = only(expr.arguments)
        return value isa Number ? value : nothing
    end
    method in ((+), (*), (-), adjoint) || return nothing
    values = map(numerical_coefficient_value, expr.arguments)
    any(isnothing, values) && return nothing
    method === adjoint && return conj(only(values))
    return method(values...)
end

function numerical_quantum_product(expr, relations)
    factors = expr.arguments
    scalars = map(scalar_weight_syntax, factors)
    first_scalar = findfirst(identity, scalars)
    approximate = nothing
    if first_scalar !== nothing
        values = (numerical_coefficient_value(factors[i]) for i in eachindex(factors) if scalars[i])
        if all(!isnothing, values)
            weight = prod(values)
            candidate = numerical(weight, relations)
            original = factors[first_scalar]
            unchanged = count(identity, scalars) == 1 && original.method === identity &&
                        only(original.arguments) === candidate
            is_concrete_scalar(candidate) && !unchanged && (approximate = candidate)
        end
    end

    # Decide once for the entire commuting weight. In particular, do not
    # approximate any factor of θ*cos(Num(2)) when θ is still free.
    result = CanonicalExpr[]
    for (i, factor) in pairs(factors)
        if !scalars[i]
            push!(result, numerical_quantum_coefficients(factor, relations))
        elseif approximate === nothing
            push!(result, factor)
        elseif i == first_scalar
            push!(result, CanonicalExpr(approximate))
        end
    end
    arguments = Tuple(result)
    arguments === factors && return expr
    reduced = length(arguments) == 1 ? only(arguments) : quantum_rebuild(*, arguments)
    return retain_joint_scope(reduced, expr.algebra)
end

function numerical_quantum_coefficients(expr::CanonicalExpr, relations)
    method = expr.method
    if method === identity
        atom = only(expr.arguments)
        atom isa Number || return expr
        value = numerical(atom, relations)
        return value === atom ? expr : CanonicalExpr(identity, (value,), expr.algebra)
    end
    method === (*) && return numerical_quantum_product(expr, relations)
    method in ((+), (-), adjoint) || return expr
    arguments = map(operand -> numerical_quantum_coefficients(operand, relations), expr.arguments)
    arguments === expr.arguments && return expr
    return CanonicalExpr(method, arguments, expr.algebra)
end

"""
    numerical(expr::QExpr, [relations]; max_steps=1000)

Simplify a canonical quantum expression, then approximate its closed scalar
coefficients. Keep state labels, operator-family indices and algebra bindings.
A coefficient containing free variables stays exact, including its closed
factors. Unresolved operator functions remain formal.
"""
function numerical(expr::CanonicalExpr, relations::Relations=Relations(); max_steps=1000)
    result = simplify(expr, relations; max_steps)
    result isa CanonicalExpr && return numerical_quantum_coefficients(result, relations)
    return result isa Number ? numerical(result, relations) : result
end
