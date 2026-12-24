const IntegralPolynomial = Dict{Int,CanonicalExpr}

function charge_integral_terms!(work, count)
    count <= work.remaining[] || throw(ArgumentError("the integral evaluation exceeds max_terms"))
    work.remaining[] -= count
end

integral_polynomial_constant(value) = IntegralPolynomial(0 => as_quantum_expression(value))

function integral_coefficient(method, a, b)
    if method === (*)
        quantum_literal_scalar(a) && is_scalar_unit(only(a.arguments)) && return b
        quantum_literal_scalar(b) && is_scalar_unit(only(b.arguments)) && return a
    end
    if quantum_literal_scalar(a) && quantum_literal_scalar(b)
        left, right = only(a.arguments), only(b.arguments)
        value = contraction_arithmetic(method, left, right)
        value === nothing || return CanonicalExpr(basis_literal(normalize_quantum_scalar(value)))
    end
    return method(a, b)
end

function add_integral_coefficient!(coefficients, degree, term)
    old = get(coefficients, degree, nothing)
    coefficients[degree] = old === nothing ? term : integral_coefficient(+, old, term)
    return coefficients
end

function multiply_integral_polynomials(left, right, work)
    result = IntegralPolynomial()
    for (j, a) in left, (k, b) in right
        charge_integral_terms!(work, 1)
        j < work.max_degree - k || throw(ArgumentError("the integral polynomial degree exceeds max_terms"))
        add_integral_coefficient!(result, j + k, integral_coefficient(*, a, b))
    end
    return result
end

function integral_polynomial_power(base, exponent, work)
    degree = scalar_raw(exponent)
    degree isa Integer && !(degree isa Bool) && degree >= 0 || return nothing
    maximum_degree = maximum(keys(base))
    maximum_degree == 0 || degree <= div(work.max_degree - 1, maximum_degree) ||
        throw(ArgumentError("the integral polynomial degree exceeds max_terms"))
    result = integral_polynomial_constant(1)
    while degree > 0
        isodd(degree) && (result = multiply_integral_polynomials(result, base, work))
        degree >>= 1
        degree > 0 && (base = multiply_integral_polynomials(base, base, work))
    end
    return result
end

function integral_polynomial_operation(method, arguments, work)
    method in ((+), (-), (*), (^), adjoint, conj) || return nothing
    first_poly = integral_polynomial(first(arguments), work)
    first_poly === nothing && return nothing
    if method === (^)
        exponent = last(arguments)
        if exponent isa CanonicalExpr
            quantum_literal_scalar(exponent) || return nothing
            exponent = only(exponent.arguments)
        end
        return integral_polynomial_power(first_poly, exponent, work)
    elseif method in (adjoint, conj)
        return IntegralPolynomial(degree => adjoint(value) for (degree, value) in first_poly)
    elseif method === (-) && length(arguments) == 1
        return IntegralPolynomial(degree => integral_coefficient(*, CanonicalExpr(-1), value)
                                  for (degree, value) in first_poly)
    end
    for argument in Base.tail(Tuple(arguments))
        next = integral_polynomial(argument, work)
        next === nothing && return nothing
        if method === (*)
            first_poly = multiply_integral_polynomials(first_poly, next, work)
        else
            for (degree, value) in next
                charge_integral_terms!(work, 1)
                term = method === (-) ? integral_coefficient(*, CanonicalExpr(-1), value) : value
                add_integral_coefficient!(first_poly, degree, term)
            end
        end
    end
    return first_poly
end

function integral_polynomial_quotient(numerator, denominator, work; guarded)
    frame_depends(denominator, work.index) && return nothing
    if !guarded && exact_scalar_nonzero(denominator, work.relations) !== Established
        return nothing
    end
    polynomial = integral_polynomial(numerator, work)
    polynomial === nothing && return nothing
    divisor = integral_polynomial_constant(frame_reciprocal(denominator, work.relations))
    return multiply_integral_polynomials(polynomial, divisor, work)
end

function integral_polynomial(value::CanonicalExpr, work)
    value.method === identity && return integral_polynomial(only(value.arguments), work)
    if is_held_binding(value.method)
        data = only(value.arguments)
        index = work.index
        if binding_occurs(index, value) || frame_depends(data.body, index) || frame_depends(data.domain, index)
            return nothing
        end
        charge_integral_terms!(work, 1)
        return integral_polynomial_constant(value)
    end
    return integral_polynomial_operation(value.method, value.arguments, work)
end

function integral_polynomial(value::ScalarValue, work)
    charge_integral_terms!(work, 1)
    if value isa Point && value.method in ((+), (-), (*), conj)
        arguments = value.method === (*) ? first(value.arguments, 2) : value.arguments
        return integral_polynomial_operation(value.method, arguments, work)
    elseif !frame_depends(value, work.index)
        value isa Number && is_concrete_scalar(value) && !isfinite(value) && return nothing
        return integral_polynomial_constant(value)
    elseif isequal(value, work.index)
        return IntegralPolynomial(1 => CanonicalExpr(1))
    elseif value isa Symbolics.Num
        raw = scalar_raw(value)
        SymbolicUtils.iscall(raw) || return nothing
        method = SymbolicUtils.operation(raw)
        arguments = Tuple(map(Symbolics.wrap, SymbolicUtils.arguments(raw)))
        method === (/) && return integral_polynomial_quotient(arguments..., work; guarded=false)
        return integral_polynomial_operation(method, arguments, work)
    elseif value isa Complex
        return integral_polynomial_operation(+, (real(value), CanonicalExpr(im) * imag(value)), work)
    elseif value isa ScalarQuotient
        return integral_polynomial_quotient(value.arguments..., work; guarded=true)
    end
    return nothing
end

integral_polynomial(value, work) = nothing

function integrated_polynomial(polynomial, lower, upper, work)
    result = nothing
    for degree in sort!(collect(keys(polynomial)))
        charge_integral_terms!(work, 1)
        exponent = degree + 1
        # Exact machine integers can overflow in exponentiation before subtraction.
        a = contraction_arithmetic(^, lower, exponent)
        b = contraction_arithmetic(^, upper, exponent)
        (a === nothing || b === nothing) && return nothing
        width = contraction_arithmetic(-, b, a)
        width === nothing && return nothing
        measure = contraction_arithmetic(*, width, 1 // exponent)
        measure === nothing && return nothing
        weight = CanonicalExpr(basis_literal(normalize_quantum_scalar(measure)))
        term = integral_coefficient(*, polynomial[degree], weight)
        result = result === nothing ? term : integral_coefficient(+, result, term)
    end
    return result
end

function evaluate_scalar_integral(expr, relations, remaining, max_terms)
    data = only(expr.arguments)
    quantum_role(data.body, relations) === :scalar || return expr
    work = (; index=data.index, remaining, max_degree=max_terms, relations)
    polynomial = integral_polynomial(data.body, work)
    polynomial === nothing && return expr
    result = integrated_polynomial(polynomial, data.domain..., work)
    return result === nothing ? expr : result
end

"""
    evaluate_integrals(expr, [relations]; max_terms=4096)

Factor out time-independent operators and evaluate held scalar polynomial
integrals exactly. Traverse nested integrals from the inside out, retaining
symbolic parameters, guards, and the orientation of each interval. Leave
unsupported integrals held. `max_terms` bounds polynomial degree and work.
"""
function evaluate_integrals(expr::CanonicalExpr, relations::Relations=Relations(); max_terms=4096)
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive machine-sized integer"))
    terms = Int(max_terms)
    remaining = Ref(terms)
    factored = factor_integrals(expr, relations; max_terms=terms)
    result = map_held_integrals(factored, relations) do held
        evaluate_scalar_integral(held, relations, remaining, terms)
    end
    result === expr && return expr
    quantum_role(result, relations) === :scalar || return result
    value = evaluate_joint_scalar_expression(result, relations)
    value isa ScalarValue || return result
    declaration_set(domain_conditions(value, relations)) ==
        declaration_set(joint_domain_conditions(result, relations)) || return result
    return reduce_exact_scalar(value, relations)
end
