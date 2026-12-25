const IntegralPolynomial = Dict{Tuple{Int,Number},CanonicalExpr}

function charge_integral_terms!(work, count)
    count <= work.remaining[] || throw(ArgumentError("the integral evaluation exceeds max_terms"))
    work.remaining[] -= count
end

integral_polynomial_constant(value) = IntegralPolynomial((0, 0) => as_quantum_expression(value))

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

function add_integral_coefficient!(coefficients, degree, frequency, term, work)
    key = (degree, integral_frequency(frequency, work.relations))
    old = get(coefficients, key, nothing)
    coefficients[key] = old === nothing ? term : integral_coefficient(+, old, term)
    return coefficients
end

function integral_frequency(frequency, relations)
    raw = reduce_exact_scalar(frequency, relations)
    literal = scalar_raw(raw)
    literal isa Real && return iszero(literal) ? 0 : literal
    proven_zero = exact_scalar_nonzero(raw, relations) === Contradicted ||
                  exact_scalar_nonzero(-raw, relations) === Contradicted
    if !isempty(relations.equations)
        resolved = scalar_raw(transition_scalar(raw, relations; reduce=reduce_exact_scalar, fractions=false))
        if resolved isa Real
            proven_zero && !iszero(resolved) &&
                throw(ArgumentError("competing zero and nonzero frequency facts for $raw"))
            return iszero(resolved) ? 0 : resolved
        end
    end
    proven_zero && return 0
    # Equating two frequencies also equates their signed difference to zero.
    for equation in relations.equations
        a, b = equation.left, equation.right
        a isa Real && b isa Real || continue
        difference = contraction_arithmetic(-, a, b)
        difference === nothing && continue
        iszero(reduce_exact_scalar(raw - difference)) && return 0
        iszero(reduce_exact_scalar(raw + difference)) && return 0
    end
    return raw
end

function multiply_integral_polynomials(left, right, work)
    result = IntegralPolynomial()
    for ((j, f), a) in left, ((k, g), b) in right
        charge_integral_terms!(work, 1)
        j < work.max_degree - k || throw(ArgumentError("the integral polynomial degree exceeds max_terms"))
        opposite = contraction_arithmetic(*, -1, g)
        frequency = isequal(f, opposite) ? 0 : contraction_arithmetic(+, f, g)
        frequency === nothing && return nothing
        add_integral_coefficient!(result, j + k, frequency, integral_coefficient(*, a, b), work)
    end
    return result
end

function integral_polynomial_power(base, exponent, work)
    degree = scalar_raw(exponent)
    degree isa Integer && !(degree isa Bool) && degree >= 0 || return nothing
    maximum_degree = maximum(first, keys(base); init=0)
    maximum_degree == 0 || degree <= div(work.max_degree - 1, maximum_degree) ||
        throw(ArgumentError("the integral polynomial degree exceeds max_terms"))
    result = integral_polynomial_constant(1)
    while degree > 0
        isodd(degree) && (result = multiply_integral_polynomials(result, base, work))
        result === nothing && return nothing
        degree >>= 1
        degree > 0 && (base = multiply_integral_polynomials(base, base, work))
        base === nothing && return nothing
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
        result = IntegralPolynomial()
        for ((degree, frequency), value) in first_poly
            add_integral_coefficient!(result, degree, -frequency, adjoint(value), work)
        end
        return result
    elseif method === (-) && length(arguments) == 1
        return IntegralPolynomial(key => integral_coefficient(*, CanonicalExpr(-1), value)
                                  for (key, value) in first_poly)
    end
    for argument in Base.tail(Tuple(arguments))
        next = integral_polynomial(argument, work)
        next === nothing && return nothing
        if method === (*)
            first_poly = multiply_integral_polynomials(first_poly, next, work)
            first_poly === nothing && return nothing
        else
            for ((degree, frequency), value) in next
                charge_integral_terms!(work, 1)
                term = method === (-) ? integral_coefficient(*, CanonicalExpr(-1), value) : value
                add_integral_coefficient!(first_poly, degree, frequency, term, work)
            end
        end
    end
    return first_poly
end

function integral_harmonic_polynomial(method, argument, work)
    # An affine phase can still contain an unresolved domain condition.
    # Check it before any cancellation of convolved frequencies.
    supported_scalar_tree(argument, work.relations) || return nothing
    components = try
        harmonic_components(method, argument, work.index, Relations();
                            phase_factor=value -> exact_scalar_call(exp, value))
    catch error
        error isa ArgumentError || rethrow()
        return nothing
    end
    components === nothing && return nothing
    result = IntegralPolynomial()
    for (frequency, weight) in components
        charge_integral_terms!(work, 1)
        frequency isa Real && weight isa Number || return nothing
        add_integral_coefficient!(result, 0, frequency, CanonicalExpr(basis_literal(weight)), work)
    end
    return result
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
        return integral_polynomial_constant(value isa Number ? harmonic_static_weight(value) : value)
    elseif isequal(value, work.index)
        return IntegralPolynomial((1, 0) => CanonicalExpr(1))
    elseif value isa Symbolics.Num
        raw = scalar_raw(value)
        SymbolicUtils.iscall(raw) || return nothing
        method = SymbolicUtils.operation(raw)
        arguments = Tuple(map(Symbolics.wrap, SymbolicUtils.arguments(raw)))
        method === (/) && return integral_polynomial_quotient(arguments..., work; guarded=false)
        method in (sin, cos, exp) && return integral_harmonic_polynomial(method, only(arguments), work)
        return integral_polynomial_operation(method, arguments, work)
    elseif value isa Complex
        return integral_polynomial_operation(+, (real(value), CanonicalExpr(im) * imag(value)), work)
    elseif value isa ScalarQuotient
        return integral_polynomial_quotient(value.arguments..., work; guarded=true)
    end
    return nothing
end

integral_polynomial(value, work) = nothing

function ill_conditioned_harmonic_integral(degree, frequency, lower, upper)
    f, a, b = scalar_raw.((frequency, lower, upper))
    all(value -> value isa Real && is_concrete_scalar(value), (f, a, b)) || return false
    any(value -> value isa AbstractFloat, (f, a, b)) || return false
    a == b && return false
    # Integration by parts magnifies cancellation as the phase change approaches zero.
    phase_width = abs(f * (b - a))
    phase_width < 1e-3 && return true
    uncertainty = maximum(eps(one(value)) for value in (f, a, b) if value isa AbstractFloat)
    limit = sqrt(uncertainty)
    for p in 1:degree
        uncertainty *= max(1, p / phase_width)
        uncertainty > limit && return true
    end
    return false
end

function integral_endpoint_phase(frequency, endpoint)
    angle = contraction_arithmetic(*, -frequency, endpoint)
    angle === nothing && return nothing
    return exact_scalar_call(exp, im * angle)
end

function integral_harmonic_measure!(moments, degree, frequency, lower, upper, work)
    if any(bounds -> ill_conditioned_harmonic_integral(degree, frequency, bounds...),
           work.enclosing_bounds)
        @warn "Harmonic evaluation risks loss of precision near resonance. Keeping the held integral for numerical integration." frequency degree lower upper
        work.unstable[] = true
        return nothing
    end
    harmonic_nonzero(frequency, work.relations) || return nothing
    partner = get(moments, -frequency, nothing)
    partner !== nothing && length(partner) > degree && return conj(partner[degree + 1])
    values = get!(Vector{Number}, moments, frequency)
    raw = scalar_raw(frequency)
    inverse = raw isa Union{Integer,Rational} ? im * basis_literal(1 // basis_widen(raw)) : im / frequency
    from = integral_endpoint_phase(frequency, lower)
    to = integral_endpoint_phase(frequency, upper)
    (from === nothing || to === nothing) && return nothing
    for p in length(values):degree
        charge_integral_terms!(work, 1)
        a = contraction_arithmetic(^, lower, p)
        b = contraction_arithmetic(^, upper, p)
        (a === nothing || b === nothing) && return nothing
        endpoint_a = contraction_arithmetic(*, a, from)
        endpoint_b = contraction_arithmetic(*, b, to)
        (endpoint_a === nothing || endpoint_b === nothing) && return nothing
        boundary = contraction_arithmetic(-, endpoint_b, endpoint_a)
        boundary === nothing && return nothing
        if p > 0
            correction = contraction_arithmetic(*, p, last(values))
            correction === nothing && return nothing
            boundary = contraction_arithmetic(-, boundary, correction)
            boundary === nothing && return nothing
        end
        value = contraction_arithmetic(*, inverse, boundary)
        value === nothing && return nothing
        push!(values, value)
    end
    return values[degree + 1]
end

function integrated_polynomial(polynomial, lower, upper, work)
    result = nothing
    moments = Dict{Number,Vector{Number}}()
    paired = Set{Tuple{Int,Number}}()
    for key in sort!(collect(keys(polynomial)); by=first)
        key in paired && continue
        degree, frequency = key
        charge_integral_terms!(work, 1)
        coefficient = polynomial[key]
        quantum_zero_syntax(coefficient) && continue
        if !iszero(frequency)
            measure = integral_harmonic_measure!(moments, degree, frequency, lower, upper, work)
            measure === nothing && return nothing
            partner_key = (degree, -frequency)
            partner = get(polynomial, partner_key, nothing)
            if partner !== nothing && quantum_literal_scalar(coefficient) && quantum_literal_scalar(partner) &&
               isequal(only(partner.arguments), conj(only(coefficient.arguments)))
                product = contraction_arithmetic(*, only(coefficient.arguments), measure)
                product === nothing && return nothing
                value = contraction_arithmetic(*, 2, real(product))
                value === nothing && return nothing
                term = CanonicalExpr(basis_literal(value))
                push!(paired, partner_key)
            else
                term = integral_coefficient(*, coefficient, CanonicalExpr(basis_literal(measure)))
            end
            result = result === nothing ? term : integral_coefficient(+, result, term)
            continue
        end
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
        term = integral_coefficient(*, coefficient, weight)
        result = result === nothing ? term : integral_coefficient(+, result, term)
    end
    return result === nothing ? CanonicalExpr(0) : result
end

function integral_enclosing_bounds!(bounds, expr::CanonicalExpr, active=())
    expr.method === identity && return bounds
    if is_held_binding(expr.method)
        data = only(expr.arguments)
        if expr.method === integral
            lower, upper = data.domain
            effective = data.domain
            for (index, interval) in Iterators.reverse(active)
                isequal(upper, index) || continue
                isequal(lower, first(interval)) && (effective = interval)
                break
            end
            possible = get!(Vector{Tuple}, bounds, (data.index, data.domain))
            any(interval -> isequal(interval, effective), possible) || push!(possible, effective)
            active = (active..., (data.index, effective))
        end
        return integral_enclosing_bounds!(bounds, data.body, active)
    end
    for argument in expr.arguments
        argument isa CanonicalExpr && integral_enclosing_bounds!(bounds, argument, active)
    end
    return bounds
end

function evaluate_scalar_integral(expr, relations, remaining, max_terms, unstable, bounds)
    data = only(expr.arguments)
    quantum_role(data.body, relations) === :scalar || return expr
    enclosing_bounds = get(bounds, (data.index, data.domain), (data.domain,))
    work = (; index=data.index, remaining, max_degree=max_terms, relations, unstable, enclosing_bounds)
    polynomial = integral_polynomial(data.body, work)
    polynomial === nothing && return expr
    width = bound_interval_width(data.domain..., relations)
    width !== nothing && is_additive_zero(width) && return CanonicalExpr(0)
    result = integrated_polynomial(polynomial, data.domain..., work)
    return result === nothing ? expr : result
end

"""
    evaluate_integrals(expr, [relations]; max_terms=4096)

Factor out time-independent operators and evaluate held scalar integrals of
polynomials times finite affine harmonics. Traverse nested integrals from
the inside out, retaining parameters, guards and interval orientation.
Integration by parts requires an established nonzero frequency. Unsupported
integrals and floating cases vulnerable to loss of precision remain held.
`max_terms` bounds polynomial degree and work.
"""
function evaluate_integrals(expr::CanonicalExpr, relations::Relations=Relations(); max_terms=4096)
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive machine-sized integer"))
    terms = Int(max_terms)
    remaining = Ref(terms)
    unstable = Ref(false)
    factored = factor_integrals(expr, relations; max_terms=terms)
    bounds = integral_enclosing_bounds!(Dict{Tuple,Vector{Tuple}}(), factored)
    result = map_held_integrals(factored, relations) do held
        unstable[] && return held
        evaluate_scalar_integral(held, relations, remaining, terms, unstable, bounds)
    end
    unstable[] && return expr
    result === expr && return expr
    quantum_role(result, relations) === :scalar || return result
    value = evaluate_joint_scalar_expression(result, relations)
    value isa ScalarValue || return result
    declaration_set(domain_conditions(value, relations)) ==
        declaration_set(joint_domain_conditions(result, relations)) || return result
    return reduce_exact_scalar(value, relations)
end
