function time_series_limits(order, max_terms)
    order isa Integer && !(order isa Bool) && 0 <= order <= 33 ||
        throw(ArgumentError("order must be an integer between 0 and 33"))
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive machine-sized integer"))
    return Int(order), Ref(Int(max_terms))
end

function charge_time_series!(remaining, count)
    count <= remaining[] || throw(ArgumentError("the time evolution series exceeds max_terms"))
    remaining[] -= count
end

function time_series_pulses(expr)
    pulses = expr.method === (*) ? expr.arguments : (expr,)
    all(pulse -> pulse isa CanonicalExpr && pulse.method === propagator, pulses) ||
        throw(ArgumentError("the time evolution series requires held propagators"))
    first_pulse = first(pulses)
    all(pulse -> same_joint_endpoints(first_pulse, pulse), pulses) ||
        throw(ArgumentError("the propagators in a time evolution series must have the same support"))
    return pulses
end

function check_time_series_identity(pulses, relations)
    all(pulse -> isempty(joint_domain_conditions(pulse, relations)), pulses) ||
        throw(ArgumentError("establish the propagator's domain conditions before replacing it with an identity or zero"))
end

function time_series_data(pulse, relations)
    (; H, time, t0, t1, reversed) = propagator_data(pulse)
    name = only(pulse.arguments).name
    if reversed
        t0, t1 = t1, t0
    end
    width = propagator_interval_width(pulse, relations)
    constant = !binding_occurs(time, H)
    constant && width === nothing &&
        throw(ArgumentError("the propagator interval width could not be represented"))
    generator = if is_additive_zero(width)
        check_time_series_identity((pulse,), relations)
        nothing
    else
        propagator_generator(pulse, relations; weight=constant ? width : 1)
    end
    return (; generator, time, name, t0, t1, constant)
end

function ordered_time_integral(kernel, data, degree, remaining)
    charge_time_series!(remaining, degree)
    names = degree == 1 ? (data.name,) : ntuple(i -> Symbol(data.name, '_', i), degree)
    times = map(name -> Symbolics.variable(gensym(name)), names)
    factors = map(times) do time
        substitute_sum_scalars(data.generator, Dict(data.time => time))
    end
    body = kernel(factors)
    for i in degree:-1:1
        upper = i == 1 ? data.t1 : times[i - 1]
        held = BoundExpression(body, times[i], names[i], (data.t0, upper), false)
        body = bound_expression(integral, held)
    end
    return body
end

function dyson_coefficients(pulse, order, relations, remaining)
    data = time_series_data(pulse, relations)
    terms = Union{Nothing,CanonicalExpr}[nothing for _ in 1:order]
    data.generator === nothing && return terms
    if data.constant
        for degree in eachindex(terms)
            charge_time_series!(remaining, degree)
            weight = operator_taylor_weight(1, degree)
            terms[degree] = weighted_quantum_word(weight, (data.generator^degree,))
        end
    else
        for degree in eachindex(terms)
            terms[degree] = ordered_time_integral(data, degree, remaining) do factors
                unchecked_quantum_product(factors...)
            end
        end
    end
    return terms
end

function compose_dyson_coefficients(left, right, order, remaining)
    return map(1:order) do degree
        term = add_frame_coefficient(left[degree], right[degree])
        for j in 1:(degree - 1)
            a, b = left[j], right[degree - j]
            (a === nothing || b === nothing) && continue
            charge_time_series!(remaining, 1)
            term = add_frame_coefficient(term, a * b)
        end
        return term
    end
end

"""
    dyson(U; order=2, relations=Relations(), max_terms=4096)

Return the Dyson expansion of a held propagator through `order` in the
Hamiltonian, including the identity on its support. Keep time-dependent
terms as nested integrals. For a product of propagators on the same
support, multiply their series in the written order and truncate the result.
`max_terms` bounds series construction, including nested time variables.
"""
function dyson(expr::CanonicalExpr; order=2, relations=Relations(), max_terms=4096)
    order, remaining = time_series_limits(order, max_terms)
    pulses = time_series_pulses(expr)
    identity = propagator_identity(first(pulses), relations)
    if order == 0
        check_time_series_identity(pulses, relations)
        return identity
    end
    coefficients = dyson_coefficients(first(pulses), order, relations, remaining)
    for pulse in Base.tail(pulses)
        next = dyson_coefficients(pulse, order, relations, remaining)
        coefficients = compose_dyson_coefficients(coefficients, next, order, remaining)
    end
    return foldl(+, filter(!isnothing, coefficients); init=identity)
end

function magnus_kernel(factors)
    degree = length(factors)
    degree == 1 && return only(factors)
    a, b = factors
    degree == 2 && return (1 // 2) * commutator(a, b)
    if degree == 3
        c = last(factors)
        return (1 // 6) * (commutator(a, commutator(b, c)) + commutator(c, commutator(b, a)))
    end

    terms = CanonicalExpr[]
    foreach_magnus_word(degree) do word, weight
        bracket = foldr(commutator, map(i -> factors[i], word))
        push!(terms, weight * bracket)
    end
    return ordered_sum(terms, first(factors).algebra)
end

function magnus_coefficients(pulse, order, relations, remaining)
    data = time_series_data(pulse, relations)
    terms = Union{Nothing,CanonicalExpr}[nothing for _ in 1:order]
    data.generator === nothing && return terms
    if data.constant
        charge_time_series!(remaining, 1)
        terms[1] = data.generator
    else
        work = sum(degree -> degree + magnus_word_work(degree), 1:order)
        work <= remaining[] || throw(ArgumentError("the time evolution series exceeds max_terms"))
        for degree in eachindex(terms)
            charge_time_series!(remaining, magnus_word_work(degree))
            terms[degree] = ordered_time_integral(magnus_kernel, data, degree, remaining)
        end
    end
    return terms
end

function time_series_bracket(a, b, remaining)
    (a === nothing || b === nothing) && return nothing
    charge_time_series!(remaining, 2)
    return commutator(a, b)
end

time_series_weight(weight, term) = term === nothing ? nothing : weight * term

function compose_magnus_coefficients(left, right, order, remaining)
    terms = map(add_frame_coefficient, left, right)
    order == 1 && return terms
    a, b = left[1], right[1]
    bracket = time_series_bracket(a, b, remaining)
    terms[2] = add_frame_coefficient(terms[2], time_series_weight(1 // 2, bracket))
    order == 2 && return terms

    mixed = add_frame_coefficient(time_series_bracket(a, right[2], remaining),
                                  time_series_bracket(left[2], b, remaining))
    cubic = bracket === nothing ? nothing : time_series_bracket(a - b, bracket, remaining)
    terms[3] = foldl(add_frame_coefficient, (terms[3], time_series_weight(1 // 2, mixed),
                                          time_series_weight(1 // 12, cubic)))
    return terms
end

"""
    magnus(U; order=2, generator=false, relations=Relations(), max_terms=4096)

Exponentiate the Magnus generator through `order` in the Hamiltonian.
Time-dependent corrections remain ordered integrals of commutators. A
constant Hamiltonian gives its exact exponential for positive orders.
Products of propagators on the same support use the Baker–Campbell–Hausdorff
series through order three, preserving the written multiplication order.
Set `generator=true` to return the generator instead of its exponential.
`max_terms` bounds the construction of the generator.
"""
function magnus(expr::CanonicalExpr; order=2, generator::Bool=false,
                relations=Relations(), max_terms=4096)
    order, remaining = time_series_limits(order, max_terms)
    pulses = time_series_pulses(expr)
    if order == 0
        check_time_series_identity(pulses, relations)
        return generator ? selected_zero(expr) : propagator_identity(first(pulses), relations)
    end
    length(pulses) > 1 && order > 3 &&
        throw(ArgumentError("Magnus expansions of propagator products support orders through three"))
    coefficients = magnus_coefficients(first(pulses), order, relations, remaining)
    for pulse in Base.tail(pulses)
        next = magnus_coefficients(pulse, order, relations, remaining)
        coefficients = compose_magnus_coefficients(coefficients, next, order, remaining)
    end
    exponent = foldl(add_frame_coefficient, coefficients; init=nothing)
    if exponent === nothing
        return generator ? selected_zero(expr) : propagator_identity(first(pulses), relations)
    end
    return generator ? exponent : exp(exponent)
end
