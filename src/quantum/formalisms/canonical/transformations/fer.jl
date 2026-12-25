function charge_fer_formal!(remaining, expr)
    charge_time_series!(remaining, 1)
    if is_held_binding(expr.method)
        charge_fer_formal!(remaining, only(expr.arguments).body)
    else
        for child in expr.arguments
            child isa CanonicalExpr && charge_fer_formal!(remaining, child)
        end
    end
    return nothing
end

function formal_fer_algebra(data, remaining)
    function add_brackets!(out, left, right)
        for a in left, b in right
            # Bound both the nested syntax and the distributive operator work.
            charge_time_series!(remaining, 4)
            for term in (a, b, a, b)
                charge_fer_formal!(remaining, term)
            end
            a_count = expansion_term_count(a, remaining[])
            b_count = expansion_term_count(b, div(remaining[], a_count))
            a_count <= div(div(remaining[], 2), b_count) ||
                throw(ArgumentError("the time evolution series exceeds max_terms"))
            charge_time_series!(remaining, 2 * a_count * b_count)
            push!(out, commutator(a, b))
        end
        return out
    end
    function add_scaled!(out, terms, weight)
        for term in terms
            charge_time_series!(remaining, 2)
            charge_fer_formal!(remaining, term)
            push!(out, basis_literal(weight) * term)
        end
        return out
    end
    function integrate(rate)
        charge_time_series!(remaining, 1)
        for term in rate
            charge_fer_formal!(remaining, term)
        end
        time = Symbolics.variable(gensym(data.name))
        integrand = ordered_sum(rate, data.generator.algebra)
        body = substitute_sum_scalars(integrand, Dict(data.time => time))
        held = BoundExpression(body, time, data.name, (data.t0, data.time), false)
        return CanonicalExpr[bound_expression(integral, held)]
    end
    return (; add_brackets!, add_scaled!, integrate)
end

function fer_exponentials(data, order, relations, remaining)
    factors = CanonicalExpr[]
    endpoint = Dict(data.time => data.t1)
    decomposition = recurrence_magnus_drive(data, relations, remaining)
    if decomposition === nothing
        drive = CanonicalExpr[data.generator]
        charge_fer_formal!(remaining, data.generator)
        algebra = formal_fer_algebra(data, remaining)
        assemble = terms -> map(term -> rebind_magnus_time(term, endpoint), terms)
    else
        (; drive, operators) = decomposition
        if length(drive) > 1 && allequal(values(drive))
            # One common scalar multiplier means one fixed operator direction.
            operators = [ordered_sum(operators[sort!(collect(keys(drive)))], data.generator.algebra)]
            drive = Dict(1 => first(values(drive)))
        end
        algebra = fixed_time_series_algebra(data, operators, relations, remaining)
        assemble = terms -> assemble_time_series_rate(terms, operators, endpoint)
    end
    foreach_fer_factor(drive, order; algebra...) do factor
        terms = CanonicalExpr[]
        for degree in sort!(collect(keys(factor)))
            append!(terms, assemble(factor[degree]))
        end
        exponent = ordered_sum(terms, data.generator.algebra)
        if isempty(factors) && !same_joint_endpoints(exponent, data.generator)
            exponent = ordered_sum((exponent, selected_zero(data.generator)), data.generator.algebra)
        end
        push!(factors, exp(exponent))
    end
    return factors
end

"""
    fer(U; order=2, relations=Relations(), max_terms=4096)

Return the Fer expansion of one held propagator as a product of
exponentials in Fer-factor order. The expansion retains degrees
through `order` in the Hamiltonian and keeps time integrals held.
Use `order=0` for the identity. A time-independent Hamiltonian gives
its exact exponential for positive orders. `max_terms` bounds the
symbolic construction.
"""
function fer(pulse::CanonicalExpr; order=2, relations=Relations(), max_terms=4096)
    pulse.method === propagator || throw(ArgumentError("Fer expansion requires one held propagator"))
    order isa Integer && !(order isa Bool) && 0 <= order <= typemax(Int) ||
        throw(ArgumentError("order must be a nonnegative machine-sized integer"))
    _, remaining = time_series_limits(0, max_terms)
    if iszero(order)
        check_time_series_identity((pulse,), relations)
        return propagator_identity(pulse, relations)
    end
    data = time_series_data(pulse, relations)
    data.generator === nothing && return propagator_identity(pulse, relations)
    if data.constant
        charge_time_series!(remaining, 1)
        return exp(data.generator)
    end
    if order == 1
        exponent = ordered_time_integral(only, data, 1, remaining)
        return exp(exponent)
    end
    _, word = ordered_weight_and_word(data.generator, relations)
    if !binding_occurs(data.time, word)
        exponent = ordered_time_integral(only, data, 1, remaining)
        return exp(exponent)
    end
    factors = fer_exponentials(data, Int(order), relations, remaining)
    isempty(factors) && return propagator_identity(pulse, relations)
    return checked_quantum_product(factors...)
end
