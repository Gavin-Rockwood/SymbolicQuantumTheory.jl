# Terms represent θ^degree exp(-im * mode*θ), where θ is the angle
# advanced since the origin. The conversion from time to angle contributes
# one common factor of (2π)^-1 per Magnus degree, added after integration.
const FloquetPolynomial = Dict{Tuple{Int,Int},Number}

function add_floquet_coefficient!(polynomial, key, coefficient)
    iszero(coefficient) && return
    combined = get(polynomial, key, 0) + coefficient
    if iszero(combined)
        delete!(polynomial, key)
    else
        polynomial[key] = combined
    end
    return nothing
end

function floquet_rate(modes, scale, origin_fraction, relations, remaining)
    operators = CanonicalExpr[]
    positions = Dict{OrderedQuantumWord,Int}()
    drive = Dict{Int,FloquetPolynomial}()
    for mode in sort!(collect(keys(modes)))
        expression = modes[mode]
        phase = floquet_phase(mode, origin_fraction)
        count = expansion_term_count(expression, max(1, remaining[]))
        charge_time_series!(remaining, count)
        expanded = expand(expression, relations; max_terms=count)
        for term in (expanded.method === (+) ? expanded.arguments : (expanded,))
            quantum_zero_syntax(term) && continue
            weight, word = ordered_weight_and_word(term, relations)
            weight isa Number && !isempty(word) ||
                throw(ArgumentError("Floquet modes require scalar-weighted fixed operator words"))
            position = get!(positions, OrderedQuantumWord(word)) do
                push!(operators, quantum_rebuild(*, word))
                return length(operators)
            end
            polynomial = get!(FloquetPolynomial, drive, position)
            add_floquet_coefficient!(polynomial, (0, mode), scale * phase * weight)
        end
    end
    filter!(entry -> !isempty(last(entry)), drive)
    return drive, operators
end

function floquet_phase(mode, fraction)
    (iszero(mode) || iszero(fraction)) && return 1
    angle = basis_literal(2 * abs(big(mode))) * fraction
    raw = scalar_raw(angle)
    if raw isa Union{Integer,Rational}
        quarter = 2 * basis_widen(raw)
        if isinteger(quarter)
            return (1, im, -1, -im)[Int(mod(-sign(mode) * quarter, 4)) + 1]
        end
        angle = Symbolics.Num(raw)
    end
    return cospi(angle) - sign(mode) * im * sinpi(angle)
end

function floquet_primitive!(out, polynomial, inverse_modes, remaining)
    for ((degree, mode), value) in polynomial
        if iszero(mode)
            charge_time_series!(remaining, 1)
            add_floquet_coefficient!(out, (degree + 1, 0), value * (1 // (degree + 1)))
            continue
        end
        inverse = get!(inverse_modes, mode) do
            return im * basis_literal(1 // big(mode))
        end
        coefficient = value * inverse
        for p in degree:-1:1
            charge_time_series!(remaining, 1)
            add_floquet_coefficient!(out, (p, mode), coefficient)
            coefficient = -p * coefficient * inverse
        end
        charge_time_series!(remaining, 2)
        add_floquet_coefficient!(out, (0, mode), coefficient)
        # Subtract the primitive's evaluation at the initial point x = 0.
        add_floquet_coefficient!(out, (0, 0), -coefficient)
    end
    return out
end

function floquet_scaled_operator(operator, factors...)
    scalars = map(value -> CanonicalExpr(basis_literal(value)), filter(!is_scalar_unit, factors))
    return unchecked_quantum_product(scalars..., operator)
end

function floquet_series_values(moving, operators, H, fraction, remaining)
    cycle_terms = CanonicalExpr[]
    partial_terms = CanonicalExpr[]
    phases = Dict{Int,Number}(0 => 1)
    turn = 2 * Symbolics.Num(π)
    powers = Dict{Int,Number}(0 => 1)
    for (order, degree) in pairs(moving), (position, polynomial) in sort!(collect(degree); by=first)
        cycle_coefficients = Dict{Int,Number}()
        partial_coefficients = Dict{Int,Number}()
        for ((power, mode), value) in polynomial
            charge_time_series!(remaining, 1)
            cycle_coefficients[power] = get(cycle_coefficients, power, 0) + value
            phase = get!(() -> floquet_phase(mode, fraction), phases, mode)
            partial_coefficients[power] = get(partial_coefficients, power, 0) + value * phase
        end
        operator = operators[position]
        for (power, value) in cycle_coefficients
            exponent = power - order
            factor = get!(() -> turn^exponent, powers, exponent)
            # At first order only the zero mode contributes to the cycle.
            if !iszero(value) && !(order == 1 && iszero(power))
                push!(cycle_terms, floquet_scaled_operator(operator, value, factor))
            end
            partial_value = partial_coefficients[power]
            if !iszero(partial_value)
                # Keep angle conversion outside the amplitude polynomial.
                push!(partial_terms, floquet_scaled_operator(operator, partial_value, factor, fraction^power))
            end
        end
    end
    return map((cycle_terms, partial_terms)) do terms
        isempty(terms) && return selected_zero(H)
        result = ordered_sum(terms, H.algebra)
        return same_joint_endpoints(result, H) ? result : ordered_sum((result, selected_zero(H)), H.algebra)
    end
end

function floquet_generators(modes, H, period, origin, hbar, order, relations, max_terms)
    remaining = Ref(Int(max_terms))
    period_inverse = floquet_reciprocal(period, relations)
    hbar_inverse = floquet_reciprocal(hbar, relations)
    elapsed = Symbolics.variable(gensym(:floquet_elapsed))
    origin_fraction = origin * period_inverse
    drive, operators = floquet_rate(modes, -im * period * hbar_inverse,
                                    origin_fraction, relations, remaining)
    bracket_index = magnus_bracket_lookup(operators, H.algebra, relations, remaining)
    inverse_modes = Dict{Int,Number}()
    function add_brackets!(out, left, right)
        for (a, f) in left, (b, g) in right
            position = bracket_index(a, b)
            iszero(position) && continue
            result = get!(FloquetPolynomial, out, position)
            sign = a < b ? 1 : -1
            for ((p, k), value) in f, ((q, l), weight) in g
                charge_time_series!(remaining, 1)
                key = (p + q, Base.checked_add(k, l))
                coefficient = sign * value * weight
                # Reduce each amplitude product before it enters another
                # bracket. The exact scalar reducer bounds its expansion.
                amplitude = reduce_exact_scalar(coefficient)
                add_floquet_coefficient!(result, key, amplitude)
            end
        end
        filter!(entry -> !isempty(last(entry)), out)
        return out
    end
    function add_scaled!(out, rate, weight)
        scalar = basis_literal(weight)
        for (position, polynomial) in rate
            result = get!(FloquetPolynomial, out, position)
            for (key, value) in polynomial
                charge_time_series!(remaining, 1)
                add_floquet_coefficient!(result, key, scalar * value)
            end
        end
        filter!(entry -> !isempty(last(entry)), out)
        return out
    end
    function integrate(rate)
        result = empty(rate)
        for (position, polynomial) in rate
            primitive = floquet_primitive!(FloquetPolynomial(), polynomial, inverse_modes, remaining)
            isempty(primitive) || (result[position] = primitive)
        end
        return result
    end
    moving = graded_magnus_recurrence(drive, order; add_brackets!, add_scaled!, integrate)
    cycle, partial = floquet_series_values(moving, operators, H, elapsed * period_inverse, remaining)
    return (; cycle, partial, elapsed)
end
