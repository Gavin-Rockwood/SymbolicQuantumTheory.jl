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
    return (; generator, time, name, t0, t1, width, constant)
end

time_series_sample(data, time) =
    substitute_sum_scalars(data.generator, Dict(data.time => time))

function ordered_time_integral(kernel, data, degree, remaining)
    charge_time_series!(remaining, degree)
    names = degree == 1 ? (data.name,) : ntuple(i -> Symbol(data.name, '_', i), degree)
    times = map(name -> Symbolics.variable(gensym(name)), names)
    factors = map(time -> time_series_sample(data, time), times)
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

function fixed_magnus_syntax(expr, time)
    isempty(canonical_expression_systems(expr)) && return !contains_held_binding(expr)
    if expr.method in ((+), (-), (*))
        return all(term -> fixed_magnus_syntax(term, time), expr.arguments)
    end
    return !contains_held_binding(expr) && !binding_occurs(time, expr)
end

function add_magnus_scalar!(terms, index, term)
    quantum_zero_syntax(term) && return
    if haskey(terms, index)
        previous = terms[index]
        if (term.method === (-) && only(term.arguments) === previous) ||
           (previous.method === (-) && only(previous.arguments) === term)
            delete!(terms, index)
        else
            terms[index] = previous + term
        end
    else
        terms[index] = term
    end
    return nothing
end

function recurrence_magnus_drive(data, relations, remaining)
    fixed_magnus_syntax(data.generator, data.time) || return nothing
    isempty(joint_domain_conditions(data.generator, relations)) || return nothing
    count = expansion_term_count(data.generator, remaining[])
    expanded = expand(data.generator, relations; max_terms=remaining[])
    summands = expanded.method === (+) ? expanded.arguments : (expanded,)
    drive = Dict{Int,CanonicalExpr}()
    operators = CanonicalExpr[]
    positions = Dict{OrderedQuantumWord,Int}()
    for term in summands
        weight, word = ordered_weight_and_word(term, relations)
        weight isa Number && !isempty(word) || return nothing
        operator = quantum_rebuild(*, word)
        binding_occurs(data.time, operator) && return nothing
        quantum_zero_syntax(operator) && continue
        index = get!(positions, OrderedQuantumWord(word)) do
            push!(operators, operator)
            return length(operators)
        end
        add_magnus_scalar!(drive, index, CanonicalExpr(basis_literal(weight)))
    end
    charge_time_series!(remaining, count)
    return (; drive, operators)
end

# A recurrence coefficient has the current time only in drive kernels and
# in the upper limit of each child integral. Its child's body is already
# scoped, so rebinding an interval need not copy the child states.
function rebind_magnus_time(expr, replacements)
    if expr.method === integral
        data = only(expr.arguments)
        lower, upper = data.domain
        new_upper = get(replacements, upper, upper)
        isequal(new_upper, upper) && return expr
        return bound_expression(integral, BoundExpression(data.body, data.index, data.name,
                                                          (lower, new_upper), data.reversed, data.source_index),
                                expr.algebra)
    elseif expr.method === identity
        return substitute_sum_scalars(expr, replacements)
    end
    children = map(child -> rebind_magnus_time(child, replacements), expr.arguments)
    return CanonicalExpr(expr.method, children, expr.algebra)
end

function magnus_bracket_lookup(operators, scope, relations, remaining)
    brackets = Dict{Tuple{Int,Int},Int}()
    systems = Tuple[canonical_expression_systems(operator) for operator in operators]
    word_counts = [expansion_term_count(operator, max(1, remaining[])) for operator in operators]
    context = SimplificationContext(scope, relations, remaining)
    declared_brackets = any(quantum_bindings(context.scope)) do algebra
        return !isempty(prepared_quantum_rules(algebra).commutators)
    end
    return function bracket_index(a, b)
        charge_time_series!(remaining, 1)
        a == b && return 0
        key = minmax(a, b)
        return get!(brackets, key) do
            i, j = key
            isdisjoint(systems[i], systems[j]) && return 0
            # Reserve the distributive work of this fixed operator before building it.
            word_counts[i] <= div(div(remaining[], 2), word_counts[j]) ||
                throw(ArgumentError("the time evolution series exceeds max_terms"))
            count = 2 * word_counts[i] * word_counts[j]
            bracket = commutator(operators[i], operators[j])
            if declared_brackets
                for candidate in (bracket, commutator(operators[j], operators[i]))
                    reduced = scheduled_algebra_rule(candidate, context, rules -> rules.commutators)
                    reduced === nothing || (quantum_zero_syntax(reduced) && return 0)
                end
            end
            charge_time_series!(remaining, count)
            push!(operators, bracket)
            push!(systems, canonical_expression_systems(bracket))
            push!(word_counts, count)
            return length(operators)
        end
    end
end

function fixed_time_series_algebra(data, operators, relations, remaining)
    bracket_index = magnus_bracket_lookup(operators, data.generator.algebra, relations, remaining)
    function add_brackets!(out, left, right)
        for (a, f) in left, (b, g) in right
            index = bracket_index(a, b)
            iszero(index) && continue
            term = unchecked_quantum_product(f, g)
            add_magnus_scalar!(out, index, a < b ? term : -term)
        end
        return out
    end
    function add_scaled!(out, terms, weight)
        for (index, term) in terms
            charge_time_series!(remaining, 1)
            scalar = isone(weight) ? term : unchecked_quantum_product(CanonicalExpr(basis_literal(weight)), term)
            add_magnus_scalar!(out, index, scalar)
        end
        return out
    end
    function integrate(rate)
        result = empty(rate)
        for (index, term) in rate
            charge_time_series!(remaining, 1)
            time = Symbolics.variable(gensym(data.name))
            body = rebind_magnus_time(term, Dict(data.time => time))
            held = BoundExpression(body, time, data.name, (data.t0, data.time), false)
            result[index] = bound_expression(integral, held)
        end
        return result
    end
    return (; add_brackets!, add_scaled!, integrate)
end

function assemble_time_series_rate(rate, operators, endpoint)
    return map(sort!(collect(keys(rate)))) do index
        coefficient = rebind_magnus_time(rate[index], endpoint)
        return coefficient * operators[index]
    end
end

function recurrence_magnus_coefficients(data, drive, operators, order, relations, remaining)
    algebra = fixed_time_series_algebra(data, operators, relations, remaining)
    moving = graded_magnus_recurrence(drive, order; algebra...)
    endpoint = Dict(data.time => data.t1)
    return map(eachindex(moving)) do index
        degree = moving[index]
        isempty(degree) && return nothing
        terms = assemble_time_series_rate(degree, operators, endpoint)
        result = ordered_sum(terms, data.generator.algebra)
        if index == 1 && !same_joint_endpoints(result, data.generator)
            return ordered_sum((result, selected_zero(data.generator)), data.generator.algebra)
        end
        return result
    end
end

function magnus_coefficients(pulse, order, relations, remaining, algorithm)
    data = time_series_data(pulse, relations)
    terms = Union{Nothing,CanonicalExpr}[nothing for _ in 1:order]
    data.generator === nothing && return terms
    if data.constant
        charge_time_series!(remaining, 1)
        terms[1] = data.generator
    else
        if algorithm === :recurrence || (algorithm === :auto && order >= 4)
            decomposition = recurrence_magnus_drive(data, relations, remaining)
            if decomposition !== nothing
                return recurrence_magnus_coefficients(data, decomposition.drive, decomposition.operators,
                                                    order, relations, remaining)
            elseif algorithm === :recurrence
                throw(ArgumentError("the graded Magnus recurrence requires a sum of scalar-weighted fixed operators"))
            end
        end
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
    magnus(U; order=2, generator=false, relations=Relations(), max_terms=4096, algorithm=:auto)

Exponentiate the Magnus generator through `order` in the Hamiltonian.
Time-dependent corrections remain ordered integrals of commutators. A
constant Hamiltonian gives its exact exponential for positive orders.
Products of propagators on the same support use the Baker–Campbell–Hausdorff
series through order three, preserving the written multiplication order.
Set `generator=true` to return the generator instead of its exponential.
`max_terms` bounds the construction of the generator. The default
`algorithm=:auto` uses the graded recurrence for order four and higher
when the Hamiltonian decomposes into fixed operators with scalar weights.
Select `algorithm=:ordered` for the ordered-simplex formula or
`algorithm=:recurrence` for the graded recurrence.
"""
function magnus(expr::CanonicalExpr; order=2, generator::Bool=false,
                relations=Relations(), max_terms=4096, algorithm=:auto)
    order, remaining = time_series_limits(order, max_terms)
    algorithm isa Symbol && algorithm in (:auto, :ordered, :recurrence) ||
        throw(ArgumentError("the Magnus algorithm must be :auto, :ordered or :recurrence"))
    pulses = time_series_pulses(expr)
    if order == 0
        check_time_series_identity(pulses, relations)
        return generator ? selected_zero(expr) : propagator_identity(first(pulses), relations)
    end
    length(pulses) > 1 && order > 3 &&
        throw(ArgumentError("Magnus expansions of propagator products support orders through three"))
    coefficients = magnus_coefficients(first(pulses), order, relations, remaining, algorithm)
    for pulse in Base.tail(pulses)
        next = magnus_coefficients(pulse, order, relations, remaining, algorithm)
        coefficients = compose_magnus_coefficients(coefficients, next, order, remaining)
    end
    exponent = foldl(add_frame_coefficient, coefficients; init=nothing)
    if exponent === nothing
        return generator ? selected_zero(expr) : propagator_identity(first(pulses), relations)
    end
    return generator ? exponent : exp(exponent)
end
