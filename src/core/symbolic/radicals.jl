# Keep a combined power intact even when Symbolics' arithmetic constructor
# would eagerly split a product radicand back into its factors.
function held_rational_power(base, exponent)
    isone(base) && return 1
    return Symbolics.Num(SymbolicUtils.term(^, scalar_raw(base), exponent; type=Real))
end

function combined_rational_power(base, exponent, relations)
    power = simplify_positive_power_identity(held_rational_power(base, exponent), relations)
    parts = scalar_power_parts(scalar_raw(power))
    parts === nothing && return power, true
    radicand = scalar_raw(first(parts))
    if isequal(last(parts), 1 // 2)
        return sqrt(Symbolics.wrap(radicand)), true
    end
    stable = radicand isa SymbolicUtils.BasicSymbolic &&
             (SymbolicUtils.issym(radicand) || scalar_call_is(radicand, /))
    return power, stable
end

# Stock scalar simplification may split a compact product radicand again.
function has_compact_product_power(value, relations)
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw) || return false
    power = collectible_power_factor(raw, relations)
    power !== nothing && scalar_call_is(scalar_raw(first(power)), *) && return true
    SymbolicUtils.operation(raw) in (+, -, *, /) || return false
    return any(argument -> has_compact_product_power(argument, relations), SymbolicUtils.arguments(raw))
end

function held_rational_product(factors)
    factors = filter(!isone, factors)
    isempty(factors) && return 1
    length(factors) == 1 && return only(factors)
    return Symbolics.Num(SymbolicUtils.term(*, map(scalar_raw, factors)...; type=Real))
end

function held_rational_fraction(above, below)
    numerator, denominator = held_rational_product(above), held_rational_product(below)
    isone(denominator) && return numerator
    return Symbolics.Num(SymbolicUtils.term(/, scalar_raw(numerator), scalar_raw(denominator); type=Real))
end

function collectible_power_factor(value, relations)
    raw = scalar_raw(value)
    scalar_call_is(raw, ^) || return nothing
    base, power = SymbolicUtils.arguments(raw)
    exponent = scalar_raw(power)
    (exponent isa Rational && denominator(exponent) > 1 ||
     exponent isa SymbolicUtils.BasicSymbolic && SymbolicUtils.issym(exponent) &&
         scalar_real_power_exponent(exponent)) || return nothing
    positive_scalar_power_base(base, relations) || return nothing
    return Symbolics.wrap(base), exponent
end

function split_rational_power_product!(above, below, value)
    raw = scalar_raw(value)
    if scalar_call_is(raw, *)
        for factor in SymbolicUtils.arguments(raw)
            split_rational_power_product!(above, below, factor)
        end
    elseif scalar_call_is(raw, /)
        numerator, denominator = SymbolicUtils.arguments(raw)
        split_rational_power_product!(above, below, numerator)
        split_rational_power_product!(below, above, denominator)
    else
        push!(above, Symbolics.wrap(raw))
    end
    return nothing
end

rational_power_product(values) = foldl(*, values; init=1)

function rational_power_fraction(above, below)
    numerator, denominator = rational_power_product(above), rational_power_product(below)
    isone(denominator) && return numerator
    if numerator isa Union{Integer,Rational} && denominator isa Union{Integer,Rational}
        return numerator // denominator
    end
    return numerator / denominator
end

function rational_product_weight(factors)
    weight = big(1) // 1
    remaining = Any[]
    for factor in factors
        literal = scalar_raw(factor)
        if literal isa Union{Integer,Rational}
            weight *= literal
        else
            push!(remaining, factor)
        end
    end
    return weight, remaining
end

function collect_rational_power_product(value, relations)
    numerator_factors, denominator_factors = Any[], Any[]
    split_rational_power_product!(numerator_factors, denominator_factors, value)
    groups = Dict{Any,Tuple{Vector{Any},Vector{Any}}}()
    above, below = Any[], Any[]
    for (factors, remaining, in_denominator) in ((numerator_factors, above, false), (denominator_factors, below, true))
        for factor in factors
            power = collectible_power_factor(factor, relations)
            if power === nothing
                push!(remaining, factor)
                continue
            end
            base, exponent = power
            negative = exponent isa Rational && exponent < 0
            key = exponent isa Rational ? abs(big(exponent)) : exponent
            group = get!(() -> (Any[], Any[]), groups, key)
            push!(group[xor(in_denominator, negative) ? 2 : 1], base)
        end
    end
    any(group -> sum(length, group) > 1, values(groups)) || return value
    if (any(!isone, above) || any(!isone, below)) && has_compact_product_power(value, relations)
        return value
    end

    top, above = rational_product_weight(above)
    bottom, below = rational_product_weight(below)
    weight = reduce_exact_scalar(top // bottom)
    abs(weight) == 1 && (weight = Int(weight))
    top = rational_power_product((weight, above...))
    top = Symbolics.simplify(top; expand=true, simplify_fractions=false)
    bottom = rational_power_product(below)
    above, below = Any[top], Any[bottom]
    stable = true
    for (exponent, (bases_above, bases_below)) in groups
        if isempty(bases_above)
            root, safe = combined_rational_power(rational_power_product(bases_below), exponent, relations)
            push!(below, root)
        else
            root, safe = combined_rational_power(rational_power_fraction(bases_above, bases_below), exponent, relations)
            push!(above, root)
        end
        stable &= safe
    end
    return stable ? rational_power_fraction(above, below) : held_rational_fraction(above, below)
end

function collect_positive_rational_powers(value::Symbolics.Num, relations)
    value = simplify_positive_power_identity(value, relations)
    raw = scalar_raw(value)
    if scalar_call_is(raw, +)
        terms = SymbolicUtils.arguments(raw)
        reduced = map(term -> collect_positive_rational_powers(Symbolics.Num(term), relations), terms)
        all((isequal(scalar_raw(a), b) for (a, b) in zip(reduced, terms))) && return value
        return sum(reduced)
    elseif scalar_call_is(raw, *) || scalar_call_is(raw, /)
        normalized = normalize_positive_monomial_powers(value, relations)
        isequal(normalized, value) || return normalized
        return collect_rational_power_product(value, relations)
    end
    return value
end

collect_positive_rational_powers(value, relations) = value

const MonomialExponent = Rational{BigInt}

# A monomial consists only of exact positive numbers and explicitly positive
# symbols, multiplied, divided or raised to exact powers. Other factors stay
# outside the rewrite.
function positive_monomial!(symbols, numbers, raw, degree, relations)
    raw = scalar_raw(raw)
    if raw isa Union{Integer,Rational}
        raw > 0 || return false
        push!(numbers, (raw, degree))
    elseif raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.issym(raw)
        positive_scalar_power_base(raw, relations) || return false
        symbols[raw] = get(symbols, raw, 0) + degree
    elseif scalar_call_is(raw, *)
        return all(factor -> positive_monomial!(symbols, numbers, factor, degree, relations),
                   SymbolicUtils.arguments(raw))
    elseif scalar_call_is(raw, /)
        a, b = SymbolicUtils.arguments(raw)
        return positive_monomial!(symbols, numbers, a, degree, relations) &&
               positive_monomial!(symbols, numbers, b, -degree, relations)
    elseif scalar_call_is(raw, ^)
        base, power = SymbolicUtils.arguments(raw)
        exponent = scalar_raw(power)
        exponent isa Union{Integer,Rational} || return false
        return positive_monomial!(symbols, numbers, base, degree * big(exponent), relations)
    else
        return false
    end
    return true
end

function fractional_ratio_factor(value, relations)
    power = collectible_power_factor(value, relations)
    power === nothing && return false
    base, exponent = power
    return exponent isa Rational && abs(exponent) != 1 // 2 && scalar_call_is(scalar_raw(base), /)
end

function monomial_sum_content(value)
    raw = scalar_raw(value)
    scalar_call_is(raw, +) || return (1, value)
    terms = SymbolicUtils.arguments(raw)
    parts = map(terms) do term
        factors = scalar_call_is(term, *) ? SymbolicUtils.arguments(term) : (term,)
        return rational_product_weight(Symbolics.wrap.(factors))
    end
    content = foldl(gcd, (first(part) for part in parts))
    all(part -> first(part) < 0, parts) && (content = -content)
    (iszero(content) || isone(content)) && return 1, value
    reduced = sum(parts) do (weight, factors)
        rational_power_product((reduce_exact_scalar(weight / content), factors...))
    end
    return content, reduced
end

# Expose a directly written common numerator factor only when it cancels
# some of a certified fractional-ratio exponent. No expansion is needed.
function positive_ratio_sum_content(value, ratio_symbols, other_symbols)
    raw = scalar_raw(value)
    scalar_call_is(raw, +) || return value
    terms = SymbolicUtils.arguments(raw)
    term_factors(term) = scalar_call_is(term, *) ? SymbolicUtils.arguments(term) : (term,)
    common = Set(factor for factor in term_factors(first(terms))
                 if get(ratio_symbols, factor, 0) < 0)
    for term in Iterators.drop(terms, 1)
        isempty(common) && return value
        intersect!(common, term_factors(term))
    end
    isempty(common) && return value
    for factor in common
        other_symbols[factor] = get(other_symbols, factor, 0) + 1
    end
    return sum(terms) do term
        rational_power_product(Symbolics.wrap(factor) for factor in term_factors(term) if !(factor in common))
    end
end

function positive_numeric_monomial(numbers)
    degree = big(1)
    for (_, exponent) in numbers
        degree = lcm(degree, denominator(exponent))
        degree <= 64 || return nothing
    end
    radicand = big(1) // 1
    for (base, exponent) in numbers
        power = numerator(exponent) * div(degree, denominator(exponent))
        abs(power) <= 256 || return nothing
        radicand *= (big(base) // 1)^Int(power)
    end
    isone(radicand) && return 1
    while iseven(degree)
        a, b = isqrt(numerator(radicand)), isqrt(denominator(radicand))
        a*a == numerator(radicand) && b*b == denominator(radicand) || break
        radicand, degree = a // b, div(degree, 2)
    end
    isone(degree) && return reduce_exact_scalar(radicand)
    degree == 2 && return exact_scalar_call(sqrt, reduce_exact_scalar(radicand))
    # Later Symbolics arithmetic can approximate higher roots of literals.
    return nothing
end

function rebuild_positive_monomial!(above, below, symbols)
    groups = Dict{MonomialExponent,Vector{Symbolics.Num}}()
    for (symbol, exponent) in symbols
        iszero(exponent) && continue
        push!(get!(() -> Symbolics.Num[], groups, exponent), Symbolics.Num(symbol))
    end
    stable = true
    for (exponent, bases) in groups
        base, power = rational_power_product(bases), abs(exponent)
        factor = if isone(power)
            base
        elseif denominator(power) == 1 && numerator(power) <= typemax(Int)
            base^Int(numerator(power))
        elseif power == 1 // 2
            sqrt(base)
        else
            stable &= length(bases) == 1
            held_rational_power(base, power)
        end
        push!(exponent > 0 ? above : below, factor)
    end
    return stable
end

function normalize_positive_monomial_powers(value, relations)
    numerator, denominator = Any[], Any[]
    split_rational_power_product!(numerator, denominator, value)
    ratios = factor -> fractional_ratio_factor(factor, relations)
    has_ratio = any(ratios, numerator) || any(ratios, denominator)
    has_ratio || return value
    # Bare matching ratio powers keep the existing common-base form.
    any(factor -> !isone(factor) && !ratios(factor), numerator) ||
        any(factor -> !isone(factor) && !ratios(factor), denominator) || return value

    ratio_symbols = Dict{SymbolicUtils.BasicSymbolic,MonomialExponent}()
    other_symbols = empty(ratio_symbols)
    numbers = Tuple{Real,MonomialExponent}[]
    above, below = Any[], Any[]
    sign = 1
    additive_content = false
    for (factors, outside, degree) in ((numerator, above, 1), (denominator, below, -1))
        for factor in factors
            raw = scalar_raw(factor)
            if raw isa Union{Integer,Rational} && raw < 0
                sign = -sign
                factor = abs(big(raw))
            end
            content, factor = monomial_sum_content(factor)
            additive_content |= degree == 1 && abs(content) > 1
            content < 0 && (sign = -sign)
            isone(abs(content)) || push!(numbers, (abs(content), degree))
            local_symbols = empty(ratio_symbols)
            local_numbers = empty(numbers)
            if positive_monomial!(local_symbols, local_numbers, factor, degree, relations)
                symbols = ratios(factor) ? ratio_symbols : other_symbols
                mergewith!(+, symbols, local_symbols)
                append!(numbers, local_numbers)
            else
                push!(outside, factor)
            end
        end
    end
    isempty(ratio_symbols) && return value
    for index in eachindex(above)
        above[index] = positive_ratio_sum_content(above[index], ratio_symbols, other_symbols)
    end
    cancellation = any(ratio_symbols) do (atom, exponent)
        exponent * get(other_symbols, atom, 0) < 0
    end
    cancellation || additive_content || return value
    scale = positive_numeric_monomial(numbers)
    scale === nothing && return value
    pushfirst!(above, scale)
    stable = rebuild_positive_monomial!(above, below, mergewith!(+, other_symbols, ratio_symbols))
    result = stable ? rational_power_fraction(above, below) : held_rational_fraction(above, below)
    return sign < 0 ? -result : result
end
