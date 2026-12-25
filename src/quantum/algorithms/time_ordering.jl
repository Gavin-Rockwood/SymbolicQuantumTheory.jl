# Visit the words in the ordered-simplex Magnus formula. Applying the
# right-nested commutator projection divides each word coefficient by its degree.
function foreach_magnus_word(consume, degree)
    word = Vector{Int}(undef, degree)
    used = falses(degree)
    function visit(position, descents)
        if position > degree
            denominator = degree^2 * binomial(degree - 1, descents)
            weight = (isodd(descents) ? -1 : 1) // denominator
            consume(word, weight)
            return
        end
        for i in 1:degree
            used[i] && continue
            word[position] = i
            used[i] = true
            visit(position + 1, descents + (position > 1 && word[position - 1] > i))
            used[i] = false
        end
    end
    visit(1, 0)
    return nothing
end

function magnus_word_work(degree)
    degree <= 3 && return 0
    return degree * factorial(big(degree))
end

function magnus_bernoulli_weights(order)
    bernoulli = Rational{BigInt}[1]
    for degree in 1:(order - 1)
        value = sum(binomial(big(degree + 1), j) * bernoulli[j + 1]
                    for j in 0:(degree - 1); init=0)
        push!(bernoulli, -value / (degree + 1))
    end
    return map(eachindex(bernoulli)) do index
        bernoulli[index] / factorial(big(index - 1))
    end
end

# adjoints[n, k + 1] is the degree-n part of (ad Ω)^k G. It only
# depends on Ω_j with j < n and adjoints already found at smaller degree.
function graded_magnus_recurrence(drive::T, order; add_brackets!, add_scaled!, integrate) where {T}
    weights = magnus_bernoulli_weights(order)
    last_depth = findlast(!iszero, weights) - 1
    adjoints = Matrix{T}(undef, order, last_depth + 1)
    coefficients = Vector{T}(undef, order)
    for degree in 1:order
        adjoints[degree, 1] = degree == 1 ? drive : empty(drive)
        rate = empty(drive)
        degree == 1 && add_scaled!(rate, drive, first(weights))
        for depth in 1:min(degree - 1, last_depth)
            term = empty(drive)
            for j in 1:(degree - depth)
                add_brackets!(term, coefficients[j], adjoints[degree - j, depth])
            end
            adjoints[degree, depth + 1] = term
            weight = weights[depth + 1]
            iszero(weight) || add_scaled!(rate, term, weight)
        end
        coefficients[degree] = integrate(rate)
    end
    return coefficients
end

function fer_graded_bracket(left, right, order, add_brackets!)
    out = empty(left)
    for (degree, a) in left, (other, b) in right
        other <= order - degree || continue
        combined = degree + other
        terms = get!(() -> empty(a), out, combined)
        add_brackets!(terms, a, b)
        isempty(terms) && delete!(out, combined)
    end
    return out
end

# All work is graded by the number of drive factors. The lowest possible
# degree at least doubles after each exponential is removed.
function foreach_fer_factor(emit, drive, order; add_brackets!, add_scaled!, integrate)
    isempty(drive) && return nothing
    rate = Dict(1 => drive)
    while !isempty(rate)
        factor = empty(rate)
        for (degree, terms) in rate
            integrated = integrate(terms)
            isempty(integrated) || (factor[degree] = integrated)
        end
        isempty(factor) && break
        emit(factor)

        next = empty(rate)
        bracket = rate
        depth = 0
        denominator = big(1)
        while !isempty(bracket)
            bracket = fer_graded_bracket(factor, bracket, order, add_brackets!)
            isempty(bracket) && break
            depth += 1
            denominator *= depth + 1
            weight = (isodd(depth) ? -depth : depth) // denominator
            for (degree, terms) in bracket
                coefficient = get!(() -> empty(terms), next, degree)
                add_scaled!(coefficient, terms, weight)
                isempty(coefficient) && delete!(next, degree)
            end
        end
        rate = next
    end
    return nothing
end
