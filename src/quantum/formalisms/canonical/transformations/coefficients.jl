function scalar_weight_syntax(expr)
    expr.method === identity && return only(expr.arguments) isa ScalarValue
    return expr.method in ((+), (-), (*), adjoint) && all(scalar_weight_syntax, expr.arguments)
end

function ordered_weight!(word, weight, expr, relations)
    if scalar_weight_syntax(expr)
        number = quantum_scalar_value(expr, relations)
        is_scalar_unit(weight) && return number
        return multiply_quantum_scalars(weight, number, relations)
    elseif expr.method === (-)
        negative = negate_quantum_scalar(weight, relations)
        return ordered_weight!(word, negative, only(expr.arguments), relations)
    elseif expr.method === (*)
        return foldl(expr.arguments; init=weight) do coefficient, factor
            ordered_weight!(word, coefficient, factor, relations)
        end
    end
    push!(word, expr)
    return weight
end

function ordered_weight_and_word(term, relations)
    word = CanonicalExpr[]
    return ordered_weight!(word, 1, term, relations), word
end

function weighted_quantum_word(weight, word)
    isempty(word) && return CanonicalExpr(weight)
    value = quantum_rebuild(*, word)
    is_scalar_unit(weight) && return value
    return isequal(weight, -1) ? -value : weight * value
end

function typed_ordered_zero(word, relations)
    isempty(word) && return CanonicalExpr(0)
    value = quantum_rebuild(*, word)
    if formal_operator_endomorphism(value, value.algebra, relations)
        return operator_function_zero(quantum_endpoint_data(value).inputs, value.algebra)
    end
    return requires_joint_path(value) ? 0 * value : typed_quantum_rhs(value, 0, relations)
end

struct OrderedQuantumWord
    factors::Vector{CanonicalExpr}
end

function Base.isequal(left::OrderedQuantumWord, right::OrderedQuantumWord)
    a, b = left.factors, right.factors
    return length(a) == length(b) && all(same_quantum_rule_form(x, y) for (x, y) in zip(a, b))
end

Base.hash(word::OrderedQuantumWord, seed::UInt) =
    foldr(joint_reduction_hash, word.factors; init=hash(length(word.factors), seed))

"""
    collect_coefficients(expr, [relations])

Collect scalar weights of repeated ordered words in a canonical quantum sum.
Word factors and the first occurrence of each word retain their written order.
"""
function collect_coefficients(expr::CanonicalExpr, relations::Relations=Relations())
    expr.method === (+) || return expr
    return ordered_transformation(expr, relations, checked_collection) do
        words = Vector{CanonicalExpr}[]
        weights = ScalarValue[]
        positions = Dict{OrderedQuantumWord,Int}()
        for term in expr.arguments
            weight, word = ordered_weight_and_word(term, relations)
            index = get!(positions, OrderedQuantumWord(word), length(words) + 1)
            if index > length(words)
                push!(words, word)
                push!(weights, weight)
            else
                weights[index] = add_quantum_scalars(weights[index], weight, relations)
            end
        end
        reduced_weights = map(weight -> reduce_exact_scalar(weight, relations), weights)
        length(words) == length(expr.arguments) && isequal(weights, reduced_weights) && return nothing
        terms = CanonicalExpr[]
        zeros = CanonicalExpr[]
        for (weight, word) in zip(reduced_weights, words)
            if is_additive_zero(weight)
                push!(zeros, typed_ordered_zero(word, relations))
            else
                push!(terms, weighted_quantum_word(weight, word))
            end
        end
        if !isempty(terms)
            candidate = ordered_sum(terms, expr.algebra)
            same_joint_endpoints(expr, candidate) && return candidate
        end
        return ordered_sum((terms..., zeros...), expr.algebra)
    end
end

"""
    collect_like_coefficients(expr, [relations])

Factor identical scalar weights, up to sign, from top-level words.
The first occurrence determines each group's position and overall sign.
For example, `g*A + h*C - g*B` becomes `g*(A - B) + h*C`. Leave scalar
summands, zero and unit weights, and the order of each product unchanged.
Use [`collect_coefficients`](@ref) first to combine repeated words.
"""
function collect_like_coefficients(expr::CanonicalExpr, relations::Relations=Relations())
    expr.method === (+) || return expr
    return ordered_transformation(expr, relations, checked_collection) do
        words = Vector{CanonicalExpr}[]
        groups = Dict{Number,Vector{Int}}()
        for (index, term) in pairs(expr.arguments)
            weight, word = ordered_weight_and_word(term, relations)
            push!(words, word)
            isempty(word) && continue
            weight isa Number || continue
            (iszero(weight) || isone(weight) || isequal(weight, -1)) && continue
            is_concrete_scalar(weight) && !isfinite(weight) && continue
            any(quantum_zero_syntax, word) && continue
            # A negative index marks the opposite sign without changing the
            # stored weight or expanding a symbolic scalar.
            if haskey(groups, weight)
                push!(groups[weight], index)
            elseif !(weight isa Unsigned) && haskey(groups, -weight)
                push!(groups[-weight], -index)
            else
                groups[weight] = [index]
            end
        end
        keep = trues(length(words))
        result = collect(CanonicalExpr, expr.arguments)
        for (weight, indices) in groups
            length(indices) > 1 || continue
            first_index = first(indices)
            bodies = map(indices) do i
                body = quantum_rebuild(*, words[abs(i)])
                return i < 0 ? -body : body
            end
            result[first_index] = weight * ordered_sum(bodies, expr.algebra)
            for i in Iterators.drop(indices, 1)
                keep[abs(i)] = false
            end
        end
        return all(keep) ? nothing : ordered_sum(result[keep], expr.algebra)
    end
end

function common_ordered_factors(words, from_left)
    reference = first(words)
    count = 0
    for offset in 1:minimum(length, words)
        factor = from_left ? reference[offset] : reference[end - offset + 1]
        all(words) do word
            other = from_left ? word[offset] : word[end - offset + 1]
            return same_quantum_rule_form(factor, other)
        end || break
        count = offset
    end
    return count
end

function ordered_remainder_identity(terms, relations)
    paths = sum_quantum_paths(terms)
    all(path -> isequal(path.input, path.output), paths) || return nothing
    isempty(paths) && return CanonicalExpr(1)
    return foldl(*, (ordered_identity(path.input, relations) for path in paths))
end

function factor_quantum_sum(expr, from_left, relations)
    expr.method === (+) || return expr
    return ordered_transformation(expr, relations) do
        terms = map(term -> ordered_weight_and_word(term, relations), expr.arguments)
        weights, words = first.(terms), last.(terms)
        count = common_ordered_factors(words, from_left)
        count > 0 || return nothing
        reference = first(words)
        common = quantum_rebuild(*, from_left ? reference[1:count] : reference[end-count+1:end])
        remainders = map(word -> from_left ? word[count+1:end] : word[1:end-count], words)
        empty_remainders = map(isempty, remainders)
        if any(empty_remainders) && !all(empty_remainders)
            others = map(word -> quantum_rebuild(*, word), filter(!isempty, remainders))
            neutral = ordered_remainder_identity(others, relations)
            neutral === nothing && return nothing
            remainders = map(word -> isempty(word) ? [neutral] : word, remainders)
        end
        sum = foldl(+, map(weighted_quantum_word, weights, remainders))
        return from_left ? common * sum : sum * common
    end
end

"""Factor the common leftmost word of a canonical quantum sum."""
factor_left(expr::CanonicalExpr, relations::Relations=Relations()) = factor_quantum_sum(expr, true, relations)

"""Factor the common rightmost word of a canonical quantum sum."""
factor_right(expr::CanonicalExpr, relations::Relations=Relations()) = factor_quantum_sum(expr, false, relations)
