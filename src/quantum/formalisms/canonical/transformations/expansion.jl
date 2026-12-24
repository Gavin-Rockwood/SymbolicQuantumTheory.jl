import Symbolics: expand

function expansion_term_count(expr, limit)
    if expr.method === (+)
        total = 0
        for term in expr.arguments
            total += expansion_term_count(term, limit - total)
        end
        return total
    elseif expr.method === (*)
        total = 1
        for factor in expr.arguments
            total *= expansion_term_count(factor, div(limit, total))
        end
        return total
    elseif expr.method === (-)
        return expansion_term_count(only(expr.arguments), limit)
    end
    limit > 0 || throw(ArgumentError("the quantum expansion exceeds max_terms"))
    return 1
end

function expand_sum_branch(term, support, relations)
    endpoints = quantum_endpoint_data(term)
    result = term
    for boundary in support.inputs
        any(item -> isequal(item, boundary), endpoints.inputs) && continue
        result = expanded_quantum_product(result, ordered_identity(boundary, relations))
    end
    return result
end

function expanded_quantum_terms(expr, spectators, relations, product_factor=false)
    method = expr.method
    if method === (+)
        support = spectators && product_factor && requires_joint_path(expr) ? quantum_endpoint_data(expr) : nothing
        terms = CanonicalExpr[]
        for summand in expr.arguments
            for term in expanded_quantum_terms(summand, spectators, relations)
                push!(terms, support === nothing ? term : expand_sum_branch(term, support, relations))
            end
        end
        return terms
    elseif method === (*)
        branches = map(factor -> expanded_quantum_terms(factor, spectators, relations, true), expr.arguments)
        return foldl(branches) do left, right
            CanonicalExpr[expanded_quantum_product(a, b) for a in left for b in right]
        end
    elseif method === (-)
        return map(negate_expanded_quantum,
                   expanded_quantum_terms(only(expr.arguments), spectators, relations, product_factor))
    end
    return CanonicalExpr[expr]
end

negate_expanded_quantum(expr) = expr.method === (-) ? only(expr.arguments) : -expr

function expanded_quantum_product(left, right)
    left_negative, right_negative = left.method === (-), right.method === (-)
    a = left_negative ? only(left.arguments) : left
    b = right_negative ? only(right.arguments) : right
    # A partial distribution may omit a ket factor supplied later in the word.
    # expand validates the complete branches before returning them.
    product = flat_quantum(*, a, b)
    return left_negative == right_negative ? product : -product
end

"""
    expand(expr, [relations]; max_terms=4096, group_coefficients=false)

Distribute products over sums and differences in a canonical quantum
expression, preserving the written order of the factors. Throw `ArgumentError`
if the distributive expansion would exceed `max_terms` summands. Leave the
expression unchanged if the expansion would change its roles or pending
domain conditions. Set `group_coefficients=true` to apply
[`collect_like_coefficients`](@ref) to the expanded operator sum.
"""
function expand(expr::CanonicalExpr, relations::Relations=Relations();
                max_terms::Integer=4096, group_coefficients::Bool=false)
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    expansion_term_count(expr, max_terms)
    result = ordered_transformation(expr, relations, checked_expansion) do
        ordered_sum(expanded_quantum_terms(expr, false, relations), expr.algebra)
    end
    if result === expr && requires_joint_path(expr)
        result = ordered_transformation(expr, relations, checked_expansion) do
            ordered_sum(expanded_quantum_terms(expr, true, relations), expr.algebra)
        end
    end
    return group_coefficients ? collect_like_coefficients(result, relations) : result
end
