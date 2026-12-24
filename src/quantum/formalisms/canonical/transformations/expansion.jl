import Symbolics: expand

function expansion_term_count(expr, limit, found_product=nothing)
    if expr.method === (+)
        total = 0
        for term in expr.arguments
            total += expansion_term_count(term, limit - total, found_product)
        end
        return total
    elseif expr.method === (*)
        total = 1
        for factor in expr.arguments
            total *= expansion_term_count(factor, div(limit, total), found_product)
        end
        return total
    elseif expr.method === (-)
        return expansion_term_count(only(expr.arguments), limit, found_product)
    end
    limit > 0 || throw(ArgumentError("the quantum expansion exceeds max_terms"))
    if found_product !== nothing && !found_product[]
        found_product[] = contains_bound_product(expr)
    end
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

Materialize held products over finite domains in their written order, with
at most `max_terms` factor instances. Unknown domains and continuous
integrals stay held.
"""
function expand(expr::CanonicalExpr, relations::Relations=Relations();
                max_terms::Integer=4096, group_coefficients::Bool=false)
    if expr.method === prod
        max_terms >= 0 || throw(ArgumentError("max_terms must be nonnegative"))
        result = materialize_bound_product(expr, Ref(max_terms), relations)
        if result !== expr && quantum_role(result, relations) === :scalar
            reduced = result.method === (*) ?
                      quantum_product_coefficients(result, relations; preserve_guards=true) : result
            scalar = evaluate_joint_scalar_expression(reduced, relations)
            scalar isa ScalarValue && return reduce_exact_scalar(scalar, relations)
        end
        return group_coefficients ? collect_like_coefficients(result, relations) : result
    end
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    found_product = Ref(false)
    expansion_term_count(expr, max_terms, found_product)
    if found_product[]
        materialized = materialize_bound_products(expr, Ref(max_terms), relations)
        if materialized !== expr
            expansion_term_count(materialized, max_terms)
            same_joint_endpoints(expr, materialized) ||
                throw(DimensionMismatch("expanding a held product changes the expression's endpoints"))
            expr = materialized
        end
    end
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
