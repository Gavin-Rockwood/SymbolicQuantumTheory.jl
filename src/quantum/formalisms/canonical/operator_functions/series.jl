is_taylor_operator_function(method) = method in (cos, exp, sin)
is_operator_function(method) = method === (^) || is_taylor_operator_function(method)
operator_function_operand(expr::CanonicalExpr) = first(expr.arguments)

function operator_function_boundaries(argument::CanonicalExpr)
    endpoints = quantum_endpoint_data(argument)
    !isempty(endpoints.inputs) && same_joint_boundaries(endpoints.inputs, endpoints.outputs) ||
        throw(ArgumentError("operator functions require an endomorphism"))
    return endpoints.inputs
end

function operator_function_node(f, argument::CanonicalExpr)
    operator_function_boundaries(argument)
    return CanonicalExpr(f, (argument,), argument.algebra)
end

function operator_function_identity(boundaries::Tuple, scope)
    identities = map(boundary -> ordered_identity(boundary, Relations()), boundaries)
    return retain_joint_scope(unchecked_quantum_product(identities...), scope)
end

operator_function_identity(argument::CanonicalExpr) =
    operator_function_identity(operator_function_boundaries(argument), argument.algebra)

function operator_function_zero(boundaries, scope)
    first_boundary = first(boundaries)
    space = canonical_operator_space(first_boundary.space, first_boundary.pairing)
    first_zero = CanonicalExpr(canonical_zero(space))
    identity_factors = map(boundary -> ordered_identity(boundary, Relations()), Base.tail(boundaries))
    return retain_joint_scope(unchecked_quantum_product(first_zero, identity_factors...), scope)
end

function operator_taylor_weight(sign, degree)
    degree <= 20 && return sign // factorial(degree)
    return sign // factorial(Int128(degree))
end

operator_series_budget_error() = throw(ArgumentError("the operator series exceeds max_terms"))

function operator_series_size(expr::CanonicalExpr, remaining)
    remaining[] > 0 || operator_series_budget_error()
    remaining[] -= 1
    expr.method === identity && return nothing
    for child in expr.arguments
        child isa CanonicalExpr && operator_series_size(child, remaining)
    end
    return nothing
end

function operator_series_expansion(expr, order, max_terms)
    argument = only(expr.arguments)
    full_quantum_operator_domain(argument) ||
        throw(ArgumentError("power_series requires a full operator domain"))
    boundaries = operator_function_boundaries(argument)
    degrees = operator_taylor_degrees(expr.method, order)
    if isempty(degrees)
        length(boundaries) <= max_terms || operator_series_budget_error()
        return operator_function_zero(boundaries, expr.algebra)
    end
    remaining = max_terms
    if first(degrees) == 0
        remaining -= length(boundaries)
        remaining >= 0 || operator_series_budget_error()
    end
    if last(degrees) > 0
        budget = Ref(remaining)
        operator_series_size(argument, budget)
        argument_size = remaining - budget[]
        for degree in degrees
            degree <= div(remaining, argument_size) || operator_series_budget_error()
            remaining -= degree * argument_size
        end
    end
    terms = map(degrees) do degree
        degree == 0 && return operator_function_identity(boundaries, expr.algebra)
        power = unchecked_quantum_product(ntuple(_ -> argument, degree)...)
        coefficient = operator_taylor_coefficient(expr.method, degree)
        term = weighted_quantum_word(abs(coefficient), (power,))
        return coefficient < 0 ? -term : term
    end
    return retain_joint_scope(ordered_sum(terms, expr.algebra), expr.algebra)
end

function find_operator_series_target(expr, target, inherited)
    expr isa CanonicalExpr || return nothing
    scope = merge_quantum_algebra(inherited, expr.algebra)
    if same_rewrite_order(expr, target) &&
       substitution_binding_match(target, substitution_scope(scope, canonical_expression_systems(expr)))
        return retain_joint_scope(expr, substitution_scope(scope, canonical_expression_systems(expr)))
    end
    expr.method === identity && return nothing
    for child in expr.arguments
        matched = find_operator_series_target(child, target, scope)
        matched === nothing || return matched
    end
    return nothing
end

"""
    power_series(expr::QExpr; order, at=nothing, max_terms=4096, simplify_expanded=false, facts=Relations())

Expand a formal operator `cos`, `exp`, or `sin` through degree `order`
of its full argument about zero. Retain ordered products without
distributing over sums. The result is a truncation. The exact factorial
weights use immutable integer arithmetic for orders 0 through 33.
`max_terms` bounds the size of the retained factored terms.
Use `simplify` or `order_operators` directly on the result to normal-order
eligible polynomials with declared scalar commutators before distributing
their products. Normal ordering can produce lower-degree corrections from
retained powers. The cutoff still applies to the degree before ordering.

Set `simplify_expanded=true` to simplify the generated series with
`facts` before returning it or inserting it into a larger expression.
`max_terms` still applies to the factored series before simplification.
Pass `at=target` to replace all matching occurrences of a selected
operator function with the same series. An absent target leaves the
expression unchanged.
"""
function power_series(expr::CanonicalExpr; order, at=nothing, max_terms=4096,
                      simplify_expanded::Bool=false, facts::Relations=Relations())
    order isa Integer && !(order isa Bool) && 0 <= order <= 33 ||
        throw(ArgumentError("order must be an integer between 0 and 33"))
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive machine-sized integer"))
    target = at === nothing ? expr : at
    target isa CanonicalExpr && is_taylor_operator_function(target.method) ||
        throw(ArgumentError("power_series requires an operator cos, exp, or sin target"))
    matched = at === nothing ? target : find_operator_series_target(expr, target, nothing)
    matched === nothing && return expr
    series = operator_series_expansion(matched, Int(order), Int(max_terms))
    simplify_expanded && (series = simplify(series, facts))
    return at === nothing ? series : substitute(expr, target => series)
end
