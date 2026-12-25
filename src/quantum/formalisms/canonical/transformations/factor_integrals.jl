function checked_integral_rewrite(before, after, relations)
    before === after && return false
    matching_rewrite_paths(before, after, relations) || return false
    return declaration_set(joint_domain_conditions(before, relations)) ==
           declaration_set(joint_domain_conditions(after, relations))
end

restricted_rewrite_paths!(paths, data::BoundExpression) = restricted_rewrite_paths!(paths, data.body)

function replace_bound_body(expr::CanonicalExpr, body::CanonicalExpr)
    data = only(expr.arguments)
    body === data.body && return expr
    updated = BoundExpression(body, data.index, data.name, data.domain, data.reversed, data.source_index)
    return bound_expression(expr.method, updated, expr.algebra)
end

# The callback sees each integral after its body has been visited.
function map_held_integrals(rewrite, expr::CanonicalExpr, relations::Relations)
    method = expr.method
    method === identity && return expr
    if is_held_binding(method)
        body = map_held_integrals(rewrite, only(expr.arguments).body, relations)
        current = ordered_transformation(expr, relations, checked_integral_rewrite) do
            replace_bound_body(expr, body)
        end
        method === integral || return current
        replacement = rewrite(current)
        return ordered_transformation(current, relations, checked_integral_rewrite) do
            replacement === nothing && return nothing
            value = replacement isa Number ? basis_literal(replacement) : replacement
            return as_quantum_expression(value)
        end
    end
    children = map(expr.arguments) do operand
        operand isa CanonicalExpr ? map_held_integrals(rewrite, operand, relations) : operand
    end
    children === expr.arguments && return expr
    return ordered_transformation(expr, relations, checked_integral_rewrite) do
        quantum_rebuild(method, children)
    end
end

function linear_integrand(expr, relations)
    method = expr.method
    method === identity && return quantum_linear_path(expr, relations)
    is_operator_function(method) && return linear_integrand(operator_function_operand(expr), relations)
    is_held_binding(method) && return linear_integrand(only(expr.arguments).body, relations)
    return method in ((+), (*), (-), adjoint) &&
           all(term -> linear_integrand(term, relations), expr.arguments)
end

function integral_word_factors!(scalars, ordered, term)
    if isempty(canonical_expression_systems(term))
        push!(scalars, term)
    elseif term.method === (*)
        for factor in term.arguments
            integral_word_factors!(scalars, ordered, factor)
        end
    elseif term.method === (-)
        push!(scalars, CanonicalExpr(-1))
        integral_word_factors!(scalars, ordered, only(term.arguments))
    else
        push!(ordered, term)
    end
    return nothing
end

function integral_has_fixed_factor(term, index)
    isempty(canonical_expression_systems(term)) && return false
    if term.method in ((+), (*), (-))
        return any(factor -> integral_has_fixed_factor(factor, index), term.arguments)
    end
    return !binding_occurs(index, term)
end

function factor_integral_word(expr, relations, remaining; recurse)
    (; body, index) = only(expr.arguments)
    isempty(canonical_expression_systems(body)) && return expr
    if quantum_zero_syntax(body)
        return ordered_transformation(expr, relations, checked_integral_rewrite) do
            selected_zero(body)
        end
    end
    scalars, word = CanonicalExpr[], CanonicalExpr[]
    integral_word_factors!(scalars, word, body)
    isempty(word) && return expr
    function dependent(term)
        binding_occurs(index, term) && return true
        return any(joint_domain_conditions(term, relations)) do condition
            binding_occurs(index, (condition.subject, condition.property.parameters))
        end
    end
    first_dynamic = findfirst(dependent, word)
    if first_dynamic === nothing
        left, middle, right = (), scalars, word
    else
        last_dynamic = findlast(dependent, word)
        first_dynamic == 1 && last_dynamic == length(word) && return expr
        left = word[1:first_dynamic-1]
        middle = (scalars..., word[first_dynamic:last_dynamic]...)
        right = word[last_dynamic+1:end]
    end

    kernel = isempty(middle) ? CanonicalExpr(1) : quantum_rebuild(*, middle)
    held = replace_bound_body(expr, kernel)
    if recurse && first_dynamic !== nothing
        held = factor_integral_node(held, relations, remaining)
    end
    return ordered_transformation(expr, relations, checked_integral_rewrite) do
        quantum_rebuild(*, (left..., held, right...))
    end
end

function factor_integral_node(expr, relations, remaining)
    body = only(expr.arguments).body
    isempty(canonical_expression_systems(body)) && return expr
    full_quantum_operator_domain(body) && linear_integrand(body, relations) || return expr

    collected = collect_coefficients(body, relations)
    if collected !== body
        expr = replace_bound_body(expr, collected)
        body = collected
    end
    factored = factor_integral_word(expr, relations, remaining; recurse=true)
    factored === expr || return factored
    integral_has_fixed_factor(body, only(expr.arguments).index) || return expr

    count = expansion_term_count(body, max(1, remaining[]))
    count == 1 && return expr
    remaining[] -= count
    expanded = ordered_transformation(body, relations, checked_integral_rewrite) do
        ordered_sum(expanded_quantum_terms(body, true, relations), body.algebra)
    end
    expanded === body && body.method !== (+) && return expr
    terms = collect_coefficients(expanded, relations)
    if terms.method !== (+)
        branch = replace_bound_body(expr, terms)
        return factor_integral_word(branch, relations, remaining; recurse=false)
    end

    changed = terms !== expanded
    integrated = map(terms.arguments) do term
        branch = replace_bound_body(expr, term)
        factored_branch = factor_integral_word(branch, relations, remaining; recurse=false)
        changed |= factored_branch !== branch
        return factored_branch
    end
    changed || return expr
    return ordered_transformation(expr, relations, checked_integral_rewrite) do
        ordered_sum(integrated, expr.algebra)
    end
end

"""
    factor_integrals(expr, [relations]; max_terms=4096)

Extract time-independent operator factors from held integrals. Fixed
prefixes and suffixes stay on their original sides of time-dependent
operators. If all operators are fixed, leave a scalar integral multiplying
the original operator word. Distribute sums only inside integrands as
needed, with `max_terms` limiting the total number of distributed terms.
"""
function factor_integrals(expr::CanonicalExpr, relations::Relations=Relations(); max_terms=4096)
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive machine-sized integer"))
    remaining = Ref(Int(max_terms))
    return map_held_integrals(expr, relations) do integral
        factor_integral_node(integral, relations, remaining)
    end
end
