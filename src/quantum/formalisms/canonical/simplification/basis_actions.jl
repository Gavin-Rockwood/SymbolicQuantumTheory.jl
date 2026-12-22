function direct_local_basis_ket(expr, algebra, relations, remaining, values)
    expr.method === (*) && length(expr.arguments) == 2 && remaining[] > 0 || return nothing
    algebra !== nothing && empty_quantum_relations(relations) && contraction_rules_only(algebra) || return nothing
    operator, ket = expr.arguments
    action = direct_basis_ket(operator, ket, algebra, relations, values)
    action !== nothing && action.steps <= remaining[] || return nothing
    remaining[] -= action.steps
    return retain_joint_scope(weighted_basis_ket(action, relations), expr.algebra)
end

function direct_atomic_ket_weight(expr, relations)
    factors = expr.method === (*) ? expr.arguments : (expr,)
    ket = nothing
    weight = 1
    for factor in factors
        factor.method === identity || return nothing
        value = only(factor.arguments)
        if value isa Number
            belongs(value, ComplexField(), relations) &&
                isempty(domain_conditions(value, relations)) || return nothing
            weight *= value
        else
            ket === nothing && contraction_atom(factor, relations) isa KetRole || return nothing
            ket = factor
        end
    end
    return ket === nothing ? nothing : (weight, ket)
end

function direct_atomic_ket_scope(scope, relations)
    empty_quantum_relations(relations) || return false
    return all(quantum_bindings(scope)) do algebra
        isempty(algebra.identities) &&
            all(rule -> rule isa Union{BasisActionRule,BasisOverlapRule},
                prepared_quantum_rules(algebra).actions)
    end
end

function direct_atomic_ket_sum(expr, scope, relations, remaining)
    expr.method === (+) && direct_atomic_ket_scope(scope, relations) || return nothing
    first_term = direct_atomic_ket_weight(first(expr.arguments), relations)
    first_term === nothing && return nothing
    weight, ket = first_term
    for term in Base.tail(expr.arguments)
        entry = direct_atomic_ket_weight(term, relations)
        entry !== nothing && isequal(last(entry), ket) || return nothing
        weight += first(entry)
    end
    # Pairwise collection would consume one step for every merged term.
    needed = length(expr.arguments) - 1
    needed <= remaining[] || return nothing
    remaining[] -= needed
    return retain_joint_scope(weighted_basis_ket((coefficient=weight, state=ket), relations), scope)
end

symbolic_basis_action(rule::BoundParametricBasisAction) = rule.rule.pattern.adjointed

has_symbolic_basis_actions(algebra) = any(prepared_quantum_rules(algebra).actions) do rule
    rule isa Union{BasisActionRule,BoundParametricBasisAction} && symbolic_basis_action(rule)
end

function contains_symbolic_operator_adjoint(expr)
    expr.method === identity && return false
    expr.method === adjoint && symbolic_adjoint_word(expr) && return true
    return any(contains_symbolic_operator_adjoint, expr.arguments)
end

function checked_symbolic_basis_replacement(before, after, _)
    isequal(before, after) && return false
    return same_joint_endpoints(before, after)
end

function declared_basis_action_step(expr, preferred, other, relations, values)
    candidate = quantum_rule_step(expr, preferred, relations; rightmost=true,
        basis_cache=values, check=checked_symbolic_basis_replacement)
    candidate === nothing || return candidate
    return quantum_rule_step(expr, other, relations; rightmost=true,
        basis_cache=values, check=checked_symbolic_basis_replacement)
end

function normalize_declared_basis_product(expr, relations)
    terms = map(expr.arguments) do factor
        return factor.method === (-) ? -1 * only(factor.arguments) : factor
    end
    return quantum_product_coefficients(quantum_rebuild(*, terms), relations)
end

function declared_basis_sum_branch(operator, state, preferred, other, relations, values)
    branch = normalize_declared_basis_product(flat_quantum(*, operator, state), relations)
    branch.method === (*) || return nothing
    coefficient = known_quantum_coefficient(first(branch.arguments), relations)
    action = coefficient === nothing ? branch : quantum_rebuild(*, Base.tail(branch.arguments))
    for rules in (preferred, other), rule in rules
        result = quantum_rule_candidate(action, rule, relations, values)
        result === nothing && continue
        return coefficient === nothing ? result : coefficient * result
    end
    return nothing
end

function zero_basis_action(expr, relations)
    if expr.method === identity
        value = only(expr.arguments)
        value isa CanonicalLeaf && value.method === zero || return false
    elseif expr.method === (*)
        any(term -> term.method === identity && is_additive_zero(only(term.arguments)),
            expr.arguments) || return false
    else
        return false
    end
    return full_quantum_operator_domain(expr) && symbolic_basis_result_domain(expr, relations)
end

function symbolic_basis_sum_step(expr, preferred, other, relations, remaining, values)
    expr.method === identity && return nothing
    if expr.method === (*)
        reordered = normalize_declared_basis_product(expr, relations)
        checked_symbolic_basis_replacement(expr, reordered, relations) && return reordered
        terms = expr.arguments
        for i in (length(terms)-1):-1:1
            operator, state = terms[i], terms[i+1]
            operator.method === (+) || state.method === (+) || continue
            declared_formal_expansion_word(operator, expr.algebra, relations) &&
                full_quantum_operator_domain(state) &&
                symbolic_basis_result_domain(state, relations) || continue
            operators = operator.method === (+) ? operator.arguments : (operator,)
            states = state.method === (+) ? state.arguments : (state,)
            length(operators) <= div(remaining[], length(states)) ||
                throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
            reduced = CanonicalExpr[]
            for op in operators, ket in states
                result = declared_basis_sum_branch(op, ket, preferred, other, relations, values)
                if result === nothing
                    result = normalize_declared_basis_product(flat_quantum(*, op, ket), relations)
                end
                push!(reduced, result)
            end
            nonzero = filter(result -> !zero_basis_action(result, relations), reduced)
            summand = isempty(nonzero) ? first(reduced) : foldl(+, nonzero)
            candidate = quantum_rebuild(*, (terms[1:i-1]..., summand, terms[i+2:end]...))
            checked_symbolic_basis_replacement(expr, candidate, relations) && return candidate
        end
    end
    for (i, child) in pairs(expr.arguments)
        result = symbolic_basis_sum_step(child, preferred, other, relations, remaining, values)
        result === nothing && continue
        candidate = quantum_rebuild(expr.method, Base.setindex(expr.arguments, result, i))
        checked_symbolic_basis_replacement(expr, candidate, relations) && return candidate
    end
    return nothing
end

function simplify_symbolic_basis_actions(expr, algebra, relations, remaining, values)
    algebra === nothing && return expr
    has_symbolic_basis_actions(algebra) && contains_symbolic_operator_adjoint(expr) || return expr
    rules = filter(prepared_quantum_rules(algebra).actions) do rule
        rule isa BoundParametricBasisAction || (rule isa BasisActionRule && rule.operator !== nothing)
    end
    preferred = filter(symbolic_basis_action, rules)
    other = filter(!symbolic_basis_action, rules)
    seen = Set((expr,))
    result = expr
    while contains_symbolic_operator_adjoint(result)
        candidate = declared_basis_action_step(result, preferred, other, relations, values)
        candidate === nothing &&
            (candidate = symbolic_basis_sum_step(result, preferred, other, relations, remaining, values))
        candidate === nothing && break
        candidate in seen && throw(ArgumentError("the quantum algebra rewrite rules enter a cycle"))
        spend_joint_step!(remaining)
        push!(seen, candidate)
        result = candidate
    end
    return result
end
