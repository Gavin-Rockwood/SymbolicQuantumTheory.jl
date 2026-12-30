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
    return canonical_arguments_any(contains_symbolic_operator_adjoint, expr.arguments)
end

function cached_adjoints_in_action(expr::CanonicalExpr, proof)
    expr.method === identity && return false
    expr.method === adjoint && cached_symbolic_adjoint(expr, proof) && return true
    return canonical_arguments_any(child -> cached_adjoints_in_action(child, proof), expr.arguments)
end

cached_adjoints_in_action(expr, proof) = contains_symbolic_operator_adjoint(expr)

# A weighted word can share this exact leaf proof with other words. The
# coefficient and all rewrite conditions are checked by the caller.
function cached_symbolic_adjoint(expr, proof)
    operand = only(expr.arguments)
    operand.method === identity || return symbolic_adjoint_word(expr)
    leaf = only(operand.arguments)
    leaf isa CanonicalLeaf || return symbolic_adjoint_word(expr)
    for (known, result) in proof
        known === leaf && return result
    end
    result = symbolic_adjoint_word(expr)
    length(proof) < 16 && push!(proof, leaf => result)
    return result
end

function normalize_declared_basis_product(expr, relations; scalar_normalizations=nothing)
    terms = map(expr.arguments) do factor
        return factor.method === (-) ? -1 * only(factor.arguments) : factor
    end
    return quantum_product_coefficients(quantum_rebuild(*, terms), relations;
                                        preserve_guards=true, scalar_normalizations)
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

function symbolic_basis_sum_step(expr, preferred, other, relations, remaining, values, reordered)
    expr.method === identity && return nothing
    if expr.method === (*)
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
    return nothing
end
