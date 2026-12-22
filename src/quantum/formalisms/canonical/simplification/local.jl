function quantum_zero_product(expr, relations)
    any(expr.arguments) do term
        term.method === identity && is_additive_zero(only(term.arguments))
    end || return nothing
    isempty(joint_domain_conditions(expr, relations)) || return nothing
    quantum_linear_path(expr, relations) || return nothing
    quantum_role(expr, relations) === :scalar && return CanonicalExpr(0)
    space = quantum_path_space(expr, relations)
    return space === nothing ? nothing : CanonicalExpr(canonical_zero(space))
end

function known_quantum_coefficient(expr, relations)
    expr.method === identity || return nothing
    value = only(expr.arguments)
    if is_trace_scalar(value) && isempty(domain_conditions(value, relations))
        value = trace_operand_equation(trace_operator(only(value.arguments)), relations)
    end
    value isa Number || return nothing
    return belongs(value, ComplexField(), relations) ? value : nothing
end

function unit_modulus(value, relations)
    isempty(domain_conditions(value, relations)) || return false
    if value isa Number && is_concrete_scalar(value)
        return isone(abs2(value))
    end
    return permitted(value, UnitModulus(), relations)
end

function cancel_quantum_phases!(factors, relations)
    index = 1
    while index < length(factors)
        term = factors[index]
        value = term.method === identity ? only(term.arguments) : nothing
        if value isa Point
            phase = value.method === conj ? only(value.arguments) : value
            if unit_modulus(phase, relations)
                inverse = CanonicalExpr(conjugated_scalar(value, relations))
                partner = findnext(item -> isequal(item, inverse), factors, index + 1)
                if partner !== nothing
                    deleteat!(factors, (index, partner))
                    continue
                end
            end
        end
        index += 1
    end
    return factors
end

function quantum_product_coefficients(expr, relations; preserve_guards=false)
    coefficient = 1
    factors = CanonicalExpr[]
    for term in expr.arguments
        number = known_quantum_coefficient(term, relations)
        preserve_guards && number !== nothing && !isempty(domain_conditions(number, relations)) && return expr
        if number === nothing
            push!(factors, term)
        else
            coefficient = coefficient * number
        end
    end
    coefficient = reduce_exact_scalar(coefficient, relations)
    cancel_quantum_phases!(factors, relations)
    isempty(factors) && return CanonicalExpr(coefficient)
    isone(coefficient) || pushfirst!(factors, CanonicalExpr(coefficient))
    return quantum_rebuild(*, factors)
end

function quantum_identity_operand(expr)
    expr.method === adjoint && return quantum_identity_operand(only(expr.arguments))
    expr.method === identity || return false
    value = only(expr.arguments)
    return value isa CanonicalLeaf && canonical_role(value.space) isa OperatorRole &&
           is_identity_chain(value)
end

function quantum_identity_product(expr)
    factors = filter(!quantum_identity_operand, expr.arguments)
    length(factors) == length(expr.arguments) && return expr
    if all(term -> term.method === identity && !(only(term.arguments) isa CanonicalLeaf), factors)
        # Preserve the operator role of a product containing only identities
        # and scalars, even when the system space equals the tensor unit.
        operator = first(filter(quantum_identity_operand, expr.arguments))
        factors = (factors..., operator)
    end
    return quantum_rebuild(*, factors)
end

function quantum_product_branch(expr, index, summand)
    return quantum_rebuild(*, Base.setindex(expr.arguments, summand, index))
end

function quantum_distribute_action(expr, relations)
    any(term -> term.method in ((+), (-)), expr.arguments) || return nothing
    isempty(domain(expr)) || return nothing
    count(term -> quantum_role(term, relations) !== :scalar, expr.arguments) >= 2 || return nothing

    for (index, term) in pairs(expr.arguments)
        term.method in ((+), (-)) || continue
        quantum_role(term, relations) !== :scalar || continue
        if term.method === (-)
            candidate = quantum_product_branch(expr, index, -1 * only(term.arguments))
        else
            summands = map(term.arguments) do summand
                quantum_product_branch(expr, index, summand)
            end
            candidate = foldl(+, summands)
        end
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    return nothing
end

function quantum_ket_coefficient(expr, relations)
    if expr.method === (*)
        coefficients = map(term -> known_quantum_coefficient(term, relations), expr.arguments)
        factors = Tuple(term for (term, number) in zip(expr.arguments, coefficients) if number === nothing)
        numbers = filter(!isnothing, coefficients)
        isempty(factors) || return prod(numbers; init=1), quantum_rebuild(*, factors)
    elseif expr.method === (-)
        number, ket = quantum_ket_coefficient(only(expr.arguments), relations)
        return -number, ket
    end
    return 1, expr
end

function quantum_collect_kets(expr, relations)
    terms = map(term -> quantum_ket_coefficient(term, relations), expr.arguments)
    for first_index in eachindex(terms), second_index in (first_index + 1):length(terms)
        left, ket = terms[first_index]
        right, other = terms[second_index]
        isequal(ket, other) && quantum_role(ket, relations) === :ket || continue
        coefficient = reduce_exact_scalar(left + right, relations)
        combined = iszero(coefficient) ? typed_quantum_rhs(ket, 0, relations) :
                   isone(coefficient) ? ket : coefficient * ket
        arguments = Base.setindex(expr.arguments, combined, first_index)
        candidate = foldl(+, (arguments[1:second_index-1]..., arguments[second_index+1:end]...))
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    return nothing
end

function quantum_scalar_relation(expr, relations)
    isempty(relations.equations) && return nothing
    known = known_quantum_coefficient(expr, relations)
    known !== nothing && is_concrete_scalar(known) && return nothing
    for equation in relations.equations
        left, right = equation.left, equation.right
        for (from, to) in ((left, right), (right, left))
            isequal(expr, from) && to isa CanonicalExpr &&
                known_quantum_coefficient(to, relations) !== nothing || continue
            checked_quantum_replacement(expr, to, relations) && return to
        end
    end
    return nothing
end

function related_quantum_scalar(value, relations)
    value isa Number && is_concrete_scalar(value) && return value
    for equation in relations.equations
        left, right = equation.left, equation.right
        isequal(left, value) && right isa Number && return right
        isequal(right, value) && left isa Number && return left
    end
    return value
end

function quantum_adjoint_step(expr, relations)
    operand = only(expr.arguments)
    if quantum_identity_operand(operand)
        candidate = operand
    elseif operand.method === identity && !(only(operand.arguments) isa CanonicalLeaf)
        value = only(operand.arguments)
        conjugatable_scalar(value) || return nothing
        candidate = CanonicalExpr(conjugated_scalar(value, relations))
    else
        candidate = adjoint_joint_candidate(expr)
        candidate === nothing && return nothing
        full_quantum_operator_domain(operand) || return nothing
    end
    return checked_quantum_replacement(expr, candidate, relations) ? candidate : nothing
end

function quantum_product_reduction(expr, relations)
    expr.method === (*) || return nothing
    args = expr.arguments
    for index in (length(args) - 1):-1:1
        left, right = args[index], args[index + 1]
        candidate = nothing
        if !isempty(domain(left)) && isempty(codomain(left)) &&
           isempty(domain(right)) && !isempty(codomain(right))
            overlap = left * right
            reduced = quantum_scalar_relation(overlap, relations)
            if reduced === nothing
                isempty(joint_domain_conditions(overlap, relations)) || continue
                result = quantum_scalar_value(overlap, relations)
                result isa Number && (reduced = CanonicalExpr(result))
            end
            candidate = reduced
        else
            candidate = quantum_gram_factor(left, right, relations)
        end
        candidate === nothing && continue
        replacement = quantum_rebuild(*, (args[1:index-1]..., candidate, args[index+2:end]...))
        checked_quantum_replacement(expr, replacement, relations) && return replacement
    end
    return nothing
end

function quantum_gram_factor(dagger, expr, relations)
    parameterized = parameterized_gram_factor(dagger, expr, relations)
    parameterized === nothing || return parameterized
    dagger.method === adjoint && isequal(only(dagger.arguments), expr) &&
        length(canonical_expression_systems(expr)) == 1 && !isempty(domain(expr)) || return nothing
    isempty(joint_domain_conditions(expr, relations)) && full_quantum_operator_domain(expr) ||
        return nothing
    endpoints = quantum_endpoint_data(expr)
    length(endpoints.inputs) == length(endpoints.outputs) == 1 || return nothing
    source, target = only(endpoints.inputs), only(endpoints.outputs)
    if quantum_structural_property(expr, Isometry(source.pairing, target.pairing), relations)
        return CanonicalExpr(canonical_identity(source.space; pairing=source.pairing, relations))
    elseif permitted(expr, OrthogonalProjection(), relations)
        return expr
    end
    return nothing
end

function quantum_scalar_value(expr::CanonicalExpr, relations)
    quantum_role(expr, relations) === :scalar || return expr
    if expr.method === identity
        value = only(expr.arguments)
        return value isa ScalarValue ? related_quantum_scalar(value, relations) : expr
    elseif expr.method === (+)
        values = map(term -> quantum_scalar_value(term, relations), expr.arguments)
        all(value -> value isa ScalarValue, values) || return expr
        result = foldl((a, b) -> add_quantum_scalars(a, b, relations), values)
    elseif expr.method === (-) || expr.method === adjoint
        value = quantum_scalar_value(only(expr.arguments), relations)
        value isa ScalarValue || return expr
        result = expr.method === (-) ? negate_quantum_scalar(value, relations) :
                 conjugated_scalar(value, relations)
    elseif expr.method === (*)
        result = native_local_scalar_product(expr, relations)
    else
        return expr
    end
    return related_quantum_scalar(result, relations)
end

function quantum_coefficient_step(expr, relations)
    expr.method === identity && return nothing
    for (index, term) in pairs(expr.arguments)
        result = quantum_scalar_relation(term, relations)
        result === nothing && (result = quantum_product_reduction(term, relations))
        result === nothing && (result = quantum_coefficient_step(term, relations))
        result === nothing && continue
        candidate = quantum_rebuild(expr.method, Base.setindex(expr.arguments, result, index))
        checked_quantum_replacement(expr, candidate, relations) && return candidate
    end
    if expr.method === (*)
        zero_product = quantum_zero_product(expr, relations)
        if zero_product !== nothing && checked_quantum_replacement(expr, zero_product, relations)
            return zero_product
        end
        candidate = quantum_product_coefficients(expr, relations)
        checked_quantum_replacement(expr, candidate, relations) && return candidate
        identity_product = quantum_identity_product(expr)
        checked_quantum_replacement(expr, identity_product, relations) && return identity_product
        distributed = quantum_distribute_action(expr, relations)
        distributed === nothing || return distributed
    elseif expr.method === (+)
        coefficients = map(term -> known_quantum_coefficient(term, relations), expr.arguments)
        if all(!isnothing, coefficients)
            candidate = CanonicalExpr(sum(coefficients))
            checked_quantum_replacement(expr, candidate, relations) && return candidate
        end
        nonzero_terms = filter(expr.arguments) do term
            return !(term.method === identity && is_additive_zero(only(term.arguments)))
        end
        if length(nonzero_terms) < length(expr.arguments)
            candidate = isempty(nonzero_terms) ? first(expr.arguments) : foldl(+, nonzero_terms)
            checked_quantum_replacement(expr, candidate, relations) && return candidate
        end
        combined = quantum_collect_kets(expr, relations)
        combined === nothing || return combined
    elseif expr.method === adjoint
        candidate = quantum_adjoint_step(expr, relations)
        candidate === nothing || return candidate
    end
    return nothing
end

function quantum_algebra_step(expr, algebra, relations, basis_cache=nothing)
    rules = algebra === nothing ? nothing : prepared_quantum_rules(algebra)
    if rules !== nothing
        result = quantum_rule_step(expr, rules.commutators, relations; basis_cache)
        result === nothing || return result
        result = quantum_rule_step(expr, rules.actions, relations; rightmost=true, basis_cache)
        result === nothing || return result
        if !isempty(algebra.identities)
            result = quantum_identity_step(expr, algebra, relations)
            result === nothing || return result
        end
    end
    result = quantum_scalar_relation(expr, relations)
    result === nothing || return result
    result = quantum_product_reduction(expr, relations)
    result === nothing || return result
    result = quantum_coefficient_step(expr, relations)
    result === nothing || return result
    return rules === nothing ? nothing : quantum_rule_step(expr, rules.products, relations; basis_cache)
end

function resolve_scoped_formal_adjoints(expr, algebra)
    expr.method === identity && return expr
    arguments = map(term -> resolve_scoped_formal_adjoints(term, algebra), expr.arguments)
    replacement = expr.method === adjoint ? declared_formal_adjoint(only(arguments), algebra) : nothing
    if replacement === nothing
        arguments === expr.arguments && return expr
        replacement = quantum_rebuild(expr.method, arguments)
    end
    return expr.algebra === nothing ? replacement : bind_algebra(replacement, algebra)
end

function declared_symbolic_operator(expr, algebra)
    rules = prepared_quantum_rules(algebra)
    any(rule -> rule isa BasisActionRule && symbolic_basis_action(rule) &&
                       same_quantum_rule_form(rule.operator, expr),
        rules.actions) && return true
    order = getfield(algebra, :_rules).order
    any(term -> term.method === adjoint && same_quantum_rule_form(term, expr), order) && return true
    return any(rules.commutators) do rule
        rule.formal || return false
        if rule isa IndexedModeRelation
            return mode_ladder_label(expr, rule, algebra) !== nothing
        end
        operands = commutator_rule_operands(rule.lhs)
        return any(term -> same_quantum_rule_form(term, expr), operands)
    end
end

function scaled_declared_symbolic_operator(expr, algebra, relations, remaining)
    expr.method === (*) && contains_symbolic_operator_adjoint(expr) || return nothing
    factors = filter(!quantum_literal_scalar, expr.arguments)
    length(factors) < length(expr.arguments) || return nothing
    word = quantum_rebuild(*, factors)
    declared_symbolic_operator(word, algebra) || return nothing
    candidate = quantum_product_coefficients(expr, relations; preserve_guards=true)
    same_joint_endpoints(expr, candidate) || return nothing
    isequal(expr, candidate) || spend_joint_step!(remaining)
    return retain_joint_scope(candidate, expr.algebra)
end

function formal_operator_product(expr, scope, relations)
    reduced = normalize_declared_basis_product(expr, relations)
    if reduced.method === (*)
        coefficient = known_quantum_coefficient(first(reduced.arguments), relations)
        if coefficient !== nothing && iszero(coefficient)
            boundaries = operator_function_boundaries(expr)
            return operator_function_zero(boundaries, scope)
        end
        neutral = quantum_identity_product(reduced)
        same_joint_endpoints(reduced, neutral) && return neutral
    end
    return reduced
end

function formal_word_needs_rules(scope, relations)
    empty_quantum_relations(relations) || return true
    return any(quantum_bindings(scope)) do algebra
        rules = prepared_quantum_rules(algebra)
        !isempty(rules.products) || any(rule -> !rule.formal, rules.commutators) || !isempty(algebra.adjoints) ||
            any(rule -> !(rule isa Union{BasisActionRule,BasisOverlapRule,SpectralOverlapRule,
                                         BoundParametricBasisAction}),
                rules.actions) ||
            any(algebra.identities) do identity
                lhs = identity.left
                lhs.method !== Base.identity || !(only(lhs.arguments) isa CanonicalLeaf) ||
                    !(canonical_role(only(lhs.arguments).space) isa KetRole)
            end
    end
end

function simplify_formal_operator_word(expr, scope, relations, remaining, use_rules)
    expr.method === identity && return expr
    if expr.method in ((+), (*), (^))
        for algebra in quantum_bindings(scope), rule in prepared_quantum_rules(algebra).commutators
            rule.formal || continue
            width = quantum_rule_width(rule, expr.method)
            width > 0 || continue
            reduced = quantum_rule_candidate(expr, rule, relations)
            if reduced === nothing && length(expr.arguments) > width
                check = (before, after, rels) ->
                    checked_formal_operator_replacement(before, after, scope, rels)
                reduced = quantum_span_step(expr, (rule,), relations, false; check)
            end
            reduced === nothing && continue
            spend_joint_step!(remaining)
            scoped = retain_joint_scope(reduced, scope)
            return simplify_formal_operator_word(scoped, scope, relations, remaining, use_rules)
        end
    end
    # Ordinary subwords still use the registered canonical rules. A declared
    # formal adjoint, on the other hand, needs no full-space realization.
    if use_rules && !contains_symbolic_operator_adjoint(expr)
        return as_quantum_expression(simplify_quantum(expr, scope, relations, remaining))
    end
    operands = map(expr.arguments) do term
        simplify_formal_operator_word(term, scope, relations, remaining, use_rules)
    end
    rebuilt = isequal(expr.arguments, operands) ? expr : quantum_rebuild(expr.method, operands)
    current = checked_formal_operator_replacement(expr, rebuilt, scope, relations) ? rebuilt : expr
    candidate = if current.method === (*)
        formal_operator_product(current, scope, relations)
    elseif current.method === (+)
        nonzero = filter(current.arguments) do term
            term.method !== identity || !is_additive_zero(only(term.arguments))
        end
        isempty(nonzero) ? current : ordered_sum(nonzero, current.algebra)
    else
        current
    end
    checked_formal_operator_replacement(current, candidate, scope, relations) || return current
    spend_joint_step!(remaining)
    return candidate
end

function simplify_local_quantum(expr, algebra, relations, remaining, values=new_basis_cache())
    merge_quantum_algebra(expr.algebra, algebra)
    if algebra !== nothing && !isempty(algebra.adjoints)
        expr = resolve_scoped_formal_adjoints(expr, algebra)
    end
    if algebra !== nothing && algebra.space !== nothing
        check_quantum_system(expr, algebra.space)
    end
    if expr.algebra === nothing && algebra !== nothing &&
       (!isempty(algebra.identities) || !isempty(get(getfield(algebra, :_members), :operator_families, (;))))
        expr = bind_algebra(expr, algebra)
    end
    direct = direct_local_basis_ket(expr, algebra, relations, remaining, values)
    direct === nothing || return direct
    expr = simplify_symbolic_basis_actions(expr, algebra, relations, remaining, values)
    if algebra !== nothing
        declared_symbolic_operator(expr, algebra) && return expr
        scaled = scaled_declared_symbolic_operator(expr, algebra, relations, remaining)
        scaled === nothing || return scaled
    end
    joint_domain_conditions(expr, relations)
    unresolved_operator_adjoint(expr, relations) &&
        throw(ArgumentError("an operator adjoint requires boundedness or a declared action"))
    result = expr
    seen = Set{CanonicalExpr}((result,))
    while true
        candidate = quantum_algebra_step(result, algebra, relations, values)
        candidate === nothing && break
        candidate in seen && throw(ArgumentError("the quantum algebra rewrite rules enter a cycle"))
        remaining[] > 0 || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
        remaining[] -= 1
        push!(seen, candidate)
        result = candidate
    end
    if quantum_role(result, relations) === :scalar && isempty(joint_domain_conditions(result, relations))
        value = quantum_scalar_value(result, relations)
        if algebra === nothing || value isa Number || result.method === identity || !isequal(result, expr)
            return value
        end
    end
    return retain_joint_scope(result, expr.algebra)
end
