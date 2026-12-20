function quantum_zero_product(expr, relations)
    any(expr.arguments) do term
        term.method === identity && is_additive_zero(only(term.arguments))
    end || return nothing
    product = interpret_canonical(expr, relations)
    isempty(domain_conditions(product.value, relations)) || return nothing
    all(expr.arguments) do term
        factor = interpret_canonical(term, relations).value
        !(factor isa Map) || islinear(factor, ComplexField(), relations)
    end || return nothing
    if quantum_path_is_scalar(product)
        return CanonicalExpr(0)
    end
    return CanonicalExpr(zero(product.value.space))
end

function known_quantum_coefficient(expr, relations)
    expr.method === identity || return nothing
    value = only(expr.arguments)
    if value isa Point && value.method === tr && isempty(domain_conditions(value, relations))
        value = trace_scoped_scalar(value, relations)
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

function quantum_product_coefficients(expr, relations)
    coefficient = 1
    factors = CanonicalExpr[]
    for term in expr.arguments
        number = known_quantum_coefficient(term, relations)
        if number === nothing
            push!(factors, term)
        else
            coefficient = coefficient * number
        end
    end
    cancel_quantum_phases!(factors, relations)
    isempty(factors) && return CanonicalExpr(coefficient)
    isone(coefficient) || pushfirst!(factors, CanonicalExpr(coefficient))
    return foldl(*, factors)
end

function quantum_identity_operand(expr)
    expr.method === adjoint && return quantum_identity_operand(only(expr.arguments))
    expr.method === identity || return false
    value = only(expr.arguments)
    return value isa Map && canonical_role(value.space) isa OperatorRole &&
           is_identity_chain(value)
end

function quantum_identity_product(expr)
    factors = filter(!quantum_identity_operand, expr.arguments)
    length(factors) == length(expr.arguments) && return expr
    if all(term -> term.method === identity && !(only(term.arguments) isa Map), factors)
        # Preserve the operator role of a product containing only identities
        # and scalars, even when the system space equals the tensor unit.
        operator = first(filter(quantum_identity_operand, expr.arguments))
        factors = (factors..., operator)
    end
    return foldl(*, factors)
end

function quantum_distribute_action(expr, relations)
    any(term -> term.method in ((+), (-)), expr.arguments) || return nothing
    path = interpret_canonical(expr, relations)
    path.source !== nothing && path.source.unit || return nothing
    count(expr.arguments) do term
        value = interpret_canonical(term, relations)
        return value.value isa Map && !quantum_path_is_scalar(value)
    end >= 2 || return nothing

    for (index, term) in pairs(expr.arguments)
        term.method in ((+), (-)) || continue
        value = interpret_canonical(term, relations)
        value.value isa Map && !quantum_path_is_scalar(value) || continue
        if term.method === (-)
            factors = Base.setindex(expr.arguments, -1 * only(term.arguments), index)
            candidate = foldl(*, factors)
        else
            summands = map(term.arguments) do summand
                foldl(*, Base.setindex(expr.arguments, summand, index))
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
        isempty(factors) || return prod(numbers; init=1), foldl(*, factors)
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
        coefficient = left + right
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
    elseif operand.method === identity && !(only(operand.arguments) isa Map)
        value = interpret_canonical(expr, relations)
        candidate = CanonicalExpr(value.value)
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
                value = interpret_canonical(overlap, relations)
                isempty(domain_conditions(value.value, relations)) || continue
                result = left.method === adjoint && isequal(only(left.arguments), right) &&
                         assumes(relations, right, Normalized()) ? 1 : quantum_scalar_value(value, relations)
                result isa Number && (reduced = CanonicalExpr(result))
            end
            candidate = reduced
        else
            candidate = quantum_gram_factor(left, right, relations)
        end
        candidate === nothing && continue
        replacement = foldl(*, (args[1:index-1]..., candidate, args[index+2:end]...))
        checked_quantum_replacement(expr, replacement, relations) && return replacement
    end
    return nothing
end

function quantum_gram_factor(dagger, expr, relations)
    dagger.method === adjoint && isequal(only(dagger.arguments), expr) &&
        length(canonical_expression_systems(expr)) == 1 && !isempty(domain(expr)) || return nothing
    value = interpret_canonical(expr, relations)
    map = value.value
    map isa Map && isempty(domain_conditions(map, relations)) && !has_restricted_domain(map) ||
        return nothing
    source, target = value.source, value.target
    if permitted(map, Isometry(source.pairing, target.pairing), relations)
        return operator(identitymap(source.space); pairing=source.pairing, relations)
    elseif permitted(expr, OrthogonalProjection(), relations)
        return expr
    end
    return nothing
end

# Move a leading adjoint chain to the first argument of its pairing.
function quantum_pairing_value(map, relations)
    factors = composition_factors(map)
    split = findfirst(factor -> factor.method !== adjoint, factors)
    split === nothing && return nothing
    split > 2 || return nothing
    prefix = view(factors, 1:split-1)
    all(factor -> !has_restricted_domain(first(factor.arguments)), prefix) || return nothing
    left = foldl(∘, (first(factor.arguments) for factor in Iterators.reverse(prefix)))
    right = foldl(∘, view(factors, split:length(factors)))
    pairing = last(adjoint_pairings(last(prefix)))
    isequal(domain(left), ComplexField()) && isequal(domain(right), ComplexField()) &&
        isequal(codomain(left), codomain(right)) || return nothing
    vectors = (evaluate_canonical_map(left, 1, relations), evaluate_canonical_map(right, 1, relations))
    return evaluate(inner_product(codomain(left), pairing), vectors, relations)
end

function multiply_quantum_scalars(left, right, relations)
    isequal(left, -1) && return evaluate(additive_inverse(ComplexField()), right, relations)
    return evaluate(multiplication(ComplexField()), (left, right), relations)
end

function quantum_scalar_map_value(map, relations)
    if map.method === (*)
        coefficient, operand, _ = scale_components(map)
        return multiply_quantum_scalars(coefficient, quantum_scalar_map_value(operand, relations), relations)
    end
    reduced = simplify_operator(map, relations)
    if !isequal(reduced, map)
        return quantum_scalar_map_value(reduced, relations)
    end
    if map.method === (∘)
        paired = quantum_pairing_value(map, relations)
        paired === nothing || return paired
    end
    return evaluate_canonical_map(map, 1, relations)
end

function quantum_scalar_value(value::CanonicalValue, relations)
    result = value.source === nothing ? value.value : quantum_scalar_map_value(value.value, relations)
    return related_quantum_scalar(result, relations)
end

function quantum_scalar_value(expr::CanonicalExpr, relations)
    if expr.method === (+)
        values = map(term -> quantum_scalar_value(term, relations), expr.arguments)
        return foldl((a, b) -> evaluate(addition(ComplexField()), (a, b), relations), values)
    elseif expr.method === (-)
        value = quantum_scalar_value(only(expr.arguments), relations)
        return evaluate(additive_inverse(ComplexField()), value, relations)
    elseif expr.method === (*) && isempty(canonical_expression_systems(expr))
        values = map(term -> quantum_scalar_value(term, relations), expr.arguments)
        return foldr((a, b) -> multiply_quantum_scalars(a, b, relations), values)
    end
    return quantum_scalar_value(interpret_canonical(expr, relations), relations)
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

"""
    simplify(expr, algebra::QAlgebra, [relations]; max_steps=1000)

Apply local quantum rules without changing the order of noncommuting factors.
Recognize commutators before rewriting their pieces, and evaluate ket actions
before applying competing product rules. Reduced scalar paths return values.
"""
function simplify(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics},
                  relations::Relations=Relations(); max_steps=1000)
    scope = merge_quantum_algebra(expr.algebra, algebra)
    return simplify_quantum(expr, scope, relations, algebra_step_budget(max_steps); local_algebra=algebra)
end

function direct_local_basis_ket(expr, algebra, relations, remaining, values)
    expr.method === (*) && length(expr.arguments) == 2 && remaining[] > 0 || return nothing
    algebra !== nothing && empty_quantum_relations(relations) && contraction_rules_only(algebra) || return nothing
    operator, ket = expr.arguments
    action = direct_basis_ket(operator, ket, algebra, relations, values)
    action !== nothing && action.steps <= remaining[] || return nothing
    remaining[] -= action.steps
    return retain_joint_scope(weighted_basis_ket(action), expr.algebra)
end

function simplify_local_quantum(expr, algebra, relations, remaining, values=new_basis_cache())
    merge_quantum_algebra(expr.algebra, algebra)
    if algebra !== nothing && !isempty(algebra.adjoints)
        expr = resolve_scoped_formal_adjoints(expr, algebra)
    end
    if algebra !== nothing && algebra.space !== nothing
        check_quantum_system(expr, algebra.space)
    end
    direct = direct_local_basis_ket(expr, algebra, relations, remaining, values)
    direct === nothing || return direct
    value = interpret_canonical(expr, relations)
    domain_conditions(value.value, relations)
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
    reduced = interpret_canonical(result, relations)
    if quantum_path_is_scalar(reduced) && isempty(domain_conditions(reduced.value, relations))
        value = quantum_scalar_value(result, relations)
        if algebra === nothing || value isa Number || result.method === identity || !isequal(result, expr)
            return value
        end
    end
    return retain_joint_scope(result, expr.algebra)
end

"""Apply canonical reductions and the local algebras carried by an expression."""
function simplify(expr::CanonicalExpr, relations::Relations=Relations(); max_steps=1000)
    return simplify_quantum(expr, expr.algebra, relations, algebra_step_budget(max_steps))
end

function simplify_quantum(expr, scope, relations, remaining; local_algebra=scope)
    values = new_basis_cache()
    joint = requires_joint_path(expr)
    if !joint && local_algebra isa QAlgebra && local_algebra.space !== nothing
        check_quantum_system(expr, local_algebra.space)
    end
    contracted = contract_quantum_scalar(expr, scope, relations, remaining[], values)
    contracted === nothing || return normalize_quantum_scalar(contracted)
    if joint
        return normalize_quantum_scalar(simplify_joint_quantum(expr, scope, relations, remaining; values))
    end
    if local_algebra isa JointAlgebra
        systems = canonical_expression_systems(expr)
        local_algebra = isempty(systems) ? nothing : quantum_algebra_for(scope, only(systems))
        expr = strip_quantum_scope(expr)
    end
    return normalize_quantum_scalar(simplify_local_quantum(expr, local_algebra, relations, remaining, values))
end

"""Interpret an expression after applying the supplied quantum algebra's local rules."""
function interpret(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics},
                   relations::Relations=Relations(); max_steps=1000)
    reduced = simplify(expr, algebra, relations; max_steps)
    return reduced isa CanonicalExpr ? interpret(reduced, relations) : reduced
end

"""Apply a canonical operator to a ket using a local quantum algebra."""
function action(algebra::QAlgebra{CanonicalQuantumMechanics}, operator::CanonicalExpr,
                state::CanonicalExpr, relations::Relations=Relations(); max_steps=1000)
    quantum_role(operator, relations) === :operator ||
        throw(ArgumentError("quantum action requires an operator"))
    quantum_role(state, relations) === :ket ||
        throw(ArgumentError("quantum action requires a ket"))
    return simplify(operator * state, algebra, relations; max_steps)
end
