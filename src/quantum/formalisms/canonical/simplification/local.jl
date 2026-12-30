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
        # Squaring a machine integer can wrap and a rational can overflow,
        # even when all components fit in their original representation.
        if value isa Union{Integer,Rational}
            return isone(value) || value == -1
        elseif value isa Complex{<:Integer}
            return iszero(real(value)) ? isone(imag(value)) || imag(value) == -1 :
                   iszero(imag(value)) && (isone(real(value)) || real(value) == -1)
        elseif value isa Complex{<:Rational}
            return isone(abs2(big(value)))
        end
        return isone(abs2(value))
    end
    return permitted(value, UnitModulus(), relations)
end

function established_scalar_phase(value, relations)
    value isa Point && isequal(value.space, ComplexField()) || return false
    phase = value.method === conj ? only(value.arguments) : value
    return unit_modulus(phase, relations) && isempty(domain_conditions(value, relations))
end

# Keep an exact numeric amplitude separate from its scalar phase so the
# phase can pass a linear operator and cancel with its conjugate later.
function split_quantum_phase(value, relations)
    value isa Point && isequal(value.space, ComplexField()) || return nothing
    established_scalar_phase(value, relations) && return (1, value)
    value.method === (*) || return nothing
    first, second, field = scale_components(value)
    isequal(field, ComplexField()) || return nothing
    amplitude, phase = second isa Number ? (second, first) : (first, second)
    amplitude isa Number && isempty(domain_conditions(amplitude, relations)) &&
        established_scalar_phase(phase, relations) || return nothing
    return (amplitude, phase)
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

function reduced_product_coefficient(coefficient, relations, scalar_normalizations)
    if scalar_normalizations === nothing || !(coefficient isa Symbolics.Num)
        return reduce_exact_scalar(coefficient, relations)
    end
    # Identity preserves symbolic metadata that structural equality can ignore.
    normalized = get(scalar_normalizations, coefficient, nothing)
    normalized === nothing || return normalized
    normalized = reduce_exact_scalar(coefficient, relations)
    if length(scalar_normalizations) < 512
        scalar_normalizations[coefficient] = normalized
    end
    return normalized
end

function quantum_product_coefficients(expr, relations; preserve_guards=false, scalar_normalizations=nothing)
    coefficient = 1
    factors = CanonicalExpr[]
    phases = nothing
    for term in expr.arguments
        number = known_quantum_coefficient(term, relations)
        preserve_guards && number !== nothing && !isempty(domain_conditions(number, relations)) && return expr
        if number === nothing
            scalar = term.method === identity ? only(term.arguments) : nothing
            split = split_quantum_phase(scalar, relations)
            if split === nothing
                push!(factors, term)
                continue
            end
            number, phase = split
            phases === nothing && (phases = CanonicalExpr[])
            push!(phases, CanonicalExpr(phase))
        end
        coefficient = contraction_arithmetic(*, coefficient, number)
        coefficient === nothing && return expr
    end
    if phases !== nothing
        append!(phases, factors)
        factors = phases
    end
    cancel_quantum_phases!(factors, relations)
    if phases === nothing && length(factors) == length(expr.arguments) && all(term -> term.method !== (*), factors)
        return expr
    end
    coefficient = reduced_product_coefficient(coefficient, relations, scalar_normalizations)
    isempty(factors) && return CanonicalExpr(basis_literal(coefficient))
    isone(coefficient) || pushfirst!(factors, CanonicalExpr(basis_literal(coefficient)))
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
    arguments = expr.arguments
    canonical_arguments_any(quantum_identity_operand, arguments) || return expr
    occupied = Set{AbstractSpace}()
    for term in arguments
        quantum_identity_operand(term) || union!(occupied, canonical_expression_systems(term))
    end
    factors = CanonicalExpr[]
    for term in arguments
        if quantum_identity_operand(term)
            system = only(canonical_expression_systems(term))
            system in occupied && continue
            push!(occupied, system)
        end
        push!(factors, term)
    end
    length(factors) == length(arguments) && return expr
    return quantum_rebuild(*, factors)
end

function operator_sum_identity(expr, relations)
    paths = sum_quantum_paths(expr.arguments)
    isempty(paths) && return nothing
    return quantum_path_identity(expr, paths, relations)
end

function identity_sum_term(term)
    isempty(canonical_expression_systems(term)) && return scalar_weight_syntax(term)
    quantum_identity_operand(term) && return true
    term.method === (-) && return identity_sum_term(only(term.arguments))
    return term.method === (*) && canonical_arguments_all(identity_sum_term, term.arguments)
end

function sum_needs_identity_promotion(expr)
    count = length(canonical_expression_systems(expr))
    iszero(count) && return false
    seen = false
    for term in expr.arguments
        identity_sum_term(term) || continue
        seen && return true
        length(canonical_expression_systems(term)) < count && return true
        seen = true
    end
    return false
end

function promote_sum_identities(expr, relations)
    expr.method === (+) || return nothing
    sum_needs_identity_promotion(expr) || return nothing
    terms = CanonicalExpr[]
    constants = ScalarValue[]
    first_constant = 0
    for term in expr.arguments
        if identity_sum_term(term)
            weight, _ = ordered_weight_and_word(term, relations)
            iszero(first_constant) && (first_constant = length(terms) + 1)
            push!(constants, weight)
        else
            push!(terms, term)
        end
    end
    neutral = operator_sum_identity(expr, relations)
    neutral === nothing && return nothing
    weight = foldl((left, right) -> add_quantum_scalars(left, right, relations), constants)
    insert!(terms, first_constant, weighted_quantum_word(weight, (neutral,)))
    return ordered_sum(terms, expr.algebra)
end

function quantum_product_branch(expr, index, summand)
    return quantum_rebuild(*, Base.setindex(expr.arguments, summand, index))
end

function eligible_distributive_sum(expr, index)
    selected = expr.arguments[index]
    systems = canonical_expression_systems(selected)
    atomic_kets = true
    for (position, term) in pairs(expr.arguments)
        position == index && continue
        support = canonical_expression_systems(term)
        any(in(systems), support) && return true
        isempty(support) && continue
        atom = quantum_leaf(term)
        atomic_kets &= atom !== nothing && canonical_role(atom.space) isa KetRole
    end
    # A single ket sum with atomic ket spectators has a linear number of
    # output terms. Keep independent branching factors factored.
    atomic_kets || return false
    boundary = quantum_endpoint_data(selected)
    return isempty(boundary.inputs) && !isempty(boundary.outputs)
end

function quantum_distribute_action(expr, relations)
    any(term -> term.method in ((+), (-)), expr.arguments) || return nothing
    isempty(domain(expr)) || return nothing
    count(term -> quantum_role(term, relations) !== :scalar, expr.arguments) >= 2 || return nothing

    for (index, term) in pairs(expr.arguments)
        term.method in ((+), (-)) && eligible_distributive_sum(expr, index) || continue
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
        isempty(numbers) && return 1, expr
        if !isempty(factors)
            weight = 1
            for number in numbers
                weight = contraction_arithmetic(*, weight, number)
                weight === nothing && return 1, expr
            end
            return weight, quantum_rebuild(*, factors)
        end
    elseif expr.method === (-)
        number, ket = quantum_ket_coefficient(only(expr.arguments), relations)
        return basis_coordinate(-basis_widen(number)), ket
    end
    return 1, expr
end

function quantum_collect_kets(expr, relations; spent=nothing)
    terms = map(term -> quantum_ket_coefficient(term, relations), expr.arguments)
    return collect_quantum_sum(expr, terms, relations, checked_quantum_replacement;
                               kets_only=true, spent)
end

function quantum_scalar_relation(expr, relations)
    isempty(relations.equations) && return nothing
    known = known_quantum_coefficient(expr, relations)
    known !== nothing && is_concrete_scalar(known) && return nothing
    for equation in relations.equations
        left, right = equation.left, equation.right
        for (from, to) in ((left, right), (right, left))
            from isa CanonicalExpr && isequal(expr, from) || continue
            replacement = to isa Number ? CanonicalExpr(basis_literal(to)) : to
            replacement isa CanonicalExpr &&
                known_quantum_coefficient(replacement, relations) !== nothing || continue
            checked_quantum_replacement(expr, replacement, relations) && return replacement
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
    if !isempty(relations.equations) && value isa Point && value.method === delta
        return simplify_scalar_point(delta, value, relations, 0)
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

function quantum_coefficient_at_node(expr, relations;
                                     preserve_guards=false, distribute=true, collect_kets=true, spent=nothing,
                                     scalar_normalizations=nothing)
    if expr.method === (*)
        zero_product = quantum_zero_product(expr, relations)
        if zero_product !== nothing && checked_quantum_replacement(expr, zero_product, relations)
            return zero_product
        end
        candidate = quantum_product_coefficients(expr, relations; preserve_guards, scalar_normalizations)
        checked_quantum_replacement(expr, candidate, relations) && return candidate
        identity_product = quantum_identity_product(expr)
        checked_quantum_replacement(expr, identity_product, relations) && return identity_product
        distributed = distribute ? quantum_distribute_action(expr, relations) : nothing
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
        if collect_kets
            combined = quantum_collect_kets(expr, relations; spent)
            combined === nothing || return combined
        end
    elseif expr.method === adjoint
        candidate = quantum_adjoint_step(expr, relations)
        candidate === nothing || return candidate
    end
    return nothing
end

function declared_symbolic_operator(expr, algebra)
    rules = prepared_quantum_rules(algebra)
    any(rule -> rule isa BasisActionRule && symbolic_basis_action(rule) &&
                       same_quantum_rule_form(rule.operator, expr),
        rules.actions) && return true
    order = getfield(algebra, :_rules).order
    any(term -> term.method === adjoint && same_quantum_rule_form(term, expr), order) && return true
    return any(rules.commutators) do rule
        rule isa IndexedQuantumRelation && return false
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

function formal_operator_product(expr, scope, relations,
                                 reduced=normalize_declared_basis_product(expr, relations))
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
