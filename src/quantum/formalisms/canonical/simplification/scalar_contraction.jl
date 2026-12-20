function contraction_atom(expr, relations)
    expr.method === identity || return nothing
    map = only(expr.arguments)
    map isa Map || return nothing
    map.method in (identity, identitymap, ket_from_vector) || return nothing
    role = canonical_role(map.space)
    role isa Union{KetRole,OperatorRole} || return nothing
    source = role isa KetRole ? ComplexField() : role.system
    isequal(domain(map), source) && isequal(codomain(map), role.system) || return nothing
    if map.method === ket_from_vector || !isempty(own_domain_requirements(map))
        isempty(domain_conditions(map, relations)) || return nothing
    end
    data = hom_data(map.space)
    (data !== nothing && isequal(data.field, ComplexField())) || islinear(map, ComplexField(), relations) ||
        return nothing
    return role
end

function contraction_atom(expr, cache, relations)
    return get!(cache.atoms, JointReductionKey(expr)) do
        contraction_atom(expr, relations)
    end
end

function contraction_hilbert(space, pairing, relations)
    return (hasprop(space, Complete(pairing)) && any(isequal(pairing), pairing_choices(space))) ||
           satisfies(space, Hilbert(pairing), relations)
end

function contraction_adjoint(expr, cache, relations)
    return get!(cache.adjoints, JointReductionKey(expr)) do
        role = contraction_atom(expr, cache, relations)
        role === nothing && return nothing
        map = only(expr.arguments)
        p = role isa KetRole ? pairing_data(ComplexField()) : role.pairing
        contraction_hilbert(domain(map), p, relations) &&
            contraction_hilbert(codomain(map), role.pairing, relations) || return nothing
        data = bounded_data(map.space)
        declared = data !== nothing && isequal(data.source_pairing, p) && isequal(data.target_pairing, role.pairing)
        if declared || contraction_declared_unitary(map, role) ||
           isbounded(map, relations; source_pairing=p, target_pairing=role.pairing)
            return adjoint(expr)
        end
        return nothing
    end
end

function contraction_declared_unitary(map, role)
    role isa OperatorRole && !isempty(map.properties) || return false
    system, pairing = role.system, role.pairing
    isequal(domain(map), system) && isequal(codomain(map), system) || return false
    return hasprop(map, paired_property(:isometry, system, system, pairing, pairing)) &&
           hasprop(map, paired_property(:coisometry, system, system, pairing, pairing))
end

function contraction_basis_rules(scope, system)
    algebra = quantum_algebra_for(scope, system)
    return algebra === nothing ? () : prepared_quantum_rules(algebra).actions
end

contraction_number(value) = value isa Number && is_concrete_scalar(value) &&
                            complex_scalar_status(value) === Established && isfinite(value)

function concrete_basis_action(rule, ket, value)
    rule.direct || return nothing
    rule.eigen && return contraction_number(value) ? (value, ket) : nothing
    contraction_number(value) && iszero(value) && return (value, ket)
    value isa CanonicalExpr || return nothing
    coefficient, state = 1, value
    if value.method === (*) && length(value.arguments) == 2
        scale, state = value.arguments
        scale.method === identity || return nothing
        coefficient = only(scale.arguments)
        contraction_number(coefficient) || return nothing
    end
    basis_ket_labels(state, rule) === nothing && return nothing
    return coefficient, state
end

function basis_ket_action(operator, ket, rules, relations, values; cache=nothing)
    for rule in rules
        rule isa BasisActionRule || continue
        rule.operator === nothing && continue
        same_form = same_quantum_rule_form(operator, rule.operator)
        same_form || isequal(rule.operator, operator) || continue
        labels = basis_ket_labels(ket, rule)
        labels === nothing && continue
        direct = rule.direct && same_form
        cache === nothing && !direct && return nothing
        value = basis_action_value(rule, labels, values, relations)
        value === nothing && continue
        concrete = direct ? concrete_basis_action(rule, ket, value) : nothing
        if concrete !== nothing
            coefficient, state = concrete
            steps = (rule.eigen || value isa CanonicalExpr && value.method === (*)) && isone(coefficient) ? 2 : 1
            return (; coefficient, state, steps)
        end
        cache === nothing && return nothing
        path = operator * ket
        reduced = quantum_rule_candidate(path, path => basis_action_expression(rule, value, ket), relations)
        reduced === nothing && continue
        coefficient, state = quantum_ket_coefficient(reduced, relations)
        role = contraction_atom(state, cache, relations)
        role isa KetRole && contraction_number(coefficient) && return (; coefficient, state, steps=1)
        if reduced.method === identity
            map = only(reduced.arguments)
            map isa Map && map.method === zero && return (coefficient=0, state=ket, steps=1)
        end
        return nothing
    end
    return nothing
end

function direct_basis_ket(operator, ket, scope, relations, values)
    systems = canonical_expression_systems(ket)
    length(systems) == 1 && ket.method === identity &&
        isequal(canonical_expression_systems(operator), systems) || return nothing
    rules = contraction_basis_rules(scope, only(systems))
    return basis_ket_action(operator, ket, rules, relations, values)
end

function weighted_basis_ket(action)
    coefficient, ket = action.coefficient, action.state
    iszero(coefficient) && return CanonicalExpr(zero(only(ket.arguments).space))
    return isone(coefficient) ? ket : coefficient * ket
end

empty_quantum_relations(relations) = isempty(relations.assumptions) && isempty(relations.equations) &&
                                     isempty(relations.rules)

function contraction_action(operator, ket, rules, cache, relations)
    return get!(cache.actions, (JointReductionKey(operator), JointReductionKey(ket))) do
        quantum_identity_operand(operator) && return (1, ket)
        action = basis_ket_action(operator, ket, rules, relations, cache.values; cache)
        return action === nothing ? nothing : (action.coefficient, action.state)
    end
end

function contraction_overlap(left, right, rules, cache, relations)
    return get!(cache.overlaps, (JointReductionKey(left), JointReductionKey(right))) do
        role = contraction_atom(left, cache, relations)
        other = contraction_atom(right, cache, relations)
        role isa KetRole && other isa KetRole && isequal(role.system, other.system) &&
            isequal(role.pairing, other.pairing) || return nothing
        for rule in rules
            overlap = if rule isa SpectralOverlapRule
                spectral_overlap(rule, left, right, relations, cache.values)
            elseif rule isa BasisOverlapRule
                value = basis_overlap_value(rule, left, right, relations)
                value !== nothing && !contraction_number(value) && return nothing
                value
            elseif rule.operator === nothing
                basis_rule_overlap(rule, left, right)
            else
                nothing
            end
            overlap === nothing || return overlap
        end
        lhs, rhs = only(left.arguments), only(right.arguments)
        if lhs.method === ket_from_vector && rhs.method === ket_from_vector
            value = basis_pairing_value(only(lhs.arguments), only(rhs.arguments), role.system, role.pairing)
            value === nothing || return value
        end
        return isequal(left, right) && permitted(lhs, Isometry(pairing_data(ComplexField()), role.pairing), relations) ? 1 : nothing
    end
end

function contract_local_word(word, rules, cache, relations)
    left = first(word)
    left.method === adjoint || return nothing
    bra = only(left.arguments)
    contraction_atom(bra, cache, relations) isa KetRole || return nothing
    left_scale = 1
    start = 2
    while start < length(word) && word[start].method === adjoint
        operator = only(word[start].arguments)
        contraction_atom(operator, cache, relations) isa OperatorRole || break
        acted = contraction_action(operator, bra, rules, cache, relations)
        acted === nothing && return nothing
        weight, bra = acted
        left_scale *= weight
        start += 1
    end

    ket = nothing
    right_scale = 1
    for index in length(word):-1:start
        factor = word[index]
        if factor.method === adjoint
            operand = only(factor.arguments)
            role = contraction_atom(operand, cache, relations)
            if role isa KetRole
                ket === nothing && return nothing
                overlap = contraction_overlap(operand, ket, rules, cache, relations)
                overlap === nothing && return nothing
                right_scale *= overlap
                ket = nothing
                continue
            end
        else
            role = contraction_atom(factor, cache, relations)
            if role isa KetRole
                ket === nothing || return nothing
                ket = factor
                continue
            end
        end
        ket === nothing && return nothing
        acted = contraction_action(factor, ket, rules, cache, relations)
        acted === nothing && return nothing
        weight, ket = acted
        right_scale *= weight
    end
    ket === nothing && return nothing
    overlap = contraction_overlap(bra, ket, rules, cache, relations)
    overlap === nothing && return nothing
    return conj(left_scale) * overlap * right_scale
end

# A finite linear combination of ordered words, with scalars separated from maps.
const QuantumContractionTerm = Tuple{Number,Vector{CanonicalExpr}}

function contraction_terms(expr, transposed, under_adjoint, cache, relations)
    cache.work[] -= 1
    cache.work[] >= 0 || return nothing
    method = expr.method
    if method === identity
        value = only(expr.arguments)
        if contraction_number(value)
            return QuantumContractionTerm[(transposed ? conj(value) : value, CanonicalExpr[])]
        end
        supported = under_adjoint ? contraction_adjoint(expr, cache, relations) :
                    contraction_atom(expr, cache, relations)
        supported === nothing && return nothing
        factor = transposed ? supported : expr
        return QuantumContractionTerm[(1, [factor])]
    elseif method === adjoint
        return contraction_terms(only(expr.arguments), !transposed, true, cache, relations)
    elseif method === (-)
        terms = contraction_terms(only(expr.arguments), transposed, under_adjoint, cache, relations)
        terms === nothing && return nothing
        return QuantumContractionTerm[(-value, word) for (value, word) in terms]
    elseif method === (+)
        terms = QuantumContractionTerm[]
        for child in expr.arguments
            branch = contraction_terms(child, transposed, under_adjoint, cache, relations)
            branch === nothing && return nothing
            append!(terms, branch)
        end
        return terms
    elseif method === (*)
        terms = QuantumContractionTerm[(1, CanonicalExpr[])]
        arguments = transposed ? Iterators.reverse(expr.arguments) : expr.arguments
        for child in arguments
            branch = contraction_terms(child, transposed, under_adjoint, cache, relations)
            branch === nothing && return nothing
            cache.work[] -= length(terms) * length(branch)
            cache.work[] >= 0 || return nothing
            if length(branch) == 1
                b, right = only(branch)
                for index in eachindex(terms)
                    a, left = terms[index]
                    append!(left, right)
                    terms[index] = (a * b, left)
                end
            else
                terms = QuantumContractionTerm[(a * b, vcat(left, right))
                                              for (a, left) in terms for (b, right) in branch]
            end
        end
        return terms
    end
    return nothing
end

function contraction_inverse_rule(rule, relations)
    lhs, rhs, premises = quantum_rule_parts(rule)
    isempty(premises) && rhs isa Number && is_concrete_scalar(rhs) && isone(rhs) || return false
    lhs isa CanonicalExpr && lhs.method === (*) && length(lhs.arguments) == 2 || return false
    left, right = lhs.arguments
    op = if left.method === adjoint && isequal(only(left.arguments), right)
        right
    elseif right.method === adjoint && isequal(only(right.arguments), left)
        left
    else
        return false
    end
    op.method === identity || return false
    map = only(op.arguments)
    map isa Map || return false
    role = canonical_role(map.space)
    return role isa OperatorRole && (contraction_declared_unitary(map, role) ||
           permitted(map, Unitary(role.pairing, role.pairing), relations))
end

function contraction_rules_only(products, actions, commutators, adjoints)
    isempty(commutators) && isempty(adjoints) || return false
    all(rule -> contraction_inverse_rule(rule, Relations()), products) || return false
    return all(actions) do rule
        rule isa BasisOverlapRule && return true
        rule isa BasisActionRule || return false
        op = rule.operator
        op === nothing && return true
        op.method === identity || (op.method === adjoint && only(op.arguments).method === identity)
    end
end

contraction_rules_only(scope) = all(algebra -> prepared_quantum_rules(algebra).contraction, quantum_bindings(scope))

# Evaluate concrete scalar paths directly when every factor and local reduction
# is supported. The ordinary simplifier handles unresolved or scoped paths.
function contract_quantum_scalar(expr, scope, relations, steps, values=new_basis_cache())
    empty_quantum_relations(relations) || return nothing
    expr.method in ((+), (*)) || return nothing
    systems = canonical_expression_systems(expr)
    !isempty(systems) && contraction_rules_only(scope) || return nothing
    endpoints = quantum_endpoint_data(expr)
    isempty(endpoints.inputs) && isempty(endpoints.outputs) || return nothing
    cache = (atoms=Dict{JointReductionKey,Any}(), adjoints=Dict{JointReductionKey,Any}(),
             actions=Dict{Tuple{JointReductionKey,JointReductionKey},Any}(),
             overlaps=Dict{Tuple{JointReductionKey,JointReductionKey},Any}(), work=Ref(steps), values)
    terms = contraction_terms(expr, false, false, cache, relations)
    terms === nothing && return nothing
    rules = map(system -> contraction_basis_rules(scope, system), systems)
    words = [CanonicalExpr[] for _ in systems]
    result = 0
    for (coefficient, factors) in terms
        foreach(empty!, words)
        for factor in factors
            system = only(canonical_expression_systems(factor))
            slot = findfirst(item -> isequal(item, system), systems)
            push!(words[slot], factor)
        end
        for (word, local_rules) in zip(words, rules)
            isempty(word) && continue
            cache.work[] -= length(word)
            cache.work[] >= 0 || return nothing
            value = contract_local_word(word, local_rules, cache, relations)
            value === nothing && return nothing
            coefficient *= value
        end
        result += coefficient
    end
    return result
end
