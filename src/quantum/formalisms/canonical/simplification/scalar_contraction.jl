function contraction_atom(expr, relations)
    expr.method === identity || return nothing
    map = only(expr.arguments)
    map isa CanonicalLeaf || return nothing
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
        return contraction_adjoint_ready(map, role, relations) ? lazy_quantum_adjoint(expr) : nothing
    end
end

function contraction_adjoint_ready(map, role, relations)
    p = role isa KetRole ? pairing_data(ComplexField()) : role.pairing
    contraction_hilbert(domain(map), p, relations) &&
        contraction_hilbert(codomain(map), role.pairing, relations) || return false
    data = bounded_data(map.space)
    declared = data !== nothing && isequal(data.source_pairing, p) && isequal(data.target_pairing, role.pairing)
    return declared || contraction_declared_unitary(map, role) ||
           isbounded(map, relations; source_pairing=p, target_pairing=role.pairing)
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

function concrete_basis_action(rule, ket, value; validated=rule.direct, scalar=contraction_number)
    validated || return nothing
    rule.eigen && return scalar(value) ? (value, ket) : nothing
    scalar(value) && iszero(value) && return (value, ket)
    value isa CanonicalExpr || return nothing
    coefficient, state = 1, value
    if value.method === (*) && length(value.arguments) == 2
        scale, state = value.arguments
        scale.method === identity || return nothing
        coefficient = only(scale.arguments)
        scalar(coefficient) || return nothing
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
            map isa CanonicalLeaf && map.method === zero && return (coefficient=0, state=ket, steps=1)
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

function weighted_basis_ket(action, relations)
    coefficient, ket = reduce_exact_scalar(action.coefficient, relations), action.state
    iszero(coefficient) && return CanonicalExpr(canonical_zero(only(ket.arguments).space))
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
                overlap isa Number || return nothing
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
    overlap isa Number || return nothing
    return conj(left_scale) * overlap * right_scale
end

declared_contraction_number(value, relations) =
    contraction_number(value) || (value isa Number && !is_concrete_scalar(value) &&
        belongs(value, ComplexField(), relations) && isempty(domain_conditions(value, relations)))

function declared_basis_suffix(word, stop, ket, rules, relations, cache, zero_ket, formal)
    # The formal-adjoint pass checks symbolic rules first. Inside either
    # group the ordinary span matcher starts at the rightmost position.
    for preferred in (formal ? (true, false) : (false,))
        for start in stop:-1:2, rule in rules
            rule isa BasisActionRule && rule.operator !== nothing || continue
            formal && symbolic_basis_action(rule) != preferred && continue
            operator = rule.operator
            factors = operator.method === (*) ? operator.arguments : (operator,)
            length(factors) == stop - start + 1 || continue
            all(same_quantum_rule_form(word[i], factor)
                for (i, factor) in zip(start:stop, factors)) || continue
            labels = basis_ket_labels(ket, rule)
            labels === nothing && continue
            (rule.direct || symbolic_basis_action(rule)) || return nothing
            zero_ket && return (start, 0, ket)
            value = basis_action_value(rule, labels, cache.values, relations)
            value === nothing && continue
            reduced = concrete_basis_action(rule, ket, value; validated=true,
                scalar=value -> declared_contraction_number(value, relations))
            reduced === nothing && return nothing
            coefficient, state = reduced
            target = contraction_atom(state, cache, relations)
            source = contraction_atom(ket, cache, relations)
            target isa KetRole && isequal(source.system, target.system) &&
                isequal(source.pairing, target.pairing) || return nothing
            return (start, coefficient, state)
        end
    end
    return nothing
end

function first_declared_symbolic_adjoint(word, rules)
    first_formal = length(word)
    for i in 2:length(word)-1
        atom = word[i]
        atom.method === adjoint || continue
        # The atomic declaration classified boundedness when preparing
        # the rule. Unknown adjoints belong to the general path.
        matching = findfirst(rules) do rule
            rule isa BasisActionRule && (rule.direct || rule.symbolic) &&
                rule.operator !== nothing && same_quantum_rule_form(atom, rule.operator)
        end
        matching === nothing && return nothing
        rules[matching].symbolic && (first_formal = min(first_formal, i))
    end
    return first_formal
end

function declared_basis_overlap(bra, ket, rules, relations, cache)
    key = (JointReductionKey(bra), JointReductionKey(ket))
    return get!(cache.overlaps, key) do
        for rule in rules
            overlap = if rule isa BasisOverlapRule
                basis_overlap_value(rule, bra, ket, relations)
            elseif rule isa BasisActionRule && rule.operator === nothing
                basis_rule_overlap(rule, bra, ket)
            elseif rule isa SpectralOverlapRule
                # A spectral rule may precede a later overlap rule. Its
                # map-level hypotheses belong to the general reducer.
                any(entry -> basis_ket_labels(bra, first(entry)) !== nothing, rule.entries) &&
                    any(entry -> basis_ket_labels(ket, first(entry)) !== nothing, rule.entries) &&
                    return nothing
                nothing
            else
                nothing
            end
            overlap === nothing || return contraction_number(overlap) ? overlap : nothing
        end
        return nothing
    end
end

function contract_declared_basis_word(word, algebra, relations, steps, cache)
    algebra !== nothing && isempty(algebra.adjoints) || return nothing
    rules = prepared_quantum_rules(algebra).actions
    all(rules) do rule
        rule isa Union{BasisActionRule,BasisOverlapRule,SpectralOverlapRule} && return true
        rule isa BoundParametricBasisAction || return false
        pattern = rule.rule.pattern
        return all(i -> operator_family_atom(word[i], pattern.adjointed) === nothing,
                   2:length(word)-1)
    end || return nothing

    bra, ket = only(first(word).arguments), last(word)
    source = contraction_atom(bra, cache, relations)
    target = contraction_atom(ket, cache, relations)
    isequal(source.system, target.system) && isequal(source.pairing, target.pairing) || return nothing
    first_formal = first_declared_symbolic_adjoint(word, rules)
    first_formal === nothing && return nothing
    stop = length(word) - 1
    weight = 1
    zero_ket = false
    while stop >= 2
        # Allow for the action, merging its coefficient, and removal of
        # a unit or zero weight in the ordinary expression reducer.
        steps[] >= 3 || return nothing
        action = declared_basis_suffix(word, stop, ket, rules, relations, cache, zero_ket,
                                       stop >= first_formal)
        action === nothing && return nothing
        start, coefficient, ket = action
        stop = start - 1
        weight *= coefficient
        zero_ket |= iszero(coefficient)
        steps[] -= 3
    end
    steps[] > 0 || return nothing
    steps[] -= 1
    zero_ket && return weight
    overlap = declared_basis_overlap(bra, ket, rules, relations, cache)
    return overlap === nothing ? nothing : weight * overlap
end

# A finite linear combination of ordered words, with scalars separated from maps.
const QuantumContractionTerm = Tuple{Number,Vector{CanonicalExpr}}

# The declared basis path can act on a formal adjoint of an unbounded atom.
# Its domain is certified by the local word reducer, rather than requiring
# the atom to admit a full-space adjoint before forming the word.
function declared_contraction_atom(expr, transposed, cache, relations)
    role = contraction_atom(expr, cache, relations)
    role === nothing && return nothing
    !has_restricted_domain(only(expr.arguments)) || return nothing
    if transposed
        if role isa KetRole
            # The ket's declared space carries a bounded linear signature
            # and the already-validated source and target pairings.
            data = bounded_data(only(expr.arguments).space)
            data !== nothing && isequal(data.source_pairing, pairing_data(ComplexField())) &&
                isequal(data.target_pairing, role.pairing) || return nothing
        end
        return lazy_quantum_adjoint(expr)
    end
    return expr
end

function contraction_terms(expr, transposed, under_adjoint, cache, relations, max_terms=typemax(Int);
                           declared_basis=false)
    cache.work[] -= 1
    cache.work[] >= 0 || return nothing
    method = expr.method
    if method === identity
        value = only(expr.arguments)
        if contraction_number(value)
            return QuantumContractionTerm[(transposed ? conj(value) : value, CanonicalExpr[])]
        end
        if declared_basis
            if value isa Number
                coefficient = get!(cache.coefficients, JointReductionKey(expr)) do
                    declared_contraction_number(value, relations) || return nothing
                    reduce_exact_scalar(value, relations)
                end
                coefficient === nothing && return nothing
                weight = transposed ? conjugated_scalar(coefficient, relations) : coefficient
                weight isa Number || return nothing
                return QuantumContractionTerm[(weight, CanonicalExpr[])]
            end
            factor = declared_contraction_atom(expr, transposed, cache, relations)
            return factor === nothing ? nothing : QuantumContractionTerm[(1, [factor])]
        end
        supported = under_adjoint ? contraction_adjoint(expr, cache, relations) :
                    contraction_atom(expr, cache, relations)
        supported === nothing && return nothing
        factor = transposed ? supported : expr
        return QuantumContractionTerm[(1, [factor])]
    elseif method === adjoint
        operand = only(expr.arguments)
        if declared_basis
            under_adjoint && return nothing
            if operand.method !== identity
                operand.method === (*) &&
                    all(operand.arguments) do factor
                        contraction_atom(factor, cache, relations) isa KetRole
                    end || return nothing
            end
        end
        return contraction_terms(operand, !transposed, true, cache, relations, max_terms; declared_basis)
    elseif method === (-)
        terms = contraction_terms(only(expr.arguments), transposed, under_adjoint, cache, relations, max_terms; declared_basis)
        terms === nothing && return nothing
        return QuantumContractionTerm[(-value, word) for (value, word) in terms]
    elseif method === (+)
        terms = QuantumContractionTerm[]
        for child in expr.arguments
            branch = contraction_terms(child, transposed, under_adjoint, cache, relations, max_terms; declared_basis)
            branch === nothing && return nothing
            length(branch) <= max_terms - length(terms) || return nothing
            append!(terms, branch)
        end
        return terms
    elseif method === (*)
        terms = QuantumContractionTerm[(1, CanonicalExpr[])]
        arguments = transposed ? Iterators.reverse(expr.arguments) : expr.arguments
        for child in arguments
            branch = contraction_terms(child, transposed, under_adjoint, cache, relations, max_terms; declared_basis)
            branch === nothing && return nothing
            length(terms) <= div(max_terms, length(branch)) || return nothing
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

contraction_inverse_rule(::ParametricQuantumProduct, relations) = false

function contraction_inverse_rule(rule, relations)
    lhs, rhs, premises = quantum_rule_parts(rule)
    isempty(premises) && rhs isa Number && is_concrete_scalar(rhs) && isone(rhs) || return false
    lhs isa CanonicalExpr && lhs.method === (*) && length(lhs.arguments) == 2 || return false
    left, right = lhs.arguments
    involution = false
    op = if left.method === adjoint && isequal(only(left.arguments), right)
        right
    elseif right.method === adjoint && isequal(only(right.arguments), left)
        left
    elseif left.method === identity && same_quantum_rule_form(left, right)
        involution = true
        left
    else
        return false
    end
    op.method === identity || return false
    map = only(op.arguments)
    map isa CanonicalLeaf || return false
    role = canonical_role(map.space)
    role isa OperatorRole || return false
    involution && !permitted(map, SelfAdjoint(role.pairing), relations) && return false
    return contraction_declared_unitary(map, role) ||
           permitted(map, Unitary(role.pairing, role.pairing), relations)
end

function contraction_rules_only(products, actions, commutators, adjoints)
    isempty(commutators) && all(pair -> pair isa Pair && isequal(first(pair), last(pair)), adjoints) || return false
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

function contraction_single_operator_rules(scope)
    return all(quantum_bindings(scope)) do algebra
        prepared = prepared_quantum_rules(algebra)
        prepared.contraction && return true
        return !isempty(prepared.commutators) && isempty(algebra.identities) &&
               contraction_rules_only(algebra.products, algebra.actions, (), algebra.adjoints)
    end
end

function contraction_cache(steps, values=new_basis_cache())
    return (atoms=Dict{JointReductionKey,Any}(), adjoints=Dict{JointReductionKey,Any}(),
            actions=Dict{Tuple{JointReductionKey,JointReductionKey},Any}(),
            overlaps=Dict{Tuple{JointReductionKey,JointReductionKey},Any}(), work=Ref(steps), values)
end

function contraction_words!(words, factors, systems)
    foreach(empty!, words)
    for factor in factors
        system = only(canonical_expression_systems(factor))
        slot = findfirst(item -> isequal(item, system), systems)
        push!(words[slot], factor)
    end
    return words
end

# Evaluate concrete scalar paths directly when every factor and local reduction
# is supported. The ordinary simplifier handles unresolved or scoped paths.
function contract_quantum_scalar(expr, scope, relations, steps, values=new_basis_cache())
    empty_quantum_relations(relations) || return nothing
    expr.method in ((+), (*)) || return nothing
    systems = canonical_expression_systems(expr)
    isempty(systems) && return nothing
    single_operator = !contraction_rules_only(scope)
    single_operator && !contraction_single_operator_rules(scope) && return nothing
    endpoints = quantum_endpoint_data(expr)
    isempty(endpoints.inputs) && isempty(endpoints.outputs) || return nothing
    cache = contraction_cache(steps, values)
    terms = contraction_terms(expr, false, false, cache, relations)
    terms === nothing && return nothing
    rules = map(system -> contraction_basis_rules(scope, system), systems)
    words = [CanonicalExpr[] for _ in systems]
    result = 0
    for (coefficient, factors) in terms
        contraction_words!(words, factors, systems)
        for (word, local_rules) in zip(words, rules)
            isempty(word) && continue
            if single_operator
                # Commutator rules can influence a word only when at least
                # two local operator factors are present. The ordinary rule
                # path still handles longer words in these algebras.
                2 <= length(word) <= 3 && contraction_bra(first(word), cache, relations) &&
                    contraction_atom(last(word), cache, relations) isa KetRole || return nothing
            end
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

contraction_bra(term, cache, relations) =
    term.method === adjoint && contraction_atom(only(term.arguments), cache, relations) isa KetRole

function contract_trace_word(word, boundary, rules, scope, cache, relations)
    cut = findlast(term -> contraction_bra(term, cache, relations), word)
    if cut === nothing
        all(quantum_identity_operand, word) || return nothing
        return trace_dimension(boundary, scope, relations, 0)
    end
    # Moving the suffix across a rank-one dyad needs a bounded adjoint on
    # that side. Factors on the ket side act only on its finite-dimensional range.
    if cut < length(word) && !trace_finite((boundary,), scope, relations)
        for index in cut+1:length(word)
            factor = word[index]
            factor.method === adjoint || contraction_adjoint(factor, cache, relations) !== nothing ||
                return nothing
        end
    end
    rotated = vcat(view(word, cut:length(word)), view(word, 1:cut-1))
    return contract_local_word(rotated, rules, cache, relations)
end

function direct_trace_terms(A, distribute, max_terms, cache, relations)
    terms = QuantumContractionTerm[]
    branches = A.method === (+) ? A.arguments : (A,)
    limit = distribute ? max(1, max_terms) : 1
    distributed = false
    for branch in branches
        reduced = contraction_terms(branch, false, false, cache, relations, limit)
        reduced === nothing && return nothing
        distributed |= length(reduced) > 1
        distributed && length(reduced) > max_terms - length(terms) && return nothing
        append!(terms, reduced)
    end
    return terms
end

function direct_retained_trace(words, weights, retained, scope, relations, simplify_result)
    result = CanonicalExpr[]
    for (word, weight) in zip(words, weights)
        weight = reduce_exact_scalar(weight, relations)
        iszero(weight) || push!(result, weighted_quantum_word(weight, word))
    end
    if isempty(result)
        identities = map(boundary -> ordered_identity(boundary, relations), retained)
        return retain_joint_scope(typed_ordered_zero(identities, relations), scope)
    end
    expr = retain_joint_scope(ordered_sum(result, scope), scope)
    simplify_result || return expr
    reduced = simplify_quantum(expr, expr.algebra, relations, algebra_step_budget(1000))
    return collect_coefficients(reduced, relations)
end

function direct_trace_declarations(algebra)
    return all(prepared_quantum_rules(algebra).traces) do (word, _)
        # Primitive declarations cannot match any dyad or identity this
        # contraction handles. Composite declarations still need lookup.
        word.method === identity && !quantum_identity_operand(word)
    end
end

function direct_trace_rules(scope, terms, cache, relations)
    contraction_rules_only(scope) && return true
    all(terms) do (_, word)
        all(word) do factor
            contraction_bra(factor, cache, relations) ||
                contraction_atom(factor, cache, relations) isa KetRole
        end
    end || return false
    # Pure dyad words contain no operator atoms on which these products act.
    return all(quantum_bindings(scope)) do algebra
        contraction_rules_only((), algebra.actions, algebra.commutators, algebra.adjoints) || return false
        return all(algebra.products) do rule
            rule isa ParametricQuantumProduct && return false
            lhs, _, _ = quantum_rule_parts(rule)
            lhs isa CanonicalExpr && lhs.method === (*) &&
                all(factor -> contraction_atom(factor, cache, relations) isa OperatorRole, lhs.arguments)
        end
    end
end

# Direct contraction is limited to fully validated, concrete paths. Keep
# unresolved traces and algebra-specific trace rules in the general evaluator.
function contract_quantum_trace(A, boundaries, retained, relations, max_terms; distribute=false)
    empty_quantum_relations(relations) || return nothing
    scope = A.algebra
    all(direct_trace_declarations, quantum_bindings(scope)) || return nothing
    cache = contraction_cache(1000)
    terms = direct_trace_terms(A, distribute, max_terms, cache, relations)
    terms === nothing && return nothing
    direct_trace_rules(scope, terms, cache, relations) || return nothing

    systems = canonical_expression_systems(A)
    exposed = map(systems) do system
        index = findfirst(boundary -> isequal(system, boundary.space), boundaries)
        return index === nothing ? nothing : boundaries[index]
    end
    kept = map(retained) do boundary
        findfirst(system -> isequal(system, boundary.space), systems)
    end
    rules = map(system -> contraction_basis_rules(scope, system), systems)
    words = [CanonicalExpr[] for _ in systems]
    retained_words = Vector{CanonicalExpr}[]
    weights = Number[]
    positions = Dict{OrderedQuantumWord,Int}()
    identities = Dict{Int,CanonicalExpr}()
    result = 0
    simplify_result = false

    for (coefficient, factors) in terms
        contraction_words!(words, factors, systems)
        for (slot, word) in pairs(words)
            boundary = exposed[slot]
            if !isempty(word) && contraction_bra(first(word), cache, relations)
                value = contract_local_word(word, rules[slot], cache, relations)
                value isa Number || return nothing
                coefficient *= value
                empty!(word)
            end
            if boundary === nothing
                isempty(word) || return nothing
            elseif !(slot in kept)
                value = isempty(word) ? trace_dimension(boundary, scope, relations, 0) :
                        contract_trace_word(word, boundary, rules[slot], scope, cache, relations)
                value isa Number || return nothing
                coefficient *= value
            end
        end

        if isempty(retained)
            result += coefficient
        elseif !iszero(coefficient)
            factors = CanonicalExpr[]
            for slot in kept
                word = words[slot]
                if isempty(word)
                    neutral = get!(identities, slot) do
                        ordered_identity(exposed[slot], relations)
                    end
                    push!(factors, neutral)
                else
                    for factor in word
                        push!(factors, factor.algebra isa JointAlgebra ? strip_quantum_scope(factor) : factor)
                    end
                    simplify_result |= length(word) > 1 &&
                        !(length(word) == 2 && contraction_bra(last(word), cache, relations) &&
                          contraction_atom(first(word), cache, relations) isa KetRole)
                end
            end
            position = get!(positions, OrderedQuantumWord(factors), length(retained_words) + 1)
            if position > length(retained_words)
                push!(retained_words, factors)
                push!(weights, coefficient)
            else
                weights[position] += coefficient
            end
        end
    end

    isempty(retained) && return reduce_exact_scalar(result, relations)
    return direct_retained_trace(retained_words, weights, retained,
                                 trace_retained_scope(scope, retained), relations, simplify_result)
end
