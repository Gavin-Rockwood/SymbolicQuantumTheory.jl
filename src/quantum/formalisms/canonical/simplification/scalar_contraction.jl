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

function atomic_contraction_action(reduced, ket, cache, relations, steps)
    reduced === nothing && return nothing
    if reduced.method === identity
        atom = quantum_leaf(reduced)
        atom !== nothing && atom.method === zero && return (coefficient=0, state=ket, steps, unary=false)
    end
    coefficient, state = quantum_ket_coefficient(reduced, relations)
    target = contraction_atom(state, cache, relations)
    source = contraction_atom(ket, cache, relations)
    target isa KetRole && source isa KetRole && isequal(target.system, source.system) &&
        isequal(target.pairing, source.pairing) && declared_contraction_number(coefficient, relations) ||
        return nothing
    return (; coefficient, state, steps, unary=reduced.method === (-))
end

function basis_ket_action(operator, ket, rules, relations, cache)
    for rule in rules
        if rule isa BoundParametricBasisAction
            path = unchecked_quantum_product(operator, ket)
            reduced = quantum_rule_candidate(path, rule, relations, cache.values)
            reduced === nothing && continue
            return atomic_contraction_action(reduced, ket, cache, relations, 1)
        end
        rule isa BasisActionRule || continue
        rule.operator === nothing && continue
        same_form = same_quantum_rule_form(operator, rule.operator)
        same_form || isequal(rule.operator, operator) || continue
        labels = basis_ket_labels(ket, rule)
        labels === nothing && continue
        direct = rule.direct && same_form
        value = basis_action_value(rule, labels, cache.values, relations)
        value === nothing && continue
        concrete = direct ? concrete_basis_action(rule, ket, value) : nothing
        if concrete !== nothing
            coefficient, state = concrete
            steps = (rule.eigen || value isa CanonicalExpr && value.method === (*)) && isone(coefficient) ? 2 : 1
            return (; coefficient, state, steps)
        end
        path = operator * ket
        reduced = quantum_rule_candidate(path, path => basis_action_expression(rule, value, ket), relations)
        reduced === nothing && continue
        return atomic_contraction_action(reduced, ket, cache, relations, 1)
    end
    return nothing
end

function weighted_basis_ket(action, relations)
    coefficient, ket = reduce_exact_scalar(action.coefficient, relations), action.state
    iszero(coefficient) && return CanonicalExpr(canonical_zero(only(ket.arguments).space))
    return isone(coefficient) ? ket : basis_literal(coefficient) * ket
end

empty_quantum_relations(relations) = isempty(relations.assumptions) && isempty(relations.equations) &&
                                     isempty(relations.rules)

function contraction_action(operator, ket, rules, cache, relations)
    return get!(cache.actions, (JointReductionKey(operator), JointReductionKey(ket))) do
        quantum_identity_operand(operator) && return (1, ket, false)
        action = basis_ket_action(operator, ket, rules, relations, cache)
        return action === nothing ? nothing : (action.coefficient, action.state, get(action, :unary, false))
    end
end

function scoped_contraction_overlap(left, right, role, relations)
    isempty(relations.equations) && return nothing
    has_canonical_equation = any(relations.equations) do equation
        equation.left isa CanonicalExpr || equation.right isa CanonicalExpr
    end
    if has_canonical_equation
        pair = unchecked_quantum_product(lazy_quantum_adjoint(left), right)
        replacement = quantum_scalar_relation(pair, relations)
        if replacement !== nothing
            weight = known_quantum_coefficient(replacement, relations)
            declared_contraction_number(weight, relations) && return weight
        end
    end
    has_pairing_equation = any(relations.equations) do equation
        any((equation.left, equation.right)) do value
            value isa Point && value.method === evaluate
        end
    end
    has_pairing_equation || return nothing
    a, b = canonical_ket_vector(left, relations), canonical_ket_vector(right, relations)
    (a === nothing || b === nothing) && return nothing
    subject = native_pairing_subject(a, b, role.system, role.pairing, relations)
    isempty(domain_conditions(subject, relations)) || return nothing
    weight = related_quantum_scalar(subject, relations)
    return declared_contraction_number(weight, relations) ? weight : nothing
end

function contraction_overlap(left, right, rules, cache, relations)
    return get!(cache.overlaps, (JointReductionKey(left), JointReductionKey(right))) do
        role = contraction_atom(left, cache, relations)
        other = contraction_atom(right, cache, relations)
        role isa KetRole && other isa KetRole && isequal(role.system, other.system) &&
            isequal(role.pairing, other.pairing) || return nothing
        scoped = scoped_contraction_overlap(left, right, role, relations)
        scoped === nothing || return scoped
        for rule in rules
            overlap = if rule isa SpectralOverlapRule
                spectral_overlap(rule, left, right, relations, cache.values)
            elseif rule isa BasisOverlapRule
                value = basis_overlap_value(rule, left, right, relations)
                value !== nothing && !declared_contraction_number(value, relations) && return nothing
                value
            elseif rule isa BasisActionRule
                rule.operator === nothing ? basis_rule_overlap(rule, left, right) : nothing
            else
                pair = unchecked_quantum_product(lazy_quantum_adjoint(left), right)
                replacement = quantum_rule_candidate(pair, rule, relations, cache.values)
                if replacement !== nothing
                    weight = known_quantum_coefficient(replacement, relations)
                    return declared_contraction_number(weight, relations) ? weight : nothing
                end
                nothing
            end
            if overlap !== nothing
                weight = related_quantum_scalar(overlap, relations)
                return declared_contraction_number(weight, relations) ? weight : nothing
            end
        end
        lhs, rhs = only(left.arguments), only(right.arguments)
        if lhs.method === ket_from_vector && rhs.method === ket_from_vector
            value = basis_pairing_value(only(lhs.arguments), only(rhs.arguments), role.system, role.pairing)
            value === nothing || return value
        end
        return isequal(left, right) && permitted(lhs, Isometry(pairing_data(ComplexField()), role.pairing), relations) ? 1 : nothing
    end
end

declared_contraction_number(value, relations) =
    contraction_number(value) || (value isa Number && !is_concrete_scalar(value) &&
        belongs(value, ComplexField(), relations) && isempty(domain_conditions(value, relations)))

function declared_basis_suffix(word, lower, stop, ket, rules, relations, cache, zero_ket, formal;
                               formal_only=false)
    # In each family, an exact whole-word match precedes proper suffixes.
    whole = lower == 1 && stop == length(word) - 1
    starts = whole ? Iterators.flatten(((lower,), stop:-1:(lower + 1))) : (stop:-1:lower)
    families = formal_only ? (true,) : formal ? (true, false) : (false,)
    for preferred in families
        for start in starts, rule in rules
            if rule isa BoundParametricBasisAction
                start == stop || continue
                formal && symbolic_basis_action(rule) != preferred && continue
                path = unchecked_quantum_product(word[stop], ket)
                reduced = quantum_rule_candidate(path, rule, relations, cache.values)
                reduced === nothing && continue
                zero_ket && return (start, 0, ket, false)
                action = atomic_contraction_action(reduced, ket, cache, relations, 1)
                action === nothing && return nothing
                return (start, action.coefficient, action.state, action.unary)
            end
            if !(rule isa BasisActionRule)
                rule isa Union{BasisOverlapRule,SpectralOverlapRule} && continue
                formal && preferred && continue
                width = stop - start + 2
                quantum_rule_width(rule, *) == width || continue
                args = ntuple(i -> i == width ? ket : word[start+i-1], width)
                quantum_span_matches(rule, args) || continue
                path = unchecked_quantum_product(args...)
                reduced = quantum_rule_candidate(path, rule, relations, cache.values)
                reduced === nothing && continue
                zero_ket && return (start, 0, ket, false)
                action = atomic_contraction_action(reduced, ket, cache, relations, 1)
                action === nothing && return nothing
                return (start, action.coefficient, action.state, action.unary)
            end
            rule.operator !== nothing || continue
            formal && symbolic_basis_action(rule) != preferred && continue
            operator = rule.operator
            factors = operator.method === (*) ? operator.arguments : (operator,)
            length(factors) == stop - start + 1 || continue
            all(same_quantum_rule_form(word[i], factor)
                for (i, factor) in zip(start:stop, factors)) || continue
            labels = basis_ket_labels(ket, rule)
            labels === nothing && continue
            (rule.direct || symbolic_basis_action(rule)) || return nothing
            zero_ket && return (start, 0, ket, false)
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
            return (start, coefficient, state, false)
        end
    end
    return nothing
end

function first_declared_symbolic_adjoint(word, rules, start, stop, relations)
    first_formal = stop + 1
    for i in start:stop
        atom = word[i]
        atom.method === adjoint || continue
        # The atomic declaration classified boundedness when preparing
        # the rule. Unknown adjoints belong to the general path.
        matching = findfirst(rules) do rule
            if rule isa BoundParametricBasisAction
                return symbolic_basis_action(rule) &&
                       bind_operator_pattern((;), rule.rule.pattern, atom, atom.algebra, relations) !== nothing
            end
            rule isa BasisActionRule && (rule.direct || rule.symbolic) &&
                rule.operator !== nothing && same_quantum_rule_form(atom, rule.operator)
        end
        matching === nothing && return nothing
        symbolic_basis_action(rules[matching]) && (first_formal = min(first_formal, i))
    end
    return first_formal
end

function declared_basis_overlap(bra, ket, rules, relations, cache)
    key = (JointReductionKey(bra), JointReductionKey(ket))
    return get!(cache.overlaps, key) do
        role, other = contraction_atom(bra, cache, relations), contraction_atom(ket, cache, relations)
        role isa KetRole && other isa KetRole && isequal(role.system, other.system) &&
            isequal(role.pairing, other.pairing) || return nothing
        scoped = scoped_contraction_overlap(bra, ket, role, relations)
        scoped === nothing || return scoped
        return declared_local_overlap(bra, ket, rules, relations, cache.values)
    end
end

function declared_local_overlap(bra, ket, rules, relations, values)
    for rule in rules
        overlap = if rule isa BasisOverlapRule
            basis_overlap_value(rule, bra, ket, relations)
        elseif rule isa BasisActionRule && rule.operator === nothing
            basis_rule_overlap(rule, bra, ket)
        elseif rule isa SpectralOverlapRule
            spectral_overlap(rule, bra, ket, relations, values)
        else
            nothing
        end
        if overlap !== nothing
            weight = related_quantum_scalar(overlap, relations)
            return declared_contraction_number(weight, relations) ? weight : nothing
        end
    end
    return nothing
end

# The declared basis path can act on a formal adjoint of an unbounded atom.
# Its domain is certified by the local word reducer, rather than requiring
# the atom to admit a full-space adjoint before forming the word.
function declared_contraction_adjoint(expr, cache, relations)
    role = contraction_atom(expr, cache, relations)
    role === nothing && return false
    leaf = only(expr.arguments)
    !has_restricted_domain(leaf) || return false
    role isa KetRole || return true
    # The ket declaration already fixes its bounded map and pairings.
    data = bounded_data(leaf.space)
    return data !== nothing && isequal(data.source_pairing, pairing_data(ComplexField())) &&
           isequal(data.target_pairing, role.pairing)
end

contraction_inverse_rule(::Union{ParametricQuantumProduct,IndexedQuantumRelation}, relations) = false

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

function contraction_cache(steps, values=new_basis_cache(); counters=nothing)
    return (atoms=Dict{JointReductionKey,Any}(), adjoints=Dict{JointReductionKey,Any}(),
            actions=Dict{Tuple{JointReductionKey,JointReductionKey},Any}(),
            overlaps=Dict{Tuple{JointReductionKey,JointReductionKey},Any}(), work=Ref(steps), logical=Ref(0), values, counters)
end

function contraction_slot(factor, systems)
    support = canonical_expression_systems(factor)
    length(support) == 1 || return nothing
    for i in eachindex(systems)
        isequal(only(support), systems[i]) && return i
    end
    return nothing
end

function contraction_words!(words, factors, systems)
    foreach(empty!, words)
    for factor in factors
        slot = contraction_slot(factor, systems)
        slot === nothing || push!(words[slot], factor)
    end
    return words
end

contraction_bra(term, cache, relations) =
    term.method === adjoint && contraction_atom(only(term.arguments), cache, relations) isa KetRole

function contraction_bra_action(operator, ket, rules, cache, relations)
    dual = operator.method === adjoint ? only(operator.arguments) :
           contraction_adjoint(operator, cache, relations)
    dual !== nothing && return contraction_action(dual, ket, rules, cache, relations)

    # A declared action on the actual ket can certify a dual application
    # even when the operator has no established bounded adjoint.
    declared_contraction_adjoint(operator, cache, relations) || return nothing
    dual = lazy_quantum_adjoint(operator)
    result = declared_basis_suffix((dual, ket), 1, 1, ket, rules, relations, cache, false, true;
                                   formal_only=true)
    result === nothing && return nothing
    _, weight, state, unary = result
    return weight, state, unary
end

# Contract the factors between successive scalar boundaries of one
# system. A ket can remain at the left boundary, a bra at the right,
# or both can survive as a rank-one operator.
function contract_local_word(word, rules, cache, relations; declared=false)
    scale = 1
    unary = false
    residual = ()
    start = 1
    while start <= length(word)
        bra = contraction_bra(word[start], cache, relations) ? only(word[start].arguments) : nothing
        lower = start + (bra !== nothing)
        stop = lower
        while stop <= length(word) && !(contraction_atom(word[stop], cache, relations) isa KetRole)
            stop += 1
        end
        if stop > length(word)
            # An open bra acts on the remaining operators by duality.
            bra === nothing && return nothing
            for i in lower:length(word)
                action = contraction_bra_action(word[i], bra, rules, cache, relations)
                action === nothing && return nothing
                cache.logical[] += 1
                weight, bra = action
                scale = contraction_product(scale, conj(weight))
                scale === nothing && return nothing
            end
            residual = (residual..., lazy_quantum_adjoint(bra))
            break
        end
        ket = word[stop]
        start = stop + 1
        stop -= 1
        # A bounded adjoint next to the bra can act on its underlying ket.
        while !declared && bra !== nothing && lower <= stop && word[lower].method === adjoint
            operator = only(word[lower].arguments)
            action = contraction_action(operator, bra, rules, cache, relations)
            action === nothing && break
            cache.logical[] += 1
            weight, bra = action
            scale = contraction_product(scale, conj(weight))
            scale === nothing && return nothing
            lower += 1
        end
        formal = declared ? first_declared_symbolic_adjoint(word, rules, lower, stop, relations) : stop + 1
        formal === nothing && return nothing
        zero_ket = false
        while stop >= lower
            if declared
                cache.work[] -= 3
                cache.work[] >= 0 || return nothing
                action = declared_basis_suffix(word, lower, stop, ket, rules, relations,
                                               cache, zero_ket, stop >= formal)
                action === nothing && return nothing
                index, weight, ket, sign_written = action
                stop = index - 1
            else
                action = contraction_action(word[stop], ket, rules, cache, relations)
                action === nothing && return nothing
                weight, ket, sign_written = action
                stop -= 1
            end
            cache.logical[] += 1
            unary |= sign_written
            zero_ket |= iszero(weight)
            scale = contraction_product(scale, weight)
            scale === nothing && return nothing
        end
        if bra === nothing
            isempty(residual) || return nothing
            residual = (ket,)
        elseif !zero_ket
            overlap = declared ? declared_basis_overlap(bra, ket, rules, relations, cache) :
                      contraction_overlap(bra, ket, rules, cache, relations)
            overlap isa Number || return nothing
            cache.logical[] += 1
            scale = contraction_product(scale, overlap)
            scale === nothing && return nothing
        end
    end
    if unary && isequal(scale, -1) && length(residual) == 1 && only(residual).method !== adjoint
        return 1, (-only(residual),)
    end
    return scale, residual
end

function contraction_arithmetic(operation, a, b)
    if is_concrete_scalar(a) && is_concrete_scalar(b)
        result = exact_basis_scalar(a) && exact_basis_scalar(b) ?
                 operation(basis_widen(a), basis_widen(b)) : operation(a, b)
        return isfinite(result) ? basis_coordinate(result) : nothing
    end
    return operation(a, b)
end

function contraction_product(a, b)
    isone(a) && return b
    isone(b) && return a
    (iszero(a) || iszero(b)) && return 0
    return contraction_arithmetic(*, a, b)
end

# The only systems that can contract are those containing a ket or its
# adjoint. A product with disjoint supports is already in tensor form.
function contraction_systems!(systems, expr)
    if expr.method === identity
        atom = only(expr.arguments)
        if atom isa CanonicalLeaf && canonical_role(atom) isa KetRole
            system = only(canonical_expression_systems(expr))
            system in systems || push!(systems, system)
        end
        return false
    end
    shared = false
    count = 0
    is_product = expr.method === (*)
    support_size = length(canonical_expression_systems(expr))
    for child in expr.arguments
        child isa CanonicalExpr || continue
        count += length(canonical_expression_systems(child))
        shared |= is_product && count > support_size
        shared && length(systems) > 1 && return true
        shared |= contraction_systems!(systems, child)
    end
    return shared
end

# Select capabilities independently for each algebra. Operator products
# and commutators do not interfere with pure inner and outer products.
function contraction_mode(algebra, relations)
    contraction_rules_only(algebra) && return :ordinary
    algebra === nothing && return :ordinary
    has_symbolic_basis_actions(algebra) && return :declared
    contraction_single_operator_rules(algebra) && return :single
    rules = prepared_quantum_rules(algebra).actions
    any(rule -> !(rule isa Union{BasisOverlapRule,SpectralOverlapRule}) &&
                !(rule isa BasisActionRule && rule.operator === nothing), rules) && return :declared
    return :overlap
end

function contract_system_word(word, rules, mode, cache, relations)
    length(word) == 1 && return (1, (only(word),))
    operators = mode === :ordinary ? 0 : count(word) do factor
        !contraction_bra(factor, cache, relations) &&
            !(contraction_atom(factor, cache, relations) isa KetRole)
    end
    declared = mode === :declared && operators > 0
    if !declared && mode !== :ordinary
        operators <= (mode === :single ? 1 : 0) || return nothing
    end
    cache.work[] -= length(word)
    cache.work[] >= 0 || return nothing
    length(word) == 2 && return contract_local_word(word, rules, cache, relations; declared)
    key = Tuple(JointReductionKey(factor) for factor in word)
    entry = get(cache.words, key, nothing)
    if entry === nothing
        before = cache.work[]
        before_logical = cache.logical[]
        value = contract_local_word(word, rules, cache, relations; declared)
        value === nothing && return nothing
        cache.words[key] = (value, before - cache.work[], cache.logical[] - before_logical)
        return value
    end
    observe_cache_hit!(cache.counters)
    value, spent, logical = entry
    cache.work[] -= spent
    cache.logical[] += logical
    return cache.work[] >= 0 ? value : nothing
end

function closed_contraction_word(word, rules, cache, relations)
    reduced = contract_local_word(word, rules, cache, relations)
    return reduced === nothing || !isempty(last(reduced)) ? nothing : first(reduced)
end

function contract_trace_word(word, rotated, boundary, rules, scope, cache, relations)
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
    empty!(rotated)
    append!(rotated, @view word[cut:end])
    append!(rotated, @view word[1:cut-1])
    return closed_contraction_word(rotated, rules, cache, relations)
end

function direct_trace_declarations(algebra)
    return all(prepared_quantum_rules(algebra).traces) do (word, _)
        # Primitive declarations cannot match any dyad or identity this
        # contraction handles. Composite declarations still need lookup.
        word.method === identity && !quantum_identity_operand(word)
    end
end

function direct_trace_rules(scope, word, cache, relations)
    contraction_rules_only(scope) && return true
    all(word) do factor
        contraction_bra(factor, cache, relations) ||
            contraction_atom(factor, cache, relations) isa KetRole
    end || return false
    # These product rules require operators and cannot change a pure dyad.
    return all(quantum_bindings(scope)) do algebra
        contraction_rules_only((), algebra.actions, algebra.commutators, algebra.adjoints) || return false
        return all(algebra.products) do rule
            rule isa Union{ParametricQuantumProduct,IndexedQuantumRelation} && return false
            lhs, _, _ = quantum_rule_parts(rule)
            lhs isa CanonicalExpr && lhs.method === (*) &&
                all(factor -> contraction_atom(factor, cache, relations) isa OperatorRole, lhs.arguments)
        end
    end
end

same_trace_boundary(left, right) = left === right || isequal(left, right)
trace_retains(state, boundary) = any(other -> same_trace_boundary(boundary, other), state.retained)
trace_factor_supports(factors, system) =
    any(item -> any(other -> same_trace_boundary(system, other),
                    canonical_expression_systems(last(item))), factors)

function trace_contraction_components(factors, weight, boundaries, state, pending, depth, sink)
    (; cache, context) = state
    (; scope, relations) = context
    cache.work[] -= length(factors)
    cache.work[] >= 0 || return nothing
    workspace = contraction_workspace(cache, depth)
    components = contraction_components!(workspace, factors, cache.systems)
    retained = nothing
    normalize = false
    for (index, component) in pairs(components)
        isempty(component) && continue
        source = empty!(workspace.source)
        for position in component
            push!(source, (position, factors[position]))
        end
        slot = workspace.component_slots[index]
        exposed = if slot > 0
            system = cache.systems.spaces[slot]
            filter(boundary -> same_trace_boundary(system, boundary.space), boundaries)
        else
            filter(boundary -> trace_factor_supports(source, boundary.space), boundaries)
        end
        alternative = contraction_sum_position(source)
        if alternative != 0 && length(component) == length(factors) && length(exposed) == length(boundaries)
            # No surrounding component needs this intermediate sum as a
            # factor. Send its alternatives to the existing accumulator.
            return trace_contraction_alternatives(source, alternative, weight, boundaries,
                                                  state, pending, depth, sink)
        end
        reduced = trace_contraction_component(source, slot, exposed, alternative, state, pending, depth)
        reduced === nothing && return nothing
        scale, word, simplify_word = reduced
        weight = contraction_product(weight, scale)
        weight === nothing && return nothing
        if !isempty(word)
            retained === nothing && (retained = CanonicalExpr[])
            append!(retained, word)
        end
        normalize |= simplify_word
    end
    for boundary in boundaries
        slot = contraction_system_index!(cache.systems, boundary.space)
        get(workspace.positions, slot, 0) != 0 && continue
        if trace_retains(state, boundary)
            retained === nothing && (retained = CanonicalExpr[])
            push!(retained, ordered_identity(boundary, relations))
        else
            dimension = trace_dimension(boundary, scope, relations, 0)
            dimension isa Number || return nothing
            weight = contraction_product(weight, dimension)
            weight === nothing && return nothing
        end
    end
    # Compose retained local words in the exposed boundary order.
    retained === nothing && return sink(weight, (), normalize)
    if length(state.retained) > 1 && length(retained) > 1
        sort!(retained; alg=Base.Sort.MergeSort, by=factor ->
            findfirst(boundary -> boundary.space in canonical_expression_systems(factor), state.retained))
    end
    return sink(weight, retained, normalize)
end

function trace_contraction_alternatives(source, index, weight, boundaries, state, pending, depth, sink)
    state.distribute || return nothing
    (; cache, context) = state
    (; scope, relations) = context
    sum, transposed = contraction_sum_factor(last(source[index]))
    return visit_contraction_alternatives(source, index, sum, transposed, weight, cache, scope,
                                          relations, pending, depth; implicit_identities=true) do factors, scale, active
        trace_contraction_components(factors, scale, boundaries, state, active, depth + 1, sink)
    end
end

function trace_contraction_component(source, slot, boundaries, index, state, pending, depth)
    (; cache, context) = state
    (; scope, relations) = context
    if index != 0
        exposed = filter(boundary -> trace_retains(state, boundary), boundaries)
        sink = TraceContractionSink(exposed, relations)
        visited = trace_contraction_alternatives(source, index, 1, boundaries, state, pending, depth, sink)
        visited === nothing && return nothing
        sink.accumulator === nothing && return sink.scalar, (), false
        expression = retained_contraction_result(sink.accumulator, exposed, scope, relations)
        return 1, (expression,), sink.normalize
    end

    slot > 0 || return nothing
    word = empty!(contraction_workspace(cache, depth).word)
    append!(word, (last(item) for item in source))
    all(factor -> contraction_word_atom(factor, :ordinary, cache, relations), word) || return nothing
    local_scope = quantum_algebra_for(scope, cache.systems.spaces[slot])
    state.rules_only || direct_trace_rules(local_scope, word, cache, relations) || return nothing
    _, rules = contraction_system_data(cache, scope, slot, relations)
    boundary = isempty(boundaries) ? nothing : only(boundaries)
    if contraction_bra(first(word), cache, relations)
        coefficient = closed_contraction_word(word, rules, cache, relations)
        coefficient isa Number || return nothing
        boundary === nothing && return coefficient, (), false
        if trace_retains(state, boundary)
            return coefficient, (ordered_identity(boundary, relations),), false
        end
        dimension = trace_dimension(boundary, scope, relations, 0)
        dimension isa Number || return nothing
        scale = contraction_product(coefficient, dimension)
        return scale === nothing ? nothing : (scale, (), false)
    end
    boundary === nothing && return nothing
    if !trace_retains(state, boundary)
        while length(state.rotations) < depth
            push!(state.rotations, CanonicalExpr[])
        end
        coefficient = contract_trace_word(word, state.rotations[depth], boundary, rules, scope, cache, relations)
        return coefficient isa Number ? (coefficient, (), false) : nothing
    end
    factors = map(word) do factor
        factor.algebra isa JointAlgebra ? strip_quantum_scope(factor) : factor
    end
    normalize = length(word) > 1 &&
        !(length(word) == 2 && contraction_bra(last(word), cache, relations) &&
          contraction_atom(first(word), cache, relations) isa KetRole)
    return 1, factors, normalize
end

mutable struct TraceContractionSink{A,R}
    accumulator::A
    relations::R
    scalar::Number
    normalize::Bool
end

function TraceContractionSink(retained, relations)
    accumulator = isempty(retained) ? nothing : WeightedQuantumTerms{OrderedQuantumWord,Vector{CanonicalExpr}}()
    return TraceContractionSink(accumulator, relations, 0, false)
end

function (sink::TraceContractionSink)(weight, word, normalize)
    if sink.accumulator === nothing
        scalar = iszero(sink.scalar) ? weight : contraction_arithmetic(+, sink.scalar, weight)
        scalar === nothing && return nothing
        sink.scalar = scalar
    else
        add_retained_contraction!(sink.accumulator, weight, word, sink.relations) || return nothing
        sink.normalize |= normalize
    end
    return true
end

function add_retained_contraction!(accumulator, weight, retained, relations)
    iszero(weight) && return true
    if length(retained) == 1 && only(retained).method === (+)
        for term in only(retained).arguments
            coefficient, word = ordered_weight_and_word(term, relations)
            coefficient isa Number || return false
            scale = contraction_product(weight, coefficient)
            scale === nothing && return false
            add_retained_contraction!(accumulator, scale, word, relations) || return false
        end
        return true
    end
    return accumulate_weight!(accumulator, OrderedQuantumWord(retained), weight, retained,
                              (a, b) -> contraction_arithmetic(+, a, b)) != 0
end

function retained_contraction_result(accumulator, retained, scope, relations)
    local_scope = trace_retained_scope(scope, retained)
    result = CanonicalExpr[]
    for (weight, word) in accumulator.entries
        weight = reduce_exact_scalar(weight, relations)
        iszero(weight) || push!(result, weighted_quantum_word(weight, word))
    end
    if isempty(result)
        identities = map(boundary -> ordered_identity(boundary, relations), retained)
        return retain_joint_scope(typed_ordered_zero(identities, relations), local_scope)
    end
    return retain_joint_scope(ordered_sum(result, local_scope), local_scope)
end

function trace_contraction_term_count(expr, limit, transposed=false)
    method = expr.method
    if method === (+)
        total = 0
        for term in expr.arguments
            count = trace_contraction_term_count(term, limit - total, transposed)
            count === nothing && return nothing
            total += count
        end
        return total
    elseif method === (*)
        total = 1
        for factor in expr.arguments
            count = trace_contraction_term_count(factor, div(limit, total), transposed)
            count === nothing && return nothing
            total *= count
        end
        return total
    elseif method === (-) || (method === adjoint && !transposed)
        return trace_contraction_term_count(only(expr.arguments), limit, transposed || method === adjoint)
    end
    return limit >= 1 ? 1 : nothing
end

function direct_trace_expansion_admitted(A, distribute, max_terms)
    branches = A.method === (+) ? A.arguments : (A,)
    !distribute && return true
    # A written outer sum requires no expansion and does not spend max_terms.
    expanded = false
    remaining = Int(min(max_terms, typemax(Int)))
    for branch in branches
        terms = trace_contraction_term_count(branch, max(1, remaining))
        terms === nothing && return false
        expanded |= terms > 1
        remaining -= terms
        expanded && remaining < 0 && return false
    end
    return true
end

function direct_trace_assumptions(A, relations)
    systems = canonical_expression_systems(A)
    return all(relations.assumptions) do entry
        subject = entry.subject
        subject isa CanonicalExpr || return true
        return !any(in(systems), canonical_expression_systems(subject))
    end
end

# Trace chooses cyclic and existence rules. The ordinary contraction traversal
# supplies the ordered factors, shared components and streamed alternatives.
function contract_quantum_trace(A, boundaries, retained, relations, max_terms; distribute=false,
                                context=trace_simplification_context(A, relations, max_terms))
    isempty(relations.equations) && isempty(relations.rules) || return nothing
    direct_trace_assumptions(A, relations) || return nothing
    scope = A.algebra
    all(direct_trace_declarations, quantum_bindings(scope)) || return nothing
    direct_trace_expansion_admitted(A, distribute, max_terms) || return nothing
    context = nested_simplification_context(context; scope, relations)
    cache = (; contraction_cache(1000, context.values; counters=context.counters)...,
             systems=ContractionSystems(), workspaces=ContractionWorkspace[],
             coefficients=Dict{JointReductionKey,Union{Nothing,Number}}())
    state = (; cache, context, retained, distribute, rules_only=contraction_rules_only(scope),
              rotations=Vector{CanonicalExpr}[])
    sink = TraceContractionSink(retained, relations)
    branches = A.method === (+) ? A.arguments : (A,)
    for (index, branch) in enumerate(branches)
        pending = length(branches) - index
        length(branches) > 1 && observe_branches!(cache.counters, 1, pending + 1)
        factors = empty!(contraction_workspace(cache, 1).factors)
        weight = contraction_factors!(factors, branch, false, cache, relations)
        weight === nothing && return nothing
        value = trace_contraction_components(factors, weight, boundaries,
                                             state, pending, 1, sink)
        value === nothing && return nothing
    end
    isempty(retained) && return reduce_exact_scalar(sink.scalar, relations)
    result = retained_contraction_result(sink.accumulator, retained, scope, relations)
    sink.normalize || return result
    local_context = nested_simplification_context(context; scope=result.algebra, relations)
    return collect_coefficients(simplify_quantum(result, local_context; unwrap_scalar=false), relations)
end
