lower_quantum_action_rule(rule, space) = lower_quantum_rule(rule, :action, space)

prepare_quantum_action_rule(rule::Union{Pair,RewriteRule}, space) =
    prepare_fixed_quantum_rule(rule, :action, space)
prepare_quantum_action_rule(rule, space) = (rule, lower_quantum_action_rule(rule, space))

struct BasisActionRule
    space::AbstractSpace
    family
    operator::Union{Nothing,CanonicalExpr}
    build
    eigen::Bool
    direct::Bool
end

function prepare_basis_action(family, operator)
    family isa DeclaredBasisFamily && family.states !== nothing || return false
    operator === nothing && return true
    isempty(family.properties) || return false
    op = operator.method === adjoint ? only(operator.arguments) : operator
    op.method === identity || return false
    map = only(op.arguments)
    map isa Map && map.method === identity || return false
    role = canonical_role(map.space)
    basis = canonical_role(family.states)
    role isa OperatorRole && isequal(role.system, basis.system) && isequal(role.pairing, basis.pairing) ||
        return false
    isequal(domain(map), role.system) && isequal(codomain(map), role.system) &&
        isempty(domain_conditions(map)) && islinear(map, ComplexField()) || return false
    return operator.method !== adjoint || isbounded(map; source_pairing=role.pairing, target_pairing=role.pairing)
end

function BasisActionRule(space, family, operator, build, eigen=false)
    return BasisActionRule(space, family, operator, build, eigen, prepare_basis_action(family, operator))
end

function basis_rules(space, family, actions)
    rules = map(actions) do entry
        operator, build, eigen = entry isa Pair ? (first(entry), last(entry), false) : entry
        quantum_role(operator) === :operator ||
            throw(ArgumentError("basis actions require a canonical operator"))
        check_quantum_system(operator, space)
        return BasisActionRule(space, family, operator, build, eigen)
    end
    if family isa DeclaredBasisFamily
        family.reference.kind === :eigenfamily && !any(rule -> rule.eigen, rules) &&
            throw(ArgumentError("an eigenfamily requires at least one @eigen law"))
        family.normalized || return rules
    end
    return (rules..., BasisActionRule(space, family, nothing, nothing))
end

function basis_ket_labels(value, rule::BasisActionRule)
    value isa CanonicalExpr && value.method === identity || return nothing
    map = only(value.arguments)
    map isa Map && map.method === identity && canonical_role(map.space) isa KetRole ||
        return nothing
    isequal(codomain(map), rule.space) || return nothing
    label = only(map.arguments)
    label isa BasisKetLabel || return nothing
    labels = basis_indices(label)
    matches = try
        basis_ket_matches(rule.family, map, value, labels)
    catch error
        error isa Union{ArgumentError,DomainError} || rethrow()
        return nothing
    end
    return matches ? labels : nothing
end

function known_distinct_basis_label(left, right)
    isequal(left, right) && return false
    if left isa Number && right isa Number
        difference = Symbolics.value(left - right)
        return difference isa Number && is_concrete_scalar(difference) && !iszero(difference)
    end
    return left isa Symbol || right isa Symbol
end

function basis_labels_overlap(left, right)
    isequal(left, right) && return 1
    length(left) == length(right) || return nothing
    return any(known_distinct_basis_label(a, b) for (a, b) in zip(left, right)) ? 0 : nothing
end

function basis_rule_overlap(rule, left, right)
    a = basis_ket_labels(left, rule)
    a === nothing && return nothing
    b = basis_ket_labels(right, rule)
    b === nothing && return nothing
    family = rule.family
    if family isa DeclaredBasisFamily && !family.orthonormal
        return family.normalized && isequal(a, b) ? 1 : nothing
    end
    return basis_labels_overlap(a, b)
end

function match_basis_action(rule::BasisActionRule, expr)
    expr isa CanonicalExpr && expr.method === (*) && length(expr.arguments) >= 2 ||
        return nothing
    arguments = expr.arguments
    if rule.operator === nothing
        length(arguments) == 2 || return nothing
        bra = first(arguments)
        bra.method === adjoint || return nothing
        overlap = basis_rule_overlap(rule, only(bra.arguments), last(arguments))
        return overlap === nothing ? nothing : (overlap,)
    end
    operator = length(arguments) == 2 ? first(arguments) : foldl(*, arguments[1:end-1])
    return isequal(operator, rule.operator) ? basis_ket_labels(last(arguments), rule) : nothing
end

new_basis_cache() = Tuple{BasisActionRule,Tuple,Any}[]

function basis_action_value(rule, labels, cache, relations=Relations())
    if cache !== nothing
        for (previous_rule, previous_labels, value) in cache
            rule === previous_rule && labels === previous_labels && return value
        end
    end
    value = rule.build(labels...)
    if rule.eigen
        checked_eigenvalue(value, false)
        family = rule.family
        if value isa Complex && is_concrete_scalar(value) && !iszero(imag(value)) &&
           family isa DeclaredBasisFamily && (family.normalized || family.reference.kind === :eigenfamily)
            operator = generate_map(rule.operator, relations)
            role = canonical_role(operator.space)
            checked_eigenvalue(value, permitted(operator, SelfAdjoint(role.pairing), relations))
        end
    end
    cache === nothing || push!(cache, (rule, labels, value))
    return value
end

function basis_action_expression(rule, value, ket)
    rule.eigen || return value
    is_additive_zero(value) && return 0
    return value * ket
end

function basis_action_result(rule::BasisActionRule, labels, ket=nothing, cache=nothing, relations=Relations())
    rule.operator === nothing && return only(labels)
    value = basis_action_value(rule, labels, cache, relations)
    state = rule.eigen && ket === nothing && !is_additive_zero(value) ? rule.family(labels...) : ket
    return basis_action_expression(rule, value, state)
end

function quantum_rule_candidate(value, rule::BasisActionRule, relations, cache)
    labels = match_basis_action(rule, value)
    labels === nothing && return nothing
    result = basis_action_result(rule, labels, last(value.arguments), cache, relations)
    result === nothing && return nothing
    return quantum_rule_candidate(value, value => result, relations)
end

struct SpectralOverlapRule
    space::Union{Nothing,AbstractSpace}
    entries::Tuple
end

function spectral_overlap_rule(actions, space)
    eigen = filter(rule -> rule isa BasisActionRule && rule.eigen, actions)
    isempty(eigen) && return nothing
    family = first(eigen).family
    if family isa DeclaredBasisFamily && family.reference.kind === :basis &&
       all(rule -> rule.family === family, eigen)
        return nothing
    end
    entries = map(rule -> (rule, generate_map(rule.operator)), eigen)
    return SpectralOverlapRule(space, entries)
end

function distinct_spectral_values(left, right, relations)
    isequal(left, right) && return false
    any(value -> value isa Number && is_concrete_scalar(value) && !isfinite(value), (left, right)) && return false
    isempty(domain_conditions(left, relations)) && isempty(domain_conditions(right, relations)) || return false
    difference = evaluate(addition(ComplexField()),
                          (conjugated_scalar(left, relations), vector_negative(ComplexField(), right)), relations)
    return condition_status(Assumption(difference, Nonzero()), relations) === Established
end

function spectral_overlap(rule::SpectralOverlapRule, left, right, relations, cache=nothing)
    left.method === identity && right.method === identity || return nothing
    a, b = only(left.arguments), only(right.arguments)
    a isa Map && b isa Map || return nothing
    p, q = canonical_role(a.space), canonical_role(b.space)
    p isa KetRole && q isa KetRole && isequal(p.system, q.system) && isequal(p.pairing, q.pairing) || return nothing
    isempty(domain_conditions(a, relations)) && isempty(domain_conditions(b, relations)) || return nothing
    for (left_rule, A) in rule.entries
        left_labels = basis_ket_labels(left, left_rule)
        left_labels === nothing && continue
        isequal(domain(A), p.system) && isequal(codomain(A), p.system) &&
            isempty(domain_conditions(A, relations)) && permitted(A, SelfAdjoint(p.pairing), relations) || continue
        for (right_rule, B) in rule.entries
            same_quantum_rule_form(left_rule.operator, right_rule.operator) || continue
            isequal(domain(B), p.system) && isempty(domain_conditions(B, relations)) || continue
            right_labels = basis_ket_labels(right, right_rule)
            right_labels === nothing && continue
            left_value = basis_action_value(left_rule, left_labels, cache, relations)
            right_value = basis_action_value(right_rule, right_labels, cache, relations)
            distinct_spectral_values(left_value, right_value, relations) && return 0
        end
    end
    return nothing
end

quantum_rule_width(::SpectralOverlapRule, method) = method === (*) ? 2 : 0

function quantum_rule_candidate(value, rule::SpectralOverlapRule, relations, cache)
    value.method === (*) && length(value.arguments) == 2 || return nothing
    bra, ket = value.arguments
    bra.method === adjoint || return nothing
    overlap = spectral_overlap(rule, only(bra.arguments), ket, relations, cache)
    overlap === nothing && return nothing
    return quantum_rule_candidate(value, value => overlap, relations)
end

quantum_rule_candidate(value, rule::SpectralOverlapRule, relations) =
    quantum_rule_candidate(value, rule, relations, nothing)

function lowered_basis_ket(point)
    point isa Union{Point,Map} && point.method === evaluate || return nothing
    map, input = point.arguments
    input isa Number && isone(input) || return nothing
    canonical_role(map.space) isa KetRole || return nothing
    return CanonicalExpr(map)
end

function core_basis_candidate(value, rule, operator_map)
    value isa Union{Point,Map} && value.method === evaluate || return nothing
    map, input = value.arguments
    if rule.operator !== nothing
        isequal(map, operator_map) || return nothing
        ket = lowered_basis_ket(input)
        return ket === nothing ? nothing : rule.operator * ket
    end
    return core_basis_overlap(map, input, rule.space)
end

function core_basis_overlap(map, input, space)
    map.method === inner_product && (space === nothing || isequal(first(map.arguments), space)) || return nothing
    left, right = block_values(map, input, map.signature.spaces, Relations())
    bra, ket = lowered_basis_ket(left), lowered_basis_ket(right)
    bra === nothing || ket === nothing ? nothing : adjoint(bra) * ket
end

function lower_quantum_action_rule(rule::SpectralOverlapRule, space)
    matcher = ScopedParametricMatcher() do value, relations
        value isa Union{Point,Map} && value.method === evaluate || return nothing
        map, input = value.arguments
        candidate = core_basis_overlap(map, input, rule.space)
        candidate === nothing && return nothing
        bra, ket = candidate.arguments
        overlap = spectral_overlap(rule, only(bra.arguments), ket, relations)
        return overlap === nothing ? nothing : (overlap,)
    end
    return ParametricRule(matcher, identity), nothing
end

function lifted_basis_candidate(value, rule)
    value isa Map && value.method === (∘) || return nothing
    factors = composition_factors(value)
    length(factors) >= 2 || return nothing
    ket = CanonicalExpr(last(factors))
    basis_ket_labels(ket, rule) === nothing && return nothing
    candidate = rule.operator * ket
    return isequal(generate_map(candidate), value) ? candidate : nothing
end

function lower_basis_match(rule, candidate, value, lifted, relations=Relations())
    candidate === nothing && return nothing
    labels = match_basis_action(rule, candidate)
    labels === nothing && return nothing
    rhs = basis_action_result(rule, labels, last(candidate.arguments), nothing, relations)
    rhs === nothing && return nothing
    compiled = try
        lower_quantum_rule(candidate => rhs, :action, rule.space)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
    selected = lifted ? last(compiled) : first(compiled)
    selected !== nothing && isequal(selected.from, value) || return nothing
    return (selected.to,)
end

function lower_quantum_action_rule(rule::BasisActionRule, space)
    space === nothing || isequal(space, rule.space) ||
        throw(DimensionMismatch("basis rules require the quantum algebra's system"))
    operator_map = rule.operator === nothing ? nothing : generate_map(rule.operator)
    direct_match = (value, relations) ->
        lower_basis_match(rule, core_basis_candidate(value, rule, operator_map), value, false, relations)
    lifted_match = (value, relations) ->
        lower_basis_match(rule, lifted_basis_candidate(value, rule), value, true, relations)
    direct = ParametricRule(basis_rule_matcher(rule, direct_match), identity)
    lifted = rule.operator === nothing ? nothing : ParametricRule(basis_rule_matcher(rule, lifted_match), identity)
    return direct, lifted
end

basis_rule_matcher(rule, matcher) = rule.eigen ? ScopedParametricMatcher(matcher) : value -> matcher(value, Relations())
