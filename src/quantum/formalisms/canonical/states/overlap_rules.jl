struct BasisOverlapRule
    target::DeclaredBasisFamily
    source::DeclaredBasisFamily
    target_matcher::BasisActionRule
    source_matcher::BasisActionRule
    rows::Tuple
    cols::Tuple
    data::Tuple
end

function BasisOverlapRule(target, source, rows, cols, data)
    a = BasisActionRule(target.space, target, nothing, nothing)
    b = BasisActionRule(source.space, source, nothing, nothing)
    return BasisOverlapRule(target, source, a, b, rows, cols, data)
end

function declared_basis_overlap(algebra, target, source)
    for rule in algebra.actions
        rule isa BasisOverlapRule || continue
        row, col = rule.target.reference.name, rule.source.reference.name
        target === row && source === col && return rule, false
        target === col && source === row && return rule, true
    end
    return nothing
end

freeze_overlap_capture(data) = data
freeze_overlap_capture(data::AbstractMatrix) =
    Tuple(Tuple(data[i, j] for j in axes(data, 2)) for i in axes(data, 1))

function basis_overlap_entry(rule::BasisOverlapRule, row::Tuple, col::Tuple)
    i = findfirst(isequal(row), rule.rows)
    j = findfirst(isequal(col), rule.cols)
    return i === nothing || j === nothing ? nothing : rule.data[i][j]
end

function basis_overlap_value(rule::BasisOverlapRule, left, right, relations)
    a = basis_ket_labels(left, rule.target_matcher)
    if a !== nothing
        b = basis_ket_labels(right, rule.source_matcher)
        b === nothing && return nothing
        return basis_overlap_entry(rule, a, b)
    end
    b = basis_ket_labels(left, rule.source_matcher)
    b === nothing && return nothing
    a = basis_ket_labels(right, rule.target_matcher)
    a === nothing && return nothing
    value = basis_overlap_entry(rule, a, b)
    return value === nothing ? nothing : conjugated_scalar(value, relations)
end

quantum_rule_width(::BasisOverlapRule, method) = method === (*) ? 2 : 0

function quantum_rule_candidate(value, rule::BasisOverlapRule, relations)
    value.method === (*) && length(value.arguments) == 2 || return nothing
    bra, ket = value.arguments
    bra.method === adjoint || return nothing
    overlap = basis_overlap_value(rule, only(bra.arguments), ket, relations)
    overlap === nothing && return nothing
    return quantum_rule_candidate(value, value => overlap, relations)
end

function lower_quantum_action_rule(rule::BasisOverlapRule, space)
    space === nothing || isequal(rule.target.space, space) ||
        throw(DimensionMismatch("overlap rules require the quantum algebra's system"))
    pairing = canonical_role(rule.target.states).pairing
    matcher = ScopedParametricMatcher() do value, relations
        value isa Union{Point,Map} && value.method === evaluate || return nothing
        map, input = value.arguments
        candidate = core_basis_overlap(map, input, rule.target.space)
        candidate === nothing && return nothing
        isequal(pairing_data(rule.target.space, map), pairing) || return nothing
        bra, ket = candidate.arguments
        overlap = basis_overlap_value(rule, only(bra.arguments), ket, relations)
        return overlap === nothing ? nothing : (normalize_quantum_scalar(overlap),)
    end
    return ParametricRule(matcher, identity), nothing
end
