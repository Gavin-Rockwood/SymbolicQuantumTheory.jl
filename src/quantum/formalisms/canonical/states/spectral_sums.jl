# Use the actual family declaration for a ket, including its space and scope.
function ket_declaration(state, scope=state.algebra)
    state.method === identity || return nothing
    atom = only(state.arguments)
    atom isa CanonicalLeaf && canonical_role(atom) isa KetRole || return nothing
    label = canonical_label(atom)
    label isa BasisKetLabel || return nothing
    algebra = quantum_algebra_for(scope, canonical_role(atom).system)
    family = declared_label_family(algebra, label)
    family === nothing && return nothing
    return (; family, labels=basis_indices(label), algebra)
end

function spectral_action(operator, state::CanonicalExpr)
    member = ket_declaration(state)
    member === nothing && return nothing
    family = member.family
    family.orthonormal && family.completeness || return nothing
    domains = family.index_domains
    isempty(domains) && return nothing
    basis = BoundQuantumFamily(family, member.algebra)
    return sum(keys(domains), values(domains)) do labels...
        target = basis(labels...)
        target * target' * operator * state
    end
end

function collect_family_domains!(matches, expr, scope, indices)
    if expr.method !== identity
        for term in expr.arguments
            term isa CanonicalExpr && collect_family_domains!(matches, term, scope, indices)
        end
        return matches
    end
    member = ket_declaration(expr, scope)
    member === nothing && return matches
    domains = values(member.family.index_domains)
    for (pos, label) in pairs(member.labels)
        any(isequal(label), indices) || continue
        isempty(domains) && throw(ArgumentError("the state family needs an explicit sum domain"))
        axis = domains[pos]
        if axis isa Function && !isequal(indices[1:min(pos-1,end)], member.labels[1:pos-1])
            throw(ArgumentError("dependent domains require preceding indices in declaration order"))
        end
        source = (member.family.reference, member.family.space, pos)
        if haskey(matches, label)
            isequal(first(matches[label]), source) ||
                throw(ArgumentError("an index shared by different families requires an explicit domain"))
        else
            matches[label] = source => axis
        end
    end
    return matches
end

function family_sum_domains(expr, indices)
    matches = collect_family_domains!(Dict{Symbolics.Num,Pair}(), expr, expr.algebra, indices)
    isempty(matches) && return nothing
    all(index -> haskey(matches, index), indices) ||
        throw(ArgumentError("specify a domain for every index outside the state family"))
    return map(index -> last(matches[index]), indices)
end

# Only a one-to-one enumeration of the declared labels constitutes a
# resolution. In particular, equal cardinality does not justify a shift.
function complete_sum_axis(expected, actual)
    expected isa Function && return expected === actual
    actual isa Tuple && !allunique(actual) && return false
    isequal(expected, actual) && return true
    if expected isa Union{FamilyRange,AbstractRange} && actual isa Union{FamilyRange,AbstractRange}
        return isequal(basis_domain_key(expected), basis_domain_key(actual))
    elseif actual isa Tuple && basis_domain_size(expected) == length(actual)
        return all(x -> concrete_sum_membership(expected, x) === true, actual)
    end
    return false
end

function sum_covers_member(held, member)
    domains = values(member.family.index_domains)
    isequal(member.labels, held.indices) && length(domains) == length(held.domains) || return false
    return all(complete_sum_axis(a, b) for (a, b) in zip(domains, held.domains))
end

function spectral_sum_value(held, body, relations)
    body isa CanonicalExpr && body.method === (*) || return nothing
    weight, word = ordered_weight_and_word(body, relations)
    length(word) in (2, 3) || return nothing
    ket, bra = word[1], word[2]
    bra.method === adjoint && isequal(ket, only(bra.arguments)) || return nothing
    member = ket_declaration(ket, body.algebra)
    member === nothing && return nothing
    family = member.family
    family.orthonormal && isequal(member.labels, held.indices) || return nothing
    full = sum_covers_member(held, member)
    if length(word) == 3
        target = ket_declaration(last(word), body.algebra)
        target !== nothing && isequal(family.reference, target.family.reference) &&
            isequal(family.space, target.family.space) || return nothing
        any(in(free_indices(last(word))), held.indices) && return nothing
        membership = full ? true : sum_target_membership(held, target.labels, relations)
        membership === nothing && return nothing
        state = last(word)
        membership === false && return typed_ordered_zero((state,), relations)
        value = substitute_sum_scalars(weight, Dict(zip(held.indices, target.labels)))
        return simplify(value * state, relations)
    end
    full && family.completeness || return nothing
    if is_scalar_unit(weight)
        return retain_joint_scope(ordered_identity(family_boundary(family), relations), body.algebra)
    end
    for rule in member.algebra.actions
        rule isa BasisActionRule && rule.eigen || continue
        labels = basis_ket_labels(ket, rule)
        labels === nothing && continue
        value = basis_action_value(rule, labels, nothing, relations)
        isequal(weight, value) && return retain_joint_scope(rule.operator, body.algebra)
    end
    return nothing
end

# Preserve private dummy variables even when the applied state contains
# a free index with the same displayed name.
function Base.:*(held::BoundQuantumSum, state::CanonicalExpr)
    summand = (labels...) -> held.summand(labels...) * state
    return BoundQuantumSum(summand, held.names, held.domains, held.indices)
end

function collect_eigen_indices!(indices, raw)
    TermInterface.iscall(raw) || return indices
    if TermInterface.operation(raw) isa EigenvalueSymbol
        union!(indices, Symbolics.Num.(Symbolics.get_variables(raw)))
    else
        foreach(arg -> collect_eigen_indices!(indices, arg), TermInterface.arguments(raw))
    end
    return indices
end

show_sum_domain_plain(io, axis::EigenLabelSet) = print(io, "labels(", axis.reference.name, ")")
show_sum_domain(io, axis::EigenLabelSet, name) =
    print(io, raw"\mathcal{I}_{", latex_label(axis.reference.name), "}")
