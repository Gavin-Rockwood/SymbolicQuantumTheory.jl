struct OperatorFamilyPattern
    name::Symbol
    indices::Tuple
    adjointed::Bool
end

OperatorFamilyPattern(name, indices) = OperatorFamilyPattern(name, indices, false)

struct ParametricQuantumProduct{F}
    patterns::Tuple
    build::F
end

struct ParametricQuantumAdjoint{F}
    pattern::OperatorFamilyPattern
    build::F
end

struct ParametricBasisAction{F}
    pattern::OperatorFamilyPattern
    build::F
end

struct BoundParametricBasisAction{R,F}
    rule::R
    family::F
    space::AbstractSpace
end

function equal_family_parameter(a, b)
    isequal(a, b) && return true
    a isa Number && b isa Number || return false
    return iszero(basis_reduce(a - b))
end

function equal_family_parameter(a, b, relations)
    equal_family_parameter(a, b) && return true
    a isa Number && b isa Number || return false
    is_concrete_scalar(a) && is_concrete_scalar(b) && return false
    return any(relations.equations) do equation
        isequal(a, equation.left) && isequal(b, equation.right) ||
            isequal(a, equation.right) && isequal(b, equation.left)
    end
end

function operator_family_atom(expr, adjointed)
    if adjointed
        expr.method === adjoint || return nothing
        expr = only(expr.arguments)
    end
    expr.method === identity || return nothing
    value = only(expr.arguments)
    value isa CanonicalLeaf && value.method === identity || return nothing
    label = canonical_label(value)
    label isa OperatorFamilyLabel || return nothing
    canonical_role(value) isa OperatorRole && !has_restricted_domain(value) &&
        isempty(own_domain_requirements(value)) || return nothing
    return label
end

function bind_operator_pattern(bindings, pattern, expr, scope=expr.algebra, relations=Relations())
    label = operator_family_atom(expr, pattern.adjointed)
    label === nothing && return nothing
    operator_family_name(label) === pattern.name || return nothing
    systems = canonical_expression_systems(expr)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(scope, only(systems))
    algebra === nothing && return nothing
    families = get(getfield(algebra, :_members), :operator_families, (;))
    family = get(families, pattern.name, nothing)
    family !== nothing && isequal(family.reference, label.reference) || return nothing
    operand = pattern.adjointed ? only(expr.arguments) : expr
    isequal(only(operand.arguments).space, family.operators) || return nothing
    indices = operator_family_indices(label)
    length(pattern.indices) == length(indices) || return nothing
    for (slot, index) in zip(pattern.indices, indices)
        if slot isa Symbol
            if haskey(bindings, slot)
                equal_family_parameter(getproperty(bindings, slot), index, relations) || return nothing
            else
                bindings = merge(bindings, NamedTuple{(slot,)}((index,)))
            end
        else
            equal_family_parameter(slot, index, relations) || return nothing
        end
    end
    return bindings
end

function bind_operator_patterns(patterns, terms, scope, relations=Relations())
    length(patterns) == length(terms) || return nothing
    bindings = (;)
    for (pattern, term) in zip(patterns, terms)
        bindings = bind_operator_pattern(bindings, pattern, term, scope, relations)
        bindings === nothing && return nothing
    end
    return bindings
end

function normalize_parameterized_rhs(expr::CanonicalExpr, relations)
    if expr.method === identity
        atom = only(expr.arguments)
        atom isa Number || return expr
        value = reduce_exact_scalar(atom, relations)
        return isequal(value, atom) ? expr : CanonicalExpr(identity, (value,), expr.algebra)
    end
    arguments = map(term -> normalize_parameterized_rhs(term, relations), expr.arguments)
    return arguments === expr.arguments ? expr : CanonicalExpr(expr.method, arguments, expr.algebra)
end

function parameterized_rule_rhs(lhs, result, relations)
    result === nothing && return nothing
    rhs = normalize_parameterized_rhs(as_quantum_expression(result), relations)
    same_joint_endpoints(lhs, rhs) ||
        throw(DimensionMismatch("parameterized quantum rules must preserve endpoints"))
    full_quantum_operator_domain(rhs) && symbolic_basis_result_domain(rhs, relations) ||
        throw(ArgumentError("parameterized quantum rule output must have an unrestricted, verified domain"))
    return retain_joint_scope(rhs, lhs.algebra)
end

function family_identity_match(left, right)
    isequal(left, right) && return true
    left.method === identity && right.method === identity || return false
    a, b = only(left.arguments), only(right.arguments)
    a isa CanonicalLeaf && b isa CanonicalLeaf && a.method === identity && b.method === identity &&
        isequal(a.space, b.space) || return false
    x, y = only(a.arguments), only(b.arguments)
    if x isa BasisKetLabel && y isa BasisKetLabel
        isequal(basis_reference(x), basis_reference(y)) || return false
        xs, ys = basis_indices(x), basis_indices(y)
    elseif x isa OperatorFamilyLabel && y isa OperatorFamilyLabel
        isequal(x.reference, y.reference) || return false
        xs, ys = operator_family_indices(x), operator_family_indices(y)
    else
        return false
    end
    return length(xs) == length(ys) && all(pair -> equal_family_parameter(pair...), zip(xs, ys))
end

function equivalent_family_atoms(expr)
    atoms = [expr]
    index = 1
    while index <= length(atoms)
        atom = atoms[index]
        for algebra in quantum_bindings(expr.algebra), identity in algebra.identities
            equivalent = if family_identity_match(atom, identity.left)
                identity.right
            elseif family_identity_match(atom, identity.right)
                identity.left
            else
                continue
            end
            any(candidate -> family_identity_match(candidate, equivalent), atoms) && continue
            push!(atoms, retain_joint_scope(equivalent, expr.algebra))
        end
        index += 1
    end
    return atoms
end

function checked_quantum_identities(identities, space)
    entries = identities isa Equation ? (identities,) : quantum_entries(identities)
    for identity in entries
        identity isa Equation && identity.left isa CanonicalExpr && identity.right isa CanonicalExpr ||
            throw(ArgumentError("quantum identities require an equation between canonical expressions"))
        same_joint_endpoints(identity.left, identity.right) ||
            throw(DimensionMismatch("quantum identities must preserve endpoints"))
        if space !== nothing
            check_quantum_system(identity.left, space)
            check_quantum_system(identity.right, space)
        end
        identity.left.algebra === nothing && identity.right.algebra === nothing ||
            throw(ArgumentError("quantum identities must be declared on unbound expressions"))
        full_quantum_operator_domain(identity.left) && full_quantum_operator_domain(identity.right) &&
            symbolic_basis_result_domain(identity.left, Relations()) &&
            symbolic_basis_result_domain(identity.right, Relations()) ||
            throw(ArgumentError("quantum identities cannot discard unresolved domain conditions"))
    end
    for identity in entries
        current = identity.right
        for _ in eachindex(entries)
            target = findfirst(entry -> !family_identity_match(entry.left, entry.right) &&
                                        family_identity_match(current, entry.left), entries)
            target === nothing && break
            current = entries[target].right
            family_identity_match(current, identity.right) &&
                throw(ArgumentError("quantum identities enter a directed cycle"))
        end
    end
    return entries
end

function quantum_identity_at_node(expr, algebra)
    for identity in algebra.identities
        family_identity_match(expr, identity.left) || continue
        family_identity_match(expr, identity.right) && continue
        return retain_joint_scope(identity.right, expr.algebra)
    end
    return nothing
end

function declared_family_selfadjoint(expr)
    operator_family_atom(expr, false) === nothing && return nothing
    value = only(expr.arguments)
    role = canonical_role(value)
    return permitted(value, SelfAdjoint(role.pairing), Relations()) ? expr : nothing
end

function parameterized_gram_factor(left, right, relations)
    family_operator = left.method === adjoint ? right : left
    operator_family_atom(family_operator, false) === nothing && return nothing
    if left.method === adjoint
        isequal(only(left.arguments), right) || return nothing
        left = right
        required = Isometry
    elseif right.method === adjoint
        isequal(left, only(right.arguments)) || return nothing
        required = Coisometry
    else
        required = Unitary
    end
    map = only(left.arguments)
    role = canonical_role(map)
    permitted(map, required(role.pairing, role.pairing), relations) || return nothing
    if required === Unitary
        partner = formal_adjoint(left, left.algebra)
        partner === nothing && return nothing
        family_identity_match(partner, right) || return nothing
    end
    return CanonicalExpr(canonical_identity(role.system; pairing=role.pairing, relations))
end
