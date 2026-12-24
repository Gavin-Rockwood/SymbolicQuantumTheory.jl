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

parameterized_scalar(value, relations) = value isa Number ? reduce_exact_scalar(value, relations) : value

function normalize_parameterized_rhs(expr::CanonicalExpr, relations, normalize_scalar=parameterized_scalar)
    if expr.method === identity
        atom = only(expr.arguments)
        atom isa ScalarValue || return expr
        value = normalize_scalar(atom, relations)
        return isequal(value, atom) ? expr : CanonicalExpr(identity, (value,), expr.algebra)
    end
    arguments = map(term -> normalize_parameterized_rhs(term, relations, normalize_scalar), expr.arguments)
    arguments === expr.arguments && return expr
    replacement = expr.method === (^) ? rebuild_canonical_power(arguments...) :
                  CanonicalExpr(expr.method, arguments, expr.algebra)
    return retain_joint_scope(replacement, expr.algebra)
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

function family_identity_match(left, right, relations=Relations())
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
    return length(xs) == length(ys) &&
           all(pair -> equal_family_parameter(pair..., relations), zip(xs, ys))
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
        operand = only(left.arguments)
        operator_family_atom(operand, false) !== nothing &&
            family_identity_match(operand, right, relations) || return nothing
        left = right
        required = Isometry
    elseif right.method === adjoint
        operand = only(right.arguments)
        operator_family_atom(operand, false) !== nothing &&
            family_identity_match(left, operand, relations) || return nothing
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

# Products store one pattern word. Brackets and equalities store two.
struct IndexedQuantumRelation{F,G,D<:Tuple}
    kind::Symbol
    patterns::Tuple
    build::F
    guard::G
    denominators::D
    declaration::String
end

function indexed_relation_algebra(value, rule, scope)
    systems = canonical_expression_systems(value)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(scope, only(systems))
    algebra === nothing && return nothing
    prepared = prepared_quantum_rules(algebra)
    rules = rule.kind === :product ? prepared.products : prepared.commutators
    return any(candidate -> candidate === rule, rules) ? algebra : nothing
end

function indexed_relation_denominators(checks, bindings, relations)
    for check in checks
        valid = try
            degree = check.exponent === nothing ? nothing :
                     indexed_relation_scalar(check.exponent(bindings), relations)
            if degree !== nothing && degree isa Number &&
               condition_status(Assumption(degree, Nonnegative()), relations) === Established
                continue
            end
            if degree isa Real && is_concrete_scalar(degree) && isfinite(degree) && degree >= 0
                continue
            end
            value = check.denominator(bindings)
            # An operator power may remain held until its exponent is known.
            if value isa CanonicalExpr && degree isa Number && !is_concrete_scalar(degree)
                continue
            end
            value isa ScalarValue && isempty(domain_conditions(value, relations)) &&
                indexed_relation_nonzero(indexed_relation_scalar(value, relations), relations)
        catch error
            error isa Union{MethodError,DomainError,DivideError,OverflowError} || rethrow()
            false
        end
        valid || return false
    end
    return true
end

function indexed_relation_nonzero(value, relations)
    if value isa Number && is_concrete_scalar(value)
        return isfinite(value) && !iszero(value)
    end
    return condition_status(Assumption(value, Nonzero()), relations) === Established
end

function indexed_relation_build(rule, bindings)
    try
        return rule.build(bindings)
    catch error
        # Symbolic rational construction may be unavailable even with a
        # proved denominator. Keep the original word in that case.
        error isa Union{DomainError,DivideError,OverflowError} ||
            (error isa MethodError && error.f === (//)) || rethrow()
        return nothing
    end
end

function indexed_relation_guard(guard, bindings, relations)
    guard === nothing && return true
    # Guards compare mathematical labels. Widen exact labels only during
    # the comparison so an intermediate difference cannot wrap.
    indices = map(index -> index isa Union{Integer,Rational} ? big(index) : index, bindings)
    indexed_relation_denominators(guard.denominators, indices, relations) || return false
    left, right = try
        guard.left(indices), guard.right(indices)
    catch error
        error isa Union{MethodError,DomainError,DivideError,OverflowError} || rethrow()
        return false
    end
    isempty(domain_conditions(left, relations)) && isempty(domain_conditions(right, relations)) ||
        return false
    comparison = guard.comparison
    left, right = related_quantum_scalar(left, relations), related_quantum_scalar(right, relations)
    if left isa Number && right isa Number && is_concrete_scalar(left) && is_concrete_scalar(right)
        isfinite(left) && isfinite(right) || return false
        comparison === :(==) && return left == right
        comparison === :(!=) && return left != right
        left isa Real && right isa Real || return false
        comparison === :> && return left > right
        comparison === :< && return left < right
        comparison === :>= && return left >= right
        comparison === :<= && return left <= right
        return false
    end
    if comparison === :(==)
        return equal_family_parameter(left, right, relations)
    end
    left isa Number && right isa Number || return false
    property = if comparison === :(!=)
        Nonzero()
    elseif comparison in (:>, :<)
        Positive()
    elseif comparison in (:>=, :<=)
        Nonnegative()
    else
        return false
    end
    compare(a, b) = indexed_difference_status(comparison in (:<, :<=) ? b - a : a - b,
                                               property, relations)
    status = compare(left, right)
    status === Unresolved || return status === Established
    empty_quantum_relations(relations) && return false

    # A repeated binder can reverse the written argument of abs. Try its
    # equivalent spelling before leaving the guard unresolved.
    reflected_left = reflected_indexed_absolute(left)
    reflected_right = reflected_indexed_absolute(right)
    established = false
    for (a, b) in ((reflected_left, right), (left, reflected_right), (reflected_left, reflected_right))
        (a === nothing || b === nothing) && continue
        status = compare(a, b)
        status === Contradicted && return false
        established |= status === Established
    end
    return established
end

function indexed_difference_status(difference, property, relations)
    difference = reduce_exact_scalar(difference, relations)
    status = condition_status(Assumption(difference, property), relations)
    # Scalar Relations(positive=...) records nonnegativity and nonzero.
    if status === Unresolved && property == Positive() &&
       condition_status(Assumption(difference, Nonnegative()), relations) === Established &&
       condition_status(Assumption(difference, Nonzero()), relations) === Established
        return Established
    end
    return status
end

function reflected_indexed_absolute(value)
    value isa Symbolics.Num || return nothing
    raw = Symbolics.value(value)
    SymbolicUtils.iscall(raw) && SymbolicUtils.operation(raw) === abs || return nothing
    reflected = abs(basis_reduce(-Symbolics.wrap(only(SymbolicUtils.arguments(raw)))))
    return isequal(reflected, value) ? nothing : reflected
end

indexed_relation_factors(expr) = expr.method === (*) ? expr.arguments : (expr,)

function indexed_relation_matches_word(bindings, patterns, terms, scope, relations)
    length(patterns) == length(terms) || return false
    return all(zip(patterns, terms)) do (pattern, term)
        bind_operator_pattern(bindings, pattern, term, scope, relations) !== nothing
    end
end

function indexed_relation_bindings(rule, head, tail, algebra, relations)
    left, right = rule.patterns
    source = indexed_relation_factors(head)
    target = indexed_relation_factors(tail)
    if rule.kind === :equality
        bindings = bind_operator_patterns(left, source, algebra, relations)
        bindings === nothing && return nothing
        indexed_relation_matches_word(bindings, right, target, algebra, relations) || return nothing
        return bindings
    end
    bindings = bind_operator_patterns((left..., right...), source, algebra, relations)
    bindings === nothing && return nothing
    split = length(left)
    same_rewrite_order(target, (source[split+1:end]..., source[1:split]...)) || return nothing
    return bindings
end

# Registered indexed rules only act on established, unrestricted paths.
# Explicit formal adjoints still need their ordinary boundedness evidence.
function indexed_relation_domain(expr, relations; formal=false)
    if expr.method === identity
        value = only(expr.arguments)
        return indexed_relation_finite(value) && isempty(domain_conditions(value, relations))
    elseif expr.method === adjoint
        return (formal && operator_family_atom(expr, true) !== nothing) || total_quantum_path_syntax(expr, relations)
    elseif expr.method === (^)
        base, exponent = expr.arguments
        exponent.method === identity || return false
        value = only(exponent.arguments)
        isempty(domain_conditions(value, relations)) || return false
        degree = scalar_raw(indexed_relation_scalar(value, relations))
        return degree isa Integer && !(degree isa Bool) && degree >= 0 &&
               indexed_relation_domain(base, relations; formal)
    end
    return expr.method in ((+), (*), (-)) && all(term -> indexed_relation_domain(term, relations; formal), expr.arguments)
end

indexed_relation_finite(value) = true
indexed_relation_finite(value::Number) = !is_concrete_scalar(value) || isfinite(value)
indexed_relation_finite(value::Union{Point,ScalarQuotient}) =
    all(indexed_relation_finite, value.arguments)

function indexed_scalar_result(value, scalar, relations)
    boundaries = quantum_endpoint_data(value).inputs
    is_additive_zero(scalar) && return operator_function_zero(boundaries, value.algebra)
    unit = operator_function_identity(boundaries, value.algebra)
    is_scalar_unit(scalar) && return unit
    return retain_joint_scope(weighted_quantum_word(scalar, (unit,)), value.algebra)
end

function indexed_relation_scalar(value, relations)
    value = related_quantum_scalar(value, relations)
    if value isa Number
        return reduce_exact_scalar(value, relations)
    elseif value isa Point && value.method in ((+), (-), (*))
        arguments = map(argument -> indexed_relation_scalar(argument, relations), value.arguments)
        value.method === (+) && return foldl((a, b) -> add_quantum_scalars(a, b, relations), arguments)
        value.method === (-) && return negate_quantum_scalar(only(arguments), relations)
        return foldl((a, b) -> multiply_quantum_scalars(a, b, relations), arguments)
    elseif value isa Point && value.method === evaluate
        operation, arguments = value.arguments
        if operation.method in (addition, additive_inverse, multiplication, scalar_multiplication)
            arguments = map(argument -> indexed_relation_scalar(argument, relations), arguments)
            operation.method === addition && return add_quantum_scalars(arguments..., relations)
            operation.method === additive_inverse && return negate_quantum_scalar(only(arguments), relations)
            return multiply_quantum_scalars(arguments..., relations)
        end
    elseif value isa Point && value.method === indexed_tensor_coefficient
        factors = map(argument -> indexed_relation_scalar(argument, relations), value.arguments)
        return something(indexed_coefficients(factors, ComplexField(), relations), 1)
    end
    return value
end

function indexed_relation_rhs(value, result, relations)
    replacement = as_quantum_expression(result)
    if scalar_weight_syntax(replacement)
        indexed_relation_domain(replacement, relations) || return nothing
        replacement = normalize_parameterized_rhs(replacement, relations, indexed_relation_scalar)
        weight = quantum_scalar_value(replacement, relations)
        indexed_relation_finite(weight) && isempty(domain_conditions(weight, relations)) || return nothing
        return indexed_scalar_result(value, weight, relations)
    end
    same_joint_endpoints(value, replacement) ||
        throw(DimensionMismatch("indexed quantum rules must preserve endpoints"))
    full_quantum_operator_domain(replacement) && indexed_relation_domain(replacement, relations) ||
        return nothing
    replacement = normalize_parameterized_rhs(replacement, relations, indexed_relation_scalar)
    indexed_relation_domain(replacement, relations) || return nothing
    quantum_zero_syntax(replacement) && return indexed_scalar_result(value, 0, relations)
    return retain_joint_scope(replacement, value.algebra)
end
