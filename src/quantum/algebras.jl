"""
    HilbertSpace(name; dimension=nothing, field=ComplexField(), pairing=:standard)

Declare a Hilbert space with its selected pairing. A supplied finite dimension
establishes completeness. Omitting the dimension declares completeness directly.
"""
function HilbertSpace(name::Symbol; dimension=nothing, field=ComplexField(),
                      pairing=:standard, properties=())
    declarations = dimension === nothing ? properties :
                   (properties..., FiniteDimensional(field, dimension))
    return InnerProductSpace(VectorSpace(name, field), pairing;
                             properties=declarations, complete=dimension === nothing)
end

"""Declare a self-adjoint operator for the selected Hilbert pairing."""
function observable(name::Symbol, space::AbstractSpace; properties=(), pairing=nothing)
    data = canonical_pairing(space, pairing, Relations())
    return operator(name, space; properties=(properties..., SelfAdjoint(data)), pairing=data)
end

"""The ordered commutator `A*B - B*A`."""
commutator(left::QExpr{F}, right::QExpr{F}) where {F} = left * right - right * left

"""
    QAlgebra([space]; products=(), actions=(), commutators=())

Keep ordered quantum rules and their corresponding core rules. Premises on a
`RewriteRule` stay local and are required before either representation is used.
"""
struct QAlgebra{F<:QuantumFormalism} <: QuantumAlgebraContext
    space::Union{Nothing,AbstractSpace}
    products::Tuple
    actions::Tuple
    commutators::Tuple
    core::Algebra

    function QAlgebra{F}(space::Union{Nothing,AbstractSpace}=nothing;
                         products=(), actions=(), commutators=()) where {F<:QuantumFormalism}
        return new{F}(compile_quantum_algebra(F, space, products, actions, commutators)...)
    end
end

QAlgebra(space::Union{Nothing,AbstractSpace}=nothing; kwargs...) =
    QAlgebra{CanonicalQuantumMechanics}(space; kwargs...)

function bind_algebra(expr::QExpr{F}, algebra::QAlgebra{F}) where {F}
    scope = merge_quantum_algebra(expr.algebra, algebra)
    return expr.algebra === scope ? expr : QExpr{F}(expr.method, expr.arguments, scope)
end

quantum_algebra_identity(value::QAlgebra) =
    (typeof(value), value.space, value.products, value.actions, value.commutators)

Base.isequal(left::QAlgebra, right::QAlgebra) =
    isequal(quantum_algebra_identity(left), quantum_algebra_identity(right))
Base.:(==)(left::QAlgebra, right::QAlgebra) = isequal(left, right)
Base.hash(value::QAlgebra, seed::UInt) = hash(quantum_algebra_identity(value), hash(QAlgebra, seed))

function Base.show(io::IO, value::QAlgebra{F}) where {F}
    print(io, "QAlgebra{", nameof(F), "}(")
    if value.space !== nothing
        show(io, value.space)
        print(io, ", ")
    end
    print(io, "products=", length(value.products), ", actions=", length(value.actions),
          ", commutators=", length(value.commutators), ')')
end

algebra_constructor(::QExpr{F}) where {F} = QAlgebra{F}

function algebra_constructor(entries::Union{Tuple,AbstractVector})
    for value in entries
        value isa QExpr && return algebra_constructor(value)
    end
    return Algebra
end

quantum_rule_parts(rule::Pair) = (first(rule), last(rule), ())
quantum_rule_parts(rule::RewriteRule) = (rule.from, rule.to, rule.premises)
quantum_rule_parts(rule) = throw(ArgumentError("a quantum rule must be a Pair or a RewriteRule"))

quantum_entries(entries::Tuple) = entries
quantum_entries(entry::Union{Pair,RewriteRule}) = (entry,)
quantum_entries(entries) = throw(ArgumentError("supply an ordered tuple of quantum rules"))

# A scalar can serve as the right side of a quantum rule. Role-specific
# compatibility is checked when the quantum algebra is constructed.
comparable(::CanonicalExpr, scalar::Point) = belongs(scalar, ComplexField())
comparable(::CanonicalExpr, scalar::Union{Number,ScalarQuotient}) = belongs(scalar, ComplexField())

function checked_commutator(entry)
    lhs, rhs, premises = quantum_rule_parts(entry)
    if lhs isa Union{Tuple,AbstractVector}
        length(lhs) == 2 && all(term -> term isa CanonicalExpr, lhs) ||
            throw(ArgumentError("a commutator needs two canonical quantum operands"))
        lhs = commutator(lhs...)
        return isempty(premises) ? lhs => rhs : RewriteRule(lhs, rhs; premises)
    end
    return entry
end

function check_commutator(lhs, relations)
    lhs.method === (+) && length(lhs.arguments) == 2 ||
        throw(ArgumentError("a commutator rule must start with A*B - B*A"))
    forward, negative = lhs.arguments
    forward.method === (*) && length(forward.arguments) == 2 &&
        negative.method === (-) && length(negative.arguments) == 1 ||
        throw(ArgumentError("a commutator rule must start with A*B - B*A"))
    reverse_product = only(negative.arguments)
    reverse_product.method === (*) && isequal(reverse_product.arguments, reverse(forward.arguments)) ||
        throw(ArgumentError("a commutator rule must start with A*B - B*A"))
    all(term -> quantum_role(term, relations) === :operator, forward.arguments) ||
        throw(DimensionMismatch("a commutator requires operator operands"))
    return nothing
end

function check_quantum_system(expr::CanonicalExpr, space::AbstractSpace)
    if expr.method === identity
        value = only(expr.arguments)
        value isa Map || return nothing
        role = canonical_role(value.space)
        if role isa Union{KetRole,BraRole,OperatorRole,RestrictedOperatorRole}
            isequal(role.system, space) ||
                throw(DimensionMismatch("the rule uses a different system from its quantum algebra"))
        end
    else
        for term in expr.arguments
            check_quantum_system(term, space)
        end
    end
    return nothing
end

function typed_quantum_rhs(lhs::CanonicalExpr, rhs, relations::Relations=Relations())
    left = interpret_canonical(lhs, relations)
    right = rhs isa CanonicalExpr ? interpret_canonical(rhs, relations) : canonical_value(rhs)
    if right.source === nothing && left.source !== nothing && !(left.source.unit && left.target.unit)
        scalar = right.value
        if is_additive_zero(scalar)
            return QExpr(zero(left.value.space))
        end
        role = canonical_role(left.value.space)
        role isa OperatorRole ||
            throw(ArgumentError("a nonscalar rule requires a matching quantum value or zero"))
        return scalar * operator(identitymap(role.system); pairing=role.pairing, relations)
    end
    is_scalar = left.source === nothing || (left.source.unit && left.target.unit)
    if is_scalar
        right.source === nothing || (right.source.unit && right.target.unit) ||
            throw(DimensionMismatch("a scalar rule must have a scalar result"))
    else
        isequal(left.source, right.source) && isequal(left.target, right.target) ||
            throw(DimensionMismatch("a quantum rule must preserve its source and target roles"))
    end
    return rhs isa CanonicalExpr ? rhs : QExpr(rhs)
end

function lower_quantum_action(lhs, relations)
    lhs.method === (*) && length(lhs.arguments) >= 2 ||
        throw(ArgumentError("an action rule must start with a map acting on a ket"))
    ket = last(lhs.arguments)
    quantum_role(ket, relations) === :ket ||
        throw(DimensionMismatch("the rightmost factor of an action must be a ket"))
    remaining = lhs.arguments[1:end-1]
    operation = length(remaining) == 1 ? only(remaining) : CanonicalExpr(*, remaining)
    map = interpret_map(operation, relations)
    input = ket_vector(ket, relations)
    role = canonical_role(map.space)
    if role isa BraRole && map.method === adjoint
        vector = evaluate(first(map.arguments), 1, relations)
        map = inner_product(role.system, role.pairing)
        input = (vector, input)
    end
    argument = normalize_argument(domain(map), input, relations)
    return algebra_written_application(map, argument)
end

function lower_quantum_rule(entry, kind, space)
    lhs, rhs, premises = quantum_rule_parts(entry)
    lhs isa CanonicalExpr && rhs isa Union{CanonicalExpr,ScalarValue} ||
        throw(ArgumentError("quantum rules need canonical expressions or scalar right sides"))
    relations = Relations(; assumptions=premises)
    result = typed_quantum_rhs(lhs, rhs, relations)
    if space !== nothing
        check_quantum_system(lhs, space)
        check_quantum_system(result, space)
    end
    role = quantum_role(lhs, relations)
    if kind === :action
        role in (:ket, :scalar) ||
            throw(DimensionMismatch("an action rule must produce a ket or a scalar overlap"))
        left = lower_quantum_action(lhs, relations)
        right = role === :scalar ? interpret(result, relations) : ket_vector(result, relations)
        lifted = if role === :ket
            RewriteRule(interpret_map(lhs, relations), interpret_map(result, relations); premises)
        else
            nothing
        end
        return RewriteRule(left, right; premises), lifted
    else
        role === :operator ||
            throw(DimensionMismatch("a quantum product rule must produce an operator"))
        kind === :commutator && check_commutator(lhs, relations)
        left = interpret_map(lhs, relations)
        right = interpret_map(result, relations)
    end
    return RewriteRule(left, right; premises)
end

function compile_quantum_algebra(::Type{CanonicalQuantumMechanics}, space, products, actions,
                                 commutators)
    if space !== nothing
        check_defining_data(space)
        any(p -> isequal(p.field, ComplexField()) && satisfies(space, Hilbert(p)),
            pairing_choices(space)) ||
            throw(ArgumentError("a quantum algebra's system must have a complex Hilbert pairing"))
    end
    product_rules = quantum_entries(products)
    action_rules = quantum_entries(actions)
    commutator_rules = map(checked_commutator, quantum_entries(commutators))
    lower_products = map(entry -> lower_quantum_rule(entry, :product, space), product_rules)
    lower_actions = map(entry -> lower_quantum_action_rule(entry, space), action_rules)
    lower_commutators = map(entry -> lower_quantum_rule(entry, :commutator, space), commutator_rules)
    lifted_actions = filter(!isnothing, map(last, lower_actions))
    core = Algebra(; products=(lower_products..., lower_commutators..., lifted_actions...),
                   actions=map(first, lower_actions))
    return (space, product_rules, action_rules, commutator_rules, core)
end

compile_quantum_algebra(formalism, space, products, actions, commutators) =
    throw(ArgumentError("quantum algebra rules are unavailable for this formalism"))


lower_quantum_action_rule(rule, space) = lower_quantum_rule(rule, :action, space)

struct BasisActionRule
    space::AbstractSpace
    family
    operator::Union{Nothing,CanonicalExpr}
    build
end

function basis_rules(space, family, actions)
    rules = map(actions) do entry
        operator, build = entry
        quantum_role(operator) === :operator ||
            throw(ArgumentError("basis actions require a canonical operator"))
        check_quantum_system(operator, space)
        return BasisActionRule(space, family, operator, build)
    end
    return (rules..., BasisActionRule(space, family, nothing, nothing))
end

function basis_ket_labels(value, rule::BasisActionRule)
    value isa CanonicalExpr && value.method === identity || return nothing
    map = only(value.arguments)
    map isa Map && map.method === identity && canonical_role(map.space) isa KetRole ||
        return nothing
    isequal(codomain(map), rule.space) || return nothing
    labels = only(map.arguments)
    labels isa Tuple && applicable(rule.family, labels...) || return nothing
    candidate = try
        rule.family(labels...)
    catch error
        error isa Union{ArgumentError,DomainError} || rethrow()
        return nothing
    end
    return isequal(candidate, value) ? labels : nothing
end

function known_distinct_basis_label(left, right)
    isequal(left, right) && return false
    if left isa Number && right isa Number
        difference = Symbolics.value(left - right)
        return difference isa Number && is_concrete_scalar(difference) && !iszero(difference)
    end
    return left isa Symbol || right isa Symbol
end

function match_basis_action(rule::BasisActionRule, expr)
    expr isa CanonicalExpr && expr.method === (*) && length(expr.arguments) >= 2 ||
        return nothing
    labels = basis_ket_labels(last(expr.arguments), rule)
    labels === nothing && return nothing
    prefix = expr.arguments[1:end-1]
    if rule.operator === nothing
        length(prefix) == 1 || return nothing
        bra = only(prefix)
        bra.method === adjoint || return nothing
        other = basis_ket_labels(only(bra.arguments), rule)
        other === nothing && return nothing
        isequal(other, labels) && return (1,)
        length(other) == length(labels) || return nothing
        return any(known_distinct_basis_label(a, b) for (a, b) in zip(other, labels)) ? (0,) : nothing
    end
    operator = length(prefix) == 1 ? only(prefix) : foldl(*, prefix)
    return isequal(operator, rule.operator) ? labels : nothing
end

basis_action_result(rule::BasisActionRule, labels) =
    rule.operator === nothing ? only(labels) : rule.build(labels...)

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
    map.method === inner_product && isequal(first(map.arguments), rule.space) || return nothing
    left, right = block_values(map, input, map.signature.spaces, Relations())
    bra, ket = lowered_basis_ket(left), lowered_basis_ket(right)
    bra === nothing || ket === nothing ? nothing : adjoint(bra) * ket
end

function lifted_basis_candidate(value, rule)
    value isa Map && value.method === (∘) || return nothing
    factors = composition_factors(value)
    length(factors) >= 2 || return nothing
    ket = CanonicalExpr(last(factors))
    basis_ket_labels(ket, rule) === nothing && return nothing
    candidate = rule.operator * ket
    return isequal(interpret_map(candidate), value) ? candidate : nothing
end

function lower_basis_match(rule, candidate, value, lifted)
    candidate === nothing && return nothing
    labels = match_basis_action(rule, candidate)
    labels === nothing && return nothing
    rhs = basis_action_result(rule, labels)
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
    operator_map = rule.operator === nothing ? nothing : interpret_map(rule.operator)
    direct = ParametricRule(
        value -> lower_basis_match(rule, core_basis_candidate(value, rule, operator_map), value, false),
        identity,
    )
    lifted = rule.operator === nothing ? nothing : ParametricRule(
        value -> lower_basis_match(rule, lifted_basis_candidate(value, rule), value, true),
        identity,
    )
    return direct, lifted
end
