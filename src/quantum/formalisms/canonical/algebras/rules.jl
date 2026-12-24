struct PreparedQuantumRule
    lhs::CanonicalExpr
    rhs::CanonicalExpr
    original_rhs::Union{CanonicalExpr,ScalarValue}
    premises::Tuple{Vararg{Assumption}}
    width::Int
    unscoped::Union{Nothing,Bool}
    formal::Bool
end

PreparedQuantumRule(lhs, rhs, original_rhs, premises, width, unscoped) =
    PreparedQuantumRule(lhs, rhs, original_rhs, premises, width, unscoped, false)

struct PreparedQuantumRules
    products::Tuple
    actions::Tuple
    commutators::Tuple
    traces::Tuple
    contraction::Bool
end

function formal_adjoint(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics})
    counterpart = declared_formal_adjoint(expr, algebra)
    return counterpart === nothing ? nothing : bind_algebra(counterpart, algebra)
end

formal_adjoint(expr::CanonicalExpr, ::Nothing) = declared_family_selfadjoint(expr)

declared_formal_adjoint(expr::CanonicalExpr, algebra::CanonicalAlgebra, relations=Relations()) =
    declared_formal_adjoint(expr, algebra.adjoints, algebra, relations)

function declared_formal_adjoint(expr::CanonicalExpr, entries::Tuple, scope=expr.algebra, relations=Relations())
    atom = quantum_leaf(expr)
    if atom !== nothing && canonical_role(atom.space) isa Union{KetRole,BraRole}
        return nothing
    end
    for entry in entries
        if entry isa ParametricQuantumAdjoint
            bindings = bind_operator_pattern((;), entry.pattern, expr, scope, relations)
            bindings === nothing && continue
            return parameterized_rule_rhs(expr, entry.build(bindings), relations)
        end
        left, right = entry
        isequal(expr, left) && return right
        isequal(expr, right) && return left
    end
    return declared_family_selfadjoint(expr)
end

function checked_formal_adjoints(entries, space)
    pairs = Dict{CanonicalExpr,CanonicalExpr}()
    declarations = quantum_entries(entries)
    for entry in declarations
        entry isa ParametricQuantumAdjoint && continue
        entry isa Pair && first(entry) isa CanonicalExpr && last(entry) isa CanonicalExpr ||
            throw(ArgumentError("formal adjoints require pairs of canonical operators"))
        left, right = entry
        left.algebra === nothing && right.algebra === nothing ||
            throw(ArgumentError("formal adjoint declarations must use unbound operators"))
        a, b = interpret_canonical(left, Relations()), interpret_canonical(right, Relations())
        ar, br = a.value isa Map ? canonical_role(a.value.space) : nothing,
                 b.value isa Map ? canonical_role(b.value.space) : nothing
        ar isa OperatorRole && br isa OperatorRole &&
            isequal(a.source, b.target) && isequal(a.target, b.source) ||
            throw(DimensionMismatch("formal adjoints must act on the same canonical system"))
        if space !== nothing
            check_quantum_system(left, space)
            check_quantum_system(right, space)
        end
        for (source, target) in (left => right, right => left)
            isequal(get(pairs, source, target), target) ||
                throw(ArgumentError("conflicting formal adjoint declarations"))
            pairs[source] = target
        end
    end
    return declarations
end

# A scalar can serve as the right side of a quantum rule. Role-specific
# compatibility is checked when the quantum algebra is constructed.
comparable(::CanonicalExpr, scalar::Point) = belongs(scalar, ComplexField())
comparable(::CanonicalExpr, scalar::Union{Number,ScalarQuotient}) = belongs(scalar, ComplexField())

function checked_commutator(entry::IndexedQuantumRelation)
    entry.kind in (:commutator, :anticommutator, :equality) ||
        throw(ArgumentError("an indexed commutator entry must be a bracket or equality"))
    return entry
end

function prepare_fixed_quantum_rule(entry::IndexedQuantumRelation, kind, space; retain=true)
    (kind === :product) == (entry.kind === :product) ||
        throw(ArgumentError("indexed quantum relation is in the wrong rule table"))
    return (retain ? entry : nothing, nothing)
end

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

function commutator_rule_operands(lhs)
    lhs.method === (+) && length(lhs.arguments) == 2 ||
        throw(ArgumentError("a commutator rule must start with A*B - B*A"))
    forward, negative = lhs.arguments
    forward.method === (*) && length(forward.arguments) == 2 &&
        negative.method === (-) && length(negative.arguments) == 1 ||
        throw(ArgumentError("a commutator rule must start with A*B - B*A"))
    reverse_product = only(negative.arguments)
    reverse_product.method === (*) && isequal(reverse_product.arguments, reverse(forward.arguments)) ||
        throw(ArgumentError("a commutator rule must start with A*B - B*A"))
    return forward.arguments
end

function check_commutator(lhs, relations)
    all(term -> quantum_role(term, relations) === :operator, commutator_rule_operands(lhs)) ||
        throw(DimensionMismatch("a commutator requires operator operands"))
    return nothing
end

function prepare_formal_commutator(lhs, rhs, premises, space, relations)
    left, right = commutator_rule_operands(lhs)
    all(term -> single_system_operator_endpoints(term) &&
                (declared_formal_expansion_word(term, nothing, relations; allow_scalar_guards=true) ||
                 symbolic_adjoint_word(term)), (left, right)) &&
        same_joint_endpoints(left, right) ||
        throw(DimensionMismatch("a formal commutator requires full-domain operators on the same system"))
    boundary = only(quantum_endpoint_data(left).inputs)
    coefficient = rhs isa CanonicalExpr && rhs.method === identity ? only(rhs.arguments) : rhs
    result = if coefficient isa ScalarValue
        belongs(coefficient, ComplexField(), relations) ||
            throw(ArgumentError("a commutator coefficient must be a complex scalar"))
        if is_additive_zero(coefficient)
            operator_function_zero((boundary,), nothing)
        else
            identity = ordered_identity(boundary, relations)
            is_scalar_unit(coefficient) ? identity : coefficient * identity
        end
    else
        rhs
    end
    structural_rhs = coefficient isa ScalarValue ||
        declared_formal_expansion_word(rhs, nothing, relations; allow_scalar_guards=true) ||
        (symbolic_adjoint_word(rhs) && any(term -> same_quantum_rule_form(rhs, term), (left, right)))
    structural_rhs && same_joint_endpoints(lhs, result) ||
        throw(DimensionMismatch("a formal commutator right side must preserve operator endpoints"))
    declaration_set(formal_operator_conditions(lhs, relations)) ==
        declaration_set(formal_operator_conditions(result, relations)) ||
        throw(ArgumentError("a formal commutator must preserve pending domain conditions"))
    if space !== nothing
        check_quantum_system(lhs, space)
        check_quantum_system(result, space)
    end
    return PreparedQuantumRule(lhs, result, rhs, premises, length(lhs.arguments), nothing, true), nothing
end

function check_quantum_system(expr::CanonicalExpr, space::AbstractSpace)
    if expr.method === identity
        value = only(expr.arguments)
        value isa CanonicalLeaf || return nothing
        role = canonical_role(value)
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
    replacement = as_quantum_expression(rhs)
    if scalar_weight_syntax(replacement) && any(is_exposed_path, local_quantum_paths(lhs))
        scalar = quantum_scalar_value(replacement, relations)
        if is_additive_zero(scalar)
            return selected_zero(lhs)
        end
        quantum_role(lhs, relations) === :operator ||
            throw(ArgumentError("a nonscalar rule requires a matching quantum value or zero"))
        identity = quantum_identity_on(lhs, relations)
        return is_scalar_unit(scalar) ? identity : replacement * identity
    end
    same_joint_endpoints(lhs, replacement) ||
        throw(DimensionMismatch("a quantum rule must preserve its source and target roles"))
    return replacement
end

function checked_involution_square(operator, results...)
    square = operator * operator
    identity = generate_map(typed_quantum_rhs(square, 1))
    all(result -> isequal(generate_map(typed_quantum_rhs(square, result)), identity), results) ||
        throw(ArgumentError("the square of a self-adjoint unitary must be the identity"))
    return square => 1
end

function typed_quantum_rule_values(left::CanonicalValue, rhs, relations)
    right = rhs isa CanonicalExpr ? interpret_canonical(rhs, relations) : canonical_value(rhs)
    if right.source === nothing && left.source !== nothing && !(left.source.unit && left.target.unit)
        scalar = right.value
        if is_additive_zero(scalar)
            return QExpr(canonical_zero(left.value.space)), nothing
        end
        role = canonical_role(left.value.space)
        role isa OperatorRole ||
            throw(ArgumentError("a nonscalar rule requires a matching quantum value or zero"))
        return scalar * CanonicalExpr(canonical_identity(role.system; pairing=role.pairing, relations)), nothing
    end
    is_scalar = left.source === nothing || (left.source.unit && left.target.unit)
    if is_scalar
        right.source === nothing || (right.source.unit && right.target.unit) ||
            throw(DimensionMismatch("a scalar rule must have a scalar result"))
    else
        isequal(left.source, right.source) && isequal(left.target, right.target) ||
            throw(DimensionMismatch("a quantum rule must preserve its source and target roles"))
    end
    return (rhs isa CanonicalExpr ? rhs : QExpr(rhs)), right
end

function lower_quantum_action(lhs, relations)
    lhs.method === (*) && length(lhs.arguments) >= 2 ||
        throw(ArgumentError("an action rule must start with a map acting on a ket"))
    ket = last(lhs.arguments)
    quantum_role(ket, relations) === :ket ||
        throw(DimensionMismatch("the rightmost factor of an action must be a ket"))
    remaining = lhs.arguments[1:end-1]
    operation = length(remaining) == 1 ? only(remaining) : CanonicalExpr(*, remaining)
    map = generate_map(operation, relations)
    input = ket_vector(ket, relations)
    role = canonical_role(map)
    if role isa BraRole && map.method === adjoint
        vector = evaluate(first(map.arguments), 1, relations)
        map = inner_product(role.system, role.pairing)
        input = (vector, input)
    end
    argument = normalize_argument(domain(map), input, relations)
    return algebra_written_application(map, argument)
end

lower_quantum_rule(entry, kind, space) = last(prepare_fixed_quantum_rule(entry, kind, space; retain=false))

function prepare_fixed_quantum_rule(entry, kind, space; retain=true)
    lhs, rhs, premises = quantum_rule_parts(entry)
    lhs isa CanonicalExpr && rhs isa Union{CanonicalExpr,ScalarValue} ||
        throw(ArgumentError("quantum rules need canonical expressions or scalar right sides"))
    relations = Relations(; assumptions=premises)
    if kind === :commutator && contains_symbolic_operator_adjoint(lhs) &&
       !total_quantum_path_syntax(lhs, relations)
        prepared, core = prepare_formal_commutator(lhs, rhs, premises, space, relations)
        return retain ? prepared : nothing, core
    end
    original = interpret_canonical(lhs, relations)
    result, replacement = typed_quantum_rule_values(original, rhs, relations)
    replacement === nothing && (replacement = interpret_canonical(result, relations))
    if space !== nothing
        check_quantum_system(lhs, space)
        check_quantum_system(result, space)
    end
    scalar = quantum_path_is_scalar(original)
    role = scalar ? nothing : canonical_role(original.value.space)
    if kind === :action
        (scalar || role isa KetRole) ||
            throw(DimensionMismatch("an action rule must produce a ket or a scalar overlap"))
        left = lower_quantum_action(lhs, relations)
        right = scalar ? normalize_quantum_scalar(scalar_result(replacement, relations)) :
                evaluate(replacement.value, 1, relations)
        lifted = scalar ? nothing : RewriteRule(original.value, replacement.value; premises)
        core = (RewriteRule(left, right; premises), lifted)
    else
        role isa Union{OperatorRole,RestrictedOperatorRole} ||
            throw(DimensionMismatch("a quantum product rule must produce an operator"))
        kind === :commutator && check_commutator(lhs, relations)
        core = RewriteRule(original.value, replacement.value; premises)
    end
    retain || return nothing, core
    unscoped = isempty(premises) && !scalar ?
               prepare_quantum_guard(lhs, result, original, replacement, relations) : nothing
    prepared = PreparedQuantumRule(lhs, result, rhs, premises, length(lhs.arguments), unscoped)
    return prepared, core
end

function trace_rule_operand(expr, adjoints)
    expr.method === identity && return expr
    operands = map(term -> trace_rule_operand(term, adjoints), expr.arguments)
    if expr.method === adjoint
        partner = declared_formal_adjoint(only(operands), adjoints)
        partner === nothing || return partner
    end
    return CanonicalExpr(expr.method, operands)
end

function check_trace_rule_value(map, role, rhs, relations, core)
    rhs = basis_reduce(rhs)
    rhs isa Number && is_concrete_scalar(rhs) && !isfinite(rhs) &&
        throw(ArgumentError("a declared trace must be finite"))
    reduced = simplify(map, core, relations)
    expected = if is_additive_zero(reduced)
        0
    elseif is_identity_chain(reduced)
        trace_space_infinite(role.system, role.pairing.field, relations) &&
            throw(ArgumentError("the trace of an infinite-dimensional identity diverges"))
        trace_space_dimension(role.system, role.pairing.field, relations)
    else
        nothing
    end
    if expected !== nothing && rhs isa Number && is_concrete_scalar(rhs) && rhs != expected
        throw(ArgumentError("a declared trace contradicts the reduced operator's trace"))
    end
    if rhs isa Number && is_concrete_scalar(rhs) && !isreal(rhs) &&
       permitted(reduced, SelfAdjoint(role.pairing), relations)
        throw(ArgumentError("a self-adjoint operator must have a real trace"))
    end
    return nothing
end

function check_cyclic_trace_rules(values, operand, rhs, relations, role)
    operand.method === (*) || return nothing
    dimension = trace_space_dimension(role.system, role.pairing.field, relations)
    dimension === nothing && return nothing
    all(operand.arguments) do term
        paths = local_quantum_paths(term)
        length(paths) == 1 && only(paths).input !== nothing &&
            isequal(only(paths).input, only(paths).output) && full_quantum_operator_domain(term)
    end || return nothing
    factors = operand.arguments
    for (previous, trace) in values
        previous.method === (*) && length(previous.arguments) == length(factors) || continue
        any(2:length(factors)) do start
            isequal(previous.arguments, (factors[start:end]..., factors[1:start-1]...))
        end || continue
        if rhs isa Number && trace isa Number &&
           is_concrete_scalar(rhs) && is_concrete_scalar(trace) && rhs != trace
            throw(ArgumentError("conflicting trace declarations for cyclically equivalent products"))
        end
    end
    return nothing
end

function prepare_quantum_traces(entries, space, adjoints, core)
    isempty(entries) && return ()
    values = Pair{CanonicalExpr,ScalarValue}[]
    relations = Relations()
    for entry in entries
        lhs, rhs, premises = quantum_rule_parts(entry)
        lhs isa CanonicalExpr && lhs.algebra === nothing ||
            throw(ArgumentError("trace declarations require unbound canonical operators"))
        rhs isa ScalarValue && belongs(rhs, ComplexField()) ||
            throw(ArgumentError("a trace declaration requires a complex scalar"))
        isempty(premises) || throw(ArgumentError("trace declarations must be unconditional"))
        space === nothing || check_quantum_system(lhs, space)
        operand = isempty(adjoints) ? lhs : trace_rule_operand(lhs, adjoints)
        interpretation = interpret_canonical(operand, relations)
        map = interpretation.value
        role = map isa Map ? canonical_role(map) : nothing
        role isa OperatorRole ||
            throw(DimensionMismatch("a trace declaration requires an operator on its full Hilbert space"))
        !has_restricted_domain(map) && isempty(domain_conditions(map, relations)) ||
            throw(ArgumentError("a trace declaration requires an established full domain"))
        check_trace_rule_value(map, role, rhs, relations, core)
        previous = findfirst(pair -> isequal(first(pair), operand), values)
        if previous === nothing
            check_cyclic_trace_rules(values, operand, rhs, relations, role)
            push!(values, operand => rhs)
        elseif !isequal(last(values[previous]), rhs)
            throw(ArgumentError("conflicting trace declarations for an operator"))
        end
    end
    return Tuple(values)
end

function declared_trace_value(A::CanonicalExpr)
    systems = canonical_expression_systems(A)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(A, only(systems))
    algebra === nothing && return nothing
    for (operand, trace) in prepared_quantum_rules(algebra).traces
        isequal(operand, A) && return trace
    end
    return nothing
end

function compile_quantum_algebra(::Type{CanonicalQuantumMechanics}, space, rules)
    (; products, actions, commutators, adjoints) = rules
    if space !== nothing
        check_defining_data(space)
        any(p -> isequal(p.field, ComplexField()) && satisfies(space, Hilbert(p)),
            pairing_choices(space)) ||
            throw(ArgumentError("a quantum algebra's system must have a complex Hilbert pairing"))
    end
    product_rules = quantum_entries(products)
    action_rules = quantum_entries(actions)
    commutator_rules = map(checked_commutator, quantum_entries(commutators))
    adjoint_rules = checked_formal_adjoints(adjoints, space)
    identities = checked_quantum_identities(get(rules, :identities, ()), space)
    order = checked_quantum_order(get(rules, :order, ()), space)
    trace_rules = quantum_entries(get(rules, :traces, ()))
    compiled_products = map(entry -> entry isa ParametricQuantumProduct ? (entry, nothing) :
                    prepare_fixed_quantum_rule(entry, :product, space), product_rules)
    compiled_actions = map(entry -> prepare_quantum_action_rule(entry, space), action_rules)
    spectral = spectral_overlap_rule(action_rules, space)
    if spectral !== nothing
        compiled_actions = (compiled_actions..., prepare_quantum_action_rule(spectral, space))
    end
    compiled_commutators = map(entry -> prepare_fixed_quantum_rule(entry, :commutator, space),
                               commutator_rules)
    lower_actions = map(last, compiled_actions)
    lifted_actions = filter(!isnothing, map(last, lower_actions))
    core = Algebra(; products=(filter(!isnothing, map(last, compiled_products))...,
                               filter(!isnothing, map(last, compiled_commutators))...,
                               lifted_actions...),
                   actions=filter(!isnothing, map(first, lower_actions)))
    contraction = isempty(identities) &&
                  contraction_rules_only(product_rules, action_rules, commutator_rules, adjoint_rules)
    prepared = PreparedQuantumRules(map(first, compiled_products), map(first, compiled_actions),
                                    map(first, compiled_commutators),
                                    prepare_quantum_traces(trace_rules, space, adjoint_rules, core), contraction)
    return (; rules=(products=product_rules, actions=action_rules,
                    commutators=commutator_rules, adjoints=adjoint_rules, traces=trace_rules, identities, order),
            properties=(; core), prepared)
end

prepared_quantum_rules(algebra::QAlgebra{CanonicalQuantumMechanics}) =
    getfield(algebra, :_prepared)::PreparedQuantumRules
