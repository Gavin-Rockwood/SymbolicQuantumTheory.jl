# These guards rule out a sum-level rewrite becoming newly applicable
# between coefficient edits. Each local word is checked separately below.
function ordered_sum_slot_scope(scope, relations)
    isempty(relations.equations) && isempty(relations.rules) || return false
    bindings = quantum_bindings(scope)
    isempty(bindings) && return false
    return all(bindings) do algebra
        rules = prepared_quantum_rules(algebra)
        isempty(algebra.identities) &&
            all(rule -> state_basis_action_rule(rule) ||
                        (rule isa PreparedQuantumRule && rule.lhs.method === (*)), rules.actions) &&
            all(rule -> rule isa PreparedQuantumRule && rule.lhs.method === (*), rules.products) &&
            all(rule -> rule isa PreparedQuantumRule &&
                        all(ordering_generator, commutator_rule_operands(rule.lhs)), rules.commutators)
    end
end

function ordered_sum_slot_ranks(algebra, relations)
    algebra === nothing && return nothing
    ranks = algebra.order
    isempty(ranks) && return nothing
    has_symbolic_basis_actions(algebra) || return nothing
    early_polynomial_ordering_allowed(algebra, relations, ranks) || return nothing
    symbolic = map(rank -> rank.method === adjoint && symbolic_adjoint_word(rank), ranks)
    any(symbolic) || return nothing
    all(rank -> named_formal_operator_word(rank) &&
                isempty(formal_operator_conditions(rank, relations)), ranks) || return nothing
    return (; ranks, symbolic)
end

function slot_ordered_word(args, first_operator, evidence)
    previous = 0
    symbolic = false
    for i in first_operator:length(args)
        rank = ordering_rank(args[i], evidence.ranks)
        rank != 0 && rank >= previous || return false
        same_quantum_rule_form(args[i], evidence.ranks[rank]) || return false
        previous = rank
        symbolic |= evidence.symbolic[rank]
    end
    return symbolic
end

slot_coefficient(value, relations) =
    value isa Number && isempty(domain_conditions(value, relations)) &&
    !is_additive_zero(value) && !is_scalar_unit(value) && !isequal(value, -1)

# The normalizer for a flat symbolic-basis product multiplies the leading
# scalar factors and reduces their coefficient. Carry only this coefficient
# through repeated reductions and materialize the immutable word once.
function normalize_ordered_sum_slot(term, product, evidence, relations, scalar_normalizations, available)
    args = product.arguments
    first_operator = 1
    coefficient = 1
    while first_operator <= length(args)
        value = known_quantum_coefficient(args[first_operator], relations)
        value === nothing && break
        slot_coefficient(value, relations) || return nothing
        coefficient = contraction_arithmetic(*, coefficient, value)
        coefficient === nothing && return nothing
        first_operator += 1
    end
    1 < first_operator <= length(args) || return nothing
    slot_ordered_word(args, first_operator, evidence) || return nothing
    original = first_operator == 2 ? only(first(args).arguments) : nothing
    finalized = finalize_ordered_sum_coefficient(coefficient, original, relations,
                                                 scalar_normalizations, available)
    finalized isa Tuple || return finalized
    reduced, cost = finalized
    return materialize_ordered_sum_slot(term, product, first_operator, reduced, cost)
end

function materialize_ordered_sum_slot(term, product, first_operator, reduced, cost)
    cost == 0 && return term, 0
    factors = (CanonicalExpr(reduced), product.arguments[first_operator:end]...)
    replacement = CanonicalExpr(*, factors, product.algebra)
    signed = term.method === (-) ? -replacement : replacement
    return retain_joint_scope(signed, term.algebra), cost
end

function finalize_ordered_sum_coefficient(coefficient, original, relations, scalar_normalizations, available)
    reduced = basis_literal(reduced_product_coefficient(coefficient, relations, scalar_normalizations))
    slot_coefficient(reduced, relations) || return nothing
    isequal(original, reduced) && return reduced, 0
    cost = 1
    while cost <= available
        coefficient = contraction_arithmetic(*, 1, reduced)
        coefficient === nothing && return nothing
        next = basis_literal(reduced_product_coefficient(coefficient, relations, scalar_normalizations))
        slot_coefficient(next, relations) || return nothing
        isequal(next, reduced) && return reduced, cost
        reduced = next
        cost += 1
    end
    return missing
end

function ordered_polynomial_symbolic_ranks(group, scope, relations)
    algebra = quantum_algebra_for(scope, only(group.boundaries).space)
    evidence = ordered_sum_slot_ranks(algebra, relations)
    evidence === nothing && return nothing
    ranks = Int[]
    for factor in group.ranks
        rank = ordering_rank(factor, evidence.ranks)
        rank != 0 && same_quantum_rule_form(factor, evidence.ranks[rank]) || return nothing
        isempty(ranks) || rank > last(ranks) || return nothing
        push!(ranks, rank)
    end
    return Bool[evidence.symbolic[rank] for rank in ranks]
end

function ordered_polynomial_slot_plan(expr, groups, slots, ctx, available)
    isempty(groups) && return nothing
    (; scope, relations, scalar_normalizations) = ctx
    ordered_sum_slot_scope(scope, relations) || return nothing
    # The ordinary sum constructor can flatten an untouched sibling.
    any(slot -> slot isa CanonicalExpr && slot.method === (+), slots) && return nothing
    evidence = [ordered_polynomial_symbolic_ranks(group, scope, relations) for group in groups]
    all(isnothing, evidence) && return nothing
    weights = Vector{Union{Nothing,Number}}(nothing, length(slots))
    cost = 0
    finalized = 0
    parent_cost = requires_joint_path(expr) ? 1 : 0
    for (position, slot) in pairs(slots)
        slot isa CanonicalExpr && continue
        index, powers = slot
        ranks = evidence[index]
        ranks === nothing && continue
        any(i -> powers[i] > 0 && ranks[i], eachindex(ranks)) || continue
        weight = basis_literal(groups[index].weights[powers])
        slot_coefficient(weight, relations) && belongs(weight, ComplexField(), relations) || continue
        coefficient = contraction_arithmetic(*, 1, weight)
        coefficient === nothing && continue
        normalized = finalize_ordered_sum_coefficient(coefficient, weight, relations,
                                                      scalar_normalizations, available - cost)
        normalized === missing && return nothing
        normalized === nothing && continue
        reduced, steps = normalized
        charge = iszero(steps) ? 0 : steps + parent_cost
        charge <= available - cost || return nothing
        weights[position] = reduced
        cost += charge
        finalized += 1
    end
    iszero(finalized) && return nothing
    return (; weights, cost, finalized)
end

function ordered_sum_word_evidence(product, scope, relations, cache)
    algebra = simplification_algebra(product, scope)
    algebra === nothing && return nothing
    return get!(cache, algebra) do
        ordered_sum_slot_ranks(algebra, relations)
    end
end

function threaded_slot_prefix(product, relations)
    args = product.arguments
    first_operator = 1
    while first_operator <= length(args)
        factor = args[first_operator]
        quantum_literal_scalar(factor) || break
        value = only(factor.arguments)
        value isa ThreadedOrderingScalar && slot_coefficient(value, relations) || return 0
        first_operator += 1
    end
    return 1 < first_operator <= length(args) ? first_operator : 0
end

function threaded_ordered_slot_coefficient(product, first_operator)
    coefficient = 1
    for index in 1:first_operator-1
        coefficient = contraction_arithmetic(*, coefficient, only(product.arguments[index].arguments))
    end
    # Large exact values may need a Symbolics wrapper in basis_literal.
    # Let the ordinary scheduler handle those values and unusual fixed points.
    coefficient isa ThreadedOrderingScalar || return nothing
    reduced = normalize_quantum_scalar(coefficient)
    (iszero(reduced) || isone(reduced) || isequal(reduced, -1)) && return nothing
    original = first_operator == 2 ? only(first(product.arguments).arguments) : nothing
    return (first_operator, reduced, isequal(original, reduced) ? 0 : 1)
end

function enough_threaded_slot_inputs(arguments)
    left = ORDERING_THREAD_MIN_ENTRIES
    for term in arguments
        product = term.method === (-) ? only(term.arguments) : term
        product.method === (*) && !isempty(product.arguments) || continue
        factor = first(product.arguments)
        quantum_literal_scalar(factor) && only(factor.arguments) isa ThreadedOrderingScalar || continue
        left -= 1
        left == 0 && return true
    end
    return false
end

function threaded_ordered_sum_coefficients(expr, scope, relations, cache, counters)
    jobs = Tuple{Int,Int,CanonicalExpr}[]
    for (index, term) in pairs(expr.arguments)
        product = term.method === (-) ? only(term.arguments) : term
        product.method === (*) || continue
        first_operator = threaded_slot_prefix(product, relations)
        first_operator == 0 && continue
        evidence = ordered_sum_word_evidence(product, scope, relations, cache)
        evidence === nothing && continue
        slot_ordered_word(product.arguments, first_operator, evidence) || continue
        push!(jobs, (index, first_operator, product))
    end
    length(jobs) >= ORDERING_THREAD_MIN_ENTRIES || return nothing
    results = Vector{Union{Nothing,Tuple{Int,Number,Int}}}(nothing, length(expr.arguments))
    Threads.@threads for position in eachindex(jobs)
        index, first_operator, product = jobs[position]
        results[index] = threaded_ordered_slot_coefficient(product, first_operator)
    end
    counters === nothing || (counters.threaded_slot_entries += length(jobs))
    return results
end

function prepare_ordered_sum_slots(expr, ctx)
    (; scope, relations, remaining, scalar_normalizations) = ctx
    ordered_sum_slot_scope(scope, relations) || return nothing
    evidence = IdDict{CanonicalAlgebra,Any}()
    slots = nothing
    cost = 0
    edits = 0
    parent_cost = requires_joint_path(expr) ? 1 : 0
    n = length(expr.arguments)
    prepared_coefficients = if ordering_threads_available() && n >= ORDERING_THREAD_MIN_ENTRIES &&
                               enough_threaded_slot_inputs(expr.arguments)
        threaded_ordered_sum_coefficients(expr, scope, relations, evidence, ctx.counters)
    else
        nothing
    end
    for index in 1:n
        term = expr.arguments[index]
        product = term.method === (-) ? only(term.arguments) : term
        product.method === (*) || continue
        available = remaining[] - cost
        coefficient = prepared_coefficients === nothing ? nothing : prepared_coefficients[index]
        normalized = if coefficient === nothing
            prepared = ordered_sum_word_evidence(product, scope, relations, evidence)
            prepared === nothing && continue
            normalize_ordered_sum_slot(term, product, prepared, relations, scalar_normalizations, available)
        else
            first_operator, reduced, steps = coefficient
            steps <= available || return nothing
            materialize_ordered_sum_slot(term, product, first_operator, reduced, steps)
        end
        normalized === missing && return nothing
        normalized === nothing && continue
        replacement, steps = normalized
        if steps != 0
            steps + parent_cost <= available || return nothing
            cost += steps + parent_cost
            edits += 1
        end
        if slots === nothing
            slots = Vector{Union{Nothing,CanonicalExpr}}(nothing, n)
        end
        slots[index] = replacement
    end
    slots === nothing && return nothing
    edits == 0 && return (; slots, change=nothing, edits)
    terms = Tuple(slot === nothing ? expr.arguments[index] : slot for (index, slot) in pairs(slots))
    candidate = CanonicalExpr(+, terms, expr.algebra)
    checked_ordering_exchange(expr, candidate, relations) || return nothing
    change = simplification_proposal(ctx, expr, :ordered_sum_slots, candidate; cost)
    change === nothing && return nothing
    return (; slots, change, edits)
end
