# One stack frame owns the active node and the next child in its revision.
# A committed edit restarts the frame, invalidating offsets in the old word.
mutable struct SimplificationVisit{B}
    expression::CanonicalExpr
    child::Int
    stable_children::Int
    initial_budget::B
    initial_edits::Int
    history::Union{Nothing,Vector{Tuple{UInt,CanonicalExpr,Symbol}}}
    sum_endpoints::Union{Nothing,NamedTuple{(:inputs,:outputs)}}
    changed::Bool
    ordered::Bool
    plain_ordering_exhausted::Bool
    ordered_sum_slots::Union{Nothing,Bool,Vector{Union{Nothing,CanonicalExpr}}}
    exponential_pair_changed::Bool
    contraction_exhausted::Bool
    contraction_processed::Bool
    # Reuse only the exact product revision under this visit's relations.
    basis_normalization::Union{Nothing,Tuple{CanonicalExpr,CanonicalExpr}}
end

function SimplificationVisit(expr, ctx; contraction_processed=false)
    edits = ctx.counters === nothing ? 0 : ctx.counters.accepted_edits
    return SimplificationVisit(expr, 0, 0, ctx.remaining[], edits, nothing, nothing, false, false, false, nothing,
                               false, false, contraction_processed, nothing)
end

function restore_simplification_budget!(ctx, visit)
    if ctx.record_commits && ctx.counters !== nothing
        ctx.counters.accepted_edits = visit.initial_edits
        ctx.counters.logical_cost -= visit.initial_budget - ctx.remaining[]
    end
    ctx.remaining[] = visit.initial_budget
    return nothing
end

function same_simplification_state(a, b)
    a === b && return true
    a.algebra === b.algebra && a.method === b.method && length(a.arguments) == length(b.arguments) ||
        return false
    for index in 1:length(a.arguments)
        left, right = a.arguments[index], b.arguments[index]
        if left isa CanonicalExpr && right isa CanonicalExpr
            same_simplification_state(left, right) || return false
        elseif left !== right
            (left isa Number && right isa Number && typeof(left) === typeof(right) &&
             isequal(left, right)) || return false
        end
    end
    return true
end

function remember_simplification_edit!(visits, before, after, rule)
    key = hash(JointReductionKey(after))
    for visit in visits
        visit.history === nothing && continue
        start = findfirst(item -> first(item) == key && same_simplification_state(item[2], after),
                          visit.history)
        start === nothing && continue
        rules = join((map(last, visit.history[start:end])..., rule), ", ")
        throw(ArgumentError("the quantum algebra rewrite rules enter a cycle through $(rules) at $(before)"))
    end
    current = last(visits)
    if current.history === nothing
        current.history = Tuple{UInt,CanonicalExpr,Symbol}[]
    end
    push!(current.history, (hash(JointReductionKey(before)), before, rule))
    return nothing
end

function simplification_algebra(expr, scope)
    systems = canonical_expression_systems(expr)
    length(systems) == 1 && return quantum_algebra_for(scope, only(systems))
    return isempty(systems) && scope isa QAlgebra ? scope : nothing
end

function simplification_path_check(before, after, ctx)
    (; scope, relations) = ctx
    if formal_operator_endomorphism(before, scope, relations)
        return checked_formal_operator_replacement(before, after, scope, relations)
    end
    return checked_quantum_replacement(before, after, relations)
end

function collect_cached_formal_conditions(expr, relations, cache)
    expr.method === identity && return domain_conditions(only(expr.arguments), relations)
    conditions = Assumption[]
    for child in expr.arguments
        append!(conditions, cached_formal_conditions(child, relations, cache))
    end
    return unique_declarations(Tuple(conditions))
end

function cached_formal_conditions(expr, relations, cache)
    return cache_formal_validation(cache, expr) do
        collect_cached_formal_conditions(expr, relations, cache)
    end
end

function same_rebuilt_sum_conditions(before, child, position, relations, cache)
    original = cached_formal_conditions(before.arguments[position], relations, cache)
    replacement = cached_formal_conditions(child, relations, cache)
    if isequal(original, replacement)
        counters = cache.counters
        counters === nothing || (counters.sum_condition_reuses += 1)
        return true
    end

    # Rebuilding a sum preserves each sibling's leaf conditions, even
    # when a nested sum is flattened. Only a guard not shared by any
    # unchanged sibling can alter the total pending declarations.
    remaining = symdiff(declaration_set(original), declaration_set(replacement))
    isempty(remaining) && return true
    for index in 1:length(before.arguments)
        index == position && continue
        for condition in cached_formal_conditions(before.arguments[index], relations, cache)
            delete!(remaining, condition)
        end
        isempty(remaining) && return true
    end
    return false
end

function unchanged_rebuilt_sum(before, after, position, counters=nothing)
    before === after && return true
    after.method === (+) && length(before.arguments) == length(after.arguments) ||
        return isequal(before, after)
    original, replacement = before.arguments[position], after.arguments[position]
    isequal(canonical_expression_systems(original), canonical_expression_systems(replacement)) ||
        return isequal(before, after)
    for index in 1:length(before.arguments)
        index == position && continue
        before.arguments[index] === after.arguments[index] || return isequal(before, after)
    end
    # The changed child occupies the same slot in every system word (or
    # in the scalar list). All other slots compare equal without regrouping.
    counters === nothing || (counters.sum_child_equality_reuses += 1)
    return isequal(original, replacement)
end

# Cache only descendants of rebuilt sum nodes. Their reusable evidence is
# scoped to this traversal's fixed relations and guarded formal syntax.
function check_rebuilt_sum_path(before, after, child, ctx, cache, parent)
    (; scope, relations, counters) = ctx
    if formal_operator_evidence(before, scope, relations; proof_cache=cache.proofs)
        endpoints = parent.sum_endpoints
        if endpoints === nothing
            endpoints = quantum_endpoint_data(before)
            parent.sum_endpoints = endpoints
        end
        if operator_endomorphism_endpoints(endpoints)
            unchanged_rebuilt_sum(before, after, parent.child, counters) && return false
            old_child = before.arguments[parent.child]
            if same_joint_endpoints(old_child, child)
                # The old sum was validated as an endomorphism. Such sums
                # union compatible local boundaries, so an equal child
                # footprint preserves the union even if a sum is flattened.
                counters === nothing || (counters.sum_endpoint_reuses += 1)
            else
                # Scalar promotion and overlapping siblings can preserve the
                # parent footprint even when the rewritten child changes it.
                same_joint_endpoint_data(endpoints, quantum_endpoint_data(after)) || return false
            end
            return prove_formal_expansion_word(after, scope, relations, true, nothing, cache.proofs) &&
                   same_rebuilt_sum_conditions(before, child, parent.child, relations, cache.conditions)
        end
    end
    parent.sum_endpoints = nothing
    return checked_quantum_replacement(before, after, relations)
end

function scheduled_algebra_rule(expr, ctx, select; rightmost=false, action=false, operators_only=nothing)
    (; scope, relations, values) = ctx
    bindings = quantum_bindings(scope)
    formal = nothing
    check = function (before, after, rels)
        if formal === nothing
            formal = formal_operator_endomorphism(before, scope, rels)
        end
        return formal ? checked_formal_operator_replacement(before, after, scope, rels) :
                        checked_quantum_replacement(before, after, rels)
    end
    systems = canonical_expression_systems(expr)
    dual = nothing
    for algebra in bindings
        if !isempty(systems) && algebra.space !== nothing && !(algebra.space in systems)
            continue
        end
        rules = select(prepared_quantum_rules(algebra))
        isempty(rules) && continue
        if action && any(state_basis_action_rule, rules)
            if operators_only === nothing
                operators_only = expr.method !== (*) || flat_operator_action_word(expr)
            end
            if operators_only
                all(state_basis_action_rule, rules) && continue
                rules = filter(!state_basis_action_rule, rules)
            end
        end
        if dual === nothing
            dual = rightmost && expr.method === (*) && !cached_adjoints_in_action(expr, ctx.symbolic_adjoint_proofs)
        end
        result = quantum_rule_at_node(expr, rules, relations; rightmost, basis_cache=values, check, dual)
        result === nothing || return result
    end
    return nothing
end

function atomic_ket_application(expr)
    expr.method === (*) && length(expr.arguments) == 2 || return false
    operator, state = map(quantum_leaf, expr.arguments)
    operator !== nothing && state !== nothing || return false
    return canonical_role(operator.space) isa OperatorRole && canonical_role(state.space) isa KetRole
end

state_basis_action_rule(rule) =
    rule isa Union{BasisActionRule,BasisOverlapRule,SpectralOverlapRule,BoundParametricBasisAction}

function operator_action_factor(factor)
    while factor.method in ((-), adjoint)
        factor = only(factor.arguments)
    end
    factor.method === identity || return false
    value = only(factor.arguments)
    return value isa Number || (value isa CanonicalLeaf && canonical_role(value) isa OperatorRole)
end

flat_operator_action_word(expr) = expr.method === (*) ?
    canonical_arguments_all(operator_action_factor, expr.arguments) : operator_action_factor(expr)

function scheduled_action(expr, ctx, algebra, scratch, visit; distribute=true)
    (; relations, values, scalar_normalizations) = ctx
    operators_only = nothing
    if algebra !== nothing && has_symbolic_basis_actions(algebra) && cached_adjoints_in_action(expr, ctx.symbolic_adjoint_proofs)
        operators_only = flat_operator_action_word(expr)
        preferred, other = (), ()
        if !operators_only
            rules = filter(prepared_quantum_rules(algebra).actions) do rule
                rule isa BoundParametricBasisAction || (rule isa BasisActionRule && rule.operator !== nothing)
            end
            preferred = filter(symbolic_basis_action, rules)
            other = filter(!symbolic_basis_action, rules)
            for family in (preferred, other)
                result = quantum_rule_at_node(expr, family, relations; rightmost=true, basis_cache=values,
                                              check=checked_symbolic_basis_replacement)
                result === nothing || return result
            end
        end
        if distribute && expr.method === (*)
            reordered = normalize_declared_basis_product(expr, relations; scalar_normalizations)
            visit.basis_normalization = (expr, reordered)
            result = if operators_only
                # A flat operator word has no basis states or sum factors,
                # but the original checked coefficient change still applies.
                checked_symbolic_basis_replacement(expr, reordered, relations) ? reordered : nothing
            else
                symbolic_basis_sum_step(expr, preferred, other, relations, scratch, values, reordered)
            end
            result === nothing || return result
        end
    end
    result = scheduled_algebra_rule(expr, ctx, rules -> rules.actions; rightmost=true, action=true, operators_only)
    if result !== nothing && requires_joint_path(expr)
        # Reducing a word on a single system also replaces that word on
        # the joint path.
        scratch[] -= 1
    end
    return result
end

# A flat word with disjoint atomic support has no local word to contract.
function disjoint_atomic_word(expr)
    expr.method === (*) || return false
    occurrences = 0
    for term in expr.arguments
        atom = term.method === adjoint ? only(term.arguments) : term
        atom.method === identity || return false
        occurrences += length(canonical_expression_systems(atom))
    end
    return occurrences == length(canonical_expression_systems(expr))
end

function contraction_may_reduce(expr)
    expr.method === identity && return false
    expr.method in ((+), (-), adjoint) && return any(contraction_may_reduce, expr.arguments)
    return expr.method === (*) && !disjoint_atomic_word(expr)
end

function scheduled_contraction(expr, ctx, scratch, visit)
    visit.contraction_processed && return nothing
    contraction_may_reduce(expr) || return nothing
    (; scope, relations, values, counters) = ctx
    spent = Ref(zero(scratch[]))
    exhausted = Ref(false)
    result = contract_quantum_expression(expr, scope, relations, scratch[], values;
                                         counters, spent, exhausted)
    if exhausted[]
        visit.contraction_exhausted = true
        counters === nothing || (counters.contraction_exhaustions += 1)
    end
    result === nothing || (scratch[] -= spent[])
    return result
end

function scheduled_coefficient(expr, ctx, algebra, cache, visit; distribute, spent)
    (; scope, relations, scalar_normalizations) = ctx
    if algebra !== nothing && !isempty(algebra.identities)
        candidate = quantum_identity_at_node(expr, algebra)
        candidate === nothing || return candidate
    end
    if formal_operator_endomorphism(expr, scope, relations)
        candidate = if expr.method === (*)
            prior = visit.basis_normalization
            if prior !== nothing && first(prior) === expr
                formal_operator_product(expr, scope, relations, last(prior))
            else
                reordered = normalize_declared_basis_product(expr, relations; scalar_normalizations)
                formal_operator_product(expr, scope, relations, reordered)
            end
        elseif expr.method === (+)
            terms = filter(!quantum_zero_syntax, expr.arguments)
            isempty(terms) ? expr : ordered_sum(terms, scope)
        else
            expr
        end
        return checked_formal_operator_replacement(expr, candidate, scope, relations) ? candidate : nothing
    end
    joint = requires_joint_path(expr)
    if joint
        if expr.method === (*)
            reduced = joint_zero_product(expr, relations, cache)
            reduced === nothing || return reduced
            candidate = quantum_identity_product(expr)
            checked_joint_replacement(expr, candidate, relations, cache) && return candidate
            distributed = distribute ? distribute_joint_product(expr, relations, cache) : nothing
            distributed === nothing || return distributed
        elseif expr.method === (+)
            combined = joint_collect_sum(expr, relations, cache; spent)
            combined === nothing || return combined
        end
    end
    if !disjoint_atomic_word(expr)
        candidate = quantum_product_reduction(expr, relations)
        candidate === nothing || return candidate
    end
    preserve_guards = expr.method === (*) && contains_operator_function(expr)
    return quantum_coefficient_at_node(expr, relations;
                                       preserve_guards, distribute, collect_kets=!joint, spent,
                                       scalar_normalizations)
end

function simplification_before_children(expr, ctx, cache, visit)
    (; scope, relations, values, remaining) = ctx
    algebra = simplification_algebra(expr, scope)
    result = scheduled_algebra_rule(expr, ctx, rules -> rules.commutators)
    change = simplification_proposal(ctx, expr, :commutator, result)
    change === nothing || return change
    result = simplify_resolution_sum(expr, scope, relations)
    change = simplification_proposal(ctx, expr, :resolution, result)
    change === nothing || return change
    if algebra !== nothing && expr.method === adjoint
        change = propose_simplification(ctx, expr, :formal_adjoint; cost=0,
                                        check=nothing) do _
            declared_formal_adjoint(only(expr.arguments), algebra, relations)
        end
        change === nothing || return change
    end
    result = quantum_scalar_relation(expr, relations)
    change = simplification_proposal(ctx, expr, :scoped_scalar, result)
    change === nothing || return change
    if is_held_binding(expr.method)
        return simplification_proposal(ctx, expr, :bound_expression,
                                       simplify_bound_expression(expr, relations))
    end
    change = simplification_proposal(ctx, expr, :propagator_pair,
                                     reduce_propagator_pair(expr, relations))
    change === nothing || return change
    # A complete atomic application uses the existing declaration's
    # path proof without first decomposing the same word for contraction.
    if algebra === nothing || !atomic_ket_application(expr)
        change = propose_simplification(ctx, expr, :contraction; cost=0, check=nothing) do scratch
            scheduled_contraction(expr, ctx, scratch, visit)
        end
        change === nothing || return change
    end
    change = propose_simplification(ctx, expr, :action; check=nothing) do scratch
        scheduled_action(expr, ctx, algebra, scratch, visit; distribute=!visit.contraction_exhausted)
    end
    change === nothing || return change
    if contains_operator_function(expr)
        change = propose_simplification(ctx, expr, :operator_function;
                                        check=nothing) do scratch
            operator_function_step(expr, scope, relations, values, scratch)
        end
        change === nothing || return change
    end
    change = propose_simplification(ctx, expr, :ket_collection; cost=0,
                                    check=nothing) do scratch
        direct_atomic_ket_sum(expr, scope, relations, scratch)
    end
    change === nothing || return change
    if !visit.contraction_exhausted && expr.method === (*) && requires_joint_path(expr) &&
       !contains_operator_function(expr) &&
       !disjoint_atomic_word(expr) && !formal_operator_endomorphism(expr, scope, relations)
        change = propose_simplification(ctx, expr, :joint_word; check=simplification_path_check) do scratch
            groups = joint_word_groups(expr.arguments)
            groups === nothing && return nothing
            replace_joint_words(expr, groups, nested_simplification_context(ctx; remaining=scratch), cache)
        end
    end
    return change
end

function ordering_branch_capacity(visits, max_terms=4096)
    # A correction will join the surrounding additions on reconstruction.
    # Include their other summands while the ancestors still hold the old word.
    available = max_terms
    for index in (length(visits) - 1):-1:1
        parent = visits[index].expression
        if parent.method === (+)
            available -= length(parent.arguments) - 1
        elseif parent.method !== (-)
            break
        end
    end
    return available
end

function simplification_after_children(expr, ctx, cache, visits, prefixes)
    (; scope, relations) = ctx
    algebra = simplification_algebra(expr, scope)
    visit = last(visits)
    if expr.method === (+)
        result = promote_sum_identities(expr, relations)
        change = simplification_proposal(ctx, expr, :operator_identity, result;
                                         cost=0, check=simplification_path_check)
        change === nothing || return change
    end
    spent = Ref(0)
    result = scheduled_coefficient(expr, ctx, algebra, cache, visit;
                                   distribute=!visit.contraction_exhausted, spent)
    change = simplification_proposal(ctx, expr, :coefficient, result; cost=spent[] + 1)
    change === nothing || return change
    result = scheduled_algebra_rule(expr, ctx, rules -> rules.products)
    change = simplification_proposal(ctx, expr, :product, result)
    change === nothing || return change
    change = propose_simplification(ctx, expr, :ordering; cost=0,
                                    check=nothing) do scratch
        bound_ordering_step(expr, scope, relations, scratch; max_terms=ordering_branch_capacity(visits), prefixes)
    end
    change === nothing || return change
    if expr.method === (+) &&
       (visit.ordered || (visit.exponential_pair_changed && !contains_operator_function(expr)))
        cost = visit.ordered ? 0 : 1
        return propose_simplification(ctx, expr, :collection; cost,
                                       check=nothing) do _
            collect_coefficients(expr, relations)
        end
    end
    return nothing
end

# These declarations can only match words with overlapping support. A
# disjoint atomic result can retire without revisiting the individual
# factors if no matching identity, scalar equation or general rule may change them.
function stable_disjoint_rule(rule)
    rule isa Union{BasisActionRule,BasisOverlapRule,SpectralOverlapRule,BoundParametricBasisAction} &&
        return true
    rule isa PreparedQuantumRule && rule.lhs.method === (*) || return false
    support = canonical_expression_systems(rule.lhs)
    length(support) == 1 || return false
    return count(term -> canonical_expression_systems(term) == support, rule.lhs.arguments) >= 2
end

function stable_disjoint_scope(ctx)
    isempty(ctx.relations.equations) && isempty(ctx.relations.rules) || return false
    return all(quantum_bindings(ctx.scope)) do algebra
        rules = prepared_quantum_rules(algebra)
        return all(stable_disjoint_rule, rules.actions) &&
               all(stable_disjoint_rule, rules.products) &&
               all(rule -> rule isa PreparedQuantumRule && rule.lhs.method === (+), rules.commutators)
    end
end

function stable_disjoint_word(expr, scope, relations)
    expr.method === (*) || return false
    atoms = expr.arguments
    disjoint_atomic_word(expr) || return false
    for (index, term) in pairs(atoms)
        term.method === identity && !quantum_identity_operand(term) || return false
        atom = quantum_leaf(term)
        atom !== nothing && atom.method === zero && return false
        systems = canonical_expression_systems(term)
        if isempty(systems)
            index == 1 || return false
            coefficient = known_quantum_coefficient(term, relations)
            coefficient !== nothing && is_concrete_scalar(coefficient) &&
                !iszero(coefficient) && !isone(coefficient) || return false
        else
            for algebra in quantum_bindings(scope)
                algebra.space !== nothing && !(algebra.space in systems) && continue
                any(identity -> family_identity_match(term, identity.left), algebra.identities) && return false
            end
        end
    end
    return true
end

function reduce_expression(expr, ctx)
    (; scope, relations, values, counters) = ctx
    visits = [SimplificationVisit(expr, ctx)]
    prefixes = OrderedPolynomialPrefixes(counters)
    cache = nothing
    disjoint_scope = nothing
    path_cache = nothing
    while !isempty(visits)
        visit = last(visits)
        current = visit.expression
        if cache === nothing && requires_joint_path(current)
            cache = joint_simplification_cache(values, counters)
        end
        held = current.method === identity || is_operator_function(current.method) ||
               is_held_binding(current.method)
        terminal = false
        if visit.child == 0
            counters === nothing || (counters.visited_nodes += 1)
            if visit.contraction_processed && stable_disjoint_word(current, scope, relations)
                disjoint_scope === nothing && (disjoint_scope = stable_disjoint_scope(ctx))
                terminal = disjoint_scope
            end
            change = terminal ? nothing : simplification_before_children(current, ctx, cache, visit)
            polynomial_slots = nothing
            if !terminal && change === nothing && !visit.ordered && current.method === (+)
                slot_context = standalone_ordering_sum(visits) ? nothing : ctx
                slots_out = slot_context === nothing ? nothing :
                            Ref{Union{Nothing,Vector{Union{Nothing,CanonicalExpr}}}}(nothing)
                change = propose_simplification(ctx, current, :ordering; cost=0,
                                                check=nothing) do scratch
                    early_polynomial_ordering(current, scope, relations, scratch,
                                              ordering_branch_capacity(visits), counters;
                                              slot_context, slots_out)
                end
                if change !== nothing && slots_out !== nothing
                    polynomial_slots = slots_out[]
                end
            end
            if !terminal && change === nothing && !visit.plain_ordering_exhausted &&
               current.method === (+) && standalone_ordering_sum(visits)
                change = propose_simplification(ctx, current, :ordering; cost=0,
                                                check=nothing) do scratch
                    plain_ordering_round(current, scope, relations, scratch,
                                         ordering_branch_capacity(visits), counters)
                end
                visit.plain_ordering_exhausted = change === nothing
            end
            if !terminal && change === nothing && length(visits) == 1 &&
               current.method === (+) && visit.ordered_sum_slots === nothing
                staged = prepare_ordered_sum_slots(current, ctx)
                visit.ordered_sum_slots = staged === nothing ? false : staged.slots
                if staged !== nothing
                    change = staged.change
                    counters === nothing || (counters.ordered_sum_slot_edits += staged.edits)
                end
            end
            if change !== nothing
                if change.replacement isa Number && length(visits) == 1
                    commit_simplification!(ctx, change)
                    return change.replacement, true
                end
                candidate = retain_joint_scope(simplification_expression(change.replacement), current.algebra)
                remember_simplification_edit!(visits, current, candidate, change.rule)
                commit_simplification!(ctx, change)
                visit.expression = candidate
                visit.sum_endpoints = nothing
                change.rule === :ordered_sum_slots || (visit.ordered_sum_slots = polynomial_slots)
                visit.plain_ordering_exhausted = false
                visit.contraction_exhausted = false
                visit.contraction_processed = change.rule === :contraction
                visit.changed = true
                visit.ordered |= change.rule === :ordering
                visit.exponential_pair_changed |= change.rule === :operator_function &&
                                                  contains_exponential_pair(current)
                visit.stable_children = 0
                continue
            end
            visit.child = terminal ? length(current.arguments) + 1 : visit.stable_children + 1
        end
        if !held && visit.child <= length(current.arguments)
            child = current.arguments[visit.child]
            slots = visit.ordered_sum_slots
            if slots isa Vector && visit.child <= length(slots) && slots[visit.child] === child
                counters === nothing || (counters.ordered_sum_slot_reuses += 1)
                visit.child += 1
                continue
            end
            if child isa CanonicalExpr
                push!(visits, SimplificationVisit(child, ctx;
                                                 contraction_processed=visit.contraction_processed))
                continue
            end
            visit.child += 1
            continue
        end
        change = terminal ? nothing : simplification_after_children(current, ctx, cache, visits, prefixes)
        if change !== nothing
            candidate = retain_joint_scope(change.replacement, current.algebra)
            remember_simplification_edit!(visits, current, candidate, change.rule)
            commit_simplification!(ctx, change)
            visit.expression = candidate
            visit.sum_endpoints = nothing
            visit.ordered_sum_slots = nothing
            visit.plain_ordering_exhausted = false
            visit.contraction_exhausted = false
            visit.contraction_processed = false
            visit.changed = true
            visit.ordered |= change.rule === :ordering
            visit.child = 0
            visit.stable_children = 0
            continue
        end
        pop!(visits)
        isempty(visits) && return current, visit.changed
        parent = last(visits)
        if visit.changed
            original = parent.expression
            rebuilt = retain_joint_scope(rebuild_ordering_correction(original, current, parent.child, visit.ordered),
                                         original.algebra)
            acceptable = if original.method === (+) && scope !== nothing
                if path_cache === nothing
                    proofs = (; entries=Dict{JointReductionKey,Tuple{Bool,Bool}}(), counters)
                    conditions = (; entries=Dict{JointReductionKey,Tuple}(), counters)
                    path_cache = (; proofs, conditions)
                end
                check_rebuilt_sum_path(original, rebuilt, current, ctx, path_cache, parent)
            else
                simplification_path_check(original, rebuilt, ctx)
            end
            if acceptable
                requires_joint_path(original) && spend_joint_step!(ctx.remaining)
                if requires_joint_path(original) && ctx.record_commits && counters !== nothing
                    counters.logical_cost += 1
                end
                remember_simplification_edit!(visits, original, rebuilt, :child)
                parent.expression = rebuilt
                parent.contraction_exhausted = false
                parent.contraction_processed = false
                parent.changed = true
                parent.ordered |= visit.ordered
                parent.exponential_pair_changed |= visit.exponential_pair_changed
                # Flattening an edited child can change its arity, so retain
                # stable siblings only through the preceding position.
                prefix = parent.child - 1
                parent.stable_children = prefix <= length(rebuilt.arguments) &&
                    all(index -> rebuilt.arguments[index] === original.arguments[index], 1:prefix) ?
                    prefix : 0
                parent.child = 0
                continue
            end
            visit.initial_budget == ctx.remaining[] || clear_polynomial_prefixes!(prefixes)
            restore_simplification_budget!(ctx, visit)
        end
        parent.child += 1
    end
end

function standalone_ordering_sum(visits)
    for i in 1:length(visits)-1
        visits[i].expression.method === (*) && return false
    end
    return true
end

function simplify_quantum_scheduled(expr, scope, relations, max_steps; local_algebra=scope, counters=nothing)
    ctx = SimplificationContext(scope, relations, algebra_step_budget(max_steps); counters)
    return simplify_quantum(expr, ctx; local_algebra)
end

function simplify_quantum(expr, ctx::SimplificationContext;
                          local_algebra=ctx.scope, unwrap_scalar=true, decline_adjoint=false)
    (; scope, relations) = ctx
    if !requires_joint_path(expr) && local_algebra isa QAlgebra && local_algebra.space !== nothing
        check_quantum_system(expr, local_algebra.space)
    end
    result, changed = reduce_expression(expr, ctx)
    result isa Number && return unwrap_scalar ? result : simplification_expression(result)
    if !contains_operator_function(result) && !formal_operator_endomorphism(result, scope, relations)
        conditions = joint_domain_conditions(result, relations)
        if unresolved_operator_adjoint(result, relations)
            algebra = simplification_algebra(result, scope)
            if algebra !== nothing
                scratch = Ref(one(ctx.remaining[]))
                scaled = scaled_declared_symbolic_operator(result, algebra, relations, scratch)
                if scaled !== nothing
                    change = simplification_proposal(ctx, result, :formal_coefficient, scaled;
                                                     cost=one(scratch[]) - scratch[])
                    change === nothing || commit_simplification!(ctx, change)
                    return retain_joint_scope(scaled, scope)
                end
            end
            decline_adjoint && return nothing
            throw(ArgumentError("an operator adjoint requires boundedness or a declared action"))
        end
        if isempty(conditions) && requires_joint_path(expr)
            result = early_zero_joint_ket(expr, result)
        end
        if unwrap_scalar && isempty(conditions) && quantum_role(result, relations) === :scalar
            value = evaluate_joint_scalar_expression(result, relations)
            if requires_joint_path(result) || local_algebra === nothing || value isa Number ||
               result.method === identity || changed
                value isa ScalarQuotient && return resolve_scalar(value, relations)
                return reduce_exact_scalar(value, relations)
            end
        end
    end
    return retain_joint_scope(result, scope)
end
