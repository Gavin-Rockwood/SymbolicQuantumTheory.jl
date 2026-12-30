function ordering_generator(expr)
    expr isa CanonicalExpr || return false
    atom = expr.method === adjoint ? only(expr.arguments) : expr
    atom.method === identity && only(atom.arguments) isa CanonicalLeaf || return false
    paths = local_quantum_paths(expr)
    length(paths) == 1 || return false
    path = only(paths)
    return path.input !== nothing && isequal(path.input, path.output)
end

function ordering_ranks(expr, order)
    ranks = CanonicalExpr[]
    for generator in order
        ordering_generator(generator) || throw(ArgumentError("operator order entries must be canonical generators"))
        quantum_rewrite_scope(expr.algebra, generator) ||
            throw(ArgumentError("an ordered generator belongs to a different algebra scope"))
        any(previous -> same_rewrite_order(previous, generator), ranks) &&
            throw(ArgumentError("operator order entries must be distinct"))
        push!(ranks, generator)
    end
    return ranks
end

ordering_rank(factor, ranks) = something(findfirst(generator -> same_rewrite_order(factor, generator), ranks), 0)

function ordering_inversions(word, ranks, local_only)
    positions = map(factor -> ordering_rank(factor, ranks), word)
    return (i for i in 1:(length(word) - 1)
            if positions[i] > positions[i + 1] > 0 &&
               (!local_only || isequal(canonical_expression_systems(word[i]),
                                       canonical_expression_systems(word[i + 1]))))
end

ordering_summands(expr) = expr.method === (+) ? expr.arguments : (expr,)

function ordering_context(weight, word, index, replacement, scope)
    operands = (word[1:index-1]..., replacement, word[index+2:end]...)
    return retain_joint_scope(weighted_quantum_word(weight, operands), scope)
end

function remove_ordering_identities(term, relations)
    negative = term.method === (-)
    word = negative ? only(term.arguments) : term
    word.method === (*) || return term
    result = quantum_identity_product(word)
    result === word && return term
    candidate = negative ? -result : result
    checked_ordering_exchange(term, candidate, relations) || return term
    return retain_joint_scope(candidate, term.algebra)
end

function ordering_cycle(word, parent, ancestors)
    key = OrderedQuantumWord(word)
    while parent > 0
        earlier, parent = ancestors[parent]
        isequal(earlier, key) && return true
    end
    return false
end

function ordering_word(term, relations)
    try
        return ordered_weight_and_word(term, relations)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return 1, CanonicalExpr[term]
    end
end

function ordering_replacement(weight, word, index, replacement, scope)
    try
        return ordering_context(weight, word, index, replacement, scope)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
end

function constant_ordering_terms(term, weight, word, index, law, scope, relations, available)
    constant = get(law, :constant, nothing)
    constant === nothing && return nothing
    declared_formal_expansion_word(term, scope, relations; allow_scalar_guards=true) || return nothing
    available >= 2 || throw(ArgumentError("the quantum expansion exceeds max_terms"))

    prefix, suffix = word[1:index-1], word[index+2:end]
    swapped = (prefix..., word[index+1], word[index], suffix...)
    remainder = (prefix..., suffix...)
    system = only(canonical_expression_systems(constant.identity))
    if !any(factor -> any(isequal(system), canonical_expression_systems(factor)), remainder)
        remainder = (prefix..., constant.identity, suffix...)
    end
    signed_weight = constant.sign == 1 ? weight : -weight
    return (retain_joint_scope(weighted_quantum_word(weight, swapped), scope),
            retain_joint_scope(weighted_quantum_word(signed_weight, remainder), scope))
end

function unresolved_ordering(expr, ranks, relations, local_only)
    unresolved = NamedTuple[]
    for term in ordering_summands(expr)
        _, word = ordering_word(term, relations)
        for index in ordering_inversions(word, ranks, local_only)
            pair = (word[index], word[index + 1])
            law = operator_exchange(pair..., expr.algebra, relations)
            reason = law.replacement === nothing ? law.reason : :guard
            push!(unresolved, (; pair, reason))
        end
    end
    return unresolved
end

function default_operator_order(expr::CanonicalExpr, scope=expr.algebra)
    bindings = quantum_bindings(scope)
    all(algebra -> isempty(getfield(algebra, :_rules).order), bindings) && return ()
    systems = canonical_expression_systems(expr)
    return Tuple(Iterators.flatten(
        algebra.order for algebra in bindings
        if algebra.space === nothing || any(isequal(algebra.space), systems)))
end

# Find one declared exchange in this word. Explicit ordering supplies its
# branch-specific cycle and step checks before materializing the expansion.
function ordering_exchange_step(term, ranks, scope, relations, available, local_only;
                                before_expansion=nothing, central_only=false)
    weight, word = ordering_word(term, relations)
    for index in ordering_inversions(word, ranks, local_only)
        pair = (word[index], word[index + 1])
        law = operator_exchange(pair..., scope, relations)
        law.replacement === nothing && continue
        if central_only && proved_polynomial_exchange_constant(law, pair..., relations) === nothing
            continue
        end

        terms = constant_ordering_terms(term, weight, word, index, law, scope, relations, available)
        if terms === nothing
            candidate = ordering_replacement(weight, word, index, law.replacement, scope)
            candidate === nothing && continue
            count = expansion_term_count(candidate, available)
            checked_ordering_exchange(term, candidate, relations) || continue
        end
        before_expansion === nothing || before_expansion(word)
        if terms === nothing
            distributed = expand(candidate, relations; max_terms=available)
            length(ordering_summands(distributed)) == count || continue
            terms = ordering_summands(distributed)
            if !any(quantum_identity_operand, word)
                terms = map(term -> remove_ordering_identities(term, relations), terms)
            end
            collected = collect_coefficients(ordered_sum(terms, scope), relations)
            terms = ordering_summands(collected)
        end
        return (; terms, word, pair, law)
    end
    return nothing
end

function polynomial_override_relevant(expr, ranks)
    expr isa CanonicalExpr || return true
    (scalar_weight_syntax(expr) || quantum_identity_operand(expr)) && return true
    ordering_generator(expr) && return !iszero(ordering_rank(expr, ranks))
    return !(expr.method in ((+), (-), (*))) ||
           canonical_arguments_all(child -> polynomial_override_relevant(child, ranks), expr.arguments)
end

function simplification_polynomial_ordering_allowed(scope, relations, ranks)
    # General rewrites can match words exposed by distribution. Keep them on
    # the ordinary scheduler path so they get to run before any exchanges.
    any(rule -> rule.from isa CanonicalExpr || rule.to isa CanonicalExpr, relations.rules) && return false
    any(eq -> eq.left isa CanonicalExpr || eq.right isa CanonicalExpr, relations.equations) && return false
    return all(quantum_bindings(scope)) do algebra
        rules = getfield(algebra, :_rules)
        isempty(rules.identities) || return false
        any(rules.adjoints) do rule
            !(rule isa Pair) || polynomial_override_relevant(first(rule), ranks) ||
                polynomial_override_relevant(last(rule), ranks)
        end && return false
        prepared = prepared_quantum_rules(algebra)
        any(prepared.products) do rule
            !(rule isa PreparedQuantumRule) || polynomial_override_relevant(rule.lhs, ranks)
        end && return false
        return all(prepared.commutators) do rule
            rule isa PreparedQuantumRule &&
                (!polynomial_override_relevant(rule.lhs, ranks) ||
                 all(ordering_generator, commutator_rule_operands(rule.lhs)))
        end
    end
end

function early_polynomial_ordering_allowed(scope, relations, ranks)
    simplification_polynomial_ordering_allowed(scope, relations, ranks) || return false
    for algebra in quantum_bindings(scope), rule in prepared_quantum_rules(algebra).actions
        rule isa Union{BasisActionRule,BasisOverlapRule,SpectralOverlapRule,BoundParametricBasisAction} && continue
        rule isa PreparedQuantumRule && !polynomial_override_relevant(rule.lhs, ranks) || return false
    end
    any(rank -> operator_family_atom(rank, rank.method === adjoint) !== nothing, ranks) && return false
    for left in ranks
        left.method === adjoint || continue
        right = only(left.arguments)
        iszero(ordering_rank(right, ranks)) && continue
        quantum_gram_factor(left, right, relations) === nothing || return false
    end
    return true
end

# Only skip traversal of products of affine factors. Nested operator words
# may contain direct actions or recognized commutators before distribution.
function early_polynomial_affine_term(expr, ranks)
    scalar_weight_syntax(expr) && return true
    if expr.method === (-)
        return early_polynomial_affine_term(only(expr.arguments), ranks)
    elseif expr.method === (*)
        operators = 0
        for factor in expr.arguments
            scalar_weight_syntax(factor) && continue
            iszero(ordering_rank(factor, ranks)) && return false
            operators += 1
        end
        return operators <= 1
    end
    return !iszero(ordering_rank(expr, ranks))
end

function add_ordered_polynomial!(groups, slots, data, relations)
    boundaries = data.endpoints.inputs
    index = findfirst(groups) do group
        isequal(group.ranks, data.ranks) && isequal(group.boundaries, boundaries) &&
            isequal(group.relations, relations)
    end
    if index === nothing
        push!(groups, OrderedPolynomialGroup(data.ranks, boundaries, relations, OrderedPolynomial()))
        index = length(groups)
    end
    weights = groups[index].weights
    # Keep a position for the group's typed zero if it has no survivors.
    table = isempty(data.table) ? (ntuple(_ -> 0, length(data.ranks)) => 0,) : data.table
    for (powers, weight) in table
        if !haskey(weights, powers)
            push!(slots, (index, powers))
        end
        weights[powers] = affine_scalar_sum(get(weights, powers, 0), weight, relations)
    end
    return nothing
end

function materialize_ordered_groups(groups, slots, scope, counters, handoff)
    empty_groups = [all(is_additive_zero, values(group.weights)) for group in groups]
    terms = CanonicalExpr[]
    certified = handoff === nothing ? nothing : Union{Nothing,CanonicalExpr}[]
    sizehint!(terms, length(slots))
    for (position, slot) in pairs(slots)
        if slot isa CanonicalExpr
            push!(terms, slot)
            certified === nothing || push!(certified, nothing)
            continue
        end
        index, powers = slot
        group = groups[index]
        weight = group.weights[powers]
        if !is_additive_zero(weight)
            finalized = handoff === nothing ? nothing : handoff.weights[position]
            literal = finalized === nothing ? basis_literal(weight) : finalized
            term = ordered_polynomial_term(powers, literal, group.ranks, group.boundaries, group.relations)
            push!(terms, term)
            certified === nothing || push!(certified, finalized === nothing ? nothing : term)
            counters === nothing || (counters.ordered_polynomial_materializations += 1)
        elseif empty_groups[index]
            push!(terms, operator_function_zero(group.boundaries, scope))
            certified === nothing || push!(certified, nothing)
            empty_groups[index] = false
        end
    end
    return terms, certified
end

function early_polynomial_branch(term, scope, relations, remaining, max_terms, prefixes)
    factored_ordering_product(term) || return nothing
    order = default_operator_order(term, scope)
    isempty(order) && return nothing
    scoped = retain_joint_scope(term, scope)
    ranks = ordering_ranks(scoped, order)
    active = empty_quantum_relations(relations) ? relations : quantum_rewrite_relations(scoped, relations)
    _, factors = ordered_weight_and_word(scoped, active)
    all(factors) do factor
        if factor.method === (+)
            return canonical_arguments_all(item -> early_polynomial_affine_term(item, ranks), factor.arguments)
        end
        return early_polynomial_affine_term(factor, ranks)
    end || return nothing
    local_scope = substitution_scope(scope, canonical_expression_systems(scoped))
    eligible = used -> early_polynomial_ordering_allowed(local_scope, active, used)
    data = prepare_ordered_polynomial(scoped, ranks, scope, active, remaining;
                                      max_terms, eligible, prefixes,
                                      step_limit_message="the quantum algebra rewrite step limit was exceeded")
    data === nothing && return nothing
    if operator_endomorphism_endpoints(data.endpoints) &&
       isempty(formal_operator_conditions(scoped, active)) &&
       all(weight -> weight isa Number && exact_basis_scalar(weight) &&
                     isempty(domain_conditions(weight, active)), values(data.table))
        # The per-input proof above establishes the affine exchange law,
        # full local boundaries and absence of guards. Validate the sum
        # after materialization, without building a separate branch tree.
        data.repeated === nothing || remember_polynomial_prefix!(prefixes, data.repeated)
        remaining[] = data.remaining
        return (; data, relations=active)
    end
    return ordered_polynomial_expression(data, scoped, scope, active, remaining, prefixes)
end

function early_polynomial_ordering(expr, scope, relations, remaining, max_terms, counters;
                                   slot_context=nothing, slots_out=nothing)
    expr.method === (+) || return nothing
    canonical_arguments_any(factored_ordering_product, expr.arguments) || return nothing
    prefixes = OrderedPolynomialPrefixes(counters)
    groups = OrderedPolynomialGroup[]
    slots = Union{CanonicalExpr,Tuple{Int,Tuple}}[]
    available = max_terms - length(expr.arguments) + 1
    changed = false
    for term in expr.arguments
        candidate = try
            early_polynomial_branch(term, scope, relations, remaining, available, prefixes)
        catch error
            if error isa ArgumentError &&
               error.msg in ("the quantum algebra rewrite step limit was exceeded",
                             "the quantum expansion exceeds max_terms")
                # An earlier sibling may free terms or retire work when the
                # regular traversal runs. Discard this speculative edit.
                return nothing
            end
            rethrow()
        end
        if candidate === nothing
            push!(slots, term)
        else
            changed = true
            if candidate isa CanonicalExpr
                if candidate.method === (+)
                    append!(slots, candidate.arguments)
                    available -= length(candidate.arguments) - 1
                else
                    push!(slots, candidate)
                end
            else
                add_ordered_polynomial!(groups, slots, candidate.data, candidate.relations)
                available -= max(0, length(candidate.data.table) - 1)
            end
        end
    end
    changed || return nothing
    handoff = slot_context === nothing || slots_out === nothing ? nothing :
              ordered_polynomial_slot_plan(expr, groups, slots, slot_context, remaining[])
    terms, certified = materialize_ordered_groups(groups, slots, scope, counters, handoff)
    result = retain_joint_scope(ordered_sum(terms, scope), scope)
    checked_ordering_exchange(retain_joint_scope(expr, scope), result, relations) || return nothing
    if handoff !== nothing
        remaining[] -= handoff.cost
        if result.method === (+) && length(result.arguments) == length(terms)
            slots_out[] = certified
        end
        counters === nothing || (counters.ordered_polynomial_slot_handoffs += handoff.finalized)
    end
    return result
end

function inverted_plain_ordering_term(term, ranks)
    while term.method === (-)
        term = only(term.arguments)
    end
    factors = term.method === (*) ? term.arguments : (term,)
    previous = 0
    inverted = false
    for factor in factors
        scalar_weight_syntax(factor) && continue
        if quantum_identity_operand(factor)
            previous = 0
            continue
        end
        rank = ordering_rank(factor, ranks)
        iszero(rank) && return false
        inverted |= previous > rank
        previous = rank
    end
    return inverted
end

function collect_ordering_round_terms(expr, generated, relations)
    expr.method === (+) || return expr
    groups = Dict{OrderedQuantumWord,Vector{Int}}()
    for term in generated
        _, word = ordering_word(term, relations)
        get!(() -> Int[], groups, OrderedQuantumWord(word))
    end
    for (index, term) in pairs(expr.arguments)
        _, word = ordering_word(term, relations)
        indices = get(groups, OrderedQuantumWord(word), nothing)
        indices === nothing || push!(indices, index)
    end
    replacements = Dict{Int,CanonicalExpr}()
    omitted = BitSet()
    for indices in values(groups)
        length(indices) > 1 || continue
        group = ordered_sum(CanonicalExpr[expr.arguments[i] for i in indices], expr.algebra)
        reduced = collect_coefficients(group, relations)
        isequal(group, reduced) && continue
        replacements[first(indices)] = reduced
        union!(omitted, Iterators.drop(indices, 1))
    end
    isempty(omitted) && return expr
    terms = CanonicalExpr[get(replacements, i, expr.arguments[i])
                          for i in 1:length(expr.arguments) if !(i in omitted)]
    result = retain_joint_scope(ordered_sum(terms, expr.algebra), expr.algebra)
    return checked_ordering_exchange(expr, result, relations) ? result : expr
end

function plain_ordering_round(expr, scope, relations, remaining, max_terms, counters)
    ranks = default_operator_order(expr, scope)
    isempty(ranks) && return nothing
    terms = nothing
    generated = nothing
    available = max_terms - length(expr.arguments) + 1
    changed = 0
    for (index, term) in pairs(expr.arguments)
        exchange = nothing
        if inverted_plain_ordering_term(term, ranks)
            systems = canonical_expression_systems(term)
            if length(systems) != 1
                terms === nothing || push!(terms, term)
                continue
            end
            scoped = retain_joint_scope(term, scope)
            active = empty_quantum_relations(relations) ? relations : quantum_rewrite_relations(scoped, relations)
            local_scope = substitution_scope(scope, systems)
            used_ranks = BitSet()
            polynomial_used_ranks!(used_ranks, term, ranks)
            used = CanonicalExpr[ranks[i] for i in used_ranks]
            if early_polynomial_ordering_allowed(local_scope, active, used) &&
               declared_formal_expansion_word(scoped, scope, active)
                remaining[] > 0 || return nothing
                exchange = try
                    ordering_exchange_step(scoped, ranks, scope, active, available, true; central_only=true)
                catch error
                    error isa ArgumentError && error.msg == "the quantum expansion exceeds max_terms" &&
                        return nothing
                    rethrow()
                end
            end
        end
        if exchange === nothing
            terms === nothing || push!(terms, term)
        else
            if terms === nothing
                terms = CanonicalExpr[expr.arguments[i] for i in 1:index-1]
                generated = CanonicalExpr[]
            end
            append!(terms, exchange.terms)
            append!(generated, exchange.terms)
            available -= length(exchange.terms) - 1
            changed += 1
            spend_joint_step!(remaining)
        end
    end
    terms === nothing && return nothing
    result = retain_joint_scope(ordered_sum(terms, scope), scope)
    checked_ordering_exchange(retain_joint_scope(expr, scope), result, relations) || return nothing
    result = collect_ordering_round_terms(result, generated, relations)
    isequal(expr, result) && return nothing
    if counters !== nothing
        counters.plain_ordering_rounds += 1
        counters.plain_ordering_terms += changed
    end
    return result
end

function bound_ordering_step(expr::CanonicalExpr, scope, relations, remaining; max_terms=4096, prefixes=nothing)
    expr.method in ((*), (-)) || return nothing
    order = default_operator_order(expr, scope)
    isempty(order) && return nothing
    scoped = retain_joint_scope(expr, scope)
    ranks = ordering_ranks(scoped, order)
    active_relations = empty_quantum_relations(relations) ? relations : quantum_rewrite_relations(scoped, relations)
    if factored_ordering_product(scoped)
        local_scope = substitution_scope(scope, canonical_expression_systems(scoped))
        eligible = used -> simplification_polynomial_ordering_allowed(local_scope, active_relations, used)
        polynomial = ordered_polynomial_branch(scoped, ranks, scope, active_relations, remaining;
                                               max_terms, eligible, prefixes,
                                               step_limit_message="the quantum algebra rewrite step limit was exceeded")
        polynomial === nothing || return polynomial
    end
    exchange = ordering_exchange_step(scoped, ranks, scope, active_relations, max_terms, true)
    exchange === nothing && return nothing
    result = retain_joint_scope(ordered_sum(exchange.terms, scope), scope)
    if same_simplification_state(scoped, result)
        remaining[] > 0 || throw(ArgumentError("the operator ordering exceeds max_steps"))
        throw(ArgumentError("a cycle was detected in operator ordering through $(exchange.law.rule) at $(scoped)"))
    end
    spend_joint_step!(remaining)
    return result
end

function edited_quantum_sum(expr, replacement, position, omit=0)
    arguments = expr.arguments
    terms = CanonicalExpr[]
    sizehint!(terms, length(arguments))
    for index in 1:length(arguments)
        index == omit && continue
        push!(terms, index == position ? replacement : arguments[index])
    end
    return ordered_sum(terms, expr.algebra)
end

function rebuild_ordering_correction(parent, child, position, ordered)
    parent.method === (+) && return edited_quantum_sum(parent, child, position)
    if ordered && parent.method === (-) && child.method === (+)
        return ordered_sum(CanonicalExpr[negate_expanded_quantum(term) for term in child.arguments],
                           parent.algebra)
    end
    arguments = Base.setindex(parent.arguments, child, position)
    return quantum_rebuild(parent.method, arguments)
end

# Coefficient extraction has already expanded these words before calling
# this helper.
function order_bound_operators(expr::CanonicalExpr, scope, relations, remaining; max_terms=4096)
    order = default_operator_order(expr, scope)
    isempty(order) && return expr
    scoped = retain_joint_scope(expr, scope)
    return ordering_rewrite(scoped, order, relations, remaining;
                            trace=false, max_terms, local_only=true, expand_input=false)
end

"""
    order_operators(expr, (A, B, ...), [relations]; trace=false, max_steps=1000, max_terms=4096)
    order_operators(expr; relations=Relations(), trace=false, max_steps=1000, max_terms=4096)

Order listed generators from left to right. An inverted adjacent pair can
exchange when a scoped law supplies its correction. Unlisted operators stay
in place as barriers. Omitting the order uses each bound algebra's declared
order without exchanging operators across different systems. An explicit
tuple takes precedence over the declarations.

Expand and collect the correction terms while preserving canonical paths.
For a factored local polynomial with proved scalar commutators, collect
equivalent ordered monomials during multiplication. This can avoid the
larger expansion of the original written words. Powers of exact affine
combinations can use a finite coefficient formula when all exchanges are
scalar. The listed order still determines the order of each monomial.
Cycles and exceeded step or term limits raise `ArgumentError`. With
`trace=true` return the expression, steps, and unresolved inversions.
"""
function order_operators(expr::CanonicalExpr, order::Tuple, relations::Relations=Relations();
                         trace::Bool=false, max_steps::Integer=1000, max_terms::Integer=4096)
    max_steps >= 0 || throw(ArgumentError("max_steps must be nonnegative"))
    return ordering_rewrite(expr, order, relations, Ref(max_steps);
                            trace, max_terms, local_only=false, expand_input=true)
end

function order_operators(expr::CanonicalExpr; relations::Relations=Relations(),
                         trace::Bool=false, max_steps::Integer=1000, max_terms::Integer=4096)
    max_steps >= 0 || throw(ArgumentError("max_steps must be nonnegative"))
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    order = default_operator_order(expr)
    if isempty(order)
        return trace ? (; expression=expr, steps=NamedTuple[], unresolved=NamedTuple[]) : expr
    end
    return ordering_rewrite(expr, order, relations, Ref(max_steps);
                            trace, max_terms, local_only=true, expand_input=true)
end

function ordering_rewrite(expr, order, relations, remaining; trace, max_terms, local_only, expand_input)
    ranks = ordering_ranks(expr, order)
    scope = expr.algebra
    relations = quantum_rewrite_relations(expr, relations)
    initial_budget = remaining[]
    candidate = expand_input && !trace ?
                order_factored_branches(expr, ranks, relations, remaining; max_terms) : expr
    current = expand_input ? expand(candidate, relations; max_terms) : candidate
    Branch = NamedTuple{(:term, :parent),Tuple{CanonicalExpr,Int}}
    branches = Branch[(; term, parent=0) for term in ordering_summands(current)]
    ancestors = Tuple{OrderedQuantumWord,Int}[]
    steps = NamedTuple[]
    position = 1
    while position <= length(branches)
        term, parent = branches[position]
        available = max_terms - length(branches) + 1
        before_expansion = function (word)
            ordering_cycle(word, parent, ancestors) && throw(ArgumentError("a cycle was detected in operator ordering"))
            remaining[] > 0 || throw(ArgumentError("the operator ordering exceeds max_steps"))
        end
        exchange = ordering_exchange_step(term, ranks, scope, relations, available, local_only; before_expansion)
        if exchange === nothing
            position += 1
            continue
        end
        (; terms, word, pair, law) = exchange
        push!(ancestors, (OrderedQuantumWord(word), parent))
        replacements = Branch[(; term, parent=length(ancestors)) for term in terms]
        splice!(branches, position, replacements)
        remaining[] -= 1
        if trace
            result = retain_joint_scope(ordered_sum(map(first, branches), scope), scope)
            push!(steps, (; pair, law.rule, law.premises, result))
        end
    end
    if remaining[] != initial_budget
        current = collect_coefficients(ordered_sum(map(first, branches), scope), relations)
        current = retain_joint_scope(current, scope)
    end
    return trace ? (; expression=current, steps, unresolved=unresolved_ordering(current, ranks, relations, local_only)) : current
end
