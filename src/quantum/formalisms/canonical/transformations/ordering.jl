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
                                before_expansion=nothing)
    weight, word = ordering_word(term, relations)
    for index in ordering_inversions(word, ranks, local_only)
        pair = (word[index], word[index + 1])
        law = operator_exchange(pair..., scope, relations)
        law.replacement === nothing && continue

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

function bound_ordering_step(expr::CanonicalExpr, scope, relations, remaining; max_terms=4096)
    expr.method in ((*), (-)) || return nothing
    order = default_operator_order(expr, scope)
    isempty(order) && return nothing
    scoped = retain_joint_scope(expr, scope)
    ranks = ordering_ranks(scoped, order)
    active_relations = empty_quantum_relations(relations) ? relations : quantum_rewrite_relations(scoped, relations)
    exchange = ordering_exchange_step(scoped, ranks, scope, active_relations, max_terms, true)
    exchange === nothing && return nothing
    result = retain_joint_scope(ordered_sum(exchange.terms, scope), scope)
    if same_simplification_state(scoped, result)
        remaining[] > 0 || throw(ArgumentError("the operator ordering exceeds max_steps"))
        throw(ArgumentError("a cycle was detected in operator ordering through $(exchange.law.rule) at $(scoped)"))
    end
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

# Simplification orders the existing words only. Distribution remains
# explicit because it can increase a factored polynomial dramatically.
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
    current = expand_input ? expand(expr, relations; max_terms) : expr
    Branch = NamedTuple{(:term, :parent),Tuple{CanonicalExpr,Int}}
    branches = Branch[(; term, parent=0) for term in ordering_summands(current)]
    ancestors = Tuple{OrderedQuantumWord,Int}[]
    steps = NamedTuple[]
    initial_budget = remaining[]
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
