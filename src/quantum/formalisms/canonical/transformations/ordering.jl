function ordering_generator(expr)
    expr isa CanonicalExpr || return false
    atom = expr.method === adjoint ? only(expr.arguments) : expr
    atom.method === identity && only(atom.arguments) isa Map || return false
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

function ordering_inversions(word, ranks)
    positions = map(factor -> ordering_rank(factor, ranks), word)
    return (index for index in 1:(length(word) - 1) if positions[index] > positions[index + 1] > 0)
end

ordering_summands(expr) = expr.method === (+) ? expr.arguments : (expr,)

function ordering_context(weight, word, index, replacement, scope)
    operands = (word[1:index-1]..., replacement, word[index+2:end]...)
    return retain_joint_scope(weighted_quantum_word(weight, operands), scope)
end

function checked_ordering_exchange(before, after, relations)
    if isempty(relations.assumptions) && total_operator_syntax(before, relations) &&
       total_operator_syntax(after, relations)
        try
            return same_joint_endpoints(before, after)
        catch error
            error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
            return false
        end
    end
    return accepted_replacement(before, after, relations, false)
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

function unresolved_ordering(expr, ranks, relations)
    unresolved = NamedTuple[]
    for term in ordering_summands(expr)
        _, word = ordering_word(term, relations)
        for index in ordering_inversions(word, ranks)
            pair = (word[index], word[index + 1])
            law = operator_exchange(pair..., expr.algebra, relations)
            reason = law.replacement === nothing ? law.reason : :guard
            push!(unresolved, (; pair, reason))
        end
    end
    return unresolved
end

"""
    order_operators(expr, (A, B, ...), [relations]; trace=false, max_steps=1000, max_terms=4096)

Order listed generators from left to right. An inverted adjacent pair can
exchange when a scoped law supplies its correction. Unlisted operators stay
in place as barriers. Expand and collect the correction terms while preserving
canonical paths. Cycles and exceeded step or term limits raise `ArgumentError`.

With `trace=true` return `(expression, steps, unresolved)` as a named tuple.
Each step contains `pair`, `rule`, `premises`, and the full `result` after that
exchange. `expression` is the collected final result. Unresolved inversions
report the `pair` and the `reason`.
"""
function order_operators(expr::CanonicalExpr, order::Tuple, relations::Relations=Relations();
                         trace::Bool=false, max_steps::Integer=1000, max_terms::Integer=4096)
    max_steps >= 0 || throw(ArgumentError("max_steps must be nonnegative"))
    ranks = ordering_ranks(expr, order)
    scope = expr.algebra
    relations = quantum_rewrite_relations(expr, relations)
    current = expand(expr, relations; max_terms)
    Branch = NamedTuple{(:term, :parent),Tuple{CanonicalExpr,Int}}
    branches = Branch[(; term, parent=0) for term in ordering_summands(current)]
    ancestors = Tuple{OrderedQuantumWord,Int}[]
    steps = NamedTuple[]
    remaining = max_steps
    position = 1
    while position <= length(branches)
        term, parent = branches[position]
        weight, word = ordering_word(term, relations)
        changed = false
        for index in ordering_inversions(word, ranks)
            pair = (word[index], word[index + 1])
            law = operator_exchange(pair..., scope, relations)
            law.replacement === nothing && continue
            candidate = ordering_replacement(weight, word, index, law.replacement, scope)
            candidate === nothing && continue
            available = max_terms - length(branches) + 1
            count = expansion_term_count(candidate, available)
            checked_ordering_exchange(term, candidate, relations) || continue
            ordering_cycle(word, parent, ancestors) && throw(ArgumentError("a cycle was detected in operator ordering"))
            remaining > 0 || throw(ArgumentError("the operator ordering exceeds max_steps"))
            distributed = expand(candidate, relations; max_terms=available)
            length(ordering_summands(distributed)) == count || continue
            terms = ordering_summands(distributed)
            if !any(quantum_identity_operand, word)
                terms = map(term -> remove_ordering_identities(term, relations), terms)
            end
            collected = collect_coefficients(ordered_sum(terms, scope), relations)
            push!(ancestors, (OrderedQuantumWord(word), parent))
            replacements = Branch[(; term, parent=length(ancestors)) for term in ordering_summands(collected)]
            splice!(branches, position, replacements)
            remaining -= 1
            if trace
                result = retain_joint_scope(ordered_sum(map(first, branches), scope), scope)
                push!(steps, (; pair, law.rule, law.premises, result))
            end
            changed = true
            break
        end
        changed || (position += 1)
    end
    if remaining != max_steps
        current = collect_coefficients(ordered_sum(map(first, branches), scope), relations)
        current = retain_joint_scope(current, scope)
    end
    return trace ? (; expression=current, steps, unresolved=unresolved_ordering(current, ranks, relations)) : current
end
