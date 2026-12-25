# Reassociate independent words without converting them to core tensor maps.
function joint_word_groups(arguments)
    systems = AbstractSpace[]
    words = Vector{Int}[]
    scalars = Int[]
    for (index, term) in pairs(arguments)
        support = canonical_expression_systems(term)
        if isempty(support)
            push!(scalars, index)
        elseif length(support) == 1
            key = only(support)
            slot = findfirst(item -> isequal(item, key), systems)
            if slot === nothing
                push!(systems, key)
                push!(words, [index])
            else
                push!(words[slot], index)
            end
        else
            return nothing
        end
    end
    return (; systems, words, scalars)
end

joint_word(arguments, positions) = foldl(*, map(index -> arguments[index], positions))

function spend_joint_step!(remaining)
    remaining[] > 0 || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
    remaining[] -= 1
    return nothing
end

function scheduled_joint_word(word, ctx, cache)
    word.method === identity && return word
    (; scope, relations, remaining) = ctx
    key = JointReductionKey(word)
    previous = get(cache.words, key, nothing)
    if previous !== nothing
        observe_cache_hit!(cache.counters)
        result, steps = previous
        remaining[] >= steps || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
        remaining[] -= steps
        return result
    end
    systems = canonical_expression_systems(word)
    algebra = isempty(systems) ? nothing : quantum_algebra_for(scope, only(systems))
    raw = strip_quantum_scope(word)
    scoped = algebra === nothing ? raw : bind_algebra(raw, algebra)
    budget = remaining[]
    active = nested_simplification_context(ctx; scope=algebra)
    result = simplify_quantum(scoped, active; decline_adjoint=true)
    result === nothing && return nothing
    cache.words[key] = (result, budget - remaining[])
    return result
end

function replace_joint_words(expr, groups, ctx, cache)
    replacements = Dict{Int,CanonicalExpr}()
    skipped = Set{Int}()
    for indices in groups.words
        word = joint_word(expr.arguments, indices)
        result = scheduled_joint_word(word, ctx, cache)
        result === nothing && return nothing
        reduced = as_quantum_expression(result)
        isequal(word, reduced) && continue
        replacements[first(indices)] = reduced
        union!(skipped, Iterators.drop(indices, 1))
    end
    isempty(replacements) && return expr
    terms = Tuple(get(replacements, index, expr.arguments[index])
                  for index in eachindex(expr.arguments) if !(index in skipped))
    return quantum_rebuild(*, terms)
end

function joint_zero_product(expr, relations, cache)
    any(expr.arguments) do term
        coefficient = known_quantum_coefficient(term, relations)
        coefficient === nothing || return iszero(coefficient)
        term.method === identity || return false
        value = only(term.arguments)
        return value isa CanonicalLeaf && value.method === zero
    end || return nothing
    if isempty(domain(expr)) && isempty(codomain(expr))
        candidate = CanonicalExpr(0)
        return checked_joint_replacement(expr, candidate, relations, cache) ? candidate : nothing
    end
    # Keep a representative for every exposed boundary.
    ket_terms = filter(term -> isempty(domain(term)) && !isempty(codomain(term)), expr.arguments)
    if !isempty(ket_terms)
        candidate = 0 * foldl(*, ket_terms)
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    return nothing
end

function joint_product_needs_distribution(expr, index)
    eligible_distributive_sum(expr, index) || return false
    arguments = expr.arguments
    summed = quantum_endpoint_data(arguments[index])
    for (position, term) in pairs(arguments)
        position == index && continue
        endpoints = quantum_endpoint_data(term)
        if position > index && !isempty(endpoints.outputs) && isempty(endpoints.inputs)
            return true
        end
        if isempty(summed.inputs) && !isempty(summed.outputs) &&
           isempty(endpoints.inputs) && !isempty(endpoints.outputs)
            return true
        end
        if position < index && !isempty(endpoints.inputs)
            isempty(summed.outputs) || return true
        end
    end
    return false
end

function distribute_joint_product(expr, relations, cache)
    for (index, term) in pairs(expr.arguments)
        term.method in ((+), (-)) || continue
        joint_product_needs_distribution(expr, index) || continue
        candidate = if term.method === (-)
            quantum_product_branch(expr, index, -1 * only(term.arguments))
        else
            foldl(+, map(term.arguments) do summand
                quantum_product_branch(expr, index, summand)
            end)
        end
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    return nothing
end

function early_zero_joint_ket(expr, result)
    expr.method === (*) || return result
    terms = result.method === (+) ? result.arguments : (result,)
    all(quantum_zero_syntax, terms) || return result
    paths = quantum_endpoint_data(expr)
    isempty(paths.inputs) && !isempty(paths.outputs) || return result
    kets = CanonicalExpr[]
    for term in Iterators.reverse(expr.arguments)
        endpoints = quantum_endpoint_data(term)
        isempty(endpoints.inputs) || break
        isempty(endpoints.outputs) || push!(kets, term)
    end
    isempty(kets) && return result
    ket = quantum_rebuild(*, reverse!(kets))
    return same_joint_endpoints(expr, ket) ? 0 * ket : result
end

function joint_collect_sum(expr, relations, cache; spent=nothing)
    arguments = expr.arguments
    terms = [quantum_ket_coefficient(arguments[i], relations) for i in 1:length(arguments)]
    for (index, (coefficient, _)) in pairs(terms)
        iszero(coefficient) || continue
        candidate = edited_quantum_sum(expr, arguments[index], index, index)
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    check = (before, after, rels) -> checked_joint_replacement(before, after, rels, cache)
    collected = collect_quantum_sum(expr, terms, relations, check; spent)
    collected === nothing || return collected
    for (index, (coefficient, term)) in pairs(terms)
        term.method === (+) || continue
        expanded = ordered_sum(CanonicalExpr[coefficient * summand for summand in term.arguments],
                               term.algebra)
        candidate = edited_quantum_sum(expr, expanded, index)
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    return nothing
end

function adjoint_joint_candidate(expr)
    argument = only(expr.arguments)
    if argument.method === (*)
        return quantum_rebuild(*, map(lazy_quantum_adjoint, reverse(argument.arguments)))
    elseif argument.method === (+)
        return foldl(+, map(lazy_quantum_adjoint, argument.arguments))
    elseif argument.method === adjoint
        return only(argument.arguments)
    elseif argument.method === (-)
        return -lazy_quantum_adjoint(only(argument.arguments))
    end
    return nothing
end

function evaluate_joint_scalar_expression(expr, relations)
    if !requires_joint_path(expr)
        return quantum_scalar_value(expr, relations)
    elseif expr.method === (*)
        groups = joint_word_groups(expr.arguments)
        groups === nothing && return expr
        parts = (map(index -> expr.arguments[index], groups.scalars)...,
                 map(positions -> joint_word(expr.arguments, positions), groups.words)...)
        values = map(term -> evaluate_joint_scalar_expression(term, relations), parts)
        any(value -> value isa CanonicalExpr, values) && return expr
        return foldr((a, b) -> multiply_quantum_scalars(a, b, relations), values)
    elseif expr.method === (+)
        values = map(term -> evaluate_joint_scalar_expression(term, relations), expr.arguments)
        any(value -> value isa CanonicalExpr, values) && return expr
        return foldl((a, b) -> add_quantum_scalars(a, b, relations), values)
    elseif expr.method === (-)
        value = evaluate_joint_scalar_expression(only(expr.arguments), relations)
        return value isa CanonicalExpr ? expr : negate_quantum_scalar(value, relations)
    elseif expr.method === adjoint
        value = evaluate_joint_scalar_expression(only(expr.arguments), relations)
        return value isa CanonicalExpr ? expr : conjugated_scalar(value, relations)
    end
    return expr
end
