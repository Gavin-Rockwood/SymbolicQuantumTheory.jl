# Reassociate independent words without converting them to core tensor maps.
function joint_word_groups(arguments)
    systems = AbstractSpace[]
    words = Vector{Int}[]
    scalars = Int[]
    for (index, term) in pairs(arguments)
        space = quantum_systems(term)
        if isempty(space)
            push!(scalars, index)
        elseif length(space) == 1
            key = only(space)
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

# Keep exact keys because equal expressions can carry different domain data.
struct JointReductionKey
    expression::CanonicalExpr
end

Base.isequal(a::JointReductionKey, b::JointReductionKey) = a.expression === b.expression

function Base.hash(key::JointReductionKey, seed::UInt)
    expr = key.expression
    return foldr(joint_reduction_hash, expr.arguments;
                 init=hash(expr.method, hash(length(expr.arguments), seed)))
end

joint_reduction_hash(value, seed) = hash(typeof(value), seed)
joint_reduction_hash(value::Symbol, seed) = hash(value, seed)
joint_reduction_hash(value::Number, seed) = is_concrete_scalar(value) ? hash(value, seed) : hash(typeof(value), seed)

joint_reduction_hash(label::BasisKetLabel, seed) =
    joint_reduction_hash(basis_indices(label), hash(basis_name(label), seed))

function joint_reduction_hash(expr::CanonicalExpr, seed)
    state = hash(expr.method, hash(length(expr.arguments), seed))
    if expr.method === identity
        return joint_reduction_hash(only(expr.arguments), state)
    elseif expr.method === adjoint && only(expr.arguments).method === identity
        return joint_reduction_hash(only(only(expr.arguments).arguments), state)
    end
    return state
end

function joint_reduction_hash(map::Map, seed)
    state = hash(map.method, seed)
    return map.method === identity ? foldr(joint_reduction_hash, map.arguments; init=state) : state
end

function joint_reduction_hash(labels::Tuple, seed)
    all(item -> item isa Union{Number,Symbol}, labels) || return hash(length(labels), seed)
    return foldr(joint_reduction_hash, labels; init=hash(length(labels), seed))
end

joint_domain_conditions(expr, relations) = joint_domain_conditions(expr, relations, nothing)

function joint_domain_conditions(expr, relations, cache::Dict)
    return get!(cache, JointReductionKey(expr)) do
        resolve_joint_domain_conditions(expr, relations, cache)
    end
end

joint_domain_conditions(expr, relations, ::Nothing) = resolve_joint_domain_conditions(expr, relations, nothing)

function resolve_joint_domain_conditions(expr, relations, cache)
    if !requires_joint_path(expr)
        value = interpret_canonical(expr, relations)
        return domain_conditions(value.value, relations)
    elseif expr.method === identity
        return domain_conditions(only(expr.arguments), relations)
    end
    if expr.method === (*)
        groups = joint_word_groups(expr.arguments)
        if groups !== nothing
            parts = (map(index -> expr.arguments[index], groups.scalars)...,
                     map(positions -> joint_word(expr.arguments, positions), groups.words)...)
            return Tuple(Iterators.flatten(joint_domain_conditions(part, relations, cache) for part in parts))
        end
    end
    return Tuple(Iterators.flatten(joint_domain_conditions(term, relations, cache) for term in expr.arguments))
end

function checked_joint_replacement(before, after, relations, cache)
    isequal(before, after) && return false
    try
        same_joint_endpoints(before, after) || return false
        return declaration_set(joint_domain_conditions(before, relations, cache.domains)) ==
               declaration_set(joint_domain_conditions(after, relations, cache.domains))
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return false
    end
end

function spend_joint_step!(remaining)
    remaining[] > 0 || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
    remaining[] -= 1
    return nothing
end

function simplify_joint_word(word, scope, relations, remaining, cache)
    word.method === identity && return word
    key = JointReductionKey(word)
    previous = get(cache.words, key, nothing)
    if previous !== nothing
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
    result = simplify_local_quantum(scoped, algebra, relations, remaining, cache.basis_values)
    cache.words[key] = (result, budget - remaining[])
    return result
end

function replace_joint_words(expr, groups, scope, relations, remaining, cache)
    replacements = Dict{Int,CanonicalExpr}()
    skipped = Set{Int}()
    for indices in groups.words
        word = joint_word(expr.arguments, indices)
        reduced = as_quantum_expression(simplify_joint_word(word, scope, relations, remaining, cache))
        isequal(word, reduced) && continue
        replacements[first(indices)] = reduced
        union!(skipped, Iterators.drop(indices, 1))
    end
    isempty(replacements) && return expr
    terms = Tuple(get(replacements, index, expr.arguments[index])
                  for index in eachindex(expr.arguments) if !(index in skipped))
    return foldl(*, terms)
end

function joint_zero_product(expr, relations, cache)
    any(expr.arguments) do term
        coefficient = known_quantum_coefficient(term, relations)
        coefficient === nothing || return iszero(coefficient)
        term.method === identity || return false
        value = only(term.arguments)
        return value isa Map && value.method === zero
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
            supplied = quantum_endpoint_data(arguments[index]).outputs
            isempty(supplied) || return true
        end
    end
    return false
end

function distribute_joint_product(expr, relations, cache)
    for (index, term) in pairs(expr.arguments)
        term.method in ((+), (-)) || continue
        joint_product_needs_distribution(expr, index) || continue
        candidate = if term.method === (-)
            foldl(*, Base.setindex(expr.arguments, -1 * only(term.arguments), index))
        else
            foldl(+, map(term.arguments) do summand
                foldl(*, Base.setindex(expr.arguments, summand, index))
            end)
        end
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    return nothing
end

function joint_collect_sum(expr, relations, cache)
    terms = map(term -> quantum_ket_coefficient(term, relations), expr.arguments)
    for (index, (coefficient, _)) in pairs(terms)
        iszero(coefficient) || continue
        arguments = expr.arguments
        candidate = foldl(+, (arguments[1:index-1]..., arguments[index+1:end]...))
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    for i in eachindex(terms), j in (i + 1):length(terms)
        a, left = terms[i]
        b, right = terms[j]
        isequal(left, right) || continue
        coefficient = a + b
        combined = isone(coefficient) ? left : coefficient * left
        arguments = Base.setindex(expr.arguments, combined, i)
        candidate = foldl(+, (arguments[1:j-1]..., arguments[j+1:end]...))
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    for (index, (coefficient, term)) in pairs(terms)
        term.method === (+) || continue
        expanded = map(summand -> coefficient * summand, term.arguments)
        args = expr.arguments
        candidate = foldl(+, (args[1:index-1]..., expanded..., args[index+1:end]...))
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    return nothing
end

function adjoint_joint_candidate(expr)
    argument = only(expr.arguments)
    if argument.method === (*)
        return foldl(*, map(adjoint, reverse(argument.arguments)))
    elseif argument.method === (+)
        return foldl(+, map(adjoint, argument.arguments))
    elseif argument.method === adjoint
        return only(argument.arguments)
    elseif argument.method === (-)
        return -adjoint(only(argument.arguments))
    end
    return nothing
end

function joint_child_step(expr, scope, relations, remaining, cache)
    for (index, child) in pairs(expr.arguments)
        child isa CanonicalExpr || continue
        result = if requires_joint_path(child)
            simplify_joint_quantum(child, scope, relations, remaining; unwrap_scalar=false, cache)
        else
            simplify_joint_word(child, scope, relations, remaining, cache)
        end
        reduced = as_quantum_expression(result)
        isequal(child, reduced) && continue
        candidate = quantum_rebuild(expr.method, Base.setindex(expr.arguments, reduced, index))
        checked_joint_replacement(expr, candidate, relations, cache) && return candidate
    end
    return nothing
end

function joint_algebra_step(expr, scope, relations, remaining, cache)
    if expr.method === (*)
        collapsed = joint_zero_product(expr, relations, cache)
        collapsed === nothing || return collapsed
        identity_product = quantum_identity_product(expr)
        checked_joint_replacement(expr, identity_product, relations, cache) && return identity_product
        for index in 1:length(expr.arguments)-1
            terms = expr.arguments
            gram = quantum_gram_factor(terms[index], terms[index+1], relations)
            gram === nothing && continue
            candidate = foldl(*, (terms[1:index-1]..., gram, terms[index+2:end]...))
            checked_joint_replacement(expr, candidate, relations, cache) && return candidate
        end
        for (index, term) in pairs(expr.arguments)
            term.method === adjoint && requires_joint_path(term) || continue
            full_quantum_operator_domain(term) || continue
            lowered = adjoint_joint_candidate(term)
            lowered === nothing && continue
            candidate = foldl(*, Base.setindex(expr.arguments, lowered, index))
            checked_joint_replacement(expr, candidate, relations, cache) && return candidate
        end
        groups = joint_word_groups(expr.arguments)
        if groups !== nothing
            reduced = replace_joint_words(expr, groups, scope, relations, remaining, cache)
            checked_joint_replacement(expr, reduced, relations, cache) && return reduced
        end
        distributed = distribute_joint_product(expr, relations, cache)
        distributed === nothing || return distributed
        reduced = quantum_product_coefficients(expr, relations)
        checked_joint_replacement(expr, reduced, relations, cache) && return reduced
    elseif expr.method === (+)
        combined = joint_collect_sum(expr, relations, cache)
        combined === nothing || return combined
    elseif expr.method === adjoint
        if full_quantum_operator_domain(expr)
            lowered = adjoint_joint_candidate(expr)
            lowered !== nothing && checked_joint_replacement(expr, lowered, relations, cache) && return lowered
        end
    end
    return joint_child_step(expr, scope, relations, remaining, cache)
end

function direct_joint_basis_ket(expr, scope, relations, remaining, values)
    expr.method === (*) && empty_quantum_relations(relations) && contraction_rules_only(scope) || return nothing
    groups = joint_word_groups(expr.arguments)
    groups === nothing && return nothing
    isempty(groups.scalars) && all(word -> length(word) <= 2, groups.words) || return nothing
    terms = CanonicalExpr[]
    steps = 1
    scaled = false
    for word in groups.words
        ket = expr.arguments[last(word)]
        ket.method === identity || return nothing
        map = only(ket.arguments)
        map isa Map && canonical_role(map.space) isa KetRole || return nothing
        if length(word) == 1
            contraction_atom(ket, relations) isa KetRole || return nothing
            push!(terms, ket)
            continue
        end
        operator = expr.arguments[first(word)]
        action = direct_basis_ket(operator, ket, scope, relations, values)
        action === nothing && return nothing
        if !isone(action.coefficient)
            (scaled || iszero(action.coefficient)) && return nothing
            scaled = true
        end
        steps += action.steps
        push!(terms, weighted_basis_ket(action))
    end
    1 < steps <= remaining[] || return nothing
    candidate = foldl(*, terms)
    same_joint_endpoints(expr, candidate) || return nothing
    remaining[] -= steps
    return retain_joint_scope(candidate, scope)
end

function simplify_joint_quantum(expr, scope, relations, remaining; unwrap_scalar=true,
                                values=new_basis_cache(),
                                cache=(domains=Dict{JointReductionKey,Tuple}(),
                                       words=Dict{JointReductionKey,Tuple{Any,Int}}(), basis_values=values))
    direct = direct_joint_basis_ket(expr, scope, relations, remaining, cache.basis_values)
    direct === nothing || return direct
    joint_domain_conditions(expr, relations, cache.domains)
    result = expr
    seen = Set{CanonicalExpr}((expr,))
    while requires_joint_path(result)
        proposed = joint_algebra_step(result, scope, relations, remaining, cache)
        proposed === nothing && break
        proposed in seen && throw(ArgumentError("the joint quantum simplification enters a cycle"))
        spend_joint_step!(remaining)
        push!(seen, proposed)
        result = proposed
    end
    if !requires_joint_path(result) && result.method !== identity
        result = as_quantum_expression(simplify_joint_word(result, scope, relations, remaining, cache))
    end
    if unwrap_scalar && isempty(domain(result)) && isempty(codomain(result)) &&
       isempty(joint_domain_conditions(result, relations, cache.domains))
        if requires_joint_path(result)
            return evaluate_joint_scalar_expression(result, relations)
        end
        return quantum_scalar_value(result, relations)
    end
    return retain_joint_scope(result, scope)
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
        return foldl((a, b) -> evaluate(addition(ComplexField()), (a, b), relations), values)
    elseif expr.method === (-)
        value = evaluate_joint_scalar_expression(only(expr.arguments), relations)
        return value isa CanonicalExpr ? expr : evaluate(additive_inverse(ComplexField()), value, relations)
    elseif expr.method === adjoint
        value = evaluate_joint_scalar_expression(only(expr.arguments), relations)
        return value isa CanonicalExpr ? expr : conjugated_scalar(value, relations)
    end
    return expr
end
