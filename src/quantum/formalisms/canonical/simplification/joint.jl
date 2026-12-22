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

function joint_reduction_hash(map::CanonicalLeaf, seed)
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
    if expr.method === identity
        return domain_conditions(only(expr.arguments), relations)
    end
    child_conditions = Tuple(Iterators.flatten(
        term isa CanonicalExpr ? joint_domain_conditions(term, relations, cache) :
        domain_conditions(term, relations) for term in expr.arguments))
    return unique_declarations((child_conditions..., restricted_product_conditions(expr, relations)...))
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

function resolved_joint_basis_word(word, algebra, relations, remaining)
    algebra !== nothing && direct_atomic_ket_scope(algebra, relations) || return nothing
    ket_shape = word.method === identity ||
                (word.method === (*) && length(word.arguments) == 2 &&
                 quantum_literal_scalar(first(word.arguments)))
    ket_weight = ket_shape ? direct_atomic_ket_weight(word, relations) : nothing
    if ket_weight !== nothing && !iszero(first(ket_weight))
        # The early pass has already established the basis action. A plain
        # weighted ket needs no interpretation of the former operator word.
        weight, ket = ket_weight
        normalized = weighted_basis_ket((coefficient=weight, state=ket), relations)
        isequal(word, normalized) && return word
    end
    word.method === (*) && length(word.arguments) in (2, 3) || return nothing
    bra, ket = first(word.arguments), last(word.arguments)
    bra.method === adjoint || return nothing
    left = only(bra.arguments)
    source = contraction_atom(left, relations)
    target = contraction_atom(ket, relations)
    source isa KetRole && target isa KetRole && isequal(source.system, target.system) &&
        isequal(source.pairing, target.pairing) || return nothing
    steps = length(word.arguments) - 1
    remaining[] >= steps || return nothing
    weight = if steps == 1
        1
    else
        middle = word.arguments[2]
        middle.method === identity || return nothing
        value = only(middle.arguments)
        contraction_number(value) || return nothing
        value
    end
    for rule in prepared_quantum_rules(algebra).actions
        # Custom basis overlaps may take precedence over orthogonality.
        rule isa BasisActionRule || return nothing
        rule.operator === nothing || continue
        overlap = basis_rule_overlap(rule, left, ket)
        overlap === nothing && continue
        contraction_number(overlap) || return nothing
        remaining[] -= steps
        return weight * overlap
    end
    return nothing
end

function simplify_joint_word(word, scope, relations, remaining, cache; declared_actions=false)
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
    dual = false
    if declared_actions && contains_symbolic_operator_adjoint(scoped)
        endpoints = quantum_endpoint_data(scoped)
        dual = isempty(endpoints.outputs) && !isempty(endpoints.inputs) && structural_adjoint_path(scoped)
        dual && (scoped = structural_adjoint(scoped))
        scoped = simplify_symbolic_basis_actions(scoped, algebra, relations, remaining, cache.basis_values)
        # Let the strict path diagnose a formal word with no matching action.
        contains_symbolic_operator_adjoint(scoped) && return nothing
    end
    result = declared_actions ? resolved_joint_basis_word(scoped, algebra, relations, remaining) : nothing
    if result === nothing
        result = simplify_local_quantum(scoped, algebra, relations, remaining, cache.basis_values)
    end
    if dual
        result isa CanonicalExpr || return nothing
        result = adjoint(result)
        same_joint_endpoints(word, result) || return nothing
    end
    cache.words[key] = (result, budget - remaining[])
    return result
end

function replace_joint_words(expr, groups, scope, relations, remaining, cache; declared_actions=false)
    replacements = Dict{Int,CanonicalExpr}()
    skipped = Set{Int}()
    for indices in groups.words
        word = joint_word(expr.arguments, indices)
        result = simplify_joint_word(word, scope, relations, remaining, cache; declared_actions)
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

# The early pass can distribute only full, linear paths. Scalar weights
# retain their guards, and formal adjoints still need a matching local action:
# validating the rewritten branch below must never interpret them first.
function early_joint_action_syntax(expr, relations)
    if expr.method === identity
        value = only(expr.arguments)
        if value isa CanonicalLeaf
            role = canonical_role(value.space)
            role isa Union{OperatorRole,KetRole,BraRole} && !has_restricted_domain(value) &&
                islinear(value, ComplexField(), relations) || return false
            return isempty(domain_conditions(value, relations))
        end
        return value isa ScalarValue && belongs(value, ComplexField(), relations)
    end
    expr.method in ((+), (*), (-), adjoint) || return false
    return all(term -> early_joint_action_syntax(term, relations), expr.arguments)
end

function early_joint_action_branch(expr, scope, relations, remaining, cache)
    if expr.method === (+)
        branches = CanonicalExpr[]
        for term in expr.arguments
            reduced = early_joint_action_branch(term, scope, relations, remaining, cache)
            reduced === nothing && return nothing
            push!(branches, reduced)
        end
        return ordered_sum(branches, scope)
    elseif expr.method === (-)
        operand = only(expr.arguments)
        reduced = early_joint_action_branch(operand, scope, relations, remaining, cache)
        reduced === nothing && return nothing
        reduced === operand && return expr
        spend_joint_step!(remaining)
        return -reduced
    end
    expr.method === (*) || return expr
    paths = quantum_endpoint_data(expr)
    isempty(paths.inputs) || isempty(paths.outputs) || return expr

    for (index, term) in pairs(expr.arguments)
        term.method === adjoint && requires_joint_path(term) || continue
        argument = only(term.arguments)
        structural_adjoint_path(argument) || continue
        lowered = structural_adjoint(only(term.arguments))
        candidate = quantum_product_branch(expr, index, lowered)
        same_joint_endpoints(expr, candidate) || continue
        spend_joint_step!(remaining)
        return early_joint_action_branch(candidate, scope, relations, remaining, cache)
    end

    groups = joint_word_groups(expr.arguments)
    if groups !== nothing
        return replace_joint_words(expr, groups, scope, relations, remaining, cache; declared_actions=true)
    end
    for (index, term) in pairs(expr.arguments)
        term.method in ((+), (-)) && joint_product_needs_distribution(expr, index) || continue
        summands = term.method === (+) ? term.arguments : (-1 * only(term.arguments),)
        length(summands) <= remaining[] ||
            throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
        spend_joint_step!(remaining)
        branches = CanonicalExpr[]
        for summand in summands
            branch = quantum_product_branch(expr, index, summand)
            same_joint_endpoints(expr, branch) || return nothing
            reduced = early_joint_action_branch(branch, scope, relations, remaining, cache)
            reduced === nothing && return nothing
            push!(branches, reduced)
        end
        return ordered_sum(branches, scope)
    end
    return expr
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

function early_joint_declared_actions(expr, scope, relations, remaining, cache)
    expr.method in ((+), (*), (-)) && any(has_symbolic_basis_actions, quantum_bindings(scope)) &&
        contains_symbolic_operator_adjoint(expr) || return expr
    endpoints = quantum_endpoint_data(expr)
    isempty(endpoints.inputs) || isempty(endpoints.outputs) || return expr
    early_joint_action_syntax(expr, relations) || return expr
    budget = remaining[]
    conditions = declaration_set(formal_operator_conditions(expr, relations))
    reduced = if isempty(endpoints.outputs) && !isempty(endpoints.inputs) && structural_adjoint_path(expr)
        # Use the already-checked ket action for a complete bra word. Doing
        # this once keeps zero branches and local signs on the correct side.
        spend_joint_step!(remaining)
        dual = structural_adjoint(expr)
        ket = early_joint_declared_actions(dual, scope, relations, remaining, cache)
        if contains_symbolic_operator_adjoint(ket)
            nothing
        else
            adjoint(simplify_joint_quantum(ket, scope, relations, remaining; unwrap_scalar=false, cache))
        end
    else
        early_joint_action_branch(expr, scope, relations, remaining, cache)
    end
    if reduced !== nothing && !isequal(expr, reduced) && same_joint_endpoints(expr, reduced) &&
       !contains_symbolic_operator_adjoint(reduced) &&
       declaration_set(joint_domain_conditions(reduced, relations, cache.domains)) == conditions
        return isempty(conditions) ? early_zero_joint_ket(expr, reduced) : reduced
    end
    remaining[] = budget
    return expr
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
        coefficient = reduce_exact_scalar(a + b, relations)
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
            candidate = quantum_rebuild(*, (terms[1:index-1]..., gram, terms[index+2:end]...))
            checked_joint_replacement(expr, candidate, relations, cache) && return candidate
        end
        for (index, term) in pairs(expr.arguments)
            term.method === adjoint && requires_joint_path(term) || continue
            full_quantum_operator_domain(term) || continue
            lowered = adjoint_joint_candidate(term)
            lowered === nothing && continue
            candidate = quantum_rebuild(*, Base.setindex(expr.arguments, lowered, index))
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
        map isa CanonicalLeaf && canonical_role(map.space) isa KetRole || return nothing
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
        push!(terms, weighted_basis_ket(action, relations))
    end
    1 < steps <= remaining[] || return nothing
    candidate = foldl(*, terms)
    same_joint_endpoints(expr, candidate) || return nothing
    remaining[] -= steps
    return retain_joint_scope(candidate, scope)
end

function contract_declared_joint_scalar(expr, scope, relations, remaining, values=new_basis_cache())
    expr.method in ((+), (-), (*)) && isempty(relations.equations) && isempty(relations.rules) ||
        return nothing
    any(has_symbolic_basis_actions, quantum_bindings(scope)) &&
        contains_operator_adjoint_syntax(expr) || return nothing
    endpoints = quantum_endpoint_data(expr)
    isempty(endpoints.inputs) && isempty(endpoints.outputs) || return nothing

    work = (; contraction_cache(remaining[], values)...,
             coefficients=Dict{JointReductionKey,Union{Nothing,Number}}())
    terms = contraction_terms(expr, false, false, work, relations; declared_basis=true)
    terms === nothing && return nothing
    systems = canonical_expression_systems(expr)
    words = [CanonicalExpr[] for _ in systems]
    algebras = map(system -> quantum_algebra_for(scope, system), systems)
    local_steps = Ref(work.work[])
    reduced_words = Dict{Tuple,Tuple{Number,Int}}()
    result = 0
    for (weight, factors) in terms
        contraction_words!(words, factors, systems)
        for (word, algebra) in zip(words, algebras)
            isempty(word) && continue
            contraction_bra(first(word), work, relations) &&
                contraction_atom(last(word), work, relations) isa KetRole || return nothing
            path = Tuple(JointReductionKey(factor) for factor in word)
            entry = get(reduced_words, path, nothing)
            if entry === nothing
                budget = local_steps[]
                value = contract_declared_basis_word(word, algebra, relations, local_steps, work)
                value === nothing && return nothing
                reduced_words[path] = (value, budget - local_steps[])
            else
                value, spent = entry
                spent <= local_steps[] || return nothing
                local_steps[] -= spent
            end
            weight *= value
        end
        result += weight
    end
    declared_contraction_number(result, relations) || return nothing
    remaining[] = local_steps[]
    return result
end

function simplify_joint_quantum(expr, scope, relations, remaining; unwrap_scalar=true,
                                values=new_basis_cache(),
                                cache=(domains=Dict{JointReductionKey,Tuple}(),
                                       words=Dict{JointReductionKey,Tuple{Any,Int}}(), basis_values=values))
    if unwrap_scalar
        contracted = contract_declared_joint_scalar(expr, scope, relations, remaining, cache.basis_values)
        contracted === nothing || return contracted
    end
    direct = direct_joint_basis_ket(expr, scope, relations, remaining, cache.basis_values)
    direct === nothing || return direct
    original = expr
    expr = early_joint_declared_actions(expr, scope, relations, remaining, cache)
    conditions = joint_domain_conditions(expr, relations, cache.domains)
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
        value = requires_joint_path(result) ? evaluate_joint_scalar_expression(result, relations) :
                                             quantum_scalar_value(result, relations)
        return value isa ScalarQuotient ? resolve_scalar(value, relations) : value
    end
    if isempty(conditions)
        result = early_zero_joint_ket(original, result)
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
