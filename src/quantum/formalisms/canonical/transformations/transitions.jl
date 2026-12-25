# A context is local to one calculation. Its word keys are interpreted only
# under these fixed local bindings, relations and charge operators.
struct TransitionContext{W}
    template::CanonicalExpr
    relations::Relations
    budget::Int
    work::W
    energies::CanonicalExpr
    charges::Tuple
    boundaries::Tuple
    gaps::Dict{Tuple{Int,OrderedQuantumWord},Number}
    scalars::Dict{Number,Number}
    products::Dict{JointReductionKey,Union{Nothing,CanonicalExpr}}
    local_brackets::Dict{JointReductionKey,Tuple{Union{Nothing,Vector{CanonicalExpr}},Bool}}
    words::Dict{JointReductionKey,Vector{Tuple{Number,OrderedQuantumWord}}}
    word_brackets::Dict{Tuple{OrderedQuantumWord,OrderedQuantumWord},Tuple{Union{Nothing,CanonicalExpr},Int}}
    cached_terms::Base.RefValue{Int}
end

function _transition_context(A, relations, budget, H0=A, charges=(); work=nothing)
    scope = quantum_rewrite_relations(A, relations)
    boundaries = quantum_endpoint_data(A).inputs
    return TransitionContext{typeof(work)}(A, scope, budget, work, H0, charges, boundaries, Dict(), Dict(), Dict(), Dict(), Dict(), Dict(), Ref(0))
end

_transition_scope(ctx, A) = retain_joint_scope(A, ctx.template.algebra)

function transition_scalar(value, relations; reduce=basis_reduce, fractions=true)
    reduced = reduce(value)
    is_concrete_scalar(reduced) && return reduced
    fractions && (reduced = reduce(Symbolics.simplify_fractions(reduced)))
    is_concrete_scalar(reduced) && return reduced
    matches = Number[]
    for equation in relations.equations
        a, b = equation.left, equation.right
        a isa Number && b isa Number || continue
        for (lhs, rhs) in ((a, b), (b, a))
            isequal(reduce(lhs), reduced) && push!(matches, reduce(rhs))
            isequal(reduce(-lhs), reduced) && push!(matches, reduce(-rhs))
        end
    end
    isempty(matches) && return reduced
    result = first(matches)
    all(x -> iszero(reduce(x - result)), matches) ||
        throw(ArgumentError("competing scalar equations for $reduced"))
    if iszero(result) && (condition_status(Assumption(reduced, Nonzero()), relations) === Established ||
                          condition_status(Assumption(-reduced, Nonzero()), relations) === Established)
        throw(ArgumentError("competing zero and Nonzero facts for $reduced"))
    end
    return result
end

function transition_scalar(ctx::TransitionContext, value::Number)
    is_concrete_scalar(value) && return transition_reduce_scalar(ctx.work, value, ctx.relations)
    return get!(ctx.scalars, value) do
        transition_reduce_scalar(ctx.work, value, ctx.relations)
    end
end

transition_reduce_scalar(::Nothing, value, relations) = transition_scalar(value, relations)

function transition_adjoint(A, scope=A.algebra)
    A.method === (+) && return foldl(+, map(child -> transition_adjoint(child, scope), A.arguments))
    A.method === (*) && return foldl(*, map(child -> transition_adjoint(child, scope), reverse(A.arguments)))
    A.method === (-) && return -transition_adjoint(only(A.arguments), scope)
    A.method === adjoint && return only(A.arguments)
    value = only(A.arguments)
    value isa Number && return CanonicalExpr(conj(value))
    quantum_identity_operand(A) && return A
    if value isa CanonicalLeaf
        role = canonical_role(value.space)
        role isa OperatorRole && permitted(value, SelfAdjoint(role.pairing), Relations()) && return A
    end
    return lazy_quantum_adjoint(retain_joint_scope(A, scope))
end

function transition_adjoints(A, scope=A.algebra)
    A.method === identity && return A
    if A.method === adjoint
        return transition_adjoint(transition_adjoints(retain_joint_scope(only(A.arguments), scope), scope))
    end
    children = map(child -> transition_adjoints(child, scope), A.arguments)
    return children === A.arguments ? A : quantum_rebuild(A.method, children)
end

function transition_standard_atom(A, relations)
    atom = A.method === adjoint ? only(A.arguments) : A
    atom.method === identity || return false
    value = only(atom.arguments)
    if value isa Number
        return !is_concrete_scalar(value) || isfinite(value)
    end
    value isa CanonicalLeaf || return false
    role = canonical_role(value.space)
    role isa OperatorRole || return false
    has_restricted_domain(value) && return false
    return isempty(domain_conditions(value, relations))
end

function transition_validate(A, relations)
    if A.method in ((+), (-), (*))
        all(term -> transition_validate(term, relations), A.arguments) && return true
    elseif transition_standard_atom(A, relations)
        return true
    end
    throw(ArgumentError("algebraic SW requires fixed operator words with established domains, got $A"))
end

function transition_rules(ctx, kind)
    return (Iterators.flatten(getproperty(prepared_quantum_rules(algebra), kind)
                              for algebra in quantum_bindings(ctx.template.algebra)), ctx.relations.rules)
end

transition_candidate(value, rule::Union{ParametricQuantumProduct,IndexedQuantumRelation}, relations) =
    quantum_rule_candidate(value, rule, relations)

function transition_candidate(value, rule, relations)
    lhs, _, premises = rule isa PreparedQuantumRule ? (rule.lhs, rule.rhs, rule.premises) : quantum_rule_parts(rule)
    lhs isa CanonicalExpr && same_rewrite_order(lhs, value) || return nothing
    all(premise -> condition_status(premise, relations) === Established, premises) || return nothing
    if rule isa PreparedQuantumRule && rule.unscoped === true &&
       isempty(relations.rules) && all(f -> !(f.subject isa Union{CanonicalExpr,CanonicalLeaf}), relations.assumptions)
        return rule.rhs
    end
    return quantum_rule_candidate(value, rule, relations)
end

function transition_product_rule(ctx, pair)
    return get!(ctx.products, JointReductionKey(pair)) do
        transition_uncached_product_rule(ctx, pair)
    end
end

function transition_uncached_product_rule(ctx, pair)
    results = CanonicalExpr[]
    for group in transition_rules(ctx, :products), rule in group
        replacement = transition_candidate(pair, rule, ctx.relations)
        replacement === nothing || push!(results, replacement)
    end
    isempty(results) && return nothing
    all(r -> same_rewrite_order(first(results), r), results) ||
        throw(ArgumentError("competing product rules for $pair"))
    return first(results)
end

function transition_local_bracket(ctx, A, B)
    (same_rewrite_order(A, B) || quantum_identity_operand(A) || quantum_identity_operand(B)) && return nothing, true
    sa, sb = canonical_expression_systems(A), canonical_expression_systems(B)
    all(a -> !any(isequal(a), sb), sa) && return nothing, true
    forward, reverse = A * B - B * A, B * A - A * B
    return get!(ctx.local_brackets, JointReductionKey(forward)) do
        transition_uncached_local_bracket(ctx, forward, reverse)
    end
end

function transition_uncached_local_bracket(ctx, forward, reverse)
    results = CanonicalExpr[]
    for group in transition_rules(ctx, :commutators), rule in group
        direct = transition_candidate(forward, rule, ctx.relations)
        flipped = transition_candidate(reverse, rule, ctx.relations)
        direct === nothing || push!(results, direct)
        flipped === nothing || push!(results, -flipped)
    end
    isempty(results) && return nothing, false
    return results, true
end

function transition_reduce_pair(ctx, A, B, systems, degree)
    sa, sb = only(canonical_expression_systems(A)), only(canonical_expression_systems(B))
    if !isequal(sa, sb)
        ia, ib = findfirst(isequal(sa), systems), findfirst(isequal(sb), systems)
        return ia > ib ? B * A : nothing
    end
    product = transition_product_rule(ctx, A * B)
    product === nothing || return product
    reverse_product = transition_product_rule(ctx, B * A)
    reverse_product === nothing && return nothing
    corrections, known = transition_local_bracket(ctx, A, B)
    known || return nothing
    corrections === nothing && return reverse_product
    correction = transition_unique_bracket(ctx, A, B, corrections, degree)
    return reverse_product + correction
end

function transition_weight!(word, term, weight)
    method = term.method
    if method === identity
        value = only(term.arguments)
        if value isa Number
            return weight * value
        end
    elseif method === (*)
        for factor in term.arguments
            weight = transition_weight!(word, factor, weight)
        end
        return weight
    elseif method === (-)
        return transition_weight!(word, only(term.arguments), -weight)
    end
    push!(word, term)
    return weight
end

function transition_terms(ctx, A, degree)
    key = JointReductionKey(A)
    cached = get(ctx.words, key, nothing)
    cached === nothing || return cached
    terms = transition_uncached_terms(ctx, A, degree)
    cost = length(terms) + 1
    if ctx.cached_terms[] + cost <= ctx.budget
        ctx.words[key] = terms
        ctx.cached_terms[] += cost
    end
    return terms
end

function transition_uncached_terms(ctx, A, degree)
    scope = ctx.template.algebra
    scoped = _transition_scope(ctx, A)
    input = _transition_scope(ctx, transition_adjoints(scoped))
    transition_validate_context(ctx.work, input, ctx.relations)
    count_transition_expansion!(ctx, input, ctx.budget, degree)
    pending = expanded_quantum_terms(input, false, ctx.relations)
    systems = unique((canonical_expression_systems(ctx.template)..., canonical_expression_systems(A)...))
    weights = Dict{OrderedQuantumWord,Number}()
    keys_in_order = OrderedQuantumWord[]
    cursor = 1
    while cursor <= length(pending)
        term = pending[cursor]
        cursor += 1
        factors = CanonicalExpr[]
        coefficient = transition_weight!(factors, term, 1)
        coefficient = transition_scalar(ctx, coefficient)
        iszero(coefficient) && continue
        any(factor -> factor.method === identity && only(factor.arguments) isa CanonicalLeaf &&
                      only(factor.arguments).method === zero, factors) && continue
        word = filter(!quantum_identity_operand, factors)
        replaced = false
        for i in 1:length(word)-1
            all(factor -> length(canonical_expression_systems(factor)) == 1, (word[i], word[i+1])) || continue
            replacement = transition_reduce_pair(ctx, word[i], word[i+1], systems, degree)
            replacement === nothing && continue
            expression = ordering_context(coefficient, word, i, replacement, scope)
            count_transition_expansion!(ctx, expression, ctx.budget - length(pending), degree)
            append!(pending, expanded_quantum_terms(expression, false, ctx.relations))
            replaced = true
            break
        end
        replaced && continue
        key = OrderedQuantumWord(word)
        haskey(weights, key) || push!(keys_in_order, key)
        weights[key] = transition_scalar(ctx, get(weights, key, 0) + coefficient)
    end
    return Tuple{Number,OrderedQuantumWord}[(weights[key], key) for key in keys_in_order if !iszero(weights[key])]
end

function transition_assemble(ctx, terms)
    isempty(terms) && return 0 * ctx.template
    expressions = map(terms) do (weight, word)
        if isempty(word.factors) && !isempty(ctx.boundaries)
            factors = map(boundary -> ordered_identity(boundary, ctx.relations), ctx.boundaries)
            return weighted_quantum_word(weight, factors)
        end
        return weighted_quantum_word(weight, word.factors)
    end
    result = ordered_sum(expressions, ctx.template.algebra)
    systems = canonical_expression_systems(result)
    for boundary in ctx.boundaries
        any(isequal(boundary.space), systems) && continue
        result *= ordered_identity(boundary, ctx.relations)
    end
    return _transition_scope(ctx, result)
end

_transition_normalize(ctx, A, degree) =
    transition_assemble(ctx, transition_terms(ctx, A, degree))

transition_validate_context(::Nothing, A, relations) = transition_validate(A, relations)

function count_transition_expansion!(ctx, A, limit, degree)
    count = transition_term_count(A, limit, () -> transition_expansion_limit(ctx.work, degree))
    charge_transition_work!(ctx.work, count)
    return count
end

# Count with the caller's budget signal, keeping exploratory limits distinct
# from invalid declarations and errors evaluating callbacks.
transition_term_count(A, limit, degree::Integer) =
    transition_term_count(A, limit, () -> transition_expansion_limit(nothing, degree))

function transition_term_count(A, limit, exhausted)
    limit > 0 || exhausted()
    if A.method === (+)
        total = 0
        for argument in A.arguments
            total += transition_term_count(argument, limit - total, exhausted)
        end
        return total
    elseif A.method === (*)
        total = 1
        for argument in A.arguments
            total *= transition_term_count(argument, div(limit, total), exhausted)
        end
        return total
    elseif A.method === (-)
        return transition_term_count(only(A.arguments), limit, exhausted)
    end
    return 1
end

transition_expansion_limit(::Nothing, degree) =
    throw(ArgumentError("algebraic SW expansion exceeds max_terms at degree $degree"))
transition_bracket_limit(::Nothing, degree) =
    throw(ArgumentError("algebraic SW commutator exceeds max_terms at degree $degree"))
charge_transition_work!(::Nothing, count) = nothing

_transition_zero(ctx, A, degree) = isempty(transition_terms(ctx, A, degree))

charge_transition_terms!(remaining, count, degree) =
    charge_transition_work!(nothing, remaining, count, degree)

function charge_transition_work!(work, remaining, count, degree)
    remaining[] >= count || transition_bracket_limit(work, degree)
    remaining[] -= count
    charge_transition_work!(work, count)
end

function transition_unique_bracket(ctx, A, B, corrections, degree)
    result = first(corrections)
    all(other -> _transition_zero(ctx, result - other, degree), Iterators.drop(corrections, 1)) ||
        throw(ArgumentError("competing commutator rules for [$A, $B]"))
    return result
end

function transition_word_bracket(ctx, left, right, degree, remaining)
    (isempty(left) || isempty(right)) && return nothing
    A, B = foldl(*, left), foldl(*, right)
    corrections, known = transition_local_bracket(ctx, A, B)
    if known
        transition_known_brackets(ctx.work, corrections) || return nothing
        if corrections === nothing
            charge_transition_work!(ctx.work, remaining, 1, degree)
            return nothing
        end
        result = transition_unique_bracket(ctx, A, B, corrections, degree)
        charge_transition_work!(ctx.work, remaining, transition_term_count(result, remaining[], () -> transition_expansion_limit(ctx.work, degree)), degree)
        return result
    end
    if length(left) > 1
        head = first(left)
        tail = foldl(*, left[2:end])
        parts = (transition_word_bracket(ctx, left[2:end], right, degree, remaining),
                 transition_word_bracket(ctx, left[1:1], right, degree, remaining))
        return transition_join(parts[1] === nothing ? nothing : head * parts[1],
                               parts[2] === nothing ? nothing : parts[2] * tail)
    elseif length(right) > 1
        head = first(right)
        tail = foldl(*, right[2:end])
        parts = (transition_word_bracket(ctx, left, right[1:1], degree, remaining),
                 transition_word_bracket(ctx, left, right[2:end], degree, remaining))
        return transition_join(parts[1] === nothing ? nothing : parts[1] * tail,
                               parts[2] === nothing ? nothing : head * parts[2])
    end
    charge_transition_work!(ctx.work, remaining, 2, degree)
    return transition_primitive_bracket(ctx.work, ctx, A, B, degree)
end

transition_primitive_bracket(::Nothing, ctx, A, B, degree) = A * B - B * A
transition_known_brackets(::Nothing, corrections) = true

transition_join(a, b) = a === nothing ? b : b === nothing ? a : a + b

transition_bracket_reuse(::Nothing) = true

function transition_cached_bracket(ctx, x, y, degree, remaining)
    reuse = transition_bracket_reuse(ctx.work)
    key = (x, y)
    cached = reuse ? get(ctx.word_brackets, key, nothing) : nothing
    if cached !== nothing
        result, cost = cached
        remaining[] >= cost || transition_bracket_limit(ctx.work, degree)
        remaining[] -= cost
        return result
    end
    available = remaining[]
    raw = transition_word_bracket(ctx, x.factors, y.factors, degree, remaining)
    result = if raw === nothing
        nothing
    else
        terms = transition_terms(ctx, raw, degree)
        isempty(terms) ? nothing : transition_assemble(ctx, terms)
    end
    reuse && (ctx.word_brackets[key] = (result, available - remaining[]))
    return result
end

function _transition_bracket(ctx, A, B, degree)
    left, right = transition_terms(ctx, A, degree), transition_terms(ctx, B, degree)
    terms = CanonicalExpr[]
    remaining = Ref(ctx.budget)
    for (a, x) in left, (b, y) in right
        bracket = transition_cached_bracket(ctx, x, y, degree, remaining)
        bracket === nothing && continue
        push!(terms, (a * b) * bracket)
    end
    isempty(terms) && return 0 * ctx.template
    return _transition_normalize(ctx, ordered_sum(terms, ctx.template.algebra), degree)
end

transition_single_word_rate(terms, word) =
    isempty(terms) ? 0 : length(terms) == 1 && isequal(only(terms)[2], word) ? only(terms)[1] : nothing

function transition_gap(ctx, index, word, degree; location="at SW degree $degree")
    return get!(ctx.gaps, (index, word)) do
        A = index == 0 ? ctx.energies : ctx.charges[index]
        T = weighted_quantum_word(1, word.factors)
        commutator = _transition_bracket(ctx, A, T, degree)
        terms = transition_terms(ctx, commutator, degree)
        isempty(terms) && return 0
        rate = transition_single_word_rate(terms, word)
        rate === nothing || return rate
        kind = index == 0 ? "energy gap" : "change of charge $index"
        throw(ArgumentError("unresolved $kind for transition $T $location"))
    end
end

function transition_nonzero(value, relations)
    return condition_status(Assumption(value, Nonzero()), relations) === Established ||
           condition_status(Assumption(-value, Nonzero()), relations) === Established
end

function transition_retained(ctx, word, degree)
    isempty(ctx.charges) && return iszero(transition_gap(ctx, 0, word, degree))
    unknown = nothing
    for i in eachindex(ctx.charges)
        change = transition_gap(ctx, i, word, degree)
        iszero(change) && continue
        transition_nonzero(change, ctx.relations) && return false
        unknown = (i, change)
    end
    if unknown !== nothing
        i, change = unknown
        T = weighted_quantum_word(1, word.factors)
        throw(ArgumentError("unresolved charge $i change $change for transition $T at SW degree $degree"))
    end
    return true
end

function _transition_split(ctx, A, degree)
    kept, eliminated = [], []
    for term in transition_terms(ctx, A, degree)
        word = last(term)
        retained = transition_retained(ctx, word, degree)
        push!(retained ? kept : eliminated, term)
    end
    return transition_assemble(ctx, kept), transition_assemble(ctx, eliminated)
end

function _transition_solve(ctx, A, degree)
    terms = map(transition_terms(ctx, A, degree)) do (weight, word)
        gap = transition_gap(ctx, 0, word, degree)
        T = weighted_quantum_word(1, word.factors)
        iszero(gap) && throw(ArgumentError("resonant eliminated transition $T at SW degree $degree; retain its sector"))
        is_concrete_scalar(gap) && !isfinite(gap) &&
            throw(ArgumentError("nonfinite energy gap for transition $T at SW degree $degree"))
        quotient = guarded_divide(weight, gap, ctx.relations)
        if quotient isa ScalarQuotient &&
           condition_status(Assumption(-gap, Nonzero()), ctx.relations) === Established
            quotient = guarded_divide(-weight, -gap, ctx.relations)
        end
        quotient isa ScalarQuotient &&
            throw(ArgumentError("unresolved energy gap $gap for transition $T at SW degree $degree; supply a Nonzero assumption"))
        value = gap isa Union{Integer,Rational} ? weight * inv(gap // 1) : quotient
        return basis_reduce(value), word
    end
    return transition_assemble(ctx, terms)
end

function _algebraic_sw_backend(H0, V, relations, conserve, budget)
    charges = conserve === nothing ? () : conserve
    charges isa Tuple{Vararg{CanonicalExpr}} ||
        throw(ArgumentError("conserve must be a tuple of canonical charge operators"))
    template = H0 + V
    for charge in charges
        template += charge
    end
    ctx = _transition_context(template, relations, budget, H0, charges)
    for (name, value) in (("H0", H0), ("V", V), (("charge $i", Q) for (i, Q) in enumerate(charges))...)
        isempty(canonical_expression_systems(value)) &&
            throw(ArgumentError("$name must be an operator"))
        _transition_zero(ctx, value - lazy_quantum_adjoint(value), 0) ||
            throw(ArgumentError("$name must be Hermitian"))
    end
    for (i, Q) in enumerate(charges)
        for A in (H0, charges[1:i-1]...)
            _transition_zero(ctx, _transition_bracket(ctx, Q, A, 0), 0) ||
                throw(ArgumentError("charge $i must commute with H0 and all other charges"))
        end
    end
    return ctx
end
