const OrderedPolynomial = OrderedDict{Tuple,ScalarValue}

struct OrderedPolynomialGroup
    ranks::Vector{CanonicalExpr}
    boundaries::Tuple
    relations::Relations
    weights::OrderedPolynomial
end

struct OrderedPolynomialPrefix
    factor::CanonicalExpr
    scope::Union{Nothing,QuantumAlgebraContext}
    ranks::Vector{CanonicalExpr}
    relations::Relations
    power::Int
    table::OrderedPolynomial
    width::Int
    crossed::Bool
end

mutable struct OrderedPolynomialPrefixes{C}
    entries::Dict{CanonicalExpr,OrderedPolynomialPrefix}
    retained_terms::Int
    counters::C
end

OrderedPolynomialPrefixes(counters=nothing) =
    OrderedPolynomialPrefixes(Dict{CanonicalExpr,OrderedPolynomialPrefix}(), 0, counters)

function polynomial_coefficient!(table::OrderedPolynomial, powers, weight, relations, max_terms, width=nothing)
    is_additive_zero(weight) && return nothing
    updated = add_quantum_scalars(get(table, powers, 0), weight, relations)
    if is_additive_zero(updated)
        delete!(table, powers)
    else
        table[powers] = updated
        length(table) <= max_terms || throw(ArgumentError("the quantum expansion exceeds max_terms"))
        width === nothing || (width[] = max(width[], length(table)))
    end
    return nothing
end

# Extract the coefficient only after the ordinary exchange selector has
# checked the rule and its premises. Other corrections use ordinary ordering.
function polynomial_exchange_constant(left, right, scope, relations)
    law = operator_exchange(left, right, scope, relations)
    return proved_polynomial_exchange_constant(law, left, right, relations)
end

function proved_polynomial_exchange_constant(law, left, right, relations)
    law.replacement === nothing && return nothing
    swapped = right * left
    same_rewrite_order(law.replacement, swapped) && return 0
    replacement = law.replacement
    replacement.method === (+) && length(replacement.arguments) == 2 || return nothing
    first_term, correction = replacement.arguments
    same_rewrite_order(first_term, swapped) || return nothing
    constant = get(law, :constant, nothing)
    constant === nothing || return constant.sign
    weight, word = ordering_word(correction, relations)
    weight isa Number && (!is_concrete_scalar(weight) || isfinite(weight)) &&
        isempty(domain_conditions(weight, relations)) &&
        length(word) == 1 && quantum_identity_operand(only(word)) || return nothing
    checked_ordering_exchange(left * right, replacement, relations) || return nothing
    return weight
end

# Inserting X_r on the right of an already ordered monomial adds one
# X_r, plus n_s*[X_s,X_r] for each higher-rank factor X_s. The latter
# terms are ordered already and have one fewer X_s.
function polynomial_insert!(result, powers, weight, rank, context)
    (; ranks, relations, exchanges, remaining, max_terms, step_limit_message, width) = context
    raised = Base.setindex(powers, powers[rank] + 1, rank)
    polynomial_coefficient!(result, raised, weight, relations, max_terms, width)
    for higher in rank+1:length(ranks)
        count = powers[higher]
        iszero(count) && continue
        correction = exchanges[(higher, rank)]
        remaining[] >= count || throw(ArgumentError(step_limit_message))
        remaining[] -= count
        is_additive_zero(correction) && continue
        lowered = Base.setindex(powers, count - 1, higher)
        factor = multiply_quantum_scalars(count, correction, relations)
        polynomial_coefficient!(result, lowered, multiply_quantum_scalars(factor, weight, relations),
                                relations, max_terms, width)
    end
    return nothing
end

function polynomial_insert(table, rank, context)
    result = OrderedPolynomial()
    for (powers, weight) in table
        polynomial_insert!(result, powers, weight, rank, context)
    end
    return result
end

function polynomial_multiply(left, right, context)
    (; relations, max_terms, zero_powers, width) = context
    result = OrderedPolynomial()
    for (powers, weight) in left, (indices, coefficient) in right
        product = multiply_quantum_scalars(weight, coefficient, relations)
        if indices == zero_powers
            polynomial_coefficient!(result, powers, product, relations, max_terms, width)
            continue
        end
        if sum(indices) == 1
            polynomial_insert!(result, powers, product, findfirst(isone, indices), context)
            continue
        end
        branch = OrderedPolynomial(powers => product)
        for (rank, count) in pairs(indices), _ in 1:count
            branch = polynomial_insert(branch, rank, context)
        end
        for (counts, value) in branch
            polynomial_coefficient!(result, counts, value, relations, max_terms, width)
        end
    end
    return result
end

function polynomial_ordered_table(expr, context)
    (; ranks, relations, max_terms, zero_powers) = context
    if scalar_weight_syntax(expr)
        weight = quantum_scalar_value(expr, relations)
        return OrderedPolynomial(zero_powers => weight)
    elseif quantum_identity_operand(expr)
        return OrderedPolynomial(zero_powers => 1)
    end
    rank = ordering_rank(expr, ranks)
    iszero(rank) || return OrderedPolynomial(Base.setindex(zero_powers, 1, rank) => 1)
    method = expr.method
    if method === (-)
        table = polynomial_ordered_table(only(expr.arguments), context)
        table === nothing && return nothing
        return OrderedPolynomial(powers => negate_quantum_scalar(weight, relations) for (powers, weight) in table)
    elseif method === (+)
        result = OrderedPolynomial()
        for factor in expr.arguments
            table = polynomial_ordered_table(factor, context)
            table === nothing && return nothing
            for (powers, weight) in table
                polynomial_coefficient!(result, powers, weight, relations, max_terms, context.width)
            end
        end
        return result
    elseif method === (*)
        weight, factors = ordered_weight_and_word(expr, relations)
        result = OrderedPolynomial(zero_powers => 1)
        for factor in factors
            table = polynomial_ordered_table(factor, context)
            table === nothing && return nothing
            result = polynomial_multiply(result, table, context)
            result === nothing && return nothing
        end
        is_scalar_unit(weight) && return result
        return OrderedPolynomial(powers => multiply_quantum_scalars(weight, coefficient, relations)
                                 for (powers, coefficient) in result)
    end
    return nothing
end

# If X = sI + Σᵢ wᵢ Aᵢ and all exchanges are central, the ordered
# exponential has scalar factor exp(st + t²d/2), with
# d = Σᵢ<ⱼ wᵢ wⱼ [Aⱼ,Aᵢ]. Its exponential-generating moments obey
# Mₖ = s Mₖ₋₁ + (k-1)d Mₖ₋₂. For an ordered exponent tuple α the
# coefficient of Xⁿ is multinomial(n; α, n-|α|) w^α Mₙ₋|α|.
function affine_scalar_product(a, b, relations)
    (is_additive_zero(a) || is_additive_zero(b)) && return 0
    is_scalar_unit(a) && return b
    is_scalar_unit(b) && return a
    return is_concrete_scalar(a) && is_concrete_scalar(b) ?
           contraction_arithmetic(*, a, b) : multiply_quantum_scalars(basis_literal(a), basis_literal(b), relations)
end

function affine_scalar_sum(a, b, relations)
    is_additive_zero(a) && return b
    is_additive_zero(b) && return a
    return is_concrete_scalar(a) && is_concrete_scalar(b) ?
           contraction_arithmetic(+, a, b) : add_quantum_scalars(basis_literal(a), basis_literal(b), relations)
end

function affine_binomial(n, k)
    # All binomial coefficients through row 62 fit in a signed Int64.
    n < 8sizeof(Int) - 1 && return binomial(n, k)
    return basis_coordinate(binomial(big(n), k))
end

function emit_affine_terms!(table, components, moments, rank, powers, remaining_degree, coefficient, context)
    (; relations, remaining, max_terms, step_limit_message) = context
    if rank > length(components)
        moment = moments[remaining_degree + 1]
        value = affine_scalar_product(coefficient, moment, relations)
        is_additive_zero(value) && return nothing
        length(table) < max_terms || throw(ArgumentError("the quantum expansion exceeds max_terms"))
        remaining[] > 0 || throw(ArgumentError(step_limit_message))
        remaining[] -= 1
        table[powers] = basis_literal(value)
        return nothing
    end
    active_rank, weights = components[rank]
    counts = rank == length(components) ? (0:remaining_degree) : (remaining_degree:-1:0)
    for count in counts
        rank == length(components) && is_additive_zero(moments[remaining_degree - count + 1]) && continue
        factor = affine_scalar_product(affine_binomial(remaining_degree, count), weights[count + 1], relations)
        scaled = affine_scalar_product(coefficient, factor, relations)
        is_additive_zero(scaled) && continue
        emit_affine_terms!(table, components, moments, rank + 1, Base.setindex(powers, count, active_rank),
                           remaining_degree - count, scaled, context)
    end
    return nothing
end

# Only these native literals are used as inputs to concurrent coefficient
# arithmetic. Symbolic simplification can touch shared interning metadata.
const ThreadedOrderingScalar = Union{Int,Int128,Rational{Int},Rational{Int128}}
const ORDERING_THREAD_MIN_ENTRIES = 128

ordering_threads_available() = Threads.nthreads() > 1

function enough_affine_thread_entries(degree, components, moments, context)
    target = ORDERING_THREAD_MIN_ENTRIES
    min(context.max_terms, context.remaining[]) >= target || return false
    n = length(components)
    for residual in 0:degree
        is_additive_zero(moments[residual + 1]) && continue
        target -= min(target, affine_binomial(degree - residual + n - 1, n - 1))
        target <= 0 && return true
    end
    return false
end

function affine_term_layout!(layout, components, moments, rank, powers, remaining_degree, coefficient, context)
    active_rank, weights = components[rank]
    if rank == length(components)
        for count in 0:remaining_degree
            is_additive_zero(moments[remaining_degree - count + 1]) && continue
            length(layout) < context.max_terms || throw(ArgumentError("the quantum expansion exceeds max_terms"))
            length(layout) < context.remaining[] || throw(ArgumentError(context.step_limit_message))
            indices = Base.setindex(powers, count, active_rank)
            push!(layout, (indices, remaining_degree, coefficient))
        end
        return nothing
    end
    # Retain the shared arithmetic of the serial prefix traversal. Only
    # the final independent entries become worker jobs.
    for count in remaining_degree:-1:0
        factor = affine_scalar_product(affine_binomial(remaining_degree, count), weights[count + 1], nothing)
        scaled = affine_scalar_product(coefficient, factor, nothing)
        affine_term_layout!(layout, components, moments, rank + 1, Base.setindex(powers, count, active_rank),
                            remaining_degree - count, scaled, context)
    end
    return nothing
end

function affine_entry_weight(entry, component, moments)
    powers, remaining_degree, coefficient = entry
    rank, weights = component
    count = powers[rank]
    factor = affine_scalar_product(affine_binomial(remaining_degree, count), weights[count + 1], nothing)
    scaled = affine_scalar_product(coefficient, factor, nothing)
    return affine_scalar_product(scaled, moments[remaining_degree - count + 1], nothing)
end

function threaded_affine_terms(components, moments, degree, context, counters)
    layout = Tuple{typeof(context.zero_powers),Int,Number}[]
    affine_term_layout!(layout, components, moments, 1, context.zero_powers, degree, 1, context)
    component = last(components)
    weights = Vector{Number}(undef, length(layout))
    # The layout and numeric inputs are frozen. Every worker owns exactly
    # one output cell at a time, in the original arithmetic order.
    Threads.@threads for index in eachindex(layout)
        weights[index] = affine_entry_weight(layout[index], component, moments)
    end
    table = OrderedPolynomial()
    for index in eachindex(layout)
        table[first(layout[index])] = basis_literal(weights[index])
    end
    context.remaining[] -= length(layout)
    counters === nothing || (counters.threaded_affine_entries += length(layout))
    return table
end

function affine_polynomial_power(base, degree, context, counters=nothing)
    # For powers below four the ordinary insertion path is smaller and
    # retains its existing written order and crossing costs.
    degree >= 4 || return nothing
    (; relations, exchanges, zero_powers) = context
    weights = Pair{Int,Number}[]
    scalar = 0
    for (powers, value) in base
        value isa Number && exact_basis_scalar(value) && isempty(domain_conditions(value, relations)) || return nothing
        if powers == zero_powers
            scalar = value
        elseif sum(powers) == 1
            push!(weights, findfirst(isone, powers) => value)
        else
            return nothing
        end
    end
    length(weights) > 1 || return nothing
    all(value -> value isa Number && exact_basis_scalar(value), values(exchanges)) || return nothing
    # With two nonzero numeric weights, the top degree alone contains
    # degree+1 terms, independently of any central or scalar cancellation.
    if count(entry -> is_concrete_scalar(last(entry)) && !is_additive_zero(last(entry)), weights) >= 2
        degree < context.max_terms || throw(ArgumentError("the quantum expansion exceeds max_terms"))
        degree < context.remaining[] || throw(ArgumentError(context.step_limit_message))
    end
    central = 0
    for (i, w) in weights, (j, v) in weights
        i < j || continue
        commutator = exchanges[(j, i)]
        product = affine_scalar_product(w, v, relations)
        central = affine_scalar_sum(central, affine_scalar_product(product, commutator, relations), relations)
    end
    moments = Number[1, scalar]
    for k in 2:degree
        linear = affine_scalar_product(scalar, moments[k], relations)
        quadratic = affine_scalar_product(central, moments[k - 1], relations)
        push!(moments, affine_scalar_sum(linear, affine_scalar_product(k - 1, quadratic, relations), relations))
    end
    components = Pair{Int,Vector{Number}}[]
    for (rank, weight) in weights
        powers = Number[1]
        for _ in 1:degree
            push!(powers, affine_scalar_product(last(powers), weight, relations))
        end
        push!(components, rank => powers)
    end
    table = if ordering_threads_available() &&
               scalar isa ThreadedOrderingScalar && all(entry -> last(entry) isa ThreadedOrderingScalar &&
                                                        !is_additive_zero(last(entry)), weights) &&
               all(value -> value isa ThreadedOrderingScalar, values(exchanges)) &&
               enough_affine_thread_entries(degree, components, moments, context)
        threaded_affine_terms(components, moments, degree, context, counters)
    else
        result = OrderedPolynomial()
        emit_affine_terms!(result, components, moments, 1, zero_powers, degree, 1, context)
        result
    end
    context.width[] = max(context.width[], length(table))
    return table
end

# Repeated factors in flat products occur across distinct polynomial
# summands, whose scalar prefactors need not agree.
function matching_polynomial_prefix(saved, factor, scope, ranks, relations)
    saved === nothing && return false
    saved.scope === scope || return false
    isequal(saved.ranks, ranks) && same_rewrite_order(saved.factor, factor) || return false
    previous = saved.relations
    return previous === relations ||
           (isequal(previous.assumptions, relations.assumptions) &&
            isequal(previous.equations, relations.equations) && isequal(previous.rules, relations.rules))
end

function polynomial_repeated_prefix(term, context, scope, prefixes)
    prefixes === nothing && return nothing
    weight, factors = ordered_weight_and_word(term, context.relations)
    length(factors) > 1 || return nothing
    factor = first(factors)
    all(factors) do item
        item === factor || (isequal(item, factor) && same_rewrite_order(item, factor))
    end || return nothing
    saved = get(prefixes.entries, factor, nothing)
    matched = matching_polynomial_prefix(saved, factor, scope, context.ranks, context.relations)
    reuse = matched && saved.power <= length(factors) && saved.width <= context.max_terms
    power = reuse ? saved.power : 0
    result = reuse ? saved.table : OrderedPolynomial(context.zero_powers => 1)
    width = Ref(reuse ? saved.width : 1)
    crossed = reuse && saved.crossed
    initial = context.remaining[]
    tracked = merge(context, (; width))
    counters = prefixes.counters
    if counters !== nothing && reuse
        counters.polynomial_prefix_hits += 1
    end
    if power < length(factors)
        base = polynomial_ordered_table(factor, tracked)
        base === nothing && return nothing
        finite = affine_polynomial_power(base, length(factors), tracked, counters)
        if finite === nothing
            for _ in power+1:length(factors)
                counters === nothing || (counters.polynomial_prefix_multiplications += 1)
                result = polynomial_multiply(result, base, tracked)
            end
        else
            result = finite
            counters === nothing || (counters.affine_polynomial_terms += length(finite))
        end
        crossed |= context.remaining[] < initial
    end
    prefix = OrderedPolynomialPrefix(factor, scope, context.ranks, context.relations,
                                     length(factors), result, width[], crossed)
    if !is_scalar_unit(weight)
        result = OrderedPolynomial(powers => multiply_quantum_scalars(weight, coefficient, context.relations)
                                   for (powers, coefficient) in result)
    end
    return (; result, saved, matched, prefix)
end

function remember_polynomial_prefix!(prefixes, repeated)
    (; saved, matched, prefix) = repeated
    matched && saved.power >= prefix.power && return nothing
    old_size = saved === nothing ? 0 : max(1, length(saved.table))
    retained = prefixes.retained_terms - old_size + max(1, length(prefix.table))
    retained <= 4096 || return nothing
    prefixes.entries[prefix.factor] = prefix
    prefixes.retained_terms = retained
    return nothing
end

function clear_polynomial_prefixes!(prefixes)
    empty!(prefixes.entries)
    prefixes.retained_terms = 0
    return nothing
end

function factored_ordering_product(expr)
    expr.method === (-) && return factored_ordering_product(only(expr.arguments))
    expr.method === (*) || return false
    return canonical_arguments_any(term -> term.method === (+) || factored_ordering_product(term), expr.arguments)
end

function polynomial_used_ranks!(used, expr, ranks)
    (scalar_weight_syntax(expr) || quantum_identity_operand(expr)) && return true
    rank = ordering_rank(expr, ranks)
    if !iszero(rank)
        push!(used, rank)
        return true
    end
    return expr.method in ((+), (-), (*)) &&
           canonical_arguments_all(child -> polynomial_used_ranks!(used, child, ranks), expr.arguments)
end

function prepare_ordered_polynomial(term, ranks, scope, relations, remaining; max_terms, eligible=nothing,
                                    step_limit_message="the operator ordering exceeds max_steps", prefixes=nothing)
    factored_ordering_product(term) || return nothing
    systems = canonical_expression_systems(term)
    length(systems) == 1 || return nothing
    local_ranks = filter(rank -> isequal(canonical_expression_systems(rank), systems), ranks)
    length(local_ranks) > 1 || return nothing
    declared_formal_expansion_word(term, scope, relations) || return nothing
    used = BitSet()
    polynomial_used_ranks!(used, term, local_ranks) || return nothing
    length(used) > 1 || return nothing
    eligible === nothing || eligible(local_ranks[collect(used)]) || return nothing
    exchanges = Dict{Tuple{Int,Int},ScalarValue}()
    for higher in used, rank in used
        higher > rank || continue
        correction = polynomial_exchange_constant(local_ranks[higher], local_ranks[rank], scope, relations)
        correction === nothing && return nothing
        exchanges[(higher, rank)] = correction
    end
    scratch = Ref(remaining[])
    context = (; ranks=local_ranks, relations, max_terms, remaining=scratch, step_limit_message,
                 exchanges, zero_powers=ntuple(_ -> 0, length(local_ranks)), width=nothing)
    repeated = polynomial_repeated_prefix(term, context, scope, prefixes)
    table = repeated === nothing ? polynomial_ordered_table(term, context) : repeated.result
    table === nothing && return nothing
    scratch[] == remaining[] && (repeated === nothing || !repeated.prefix.crossed) && return nothing
    endpoints = quantum_endpoint_data(term)
    isempty(endpoints.inputs) && return nothing
    return (; table, ranks=local_ranks, endpoints, repeated, remaining=scratch[])
end

function ordered_polynomial_term(powers, weight, ranks, boundaries, relations)
    word = CanonicalExpr[rank for (rank, count) in zip(ranks, powers) for _ in 1:count]
    isempty(word) && push!(word, ordered_identity(only(boundaries), relations))
    return weighted_quantum_word(weight, word)
end

function ordered_polynomial_expression(data, term, scope, relations, remaining, prefixes)
    terms = CanonicalExpr[]
    boundaries = data.endpoints.inputs
    for (powers, weight) in data.table
        push!(terms, ordered_polynomial_term(powers, weight, data.ranks, boundaries, relations))
    end
    candidate = isempty(terms) ? operator_function_zero(boundaries, scope) :
                retain_joint_scope(ordered_sum(terms, scope), scope)
    checked_ordering_exchange(retain_joint_scope(term, scope), candidate, relations) || return nothing
    if data.repeated !== nothing && !isequal(term, candidate)
        remember_polynomial_prefix!(prefixes, data.repeated)
    end
    remaining[] = data.remaining
    return candidate
end

function ordered_polynomial_branch(term, ranks, scope, relations, remaining; max_terms, eligible=nothing,
                                   step_limit_message="the operator ordering exceeds max_steps", prefixes=nothing)
    data = prepare_ordered_polynomial(term, ranks, scope, relations, remaining;
                                      max_terms, eligible, step_limit_message, prefixes)
    data === nothing && return nothing
    return ordered_polynomial_expression(data, term, scope, relations, remaining, prefixes)
end

function order_factored_branches(expr, ranks, relations, remaining; max_terms)
    scope = expr.algebra
    terms = CanonicalExpr[]
    prefixes = OrderedPolynomialPrefixes()
    for term in ordering_summands(expr)
        candidate = ordered_polynomial_branch(term, ranks, scope, relations, remaining; max_terms, prefixes)
        push!(terms, something(candidate, term))
    end
    return retain_joint_scope(ordered_sum(terms, scope), scope)
end
