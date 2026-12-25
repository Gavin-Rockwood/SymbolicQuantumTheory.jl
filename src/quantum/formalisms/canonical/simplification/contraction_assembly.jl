# Compare words in a common system order, retaining the original order within
# each system. Only the key is reordered, never the factors used for output.
function contraction_word_key(factors, systems)
    length(systems) == 1 && return OrderedQuantumWord(factors)
    # A factored operator can cover several spectator systems at once.
    # Keep its position relative to other factors on those systems.
    previous = 0
    ordered = true
    position(factor) = findfirst(isequal(only(canonical_expression_systems(factor))), systems)
    for factor in factors
        length(canonical_expression_systems(factor)) == 1 || return OrderedQuantumWord(factors)
        index = position(factor)
        index === nothing && return OrderedQuantumWord(factors)
        ordered &= previous <= index
        previous = index
    end
    word = ordered ? factors : sort(factors; alg=Base.Sort.MergeSort, by=position)
    return OrderedQuantumWord(word)
end

# The dictionary chooses a slot, while entries keep the first written
# representative and the order in which slots were created.
struct WeightedQuantumTerms{K,T}
    positions::Dict{K,Int}
    entries::Vector{Tuple{Number,T}}
end

WeightedQuantumTerms{K,T}() where {K,T} =
    WeightedQuantumTerms(Dict{K,Int}(), Tuple{Number,T}[])

function accumulate_weight!(acc, key, weight, item, add_weights)
    index = get(acc.positions, key, 0)
    if index == 0
        push!(acc.entries, (weight, item))
        index = length(acc.entries)
        acc.positions[key] = index
        return index
    end
    previous, representative = acc.entries[index]
    total = add_weights(previous, weight)
    total === nothing && return 0
    acc.entries[index] = (total, representative)
    return index
end

mutable struct ContractionAccumulator{W}
    systems::Tuple
    scalar::Number
    scalar_position::Int
    weights::Union{Nothing,W}
end

function new_contraction_accumulator(systems::Tuple)
    weights = WeightedQuantumTerms{OrderedQuantumWord,Tuple{Vector{CanonicalExpr},Bool}}
    return ContractionAccumulator{weights}(systems, 0, 0, nothing)
end

new_contraction_accumulator(expr::CanonicalExpr) =
    new_contraction_accumulator(canonical_expression_systems(expr))

function accumulate_contraction!(acc::ContractionAccumulator{W}, weight, factors) where {W}
    iszero(weight) && return true
    if isempty(factors)
        total = iszero(acc.scalar) ? weight : contraction_arithmetic(+, acc.scalar, weight)
        total === nothing && return false
        if acc.scalar_position == 0
            acc.scalar_position = acc.weights === nothing ? 1 : length(acc.weights.entries) + 1
        end
        acc.scalar = total
        return true
    end
    if acc.weights === nothing
        acc.weights = W()
    end
    unary = any(factor -> factor.method === (-), factors)
    word = if unary
        CanonicalExpr[factor.method === (-) ? only(factor.arguments) : factor for factor in factors]
    else
        factors isa Vector{CanonicalExpr} ? factors : CanonicalExpr[factors...]
    end
    if unary && isodd(count(factor -> factor.method === (-), factors))
        weight = basis_coordinate(-basis_widen(weight))
    end
    key = contraction_word_key(word, acc.systems)
    return accumulate_weight!(acc.weights::W, key, weight, (word, unary),
                              (a, b) -> contraction_arithmetic(+, a, b)) != 0
end

function collected_quantum_term(weight, body, relations, typed_zero)
    normalized = reduce_exact_scalar(weight, relations)
    iszero(normalized) && typed_zero && return typed_quantum_rhs(body, 0, relations)
    return isone(normalized) ? body : basis_literal(normalized) * body
end

# A completed-path validation can reject a collection (for example if it
# would remove a pending condition). Preserve the original expressions for
# singleton groups, and try a narrower edit if the combined proposal fails.
function collect_quantum_sum(expr, terms, relations, check; kets_only=false, spent=nothing)
    acc = WeightedQuantumTerms{CanonicalExpr,Int}()
    matches = Tuple{Int,Int}[]
    add_weights = (a, b) -> contraction_arithmetic(+, a, b)
    for (index, (weight, body)) in pairs(terms)
        slot = get(acc.positions, body, 0)
        if slot == 0
            accumulate_weight!(acc, body, weight, index, add_weights)
            continue
        end
        kets_only && quantum_role(body, relations) !== :ket && continue
        first_index = last(acc.entries[slot])
        accumulate_weight!(acc, body, weight, index, add_weights) == 0 && continue
        push!(matches, (first_index, index))
    end
    isempty(matches) && return nothing
    if spent !== nothing
        args = collect(CanonicalExpr, expr.arguments)
        removed = BitSet()
        first_indices = BitSet()
        for (first_index, index) in matches
            push!(removed, index)
            push!(first_indices, first_index)
        end
        for first_index in first_indices
            body = last(terms[first_index])
            weight = first(acc.entries[acc.positions[body]])
            args[first_index] = collected_quantum_term(weight, body, relations, kets_only)
        end
        candidate = ordered_sum(CanonicalExpr[arg for (i, arg) in pairs(args) if !(i in removed)],
                                expr.algebra)
        if check(expr, candidate, relations)
            spent[] += length(matches) - 1
            return candidate
        end
    end
    sort!(matches)
    for (first_index, index) in matches
        left, body = terms[first_index]
        right = first(terms[index])
        weight = add_weights(left, right)
        weight === nothing && continue
        combined = collected_quantum_term(weight, body, relations, kets_only)
        candidate = edited_quantum_sum(expr, combined, first_index, index)
        check(expr, candidate, relations) && return candidate
    end
    return nothing
end

# An operator sum acts on the union of its summands' systems. When all
# contributions on a system cancel, a typed zero keeps that input and output.
function contraction_sum(expr, summands, scope, endpoints=quantum_endpoint_data(expr))
    if isempty(summands)
        result = selected_zero(expr)
        return requires_joint_path(expr) ? early_zero_joint_ket(expr, result) : result
    end
    if !isempty(endpoints.inputs) && same_joint_boundaries(endpoints.inputs, endpoints.outputs)
        missing = filter(endpoints.inputs) do boundary
            all(term -> !(boundary.space in canonical_expression_systems(term)), summands)
        end
        isempty(missing) || push!(summands, operator_function_zero(missing, scope))
    end
    return ordered_sum(summands, scope)
end

function assemble_contraction(expr, scope, relations, accumulator::ContractionAccumulator;
                              scalar_domains_proved=false)
    endpoints = quantum_endpoint_data(expr)
    scalar = isempty(endpoints.inputs) && isempty(endpoints.outputs)
    coefficient = reduce_exact_scalar(accumulator.scalar, relations)
    declared_contraction_number(coefficient, relations) || return nothing
    if accumulator.weights === nothing && scalar
        scalar_domains_proved || isempty(joint_domain_conditions(expr, relations)) || return nothing
        return coefficient
    end
    summands = CanonicalExpr[]
    entries = accumulator.weights === nothing ? () : accumulator.weights.entries
    scalar_position = 0
    for (index, (weight, (factors, unary))) in enumerate(entries)
        if index == accumulator.scalar_position
            scalar_position = length(summands) + 1
        end
        weight = reduce_exact_scalar(weight, relations)
        declared_contraction_number(weight, relations) || return nothing
        iszero(weight) && continue
        word = quantum_rebuild(*, factors)
        summand = if unary && length(factors) == 1 && isequal(weight, -1)
            -word
        else
            is_scalar_unit(weight) ? word : basis_literal(weight) * word
        end
        push!(summands, summand)
    end
    if scalar && isempty(summands)
        scalar_domains_proved || isempty(joint_domain_conditions(expr, relations)) || return nothing
        return coefficient
    end
    if !iszero(coefficient)
        scalar || return nothing
        position = scalar_position == 0 ? length(summands) + 1 : scalar_position
        insert!(summands, position, CanonicalExpr(basis_literal(coefficient)))
    end
    result = scalar ? ordered_sum(summands, scope) : contraction_sum(expr, summands, scope, endpoints)
    checked_joint_replacement(expr, result, relations, (; domains=nothing); before_endpoints=endpoints) ||
        return nothing
    return retain_joint_scope(result, scope)
end
