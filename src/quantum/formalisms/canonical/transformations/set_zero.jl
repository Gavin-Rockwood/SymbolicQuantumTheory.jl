function selected_zero(expr::CanonicalExpr)
    full_quantum_operator_domain(expr) || return 0 * expr
    paths = filter(is_exposed_path, local_quantum_paths(expr))
    isempty(paths) && return CanonicalExpr(0)
    factors = map(paths) do path
        input, output = path.input, path.output
        space = if input === nothing
            Kets(output.space; pairing=output.pairing)
        elseif output === nothing
            Bras(input.space; pairing=input.pairing)
        elseif isequal(input, output)
            Operators(input.space; pairing=input.pairing)
        else
            return nothing
        end
        return CanonicalExpr(canonical_zero(space))
    end
    any(isnothing, factors) && return 0 * expr
    return retain_joint_scope(unchecked_quantum_product(factors...), expr.algebra)
end

function prune_selected_zeros(expr::CanonicalExpr)
    method = expr.method
    (method in ((+), (*), (-), adjoint) || is_operator_function(method)) || return expr
    arguments = map(prune_selected_zeros, expr.arguments)
    rebuilt = arguments === expr.arguments ? expr :
              retain_joint_scope(quantum_rebuild(method, arguments), expr.algebra)
    if is_taylor_operator_function(rebuilt.method)
        return something(reduce_zero_operator_function(rebuilt, expr.algebra, Relations()), rebuilt)
    elseif method === (+)
        survivors = filter(!quantum_zero_syntax, arguments)
        isempty(survivors) && return selected_zero(rebuilt)
        if length(survivors) < length(arguments)
            reduced = retain_joint_scope(quantum_rebuild(+, survivors), expr.algebra)
            same_joint_endpoints(rebuilt, reduced) && full_quantum_operator_domain(rebuilt) &&
                return reduced
        end
    elseif quantum_zero_syntax(rebuilt)
        return selected_zero(rebuilt)
    end
    return rebuilt
end

function widest_zero_product(expr)
    expr.method === identity && return 0
    own = expr.method === (*) ? length(expr.arguments) : 0
    return maximum(widest_zero_product, expr.arguments; init=own)
end

function selected_zero_power(target::CanonicalExpr, order, width)
    order === nothing && return target
    order == 1 && return target
    factors = target.method === (*) ? length(target.arguments) : 1
    order <= div(width, factors) || return nothing
    return unchecked_quantum_product(ntuple(_ -> target, Int(order))...)
end

function scalar_factor_degree(value, target, limit)
    isequal(value, target) && return min(1, limit)
    if value isa CanonicalExpr
        value.method === identity && return scalar_factor_degree(only(value.arguments), target, limit)
        value.method === (-) && return scalar_factor_degree(only(value.arguments), target, limit)
        method, arguments = value.method, value.arguments
    elseif value isa Symbolics.Num && TermInterface.iscall(Symbolics.value(value))
        raw = Symbolics.value(value)
        method = TermInterface.operation(raw)
        arguments = map(Symbolics.wrap, TermInterface.arguments(raw))
    else
        return 0
    end
    if method === (^)
        exponent = Symbolics.value(last(arguments))
        return isequal(first(arguments), target) && exponent isa Integer && exponent > 0 ?
               min(exponent, limit) : 0
    elseif method === (*)
        degree = 0
        for factor in arguments
            degree += scalar_factor_degree(factor, target, limit - degree)
            degree == limit && break
        end
        return degree
    end
    return 0
end

function zero_word_matches(expr, patterns, scalars, order)
    factors = expr.arguments
    weights = filter(scalar_weight_syntax, factors)
    isempty(weights) && return false
    for target in scalars
        remaining = order
        for weight in weights
            remaining -= scalar_factor_degree(weight, target, remaining)
            remaining == 0 && return true
        end
    end
    word = filter(!scalar_weight_syntax, factors)
    for pattern in patterns
        segment = pattern.method === (*) ? pattern.arguments : (pattern,)
        any(scalar_weight_syntax, segment) && continue
        substitution_binding_match(pattern, expr.algebra) || continue
        width = length(segment)
        for start in 1:(length(word) - width + 1)
            all(i -> same_rewrite_order(word[start+i-1], segment[i]), 1:width) && return true
        end
    end
    return false
end

function collect_zero_words!(replacements, expr, patterns, scalars, order)
    expr.method === identity && return nothing
    if expr.method === (*) && zero_word_matches(expr, patterns, scalars, order)
        push!(replacements, expr => selected_zero(expr))
        return nothing
    end
    for child in expr.arguments
        collect_zero_words!(replacements, child, patterns, scalars, order)
    end
    return nothing
end

function zero_scalar_cutoff(value, targets, order)
    (order === nothing || order == 1) && any(isequal(value), targets) && return 0
    if value isa Complex{Symbolics.Num}
        re = zero_scalar_cutoff(real(value), targets, order)
        im = zero_scalar_cutoff(imag(value), targets, order)
        return isequal((re, im), (real(value), imag(value))) ? value : complex(re, im)
    end
    value isa Symbolics.Num || return value
    raw = Symbolics.value(value)
    TermInterface.iscall(raw) || return value
    method = TermInterface.operation(raw)
    arguments = map(Symbolics.wrap, TermInterface.arguments(raw))
    if order !== nothing && method === (^) && any(isequal(first(arguments)), targets)
        exponent = Symbolics.value(last(arguments))
        return exponent isa Integer && exponent >= order ? 0 : value
    end
    # A cutoff removes positive powers and keeps inverse powers intact.
    replaced = if order !== nothing && method === (/)
        (zero_scalar_cutoff(first(arguments), targets, order), last(arguments))
    else
        map(arg -> zero_scalar_cutoff(arg, targets, order), arguments)
    end
    isequal(arguments, replaced) && return value
    method in ((+), (*)) && return foldl(method, replaced)
    method in ((-), (^), (/)) && return method(replaced...)
    if method in (cos, exp, sin) && iszero(only(replaced))
        return method === sin ? 0 : 1
    end
    return Symbolics.wrap(TermInterface.maketerm(typeof(raw), method,
                                                 map(Symbolics.value, replaced),
                                                 TermInterface.metadata(raw)))
end

function collect_zero_scalars!(replacements, expr, targets, order)
    if expr.method === identity
        value = only(expr.arguments)
        value isa ScalarValue || return nothing
        replaced = zero_scalar_cutoff(value, targets, order)
        isequal(value, replaced) || push!(replacements, expr => CanonicalExpr(replaced))
    else
        foreach(child -> collect_zero_scalars!(replacements, child, targets, order), expr.arguments)
    end
    return nothing
end

function exact_zero_scalar_match(weight, target, order)
    target isa ScalarValue || return false
    order == 1 && return isequal(weight, target)
    raw = scalar_raw(weight)
    raw isa SymbolicUtils.BasicSymbolic && TermInterface.iscall(raw) &&
        TermInterface.operation(raw) === (^) || return false
    base, exponent = TermInterface.arguments(raw)
    power = scalar_raw(exponent)
    return power isa Integer && power == order && isequal(Symbolics.wrap(base), target)
end

function exact_zero_target(target)
    target isa CanonicalExpr || return target
    weight, word = quantum_term_coefficient(target)
    if isempty(word)
        return scalar_weight_syntax(target) ? weight : target
    end
    return selected_quantum_scope(quantum_rebuild(*, word), target.algebra)
end

function exact_zero_summand_match(term, targets, scope, order)
    weight, word = quantum_term_coefficient(term)
    if isempty(word)
        scalar_weight_syntax(term) || return false
        return any(target -> exact_zero_scalar_match(weight, target, order), targets)
    end
    order == 1 && return quantum_word_selection_match(weight, word, targets, scope)
    order <= length(word) || return false
    width, remainder = divrem(length(word), Int(order))
    iszero(remainder) || return false
    for index in width+1:length(word)
        same_rewrite_order(word[index], word[mod1(index, width)]) || return false
    end
    return quantum_word_selection_match(weight, view(word, 1:width), targets, scope)
end

function select_zero_summands(expr, targets, order; keep_matches)
    all(target -> target isa QuantumSelector, targets) ||
        throw(ArgumentError("summand targets must be scalar, canonical, or selection patterns"))
    patterns = map(exact_zero_target, targets)
    summands = expr.method === (+) ? expr.arguments : (expr,)
    degree = order === nothing ? 1 : order
    keep = map(summands) do term
        exact_zero_summand_match(term, patterns, expr.algebra, degree) == keep_matches
    end
    all(keep) && return expr
    any(keep) || return selected_zero(expr)

    kept = Tuple(term for (term, retain) in zip(summands, keep) if retain)
    candidate = ordered_sum(kept, nothing)
    keep_matches && return selected_quantum_scope(candidate, expr.algebra)
    if same_joint_endpoints(expr, candidate) &&
       all(full_quantum_operator_domain(term) for (term, retain) in zip(summands, keep) if !retain)
        return retain_joint_scope(candidate, expr.algebra)
    end
    # Keep typed zero branches when they are the only terms on a system
    # or when removing the branch would discard a restricted domain.
    supported = map((term, retain) -> retain ? term : selected_zero(term), summands, keep)
    return retain_joint_scope(ordered_sum(supported, expr.algebra), expr.algebra)
end

function check_zero_order(order, operation)
    order === nothing || (order isa Integer && !(order isa Bool) && order > 0) ||
        throw(ArgumentError("$operation order must be a positive integer"))
    return nothing
end

"""
    set_zero(expr::QExpr, targets...; order=nothing, exact=false)

Set exact targets or wildcard-selected subexpressions to zero. With a
positive integer `order`, remove contiguous powers of a target at or
above that degree. Commuting scalar weights do not break a run, but
an intervening different operator does. Remove zero summands or products while preserving exposed quantum
endpoints. No expansion or general simplification is performed.

With `exact=true`, remove whole top-level summands whose written operator
body matches any target, ignoring scalar prefactors on summands and literal
operator targets. Scalar targets match
only complete scalar summands. If `order=k` is also supplied, match a whole
word of exactly `k` repeats of one target or a written scalar power of degree
`k`. Use [`keep_only`](@ref) to retain the matching summands.
"""
function set_zero(expr::CanonicalExpr, targets...; order=nothing, exact::Bool=false)
    isempty(targets) && throw(ArgumentError("set_zero needs at least one target"))
    check_zero_order(order, "set_zero")
    exact && return select_zero_summands(expr, targets, order; keep_matches=false)
    replacements = Pair{CanonicalExpr,CanonicalExpr}[]
    scalar_targets = ScalarValue[]
    width = order === nothing || order == 1 ? 0 : widest_zero_product(expr)
    for target in targets
        if target isa ScalarValue
            push!(scalar_targets, target)
            if order !== nothing && order > 1
                power = selected_zero_power(CanonicalExpr(target), order, width)
                power === nothing || push!(replacements, power => selected_zero(power))
            end
        elseif target isa CanonicalExpr
            power = selected_zero_power(target, order, width)
            power === nothing || push!(replacements, power => selected_zero(power))
        elseif target isa Union{QuantumSelectionPattern,Function}
            for match in find(expr, target)
                power = selected_zero_power(match, order, width)
                power === nothing || push!(replacements, power => selected_zero(power))
            end
        else
            throw(ArgumentError("set_zero targets must be scalar, canonical, or selection patterns"))
        end
    end
    if order !== nothing && order > 1
        patterns = first.(replacements)
        collect_zero_words!(replacements, expr, patterns, scalar_targets, order)
    end
    isempty(scalar_targets) || collect_zero_scalars!(replacements, expr, scalar_targets, order)
    result = substitute_canonical(expr, replacements)
    return result === expr ? expr : prune_selected_zeros(result)
end

"""
    keep_only(expr::QExpr, targets...; order=nothing)

Retain the top-level summands whose entire written operator body matches
any target, ignoring scalar prefactors on summands and literal operator
targets. Matching summands keep their weights,
repetitions, and written order. Scalar targets match complete scalar summands.
With `order=k`, match the whole word of exactly `k` repeats of one target or
a written scalar power of degree `k`. A typed zero preserves the expression's
endpoints when no summand matches.
"""
function keep_only(expr::CanonicalExpr, targets...; order=nothing)
    isempty(targets) && throw(ArgumentError("keep_only needs at least one target"))
    check_zero_order(order, "keep_only")
    return select_zero_summands(expr, targets, order; keep_matches=true)
end
