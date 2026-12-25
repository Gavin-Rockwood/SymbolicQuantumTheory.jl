const CanonicalSubstitutionValue = Union{CanonicalExpr,ScalarValue}

function substitution_scope(scope, systems)
    result = nothing
    isempty(systems) && return result
    for binding in quantum_bindings(scope)
        (binding.space === nothing || any(isequal(binding.space), systems)) || continue
        result = merge_quantum_algebra(result, binding)
    end
    return result
end

function substitution_role(expr)
    paths = filter(is_exposed_path, local_quantum_paths(expr))
    isempty(paths) && return :scalar
    all(path -> path.input === nothing, paths) && return :ket
    all(path -> path.output === nothing, paths) && return :bra
    all(path -> path.input !== nothing && isequal(path.input, path.output), paths) && return :operator
    return :map
end

function check_substitution_role(before, after)
    source, target = substitution_role(before), substitution_role(after)
    source === target || throw(DimensionMismatch("substitution changes the quantum role from $source to $target"))
    return nothing
end

function substitution_binding_match(pattern, scope)
    scope === nothing && return true
    pattern_scope = substitution_scope(pattern.algebra, canonical_expression_systems(pattern))
    return all(quantum_bindings(pattern_scope)) do binding
        any(local_binding -> same_quantum_binding(local_binding, binding), quantum_bindings(scope))
    end
end

function substitution_segment(arguments, start, method, patterns, scope)
    for (pattern, replacement) in patterns
        width = length(pattern.arguments)
        stop = start + width - 1
        stop <= length(arguments) || continue
        all(i -> same_rewrite_order(arguments[start + i - 1], pattern.arguments[i]), 1:width) ||
            continue
        substitution_binding_match(pattern, scope) || continue
        matched = CanonicalExpr(method, arguments[start:stop])
        check_substitution_role(matched, replacement)
        return replacement, width
    end
    return nothing, 0
end

function substitution_children(expr, pairs, scalars, inherited, segments)
    method = expr.method
    patterns = method === (+) ? segments.sums : method === (*) ? segments.products : ()
    if isempty(patterns)
        return map(expr.arguments) do value
            substitute_canonical_tree(value, pairs, scalars, inherited, segments)
        end
    end
    children = Tuple{Any,Bool}[]
    start = 1
    while start <= length(expr.arguments)
        replacement, width = substitution_segment(expr.arguments, start, method, patterns, inherited)
        if width == 0
            push!(children, substitute_canonical_tree(expr.arguments[start], pairs, scalars, inherited, segments))
            start += 1
        else
            push!(children, (replacement, true))
            start += width
        end
    end
    return Tuple(children)
end

# The vacuum coefficient of a lowering path can vanish before a shifted
# label (n-1 or n-2) becomes invalid. Only short-circuit products of literal
# weights and declared kets, never a pending operator action.
function substituted_zero_ket(expr, scalars, scope)
    states = CanonicalExpr[]
    for factor in expr.arguments
        factor.method === identity || return nothing
        leaf = only(factor.arguments)
        leaf isa Number && continue
        leaf isa CanonicalAtom && canonical_role(leaf) isa KetRole &&
            canonical_label(leaf) isa BasisKetLabel && isempty(leaf.conditions) || return nothing
        push!(states, factor)
    end
    any(states) do state
        labels = basis_indices(canonical_label(only(state.arguments)))
        !isequal(substitute_sum_scalars(labels, scalars), labels)
    end || return nothing
    vanished = false
    for factor in expr.arguments
        leaf = only(factor.arguments)
        leaf isa Number || continue
        value = substitute_sum_scalars(leaf, scalars)
        is_concrete_scalar(value) && !isfinite(value) && return nothing
        vanished |= !isequal(value, leaf) && iszero(basis_reduce(value))
    end
    vanished || return nothing
    zeros = map(q -> CanonicalExpr(canonical_zero(only(q.arguments).space)), states)
    return retain_joint_scope(quantum_rebuild(*, zeros), scope)
end

function substitute_bound_expression(expr, pairs, scalars, scope, segments)
    data = only(expr.arguments)
    domain = isempty(scalars) ? data.domain : substitute_sum_domain(data.domain, scalars)
    body, index = freshen_bound_index(data.body, data.index, data.name, map(last, pairs))
    if haskey(scalars, data.index)
        scalars = Dict(key => value for (key, value) in scalars if !isequal(key, data.index))
        pairs = filter(pair -> !isequal(first(pair), CanonicalExpr(data.index)), pairs)
    end
    replaced, changed = substitute_canonical_tree(body, pairs, scalars, scope, segments)
    if !changed && domain === data.domain && isequal(index, data.index)
        return expr, false
    end
    if expr.method === prod && !same_joint_endpoints(data.body, replaced)
        throw(DimensionMismatch("substitution changes a held product's support"))
    end
    updated = BoundExpression(replaced, index, data.name, domain, data.reversed, data.source_index)
    return bound_expression(expr.method, updated), true
end

function substitute_canonical_tree(expr::CanonicalExpr, pairs, scalars, inherited, segments)
    inherited = merge_quantum_algebra(inherited, expr.algebra)
    scope = substitution_scope(inherited, canonical_expression_systems(expr))
    for (pattern, replacement) in pairs
        same_rewrite_order(expr, pattern) && substitution_binding_match(pattern, scope) || continue
        check_substitution_role(expr, replacement)
        return replacement, replacement !== expr || scope !== expr.algebra
    end

    method = expr.method
    if is_held_binding(method)
        return substitute_bound_expression(expr, pairs, scalars, scope, segments)
    end
    if method === identity
        atom = only(expr.arguments)
        replaced = isempty(scalars) ? atom : substitute_sum_scalars(atom, scalars; scope)
        replaced === atom && scope === expr.algebra && return expr, false
        replaced isa CanonicalExpr && return retain_joint_scope(replaced, scope), true
        return CanonicalExpr(identity, (replaced,), scope), replaced !== atom
    end

    if method === (*) && !isempty(scalars) && length(scalars) == length(pairs)
        zero_ket = substituted_zero_ket(expr, scalars, scope)
        zero_ket === nothing || return zero_ket, true
    end

    children = substitution_children(expr, pairs, scalars, inherited, segments)
    arguments = map(first, children)
    changed = any(last, children)
    changed || return CanonicalExpr(method, arguments, scope), false
    # Validate the full product after every operand has been substituted.
    method === (*) && validate_quantum_product(arguments...)
    result = method === adjoint ? lazy_quantum_adjoint(only(arguments)) : quantum_rebuild(method, arguments)
    return result, true
end

function substitute_canonical_tree(value, pairs, scalars, inherited, segments)
    result = isempty(scalars) ? value : substitute_sum_scalars(value, scalars; scope=inherited)
    return result, result !== value
end

# Symbolics represents a complex variable as real/imag projections of
# one symbolic atom. Match those projections in compound coefficients.
function complex_substitution_atom(value::Complex{Symbolics.Num})
    re, imaginary = Symbolics.value(real(value)), Symbolics.value(imag(value))
    SymbolicUtils.iscall(re) && SymbolicUtils.iscall(imaginary) || return nothing
    SymbolicUtils.operation(re) === real && SymbolicUtils.operation(imaginary) === imag || return nothing
    real_args, imag_args = SymbolicUtils.arguments(re), SymbolicUtils.arguments(imaginary)
    length(real_args) == length(imag_args) == 1 || return nothing
    atom = only(real_args)
    SymbolicUtils.issym(atom) && isequal(atom, only(imag_args)) || return nothing
    return atom
end

function substitute_canonical(expr, replacements)
    pairs = Pair{CanonicalExpr,CanonicalExpr}[]
    scalars = Dict{Symbolics.Num,Number}()
    for (from, to) in replacements
        from isa CanonicalSubstitutionValue && to isa CanonicalSubstitutionValue ||
            throw(ArgumentError("quantum substitutions require canonical expressions or scalar values"))
        if from isa Symbolics.Num
            to isa Number || throw(ArgumentError("symbolic scalar substitutions require a scalar number"))
            scalars[from] = to
        elseif from isa Complex{Symbolics.Num}
            if complex_substitution_atom(from) !== nothing
                to isa Number || throw(ArgumentError("symbolic scalar substitutions require a scalar number"))
                scalars[real(from)] = real(to)
                scalars[imag(from)] = imag(to)
            end
        end
        push!(pairs, as_quantum_expression(from) => as_quantum_expression(to))
    end
    isempty(pairs) && return expr
    has_segment(pair) = first(pair).method in ((+), (*)) && length(first(pair).arguments) > 1
    ordered_segments(method) = sort!(filter(pair -> first(pair).method === method && has_segment(pair),
                                             pairs); by=pair -> length(first(pair).arguments), rev=true)
    segments = any(has_segment, pairs) ? (sums=ordered_segments(+), products=ordered_segments(*)) :
                                       (sums=(), products=())
    result, changed = substitute_canonical_tree(expr, pairs, scalars, nothing, segments)
    changed || return expr
    check_substitution_role(expr, result)
    return result
end

"""
    substitute(expr::QExpr, from => to)
    substitute(expr::QExpr, replacements::AbstractDict)

Replace all matching subexpressions and symbolic scalars. Dictionary
replacements are simultaneous. Matching preserves written operand order.
In a flattened sum or product, it replaces the longest matching contiguous
segment at each leftmost position without revisiting the inserted expression.
Inserted expressions keep their own algebra bindings. A replacement
may use a different system if its role and the resulting expression's
connections remain compatible.
"""
substitute(expr::CanonicalExpr, replacement::Pair) =
    substitute_canonical(expr, (replacement,))
substitute(expr::CanonicalExpr, replacements::AbstractDict) =
    substitute_canonical(expr, replacements)
