const PerturbationColumn = OrderedDict{CanonicalExpr,Number}

function perturbation_parts(state)
    parts = state.method === (*) ? state.arguments : (state,)
    all(parts) do part
        part.method === identity && only(part.arguments) isa CanonicalLeaf &&
            canonical_role(only(part.arguments)) isa KetRole && !quantum_zero_syntax(part)
    end || throw(ArgumentError("expected a basis ket or product of independent kets, got $state"))
    return parts
end

function perturbation_key(state, ctx)
    state isa CanonicalExpr || throw(ArgumentError("expected a ket, got $state"))
    parts = perturbation_parts(state)
    same_joint_boundaries(quantum_endpoint_data(state).outputs, ctx.boundaries) ||
        throw(DimensionMismatch("state $state has incompatible systems or pairings"))
    length(parts) == length(ctx.systems) ||
        throw(DimensionMismatch("state $state has different systems from the retained states"))
    ordered = map(ctx.systems) do system
        index = findfirst(q -> isequal(only(canonical_expression_systems(q)), system), parts)
        index === nothing && throw(DimensionMismatch("state $state has no factor on $system"))
        part = parts[index]
        algebra = quantum_algebra_for(ctx.scope, system)
        merge_quantum_algebra(part.algebra, ctx.scope)
        return CanonicalExpr(identity, part.arguments, algebra)
    end
    return quantum_rebuild(*, ordered)
end

# Compare each new state with the previous ones before using Euclidean
# coordinates. An undecided Kronecker delta is not evidence of orthogonality.
function perturbation_check_overlap(left, right, ctx)
    expected = Int(isequal(left, right))
    declared = left in ctx.orthonormal && right in ctx.orthonormal
    known, overlap = true, 1
    for (a, b) in zip(perturbation_parts(left), perturbation_parts(right))
        x, y = canonical_label(only(a.arguments)), canonical_label(only(b.arguments))
        family = x isa BasisKetLabel ? declared_label_family(a.algebra, x) : nothing
        value = if family isa DeclaredBasisFamily && family.orthonormal &&
                   y isa BasisKetLabel && isequal(basis_reference(x), basis_reference(y))
            role = canonical_role(only(a.arguments))
            scoped = scoped_contraction_overlap(a, b, role, ctx.relations)
            scoped === nothing ?
                related_quantum_scalar(declared_basis_labels_overlap(family, basis_indices(x), basis_indices(y)),
                                       ctx.relations) : scoped
        else
            simplify(a' * b, ctx.relations)
        end
        if value isa Number
            overlap *= value
            iszero(overlap) && iszero(expected) && return
        else
            known = false
        end
    end
    if known
        perturbation_iszero(ctx.scalars, overlap - expected) ||
            throw(ArgumentError("inconsistent overlap of $left and $right"))
    elseif !declared
        throw(ArgumentError("unresolved norm or overlap between $left and $right. Supply orthonormal kets"))
    end
end

# Distinct literal kets of the same orthonormal families are orthogonal by declaration.
# Their family references name the group; `nothing` collects every other state.
function perturbation_group(state, ctx)
    isempty(ctx.relations.equations) || return nothing
    references = map(perturbation_parts(state)) do part
        label = canonical_label(only(part.arguments))
        label isa BasisKetLabel &&
            all(index -> index isa Union{Integer,Rational}, basis_indices(label)) || return nothing
        family = declared_label_family(part.algebra, label)
        family isa DeclaredBasisFamily && family.orthonormal &&
            !(family isa DeclaredBasisFamily{OccupationCheck}) || return nothing
        return basis_reference(label)
    end
    return any(isnothing, references) ? nothing : Tuple(references)
end

function perturbation_register!(state, ctx)
    state in ctx.known && return
    perturbation_check_overlap(state, state, ctx)
    group = perturbation_group(state, ctx)
    for (other, members) in ctx.groups
        group !== nothing && isequal(group, other) && continue
        for previous in members
            perturbation_check_overlap(previous, state, ctx)
        end
    end
    push!(get!(() -> CanonicalExpr[], ctx.groups, group), state)
    push!(ctx.known, state)
end

# A word acts in written order on each system. Bind its local algebra
# explicitly, even when a composite declaration supplied the only scope.
function perturbation_words(A, ctx)
    expansion_term_count(A, ctx.limit)
    return map(expanded_quantum_terms(A, false, ctx.relations)) do term
        factors = CanonicalExpr[]
        coefficient = perturbation_scalar(ctx.scalars, transition_weight!(factors, term, 1))
        all(f -> length(canonical_expression_systems(f)) == 1, factors) ||
            throw(ArgumentError("unresolved operator word in perturbation: $term"))
        words = contraction_words!([CanonicalExpr[] for _ in ctx.systems], factors, ctx.systems)
        local_ops = map(eachindex(words)) do i
            isempty(words[i]) && return nothing
            op = quantum_rebuild(*, words[i])
            return CanonicalExpr(op.method, op.arguments, quantum_algebra_for(ctx.scope, ctx.systems[i]))
        end
        return coefficient, local_ops
    end
end

function perturbation_entries(value, ctx)
    value isa Number && perturbation_iszero(ctx.scalars, value) && return PerturbationColumn()
    value isa CanonicalExpr || throw(ArgumentError("operator action must return a ket"))
    expansion_term_count(value, ctx.limit)
    column = PerturbationColumn()
    for term in expanded_quantum_terms(value, false, ctx.relations)
        quantum_zero_syntax(term) && continue
        word = CanonicalExpr[]
        weight = perturbation_scalar(ctx.scalars, transition_weight!(word, term, 1))
        iszero(weight) && continue
        length(word) == 1 && only(word).method === identity || return nothing
        target = only(word)
        leaf = only(target.arguments)
        leaf isa CanonicalLeaf && canonical_role(leaf) isa KetRole || return nothing
        target = CanonicalExpr(identity, target.arguments, quantum_algebra_for(ctx.scope, canonical_role(leaf).system))
        perturbation_add!(column, target, weight, ctx.limit)
    end
    return column
end

function perturbation_same_column(left, right, ctx)
    return all(union(keys(left), keys(right))) do target
        perturbation_iszero(ctx.scalars, get(left, target, 0) - get(right, target, 0))
    end
end

function perturbation_declared_action(word, ket, ctx)
    result = nothing
    for rule in contraction_basis_rules(ctx.scope, only(canonical_expression_systems(ket)))
        rule isa BasisActionRule && rule.operator !== nothing || continue
        labels = match_basis_action(rule, word)
        labels === nothing && continue
        # A float eigenvalue can vanish from the product with its ket, so check it first.
        cache = new_basis_cache()
        perturbation_require_exact_input(ctx.scalars,
            basis_action_value(rule, labels, cache, ctx.relations), "actions")
        value = basis_action_result(rule, labels, ket, cache, ctx.relations)
        value === nothing && continue
        perturbation_require_exact_input(ctx.scalars, value, "actions")
        column = perturbation_entries(value, ctx)
        column === nothing && continue
        result === nothing || perturbation_same_column(column, result, ctx) ||
            throw(ArgumentError("inconsistent basis actions for $word"))
        result = column
    end
    return result
end

function perturbation_local_action(op, ket, ctx)
    return get!(ctx.cache, (op, ket)) do
        word = op * ket
        declared = get(ctx.actions, word, nothing)
        actual = perturbation_declared_action(word, ket, ctx)
        if actual === nothing && op.method === adjoint
            declared === nothing && throw(PerturbationStop(; reason=:missing_action, operator=op, ket))
            return declared
        elseif actual === nothing && (op.method !== (*) ||
                any(f -> first(quantum_coverage_operand(f)) === :ket, op.arguments))
            value = simplify(word, ctx.relations)
            perturbation_require_exact_input(ctx.scalars, value, "actions")
            actual = perturbation_entries(value, ctx)
        end
        if declared !== nothing
            actual === nothing || perturbation_same_column(declared, actual, ctx) ||
                throw(ArgumentError("conflicting action declarations for $word"))
            return declared
        end
        actual !== nothing && return actual
        # A scoped rule may act on a proper suffix of a longer product.
        if op.method === (*)
            column = PerturbationColumn(ket => 1)
            for factor in reverse(op.arguments)
                factor = CanonicalExpr(factor.method, factor.arguments, ket.algebra)
                updated = PerturbationColumn()
                for (source, weight) in column
                    for (target, amplitude) in perturbation_local_action(factor, source, ctx)
                        perturbation_add!(updated, target, weight * amplitude, ctx.limit)
                    end
                end
                column = updated
            end
            return column
        end
        throw(PerturbationStop(; reason=:missing_action, operator=op, ket))
    end
end

function perturbation_column(terms, state, ctx)
    column = PerturbationColumn()
    parts = perturbation_parts(state)
    for (weight, ops) in terms
        iszero(weight) && continue
        factors = map(eachindex(parts)) do i
            ops[i] === nothing && return (parts[i] => 1,)
            return perturbation_local_action(ops[i], parts[i], ctx)
        end
        prod(x -> big(length(x)), factors) <= ctx.limit ||
            throw(PerturbationStop(; reason=:max_terms, target=state, limit=ctx.limit))
        for branch in Iterators.product(factors...)
            coefficient = foldl((a, b) -> a * last(b), branch; init=weight)
            perturbation_add!(column, quantum_rebuild(*, map(first, branch)), coefficient, ctx.limit)
        end
    end
    for (target, weight) in column
        column[target] = perturbation_scalar(ctx.scalars, weight)
    end
    filter!(item -> !iszero(last(item)), column)
    return column
end

function perturbation_operator(A, name, ctx)
    check_operator_matrix_endpoints(A, ctx.boundaries, ctx.boundaries)
    merge_quantum_algebra(ctx.scope, A.algebra)
    contains_operator_function(A) &&
        throw(ArgumentError("expand operator functions and resolve symbolic powers in $name first"))
    direct = perturbation_words(A, ctx)
    dual = name === nothing ? nothing : perturbation_words(transition_adjoint(A), ctx)
    seen = Dict{CanonicalExpr,PerturbationColumn}()
    # For each target, the applied states whose columns reach it.
    reached = Dict{CanonicalExpr,Vector{CanonicalExpr}}()
    function apply(state)
        haskey(seen, state) && return seen[state]
        column = perturbation_column(direct, state, ctx)
        name === nothing && return column
        reverse = try
            perturbation_column(dual, state, ctx)
        catch err
            # Scoped actions can specify all matrix elements without a
            # separate law for the adjoint. Compare each reached pair below.
            err isa PerturbationStop && err.details.reason === :missing_action &&
                !isempty(ctx.actions) || rethrow()
            column
        end
        diagonal = get(column, state, 0)
        perturbation_iszero(ctx.scalars, diagonal - conj(diagonal)) &&
            perturbation_same_column(column, reverse, ctx) ||
            throw(ArgumentError("$name must be Hermitian at $state"))
        # Every other earlier state has a zero matrix element in both directions.
        sources = get(reached, state, CanonicalExpr[])
        targets = Iterators.filter(target -> haskey(seen, target), keys(column))
        for other in union(sources, targets)
            perturbation_iszero(ctx.scalars, get(seen[other], state, 0) - conj(get(column, other, 0))) ||
                throw(ArgumentError("$name has inconsistent Hermitian actions at $state and $other"))
        end
        seen[state] = column
        for target in keys(column)
            push!(get!(() -> CanonicalExpr[], reached, target), state)
        end
        return column
    end
    return (; apply, seen)
end
