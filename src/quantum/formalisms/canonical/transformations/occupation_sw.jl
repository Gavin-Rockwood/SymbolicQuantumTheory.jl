# The explicitly requested levels seed a finite virtual stencil. Paths of
# length at most order starting at a requested level stay in that stencil.
# Coefficients and replay are operators compressed to the stencil.
function sw_occupation_selection(H0, V, occupation, order, relations, max_terms)
    occupation isa NamedTuple && Set(keys(occupation)) == Set((:basis, :levels)) ||
        throw(ArgumentError("occupation must specify (basis=family, levels=selected_levels)"))
    basis, seed = occupation.basis, occupation.levels
    basis isa BoundQuantumFamily ||
        throw(ArgumentError("occupation requires a single declared orthonormal number basis"))
    seed isa Union{Tuple,AbstractVector} ||
        throw(ArgumentError("provide explicit finite occupation levels"))
    limit = isqrt(big(max_terms))
    1 <= explicit_basis_order_size(seed) <= limit ||
        throw(ArgumentError("the occupation selection exceeds max_terms matrix entries or is empty"))
    all(level -> level isa Integer && !(level isa Bool) && level >= 0, seed) ||
        throw(ArgumentError("occupation levels must be nonnegative integers"))
    allunique(seed) || throw(ArgumentError("requested occupation levels must be distinct"))

    family = finite_basis_family(matrix_family(basis))
    requested_levels = Tuple(seed)
    levels = Integer[requested_levels...]
    seen = Set(levels)
    energies = Dict{Integer,Number}()
    actions = Dict{Integer,Dict{Integer,Number}}()
    boundary = (family_boundary(family),)
    check_operator_matrix_endpoints(H0, boundary, boundary)
    check_operator_matrix_endpoints(V, boundary, boundary)
    H0dag = transition_adjoints(lazy_quantum_adjoint(H0))
    Vdag = transition_adjoints(lazy_quantum_adjoint(V))
    start = 1
    for depth in 0:order
        stop = length(levels)
        start > stop && break
        for at in start:stop
            n = levels[at]
            state = basis(n)
            energy = sw_occupation_action(H0, state, family, n, relations, max_terms)
            all(==(n), keys(energy)) ||
                throw(ArgumentError("H0 must be diagonal at occupation $n before projection"))
            sw_check_occupation_adjoint(energy, H0, H0dag, state, family, n, relations, max_terms)
            energies[n] = get(energy, n, 0)
            outgoing = sw_occupation_action(V, state, family, n, relations, max_terms)
            sw_check_occupation_adjoint(outgoing, V, Vdag, state, family, n, relations, max_terms)
            actions[n] = outgoing
            depth == order && continue
            for target in sort!(collect(keys(outgoing)))
                target in seen && continue
                length(levels) < limit ||
                    throw(ArgumentError("the virtual occupation stencil exceeds max_terms while extending level $n at depth $depth"))
                push!(levels, target)
                push!(seen, target)
            end
        end
        start = stop + 1
    end

    selection = prepare_matrix_states(basis, levels)
    return (; selection..., levels=Tuple(levels), requested_levels, energies, actions)
end

function sw_occupation_action(A, state, family, n, relations, max_terms)
    value = simplify(A * state, relations; max_steps=max_terms)
    transition_term_count(value, max_terms, 0)
    entries = Dict{Integer,Number}()
    for term in expanded_quantum_terms(value, false, relations)
        word = CanonicalExpr[]
        weight = basis_reduce(transition_weight!(word, term, 1))
        iszero(weight) && continue
        length(word) == 1 && only(word).method === identity ||
            throw(ArgumentError("unresolved operator action at occupation $n: $term"))
        leaf = only(only(word).arguments)
        leaf isa CanonicalLeaf || throw(ArgumentError("expected a number-basis ket at occupation $n"))
        leaf.method === zero && continue
        leaf.method === identity && length(leaf.arguments) == 1 ||
            throw(ArgumentError("expected a declared number-basis ket at occupation $n"))
        label = only(leaf.arguments)
        label isa BasisKetLabel ||
            throw(ArgumentError("expected a declared number-basis ket at occupation $n"))
        indices = basis_indices(label)
        if length(indices) != 1 || !(only(indices) isa Integer) ||
           only(indices) < 0 || !basis_ket_matches(family, leaf, only(word), indices)
            throw(ArgumentError("operator action at occupation $n leaves the selected number family"))
        end
        target = only(indices)
        entries[target] = basis_reduce(get(entries, target, 0) + weight)
    end
    filter!(entry -> !iszero(last(entry)), entries)
    return entries
end

function sw_check_occupation_adjoint(action, A, Adag, state, family, n, relations, max_terms)
    same_rewrite_order(A, Adag) && return nothing
    dual = sw_occupation_action(Adag, state, family, n, relations, max_terms)
    isequal(action, dual) && return nothing
    targets = union(keys(action), keys(dual))
    all(target -> iszero(basis_reduce(get(action, target, 0) - get(dual, target, 0))), targets) &&
        return nothing
    throw(ArgumentError("operator and adjoint actions disagree at occupation $n"))
end

function sw_occupation_coefficients(selection)
    levels = selection.levels
    H = [i == j ? selection.energies[i] : 0 for i in levels, j in levels]
    M = [get(selection.actions[j], i, 0) for i in levels, j in levels]
    return H, M
end

function sw_occupation_generator(R, energies, blocks, selection, relations, degree)
    S = Matrix{Number}(undef, size(R)...)
    fill!(S, 0)
    for source in axes(R, 2), target in first(axes(R, 1)):source-1
        isequal(blocks[source], blocks[target]) && continue
        coupling = basis_reduce(R[target, source])
        iszero(coupling) && continue

        # The conjugate transition has the opposite gap. Fill both entries
        # only after establishing that this source-to-target gap is safe.
        from, to = selection.levels[source], selection.levels[target]
        gap = transition_scalar(energies[target] - energies[source], relations)
        iszero(gap) &&
            throw(ArgumentError("resonant occupation transition $from → $to at SW degree $degree"))
        is_concrete_scalar(gap) && !isfinite(gap) &&
            throw(ArgumentError("nonfinite gap for occupation transition $from → $to at SW degree $degree"))

        quotient = guarded_divide(coupling, gap, relations)
        if quotient isa ScalarQuotient &&
           condition_status(Assumption(-gap, Nonzero()), relations) === Established
            quotient = guarded_divide(-coupling, -gap, relations)
        end
        quotient isa ScalarQuotient &&
            throw(ArgumentError("unresolved gap $gap for occupation transition $from → $to at SW degree $degree. Supply a Nonzero assumption or retain the two levels in one block"))
        value = gap isa Union{Integer,Rational} ? coupling * inv(gap // 1) : quotient
        S[target, source] = basis_reduce(value)
        S[source, target] = -conj(S[target, source])
    end
    return S
end

function sw_occupation_backend(H, selection, blocks, relations, max_terms)
    energies = [H[i, i] for i in axes(H, 1)]
    base = sw_finite_backend(H, selection, blocks, relations, max_terms)
    solve(R, degree) = sw_occupation_generator(R, energies, blocks, selection, relations, degree)
    return merge(base, (; solve))
end
