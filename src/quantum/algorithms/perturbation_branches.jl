# The parts of a reduced value are not known to be reduced themselves.
perturbation_reim(z, reduce) = z isa Complex ? (reduce(real(z)), reduce(imag(z))) : (z, 0)

function perturbation_assume!(assumptions, kind, gap)
    any(x -> x.kind === kind && isequal(x.gap, gap), assumptions) ||
        push!(assumptions, (; kind, gap))
    return assumptions
end

# For a Hermitian doublet choose the column with the larger first component.
# The sign of a real exchange can be kept symbolic at exact resonance.
function perturbation_doublet(A, ctx, assumed)
    center = ctx.reduce((A[1,1] + A[2,2]) * (1//2))
    δ = first(perturbation_reim(ctx.reduce((A[1,1] - A[2,2]) * (1//2)), ctx.reduce))
    b = A[2,1]
    x, y = perturbation_reim(b, ctx.reduce)
    numeric = δ isa Union{Integer,Rational}
    resonant = iszero(δ) && (iszero(x) || iszero(y))
    # A proven nonzero exchange allows either pivot. With an unknown
    # exchange we need a definite sign of δ to avoid a vanishing pivot.
    if resonant || !(numeric && !iszero(δ))
        sx = ctx.classify(x)
        sy = sx === :nonzero ? :unused : ctx.classify(y)
        if sx !== :nonzero && sy !== :nonzero
            ctx.assume && !(sx === :zero && sy === :zero) || return nothing
            exchange = iszero(y) ? x : iszero(x) ? y : ctx.reduce(x^2 + y^2)
            perturbation_assume!(assumed, :exchange, exchange)
        end
    end
    if resonant
        shift = iszero(y) ? x : y
        c = ctx.root(1//2)
        v = iszero(y) ? c : im * c
    else
        radius = ctx.root(ctx.reduce(δ^2 + x^2 + y^2))
        shift = numeric && δ < 0 ? -radius : radius
        pivot = ctx.reduce(δ + shift)
        # Rounded input can cancel the pivot, which leaves no usable column.
        iszero(pivot) && return nothing
        c = ctx.root(ctx.divide(pivot, 2shift))
        v = ctx.divide(b * c, pivot)
    end
    values = Number[ctx.reduce(center + shift), ctx.reduce(center - shift)]
    return values, Number[c -conj(v); v c]
end

# Disconnected diagonal and doublet sectors can be solved exactly even in
# a larger block. Equal eigenvalues from distinct sectors are regrouped below.
function perturbation_components(A)
    seen = falses(size(A, 1))
    components = Vector{Int}[]
    for a in eachindex(seen)
        seen[a] && continue
        seen[a] = true
        group = [a]
        for i in group, j in eachindex(seen)
            (seen[j] || iszero(A[i,j])) && continue
            seen[j] = true
            push!(group, j)
        end
        push!(components, group)
    end
    return components
end

# For exact rank-one matrices orthogonalize before introducing radicals.
# This preserves the repeated zero eigenspace without rounding the gaps.
function perturbation_rank_one(A, ctx)
    n = size(A, 1)
    p = findfirst(i -> !iszero(A[i,i]), 1:n)
    p === nothing && return nothing
    all(A[i,j] * A[p,p] == A[i,p] * A[p,j] for i in 1:n, j in 1:n) || return nothing
    vectors = Vector{Number}[A[:,p]]
    for j in 1:n
        j == p && continue
        v = Number[Int(i == j) for i in 1:n]
        for u in vectors
            weight = ctx.divide(u' * v, real(u' * u))
            v = Number[v[i] - weight*u[i] for i in 1:n]
        end
        push!(vectors, v)
    end
    R = zeros(Number, n, n)
    for (j, v) in pairs(vectors)
        scale = ctx.root(ctx.divide(1, real(v' * v)))
        R[:,j] = scale .* v
    end
    return Number[ctx.reduce(sum(A[i,i] for i in 1:n)); zeros(Int, n-1)], R
end

# Only exact splittings are returned. Other sectors stay unresolved.
function perturbation_spectrum(A, ctx, assumed)
    n = size(A, 1)
    n == 1 && return (Number[A[1,1]], ones(Number, 1, 1))
    n == 2 && return perturbation_doublet(A, ctx, assumed)
    exact(x) = x isa Union{Integer,Rational}
    all(x -> exact(real(x)) && exact(imag(x)), A) || return nothing
    return perturbation_rank_one(A, ctx)
end

function perturbation_split(A, ctx)
    n = size(A, 1)
    values, rotation = zeros(Number, n), zeros(Number, n, n)
    # Assumptions count only if the whole splitting is used.
    assumed = NamedTuple[]
    function accept(groups)
        for (; kind, gap) in assumed
            perturbation_assume!(ctx.assumptions, kind, gap)
        end
        return values, rotation, groups
    end
    for sector in perturbation_components(A)
        split = perturbation_spectrum(A[sector, sector], ctx, assumed)
        split === nothing && return :unresolved_splitting
        values[sector], rotation[sector, sector] = split
        n == length(sector) == 2 && return accept([[1], [2]])
    end
    groups = Vector{Int}[]
    for i in 1:n
        joined = false
        undecided = Number[]
        for group in groups
            difference = ctx.reduce(values[i] - values[first(group)])
            status = ctx.classify(difference)
            status === :unknown && !ctx.assume && return :unresolved_splitting
            if status === :zero
                push!(group, i)
                joined = true
                break
            end
            status === :unknown && push!(undecided, difference)
        end
        joined && continue
        # A value matching a later group needs no assumption about earlier ones.
        push!(groups, [i])
        foreach(gap -> perturbation_assume!(assumed, :splitting, gap), undecided)
    end
    return accept(groups)
end

function perturbation_compose(columns, rotation, internal, ctx)
    K = keytype(first(first(columns)))
    result = Vector{OrderedDict{K,Number}}[]
    for n in 0:length(internal)-1
        degree = [OrderedDict{K,Number}() for _ in first(internal)]
        for a in eachindex(degree), j in 0:n, (b, weight) in internal[j+1][a]
            for i in axes(rotation, 1)
                factor = rotation[i,b] * weight
                iszero(factor) && continue
                for (key, element) in columns[n-j+1][i]
                    perturbation_add!(degree[a], key, factor * element, ctx.limit)
                end
            end
        end
        for column in degree
            perturbation_reduce_column!(column, ctx.reduce)
        end
        push!(result, degree)
    end
    return result
end

function perturbation_reduce_column!(column, reduce)
    for (key, value) in column
        column[key] = reduce(value)
    end
    filter!(item -> !iszero(last(item)), column)
    return column
end

# A composition of isometries can induce an overall phase. Multiply by
# a unit-norm scalar series so the overlap with the leading ket stays real.
function perturbation_phase(original, ctx)
    states = copy.(original)
    phase = Number[1]
    for n in 1:length(states)-1
        component = states[n+1]
        norm = 0
        for j in 1:n-1
            norm += conj(phase[j+1]) * phase[n-j+1]
            for (key, value) in original[n-j+1]
                perturbation_add!(component, key, phase[j+1] * value, ctx.limit)
            end
        end
        overlap = ctx.reduce(perturbation_overlap(first(states), component))
        factor = ctx.reduce((-1//2) * norm - im * imag(overlap))
        push!(phase, factor)
        if !iszero(factor)
            for (key, value) in first(states)
                perturbation_add!(component, key, factor * value, ctx.limit)
            end
        end
        # Earlier phases may have added terms even when this factor vanishes.
        all(iszero, view(phase, 2:n+1)) || perturbation_reduce_column!(component, ctx.reduce)
    end
    return states
end

function perturbation_resolve!(ctx, columns, matrices, prefix)
    count = length(first(columns))
    if count == 1
        energy_coefficients = Number[prefix; [A[1,1] for A in matrices]]
        energy_order = length(energy_coefficients) - 1
        state_order = length(matrices) - 1
        state_coefficients = perturbation_phase(only.(columns[1:state_order+1]), ctx)
        overlaps = Number[get(first(state_coefficients), key, 0) for key in ctx.keys]
        next_order = state_order < energy_order ? energy_order + 1 : nothing
        push!(ctx.branches, (; state_coefficients, energy_coefficients, overlaps,
                              state_order, energy_order, next_order))
        return
    end
    common = copy(prefix)
    for (i, A) in pairs(matrices)
        split = perturbation_split(A, ctx)
        if split isa Symbol
            push!(ctx.unresolved, (; reason=split, multiplicity=count,
                energy_coefficients=common, matrices=matrices[i:end], columns, next_order=length(common)))
            return
        end
        values, rotation, groups = split
        if length(groups) == 1
            push!(common, first(values))
            continue
        end

        # After stripping a common scalar polynomial and its power of λ,
        # reduce against the separated eigenspaces again. This includes
        # virtual paths through them in later splittings of repeated groups.
        tail = [map(ctx.reduce, rotation' * K * rotation) for K in matrices[i+1:end]]
        action(j, a) = OrderedDict{Int,Number}(b => tail[j][b,a] for b in 1:count
                                             if !iszero(tail[j][b,a]))
        for group in groups
            block = perturbation_block(group, length(tail), length(tail), a -> values[a],
                action, _ -> :nonzero, ctx.divide, ctx.reduce, ctx.limit)
            embedded = perturbation_compose(columns, rotation, block.columns, ctx)
            perturbation_resolve!(ctx, embedded, block.matrices, common)
        end
        return
    end
    push!(ctx.unresolved, (; reason=:degenerate, multiplicity=count, energy_coefficients=common,
                            columns, next_order=length(common)))
end

function perturbation_branches(block, classify, divide, reduce, limit;
                               root=x -> exact_scalar_call(sqrt, x), assume::Bool=false)
    branches, unresolved, assumptions = NamedTuple[], NamedTuple[], NamedTuple[]
    ctx = (; keys=block.keys, branches, unresolved, assumptions, classify, divide, reduce, limit,
             root, assume)
    perturbation_resolve!(ctx, block.columns, block.matrices, Number[])
    return (; branches, unresolved, assumptions)
end
