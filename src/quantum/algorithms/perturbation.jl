using OrderedCollections: OrderedDict

function perturbation end

# The action adapter can stop at the first unsupported degree without
# discarding the lower-order embedding and effective Hamiltonian.
struct PerturbationStop <: Exception
    details::NamedTuple
end
PerturbationStop(; details...) = PerturbationStop((; details...))

function perturbation_add!(column, target, value, limit)
    iszero(value) && return
    column[target] = get(column, target, 0) + value
    length(column) <= limit ||
        throw(PerturbationStop(; reason=:max_terms, target, limit))
end

function perturbation_overlap(left, right)
    value = 0
    for (key, weight) in left
        haskey(right, key) && (value += conj(weight) * right[key])
    end
    return value
end

# Sparse columns describe the embedding D. Only the retained Hamiltonian
# K is dense. Index n+1 in either list is the coefficient of degree n.
# Unknown gaps are either returned for reporting or assumed nonzero.
function perturbation_degree(keys::Vector{K}, columns, matrices, ctx) where K
    n = length(columns)
    residual = [OrderedDict{K,Number}() for _ in keys]
    correction = [OrderedDict{K,Number}() for _ in keys]
    effective = zeros(Number, length(keys), length(keys))
    E = first(matrices)
    for a in eachindex(keys)
        for j in 1:min(n, ctx.degrees), (state, weight) in columns[n-j+1][a]
            for (target, element) in ctx.action(j, state)
                perturbation_add!(residual[a], target, element * weight, ctx.limit)
            end
        end
        for b in eachindex(keys)
            norm = 0
            for j in 1:n-1
                ket = columns[n-j+1][a]
                norm += perturbation_overlap(columns[j+1][b], ket)
                weight = matrices[j+1][b, a]
                iszero(weight) && continue
                for (state, element) in columns[n-j+1][b]
                    perturbation_add!(residual[a], state, -element * weight, ctx.limit)
                end
            end
            c = ctx.reduce((-1//2) * norm)
            perturbation_add!(correction[a], keys[b], c, ctx.limit)
        end
        for b in eachindex(keys)
            c = get(correction[a], keys[b], 0)
            # The [E,C] term enforces Hermiticity for unequal retained energies.
            effective[b, a] = ctx.reduce(pop!(residual[a], keys[b], 0) + (E[b,b]-E[a,a]) * c)
        end
    end

    # Classify only surviving paths. Collect resonances across all columns
    # before dividing, since another column can bring a target into the block.
    partners = K[]
    external = NamedTuple[]
    unknown, assumed = NamedTuple[], NamedTuple[]
    for a in eachindex(keys), (target, raw) in residual[a]
        value = ctx.reduce(raw)
        iszero(value) && continue
        seed = keys[a]
        gap, status = get!(ctx.gaps, (seed, target)) do
            difference = ctx.reduce(E[a,a] - ctx.energy(target))
            found = ctx.classify(difference)
            found === :unknown && ctx.assume &&
                push!(assumed, (; kind=:gap, gap=difference, seed, target, degree=n))
            (difference, found)
        end
        if status === :zero
            target in partners || push!(partners, target)
        else
            status === :unknown && !ctx.assume &&
                push!(unknown, (; reason=:unknown_gap, seed, target, gap))
            push!(external, (; a, target, value, gap))
        end
    end
    # A correction with any undecided path missing must not be used.
    if isempty(partners) && isempty(unknown)
        for (; a, target, value, gap) in external
            perturbation_add!(correction[a], target, ctx.divide(value, gap), ctx.limit)
        end
    end
    return correction, effective, partners, unknown, assumed
end

function perturbation_block(seeds::Vector{K}, order, degrees, energy, action,
                            classify, divide, reduce, limit; assume::Bool=false) where K
    isempty(seeds) && throw(ArgumentError("the retained block needs at least one ket"))
    allunique(seeds) || throw(ArgumentError("duplicate perturbation seeds"))
    length(seeds) <= isqrt(limit) || throw(ArgumentError("retained matrix exceeds max_terms"))
    levels = Dict{K,Number}()
    actions = Dict{Tuple{Int,K},OrderedDict{K,Number}}()
    cached_energy(key) = get!(levels, key) do
        length(levels) < limit || throw(PerturbationStop(; reason=:max_terms, target=key, limit))
        energy(key)
    end
    cached_action(j, key) = get!(() -> action(j, key), actions, (j, key))
    shared = (; degrees, classify, divide, reduce, limit, assume,
               energy=cached_energy, action=cached_action)
    keys = copy(seeds)
    while true
        columns = [[OrderedDict{K,Number}(key => 1) for key in keys]]
        E = zeros(Number, length(keys), length(keys))
        for (a, key) in pairs(keys)
            E[a,a] = try
                cached_energy(key)
            catch err
                err isa PerturbationStop || rethrow()
                throw(ArgumentError("unknown unperturbed energy for $key: $(err.details)"))
            end
        end
        matrices = [E]
        conditions, assumptions = NamedTuple[], NamedTuple[]
        # Partners change which targets are external, so each attempt starts afresh.
        ctx = (; shared..., gaps=Dict{Tuple{K,K},Tuple{Any,Symbol}}())
        restart = false
        for degree in 1:order
            try
                correction, effective, partners, unknown, assumed =
                    perturbation_degree(keys, columns, matrices, ctx)
                if !isempty(partners)
                    length(keys) + length(partners) <= isqrt(limit) ||
                        throw(PerturbationStop(; reason=:max_terms, partners, limit))
                    append!(keys, partners)
                    restart = true
                    break
                end
                if !isempty(unknown)
                    append!(conditions, [(; issue..., degree) for issue in unknown])
                    break
                end
                push!(columns, correction)
                push!(matrices, effective)
                append!(assumptions, assumed)
            catch err
                err isa PerturbationStop || rethrow()
                push!(conditions, (; err.details..., degree))
                break
            end
        end
        restart && continue
        discovery = isempty(conditions) ? :searched : :incomplete
        return (; keys, columns, matrices, conditions, discovery, block_order=length(matrices)-1,
                  assumptions)
    end
end

include("perturbation_branches.jl")
