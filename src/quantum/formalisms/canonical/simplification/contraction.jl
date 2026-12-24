const PositionedContractionFactor = Tuple{Int,CanonicalExpr}

struct ContractionSystems
    spaces::Vector{AbstractSpace}
    data::Vector{Union{Nothing,Tuple{Symbol,Tuple}}}
end

ContractionSystems() = ContractionSystems(AbstractSpace[], Union{Nothing,Tuple{Symbol,Tuple}}[])

function contraction_system_index!(systems, system)
    for (index, space) in pairs(systems.spaces)
        system === space && return index
    end
    for (index, space) in pairs(systems.spaces)
        isequal(system, space) && return index
    end
    push!(systems.spaces, system)
    push!(systems.data, nothing)
    return length(systems.spaces)
end

struct ContractionWorkspace
    positions::Vector{Int}
    parents::Vector{Int}
    factor_slots::Vector{Int}
    component_slots::Vector{Int}
    groups::Vector{Vector{Int}}
    factors::Vector{CanonicalExpr}
    source::Vector{PositionedContractionFactor}
    word::Vector{CanonicalExpr}
    result::Vector{PositionedContractionFactor}
end

ContractionWorkspace() = ContractionWorkspace(Int[], Int[], Int[], Int[], Vector{Int}[],
                                                CanonicalExpr[], PositionedContractionFactor[],
                                                CanonicalExpr[], PositionedContractionFactor[])

function contraction_workspace(cache, depth)
    while length(cache.workspaces) < depth
        push!(cache.workspaces, ContractionWorkspace())
    end
    return cache.workspaces[depth]
end

# Group indivisible factors by shared systems. Unioning the positions retains
# the written order, including interleaved local words.
function contraction_component_position!(positions, slot, index)
    while length(positions) < slot
        push!(positions, 0)
    end
    previous = positions[slot]
    if previous == 0
        positions[slot] = index
        return index
    end
    return previous
end

function contraction_components!(workspace, factors, systems)
    (; positions, groups, factor_slots, component_slots) = workspace
    parent = workspace.parents
    resize!(parent, length(factors))
    resize!(factor_slots, length(factors))
    resize!(component_slots, length(factors))
    fill!(component_slots, 0)
    fill!(positions, 0)
    for index in eachindex(parent)
        parent[index] = index
    end
    while length(groups) < length(factors)
        push!(groups, Int[])
    end
    foreach(empty!, groups)
    for (index, factor) in pairs(factors)
        support = canonical_expression_systems(factor)
        if length(support) == 1
            slot = contraction_system_index!(systems, only(support))
            factor_slots[index] = slot
            parent[index] = contraction_component_position!(positions, slot, index)
            continue
        end
        factor_slots[index] = isempty(support) ? 0 : -1
        for system in support
            slot = contraction_system_index!(systems, system)
            previous = contraction_component_position!(positions, slot, index)
            left, right = previous, index
            while parent[left] != left
                left = parent[left]
            end
            while parent[right] != right
                right = parent[right]
            end
            left == right || (parent[max(left, right)] = min(left, right))
        end
    end
    for index in eachindex(factors)
        root = index
        while parent[root] != root
            root = parent[root]
        end
        push!(groups[root], index)
        slot = factor_slots[index]
        if component_slots[root] == 0 || slot < 0
            component_slots[root] = slot
        end
    end
    return groups
end

# Flatten only the linear word syntax. A sum retains all of its support until
# one of its alternatives is selected by the component that needs it.
function contraction_factors!(factors, expr, transposed, cache, relations)
    if expr.method === (*)
        arguments = transposed ? Iterators.reverse(expr.arguments) : expr.arguments
        weight = 1
        for argument in arguments
            scale = contraction_factors!(factors, argument, transposed, cache, relations)
            scale === nothing && return nothing
            weight = contraction_product(weight, scale)
            weight === nothing && return nothing
        end
        return weight
    elseif expr.method === (-)
        scale = contraction_factors!(factors, only(expr.arguments), transposed, cache, relations)
        return scale === nothing ? nothing : basis_coordinate(-basis_widen(scale))
    elseif expr.method === adjoint && !transposed
        return contraction_factors!(factors, only(expr.arguments), true, cache, relations)
    elseif expr.method === identity
        value = only(expr.arguments)
        if value isa Number
            coefficient = if contraction_number(value)
                value
            else
                get!(cache.coefficients, JointReductionKey(expr)) do
                    declared_contraction_number(value, relations) || return nothing
                    isempty(relations.assumptions) ? value : reduce_exact_scalar(value, relations)
                end
            end
            if coefficient !== nothing
                weight = transposed ? conjugated_scalar(coefficient, relations) : coefficient
                weight isa Number && return weight
            end
            is_concrete_scalar(value) && return nothing
        end
    end
    push!(factors, transposed ? lazy_quantum_adjoint(expr) : expr)
    return 1
end

function contraction_system_data(cache, scope, slot, relations)
    systems = cache.systems
    data = systems.data[slot]
    if data === nothing
        system = systems.spaces[slot]
        data = (contraction_mode(quantum_algebra_for(scope, system), relations),
                contraction_basis_rules(scope, system))
        systems.data[slot] = data
    end
    return data
end

function contraction_sum_factor(expr)
    expr.method === (+) && return expr, false
    if expr.method === adjoint
        operand = only(expr.arguments)
        operand.method === (+) && return operand, true
    end
    return nothing, false
end

function contraction_sum_position(source)
    selected, widest = 0, 0
    for (index, (_, factor)) in enumerate(source)
        sum, transposed = contraction_sum_factor(factor)
        sum === nothing && continue
        width = length(canonical_expression_systems(sum))
        if selected == 0 || width > widest
            selected, widest = index, width
        end
    end
    return selected
end

function contraction_component(source, word, slot, weight, cache, scope, relations, pending, depth)
    selected = contraction_sum_position(source)
    length(source) == 1 && selected == 0 && return weight, source, false
    # An operator-only component has no local action or overlap to contract.
    any(source) do (_, factor)
        contains_contraction_ket(factor)
    end || return weight, source, false

    if selected != 0
        sum, transposed = contraction_sum_factor(last(source[selected]))
        return contract_sum_factor(source, selected, sum, transposed, weight, cache, scope, relations,
                                   pending, depth)
    end

    length(source) > 1 && slot > 0 || return weight, source, false
    mode, rules = contraction_system_data(cache, scope, slot, relations)
    empty!(word)
    append!(word, (factor for (_, factor) in source))
    all(factor -> contraction_word_atom(factor, mode, cache, relations), word) || return weight, source, false

    before = cache.logical[]
    reduced = contract_system_word(word, rules, mode, cache, relations)
    if reduced === nothing
        cache.logical[] = before
        return cache.work[] < 0 ? nothing : (weight, source, false)
    end
    scale, residual = reduced
    length(residual) < length(word) || return weight, source, false
    weight = contraction_product(weight, scale)
    weight === nothing && return nothing
    kept = map(residual) do factor
        position = factor.method === adjoint ? first(last(source)) : first(first(source))
        (position, factor)
    end
    return weight, kept, true
end

function contraction_word_atom(expr, mode, cache, relations)
    if expr.method === adjoint
        operand = only(expr.arguments)
        return mode === :declared ? declared_contraction_adjoint(operand, cache, relations) :
               contraction_adjoint(operand, cache, relations) !== nothing
    end
    return contraction_atom(expr, cache, relations) !== nothing
end

function contains_contraction_ket(expr)
    if expr.method === identity
        atom = only(expr.arguments)
        return atom isa CanonicalLeaf && canonical_role(atom.space) isa KetRole
    end
    return any(arg -> arg isa CanonicalExpr && contains_contraction_ket(arg), expr.arguments)
end

function contract_factored_word(factors, weight, cache, scope, relations, pending, depth=1)
    isempty(factors) && return weight, (), false
    cache.work[] -= length(factors)
    cache.work[] >= 0 || return nothing
    workspace = contraction_workspace(cache, depth)
    components = contraction_components!(workspace, factors, cache.systems)
    changed = false
    source, result = empty!(workspace.source), empty!(workspace.result)
    for (index, component) in pairs(components)
        isempty(component) && continue
        empty!(source)
        for position in component
            push!(source, (position, factors[position]))
        end
        covers_word = length(component) == length(factors)
        branch_weight = covers_word ? weight : 1
        reduced = contraction_component(source, workspace.word, workspace.component_slots[index],
                                        branch_weight, cache, scope, relations, pending, depth)
        covers_word && (weight = 1)
        reduced === nothing && return nothing
        scale, residual, edited = reduced
        weight = contraction_product(weight, scale)
        weight === nothing && return nothing
        append!(result, residual)
        changed |= edited
    end
    changed || return weight, ((index, factor) for (index, factor) in pairs(factors)), false
    length(result) > 1 && sort!(result; alg=Base.Sort.MergeSort, by=first)
    return weight, result, true
end

function contraction_boundary_on(factor, system)
    system in canonical_expression_systems(factor) || return false
    atom = factor.method === adjoint ? only(factor.arguments) : factor
    atom.method === identity && return true
    endpoints = quantum_endpoint_data(factor)
    return any(boundary -> isequal(boundary.space, system), endpoints.inputs) ||
           any(boundary -> isequal(boundary.space, system), endpoints.outputs)
end

function visit_contraction_alternatives(visit, source, index, sum, transposed, prefactor, cache, scope,
                                        relations, pending, depth; implicit_identities=false)
    covered(system) = any(i -> i != index && contraction_boundary_on(last(source[i]), system),
                          eachindex(source))
    # A neighboring factor already supplies the spectator boundary for
    # that system. Only materialize identities on otherwise missing paths.
    inputs = implicit_identities || all(covered, canonical_expression_systems(sum)) ? () :
             filter(boundary -> !covered(boundary.space), quantum_endpoint_data(sum).inputs)
    factors = contraction_workspace(cache, depth + 1).factors
    for (alternative, branch) in enumerate(sum.arguments)
        cache.work[] -= 1
        cache.work[] >= 0 || return nothing
        active = pending + length(sum.arguments) - alternative + 1
        observe_branches!(cache.counters, 1, active)
        empty!(factors)
        for position in 1:index-1
            push!(factors, last(source[position]))
        end
        supported = isempty(inputs) ? branch : expand_sum_branch(branch, (; inputs), relations)
        weight = contraction_factors!(factors, supported, transposed, cache, relations)
        weight === nothing && return nothing
        for position in index+1:length(source)
            push!(factors, last(source[position]))
        end
        weight = contraction_product(prefactor, weight)
        weight === nothing && return nothing
        visit(factors, weight, active - 1) === nothing && return nothing
    end
    return true
end

function contract_sum_factor(source, index, sum, transposed, prefactor, cache, scope, relations,
                             pending, depth)
    original = Ref{Union{Nothing,CanonicalExpr}}(nothing)
    accumulator = new_contraction_accumulator(())
    before = cache.logical[]
    changed = Ref(false)
    visited = visit_contraction_alternatives(source, index, sum, transposed, prefactor, cache, scope,
                                             relations, pending, depth) do factors, weight, active
        reduced = contract_factored_word(factors, weight, cache, scope, relations, active, depth + 1)
        reduced === nothing && return nothing
        weight, residual, edited = reduced
        if isempty(residual)
            accumulate_contraction!(accumulator, weight, ()) || return nothing
        else
            if original[] === nothing
                expr = quantum_rebuild(*, map(last, source))
                original[] = expr
                accumulator.systems = canonical_expression_systems(expr)
            end
            accumulate_contraction!(accumulator, weight, map(last, residual)) || return nothing
        end
        changed[] |= edited
        return true
    end
    visited === nothing && return nothing
    changed[] || return prefactor, source, false
    if original[] === nothing
        result = reduce_exact_scalar(accumulator.scalar, relations)
        declared_contraction_number(result, relations) || return nothing
        return result, (), true
    end
    result = assemble_contraction(original[], scope, relations, accumulator)
    if result === nothing
        cache.logical[] = before
        return prefactor, source, false
    end
    return result isa Number ? (result, (), true) :
           (1, ((first(first(source)), result),), true)
end

function contract_expression_branch(expr, cache, scope, relations, pending)
    factors = empty!(contraction_workspace(cache, 1).factors)
    weight = contraction_factors!(factors, expr, false, cache, relations)
    weight === nothing && return nothing
    reduced = contract_factored_word(factors, weight, cache, scope, relations, pending)
    reduced === nothing && return nothing
    weight, residual, changed = reduced
    if !changed
        return 1, CanonicalExpr[expr], false
    end
    return weight, isempty(residual) ? () : map(last, residual), true
end

function contract_quantum_expression(expr, scope, relations, steps, values=new_basis_cache();
                                     counters=nothing, spent=nothing, exhausted=nothing)
    expr.method in ((+), (-), (*), adjoint) || return nothing
    systems = AbstractSpace[]
    contraction_systems!(systems, expr) && !isempty(systems) || return nothing
    # Work is bounded separately from the cost of accepted rewrites.
    cache = (; contraction_cache(max(4096, min(steps, 65536)), values; counters)...,
               systems=ContractionSystems(), workspaces=ContractionWorkspace[],
               coefficients=Dict{JointReductionKey,Union{Nothing,Number}}(),
               words=Dict{Tuple,Tuple{Any,Int,Int}}())
    accumulator = new_contraction_accumulator(expr)
    unwrapped, transposed = contraction_sum_factor(expr)
    branches = unwrapped === nothing ? (expr,) : unwrapped.arguments
    changed, scalar_domains_proved = false, true
    try
        for (index, branch) in enumerate(branches)
            cache.work[] -= 1
            if cache.work[] < 0
                exhausted === nothing || (exhausted[] = true)
                return nothing
            end
            pending = length(branches) - index
            if length(branches) > 1
                observe_branches!(counters, 1, pending + 1)
            end
            before = cache.logical[]
            result = contract_expression_branch(transposed ? lazy_quantum_adjoint(branch) : branch,
                                                cache, scope, relations, pending)
            if result === nothing
                exhausted === nothing || (exhausted[] = cache.work[] < 0)
                return nothing
            end
            weight, residual, edited = result
            if cache.logical[] != before && length(systems) > 1
                cache.logical[] += expr.method === (+) ? 2 : 1
            end
            scalar_domains_proved &= isempty(residual)
            accumulate_contraction!(accumulator, weight, residual) || return nothing
            changed |= edited
        end
        changed || return nothing
        result = assemble_contraction(expr, scope, relations, accumulator; scalar_domains_proved)
        if result !== nothing
            if spent === nothing
                cache.logical[] <= steps || return nothing
            else
                spent[] = cache.logical[]
            end
        end
        return result
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
end
