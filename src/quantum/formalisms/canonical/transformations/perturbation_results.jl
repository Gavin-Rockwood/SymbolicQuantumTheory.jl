"""
The retained basis, its dressed columns and effective Hamiltonian. Inspect
`discovery` for the scope of the search, `conditions` for missing information
and `unresolved` for unsplit sectors. A unique branch exposes its state,
energy and coefficients directly. Each branch reports separate valid orders
for energies and kets. Its overlaps refer to the leading ket in the ordered
bare basis.

`assumptions` lists each energy gap taken to be nonzero, counting a gap and its
negative once; the result holds where all of them are nonzero. Pass their
`required` entries through `relations` to state them. `unconfirmed_zeros` lists
coefficients treated as zero on numerical evidence alone.

When `block_order < order` the solve stopped early, and `state`, `energy`,
`dressed_columns` and `effective_hamiltonian` throw with the reason.
Coefficients by degree remain readable.
"""
struct PerturbationResult
    bare_states::Tuple
    dressed_columns::Tuple
    effective_hamiltonian::Matrix
    column_coefficients::Tuple
    hamiltonian_coefficients::Tuple
    branches::Tuple
    unresolved::Tuple
    parameter::Number
    order::Int
    block_order::Int
    conditions::Tuple
    discovery::Symbol
    assumptions::Tuple
    unconfirmed_zeros::Tuple
    replay::NamedTuple
end

const PERTURBATION_BRANCH_FIELDS = (:state, :energy, :state_coefficients, :energy_coefficients,
                                    :state_order, :energy_order, :overlaps, :next_order)

# A truncated series would be read as the requested order, so these are withheld.
const PERTURBATION_STOPPED_FIELDS = (:state, :energy, :dressed_columns, :effective_hamiltonian)

perturbation_stopped(r) = getfield(r, :block_order) < getfield(r, :order)

function perturbation_stop_reason(r)
    conditions = getfield(r, :conditions)
    issue = first(conditions)
    return if issue.reason === :unknown_gap
        others = count(x -> x.reason === :unknown_gap, conditions) - 1
        "the gap $(issue.gap) between $(issue.seed) and $(issue.target) is not known to be nonzero" *
            (others > 0 ? " (and $others more)" : "")
    elseif issue.reason === :missing_action
        "the action of $(issue.operator) on $(issue.ket) is not declared"
    elseif issue.reason === :max_terms
        "the calculation reached max_terms=$(issue.limit)"
    else
        string(issue.reason)
    end
end

function perturbation_require_complete(r, field)
    perturbation_stopped(r) || return nothing
    throw(ArgumentError("`$field` is unavailable: the solve stopped at order $(getfield(r, :block_order)) " *
                        "of the requested $(getfield(r, :order)): $(perturbation_stop_reason(r)). " *
                        "Inspect `conditions`, or use order=0 to accept the lower-order result"))
end

function Base.getproperty(r::PerturbationResult, field::Symbol)
    field in PERTURBATION_STOPPED_FIELDS && perturbation_require_complete(r, field)
    field in PERTURBATION_BRANCH_FIELDS || return getfield(r, field)
    length(r.branches) == 1 && isempty(r.unresolved) ||
        throw(ArgumentError("no unique eigenbranch. Inspect branches and unresolved"))
    return getproperty(only(r.branches), field)
end

function Base.propertynames(r::PerturbationResult, private::Bool=false)
    names = fieldnames(PerturbationResult)
    private || (names = Base.front(names))
    length(r.branches) == 1 && isempty(r.unresolved) && (names = (names..., PERTURBATION_BRANCH_FIELDS...))
    return perturbation_stopped(r) ? filter(!in(PERTURBATION_STOPPED_FIELDS), names) : names
end

function Base.show(io::IO, result::PerturbationResult)
    print(io, "PerturbationResult(order=", result.order, ", block_order=", result.block_order,
          ", discovery=", result.discovery, ", branches=", length(result.branches),
          ", unresolved=", length(result.unresolved), ", assumptions=", length(result.assumptions),
          ", unconfirmed_zeros=", length(result.unconfirmed_zeros), ")")
    perturbation_stopped(result) && print(io, "\nStopped at order ", result.block_order, " of ",
                                          result.order, ": ", perturbation_stop_reason(result))
end

function perturbation_ket(column, template)
    terms = CanonicalExpr[]
    for (state, amplitude) in column
        iszero(amplitude) && continue
        weight = basis_literal(amplitude)
        push!(terms, isone(weight) ? state : weight * state)
    end
    return isempty(terms) ? 0 * template : ordered_sum(terms, template.algebra)
end

function perturbation_series(coefficients, parameter)
    result = first(coefficients)
    iszero(parameter) && return result
    for i in 2:length(coefficients)
        coefficient = coefficients[i]
        coefficient isa CanonicalExpr && quantum_zero_syntax(coefficient) && continue
        result += isone(parameter) ? coefficient : parameter^(i-1) * coefficient
    end
    return result
end

"""
    coefficients(result::PerturbationResult; max_terms=4096)

Return each ket's amplitudes in `result.state_coefficients`. Entry `k+1` belongs
to degree `k`, and the parameter is not included. A stopped result gives only the
established degrees. For several branches, use
`coefficients(result.branches[i].state_coefficients)`.
"""
coefficients(result::PerturbationResult; kwargs...) = coefficients(result.state_coefficients; kwargs...)

# One entry per gap, counting a gap and its negative once.
function perturbation_distinct(s, entries, gap_of)
    buckets = Dict{Union{Float64,Nothing},Vector{Any}}()
    return filter(entries) do entry
        gap = gap_of(entry)
        gap === nothing && return true
        bucket = get!(() -> [], buckets, perturbation_fingerprint(s, gap))
        any(other -> perturbation_same_up_to_sign(s, gap, other), bucket) && return false
        push!(bucket, gap)
        return true
    end
end

function perturbation_result(block, resolved, discovery, order, parameter, ctx)
    scalars = ctx.scalars
    # The same coefficient appears in several places, so tidy each once.
    tidied = IdDict{Any,Any}()
    tidy(value) = get!(() -> perturbation_tidy(scalars, value), tidied, value)
    template = first(block.keys)
    ket(column) = perturbation_ket(PerturbationColumn(key => tidy(value) for (key, value) in column), template)
    coordinates(values) = map(value -> basis_coordinate(tidy(value)), values)
    columns = map(layer -> Tuple(map(ket, layer)), block.columns)
    dressed = map(eachindex(block.keys)) do index
        perturbation_series([layer[index] for layer in columns], parameter)
    end
    branches = map(resolved.branches) do branch
        state_coefficients = Tuple(map(ket, branch.state_coefficients))
        energy_coefficients = Tuple(coordinates(branch.energy_coefficients))
        overlaps = coordinates(branch.overlaps)
        state = perturbation_series(state_coefficients, parameter)
        energy = perturbation_series(energy_coefficients, parameter)
        (; branch..., state_coefficients, energy_coefficients, overlaps, state, energy)
    end
    matrices = Tuple(map(coordinates, block.matrices))
    effective = perturbation_series(matrices, parameter)
    unresolved = map(resolved.unresolved) do sector
        common = Tuple(coordinates(sector.energy_coefficients))
        series = Tuple(Tuple(map(ket, layer)) for layer in sector.columns)
        entry = (; sector..., energy_coefficients=common, columns=series)
        haskey(sector, :matrices) ? (; entry..., matrices=map(coordinates, sector.matrices)) : entry
    end
    replay = (; ctx, block.columns)
    gap(raw) = tidy(perturbation_gap(scalars, raw))
    found = [block.assumptions; resolved.assumptions]
    assumptions = map(perturbation_distinct(scalars, found, item -> gap(item.gap))) do item
        value = gap(item.gap)
        (; item..., gap=value, required=Assumption(value, Nonzero()))
    end
    distinct = perturbation_distinct(scalars, block.conditions,
        issue -> issue.reason === :unknown_gap ? gap(issue.gap) : nothing)
    conditions = map(distinct) do issue
        if issue.reason === :unknown_gap
            value = gap(issue.gap)
            return (; issue..., gap=value, required=Assumption(value, Nonzero()))
        end
        issue.reason === :missing_action || return issue
        return (; issue..., formal_action=spectral_action(issue.operator, issue.ket))
    end
    return PerturbationResult(Tuple(block.keys), Tuple(dressed), effective, Tuple(columns),
        matrices, Tuple(branches), Tuple(unresolved), parameter, order,
        block.block_order, Tuple(conditions), discovery, Tuple(assumptions),
        Tuple(scalars.unconfirmed), replay)
end

"""
    transform(A, result::PerturbationResult)

Return the matrix of `D' * A * D` in the retained dressed basis, truncated
through `result.order`. The observable must be parameter-independent and exact.
A result that stopped before that order is refused.
"""
function transform(A::CanonicalExpr, result::PerturbationResult)
    perturbation_require_complete(result, :transform)
    parameter = result.parameter
    perturbation_require_exact_input(result.replay.ctx.scalars, A, "the observable")
    sw_symbolic_parameter(parameter) && frame_depends(A, parameter) &&
        throw(ArgumentError("the observable must be independent of the perturbation parameter"))
    columns = result.replay.columns
    stored = result.replay.ctx
    groups = Dict{Any,Vector{CanonicalExpr}}(key => copy(members) for (key, members) in stored.groups)
    ctx = (; stored..., cache=copy(stored.cache), known=copy(stored.known), groups)
    try
        return perturbation_observable(A, columns, ctx, parameter)
    catch err
        err isa PerturbationStop || rethrow()
        throw(ArgumentError("could not project observable $A: $(err.details)"))
    end
end

function perturbation_observable(A, columns, ctx, parameter)
    op = perturbation_operator(A, nothing, ctx)
    n = length(first(columns))
    matrices = [zeros(Number, n, n) for _ in columns]
    for (j, layer) in pairs(columns), b in 1:n
        acted = PerturbationColumn()
        for (source, weight) in layer[b]
            for (target, element) in op.apply(source)
                perturbation_register!(target, ctx)
                perturbation_add!(acted, target, weight * element, ctx.limit)
            end
        end
        for i in 1:length(columns)-j+1, a in 1:n
            matrices[i+j-1][a,b] += perturbation_overlap(columns[i][a], acted)
        end
    end
    finish(value) = basis_coordinate(perturbation_tidy(ctx.scalars, perturbation_scalar(ctx.scalars, value)))
    return perturbation_series([map(finish, matrix) for matrix in matrices], parameter)
end
