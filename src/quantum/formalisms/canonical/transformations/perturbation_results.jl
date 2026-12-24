"""
The retained basis, its dressed columns and effective Hamiltonian. Inspect
`discovery` for the scope of the search, `conditions` for missing information
and `unresolved` for unsplit sectors. A unique branch exposes its state,
energy and coefficients directly. Each branch reports separate valid orders
for energies and kets. Its overlaps refer to the leading ket in the ordered
bare basis.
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
    replay::NamedTuple
end

const PERTURBATION_BRANCH_FIELDS = (:state, :energy, :state_coefficients, :energy_coefficients,
                                    :state_order, :energy_order, :overlaps, :next_order)

function Base.getproperty(r::PerturbationResult, field::Symbol)
    field in PERTURBATION_BRANCH_FIELDS || return getfield(r, field)
    length(r.branches) == 1 && isempty(r.unresolved) ||
        throw(ArgumentError("no unique eigenbranch. Inspect branches and unresolved"))
    return getproperty(only(r.branches), field)
end

function Base.propertynames(r::PerturbationResult, private::Bool=false)
    names = fieldnames(PerturbationResult)
    private || (names = Base.front(names))
    return length(r.branches) == 1 && isempty(r.unresolved) ?
           (names..., PERTURBATION_BRANCH_FIELDS...) : names
end

function Base.show(io::IO, result::PerturbationResult)
    print(io, "PerturbationResult(order=", result.order, ", block_order=", result.block_order,
          ", discovery=", result.discovery, ", branches=", length(result.branches),
          ", unresolved=", length(result.unresolved), ")")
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

function perturbation_result(block, resolved, discovery, order, parameter, ctx)
    template = first(block.keys)
    columns = map(block.columns) do layer
        Tuple(perturbation_ket(column, template) for column in layer)
    end
    dressed = map(eachindex(block.keys)) do index
        perturbation_series([layer[index] for layer in columns], parameter)
    end
    branches = map(resolved.branches) do branch
        state_coefficients = Tuple(perturbation_ket(c, template) for c in branch.state_coefficients)
        energy_coefficients = Tuple(basis_coordinate.(branch.energy_coefficients))
        state = perturbation_series(state_coefficients, parameter)
        energy = perturbation_series(energy_coefficients, parameter)
        (; branch..., state_coefficients, energy_coefficients, state, energy)
    end
    matrices = Tuple(map(basis_coordinate, matrix) for matrix in block.matrices)
    effective = perturbation_series(matrices, parameter)
    unresolved = map(resolved.unresolved) do sector
        common = Tuple(basis_coordinate.(sector.energy_coefficients))
        series = Tuple(Tuple(perturbation_ket(c, template) for c in layer)
                       for layer in sector.columns)
        (; sector..., energy_coefficients=common, columns=series)
    end
    replay = (; ctx, block.columns)
    conditions = map(block.conditions) do issue
        issue.reason === :unknown_gap &&
            return (; issue..., required=Assumption(issue.gap, Nonzero()))
        issue.reason === :missing_action || return issue
        return (; issue..., formal_action=spectral_action(issue.operator, issue.ket))
    end
    return PerturbationResult(Tuple(block.keys), Tuple(dressed), effective, Tuple(columns),
        matrices, Tuple(branches), Tuple(unresolved), parameter, order,
        block.block_order, Tuple(conditions), discovery, replay)
end

"""
    transform(A, result::PerturbationResult)

Return the matrix of `D' * A * D` in the retained dressed basis, truncated
through `result.block_order`. The observable must be parameter-independent.
"""
function transform(A::CanonicalExpr, result::PerturbationResult)
    parameter = result.parameter
    sw_symbolic_parameter(parameter) && frame_depends(A, parameter) &&
        throw(ArgumentError("the observable must be independent of the perturbation parameter"))
    columns = result.replay.columns
    stored = result.replay.ctx
    ctx = (; stored..., cache=copy(stored.cache), known=copy(stored.known))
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
    return perturbation_series([map(perturbation_scalar, matrix) for matrix in matrices], parameter)
end
