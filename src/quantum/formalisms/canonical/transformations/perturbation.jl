include("perturbation_scalars.jl")
include("perturbation_actions.jl")
include("perturbation_results.jl")

function perturbation_context(inputs, actions, eigenvalues, orthonormal, relations, limit,
                              scalars=PerturbationScalars(relations))
    scope = foldl(merge_quantum_algebra, map(q -> q.algebra, inputs); init=nothing)
    # An indexed eigenvalue declared on a literal level travels with
    # that ket. Merge the declarations carried by the target kets too.
    for entry in Iterators.flatten((actions, eigenvalues))
        entry isa Pair || throw(ArgumentError("supply action and eigenvalue declarations as pairs"))
        for value in entry
            value isa CanonicalExpr || continue
            scope = merge_quantum_algebra(scope, value.algebra)
        end
    end
    seed = first(inputs)
    systems = map(q -> only(canonical_expression_systems(q)), perturbation_parts(seed))
    allunique(systems) || throw(DimensionMismatch("use one ket per system"))
    ctx = (; scope, systems, boundaries=quantum_endpoint_data(seed).outputs, relations, limit, scalars,
        actions=Dict{CanonicalExpr,PerturbationColumn}(), known=Set{CanonicalExpr}(),
        groups=Dict{Any,Vector{CanonicalExpr}}(),
        cache=Dict{Tuple{CanonicalExpr,CanonicalExpr},PerturbationColumn}(),
        orthonormal=Set{CanonicalExpr}())
    for state in orthonormal
        key = perturbation_key(state, ctx)
        key in ctx.orthonormal && throw(ArgumentError("duplicate orthonormal ket $key"))
        push!(ctx.orthonormal, key)
    end
    for (word, output) in actions
        word isa CanonicalExpr && word.method === (*) && substitution_role(word) === :ket ||
            throw(ArgumentError("supply an action as operator * ket => result"))
        column = perturbation_entries(output, ctx)
        column === nothing && throw(ArgumentError("expected a linear combination of kets for $word"))
        all(key -> same_joint_endpoints(key, word), keys(column)) ||
            throw(DimensionMismatch("local action on $word changes systems"))
        perturbation_same_column(get(ctx.actions, word, column), column, ctx) ||
            throw(ArgumentError("conflicting actions for $word"))
        ctx.actions[word] = column
    end
    return ctx
end

# Look for floats in the input as written, before any step could simplify one away.
function perturbation_require_exact_input(s, value, name)
    if value isa CanonicalExpr
        foreach(argument -> perturbation_require_exact_input(s, argument, name), value.arguments)
    elseif value isa Union{Number,AbstractArray}
        perturbation_require_exact(s, value, name)
    end
    return nothing
end

function perturbation_levels(H0, eigenvalues, ctx)
    bare = perturbation_operator(H0, "H0", ctx)
    supplied = Dict{CanonicalExpr,Number}()
    for (key, value) in eigenvalues
        state = perturbation_key(key, ctx)
        value isa Number && perturbation_iszero(ctx.scalars, imag(value)) ||
            throw(ArgumentError("expected a real unperturbed energy at $state"))
        perturbation_iszero(ctx.scalars, get(supplied, state, value) - value) ||
            throw(ArgumentError("conflicting unperturbed energies at $state"))
        supplied[state] = perturbation_scalar(ctx.scalars, value)
    end
    function energy(state)
        perturbation_register!(state, ctx)
        column = try
            bare.apply(state)
        catch err
            err isa PerturbationStop && err.details.reason === :missing_action &&
                haskey(supplied, state) || rethrow()
            return supplied[state]
        end
        all(isequal(state), keys(column)) || throw(ArgumentError("H0 must be diagonal at $state"))
        value = get(column, state, 0)
        perturbation_iszero(ctx.scalars, get(supplied, state, value) - value) ||
            throw(ArgumentError("supplied energy conflicts with the H0 action at $state"))
        return value
    end
    return energy
end

function perturbation_discovery(block, ops, ctx)
    block.discovery === :incomplete && return :incomplete
    dimensions = map(basis_known_dimension, ctx.systems)
    all(!isnothing, dimensions) && prod(big, dimensions) == length(ctx.known) && return :complete
    all(op -> all(key -> haskey(op.seen, key) && all(in(ctx.known), keys(op.seen[key])),
                   ctx.known), ops) && return :closed
    return :searched
end

"""
    perturbation(H0, V, seed; order=2, parameter=λ, relations=Relations(), max_terms=4096,
                 eigenvalues=(), actions=(), orthonormal=(), closed=false, gaps=:assume)

Dress a ket or an ordered tuple of retained kets. Supply an operator `V` for
`H0 + λ*V`, or `(V1, V2, ...)` for `H0 + λ*V1 + λ^2*V2 + ...`. Reached
states with zero energy gap join the retained block.

A symbolic gap that is not identically zero may still vanish at particular
parameter values. With `gaps=:assume` it is taken to be nonzero and listed in
`assumptions`; the result holds where every listed gap is nonzero. With
`gaps=:require` such a gap stops the expansion at the last established degree
unless `relations` contains `Assumption(gap, Nonzero())`. A stopped result
refuses `state`, `energy`, `dressed_columns` and `effective_hamiltonian`.

Coefficients must be exact: floating-point values are rejected. Zero is decided
by high-precision evaluation; `unconfirmed_zeros` lists the vanishing
coefficients that symbolic reduction did not also confirm. Large coefficients
are left unsimplified.

A ket must have a diagonal H0 action and belong to an orthonormal set.
Scoped laws such as `eigenvalues=(u=>5, v=>5)`, `actions=(X*u=>v, X*v=>u)`,
and `orthonormal=(u,v)` apply only to this calculation. Set `closed=true`
to require that every perturbation preserve the supplied sector.

The default parameter is symbolic. Set `parameter=1` to evaluate the
truncated series. Coefficient entry `k+1` is degree `k`. The `max_terms`
limit applies to expansions, reached states and retained matrix entries.
"""
function perturbation(H0::CanonicalExpr, V, seed;
                      order=2, parameter=Symbolics.variable(:λ), relations::Relations=Relations(),
                      max_terms=4096, eigenvalues=(), actions=(), orthonormal=(), closed::Bool=false,
                      gaps::Symbol=:assume)
    gaps in (:assume, :require) || throw(ArgumentError("gaps must be :assume or :require"))
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive integer"))
    order isa Integer && !(order isa Bool) && 0 <= order <= max_terms ||
        throw(ArgumentError("order must be a nonnegative integer within max_terms"))
    order, limit = Int(order), Int(max_terms)
    sw_validate_parameter(parameter)
    perturbations = V isa Tuple ? V : (V,)
    !isempty(perturbations) && all(A -> A isa CanonicalExpr, perturbations) ||
        throw(ArgumentError("V must be an operator or a nonempty tuple of operators"))
    inputs = seed isa Tuple ? seed : (seed,)
    !isempty(inputs) && all(q -> q isa CanonicalExpr, inputs) ||
        throw(ArgumentError("supply a ket or a nonempty tuple of kets"))
    sw_symbolic_parameter(parameter) && frame_depends((H0, perturbations), parameter) &&
        throw(ArgumentError("Hamiltonian coefficients must be independent of the perturbation parameter"))
    scalars = PerturbationScalars(relations)
    perturbation_require_exact_input(scalars, H0, "H0")
    for (j, A) in pairs(perturbations)
        perturbation_require_exact_input(scalars, A, "V$j")
    end
    for (declarations, name) in ((eigenvalues, "eigenvalues"), (actions, "actions")), entry in declarations
        entry isa Pair || continue
        foreach(value -> perturbation_require_exact_input(scalars, value, name), entry)
    end
    ctx = perturbation_context(inputs, actions, eigenvalues, orthonormal, relations, limit, scalars)
    seeds = [perturbation_key(q, ctx) for q in inputs]
    energy = perturbation_levels(H0, eigenvalues, ctx)
    ops = [perturbation_operator(A, "V$j", ctx) for (j,A) in pairs(perturbations)]
    if closed
        for op in ops, ket in seeds
            column = try
                op.apply(ket)
            catch err
                err isa PerturbationStop || rethrow()
                throw(ArgumentError("unable to verify the closed sector at $ket: $(err.details)"))
            end
            all(in(seeds), keys(column)) || throw(ArgumentError("action at $ket leaves the closed sector"))
        end
    end
    classify(x) = perturbation_classify(scalars, x)
    divide(x, gap) = perturbation_divide(scalars, x, gap)
    reduce(x) = perturbation_scalar(scalars, x)
    assume = gaps === :assume
    block = perturbation_block(seeds, order, length(ops), energy, (j, state) -> ops[j].apply(state),
                               classify, divide, reduce, limit; assume)
    resolved = perturbation_branches(block, classify, divide, reduce, limit; assume)
    discovery = perturbation_discovery(block, ops, ctx)
    return perturbation_result(block, resolved, discovery, order, parameter, ctx)
end
