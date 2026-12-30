# Keep exact keys because equal expressions can carry different domain data.
struct JointReductionKey
    expression::CanonicalExpr
end

Base.isequal(a::JointReductionKey, b::JointReductionKey) = a.expression === b.expression

function Base.hash(key::JointReductionKey, seed::UInt)
    expr = key.expression
    arguments = expr.arguments
    state = hash(expr.method, hash(length(arguments), seed))
    for index in length(arguments):-1:1
        state = joint_reduction_hash(arguments[index], state)
    end
    return state
end

joint_reduction_hash(value, seed) = hash(typeof(value), seed)
joint_reduction_hash(value::Symbol, seed) = hash(value, seed)
joint_reduction_hash(value::Number, seed) = is_concrete_scalar(value) ? hash(value, seed) : hash(typeof(value), seed)

joint_reduction_hash(label::BasisKetLabel, seed) =
    joint_reduction_hash(basis_indices(label), hash(basis_name(label), seed))

function joint_reduction_hash(expr::CanonicalExpr, seed)
    state = hash(expr.method, hash(length(expr.arguments), seed))
    if expr.method === identity
        return joint_reduction_hash(only(expr.arguments), state)
    elseif expr.method === adjoint && only(expr.arguments).method === identity
        return joint_reduction_hash(only(only(expr.arguments).arguments), state)
    end
    return state
end

function joint_reduction_hash(map::CanonicalLeaf, seed)
    state = hash(map.method, seed)
    return map.method === identity ? foldr(joint_reduction_hash, map.arguments; init=state) : state
end

function joint_reduction_hash(labels::Tuple, seed)
    all(item -> item isa Union{Number,Symbol}, labels) || return hash(length(labels), seed)
    return foldr(joint_reduction_hash, labels; init=hash(length(labels), seed))
end

joint_domain_conditions(expr, relations) = joint_domain_conditions(expr, relations, nothing)

function joint_domain_conditions(expr, relations, cache::Dict)
    return get!(cache, JointReductionKey(expr)) do
        resolve_joint_domain_conditions(expr, relations, cache)
    end
end

joint_domain_conditions(expr, relations, ::Nothing) = resolve_joint_domain_conditions(expr, relations, nothing)

function resolve_joint_domain_conditions(expr, relations, cache)
    expr.method === propagator && return propagator_conditions(expr, relations, cache)
    if expr.method === identity
        return domain_conditions(only(expr.arguments), relations)
    end
    child_conditions = Tuple(Iterators.flatten(
        term isa CanonicalExpr ? joint_domain_conditions(term, relations, cache) :
        domain_conditions(term, relations) for term in expr.arguments))
    return unique_declarations((child_conditions..., restricted_product_conditions(expr, relations)...))
end

"""Optional per-call observations for tests and benchmark runs."""
Base.@kwdef mutable struct SimplificationCounters
    visited_nodes::Int = 0
    proposals::Int = 0
    accepted_edits::Int = 0
    logical_cost::Int = 0
    cache_hits::Int = 0
    polynomial_prefix_hits::Int = 0
    polynomial_prefix_multiplications::Int = 0
    affine_polynomial_terms::Int = 0
    threaded_affine_entries::Int = 0
    threaded_slot_entries::Int = 0
    ordered_polynomial_materializations::Int = 0
    ordered_polynomial_slot_handoffs::Int = 0
    plain_ordering_rounds::Int = 0
    plain_ordering_terms::Int = 0
    sum_endpoint_reuses::Int = 0
    sum_child_equality_reuses::Int = 0
    sum_condition_reuses::Int = 0
    ordered_sum_slot_edits::Int = 0
    ordered_sum_slot_reuses::Int = 0
    formal_proof_hits::Int = 0
    formal_proof_misses::Int = 0
    formal_condition_hits::Int = 0
    formal_condition_misses::Int = 0
    branch_count::Int = 0
    peak_pending_branches::Int = 0
    contraction_exhaustions::Int = 0
end

struct SimplificationContext{S,R,B,V,C}
    scope::S
    relations::R
    remaining::B
    values::V
    counters::C
    record_commits::Bool
    # Only default-expansion reductions under this context's relations.
    scalar_normalizations::IdDict{Symbolics.Num,Number}
    symbolic_adjoint_proofs::Vector{Pair{CanonicalLeaf,Bool}}
end

function SimplificationContext(scope, relations, remaining; counters=nothing, values=new_basis_cache())
    return SimplificationContext(scope, relations, remaining, values, counters, true,
                                 IdDict{Symbolics.Num,Number}(), Pair{CanonicalLeaf,Bool}[])
end

function nested_simplification_context(ctx::SimplificationContext;
                                       scope=ctx.scope, relations=ctx.relations, remaining=ctx.remaining)
    record_commits = ctx.record_commits && remaining === ctx.remaining
    values = scope === ctx.scope && relations === ctx.relations ? ctx.values : new_basis_cache()
    scalar_normalizations = relations === ctx.relations ? ctx.scalar_normalizations :
                            IdDict{Symbolics.Num,Number}()
    symbolic_adjoint_proofs = scope === ctx.scope && relations === ctx.relations ?
                              ctx.symbolic_adjoint_proofs : Pair{CanonicalLeaf,Bool}[]
    return SimplificationContext(scope, relations, remaining, values, ctx.counters, record_commits,
                                 scalar_normalizations, symbolic_adjoint_proofs)
end

function joint_simplification_cache(values, counters=nothing)
    return (domains=Dict{JointReductionKey,Tuple}(),
            words=Dict{JointReductionKey,Tuple{Any,Int}}(), basis_values=values, counters)
end

function observe_cache_hit!(counters)
    counters === nothing || (counters.cache_hits += 1)
    return nothing
end

function observe_branches!(counters, branches, pending)
    if counters !== nothing
        counters.branch_count += branches
        counters.peak_pending_branches = max(counters.peak_pending_branches, pending)
    end
    return nothing
end

struct SimplificationChange{R,T}
    replacement::R
    rule::Symbol
    cost::T
end

function propose_simplification(provider, ctx, expr, rule; cost=1,
                                check=(before, after, context) ->
                                    checked_quantum_replacement(before, after, context.relations),
                                available=ctx.remaining[])
    budget = available isa Unsigned ? signed(widen(available)) : available
    scratch = Ref(budget)
    candidate = provider(scratch)
    return simplification_proposal(ctx, expr, rule, candidate; cost=cost + (budget - scratch[]), check)
end

function simplification_proposal(ctx, expr, rule, candidate; cost=1, check=nothing)
    candidate === nothing && return nothing
    if rule !== :contraction || check !== nothing
        candidate = as_quantum_expression(candidate)
        isequal(expr, candidate) && return nothing
    end
    ctx.counters === nothing || (ctx.counters.proposals += 1)
    # With no additional check the provider has already validated the
    # replacement using its rule-specific evidence.
    check === nothing || check(expr, candidate, ctx) || return nothing
    return SimplificationChange(candidate, rule, cost)
end

simplification_expression(candidate::CanonicalExpr) = candidate
simplification_expression(candidate::Number) = CanonicalExpr(basis_literal(candidate))

function commit_simplification!(ctx, change)
    ctx.remaining[] >= change.cost ||
        throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
    ctx.remaining[] -= change.cost
    if ctx.record_commits && ctx.counters !== nothing
        ctx.counters.accepted_edits += 1
        ctx.counters.logical_cost += change.cost
    end
    return change.replacement
end
