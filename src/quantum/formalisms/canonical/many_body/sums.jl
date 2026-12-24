# Bound mode families provide one-based site indexing.
Base.getindex(family::BoundQuantumFamily{<:DeclaredOperatorFamily{ModeSiteCheck}}, site) =
    family(site)

struct UnspecifiedModeSites end

struct SymbolicModeSites
    count::Symbolics.Num
end

mode_sum_range(sites::SymbolicModeSites) = FamilyRange(1, 1, sites.count)
show_sum_domain_plain(io, sites::SymbolicModeSites) = show_sum_domain_plain(io, mode_sum_range(sites))
show_sum_domain(io, sites::SymbolicModeSites, name) = show_sum_domain(io, mode_sum_range(sites), name)
collect_free_indices!(indices, sites::SymbolicModeSites, from_index=false) =
    collect_free_indices!(indices, sites.count, true)

function map_sum_scalars(f, sites::SymbolicModeSites, scope)
    count = checked_mode_count(map_sum_scalars(f, sites.count, scope))
    return count isa Int ? Base.OneTo(count) : SymbolicModeSites(count)
end

show_sum_domain_plain(io, ::UnspecifiedModeSites) = print(io, "sites")

function show_sum_indices_latex(io, names, ::Tuple{Vararg{UnspecifiedModeSites}})
    print(io, raw"\sum\limits_{")
    for (index, name) in pairs(names)
        index == 1 || print(io, ',')
        show_latex_atom(io, Symbolics.variable(name))
    end
    print(io, '}')
end

show_sum_domain(io, ::UnspecifiedModeSites, name) = print(io, raw"\mathrm{sites}")

operator_index_domains(check) = nothing
operator_index_domains(check::OperatorIndexCheck) = check.domains

function collect_operator_sum_domains!(matches, expr::CanonicalExpr, scope, indices)
    scope = merge_quantum_algebra(scope, expr.algebra)
    label = operator_family_atom(expr, false)
    if label !== nothing
        system = only(canonical_expression_systems(expr))
        algebra = quantum_algebra_for(scope, system)
        family = declared_label_family(algebra, label)
        family isa DeclaredOperatorFamily || return matches
        domains = operator_index_domains(family.check_indices)
        domains === nothing && return matches
        for (index, axis) in zip(operator_family_indices(label), domains)
            axis === nothing && continue
            any(isequal(index), indices) || continue
            if haskey(matches, index)
                previous_system, previous_axis = matches[index]
                check_inferred_sum_system(system, previous_system)
                compatible_sum_domains(axis, previous_axis) ||
                    throw(ArgumentError("an index with incompatible declared domains requires an explicit domain"))
            else
                matches[index] = system => axis
            end
        end
        return matches
    end
    for operand in expr.arguments
        operand isa CanonicalExpr && collect_operator_sum_domains!(matches, operand, scope, indices)
    end
    return matches
end

function check_inferred_sum_system(system, other)
    isequal(system, other) || throw(ArgumentError("sums spanning different systems require explicit domains"))
end

compatible_sum_domains(a, b) = isequal(a, b) ||
    (a isa Union{FamilyRange,AbstractRange} && b isa Union{FamilyRange,AbstractRange} &&
     isequal(basis_domain_key(a), basis_domain_key(b)))

"""
    sum(A, i)
    sum(A, (i, j, ...))

Hold a sum over the declared domains of the requested indices. An inferred
index must appear directly in a state label or in a domain-annotated operator
parameter or mode site. Supply explicit domains for conflicting declarations,
indices from different systems, or parameters without a declared domain.
Call `expand` to enumerate finite domains.
"""
sum(expr::CanonicalExpr, index::Symbolics.Num) = sum(expr, (index,))

function sum(expr::CanonicalExpr, indices::Tuple{Vararg{Symbolics.Num}})
    isempty(indices) && throw(ArgumentError("a sum requires at least one index"))
    operators = collect_operator_sum_domains!(Dict{Symbolics.Num,Pair}(), expr, expr.algebra, indices)
    states = collect_family_domains!(Dict{Symbolics.Num,Pair}(), expr, expr.algebra, indices)
    if !isempty(operators)
        system = first(first(values(operators)))
        for (operator_system, _) in values(operators)
            check_inferred_sum_system(system, operator_system)
        end
        for ((_, state_system, _), _) in values(states)
            check_inferred_sum_system(system, state_system)
        end
    end
    domains = map(indices) do index
        operator = get(operators, index, nothing)
        state = get(states, index, nothing)
        if operator !== nothing && state !== nothing
            compatible_sum_domains(last(operator), last(state)) ||
                throw(ArgumentError("an index with incompatible declared domains requires an explicit domain"))
        end
        binding = operator === nothing ? state : operator
        binding === nothing &&
            throw(ArgumentError("each inferred index must directly label a declared state or operator domain"))
        return last(binding)
    end
    return sum(expr, indices, domains)
end
