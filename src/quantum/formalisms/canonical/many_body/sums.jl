# Only bound many-body operator families provide site indexing.
Base.getindex(family::BoundQuantumFamily{<:DeclaredOperatorFamily{ModeSiteCheck}}, site) =
    family(site)

struct UnspecifiedModeSites end

show_sum_domain_plain(io, ::UnspecifiedModeSites) = print(io, "sites")

function show_sum_indices_latex(io, names, ::Tuple{Vararg{UnspecifiedModeSites}})
    print(io, raw"\sum\limits_{")
    for (index, name) in pairs(names)
        index == 1 || print(io, ',')
        show_latex_atom(io, Symbolics.variable(name))
    end
    print(io, '}')
end

function collect_mode_sum_sites!(bindings, expr::CanonicalExpr, scope, indices)
    label = operator_family_atom(expr, false)
    if label !== nothing
        system = only(canonical_expression_systems(expr))
        algebra = quantum_algebra_for(scope, system)
        algebra === nothing && return bindings
        families = get(getfield(algebra, :_members), :operator_families, (;))
        family = get(families, label.reference.name, nothing)
        if family isa DeclaredOperatorFamily{ModeSiteCheck} && isequal(family.reference, label.reference)
            index = only(operator_family_indices(label))
            any(isequal(index), indices) &&
                push!(bindings, (index, algebra.space, family.check_indices.count))
        end
        return bindings
    end
    for operand in expr.arguments
        operand isa CanonicalExpr && collect_mode_sum_sites!(bindings, operand, scope, indices)
    end
    return bindings
end

"""
    sum(A, i)
    sum(A, (i, j, ...))

Bind state labels using the declared family domains, or site indices using one boson or fermion
mode family. Finite modes use their one-based site range. An unspecified
site set stays formal even under `expand`. Supply explicit domains to sum
indices from different systems or outside mode operators.
"""
sum(expr::CanonicalExpr, index::Symbolics.Num) = sum(expr, (index,))

function sum(expr::CanonicalExpr, indices::Tuple{Vararg{Symbolics.Num}})
    isempty(indices) && throw(ArgumentError("a sum requires at least one index"))
    bindings = collect_mode_sum_sites!(Tuple{Symbolics.Num,AbstractSpace,Union{Nothing,Int}}[],
                                       expr, expr.algebra, indices)
    domains = family_sum_domains(expr, indices)
    if domains !== nothing
        isempty(bindings) || throw(ArgumentError("mixed state and mode sums require explicit domains"))
        return sum(expr, indices, domains)
    end
    all(index -> any(binding -> isequal(first(binding), index), bindings), indices) ||
        throw(ArgumentError("each inferred index must label a bound boson or fermion mode"))
    _, space, count = first(bindings)
    all(binding -> isequal(binding[2], space) && binding[3] == count, bindings) ||
        throw(ArgumentError("mode sums spanning different systems require explicit domains"))
    axis = count === nothing ? UnspecifiedModeSites() : Base.OneTo(count)
    return sum(expr, indices, map(_ -> axis, indices))
end
