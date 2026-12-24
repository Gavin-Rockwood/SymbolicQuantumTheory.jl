function occupation_mode_family(algebra)
    families = get(getfield(algebra, :_members), :families, (;))
    basis = get(families, :fock, nothing)
    return basis isa DeclaredBasisFamily{OccupationCheck} ? basis : nothing
end

function particle_mode(expr)
    systems = canonical_expression_systems(expr)
    length(systems) == 1 || return nothing
    algebra = quantum_algebra_for(expr.algebra, only(systems))
    algebra === nothing && return nothing
    basis = occupation_mode_family(algebra)
    basis === nothing && return nothing
    return (; algebra, basis, check=basis.check_labels)
end

# Only an actual member of the expression's occupation declaration has an
# assigned change. A similarly named operator on the same space is unknown.
function particle_mode_operator(expr, mode)
    dual = expr.method === adjoint
    label = operator_family_atom(expr, dual)
    label !== nothing && is_mode_operator_label(label) || return nothing
    family = declared_label_family(mode.algebra, label)
    family isa DeclaredOperatorFamily{ModeSiteCheck} || return nothing
    atom = only((dual ? only(expr.arguments) : expr).arguments)
    isequal(atom.space, family.operators) || return nothing
    name = operator_family_name(label)
    change = name in (:a, :c) ? (dual ? 1 : -1) : 0
    return (; name, site=only(operator_family_indices(label)), change)
end

function particle_power_degree(exponent)
    exponent.method === identity || return nothing
    degree = scalar_raw(only(exponent.arguments))
    return degree isa Integer && !(degree isa Bool) && degree >= 0 ? degree : nothing
end

function common_particle_grade(f, terms)
    grade = nothing
    for term in terms
        if quantum_zero_syntax(term)
            indexed_relation_domain(term, Relations(); formal=true) || return nothing
            continue
        end
        next = f(term)
        next === nothing && return nothing
        grade === nothing || grade == next || return nothing
        grade = next
    end
    return grade
end

function particle_operator_grade(expr, mode)
    method = expr.method
    if method === identity || method === adjoint
        operator = particle_mode_operator(expr, mode)
        operator === nothing || return operator.change
        quantum_identity_operand(expr) && return 0
        if method === adjoint
            change = particle_operator_grade(only(expr.arguments), mode)
            return change === nothing ? nothing : -big(change)
        end
    elseif method === (*)
        change = big(0)
        observed = false
        for term in expr.arguments
            if scalar_weight_syntax(term)
                indexed_relation_domain(term, Relations()) || return nothing
                continue
            end
            value = particle_operator_grade(term, mode)
            value === nothing && return nothing
            change += value
            observed = true
        end
        return observed ? change : nothing
    elseif method === (+)
        return common_particle_grade(term -> particle_operator_grade(term, mode), expr.arguments)
    elseif method === (-)
        return particle_operator_grade(only(expr.arguments), mode)
    elseif method === (^)
        base, exponent = expr.arguments
        degree = particle_power_degree(exponent)
        degree === nothing && return nothing
        change = particle_operator_grade(base, mode)
        return change === nothing ? nothing : big(change) * degree
    end
    return nothing
end

function particle_profile_total(profile, check)
    background = profile.default
    if iszero(background)
        total = big(0)
    elseif check.count isa Int
        total = big(background) * check.count
    else
        return nothing
    end
    assignments = profile.assignments
    for (index, (site, occupation)) in pairs(assignments)
        if !(site isa Int)
            for (other, entry) in pairs(assignments)
                index == other && continue
                is_additive_zero(delta(site, first(entry))) || return nothing
            end
        end
        total += big(occupation) - background
    end
    return total
end

function particle_basis_grade(expr, mode)
    member = ket_declaration(expr, mode.algebra)
    member === nothing && return nothing
    isequal(member.family.reference, mode.basis.reference) || return nothing
    profile = occupation_data(member.labels)
    total = particle_profile_total(profile, mode.check)
    return total === nothing ? nothing : (; total, profile)
end

function particle_apply_grade(operator, state, mode)
    degree = 1
    base = operator
    if operator.method === (^)
        base, exponent = operator.arguments
        degree = particle_power_degree(exponent)
        degree === nothing && return nothing
    end
    atom = particle_mode_operator(base, mode)
    if atom === nothing
        change = particle_operator_grade(operator, mode)
        profile = nothing
    else
        change = big(atom.change) * degree
        profile = state.profile
        if profile !== nothing && !iszero(degree)
            n = mode_profile_index(profile, atom.site)
            if n === nothing
                profile = nothing
            elseif atom.name === :Pmax
                n == mode.check.cap || return nothing
            elseif atom.name === :N
                iszero(n) && return nothing
            else
                occupation = big(n) + change
                occupation >= 0 || return nothing
                cap = mode.check.cap
                cap === nothing || occupation <= cap || return nothing
                remaining = filter(entry -> !is_scalar_unit(delta(first(entry), atom.site)), profile.assignments)
                updated = occupation == profile.default ? remaining : (remaining..., atom.site => occupation)
                profile = OccupationProfile(profile.default, updated)
            end
        end
    end
    change === nothing && return nothing
    total = state.total + change
    total >= 0 || return nothing
    (; cap, count) = mode.check
    cap === nothing || !(count isa Int) || total <= big(cap) * count || return nothing
    return (; total, profile)
end

function particle_state_grade(expr, mode)
    quantum_zero_syntax(expr) && return nothing
    method = expr.method
    if method === identity
        return particle_basis_grade(expr, mode)
    elseif method === (-)
        return particle_state_grade(only(expr.arguments), mode)
    elseif method === (+)
        total = common_particle_grade(expr.arguments) do term
            state = particle_state_grade(term, mode)
            state === nothing ? nothing : state.total
        end
        return total === nothing ? nothing : (; total, profile=nothing)
    elseif method === (*)
        state = nothing
        for term in Iterators.reverse(expr.arguments)
            if scalar_weight_syntax(term)
                indexed_relation_domain(term, Relations()) || return nothing
                continue
            end
            state = state === nothing ? particle_state_grade(term, mode) :
                                       particle_apply_grade(term, state, mode)
            state === nothing && return nothing
        end
        return state
    end
    return nothing
end

"""
    particle_number(state)

Return the definite total occupation of a ket on a single declared mode
system, or `nothing` when the total is unknown. Scalar weights preserve
the total, and a superposition has a definite total when its surviving
terms share one. This uses declarations and labels without realizing maps.
"""
function particle_number(state::CanonicalExpr)
    mode = particle_mode(state)
    mode === nothing && return nothing
    result = particle_state_grade(state, mode)
    return result === nothing ? nothing : basis_coordinate(result.total)
end

"""
    particle_change(operator)

Return the definite change in total occupation of an operator on a single
declared mode system, or `nothing` when it is unknown. Products add
changes, adjoints reverse them, and a sum shares a change only when its
surviving terms do.
"""
function particle_change(operator::CanonicalExpr)
    quantum_zero_syntax(operator) && return nothing
    mode = particle_mode(operator)
    mode === nothing && return nothing
    change = particle_operator_grade(operator, mode)
    return change === nothing ? nothing : basis_coordinate(change)
end

# An expression-origin sum has a single symbolic body. An arbitrary Julia
# callback can choose unrelated expressions for symbolic and concrete labels.
expression_particle_summand(value) = false
expression_particle_summand(::ExpressionSumSummand) = true
expression_particle_summand(value::SubstitutedSumSummand) = expression_particle_summand(value.source)

function particle_held_grade(f, held)
    expression_particle_summand(held.summand) || return nothing
    any(empty_sum_axis, held.domains) && return nothing
    body = symbolic_sum_probe(held.summand, held.indices)
    return body isa CanonicalExpr ? f(body) : nothing
end

particle_number(held::BoundQuantumSum) = particle_held_grade(particle_number, held)
particle_change(held::BoundQuantumSum) = particle_held_grade(particle_change, held)
