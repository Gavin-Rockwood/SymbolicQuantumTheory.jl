procedure_variables(expr::CanonicalExpr) =
    collect_free_indices!(Set{Symbolics.Num}(), expr, true)

# Bring interleaved factors from one subsystem together before applying a
# declared order, so a*b*a' and b*a*a' have the same commutator correction.
function consecutive_system_factors(term)
    length(canonical_expression_systems(term)) > 1 || return term
    term.method === (-) && return -consecutive_system_factors(only(term.arguments))
    term.method === (*) || return term
    groups = joint_word_groups(term.arguments)
    groups === nothing && return term
    all(indices -> last(indices) - first(indices) + 1 == length(indices), groups.words) &&
        return term
    indices = Iterators.flatten((groups.scalars, groups.words...))
    return CanonicalExpr(*, Tuple(term.arguments[i] for i in indices), term.algebra)
end

# Keep the original summands for rebuilding. QExpr keys compare independent
# systems in either order, while retaining the order within each system.
function coefficient_table(expr, relations, max_terms)
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    count = expansion_term_count(expr, max_terms)
    expanded = count == length(ordering_summands(expr)) ? expr :
               expand(expr, relations; max_terms)
    count == length(ordering_summands(expanded)) ||
        throw(ArgumentError("could not distribute the operator expression safely"))
    if requires_joint_path(expanded) && !isempty(default_operator_order(expanded))
        grouped = map(consecutive_system_factors, ordering_summands(expanded))
        expanded = ordered_sum(grouped, expanded.algebra)
    end
    ordered = order_bound_operators(expanded, expr.algebra, relations, Ref(1000); max_terms)
    weights = Dict{CanonicalExpr,ScalarValue}()
    products = CanonicalExpr[]
    summands = ordering_summands(ordered)
    split = [ordered_weight_and_word(term, relations) for term in summands]
    supported_sum = expanded.method === (+) ? expanded : ordered
    neutral = coefficient_sum_identity(supported_sum, (word for (_, word) in split), relations)
    for (weight, word) in split
        product = coefficient_product(word, neutral)
        push!(products, product)
        weights[product] = add_quantum_scalars(get(weights, product, 0), weight, relations)
    end
    return (; weights, products, summands)
end

# Preserve exact fractions for integer scales. A symbolic scale may only
# be divided out under sufficient assumptions.
function template_ratio(weight, scale, relations)
    weight isa Number && scale isa Number ||
        throw(ArgumentError("operator coefficients must be numeric or symbolic scalars"))
    iszero(scale) && throw(ArgumentError("an operator template cannot have zero weight"))
    ratio = if isone(scale)
        weight
    elseif scale isa Union{Integer,Rational,Complex{<:Union{Integer,Rational}}}
        weight * inv(scale // 1)
    else
        guarded_divide(weight, scale, relations)
    end
    ratio isa Number || throw(ArgumentError("operator template weight must be known nonzero"))
    return reduce_exact_scalar(ratio, relations)
end

"""
    coefficient(H::QExpr, product::QExpr; relations=Relations(), max_terms=4096)

Sum the coefficients of a complete operator product in `H` after distribution
and declared ordering. Independent systems can appear in either order. A
scalar constant or an explicit identity contributes to the identity on the
full support of `H`. A missing product has coefficient zero. A prefactor on
`product` is divided out.
"""
function coefficient(H::CanonicalExpr, product::CanonicalExpr;
                     relations::Relations=Relations(), max_terms::Integer=4096)
    quantum_role(product) === :operator ||
        throw(ArgumentError("coefficient requires an operator product"))
    template = coefficient_table(product, relations, max_terms)
    length(template.weights) == 1 ||
        throw(ArgumentError("coefficient requires one operator product"))
    body, scale = only(template.weights)
    table = coefficient_table(H, relations, max_terms)
    weight = substitution_binding_match(product, H.algebra) ? get(table.weights, body, 0) : 0
    return template_ratio(weight, scale, relations)
end

function template_definition!(selected, table, name, pattern, scope, relations, max_terms)
    quantum_role(pattern) === :operator && substitution_binding_match(pattern, scope) ||
        throw(ArgumentError("expected an operator template in the Hamiltonian's scope for $name"))
    template = coefficient_table(pattern, relations, max_terms)
    definition = nothing
    for body in unique(template.products)
        haskey(selected, body) &&
            throw(ArgumentError("overlapping operator templates for $name and $(selected[body])"))
        weight = get(table.weights, body, 0)
        is_additive_zero(weight) &&
            throw(ArgumentError("missing nonzero term for $name on $body"))
        ratio = template_ratio(weight, template.weights[body], relations)
        if definition === nothing
            definition = ratio
        elseif !isequal(definition, ratio) && !iszero(reduce_exact_scalar(definition - ratio, relations))
            throw(ArgumentError("inconsistent operator coefficients for $name on $body"))
        end
        selected[body] = name
    end
    return definition
end

"""
    parameterize(H::QExpr, name => template, ...; relations=Relations(), max_terms=4096)

Return `H_eff, history` with each template's coefficient replaced by a fresh
real Symbolics variable. Every product of a template must occur with a common
real multiplier. Templates may include phases and must be disjoint. Unmatched
summands are retained.

For example, `parameterize(H, ω => b.N, α => (b.a'^2 * b.a^2)/2)` records
twice the quartic coefficient in `history[α]`. Restore the definitions with
`substitute(H_eff, history)`.
"""
function parameterize(H::CanonicalExpr, rules::Pair...;
                      relations::Relations=Relations(), max_terms::Integer=4096)
    isempty(rules) && throw(ArgumentError("provide at least one name => template pair"))
    used = procedure_variables(H)
    for (name, pattern) in rules
        name isa Symbolics.Num && SymbolicUtils.issym(Symbolics.value(name)) ||
            throw(ArgumentError("parameter names must be Symbolics variables"))
        pattern isa CanonicalExpr || throw(ArgumentError("expected an operator template for $name"))
        union!(used, procedure_variables(pattern))
    end

    table = coefficient_table(H, relations, max_terms)
    selected = Dict{CanonicalExpr,Symbolics.Num}()
    definitions = Pair{Symbolics.Num,Number}[]
    replacements = Dict{Symbolics.Num,CanonicalExpr}()
    for (name, pattern) in rules
        name in used && throw(ArgumentError("parameter $name must be fresh and unique"))
        push!(used, name)
        value = template_definition!(selected, table, name, pattern, H.algebra, relations, max_terms)
        isreal(value) || throw(ArgumentError("expected a real coefficient for $name; include the phase in its template"))
        # Relations and commutator corrections can introduce additional symbols.
        variables = procedure_variables(value)
        any(rule -> first(rule) in variables, rules) &&
            throw(ArgumentError("definition of $name depends on a parameter from the same stage"))
        push!(definitions, name => value)
        replacements[name] = name * pattern
    end

    # Emit a grouped template only at its first occurrence. In particular,
    # naming N does not touch N*M or another system with the same weight.
    result = CanonicalExpr[]
    for (term, body) in zip(table.summands, table.products)
        name = get(selected, body, nothing)
        if name === nothing
            push!(result, term)
        elseif haskey(replacements, name)
            push!(result, pop!(replacements, name))
        end
    end
    output = retain_joint_scope(ordered_sum(result, H.algebra), H.algebra)
    return output, parameter_history(definitions, rules, relations; max_terms)
end
