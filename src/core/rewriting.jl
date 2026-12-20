rebuild_expression(value, arguments::Tuple, relations::Relations) =
    throw(ArgumentError("no guarded constructor for this expression"))

function rebuild_expression(value::Union{Map,Point}, arguments::Tuple, relations::Relations)
    arguments === value.arguments && return value
    if value.method === evaluate
        return evaluate(arguments..., relations)
    elseif value.method === (∘)
        return compose_rebuilt(arguments...)
    elseif value.method === identitymap
        return identitymap(arguments...)
    end
    return rebuild_constructed(value.method, value, arguments, relations)
end

rebuild_constructed(method, value, arguments, relations) =
    throw(ArgumentError("no guarded constructor for $method"))

function compose_rebuilt(outer::Map, inner::Map)
    result = outer ∘ inner
    is_identity_chain(outer) && return inner
    is_identity_chain(inner) && return outer
    return result
end

preserves_space(before, after, relations) = comparable(before, after)
preserves_space(before::Map, after::Map, relations) =
    comparable(before, after) && belongs(after, before.space, relations)
preserves_space(before::Point, after::Point, relations) = belongs(after, before.space, relations)

function valid_replacement(before, after, relations::Relations)
    preserves_space(before, after, relations) || return false
    for value in (before, after), condition in domain_requirements(value)
        condition_status(condition, relations) === Contradicted && return false
    end
    return declaration_set(domain_conditions(before, relations)) ==
           declaration_set(domain_conditions(after, relations))
end

declared_properties(value) = ()
declared_properties(value::Union{Map,Point,Space}) = value.properties
declared_properties(value::Map) =
    (value.properties..., Base.map(Linear, linearity_fields(value))...)

function lost_guarantees(before, after, relations::Relations)
    candidates = unique_declarations((
        declared_properties(before)...,
        (entry.property for entry in relations.assumptions)...,
        COMPOSITION_PROPERTIES...,
        operator_transfer_properties(before, relations)...,
    ))
    return filter(property -> satisfies(before, property, relations) &&
                              !satisfies(after, property, relations), candidates)
end

preserves_guarantees(before, after, relations::Relations) =
    isempty(lost_guarantees(before, after, relations))

function transfer_facts(before, after, relations::Relations)
    isempty(domain_conditions(before, relations)) || return relations
    additions = Assumption[]
    for property in lost_guarantees(before, after, relations)
        if membership_requirement(property) && incompatible_membership(after, only(property.parameters))
            continue
        end
        push!(additions, Assumption(after, property))
    end
    return isempty(additions) ? relations : extend(relations, additions...)
end

"""Apply one selected directed rule, checking its premises in the supplied scope."""
function rewrite_once(value, rule::RewriteRule, relations::Relations=Relations())
    all(condition -> condition_status(condition, relations) === Established, rule.premises) ||
        return (value, relations)
    return rewrite_step(value, rule.from, rule.to, relations, false)
end

"""Replace one occurrence using an explicit direction of an equation in scope."""
function substitute(value, from, to, relations::Relations=Relations())
    equation = Equation(from, to)
    any(entry -> isequal(entry, equation), relations.equations) || return (value, relations)
    return rewrite_step(value, from, to, relations, true)
end

function rewrite_at_root(value, from, to, relations, transfer)
    if isequal(value, from) && !isequal(value, to) &&
       accepted_replacement(value, to, relations, transfer)
        return to, transfer ? transfer_facts(value, to, relations) : relations
    end
    return value, relations
end

rewrite_child(value, operand) = operand

function rebuild_rewrite(value, operands, scope, transfer)
    rebuilt = try
        rebuild_expression(value, operands, scope)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
    accepted_replacement(value, rebuilt, scope, transfer) || return nothing
    return rebuilt, transfer ? transfer_facts(value, rebuilt, scope) : scope
end

function rewrite_step(value, from, to, relations, transfer)
    replacement, scope = rewrite_at_root(value, from, to, relations, transfer)
    replacement === value || return replacement, scope
    arguments = expression_operands(value)
    for (index, operand) in enumerate(arguments)
        child = rewrite_child(value, operand)
        changed, scope = rewrite_step(child, from, to, relations, transfer)
        changed === child && continue
        rebuilt = rebuild_rewrite(value, Base.setindex(arguments, changed, index), scope, transfer)
        rebuilt === nothing || return rebuilt
    end
    return rewrite_within_operation(value, from, to, relations, transfer)
end

function rewrite_within_operation(value, from, to, relations, transfer)
    if value isa Map && value.method === (∘) && from isa Map && to isa Map
        return rewrite_composition(value, from, to, relations, transfer)
    end
    if value isa Union{Map,Point} && value.method === evaluate && from isa Map && to isa Map
        return rewrite_evaluations(value, from, to, relations, transfer)
    end
    return value, relations
end

accepted_replacement(before, after, relations, transfer) =
    valid_replacement(before, after, relations) &&
    ((transfer && isempty(domain_conditions(before, relations))) ||
     preserves_guarantees(before, after, relations))

function rewrite_composition(value, from, to, relations, transfer)
    pattern = composition_factors(from)
    isempty(pattern) && return value, relations
    ordered = composition_factors(value)
    boundary = length(composition_factors(first(value.arguments)))
    for start in 1:(length(ordered) - length(pattern) + 1)
        stop = start + length(pattern) - 1
        # Child-contained matches have already been tried through their enclosing
        # constructors. A span is needed only for a match across this split.
        start <= boundary < stop || continue
        isequal(view(ordered, start:stop), pattern) || continue
        matched = foldl(∘, view(ordered, start:stop))
        accepted_replacement(matched, to, relations, transfer) || continue
        rebuilt, _ = replace_composition_span(value, start:stop, to, 1)
        scope = transfer ? transfer_facts(matched, to, relations) : relations
        accepted_replacement(value, rebuilt, scope, transfer) || continue
        return rebuilt, transfer ? transfer_facts(value, rebuilt, scope) : scope
    end
    return value, relations
end

# Count nonidentity factors while retaining subtrees outside the matched span.
function replace_composition_span(value::Map, span, replacement::Map, index)
    if value.method === (∘)
        outer, inner = value.arguments
        left, next = replace_composition_span(outer, span, replacement, index)
        right, next = replace_composition_span(inner, span, replacement, next)
        left === outer && right === inner && return value, next
        left === nothing && return right, next
        right === nothing && return left, next
        return compose_rebuilt(left, right), next
    end
    if value.method === identitymap
        return (first(span) < index <= last(span) ? nothing : value), index
    end
    index == first(span) && return replacement, index + 1
    index in span && return nothing, index + 1
    return value, index + 1
end

function rewrite_evaluations(value, from, to, relations, transfer)
    outer, argument = value.arguments
    expected = domain(outer)
    inner_maps = Map[]
    while argument isa Union{Map,Point} && argument.method === evaluate
        inner, input = argument.arguments
        isequal(codomain(inner), expected) || break
        push!(inner_maps, inner)
        expected = domain(inner)
        argument = input
    end
    isempty(inner_maps) && return value, relations
    combined = outer ∘ foldl(∘, inner_maps)
    changed, scope = rewrite_composition(combined, from, to, relations, transfer)
    changed === combined && return value, relations
    result = try
        evaluate(changed, argument, scope)
    catch error
        error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return value, relations
    end
    accepted_replacement(value, result, scope, transfer) || return value, relations
    return result, transfer ? transfer_facts(value, result, scope) : scope
end
