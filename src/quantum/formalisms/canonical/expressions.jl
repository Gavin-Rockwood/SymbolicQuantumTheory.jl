@inline canonical_expression_systems(expr::CanonicalExpr) = expr._metadata::Tuple

Base.@nospecializeinfer function expression_metadata(::Type{CanonicalQuantumMechanics}, method,
                                                     @nospecialize(arguments::Tuple))
    is_held_binding(method) && return canonical_expression_systems(only(arguments).body)
    if method === identity
        value = only(arguments)
        value isa CanonicalLeaf || return ()
        value.method === ptrace && return map(boundary -> boundary.space, value.arguments[3])
        role = canonical_role(value)
        role isa Union{KetRole,BraRole,OperatorRole,RestrictedOperatorRole} || return ()
        return (role.system,)
    end
    if length(arguments) == 1
        operand = only(arguments)
        return operand isa CanonicalExpr ? canonical_expression_systems(operand) : ()
    end
    systems = ()
    for operand in arguments
        operand isa CanonicalExpr || continue
        for system in canonical_expression_systems(operand)
            any(existing -> isequal(existing, system), systems) && continue
            if length(systems) == 4
                return unique_declarations(Tuple(Iterators.flatten(
                    canonical_expression_systems(term) for term in arguments if term isa CanonicalExpr)))
            end
            systems = (systems..., system)
        end
    end
    return systems
end

belongs_to_canonical_group(term, ::Nothing) =
    !(term isa CanonicalExpr) || isempty(canonical_expression_systems(term))

belongs_to_canonical_group(term, system) =
    term isa CanonicalExpr && system in canonical_expression_systems(term)

Base.@nospecializeinfer function next_canonical_group_term(@nospecialize(arguments::Tuple), index, system)
    count = length(arguments)
    while index <= count
        belongs_to_canonical_group(getfield(arguments, index), system) && break
        index += 1
    end
    return index
end

Base.@nospecializeinfer function same_canonical_group(@nospecialize(left::Tuple),
                                                     @nospecialize(right::Tuple), system)
    i = j = 1
    while true
        i = next_canonical_group_term(left, i, system)
        j = next_canonical_group_term(right, j, system)
        if i > length(left) || j > length(right)
            return i > length(left) && j > length(right)
        end
        lhs, rhs = getfield(left, i), getfield(right, j)
        lhs === rhs || isequal(lhs, rhs) || return false
        i += 1
        j += 1
    end
end

function Base.isequal(left::CanonicalExpr, right::CanonicalExpr)
    left === right && return true
    left.method === right.method && length(left.arguments) == length(right.arguments) || return false
    if left.method in ((+), (*))
        left_systems = canonical_expression_systems(left)
        right_systems = canonical_expression_systems(right)
        if length(left_systems) > 1 || length(right_systems) > 1
            length(left_systems) == length(right_systems) || return false
            for system in left_systems
                any(isequal(system), right_systems) || return false
                same_canonical_group(left.arguments, right.arguments, system) || return false
            end
            return same_canonical_group(left.arguments, right.arguments, nothing)
        end
    end
    return isequal(left.arguments, right.arguments)
end

canonical_hash_space_name(space) = nothing
function canonical_hash_space_name(space::Space)
    while space.method === Space && space.underlying isa Space
        space = space.underlying
    end
    if space.method === identity && length(space.arguments) == 1 && only(space.arguments) isa Symbol
        return only(space.arguments)
    end
    return nothing
end

function canonical_hash_leaf(leaf::CanonicalLeaf, seed::UInt)
    if leaf isa Map && leaf.method === (∘)
        ordered = composition_factors(leaf)
        if isempty(ordered)
            return hash(identitymap, hash(canonical_hash_space_name(domain(leaf)), seed))
        elseif length(ordered) == 1
            return canonical_hash_leaf(only(ordered), seed)
        end
        return hash((∘, length(ordered)), seed)
    elseif leaf.method === identitymap
        return hash(identitymap, hash(canonical_hash_space_name(domain(leaf)), seed))
    end
    # Distinguish common named leaves without hashing declarations or
    # nested operands. Unrecognized payloads deliberately share a bucket.
    seed = hash(leaf.method, seed)
    seed = hash(canonical_hash_space_name(domain(leaf)), seed)
    seed = hash(canonical_hash_space_name(codomain(leaf)), seed)
    if leaf.method === identity && length(leaf.arguments) == 1
        label = only(leaf.arguments)
        if label isa Union{Symbol,BasisKetLabel,OperatorFamilyLabel}
            return hash(label, seed)
        end
    end
    return seed
end

function Base.hash(expr::CanonicalExpr, seed::UInt)
    if expr.method === identity && only(expr.arguments) isa CanonicalLeaf
        return canonical_hash_leaf(only(expr.arguments), hash((QExpr, CanonicalQuantumMechanics, identity), seed))
    end
    return hash((QExpr, CanonicalQuantumMechanics, expr.method, quantum_argument_identity(expr)), seed)
end

function quantum_argument_identity(expr::CanonicalExpr)
    systems = canonical_expression_systems(expr)
    if length(systems) > 1 && expr.method in ((+), (*))
        words = Set{Pair{Any,Vector{Any}}}()
        for system in systems
            word = Any[]
            for term in expr.arguments
                term isa CanonicalExpr && system in canonical_expression_systems(term) && push!(word, term)
            end
            push!(words, system => word)
        end
        scalars = Any[]
        for term in expr.arguments
            if !(term isa CanonicalExpr) || isempty(canonical_expression_systems(term))
                push!(scalars, term)
            end
        end
        return words, scalars
    end
    return expr.arguments
end

as_quantum_expression(expr::CanonicalExpr) = expr
as_quantum_expression(value) = CanonicalExpr(value)

# Internal product rebuilds may represent fragments of a larger product.
# Callers that change roles or supports validate the completed expression.
function quantum_rebuild(method, arguments)
    method === (*) && return unchecked_quantum_product(map(as_quantum_expression, arguments)...)
    method === (+) && return rebuild_quantum_sum(arguments)
    method === (^) && return rebuild_canonical_power(arguments...)
    is_taylor_operator_function(method) && return operator_function_node(method, only(arguments))
    is_held_binding(method) && return bound_expression(method, only(arguments))
    return CanonicalExpr(method, Tuple(arguments))
end

function rebuild_quantum_sum(@nospecialize(arguments))
    if !isempty(arguments) && all(arg -> arg isa CanonicalExpr, arguments)
        return ordered_sum(arguments, nothing)
    end
    return foldl(+, arguments)
end

# Recognize a written zero without simplifying or deciding its domain.
quantum_literal_scalar(expr::CanonicalExpr) =
    expr.method === identity && length(expr.arguments) == 1 && only(expr.arguments) isa Number

function quantum_zero_syntax(expr::CanonicalExpr)
    method = expr.method
    method === identity && return is_additive_zero(only(expr.arguments))
    method === (*) && return any(quantum_zero_syntax, expr.arguments)
    method in ((-), adjoint) && return quantum_zero_syntax(only(expr.arguments))
    return false
end

function contains_operator_function(expr::CanonicalExpr)
    method = expr.method
    method === identity && return false
    is_operator_function(method) && return true
    return any(arg -> arg isa CanonicalExpr && contains_operator_function(arg), expr.arguments)
end

function contains_held_binding(expr::CanonicalExpr)
    is_held_binding(expr.method) && return true
    expr.method === identity && return false
    return any(arg -> arg isa CanonicalExpr && contains_held_binding(arg), expr.arguments)
end

ordered_identity(boundary, relations) =
    CanonicalExpr(canonical_identity(boundary.space; pairing=boundary.pairing, relations))

Base.@nospecializeinfer function ordered_sum(@nospecialize(terms), algebra)
    length(terms) == 1 && return only(terms)
    arguments = Any[]
    sizehint!(arguments, length(terms))
    for term in terms
        if term.method === (+)
            algebra = merge_quantum_algebra(algebra, term.algebra)
            append!(arguments, term.arguments)
        else
            push!(arguments, term)
        end
    end
    return CanonicalExpr(+, Tuple(arguments), algebra)
end
