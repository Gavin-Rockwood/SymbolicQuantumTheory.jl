@inline canonical_expression_systems(expr::CanonicalExpr) = expr._metadata::Tuple

function expression_metadata(::Type{CanonicalQuantumMechanics}, method, arguments)
    if method === identity
        value = only(arguments)
        value isa Map || return ()
        value.method === ptrace && return map(boundary -> boundary.space, value.arguments[3])
        role = canonical_role(value.space)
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

function quantum_argument_identity(expr::CanonicalExpr)
    systems = canonical_expression_systems(expr)
    if length(systems) > 1 && expr.method in ((+), (*))
        words = Set(system => filter(term -> term isa CanonicalExpr &&
                                            system in canonical_expression_systems(term), expr.arguments)
                    for system in systems)
        scalars = filter(term -> !(term isa CanonicalExpr) ||
                                isempty(canonical_expression_systems(term)), expr.arguments)
        return words, scalars
    end
    return expr.arguments
end

as_quantum_expression(expr::CanonicalExpr) = expr
as_quantum_expression(value) = CanonicalExpr(value)

function quantum_rebuild(method, arguments)
    method in ((+), (*)) && return foldl(method, arguments)
    return CanonicalExpr(method, Tuple(arguments))
end

ordered_identity(boundary, relations) =
    operator(identitymap(boundary.space); pairing=boundary.pairing, relations)

function ordered_sum(terms, algebra)
    length(terms) == 1 && return only(terms)
    arguments = if any(term -> term.method === (+), terms)
        Tuple(Iterators.flatten(term.method === (+) ? term.arguments : (term,) for term in terms))
    else
        Tuple(terms)
    end
    return CanonicalExpr(+, arguments, algebra)
end
