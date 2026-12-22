"""
    simplify(expr, algebra::QAlgebra, [relations]; max_steps=1000)

Apply local quantum rules without changing the order of noncommuting factors.
Recognize commutators before rewriting their pieces, and evaluate ket actions
before applying competing product rules. Reduced scalar paths return values.
"""
function simplify(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics},
                  relations::Relations=Relations(); max_steps=1000)
    scope = merge_quantum_algebra(expr.algebra, algebra)
    return simplify_quantum_top_level(expr, scope, relations, max_steps; local_algebra=algebra)
end

"""Apply canonical reductions and the local algebras carried by an expression."""
function simplify(expr::CanonicalExpr, relations::Relations=Relations(); max_steps=1000)
    return simplify_quantum_top_level(expr, expr.algebra, relations, max_steps)
end

function simplify_quantum_top_level(expr, scope, relations, max_steps; local_algebra=scope)
    remaining = algebra_step_budget(max_steps)
    resolved = simplify_resolution_sum(expr, scope, relations)
    if resolved !== nothing
        remaining[] > 0 || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
        return resolved
    end
    result = simplify_quantum(expr, scope, relations, remaining; local_algebra)
    result isa CanonicalExpr || return result
    if result.method === (+) && contains_exponential_pair(expr) && !contains_operator_function(result)
        collected = collect_coefficients(result, relations)
        if !isequal(result, collected)
            spend_joint_step!(remaining)
            result = collected
        end
    end
    return order_bound_operators(result, scope, relations, remaining)
end

function simplify_quantum(expr, scope, relations, remaining; local_algebra=scope)
    values = new_basis_cache()
    joint = requires_joint_path(expr)
    if !joint && local_algebra isa QAlgebra && local_algebra.space !== nothing
        check_quantum_system(expr, local_algebra.space)
    end
    if !joint && expr.method === (+)
        ket = direct_atomic_ket_sum(expr, scope, relations, remaining)
        ket === nothing || return ket
    end
    if contains_operator_function(expr)
        direct_action = !joint && expr.method === (*) && length(expr.arguments) == 2 &&
                        is_taylor_operator_function(first(expr.arguments).method) &&
                        last(expr.arguments).method === identity
        expr = simplify_operator_functions(expr, scope, relations, remaining, values)
        if contains_operator_function(expr)
            candidate = reduce_opaque_function_coefficients(expr, relations)
            isequal(expr, candidate) || spend_joint_step!(remaining)
            return retain_joint_scope(candidate, scope)
        end
        if direct_action && direct_atomic_ket_scope(scope, relations)
            weighted = direct_atomic_ket_weight(expr, relations)
            weighted !== nothing && !iszero(first(weighted)) && return retain_joint_scope(expr, scope)
        end
    end
    contracted = contract_quantum_scalar(expr, scope, relations, remaining[], values)
    contracted === nothing || return reduce_exact_scalar(contracted, relations)
    if formal_operator_endomorphism(expr, scope, relations)
        reduced = simplify_formal_operator_word(expr, scope, relations, remaining,
                                                 formal_word_needs_rules(scope, relations))
        return retain_joint_scope(reduced, scope)
    end
    if joint
        result = simplify_joint_quantum(expr, scope, relations, remaining; values)
        return result isa Number ? reduce_exact_scalar(result, relations) : result
    end
    if local_algebra isa JointAlgebra
        systems = canonical_expression_systems(expr)
        local_algebra = isempty(systems) ? nothing : quantum_algebra_for(scope, only(systems))
        expr = strip_quantum_scope(expr)
    end
    result = simplify_local_quantum(expr, local_algebra, relations, remaining, values)
    return result isa Number ? reduce_exact_scalar(result, relations) : result
end

"""Interpret an expression after applying the supplied quantum algebra's local rules."""
function interpret(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics},
                   relations::Relations=Relations(); max_steps=1000)
    reduced = simplify(expr, algebra, relations; max_steps)
    return reduced isa CanonicalExpr ? interpret(reduced, relations) : reduced
end

"""Apply a canonical operator to a ket using a local quantum algebra."""
function action(algebra::QAlgebra{CanonicalQuantumMechanics}, operator::CanonicalExpr,
                state::CanonicalExpr, relations::Relations=Relations(); max_steps=1000)
    quantum_role(operator, relations) === :operator ||
        throw(ArgumentError("quantum action requires an operator"))
    quantum_role(state, relations) === :ket ||
        throw(ArgumentError("quantum action requires a ket"))
    return simplify(operator * state, algebra, relations; max_steps)
end
