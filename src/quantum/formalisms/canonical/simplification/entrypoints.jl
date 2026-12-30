"""
    simplify(expr, algebra::QAlgebra, [relations]; max_steps=1000)

Apply local quantum rules and declared ordering exchanges. Recognize
commutators before rewriting their pieces, and evaluate ket actions before
applying competing product rules. Reduced scalar paths return values.
Factored local polynomials with declared order and proved scalar commutators
can combine ordered monomials during multiplication or use a finite
coefficient formula for exact affine powers. The declared order determines
the order of the monomials. In a standalone sum, eligible words can
exchange once per round and combine matching terms before the next round.
Competing operator rewrite rules retain priority.
"""
function simplify(expr::CanonicalExpr, algebra::QAlgebra{CanonicalQuantumMechanics},
                  relations::Relations=Relations(); max_steps=1000)
    scope = merge_quantum_algebra(expr.algebra, algebra)
    return simplify_quantum_scheduled(expr, scope, relations, max_steps; local_algebra=algebra)
end

"""Apply canonical reductions and the local algebras carried by an expression."""
function simplify(expr::CanonicalExpr, relations::Relations=Relations(); max_steps=1000)
    return simplify_quantum_scheduled(expr, expr.algebra, relations, max_steps)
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
