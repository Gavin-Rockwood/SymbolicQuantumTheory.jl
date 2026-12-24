const CanonicalAlgebra = QAlgebra{CanonicalQuantumMechanics}

struct JointAlgebra <: QuantumAlgebraContext
    entries::Tuple{Vararg{CanonicalAlgebra}}
end

bind_algebra(expr::QExpr{CanonicalQuantumMechanics}, algebra::JointAlgebra) =
    bind_quantum_scope(expr, algebra)

quantum_bindings(algebra::CanonicalAlgebra) = (algebra,)
quantum_bindings(algebra::JointAlgebra) = algebra.entries
quantum_bindings(::Nothing) = ()

@inline function merge_quantum_algebra(left::CanonicalAlgebra, right::CanonicalAlgebra)
    left === right && return left
    return merge_canonical_algebra(left, right)
end

merge_quantum_algebra(left::Union{CanonicalAlgebra,JointAlgebra}, right::Union{CanonicalAlgebra,JointAlgebra}) =
    merge_canonical_algebra(left, right)

function merge_canonical_algebra(left, right)
    left === right && return left
    bindings = quantum_bindings(left)
    for incoming in quantum_bindings(right)
        if any(existing -> same_quantum_binding(existing, incoming), bindings)
            continue
        end
        local_index = findfirst(existing -> incoming.space === nothing || existing.space === nothing ||
                                           isequal(existing.space, incoming.space), bindings)
        if local_index !== nothing
            combined = merge_eigen_declarations(bindings[local_index], incoming)
            combined === nothing &&
                throw(ArgumentError("quantum expressions belong to different local algebras on the same system"))
            bindings = Base.setindex(bindings, combined, local_index)
            continue
        end
        bindings = (bindings..., incoming)
    end
    length(bindings) == 1 && return only(bindings)
    return bindings === quantum_bindings(left) ? left : JointAlgebra(bindings)
end

function quantum_algebra_for(scope::Union{Nothing,CanonicalAlgebra,JointAlgebra}, space::AbstractSpace)
    for algebra in quantum_bindings(scope)
        (algebra.space === nothing || isequal(algebra.space, space)) && return algebra
    end
    return nothing
end

quantum_algebra_for(expr::QExpr, space::AbstractSpace) = quantum_algebra_for(expr.algebra, space)

function formal_adjoint(expr::QExpr{CanonicalQuantumMechanics}, algebra::JointAlgebra)
    systems = canonical_expression_systems(expr)
    length(systems) == 1 || return nothing
    local_algebra = quantum_algebra_for(algebra, only(systems))
    result = formal_adjoint(expr, local_algebra)
    return result === nothing ? nothing : bind_algebra(result, algebra)
end

function strip_quantum_scope(expr::CanonicalExpr)
    expr.method === identity && return CanonicalExpr(only(expr.arguments))
    return CanonicalExpr(expr.method, map(strip_quantum_scope, expr.arguments))
end

function retain_joint_scope(expr::CanonicalExpr, scope)
    scope === nothing && return expr
    return CanonicalExpr(expr.method, expr.arguments, merge_quantum_algebra(expr.algebra, scope))
end
