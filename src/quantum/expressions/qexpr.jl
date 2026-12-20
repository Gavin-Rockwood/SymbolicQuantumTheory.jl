abstract type QuantumAlgebraContext end

"""
A quantum expression whose only type parameter is its formalism.
Atoms use `identity` and store one value. Sums and products preserve written
order while flattening children with the same operation. A local algebra
binding guides simplification without affecting equality or hashing.
"""
struct QExpr{F<:QuantumFormalism}
    method::Function
    arguments::Tuple
    algebra::Union{Nothing,QuantumAlgebraContext}
    _metadata::Any

    function QExpr{F}(method::Function, arguments::Tuple,
                      algebra::Union{Nothing,QuantumAlgebraContext}=nothing) where {F<:QuantumFormalism}
        check_defining_data(method)
        check_defining_data(arguments)
        for argument in arguments
            argument isa QExpr || continue
            algebra = merge_quantum_algebra(algebra, argument.algebra)
        end
        metadata = expression_metadata(F, method, arguments)
        return new{F}(method, arguments, algebra, metadata)
    end
end

QExpr{F}(value) where {F<:QuantumFormalism} = QExpr{F}(identity, (value,))
check_defining_data(::QExpr) = nothing

function merge_quantum_algebra(left, right)
    left === nothing && return right
    right === nothing && return left
    left === right || throw(ArgumentError("quantum expressions belong to different local algebras"))
    return left
end

function flat_quantum(operation, a::QExpr{F}, b::QExpr{F}) where {F}
    left = a.method === operation ? a.arguments : (a,)
    right = b.method === operation ? b.arguments : (b,)
    return QExpr{F}(operation, (left..., right...), merge_quantum_algebra(a.algebra, b.algebra))
end

Base.:+(a::QExpr{F}, b::QExpr{F}) where {F} = flat_quantum(+, a, b)
Base.:*(a::QExpr{F}, b::QExpr{F}) where {F} = flat_quantum(*, a, b)
Base.:-(expr::QExpr{F}) where {F} = QExpr{F}(-, (expr,))
Base.:-(a::QExpr{F}, b::QExpr{F}) where {F} = a + (-b)
formal_adjoint(expr, algebra) = nothing

function Base.adjoint(expr::QExpr{F}) where {F}
    declared = formal_adjoint(expr, expr.algebra)
    return declared === nothing ? QExpr{F}(adjoint, (expr,)) : declared
end

Base.:*(a::ScalarValue, b::QExpr{F}) where {F} = QExpr{F}(a) * b
Base.:*(a::QExpr{F}, b::ScalarValue) where {F} = a * QExpr{F}(b)
function Base.:/(expr::QExpr, denominator::Integer)
    iszero(denominator) && throw(DivideError())
    return (1 // denominator) * expr
end
Base.:+(a::ScalarValue, b::QExpr{F}) where {F} = QExpr{F}(a) + b
Base.:+(a::QExpr{F}, b::ScalarValue) where {F} = a + QExpr{F}(b)
Base.:-(a::QExpr{F}, b::ScalarValue) where {F} = a + (-QExpr{F}(b))
Base.:-(a::ScalarValue, b::QExpr{F}) where {F} = QExpr{F}(a) + (-b)

function Base.isequal(left::QExpr, right::QExpr)
    return typeof(left) === typeof(right) && left.method === right.method &&
           isequal(quantum_argument_identity(left), quantum_argument_identity(right))
end

Base.:(==)(left::QExpr, right::QExpr) = isequal(left, right)
Base.hash(expr::QExpr{F}, seed::UInt) where {F} =
    hash((QExpr, F, expr.method, quantum_argument_identity(expr)), seed)

"""
    quantum_argument_identity(expr::QExpr)

Return the operand comparison key used by both equality and hashing.
The default key preserves written operand order.
"""
quantum_argument_identity(expr::QExpr) = expr.arguments

function Base.show(io::IO, expr::QExpr)
    if expr.method === identity
        show(io, only(expr.arguments))
    elseif expr.method === adjoint
        show(io, only(expr.arguments))
        print(io, '†')
    elseif expr.method === (-)
        print(io, '-')
        show(io, only(expr.arguments))
    else
        print(io, '(')
        join(io, expr.arguments, expr.method === (*) ? " * " : " + ")
        print(io, ')')
    end
end
