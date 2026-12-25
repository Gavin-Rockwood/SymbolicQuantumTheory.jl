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

    Base.@nospecializeinfer function QExpr{F}(method::Function, @nospecialize(arguments::Tuple),
                     algebra::Union{Nothing,QuantumAlgebraContext}=nothing) where {F<:QuantumFormalism}
        check_defining_data(method)
        for argument in arguments
            check_defining_data(argument)
            argument isa QExpr || continue
            algebra = merge_quantum_algebra(algebra, argument.algebra)
        end
        metadata = expression_metadata(F, method, arguments)
        return new{F}(method, arguments, algebra, metadata)
    end
end

QExpr{F}(value) where {F<:QuantumFormalism} = QExpr{F}(identity, (value,))
check_defining_data(::QExpr) = nothing

tr(::QExpr{F}; kwargs...) where {F} =
    throw(ArgumentError("trace is unavailable for quantum formalism $(nameof(F))"))

ptrace(::QExpr{F}, systems; kwargs...) where {F} =
    throw(ArgumentError("partial trace is unavailable for quantum formalism $(nameof(F))"))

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
unchecked_quantum_product(a::QExpr) = a
unchecked_quantum_product(a::QExpr{F}, b::QExpr{F}) where {F} = flat_quantum(*, a, b)

function unchecked_quantum_product(first::QExpr{F}, rest::QExpr{F}...) where {F}
    operands = (first, rest...)
    factors = Tuple(Iterators.flatten(term.method === (*) ? term.arguments : (term,)
                                     for term in operands))
    scope = foldl((algebra, term) -> merge_quantum_algebra(algebra, term.algebra),
                  operands; init=nothing)
    return QExpr{F}(*, factors, scope)
end

validate_quantum_product(operands::QExpr...) = nothing

function checked_quantum_product(a::QExpr{F}, rest::QExpr{F}...) where {F}
    validate_quantum_product(a, rest...)
    return unchecked_quantum_product(a, rest...)
end

Base.:*(a::QExpr{F}, b::QExpr{F}) where {F} = checked_quantum_product(a, b)

const QuantumProductFactor{F} = Union{QExpr{F},ScalarValue}
quantum_product_operand(::Type{F}, value::QExpr{F}) where {F} = value
quantum_product_operand(::Type{F}, value::ScalarValue) where {F} = QExpr{F}(value)

function Base.:*(a::QExpr{F}, b::QuantumProductFactor{F}, c::QuantumProductFactor{F},
                 rest::QuantumProductFactor{F}...) where {F}
    return checked_quantum_product(a, map(value -> quantum_product_operand(F, value), (b, c, rest...))...)
end

function Base.:*(a::ScalarValue, b::QExpr{F}, c::QuantumProductFactor{F},
                 rest::QuantumProductFactor{F}...) where {F}
    return checked_quantum_product(QExpr{F}(a), b,
                                   map(value -> quantum_product_operand(F, value), (c, rest...))...)
end
function Base.:*(a::ScalarValue, b::ScalarValue, c::QExpr{F},
                 rest::QuantumProductFactor{F}...) where {F}
    return checked_quantum_product(QExpr{F}(a * b), c,
                                   map(value -> quantum_product_operand(F, value), rest)...)
end

Base.:-(expr::QExpr{F}) where {F} = QExpr{F}(-, (expr,))
Base.:-(a::QExpr{F}, b::QExpr{F}) where {F} = a + (-b)
formal_adjoint(expr, algebra) = nothing

# Keep inference out of the heterogeneous declaration lookup for both adjoint paths.
quantum_adjoint_partner(expr::QExpr) =
    Base.inferencebarrier(formal_adjoint)(expr, expr.algebra)

function lazy_quantum_adjoint(expr::QExpr{F}) where {F}
    declared = quantum_adjoint_partner(expr)
    return declared === nothing ? QExpr{F}(adjoint, (expr,)) : declared
end

auto_quantum_adjoint(expr::QExpr) = lazy_quantum_adjoint(expr)

"""
    adjoint(expr::QExpr; auto=true)

Take the adjoint of a quantum expression. Formalisms may propagate the
adjoint through sums and products. Pass `auto=false` to hold the adjoint
of the full expression. Declared adjoint partners apply in both modes.
"""
Base.adjoint(expr::QExpr; auto::Bool=true) =
    auto ? auto_quantum_adjoint(expr) : lazy_quantum_adjoint(expr)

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
