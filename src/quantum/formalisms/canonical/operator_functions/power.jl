function canonical_power_inputs(expr)
    endpoints = quantum_endpoint_data(expr)
    if isempty(endpoints.inputs) && isempty(endpoints.outputs) && scalar_weight_syntax(expr)
        return ()
    end
    !isempty(endpoints.inputs) && same_joint_boundaries(endpoints.inputs, endpoints.outputs) &&
        full_quantum_operator_domain(expr) ||
        throw(ArgumentError("canonical powers require a full-domain endomorphism"))
    return endpoints.inputs
end

"""
    A^n

Form an ordered power of a canonical operator for a nonnegative integer
`n`. The zeroth power is the identity on the operator's systems, and the
first power is `A`. Higher powers use the same flattened words as repeated
multiplication. Explicit scalar expressions use the scalar identity for
degree zero. Restricted operators and non-endomorphisms are unsupported.

A real `Symbolics.Num` exponent holds a formal power unless it wraps an
integer. Substituting a nonnegative integer into a held exponent constructs
the corresponding ordered word.
"""
function Base.:^(expr::CanonicalExpr, degree::Integer)
    !(degree isa Bool) && degree >= 0 ||
        throw(ArgumentError("canonical powers require a nonnegative integer exponent"))
    inputs = canonical_power_inputs(expr)
    if degree == 0
        return isempty(inputs) ? CanonicalExpr(1) : operator_function_identity(inputs, expr.algebra)
    end
    degree == 1 && return expr
    factors = expr.method === (*) ? expr.arguments : (expr,)
    width = length(factors)
    degree <= div(typemax(Int), width) ||
        throw(ArgumentError("the canonical power has too many factors"))
    repeated = ntuple(i -> factors[mod1(i, width)], width * Int(degree))
    return CanonicalExpr(*, repeated, expr.algebra)
end

function Base.:^(expr::CanonicalExpr, degree::Symbolics.Num)
    raw = scalar_raw(degree)
    raw isa Integer && return expr ^ raw
    if raw isa Number
        raw isa Real && isfinite(raw) || throw(ArgumentError("a formal power needs a finite real exponent"))
    else
        belongs(degree, RealField()) || throw(ArgumentError("a formal power needs a real exponent"))
    end
    canonical_power_inputs(expr)
    return CanonicalExpr(^, (expr, CanonicalExpr(degree)), expr.algebra)
end

Base.:^(::CanonicalExpr, degree) =
    throw(ArgumentError("canonical powers require a nonnegative integer or a real Symbolics.Num exponent"))

Base.literal_pow(::typeof(^), expr::CanonicalExpr, ::Val{degree}) where {degree} =
    expr ^ degree

function rebuild_canonical_power(expr, exponent)
    exponent.method === identity || throw(ArgumentError("a formal power needs a scalar exponent"))
    degree = only(exponent.arguments)
    degree isa Union{Integer,Symbolics.Num} && return expr ^ degree
    degree isa Real || throw(ArgumentError("a formal power needs a real exponent"))
    return expr ^ Symbolics.Num(degree)
end
