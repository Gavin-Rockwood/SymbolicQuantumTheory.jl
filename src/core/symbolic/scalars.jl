import Symbolics

"""Evidence that a scalar or vector differs from zero."""
Nonzero() = Property(:nonzero)

function guarded_divide end

"""
An unevaluated scalar division whose denominator has a pending domain
requirement. Recheck it by calling `guarded_divide(quotient, relations)`.
"""
struct ScalarQuotient
    method::typeof(guarded_divide)
    arguments::Tuple

    function ScalarQuotient(numerator::Union{Number,ScalarQuotient},
                            denominator::Union{Number,ScalarQuotient})
        arguments = (numerator, denominator)
        check_defining_data(arguments)
        return new(guarded_divide, arguments)
    end
end

Base.isequal(left::ScalarQuotient, right::ScalarQuotient) =
    isequal(left.arguments, right.arguments)
Base.:(==)(left::ScalarQuotient, right::ScalarQuotient) = isequal(left, right)
Base.hash(value::ScalarQuotient, seed::UInt) = hash(value.arguments, hash(ScalarQuotient, seed))

function Base.show(io::IO, value::ScalarQuotient)
    numerator, denominator = value.arguments
    print(io, "guarded_divide(")
    show(io, numerator)
    print(io, ", ")
    show(io, denominator)
    print(io, ')')
end

# Num's public value is immutable symbolic data, with internal storage owned
# by Symbolics. Treat it as a scalar atom in the mathematical core.
check_defining_data(::Symbolics.Num) = nothing

function intrinsic_condition_status(value::Number, property::Property)
    isequal(property, Nonzero()) || return Unresolved
    return scalar_nonzero_status(value)
end

scalar_nonzero_status(value::Number) =
    iszero(value) ? Contradicted : Established

function scalar_nonzero_status(value::Symbolics.Num)
    literal = Symbolics.value(value)
    return literal isa Number ? scalar_nonzero_status(literal) : Unresolved
end

function scalar_nonzero_status(value::Complex)
    real_status = scalar_nonzero_status(real(value))
    imag_status = scalar_nonzero_status(imag(value))
    if real_status === Established || imag_status === Established
        return Established
    end
    return real_status === Contradicted && imag_status === Contradicted ? Contradicted : Unresolved
end

operation_requirements(::typeof(guarded_divide), arguments::Tuple) =
    (Assumption(arguments[2], Nonzero()),)

expression_operands(value::ScalarQuotient) = value.arguments
own_domain_requirements(value::ScalarQuotient) = operation_requirements(value.method, value.arguments)

const GuardedScalar = Union{Number,ScalarQuotient}

comparable(::ScalarQuotient, ::Number) = true
comparable(::Number, ::ScalarQuotient) = true

"""
    guarded_divide(numerator, denominator, [relations])
    guarded_divide(quotient::ScalarQuotient, [relations])

Evaluate with Julia or Symbolics scalar arithmetic once the denominator is
known to be nonzero. Reject a zero denominator and retain an unevaluated
division if any requirements are unresolved.
"""
function guarded_divide(numerator::GuardedScalar, denominator::GuardedScalar,
                        relations::Relations=Relations())
    quotient = ScalarQuotient(numerator, denominator)
    for condition in domain_requirements(quotient)
        condition_status(condition, relations) === Contradicted &&
            throw(DomainError(condition.subject, "division requires a nonzero denominator"))
    end
    left, right = resolve_scalar(numerator, relations), resolve_scalar(denominator, relations)
    (left isa ScalarQuotient || right isa ScalarQuotient) && return quotient
    right_status = condition_status(Assumption(right, Nonzero()), relations)
    right_status === Contradicted && throw(DomainError(right, "division requires a nonzero denominator"))
    original_status = condition_status(Assumption(denominator, Nonzero()), relations)
    (right_status === Established || original_status === Established) || return quotient
    return left / right
end

guarded_divide(quotient::ScalarQuotient, relations::Relations=Relations()) =
    guarded_divide(quotient.arguments..., relations)

resolve_scalar(value::Number, ::Relations) = value
resolve_scalar(value::ScalarQuotient, relations::Relations) = guarded_divide(value, relations)

function rebuild_expression(value::ScalarQuotient, arguments::Tuple, relations::Relations)
    arguments === value.arguments && return value
    return guarded_divide(arguments..., relations)
end
