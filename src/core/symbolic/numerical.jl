numerically_closed(value::Number) = true
numerically_closed(value::Symbolics.Num) = isempty(Symbolics.get_variables(value))
numerically_closed(value::Complex) = numerically_closed(real(value)) && numerically_closed(imag(value))

fold_numerical_scalar(value::Number) = value
fold_numerical_scalar(value::Symbolics.Num) =
    scalar_raw(Symbolics.substitute(value, Dict(); fold=Val(true)))
fold_numerical_scalar(value::Complex) =
    complex(fold_numerical_scalar(real(value)), fold_numerical_scalar(imag(value)))

numerical_float(value::Union{Integer,Rational,Irrational}) = Float64(value)
numerical_float(value::AbstractFloat) = value
numerical_float(value::Complex) = complex(numerical_float(real(value)), numerical_float(imag(value)))

"""
    numerical(value::Number, relations::Relations=Relations())

Approximate a supported, closed scalar coefficient. Exact integer and
rational values convert to machine precision. Existing floating-point
values retain their precision. Free variables and unsupported or unresolved
symbolic calls leave the entire coefficient unchanged.
"""
function numerical(value::Number, relations::Relations=Relations())
    reduced = reduce_exact_scalar(value, relations)
    numerically_closed(reduced) && supported_scalar_tree(reduced, relations; closed=true) || return value
    folded = fold_numerical_scalar(reduced)
    folded isa Number && is_concrete_scalar(folded) || return value
    result = numerical_float(folded)
    isfinite(result) || throw(OverflowError("numerical evaluation produced a nonfinite scalar"))
    return result
end
