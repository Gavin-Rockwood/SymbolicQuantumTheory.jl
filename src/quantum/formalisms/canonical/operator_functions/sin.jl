"""Construct a formal sine of a canonical operator."""
Base.sin(argument::CanonicalExpr) = operator_function_node(sin, argument)

operator_taylor_degrees(::typeof(sin), order) = 1:2:order
operator_taylor_coefficient(::typeof(sin), degree) =
    operator_taylor_weight(iseven(div(degree - 1, 2)) ? 1 : -1, degree)
