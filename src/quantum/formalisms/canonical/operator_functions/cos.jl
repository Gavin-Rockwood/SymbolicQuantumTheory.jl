"""Construct a formal cosine of a canonical operator."""
Base.cos(argument::CanonicalExpr) = operator_function_node(cos, argument)

operator_taylor_degrees(::typeof(cos), order) = 0:2:order
operator_taylor_coefficient(::typeof(cos), degree) =
    operator_taylor_weight(iseven(div(degree, 2)) ? 1 : -1, degree)
