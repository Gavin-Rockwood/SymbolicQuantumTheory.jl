function ordered_coefficient_normalize(x::QExpr,space;kwargs...)
    value=expand(x;space,kwargs...)
    result=zerooperator(space)
    for term in (value.op===:add ? value.args : (value,))
        if term.op===:scale
            result += rational_scalar(term.args[1])*term.args[2]
        else
            result += term
        end
    end
    result
end
