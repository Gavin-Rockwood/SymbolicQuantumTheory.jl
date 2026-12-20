# Internal scalar Taylor fallback. Unresolved differentials are declined rather
# than substituting a number into a Differential's binding variable.
function series_has_derivative(x)
    u=SymbolicUtils.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic || return false
    TI.iscall(u) || return false
    TI.operation(u) isa Symbolics.Differential || any(series_has_derivative,TI.arguments(u))
end
function series_fallback(x,ctx)
    x isa QExpr && series_error(ctx,x,"unsupported dependent quantum function; provide a series_rule")
    derivative=x
    out=Any[]
    for n in 0:ctx.order
        series_step!(ctx)
        series_has_derivative(derivative) && series_error(ctx,x,
            "unresolved derivative cannot be evaluated safely; provide a series_rule")
        value=series_evaluate(derivative,Dict(ctx.parameter=>ctx.center);derivative_literals=n>0)
        series_depends(value,ctx) && series_error(ctx,x,"derivative evaluation retains the parameter")
        push!(out,series_clean(value*(1//factorial(big(n))),ctx))
        if n<ctx.order
            derivative=try
                Symbolics.expand_derivatives(Symbolics.Differential(ctx.parameter)(derivative))
            catch err
                series_error(ctx,x,"scalar differentiation failed: $(sprint(showerror,err)); provide a series_rule")
            end
        end
    end
    out
end
