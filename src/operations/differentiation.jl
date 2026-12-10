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

# Reusable internal ordered derivative for polynomial quantum ASTs.
function series_differentiate(x,ctx)
    !series_depends(x,ctx) && return series_zero(x)
    x isa QExpr || return Symbolics.expand_derivatives(Symbolics.Differential(ctx.parameter)(x))
    x.atom!==nothing && series_error(ctx,x,"cannot differentiate dependent quantum labels")
    if x.op===:occupation
        return rebuild_occupation(x.args[1],series_differentiate(x.args[2],ctx))
    elseif x.op===:add
        return foldl(+,(series_differentiate(a,ctx) for a in x.args))
    elseif x.op in (:mul,:scale)
        a,b=x.args
        return series_differentiate(a,ctx)*b+a*series_differentiate(b,ctx)
    elseif x.op===:tensor
        return foldl(+,(foldl(tensor,Tuple(j==i ? series_differentiate(a,ctx) : a for (j,a) in enumerate(x.args))) for i in eachindex(x.args)))
    elseif x.op===:adjoint
        return adjoint(series_differentiate(only(x.args),ctx))
    elseif x.op===:exp
        a=only(x.args); da=series_differentiate(a,ctx)
        normalform(a*da-da*a;max_steps=ctx.max_steps,max_terms=ctx.max_terms,max_depth=ctx.max_depth).op===:zero || series_error(ctx,x,"noncommuting exponential derivative requires expansion first")
        return da*exp(a)
    elseif x.op===:power && x.args[2]>=0
        a,n=x.args
        da=series_differentiate(a,ctx)
        return foldl(+,(a^j*da*a^(n-1-j) for j in 0:n-1);init=series_zero(x))
    end
    series_error(ctx,x,"unsupported quantum derivative; provide a series_rule")
end
