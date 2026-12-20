function series_scalar_function(f,x)
    if scalarzero(x)
        return f===sin ? 0 : 1
    end
    f(Symbolics.Num(x))
end
# Scalar analytic composition via recurrences; these never receive QExpr arguments.
function series_builtin(::typeof(exp),args,x::Number,ctx)
    a=series_coefficients(only(args),ctx)
    out=series_constant(series_scalar_function(exp,a[1]),ctx)
    for n in 1:ctx.order
        out[n+1]=series_clean(sum(j*a[j+1]*out[n-j+1] for j in 1:n)*(1//big(n)),ctx)
    end
    out
end
function series_sincos(args,ctx)
    a=series_coefficients(only(args),ctx)
    s=series_constant(series_scalar_function(sin,a[1]),ctx); c=series_constant(series_scalar_function(cos,a[1]),ctx)
    for n in 1:ctx.order
        s[n+1]=series_clean(sum(j*a[j+1]*c[n-j+1] for j in 1:n)*(1//big(n)),ctx)
        c[n+1]=series_clean(-sum(j*a[j+1]*s[n-j+1] for j in 1:n)*(1//big(n)),ctx)
    end
    s,c
end
series_builtin(::typeof(sin),args,x::Number,ctx)=first(series_sincos(args,ctx))
series_builtin(::typeof(cos),args,x::Number,ctx)=last(series_sincos(args,ctx))
series_builtin(head,args,x,ctx)=nothing
