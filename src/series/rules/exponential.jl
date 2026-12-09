function series_split_exponent(g,ctx)
    a=series_coefficients(g,ctx)
    constant=a[1]
    rest=copy(a); rest[1]=series_zero(constant)
    if !series_iszero(constant)
        for v in rest[2:end]
            series_iszero(v) && continue
            series_iszero(commutator(constant,v;max_steps=ctx.max_steps,
                max_terms=ctx.max_terms,max_depth=ctx.max_depth)) ||
                series_error(ctx,g,"noncommuting nonzero constant exponent requires Frechet/Duhamel calculus or a custom series_rule")
        end
    end
    constant,rest
end
function series_exp_zero(a,ctx)
    out=series_constant(identityoperator(a[1].sig.left),ctx)
    term=copy(out)
    r=findfirst(v->!series_iszero(v),a[2:end])
    r===nothing && return out
    for k in 1:div(ctx.order,r)
        term=series_scale(1//big(k),series_mul(term,a,ctx),ctx)
        out=series_add(out,term,ctx)
    end
    out
end
function series_builtin(::typeof(exp),args,x::QExpr,ctx)
    constant,rest=series_split_exponent(only(args),ctx)
    series_mul(series_constant(exp(constant),ctx),series_exp_zero(rest,ctx),ctx)
end
