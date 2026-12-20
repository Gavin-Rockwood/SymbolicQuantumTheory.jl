function series_split_exponent(g,ctx; function_name="exponent")
    a=series_coefficients(g,ctx)
    constant=a[1]
    rest=copy(a); rest[1]=series_zero(constant)
    if !series_iszero(constant)
        for v in rest[2:end]
            series_iszero(v) && continue
            series_iszero(commutator(constant,v;max_steps=ctx.max_steps,
                max_terms=ctx.max_terms,max_depth=ctx.max_depth)) ||
                series_error(ctx,g,"noncommuting nonzero constant $function_name requires Fréchet calculus or a custom series_rule")
        end
    end
    constant,rest
end

function series_operator_sincos(a,ctx)
    term=series_constant(expression_identity(a[1]),ctx)
    cosine=copy(term); sine=series_constant(series_zero(a[1]),ctx)
    r=findfirst(v->!series_iszero(v),a[2:end])
    r===nothing && return sine,cosine
    for k in 1:div(ctx.order,r)
        term=series_scale(1//big(k),series_mul(term,a,ctx),ctx)
        signed=k % 4 in (0,1) ? term : series_scale(-1,term,ctx)
        if isodd(k)
            sine=series_add(sine,signed,ctx)
        else
            cosine=series_add(cosine,signed,ctx)
        end
    end
    sine,cosine
end
function series_operator_trig(f,args,ctx)
    constant,rest=series_split_exponent(only(args),ctx;function_name="$f argument")
    s,c=series_operator_sincos(rest,ctx)
    series_iszero(constant) && return f===sin ? s : c
    scaled(h,series)=series_mul(series_constant(h(constant),ctx),series,ctx)
    f===sin ? series_add(scaled(sin,c),scaled(cos,s),ctx) :
        series_add(scaled(cos,c),series_scale(-1,scaled(sin,s),ctx),ctx)
end
series_builtin(::typeof(sin),args,x::QExpr,ctx)=series_operator_trig(sin,args,ctx)
series_builtin(::typeof(cos),args,x::QExpr,ctx)=series_operator_trig(cos,args,ctx)
function series_exp_zero(a,ctx)
    out=series_constant(expression_identity(a[1]),ctx)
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
