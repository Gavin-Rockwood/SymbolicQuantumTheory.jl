series_constant(x,ctx)=Any[x; [series_zero(x) for _ in 1:ctx.order]]
function series_add(a,b,ctx)
    Any[series_clean(a[i]+b[i],ctx) for i in eachindex(a)]
end
series_scale(c,a,ctx)=Any[series_clean(c*x,ctx) for x in a]
function series_mul(a,b,ctx)
    z=series_zero(a[1]*b[1])
    out=Any[z for _ in 0:ctx.order]
    for n in 0:ctx.order, j in 0:n
        series_step!(ctx)
        (series_iszero(a[j+1]) || series_iszero(b[n-j+1])) && continue
        out[n+1]=out[n+1]+a[j+1]*b[n-j+1]
    end
    Any[series_clean(x,ctx) for x in out]
end
function series_inverse(a,ctx)
    a[1] isa QExpr && series_error(ctx,a[1],"parameter-dependent quantum inverses are unsupported")
    series_iszero(a[1]) && series_error(ctx,a[1],"pole: denominator is zero at the center")
    out=series_constant(exactinv(a[1]),ctx)
    for n in 1:ctx.order
        out[n+1]=series_clean(-sum(a[j+1]*out[n-j+1] for j in 1:n)*exactinv(a[1]),ctx)
    end
    out
end
function series_power(a,n::Integer,ctx)
    n<0 && return series_power(series_inverse(a,ctx),-big(n),ctx)
    all(series_iszero,a[2:end]) && return series_constant(a[1]^n,ctx)
    unit=a[1] isa QExpr ? expression_identity(a[1]) : 1
    out=series_constant(unit,ctx)
    while n>0
        isodd(n) && (out=series_mul(out,a,ctx))
        n=div(n,2)
        n>0 && (a=series_mul(a,a,ctx))
    end
    out
end
function series_validate(values,x,ctx)
    values isa AbstractVector && length(values)==ctx.order+1 ||
        series_error(ctx,x,"rule must return a vector of order+1 coefficients")
    out=Any[]
    for v in values
        v isa Union{Number,QExpr} || series_error(ctx,x,"invalid coefficient kind")
        series_depends(v,ctx) && series_error(ctx,x,"rule returned parameter-dependent coefficients")
        if x isa QExpr
            v isa QExpr && isequal(v.sig,x.sig) || series_error(ctx,x,"rule changed quantum signature")
        else
            v isa Number || series_error(ctx,x,"scalar rule returned a quantum coefficient")
        end
        push!(out,v)
    end
    out
end

function series_tensor(a,b,ctx)
    z=series_zero(tensor(a[1],b[1]))
    out=Any[z for _ in 0:ctx.order]
    for n in 0:ctx.order,j in 0:n
        series_step!(ctx)
        (series_iszero(a[j+1]) || series_iszero(b[n-j+1])) && continue
        out[n+1]+=tensor(a[j+1],b[n-j+1])
    end
    Any[series_clean(x,ctx) for x in out]
end
